/*
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 3 of the License, or
 * (at your option) any later version.
 *
 * Copyright (C) 2014-2026 Gad Abraham
 * All rights reserved.
 */

// Matrix-vector products on packed PLINK genotypes.
//
// The genotypes are never unpacked into a matrix of doubles. Instead, each
// packed byte (4 genotypes) selects 4 values out of the SNP's 4-entry table
// of standardised genotypes, which are then multiplied/accumulated directly.
// Compared with unpacking, this reads 32x less memory per genotype, which is
// what makes it possible to scale across cores.
//
// Both products are organised so that the result does not depend on the
// number of threads: each output element is always accumulated in the same
// order.

#include "bedops.h"

#include <algorithm>
#include <cstring>
#include <memory>
#include <stdint.h>

#ifdef _OPENMP
#include <omp.h>
#endif

// Define BEDOPS_GENERIC to force the portable kernels (e.g., for testing)
#if !defined(BEDOPS_GENERIC) && (defined(__x86_64__) || defined(__i386__)) \
   && (defined(__GNUC__) || defined(__clang__))
#define BEDOPS_X86 1
#include <immintrin.h>
#endif

// NEON is part of the baseline of 64-bit ARM, so there is nothing to detect
#if !defined(BEDOPS_GENERIC) && defined(__aarch64__) \
   && (defined(__GNUC__) || defined(__clang__))
#define BEDOPS_NEON 1
#include <arm_neon.h>
#endif

#if defined(__GNUC__) || defined(__clang__)
#define BEDOPS_PREFETCH(p) __builtin_prefetch((p), 0, 3)
#else
#define BEDOPS_PREFETCH(p)
#endif

namespace {

// Number of SNPs handled by one task in the crossproduct; fixed so that the
// results are independent of the number of threads.
const unsigned int CROSSPROD_CHUNK = 64;

// Number of packed bytes (4 samples each) processed at a time, chosen so
// that the corresponding piece of the dense vector stays in cache while we
// sweep over the SNPs.
const size_t TILE_BYTES = 1024;
const size_t TILE_BYTES_MIN = 64;

// The product X x is parallelised over SNPs when there are fewer than this
// many packed bytes per SNP, otherwise over samples (see bed_prod_add)
const size_t PROD_BY_SNP_MAX_BYTES = 8192;

// When the product is parallelised over SNPs, the number of SNPs handled by
// one task is between PROD_CHUNK_MIN and PROD_CHUNK_MAX (depending only on
// the number of SNPs, so that the results are independent of the number of
// threads), and at most PROD_ROUND tasks are run before their results are
// combined (which bounds the size of the workspace).
const unsigned int PROD_CHUNK_MIN = 32;
const unsigned int PROD_CHUNK_MAX = 256;
const unsigned int PROD_ROUND = 64;

// Workspaces of up to this many doubles are kept on the stack
const size_t PROD_STACK_SIZE = 2048;

// Starting a team of threads costs more than the work itself when there is
// little of it, so products over fewer than this many packed bytes are done
// on the calling thread. The same chunks are computed in the same order
// either way, so this doesn't affect the results.
#ifndef BEDOPS_PARALLEL_MIN_BYTES
#define BEDOPS_PARALLEL_MIN_BYTES (1 << 20)
#endif
const size_t PARALLEL_MIN_BYTES = BEDOPS_PARALLEL_MIN_BYTES;

// How many groups of 4 SNPs ahead to prefetch when sweeping over SNPs within
// a tile
const unsigned int PREFETCH_SNPS = 2;

inline void prefetch_tile(const unsigned char *g, size_t b0, size_t b1)
{
   for(size_t b = b0 ; b < b1 ; b += 64)
      BEDOPS_PREFETCH(g + b);
}

////////////////////////////////////////////////////////////////////////////////
// Portable kernels

// acc[4 * j + s] += sum_b lookup_j[code(4 * b + s, j)] * x[4 * b + s]
// for SNPs j in [j0, j1), packed bytes b in [b0, b1)
void dot_tile_generic(const PackedBlock& blk, unsigned int j0,
   unsigned int j1, size_t b0, size_t b1, const double *x, double *acc)
{
   for(unsigned int j = j0 ; j < j1 ; j++)
   {
      const unsigned char *g = blk.bed + (size_t)j * blk.np;
      const double *L = blk.lookup + 4 * (size_t)j;
      double *a = acc + 4 * (size_t)(j - j0);
      double a0 = a[0], a1 = a[1], a2 = a[2], a3 = a[3];

      for(size_t b = b0 ; b < b1 ; b++)
      {
	 const unsigned int B = g[b];
	 const double *xb = x + 4 * b;
	 a0 += L[B & 3] * xb[0];
	 a1 += L[(B >> 2) & 3] * xb[1];
	 a2 += L[(B >> 4) & 3] * xb[2];
	 a3 += L[B >> 6] * xb[3];
      }

      a[0] = a0;
      a[1] = a1;
      a[2] = a2;
      a[3] = a3;
   }
}

// y[i] += sum_j lookup_j[code(i, j)] * t[j]
// for SNPs j in [0, nsnps), samples i in packed bytes [b0, b1)
void axpy_tile_generic(const PackedBlock& blk, size_t b0, size_t b1,
   const double *t, double *y)
{
   const unsigned int p = blk.nsnps;
   const size_t np = blk.np;
   unsigned int j = 0;

   for( ; j + 4 <= p ; j += 4)
   {
      const unsigned char *g0 = blk.bed + (size_t)j * np;
      const unsigned char *g1 = g0 + np, *g2 = g1 + np, *g3 = g2 + np;
      const double *L = blk.lookup + 4 * (size_t)j;
      double W0[4], W1[4], W2[4], W3[4];

      if(j + 4 * PREFETCH_SNPS + 4 <= p)
      {
	 const unsigned char *gp = g0 + 4 * PREFETCH_SNPS * np;
	 for(unsigned int k = 0 ; k < 4 ; k++)
	    prefetch_tile(gp + k * np, b0, b1);
      }

      for(unsigned int c = 0 ; c < 4 ; c++)
      {
	 W0[c] = L[c] * t[j];
	 W1[c] = L[4 + c] * t[j + 1];
	 W2[c] = L[8 + c] * t[j + 2];
	 W3[c] = L[12 + c] * t[j + 3];
      }

      for(size_t b = b0 ; b < b1 ; b++)
      {
	 const unsigned int B0 = g0[b], B1 = g1[b], B2 = g2[b], B3 = g3[b];
	 double *yb = y + 4 * b;
	 for(unsigned int s = 0 ; s < 4 ; s++)
	 {
	    const unsigned int sh = 2 * s;
	    yb[s] += (W0[(B0 >> sh) & 3] + W1[(B1 >> sh) & 3])
	       + (W2[(B2 >> sh) & 3] + W3[(B3 >> sh) & 3]);
	 }
      }
   }

   for( ; j < p ; j++)
   {
      const unsigned char *g = blk.bed + (size_t)j * np;
      const double *L = blk.lookup + 4 * (size_t)j;
      double W[4];
      for(unsigned int c = 0 ; c < 4 ; c++)
	 W[c] = L[c] * t[j];

      for(size_t b = b0 ; b < b1 ; b++)
      {
	 const unsigned int B = g[b];
	 double *yb = y + 4 * b;
	 yb[0] += W[B & 3];
	 yb[1] += W[(B >> 2) & 3];
	 yb[2] += W[(B >> 4) & 3];
	 yb[3] += W[B >> 6];
      }
   }
}

////////////////////////////////////////////////////////////////////////////////
// AVX2 kernels, selected at runtime if the CPU supports them

#ifdef BEDOPS_X86

// For each possible packed byte, the 32-bit lane indices that pick the 4
// doubles corresponding to its 4 genotype codes out of a 4-entry table.
struct PermTable {
   int32_t idx[256][8] __attribute__((aligned(64)));
   PermTable()
   {
      for(unsigned int B = 0 ; B < 256 ; B++)
      {
	 for(unsigned int s = 0 ; s < 4 ; s++)
	 {
	    const int32_t code = (B >> (2 * s)) & 3;
	    idx[B][2 * s] = 2 * code;
	    idx[B][2 * s + 1] = 2 * code + 1;
	 }
      }
   }
};

const PermTable perm_table;

#define BEDOPS_AVX2 __attribute__((target("avx2")))

// Selects the table entries for the 4 genotypes in one packed byte
#define BEDOPS_SELECT(tbl, byte) \
   _mm256_castps_pd(_mm256_permutevar8x32_ps((tbl), \
      _mm256_load_si256((const __m256i*)perm_table.idx[(byte)])))

BEDOPS_AVX2
void dot_tile_avx2(const PackedBlock& blk, unsigned int j0,
   unsigned int j1, size_t b0, size_t b1, const double *x, double *acc)
{
   const size_t np = blk.np;
   unsigned int j = j0;

   for( ; j + 4 <= j1 ; j += 4)
   {
      const unsigned char *g0 = blk.bed + (size_t)j * np;
      const unsigned char *g1 = g0 + np, *g2 = g1 + np, *g3 = g2 + np;
      const double *L = blk.lookup + 4 * (size_t)j;
      double *a = acc + 4 * (size_t)(j - j0);

      if(j + 4 * PREFETCH_SNPS + 4 <= j1)
      {
	 const unsigned char *gp = g0 + 4 * PREFETCH_SNPS * np;
	 for(unsigned int k = 0 ; k < 4 ; k++)
	    prefetch_tile(gp + k * np, b0, b1);
      }

      const __m256 L0 = _mm256_castpd_ps(_mm256_loadu_pd(L));
      const __m256 L1 = _mm256_castpd_ps(_mm256_loadu_pd(L + 4));
      const __m256 L2 = _mm256_castpd_ps(_mm256_loadu_pd(L + 8));
      const __m256 L3 = _mm256_castpd_ps(_mm256_loadu_pd(L + 12));
      __m256d a0 = _mm256_loadu_pd(a);
      __m256d a1 = _mm256_loadu_pd(a + 4);
      __m256d a2 = _mm256_loadu_pd(a + 8);
      __m256d a3 = _mm256_loadu_pd(a + 12);

      for(size_t b = b0 ; b < b1 ; b++)
      {
	 const __m256d xv = _mm256_loadu_pd(x + 4 * b);
	 a0 = _mm256_add_pd(a0, _mm256_mul_pd(BEDOPS_SELECT(L0, g0[b]), xv));
	 a1 = _mm256_add_pd(a1, _mm256_mul_pd(BEDOPS_SELECT(L1, g1[b]), xv));
	 a2 = _mm256_add_pd(a2, _mm256_mul_pd(BEDOPS_SELECT(L2, g2[b]), xv));
	 a3 = _mm256_add_pd(a3, _mm256_mul_pd(BEDOPS_SELECT(L3, g3[b]), xv));
      }

      _mm256_storeu_pd(a, a0);
      _mm256_storeu_pd(a + 4, a1);
      _mm256_storeu_pd(a + 8, a2);
      _mm256_storeu_pd(a + 12, a3);
   }

   for( ; j < j1 ; j++)
   {
      const unsigned char *g = blk.bed + (size_t)j * np;
      double *a = acc + 4 * (size_t)(j - j0);
      const __m256 L0 = _mm256_castpd_ps(
	 _mm256_loadu_pd(blk.lookup + 4 * (size_t)j));
      __m256d a0 = _mm256_loadu_pd(a);

      for(size_t b = b0 ; b < b1 ; b++)
      {
	 const __m256d xv = _mm256_loadu_pd(x + 4 * b);
	 a0 = _mm256_add_pd(a0, _mm256_mul_pd(BEDOPS_SELECT(L0, g[b]), xv));
      }

      _mm256_storeu_pd(a, a0);
   }
}

BEDOPS_AVX2
void axpy_tile_avx2(const PackedBlock& blk, size_t b0, size_t b1,
   const double *t, double *y)
{
   const unsigned int p = blk.nsnps;
   const size_t np = blk.np;
   unsigned int j = 0;

   for( ; j + 4 <= p ; j += 4)
   {
      const unsigned char *g0 = blk.bed + (size_t)j * np;
      const unsigned char *g1 = g0 + np, *g2 = g1 + np, *g3 = g2 + np;
      const double *L = blk.lookup + 4 * (size_t)j;

      if(j + 4 * PREFETCH_SNPS + 4 <= p)
      {
	 const unsigned char *gp = g0 + 4 * PREFETCH_SNPS * np;
	 for(unsigned int k = 0 ; k < 4 ; k++)
	    prefetch_tile(gp + k * np, b0, b1);
      }

      const __m256 W0 = _mm256_castpd_ps(_mm256_mul_pd(
	 _mm256_loadu_pd(L), _mm256_set1_pd(t[j])));
      const __m256 W1 = _mm256_castpd_ps(_mm256_mul_pd(
	 _mm256_loadu_pd(L + 4), _mm256_set1_pd(t[j + 1])));
      const __m256 W2 = _mm256_castpd_ps(_mm256_mul_pd(
	 _mm256_loadu_pd(L + 8), _mm256_set1_pd(t[j + 2])));
      const __m256 W3 = _mm256_castpd_ps(_mm256_mul_pd(
	 _mm256_loadu_pd(L + 12), _mm256_set1_pd(t[j + 3])));

      for(size_t b = b0 ; b < b1 ; b++)
      {
	 const __m256d v01 = _mm256_add_pd(
	    BEDOPS_SELECT(W0, g0[b]), BEDOPS_SELECT(W1, g1[b]));
	 const __m256d v23 = _mm256_add_pd(
	    BEDOPS_SELECT(W2, g2[b]), BEDOPS_SELECT(W3, g3[b]));
	 const __m256d yv = _mm256_loadu_pd(y + 4 * b);
	 _mm256_storeu_pd(y + 4 * b,
	    _mm256_add_pd(yv, _mm256_add_pd(v01, v23)));
      }
   }

   for( ; j < p ; j++)
   {
      const unsigned char *g = blk.bed + (size_t)j * np;
      const __m256 W0 = _mm256_castpd_ps(_mm256_mul_pd(
	 _mm256_loadu_pd(blk.lookup + 4 * (size_t)j),
	 _mm256_set1_pd(t[j])));

      for(size_t b = b0 ; b < b1 ; b++)
      {
	 const __m256d yv = _mm256_loadu_pd(y + 4 * b);
	 _mm256_storeu_pd(y + 4 * b,
	    _mm256_add_pd(yv, BEDOPS_SELECT(W0, g[b])));
      }
   }
}

bool detect_avx2()
{
   __builtin_cpu_init();
   return __builtin_cpu_supports("avx2") != 0;
}

const bool have_avx2 = detect_avx2();

#else

const bool have_avx2 = false;

#endif // BEDOPS_X86

////////////////////////////////////////////////////////////////////////////////
// NEON kernels (64-bit ARM)

#ifdef BEDOPS_NEON

// A NEON register holds two doubles, i.e., the values for the two genotypes
// in half of a packed byte. For one SNP, this is the table of those pairs
// for each of the 16 possible half-bytes.
struct PairTable {
   double v[16][2];

   inline void set(const double *W)
   {
      for(unsigned int c1 = 0 ; c1 < 4 ; c1++)
      {
	 for(unsigned int c0 = 0 ; c0 < 4 ; c0++)
	 {
	    v[c0 | (c1 << 2)][0] = W[c0];
	    v[c0 | (c1 << 2)][1] = W[c1];
	 }
      }
   }

   inline float64x2_t lo(unsigned int B) const { return vld1q_f64(v[B & 15]); }
   inline float64x2_t hi(unsigned int B) const { return vld1q_f64(v[B >> 4]); }
};

// Tiles shorter than this aren't worth setting up the tables for. The
// choice only depends on the data, never on the number of threads.
const size_t NEON_MIN_TILE = 32;

void dot_tile_neon(const PackedBlock& blk, unsigned int j0,
   unsigned int j1, size_t b0, size_t b1, const double *x, double *acc)
{
   const size_t np = blk.np;
   unsigned int j = j0;

   for( ; j + 4 <= j1 ; j += 4)
   {
      const unsigned char *g0 = blk.bed + (size_t)j * np;
      const unsigned char *g1 = g0 + np, *g2 = g1 + np, *g3 = g2 + np;
      const double *L = blk.lookup + 4 * (size_t)j;
      double *a = acc + 4 * (size_t)(j - j0);
      PairTable T0, T1, T2, T3;

      if(j + 4 * PREFETCH_SNPS + 4 <= j1)
      {
	 const unsigned char *gp = g0 + 4 * PREFETCH_SNPS * np;
	 for(unsigned int k = 0 ; k < 4 ; k++)
	    prefetch_tile(gp + k * np, b0, b1);
      }

      T0.set(L);
      T1.set(L + 4);
      T2.set(L + 8);
      T3.set(L + 12);
      float64x2_t a0l = vld1q_f64(a), a0h = vld1q_f64(a + 2);
      float64x2_t a1l = vld1q_f64(a + 4), a1h = vld1q_f64(a + 6);
      float64x2_t a2l = vld1q_f64(a + 8), a2h = vld1q_f64(a + 10);
      float64x2_t a3l = vld1q_f64(a + 12), a3h = vld1q_f64(a + 14);

      for(size_t b = b0 ; b < b1 ; b++)
      {
	 const float64x2_t xl = vld1q_f64(x + 4 * b);
	 const float64x2_t xh = vld1q_f64(x + 4 * b + 2);
	 const unsigned int B0 = g0[b], B1 = g1[b], B2 = g2[b], B3 = g3[b];
	 a0l = vfmaq_f64(a0l, T0.lo(B0), xl);
	 a0h = vfmaq_f64(a0h, T0.hi(B0), xh);
	 a1l = vfmaq_f64(a1l, T1.lo(B1), xl);
	 a1h = vfmaq_f64(a1h, T1.hi(B1), xh);
	 a2l = vfmaq_f64(a2l, T2.lo(B2), xl);
	 a2h = vfmaq_f64(a2h, T2.hi(B2), xh);
	 a3l = vfmaq_f64(a3l, T3.lo(B3), xl);
	 a3h = vfmaq_f64(a3h, T3.hi(B3), xh);
      }

      vst1q_f64(a, a0l);
      vst1q_f64(a + 2, a0h);
      vst1q_f64(a + 4, a1l);
      vst1q_f64(a + 6, a1h);
      vst1q_f64(a + 8, a2l);
      vst1q_f64(a + 10, a2h);
      vst1q_f64(a + 12, a3l);
      vst1q_f64(a + 14, a3h);
   }

   for( ; j < j1 ; j++)
   {
      const unsigned char *g = blk.bed + (size_t)j * np;
      double *a = acc + 4 * (size_t)(j - j0);
      PairTable T;
      T.set(blk.lookup + 4 * (size_t)j);
      float64x2_t al = vld1q_f64(a), ah = vld1q_f64(a + 2);

      for(size_t b = b0 ; b < b1 ; b++)
      {
	 const unsigned int B = g[b];
	 al = vfmaq_f64(al, T.lo(B), vld1q_f64(x + 4 * b));
	 ah = vfmaq_f64(ah, T.hi(B), vld1q_f64(x + 4 * b + 2));
      }

      vst1q_f64(a, al);
      vst1q_f64(a + 2, ah);
   }
}

// (the same additions, in the same order, as axpy_tile_generic, so the two
// give identical results)
void axpy_tile_neon(const PackedBlock& blk, size_t b0, size_t b1,
   const double *t, double *y)
{
   const unsigned int p = blk.nsnps;
   const size_t np = blk.np;
   unsigned int j = 0;

   for( ; j + 4 <= p ; j += 4)
   {
      const unsigned char *g0 = blk.bed + (size_t)j * np;
      const unsigned char *g1 = g0 + np, *g2 = g1 + np, *g3 = g2 + np;
      const double *L = blk.lookup + 4 * (size_t)j;
      double W0[4], W1[4], W2[4], W3[4];
      PairTable T0, T1, T2, T3;

      if(j + 4 * PREFETCH_SNPS + 4 <= p)
      {
	 const unsigned char *gp = g0 + 4 * PREFETCH_SNPS * np;
	 for(unsigned int k = 0 ; k < 4 ; k++)
	    prefetch_tile(gp + k * np, b0, b1);
      }

      for(unsigned int c = 0 ; c < 4 ; c++)
      {
	 W0[c] = L[c] * t[j];
	 W1[c] = L[4 + c] * t[j + 1];
	 W2[c] = L[8 + c] * t[j + 2];
	 W3[c] = L[12 + c] * t[j + 3];
      }
      T0.set(W0);
      T1.set(W1);
      T2.set(W2);
      T3.set(W3);

      for(size_t b = b0 ; b < b1 ; b++)
      {
	 const unsigned int B0 = g0[b], B1 = g1[b], B2 = g2[b], B3 = g3[b];
	 double *yb = y + 4 * b;
	 const float64x2_t vl = vaddq_f64(
	    vaddq_f64(T0.lo(B0), T1.lo(B1)), vaddq_f64(T2.lo(B2), T3.lo(B3)));
	 const float64x2_t vh = vaddq_f64(
	    vaddq_f64(T0.hi(B0), T1.hi(B1)), vaddq_f64(T2.hi(B2), T3.hi(B3)));
	 vst1q_f64(yb, vaddq_f64(vld1q_f64(yb), vl));
	 vst1q_f64(yb + 2, vaddq_f64(vld1q_f64(yb + 2), vh));
      }
   }

   for( ; j < p ; j++)
   {
      const unsigned char *g = blk.bed + (size_t)j * np;
      const double *L = blk.lookup + 4 * (size_t)j;
      double W[4];
      PairTable T;
      for(unsigned int c = 0 ; c < 4 ; c++)
	 W[c] = L[c] * t[j];
      T.set(W);

      for(size_t b = b0 ; b < b1 ; b++)
      {
	 const unsigned int B = g[b];
	 double *yb = y + 4 * b;
	 vst1q_f64(yb, vaddq_f64(vld1q_f64(yb), T.lo(B)));
	 vst1q_f64(yb + 2, vaddq_f64(vld1q_f64(yb + 2), T.hi(B)));
      }
   }
}

#endif // BEDOPS_NEON

inline void dot_tile(const PackedBlock& blk, unsigned int j0,
   unsigned int j1, size_t b0, size_t b1, const double *x, double *acc)
{
#ifdef BEDOPS_X86
   if(have_avx2)
   {
      dot_tile_avx2(blk, j0, j1, b0, b1, x, acc);
      return;
   }
#endif
#ifdef BEDOPS_NEON
   if(b1 - b0 >= NEON_MIN_TILE)
   {
      dot_tile_neon(blk, j0, j1, b0, b1, x, acc);
      return;
   }
#endif
   dot_tile_generic(blk, j0, j1, b0, b1, x, acc);
}

inline void axpy_tile(const PackedBlock& blk, size_t b0, size_t b1,
   const double *t, double *y)
{
#ifdef BEDOPS_X86
   if(have_avx2)
   {
      axpy_tile_avx2(blk, b0, b1, t, y);
      return;
   }
#endif
#ifdef BEDOPS_NEON
   if(b1 - b0 >= NEON_MIN_TILE)
   {
      axpy_tile_neon(blk, b0, b1, t, y);
      return;
   }
#endif
   axpy_tile_generic(blk, b0, b1, t, y);
}

} // namespace

const char* bed_kernel_name()
{
#ifdef BEDOPS_NEON
   return "NEON";
#else
   return have_avx2 ? "AVX2" : "generic";
#endif
}

// Y = X' [x_1, ..., x_k]
void bed_crossprod_multi(const PackedBlock& blk, const double *x, size_t ldx,
   unsigned int k, double *y, size_t ldy)
{
   const unsigned int p = blk.nsnps;
   const size_t nfull = blk.n / 4; // number of bytes with 4 samples in them
   const unsigned int rem = blk.n % 4;
   const long nchunks = (p + CROSSPROD_CHUNK - 1) / CROSSPROD_CHUNK;

   // One chunk of SNPs, which stays in cache while it is multiplied by each
   // of the vectors in turn
   const auto do_chunk = [&](long c)
   {
      const unsigned int j0 = (unsigned int)c * CROSSPROD_CHUNK;
      const unsigned int j1 = std::min(p, j0 + CROSSPROD_CHUNK);
      double acc[4 * CROSSPROD_CHUNK];

      for(unsigned int v = 0 ; v < k ; v++)
      {
	 const double *xv = x + v * ldx;
	 double *yv = y + v * ldy;
	 std::fill(acc, acc + 4 * (j1 - j0), 0.0);

	 for(size_t b0 = 0 ; b0 < nfull ; b0 += TILE_BYTES)
	    dot_tile(blk, j0, j1, b0, std::min(nfull, b0 + TILE_BYTES), xv,
	       acc);

	 for(unsigned int j = j0 ; j < j1 ; j++)
	 {
	    const double *a = acc + 4 * (size_t)(j - j0);
	    double s = (a[0] + a[1]) + (a[2] + a[3]);

	    // the samples in the final, partially filled, byte
	    if(rem > 0)
	    {
	       const unsigned int B = blk.bed[(size_t)j * blk.np + nfull];
	       const double *L = blk.lookup + 4 * (size_t)j;
	       for(unsigned int i = 0 ; i < rem ; i++)
		  s += L[(B >> (2 * i)) & 3] * xv[4 * nfull + i];
	    }

	    yv[j] = s;
	 }
      }
   };

   // (not an if() clause on the pragma: even then, entering the OpenMP
   // runtime costs about as much as a small block does)
   if((size_t)p * nfull * k >= PARALLEL_MIN_BYTES)
   {
      #pragma omp parallel for schedule(dynamic)
      for(long c = 0 ; c < nchunks ; c++)
	 do_chunk(c);
   }
   else
   {
      for(long c = 0 ; c < nchunks ; c++)
	 do_chunk(c);
   }
}

// y = X' x
void bed_crossprod(const PackedBlock& blk, const double *x, double *y)
{
   bed_crossprod_multi(blk, x, blk.n, 1, y, blk.nsnps);
}

// y += X x
void bed_prod_add(const PackedBlock& blk, const double *x, double *y)
{
   const unsigned int p = blk.nsnps;
   const size_t nfull = blk.n / 4;
   const unsigned int rem = blk.n % 4;

   if(nfull < PROD_BY_SNP_MAX_BYTES)
   {
      // Not many samples: each task computes the contribution of a fixed
      // chunk of SNPs into its own (cache-resident) vector, which are then
      // added up in a fixed order.
      const unsigned int chunk = std::max(PROD_CHUNK_MIN,
	 std::min(PROD_CHUNK_MAX, ((p / 32) + 3) & ~3U));
      const unsigned int round = chunk * PROD_ROUND;
      const size_t n4 = 4 * nfull;
      const long nsums = (n4 + 511) / 512;
      const size_t max_chunks = std::min((size_t)PROD_ROUND,
	 ((size_t)p + chunk - 1) / chunk);

      // (small workspaces live on the stack)
      double small[PROD_STACK_SIZE];
      std::unique_ptr<double[]> large;
      double *part = small;
      if(max_chunks * n4 > PROD_STACK_SIZE)
      {
	 large.reset(new double[max_chunks * n4]);
	 part = large.get();
      }

      for(unsigned int r0 = 0 ; r0 < p ; r0 += round)
      {
	 const unsigned int r1 = std::min(p, r0 + round);
	 const long nchunks = (r1 - r0 + chunk - 1) / chunk;

	 // the contribution of one chunk of SNPs
	 const auto do_chunk = [&](long c)
	 {
	    const unsigned int j0 = r0 + (unsigned int)c * chunk;
	    const unsigned int j1 = std::min(r1, j0 + chunk);
	    const PackedBlock sub = {
	       blk.bed + (size_t)j0 * blk.np, blk.np, blk.n, j1 - j0,
	       blk.lookup + 4 * (size_t)j0
	    };
	    double *yc = part + c * n4;
	    std::fill(yc, yc + n4, 0.0);
	    axpy_tile(sub, 0, nfull, x + j0, yc);
	 };

	 // adds up the chunks for one range of samples
	 const auto do_sum = [&](long k)
	 {
	    const size_t i0 = (size_t)k * 512;
	    const size_t i1 = std::min(n4, i0 + 512);
	    for(long c = 0 ; c < nchunks ; c++)
	    {
	       const double *yc = part + c * n4;
	       for(size_t i = i0 ; i < i1 ; i++)
		  y[i] += yc[i];
	    }
	 };

	 if((size_t)(r1 - r0) * nfull >= PARALLEL_MIN_BYTES)
	 {
	    #pragma omp parallel
	    {
	       #pragma omp for schedule(dynamic)
	       for(long c = 0 ; c < nchunks ; c++)
		  do_chunk(c);

	       #pragma omp for schedule(static)
	       for(long k = 0 ; k < nsums ; k++)
		  do_sum(k);
	    }
	 }
	 else
	 {
	    for(long c = 0 ; c < nchunks ; c++)
	       do_chunk(c);
	    for(long k = 0 ; k < nsums ; k++)
	       do_sum(k);
	 }
      }
   }
   else
   {
      // Many samples: each task owns a contiguous range of samples and
      // sweeps over all the SNPs, so that no two threads ever write to the
      // same element of y. The tile size doesn't affect the result.
      size_t tile = TILE_BYTES;
#ifdef _OPENMP
      const size_t nthreads = omp_get_max_threads();
      if(nthreads > 1)
	 tile = std::max(TILE_BYTES_MIN,
	    std::min(TILE_BYTES, nfull / (4 * nthreads)));
#endif
      const long ntiles = (nfull + tile - 1) / tile;

      const auto do_tile = [&](long k)
      {
	 const size_t b0 = (size_t)k * tile;
	 axpy_tile(blk, b0, std::min(nfull, b0 + tile), x, y);
      };

      if((size_t)p * nfull >= PARALLEL_MIN_BYTES)
      {
	 #pragma omp parallel for schedule(dynamic)
	 for(long k = 0 ; k < ntiles ; k++)
	    do_tile(k);
      }
      else
      {
	 for(long k = 0 ; k < ntiles ; k++)
	    do_tile(k);
      }
   }

   // the samples in the final, partially filled, byte
   if(rem > 0)
   {
      for(unsigned int j = 0 ; j < p ; j++)
      {
	 const unsigned int B = blk.bed[(size_t)j * blk.np + nfull];
	 const double *L = blk.lookup + 4 * (size_t)j;
	 for(unsigned int k = 0 ; k < rem ; k++)
	    y[4 * nfull + k] += L[(B >> (2 * k)) & 3] * x[j];
      }
   }
}

void bed_count(const unsigned char *bed, unsigned int n,
   unsigned int counts[4])
{
   const size_t nfull = n / 4;
   const unsigned int rem = n % 4;
   const uint64_t m = 0x5555555555555555ULL;
   unsigned int n1 = 0, n2 = 0, n3 = 0;
   size_t b = 0;

   // 32 genotypes at a time
   for( ; b + 8 <= nfull ; b += 8)
   {
      uint64_t w;
      std::memcpy(&w, bed + b, 8);
      const uint64_t lo = w & m, hi = (w >> 1) & m;
      n1 += __builtin_popcountll(lo & ~hi);
      n2 += __builtin_popcountll(hi & ~lo);
      n3 += __builtin_popcountll(lo & hi);
   }

   // remaining genotypes
   unsigned int tail[4] = {0, 0, 0, 0};
   for( ; b < nfull ; b++)
   {
      const unsigned int B = bed[b];
      tail[B & 3]++;
      tail[(B >> 2) & 3]++;
      tail[(B >> 4) & 3]++;
      tail[B >> 6]++;
   }

   if(rem > 0)
   {
      const unsigned int B = bed[nfull];
      for(unsigned int k = 0 ; k < rem ; k++)
	 tail[(B >> (2 * k)) & 3]++;
   }

   counts[1] = n1 + tail[1];
   counts[2] = n2 + tail[2];
   counts[3] = n3 + tail[3];
   counts[0] = n - counts[1] - counts[2] - counts[3];
}
