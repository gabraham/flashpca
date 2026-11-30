/*
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 3 of the License, or
 * (at your option) any later version.
 *
 * Copyright (C) 2026 Gad Abraham
 * All rights reserved.
 */

// Tests the products on packed genotypes (bedops.cpp) against a
// straightforward implementation in extended precision, over a range of
// numbers of samples and SNPs, and checks that the results don't depend on
// the number of threads.
//
// With arguments "n p reps", it instead times the kernels for n samples and
// p SNPs.

#include "bedops.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

struct Problem {
   unsigned int n, p;
   size_t np;
   std::vector<unsigned char> bed;
   std::vector<double> lookup, x, w;
   PackedBlock blk;

   Problem(unsigned int n_, unsigned int p_, unsigned int seed):
      n(n_), p(p_), np((n_ + 3) / 4), bed(np * p_), lookup(4 * (size_t)p_),
      x(n_), w(p_)
   {
      std::mt19937_64 rng(seed);
      std::normal_distribution<double> nd;
      for(size_t i = 0 ; i < bed.size() ; i++)
	 bed[i] = rng() & 0xff;
      for(size_t i = 0 ; i < lookup.size() ; i++)
	 lookup[i] = nd(rng);
      // missing genotypes are zero once the data are standardised
      for(unsigned int j = 0 ; j < p ; j++)
	 lookup[4 * (size_t)j + 1] = 0;
      for(unsigned int i = 0 ; i < n ; i++)
	 x[i] = nd(rng);
      for(unsigned int j = 0 ; j < p ; j++)
	 w[j] = nd(rng);
      blk.bed = bed.data();
      blk.np = np;
      blk.n = n;
      blk.nsnps = p;
      blk.lookup = lookup.data();
   }

   inline unsigned int code(unsigned int i, unsigned int j) const
   {
      return (bed[(size_t)j * np + i / 4] >> (2 * (i % 4))) & 3;
   }

   inline double value(unsigned int i, unsigned int j) const
   {
      return lookup[4 * (size_t)j + code(i, j)];
   }
};

int max_threads()
{
#ifdef _OPENMP
   return omp_get_max_threads();
#else
   return 1;
#endif
}

void set_threads(int n)
{
#ifdef _OPENMP
   omp_set_num_threads(n);
#else
   (void)n;
#endif
}

// The rounding error of a sum of m terms, relative to the sum of their
// absolute values, is at most about m times the machine epsilon whatever the
// order of summation, so that is what is allowed. A real mistake (a sample
// or a SNP left out, the wrong table entry) is many orders of magnitude
// larger than that.
double tolerance(unsigned int nterms)
{
   return 2.2204460492503131e-16 * (nterms + 8);
}

bool test_one(unsigned int n, unsigned int p, int nthreads)
{
   const Problem pr(n, p, 1000003 * n + p);
   bool ok = true;

   // genotype counts
   for(unsigned int j = 0 ; j < p ; j += 1 + p / 50)
   {
      unsigned int counts[4], ref[4] = {0, 0, 0, 0};
      bed_count(pr.bed.data() + (size_t)j * pr.np, n, counts);
      for(unsigned int i = 0 ; i < n ; i++)
	 ref[pr.code(i, j)]++;
      if(memcmp(counts, ref, sizeof(ref)) != 0)
      {
	 printf("FAIL n=%u p=%u: genotype counts of SNP %u\n", n, p, j);
	 ok = false;
      }
   }

   // y = X' x
   std::vector<double> t(p);
   bed_crossprod(pr.blk, pr.x.data(), t.data());
   double worst = 0;
   for(unsigned int j = 0 ; j < p ; j++)
   {
      long double s = 0, sabs = 0;
      for(unsigned int i = 0 ; i < n ; i++)
      {
	 const long double v = (long double)pr.value(i, j) * pr.x[i];
	 s += v;
	 sabs += fabsl(v);
      }
      if(sabs > 0)
	 worst = std::max(worst, (double)(fabsl(s - t[j]) / sabs));
      else if(t[j] != 0)
	 worst = 1;
   }
   if(!(worst <= tolerance(n)))
   {
      printf("FAIL n=%u p=%u: crossprod, relative error %.3g\n", n, p, worst);
      ok = false;
   }

   // y += X w, starting from a non-zero y
   std::vector<double> y(n), y0(n);
   for(unsigned int i = 0 ; i < n ; i++)
      y0[i] = y[i] = 0.25 * i - 3;
   bed_prod_add(pr.blk, pr.w.data(), y.data());
   worst = 0;
   for(unsigned int i = 0 ; i < n ; i++)
   {
      long double s = y0[i], sabs = fabsl((long double)y0[i]);
      for(unsigned int j = 0 ; j < p ; j++)
      {
	 const long double v = (long double)pr.value(i, j) * pr.w[j];
	 s += v;
	 sabs += fabsl(v);
      }
      if(sabs > 0)
	 worst = std::max(worst, (double)(fabsl(s - y[i]) / sabs));
   }
   if(!(worst <= tolerance(p)))
   {
      printf("FAIL n=%u p=%u: prod, relative error %.3g\n", n, p, worst);
      ok = false;
   }

   // Several vectors at once must give exactly the same as one at a time,
   // also when the columns aren't stored contiguously
   {
      const unsigned int k = 1 + (n + p) % 4;
      const size_t ldx = n + 3, ldy = p + 5;
      std::vector<double> xs(ldx * k, -7.0), ys(ldy * k, -7.0), yref(p);
      for(unsigned int c = 0 ; c < k ; c++)
	 for(unsigned int i = 0 ; i < n ; i++)
	    xs[c * ldx + i] = pr.x[i] * (c + 1) + 0.5 * c;
      bed_crossprod_multi(pr.blk, xs.data(), ldx, k, ys.data(), ldy);
      for(unsigned int c = 0 ; c < k ; c++)
      {
	 bed_crossprod(pr.blk, xs.data() + c * ldx, yref.data());
	 if(memcmp(yref.data(), ys.data() + c * ldy, p * sizeof(double)) != 0)
	 {
	    printf("FAIL n=%u p=%u: crossprod of %u vectors, column %u\n",
	       n, p, k, c);
	    ok = false;
	 }
	 // nothing written past the end of the column
	 for(size_t i = p ; i < ldy ; i++)
	    if(ys[c * ldy + i] != -7.0)
	       ok = false;
      }
   }

   // The results must be bit-for-bit the same for any number of threads
   const int threads[] = { 1, 2, 3, nthreads };
   for(int k = 0 ; k < 4 ; k++)
   {
      if(threads[k] > nthreads)
	 continue;
      set_threads(threads[k]);
      std::vector<double> t2(p), y2(y0);
      bed_crossprod(pr.blk, pr.x.data(), t2.data());
      bed_prod_add(pr.blk, pr.w.data(), y2.data());
      if(memcmp(t.data(), t2.data(), p * sizeof(double)) != 0
	 || memcmp(y.data(), y2.data(), n * sizeof(double)) != 0)
      {
	 printf("FAIL n=%u p=%u: results differ with %d threads\n",
	    n, p, threads[k]);
	 ok = false;
      }
   }
   set_threads(nthreads);

   return ok;
}

double now()
{
   return std::chrono::duration<double>(
      std::chrono::steady_clock::now().time_since_epoch()).count();
}

int benchmark(unsigned int n, unsigned int p, int reps)
{
   const Problem pr(n, p, 42);
   std::vector<double> t(p), y(n, 0.0);
   double best1 = 1e30, best2 = 1e30;
   for(int r = 0 ; r < reps ; r++)
   {
      const double t0 = now();
      bed_crossprod(pr.blk, pr.x.data(), t.data());
      const double t1 = now();
      bed_prod_add(pr.blk, t.data(), y.data());
      const double t2 = now();
      best1 = std::min(best1, t1 - t0);
      best2 = std::min(best2, t2 - t1);
   }
   const double g = (double)n * p;
   printf("%s kernel, n=%u p=%u, %d threads: crossprod %.3f ns/genotype, "
      "prod %.3f ns/genotype\n", bed_kernel_name(), n, p, max_threads(),
      best1 / g * 1e9, best2 / g * 1e9);
   return 0;
}

} // namespace

int main(int argc, char **argv)
{
   if(argc == 4)
      return benchmark(atoi(argv[1]), atoi(argv[2]), atoi(argv[3]));

   // Around multiples of 4 samples (a whole byte), of the 4 SNPs handled at
   // a time, and of the chunk and tile sizes used in bedops.cpp, and large
   // enough for both ways of parallelising the products to be used
   const unsigned int ns[] = { 1, 2, 3, 4, 5, 7, 8, 31, 32, 33, 40, 257, 957,
      1023, 4097, 40001 };
   const unsigned int ps[] = { 1, 3, 4, 5, 31, 32, 33, 63, 64, 65, 300, 1100,
      9000 };
   const int nthreads = max_threads();

   int ntests = 0, nfailed = 0;
   for(size_t a = 0 ; a < sizeof(ns) / sizeof(ns[0]) ; a++)
   {
      for(size_t b = 0 ; b < sizeof(ps) / sizeof(ps[0]) ; b++)
      {
	 ntests++;
	 if(!test_one(ns[a], ps[b], nthreads))
	    nfailed++;
      }
   }

   printf("test_bedops (%s kernel, up to %d threads): %d problems, %d failed\n",
      bed_kernel_name(), nthreads, ntests, nfailed);
   return nfailed == 0 ? 0 : 1;
}
