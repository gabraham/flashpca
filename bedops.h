/*
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 3 of the License, or
 * (at your option) any later version.
 *
 * Copyright (C) 2014-2026 Gad Abraham
 * All rights reserved.
 */

#pragma once

#include <cstddef>

// Matrix products computed directly on packed (2 bits per genotype) PLINK
// bed data, without unpacking the genotypes into a matrix of doubles.
//
// A block is a set of contiguous SNPs in PLINK SNP-major format, each SNP
// taking up np = ceil(n / 4) bytes. The implied n by nsnps matrix X of
// standardised genotypes is defined through a 4-entry lookup table per SNP,
//
//    X(i, j) = lookup[4 * j + g(i, j)],
//
// where g(i, j) is the 2-bit PLINK code (0..3) of sample i at SNP j.
struct PackedBlock {
   const unsigned char *bed; // nsnps * np bytes of packed genotypes
   size_t np;		     // number of bytes per SNP
   unsigned int n;	     // number of samples
   unsigned int nsnps;	     // number of SNPs in the block
   const double *lookup;     // 4 * nsnps standardised genotype values
};

// y = X' x, where x has n elements and y has nsnps elements
void bed_crossprod(const PackedBlock& blk, const double *x, double *y);

// Y = X' [x_1, ..., x_k]: the same as calling bed_crossprod for each of the k
// vectors (and giving exactly the same values), but going through the
// genotypes once, a chunk of SNPs at a time, rather than k times. Column c of
// the input starts at x + c * ldx and has n elements; column c of the output
// starts at y + c * ldy and has nsnps elements.
void bed_crossprod_multi(const PackedBlock& blk, const double *x, size_t ldx,
   unsigned int k, double *y, size_t ldy);

// y += X x, where x has nsnps elements and y has n elements
void bed_prod_add(const PackedBlock& blk, const double *x, double *y);

// Counts the number of times each of the 4 PLINK codes occurs for one SNP
// (the padding bits in the final byte are ignored)
void bed_count(const unsigned char *bed, unsigned int n,
   unsigned int counts[4]);

// Name of the kernel implementation selected at runtime
const char* bed_kernel_name();
