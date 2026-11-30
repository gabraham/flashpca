/*
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 3 of the License, or
 * (at your option) any later version.
 *
 * Copyright (C) 2014 Gad Abraham
 * All rights reserved.
 */

#pragma once

#include <iostream>
#include <fstream>
#include <vector>
#include <algorithm>

#include <Eigen/Core>
#include <Eigen/Dense>
#include <Eigen/Eigen>

#include "util.h"
#include "bedops.h"

#define PACK_DENSITY 4
#define PLINK_NA 3

#define PHENO_BINARY_12 0
#define PHENO_CONTINUOUS 1

#define PLINK_PHENO_MISSING -9

// The BED file magic numbers
#define PLINK_OFFSET 3

#define COVAR_ACTION_TRAIN_TEST 0
#define COVAR_ACTION_TRAIN_ONLY 1

#define COVAR_ACTION_TRAIN_TEST_STR "traintest"
#define COVAR_ACTION_TRAIN_ONLY_STR "train"

/* 3 is 11 in binary, we need a 2 bit mask for each of the 4 positions */
#define MASK0 3	  /* 3 << 2 * 0 */
#define MASK1 12  /* 3 << 2 * 1 */
#define MASK2 48  /* 3 << 2 * 2 */
#define MASK3 192 /* 3 << 2 * 3 */

#define BUFSIZE 100
#define DATA_MODE_TRAIN 1
#define DATA_MODE_TEST 2

using namespace Eigen;

class NamedMatrixWrapper {
   public:
      MatrixXd X;
      std::vector<std::string> rownames;
      std::vector<std::string> colnames;
};

class Data {
   public:
      
      MatrixXd X, Y;
      MatrixXd X_meansd;

      // Sum of squares of the standardised genotypes for each SNP, available
      // once the SNP has been read
      VectorXd X_sumsq;

      unsigned int N, p, K;
      unsigned long long len, np;
      unsigned int nsnps;
      const char *geno_filename;
      bool verbose;
      std::vector<std::string> fam_ids;
      std::vector<std::string> indiv_ids;
      std::vector<std::string> snp_ids;
      std::vector<unsigned long long> bp;
      std::vector<std::string> ref_alleles;
      std::vector<std::string> alt_alleles;
      bool use_preloaded_maf;
      int stand_method_x;
      
      Data();
      ~Data();
      void prepare();
      void read_bed(bool transpose);
      void read_snp_block(unsigned int start_idx, unsigned int stop_idx,
	 bool transpose, bool resize);

      // Reads a contiguous block of SNPs [start_idx, stop_idx] in their
      // packed PLINK representation (2 bits per genotype), without
      // unpacking them into X.
      void read_packed_block(unsigned int start_idx, unsigned int stop_idx);

      // The block that was most recently read by read_packed_block
      PackedBlock packed_block() const;

      // Uses genotypes that are already in memory, in the packed PLINK
      // representation (ceil(N / 4) bytes per SNP), instead of a bed file.
      // Takes over the contents of bed. All of the SNPs then form a single
      // block.
      void set_packed(std::vector<unsigned char>& bed, unsigned int nsamples,
	 unsigned int nsnps_);

      // Whether the genotypes were supplied with set_packed
      bool in_memory;

      // Whether prepare() may memory-map the bed file, so that blocks of
      // packed genotypes are used in place rather than being copied into a
      // buffer each time they are read (the default, where the operating
      // system supports it; it can also be turned off by setting the
      // environment variable FLASHPCA_NO_MMAP)
      bool use_mmap;
      void get_size();
      void read_pheno(const char *filename, unsigned int firstcol);
      void read_plink_bim(const char *filename);
      void read_plink_fam(const char *filename);

      std::string tolower(const std::string& v);

   private:
      unsigned char *tmp, *tmp2;
      std::ifstream in;
      double* avg;
      //VectorXd tmpx;
      bool* visited;

      // the standardised values for the 3 genotypes + NA, for each SNP
      ArrayXXd scaled_geno_lookup;

      // the packed genotypes for the block of SNPs [packed_start,
      // packed_stop]: packed_ptr points either into the memory-mapped bed
      // file or to the buffer
      std::vector<unsigned char> packed;
      const unsigned char *packed_ptr;
      unsigned int packed_start, packed_stop;
      bool packed_loaded;

      // the memory-mapped bed file, if any
      void *mapped;
      size_t mapped_len;

      // file descriptor for reading the bed file in parallel, where supported
      int fd;

      bool read_bytes(unsigned char *buf, unsigned long long offset,
	 size_t len);

      void allocate_snp_stats();
      void check_stand_method();
      void snp_stats(unsigned int k, const unsigned char *bed);
};

// Packs an n by p matrix (column-major) of allele dosages {0, 1, 2}, with NaN
// for missing genotypes, into the PLINK representation, with the dosage being
// the number of copies of the first allele (2 -> 00, 1 -> 10, 0 -> 11, missing
// -> 01). Returns false if the matrix has any other values.
bool pack_dosages(const double *X, unsigned int n, unsigned int p,
   std::vector<unsigned char>& bed);

NamedMatrixWrapper read_MAF(
   const char *filename, std::vector<std::string> &snp_ids, 
	 unsigned int nrows=-1, bool verbose=false);

NamedMatrixWrapper read_text(
   const char *filename, unsigned int firstcol,
   unsigned int nrows=-1, unsigned int skip=0, bool verbose=false);

void decode_plink(unsigned char * __restrict__ out,
   const unsigned char * __restrict__ in,
   const unsigned int n);

