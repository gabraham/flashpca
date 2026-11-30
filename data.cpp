/*
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 3 of the License, or
 * (at your option) any later version.
 *
 * Copyright (C) 2014-2016 Gad Abraham
 * All rights reserved.
 */


#include "data.h"

#if defined(__unix__) || (defined(__APPLE__) && defined(__MACH__))
#define FLASHPCA_HAVE_PREAD 1
#include <fcntl.h>
#include <unistd.h>
#include <sys/mman.h>
#endif

#include <cstdint>
#include <cstdlib>

#ifdef _OPENMP
#include <omp.h>
#endif

// The bed file is read using at most this many threads, and only for reads
// of at least this size
#define MAX_READ_THREADS 4
#define MIN_PARALLEL_READ_BYTES (8 * 1024 * 1024)
#define MIN_PARALLEL_STATS_BYTES (1024 * 1024)
#define MAX_STREAM_READ_BYTES (256 * 1024 * 1024)
#define MIN_PARALLEL_PACK_SIZE (1024 * 1024)

Data::Data()
{
   N = 0;
   p = 0;
   K = 0;
   nsnps = 0;
   visited = NULL;
   tmp = NULL;
   tmp2 = NULL;
   avg = NULL;
   verbose = false;
   use_preloaded_maf = false;
   packed_start = 0;
   packed_stop = 0;
   packed_loaded = false;
   packed_ptr = NULL;
   in_memory = false;
   use_mmap = true;
   mapped = NULL;
   mapped_len = 0;
   fd = -1;
}

Data::~Data()
{
#ifdef FLASHPCA_HAVE_PREAD
   if(mapped)
      munmap(mapped, mapped_len);
   if(fd >= 0)
      close(fd);
#endif
   if(visited)
      delete[] visited;
   if(tmp)
      delete[] tmp;
   if(tmp2)
      delete[] tmp2;
   if(avg)
      delete[] avg;
   in.close();
}

/* 
 *                   plink BED           sparsnp
 * minor homozyous:  00 => numeric 0     10 => numeric 2
 * heterozygous:     10 => numeric 2     01 => numeric 1
 * major homozygous: 11 => numeric 3     00 => numeric 0
 * missing:          01 => numeric 1     11 => numeric 3
 *
 *
 * http://pngu.mgh.harvard.edu/~purcell/plink/binary.shtml says,
 * The bytes in plink are read backwards HGFEDCBA, not GHEFCDAB, but we read
 * them forwards as a character (a proper byte)
 *
 * By default, plink usage dosage of the *major* allele, since allele A1 is
 * usually the minor allele and the code "1" refers to the second allele A2,
 * so that "11" is A2/A2 or major/major.
 *
 * We always use minor allele dosage, to be consistent with the output from
 * plink --recodeA which used minor allele dosage by default.
 *
 * out: array of genotypes
 * in: array of packed genotypes (bytes)
 * n: number of bytes in input
 * 
 */
void decode_plink(unsigned char * __restrict__ out,
   const unsigned char * __restrict__ in,
   const unsigned int n)
{
   unsigned int i, k;
   unsigned char tmp, geno1, geno2, geno3, geno4;
   unsigned int a1, a2;

   for(i = 0 ; i < n ; i++)
   {
      tmp = in[i];
      k = PACK_DENSITY * i;

      /* geno is interpreted as a char, however a1 and a2 are bits for allele 1 and
       * allele 2. The final genotype is the sum of the alleles, except for 01
       * which denotes missing.
       */

      geno1 = (tmp & MASK0);
      if(geno1 == 1)
	 out[k] = 3;
      else
      {
	 a1 = !(geno1 & 1);
	 a2 = !(geno1 >> 1);
	 out[k] = a1 + a2;
      }
      k++;

      geno2 = (tmp & MASK1) >> 2;
      if(geno2 == 1)
	 out[k] = 3;
      else
      {
	 a1 = !(geno2 & 1);
	 a2 = !(geno2 >> 1);
	 out[k] = a1 + a2;
      }
      k++;

      geno3 = (tmp & MASK2) >> 4;
      if(geno3 == 1)
	 out[k] = 3;
      else
      {
	 a1 = !(geno3 & 1);
	 a2 = !(geno3 >> 1);
	 out[k] = a1 + a2;
      }
      k++;

      geno4 = (tmp & MASK3) >> 6;
      if(geno4 == 1)
	 out[k] = 3;
      else
      {
	 a1 = !(geno4 & 1);
	 a2 = !(geno4 >> 1);
	 out[k] = a1 + a2;
      }
   }
}

void decode_plink_simple(unsigned char * __restrict__ out,
   const unsigned char * __restrict__ in,
   const unsigned int n)
{
   unsigned int i, k;

   for(i = 0 ; i < n ; i++)
   {
      k = PACK_DENSITY * i;

      /* geno is interpreted as a char, however a1 and a2 are bits for allele 1 and
       * allele 2. The final genotype is the sum of the alleles, except for 01
       * which denotes missing.
       */

      out[k] =   (in[i] & MASK0);
      out[k+1] = (in[i] & MASK1) >> 2;
      out[k+2] = (in[i] & MASK2) >> 4;
      out[k+3] = (in[i] & MASK3) >> 6;
   }
}

void Data::get_size()
{
   verbose && STDOUT << timestamp() << "Analyzing BED file '" 
      << geno_filename << "'";
   std::ifstream in(geno_filename, std::ios::in | std::ios::binary);

   if(!in)
   {
      std::string err = std::string("[Data::read_bed] Error reading file ")
	  + geno_filename + ", error " + strerror(errno);
      throw std::runtime_error(err);
   }

   in.seekg(0, std::ifstream::end);

   // file size in bytes, ignoring first 3 bytes (2byte magic number + 1byte mode)
   len = (unsigned long long)in.tellg() - 3;

   // size of packed data, in bytes, per SNP
   np = (unsigned long long)ceil((double)N / PACK_DENSITY);
   nsnps = (unsigned int)(len / np);
   in.seekg(3, std::ifstream::beg);
   in.close();

   verbose && STDOUT << ", found " << (len + 3) << " bytes, "
      << nsnps << " SNPs" << std::endl;
}

// Prepare input stream etc before reading in SNP blocks
void Data::prepare()
{
   in.open(geno_filename, std::ios::in | std::ios::binary);
   in.seekg(3, std::ifstream::beg);

   if(!in)
   {
      std::string err = std::string("[Data::read_bed] Error reading file ")
	 + geno_filename;
      throw std::runtime_error(err);
   }

#ifdef FLASHPCA_HAVE_PREAD
   fd = open(geno_filename, O_RDONLY);

   // Map the file into memory if we can, so that the packed genotypes are
   // used straight from the operating system's cache. Otherwise each block
   // is read into a buffer (see read_packed_block).
   if(fd >= 0 && use_mmap && getenv("FLASHPCA_NO_MMAP") == NULL
      && len + 3 <= (unsigned long long)SIZE_MAX)
   {
      void *m = mmap(NULL, (size_t)(len + 3), PROT_READ, MAP_PRIVATE, fd, 0);
      if(m != MAP_FAILED)
      {
	 mapped = m;
	 mapped_len = (size_t)(len + 3);
      }
   }
   verbose && STDOUT << timestamp() << "BED file is "
      << (mapped ? "memory-mapped" : "read into a buffer") << std::endl;
#endif

   tmp = new unsigned char[np];

   // Allocate more than the sample size since data must take up whole bytes
   tmp2 = new unsigned char[np * PACK_DENSITY];

   allocate_snp_stats();

   verbose && STDOUT << timestamp() << "Detected BED file: "
      << geno_filename << " with " << (len + 3)
      << " bytes, " << N << " samples, " << nsnps 
      << " SNPs." << std::endl;
}

void Data::check_stand_method()
{
   if(!use_preloaded_maf && stand_method_x != STANDARDISE_BINOM
      && stand_method_x != STANDARDISE_BINOM2)
   {
      std::string err = std::string("unknown standardisation method: ")
	 + std::to_string(stand_method_x);
      throw std::runtime_error(err);
   }
}

// Computes the mean and standard deviation of SNP k from its packed
// genotypes (unless they've been preloaded), and from them the standardised
// value of each of the 4 possible PLINK genotype codes.
//
// Assumes that check_stand_method() has been called.
void Data::snp_stats(unsigned int k, const unsigned char *bed)
{
   // The PLINK codes are (see decode_plink)
   //    0: minor homozygous, dosage 2
   //    1: missing
   //    2: heterozygous, dosage 1
   //    3: major homozygous, dosage 0
   unsigned int counts[4];
   bed_count(bed, N, counts);

   double snp_avg, sd;

   if(!use_preloaded_maf)
   {
      // Compute average per SNP, excluding missing values
      const unsigned int ngood = N - counts[1];
      snp_avg = (double)(counts[2] + 2ULL * counts[0]);
      snp_avg /= ngood;

      const double P = snp_avg / 2.0;
      if(stand_method_x == STANDARDISE_BINOM)
	 sd = sqrt(P * (1 - P));
      else
	 sd = sqrt(2.0 * P * (1 - P));

      X_meansd(k, 0) = snp_avg;
      X_meansd(k, 1) = sd;

      // SNPs with no observed genotypes can't be standardised
      if(ngood == 0)
	 sd = 0;
   }
   else
   {
      snp_avg = X_meansd(k, 0);
      sd = X_meansd(k, 1);
   }

   // scaled genotyped initialised to zero
   if(sd > VAR_TOL)
   {
      // Note thet scaled values for the genotypes are stored based on
      // the PLINK indexing rather than the actual dosage indexing,
      // which lets us later just read the PLINK data and not have to
      // convert the dosages.
      //
      // plink '3' -> actual dosage '0'
      // plink '2' -> actual dosage '1'
      // plink '0' -> actual dosage '2'
      // plink '1' -> actual dosage '3' (NA)
      const double g0 = (2 - snp_avg) / sd;
      const double g2 = (1 - snp_avg) / sd;
      const double g3 = (0 - snp_avg) / sd;
      scaled_geno_lookup(3, k) = g3;
      scaled_geno_lookup(2, k) = g2;
      scaled_geno_lookup(0, k) = g0;
      scaled_geno_lookup(1, k) = 0; // impute to average

      X_sumsq(k) = counts[0] * (g0 * g0) + counts[2] * (g2 * g2)
	 + counts[3] * (g3 * g3);
   }
   visited[k] = true;
}

// Reads len bytes of the bed file, starting at offset, into buf. Where
// possible this is done with a few threads, since for large files that are
// re-read in every iteration, copying the data out of the operating system's
// cache takes a similar amount of time to the computation itself.
bool Data::read_bytes(unsigned char *buf, unsigned long long offset,
   size_t len)
{
#ifdef FLASHPCA_HAVE_PREAD
   if(fd >= 0)
   {
      // Split large reads into a few contiguous pieces, one per thread
      long npieces = 1;
#ifdef _OPENMP
      if(len >= MIN_PARALLEL_READ_BYTES)
	 npieces = std::min(omp_get_max_threads(), MAX_READ_THREADS);
#endif
      const size_t piece = (len + npieces - 1) / npieces;
      bool ok = true;

      const auto read_piece = [&](long c) -> bool
      {
	 size_t pos = std::min(len, (size_t)c * piece);
	 size_t left = std::min(piece, len - pos);
	 while(left > 0)
	 {
	    const ssize_t r = pread(fd, buf + pos, left, offset + pos);
	    if(r <= 0)
	       return false;
	    pos += r;
	    left -= r;
	 }
	 return true;
      };

      if(npieces == 1)
	 return read_piece(0);

      // The team isn't made smaller using num_threads(), since changing the
      // number of threads from one parallel region to the next is slow
      #pragma omp parallel for schedule(static, 1) reduction(&&: ok)
      for(long c = 0 ; c < npieces ; c++)
	 ok = read_piece(c) && ok;
      return ok;
   }
#endif

   // Some C++ runtimes (e.g., on Windows) fail to read more than 2GB in one
   // call
   in.clear();
   in.seekg(offset);
   size_t pos = 0;
   while(pos < len && in)
   {
      const size_t m = std::min(len - pos, (size_t)MAX_STREAM_READ_BYTES);
      in.read((char*)buf + pos, m);
      pos += m;
   }
   return !in.fail();
}

// Reads a _contiguous_ block of SNPs [start, stop] at a time, in the packed
// PLINK representation. The genotypes aren't unpacked; packed_block()
// describes the standardised genotypes implicitly, through a 4-entry table
// of standardised values for each SNP (see bedops.h).
void Data::read_packed_block(unsigned int start_idx, unsigned int stop_idx)
{
   // The block is already in memory (e.g., there's only one block)
   if(packed_loaded && packed_start == start_idx && packed_stop == stop_idx)
      return;

   check_stand_method();

   const unsigned int actual_block_size = stop_idx - start_idx + 1;
   const size_t len = (size_t)np * actual_block_size;

   if(in_memory)
   {
      // (set_packed has all of the SNPs, as one block)
      if(start_idx != 0 || stop_idx != nsnps - 1)
	 throw std::runtime_error(std::string("[Data::read_packed_block] ")
	    + "genotypes in memory can only be read as a single block");
      packed_ptr = packed.data();
   }
   else if(mapped)
   {
      // Nothing to copy: the block is a window of the mapped file. Tell the
      // operating system that we're about to read all of it.
      packed_ptr = (const unsigned char*)mapped + 3 + np * start_idx;
#if defined(FLASHPCA_HAVE_PREAD) && defined(MADV_WILLNEED)
      // (only the first time, when the SNPs haven't been seen yet)
      if(!visited[start_idx] || !visited[stop_idx])
      {
	 const size_t page = (size_t)sysconf(_SC_PAGESIZE);
	 const size_t offset = (size_t)(3 + np * start_idx);
	 const size_t first = offset / page * page;
	 madvise((char*)mapped + first, offset - first + len, MADV_WILLNEED);
      }
#endif
   }
   else
   {
      packed_loaded = false;
      if(packed.size() < len)
	 packed.resize(len);
      packed_ptr = packed.data();

      if(!read_bytes(packed.data(), 3 + np * start_idx, len))
      {
	 std::string err
	    = std::string("[Data::read_packed_block] Error reading ")
	    + "SNPs " + std::to_string(start_idx) + " to "
	    + std::to_string(stop_idx) + " from file " + geno_filename;
	 throw std::runtime_error(err);
      }
   }

   packed_start = start_idx;
   packed_stop = stop_idx;
   packed_loaded = true;

   // The first time we see each SNP, compute its mean/sd. Blocks are usually
   // read many times, so don't start a team of threads unless there is
   // something to do and enough of it.
   const unsigned char *bed = packed_ptr;
   bool todo = false;
   for(unsigned int k = start_idx ; k <= stop_idx && !todo ; k++)
      todo = !visited[k];
   if(!todo)
      return;

   const bool par = len >= MIN_PARALLEL_STATS_BYTES;
   #pragma omp parallel for schedule(static) if(par)
   for(long j = 0 ; j < (long)actual_block_size ; j++)
   {
      const unsigned int k = start_idx + j;
      if(!visited[k])
	 snp_stats(k, bed + (size_t)j * np);
   }
}

void Data::allocate_snp_stats()
{
   avg = new double[nsnps]();
   visited = new bool[nsnps]();
   X_meansd = MatrixXd::Zero(nsnps, 2); // TODO: duplication here with avg
   X_sumsq = VectorXd::Zero(nsnps);

   scaled_geno_lookup = ArrayXXd::Zero(4, nsnps);
}

void Data::set_packed(std::vector<unsigned char>& bed, unsigned int nsamples,
   unsigned int nsnps_)
{
   N = nsamples;
   nsnps = nsnps_;
   np = ((unsigned long long)N + PACK_DENSITY - 1) / PACK_DENSITY;
   len = np * nsnps;

   if(N == 0 || nsnps == 0 || bed.size() != len)
      throw std::runtime_error(
	 "[Data::set_packed] the genotypes are not of the expected size");

   packed.swap(bed);
   in_memory = true;
   packed_loaded = false;
   allocate_snp_stats();
   read_packed_block(0, nsnps - 1);
}

bool pack_dosages(const double *X, unsigned int n, unsigned int p,
   std::vector<unsigned char>& bed)
{
   const size_t np = ((size_t)n + PACK_DENSITY - 1) / PACK_DENSITY;
   bed.assign(np * p, 0);
   bool ok = true;

   const bool par = (size_t)n * p >= MIN_PARALLEL_PACK_SIZE;
   #pragma omp parallel for schedule(static) reduction(&&: ok) if(par)
   for(long j = 0 ; j < (long)p ; j++)
   {
      const double *x = X + (size_t)j * n;
      unsigned char *b = bed.data() + (size_t)j * np;
      for(unsigned int i = 0 ; i < n ; i++)
      {
	 const double v = x[i];
	 unsigned int code;
	 if(v == 2)
	    code = 0;
	 else if(v == 1)
	    code = 2;
	 else if(v == 0)
	    code = 3;
	 else if(std::isnan(v))
	    code = 1;
	 else
	 {
	    ok = false;
	    break;
	 }
	 b[i / PACK_DENSITY] |= code << (2 * (i % PACK_DENSITY));
      }
   }

   return ok;
}

PackedBlock Data::packed_block() const
{
   PackedBlock blk;
   blk.bed = packed_ptr;
   blk.np = np;
   blk.n = N;
   blk.nsnps = packed_loaded ? packed_stop - packed_start + 1 : 0;
   blk.lookup = scaled_geno_lookup.data() + 4 * (size_t)packed_start;
   return blk;
}

// Reads a _contiguous_ block of SNPs [start, stop] at a time.
// The block will contain standardised genotypes already, no need to
// standardise them again.
//
// If resize is false, then the calling code is responsible for ensuring that
// X is handled accordingly with the block size (X may be bigger than the
// block).
void Data::read_snp_block(unsigned int start_idx, unsigned int stop_idx,
   bool transpose, bool resize)
{
   check_stand_method();
   in.seekg(3 + np * start_idx);

   unsigned int actual_block_size = stop_idx - start_idx + 1;

   // Resize matrix, e.g., with final block that may be smaller than
   // $blocksize$
   if(transpose)
   {
      if(X.rows() == 0 || (resize && X.rows() != actual_block_size))
      {
         verbose && STDOUT << timestamp()
	    << "Reallocating memory: " << X.rows() << " -> " <<
	    actual_block_size << std::endl;
         if(X.rows() > actual_block_size)
	 {
            X = MatrixXd(actual_block_size, N);
	 }
      }
   }
   else if(X.cols() == 0 || (resize && X.cols() != actual_block_size))
   {
      verbose && STDOUT << timestamp()
	 << "Reallocating memory: " << X.cols() << " -> " <<
	 actual_block_size << std::endl;
      X = MatrixXd(N, actual_block_size);
   }

   for(unsigned int j = 0; j < actual_block_size; j++)
   {
      unsigned int k = start_idx + j;

      // read raw genotypes
      in.read((char*)tmp, sizeof(char) * np);

      // If we've seen this SNP already, we don't need to compute its
      // average again
      if(!visited[k])
	 snp_stats(k, tmp);

      // Unpack the genotypes, but don't convert to 0/1/2/NA, keep in
      // original format (see comments for decode_plink).
      decode_plink_simple(tmp2, tmp, np);

      for(unsigned int i = 0 ; i < N ; i++)
      {
	 X(i, j) = scaled_geno_lookup(tmp2[i], k);
      }
   }
}

// Reads an entire bed file into memory
// Expects PLINK bed in SNP-major format
void Data::read_bed(bool transpose)
{
   if(transpose)
      X = MatrixXd(nsnps, N);
   else
      X = MatrixXd(N, nsnps);

   unsigned int md = nsnps / 50;

   // iterate over all SNPs
   for(unsigned int j = 0 ; j < nsnps; j++)
   {
      // read raw genotypes
      in.read((char*)tmp, sizeof(char) * np);

      // decode the genotypes
      decode_plink(tmp2, tmp, np);

      // Compute average per SNP, excluding missing values
      avg[j] = 0;
      unsigned int ngood = 0;
      for(unsigned int i = 0 ; i < N ; i++)
      {
	 double s = (double)tmp2[i];
	 if(tmp2[i] != PLINK_NA)
	 {
	    avg[j] += s;
	    ngood++;
	 }
      }
      avg[j] /= ngood;

      // Impute using average per SNP
      for(unsigned int i = 0 ; i < N ; i++)
      {
	 double s = (double)tmp2[i];
	 {
	    if(transpose)
	    {
	       if(s != PLINK_NA)
		  X(j, i) = s;
	       else
		  X(j, i) = avg[j];
	    }
	    else
	    {
	       if(s != PLINK_NA)
		  X(i, j) = s;
	       else
		  X(i, j) = avg[j];
	    }
	 }
      }

      if(verbose && j % md == md - 1)
	 STDOUT << timestamp() << "Reading genotypes, "
	    << roundl(((double)j / nsnps) * 100) << "% done" 
	    << std::endl;
   }

   if(transpose)
      p = X.rows();
   else
      p = X.cols();

   verbose && STDOUT << timestamp() << "Loaded genotypes: "
      << N << " samples, " << p << " SNPs" << std::endl;
}

void Data::read_pheno(const char *filename, unsigned int firstcol)
{
    NamedMatrixWrapper M = read_text(filename, firstcol);
    Y = M.X;
    N = M.X.rows();
}

// Reads MAF file (.frq generated using plink)
// SNPs must be in the same order as in the .bim file
// Format:
//  CHR SNP A1 A2 MAF NCHROB
NamedMatrixWrapper read_MAF(const char *filename,
      std::vector<std::string> &snp_ids, unsigned int nrows,
      bool verbose)
{
   NamedMatrixWrapper M;
   unsigned int line_num = 0;
   std::ifstream in(filename, std::ios::in);

   if(!in)
   {
      std::string err = std::string("Error reading file '")
	 + filename + "': " + strerror(errno);
      throw std::runtime_error(err);
   }
   std::vector<std::string> lines;

   while(in)
   {
      std::string line;
      std::getline(in, line);
      if(!in.eof() && (nrows == -1 || line_num < nrows))
      {
	 if(line_num >= 1) //skip header of .frq
	    lines.push_back(line);
	 line_num++;
      }
   }
   verbose && STDOUT << timestamp() << "Detected text file " <<
      filename << ", " << lines.size() << " rows" << std::endl;
   in.close();
   //check that we have the same number of snps
   if(lines.size() != snp_ids.size()) {
      std::string err = std::string("Error number of SNPs in '")
	 + filename + "': different number of SNPs than in the bim file'";
      throw std::runtime_error(err);
   }
   unsigned int numtok = 0;
   M.X = MatrixXd(0, 0);
   for(unsigned int i = 0 ; i < lines.size() ; i++)
   {
      std::stringstream ss(lines[i]);
      std::string s;
      std::vector<std::string> tokens;
      while(ss >> s)
	 tokens.push_back(s);
      numtok = tokens.size();
      if(numtok != 6) { //(CHR SNP A1 A2 MAF NCHROBS)
	 std::string err = std::string("Error reading file '")
	    + filename + "': inconsistent number of columns";
	 throw std::runtime_error(err);
      }
      else {
	 if(tokens[1].compare(snp_ids[i]) != 0) {
	    STDOUT << tokens[1] << "  " << snp_ids[i] << std::endl;
	    std::string err = std::string("Error reading file '")
	       + filename + "': inconsistent SNP id at row':" + std::to_string(i);
	    throw std::runtime_error(err);
	 }
      }
      if(i == 0)
	 M.X.resize(lines.size(), 1);
      VectorXd y(1);
      char* err;
      errno = 0;
      double m = std::strtod(tokens[4].c_str(), &err);
      if(*err != '\0' || errno != 0)
      {
	 std::string err = std::string("Error reading file '")
	    + filename + "', line " + std::to_string(i + 1)
	    + ": '" + tokens[4] + "'"
	    + " cannot be parsed as a number";
	 throw std::runtime_error(err);
      }
      y(0) = m;
      M.X.row(i) = y;
   }
   return M;
}

// Reads PLINK phenotype files:
// FID IID pheno1 pheno2 ...
// Need to be able to read continuous phenotypes
// 
// firstcol is _one-based_, 3 for pheno file, 6 for FAM file (ignoring sex),
// 5 for FAM file (with gender)
NamedMatrixWrapper read_text(const char *filename,
   unsigned int firstcol, unsigned int nrows, unsigned int skip,
   bool verbose)
{
   NamedMatrixWrapper M;

   unsigned int line_num = 0;

   std::ifstream in(filename, std::ios::in);

   if(!in)
   {
      std::string err = std::string("Error reading file '")
	 + filename + "': " + strerror(errno);
      throw std::runtime_error(err);
   }
   std::vector<std::string> lines;
   
   while(in)
   {
      std::string line;
      std::getline(in, line);
      if(!in.eof() && (nrows == -1 || line_num < nrows))
      {
	 if(line_num >= skip)
	    lines.push_back(line);
	 line_num++;
      }
   }

   verbose && STDOUT << timestamp() << "Detected text file " <<
      filename << ", " << lines.size() << " rows" << std::endl;

   in.close();

   unsigned int numtok = 0, numfields, numfields_1st = 0;

   M.X = MatrixXd(0, 0);

   for(unsigned int i = 0 ; i < lines.size() ; i++)
   {
      std::stringstream ss(lines[i]);
      std::string s;
      std::vector<std::string> tokens;

      while(ss >> s)
	 tokens.push_back(s);

      numtok = tokens.size();
      numfields = numtok - firstcol + 1;
      if(i == 0)
      {
	 M.X.resize(lines.size(), numfields);
	 numfields_1st = numfields;
      }
      else if(numfields_1st != numfields)
      {
	 std::string err = std::string("Error reading file '")
	    + filename + "': inconsistent number of columns";
	 throw std::runtime_error(err);
      }

      VectorXd y(numfields);
      char* err;
      errno = 0;
      for(unsigned int j = 0 ; j < numfields ; j++)
      {
	 double m = std::strtod(tokens[j + firstcol - 1].c_str(), &err);
	 if(*err != '\0' || errno != 0)
	 {
	    std::string err = std::string("Error reading file '")
	       + filename + "', line " + std::to_string(i + 1)
	       + ": '" + tokens[j + firstcol - 1] + "'"
	       + " cannot be parsed as a number";
	    throw std::runtime_error(err);
	 }
	 y(j) = m;
      }
      M.X.row(i) = y;
   }

   return M;
}


void Data::read_plink_bim(const char *filename)
{
   std::ifstream in(filename, std::ios::in);

   if(!in)
   {
      std::string err = std::string("Error reading file ")
	 + filename;
      throw std::runtime_error(err);
   }
   std::vector<std::string> lines;
   
   while(in)
   {
      std::string line;
      std::getline(in, line);
      if(!in.eof())
	 lines.push_back(line);
   }

   verbose && STDOUT << timestamp() << "Detected bim file " <<
      filename << ", " << lines.size() << " SNPs" << std::endl;
   in.close();

   for(unsigned int i = 0 ; i < lines.size() ; i++)
   {
      std::stringstream ss(lines[i]);
      std::string s;
      std::vector<std::string> tokens;

      while(ss >> s)
	 tokens.push_back(s);
      snp_ids.push_back(tokens[1]);
      ref_alleles.push_back(tokens[4]);
      alt_alleles.push_back(tokens[5]);

      char* err;
      errno = 0;
      unsigned long long m = std::strtol(tokens[3].c_str(), &err, 10);
      if(*err != '\0' || errno != 0)
      {
	 std::string err = std::string("Error reading file '")
	    + filename + "', line " + std::to_string(i + 1)
	    + ": '" + tokens[3] + "' cannot be parsed as a number";
	 throw std::runtime_error(err);
      }
      bp.push_back(m);
   }
}

void Data::read_plink_fam(const char *filename)
{
   std::ifstream in(filename, std::ios::in);

   if(!in)
   {
      std::string err = std::string(
	 "[Data::read_plink_fam] Error reading file ") + filename;
      throw std::runtime_error(err);
   }
   std::vector<std::string> lines;
   
   while(in)
   {
      std::string line;
      std::getline(in, line);
      if(!in.eof())
	 lines.push_back(line);
   }

   in.close();

   for(unsigned int i = 0 ; i < lines.size() ; i++)
   {
      std::stringstream ss(lines[i]);
      std::string s;
      std::vector<std::string> tokens;

      while(ss >> s)
	 tokens.push_back(s);
      fam_ids.push_back(tokens[0]);
      indiv_ids.push_back(tokens[1]);
   }
}

std::string Data::tolower(const std::string& v)
{
   std::string r = v;
   std::transform(r.begin(), r.end(), r.begin(), ::tolower);
   return r;
}

