
#pragma once

#include <Eigen/Core>
#include <Eigen/Eigen>

#include <algorithm>
#include <cstdlib>

#include "data.h"

using namespace Eigen;

// Smallest number of bytes of packed genotypes held in one block, when
// reading PLINK data block by block, and the number used when the block size
// is left to be chosen automatically (see SVDWideOnline::actual_block_size).
// Many small blocks are several times slower than a few large ones, and 64MB
// is not a meaningful amount of memory to save. The minimum can be changed
// with the environment variable FLASHPCA_MIN_BLOCK_BYTES, which is there so
// that the tests can exercise small blocks on small files.
#define MIN_BLOCK_BYTES (64 * 1024 * 1024)
#define AUTO_BLOCK_BYTES (2048ULL * 1024 * 1024)

class SVDWide
{
   private:
      const MatrixXd& mat;
      const unsigned int n;
      bool verbose;
      unsigned int nops;

   public:
      SVDWide(const MatrixXd& mat_, bool verbose_=false):
	 mat(mat_), n(mat_.rows())
      {
	 verbose = verbose_;
	 nops = 1;
      };

      inline unsigned int rows() const { return n; }
      inline unsigned int cols() const { return n; }

      void perform_op(const double *x_in, double* y_out);
};

class SVDWideOnline
{
   public:
      // Trace of X X'
      double trace;

   private:
      Data& dat;
      const unsigned int n, p;
      unsigned int nblocks;
      unsigned int *start, *stop;
      int stand_method;
      bool verbose;
      unsigned int nops;
      unsigned int block_size;
      bool trace_done;
      VectorXd tmp;

      // Loads the kth block of SNPs, in packed form
      PackedBlock load_block(unsigned int k);

      // y = X X' * x, where x and y are n by ncol (column-major)
      void xxt(const double *x, double *y, unsigned int ncol);

   public:
      // The number of SNPs per block that is used for a requested block
      // size. Zero means that it is chosen automatically: as many SNPs as
      // take up AUTO_BLOCK_BYTES of packed genotypes. Blocks of only a few
      // SNPs add overhead without saving a meaningful amount of memory, so
      // each block holds at least MIN_BLOCK_BYTES (and never more than all
      // of the SNPs). Genotypes that are already in memory are one block.
      static unsigned int actual_block_size(const Data& dat,
	 unsigned int block_size)
      {
	 const unsigned long long np = dat.np > 0 ? dat.np : 1;
	 unsigned long long min_bytes = MIN_BLOCK_BYTES;
	 const char *env = getenv("FLASHPCA_MIN_BLOCK_BYTES");
	 if(env && atoll(env) > 0)
	    min_bytes = (unsigned long long)atoll(env);
	 const unsigned long long min_block_size = (min_bytes + np - 1) / np;
	 const unsigned long long want = block_size > 0
	    ? block_size : (AUTO_BLOCK_BYTES + np - 1) / np;
	 unsigned long long b = std::min((unsigned long long)dat.nsnps,
	    std::max(want, min_block_size));
	 if(dat.in_memory)
	    b = dat.nsnps;
	 return b > 0 ? (unsigned int)b : 1;
      }

      SVDWideOnline(Data& dat_, unsigned int block_size_, int stand_method_,
	 bool verbose_): dat(dat_), n(dat_.N), p(dat_.nsnps)
      {
	 verbose = verbose_;
	 stand_method = stand_method_;

	 block_size = actual_block_size(dat, block_size_);
	 nblocks = (p + block_size - 1) / block_size;
	 verbose && STDOUT << timestamp()
	    << "Using blocksize " << block_size << ", " <<
	    nblocks << " blocks"<< std::endl;
	 start = new unsigned int[nblocks];
	 stop = new unsigned int[nblocks];
	 for(unsigned int i = 0 ; i < nblocks ; i++)
	 {
	    start[i] = i * block_size;
	    stop[i] = (p - start[i] > block_size)
	       ? start[i] + block_size - 1 : p - 1;
	 }

	 nops = 1;
	 trace = 0;
	 trace_done = false;
      }

      ~SVDWideOnline();

      inline unsigned int rows() const { return n; }
      inline unsigned int cols() const { return n; }

      // y = X X' * x
      void perform_op(const double *x_in, double* y_out);

      // y = X X' * x
      MatrixXd perform_op_mat(const MatrixXd x);

      // Like R crossprod(): y = X' * x
      // Note: size of x must be number of samples, size y must be number of SNPs
      void crossprod(double *x_in, double *y_out);

      // Like R crossprod(): y = X' * x
      // Note: size of x must be number of samples, size y must number of SNPs
      MatrixXd crossprod2(const MatrixXd& x);

      // Like y = X %*% x
      // Note: size of x must be number of SNPs,
      // size of y must be the number of samples
      void prod(double *x_in, double *y_out);

      // return Y = X * X' * x where x is a matrix (despite x being lower case)
      MatrixXd perform_op_multi(const MatrixXd& x);

      // Like Y = x' * X, where X is genotypes, x is a matrix
      MatrixXd prod2(const MatrixXd& x);

      // Like Y = X * x, where X is genotypes, x is a matrix
      MatrixXd prod3(const MatrixXd& x);
};

