
#include "svdwide.h"

#ifdef _OPENMP
#include <omp.h>
#endif

// y = X X' * x
//
// Smallest matrix (number of elements) that is worth multiplying in parallel
#ifndef SVDWIDE_PARALLEL_MIN_SIZE
#define SVDWIDE_PARALLEL_MIN_SIZE (1 << 21)
#endif
static const size_t PARALLEL_MIN_SIZE = SVDWIDE_PARALLEL_MIN_SIZE;

// Eigen doesn't parallelise matrix-vector products, so when there are several
// threads we split them up ourselves: X' x over the columns of X, and X t
// over the rows of X.
void SVDWide::perform_op(const double *x_in, double* y_out)
{
   Map<const VectorXd> x(x_in, n);
   Map<VectorXd> y(y_out, n);
   verbose && STDOUT << timestamp() << "Matrix operation "
      << nops << std::endl;
   nops++;

#ifdef _OPENMP
   // (small matrices aren't worth starting a team of threads for)
   if(omp_get_max_threads() > 1
      && (size_t)mat.rows() * (size_t)mat.cols() >= PARALLEL_MIN_SIZE)
   {
      const Index p = mat.cols();
      const Index col_chunk = 64, row_chunk = 1024;
      const Index ncol_chunks = (p + col_chunk - 1) / col_chunk;
      const Index nrow_chunks = ((Index)n + row_chunk - 1) / row_chunk;
      VectorXd t(p);

      #pragma omp parallel
      {
	 #pragma omp for schedule(static)
	 for(Index k = 0 ; k < ncol_chunks ; k++)
	 {
	    const Index j = k * col_chunk;
	    const Index len = std::min(col_chunk, p - j);
	    t.segment(j, len).noalias()
	       = mat.middleCols(j, len).transpose() * x;
	 }

	 #pragma omp for schedule(static)
	 for(Index k = 0 ; k < nrow_chunks ; k++)
	 {
	    const Index i = k * row_chunk;
	    const Index len = std::min(row_chunk, (Index)n - i);
	    y.segment(i, len).noalias() = mat.middleRows(i, len) * t;
	 }
      }
      return;
   }
#endif

   y.noalias() = mat * (mat.transpose() * x);
}

SVDWideOnline::~SVDWideOnline()
{
   delete[] start;
   delete[] stop;
}

// Loads the kth block of SNPs, in packed form. If there's only one block, it
// stays in memory and isn't read again.
PackedBlock SVDWideOnline::load_block(unsigned int k)
{
#ifdef RENV
   Rcpp::checkUserInterrupt();
#endif
   verbose && STDOUT << timestamp() << "Reading block " <<
      k << " (" << start[k] << ", " << stop[k] << ")"  << std::endl;
   dat.read_packed_block(start[k], stop[k]);
   return dat.packed_block();
}

// y = X X' * x, where x and y are n by ncol (column-major)
//
// The products are computed directly on the packed genotypes, see bedops.cpp
void SVDWideOnline::xxt(const double *x, double *y, unsigned int ncol)
{
   verbose && STDOUT << timestamp()
      << "Matrix operation " << nops << std::endl;

   std::fill(y, y + (size_t)n * ncol, 0.0);

   for(unsigned int k = 0 ; k < nblocks ; k++)
   {
      const PackedBlock blk = load_block(k);
      tmp.resize(blk.nsnps);

      if(ncol == 1)
      {
	 bed_crossprod(blk, x, tmp.data());
	 bed_prod_add(blk, tmp.data(), y);
      }
      else
      {
	 // all of the vectors in one pass over the block
	 MatrixXd T(blk.nsnps, ncol);
	 bed_crossprod_multi(blk, x, n, ncol, T.data(), T.rows());
	 for(unsigned int j = 0 ; j < ncol ; j++)
	    bed_prod_add(blk, T.col(j).data(), y + (size_t)j * n);
      }

      if(!trace_done)
	 trace += dat.X_sumsq.segment(start[k], blk.nsnps).sum();
   }

   trace_done = true;
   nops++;
}

// y = X X' * x
void SVDWideOnline::perform_op(const double *x_in, double* y_out)
{
   xxt(x_in, y_out, 1);
}

// y = X X' * x
MatrixXd SVDWideOnline::perform_op_mat(const MatrixXd x)
{
   MatrixXd Y(n, x.cols());
   xxt(x.data(), Y.data(), x.cols());
   return Y;
}

// Like R crossprod(): y = X' * x
// Note: size of x must be number of samples, size y must be number of SNPs
void SVDWideOnline::crossprod(double *x_in, double *y_out)
{
   verbose && STDOUT << timestamp()
      << "Matrix operation " << nops << std::endl;

   for(unsigned int k = 0 ; k < nblocks ; k++)
   {
      const PackedBlock blk = load_block(k);
      bed_crossprod(blk, x_in, y_out + start[k]);
   }
   nops++;
}

// Like R crossprod(): y = X' * x
// Note: size of x must be number of samples, size y must number of SNPs
MatrixXd SVDWideOnline::crossprod2(const MatrixXd& x)
{
   verbose && STDOUT << timestamp()
      << "Matrix operation " << nops << std::endl;

   MatrixXd Y(p, x.cols());

   for(unsigned int k = 0 ; k < nblocks ; k++)
   {
      const PackedBlock blk = load_block(k);
      bed_crossprod_multi(blk, x.data(), x.rows(), x.cols(),
	 Y.data() + start[k], Y.rows());
   }
   nops++;
   return Y;
}

// Like y = X %*% x
// Note: size of x must be number of SNPs,
// size of y must be the number of samples
void SVDWideOnline::prod(double *x_in, double *y_out)
{
   verbose && STDOUT << timestamp()
      << "Matrix operation " << nops << std::endl;

   std::fill(y_out, y_out + n, 0.0);

   for(unsigned int k = 0 ; k < nblocks ; k++)
   {
      const PackedBlock blk = load_block(k);
      bed_prod_add(blk, x_in + start[k], y_out);
   }
   nops++;
}

// return Y = X * X' * x where x is a matrix (despite x being lower case)
MatrixXd SVDWideOnline::perform_op_multi(const MatrixXd& x)
{
   MatrixXd Y(n, x.cols());
   xxt(x.data(), Y.data(), x.cols());
   return Y;
}

// Like Y = x' * X, where X is genotypes, x is a matrix
MatrixXd SVDWideOnline::prod2(const MatrixXd& x)
{
   verbose && STDOUT << timestamp()
      << "Matrix operation " << nops << std::endl;

   MatrixXd Y(x.cols(), p);

   for(unsigned int k = 0 ; k < nblocks ; k++)
   {
      const PackedBlock blk = load_block(k);
      MatrixXd T(blk.nsnps, x.cols());
      bed_crossprod_multi(blk, x.data(), x.rows(), x.cols(),
	 T.data(), T.rows());
      Y.middleCols(start[k], blk.nsnps) = T.transpose();
   }
   nops++;
   return Y;
}

// Like Y = X * x, where X is genotypes, x is a matrix
MatrixXd SVDWideOnline::prod3(const MatrixXd& x)
{
   verbose && STDOUT << timestamp()
      << "Matrix operation " << nops << std::endl;

   MatrixXd Y = MatrixXd::Zero(n, x.cols());

   for(unsigned int k = 0 ; k < nblocks ; k++)
   {
      const PackedBlock blk = load_block(k);
      for(unsigned int j = 0 ; j < x.cols() ; j++)
	 bed_prod_add(blk, x.col(j).data() + start[k], Y.col(j).data());
   }
   nops++;
   return Y;
}
