#' Principal Component Analysis using FlashPCA
#'
#' @param X A numeric matrix to perform PCA on, or a
#' character string pointing to a PLINK dataset. 
#'
#' @param ndim Integer. How many dimensions to return in results.
#'
#' @param stand A character string indicating how to standardise X before PCA,
#' one of "binom" (old Eigenstrat-style), "binom2" (new Eigenstrat-style),
#' "sd" (zero-mean unit-variance), "center" (zero mean), or "none".
#' 
#' @param divisor A character string indicating whether to divide the
#' eigenvalues by number of columns of X ("p"), the number of 
#' rows of X minus 1 ("n1") or none ("none").
#'
#' @param maxiter Integer. How many iterations to use in PCA.
#'
#' @param tol Numeric. Tolerance for determining PCA convergence.
#'
#' @param seed Integer. Currently has no effect: the PCA always starts from
#' the same vector, so that its results are reproducible.
#'
#' @param block_size Integer. Block size (number of SNPs read at a time) for
#' PLINK files. By default (NULL), a block is up to 2GB of packed genotypes
#' (four genotypes per byte), which for most files is the whole file; files
#' larger than that are re-read in every iteration, which is slower, so
#' increase the block size if memory allows. Small values are rounded up so
#' that a block is at least 64MB of packed genotypes.
#'
#' @param verbose logical. More verbose output.
#'
#' @param do_loadings Logical. Whether to compute loadings (matrix V from SVD).
#'
#' @param check_geno Logical. Whether to explicitly check if the matrix X
#' contains values other than \{0, 1, 2\}, when stand="binom". This can be
#' be set to FALSE if you are sure your matrix only contains these values
#' (only matters when using stand="binom").
#' 
#' @param return_scale Logical. Whether to return the means and standard
#' deviations used in standardizing the matrix X.
#'
#' @param num_threads Integer. Number of OpenMP threads to use (when
#' flashpcaR has been compiled with OpenMP support). The default, 0, is to
#' use all available threads; this number can also be limited by setting the
#' environment variable OMP_NUM_THREADS before starting R. A single thread
#' is always used in a forked R process (e.g., within parallel::mclapply).
#'
#' @param fix_sign Logical. The sign of an eigenvector is arbitrary, and can
#' differ between platforms and versions of flashpca. If TRUE, each
#' eigenvector (and the corresponding projection and loadings) is given the
#' sign that makes its element with the largest absolute value positive.
#'
#' @details
#'    The default decomposition is of X X' / m, where m is the number of SNPs
#'    (the denominator can be changed using the 'divisor' argument).
#'
#'    The data is standardised by default. \code{stand = "binom"} uses the old Eigensoft
#'    (Price 2006) formulation of
#'	       \deqn{p_j = sum_{i=1}^n X_{i,j} / (2 * n)}
#'	       \deqn{mean_j = 2 * p}
#'	       \deqn{sd_j = sqrt(p * (1 - p)),}
#'    where j is the index for the SNP and i is the index for the sample.
#'    Alternatively, `stand = "binom2"' uses the newer formula, which is
#'    similar to the above except for
#'	       \deqn{sd_j = sqrt(2 * p * (1 - p)).}
#' 
#' @return \code{flashpca} returns a list containing the following components:
#' \describe{  
#'    \item{values:}{a numeric vector. The eigenvalues of X X' / m.}
#'    \item{vectors:}{a numeric matrix. The eigenvectors of X X' / m.}
#'    \item{projection:}{a numeric matrix. Equivalent to X V.}
#'    \item{loadings:}{a numeric matrix. The matrix of variable loadings, i.e., V
#'    from SVD.}
#'    \item{scale:}{a list of two elements, ``center'' and ''scale'', which was
#'	 used to standardise the input matrix X.}
#' }
#' 
#' @examples
#' 
#' set.seed(123)
#' 
#' #######################
#' ## HapMap3 chr1 example
#' data(hm3.chr1)
#' ndim <- 10
#' X <- scale2(hm3.chr1$bed)
#' f1 <- flashpca(X, ndim=ndim, stand="none")
#'
#' # prcomp's is too slow for this example
#' r <- eigen(tcrossprod(X) / ncol(X), symmetric=TRUE)
#' 
#' ## Compare eigenvalues
#' eval <- cbind(r$values[1:ndim], f1$values)
#' cor(eval)
#' mean((eval[,1] - eval[,2])^2)
#' 
#' ## Compare eigenvectors
#' diag(cor(r$vectors[, 1:ndim], f1$vectors))
#'
#' ####################################
#' # HapMap3 chr1 example, PLINK format
#'
#' bedf <- gsub("\\.bed", "",
#'    system.file("extdata", "data_chr1.bed", package="flashpcaR"))
#'
#' f2 <- flashpca(bedf, ndim=ndim) 
#' 
#' eval <- cbind(r$values[1:ndim], f2$values)
#' cor(eval)
#' mean((eval[,1] - eval[,2])^2)
#' 
#' ## Compare eigenvectors
#' diag(cor(r$vectors[, 1:ndim], f2$vectors))
#'
#' @export
flashpca <- function(X, ndim=10,
   stand=c("binom2", "binom", "sd", "center", "none"),
   divisor=c("p", "n1", "none"),
   maxiter=1e2, tol=1e-4, seed=1, block_size=NULL, verbose=FALSE,
   do_loadings=FALSE, check_geno=TRUE, return_scale=TRUE, num_threads=0,
   fix_sign=FALSE)
{
   stand <- match.arg(stand)
   divisor <- match.arg(divisor)
   num_threads <- check_num_threads(num_threads)
   block_size <- check_block_size(block_size)
   if(!is.logical(fix_sign) || length(fix_sign) != 1 || is.na(fix_sign)) {
      stop("fix_sign must be TRUE or FALSE")
   }
   
   if(is.numeric(X)) {
      if(any(is.na(X))) {
	 warning("X contains missing values, will be mean imputed")
      }

      if(ncol(X) < 2) {
	 stop("X must have at least two columns")
      }

      if(nrow(X) < 2) {
	 stop("X must have at least two rows")
      }

      # (whether X only has the values {0, 1, 2, NA} is checked when the
      # genotypes are packed, if stand is "binom" or "binom2")
   } else if(is.character(X)) {
      if(!stand %in% c("binom", "binom2")) {
	 stop("When using PLINK data, you must use stand='binom' or 'binom2'")
      }
   } else {
      stop("X must be a numeric matrix or a string naming a PLINK fileset")
   }

   if(ndim < 1) {
      stop("ndim can't be less than 1")
   }
	 
   divisors <- c(
      "p"=2,
      "n1"=1,
      "none"=0
   )
   div <- divisors[divisor]

   std <- c(
      "none"=0L,
      "sd"=1L,
      "binom"=2L,
      "binom2"=3L,
      "center"=4L
   )
   stand_i <- std[stand]

   if(is.numeric(X)) {
      # Spectra recommends to run with
      #   1 <= nev < n
      #   nev < ncv < n
      #   ncv >= 2 nev
      # where nev is number of requested eigenvectors, ncv is the extra
      # dimensions required for the computation.
      # We use ncv = 2*ndim+1 --> ndim<(n-1)/2
      # see
      # http://yixuan.cos.name/spectra/doc/classSpectra_1_1SymEigsSolver.html
      maxdim <- ((min(dim(X)) - 1) / 2.0)
      if(ndim > maxdim) {
	 msg <- paste("You asked for ", ndim,
	       " dimensions, but only ", as.integer(maxdim), 
	       " allowed", sep="")
	 stop(msg)
      }
   }

   # If the matrix is integer, Rcpp will throw an exception
   if(is.numeric(X)) {
      storage.mode(X) <- "numeric"
   }

   res <- if(is.character(X)) {
      flashpca_plink_internal(X, stand_i, ndim, div,
	 maxiter, block_size, tol, seed,
	 verbose, do_loadings, return_scale, num_threads, fix_sign)
   } else {
      s <- flashpca_internal(X, stand_i, ndim, div, maxiter,
	 tol, seed, verbose, do_loadings, return_scale, num_threads,
	 check_geno, fix_sign)
      if(!is.null(rownames(X))) {
	 rownames(s$vectors) <- rownames(X)
	 rownames(s$projection) <- rownames(X)
      }
      s
   }
   class(res) <- "flashpca"
   res
}

#' Prints a flashpca object
#'
#' @param x A flashpca object to be printed
#' @param ... Ignored.
#'
#' @export 
print.flashpca <- function(x, ...)
{
   cat("flashpca object; ndim=", length(x$values), "\n")
   invisible(x)
}


# Checks the num_threads argument of flashpca() and friends, returning it as
# an integer
check_num_threads <- function(num_threads)
{
   if(!is.numeric(num_threads) || length(num_threads) != 1
      || is.na(num_threads) || num_threads < 0
      || num_threads != round(num_threads)) {
      stop("num_threads must be a non-negative integer")
   }
   as.integer(num_threads)
}

# Checks the block_size argument, returning it as an integer, with zero
# meaning that the block size is chosen automatically
check_block_size <- function(block_size)
{
   if(is.null(block_size)) {
      return(0L)
   }
   if(!is.numeric(block_size) || length(block_size) != 1
      || is.na(block_size) || block_size < 0
      || block_size > .Machine$integer.max) {
      stop("block_size must be NULL or a non-negative integer")
   }
   as.integer(block_size)
}
