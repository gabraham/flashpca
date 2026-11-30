#' Project new data onto existing principal components
#'
#' @param X A numeric matrix to project onto the PCs, or a
#' character string pointing to a PLINK dataset. 
#' 
#' @param loadings A numeric matrix of right
#' eigenvectors (SNPs on rows, ndim dimensions on columns).
#'
#' @param orig_mean A numeric vector of the original SNP means (averages)
#' used to standardise the genotypes before PCA.
#'
#' @param orig_sd A numeric vector of the original SNP standard deviations
#' used to standardise the genotypes before PCA.
#'
#' @param ref_alleles A character vector of the reference alleles for each
#' SNP. This must match the reference alleles used for PCA.
#'
#' @param divisor A character string indicating whether to divide the
#' eigenvalues by number of columns of X ("p"), the number of
#' rows of X minus 1 ("n1") or none ("none").
#' 
#' @param block_size Integer. Block size (number of SNPs read at a time) for
#' PLINK files. By default (NULL), a block is up to 2GB of packed genotypes
#' (four genotypes per byte), which for most files is the whole file; files
#' larger than that are re-read in every iteration, which is slower, so
#' increase the block size if memory allows. Small values are rounded up so
#' that a block is at least 64MB of packed genotypes.
#' 
#' @param verbose Logical. Verbose output.
#' 
#' @param check_geno Logical. Whether to explicitly check if the matrix X
#' contains values other than \{0, 1, 2\}, when stand="binom". This can be
#' be set to FALSE if you are sure your matrix only contains these values
#' (only matters when using stand="binom").
#'
#' @param check_bim Logical. Whether to check that the number of rows in 
#' the PLINK bim file (if X is a character string) matches the number of
#' rows in the loadings.
#' 
#' @param num_threads Integer. Number of OpenMP threads to use (when
#' flashpcaR has been compiled with OpenMP support). The default, 0, is to
#' use all available threads; this number can also be limited by setting the
#' environment variable OMP_NUM_THREADS before starting R. A single thread
#' is always used in a forked R process (e.g., within parallel::mclapply).
#' Only used when X is a PLINK fileset.
#'
#' @details
#'
#' \code{project} projects data Z onto existing principal components (PCs), i.e.,
#' \deqn{P_z = Z V} where V is the matrix of SNPs loadings. The projected data
#' must match the original data used to derive the PCs in terms of
#' \itemize{
#'   \item Same SNPs, in the same order
#'   \item Same alleles and reference alleles
#'   \item Same divisor specified (although not strictly necessary).
#' }
#'
#' @return \code{project} returns a list containing the following components:
#' \describe{  
#'    \item{projection}{A numeric matrix. The projections of the new data
#'   onto the principal components.}
#' }
#'
#' @importFrom utils read.table
#' @export
project <- function(X, loadings, orig_mean=NULL, orig_sd=NULL,
   ref_alleles=NULL, divisor=c("p", "n1", "none"), block_size=NULL,
   verbose=FALSE,
   check_geno=TRUE, check_bim=TRUE, num_threads=0)
{
   num_threads <- check_num_threads(num_threads)
   block_size <- check_block_size(block_size)
   divisor <- match.arg(divisor)

   if(is.null(orig_mean)) {
      stop("The vector of means used for standardising",
	 " the data must be provided via 'orig_mean'")
   } else if(is.null(orig_sd)) {
      stop("The vector of standard deviations used for standardising",
	 " the data must be provided via 'orig_sd'")
   }

   if(is.numeric(X)) {
      if(any(is.na(X))) {
	 warning("X contains missing values, will be mean imputed")
      }

      if(nrow(loadings) != ncol(X)) {
	 stop("The number of rows in X and number ",
	    "of columns of the loadings don't match")
      } else if(length(orig_mean) != ncol(X)) {
	 stop("The number of rows in X and length ",
	    "of orig_mean don't match")
      } else if(length(orig_sd) != ncol(X)) {
	 stop("The number of rows in X and length ",
	    "of orig_sd don't match")
      } else if(any(orig_sd < 0, na.rm=TRUE)) {
	 stop("orig_sd cannot be negative")
      }

      # SNPs without any variation in the original data (a standard
      # deviation of zero, or missing) don't contribute to the projection
      novar <- is.na(orig_sd) | orig_sd == 0 | is.na(orig_mean)
      X <- scale(X, center=ifelse(novar, 0, orig_mean),
	 scale=ifelse(novar, 1, orig_sd))
      X[, novar] <- 0
      X[is.na(X)] <- 0
   } else if(is.character(X)) {
      #if(!stand %in% c("binom", "binom2")) {
      #   stop("When using PLINK data, ",
      #      "you must use stand='binom' or 'binom2'")
      #}
      if(check_bim) {
	 bim <- read.table(paste0(X, ".bim"), header=FALSE, sep="",
	    stringsAsFactors=FALSE)
	 if(nrow(bim) != nrow(loadings)) {
	    stop("The number of rows in ", X, ".bim",
	       " and the number of columns in the loadings don't match")
	 } else if(any(bim[,2] != names(ref_alleles))) {
	    stop("The SNP names in ", X, ".bim",
	       " do not match the names of the ref_alleles vector")
	 } else if(any(bim[,5] != ref_alleles)) {
	    stop("The reference alleles in ", X, ".bim",
	       " do not match the ref_alleles vector")
	 } else if(length(orig_mean) != nrow(bim)){
	    stop("The number of rows in ", X, ".bim",
	       " and the length of orig_mean don't match")
	 } else if(length(orig_sd) != nrow(bim)){
	    stop("The number of rows in ", X, ".bim",
	       " and the length of orig_sd don't match")
	 }
	 rm(bim)
      }
      if(any(orig_sd < 0, na.rm=TRUE)) {
	 stop("orig_sd cannot be negative")
      }
   } else {
      stop("X must be a numeric matrix or a string naming a PLINK fileset")
   }

   divisors <- c(
      "p"=2,
      "n1"=1,
      "none"=0
   )
   div <- divisors[divisor]

   # If the matrix is integer, Rcpp will throw an exception
   if(is.numeric(X)) {
      storage.mode(X) <- "numeric"
   }

   res <- if(is.character(X)) {
      project_plink_internal(X, loadings, ref_alleles,
	 orig_mean, orig_sd, block_size, div, verbose, num_threads)
   } else {
      # Same divisors as for PLINK data
      div_val <- switch(divisor,
	 "p"=nrow(loadings),
	 "n1"=nrow(X) - 1,
	 "none"=1)
      # projection will automatically inherit rownames(X)
      list(projection=X %*% loadings / sqrt(div_val))
   }
   class(res) <- "flashpca.projection"
   res
}

