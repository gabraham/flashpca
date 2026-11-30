context("Checking the num_threads argument")

data(hm3.chr1)

bedf <- gsub("\\.bed", "",
   system.file("extdata", "data_chr1.bed", package="flashpcaR"))
bim <- read.table(paste0(bedf, ".bim"), header=FALSE, stringsAsFactors=FALSE)

ndim <- 5

test_that("Testing PCA of PLINK data doesn't depend on num_threads", {
   f0 <- flashpca(bedf, ndim=ndim, do_loadings=TRUE)
   for(num_threads in c(0, 1, 2, 4)) {
      f1 <- flashpca(bedf, ndim=ndim, do_loadings=TRUE,
	 num_threads=num_threads)
      expect_identical(f0, f1)
   }
})

test_that("Testing PCA of a matrix doesn't depend on num_threads", {
   # Large enough for the multi-threaded code to be used
   X <- hm3.chr1$bed
   X[is.na(X)] <- 0
   X <- cbind(X, X, X)
   f0 <- flashpca(X, ndim=ndim, stand="sd", do_loadings=TRUE)
   for(num_threads in c(0, 1, 2, 4)) {
      f1 <- flashpca(X, ndim=ndim, stand="sd", do_loadings=TRUE,
	 num_threads=num_threads)
      expect_identical(f0, f1)
   }
})

test_that("Testing checking and projection don't depend on num_threads", {
   f <- flashpca(bedf, ndim=ndim, do_loadings=TRUE)
   loadings <- f$loadings
   rownames(loadings) <- bim[, 2]

   c0 <- check(bedf, evec=f$vectors, eval=f$values)
   p0 <- project(bedf, loadings=loadings, orig_mean=f$center,
      orig_sd=f$scale, ref_alleles=bim[, 5])
   for(num_threads in c(1, 2)) {
      c1 <- check(bedf, evec=f$vectors, eval=f$values,
	 num_threads=num_threads)
      p1 <- project(bedf, loadings=loadings, orig_mean=f$center,
	 orig_sd=f$scale, ref_alleles=bim[, 5], num_threads=num_threads)
      expect_identical(c0, c1)
      expect_identical(p0, p1)
   }
})

test_that("Testing invalid values of num_threads are rejected", {
   f <- flashpca(bedf, ndim=ndim, do_loadings=TRUE)
   loadings <- f$loadings
   rownames(loadings) <- bim[, 2]
   Y <- matrix(rnorm(nrow(hm3.chr1$bed) * 3), ncol=3)

   for(num_threads in list(-1, 1.5, NA, "2", c(1, 2), NULL)) {
      msg <- "num_threads must be a non-negative integer"
      expect_error(flashpca(bedf, ndim=ndim, num_threads=num_threads), msg)
      expect_error(check(bedf, evec=f$vectors, eval=f$values,
	 num_threads=num_threads), msg)
      expect_error(project(bedf, loadings=loadings, orig_mean=f$center,
	 orig_sd=f$scale, ref_alleles=bim[, 5], num_threads=num_threads),
	 msg)
      expect_error(scca(bedf, Y, lambda1=1e-3, lambda2=1e-3, ndim=2,
	 standx="binom2", standy="sd", num_threads=num_threads), msg)
   }
})
