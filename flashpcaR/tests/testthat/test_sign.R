context("Checking the sign convention for eigenvectors")

data(hm3.chr1)

bedf <- gsub("\\.bed", "",
   system.file("extdata", "data_chr1.bed", package="flashpcaR"))
bim <- read.table(paste0(bedf, ".bim"), header=FALSE, stringsAsFactors=FALSE)
ndim <- 8

# TRUE if the element with the largest absolute value is positive
largest_positive <- function(v) v[which.max(abs(v))] > 0

test_that("Testing fix_sign for PLINK data", {
   f0 <- flashpca(bedf, ndim=ndim, do_loadings=TRUE)
   f1 <- flashpca(bedf, ndim=ndim, do_loadings=TRUE, fix_sign=TRUE)

   expect_true(all(apply(f1$vectors, 2, largest_positive)))
   # (otherwise this test wouldn't be testing anything)
   expect_false(all(apply(f0$vectors, 2, largest_positive)))

   # Only the signs change, and consistently in everything returned
   s <- ifelse(apply(f0$vectors, 2, largest_positive), 1, -1)
   expect_equal(f1$values, f0$values)
   expect_equal(f1$vectors, sweep(f0$vectors, 2, s, "*"))
   expect_equal(f1$projection, sweep(f0$projection, 2, s, "*"))
   expect_equal(f1$loadings, sweep(f0$loadings, 2, s, "*"))

   # so that projecting with the loadings still gives the PCs (to within
   # the accuracy of the decomposition, hence the small tolerance)
   f2 <- flashpca(bedf, ndim=ndim, do_loadings=TRUE, fix_sign=TRUE,
      tol=1e-10, maxiter=500)
   loadings <- f2$loadings
   rownames(loadings) <- bim[, 2]
   p <- project(bedf, loadings=loadings, orig_mean=f2$center,
      orig_sd=f2$scale, ref_alleles=bim[, 5])
   expect_equal(p$projection, f2$projection, tolerance=1e-6,
      check.attributes=FALSE)
})

test_that("Testing fix_sign for matrices", {
   X <- hm3.chr1$bed
   X[is.na(X)] <- 0
   for(stand in c("binom2", "sd")) {
      f0 <- flashpca(X, ndim=ndim, stand=stand, do_loadings=TRUE)
      f1 <- flashpca(X, ndim=ndim, stand=stand, do_loadings=TRUE,
	 fix_sign=TRUE)
      s <- ifelse(apply(f0$vectors, 2, largest_positive), 1, -1)
      expect_true(all(apply(f1$vectors, 2, largest_positive)), info=stand)
      expect_equal(f1$vectors, sweep(f0$vectors, 2, s, "*"), info=stand)
      expect_equal(f1$loadings, sweep(f0$loadings, 2, s, "*"), info=stand)
   }
})

test_that("Testing fix_sign must be TRUE or FALSE", {
   expect_error(flashpca(bedf, ndim=ndim, fix_sign="yes"),
      "fix_sign must be TRUE or FALSE")
   expect_error(flashpca(bedf, ndim=ndim, fix_sign=NA),
      "fix_sign must be TRUE or FALSE")
})
