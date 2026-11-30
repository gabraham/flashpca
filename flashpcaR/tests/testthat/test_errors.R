context("Checking that errors are reported")

data(hm3.chr1)

bedf <- gsub("\\.bed", "",
   system.file("extdata", "data_chr1.bed", package="flashpcaR"))
bim <- read.table(paste0(bedf, ".bim"), header=FALSE, stringsAsFactors=FALSE)

test_that("Testing a missing PLINK fileset is an error", {
   expect_error(flashpca("/nonexistent/fileset", ndim=2),
      "Error reading file")
   Y <- matrix(rnorm(20), 10, 2)
   expect_error(ucca("/nonexistent/fileset", Y, standx="binom2", standy="sd",
      check_fam=FALSE), "Error reading file")
   expect_error(suppressWarnings(scca("/nonexistent/fileset", Y,
      lambda1=1e-3, lambda2=1e-3, ndim=1, check_fam=FALSE)))
})

test_that("Testing UCCA of PLINK data without checking the fam file", {
   Y <- matrix(rnorm(nrow(hm3.chr1$bed) * 2), ncol=2)
   u1 <- ucca(bedf, Y, standx="binom2", standy="sd")
   u2 <- ucca(bedf, Y, standx="binom2", standy="sd", check_fam=FALSE)
   expect_is(u2, "ucca")
   expect_equal(u1, u2)
})

test_that("Testing a PCA that doesn't converge is an error", {
   expect_error(flashpca(bedf, ndim=5, maxiter=1, tol=1e-12),
      "not successful")
   X <- hm3.chr1$bed
   X[is.na(X)] <- 0
   expect_error(flashpca(X, ndim=5, maxiter=1, tol=1e-12),
      "not successful")
})

test_that("Testing asking for too many dimensions is an error", {
   expect_error(flashpca(bedf, ndim=600))
})

test_that("Testing check() and project() with other divisors", {
   for(divisor in c("p", "n1", "none")) {
      f <- flashpca(bedf, ndim=5, divisor=divisor, do_loadings=TRUE,
	 tol=1e-9, maxiter=500)
      loadings <- f$loadings
      rownames(loadings) <- bim[, 2]

      chk <- check(bedf, evec=f$vectors, eval=f$values, divisor=divisor)
      expect_true(chk$mse < 1e-10)

      proj <- project(bedf, loadings=loadings, orig_mean=f$center,
	 orig_sd=f$scale, ref_alleles=bim[, 5], divisor=divisor)
      expect_equal(proj$projection, f$projection, tolerance=1e-6,
	 check.attributes=FALSE)
   }

   f <- flashpca(bedf, ndim=5)
   expect_error(check(bedf, evec=f$vectors, eval=f$values, divisor="blah"))
})
