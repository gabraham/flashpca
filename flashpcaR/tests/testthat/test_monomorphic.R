context("Checking SNPs without any variation")

data(hm3.chr1)

# A monomorphic SNP and a SNP that is missing in all samples
X <- hm3.chr1$bed[, 1:300]
X[, 7] <- 2
X[, 23] <- NA
colnames(X) <- paste0("snp", 1:ncol(X))
ok <- setdiff(1:ncol(X), c(7, 23))
bedf <- write_plink(X)
ndim <- 5

test_that("Testing PCA ignores SNPs without variation", {
   for(stand in c("binom", "binom2")) {
      f1 <- flashpca(bedf, ndim=ndim, stand=stand, do_loadings=TRUE,
	 tol=1e-10, maxiter=500)
      f2 <- suppressWarnings(flashpca(X[, ok], ndim=ndim, stand=stand,
	 do_loadings=TRUE, tol=1e-10, maxiter=500))

      # The decomposition is of X X' / p, where p includes those SNPs
      expect_equal(f1$values * ncol(X) / length(ok), f2$values,
	 tolerance=1e-8)
      expect_equal(abs(diag(cor(f1$vectors, f2$vectors))), rep(1, ndim),
	 tolerance=1e-8)
      expect_true(all(f1$loadings[c(7, 23), ] == 0))
   }
})

test_that("Testing projection with SNPs without variation", {
   f <- flashpca(bedf, ndim=ndim, do_loadings=TRUE, tol=1e-10, maxiter=500)
   loadings <- f$loadings
   rownames(loadings) <- colnames(X)

   # from PLINK data
   p1 <- project(bedf, loadings=loadings, orig_mean=f$center,
      orig_sd=f$scale, ref_alleles=rep("A", ncol(X)))
   expect_equal(p1$projection, f$projection, tolerance=1e-6,
      check.attributes=FALSE)

   # from a matrix
   p2 <- suppressWarnings(project(X, loadings=loadings, orig_mean=f$center,
      orig_sd=f$scale))
   expect_equal(p2$projection, f$projection, tolerance=1e-6,
      check.attributes=FALSE)

   # a negative standard deviation is still an error
   s <- f$scale
   s[1] <- -1
   expect_error(project(bedf, loadings=loadings, orig_mean=f$center,
      orig_sd=s, ref_alleles=rep("A", ncol(X))), "orig_sd cannot be negative")
})

test_that("Testing UCCA with SNPs without variation", {
   Y <- matrix(rnorm(nrow(X) * 3), nrow(X), 3)
   Y[, 1] <- Y[, 1] + ifelse(is.na(X[, 50]), 0, X[, 50])

   for(input in c("plink", "matrix")) {
      u1 <- suppressWarnings(ucca(if(input == "plink") bedf else X, Y,
	 standx="binom2", standy="sd"))
      u2 <- suppressWarnings(ucca(X[, ok], Y, standx="binom2", standy="sd"))

      expect_is(u1, "ucca")
      expect_equal(nrow(u1$result), ncol(X))
      expect_true(all(is.na(u1$result[c(7, 23), ])))
      expect_equal(u1$result[ok, ], u2$result, tolerance=1e-8,
	 check.attributes=FALSE)
   }
})

test_that("Testing PCA of a matrix ignores columns without variation", {
   # (the monomorphic SNP has the non-zero value 2)
   Z <- X
   Z[is.na(Z)] <- 0
   for(stand in c("sd", "binom", "binom2")) {
      f1 <- flashpca(Z, ndim=ndim, stand=stand, do_loadings=TRUE,
	 tol=1e-10, maxiter=500)
      f2 <- flashpca(Z[, ok], ndim=ndim, stand=stand, do_loadings=TRUE,
	 tol=1e-10, maxiter=500)
      expect_equal(f1$values * ncol(Z) / length(ok), f2$values,
	 tolerance=1e-8, info=stand)
      expect_equal(abs(diag(cor(f1$vectors, f2$vectors))), rep(1, ndim),
	 tolerance=1e-8, info=stand)
      expect_equal(max(abs(f1$loadings[c(7, 23), ])), 0, info=stand)
   }

   # and with values that aren't genotypes, so that the matrix itself is
   # standardised
   Z2 <- Z + 0.5
   f1 <- flashpca(Z2, ndim=ndim, stand="binom2", check_geno=FALSE,
      do_loadings=TRUE, tol=1e-10, maxiter=500)
   expect_equal(max(abs(f1$loadings[c(7, 23), ])), 0)
})
