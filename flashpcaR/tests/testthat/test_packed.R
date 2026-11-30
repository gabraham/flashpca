context("Checking PCA of genotype matrices and of PLINK data agree")

data(hm3.chr1)

# Missing values, a monomorphic SNP, and a SNP missing in all samples
X <- hm3.chr1$bed[, 1:400]
X[, 11] <- 0
X[, 29] <- NA
colnames(X) <- paste0("snp", 1:ncol(X))
bedf <- write_plink(X)
ndim <- 5

test_that("Testing PCA of a genotype matrix is the same as of PLINK data", {
   for(stand in c("binom", "binom2")) {
      for(divisor in c("p", "n1", "none")) {
	 f1 <- suppressWarnings(flashpca(X, ndim=ndim, stand=stand,
	    divisor=divisor, do_loadings=TRUE))
	 f2 <- flashpca(bedf, ndim=ndim, stand=stand, divisor=divisor,
	    do_loadings=TRUE)

	 # The same computation on the packed genotypes, so exactly the
	 # same numbers
	 for(n in c("values", "vectors", "projection", "loadings", "center",
	    "scale", "pve")) {
	    expect_identical(as.numeric(f1[[n]]), as.numeric(f2[[n]]),
	       info=paste(stand, divisor, n))
	 }
	 expect_equal(rownames(f1$vectors), rownames(X))
      }
   }
})

test_that("Testing PCA of integer and of numeric genotype matrices agree", {
   Xi <- X
   storage.mode(Xi) <- "integer"
   f1 <- suppressWarnings(flashpca(X, ndim=ndim))
   f2 <- suppressWarnings(flashpca(Xi, ndim=ndim))
   expect_identical(f1, f2)
})

test_that("Testing matrices that aren't genotypes", {
   Z <- X[, -c(11, 29)]
   Z[is.na(Z)] <- 0
   Z <- Z + 0.25

   expect_error(flashpca(Z, ndim=ndim, stand="binom2"),
      "values other than")

   # allowed when explicitly not checked
   f1 <- flashpca(Z, ndim=ndim, stand="binom2", check_geno=FALSE)
   expect_is(f1, "flashpca")
   expect_true(all(is.finite(f1$values)))

   # other standardisations are computed on the matrix itself
   f2 <- flashpca(Z, ndim=ndim, stand="sd", tol=1e-9, maxiter=500)
   e <- eigen(tcrossprod(scale(Z)) / ncol(Z), symmetric=TRUE)
   expect_equal(f2$values, e$values[1:ndim], tolerance=1e-8)
})

test_that("Testing the default block size reads PLINK data in one block", {
   G <- hm3.chr1$bed
   bedf2 <- write_plink(cbind(G, G, G, G, G))
   f1 <- flashpca(bedf2, ndim=ndim)
   f2 <- flashpca(bedf2, ndim=ndim, block_size=1e6)
   f3 <- flashpca(bedf2, ndim=ndim, block_size=NULL)
   expect_identical(f1, f2)
   expect_identical(f1, f3)

   # Several blocks give the same results to within rounding. (Small block
   # sizes are rounded up to 64MB of packed genotypes, unless this
   # environment variable says otherwise.)
   Sys.setenv(FLASHPCA_MIN_BLOCK_BYTES="1")
   on.exit(Sys.unsetenv("FLASHPCA_MIN_BLOCK_BYTES"))
   f4 <- flashpca(bedf2, ndim=ndim, block_size=1000)
   f5 <- flashpca(bedf2, ndim=ndim, block_size=1)
   Sys.unsetenv("FLASHPCA_MIN_BLOCK_BYTES")
   expect_false(identical(f1$vectors, f4$vectors))
   expect_equal(f1, f4, tolerance=1e-6)
   expect_equal(f1, f5, tolerance=1e-6)

   expect_error(flashpca(bedf2, ndim=ndim, block_size=-1),
      "block_size must be")
   expect_error(flashpca(bedf2, ndim=ndim, block_size="a"),
      "block_size must be")
})
