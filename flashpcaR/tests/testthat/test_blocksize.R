context("Checking block sizes for PLINK data")

bedf <- gsub("\\.bed", "",
   system.file("extdata", "data_chr1.bed", package="flashpcaR"))

test_that("Testing PCA with very small block sizes", {
   # Blocks of a few SNPs only add overhead, so small block sizes are
   # rounded up; they must then give exactly the same results
   f1 <- flashpca(bedf, ndim=5, block_size=1, do_loadings=TRUE)
   f2 <- flashpca(bedf, ndim=5, block_size=7, do_loadings=TRUE)
   f3 <- flashpca(bedf, ndim=5, block_size=1000, do_loadings=TRUE)
   expect_identical(f1, f2)
   expect_identical(f1, f3)
})

test_that("Testing PCA with a block size of zero", {
   f1 <- flashpca(bedf, ndim=5, block_size=0)
   f2 <- flashpca(bedf, ndim=5, block_size=1000)
   expect_is(f1, "flashpca")
   expect_identical(f1, f2)
})

test_that("Testing PCA with a block size larger than the number of SNPs", {
   f1 <- flashpca(bedf, ndim=5, block_size=1e6)
   f2 <- flashpca(bedf, ndim=5, block_size=1129)
   expect_identical(f1, f2)
})
