context("Checking use from forked processes")

# With GNU OpenMP, a forked child process hangs if it starts a team of threads
# after the parent process has already done so, e.g., when calling flashpca
# from parallel::mclapply after having called it in the parent.
test_that("Testing PCA in a forked process, after PCA in the parent", {
   skip_on_os("windows")

   data(hm3.chr1)
   bedf <- gsub("\\.bed", "",
      system.file("extdata", "data_chr1.bed", package="flashpcaR"))

   # Both large enough for the multi-threaded code to be used
   X <- hm3.chr1$bed
   X[is.na(X)] <- 0
   X <- cbind(X, X, X)
   run <- function() {
      list(
	 flashpca(X, ndim=5, stand="sd"),
	 flashpca(bedf, ndim=5, block_size=2000)
      )
   }

   f1 <- run()

   job <- parallel::mcparallel(run())
   res <- parallel::mccollect(job, wait=FALSE, timeout=60)
   if(is.null(res)) {
      tools::pskill(job$pid, tools::SIGKILL)
      parallel::mccollect(job)
   }
   expect_false(is.null(res),
      info="flashpca did not finish in the forked process")
   skip_if(is.null(res))

   f2 <- res[[1]]
   expect_is(f2[[1]], "flashpca")
   expect_is(f2[[2]], "flashpca")
   expect_equal(f2[[1]]$values, f1[[1]]$values)
   expect_equal(f2[[2]]$values, f1[[2]]$values)
   expect_equal(f2[[2]]$vectors, f1[[2]]$vectors)
})
