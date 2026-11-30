# Writes a matrix of allele dosages {0, 1, 2, NA} (samples in rows, SNPs in
# columns) as a PLINK bed/bim/fam fileset, in the same encoding as the
# hm3.chr1 data (the dosage is the number of copies of the first allele in
# the bim file). Returns the fileset name without an extension.
write_plink <- function(X, prefix=tempfile("plink"))
{
   n <- nrow(X)
   p <- ncol(X)

   # 2 bits per genotype, least significant bits first: 00 (homozygous
   # first allele), 01 (missing), 10 (heterozygous), 11 (homozygous second
   # allele)
   code <- matrix(1L, n, p)
   code[which(X == 2)] <- 0L
   code[which(X == 1)] <- 2L
   code[which(X == 0)] <- 3L

   np <- ceiling(n / 4)
   padded <- matrix(0L, np * 4, p)
   padded[1:n, ] <- code
   i <- seq(1, np * 4, by=4)
   bytes <- padded[i, , drop=FALSE] + 4L * padded[i + 1, , drop=FALSE] +
      16L * padded[i + 2, , drop=FALSE] + 64L * padded[i + 3, , drop=FALSE]

   con <- file(paste0(prefix, ".bed"), "wb")
   writeBin(as.raw(c(0x6c, 0x1b, 0x01)), con)
   writeBin(as.raw(bytes), con)
   close(con)

   snps <- if(is.null(colnames(X))) paste0("snp", 1:p) else colnames(X)
   write.table(data.frame(1, snps, 0, 1:p, "A", "G"),
      file=paste0(prefix, ".bim"), col.names=FALSE, row.names=FALSE,
      quote=FALSE, sep="\t")
   write.table(data.frame(paste0("F", 1:n), paste0("I", 1:n), 0, 0, 0, -9),
      file=paste0(prefix, ".fam"), col.names=FALSE, row.names=FALSE,
      quote=FALSE, sep=" ")
   prefix
}
