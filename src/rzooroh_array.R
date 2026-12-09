# RZooRoH on one array VCF converted by PLINK. Usage: Rscript rzooroh_array.R PREFIX GENERATION
# Reads PREFIX.traw (plink --recode A-transpose) and PREFIX.fam. Called by src/call_roh_array.sh.
# Writes PREFIX_rzooroh.tsv without header (columns gen ind start end class rate), only if there are segments.
suppressMessages(library(RZooRoH))
MIN_BP <- 300000   # same minimum length as the PLINK calls
a <- commandArgs(TRUE); p <- a[1]; g <- a[2]
ids <- read.table(paste0(p, ".fam"))$V2
# 10 HBD classes with rates 2, 4, ..., 1024 (class k: ancestor ~2^k / 2 generations ago) plus a non-HBD class
traw <- read.table(paste0(p, ".traw"), header = TRUE, check.names = FALSE)
gt <- as.matrix(traw[, -(1:6)]); gt[is.na(gt)] <- 9
tmp <- paste0(p, ".gt"); write.table(cbind(traw$CHR, traw$POS, gt), tmp, quote = FALSE, row.names = FALSE, col.names = FALSE)
dat <- zoodata(tmp, zformat = "gt", chrcol = 1, poscol = 2, supcol = 2)
mod <- zoomodel(K = 11, base_rate = 2)
res <- zoorun(mod, dat, nT = 1, localhbd = FALSE)
seg <- res@hbdseg
if (nrow(seg)) {
  out <- data.frame(gen = g, ind = ids[seg$id], start = seg$start_pos, end = seg$end_pos, class = seg$HBDclass,
                    rate = mod@krates[seg$HBDclass])
  out <- out[out$end - out$start >= MIN_BP, ]
  write.table(out, paste0(p, "_rzooroh.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}
unlink(tmp)
