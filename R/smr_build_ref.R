#!/usr/bin/env Rscript
# Rscript smr_build_ref.R --gtf Rattus_norvegicus.GRCr8.116.gtf.gz --species rat --out ref
# Writes <species>_lengths.tsv (gene_id, gene_name, length = merged exon length) and <species>.gtf.gz.
suppressPackageStartupMessages(library(data.table))
opt <- list(gtf = "", species = "", out = "ref")
argv <- commandArgs(trailingOnly = TRUE)
if (length(argv) %% 2) stop("Arguments must be given as --key value")
for (i in seq(1, by = 2, length.out = length(argv) / 2)) {
  key <- sub("^--", "", argv[i])
  if (!key %in% names(opt)) stop("Unknown argument: ", argv[i])
  opt[[key]] <- argv[i + 1]
}
if (!file.exists(opt$gtf)) stop("GTF not found: ", opt$gtf)
if (!grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$",opt$species)) stop("Invalid --species")
dir.create(opt$out, showWarnings = FALSE, recursive = TRUE)

x <- fread(cmd = paste(if (grepl("\\.gz$", opt$gtf)) "gzip -dc" else "cat", shQuote(opt$gtf), "| awk -F'\t' '!/^#/ && $3 == \"exon\"'"),
           sep = "\t", header = FALSE, quote = "")
if (!nrow(x)) stop("The GTF has no exon records")
attr <- function(key) ifelse(grepl(paste0(key, " \""), x[[9]]), sub(paste0(".*", key, " \"([^\"]*)\".*"), "\\1", x[[9]]), NA)
d <- data.table(id = attr("gene_id"), name = attr("gene_name"), chr = x[[1]], start = x[[4]], end = x[[5]])
d <- d[!is.na(id)]
setorderv(d, c("id", "chr", "start", "end"))
d[, reach := cummax(end), by = .(id, chr)]
d[, block := cumsum(start > shift(reach, fill = 0) + 1), by = .(id, chr)]
b <- d[, .(len = max(end) - min(start) + 1), by = .(id, chr, block)]
b <- b[, .(len = sum(len)), by = .(id, chr)]
b <- b[, .(length = max(len)), by = id]
nm <- d[!is.na(name), .(gene_name = name[1]), by = id]
out <- merge(b, nm, by = "id", all.x = TRUE)
setnames(out, "id", "gene_id")
out[is.na(gene_name), gene_name := ""]
fwrite(out[, .(gene_id, gene_name, length)], file.path(opt$out, paste0(opt$species, "_lengths.tsv")), sep = "\t")
dst <- file.path(opt$out, paste0(opt$species, ".gtf.gz"))
if (grepl("\\.gz$", opt$gtf)) file.copy(opt$gtf, dst, overwrite = TRUE) else system2("gzip", c("-c", shQuote(opt$gtf)), stdout = dst)
message(sprintf("%s: %d genes, %d with a gene_name", opt$species, nrow(out), sum(out$gene_name != "")))
