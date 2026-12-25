#!/usr/bin/env Rscript
# Rscript smr_pipeline.R --counts counts.txt --group group.txt --lengths lengths.txt|genes.gtf[.gz] --outdir result
options(stringsAsFactors = FALSE)

defaults <- list(
  counts = NULL, group = NULL, lengths = NULL, outdir = "smr_result", exp = "T", ctr = "N",
  coverage = "0.90", threshold = "0.5", smr_fdr = "0.05",
  input = "counts", deg = "yes", fc = "2", padj = "0.05", deg_min = "2", deg_methods = "all"
)

parse_args <- function(argv) {
  opt <- defaults
  i <- 1
  while (i <= length(argv)) {
    a <- argv[i]
    if (!grepl("^--", a)) stop("Unrecognized argument: ", a)
    key <- sub("^--", "", a)
    if (grepl("=", key, fixed = TRUE)) {
      val <- sub("^[^=]*=", "", key)
      key <- sub("=.*$", "", key)
      i <- i + 1
    } else {
      if (i == length(argv)) stop("Missing value for argument: ", a)
      val <- argv[i + 1]
      i <- i + 2
    }
    if (!key %in% names(defaults)) stop("Unknown argument: --", key)
    opt[[key]] <- val
  }
  if (!opt$input %in% c("counts", "tpm")) stop("--input must be one of: counts, tpm")
  for (k in c("counts", "group", if (opt$input == "counts") "lengths")) {
    if (is.null(opt[[k]])) stop("Missing required argument: --", k)
    if (!file.exists(opt[[k]])) stop("File not found: ", opt[[k]])
  }
  num <- function(k, lo, hi) {
    v <- suppressWarnings(as.numeric(opt[[k]]))
    if (is.na(v) || v < lo || v > hi) stop("--", k, " must be within [", lo, ", ", hi, "]")
    v
  }
  opt$coverage <- num("coverage", 0.8, 0.99)
  opt$threshold <- num("threshold", 0.05, 0.95)
  opt$smr_fdr <- num("smr_fdr", 0.01, 0.1)
  if (!any(abs(opt$smr_fdr - c(0.01, 0.05, 0.1)) < 1e-9)) stop("--smr_fdr must be one of: 0.01, 0.05, 0.1")
  opt$fc <- num("fc", 1, 1e6)
  opt$padj <- num("padj", 1e-300, 1)
  opt$deg_min <- num("deg_min", 1, 3)
  choices <- list(deg = c("yes", "no"), input = c("counts", "tpm"), deg_methods = c("all", "fast"))
  for (k in names(choices))
    if (!opt[[k]] %in% choices[[k]]) stop("--", k, " must be one of: ", paste(choices[[k]], collapse = ", "))
  if (opt$exp == opt$ctr) stop("--exp and --ctr must differ")
  opt
}

read_counts <- function(f, tpm = FALSE) {
  d <- data.table::fread(f, header = TRUE, colClasses = list(character = 1L), data.table = FALSE, check.names = FALSE)
  id <- as.character(d[[1]])
  m <- d[, -1, drop = FALSE]
  if (anyDuplicated(id)) stop("Duplicated gene IDs in counts")
  if (anyDuplicated(names(m))) stop("Duplicated sample names in counts")
  if (!all(vapply(m, is.numeric, logical(1)))) stop("Counts contain non-numeric columns")
  m <- as.matrix(m)
  if (anyNA(m) || any(m < 0)) stop("Matrix contains NA or negative values")
  if (!tpm && any(m != round(m)))
    stop("Counts must be non-negative integers (raw counts, not TPM/FPKM)")
  rownames(m) <- id
  m
}

read_group <- function(f, samples, exp, ctr) {
  g <- data.table::fread(f, header = TRUE, colClasses = "character", data.table = FALSE, check.names = FALSE)
  if (!"group_list" %in% names(g)) stop("The group file has no group_list column")
  id <- as.character(g[[1]])
  if (anyDuplicated(id)) stop("Duplicated sample names in the group file")
  lab <- as.character(g$group_list)
  keep <- lab %in% c(exp, ctr)
  id <- id[keep]
  lab <- lab[keep]
  miss <- setdiff(id, samples)
  if (length(miss)) stop("Samples missing from counts: ", paste(head(miss, 5), collapse = ", "))
  data.frame(group_list = factor(lab, levels = c(ctr, exp)), row.names = id)
}

gtf_lengths <- function(f) {
  x <- data.table::fread(cmd = paste(if (grepl("\\.gz$", f)) "gzip -dc" else "cat", shQuote(f), "| awk -F'\t' '!/^#/ && $3 == \"exon\"'"),
                         sep = "\t", header = FALSE, quote = "")
  if (!nrow(x)) stop("The GTF has no exon records")
  x <- x[x[[3]] == "exon", ]
  attr <- function(key) ifelse(grepl(paste0(key, " \""), x[[9]]),
                               sub(paste0(".*", key, " \"([^\"]*)\".*"), "\\1", x[[9]]), NA)
  gid <- attr("gene_id")
  merged <- function(id) {
    d <- data.table::data.table(id = id, chr = x[[1]], start = x[[4]], end = x[[5]])
    d <- d[!is.na(d$id), ]
    data.table::setorderv(d, c("id", "chr", "start", "end"))
    d[, reach := cummax(end), by = .(id, chr)]
    d[, block := cumsum(start > data.table::shift(reach, fill = 0) + 1), by = .(id, chr)]
    b <- d[, .(len = max(end) - min(start) + 1), by = .(id, chr, block)]
    b <- b[, .(len = sum(len)), by = .(id, chr)]
    b <- b[, .(len = max(len)), by = id]
    setNames(b$len, b$id)
  }
  list(gene_id = merged(gid), gene_name = merged(attr("gene_name")))
}

get_lengths <- function(f, genes) {
  strip <- function(v) sub("^(ENS[A-Z]*G[0-9]+)\\.[0-9]+$", "\\1", v)
  if (grepl("\\.gtf(\\.gz)?$", f, ignore.case = TRUE)) {
    tabs <- gtf_lengths(f)
  } else {
    d <- data.table::fread(f, header = TRUE, colClasses = list(character = 1L), data.table = FALSE)
    col <- match("length", tolower(names(d)))
    if (is.na(col)) col <- ncol(d)
    len <- as.numeric(d[[col]])
    if (all(c("gene_id", "gene_name") %in% names(d))) {
      nm <- d[!is.na(d$gene_name) & d$gene_name != "", ]
      nl <- as.numeric(nm[[col]])
      nl <- c(tapply(nl, nm$gene_name, max))
      tabs <- list(gene_id = setNames(len, d$gene_id), gene_name = nl)
    } else {
      tabs <- list(table = setNames(len, as.character(d[[1]])))
    }
  }
  hits <- lapply(tabs, function(v) unname(v[match(strip(genes), strip(names(v)))]))
  len <- hits[[which.max(vapply(hits, function(h) sum(!is.na(h)), numeric(1)))]]
  len[!is.na(len) & len <= 0] <- NA
  setNames(len, genes)
}

to_tpm <- function(x, len) {
  r <- x / len
  t(t(r) / colSums(r)) * 1e6
}

row_sort <- function(X) matrix(X[order(row(X), X)], nrow = nrow(X), byrow = TRUE)

drop_outliers <- function(X) {
  n <- ncol(X)
  S <- row_sort(X)
  n4 <- floor((n + 3) / 2) / 2
  q1 <- 0.5 * (S[, floor(n4)] + S[, ceiling(n4)])
  q3 <- 0.5 * (S[, floor(n + 1 - n4)] + S[, ceiling(n + 1 - n4)])
  step <- 1.5 * (q3 - q1)
  bad <- X < (q1 - step) | X > (q3 + step)
  for (i in which(rowSums(bad) > 0)) X[i, bad[i, ]] <- mean(X[i, !bad[i, ]])
  X
}

smr <- function(tpm, group, exp, ctr, opt) {
  N <- drop_outliers(tpm[, rownames(group)[group$group_list == ctr], drop = FALSE])
  D <- drop_outliers(tpm[, rownames(group)[group$group_list == exp], drop = FALSE])
  nN <- ncol(N)
  nD <- ncol(D)
  k <- floor(opt$coverage * nN + 1e-9)
  if (k < 2) stop("Too few control samples for --coverage ", opt$coverage)
  S <- row_sort(N)
  w <- nN - k + 1
  lo <- S[, seq_len(w), drop = FALSE]
  hi <- S[, k:nN, drop = FALSE]
  best <- cbind(seq_len(nrow(S)), max.col(-(hi - lo), ties.method = "first"))
  low <- lo[best]
  high <- hi[best]
  status <- (D > high) - (D < low)
  dimnames(status) <- dimnames(D)
  side <- function(a, b) {
    p <- phyper(a - 1, a + b, nN + nD - a - b, nD, lower.tail = FALSE)
    list(n = a, frac = a / nD, p = p)
  }
  up <- side(rowSums(D > high), rowSums(N > high))
  down <- side(rowSums(D < low), rowSums(N < low))
  g <- nrow(D)
  q <- p.adjust(c(up$p, down$p), "BH")
  up$fdr <- q[seq_len(g)]
  down$fdr <- q[g + seq_len(g)]
  up$call <- up$frac > opt$threshold + 1e-9 & up$fdr < opt$smr_fdr
  down$call <- down$frac > opt$threshold + 1e-9 & down$fdr < opt$smr_fdr
  trend <- rep("NOT", g)
  trend[down$call & !up$call] <- "DOWN"
  trend[up$call & !down$call] <- "UP"
  both <- up$call & down$call
  trend[both & up$n > down$n] <- "UP"
  trend[both & up$n < down$n] <- "DOWN"
  res <- data.frame(trend = trend, low = low, high = high,
                    n_up = up$n, frac_up = up$frac, p_up = up$p, fdr_up = up$fdr,
                    n_down = down$n, frac_down = down$frac, p_down = down$p, fdr_down = down$fdr,
                    score = up$frac - down$frac,
                    frac = ifelse(trend == "UP", up$frac, ifelse(trend == "DOWN", down$frac, pmax(up$frac, down$frac))),
                    row.names = rownames(tpm))
  list(res = res, status = status)
}

run_deg <- function(counts, group, exp, ctr, opt, outdir) {
  suppressPackageStartupMessages({
    library(DESeq2)
    library(edgeR)
    library(limma)
  })
  cut <- log2(opt$fc)
  g <- group$group_list
  keep <- edgeR::filterByExpr(counts, group = g)
  counts <- counts[keep, , drop = FALSE]
  message("NOTE: ", sum(keep), " genes passed the expression filter for conventional DEG")
  design <- model.matrix(~g)
  tidy <- function(d, fc, p, padj) {
    r <- data.frame(log2FC = d[[fc]], p = d[[p]], padj = d[[padj]], row.names = rownames(d))
    r <- na.omit(r)
    r$significance <- ifelse(r$padj < opt$padj & abs(r$log2FC) > cut,
                             ifelse(r$log2FC > 0, "UP", "DOWN"), "NOT")
    r[order(r$padj), ]
  }
  a <- NULL
  if (opt$deg_methods == "all") {
    dds <- DESeqDataSetFromMatrix(counts, group, ~group_list)
    dds <- DESeq(dds, quiet = TRUE)
    a <- as.data.frame(results(dds, contrast = c("group_list", exp, ctr)))
    rm(dds); invisible(gc())
    tick("DESeq2")
  }
  dge <- calcNormFactors(DGEList(counts = counts), method = "TMM")
  e <- estimateDisp(dge, design, robust = TRUE)
  fit <- glmQLFit(e, design, robust = TRUE)
  b <- topTags(glmQLFTest(fit, coef = 2), n = Inf)$table
  rm(fit, e); invisible(gc())
  tick("edgeR")
  pdf(file.path(outdir, "voom_plot.pdf"))
  v <- voom(dge, design, plot = TRUE, normalize.method = "quantile")
  invisible(dev.off())
  cc <- topTable(eBayes(lmFit(v, design)), coef = 2, n = Inf)
  tick("limma_voom")
  res <- list(edgeR = tidy(b, "logFC", "PValue", "FDR"), limma_voom = tidy(cc, "logFC", "P.Value", "adj.P.Val"))
  if (!is.null(a)) res <- c(list(DESeq2 = tidy(a, "log2FoldChange", "pvalue", "padj")), res)
  res
}

consensus <- function(deg, genes, min_methods) {
  sig <- sapply(deg, function(d) {
    s <- d$significance[match(genes, rownames(d))]
    ifelse(is.na(s), "NOT", s)
  })
  up <- rowSums(sig == "UP")
  down <- rowSums(sig == "DOWN")
  call <- ifelse(up >= min_methods & up > down, "UP",
                 ifelse(down >= min_methods & down > up, "DOWN", "NOT"))
  data.frame(sig, n_up = up, n_down = down, consensus = call, row.names = genes)
}

venn_panel <- function(a, b, title) {
  library(grid)
  both <- length(intersect(a, b))
  ca <- "#4F587D"; cb <- "#C68DC0"
  grid.text(title, y = 0.9, gp = gpar(fontsize = 14, fontface = "bold", col = "#14365d"))
  grid.circle(x = 0.38, y = 0.5, r = unit(0.30, "snpc"), gp = gpar(col = ca, fill = adjustcolor(ca, 0.28), lwd = 2.5))
  grid.circle(x = 0.62, y = 0.5, r = unit(0.30, "snpc"), gp = gpar(col = cb, fill = adjustcolor(cb, 0.28), lwd = 2.5))
  grid.text(format(c(length(a) - both, both, length(b) - both), big.mark = ","), x = c(0.23, 0.50, 0.77), y = 0.5,
            gp = gpar(fontsize = 15, fontface = "bold", col = "#1e293b"))
  grid.text(c("SMR trend genes", "Consensus DEG"), x = c(0.26, 0.74), y = 0.12, gp = gpar(col = c(ca, cb), fontsize = 11.5, fontface = "bold"))
}

draw_venn <- function(trend, deg) {
  library(grid)
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(1, 3)))
  sets <- list(All = c("UP", "DOWN"), UP = "UP", DOWN = "DOWN")
  for (i in seq_along(sets)) {
    pushViewport(viewport(layout.pos.col = i))
    venn_panel(names(trend)[trend %in% sets[[i]]], names(deg)[deg %in% sets[[i]]], names(sets)[i])
    popViewport()
  }
}

write_tab <- function(d, f) data.table::fwrite(data.frame(gene = rownames(d), d, check.names = FALSE),
                                               f, sep = "\t", quote = FALSE)

.t <- new.env()
.t$last <- Sys.time()
tick <- function(label) {
  now <- Sys.time()
  message(sprintf("TIME\t%s\t%.0f", label, as.numeric(difftime(now, .t$last, units = "secs"))))
  .t$last <- now
}

main <- function(argv) {
  opt <- parse_args(argv)
  suppressPackageStartupMessages(library(data.table))
  exp <- opt$exp
  ctr <- opt$ctr
  dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
  out <- function(f) file.path(opt$outdir, f)

  tpm_in <- opt$input == "tpm"
  if (tpm_in && opt$deg == "yes") { message("NOTE: --input tpm has no raw counts; DEG analysis skipped"); opt$deg <- "no" }
  counts <- read_counts(opt$counts, tpm_in)
  tick("read")
  group <- read_group(opt$group, colnames(counts), exp, ctr)
  counts <- counts[, rownames(group), drop = FALSE]
  n <- table(group$group_list)
  if (any(n < 3)) stop("Each group needs at least 3 samples")
  if (any(n < 20)) message("WARNING: fewer than 20 samples in a group; SMR results are unreliable (50+ recommended)")

  zero <- sapply(c(ctr, exp), function(g) rowMeans(counts[, group$group_list == g, drop = FALSE] == 0))
  ok <- zero <= 0.5
  keep <- ok[, 1] & ok[, 2]
  counts <- counts[keep, , drop = FALSE]
  if (!nrow(counts)) stop("No genes left after filtering")

  if (!tpm_in) {
    len <- get_lengths(opt$lengths, rownames(counts))
    has_len <- !is.na(len)
    if (mean(has_len) < 0.5) stop("Gene lengths found for only ", sum(has_len), " of ", length(len), " genes; check gene ID type")
    if (any(!has_len)) {
      message("NOTE: ", sum(!has_len), " of ", length(len), " genes (", round(100 * mean(!has_len), 1), "%) have no length in the annotation and were removed; their IDs are in genes_without_length.txt")
      writeLines(rownames(counts)[!has_len], out("genes_without_length.txt"))
      counts <- counts[has_len, , drop = FALSE]
      len <- len[has_len]
    }
    if (any(colSums(counts) == 0)) stop("Some samples have zero total counts")
  }
  tpm <- if (tpm_in) counts else to_tpm(counts, len)
  write_tab(as.data.frame(round(tpm, 4)), out("tpm.txt"))

  tick("tpm")
  s <- smr(tpm, group, exp, ctr, opt)
  tick("smr")
  write_tab(s$res, out("trend.txt"))
  write_tab(as.data.frame(s$status), out("sample_status.txt"))
  genes <- rownames(s$res)[s$res$trend != "NOT"]
  if (length(genes)) {
    m <- data.frame(t(round(tpm[genes, , drop = FALSE], 4)), check.names = FALSE)
    m$group <- as.integer(group$group_list == exp)
    data.table::fwrite(data.frame(sample = rownames(group), m, check.names = FALSE), out("data_model.txt"), sep = "\t")
  }

  info <- c(genes_tested = nrow(counts), control = n[[ctr]], case = n[[exp]],
            trend_up = sum(s$res$trend == "UP"), trend_down = sum(s$res$trend == "DOWN"))
  pct <- 100 * mean(s$res$trend != "NOT")
  info <- c(info, trend_pct_of_tested = round(pct, 1))
  if (pct > 40) message("WARNING: ", round(pct, 1), "% of tested genes were called. With large or heterogeneous case groups ",
                        "a lower threshold calls many genes with small shifts; consider a higher --threshold, or rank by 'frac' in trend.txt.")

  used <- c(unlist(opt[names(defaults)]), outlier = "both groups", scale = "linear TPM", expression_filter = "zero fraction <= 0.5 in both groups",
            smr_test = "one-sided Fisher, BH over UP and DOWN tests combined", call_rule = "outside fraction > threshold and FDR < cutoff")
  writeLines(paste(names(used), used, sep = "\t"), out("params.txt"))
  writeLines(paste(names(info), info, sep = "\t"), out("run_summary.txt"))

  deg <- NULL
  if (opt$deg == "yes") {
    s$status <- NULL; rm(tpm); invisible(gc())
    deg <- tryCatch(run_deg(counts, group, exp, ctr, opt, opt$outdir), error = function(e) {
      message("WARNING: conventional DEG analysis failed (", conditionMessage(e), "); SMR results are not affected")
      NULL
    })
    if (is.null(deg)) opt$deg <- "no"
  }
  if (!is.null(deg)) {
    for (m in names(deg)) write_tab(deg[[m]], out(paste0("DEG_", m, ".txt")))
    con <- consensus(deg, rownames(counts), min(opt$deg_min, length(deg)))
    write_tab(con, out("DEG_consensus.txt"))

    tr <- setNames(s$res$trend, rownames(s$res))
    dg <- setNames(con$consensus, rownames(con))
    class <- ifelse(tr != "NOT" & dg != "NOT", ifelse(tr == dg, "shared", "opposite"),
                    ifelse(tr != "NOT", "trend_only", ifelse(dg != "NOT", "DEG_only", "neither")))
    cmp <- data.frame(trend = tr, DEG = dg, class = class, row.names = names(tr))
    write_tab(cmp[class != "neither", ], out("compare_genes.txt"))

    row <- function(set) {
      a <- tr %in% set
      b <- dg %in% set
      i <- sum(tr %in% set & tr == dg)
      u <- sum(a | b)
      data.frame(TrendGene = sum(a), DEG = sum(b), overlap = i,
                 trend_only = sum(a) - i, DEG_only = sum(b) - i,
                 jaccard = if (u) i / u else NA,
                 p_overlap = if (sum(a) && sum(b)) phyper(i - 1, sum(b), length(tr) - sum(b), sum(a), lower.tail = FALSE) else NA)
    }
    summary <- rbind(All = row(c("UP", "DOWN")), UP = row("UP"), DOWN = row("DOWN"))
    summary["All", c("trend_only", "DEG_only")] <- c(sum(class == "trend_only"), sum(class == "DEG_only"))
    data.table::fwrite(data.frame(direction = rownames(summary), summary), out("compare_summary.txt"), sep = "\t", na = "NA")

    pdf(out("venn.pdf"), width = 12, height = 4.5)
    draw_venn(tr, dg)
    invisible(dev.off())
    png(out("venn.png"), width = 2400, height = 900, res = 200)
    draw_venn(tr, dg)
    invisible(dev.off())
    if (tryCatch({ svg(out("venn.svg"), width = 12, height = 4.5); TRUE }, error = function(e) FALSE)) {
      draw_venn(tr, dg)
      invisible(dev.off())
    }

    info <- c(info, DEG_up = sum(dg == "UP"), DEG_down = sum(dg == "DOWN"),
              overlap_up = summary["UP", "overlap"], overlap_down = summary["DOWN", "overlap"],
              opposite = sum(class == "opposite"))
    print(summary, digits = 3)
  }

  used <- c(unlist(opt[names(defaults)]), outlier = "both groups", scale = "linear TPM", expression_filter = "zero fraction <= 0.5 in both groups",
            smr_test = "one-sided Fisher, BH over UP and DOWN tests combined", call_rule = "outside fraction > threshold and FDR < cutoff")
  writeLines(paste(names(used), used, sep = "\t"), out("params.txt"))
  writeLines(paste(names(info), info, sep = "\t"), out("run_summary.txt"))
  message("Done: ", opt$outdir)
}

main(commandArgs(trailingOnly = TRUE))
