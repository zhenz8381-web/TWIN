#!/usr/bin/env Rscript
# Rscript smr_build_db.R --species all --out smr_db
# --species: all | both (human + mouse) | comma list of human,mouse,rat,zebrafish,fly,worm,yeast,arabidopsis
# --merge yes: keep the databases already in terms.tsv.gz that are not rebuilt (for example --sources KEGG --merge yes)
# Needs: the org.*.db package of each species, GO.db, data.table and internet access
# (or the downloaded files placed in --raw under their original names).
options(stringsAsFactors = FALSE, timeout = 3600)

opt <- list(species = "both", out = "smr_db", sources = "GO,KEGG,Reactome,STRING",
            string_version = "12.5", string_score = "700", raw = "", merge = "no")
argv <- commandArgs(trailingOnly = TRUE)
if (length(argv) %% 2) stop("Arguments must be given as --key value")
for (i in seq(1, by = 2, length.out = length(argv) / 2)) {
  key <- sub("^--", "", argv[i])
  if (!key %in% names(opt)) stop("Unknown argument: ", argv[i])
  opt[[key]] <- argv[i + 1]
}
suppressPackageStartupMessages({
  library(data.table)
  library(AnnotationDbi)
})

info <- list(
  human = list(pkg = "org.Hs.eg.db", kegg = "hsa", taxon = "9606", reactome = "Homo sapiens", sym = "SYMBOL", ens = "ENSEMBL"),
  mouse = list(pkg = "org.Mm.eg.db", kegg = "mmu", taxon = "10090", reactome = "Mus musculus", sym = "SYMBOL", ens = "ENSEMBL"),
  rat = list(pkg = "org.Rn.eg.db", kegg = "rno", taxon = "10116", reactome = "Rattus norvegicus", sym = "SYMBOL", ens = "ENSEMBL", fill = TRUE),
  zebrafish = list(pkg = "org.Dr.eg.db", kegg = "dre", taxon = "7955", reactome = "Danio rerio", sym = "SYMBOL", ens = "ENSEMBL", fill = TRUE),
  fly = list(pkg = "org.Dm.eg.db", kegg = "dme", taxon = "7227", reactome = "Drosophila melanogaster", sym = "SYMBOL", ens = "FLYBASE", fill = TRUE),
  worm = list(pkg = "org.Ce.eg.db", kegg = "cel", taxon = "6239", reactome = "Caenorhabditis elegans", sym = "SYMBOL", ens = "WORMBASE", fill = TRUE),
  yeast = list(pkg = "org.Sc.sgd.db", kegg = "sce", taxon = "4932", reactome = "Saccharomyces cerevisiae", sym = "COMMON", ens = "ORF", fill = TRUE),
  arabidopsis = list(pkg = "org.At.tair.db", kegg = "ath", taxon = "3702", reactome = NA, sym = "SYMBOL", ens = "TAIR", fill = TRUE,
                     locus = "^AT[1-5CM]G[0-9][0-9][0-9][0-9][0-9]([.][0-9]+)?$")
)
species <- switch(opt$species, all = names(info), both = c("human", "mouse"), strsplit(opt$species, ",")[[1]])
if (!length(species) || !all(species %in% names(info))) stop("--species must be all, both or a comma list of: ", paste(names(info), collapse = ", "))
sources <- strsplit(opt$sources, ",")[[1]]
raw <- if (nzchar(opt$raw)) opt$raw else file.path(opt$out, "raw")
dir.create(raw, showWarnings = FALSE, recursive = TRUE)

fetch <- function(url, name) {
  f <- file.path(raw, name)
  if (!file.exists(f)) {
    tmp <- paste0(f, ".part")
    if (download.file(url, tmp, mode = "wb", quiet = TRUE) != 0) stop("Download failed: ", url)
    file.rename(tmp, f)
  }
  f
}

go_terms <- function(org) {
  x <- as.data.table(AnnotationDbi::select(org, keys = keys(org, "ENTREZID"), keytype = "ENTREZID",
                                           columns = c("GOALL", "ONTOLOGYALL")))
  x <- unique(x[!is.na(GOALL), .(db = paste0("GO_", ONTOLOGYALL), id = GOALL, gene = ENTREZID)])
  names <- AnnotationDbi::select(GO.db::GO.db, keys = unique(x$id), keytype = "GOID", columns = "TERM")
  x$name <- names$TERM[match(x$id, names$GOID)]
  x[!is.na(name)]
}

kegg_terms <- function(code) {
  link <- fread(fetch(paste0("https://rest.kegg.jp/link/pathway/", code), paste0("kegg_link_", code, ".tsv")),
                header = FALSE, sep = "\t")
  lst <- fread(fetch(paste0("https://rest.kegg.jp/list/pathway/", code), paste0("kegg_list_", code, ".tsv")),
               header = FALSE, sep = "\t", quote = "")
  id <- sub("^path:", "", link$V2)
  name <- sub(" - [^-]*$", "", lst$V2)
  gene <- sub("^[a-z]+:", "", link$V1)
  local <- !grepl("^[0-9]+$", gene)
  if (any(local)) {
    conv <- fread(fetch(paste0("https://rest.kegg.jp/conv/ncbi-geneid/", code), paste0("kegg_conv_", code, ".tsv")),
                  header = FALSE, sep = "\t")
    gene[local] <- sub("^ncbi-geneid:", "", conv$V2[match(link$V1[local], conv$V1)])
  }
  data.table(db = "KEGG", id = id, gene = gene,
             name = name[match(id, sub("^path:", "", lst$V1))])[!is.na(gene)]
}

reactome_terms <- function(organism) {
  x <- fread(fetch("https://reactome.org/download/current/NCBI2Reactome_All_Levels.txt", "NCBI2Reactome_All_Levels.txt"),
             header = FALSE, sep = "\t", quote = "", colClasses = "character")
  x <- x[x$V6 == organism]
  unique(data.table(db = "Reactome", id = x$V2, gene = x$V1, name = x$V4))
}

string_ppi <- function(taxon, genes = NULL, locus = NULL) {
  v <- opt$string_version
  get <- function(kind) {
    name <- sprintf("%s.protein.%s.v%s.txt.gz", taxon, kind, v)
    fetch(sprintf("https://stringdb-downloads.org/download/protein.%s.v%s/%s", kind, v, name), name)
  }
  links <- fread(cmd = paste("gzip -dc", shQuote(get("links")), "| awk -v", paste0("m=", as.numeric(opt$string_score)),
                             shQuote("NR == 1 || $3 >= m")), sep = " ")
  links <- links[links$protein1 < links$protein2]
  inf <- fread(cmd = paste("gzip -dc", shQuote(get("info"))), sep = "\t", quote = "")
  nm <- inf[[2]]
  if (!is.null(locus)) {
    name <- sprintf("%s.protein.aliases.v%s.txt.gz", taxon, v)
    f <- fetch(sprintf("https://stringdb-downloads.org/download/protein.aliases.v%s/%s", v, name), name)
    al <- tryCatch(fread(cmd = paste("gzip -dc", shQuote(f), "| awk -F'\\t'", shQuote(sprintf("$2 ~ /%s/", locus))),
                         sep = "\t", header = FALSE, quote = "", select = 1:2, colClasses = "character"),
                   error = function(e) NULL)
    n_map <- 0L
    if (!is.null(al) && nrow(al)) {
      al <- al[!duplicated(V1)]
      sym <- genes$symbol[match(sub("[.][0-9]+$", "", al$V2), genes$ensembl)]
      ix <- match(al$V1, inf[[1]])
      ok <- !is.na(sym) & !is.na(ix)
      nm[ix[ok]] <- sym[ok]
      n_map <- sum(ok)
    }
    message(sprintf("  STRING proteins mapped to a locus symbol: %d of %d", n_map, nrow(inf)))
    if (!n_map) message("WARNING: no STRING alias matched the locus pattern; preferred names are used")
  }
  data.table(gene1 = nm[match(links$protein1, inf[[1]])],
             gene2 = nm[match(links$protein2, inf[[1]])], score = links$combined_score)
}

attempt <- function(label, expr) tryCatch(expr, error = function(e) {
  message("WARNING: ", label, " skipped: ", conditionMessage(e))
  NULL
})

for (sp in species) {
  s <- info[[sp]]
  message("Building ", sp)
  suppressPackageStartupMessages(library(s$pkg, character.only = TRUE))
  org <- get(s$pkg)
  dir <- file.path(opt$out, sp)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  genes <- as.data.table(AnnotationDbi::select(org, keys = keys(org, "ENTREZID"), keytype = "ENTREZID",
                                               columns = unique(c(s$sym, s$ens))))
  genes <- genes[, .(entrez = ENTREZID, symbol = get(s$sym), ensembl = get(s$ens))]
  if (isTRUE(s$fill)) genes[is.na(symbol), symbol := ensembl]
  fwrite(genes, file.path(dir, "genes.tsv"), sep = "\t")
  want_terms <- any(c("GO", "KEGG", "Reactome") %in% sources)
  if (want_terms) {
    terms <- rbindlist(list(
      if ("GO" %in% sources) attempt("GO", go_terms(org)),
      if ("KEGG" %in% sources) attempt("KEGG", kegg_terms(s$kegg)),
      if ("Reactome" %in% sources) {
        if (is.na(s$reactome)) message("NOTE: Reactome has no pathways for ", sp, "; skipped") else attempt("Reactome", reactome_terms(s$reactome))
      }
    ), use.names = TRUE)
    if (!nrow(terms)) stop("No gene sets were built for ", sp)
    old <- file.path(dir, "terms.tsv.gz")
    if (opt$merge == "yes" && file.exists(old)) {
      prev <- fread(cmd = paste("gzip -dc", shQuote(old)), sep = "\t", quote = "", colClasses = "character")
      terms <- rbind(prev[!db %in% unique(terms$db)], terms[, .(db, id, name, gene)], use.names = TRUE)
    }
    fwrite(terms[, .(db, id, name, gene)], file.path(dir, "terms.tsv.gz"), sep = "\t")
  }
  if ("STRING" %in% sources) {
    ppi <- attempt("STRING", string_ppi(s$taxon, genes, s$locus))
    if (!is.null(ppi)) {
      fwrite(ppi, file.path(dir, "ppi.tsv.gz"), sep = "\t")
      message(sprintf("  STRING: %d edges, %.1f%% of interacting genes found in genes.tsv symbols", nrow(ppi),
                      100 * mean(unique(c(ppi$gene1, ppi$gene2)) %in% genes$symbol)))
    }
  }
  if (want_terms) {
    writeLines(c(paste("built", Sys.Date()), paste(s$pkg, packageVersion(s$pkg)), paste("STRING", opt$string_version),
                 paste(names(table(terms$db)), "terms", terms[, uniqueN(id), by = db][order(db)]$V1)),
               file.path(dir, "version.txt"))
  }
}
message("Done: ", opt$out)
