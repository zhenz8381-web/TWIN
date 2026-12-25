#!/usr/bin/env Rscript
# Input matrices are the matched rows and columns before SMR-specific filters.
options(stringsAsFactors=FALSE)
defaults <- list(indir=NULL, species=NULL, db="smr_db", outdir="", clinical="",
                 expr=NULL, group=NULL, input=NULL, seed="1", ppi_seed="123",
                 p="0.01",
                 q="0.05",
                 min_overlap="3",
                 min_ef="1.0",
                 min_size="10",
                 max_size="500",
                 kappa="0.3",
                 top="20",
                 gsea_min="15",
                 gsea_max="500",
                 gsea_q="0.05",
                 ppi_score="700",
                 ppi_resolution="1.0",
                 ppi_min="5",
                 ppi_top="10",
                 heat_up="25",
                 heat_down="25",
                 path_up="10",
                 path_down="10")

parse_args <- function(argv) {
  opt <- defaults
  if (length(argv) %% 2) stop("Arguments must be given as --key value")
  for (i in seq(1, by = 2, length.out = length(argv) / 2)) {
    key <- sub("^--", "", argv[i])
    if (!key %in% names(defaults)) stop("Unknown argument: ", argv[i])
    opt[[key]] <- argv[i + 1]
  }
  if (is.null(opt$indir)) stop("Missing required argument: --indir")
  if (is.null(opt$species) || !grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$", opt$species)) stop("Invalid --species")
  for (k in setdiff(names(defaults), c("indir", "species", "db", "outdir", "clinical","expr","group","input"))) {
    opt[[k]] <- suppressWarnings(as.numeric(opt[[k]]))
    if (is.na(opt[[k]])) stop("--", k, " must be numeric")
  }
  if (is.null(opt$expr) || is.null(opt$group) || is.null(opt$input) || !opt$input %in% c("counts","tpm"))
    stop("Supply --expr, --group and --input counts|tpm.")
  check <- function(key,lo,hi,integer=FALSE) {
    v <- opt[[key]]
    if(!is.finite(v) || v<lo || v>hi || (integer && v!=floor(v))) stop("Invalid --",key)
  }
  check("p",0.001,0.05,FALSE)
  check("q",0.001,0.1,FALSE)
  check("min_overlap",1,50,TRUE)
  check("min_ef",1,5,FALSE)
  check("min_size",5,100,TRUE)
  check("max_size",100,2000,TRUE)
  check("kappa",0.1,0.9,FALSE)
  check("top",5,50,TRUE)
  check("gsea_min",5,100,TRUE)
  check("gsea_max",100,2000,TRUE)
  check("gsea_q",0.001,0.1,FALSE)
  check("ppi_score",1,1000,TRUE)
  check("ppi_resolution",0.5,2,FALSE)
  check("ppi_min",3,100,TRUE)
  check("ppi_top",1,100,TRUE)
  check("heat_up",5,100,TRUE)
  check("heat_down",5,100,TRUE)
  check("path_up",3,30,TRUE)
  check("path_down",3,30,TRUE)
  if (!nzchar(opt$outdir)) opt$outdir <- file.path(opt$indir, "downstream")
  opt
}

PAL <- c("#4F587D", "#C68DC0", "#776B97", "#70ACDE", "#D85B59", "#F5CC7D", "#5271AE", "#FFA660", "#C2E0EE", "#DBC8ED",
         "#CC5A6A", "#83B4D9", "#196ab1", "#f68f58", "#E38B8B", "#5e9bd6", "#de512c", "#B7C4D9", "#4E79A7", "#bdd9e0")
DB_COL <- c(GO_BP = "#4E79A7", GO_CC = "#83B4D9", GO_MF = "#B7C4D9", KEGG = "#E38B8B", Reactome = "#CC5A6A")

tsv <- function(d, f) data.table::fwrite(d, f, sep = "\t", quote = FALSE, na = "NA")
short <- function(s, n = 55) ifelse(nchar(s) > n, paste0(substr(s, 1, n - 3), "..."), s)

.fig <- new.env()
png_open <- function(f, w, h) {
  png(f, width = w, height = h, units = "in", res = 180)
  dev.control("enable")
  .fig$f <- f; .fig$w <- w; .fig$h <- h
}
open_dev <- function(base, ext, w, h) tryCatch({
  f <- paste0(base, ".", ext)
  switch(ext, png = png(f, width = w, height = h, units = "in", res = 180), pdf = pdf(f, width = w, height = h),
         svg = svg(f, width = w, height = h))
  TRUE
}, error = function(e) FALSE)
fig_close <- function() {
  p <- tryCatch(recordPlot(), error = function(e) NULL)
  dev.off()
  if (is.null(p)) return(invisible())
  base <- sub("\\.png$", "", .fig$f)
  for (ext in c("pdf", "svg"))
    if (open_dev(base, ext, .fig$w, .fig$h)) {
      tryCatch(replayPlot(p), error = function(e) NULL)
      dev.off()
    }
}
save_grid <- function(gt, base, w, h) {
  for (ext in c("png", "pdf", "svg"))
    if (open_dev(base, ext, w, h)) {
      tryCatch({ grid::grid.newpage(); grid::grid.draw(gt) }, finally=dev.off())
    }
}
.t <- new.env()
.t$last <- Sys.time()
tick <- function(label) {
  now <- Sys.time()
  message(sprintf("TIME\t%s\t%.0f", label, as.numeric(difftime(now, .t$last, units = "secs"))))
  .t$last <- now
}

kappa_matrix <- function(sets,universe) {
  g <- unlist(sets,use.names=FALSE)
  M <- Matrix::sparseMatrix(i=match(g,universe),j=rep(seq_along(sets),lengths(sets)),
                            x=1,dims=c(length(universe),length(sets)))
  n <- as.double(length(universe)); sizes <- as.double(lengths(sets))
  prod <- outer(sizes,sizes)
  k <- 2*(n*as.matrix(Matrix::crossprod(M))-prod)/(n*outer(sizes,sizes,"+")-2*prod)
  k[!is.finite(k)] <- 0
  k
}

# Common input helpers. IDs must never pass through floating-point conversion.
read_tab <- function(path, ...) {
  if (!file.exists(path)) stop("Missing file: ", basename(path))
  args <- list(header=TRUE, data.table = FALSE, check.names = FALSE, sep = "\t", quote = "", ...)
  if (endsWith(path, ".gz")) args$cmd <- paste("gzip -dc", shQuote(path)) else args$file <- path
  do.call(data.table::fread, args)
}
read_mat <- function(path,signed=FALSE) {
  d <- read_tab(path, colClasses=list(character=1L))
  x <- as.matrix(d[,-1,drop=FALSE])
  rownames(x) <- d[[1]]
  if (!is.numeric(x) || any(!is.finite(x)) || (!signed && any(x < 0))) stop("Expected non-negative finite expression values.")
  x
}
msg <- function(...) message("NOTE: ", ...)
safe <- function(label, expr) {
  before <- dev.cur()
  tryCatch(expr, error=function(e) {
    while (dev.cur() != before && dev.cur() > 1L) dev.off()
    reason <- gsub("[\r\n\t]+"," ",conditionMessage(e))
    message("WARNING: ",label," failed. ",reason)
    .errors[[label]] <- reason
    NULL
  })
}
.errors <- new.env()
map_genes <- function(ids, genes) {
  clean <- sub("^(ENS[A-Z]*G[0-9]+)\\.[0-9]+$", "\\1", ids)
  m <- rep(NA_integer_,length(ids))
  for (col in c("ensembl","entrez","symbol")) {
    ix <- which(is.na(m))
    m[ix] <- match(clean[ix], genes[[col]])
  }
  data.frame(id=ids,entrez=genes$entrez[m],symbol=genes$symbol[m])
}
# Both per-job and prebuilt caches use the installed GO.db release.
go_depths <- function() {
  parents <- c(as.list(GO.db::GOBPPARENTS),as.list(GO.db::GOMFPARENTS),as.list(GO.db::GOCCPARENTS))
  root <- c("GO:0008150","GO:0003674","GO:0005575")
  children <- rep(names(parents), lengths(parents))
  rel <- tolower(gsub("[^A-Za-z]","",unlist(lapply(parents, function(v)
    if (is.null(names(v))) rep("",length(v)) else names(v)),use.names=FALSE)))
  par <- unlist(parents,use.names=FALSE)
  ok <- rel %in% c("isa","partof") & !is.na(par)
  kids <- split(children[ok],par[ok])
  d <- setNames(rep(NA_integer_,length(parents)), names(parents))
  d[root] <- 0L
  frontier <- root; level <- 0L
  while (length(frontier)) {
    next_ids <- unique(unlist(kids[frontier],use.names=FALSE))
    frontier <- next_ids[is.na(d[next_ids])]
    level <- level+1L
    if (length(frontier)) d[frontier] <- level
  }
  if (sum(is.finite(d)) < 100L) stop("GO parent relationship names could not be resolved.")
  d
}
load_depths <- function(db) {
  f <- file.path(db,paste0("go_depth_",utils::packageVersion("GO.db"),".tsv"))
  if (!file.exists(f)) return(go_depths())
  z <- read_tab(f)
  setNames(z$depth,z$id)
}
# The cache stores full annotation, without job-specific size or background filters.
ora_annotation_schema <- 1L

ora_read_terms <- function(path) {
  terms <- read_tab(path,colClasses="character")
  if (!all(c("db","id","gene","name") %in% names(terms)))
    stop("ORA annotation lacks a required field: db, id, gene, or name")
  terms <- terms[!is.na(terms$gene) & nzchar(terms$gene) & !is.na(terms$id) & !is.na(terms$db),]
  terms <- terms[!duplicated(terms[c("db","id","gene")]),]
  terms$name[is.na(terms$name)] <- terms$id[is.na(terms$name)]
  terms
}

ora_build_index <- function(terms) {
  lapply(split(terms,terms$db),function(anno) {
    genes <- unique(anno$gene)
    ids <- sort(unique(anno$id))
    Matrix::sparseMatrix(i=match(anno$gene,genes), j=match(anno$id,ids),
        x=rep(1,nrow(anno)), dims=c(length(genes),length(ids)),
        dimnames=list(genes,ids), repr="C")
  })
}

ora_annotation_signature <- function(path) {
  meta <- file.info(path)
  if (is.na(meta$size) || isTRUE(meta$isdir)) stop("Missing annotation: ",path)
  list(bytes=meta$size, modified=as.numeric(meta$mtime))
}

ora_cache_path <- function(path) file.path(dirname(path),"ora_annotation_v7.rds")

ora_cached_annotation <- function(cache, signature) {
  # Register sparse-matrix methods before deserializing or subsetting the cache.
  if (!file.exists(cache)) return(NULL)
  loadNamespace("Matrix")
  entry <- tryCatch(readRDS(cache),error=function(e) {
    msg("ORA annotation cache unreadable. Using the source annotation. ",conditionMessage(e))
    NULL
  })
  if (!is.list(entry) || !identical(entry$schema,ora_annotation_schema) ||
      !identical(entry$source,signature) || !is.data.frame(entry$terms) ||
      !is.list(entry$index)) return(NULL)
  entry
}

ora_build_cache <- function(path) {
  signature <- ora_annotation_signature(path)
  cache <- ora_cache_path(path)
  if (!is.null(ora_cached_annotation(cache,signature))) return(invisible(cache))
  terms <- ora_read_terms(path)
  index <- ora_build_index(terms)
  entry <- list(schema=ora_annotation_schema,source=signature,terms=terms,index=index)
  tmp <- tempfile(".ora_annotation_v7-",tmpdir=dirname(cache))
  on.exit(unlink(tmp),add=TRUE)
  saveRDS(entry,tmp,compress=FALSE)
  if (!identical(ora_annotation_signature(path),signature))
    stop("Annotation changed during cache build: ",path)
  if (!Sys.chmod(tmp,mode="0644",use_umask=FALSE) || !file.rename(tmp,cache))
    stop("Cannot publish ORA annotation cache: ",cache)
  invisible(cache)
}

ora_load_annotation <- function(path) {
  signature <- ora_annotation_signature(path)
  entry <- ora_cached_annotation(ora_cache_path(path),signature)
  if (!is.null(entry) && identical(ora_annotation_signature(path),signature)) {
    entry$mode <- "rds_cache"
    return(entry)
  }
  # Older deployments and cache permission failures retain a working source path.
  msg("ORA annotation cache missing or stale. Reading terms.tsv.gz.")
  terms <- ora_read_terms(path)
  list(terms=terms,index=ora_build_index(terms),mode="tsv_fallback")
}

# Match query and background to each database BEFORE applying the tested size range.
make_libraries <- function(terms,universe,opt,index=ora_build_index(terms)) {
  selected <- terms[terms$gene %in% universe,c("db","id","name"),drop=FALSE]
  groups <- split(selected,selected$db)
  lapply(groups,function(anno) {
    db <- anno$db[1L]
    matrix <- index[[db]]
    bg <- intersect(rownames(matrix),universe)
    matrix <- matrix[match(bg,rownames(matrix)),,drop=FALSE]
    sizes <- diff(matrix@p)
    eligible <- which(sizes>=opt$min_size & sizes<=opt$max_size & sizes>0L)
    eligible <- eligible[order(colnames(matrix)[eligible])]
    ids <- colnames(matrix)[eligible]
    list(db=db,bg=bg,ids=ids,labels=anno$name[match(ids,anno$id)],
         size=sizes[eligible],index=matrix[,eligible,drop=FALSE])
  })
}

ora_one <- function(lib,query,opt,full=TRUE) {
  hit <- intersect(query,lib$bg)
  n <- length(hit)
  N <- length(lib$bg)
  if (!n || !length(lib$ids)) return(NULL)
  if (!full && (n<opt$min_overlap || N/n < opt$min_ef)) return(NULL)

  matches <- lib$index[match(hit,lib$bg),,drop=FALSE]
  counts <- diff(matches@p)
  positive <- counts>0L
  p <- rep(1,length(counts))
  p[positive] <- phyper(counts[positive]-1L,lib$size[positive],
                       N-lib$size[positive],n,lower.tail=FALSE)
  package_BH <- rep(NA_real_,length(counts))
  package_BH[positive] <- p.adjust(p[positive],"BH")
  # The website's q uses all eligible terms, including the zero-hit P=1 rows.
  q <- p.adjust(p,"BH")

  gene_ids <- rep("",length(counts))
  if (length(matches@i)) {
    columns <- rep.int(seq_along(counts),counts)
    groups <- split(hit[matches@i+1L],columns)
    gene_ids[as.integer(names(groups))] <- vapply(groups,paste,"",collapse=",")
  }
  result <- data.frame(db=lib$db,id=lib$ids,name=lib$labels,size=lib$size,bg=N,input=n,
                       count=counts,p=p,package_BH=package_BH,gene_ids=gene_ids,q=q,
                       GeneRatio=paste0(counts,"/",n), BgRatio=paste0(lib$size,"/",N),
                       enrichment=(counts/n)/(lib$size/N),max_fold=N/n)
  if (!full) result <- ora_filter(result,opt)
  result
}

ora_measure <- function(timings,key,expr) {
  before <- proc.time()[["elapsed"]]
  on.exit(timings[[key]] <- proc.time()[["elapsed"]]-before)
  force(expr)
}

ora_filter <- function(r,opt) {
  if (!NROW(r)) return(r)
  r <- r[is.finite(r$q) & r$p<opt$p & r$q<opt$q & r$count>=opt$min_overlap &
           r$enrichment+1e-12>=opt$min_ef,,drop=FALSE]
  r[order(r$p,r$db,r$id,method="radix"),,drop=FALSE]
}
genes_for <- function(ids,lookup) {
  vapply(strsplit(ids,",",fixed=TRUE),function(z) {
    x <- unname(lookup[z]); missing <- is.na(x) | x==""
    x[missing] <- z[missing]
    paste(x,collapse=",")
  },character(1))
}
decorate <- function(d,lookup,levels) {
  if (!NROW(d)) return(d)
  d$genes <- genes_for(d$gene_ids,lookup)
  d$go_level <- unname(levels[d$id])
  d
}
# Default (unfiltered) reference clustering. Browser views are recomputed in a worker.
cluster_terms <- function(r,opt) {
  if (!NROW(r)) return(r)
  m <- nrow(r)
  if (m==1L) { r$cluster <- 1L; return(r) }
  if (m>4000L) {
    msg("More than 4,000 significant terms. All are retained. Narrow the interactive view to cluster. Heatmap selection uses P order.")
    r$cluster <- NA_integer_
    return(r)
  }
  s <- strsplit(r$gene_ids,",",fixed=TRUE)
  g <- unlist(s,use.names=FALSE); u <- unique(g)
  M <- Matrix::sparseMatrix(i=match(g,u),j=rep(seq_len(m),lengths(s)),x=1,dims=c(length(u),m))
  both <- Matrix::crossprod(M)
  sizes <- lengths(s); n <- as.double(length(u))
  dst <- numeric(m*(m-1)/2)
  k <- 0L
  for (i in seq_len(m-1L)) {
    j <- (i+1L):m; prod <- as.double(sizes[i])*sizes[j]
    sim <- 2*(n*as.numeric(both[j,i])-prod)/(n*(sizes[i]+sizes[j])-2*prod)
    sim[!is.finite(sim)] <- 0
    dst[k+seq_along(j)] <- 1-sim
    k <- k+length(j)
  }
  tree <- hclust(structure(dst,Size=m,class="dist",Diag=FALSE,Upper=FALSE),method="average")
  group <- cutree(tree,h=1-opt$kappa)
  r$cluster <- match(group,unique(group))
  r
}
reps <- function(r,k) {
  if (!NROW(r)) return(NULL)
  if (all(is.na(r$cluster))) return(head(r,k))
  head(r[!duplicated(r$cluster),,drop=FALSE],k)
}
# Rank only the saved ORA presentation. Keep original row order for heatmaps.
rank_ora <- function(r) {
  r <- r[order(r$q,r$p,r$db,r$id,method="radix"),,drop=FALSE]
  if ("cluster" %in% names(r) && !all(is.na(r$cluster)))
    r$cluster <- match(r$cluster,unique(r$cluster))
  r
}
run_ora <- function(key,query,libs,lookup,levels,outdir,opt,timings) {
  measure <- function(phase,expr) ora_measure(timings,paste(phase,key,sep="_"),expr)
  for (phase in c("test","kappa","plot")) timings[[paste(phase,key,sep="_")]] <- 0
  dir <- file.path(outdir,paste0("enrichment_",key)); dir.create(dir,showWarnings=FALSE)
  audit <- do.call(rbind,lapply(libs,function(lib) {
    n <- length(intersect(query,lib$bg)); N <- length(lib$bg)
    data.frame(db=lib$db,input=n,bg=N,max_fold=if(n) N/n else NA_real_,eligible=length(lib$ids),
      impossible=n>0 && opt$min_ef>N/n+1e-12)
  }))
  if (!NROW(audit)) stop("No database matched the SMR background IDs.")
  tsv(audit,file.path(dir,"universe.tsv"))
  if (any(audit$impossible)) message("WARNING: ",toupper(key)," ORA fold cutoff exceeds the possible maximum for ",
    paste(audit$db[audit$impossible],collapse=", "),". Lower minimum fold enrichment.")
  all <- measure("test",do.call(rbind,lapply(libs, function(lib)
    safe(paste("ORA",key,lib$db),ora_one(lib,query,opt)))))
  if (!NROW(all)) return(NULL)
  all <- decorate(all,lookup,levels)
  tsv(all,file.path(dir,"ora_all_results.tsv"))
  r <- ora_filter(all,opt)
  tsv(rank_ora(r),file.path(dir,"ora_significant.tsv"))
  if (!nrow(r)) return(NULL)
  clustered <- measure("kappa",safe(paste(key,"default clustering"),cluster_terms(r,opt)))
  if (is.null(clustered)) r$cluster <- NA_integer_ else r <- clustered
  shown <- rank_ora(r)
  tsv(shown,file.path(dir,"enrichment.tsv"))
  measure("plot",safe(paste(key,"ORA plots"),ora_figures(shown,dir,opt)))
  r
}
save_plot <- function(p,base,w,h) {
  for (ext in c("png","pdf","svg")) {
    if (!open_dev(base,ext,w,h)) {msg("Missing graphics device ",ext); next}
    tryCatch(print(p),finally=dev.off())
  }
}
paper <- function() {
  ggplot2::theme_minimal(base_size=11)+
    ggplot2::theme(panel.grid.major.y=ggplot2::element_blank(), panel.grid.minor=ggplot2::element_blank(),
      axis.text=ggplot2::element_text(colour="#334155"), plot.title=ggplot2::element_text(face="bold",colour="#14365d"),
      plot.subtitle=ggplot2::element_text(colour="#566579"),legend.position="bottom",
      plot.margin=ggplot2::margin(15,18,12,12))
}
ora_figures <- function(r,dir,opt) {
  if (all(is.na(r$cluster))) return(invisible(NULL))
  d <- reps(r,opt$top)
  pal <- c(GO_BP="#2999A3",GO_CC="#91AC59",GO_MF="#C65B61",KEGG="#EBA65A",Reactome="#8172B3")
  d <- d[order(match(d$db,names(pal)),d$cluster),,drop=FALSE]
  d$term <- factor(seq_len(nrow(d)),levels=rev(seq_len(nrow(d))))
  d$lp <- -log10(pmax(d$q,1e-300))
  d$label <- d$name
  lines <- max(lengths(strsplit(d$label,"\n",fixed=TRUE)))
  p <- ggplot2::ggplot(d,ggplot2::aes(x=lp,y=term,fill=db))+
    ggplot2::geom_col(width=.54)+
    ggplot2::geom_point(ggplot2::aes(size=count),shape=21,colour="#405971",stroke=.4)+
    ggplot2::geom_text(ggplot2::aes(label=count),nudge_x=.048*max(d$lp),hjust=0,size=3.1,colour="#284560")+
    ggplot2::scale_size_area(max_size=8)+
    ggplot2::scale_y_discrete(labels=rev(d$label))+
    ggplot2::scale_x_continuous(expand=ggplot2::expansion(mult=c(.025,.18)))+
    ggplot2::scale_fill_manual(values=pal,na.value="#657F9A")+
    ggplot2::labs(title="Cluster representatives",subtitle="Ranked by FDR, then P. Grouped by database. Counts refer to the representative term.",
        x="-log10(FDR)",y=NULL,fill="Database",size="Hits")+paper()
  save_plot(p,file.path(dir,"bar"),max(12,6+.11*max(nchar(d$label))),2+nrow(d)*max(.38,.18*lines))
  nodes <- r[r$cluster<=opt$top,,drop=FALSE]
  sets <- strsplit(nodes$gene_ids,",",fixed=TRUE)
  universe <- unique(unlist(strsplit(r$gene_ids,",",fixed=TRUE),use.names=FALSE))
  # Compute edges in blocks. Keep every node and at most 2,000 strongest edges.
  N <- as.double(length(universe)); sizes <- as.double(lengths(sets))
  M <- Matrix::sparseMatrix(i=match(unlist(sets,use.names=FALSE),universe),
    j=rep(seq_along(sets),lengths(sets)),x=1,dims=c(length(universe),length(sets)))
  edges <- data.frame(i=integer(),j=integer(),weight=numeric())
  for (first in seq(1L,nrow(nodes),by=64L)) {
    ix <- first:min(first+63L,nrow(nodes))
    both <- as.matrix(Matrix::crossprod(M[,ix,drop=FALSE],M))
    prod <- outer(sizes[ix],sizes)
    sim <- 2*(N*both-prod)/(N*outer(sizes[ix],sizes,"+")-2*prod)
    pair <- which(is.finite(sim) & sim>=opt$kappa & outer(ix,seq_len(nrow(nodes)),">"),arr.ind=TRUE)
    if (!nrow(pair)) next
    edges <- rbind(edges,data.frame(i=ix[pair[,1]],j=pair[,2],weight=sim[pair]))
    edges <- head(edges[order(-edges$weight,edges$i,edges$j),,drop=FALSE],2000L)
  }
  g <- igraph::make_empty_graph(nrow(nodes),directed=FALSE)
  if (nrow(edges)) g <- igraph::add_edges(g,as.vector(rbind(edges$i,edges$j)))
  set.seed(opt$seed)
  xy <- if (nrow(nodes)>1L) igraph::layout_with_fr(g,weights=if(nrow(edges)) edges$weight else NULL) else matrix(c(0,0),1,2)
  nodes$x <- xy[,1]; nodes$y <- xy[,2]
  cols <- grDevices::hcl((nodes$cluster*137.508+39)%%360,c=60,l=55)
  p <- ggplot2::ggplot(nodes,ggplot2::aes(x=x,y=y))
  if (nrow(edges)) {
    edges$x <- nodes$x[edges$i]; edges$y <- nodes$y[edges$i]
    edges$x2 <- nodes$x[edges$j]; edges$y2 <- nodes$y[edges$j]
    p <- p+ggplot2::geom_segment(data=edges,ggplot2::aes(xend=x2,yend=y2,linewidth=weight),colour="#899cae",alpha=.5)+
      ggplot2::scale_linewidth_continuous(name="Kappa",range=c(.25,1.2),limits=c(0,1))
  }
  p <- p+ggplot2::geom_point(ggplot2::aes(size=count),fill=cols,colour="white",stroke=.35,shape=21)+
    ggplot2::scale_size_area(name="Hits",max_size=max(3,min(12,100/sqrt(nrow(nodes)))))+
    ggplot2::coord_equal()+ggplot2::theme_void()+
    ggplot2::theme(legend.position="bottom",plot.margin=ggplot2::margin(18,18,18,18))+
    ggplot2::labs(title="Term network",subtitle="Each node is a significant term. Color indicates cluster. Up to 2,000 strongest edges shown.")
  save_plot(p,file.path(dir,"network"),10,8)
}
rank_genes <- function(opt,genes,outdir) {
  x <- read_mat(opt$expr)
  group <- read_tab(opt$group,colClasses="character")
  stopifnot(!anyDuplicated(group$sample),!anyDuplicated(rownames(x)),setequal(group$sample,colnames(x)))
  g <- factor(group$group_list[match(colnames(x),group$sample)],levels=c("N","T"))
  stopifnot(!anyNA(g),all(table(g)>0))
  design <- model.matrix(~g)
  nr <- nrow(x)
  if (opt$input=="counts") {
    d <- edgeR::DGEList(counts=x,group=g)
    keep <- edgeR::filterByExpr(d,design=design)
    if (sum(keep)<2) stop("Too few genes passed filterByExpr.")
    d <- edgeR::calcNormFactors(d[keep,,keep.lib.sizes=FALSE],method="TMM")
    rm(x); gc(FALSE)
    v <- limma::voom(d,design=design,plot=FALSE)
    fit <- limma::eBayes(limma::lmFit(v,design))
    rm(v,d)
  } else {
    # At least as many observations >= 1 TPM as the smaller group, anywhere in the cohort.
    keep <- rowSums(x>=1)>=min(table(g)) & matrixStats::rowVars(x)>0
    if (sum(keep)<2) stop("Too few variable TPM genes.")
    y <- log2(x[keep,,drop=FALSE]+1)
    rm(x); gc(FALSE)
    fit <- limma::eBayes(limma::lmFit(y,design),trend=TRUE,robust=TRUE)
    rm(y)
  }
  a <- map_genes(rownames(fit$t),genes)
  a$t <- unname(fit$t[,"gT"])
  a$mean_log_expression <- fit$Amean
  nmap <- sum(!is.na(a$entrez))
  invalid <- sum(!is.na(a$entrez) & !is.finite(a$t))
  a <- a[!is.na(a$entrez) & is.finite(a$t),,drop=FALSE]
  # Collapse duplicate annotations by average abundance, never by significance.
  a <- a[order(-a$mean_log_expression,a$id,method="radix"),]
  nd <- sum(duplicated(a$entrez))
  a <- a[!duplicated(a$entrez),]
  a <- a[order(-a$t,a$entrez,method="radix"),]
  if (nrow(a)<2L || !any(a$t>0) || !any(a$t<0)) stop("Insufficient mapped signed statistics.")
  tsv(a,file.path(outdir,"ranking.tsv"))
  tsv(data.frame(raw=nr,after_qc=sum(keep),mapped=nmap,unmapped=sum(keep)-nmap,
      invalid_statistic=invalid,duplicate_ids_removed=nd,ranked=nrow(a),tied=sum(duplicated(a$t))),file.path(outdir,"ranking_qc.tsv"))
  a
}
run_gsea <- function(opt,genes,terms,outdir) {
  dir <- file.path(outdir,"gsea");dir.create(dir,showWarnings=FALSE)
  a <- rank_genes(opt,genes,dir)
  stats <- setNames(a$t,a$entrez); sym <- setNames(a$symbol,a$entrez)
  gc(FALSE); set.seed(opt$seed)
  selected <- terms[terms$gene %in% names(stats),,drop=FALSE]
  one <- function(d) {
    sets <- split(d$gene,d$id)
    sets <- sets[lengths(sets)>=opt$gsea_min & lengths(sets)<=opt$gsea_max & lengths(sets)<length(stats)]
    if (!length(sets)) return(NULL)
    f <- as.data.frame(fgsea::fgseaMultilevel(pathways=sets,stats=stats,scoreType="std",gseaParam=1,
         minSize=opt$gsea_min,maxSize=opt$gsea_max,BPPARAM=BiocParallel::SerialParam()))
    if (!nrow(f)) return(NULL)
    ids <- vapply(f$leadingEdge,paste,collapse=",",FUN.VALUE=character(1))
    data.frame(db=d$db[1],id=f$pathway,name=d$name[match(f$pathway,d$id)],size=f$size,
      ES=f$ES,NES=f$NES,p=f$pval,q=p.adjust(f$pval,method="BH",n=nrow(f)),
      direction=ifelse(f$NES>0,"Positive",ifelse(f$NES<0,"Negative","Neutral")),
      leading_ids=ids,leading_edge=genes_for(ids,sym))
  }
  all <- do.call(rbind,lapply(split(selected,selected$db),function(d) safe(paste("GSEA",d$db[1]),one(d))))
  if (!NROW(all)) {msg("GSEA has no eligible sets after ID and size filters."); return(NULL)}
  all <- all[order(all$q,all$p,all$db,all$id),]
  tsv(all,file.path(dir,"gsea.tsv"))
  # GSEA V5: keep all hit positions for interactive curves, including non-leading members.
  safe("GSEA hit ranks", {
    sig <- all[which(all$q<0.1 & all$direction %in% c("Positive","Negative")),c("db","id"),drop=FALSE]
    if (nrow(sig)) {
      key5 <- function(d) paste(d$db,d$id,sep="\r")
      ind <- match(key5(selected),key5(sig))
      ranks <- split(match(selected$gene,names(stats)),factor(ind,levels=seq_len(nrow(sig))))
      sig$ranks <- vapply(ranks,function(z) paste(sort(unique(z)),collapse=","),character(1))
      tsv(sig,file.path(dir,"hits.tsv"))
    }
  })
  if (any(!is.finite(all$q))) msg("Some gene sets have no estimable P value. See gsea.tsv.")
  for (dn in c("Positive","Negative")) {
    key <- tolower(dn)
    x <- all[which(all$direction==dn & all$q<opt$gsea_q),,drop=FALSE]
    tsv(x,file.path(dir,paste0(key,".tsv")))
    if (!nrow(x)) next
    safe(paste(dn,"GSEA figures"),{
      d <- head(x,opt$top)
      d$label <- make.unique(paste(d$name,d$id))
      d$lp <- -log10(pmax(d$q,1e-300))
      col <- if (dn=="Positive") "#D85B59" else "#5271AE"
      p <- ggplot2::ggplot(d,ggplot2::aes(x=NES,y=reorder(label,abs(NES)),size=size,colour=lp))+
        ggplot2::geom_point()+ggplot2::scale_size_continuous(range=c(2.5,7))+
        ggplot2::scale_colour_gradient(low="#94a3b8",high=col)+
        ggplot2::labs(y=NULL,colour="-log10(FDR)",size="Set size",title=paste(dn,"enrichment"),
          subtitle="Ranked by moderated t  /  treatment minus control")+paper()
      save_plot(p,file.path(dir,paste0(key,"_dotplot")),max(11,6+.105*max(nchar(d$label))),2+nrow(d)*.34)
      for (i in seq_len(min(3L,nrow(d)))) {
        path <- selected$gene[selected$db==d$db[i] & selected$id==d$id[i]]
        cv <- fgsea::plotEnrichment(path,stats,gseaParam=1)+
          ggplot2::labs(title=d$name[i],subtitle=sprintf("%s    NES %.2f    FDR %.3g",d$id[i],d$NES[i],d$q[i]),
                        x="Moderated t rank     Treatment high   to   Control high",y="Running enrichment score")+paper()
        save_plot(cv,file.path(dir,paste0(key,"_curve_",i)),max(8,1+.14*nchar(d$name[i])),4.5)
      }
    })
  }
  all
}
# Both heatmaps share a two-block sample order. Cluster each block before display.
# Keep each tree in its own direction or sample group.
heat_blocks <- function(m, groups, labels) {
  blocks <- lapply(labels, function(label) {
    ix <- which(groups == label)
    tree <- if (length(ix) > 1L)
      stats::hclust(stats::dist(m[ix,,drop=FALSE], method="euclidean"), method="complete")
    list(indices=if (is.null(tree)) ix else ix[tree$order], tree=tree)
  })
  Filter(function(b) length(b$indices) > 0L, blocks)
}
heat_order <- function(blocks) unlist(lapply(blocks, "[[", "indices"), use.names=FALSE)

# pheatmap reserves 4 big points at a gap. Use the same coordinates for the leaves.
heat_tree <- function(blocks, columns) {
  sizes <- vapply(blocks, function(b) length(b$indices), integer(1))
  total <- sum(sizes)
  max_height <- max(c(0, unlist(lapply(blocks, function(b) b$tree$height))))
  offset <- 0L
  lines <- list()
  for (k in seq_along(blocks)) {
    tree <- blocks[[k]]$tree
    n <- sizes[k]
    if (!is.null(tree)) {
      pos <- numeric(2L*n-1L)
      level <- numeric(length(pos))
      pos[tree$order] <- offset + seq_len(n) - 0.5
      segments <- vector("list", n-1L)
      for (i in seq_len(n-1L)) {
        pair <- tree$merge[i,]
        children <- ifelse(pair < 0L, -pair, n+pair)
        x <- pos[children]
        y <- level[children]
        h <- if (max_height > 0) tree$height[i]/max_height else 0
        pos[n+i] <- mean(x)
        level[n+i] <- h
        segments[[i]] <- cbind(c(x[1],x[2],x[1]), c(y[1],y[2],h),
                               c(x[1],x[2],x[2]), c(h,h,h))
      }
      coords <- do.call(rbind, segments)
      along <- function(x) (grid::unit(1,"npc") - grid::unit(4*(length(blocks)-1),"bigpts")) *
                             (x/total) + grid::unit(4*(k-1),"bigpts")
      across <- function(y) grid::unit(.03+.94*y,"npc")
      a <- along(coords[,1]); b <- across(coords[,2])
      c1 <- along(coords[,3]); d <- across(coords[,4])
      one <- grid::unit(1,"npc")
      lines[[length(lines)+1L]] <- if (columns)
        grid::segmentsGrob(a,b,c1,d,gp=grid::gpar(col="#45545e",lwd=.7))
      else grid::segmentsGrob(one-b,one-a,one-d,one-c1,gp=grid::gpar(col="#45545e",lwd=.7))
    }
    offset <- offset+n
  }
  if (length(lines)) do.call(grid::grobTree, lines) else grid::nullGrob()
}

boundary <- function(v) {
  pos <- which(diff(as.integer(factor(v)))!=0)
  if (length(pos)) pos else NULL
}
draw_heat <- function(m,side,group,path,title,legend,row_blocks,col_blocks,labels=rownames(m)) {
  if (!nrow(m)) return()
  ann <- data.frame(Group=unname(group),row.names=colnames(m))
  rows <- data.frame(Direction=unname(side),row.names=rownames(m))
  lim <- max(1,as.numeric(quantile(abs(m),.985)))
  ph <- pheatmap::pheatmap(m,scale="none",cluster_cols=FALSE,cluster_rows=FALSE,
       border_color=NA,annotation_col=ann,annotation_row=rows,
       annotation_colors=list(Group=c(Control="#23877E",Treatment="#8253A0"),Direction=c(UP="#D85B59",DOWN="#5271AE")),
       show_colnames=ncol(m)<=36,gaps_col=boundary(group),gaps_row=boundary(side),
       fontsize_row=if(nrow(m)>70) 7 else 9,fontsize_col=8,
       labels_row=labels,main=title,color=colorRampPalette(c("#23528c","#91b6d9","#ffffff","#eca495","#bc383d"))(101),
       breaks=seq(-lim,lim,length.out=102),silent=TRUE)
  gt <- ph$gtable
  tag <- which(gt$layout$name=="row_annotation_names")
  if (length(tag)) {
    gt$grobs[[tag]] <- grid::textGrob("Direction",x=grid::unit(1,"npc"),y=grid::unit(.7,"npc"),
        just="right",gp=grid::gpar(fontsize=8,fontface="bold"))
    gt$layout$l[tag] <- 1L
  }
  cell <- gt$layout[gt$layout$name=="matrix",,drop=FALSE]
  # pheatmap places the column and row tree slots before the annotation slots.
  col_slot <- cell$l-2L
  row_slot <- cell$t-2L
  space <- grid::unit(40,"bigpts")
  gt$widths[cell$l] <- gt$widths[cell$l]+gt$widths[col_slot]-space
  gt$heights[cell$t] <- gt$heights[cell$t]+gt$heights[row_slot]-space
  gt$widths[col_slot] <- space
  gt$heights[row_slot] <- space
  gt <- gtable::gtable_add_grob(gt,heat_tree(row_blocks,FALSE),cell$t,col_slot,name="direction_trees")
  gt <- gtable::gtable_add_grob(gt,heat_tree(col_blocks,TRUE),row_slot,cell$l,name="sample_trees")
  save_grid(gt,path,max(12,8+.105*max(nchar(labels,type="width"))),max(5,2+nrow(m)*.185))
}
heatmaps <- function(t,mp,ora,grp,opt,outdir) {
  pick <- function(side) {
    i <- which(t$trend==side)
    fr <- t[[paste0("frac_",tolower(side))]]
    q <- t[[paste0("fdr_",tolower(side))]]
    i[order(-fr[i],q[i],t$gene[i],method="radix")]
  }
  ix <- c(pick("UP"),pick("DOWN"))
  if (!length(ix)) {msg("No trend genes for expression heatmaps.");return(NULL)}
  x <- read_mat(file.path(opt$indir,"tpm.txt"))
  x <- log2(x[t$gene[ix],grp$sample,drop=FALSE]+1)
  ok <- matrixStats::rowVars(x)>0
  if (any(!ok)) msg(sum(!ok)," constant trend rows were skipped in the heatmaps.")
  ix <- ix[ok]; x <- x[ok,,drop=FALSE]
  if (!length(ix)) return(NULL)
  ii <- c(head(which(t$trend[ix]=="UP"),100L),head(which(t$trend[ix]=="DOWN"),100L))
  z <- t(scale(t(x[ii,,drop=FALSE])))
  candidates <- list(z=z, direction=t$trend[ix[ii]], symbol=mp$symbol[ix[ii]],
                     groups=ifelse(grp$group_list=="N","Control","Treatment"), blocks=c("Control","Treatment"), dual=FALSE)
  safe("Gene redraw data",saveRDS(candidates,file.path(outdir,"heatmap_gene.rds")))
  keep <- which((candidates$direction=="UP" & seq_along(ii)<=opt$heat_up) |
                (candidates$direction=="DOWN" & cumsum(candidates$direction=="DOWN")<=opt$heat_down))
  ii <- ii[keep]
  z <- z[keep,,drop=FALSE]
  block <- t$trend[ix[ii]]
  rows <- heat_blocks(z,block,c("UP","DOWN"))
  ro <- heat_order(rows)
  cols <- heat_blocks(t(z),grp$group_list,c("N","T"))
  co <- heat_order(cols)
  z <- z[ro,co,drop=FALSE]
  group <- ifelse(grp$group_list[co]=="N","Control","Treatment")
  sym <- mp$symbol[ix[ii[ro]]]; sym[is.na(sym)] <- rownames(z)[is.na(sym)]
  tsv(data.frame(gene=rownames(z),symbol=sym,direction=block[ro],z,check.names=FALSE),
      file.path(outdir,"heatmap_gene_matrix.tsv"))
  tsv(data.frame(sample=colnames(z),group=group),file.path(outdir,"heatmap_samples.tsv"))
  rownames(z) <- make.unique(sym)
  safe("Gene heatmap",draw_heat(z,block[ro],group,file.path(outdir,"heatmap_trend_genes"),
       "Trend genes","Row Z-score of log2(TPM + 1)",rows,cols))
  sets <- list(); member <- list()
  for (dn in c("up","down")) {
    if (!NROW(ora[[dn]])) next
    r <- reps(rank_ora(ora[[dn]]),30L)
    if (!NROW(r)) next
    candidate <- which(t$trend[ix]==toupper(dn) & !is.na(mp$entrez[ix]))
    for (i in seq_len(nrow(r))) {
      ids <- strsplit(r$gene_ids[i],",",fixed=TRUE)[[1]]
      # Only actual directional ORA hits. First ranked row represents a duplicated ID.
      hits <- candidate[match(ids,mp$entrez[ix[candidate]],nomatch=0L)]
      if (!length(hits)) next
      key <- paste(toupper(dn),r$db[i],r$id[i],sep="|")
      sets[[key]] <- rownames(x)[hits]
      member[[key]] <- data.frame(key=key,direction=toupper(dn),db=r$db[i],id=r$id[i],name=r$name[i],
        count=length(hits),genes=paste(rownames(x)[hits],collapse=","),symbols=paste(mp$symbol[ix[hits]],collapse=","))
    }
  }
  if (!length(sets)) {msg("No significant directional ORA terms with usable members for a pathway heatmap.");return(NULL)}
  meta <- do.call(rbind,member)
  y <- x[unique(unlist(sets,use.names=FALSE)),,drop=FALSE]
  param <- GSVA::zscoreParam(exprData=y,geneSets=sets,minSize=1)
  scores <- as.matrix(GSVA::gsva(param,verbose=FALSE,BPPARAM=BiocParallel::SerialParam()))
  meta <- meta[match(rownames(scores),meta$key),,drop=FALSE]
  stopifnot(!anyNA(meta$key),all(is.finite(scores)))
  safe("Pathway redraw data",saveRDS(list(scores=scores,meta=meta),file.path(outdir,"heatmap_path.rds")))
  keep <- c(head(which(meta$direction=="UP"),opt$path_up),head(which(meta$direction=="DOWN"),opt$path_down))
  scores <- scores[keep,,drop=FALSE]
  meta <- meta[keep,,drop=FALSE]
  paths <- heat_blocks(scores,meta$direction,c("UP","DOWN"))
  rr <- heat_order(paths)
  scores <- scores[rr,colnames(z),drop=FALSE]; meta <- meta[rr,,drop=FALSE]
  tsv(meta,file.path(outdir,"heatmap_pathway_genes.tsv"))
  tsv(data.frame(key=meta$key,scores,check.names=FALSE),file.path(outdir,"heatmap_pathway_scores.tsv"))
  rownames(scores) <- meta$key
  draw_heat(scores,meta$direction,group,file.path(outdir,"heatmap_pathways"),
            "Pathway-associated expression","Combined Z-score",paths,cols,labels=meta$name)
}

ppi_clock <- function(out) {
  history <- data.frame(stage=character(),state=character(),seconds=numeric())
  started <- NULL
  function(stage, state) {
    now <- proc.time()[["elapsed"]]
    if (state=="Running") {
      started <<- now
      history <<- rbind(history,data.frame(stage=stage,state=state,seconds=NA_real_))
    } else {
      row <- nrow(history)
      history[row,"state"] <<- state
      history[row,"seconds"] <<- round(now-started,3)
    }
    ppi_save(history,out("ppi_stage_timings.tsv"))
  }
}

ppi_graph <- function(ppi, symbols, cutoff) {
  ok <- ppi$gene1 %in% symbols & ppi$gene2 %in% symbols & ppi$gene1 != ppi$gene2
  e <- ppi[which(ok), c("gene1", "gene2", "score"), drop = FALSE]
  e$score <- as.numeric(as.character(e$score))
  e <- e[is.finite(e$score) & e$score >= cutoff & e$score <= 1000, , drop = FALSE]
  if (!nrow(e)) return(NULL)
  a <- as.character(e$gene1)
  b <- as.character(e$gene2)
  e$gene1 <- pmin(a, b)
  e$gene2 <- pmax(a, b)
  e <- e[order(e$gene1, e$gene2, -e$score), , drop = FALSE]
  e <- e[!duplicated(e[, c("gene1", "gene2")]), , drop = FALSE]
  g <- igraph::graph_from_data_frame(e, directed = FALSE)
  igraph::set_edge_attr(g, "weight", value = e$score / 1000)
}

leiden_groups <- function(g, opt) {
  set.seed(opt$ppi_seed)
  fit <- igraph::cluster_leiden(g, objective_function = "modularity",
      weights = igraph::E(g)$weight, resolution = opt$ppi_resolution, n_iterations = 5)
  mods <- split(igraph::V(g)$name, as.integer(igraph::membership(fit)))
  unname(mods[order(-lengths(mods), vapply(mods, min, character(1)))])
}

# Publish only complete files. A timed-out worker can leave a temporary file.
ppi_save <- function(data, path) {
  tmp <- paste0(path, ".pending")
  tsv(data, tmp)
  if (!file.rename(tmp, path)) stop("Cannot publish ", basename(path))
}

ppi_members <- function(g, direction, mods, opt) {
  ids <- igraph::V(g)$name
  membership <- setNames(rep(seq_along(mods), lengths(mods)), unlist(mods, use.names=FALSE))
  nodes <- data.frame(gene=ids, degree=unname(igraph::degree(g)), module=unname(membership[ids]),
                      trend=unname(direction[ids]), module_degree=0, betweenness=NA_real_,
                      hub_rank=NA_integer_, hub_method="Below minimum", stringsAsFactors=FALSE)
  for (i in seq_along(mods)) {
    members <- mods[[i]]
    sub <- igraph::induced_subgraph(g, members)
    v <- igraph::V(sub)$name
    ix <- match(v, ids)
    degree <- unname(igraph::degree(sub))
    nodes$module_degree[ix] <- degree
    if (length(v) < opt$ppi_min) next
    if (length(v) > 3000L) {
      ranks <- order(-degree, v, method="radix")
      nodes$hub_method[ix] <- "Degree only"
    } else {
      between <- igraph::betweenness(sub, directed=FALSE, weights=NA, normalized=TRUE)
      nodes$betweenness[ix] <- unname(between)
      ranks <- order(-degree, -between, v, method="radix")
      nodes$hub_method[ix] <- "Degree + betweenness"
    }
    nodes$hub_rank[ix[ranks]] <- seq_along(v)
  }
  nodes[order(nodes$module,nodes$hub_rank,nodes$gene),,drop=FALSE]
}

ppi_edges <- function(g) {
  edges <- igraph::as_data_frame(g, what="edges")[,c("from","to","score")]
  names(edges) <- c("gene1","gene2","score")
  edges
}

ppi_focus <- function(g, direction, mapped, enrich, opt, out) {
  index <- list()
  for (side in c("up","down")) {
    a <- enrich[[side]]
    if (!NROW(a)) next
    if (all(is.na(a$cluster))) {
      message("WARNING: No default ORA clusters for ",side,". Pathway networks skipped.")
      next
    }
    selected <- reps(rank_ora(a[!is.na(a$cluster),,drop=FALSE]),10L)
    for (i in seq_len(nrow(selected))) {
      r <- selected[i,,drop=FALSE]
      key <- paste0(side,i)
      ids <- strsplit(r$gene_ids,",",fixed=TRUE)[[1]]
      candidates <- unique(mapped$symbol[mapped$entrez %in% ids & direction[mapped$symbol]==toupper(side)])
      members <- intersect(igraph::V(g)$name,candidates)
      n <- 0L
      kept <- 0L
      if (length(members)>1L) {
        sub <- igraph::induced_subgraph(g,members)
        d <- igraph::degree(sub)
        connected <- names(d)[d>0]
        n <- length(connected)
        if (n>0L) {
          # Rank in the full pathway first, then recompute local modules and ranks.
          keep <- head(connected[order(-d[connected],connected,method="radix")],300L)
          sub <- igraph::induced_subgraph(sub,keep)
          sub <- igraph::delete_vertices(sub,which(igraph::degree(sub)==0))
          kept <- igraph::vcount(sub)
          if (kept>1L) {
            local <- ppi_members(sub,direction,leiden_groups(sub,opt),opt)
            ppi_save(local,out(paste0("ppi_",key,"_nodes.tsv")))
            ppi_save(ppi_edges(sub),out(paste0("ppi_",key,"_edges.tsv")))
          }
        }
      }
      index[[key]] <- data.frame(key=key,side=side,cluster=r$cluster,db=r$db,id=r$id,
          name=r$name,hits=r$count,connected=n,kept=kept)
      ppi_save(do.call(rbind,index),out("ppi_focus.tsv"))
    }
  }
}

ppi_work <- function(path, symbols, direction, libs, mapped, enrich, out, opt) {
  if (!file.exists(path)) stop("Local STRING database unavailable")
  if (!length(symbols)) return("No mapped trend genes")
  stamp <- ppi_clock(out)
  stamp("STRING_lookup","Running")
  links <- read_links(path,symbols,opt$ppi_score)
  stamp("STRING_lookup","Complete")
  stamp("Graph_and_Leiden","Running")
  g <- ppi_graph(links,symbols,opt$ppi_score)
  rm(links)
  if (is.null(g)) {
    stamp("Graph_and_Leiden","No edges")
    return("No STRING edges at this threshold")
  }
  edges <- ppi_edges(g)
  ppi_save(edges,out("ppi_edges.tsv"))
  mods <- leiden_groups(g,opt)
  membership <- setNames(rep(seq_along(mods),lengths(mods)),unlist(mods,use.names=FALSE))
  a <- unname(membership[edges$gene1])
  b <- unname(membership[edges$gene2])
  cross <- data.table::data.table(source=pmin(a,b),target=pmax(a,b))
  bridges <- cross[source!=target, .(edges=.N), by=.(source,target)]
  ppi_save(bridges,out("ppi_bridges.tsv"))
  sizes <- lengths(mods)
  ups <- vapply(mods,function(v) sum(direction[v]=="UP"),numeric(1))
  summary <- data.frame(module=seq_along(mods),size=sizes,
      density=round(tabulate(a[a==b],nbins=length(mods))/pmax(1,choose(sizes,2)),4),
      n_up=ups,n_down=sizes-ups,top_hubs="",ora_eligible=sizes>=opt$ppi_min,
      best_q=NA_real_,top_terms="",genes=vapply(mods,paste,collapse=",",FUN.VALUE=character(1)),
      hub_method=ifelse(sizes>=opt$ppi_min,"Pending","Below minimum"),ora_status=ifelse(sizes>=opt$ppi_min,"Pending","Below minimum"))
  ppi_save(summary,out("ppi_modules.tsv"))
  stamp("Graph_and_Leiden","Complete")
  stamp("Hub_ranking","Running")
  nodes <- ppi_members(g,direction,mods,opt)
  ppi_save(nodes[order(-nodes$degree,nodes$gene),],out("ppi_nodes.tsv"))
  eligible <- which(summary$ora_eligible)
  shown <- nodes[nodes$module %in% eligible,]
  ppi_save(shown,out("ppi_module_nodes.tsv"))
  ppi_save(edges[a %in% eligible & b %in% eligible,],out("ppi_module_edges.tsv"))
  hubs <- shown[which(shown$hub_rank<=opt$ppi_top),]
  ppi_save(hubs,out("ppi_hubs.tsv"))
  summary$hub_method <- nodes$hub_method[match(summary$module,nodes$module)]
  for (i in eligible) {
    summary$top_hubs[i] <- paste(head(hubs$gene[hubs$module==i],3),collapse=", ")
  }
  ppi_save(summary,out("ppi_modules.tsv"))
  stamp("Hub_ranking","Complete")
  stamp("Pathway_networks","Running")
  before_focus <- length(ls(.errors))
  safe("PPI focus",ppi_focus(g,direction,mapped,enrich,opt,out))
  stamp("Pathway_networks",if (length(ls(.errors))>before_focus) "Partial" else "Complete")
  stamp("Module_ORA","Running")
  before_ora <- length(ls(.errors))
  module_terms <- list()
  lookup <- setNames(mapped$symbol,mapped$entrez)
  for (i in eligible) {
    q <- unique(na.omit(mapped$entrez[mapped$symbol %in% mods[[i]]]))
    before <- length(ls(.errors))
    r <- do.call(rbind,lapply(libs,function(lib)
      safe(paste("Module",i,lib$db),ora_one(lib,q,opt,FALSE))))
    summary$ora_status[i] <- if (length(ls(.errors))>before) "Partial" else "Complete"
    if (NROW(r)) {
      r <- r[order(r$q,r$p),,drop=FALSE]
      module_terms[[as.character(i)]] <- data.frame(module=i,r,genes=genes_for(r$gene_ids,lookup))
      summary$best_q[i] <- signif(r$q[1],4)
      summary$top_terms[i] <- paste(head(r$name,3),collapse="; ")
      ppi_save(do.call(rbind,module_terms),out("ppi_module_enrichment.tsv"))
    }
    ppi_save(summary,out("ppi_modules.tsv"))
  }
  stamp("Module_ORA",if (length(ls(.errors))>before_ora) "Partial" else "Complete")
  "Complete"
}

ppi_timed <- function(expr, seconds=300) {
  start <- proc.time()[["elapsed"]]
  worker <- parallel::mcparallel({
    rm(list=ls(.errors),envir=.errors)
    result <- tryCatch(force(expr),error=function(e) paste("Failed",conditionMessage(e)))
    list(status=result,errors=as.list(.errors))
  },mc.set.seed=FALSE)
  active <- TRUE
  on.exit(if (active) {
    try(tools::pskill(worker$pid,signal=9L),silent=TRUE)
    try(parallel::mccollect(worker,wait=FALSE,timeout=1),silent=TRUE)
  })
  repeat {
    left <- seconds-(proc.time()[["elapsed"]]-start)
    if (left<=0) return(paste("Timed out after",seconds,"seconds. Unfinished PPI steps skipped."))
    answer <- suppressWarnings(parallel::mccollect(worker,wait=FALSE,timeout=min(1,left)))
    if (!length(answer)) next
    active <- FALSE
    value <- answer[[1]]
    if (!is.list(value) || is.null(value$status)) return("PPI worker stopped early")
    for (key in names(value$errors)) .errors[[key]] <- value$errors[[key]]
    if (length(value$errors) && value$status=="Complete") return("Partial results. See errors.tsv")
    return(value$status)
  }
}

run_survival <- function(file, trend, status, map, outdir) {
  cl <- data.table::fread(file, data.table = FALSE, check.names = FALSE)
  names(cl)[1] <- "sample"
  if (!all(c("time", "status") %in% names(cl))) stop("Clinical file needs columns: sample, time, status (1 = event)")
  cl <- cl[cl$sample %in% colnames(status) & !is.na(cl$time) & !is.na(cl$status) & cl$time > 0, ]
  if (!all(cl$status %in% c(0, 1))) stop("Clinical status must be 0 or 1")
  if (nrow(cl) < 20 || sum(cl$status) < 10) {
    message("NOTE: survival skipped (needs at least 20 treatment samples and 10 events)")
    return(NULL)
  }
  genes <- trend$gene[trend$trend != "NOT"]
  group_of <- function(g) as.integer({ tg <- trend$trend[trend$gene == g]; status[g, cl$sample] == if (tg == "UP") 1 else -1 })
  min_n <- max(5, ceiling(0.1 * nrow(cl)))
  r <- do.call(rbind, lapply(genes, function(g) {
    x <- group_of(g)
    if (min(sum(x), sum(1 - x)) < min_n) return(NULL)
    s <- summary(survival::coxph(survival::Surv(time, status) ~ x, data = cbind(cl, x = x)))
    data.frame(gene = g, symbol = map$symbol[match(g, map$id)], trend = trend$trend[trend$gene == g],
               n_outside = sum(x), n_other = sum(1 - x), HR = s$conf.int[1, 1], lower = s$conf.int[1, 3],
               upper = s$conf.int[1, 4], p = s$sctest[["pvalue"]])
  }))
  if (is.null(r)) return(NULL)
  r$q <- p.adjust(r$p, "BH")
  r <- r[order(r$p), ]
  tsv(r, file.path(outdir, "survival.tsv"))
  best <- head(r, 6)
  png_open(file.path(outdir, "survival_km.png"), 12, 8)
  par(mfrow = c(2, 3), mar = c(4, 4, 3, 1))
  for (i in seq_len(nrow(best))) {
    d <- cbind(cl, x = group_of(best$gene[i]))
    plot(survival::survfit(survival::Surv(time, status) ~ x, data = d), col = c("#5271AE", "#D85B59"), lwd = 2,
         mark.time = TRUE, xlab = "Time", ylab = "Survival", main = ifelse(is.na(best$symbol[i]), best$gene[i], best$symbol[i]),
         sub = sprintf("HR %.2f, P %.3g, FDR %.3g", best$HR[i], best$p[i], best$q[i]))
    legend("bottomleft", c("within reference", "outside reference"), col = c("#5271AE", "#D85B59"), lwd = 2, bty = "n")
  }
  fig_close()
  r
}

html_table <- function(d, n = 20) {
  if (is.null(d) || !nrow(d)) return("<p>No significant results.</p>")
  d <- head(d, n)
  esc <- function(v) gsub("<", "&lt;", gsub("&", "&amp;", v))
  cells <- sapply(d, function(v) esc(if (is.numeric(v)) formatC(v, digits = 3, format = "g") else as.character(v)))
  cells <- matrix(cells, nrow = nrow(d))
  paste0("<div class='t'><table><tr>", paste0("<th>", names(d), "</th>", collapse = ""), "</tr>",
         paste(apply(cells, 1, function(r) paste0("<tr>", paste0("<td>", r, "</td>", collapse = ""), "</tr>")), collapse = ""),
         "</table></div>")
}

write_report <- function(outdir, sections) {
  img <- function(f) if (file.exists(file.path(outdir, f))) paste0("<img src='", f, "' alt='", f, "'>") else ""
  body <- sapply(sections, function(s) paste0("<h2>", s$title, "</h2>", paste(sapply(s$images, img), collapse = ""), s$html))
  css <- "body{font-family:system-ui,sans-serif;max-width:1000px;margin:32px auto;padding:0 16px;color:#1a202c}img{max-width:100%;display:block;margin:12px 0}.t{overflow-x:auto}table{border-collapse:collapse;font-size:13px}td,th{border-bottom:1px solid #e2e8f0;padding:5px 10px;text-align:left}h2{margin-top:36px;font-size:19px}"
  writeLines(c("<!doctype html><meta charset='utf-8'><title>SMR report</title>", paste0("<style>", css, "</style>"),
               "<h1>SMR TrendGene report</h1>", body), file.path(outdir, "report.html"))
}

# Stream STRING links, retaining only the requested subnetwork.
read_links <- function(path,symbols,score) {
  con <- gzfile(path,"rt"); on.exit(close(con))
  hdr <- strsplit(readLines(con,n=1L),"\t",fixed=TRUE)[[1]]
  if (!all(c("gene1","gene2","score") %in% hdr)) stop("Invalid STRING table header.")
  keep <- list()
  repeat {
    lines <- readLines(con,n=100000L,warn=FALSE)
    if (!length(lines)) break
    d <- data.table::fread(text=paste0(paste(lines,collapse="\n"),"\n"),header=FALSE,sep="\t",quote="",
        col.names=hdr,colClasses="character",data.table=FALSE)
    d$score <- as.numeric(d$score)
    d <- d[which(d$score>=score & d$gene1 %in% symbols & d$gene2 %in% symbols),,drop=FALSE]
    if (nrow(d)) keep[[length(keep)+1L]] <- d
  }
  if (!length(keep)) return(data.frame(gene1=character(),gene2=character(),score=numeric()))
  do.call(rbind,keep)
}
main <- function(argv) {
  opt <- parse_args(argv)
  rm(list=ls(.errors),envir=.errors)
  data.table::setDTthreads(1L)
  if (capabilities("cairo")) options(bitmapType="cairo")
  outdir <- opt$outdir
  dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
  out <- function(f) file.path(outdir,f)
  dbf <- function(f) file.path(opt$db,opt$species,f)
  prm <- opt[setdiff(names(opt),c("expr","group","indir","outdir","clinical","db"))]
  writeLines(paste(names(prm),unlist(prm),sep="\t"),out("params.txt"))
  versions <- c("data.table","clusterProfiler","DOSE","GO.db","AnnotationDbi","fgsea","edgeR","limma",
                "GSVA","BiocParallel","statmod","matrixStats","Matrix","ggplot2","pheatmap","igraph")
  info <- c(list(R=R.version.string),setNames(lapply(versions,function(pkg)
      tryCatch(as.character(packageVersion(pkg)),error=function(e)"Unavailable")),versions))
  info$ranking <- if (opt$input=="counts") "filterByExpr / TMM / voom / moderated t" else "Variable genes with TPM >= 1 in at least min(n_control,n_case) samples / log2(TPM+1) / limma-trend robust moderated t"
  info$contrast <- "Treatment (T) minus control (N)"
  info$ora <- "V7 sparse intersections and phyper; BH across size-eligible terms incl. zero hits per group and database"
  info$gsea <- "fgseaMultilevel std; gseaParam=1; BH per database across both signs"
  info$go <- "Minimum distance via is_a and part_of from each ontology root"
  info$ppi <- "Local association edges from ppi.tsv.gz. Check the database provenance for the source and release."
  info$kappa <- "Average linkage on 1 - Kappa, union of term hits in each active selection"
  info$leiden <- "Weighted modularity; 5 iterations; internal degree then unweighted betweenness"
  info$module_ora <- "Exploratory BH within each module and database, no cross-module correction"
  info$heat <- "Euclidean complete linkage within groups. Pathway combined Z-scores use directional trend hits only."
  t <- read_tab(file.path(opt$indir,"trend.txt"),colClasses=list(character="gene"))
  group <- read_tab(opt$group,colClasses="character")
  genes <- read_tab(dbf("genes.tsv"),colClasses="character",na.strings=c("NA",""))
  ora_timings <- new.env(parent=emptyenv())
  annotation <- ora_measure(ora_timings,"annotation_read",ora_load_annotation(dbf("terms.tsv.gz")))
  info$ORA_annotation_source <- annotation$mode
  terms <- annotation$terms
  mp <- map_genes(t$gene,genes)
  tsv(mp,out("gene_mapping.tsv"))
  universe <- unique(na.omit(mp$entrez))
  lookup <- setNames(genes$symbol,genes$entrez)
  info$smr_tested <- nrow(t); info$mapped <- sum(!is.na(mp$entrez))
  info$unmapped <- nrow(t)-info$mapped; info$unique_entrez <- length(universe)
  info$duplicate_mappings <- info$mapped-info$unique_entrez
  if (!length(universe)) message("WARNING: No SMR IDs mapped to Entrez. Check the species and ID type.")
  sections <- list()
  section <- function(title,images,html="") {
    sections[[length(sections)+1L]] <<- list(title=title,images=images,html=html)
  }
  publish <- function(stage) {
    marks <- Sys.getenv("SMR_STAGE_DIR")
    if (nzchar(marks) && !file.create(file.path(marks,stage))) stop("Cannot publish ",stage)
  }
  compute_gsea <- function() {
    start <- proc.time()[["elapsed"]]
    g <- safe("GSEA",run_gsea(opt,genes,terms,outdir))
    elapsed <- round(proc.time()[["elapsed"]]-start,3)
    table <- html_table(if (NROW(g)) g[which(g$q<opt$gsea_q),c("db","id","name","NES","q")])
    publish("gsea")
    list(seconds=elapsed,html=table,errors=as.list(.errors))
  }
  parallel_gsea <- Sys.getenv("SMR_PARALLEL_GSEA")=="1" && .Platform$OS.type=="unix"
  if (parallel_gsea) {
    child <- parallel::mcparallel(compute_gsea(),mc.set.seed=FALSE)
  } else {
    gsea_result <- compute_gsea()
  }
  started <- proc.time()[["elapsed"]]
  libs <- ora_measure(ora_timings,"matrix_prepare",make_libraries(terms,universe,opt,annotation$index))
  rm(annotation)
  levels <- ora_measure(ora_timings,"go_depth",safe("GO depth",load_depths(opt$db)))
  if (is.null(levels)) levels <- setNames(NA_integer_,"none")
  enrich <- list()
  for (key in c("all","up","down")) {
    side <- if (key=="all") c("UP","DOWN") else toupper(key)
    query <- unique(na.omit(mp$entrez[t$trend %in% side]))
    res <- safe(paste("ORA",key),run_ora(key,query,libs,lookup,levels,outdir,opt,ora_timings))
    if (NROW(res)) enrich[[key]] <- res
    section(paste("Functional enrichment /",toupper(key)),file.path(paste0("enrichment_",key),c("bar.png","network.png")),
        html_table(if (NROW(res)) reps(rank_ora(res),opt$top)[,c("db","id","name","count","enrichment","p","q")]))
    gc(FALSE)
  }
  info$ORA_seconds <- round(proc.time()[["elapsed"]]-started,3)
  durations <- as.list(ora_timings)
  for (stage in sort(names(durations))) {
    info[[paste0("ORA_",stage,"_seconds")]] <- round(durations[[stage]],3)
  }
  for (phase in c("test","kappa","plot")) {
    seconds <- unlist(durations[startsWith(names(durations),paste0(phase,"_"))])
    info[[paste0("ORA_",phase,"_seconds")]] <- round(sum(seconds),3)
  }
  publish("enrich")
  tick("enrichment")
  gsea_section <- length(sections)+1L
  section("Gene set enrichment",character())
  started <- proc.time()[["elapsed"]]
  safe("Heatmaps",heatmaps(t,mp,enrich,group,opt,outdir))
  info$Heatmap_seconds <- round(proc.time()[["elapsed"]]-started,3)
  publish("heat")
  tick("heatmaps")
  started <- proc.time()[["elapsed"]]
  rm(genes,terms)
  gc(FALSE)
  hit <- t$trend %in% c("UP","DOWN") & !is.na(mp$symbol) & nzchar(mp$symbol)
  amb <- intersect(mp$symbol[hit & t$trend=="UP"],mp$symbol[hit & t$trend=="DOWN"])
  info$ppi_ambiguous_symbols_excluded <- length(amb)
  info$trend_no_symbol <- sum(t$trend %in% c("UP","DOWN") & !hit)
  hit <- hit & !(mp$symbol %in% amb)
  direction <- setNames(t$trend[hit],mp$symbol[hit])
  symbols <- unique(names(direction))
  info$ppi_symbols <- length(symbols)
  info$ppi_input <- sum(t$trend %in% c("UP","DOWN"))
  info$ppi_status <- tryCatch(
    ppi_timed(ppi_work(dbf("ppi.tsv.gz"),symbols,direction,libs,mp[hit,],enrich,out,opt),
              seconds=max(0,300-(proc.time()[["elapsed"]]-started))),
    error=function(e) paste("Failed",conditionMessage(e)))
  info$ppi_status <- gsub("[\r\n\t]+"," ",info$ppi_status)
  unlink(list.files(outdir,pattern="^ppi_.*[.]pending$",full.names=TRUE))
  if (info$ppi_status!="Complete") {
    .errors[["PPI"]] <- info$ppi_status
    message("WARNING: PPI ",info$ppi_status)
  }
  mods <- NULL
  if (file.exists(out("ppi_modules.tsv"))) {
    complete <- read_tab(out("ppi_modules.tsv"))
    info$ppi_disconnected <- length(symbols)-sum(complete$size)
    mods <- complete[complete$size>=opt$ppi_min,,drop=FALSE]
  }
  info$PPI_seconds <- round(proc.time()[["elapsed"]]-started,3)
  stage_file <- out("ppi_stage_timings.tsv")
  if (file.exists(stage_file)) {
    timings <- read_tab(stage_file)
    for (i in seq_len(nrow(timings))) {
      stage <- timings$stage[i]
      info[[paste0("PPI_",stage,"_state")]] <- timings$state[i]
      if (is.finite(timings$seconds[i]))
        info[[paste0("PPI_",stage,"_seconds")]] <- timings$seconds[i]
    }
  }
  tsv(data.frame(status=info$ppi_status,input=info$ppi_input,mapped=info$ppi_symbols,
                 minimum=opt$ppi_min,seconds=info$PPI_seconds),out("ppi_status.tsv"))
  publish("ppi")
  tick("ppi")
  section("STRING associations / Leiden",character(),
          html_table(if (NROW(mods)) mods[,c("module","size","n_up","n_down","top_hubs","best_q","top_terms")]))
  section("Trend gene expression", "heatmap_trend_genes.png")
  section("Pathway-associated expression","heatmap_pathways.png",
       "<p>Scores summarize selected trend genes in this cohort. They do not establish pathway activation or independent validation.</p>")
  if (nzchar(opt$clinical)) {
    surv <- safe("Survival",run_survival(opt$clinical,t,read_mat(file.path(opt$indir,"sample_status.txt"),TRUE),mp,outdir))
    section("Survival","survival_km.png",html_table(surv))
  }
  if (parallel_gsea) {
    collected <- parallel::mccollect(child)
    gsea_result <- if (length(collected)) collected[[1]] else NULL
  }
  if (is.list(gsea_result) && !is.null(gsea_result$seconds)) {
    info$GSEA_seconds <- gsea_result$seconds
    for (key in names(gsea_result$errors)) .errors[[key]] <- gsea_result$errors[[key]]
    sections[[gsea_section]] <- list(title="Gene set enrichment",
      images=file.path("gsea",paste0(rep(c("positive","negative"),each=4),
        c("_dotplot","_curve_1","_curve_2","_curve_3"),".png")),html=gsea_result$html)
  } else {
    .errors[["GSEA"]] <- "GSEA worker did not complete."
    message("WARNING: GSEA worker did not complete.")
  }
  info$modules <- if (file.exists(out("ppi_modules.tsv"))) nrow(read_tab(out("ppi_modules.tsv"))) else 0L
  info$display_modules <- NROW(mods)
  info$errors <- length(ls(.errors))
  if (info$errors) {
    errors <- data.frame(module=ls(.errors),message=unlist(as.list(.errors)[ls(.errors)]))
    tsv(errors,out("errors.tsv"));section("Analysis warnings",character(),html_table(errors))
  }
  writeLines(paste(names(info),unlist(info),sep="\t"),out("run_info.txt"))
  write_report(outdir,sections)
}
if (sys.nframe()==0L) main(commandArgs(trailingOnly=TRUE))

