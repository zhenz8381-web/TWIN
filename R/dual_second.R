# One shared analysis. Load the same ORA, PPI and tree helpers as Single.
script <- sub("^--file=", "", grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
source(file.path(dirname(normalizePath(script)),"smr_downstream.R"))
draw_heat <- function(m,side,group,path,title,legend,row_blocks,col_blocks,labels=rownames(m)) {
  if (!nrow(m)) return()
  ann <- data.frame(Group=unname(group),row.names=colnames(m))
  rows <- data.frame(Direction=paste("Shared",side),row.names=rownames(m))
  lim <- max(1,as.numeric(quantile(abs(m),.985)))
  ph <- pheatmap::pheatmap(m,scale="none",cluster_cols=FALSE,cluster_rows=FALSE,
       border_color=NA,annotation_col=ann,annotation_row=rows,
       annotation_colors=list(Group=setNames(c("#23877E","#8253A0","#F2CD48","#EB781E"),unique(group)),Direction=c("Shared UP"="#D85B59","Shared DOWN"="#5271AE")),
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
  save_grid(gt,path,max(13,8+.105*max(nchar(labels,type="width"))+.09*max(nchar(group,type="width"))),max(5,2+nrow(m)*.185))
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
  a <- dirname(opt$indir)
  b <- file.path(dirname(a),"B")
  nm <- readLines(file.path(opt$indir,"labels.txt"),encoding="UTF-8")
  shared <- read_tab(file.path(a,"smr","shared.tsv"),colClasses="character")
  gb <- read_tab(file.path(b,"work","group.txt"),colClasses="character")
  ids <- t$gene[ix]
  ids2 <- shared$gene_B[match(ids,shared$gene_A)]
  xa <- log2(1+read_mat(file.path(a,"smr","tpm.txt"))[ids,grp$sample,drop=FALSE])
  xb <- log2(1+read_mat(file.path(b,"smr","tpm.txt"))[ids2,gb$sample,drop=FALSE])
  rownames(xb) <- ids
  colnames(xa) <- paste0("1_",grp$sample)
  colnames(xb) <- paste0("2_",gb$sample)
  groups <- c(grp$group_list,gb$group_list)
  comparison <- rep(nm,c(ncol(xa),ncol(xb)))
  blocks <- paste(rep(nm,each=2),c("Control","Treatment"))
  tags <- paste(comparison,ifelse(groups=="N","Control","Treatment"))
  ok <- matrixStats::rowVars(xa)>0 & matrixStats::rowVars(xb)>0
  if(any(!ok)) msg(sum(!ok)," shared genes constant in at least one comparison omitted from heatmaps.")
  ix <- ix[ok]
  xa <- xa[ok,,drop=FALSE]; xb <- xb[ok,,drop=FALSE]
  if (!length(ix)) return(NULL)
  ii <- c(head(which(t$trend[ix]=="UP"),100L),head(which(t$trend[ix]=="DOWN"),100L))
  z <- cbind(t(scale(t(xa[ii,,drop=FALSE]))),t(scale(t(xb[ii,,drop=FALSE]))))
  candidates <- list(z=z, direction=t$trend[ix[ii]], symbol=mp$symbol[ix[ii]],
                     groups=tags, blocks=blocks, dual=TRUE)
  safe("Gene redraw data",saveRDS(candidates,file.path(outdir,"heatmap_gene.rds")))
  keep <- which((candidates$direction=="UP" & seq_along(ii)<=opt$heat_up) |
                (candidates$direction=="DOWN" & cumsum(candidates$direction=="DOWN")<=opt$heat_down))
  ii <- ii[keep]
  z <- z[keep,,drop=FALSE]
  block <- t$trend[ix[ii]]
  rows <- heat_blocks(z,block,c("UP","DOWN"))
  ro <- heat_order(rows)
  cols <- heat_blocks(t(z),tags,blocks)
  co <- heat_order(cols)
  z <- z[ro,co,drop=FALSE]
  group <- tags[co]
  sym <- mp$symbol[ix[ii[ro]]]; sym[is.na(sym)] <- rownames(z)[is.na(sym)]
  tsv(data.frame(gene=rownames(z),symbol=sym,direction=block[ro],z,check.names=FALSE),
      file.path(outdir,"heatmap_gene_matrix.tsv"))
  tsv(data.frame(sample=colnames(z),original_sample=c(grp$sample,gb$sample)[co],comparison=comparison[co],group=group),file.path(outdir,"heatmap_samples.tsv"))
  rownames(z) <- make.unique(sym)
  safe("Gene heatmap",draw_heat(z,block[ro],group,file.path(outdir,"heatmap_trend_genes"),
       "Shared trend gene expression","Row Z-score of log2(TPM + 1)",rows,cols))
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
      sets[[key]] <- rownames(xa)[hits]
      member[[key]] <- data.frame(key=key,direction=toupper(dn),db=r$db[i],id=r$id[i],name=r$name[i],
        count=length(hits),genes=paste(rownames(xa)[hits],collapse=","),symbols=paste(mp$symbol[ix[hits]],collapse=","))
    }
  }
  if (!length(sets)) {msg("No significant directional ORA terms with usable members for a pathway heatmap.");return(NULL)}
  meta <- do.call(rbind,member)
  score <- function(m) {
    y <- m[unique(unlist(sets,use.names=FALSE)),,drop=FALSE]
    param <- GSVA::zscoreParam(exprData=y,geneSets=sets,minSize=1)
    as.matrix(GSVA::gsva(param,verbose=FALSE,BPPARAM=BiocParallel::SerialParam()))
  }
  sa <- score(xa); sb <- score(xb)
  stopifnot(setequal(rownames(sa),rownames(sb)))
  scores <- cbind(sa,sb[rownames(sa),,drop=FALSE])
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
  prm <- prm[!startsWith(names(prm),"gsea")]
  writeLines(paste(names(prm),unlist(prm),sep="\t"),out("params.txt"))
  versions <- c("data.table","GO.db","AnnotationDbi",
                "GSVA","BiocParallel","statmod","matrixStats","Matrix","ggplot2","pheatmap","igraph")
  info <- c(list(R=R.version.string),setNames(lapply(versions,function(pkg)
      tryCatch(as.character(packageVersion(pkg)),error=function(e)"Unavailable")),versions))
  info$contrast <- "Concordant SMR calls on common tested genes"
  info$ora <- "V7 sparse intersections and phyper; BH across size-eligible terms incl. zero hits per group and database"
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
  section("Shared trend gene expression", "heatmap_trend_genes.png")
  section("Pathway-associated expression","heatmap_pathways.png",
       "<p>Scores summarize shared trend genes standardized within each comparison. They do not establish pathway activation or independent validation.</p>")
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
