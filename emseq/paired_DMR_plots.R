#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(DSS); library(bsseq); library(GenomicRanges)
  library(TxDb.Mmusculus.UCSC.mm39.refGene); library(org.Mm.eg.db)
})

############################################################
# PATHS
############################################################
base <- "/net/nfs-irwrsrchnas01/labs/yunroseli_grp/mchosco/Abner/emseq-test/mapping/methyl/grcm39_v2/DSS_input_d5"
assays <- list(
  EMseq = list(bs  = file.path(base, "DSS_results", "BSobj.rds"),
               dmr = file.path(base, "DSS_results")),
  hmC   = list(bs  = file.path(base, "5hmC_DSS", "5hmC_DSS_results", "BSobj_5hmC.rds"),
               dmr = file.path(base, "5hmC_DSS", "5hmC_DSS_results")))

# each assay's dmr folder must contain <comparison>_DMR.txt
comparisons <- c("WT_CD_vs_KO_CD", "KO_CD_vs_KO_HFD")
out_dir <- file.path(base, "DSS_paired_EMseq_vs_5hmC")

############################################################
# SETTINGS
############################################################
top_n   <- 5          # start small to check pairing, then raise to 20
mode    <- "union"    # "union", "both", "EMseq" (called in EM-seq), "hmC" (called in 5hmC)
rank_by <- "either"   # "either", "EMseq", "hmC" (percentile of |areaStat| within each assay)
ext     <- 500        # bp shown on each side, identical for both assays
ylim_spec <- list(EMseq = c(0, 1), hmC = "auto")   # or e.g. hmC = c(0, 0.3)
pdf_width <- 9; pdf_height <- 6
label_cex <- 0.55     # size of the top-left label (smaller = less intrusive)

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

############################################################
# LOAD BSseq OBJECTS
############################################################
cat("Loading BSseq objects...\n")
bs <- lapply(names(assays), function(a) {
  b <- readRDS(assays[[a]]$bs)
  b <- updateObject(b, verbose = TRUE)   # converts old DelayedArray-based objects
  stopifnot(validObject(b))
  cat(a, ": ", nrow(b), " CpGs, samples: ",
      paste(sampleNames(b), collapse = ", "), "\n", sep = "")
  b
})
names(bs) <- names(assays)
print(bs)

############################################################
# GENE ANNOTATION (GRCm39)
############################################################
txdb  <- TxDb.Mmusculus.UCSC.mm39.refGene
genes <- genes(txdb)
sym   <- unname(mapIds(org.Mm.eg.db, genes$gene_id, "SYMBOL", "ENTREZID", multiVals = "first"))
genes$symbol <- ifelse(is.na(sym), genes$gene_id, sym)
proms <- trim(promoters(genes, upstream = 1000, downstream = 500))

match_style <- function(x, to) {
  suppressWarnings(seqlevelsStyle(x) <- seqlevelsStyle(to)[1])
  keepSeqlevels(x, intersect(seqlevels(x), seqlevels(to)), pruning.mode = "coarse")
}

annotate_regions <- function(regions) {
  g <- match_style(genes, regions); p <- match_style(proms, regions)
  collapse <- function(ov, feat) {
    s <- split(feat$symbol[subjectHits(ov)],
               factor(queryHits(ov), levels = seq_along(regions)))
    vapply(s, function(x) paste(unique(x), collapse = ";"), character(1))
  }
  body <- collapse(findOverlaps(regions, g), g)
  prom <- collapse(findOverlaps(regions, p), p)
  data.frame(
    genes = vapply(seq_along(regions), function(i)
      paste(unique(c(strsplit(body[i], ";")[[1]], strsplit(prom[i], ";")[[1]])),
            collapse = ";"), character(1)),
    location = ifelse(nzchar(body) & nzchar(prom), "promoter+gene_body",
               ifelse(nzchar(prom), "promoter",
               ifelse(nzchar(body), "gene_body", "intergenic"))),
    stringsAsFactors = FALSE)
}

############################################################
# HELPERS
############################################################
# strongest |areaStat| among assay DMRs overlapping each master region
best_stat <- function(regions, gr) {
  st <- rep(NA_real_, length(regions))
  ov <- findOverlaps(regions, gr)
  if (length(ov)) {
    agg <- tapply(gr$stat[subjectHits(ov)], queryHits(ov), max)
    st[as.integer(names(agg))] <- agg
  }
  st
}
pctile <- function(v, ref) if (length(ref) == 0) rep(NA_real_, length(v)) else ecdf(ref)(v)

get_ylim <- function(b, reg, spec) {
  if (!identical(spec, "auto")) return(spec)
  roi <- GRanges(reg$chr, IRanges(max(1, reg$start - ext), reg$end + ext))
  sub <- subsetByOverlaps(b, roi)
  if (nrow(sub) == 0) return(c(0, 1))
  mx <- suppressWarnings(max(getMeth(sub, type = "raw"), na.rm = TRUE))
  if (!is.finite(mx)) return(c(0, 1))
  c(0, min(1, max(0.1, ceiling(mx * 20) / 20)))
}

plot_one <- function(b, reg, spec, label) {
  # thin strip reserved at the top of the page so the label never covers the plot
  par(oma = c(0, 0, 1.2, 0))
  tryCatch({
    showOneDMR(reg[, c("chr", "start", "end")], b, ext = ext,
               ylim = get_ylim(b, reg, spec))
    # label at the very top-left corner of the page, small
    op <- par(xpd = NA)
    text(grconvertX(0.005, "ndc", "user"), grconvertY(0.995, "ndc", "user"),
         label, adj = c(0, 1), cex = label_cex)
    par(op)
  }, error = function(e) {
    plot.new(); text(0.5, 0.5, paste("Plot failed:", conditionMessage(e)))
  })
}

############################################################
# PER-COMPARISON PAIRED FIGURES
############################################################
for (cmp in comparisons) {
  cat("\nComparison:", cmp, "\n")

  dm <- lapply(assays, function(a) {
    d <- read.table(file.path(a$dmr, paste0(cmp, "_DMR.txt")),
                    header = TRUE, sep = "\t", check.names = FALSE)
    d$chr <- as.character(d$chr); d
  })
  gr <- lapply(dm, function(d)
    GRanges(d$chr, IRanges(d$start, d$end), stat = abs(d$areaStat)))

  # master region set from both assays
  regions <- reduce(c(granges(gr$EMseq), granges(gr$hmC)))
  st_em  <- best_stat(regions, gr$EMseq)
  st_hmc <- best_stat(regions, gr$hmC)
  p_em   <- pctile(st_em,  gr$EMseq$stat)
  p_hmc  <- pctile(st_hmc, gr$hmC$stat)

  tab <- data.frame(chr = as.character(seqnames(regions)),
                    start = start(regions), end = end(regions),
                    EMseq_absAreaStat = st_em, hmC_absAreaStat = st_hmc,
                    called_in = ifelse(!is.na(st_em) & !is.na(st_hmc), "both",
                                ifelse(!is.na(st_em), "EMseq_only", "hmC_only")),
                    stringsAsFactors = FALSE)
  tab <- cbind(tab, annotate_regions(regions))
  tab$score <- switch(rank_by,
                      either = pmax(p_em, p_hmc, na.rm = TRUE),
                      EMseq  = p_em,
                      hmC    = p_hmc)

  # mode filter, then keep gene-overlapping regions only
  keep <- switch(mode,
                 union = rep(TRUE, nrow(tab)),
                 both  = tab$called_in == "both",
                 EMseq = !is.na(st_em),
                 hmC   = !is.na(st_hmc))
  tab <- tab[keep & tab$location != "intergenic", ]
  if (nrow(tab) == 0) { cat("No gene-overlapping regions for", cmp, "\n"); next }

  cat("Regions at genes:", nrow(tab), "\n")
  print(table(tab$called_in))

  tab <- tab[order(tab$score, decreasing = TRUE, na.last = TRUE), ]
  sel <- head(tab, top_n); sel$rank <- seq_len(nrow(sel))
  n <- nrow(sel)

  cmp_dir <- file.path(out_dir, cmp)
  dir.create(cmp_dir, showWarnings = FALSE, recursive = TRUE)
  write.table(sel, file.path(cmp_dir, paste0("paired_regions_", cmp, ".txt")),
              sep = "\t", quote = FALSE, row.names = FALSE)

  stem <- sprintf("%03d_%s_%s_%d_%d", sel$rank,
                  gsub("[^A-Za-z0-9;]", "", substr(sel$genes, 1, 30)),
                  sel$chr, sel$start, sel$end)
  label <- function(a, i) sprintf("%s | %s (%s) | %s:%d-%d", a, sel$genes[i],
                                  sel$location[i], sel$chr[i], sel$start[i], sel$end[i])

  for (a in names(assays)) {
    ind_dir <- file.path(cmp_dir, paste0(a, "_individual"))
    dir.create(ind_dir, showWarnings = FALSE, recursive = TRUE)

    # multipage PDF: page i is the same locus in both assays' PDFs
    pdf(file.path(cmp_dir, paste0(cmp, "_", a, "_Top", n, "_paired.pdf")),
        width = pdf_width, height = pdf_height)
    for (i in seq_len(n)) plot_one(bs[[a]], sel[i, ], ylim_spec[[a]], label(a, i))
    dev.off()

    # individual PDFs, named so EM-seq and 5hmC files sort together
    for (i in seq_len(n)) {
      pdf(file.path(ind_dir, paste0(stem[i], "_", a, ".pdf")),
          width = pdf_width, height = pdf_height)
      plot_one(bs[[a]], sel[i, ], ylim_spec[[a]], label(a, i))
      dev.off()
    }
  }
  cat("Finished:", cmp, "| output:", cmp_dir, "\n")
}

############################################################
# RUN INFO
############################################################
writeLines(c(capture.output(sessionInfo()),
             paste("mode:", mode, "| rank_by:", rank_by, "| top_n:", top_n, "| ext:", ext),
             paste("Finished:", format(Sys.time()))),
           file.path(out_dir, "run_info.txt"))

cat("\nAll paired DMR figures completed.\nOutput directory:", out_dir, "\n")