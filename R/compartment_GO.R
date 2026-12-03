# ==============================================================================
# compartment_GO.R
#
# GO over-representation for compartment marker sets, compared side by side with
# clusterProfiler::compareCluster().  The five-compartment dotplot is the figure:
# read it for coherence as much as content -- a tight, distinct signature for
# Neuronal_02 vs a sparse/diffuse one for Neuronal_03 corroborates the
# smeared-block story from the biology side.
#
# Requires: clusterProfiler, org.Hs.eg.db, enrichplot, ggplot2.
# Input: compartment_markers = findMarkers() output (a list of DataFrames, one
#        per compartment, rownames = gene symbols, cols include FDR, summary.logFC).
#
# IMPORTANT (background): enrichment uses `universe` = the genes findMarkers
# actually tested, not the whole genome.  Against a whole-genome default the
# neuronal compartments would all return generic "synaptic transmission / ion
# transport" terms; the tested-gene universe is what lets the *distinguishing*
# biology show.  This still won't fully separate the three neuronal blocks
# (their markers are compartment-vs-everything), so read shared neuronal terms
# with caution and weight the terms that differ across the neuronal columns.
#
# Usage:
#   source(here("R/compartment_GO.R"))
#   library(clusterProfiler); library(org.Hs.eg.db); library(enrichplot)
#
#   sigs     <- compartment_go_signatures(compartment_markers,
#                                         compartment_levels = names(compartment_to_state))
#   universe <- go_universe(compartment_markers)
#   lengths(sigs)                              # sanity: genes per compartment
#
#   go_path <- here("data/NotebookRData/eval_deconv/compartment_GO.rds")
#   if (file.exists(go_path)) {
#     compartment_GO <- readRDS(go_path)
#   } else {
#     compartment_GO <- list(
#       MF = run_compartment_GO(sigs, universe, ont = "MF"),
#       BP = run_compartment_GO(sigs, universe, ont = "BP"))
#     saveRDS(compartment_GO, go_path)
#   }
#
#   plot_compartment_GO(compartment_GO$MF, title = "GO Molecular Function")
#   plot_compartment_GO(compartment_GO$BP, title = "GO Biological Process")
# ==============================================================================


#' Extract up-regulated marker signatures per compartment.
#' @param fdr,lfc thresholds on FDR and |summary.logFC| (matches the notebook rule).
#' @return named list (compartment -> character vector of gene symbols).
compartment_go_signatures <- function(compartment_markers,
                                      compartment_levels = names(compartment_markers),
                                      fdr = 0.05, lfc = 2) {
  sigs <- lapply(compartment_levels, function(cl) {
    m <- compartment_markers[[cl]]
    keep <- !is.na(m$FDR) & m$FDR < fdr & (m$summary.logFC) > lfc
    rownames(m)[keep]
  })
  names(sigs) <- compartment_levels
  
  n <- lengths(sigs)
  if (any(n == 0))
    warning("Empty signature(s), dropped: ", paste(names(n)[n == 0], collapse = ", "))
  if (any(n > 0 & n < 10))
    message("Small signature(s) (<10 genes) -- enrichment will be weak for: ",
            paste(names(n)[n > 0 & n < 10], collapse = ", "))
  sigs[n > 0]
}


#' Background universe = the genes findMarkers tested (shared across compartments).
go_universe <- function(compartment_markers) rownames(compartment_markers[[1]])


#' compareCluster GO enrichment across compartments for one ontology.
#' @param ont "MF", "BP", or "CC".
#' @param simplify collapse redundant GO terms via semantic similarity (BP/MF
#'   are redundancy-heavy; set FALSE if it is slow or errors on your setup).
run_compartment_GO <- function(sigs, universe, ont = c("MF", "BP", "CC"),
                               OrgDb = org.Hs.eg.db::org.Hs.eg.db,
                               simplify = TRUE, simplify_cutoff = 0.7,
                               pvalueCutoff = 0.05, qvalueCutoff = 0.05) {
  ont <- match.arg(ont)
  
  cc <- clusterProfiler::compareCluster(
    geneClusters  = sigs,
    fun           = "enrichGO",
    OrgDb         = OrgDb,
    keyType       = "SYMBOL",
    ont           = ont,
    universe      = universe,
    pAdjustMethod = "BH",
    pvalueCutoff  = pvalueCutoff,
    qvalueCutoff  = qvalueCutoff
  )
  
  if (isTRUE(simplify) && !is.null(cc) && nrow(as.data.frame(cc)) > 0)
    cc <- clusterProfiler::simplify(cc, cutoff = simplify_cutoff,
                                    by = "p.adjust", select_fun = min)
  cc
}


#' Side-by-side dotplot: compartments on x, top GO terms on y.
#' @param showCategory top terms per compartment to display.
plot_compartment_GO <- function(cc, showCategory = 8, title = NULL) {
  if (is.null(cc) || nrow(as.data.frame(cc)) == 0)
    stop("No enriched terms to plot (empty compareCluster result).")
  
  p <- enrichplot::dotplot(cc, showCategory = showCategory) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  if (!is.null(title)) p <- p + ggplot2::ggtitle(title)
  p
}