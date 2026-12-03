# ==============================================================================
# sweep_metrics.R
#
# Helper functions for beta sweep evaluation.
# Compatible with data_HuukiMyers.qmd (uses same variable names), NicheError.qmd
# (same normalization pattern), and eval_functions.R (eval_CTSE / eval_frac).
#
# Requires: eval_functions.R to be sourced first (for eval_CTSE, eval_frac).
#
# Main entry point: compute_sweep_metrics()
# One-time setup:   build_sweep_gt()
# ==============================================================================


# ------------------------------------------------------------------------------
# 1.  build_sweep_gt
# ------------------------------------------------------------------------------

#' Build all ground-truth arrays needed for the beta sweep
#'
#' Follows the exact same approach as NicheError.qmd so metrics are comparable:
#'   - array dimension order: [Sample × Gene × CellType/State]
#'   - eval_CTSE expects raw counts tensors and normalises internally to CP1M
#'   - eval_frac expects a fraction matrix [Sample × CellType]
#'
#' @param state_sample_counts  List from data_HuukiMyers.qmd with $pseudoexp
#'   ([Gene × (Sample:::CellState)] matrix) and $meta ($Sample, $Label columns)
#' @param type_sample_counts   Same structure but at cell-type level (optional)
#' @param gt_frac_t            Ground-truth fraction matrix [Sample × CellType],
#'   e.g. lib_t_frac[["Ground Truth"]] from data_HuukiMyers.qmd (optional)
#'
#' @return Named list:
#'   $state$tensor    [Sample × Gene × CellState]  raw counts
#'   $type$tensor     [Sample × Gene × CellType]   raw counts (if type data supplied)
#'   $frac            [Sample × CellType]           fractions  (if gt_frac_t supplied)
build_sweep_gt <- function(state_sample_counts,
                           type_sample_counts = NULL,
                           gt_frac_t          = NULL) {

  .build_tensor <- function(sc) {
    samples    <- unique(sc$meta$Sample)
    genes      <- rownames(sc$pseudoexp)
    cell_types <- unique(sc$meta$Label)

    tsr <- array(0L,
                 dim      = c(length(samples), length(genes), length(cell_types)),
                 dimnames = list(samples, genes, cell_types))

    for (col_name in colnames(sc$pseudoexp)) {
      parts <- strsplit(col_name, ":::", fixed = TRUE)[[1]]
      if (length(parts) != 2L) next
      n <- parts[1L]; ct <- parts[2L]
      if (n %in% samples && ct %in% cell_types)
        tsr[n, , ct] <- sc$pseudoexp[, col_name]
    }
    tsr
  }

  out <- list()
  out$state <- list(tensor = .build_tensor(state_sample_counts))

  if (!is.null(type_sample_counts))
    out$type <- list(tensor = .build_tensor(type_sample_counts))

  if (!is.null(gt_frac_t))
    out$frac <- gt_frac_t

  out
}


# ------------------------------------------------------------------------------
# 2.  .subset_dp_tensor
# ------------------------------------------------------------------------------

#' Extract and rename a modality-specific sub-tensor from dp_res
#'
#' Subsets the Z array to bulk samples belonging to one (library_prep,
#' library_type) combination, then renames dim-1 from bulk sample IDs to
#' biological sample IDs so it can be aligned with the gt tensor.
#'
#' @param Z_arr       [N_bulk × Gene × CellType] array from @Z
#' @param lib_prep    character; e.g. "Bulk"
#' @param lib_type    character; e.g. "polyA"
#' @param sample_meta data.table with columns blk_sample, sample,
#'   library_prep, library_type (keyed on blk_sample)
#'
#' @return [N_bio × Gene × CellType] array, or NULL if no samples found
.subset_dp_tensor <- function(Z_arr, lib_prep, lib_type, sample_meta) {
  meta_sub <- sample_meta[library_prep == lib_prep & library_type == lib_type]
  blk_ids  <- intersect(meta_sub$blk_sample, dimnames(Z_arr)[[1]])

  if (length(blk_ids) == 0L) return(NULL)

  sub           <- Z_arr[blk_ids, , , drop = FALSE]
  bio_names     <- meta_sub[match(blk_ids, blk_sample), sample]
  dimnames(sub)[[1]] <- bio_names
  sub
}


# ------------------------------------------------------------------------------
# 3.  .summarise_ctse
# ------------------------------------------------------------------------------

#' Collapse eval_CTSE output to one scalar per metric for use in the sweep
#'
#' @param ctse_result  list returned by eval_CTSE()
#' @param metrics      character vector of requested metrics
#'
#' @return named numeric vector
.summarise_ctse <- function(ctse_result, metrics) {
  out <- numeric(0)

  # ExpSCorr: mean across all (gene, cell_state) correlations
  if ("ExpSCorr" %in% metrics && !is.null(ctse_result$ExpSCorr_Summary))
    out["ExpSCorr"] <- mean(ctse_result$ExpSCorr_Summary, na.rm = TRUE)

  # ExpSpe: Lin's CCC averaged across genes — already a scalar
  if ("ExpSpe" %in% metrics && !is.null(ctse_result$ExpSpe_Summary))
    out["ExpSpe"] <- ctse_result$ExpSpe_Summary

  # ExpMAE: mean across cell states
  if ("ExpMAE" %in% metrics && !is.null(ctse_result$ExpMAE_Summary))
    out["ExpMAE"] <- mean(ctse_result$ExpMAE_Summary, na.rm = TRUE)

  # ExpRMSE: mean across cell states
  if ("ExpRMSE" %in% metrics && !is.null(ctse_result$ExpRMSE_Summary))
    out["ExpRMSE"] <- mean(ctse_result$ExpRMSE_Summary, na.rm = TRUE)

  # CvSpe: mean across (gene, cell_state) — expensive, opt-in
  if ("CvSpe" %in% metrics && !is.null(ctse_result$CvSpe_Matrix))
    out["CvSpe"] <- mean(ctse_result$CvSpe_Matrix, na.rm = TRUE)

  out
}


# ------------------------------------------------------------------------------
# 4.  compute_sweep_metrics  (main entry point)
# ------------------------------------------------------------------------------

#' Compute all requested metrics for one dp_res object
#'
#' For each (library_prep × library_type) modality:
#'   1.  Subsets the Z tensor and renames rows to biological sample IDs.
#'   2.  Calls eval_CTSE() for expression metrics.
#'   3.  Calls eval_frac() for fraction metrics (if gt_frac is supplied).
#'   4.  Extracts per-sample ELBO and averages per modality.
#'
#' Tensor format fed to eval_CTSE: [Sample × Gene × CellState] (same as
#' NicheError.qmd and DynaPrism.qmd section 5.2).
#'
#' @param dp_res      BayesPrismOmega object from run.instaprism.Omega() /
#'                    run.prism.Omega()
#' @param gt          Output of build_sweep_gt(); needs $state$tensor and
#'                    optionally $frac
#' @param sample_meta data.table (blk_sample, sample, library_prep, library_type),
#'                    keyed on blk_sample — from colData(blk)
#' @param exp_metrics Character vector; subset of
#'                    c("ExpMAE","ExpRMSE","ExpSCorr","ExpSpe","CvSpe").
#'                    Default excludes CvSpe (expensive: O(G) cor matrices).
#' @param frac_metrics Character vector; subset of
#'                    c("MAE","SCorr","CCorr","MAECorr").
#'                    Ignored when gt$frac is NULL.
#' @param markers_list Named list of marker genes per cell state; passed to
#'                    eval_CTSE for CvSpe_Summary (optional).
#'
#' @return data.table with one row per modality and columns:
#'   library_prep, library_type, ExpMAE, ExpRMSE, ExpSCorr, ExpSpe,
#'   [CvSpe], [frac_MAE, frac_SCorr, ...], [mean_elbo]
compute_sweep_metrics <- function(dp_res,
                                  gt,
                                  sample_meta,
                                  exp_metrics   = c("ExpMAE", "ExpRMSE",
                                                    "ExpSCorr", "ExpSpe"),
                                  frac_metrics  = c("MAE", "SCorr"),
                                  markers_list  = NULL) {

  Z_arr      <- dp_res@posterior.initial.cellState@Z   # [N_bulk × G × K_state]
  gt_tensor  <- gt$state$tensor                         # [N_bio × G × K_state]

  modalities <- unique(sample_meta[, .(library_prep, library_type)])

  rows <- lapply(seq_len(nrow(modalities)), function(m) {
    lp <- modalities$library_prep[m]
    lt <- modalities$library_type[m]

    dp_sub <- .subset_dp_tensor(Z_arr, lp, lt, sample_meta)
    if (is.null(dp_sub)) return(NULL)

    row <- data.table(library_prep = lp, library_type = lt)

    # ---- expression metrics via eval_CTSE ----------------------------------
    if (length(exp_metrics) > 0L) {
      ctse_result <- eval_CTSE(inf_exp_tsr  = dp_sub,
                                true_exp_tsr = gt_tensor,
                                metrics      = exp_metrics,
                                markers_list = markers_list)
      scalars <- .summarise_ctse(ctse_result, exp_metrics)
      for (nm in names(scalars)) row[[nm]] <- scalars[[nm]]
    }

    # ---- fraction metrics via eval_frac ------------------------------------
    if (length(frac_metrics) > 0L && !is.null(gt$frac)) {
      # theta_f is [N_bulk × K_type]; subset to this modality and rename
      theta_all <- dp_res@posterior.theta_f@theta
      meta_sub  <- sample_meta[library_prep == lp & library_type == lt]
      blk_ids   <- intersect(meta_sub$blk_sample, rownames(theta_all))

      if (length(blk_ids) > 0L) {
        theta_sub          <- theta_all[blk_ids, , drop = FALSE]
        bio_names          <- meta_sub[match(blk_ids, blk_sample), sample]
        rownames(theta_sub) <- bio_names

        frac_result <- eval_frac(inf_frac_mtx  = theta_sub,
                                  true_frac_mtx = gt$frac,
                                  metrics       = frac_metrics)
        for (nm in names(frac_result))
          row[[paste0("frac_", nm)]] <- frac_result[[nm]]
      }
    }

    # ---- ELBO --------------------------------------------------------------
    if (length(dp_res@elbo_per_sample) > 0L) {
      meta_sub <- sample_meta[library_prep == lp & library_type == lt]
      blk_ids  <- intersect(meta_sub$blk_sample, names(dp_res@elbo_per_sample))
      if (length(blk_ids) > 0L)
        row[["mean_elbo"]] <- mean(dp_res@elbo_per_sample[blk_ids], na.rm = TRUE)
    }

    row
  })

  rbindlist(rows, fill = TRUE)
}


# ------------------------------------------------------------------------------
# 5.  plot_beta_sweep
# ------------------------------------------------------------------------------

#' Plot beta sweep results for any combination of metrics
#'
#' Creates a faceted ggplot with one panel per metric, 6 coloured lines for
#' the 6 library modalities.  Direction labels (↓ better / ↑ better) are
#' added automatically.
#'
#' @param sweep_dt  data.table returned by rbindlist() over compute_sweep_metrics()
#'                  calls, with an additional `beta` column
#' @param metrics   character vector of column names to plot;
#'                  defaults to all numeric columns except library_prep/library_type/beta
#' @param xlim      numeric(2); x-axis limits; default c(0, NA)
#'
#' @return a ggplot object
plot_beta_sweep <- function(sweep_dt,
                            metrics = NULL,
                            xlim    = c(0, NA)) {

  library_colors <- c(
    "polyA.Bulk"          = "#E8735A",
    "RiboZeroGold.Bulk"   = "#C8A951",
    "polyA.Cyto"          = "#5BA15B",
    "RiboZeroGold.Cyto"   = "#3EADAB",
    "polyA.Nuc"           = "#7B9FC4",
    "RiboZeroGold.Nuc"    = "#D47FBA"
  )

  # Direction labels: higher or lower is better?
  direction_map <- c(
    ExpMAE      = "ExpMAE (↓ better)",
    ExpRMSE     = "ExpRMSE (↓ better)",
    ExpSCorr    = "ExpSCorr (↑ better)",
    ExpSpe      = "ExpSpe (↑ better)",
    CvSpe       = "CvSpe (↑ better)",
    frac_MAE    = "Frac MAE (↓ better)",
    frac_SCorr  = "Frac SCorr (↑ better)",
    frac_CCorr  = "Frac CCorr (↑ better)",
    frac_MAECorr= "Frac MAECorr (↓ better)",
    mean_elbo   = "ELBO (↑ better)"
  )

  id_cols <- c("beta", "library_prep", "library_type")

  if (is.null(metrics)) {
    num_cols <- setdiff(names(sweep_dt)[sapply(sweep_dt, is.numeric)], "beta")
    metrics  <- num_cols
  }

  plot_dt <- melt(sweep_dt[, c(id_cols, metrics), with = FALSE],
                  id.vars       = id_cols,
                  variable.name = "metric",
                  value.name    = "value")

  plot_dt[, Library := paste(library_type, library_prep, sep = ".")]

  # Apply direction labels where known, keep raw name otherwise
  plot_dt[, metric_label := ifelse(as.character(metric) %in% names(direction_map),
                                   direction_map[as.character(metric)],
                                   as.character(metric))]
  plot_dt[, metric_label := factor(metric_label)]

  ggplot(plot_dt,
         aes(x     = beta,
             y     = value,
             color = Library,
             group = Library)) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 1.5) +
    scale_color_manual(values = library_colors, na.value = "grey50") +
    facet_wrap(~ metric_label, scales = "free_y", ncol = 2) +
    coord_cartesian(xlim = xlim) +
    labs(x = "Beta", y = NULL, color = "Library") +
    theme_minimal(base_size = 12) +
    theme(
      strip.text       = element_text(face = "bold"),
      legend.position  = "right",
      panel.grid.minor = element_blank()
    )
}
