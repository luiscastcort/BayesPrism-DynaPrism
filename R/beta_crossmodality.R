# ==============================================================================
# beta_crossmodality.R
# Reference-free beta selection by cross-modality fraction agreement.
#
# Principle: for a given ref_sample (donor x region), the true cell-state
# composition is one biological fact. Its several library modalities
# (polyA/RiboZeroGold x Bulk/Cyto/Nuc) are technical replicates of that same
# composition. The best beta is the one that makes the estimated fractions
# AGREE across modalities of the same ref_sample -- no ground truth required,
# because modality-invariance is itself the signal.
#
# Design notes tying to DynaPrism:
#   - Fractions come from get.fraction() on the posterior.theta_f slot of each
#     BayesPrismOmega object (one object per beta; all 110 bulk samples inside).
#   - Grouping is by ref_sample (blk_n_meta$ref_sample), NOT by library id.
#   - Fractions are compositional; dispersion uses Aitchison (Euclidean on CLR)
#     or Jensen-Shannon. Both respect the simplex. Base-R only; no new deps.
#   - The beta=0 floor: a beta only "earns its keep" if it IMPROVES agreement
#     over no-niche BayesPrism. Reported as delta vs. the beta=0 run.
# ==============================================================================


# ------------------------------------------------------------------------------
# Compositional distance primitives (base R, no new dependencies)
# ------------------------------------------------------------------------------

# Centered log-ratio. Zeros are handled by a small multiplicative replacement
# so log() is finite; pseudo is applied before renormalisation.
.clr <- function(p, pseudo = 1e-6) {
  p <- pmax(as.numeric(p), 0)
  p <- p + pseudo
  p <- p / sum(p)
  log(p) - mean(log(p))
}

# Aitchison distance between two composition vectors = Euclidean between CLRs.
.aitchison <- function(p, q, pseudo = 1e-6) {
  sqrt(sum((.clr(p, pseudo) - .clr(q, pseudo))^2))
}

# Jensen-Shannon divergence between two composition vectors (natural log).
.jsd <- function(p, q, pseudo = 1e-12) {
  p <- pmax(as.numeric(p), 0); p <- (p + pseudo) / sum(p + pseudo)
  q <- pmax(as.numeric(q), 0); q <- (q + pseudo) / sum(q + pseudo)
  m <- 0.5 * (p + q)
  kl <- function(a, b) sum(a * log(a / b))
  0.5 * kl(p, m) + 0.5 * kl(q, m)
}


# ------------------------------------------------------------------------------
# Per-group dispersion of a set of composition vectors
# ------------------------------------------------------------------------------
# `mat` is (n_modalities x K). Dispersion = mean pairwise distance among the
# modality vectors. Mean (not sum) so groups with more modalities are not
# over-weighted vs. groups with fewer (some sample x modality cells are missing).
# Groups with < 2 modalities carry no cross-modality information and are dropped
# upstream.
.group_dispersion <- function(mat, metric = c("aitchison", "jsd")) {
  metric <- match.arg(metric)
  d <- if (metric == "aitchison") .aitchison else .jsd
  n <- nrow(mat)
  if (n < 2L) return(NA_real_)
  acc <- 0; cnt <- 0L
  for (i in seq_len(n - 1L))
    for (j in (i + 1L):n) {
      acc <- acc + d(mat[i, ], mat[j, ]); cnt <- cnt + 1L
    }
  acc / cnt
}


# ------------------------------------------------------------------------------
# Fraction extraction from one BayesPrismOmega object
# ------------------------------------------------------------------------------
# Returns a data.frame: rows = bulk samples (blk_sample), cols = cell states or
# types. The fraction matrix lives directly in the @theta slot of the chosen
# posterior object -- no accessor function, just read the slot.
#   which.theta = "state" -> posterior.initial.cellState@theta (cell-state level)
#                 "type"  -> posterior.initial.cellType@theta  (cell-type level)
#                 "final" -> posterior.theta_f@theta           (final pass)
# Default is "state": the resolution shown in the object, and the one at which
# niche pressure is applied per gene x state.
extract_fractions <- function(obj, which.theta = c("state", "type", "final")) {
  which.theta <- match.arg(which.theta)
  theta_obj <- switch(which.theta,
                      state = obj@posterior.initial.cellState,
                      type  = obj@posterior.initial.cellType,
                      final = obj@posterior.theta_f)
  fr <- theta_obj@theta                     # samples x states/types matrix
  as.data.frame(fr, check.names = FALSE)
}


# ------------------------------------------------------------------------------
# Cross-modality loss for a single run object
# ------------------------------------------------------------------------------
#' @param obj a BayesPrismOmega (one beta).
#' @param blk_meta data.frame/data.table with columns blk_sample, ref_sample
#'   (and optionally library_prep, library_type). Maps bulk id -> biological
#'   unit. Rows whose blk_sample is absent from obj's fractions are ignored.
#' @param group.by column in blk_meta defining the modality-invariant unit.
#'   Default "ref_sample". Could be set to a donor-only column to pool regions,
#'   but ref_sample (donor x region) is the correct invariant here.
#' @param metric "aitchison" (default) or "jsd".
#' @return list(loss = scalar mean over groups,
#'              per_group = named vector of per-group dispersions,
#'              n_groups = number of groups with >= 2 modalities).
crossmodality_loss <- function(obj, blk_meta,
                               group.by    = "ref_sample",
                               which.theta = "state",
                               metric      = "aitchison") {
  fr <- extract_fractions(obj, which.theta = which.theta)
  meta <- as.data.frame(blk_meta)
  stopifnot("blk_sample" %in% names(meta), group.by %in% names(meta))
  
  # align meta to the fractions actually present
  meta <- meta[meta$blk_sample %in% rownames(fr), , drop = FALSE]
  fr   <- fr[meta$blk_sample, , drop = FALSE]
  
  groups <- split(seq_len(nrow(meta)), meta[[group.by]])
  per_group <- vapply(groups, function(ix) {
    if (length(ix) < 2L) return(NA_real_)
    .group_dispersion(as.matrix(fr[ix, , drop = FALSE]), metric = metric)
  }, numeric(1))
  
  per_group <- per_group[is.finite(per_group)]
  list(loss      = mean(per_group),
       per_group = per_group,
       n_groups  = length(per_group))
}


# ------------------------------------------------------------------------------
# Sweep over a list of run objects (one per beta)
# ------------------------------------------------------------------------------
#' @param runs named list of BayesPrismOmega objects. Names should be the beta
#'   values (as character) OR pass `betas` explicitly. A beta=0 (BayesPrism
#'   baseline) run, if present, is used as the improvement floor.
#' @param blk_meta as in crossmodality_loss.
#' @return data.frame (long) with columns beta, loss, n_groups, delta_vs_b0,
#'   plus attribute "per_group" (list of per-group vectors keyed by beta).
sweep_crossmodality <- function(runs, blk_meta, betas = NULL,
                                group.by = "ref_sample",
                                which.theta = "state",
                                metric = "aitchison") {
  if (is.null(betas)) betas <- as.numeric(names(runs))
  stopifnot(length(betas) == length(runs), !anyNA(betas))
  
  res <- lapply(seq_along(runs), function(i)
    crossmodality_loss(runs[[i]], blk_meta,
                       group.by = group.by,
                       which.theta = which.theta,
                       metric = metric))
  
  loss     <- vapply(res, `[[`, numeric(1), "loss")
  n_groups <- vapply(res, `[[`, integer(1), "n_groups")
  
  ord   <- order(betas)
  betas <- betas[ord]; loss <- loss[ord]; n_groups <- n_groups[ord]
  per_group <- setNames(lapply(res[ord], `[[`, "per_group"), betas)
  
  b0 <- if (any(betas == 0)) loss[betas == 0] else NA_real_
  
  df <- data.frame(beta = betas, loss = loss, n_groups = n_groups,
                   delta_vs_b0 = loss - b0,   # negative = improvement over BP
                   row.names = NULL)
  attr(df, "per_group") <- per_group
  df
}


# ------------------------------------------------------------------------------
# Pick beta
# ------------------------------------------------------------------------------
# Returns the beta minimising cross-modality loss, subject to the floor: it must
# improve on beta=0 (delta_vs_b0 < 0) when a baseline is present. If no beta
# improves over BP, returns beta=0 with a warning -- niche pressure is not
# earning its keep under this criterion at the betas tried.
select_beta <- function(sweep_df) {
  if (any(is.finite(sweep_df$delta_vs_b0))) {
    improving <- sweep_df[is.finite(sweep_df$delta_vs_b0) &
                            sweep_df$delta_vs_b0 < 0, , drop = FALSE]
    if (nrow(improving) == 0L) {
      warning("No beta improves cross-modality agreement over beta=0.")
      return(sweep_df$beta[sweep_df$beta == 0])
    }
    return(improving$beta[which.min(improving$loss)])
  }
  sweep_df$beta[which.min(sweep_df$loss)]
}


# ------------------------------------------------------------------------------
# Usage sketch (not run)
# ------------------------------------------------------------------------------
# betas <- c(0, 1, 2, 3, 5, 8, 13)
# runs  <- setNames(lapply(betas, function(b)
#            run.prism.Omega(prism, omega.control = oc, beta = b, ...)),
#          as.character(betas))
#
# sw  <- sweep_crossmodality(runs, blk_n_meta, metric = "aitchison")
# print(sw)                    # beta, loss, n_groups, delta_vs_b0
# b_hat <- select_beta(sw)     # reference-free choice
#
# # Validation on Huuki-Myers (where truth exists): confirm b_hat lands near the
# # beta that snRNA-truth error would have chosen. That licenses the criterion
# # for SEA-AD / PsychAD, where no paired truth is available.