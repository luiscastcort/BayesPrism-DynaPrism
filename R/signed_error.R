# ==============================================================================
# signed_error.R
#
# Per-state signed fraction error (estimated - true) and its DynaPrism-vs-
# BayesPrism shift.  Collinearity says which states are confusable (symmetric);
# the signed error says which direction the mass actually moves.  Because
# fractions sum to 1, signed errors sum to ~0 across states per sample -- an
# overestimate somewhere is an underestimate elsewhere, i.e. a flow.
#
# Inputs (notebook objects):
#   lib_frac[[method]]   : samples x states fraction matrix/table
#                          (incl. the ground-truth entry)
#   state_to_compartment : named chr vector, names = states -> compartment
#
# Usage:
#   source(here("R/signed_error.R"))
#   serr <- state_signed_error(lib_s_frac, truth = "Ground Truth",
#                              state_to_compartment = state_to_compartment)
#
#   plot_signed_error(serr, compartment_levels = names(compartment_to_state),
#                     highlight = c("Oligo_01","Oligo_03","Excit_09","Excit_13"))
#
#   shift <- state_error_shift(serr, reference_method = "BayesPrism",
#                              target_method = dp_name)
#   plot_error_shift(shift, compartment_levels = names(compartment_to_state),
#                    highlight = c("Oligo_01","Oligo_03"))
#
# within_normalize = TRUE renormalises each compartment's states to sum to 1
# before differencing -> conditional flow ("given the compartment total, where
# is it misallocated"), making the per-compartment zero-sum explicit.
# ==============================================================================


# ------------------------------------------------------------------------------
# Long-format signed error, per sample / state / method
# ------------------------------------------------------------------------------

state_signed_error <- function(lib_frac, state_to_compartment,
                               truth = "Ground Truth",
                               methods = setdiff(names(lib_frac), truth),
                               compartment_levels = NULL,
                               within_normalize = FALSE) {
  
  G_full <- as.matrix(lib_frac[[truth]])
  
  renorm_within <- function(M, cols_by_comp) {
    for (cols in cols_by_comp) {
      rs <- rowSums(M[, cols, drop = FALSE]); rs[rs == 0] <- NA_real_
      M[, cols] <- sweep(M[, cols, drop = FALSE], 1, rs, "/")
    }
    M
  }
  
  parts <- lapply(methods, function(m) {
    E <- as.matrix(lib_frac[[m]])
    shared_s <- intersect(rownames(E), rownames(G_full))
    shared_k <- intersect(colnames(E), colnames(G_full))
    Em <- E[shared_s, shared_k, drop = FALSE]
    Gm <- G_full[shared_s, shared_k, drop = FALSE]
    
    if (within_normalize) {
      cm  <- state_to_compartment[shared_k]
      cbc <- split(shared_k, cm)
      Em  <- renorm_within(Em, cbc)
      Gm  <- renorm_within(Gm, cbc)
    }
    
    D <- Em - Gm                                   # samples x states
    data.frame(
      method       = m,
      sample       = rep(rownames(D), times = ncol(D)),
      state        = rep(colnames(D), each  = nrow(D)),
      inferred     = as.vector(Em),
      truth        = as.vector(Gm),
      signed_error = as.vector(D),
      stringsAsFactors = FALSE
    )
  })
  
  res <- do.call(rbind, parts)
  comp_lvls <- if (is.null(compartment_levels)) unique(state_to_compartment)
  else compartment_levels
  res$compartment <- factor(state_to_compartment[res$state], levels = comp_lvls)
  res$method      <- factor(res$method, levels = methods)
  res
}


# ------------------------------------------------------------------------------
# DynaPrism - BayesPrism directional shift, per state
# ------------------------------------------------------------------------------

#' Per-state mean signed error for two methods and their difference (target -
#' reference).  Positive shift = target pushes more mass onto the state than
#' the reference does; the shifts sum to ~0 within each sample's simplex.
state_error_shift <- function(serr_df, reference_method, target_method) {
  m   <- aggregate(signed_error ~ state + compartment + method, serr_df, mean)
  ref <- m[m$method == reference_method, c("state", "compartment", "signed_error")]
  tgt <- m[m$method == target_method,    c("state", "signed_error")]
  names(ref)[names(ref) == "signed_error"] <- "ref_error"
  names(tgt)[names(tgt) == "signed_error"] <- "tgt_error"
  df <- merge(ref, tgt, by = "state")
  df$shift <- df$tgt_error - df$ref_error
  df[order(df$compartment, df$shift), ]
}


# ------------------------------------------------------------------------------
# Plot: per-state signed error, methods overlaid, faceted by compartment
# ------------------------------------------------------------------------------

.bold_highlight <- function(state_levels, highlight)
  ifelse(state_levels %in% highlight, "bold", "plain")

plot_signed_error <- function(serr_df, compartment_levels = NULL,
                              highlight = character(0), method_colors = NULL,
                              show_samples = TRUE,
                              order_by = c("mean_error", "state"),
                              title = "Per-state signed fraction error",
                              subtitle = "Estimated - true; positive = overestimated (absorbs mass)") {
  order_by <- match.arg(order_by)
  if (!is.null(compartment_levels))
    serr_df$compartment <- factor(serr_df$compartment, levels = compartment_levels)
  
  # order states within compartment (ascending -> most-overestimated at top)
  st <- aggregate(signed_error ~ state + compartment, serr_df, mean)
  st <- if (order_by == "mean_error")
    st[order(st$compartment, st$signed_error), ]
  else
    st[order(st$compartment, as.character(st$state)), ]
  serr_df$state <- factor(serr_df$state, levels = as.character(st$state))
  
  dodge <- ggplot2::position_dodge(width = 0.6)
  
  p <- ggplot(serr_df, aes(signed_error, state, color = method, group = method)) +
    geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.5)
  
  if (show_samples)
    p <- p + geom_point(position = dodge, alpha = 0.22, size = 1)
  
  p <- p +
    stat_summary(fun = mean, geom = "point", size = 2.6, position = dodge) +
    facet_grid(compartment ~ ., scales = "free_y", space = "free_y") +
    labs(title = title, subtitle = subtitle,
         x = "Signed fraction error", y = NULL, color = NULL) +
    theme_minimal(base_size = 10) +
    theme(legend.position = "top",
          strip.text.y = element_text(angle = 0, face = "bold"),
          panel.grid.minor = element_blank(),
          panel.grid.major.y = element_blank(),
          axis.text.y = element_text(
            face = .bold_highlight(levels(serr_df$state), highlight)))
  
  if (!is.null(method_colors)) p <- p + scale_color_manual(values = method_colors)
  p
}


# ------------------------------------------------------------------------------
# Plot: the DynaPrism - BayesPrism shift (isolates niche pressure's direction)
# ------------------------------------------------------------------------------

plot_error_shift <- function(shift_df, compartment_levels = NULL,
                             highlight = character(0),
                             title = "Niche-pressure directional shift",
                             subtitle = "DynaPrism - BayesPrism mean signed error; >0 = niche pressure adds mass") {
  if (!is.null(compartment_levels))
    shift_df$compartment <- factor(shift_df$compartment, levels = compartment_levels)
  
  shift_df <- shift_df[order(shift_df$compartment, shift_df$shift), ]
  shift_df$state <- factor(shift_df$state, levels = as.character(shift_df$state))
  shift_df$dir   <- ifelse(shift_df$shift >= 0, "gains mass", "loses mass")
  
  ggplot(shift_df, aes(shift, state, fill = dir)) +
    geom_vline(xintercept = 0, linetype = "dashed", alpha = 0.5) +
    geom_col(width = 0.7) +
    facet_grid(compartment ~ ., scales = "free_y", space = "free_y") +
    scale_fill_manual(values = c(`gains mass` = "#B2182B", `loses mass` = "#2166AC"),
                      name = NULL) +
    labs(title = title, subtitle = subtitle,
         x = "Shift in signed error (DynaPrism - BayesPrism)", y = NULL) +
    theme_minimal(base_size = 10) +
    theme(legend.position = "top",
          strip.text.y = element_text(angle = 0, face = "bold"),
          panel.grid.minor = element_blank(),
          panel.grid.major.y = element_blank(),
          axis.text.y = element_text(
            face = .bold_highlight(as.character(shift_df$state), highlight)))
}