#' Posterior predictive null check for a set of models
#'
#' @param y_in in-sample data used to fit the model and draw from its posterior predictive distribution;
#' @param y_out out-of-sample data located used as the observed data in the posterior predictive checks
#' @param y_val a fixed held-out validation dataset that is only used to setup the model diagnostic
#' @param fitval list of blavaan fit objects fit to validation data
#' @param fitin list of blavaan fit objects fit to in-sample data
#' @param thin used to thin posterior draws that validation diagnostic is based on
#' @param nrep number of posterior predictive samples generated for each model in the ppnc
#' @param extra_diags list of custom diagnostics to be included in ppnc
#' @param seed seed for reproducible results
#' @param progress should a progress bar be printed
#'
#' @returns An object that inherets from class ppnc for which several methods are available, including a summary and plot method.
#' \item{ppp}{numeric matrix of posterior predictive p-values for all diagnostics}
#' \item{kl}{a data frame of KL divergences per model x data pair for all diagnostics}
#' \item{ks}{a data frame of KS statistics per model x data pair for all diagnostics}
#' \item{d_self}{a list of matrices, where each matrix contains the posterior predictive diagnostic values of a specific model}
#' \item{d_cross}{a list of matrices, where each matrix contains the posterior predictive diagnostic values of a specific model under a different model's diagnostic}
#' \item{d_obs}{a list of vectors, where each vector contains the observed diagnostic of a specific model}
#' \item{models}{a vector with model names}
#' \item{direction}{direction (two.sided, less, greater) used to compute posterior predictive p-values for each diagnostic}
#' \item{nrep}{numeric stating number of posterior predictive samples generated}
#' \item{seed}{seed used in ppnc}

#' 
#' @export
#'
#' @examples
#' 
#' 

ppnc <- function(y_in = NULL, y_out, y_val, fitval, fitin, 
                 thin = 1, nrep = 100, extra_diags = NULL, 
                 seed = NULL, progress = TRUE) {
  
  # fitval, fitin: lists of fitted models (same length, same order).
  # Names are used as labels; defaults to M1, M2, ...
  K <- length(fitval)
  stopifnot(is.list(fitval), is.list(fitin), length(fitin) == K)
  mod_names <- names(fitval)
  if (is.null(mod_names)) mod_names <- paste0("M", seq_len(K))
  names(fitval) <- names(fitin) <- mod_names
  
  # y_out should be equal to or smaller than y_in
  stopifnot("y_out should not be larger than y_in" = nrow(y_out) <= nrow(y_in))
  
  # make sure order of observed variables is same across models
  ov_model <- lapply(fitval, lavaan::lavNames, type = "ov")
  ref <- colnames(y_val)[colnames(y_val) %in% unique(unlist(ov_model))]  # data-frame order
  
  stopifnot(all(vapply(ov_model, function(v) setequal(v, ref), logical(1))))  # same items in every model
  stopifnot(identical(colnames(y_out)[colnames(y_out) %in% ref], ref))
  
  y_val <- y_val[, ref, drop = FALSE]
  y_out <- y_out[, ref, drop = FALSE]
  mu_val <- colMeans(y_val)
  n_out  <- nrow(y_out)
  
  # set up additional diagnostics
  specs <- build_diags(extra_diags)
  direction <- get_direction(specs)
  
  # set up progress bar
  n_tasks <- 3 * K + K * (K - 1)
  pb <- if (progress) utils::txtProgressBar(min = 0, max = n_tasks, style = 3) else NULL
  done <- 0
  tick <- function() {
    done <<- done + 1
    if (!is.null(pb)) utils::setTxtProgressBar(pb, done)
  }
  
  # STEP 1: diagnostic setup for each model (validation sample)
  D_val <- vector("list", K); names(D_val) <- mod_names
  prep  <- vector("list", K); names(prep)  <- mod_names
  
  for (k in mod_names) {
    draws <- blavaan::blavInspect(fitval[[k]], "mcmc")
    draws <- as.matrix(do.call(rbind, draws))
    draws <- draws[seq(from = 1, to = nrow(draws), by = thin), , drop = FALSE]
    
    modelmat <- lavaan::lavInspect(fitval[[k]], what = "free")
    estmat   <- lavaan::lavInspect(fitval[[k]], what = "est")
    to_Sigma <- make_pars_to_Sigma(modelmat, estmat)
    
    to_Sigma_ordered <- function(theta) {
      S <- to_Sigma(theta)
      S[ref, ref]
    }
    
    
    D_val[[k]] <- lapply(seq_len(nrow(draws)), function(s) to_Sigma_ordered(draws[s, ]))
    prep[[k]]  <- prep_diag(D_val[[k]], mu_val)
    tick()
  }
  
  # STEP 2: posterior predictive samples from each in-sample fit
  pp <- lapply(seq_along(fitin), function(i) {
    if (!is.null(seed)) set.seed(seed + i)
    ov_i <- lavaan::lavNames(fitin[[i]], type = "ov")
    out <- blavaan::sampleData(fitin[[i]], nrep = nrep, simplify = TRUE)
    res <- lapply(out, function(y) {
      y <- as.matrix(y)
      if (is.null(colnames(y))) colnames(y) <- ov_i
      y[sample(nrow(y), n_out), ref, drop = FALSE]
    })
    tick()
    res
  })
  names(pp) <- names(fitin)
  
  # Helper: score data from model `d` under diagnostic of model `m`
  score <- function(d, m) {
    r <- do.call(rbind, lapply(pp[[d]], all_diags, prep[[m]], D_val[[m]], specs = specs))
    tick()
    r
  }
  
  # STEP 3: posterior predictive check (each model, own data)
  d_self <- lapply(mod_names, function(k) score(k, k))
  names(d_self) <- mod_names
  
  d_obs <- lapply(mod_names, function(k) all_diags(y_out, prep[[k]], D_val[[k]], specs = specs))
  names(d_obs) <- mod_names
  
  ppp <- t(vapply(mod_names, function(k) {
    vapply(names(direction),
           function(nm) p_heldout(d_self[[k]][, nm], d_obs[[k]][[nm]], direction[[nm]]),
           numeric(1))
  }, numeric(length(direction))))
  rownames(ppp) <- mod_names
  
  
  # STEP 4: posterior predictive null check (all ordered pairs)
  # d_cross[["data_from~diagnostic_of"]]; e.g. "B~A" = B's data under A's diagnostic
  pairs <- expand.grid(data = mod_names, diag = mod_names,
                       stringsAsFactors = FALSE)
  pairs <- pairs[pairs$data != pairs$diag, ]
  
  d_cross <- lapply(seq_len(nrow(pairs)),
                    function(i) score(pairs$data[i], pairs$diag[i]))
  names(d_cross) <- paste(pairs$data, pairs$diag, sep = "~")
  
  # Symmetrized KL: for diagnostic model m, compare own data to each other model's data
  kl <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) {
    m <- pairs$diag[i]; d <- pairs$data[i]
    v <- mapply(function(a, b) sym_kld(a, b),
                as.data.frame(d_self[[m]]),
                as.data.frame(d_cross[[paste(d, m, sep = "~")]]))
    data.frame(diagnostic = m, other_data = d, t(v), row.names = NULL)
  }))
  
  # KS distance: for diagnostic model m, compare own data to each other model's data
  ks <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) {
    m <- pairs$diag[i]; d <- pairs$data[i]
    v <- mapply(function(a, b) ks_dist_fast(a, b),
                as.data.frame(d_self[[m]]),
                as.data.frame(d_cross[[paste(d, m, sep = "~")]]))
    data.frame(diagnostic = m, other_data = d, t(v), row.names = NULL)
  }))
  
  # set up output object
  out <- list(ppp = ppp, kl = kl, ks = ks,
              d_self = d_self, d_cross = d_cross, d_obs = d_obs,
              models = mod_names, direction = direction, 
              nrep = nrep, seed = seed)
  class(out) <- "ppnc"
  if (!is.null(pb)) close(pb)
  
  # return ppnc object
  out
  
}

summary.ppnc <- function(object, digits = 3, ...) {
  
  # extract ppp-values
  ppp <- round(object$ppp, digits)
  
  # KL as one K x K matrix per diagnostic (rows = diagnostic model,
  # columns = other model's data), maximum value over diagnostics
  kl <- object$kl
  stat_cols <- setdiff(names(kl), c("diagnostic", "other_data"))
  
  # Maximum KL across diagnostics, plus which diagnostic produced it
  kl_vals <- as.matrix(kl[, stat_cols, drop = FALSE])
  kl$max_kl  <- apply(kl_vals, 1, max, na.rm = TRUE)
  kl$max_which <- stat_cols[apply(kl_vals, 1, which.max)]
  
  kl_mat <- matrix(NA_real_, length(object$models), length(object$models),
                   dimnames = list(diagnostic = object$models,
                                   other_data = object$models))
  kl_mat[cbind(kl$diagnostic, kl$other_data)] <- kl$max_kl
  
  ks <- object$ks
  
  # Maximum KS across diagnostics, plus which diagnostic produced it
  ks_vals <- as.matrix(ks[, stat_cols, drop = FALSE])
  ks$max_ks  <- apply(ks_vals, 1, max, na.rm = TRUE)
  ks$max_which <- stat_cols[apply(ks_vals, 1, which.max)]
  
  ks_mat <- matrix(NA_real_, length(object$models), length(object$models),
                   dimnames = list(diagnostic = object$models,
                                   other_data = object$models))
  ks_mat[cbind(ks$diagnostic, ks$other_data)] <- ks$max_ks
  
  # Organize summary output
  out <- list(ppp = ppp,
              kl_max = round(kl_mat, digits),
              kl_long = kl,
              ks_max = round(ks_mat, digits),
              ks_long = ks,
              models = object$models,
              nrep = object$nrep,
              digits = digits)
  class(out) <- "summary.ppnc"
  out
}


print.summary.ppnc <- function(x, ...) {
  cat("Posterior predictive null check\n")
  cat("Models:", paste(x$models, collapse = ", "),
      "| replications:", x$nrep, "\n\n")
  
  cat("Posterior predictive p-values (rows = model, columns = diagnostic)\n")
  print(x$ppp)
  
  cat("\nSymmetrized KL, maximum across diagnostics\n")
  cat("(rows = diagnostic of model, columns = other model's data;\n")
  cat(" larger = the model's diagnostic separates its own data from the other's)\n")
  print(x$kl_max, na.print = "-")
  
  cat("\nKS distance, maximum across diagnostics\n")
  cat("(rows = diagnostic of model, columns = other model's data;\n")
  cat(" larger = the model's diagnostic separates its own data from the other's)\n")
  print(x$ks_max, na.print = "-")
  
  invisible(x)
}

print.ppnc <- function(x, ...) print(summary(x), ...)

# Set up core plot labels for default diagnostics
core_labels <- c(
  ll     = "Average Log-likelihood",
  chisq  = "Chi-square",
  srmr   = "SRMR",
  maxres = "Maximum residual"
)

# Returns the nice label if one exists, otherwise the original name
diag_label <- function(name, labels = core_labels) {
  ifelse(name %in% names(labels), labels[name], name)
}

# PPNC Plot function
#' @param x object of class ppnc;
#' @param diagnostic which diagnostic should be plotted. Default diagnostics include ll, chisq, srmr, maxres.
#' @param diag_labels how should diagnostic be labelled in title plot?
#' @param distance what distance measure to include in ppnc plots?
#' @param digits how many digits of the distance measure should be printed?
#' @param col_ppc what color to use for the posterior predictive distribution
#' @param col_null what color to use for the ppnc predictive distribution
#' @param common_x logical, should the x-axis be fixed across all plots?
#' @param y_expand add vertical space to plot, mostly to ensure that labels are printed without overlap
#' @param alpha controls the opacity of the density geoms
#' @param ... not currently used

plot.ppnc <- function(x, diagnostic = NULL, diag_labels = NULL, distance = c("KL", "KS"), digits = 2,
                      col_ppc = "purple", col_null = "orange",
                      common_x = FALSE, y_expand = 0.25,
                      alpha = 0.1, ...) {
  library(ggplot2); library(patchwork)
  
  distance <- match.arg(distance)
  mods <- x$models
  K <- length(mods)
  if (is.null(diagnostic)) diagnostic <- colnames(x$d_self[[1]])[1]
  
  # user labels override or extend the core labels
  all_labels <- c(core_labels, diag_labels)
  all_labels <- all_labels[!duplicated(names(all_labels), fromLast = TRUE)]
  diag_nice  <- unname(diag_label(diagnostic, all_labels))
  
  tab <- x[[tolower(distance)]]          # x$kl or x$ks
  if (is.null(tab)) stop("No '", tolower(distance), "' table found in the ppnc object.")
  if (!diagnostic %in% names(tab)) stop("Diagnostic '", diagnostic, "' not found in ", distance, " table.")
  
  get_dist <- function(ri, cj) {
    tab[[diagnostic]][tab$diagnostic == ri & tab$other_data == cj]
  }
  
  # set up x limits
  x_lim <- NULL
  if (common_x) {
    vals <- c(
      unlist(lapply(x$d_self,  function(m) m[, diagnostic])),
      unlist(lapply(x$d_cross, function(m) m[, diagnostic])),
      unlist(lapply(x$d_obs,   function(o) o[[diagnostic]]))
    )
    x_lim <- range(vals, na.rm = TRUE)
    x_lim <- x_lim + c(-1, 1) * 0.05 * diff(x_lim)   # small buffer
  }
  
  # shared theme elements
  th <- list(
    labs(y = "", x = ""),
    ggdist::theme_tidybayes(),
    theme(legend.position = "none",
          plot.title = ggtext::element_markdown(),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank()),
    scale_y_continuous(expand = expansion(mult = c(0, y_expand))),
    coord_cartesian(xlim = x_lim)      # NULL = default per-panel range
  )
  
  # subplot title formatting 
  span <- function(txt, col) sprintf("<span style='color:%s;'>%s</span>", col, txt)
  
  # create subplots
  plots <- vector("list", K * K)
  idx <- 0
  for (i in seq_len(K)) {          # row = model whose diagnostic is used
    for (j in seq_len(K)) {        # column = model whose data is compared
      idx <- idx + 1
      ri <- mods[i]; cj <- mods[j]
      ppc_df <- data.frame(value = x$d_self[[ri]][, diagnostic])
      
      if (i == j) { # ppc plots
        obs <- x$d_obs[[ri]][[diagnostic]]
        ppp <- x$ppp[ri, diagnostic]
        
        p <- ggplot(ppc_df, aes(x = value)) +
          geom_density(fill = col_ppc, color = col_ppc, alpha = alpha) +
          geom_vline(xintercept = obs, linewidth = 0.8) +
          annotate("label", x = Inf, y = Inf, hjust = 1.1, vjust = 1, size = 3.5,
                   parse = TRUE, fill = scales::alpha("white", 0.8), linewidth = 0,
                   label.padding = grid::unit(0, "lines"),
                   label = sprintf("p[post]~`=`~'%s'", formatC(ppp, digits = 3, format = "f"))) +
          ggtitle(sprintf("PPC(d<sub>%s</sub>, %s)", ri, ri))
      } else { # ppnc plots
        # column model's data scored under the row model's diagnostic
        null_df <- data.frame(value = x$d_cross[[paste(cj, ri, sep = "~")]][, diagnostic])
        dval <- get_dist(ri, cj)
        
        p <- ggplot() +
          geom_density(data = ppc_df, aes(x = value),
                       fill = col_ppc, color = col_ppc, alpha = alpha) +
          geom_density(data = null_df, aes(x = value),
                       fill = col_null, color = col_null, alpha = alpha) +
          annotate("text", x = Inf, y = Inf, hjust = 1.1, vjust = 1.5, size = 3.5,
                   label = sprintf("%s = %s", distance,
                                   formatC(dval, digits = digits, format = "f"))) +
          ggtitle(sprintf("PPNC(d<sub>%s</sub>, %s, %s)",
                          ri, span(cj, col_null), span(ri, col_ppc)))
      }
      plots[[idx]] <- p + th
    }
  }
  
  # combine plots in a patchwork
  # add title and caption
  wrap_plots(plots, ncol = K, byrow = TRUE) +
    plot_annotation(
      title = paste0("Diagnostic: ", diag_nice),
      caption = paste0("Diagonal panels report posterior predictive p-values.\nOff-diagonal panels report ",
                        if (distance == "KL") "symmetrized KL divergence"
                        else "Kolmogorov-Smirnov statistic",
                        " between the purple and orange distributions."),
      theme = theme(plot.title = element_text(face = "bold"))
    )
}
