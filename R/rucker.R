#' I-squared calculation
#'
#' This function calculates the \eqn{I^2} statistic.
#' To use it for the \eqn{I^2_{GX}} metric ensure that the effects are all the same sign (e.g. \code{abs(y)}).
#'
#' @param y Vector of effects.
#' @param s Vector of standard errors.
#'
#' @export
#' @return Isq value
Isq <- function(y, s) {
  k <- length(y)
  w <- 1 / s^2
  sum.w <- sum(w)
  mu.hat <- sum(y * w) / sum.w
  Q <- sum(w * (y - mu.hat)^2)
  Isq <- (Q - (k - 1)) / Q
  Isq <- max(0, Isq)
  return(Isq)
}

PM <- function(y = y, s = s, Alpha = 0.1) {
  k <- length(y)
  df <- k - 1
  sig <- stats::qnorm(1 - Alpha / 2)
  low <- stats::qchisq((Alpha / 2), df)
  up <- stats::qchisq(1 - (Alpha / 2), df)
  med <- stats::qchisq(0.5, df)
  mn <- df
  mode <- df - 1
  Quant <- c(low, mode, mn, med, up)
  L <- length(Quant)
  Tausq <- numeric(L)
  Isq <- numeric(L)
  CI <- matrix(nrow = L, ncol = 2)
  MU <- numeric(L)
  v <- 1 / s^2
  sum.v <- sum(v)
  typS <- sum(v * (k - 1)) / (sum.v^2 - sum(v^2))
  for (j in seq_len(L)) {
    tausq <- 0
    Fstat <- 1
    while (Fstat > 0) {
      w <- 1 / (s^2 + tausq)
      sum.w <- sum(w)
      w2 <- w^2
      yW <- sum(y * w) / sum.w
      Q1 <- sum(w * (y - yW)^2)
      Q2 <- sum(w2 * (y - yW)^2)
      Fstat <- Q1 - Quant[j]
      Ftau <- max(Fstat, 0)
      delta <- Fstat / Q2
      tausq <- tausq + delta
    }
    MU[j] <- yW
    V <- 1 / sum(w)
    Tausq[j] <- max(tausq, 0)
    Isq[j] <- Tausq[j] / (Tausq[j] + typS)
    CI[j, ] <- yW + sig * c(-1, 1) * sqrt(V)
  }
  return(list(tausq = Tausq, muhat = MU, Isq = Isq, CI = CI, quant = Quant))
}


#' MR Rucker framework
#'
#' MR Rucker framework.
#'
#' @param dat Output from [harmonise_data()].
#' @param parameters List of Qthresh for determining transition between models, and alpha values for calculating confidence intervals. Defaults to 0.05 for both in `default_parameters()`.
#'
#' @export
#' @return list
mr_rucker <- function(dat, parameters = default_parameters()) {
  dat <- subset(dat, mr_keep)
  d <- subset(
    dat,
    !duplicated(data.frame(id.exposure, id.outcome)),
    select = c(exposure, outcome, id.exposure, id.outcome)
  )
  res <- list()
  attributes(res)$id.exposure <- d$id.exposure
  attributes(res)$id.outcome <- d$id.outcome
  attributes(res)$exposure <- d$exposure
  attributes(res)$outcome <- d$outcome
  for (j in seq_len(nrow(d))) {
    x <- subset(dat, exposure == d$exposure[j] & outcome == d$outcome[j])
    message(x$exposure[1], " - ", x$outcome[1])
    res[[j]] <- mr_rucker_internal(x, parameters)
  }
  return(res)
}

mr_rucker_internal <- function(dat, parameters = default_parameters()) {
  if ("mr_keep" %in% names(dat)) {
    dat <- subset(dat, mr_keep)
  }

  if (nrow(dat) < 3) {
    warning("Need at least 3 SNPs")
    return(NULL)
  }

  sign0 <- function(x) {
    x[x == 0] <- 1
    return(sign(x))
  }
  dat$beta.outcome <- dat$beta.outcome * sign0(dat$beta.exposure)
  dat$beta.exposure <- abs(dat$beta.exposure)

  Qthresh <- parameters$Qthresh
  alpha <- parameters$alpha

  nsnp <- nrow(dat)
  b_exp <- dat$beta.exposure
  b_out <- dat$beta.outcome
  se_exp <- dat$se.exposure
  se_out <- dat$se.outcome
  w <- b_exp^2 / se_out^2
  y <- b_out / se_out
  x <- b_exp / se_out
  i <- 1 / se_out

  # IVW FE
  lmod_ivw <- stats::lm(y ~ 0 + x)
  mod_ivw <- summary(lmod_ivw)
  b_ivw_fe <- stats::coefficients(mod_ivw)[1, 1]

  # Q_ivw <- sum((y - x*b_ivw_fe)^2)
  Q_ivw <- mod_ivw$sigma^2 * (nsnp - 1)
  Q_df_ivw <- length(b_exp) - 1
  Q_pval_ivw <- stats::pchisq(Q_ivw, Q_df_ivw, lower.tail = FALSE)
  phi_ivw <- Q_ivw / (nsnp - 1)

  se_ivw_fe <- stats::coefficients(mod_ivw)[1, 2] / mod_ivw$sigma
  if (parameters$test_dist == "z") {
    pval_ivw_fe <- stats::pnorm(abs(b_ivw_fe / se_ivw_fe), lower.tail = FALSE) * 2
  } else {
    pval_ivw_fe <- stats::pt(abs(b_ivw_fe / se_ivw_fe), nsnp - 1, lower.tail = FALSE) * 2
  }

  # IVW MRE
  b_ivw_re <- b_ivw_fe
  # Multiplicative random effects: the fixed effects SE scaled by the residual
  # SE, which is not allowed to go below 1, as in mr_ivw(). Under
  # under-dispersion (sigma < 1) this equals the fixed effects SE.
  se_ivw_re <- stats::coefficients(mod_ivw)[1, 2] / min(1, mod_ivw$sigma)
  if (parameters$test_dist == "z") {
    pval_ivw_re <- stats::pnorm(abs(b_ivw_re / se_ivw_re), lower.tail = FALSE) * 2
  } else {
    pval_ivw_re <- stats::pt(abs(b_ivw_re / se_ivw_re), nsnp - 1, lower.tail = FALSE) * 2
  }

  # Egger FE
  lmod_egger <- stats::lm(y ~ 0 + i + x)
  mod_egger <- summary(lmod_egger)

  b1_egger_fe <- stats::coefficients(mod_egger)[2, 1]
  b0_egger_fe <- stats::coefficients(mod_egger)[1, 1]

  # This is equivalent to mod$sigma^2
  # Q_egger <- sum(
  # 	1 / se_out^2 * (b_out - (b0_egger_fe + b1_egger_fe * b_exp))^2
  # )
  Q_egger <- mod_egger$sigma^2 * (nsnp - 2)
  Q_df_egger <- nsnp - 2
  Q_pval_egger <- stats::pchisq(Q_egger, Q_df_egger, lower.tail = FALSE)
  phi_egger <- Q_egger / (nsnp - 2)

  se1_egger_fe <- stats::coefficients(mod_egger)[2, 2] / mod_egger$sigma
  pval1_egger_fe <- stats::pt(abs(b1_egger_fe / se1_egger_fe), nsnp - 2, lower.tail = FALSE) * 2
  se0_egger_fe <- stats::coefficients(mod_egger)[1, 2] / mod_egger$sigma
  if (parameters$test_dist == "z") {
    pval0_egger_fe <- stats::pnorm(abs(b0_egger_fe / se0_egger_fe), lower.tail = FALSE) * 2
  } else {
    pval0_egger_fe <- stats::pt(abs(b0_egger_fe / se0_egger_fe), nsnp - 2, lower.tail = FALSE) * 2
  }

  # Egger RE
  b1_egger_re <- stats::coefficients(mod_egger)[2, 1]
  # As for IVW, the residual SE is not allowed to go below 1
  se1_egger_re <- stats::coefficients(mod_egger)[2, 2] / min(1, mod_egger$sigma)
  pval1_egger_re <- stats::pt(abs(b1_egger_re / se1_egger_re), nsnp - 2, lower.tail = FALSE) * 2
  b0_egger_re <- stats::coefficients(mod_egger)[1, 1]
  se0_egger_re <- stats::coefficients(mod_egger)[1, 2] / min(1, mod_egger$sigma)
  if (parameters$test_dist == "z") {
    pval0_egger_re <- stats::pnorm(abs(b0_egger_re / se0_egger_re), lower.tail = FALSE) * 2
  } else {
    pval0_egger_re <- stats::pt(abs(b0_egger_re / se0_egger_re), nsnp - 2, lower.tail = FALSE) * 2
  }

  results <- data.frame(
    Method = c(
      "IVW fixed effects",
      "IVW random effects",
      "Egger fixed effects",
      "Egger random effects"
    ),
    nsnp = nsnp,
    Estimate = c(b_ivw_fe, b_ivw_re, b1_egger_fe, b1_egger_re),
    SE = c(se_ivw_fe, se_ivw_re, se1_egger_fe, se1_egger_re)
  )
  results$CI_low <- results$Estimate - stats::qnorm(1 - alpha / 2) * results$SE
  results$CI_upp <- results$Estimate + stats::qnorm(1 - alpha / 2) * results$SE
  results$P <- c(pval_ivw_fe, pval_ivw_re, pval1_egger_fe, pval1_egger_re)

  Qdiff <- max(0, Q_ivw - Q_egger)
  Qdiff_p <- stats::pchisq(Qdiff, 1, lower.tail = FALSE)

  Q <- data.frame(
    Method = c("Q_ivw", "Q_egger", "Q_diff"),
    Q = c(Q_ivw, Q_egger, Qdiff),
    df = c(Q_df_ivw, Q_df_egger, 1),
    P = c(Q_pval_ivw, Q_pval_egger, Qdiff_p)
  )

  intercept <- data.frame(
    Method = c("Egger fixed effects", "Egger random effects"),
    Estimate = c(b0_egger_fe, b0_egger_fe),
    SE = c(se0_egger_fe, se0_egger_re)
  )
  intercept$CI_low <- intercept$Estimate - stats::qnorm(1 - alpha / 2) * intercept$SE
  intercept$CI_upp <- intercept$Estimate + stats::qnorm(1 - alpha / 2) * intercept$SE
  intercept$P <- c(pval0_egger_fe, pval0_egger_re)

  if (Q_pval_ivw <= Qthresh) {
    if (Qdiff_p <= Qthresh) {
      if (Q_pval_egger <= Qthresh) {
        res <- "D"
      } else {
        res <- "C"
      }
    } else {
      res <- "B"
    }
  } else {
    res <- "A"
  }

  selected <- results[c("A", "B", "C", "D") %in% res, ]
  selected$Method <- "Rucker"

  if (res %in% c("A", "B")) {
    cd <- stats::cooks.distance(lmod_ivw)
  } else {
    cd <- stats::cooks.distance(lmod_egger)
  }

  return(list(
    rucker = results,
    intercept = intercept,
    Q = Q,
    res = res,
    selected = selected,
    cooksdistance = cd,
    lmod_ivw = lmod_ivw,
    lmod_egger = lmod_egger
  ))
}


#' Run rucker with bootstrap estimates
#'
#' Run Rucker with bootstrap estimates.
#'
#' @param dat Output from [harmonise_data()].
#' @param parameters List of parameters. The default is `default_parameters()`.
#'
#' @return List
#' @export
mr_rucker_bootstrap <- function(dat, parameters = default_parameters()) {
  if ("mr_keep" %in% names(dat)) {
    dat <- subset(dat, mr_keep)
  }

  nboot <- parameters$nboot
  nsnp <- nrow(dat)
  Qthresh <- parameters$Qthresh

  # Main result. mr_rucker() returns a list with one element per
  # exposure-outcome combination; the bootstrap operates on a single combination
  # (see nsnp/dat2 below), so unwrap the first (only) element here and below so
  # the $rucker/$Q/$res/$selected accessors work directly.
  rucker <- mr_rucker(dat, parameters)[[1]]

  # Pre-generate all random values as matrices (nboot x nsnp). The matrix is
  # filled column-by-column, so each column (SNP) must draw from that SNP's
  # N(beta, se); rep(..., each = nboot) lays the means and sds out so the first
  # nboot values belong to SNP 1, the next nboot to SNP 2, etc. Passing the
  # length-nsnp vectors directly would recycle them and scramble which SNP each
  # draw comes from.
  boot_exp <- matrix(
    stats::rnorm(
      nboot * nsnp,
      mean = rep(dat$beta.exposure, each = nboot),
      sd = rep(dat$se.exposure, each = nboot)
    ),
    nrow = nboot,
    ncol = nsnp
  )
  boot_out <- matrix(
    stats::rnorm(
      nboot * nsnp,
      mean = rep(dat$beta.outcome, each = nboot),
      sd = rep(dat$se.outcome, each = nboot)
    ),
    nrow = nboot,
    ncol = nsnp
  )

  dat2 <- dat
  l <- list()
  for (i in seq_len(nboot)) {
    dat2$beta.exposure <- boot_exp[i, ]
    dat2$beta.outcome <- boot_out[i, ]
    l[[i]] <- mr_rucker(dat2, parameters)[[1]]
  }

  modsel <- data.table::rbindlist(lapply(l, function(x) x$selected), fill = TRUE, use.names = TRUE)
  data.table::setDF(modsel)
  modsel$model <- vapply(l, function(x) x$res, character(1))

  bootstrap <- data.frame(
    Q = c(rucker$Q$Q[1], vapply(l, function(x) x$Q$Q[1], numeric(1))),
    Qdash = c(rucker$Q$Q[2], vapply(l, function(x) x$Q$Q[2], numeric(1))),
    model = c(rucker$res, vapply(l, function(x) x$res, character(1))),
    i = c("Full", rep("Bootstrap", nboot))
  )

  # Get the median estimate
  rucker_point <- rucker$selected
  rucker_point$Method <- "Rucker point estimate"

  rucker_median <- data.frame(
    Method = "Rucker median",
    nsnp = nsnp,
    Estimate = stats::median(modsel$Estimate),
    SE = stats::mad(modsel$Estimate),
    CI_low = stats::quantile(modsel$Estimate, 0.025),
    CI_upp = stats::quantile(modsel$Estimate, 0.975)
  )
  rucker_median$P <- 2 *
    stats::pt(abs(rucker_median$Estimate / rucker_median$SE), nsnp - 1, lower.tail = FALSE)

  rucker_mean <- data.frame(
    Method = "Rucker mean",
    nsnp = nsnp,
    Estimate = mean(modsel$Estimate),
    SE = stats::sd(modsel$Estimate)
  )
  rucker_mean$CI_low <- rucker_mean$Estimate -
    stats::qnorm(Qthresh / 2, lower.tail = TRUE) * rucker_mean$SE
  rucker_mean$CI_upp <- rucker_mean$Estimate +
    stats::qnorm(Qthresh / 2, lower.tail = TRUE) * rucker_mean$SE
  rucker_mean$P <- 2 *
    stats::pt(abs(rucker_mean$Estimate / rucker_mean$SE), nsnp - 1, lower.tail = FALSE)

  res <- rbind(rucker$rucker, rucker_point, rucker_mean, rucker_median)
  rownames(res) <- NULL

  p1 <- ggplot2::ggplot(bootstrap, ggplot2::aes(x = Q, y = Qdash)) +
    ggplot2::geom_point(ggplot2::aes(colour = model)) +
    ggplot2::geom_point(data = subset(bootstrap, i == "Full")) +
    ggplot2::scale_colour_brewer(type = "qual") +
    ggplot2::xlim(0, max(bootstrap$Q, bootstrap$Qdash)) +
    ggplot2::ylim(0, max(bootstrap$Q, bootstrap$Qdash)) +
    ggplot2::geom_abline(slope = 1, colour = "grey") +
    ggplot2::geom_abline(
      slope = 1,
      intercept = -stats::qchisq(Qthresh, 1, lower.tail = FALSE),
      linetype = "dotted"
    ) +
    ggplot2::geom_hline(
      yintercept = stats::qchisq(Qthresh, nsnp - 2, lower.tail = FALSE),
      linetype = "dotted"
    ) +
    ggplot2::geom_vline(
      xintercept = stats::qchisq(Qthresh, nsnp - 1, lower.tail = FALSE),
      linetype = "dotted"
    ) +
    ggplot2::labs(x = "Q", y = "Q'")

  modsel$model_name <- "IVW"
  modsel$model_name[modsel$model %in% c("C", "D")] <- "Egger"

  p2 <- ggplot2::ggplot(modsel, ggplot2::aes(x = Estimate)) +
    ggplot2::geom_density(ggplot2::aes(fill = model_name), alpha = 0.4) +
    ggplot2::geom_vline(
      data = res,
      ggplot2::aes(xintercept = Estimate, colour = Method)
    ) +
    ggplot2::scale_colour_brewer(type = "qual") +
    ggplot2::scale_fill_brewer(type = "qual") +
    ggplot2::labs(fill = "Bootstrap estimates", colour = "")

  return(list(
    rucker = rucker,
    res = res,
    bootstrap_estimates = modsel,
    boostrap_q = bootstrap,
    q_plot = p1,
    e_plot = p2
  ))
}


#' Run rucker with jackknife estimates
#'
#' Run rucker with jackknife estimates.
#'
#' @param dat Output from harmonise_data.
#' @param parameters List of parameters. The default is `default_parameters()`.
#'
#' @export
#' @return List
mr_rucker_jackknife <- function(dat, parameters = default_parameters()) {
  dat <- subset(dat, mr_keep)
  d <- subset(
    dat,
    !duplicated(data.frame(id.exposure, id.outcome)),
    select = c(exposure, outcome, id.exposure, id.outcome)
  )
  res <- list()
  attributes(res)$id.exposure <- d$id.exposure
  attributes(res)$id.outcome <- d$id.outcome
  attributes(res)$exposure <- d$exposure
  attributes(res)$outcome <- d$outcome
  for (j in seq_len(nrow(d))) {
    x <- subset(dat, exposure == d$exposure[j] & outcome == d$outcome[j])
    message(x$exposure[1], " - ", x$outcome[1])
    res[[j]] <- mr_rucker_jackknife_internal(x, parameters)
  }
  return(res)
}

mr_rucker_jackknife_internal <- function(dat, parameters = default_parameters()) {
  if ("mr_keep" %in% names(dat)) {
    dat <- subset(dat, mr_keep)
  }

  nboot <- parameters$nboot
  nsnp <- nrow(dat)
  Qthresh <- parameters$Qthresh

  # Main result
  rucker <- mr_rucker_internal(dat, parameters)
  rucker_point <- rucker$selected
  rucker_point$Method <- "Rucker point estimate"

  if (nrow(dat) < 15) {
    message("Too few SNPs for jackknife")
    res <- rbind(rucker$rucker, rucker_point)
    return(list(
      rucker = rucker,
      res = res,
      bootstrap_estimates = NULL,
      boostrap_q = NULL,
      q_plot = NULL,
      e_plot = NULL
    ))
  } else {
    n <- nrow(dat)
    boot_idx <- matrix(
      sample.int(n, n * nboot, replace = TRUE),
      nrow = nboot,
      ncol = n
    )
    l <- lapply(seq_len(nboot), function(i) {
      mr_rucker_internal(dat[boot_idx[i, ], ], parameters)
    })

    modsel <- data.table::rbindlist(
      lapply(l, function(x) x$selected),
      fill = TRUE,
      use.names = TRUE
    )
    data.table::setDF(modsel)
    modsel$model <- vapply(l, function(x) x$res, character(1))

    bootstrap <- data.frame(
      Q = c(rucker$Q$Q[1], vapply(l, function(x) x$Q$Q[1], numeric(1))),
      Qdash = c(rucker$Q$Q[2], vapply(l, function(x) x$Q$Q[2], numeric(1))),
      model = c(rucker$res, vapply(l, function(x) x$res, character(1))),
      i = c("Full", rep("Jackknife", nboot))
    )

    # Get the median estimate

    rucker_median <- data.frame(
      Method = "Rucker median (JK)",
      nsnp = nsnp,
      Estimate = stats::median(modsel$Estimate),
      SE = stats::mad(modsel$Estimate),
      CI_low = stats::quantile(modsel$Estimate, 0.025),
      CI_upp = stats::quantile(modsel$Estimate, 0.975)
    )
    rucker_median$P <- 2 *
      stats::pt(abs(rucker_median$Estimate / rucker_median$SE), nsnp - 1, lower.tail = FALSE)

    rucker_mean <- data.frame(
      Method = "Rucker mean (JK)",
      nsnp = nsnp,
      Estimate = mean(modsel$Estimate),
      SE = stats::sd(modsel$Estimate)
    )
    rucker_mean$CI_low <- rucker_mean$Estimate -
      stats::qnorm(Qthresh / 2, lower.tail = TRUE) * rucker_mean$SE
    rucker_mean$CI_upp <- rucker_mean$Estimate +
      stats::qnorm(Qthresh / 2, lower.tail = TRUE) * rucker_mean$SE
    rucker_mean$P <- 2 *
      stats::pt(abs(rucker_mean$Estimate / rucker_mean$SE), nsnp - 1, lower.tail = FALSE)

    res <- rbind(rucker$rucker, rucker_point, rucker_mean, rucker_median)
    rownames(res) <- NULL

    p1 <- ggplot2::ggplot(bootstrap, ggplot2::aes(x = Q, y = Qdash)) +
      ggplot2::geom_point(ggplot2::aes(colour = model)) +
      ggplot2::geom_point(data = bootstrap[bootstrap$i == "Full", ]) +
      ggplot2::scale_colour_brewer(type = "qual") +
      ggplot2::xlim(0, max(bootstrap$Q, bootstrap$Qdash)) +
      ggplot2::ylim(0, max(bootstrap$Q, bootstrap$Qdash)) +
      ggplot2::geom_abline(slope = 1, colour = "grey") +
      ggplot2::geom_abline(
        slope = 1,
        intercept = -stats::qchisq(Qthresh, 1, lower.tail = FALSE),
        linetype = "dotted"
      ) +
      ggplot2::geom_hline(
        yintercept = stats::qchisq(Qthresh, nsnp - 2, lower.tail = FALSE),
        linetype = "dotted"
      ) +
      ggplot2::geom_vline(
        xintercept = stats::qchisq(Qthresh, nsnp - 1, lower.tail = FALSE),
        linetype = "dotted"
      ) +
      ggplot2::labs(x = "Q", y = "Q'")

    modsel$model_name <- "IVW"
    modsel$model_name[modsel$model %in% c("C", "D")] <- "Egger"

    p2 <- ggplot2::ggplot(modsel, ggplot2::aes(x = Estimate)) +
      ggplot2::geom_density(ggplot2::aes(fill = model_name), alpha = 0.4) +
      ggplot2::geom_vline(
        data = res,
        ggplot2::aes(xintercept = Estimate, colour = Method)
      ) +
      ggplot2::scale_colour_brewer(type = "qual") +
      ggplot2::scale_fill_brewer(type = "qual") +
      ggplot2::labs(fill = "Bootstrap estimates", colour = "")

    return(list(
      rucker = rucker,
      res = res,
      bootstrap_estimates = modsel,
      boostrap_q = bootstrap,
      q_plot = p1,
      e_plot = p2
    ))
  }
}


#' MR Rucker with outliers automatically detected and removed
#'
#' Uses Cook's distance D > 4/nsnp to iteratively remove outliers.
#'
#' @param dat Output from [harmonise_data()].
#' @param parameters List of parameters. The default is `default_parameters()`.
#'
#' @return List
#' @export
mr_rucker_cooksdistance <- function(dat, parameters = default_parameters()) {
  if ("mr_keep" %in% names(dat)) {
    dat <- subset(dat, mr_keep)
  }

  dat_orig <- dat
  # mr_rucker() returns one element per exposure-outcome combination; this
  # function operates on a single combination, so unwrap the first element here
  # and below so the $cooksdistance/$selected/$rucker accessors work directly.
  rucker_orig <- mr_rucker(dat_orig, parameters)[[1]]
  rucker <- rucker_orig
  cooks_threshold <- 4 / nrow(dat)
  index <- rucker_orig$cooksdistance > cooks_threshold

  i <- 1
  l <- list()
  while (any(index) && sum(!index) > 3) {
    dat <- dat[!index, ]
    cooks_threshold <- 4 / nrow(dat)
    rucker <- mr_rucker(dat, parameters)[[1]]
    l[[i]] <- rucker
    index <- rucker$cooksdistance > cooks_threshold
    i <- i + 1
  }

  rucker$removed_snps <- dat_orig$SNP[!dat_orig$SNP %in% dat$SNP]
  rucker$selected$Method <- "Rucker (CD)"
  rucker$rucker$Method <- paste0(rucker$rucker$Method, " (CD)")
  return(rucker)
}
