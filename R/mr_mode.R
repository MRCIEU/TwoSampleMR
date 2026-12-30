#' MR mode estimators
#'
#' Perform simple, weighted, penalised modes, as well as versions that use the NOME assumption.
#'
#' @param dat Output from [harmonise_data()].
#' @param parameters List of parameters. The default is `default_parameters()`.
#' @param mode_method The default is `"all"`. The other choices are `'Simple mode'`, `'Weighted mode'`, `'Penalised mode'`, `'Simple mode (NOME)'`, `'Weighted mode (NOME)'`.
#'
#' @export
#' @return data frame
mr_mode <- function(dat, parameters = default_parameters(), mode_method = "all") {
  if ("mr_keep" %in% names(dat)) {
    dat <- subset(dat, mr_keep)
  }

  # The ratio estimate is infinite for SNPs with a beta.exposure of 0
  index <- dat$beta.exposure == 0
  if (any(index)) {
    warning(
      "Removing ",
      sum(index),
      " SNP(s) with beta.exposure of 0 from the mode based estimates"
    )
    dat <- dat[!index, ]
  }

  if (nrow(dat) < 3) {
    warning("Need at least 3 SNPs")
    if (mode_method == "all") {
      return(NULL)
    } else {
      return(list(b = NA, se = NA, pval = NA, nsnp = NA))
    }
  }

  b_exp <- dat$beta.exposure
  b_out <- dat$beta.outcome
  se_exp <- dat$se.exposure
  se_out <- dat$se.outcome

  #--------------------------------------#
  #Function to compute the point estimate#
  #--------------------------------------#
  #BetaIV.in: ratio estimates
  #seBetaIV.in: standard errors of ratio estimates
  beta <- function(BetaIV.in, seBetaIV.in, phi) {
    #Bandwidth rule - modified Silverman's rule proposed by Bickel (2002)
    s <- 0.9 * (min(stats::sd(BetaIV.in), stats::mad(BetaIV.in))) / length(BetaIV.in)^(1 / 5)

    #Standardised weights
    weights <- seBetaIV.in^-2 / sum(seBetaIV.in^-2)

    result <- numeric(length(phi))

    for (j in seq_along(phi)) {
      #Define the actual bandwidth
      h <- max(0.00000001, s * phi[j])
      #Compute the smoothed empirical density function
      densityIV <- stats::density(BetaIV.in, weights = weights, bw = h)
      #Extract the point with the highest density as the point estimate
      result[j] <- densityIV$x[which.max(densityIV$y)]
    }
    return(result)
  }

  #------------------------------------------#
  #Function to estimate SEs through bootstrap#
  #------------------------------------------#
  #BetaIV.in: ratio estimates
  #seBetaIV.in: standard errors of ratio estimates
  #beta_Mode.in: point causal effect estimates
  boot <- function(BetaIV.in, seBetaIV.in, beta_Mode.in, nboot) {
    n <- length(BetaIV.in)
    nphi <- length(phi)

    #Pre-generate all random values as matrices (nboot x n). The matrix is
    #filled column-by-column, so each column j (SNP j) must draw from
    #N(BetaIV.in[j], seBetaIV.in[j]); rep(..., each = nboot) lays the means and
    #sds out so that the first nboot values use SNP 1, the next nboot use SNP 2,
    #and so on. Passing the length-n vectors directly would recycle them and
    #scramble which SNP each draw comes from.
    BetaIV.boot_mat <- matrix(
      stats::rnorm(
        nboot * n,
        mean = rep(BetaIV.in, each = nboot),
        sd = rep(seBetaIV.in[, 1], each = nboot)
      ),
      nrow = nboot,
      ncol = n
    )
    BetaIV.boot_NOME_mat <- matrix(
      stats::rnorm(
        nboot * n,
        mean = rep(BetaIV.in, each = nboot),
        sd = rep(seBetaIV.in[, 2], each = nboot)
      ),
      nrow = nboot,
      ncol = n
    )

    #Pre-compute constants
    ones <- rep(1, n)
    weights <- 1 / seBetaIV.in[, 1]^2

    #Set up a matrix to store the results from each bootstrap iteration
    beta.boot <- matrix(nrow = nboot, ncol = length(beta_Mode.in))

    for (i in seq_len(nboot)) {
      BetaIV.boot <- BetaIV.boot_mat[i, ]
      BetaIV.boot_NOME <- BetaIV.boot_NOME_mat[i, ]

      #Simple mode, not assuming NOME
      beta.boot[i, seq_len(nphi)] <- beta(
        BetaIV.in = BetaIV.boot,
        seBetaIV.in = ones,
        phi = phi
      )
      #Weighted mode, not assuming NOME
      beta.boot[i, (nphi + 1):(2 * nphi)] <- beta(
        BetaIV.in = BetaIV.boot,
        seBetaIV.in = seBetaIV.in[, 1],
        phi = phi
      )
      #Penalised mode, not assuming NOME
      #Penalise each SNP against the weighted-mode estimate for the same phi
      #value, so the per-SNP penalty is not recycled across phi when nphi > 1.
      beta.boot[i, (2 * nphi + 1):(3 * nphi)] <- vapply(
        seq_len(nphi),
        function(j) {
          penalty <- stats::pchisq(
            weights * (BetaIV.boot - beta.boot[i, nphi + j])^2,
            df = 1,
            lower.tail = FALSE
          )
          pen.weights <- weights * pmin(1, penalty * parameters$penk)
          beta(BetaIV.in = BetaIV.boot, seBetaIV.in = sqrt(1 / pen.weights), phi = phi[j])
        },
        numeric(1)
      )

      #Simple mode, assuming NOME
      beta.boot[i, (3 * nphi + 1):(4 * nphi)] <- beta(
        BetaIV.in = BetaIV.boot_NOME,
        seBetaIV.in = ones,
        phi = phi
      )
      #Weighted mode, assuming NOME
      beta.boot[i, (4 * nphi + 1):(5 * nphi)] <- beta(
        BetaIV.in = BetaIV.boot_NOME,
        seBetaIV.in = seBetaIV.in[, 2],
        phi = phi
      )
    }
    return(beta.boot)
  }

  # Parameters
  phi <- parameters$phi
  nboot <- parameters$nboot
  alpha <- parameters$alpha

  #Ratio estimates
  BetaIV <- b_out / b_exp

  #SEs of ratio estimates
  seBetaIV <- cbind(
    sqrt((se_out^2) / (b_exp^2) + ((b_out^2) * (se_exp^2)) / (b_exp^4)), #SEs NOT assuming NOME
    se_out / abs(b_exp)
  ) #SEs ASSUMING NOME

  #Point causal effect estimate using the simple mode
  beta_SimpleMode <- beta(BetaIV.in = BetaIV, seBetaIV.in = rep(1, length(BetaIV)), phi = phi)

  #Point causal effect estimate using the weighted mode (not asusming NOME)
  beta_WeightedMode <- beta(BetaIV.in = BetaIV, seBetaIV.in = seBetaIV[, 1], phi = phi)
  weights <- 1 / seBetaIV[, 1]^2
  # Penalise each SNP against the weighted-mode estimate for the same phi value,
  # so the per-SNP penalty is not recycled across phi when length(phi) > 1.
  beta_PenalisedMode <- vapply(
    seq_along(phi),
    function(j) {
      penalty <- stats::pchisq(
        weights * (BetaIV - beta_WeightedMode[j])^2,
        df = 1,
        lower.tail = FALSE
      )
      pen.weights <- weights * pmin(1, penalty * parameters$penk) # penalized
      beta(BetaIV.in = BetaIV, seBetaIV.in = sqrt(1 / pen.weights), phi = phi[j])
    },
    numeric(1)
  )

  #Point causal effect estimate using the weighted mode (asusming NOME)
  beta_WeightedMode_NOME <- beta(BetaIV.in = BetaIV, seBetaIV.in = seBetaIV[, 2], phi = phi)

  #Combine all point effect estimates in a single vector
  beta_Mode <- rep(c(
    beta_SimpleMode,
    beta_WeightedMode,
    beta_PenalisedMode,
    beta_SimpleMode,
    beta_WeightedMode_NOME
  ))

  #Compute SEs, confidence intervals and P-value
  beta_Mode.boot <- boot(
    BetaIV.in = BetaIV,
    seBetaIV.in = seBetaIV,
    beta_Mode.in = beta_Mode,
    nboot = nboot
  )
  se_Mode <- apply(beta_Mode.boot, 2, stats::mad)

  # Use the same t distribution (df = length(b_exp) - 1) for CIs and p-values
  # so they agree when the number of SNPs is small (issue #558).
  t_crit <- stats::qt(1 - alpha / 2, df = length(b_exp) - 1)
  CIlow_Mode <- beta_Mode - t_crit * se_Mode
  CIupp_Mode <- beta_Mode + t_crit * se_Mode

  P_Mode <- stats::pt(abs(beta_Mode / se_Mode), df = length(b_exp) - 1, lower.tail = FALSE) * 2

  #Vector to indicate the method referring to each row
  Method <- rep(
    c(
      'Simple mode',
      'Weighted mode',
      'Penalised mode',
      'Simple mode (NOME)',
      'Weighted mode (NOME)'
    ),
    each = length(phi)
  )

  #Return a data frame containing the results
  id.exposure <- ifelse("id.exposure" %in% names(dat), dat$id.exposure[1], "")
  id.outcome <- ifelse("id.outcome" %in% names(dat), dat$id.outcome[1], "")
  Results <- data.frame(
    id.exposure = id.exposure,
    id.outcome = id.outcome,
    method = Method,
    nsnp = length(b_exp),
    b = beta_Mode,
    se = se_Mode,
    ci_low = CIlow_Mode,
    ci_upp = CIupp_Mode,
    pval = P_Mode,
    stringsAsFactors = FALSE
  )

  if (mode_method == "all") {
    return(Results)
  } else {
    stopifnot(all(mode_method %in% Results$method))
    i <- which(Results$method == mode_method)
    return(list(b = Results$b[i], se = Results$se[i], pval = Results$pval[i], nsnp = length(b_exp)))
  }

  return(Results)
}


#' MR weighted mode estimator
#'
#' @param b_exp Vector of genetic effects on exposure
#' @param b_out Vector of genetic effects on outcome
#' @param se_exp Standard errors of genetic effects on exposure
#' @param se_out Standard errors of genetic effects on outcome
#' @param parameters List containing `phi` - Bandwidth parameter, and `nboot` - number of bootstraps to calculate SE. `default_parameters()` sets `list(phi=1, nboot=1000)`.
#'
#' @export
#' @return List with the following elements:
#' \describe{
#' \item{b}{MR estimate}
#' \item{se}{Standard error}
#' \item{pval}{p-value}
#' }
mr_weighted_mode <- function(b_exp, b_out, se_exp, se_out, parameters = default_parameters()) {
  index <- !is.na(b_exp) & !is.na(b_out) & !is.na(se_exp) & !is.na(se_out)
  if (sum(index) < 3) {
    return(list(b = NA, se = NA, pval = NA, nsnp = NA))
  }

  b_exp <- b_exp[index]
  b_out <- b_out[index]
  se_exp <- se_exp[index]
  se_out <- se_out[index]

  return(mr_mode(
    data.frame(
      beta.exposure = b_exp,
      beta.outcome = b_out,
      se.exposure = se_exp,
      se.outcome = se_out
    ),
    parameters = parameters,
    mode_method = "Weighted mode"
  ))
}


#' MR simple mode estimator
#'
#' @param b_exp Vector of genetic effects on exposure
#' @param b_out Vector of genetic effects on outcome
#' @param se_exp Standard errors of genetic effects on exposure
#' @param se_out Standard errors of genetic effects on outcome
#' @param parameters List containing `phi` - Bandwidth parameter, and `nboot` - number of bootstraps to calculate SE. `default_parameters()` sets `list(phi=1, nboot=1000)`.
#'
#' @export
#' @return List with the following elements:
#' \describe{
#' \item{b}{MR estimate}
#' \item{se}{Standard error}
#' \item{pval}{p-value}
#' }
mr_simple_mode <- function(b_exp, b_out, se_exp, se_out, parameters = default_parameters()) {
  index <- !is.na(b_exp) & !is.na(b_out) & !is.na(se_exp) & !is.na(se_out)
  if (sum(index) < 3) {
    return(list(b = NA, se = NA, pval = NA, nsnp = NA))
  }

  b_exp <- b_exp[index]
  b_out <- b_out[index]
  se_exp <- se_exp[index]
  se_out <- se_out[index]

  return(mr_mode(
    data.frame(
      beta.exposure = b_exp,
      beta.outcome = b_out,
      se.exposure = se_exp,
      se.outcome = se_out
    ),
    parameters = parameters,
    mode_method = "Simple mode"
  ))
}


#' MR weighted mode estimator (NOME)
#'
#' Weighted mode estimator
#'
#' @param b_exp Vector of genetic effects on exposure
#' @param b_out Vector of genetic effects on outcome
#' @param se_exp Standard errors of genetic effects on exposure
#' @param se_out Standard errors of genetic effects on outcome
#' @param parameters List containing `phi` - Bandwidth parameter, and `nboot` - number of bootstraps to calculate SE. `default_parameters()` sets `list(phi=1, nboot=1000)`.
#'
#' @export
#' @return List with the following elements:
#' \describe{
#' \item{b}{MR estimate}
#' \item{se}{Standard error}
#' \item{pval}{p-value}
#' }
mr_weighted_mode_nome <- function(b_exp, b_out, se_exp, se_out, parameters = default_parameters()) {
  index <- !is.na(b_exp) & !is.na(b_out) & !is.na(se_exp) & !is.na(se_out)
  if (sum(index) < 3) {
    return(list(b = NA, se = NA, pval = NA, nsnp = NA))
  }

  b_exp <- b_exp[index]
  b_out <- b_out[index]
  se_exp <- se_exp[index]
  se_out <- se_out[index]

  return(mr_mode(
    data.frame(
      beta.exposure = b_exp,
      beta.outcome = b_out,
      se.exposure = se_exp,
      se.outcome = se_out
    ),
    parameters = parameters,
    mode_method = "Weighted mode (NOME)"
  ))
}


#' MR simple mode estimator (NOME)
#'
#' MR simple mode estimator (NOME).
#'
#' @param b_exp Vector of genetic effects on exposure
#' @param b_out Vector of genetic effects on outcome
#' @param se_exp Standard errors of genetic effects on exposure
#' @param se_out Standard errors of genetic effects on outcome
#' @param parameters List containing `phi` - Bandwidth parameter, and `nboot` - number of bootstraps to calculate SE. `default_parameters()` sets `list(phi=1, nboot=1000)`.
#'
#' @export
#' @return List with the following elements:
#' \describe{
#' \item{b}{MR estimate}
#' \item{se}{Standard error}
#' \item{pval}{p-value}
#' }
mr_simple_mode_nome <- function(b_exp, b_out, se_exp, se_out, parameters = default_parameters()) {
  index <- !is.na(b_exp) & !is.na(b_out) & !is.na(se_exp) & !is.na(se_out)
  if (sum(index) < 3) {
    return(list(b = NA, se = NA, pval = NA, nsnp = NA))
  }

  b_exp <- b_exp[index]
  b_out <- b_out[index]
  se_exp <- se_exp[index]
  se_out <- se_out[index]

  return(mr_mode(
    data.frame(
      beta.exposure = b_exp,
      beta.outcome = b_out,
      se.exposure = se_exp,
      se.outcome = se_out
    ),
    parameters = parameters,
    mode_method = "Simple mode (NOME)"
  ))
}
