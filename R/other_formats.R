#' Convert TwoSampleMR format to MendelianRandomization format
#'
#' The MendelianRandomization package offers MR methods that can
#' be used with the same data used in the TwoSampleMR package. This
#' function converts from the TwoSampleMR format to the MRInput class.
#'
#' @param dat Output from the [harmonise_data()] function.
#' @param get_correlations Default `FALSE`. If `TRUE` then extract the LD matrix for the SNPs from an OpenGWAS LD Store with [ld_matrix()]. From an LD Store, pairs it does not hold (other chromosomes, beyond its far window) are set to 0, treated as independent, with a message giving how many.
#' @param pop If `get_correlations` is `TRUE` then the ancestry (or LD Store id) of the LD Store on the OpenGWAS API to use. On an API Source this is `opengwasr::og_api(inherit = src, ld = pop)`, keeping your Source's URL and key; on a Local Source it is refused (`twosamplemr_pop_local`), so use `src = opengwasr::og_api()` or a Local Source with a PLINK Reference. The default, `NULL`, is the Source's own LD resource if it carries one, else the European LD Store on the API Source (see [ld_matrix()]).
#' @param bfile If `get_correlations` is `TRUE`, the prefix of a PLINK fileset to use as the LD reference instead of an LD Store. Default = `NULL`
#' @param plink_bin Path to the plink binary for `bfile`. Default = `NULL`
#' @param src A Source from opengwasr, used with `get_correlations`: [opengwasr::og_api()], or a Local Source, [opengwasr::og_local()], whose own LD resource is then used. The default, [opengwasr::og_api()] (named as TwoSampleMR's), is made only when it is needed.
#'
#' @export
#' @return List of MRInput objects for each exposure/outcome combination
dat_to_MRInput <- function(
  dat,
  get_correlations = FALSE,
  pop = NULL,
  bfile = NULL,
  plink_bin = NULL,
  src = twosamplemr_source()
) {
  if (!requireNamespace("MendelianRandomization", quietly = TRUE)) {
    stop(
      "Package \"MendelianRandomization\" must be installed to use this function.",
      call. = FALSE
    )
  }
  combos <- unique(dat[, c("exposure", "outcome")])
  out <- lapply(seq_len(nrow(combos)), function(i) {
    x <- dat[dat$exposure == combos$exposure[i] & dat$outcome == combos$outcome[i], ]
    message("Converting:")
    message(" - exposure: ", x$exposure[1])
    message(" - outcome: ", x$outcome[1])
    if (get_correlations) {
      out <- ld_for_mr_input(x, pop, bfile, plink_bin, src)
      if (is.null(out)) {
        return(NULL)
      }
      x <- out$x
      ld <- out$ld

      MendelianRandomization::mr_input(
        bx = x$beta.exposure,
        bxse = x$se.exposure,
        by = x$beta.outcome,
        byse = x$se.outcome,
        exposure = x$exposure[1],
        outcome = x$outcome[1],
        snps = x$SNP,
        effect_allele = x$effect_allele.exposure,
        other_allele = x$other_allele.exposure,
        eaf = x$eaf.exposure,
        correlation = ld
      )
    } else {
      MendelianRandomization::mr_input(
        bx = x$beta.exposure,
        bxse = x$se.exposure,
        by = x$beta.outcome,
        byse = x$se.outcome,
        exposure = x$exposure[1],
        outcome = x$outcome[1],
        snps = x$SNP,
        effect_allele = x$effect_allele.exposure,
        other_allele = x$other_allele.exposure,
        eaf = x$eaf.exposure
      )
    }
  })
  names(out) <- paste(combos$exposure, combos$outcome, sep = ".")
  return(out)
}


#' Harmonise LD matrix against summary data
#'
#' LD matrix returns with rsid_ea_oa identifiers. Make sure that they are oriented to the same effect allele as the summary dataset. Summary dataset can be exposure dataset or harmonised dataset.
#'
#' @param x Exposure dataset or harmonised dataset
#' @param ld Output from [ld_matrix()]. A matrix named by CPRA is renamed `<SNP>_<allele1>_<allele2>`, with `SNP` as in `x`.
#' @param src A Source from opengwasr, used only to find the CPRAs of rsIDs and positions in `x` that are not CPRAs.
#'
#' @export
#' @return List of exposure dataset and harmonised LD matrix
harmonise_ld_dat <- function(x, ld, src = twosamplemr_source()) {
  ld <- name_ld_by_snp(x, ld, src)
  if (nrow(ld) == 0) {
    message(" - none of the SNPs could be aligned to the LD reference panel")
    return(NULL)
  }
  snpnames <- do.call(rbind, strsplit(rownames(ld), split = "_"))
  i1 <- snpnames[, 1] %in% x$SNP
  ld <- ld[i1, i1, drop = FALSE]
  snpnames <- snpnames[i1, , drop = FALSE]
  i2 <- x$SNP %in% snpnames[, 1]
  x <- x[i2, ]
  # Put the LD matrix in the same SNP order as x
  i3 <- match(x$SNP, snpnames[, 1])
  ld <- ld[i3, i3, drop = FALSE]
  snpnames <- snpnames[i3, , drop = FALSE]
  stopifnot(all(snpnames[, 1] == x$SNP))
  x$effect_allele.exposure <- as.character(x$effect_allele.exposure)
  x$other_allele.exposure <- as.character(x$other_allele.exposure)
  # Set1 x and ld alleles match
  snpnames <- data.frame(snpnames, stringsAsFactors = FALSE)
  snpnames <- merge(
    subset(x, select = c(SNP, effect_allele.exposure, other_allele.exposure)),
    snpnames,
    by.x = "SNP",
    by.y = "X1"
  )
  snpnames <- snpnames[match(x$SNP, snpnames$SNP), ]
  snpnames$keep <- (snpnames$X2 == snpnames$effect_allele.exposure &
    snpnames$X3 == snpnames$other_allele.exposure) |
    (snpnames$X3 == snpnames$effect_allele.exposure & snpnames$X2 == snpnames$other_allele.exposure)

  # What happens if everything is gone?
  if (nrow(x) == 0) {
    message(" - none of the SNPs could be aligned to the LD reference panel")
    return(NULL)
  }

  if (!all(snpnames$keep)) {
    message(
      " - the following SNPs could not be aligned to the LD reference panel: \n- ",
      paste(subset(snpnames, !keep)$SNP, collapse = "\n - ")
    )
  }

  snpnames$flip1 <- snpnames$X2 != snpnames$effect_allele.exposure
  x <- subset(x, SNP %in% snpnames$SNP)
  temp1 <- x$effect_allele.exposure[snpnames$flip1]
  temp2 <- x$other_allele.exposure[snpnames$flip1]
  x$beta.exposure[snpnames$flip1] <- x$beta.exposure[snpnames$flip1] * -1
  x$beta.outcome[snpnames$flip1] <- x$beta.outcome[snpnames$flip1] * -1
  x$effect_allele.exposure[snpnames$flip1] <- temp2
  x$other_allele.exposure[snpnames$flip1] <- temp1

  rownames(ld) <- snpnames$SNP
  colnames(ld) <- snpnames$SNP

  if (!all(snpnames$keep)) {
    message("Removing ", sum(!snpnames$keep), " variants due to harmonisation issues")
    ld <- ld[snpnames$keep, snpnames$keep, drop = FALSE]
    x <- x[snpnames$keep, ]
  }
  return(list(x = x, ld = ld))
}


#' Wrapper for MR-PRESSO
#'
#' See <https://github.com/rondolab/MR-PRESSO> for more details.
#'
#' @param dat Output from [harmonise_data()].
#' @param NbDistribution Number of bootstrap replications. The default is `1000`.
#' @param SignifThreshold Outlier significance threshold. The default is `0.05`.
#'
#' @export
#' @return List of results for every exposure/outcome combination
run_mr_presso <- function(dat, NbDistribution = 1000, SignifThreshold = 0.05) {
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
    res[[j]] <- MRPRESSO::mr_presso(
      BetaOutcome = "beta.outcome",
      BetaExposure = "beta.exposure",
      SdOutcome = "se.outcome",
      SdExposure = "se.exposure",
      OUTLIERtest = TRUE,
      DISTORTIONtest = TRUE,
      data = x,
      NbDistribution = NbDistribution,
      SignifThreshold = SignifThreshold
    )
  }
  return(res)
}

#' Convert dat to RadialMR format
#'
#' Creates a list of RadialMR format datasets for each exposure-outcome pair.
#'
#' @param dat Output from [harmonise_data()].
#'
#' @export
#' @return List of RadialMR format datasets
dat_to_RadialMR <- function(dat) {
  combos <- unique(dat[, c("exposure", "outcome")])
  out <- lapply(seq_len(nrow(combos)), function(i) {
    x <- dat[dat$exposure == combos$exposure[i] & dat$outcome == combos$outcome[i], ]
    message("Converting:")
    message(" - exposure: ", x$exposure[1])
    message(" - outcome: ", x$outcome[1])
    d <- subset(x, mr_keep)
    d <- RadialMR::format_radial(
      d$beta.exposure,
      d$beta.outcome,
      d$se.exposure,
      d$se.outcome,
      RSID = d$SNP
    )
    return(d)
  })
  names(out) <- paste(combos$exposure, combos$outcome, sep = ".")
  return(out)
}

#' Radial IVW analysis
#'
#' @param b_exp Vector of genetic effects on exposure.
#' @param b_out Vector of genetic effects on outcome.
#' @param se_exp Standard errors of genetic effects on exposure.
#' @param se_out Standard errors of genetic effects on outcome.
#' @param parameters List of parameters.
#'
#' @export
#' @return List with the following elements:
#' \describe{
#' \item{b}{causal effect estimate}
#' \item{se}{standard error}
#' \item{pval}{p-value}
#' }
mr_ivw_radial <- function(b_exp, b_out, se_exp, se_out, parameters = default_parameters()) {
  if (sum(!is.na(b_exp) & !is.na(b_out) & !is.na(se_exp) & !is.na(se_out)) < 2) {
    return(list(b = NA, se = NA, pval = NA, nsnp = NA))
  }
  d <- RadialMR::format_radial(
    BXG = b_exp,
    BYG = b_out,
    seBXG = se_exp,
    seBYG = se_out,
    RSID = seq_along(b_exp)
  )
  # RadialMR >= 1.2.5 warns when the exact fixed effect confidence interval is
  # empty. Only the estimate, SE and Q-statistic are used here, so muffle it.
  out <- withCallingHandlers(
    RadialMR::ivw_radial(d, alpha = 0.05, weights = 3),
    warning = function(w) {
      if (grepl("fixed effect exact confidence interval is empty", conditionMessage(w), fixed = TRUE)) {
        invokeRestart("muffleWarning")
      }
    }
  )
  b <- out$coef[1, 1]
  se <- out$coef[1, 2]
  pval <- 2 * stats::pnorm(abs(b / se), lower.tail = FALSE)
  Q_df <- out$df
  Q <- out$qstatistic
  Q_pval <- stats::pchisq(Q, Q_df, lower.tail = FALSE)
  return(list(
    b = b,
    se = se,
    pval = pval,
    nsnp = length(b_exp),
    Q = Q,
    Q_df = Q_df,
    Q_pval = Q_pval
  ))
}


#' Perform MRMix analysis on harmonised dat object
#'
#' See <https://github.com/gqi/MRMix> for more details.
#'
#' @param dat Output from [harmonise_data()]. Ensures that no eaf.exposure values are missing.
#' Missing eaf.exposure values are replaced by eaf.outcome values, and SNPs with an eaf.exposure that is still missing or is not strictly between 0 and 1 are removed with a warning.
#'
#' @export
#' @return List of results, with one list item for every exposure/outcome pair in dat object
run_mrmix <- function(dat) {
  combos <- unique(dat[, c("id.exposure", "id.outcome")])
  out <- lapply(seq_len(nrow(combos)), function(i) {
    x <- dat[dat$id.exposure == combos$id.exposure[i] & dat$id.outcome == combos$id.outcome[i], ]
    message("Analysing ", x$id.exposure[1], " against ", x$id.outcome[1])
    if (grepl("log odds", x$units.exposure[1])) {
      xunit <- "binary"
    } else if (grepl("^SD", x$units.exposure[1])) {
      xunit <- "n"
    } else {
      xunit <- "continuous"
    }
    if (grepl("log odds", x$units.outcome[1])) {
      yunit <- "binary"
    } else if (grepl("^SD", x$units.outcome[1])) {
      yunit <- "n"
    } else {
      yunit <- "continuous"
    }
    index <- is.na(x$eaf.exposure)
    if (any(index)) {
      warning(paste0(
        x$id.exposure[1],
        ".",
        x$id.outcome[1],
        " - Some eaf.exposure values are missing, using eaf.outcome in their place"
      ))
      x$eaf.exposure[index] <- x$eaf.outcome[index]
    }
    # standardize() scales by sqrt(2 * eaf * (1 - eaf)), so SNPs with an eaf of
    # 0 or 1 would give standard errors of 0
    index <- is.na(x$eaf.exposure) | x$eaf.exposure <= 0 | x$eaf.exposure >= 1
    if (any(index)) {
      warning(paste0(
        x$id.exposure[1],
        ".",
        x$id.outcome[1],
        " - Removing ",
        sum(index),
        " SNP(s) with eaf.exposure missing or not strictly between 0 and 1"
      ))
      x <- x[!index, ]
    }
    if (nrow(x) == 0) {
      warning(paste0(combos$id.exposure[i], ".", combos$id.outcome[i], " - No SNPs remaining"))
      return(NULL)
    }
    l <- MRMix::standardize(
      x$beta.exposure,
      x$beta.outcome,
      x$se.exposure,
      x$se.outcome,
      xunit,
      yunit,
      x$samplesize.exposure,
      x$samplesize.outcome,
      x$eaf.exposure
    )
    x$beta.exposure <- l$betahat_x_std
    x$beta.outcome <- l$betahat_y_std
    x$se.exposure <- l$sx_std
    x$se.outcome <- l$sy_std
    MRMix::MRMix(x$beta.exposure, x$beta.outcome, x$se.exposure, x$se.outcome)
  })
  names(out) <- paste(combos$id.exposure, combos$id.outcome, sep = ".")
  out
}


# An LD Store names its matrix by CPRA, `chromosome:position:REF:ALT`, with r for ALT. This renames it
# `<SNP>_<allele1>_<allele2>`, with `SNP` as `x` names it and the alleles ALT then REF, which is how a
# matrix made from a PLINK reference is named (with its first allele first); variants of `x` that are
# not in the matrix are not renamed, and those of the matrix that are not in `x` are dropped.
name_ld_by_snp <- function(x, ld, src) {
  cpra <- grepl(cpra_pattern, rownames(ld))
  if (!all(cpra)) {
    return(name_plink_ld_by_snp(x, ld))
  }
  at <- match(rownames(ld), dat_cpras(x, src))
  parts <- do.call(rbind, strsplit(rownames(ld), ":", fixed = TRUE))
  name <- paste(x$SNP[at], parts[, 4], parts[, 3], sep = "_")
  ld <- ld[!is.na(at), !is.na(at), drop = FALSE]
  rownames(ld) <- colnames(ld) <- name[!is.na(at)]
  ld
}


# A PLINK Reference's matrix is named `<rsid>_<allele1>_<allele2>` by opengwasr, which matched each
# variant to the reference by its rsID. This joins on that label (the rsID of `x`, `rsid.exposure` or
# `rsid.outcome`, else `SNP` itself where that is an rsID) and names the matrix `<SNP>_<allele1>_<allele2>`,
# keeping opengwasr's alleles; harmonise_ld_dat() aligns them to `x`.
name_plink_ld_by_snp <- function(x, ld) {
  parts <- do.call(rbind, strsplit(rownames(ld), "_", fixed = TRUE))
  rsid <- as.character(x$SNP)
  for (column in c("rsid.outcome", "rsid.exposure")) {
    if (column %in% names(x)) rsid <- ifelse(is.na(x[[column]]), rsid, as.character(x[[column]]))
  }
  at <- match(parts[, 1], rsid)
  ld <- ld[!is.na(at), !is.na(at), drop = FALSE]
  rownames(ld) <- colnames(ld) <- paste(x$SNP[at[!is.na(at)]], parts[!is.na(at), 2], parts[!is.na(at), 3], sep = "_")
  ld
}

# What a PLINK Reference is asked for: a data frame of the CPRA and `rsid` of each variant of `x`, which
# opengwasr matches to the reference by rsID without looking anything up (an LD-only Source has nothing to
# look up in). Data whose `SNP` are not CPRAs (own rsID data) are asked for by rsID, as they always were.
plink_variants <- function(x) {
  snp <- unique(as.character(x$SNP))
  rsid <- rep(NA_character_, length(snp))
  for (column in c("rsid.outcome", "rsid.exposure")) {
    if (column %in% names(x)) {
      have <- as.character(x[[column]])[match(snp, x$SNP)]
      rsid <- ifelse(is.na(have), rsid, have)
    }
  }
  if (all(grepl(cpra_pattern, toupper(snp))) && any(!is.na(rsid))) {
    # opengwasr labels a PLINK matrix by rsID alone, so two CPRAs of one rsID can't be told apart in it
    # (opengwas/opengwasr#87): until it returns allele-matched labels, those rows are left out.
    shared <- !is.na(rsid) & (duplicated(rsid) | duplicated(rsid, fromLast = TRUE))
    if (any(shared)) {
      warning(
        "Left out of the PLINK LD request because their rsID is shared by more than one CPRA ",
        "(opengwasr labels the matrix by rsID alone, opengwas/opengwasr#87): ",
        paste(snp[shared], collapse = ", "),
        call. = FALSE
      )
      snp <- snp[!shared]
      rsid <- rsid[!shared]
    }
    return(data.frame(cpra = toupper(snp), rsid = rsid, stringsAsFactors = FALSE))
  }
  snp
}

# The LD matrix of the variants of `x` for MendelianRandomization, harmonised to `x`, or NULL if none
# can be. From an LD Store the pairs it does not hold are set to 0 (by complete_ld(), with a message
# saying how many); a PLINK Reference's matrix (`bfile`, or the Source's
# own) is complete already, and is left as it is.
ld_for_mr_input <- function(x, pop, bfile, plink_bin, src) {
  message(" - obtaining LD matrix")
  ld_src <- ld_source(src, pop, bfile, plink_bin, ids = NULL)
  plink <- is_plink_source(ld_src)
  ld <- opengwasr_ld_matrix(ld_src, if (plink) plink_variants(x) else unique(x$SNP))
  out <- harmonise_ld_dat(x, ld, src)
  if (is.null(out)) {
    return(NULL)
  }
  out$ld <- complete_ld(out$ld, plink = plink)
  out
}

# Pairs of variants that an LD Store does not hold (other chromosomes, or beyond its far window) are
# unmeasured: they are treated as independent, so they are set to 0, and the user is told how many.
complete_ld <- function(ld, plink = FALSE) {
  missing <- is.na(ld)
  if (plink || !any(missing)) {
    return(ld)
  }
  pairs <- sum(missing[upper.tri(missing)])
  message(
    " - ",
    pairs,
    " pair(s) of variants were set to 0 in the LD matrix: the LD Store does not hold them ",
    "because the variants are on different chromosomes or further apart than its far window, so ",
    "they are treated as independent."
  )
  ld[missing] <- 0
  ld
}
