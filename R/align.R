#' Put your own data on GRCh38 CPRAs, ready to harmonise with opengwasr's
#'
#' Data from opengwasr name each variant by its CPRA (`chromosome:position:REF:ALT`, GRCh38), with
#' effects for ALT. `align_data()` does the same for data of your own, so `harmonise_data()` can join
#' them to opengwasr's: it finds each row's CPRA from its `chr` and `pos` and its alleles
#' ([opengwasr::og_cpra()]), re-signs the effects of the rows whose effect allele is REF
#' ([opengwasr::og_flip()]), and sets `SNP` to the CPRA. Nothing is flipped or normalised by
#' TwoSampleMR itself.
#'
#' @details
#' `dat` is exposure data (columns with the suffix `.exposure`) or outcome data (`.outcome`), as
#' from [read_exposure_data()], [read_outcome_data()] or [format_data()]. It needs the columns
#' `chr` and `pos` (GRCh38 positions: pass `chr_col` and `pos_col` to [format_data()] or
#' [read_exposure_data()] to keep them), and the effect and other alleles. `beta` and `eaf` are
#' re-signed where present.
#'
#' The result's `SNP` is the canonical CPRA, whatever case [format_data()] (which lower-cases `SNP`)
#' left. An rsID that was in `SNP` moves to `rsid.exposure` or `rsid.outcome` (`NA` for rows with
#' none), the columns opengwasr's own data carry. Aligned on both sides, rows are treated by
#' [harmonise_data()]'s default (`action = NULL`) as action 1, with no strand inference.
#'
#' Rows that can't be aligned (for instance an allele that isn't the reference's or an off-sequence
#' position) are dropped, with a message counting them by reason.
#'
#' @param dat Exposure or outcome data with `chr` and `pos` columns.
#' @param genome `NULL` (the default) aligns through the OpenGWAS API, with the credentials of
#'   [opengwasr::og_api()]. The path of a Byte Genome file aligns offline (see [opengwasr::og_cpra()]).
#'
#' @return `dat`, with the rows it could align, `SNP` the CPRA, effects for ALT, and the `rsid`
#'   column.
#' @seealso [harmonise_data()], [opengwasr::og_cpra()], [opengwasr::og_flip()]
#' @examples
#' \dontrun{
#' exposure_dat <- read_exposure_data("my_gwas.txt", chr_col = "chr", pos_col = "pos") |>
#'   align_data()
#' outcome_dat <- extract_outcome_data(exposure_dat$SNP, "ebi-a-GCST003116")
#' dat <- harmonise_data(exposure_dat, outcome_dat)
#' }
#' @export
align_data <- function(dat, genome = NULL) {
  if (!is.data.frame(dat)) {
    stop("`dat` must be a data frame of exposure or outcome data.")
  }
  type <- align_data_type(dat)
  col <- function(x) paste0(x, ".", type)
  needed <- c("chr", "pos")
  missing <- needed[!col(needed) %in% names(dat)]
  if (length(missing)) {
    stop(
      "align_data() needs the columns ", paste0("`", col(missing), "`", collapse = " and "),
      " (GRCh38 chromosome and position), and `dat` has no ", paste0("`", missing, "`", collapse = " or "),
      ". Pass `chr_col` and `pos_col` to format_data() or read_exposure_data() to keep them."
    )
  }
  alleles <- c(col("effect_allele"), col("other_allele"))
  if (!all(alleles %in% names(dat))) {
    stop(
      "align_data() needs the columns ", paste0("`", alleles, "`", collapse = " and "),
      ", and `dat` lacks ", paste0("`", setdiff(alleles, names(dat)), "`", collapse = " and "), "."
    )
  }
  if (!"SNP" %in% names(dat)) stop("`dat` has no `SNP` column.")

  pos <- dat[[col("pos")]]
  if (is.character(pos) || is.factor(pos)) pos <- suppressWarnings(as.numeric(as.character(pos)))
  # opengwasr's table: only what it aligns on, so nothing of `dat` can clash with its columns.
  table <- data.frame(
    chr = as.character(dat[[col("chr")]]),
    pos = pos,
    a1 = as.character(dat[[alleles[1]]]),
    a2 = as.character(dat[[alleles[2]]]),
    stringsAsFactors = FALSE
  )
  # opengwasr warns once about unaligned rows, by status; the message below is that count.
  counts <- NULL
  found <- withCallingHandlers(
    opengwasr::og_cpra(table, genome = genome),
    opengwasr_cpra_unaligned = function(w) {
      counts <<- w$counts
      invokeRestart("muffleWarning")
    }
  )

  beta <- col("beta")
  eaf <- col("eaf")
  flipped <- opengwasr::og_flip(
    dat,
    flip = !is.na(found$effect_is_alt) & !found$effect_is_alt,
    beta = if (beta %in% names(dat)) beta,
    eaf = if (eaf %in% names(dat)) eaf,
    a1 = alleles[1],
    a2 = alleles[2]
  )

  snp <- as.character(dat$SNP)
  has_cpra <- grepl(cpra_pattern, toupper(snp))
  rsid <- col("rsid")
  old_rsid <- if (rsid %in% names(dat)) as.character(dat[[rsid]]) else rep(NA_character_, nrow(dat))
  # an rsID that was in `SNP` moves to the rsid column; a CPRA there is replaced by the canonical one
  moved <- !is.na(snp) & !has_cpra
  flipped[[rsid]] <- ifelse(is.na(old_rsid) & moved, snp, old_rsid)
  flipped$SNP <- found$cpra

  aligned <- !is.na(found$cpra)
  if (!all(aligned)) {
    message(
      sum(!aligned), " of ", nrow(dat), " rows could not be aligned to GRCh38 CPRAs and were dropped: ",
      paste0(counts[names(counts)], " ", names(counts), collapse = ", "), "."
    )
  }
  out <- flipped[aligned, , drop = FALSE]
  rownames(out) <- NULL
  out
}

align_data_type <- function(dat) {
  is_exposure <- any(grepl("\\.exposure$", names(dat)))
  is_outcome <- any(grepl("\\.outcome$", names(dat)))
  if (is_exposure == is_outcome) {
    stop(
      "align_data() needs exposure data (columns ending `.exposure`) or outcome data (columns ending ",
      "`.outcome`), not ", if (is_exposure) "both" else "neither", "."
    )
  }
  if (is_exposure) "exposure" else "outcome"
}
