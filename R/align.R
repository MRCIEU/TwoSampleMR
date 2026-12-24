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
#' position) are dropped, with a message counting them by reason. Through the API (`genome = NULL`) rows
#' missing `chr`, `pos` or an allele are set aside first and counted with them, because the Data API
#' refuses a whole request that holds one (ogdb-api#312); a Byte Genome gives them a status instead.
#' If the same CPRA arrives under more than one `SNP` (an rsID and a CPRA, say) within an exposure
#' (`id.exposure`) or outcome, the first row is kept and the message says how many were dropped. A
#' `SNP` that is already a CPRA declares its REF to opengwasr, which indels need, and `z`, where
#' present, is re-signed with `beta`.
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
  snp <- as.character(dat$SNP)
  has_cpra <- grepl(cpra_pattern, toupper(snp))
  # opengwasr's table: only what it aligns on, so nothing of `dat` can clash with its columns. A SNP
  # that is already a CPRA declares its REF, which an indel's alleles alone don't say.
  table <- data.frame(
    chr = as.character(dat[[col("chr")]]),
    pos = pos,
    a1 = as.character(dat[[alleles[1]]]),
    a2 = as.character(dat[[alleles[2]]]),
    declared_ref = ifelse(has_cpra, vapply(strsplit(toupper(snp), ":", fixed = TRUE), `[`, "", 3), NA_character_),
    stringsAsFactors = FALSE
  )
  # Through the API a request holding a null field is refused whole (ogdb-api#312, and a missing
  # position is refused by opengwasr before the request, #316): set those rows aside. A Byte Genome
  # answers each such row with a status.
  usable <- rep(TRUE, nrow(table))
  n_missing <- 0L
  if (is.null(genome)) {
    usable <- stats::complete.cases(table[c("chr", "pos", "a1", "a2")])
    n_missing <- sum(!usable)
  }
  # opengwasr warns once about unaligned rows, by status; the message below is that count.
  counts <- NULL
  found <- NULL
  if (any(usable)) {
    found <- withCallingHandlers(
      opengwasr::og_cpra(table[usable, , drop = FALSE], ref = "declared_ref", genome = genome),
      opengwasr_cpra_unaligned = function(w) {
        counts <<- w$counts
        invokeRestart("muffleWarning")
      }
    )
  }
  cpra <- rep(NA_character_, nrow(dat))
  effect_is_alt <- rep(NA, nrow(dat))
  if (!is.null(found)) {
    cpra[usable] <- found$cpra
    effect_is_alt[usable] <- found$effect_is_alt
  }

  beta <- col("beta")
  eaf <- col("eaf")
  z <- col("z")
  if (z %in% names(dat)) {
    # format_data() leaves a `z` read from a file as text if it holds a sentinel such as "."
    raw <- dat[[z]]
    if (!is.numeric(raw)) {
      parsed <- suppressWarnings(as.numeric(as.character(raw)))
      bad <- !is.na(raw) & !trimws(as.character(raw)) %in% c("", ".", "NA", "NaN", "na", "N/A") & is.na(parsed)
      if (any(bad)) {
        warning(
          sum(bad), " value", if (sum(bad) > 1) "s" else "", " of `", z, "` could not be read as a number and ",
          if (sum(bad) > 1) "are" else "is", " now NA: ",
          paste(utils::head(unique(as.character(raw[bad])), 3), collapse = ", "), call. = FALSE
        )
      }
      dat[[z]] <- parsed
    }
  }
  flipped <- opengwasr::og_flip(
    dat,
    flip = !is.na(effect_is_alt) & !effect_is_alt,
    beta = if (beta %in% names(dat)) beta,
    z = if (z %in% names(dat)) z,
    eaf = if (eaf %in% names(dat)) eaf,
    a1 = alleles[1],
    a2 = alleles[2]
  )
  # The effects are for ALT now: the alleles are opengwasr's own (an indel's padding is trimmed).
  if (!is.null(found)) {
    flipped[[alleles[1]]][usable] <- found$alt
    flipped[[alleles[2]]][usable] <- found$ref
  }

  rsid <- col("rsid")
  old_rsid <- if (rsid %in% names(dat)) as.character(dat[[rsid]]) else rep(NA_character_, nrow(dat))
  # an rsID that was in `SNP` moves to the rsid column (nothing else does: coordinates and labels
  # are not rsIDs); a CPRA there is replaced by the canonical one
  moved <- !is.na(snp) & grepl(rsid_pattern, snp, ignore.case = TRUE)
  flipped[[rsid]] <- ifelse(is.na(old_rsid) & moved, snp, old_rsid)
  flipped$SNP <- cpra

  aligned <- !is.na(cpra)
  if (!all(aligned)) {
    reasons <- paste0(counts, " ", names(counts))
    if (n_missing > 0) {
      reasons <- c(
        paste0(n_missing, " missing a required field; the Data API refuses them (ogdb-api#312)"),
        reasons
      )
    }
    message(
      sum(!aligned), " of ", nrow(dat), " rows could not be aligned to GRCh38 CPRAs and were dropped: ",
      paste(reasons, collapse = ", "), "."
    )
  }
  out <- flipped[aligned, , drop = FALSE]
  # The same variant under an rsID and under a CPRA is one CPRA now: keep the first, within each
  # exposure or outcome.
  id <- col("id")
  key <- paste(if (id %in% names(out)) out[[id]] else "", out$SNP, sep = "\r")
  duplicated_cpra <- duplicated(key)
  if (any(duplicated_cpra)) {
    message(
      "Dropped ", sum(duplicated_cpra), " duplicate row", if (sum(duplicated_cpra) > 1) "s" else "",
      ": the same CPRA arrived under another SNP within the same `", id, "`. The first was kept."
    )
    out <- out[!duplicated_cpra, , drop = FALSE]
  }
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
