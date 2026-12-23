#' Perform LD clumping on SNP data
#'
#' Clumps `dat` so that one variant is kept for each independent signal: the strongest variant, and
#' every weaker variant within a window whose LD with it is above a threshold is dropped. The work
#' is done by [opengwasr::og_clump()].
#'
#' @details
#' By default the LD Store that matches the Assigned Ancestry of the Analyses in `dat` (its
#' `id.exposure`) is used, and `clump_r2` and `clump_kb` are the LD Store's own thresholds (each
#' chromosome's Far Threshold, within 8,000 kb or the LD resource's far reach). They are sent only when you set them: an LD resource
#' refuses what it cannot answer exactly, such as r2 = 0.001 within 10,000 kb, so scripts that pass those old defaults now get
#' opengwasr's refusal, which is passed on as it is (TwoSampleMR checks no limits). If the Analyses
#' differ in ancestry, or one is Unassigned, opengwasr refuses unless you choose the LD with `pop`.
#' Data that do not come from OpenGWAS (whose `id.exposure` names no Analysis) have no Assigned Ancestry, so they are refused (error class `twosamplemr_ld_needs_pop`) unless you give `pop` or `bfile`, or the Source carries an LD resource of its own: add `pop = "EUR"` to an old script.
#'
#' Variants are ranked by their p-value (as a |z| score). Each variant is given a CPRA
#' (`chromosome:position:REF:ALT`, GRCh38): its `SNP`, if that is
#' one; else looked up in the Source's variant tables from its rsID (see [opengwasr::og_variants_rsid()]) or
#' from its `chr.exposure` and `pos.exposure` columns (GRCh38 positions; see [opengwasr::og_variants_chrpos()]),
#' keeping the variant whose alleles are the row's. A CPRA is never made from alleles alone: it needs REF. Variants with no CPRA,
#' or that the LD Store does not hold, cannot be clumped and are left out of the result
#' (opengwasr warns about the latter).
#'
#' With `bfile`, PLINK clumps on your machine using your own reference, as the Source
#' `opengwasr::og_local(bfile = bfile, plink = plink_bin)` ([opengwasr::og_local()]), matching variants
#' by rsID; it needs no API and no credentials. There the thresholds have no defaults to take, so `clump_r2 = 0.001` and
#' `clump_kb = 10000` (TwoSampleMR's old defaults) are used unless you set them.
#'
#' On a Local Source ([opengwasr::og_local()]) the default is the Source's own LD resource: PLINK
#' clumps with the PLINK Reference it was given as `bfile`, matching variants by rsID. It has no
#' thresholds of its own, so `clump_r2` and `clump_kb` must be set (opengwasr refuses otherwise, with
#' error class `opengwasr_plink_settings_required`). A Local Source with no LD resource is refused
#' (`opengwasr_ld_resource_required`). A `pop` is refused by TwoSampleMR (`twosamplemr_pop_local`),
#' as it names an LD Store on the API; `bfile` here works as on the API Source.
#'
#' Each `id.exposure` is clumped on its own, in the LD Store of its own ancestry, as the old OpenGWAS client did.
#' To check which of your variants an LD Store holds first, use [opengwasr::og_ld_reflookup()].
#'
#' The result has `clump_ld.exposure`, `clump_ld_choice.exposure`, `clump_r2.exposure` and
#' `clump_kb.exposure` columns recording the LD used (the path of the reference with `bfile`).
#'
#' @param dat Output from [format_data()]. Must have a SNP name column (`SNP`), which is a CPRA or an rsID. A column `rsid.exposure`, if there is one, is the rsID that a PLINK reference (`bfile`) matches on. If `id.exposure` or `pval.exposure` not present they will be generated.
#' @param clump_kb Clumping window in kb. The default, `NULL`, is the LD resource's own: 8,000 kb or its far reach, whichever is less.
#' @param clump_r2 Clumping r2 cutoff. The default, `NULL`, is the LD resource's own: each chromosome's Far Threshold.
#' @param clump_p1 Clumping sig level for index SNPs, default is `1`: variants with a larger p-value are left out.
#' @param pop Ancestry (`"EUR"`, `"SAS"`, `"EAS"`, `"AFR"` or `"AMR"`) or an LD resource of opengwasr's LD Resource Registry (an `OGL-` id or a label, see `opengwasr::og_ld_stores()`) on the OpenGWAS API to use. On an API Source this is `opengwasr::og_api(inherit = src, ld = pop)`, which keeps your Source's URL and key. On a Local Source it is refused (error class `twosamplemr_pop_local`): use `src = opengwasr::og_api()` for the API's LD Store, or a Local Source with a PLINK Reference, `opengwasr::og_local(gwas = , bfile = )`. The default, `NULL`, is the Source's own LD resource if it carries one (`opengwasr::og_api(ld = )`, `opengwasr::og_local(bfile = )`), else matches the Assigned Ancestry of the Analyses in `dat`. `"legacy"` is deprecated and means `"EUR"`.
#' @param bfile Prefix of a PLINK fileset (`.bed`, `.bim`, `.fam`) to clump with locally instead of an LD Store. Default = `NULL`
#' @param plink_bin If `NULL` and `bfile` is not `NULL` then will detect packaged plink binary for specific OS. Otherwise specify path to plink binary. Default = `NULL`
#' @param src A Source from opengwasr: [opengwasr::og_api()], or a Local Source, [opengwasr::og_local()], which reads Store Releases you have downloaded. The default, [opengwasr::og_api()] (named as TwoSampleMR's), is made only when it is needed.
#'
#' @export
#' @return Data frame
clump_data <- function(
  dat,
  clump_kb = NULL,
  clump_r2 = NULL,
  clump_p1 = 1,
  pop = NULL,
  bfile = NULL,
  plink_bin = NULL,
  src = twosamplemr_source()
) {
  clump_data_impl(dat, clump_kb, clump_r2, clump_p1, pop, bfile, plink_bin, src, joint = FALSE)
}

# `clump_data()`, each `id.exposure` on its own (as the old OpenGWAS client did), or with `joint = TRUE` all the ids
# as one set (the clumping across exposures of multivariable MR). Both are one call to og_clump():
# its `by_analysis` clumps each Analysis (`id`, from `id.exposure`) on its own, and `by_analysis = FALSE`
# clumps the rows as one set.
clump_data_impl <- function(dat, clump_kb, clump_r2, clump_p1, pop, bfile, plink_bin, src, joint) {
  pval_column <- "pval.exposure"

  if (!is.data.frame(dat)) {
    stop("Expecting data frame returned from format_data().")
  }

  if ("pval.exposure" %in% names(dat) && "pval.outcome" %in% names(dat)) {
    message("pval.exposure and pval.outcome columns present. Using pval.exposure for clumping.")
  } else if (!"pval.exposure" %in% names(dat) && "pval.outcome" %in% names(dat)) {
    message("pval.exposure column not present, using pval.outcome column for clumping.")
    pval_column <- "pval.outcome"
  } else if (!"pval.exposure" %in% names(dat)) {
    message("pval.exposure not present, setting clumping p-value to 0.99 for all variants")
    dat$pval.exposure <- 0.99
  } else {
    pval_column <- "pval.exposure"
  }

  if (!"id.exposure" %in% names(dat)) {
    dat$id.exposure <- random_string(1)
  }

  opengwasr_clump(
    ld_source(src, pop, bfile, plink_bin, dat$id.exposure),
    dat,
    pval_column,
    clump_p1,
    r2 = clump_r2,
    kb = clump_kb,
    from_bfile = !is.null(bfile),
    by_analysis = !joint
  )
}


#' Get LD matrix for list of SNPs
#'
#' This function takes a list of SNPs and returns the matrix of LD r values (signed, and not
#' squared) between every pair, read from an OpenGWAS LD Store ([opengwasr::og_ld_matrix()]), or
#' computed by PLINK from your own reference with `bfile` (the Source
#' `opengwasr::og_local(bfile = bfile, plink = plink_bin)`, which needs no API and no credentials).
#'
#' @details
#' The matrix is named by CPRA (`chromosome:position:REF:ALT`, GRCh38) from an LD Store, and
#' the sign of r refers to ALT. From a PLINK reference it is named
#' `<rsid>_<allele1>_<allele2>` with the reference's alleles, as the old OpenGWAS client named a matrix made locally,
#' and the sign of r refers to the first allele. Either way the names carry the alleles, so
#' `with_alleles` has no effect.
#'
#' To check which variants an LD Store holds first, use [opengwasr::og_ld_reflookup()].
#'
#' On a Local Source ([opengwasr::og_local()]) the matrix comes from the Source's own LD resource, the
#' PLINK Reference it was given as `bfile` (named `<rsid>_<allele1>_<allele2>`, the rsIDs of CPRAs
#' looked up in its Store Releases). A Local Source with no LD resource is refused by opengwasr (error
#' class `opengwasr_ld_resource_required`). A `pop` is refused by TwoSampleMR (`twosamplemr_pop_local`),
#' as it names an LD Store on the API.
#'
#' A variant the LD Store (or the reference) does not hold is left out of the matrix, with a warning
#' (a message for a reference). An LD Store does not hold every pair: a pair it does not hold is `NA`
#' (never 0), unless `fill` is given: a number for every pair the LD resource does not hold, such as
#' `fill = 0` (see [opengwasr::og_ld_matrix()]). Pairs further apart than its far window, or on different
#' chromosomes, are among those.
#'
#' @param snps List of SNPs: CPRAs or rsIDs.
#' @param with_alleles Deprecated and ignored: the names carry the alleles.
#' @param pop Ancestry (`"EUR"`, `"SAS"`, `"EAS"`, `"AFR"` or `"AMR"`) or an LD resource of opengwasr's LD Resource Registry (an `OGL-` id or a label, see `opengwasr::og_ld_stores()`) on the OpenGWAS API to use. On an API Source this is `opengwasr::og_api(inherit = src, ld = pop)`, which keeps your Source's URL and key. On a Local Source it is refused (error class `twosamplemr_pop_local`): use `src = opengwasr::og_api()` for the API's LD Store, or a Local Source with a PLINK Reference, `opengwasr::og_local(gwas = , bfile = )`. The default, `NULL`, is the Source's own LD resource if it carries one (`opengwasr::og_api(ld = )`, `opengwasr::og_local(bfile = )`), else the European LD Store on the API Source (see Details). `"legacy"` is deprecated and means `"EUR"`. Ignored with `bfile`.
#' @param bfile Prefix of a PLINK fileset (`.bed`, `.bim`, `.fam`) to use instead of an LD Store. Default = `NULL`
#' @param plink_bin If `NULL` and `bfile` is not `NULL` then will detect packaged plink binary for specific OS. Otherwise specify path to plink binary. Default = `NULL`
#' @param fill_below_t_far Deprecated: opengwasr's `og_ld_matrix()` no longer has it. `TRUE` means `fill = 0`, which fills every pair the LD resource does not hold, not only those below the Far Threshold.
#' @param src A Source from opengwasr: [opengwasr::og_api()], or a Local Source, [opengwasr::og_local()], which reads Store Releases you have downloaded. The default, [opengwasr::og_api()] (named as TwoSampleMR's), is made only when it is needed.
#' @param fill A number for every pair the LD resource does not hold, as [opengwasr::og_ld_matrix()]'s `fill`. The default, `NULL`, leaves them `NA`.
#'
#' @export
#' @return Matrix of LD r values
ld_matrix <- function(
  snps,
  with_alleles = TRUE,
  pop = NULL,
  bfile = NULL,
  plink_bin = NULL,
  fill_below_t_far = FALSE,
  src = twosamplemr_source(),
  fill = NULL
) {
  if (!missing(with_alleles)) {
    deprecated_argument_message(paste0(
      "`with_alleles` is no longer used by `ld_matrix()` and is ignored: ",
      "the names of the matrix always carry the alleles."
    ))
  }
  if (!missing(fill_below_t_far)) {
    deprecated_argument_message(paste0(
      "`fill_below_t_far` is no longer used by `ld_matrix()`: opengwasr fills every pair the LD ",
      "resource does not hold alike. ",
      if (isTRUE(fill_below_t_far)) "`fill = 0` is used." else "Use `fill` to fill them."
    ))
    if (isTRUE(fill_below_t_far) && is.null(fill)) fill <- 0
  }
  # `src` is a promise, which `bfile` leaves unread: PLINK never makes the default Source.
  opengwasr_ld_matrix(ld_source(src, pop, bfile, plink_bin, ids = NULL), snps, fill)
}
