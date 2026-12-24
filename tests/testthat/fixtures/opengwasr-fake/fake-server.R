# The fake Data API's server side. Self-contained (base R, jsonlite, rlang, webfakes), because webfakes
# runs the app in a separate R process, which loads this file itself. helper-fake-api.R sources it
# into the test session too, so tests can use `fake_world()`, `schema_problems()` and friends.
# `fixture_dir` must be set before sourcing.

`%||%` <- function(x, y) if (is.null(x)) y else x

read_fixture <- function(name) {
  jsonlite::read_json(file.path(fixture_dir, name), simplifyVector = FALSE)
}

# A small JSON Schema validator: the subset the Data API's schemas use. Returns the problems found
# as a character vector (empty when `value` is valid). `value` is parsed JSON, lists not vectors.
schema_problems <- function(value, schema, root, path = "$") {
  if (!is.null(schema[["$ref"]])) {
    schema <- root$components$schemas[[basename(schema[["$ref"]])]]
  }
  if (!is.null(schema$anyOf)) {
    tries <- lapply(schema$anyOf, function(s) schema_problems(value, s, root, path))
    if (any(lengths(tries) == 0)) return(character())
    return(paste0(path, ": matches none of the allowed shapes"))
  }
  type_ok <- switch(schema$type %||% "any",
    string = is.character(value) && length(value) == 1,
    integer = is.numeric(value) && length(value) == 1 && value == round(value),
    number = is.numeric(value) && length(value) == 1,
    boolean = is.logical(value) && length(value) == 1,
    null = is.null(value),
    array = is.list(value) && is.null(names(value)),
    object = is.list(value) && (length(value) == 0 || !is.null(names(value))),
    any = TRUE
  )
  if (!type_ok) return(paste0(path, ": expected ", schema$type))
  problems <- character()
  if (!is.null(schema$const) && !identical(value, schema$const)) {
    problems <- c(problems, paste0(path, ": must be ", schema$const))
  }
  if (is.numeric(value) && !is.null(schema$minimum) && value < schema$minimum) {
    problems <- c(problems, paste0(path, ": below ", schema$minimum))
  }
  if (is.numeric(value) && !is.null(schema$maximum) && value > schema$maximum) {
    problems <- c(problems, paste0(path, ": above ", schema$maximum))
  }
  if (is.numeric(value) && !is.null(schema$exclusiveMinimum) && value <= schema$exclusiveMinimum) {
    problems <- c(problems, paste0(path, ": not above ", schema$exclusiveMinimum))
  }
  if (is.numeric(value) && !is.null(schema$exclusiveMaximum) && value >= schema$exclusiveMaximum) {
    problems <- c(problems, paste0(path, ": not below ", schema$exclusiveMaximum))
  }
  if (is.character(value) && !is.null(schema$maxLength) && nchar(value) > schema$maxLength) {
    problems <- c(problems, paste0(path, ": longer than ", schema$maxLength))
  }
  if (identical(schema$type, "array")) {
    if (!is.null(schema$maxItems) && length(value) > schema$maxItems) {
      problems <- c(problems, paste0(path, ": more than ", schema$maxItems, " items"))
    }
    if (!is.null(schema$items)) {
      for (i in seq_along(value)) {
        problems <- c(problems, schema_problems(value[[i]], schema$items, root, paste0(path, "[", i, "]")))
      }
    }
  }
  if (identical(schema$type, "object")) {
    for (name in schema$required) {
      if (!name %in% names(value)) problems <- c(problems, paste0(path, ": missing `", name, "`"))
    }
    for (name in intersect(names(schema$properties), names(value))) {
      problems <- c(problems, schema_problems(value[[name]], schema$properties[[name]], root,
                                              paste0(path, ".", name)))
    }
  }
  problems
}

# Problems with a request body for `path` and `method`, per the OpenAPI document.
request_body_problems <- function(body, path, method, openapi) {
  schema <- openapi$paths[[path]][[method]]$requestBody$content[["application/json"]]$schema
  if (is.null(schema)) return(paste0(path, " takes no JSON body in the contract"))
  schema_problems(body, schema, openapi)
}

fake_key <- "fake-key-not-a-secret"
# The token of a user signing in through the fake Gateway (mode `gateway`), which takes users' tokens,
# never the developer key. A JWT whose payload is {"sub":"fake-user","exp":1893553440}: it expires at
# 2030-01-02 03:04:00 UTC. Its signature is a placeholder; only the Gateway checks signatures.
fake_token <- "eyJhbGciOiJSUzI1NiIsInR5cCI6IkpXVCJ9.eyJzdWIiOiJmYWtlLXVzZXIiLCJleHAiOjE4OTM1NTM0NDB9.fake-signature"

# The world the fake serves: real Analysis rows recorded from the dev Data API
# (fixtures/world.json) plus hand-written scenarios the dev catalogue can't produce today.
fake_world <- function(n_synthetic = 1001, parity = NULL, parity_edit = identity) {
  world <- read_fixture("world.json")
  template <- world$analyses[[1]]
  # Synthetic rows carry only the keys the tests read, so a 1,001-row catalogue is cheap to serve.
  slim <- template[intersect(names(template), c("id", "store_id", "analysis_id", "analysis_label", "release_id",
                                                "stored_effect_scale", "sample_size", "sample_size_kind"))]
  synthetic <- lapply(seq_len(n_synthetic), function(i) {
    row <- slim
    row$analysis_id <- sprintf("SYN%05d", i)
    row$id <- paste0("OGS-00006:", row$analysis_id)
    row$store_id <- "OGS-00006"
    row$release_id <- "OGS-00006-completed"
    row$analysis_label <- sprintf("Synthetic trait %d", i)
    row
  })
  # A bare analysis id held by two GWAS Stores (the dev catalogue has none).
  ambiguous <- lapply(c("OGS-00011", "OGS-00012"), function(store) {
    row <- template
    row$analysis_id <- "GCST90000001"
    row$id <- paste0(store, ":GCST90000001")
    row$store_id <- store
    row$release_id <- paste0(store, "-completed")
    row$analysis_label <- paste("Ambiguous trait in", store)
    row
  })
  # A binary Analysis stored per SD (the 1,846 `ukb-b-*` binary Analyses in the dev catalogue).
  binary_sd <- template
  binary_sd$analysis_id <- "ukb-b-13745"
  binary_sd$id <- "OGS-00009:ukb-b-13745"
  binary_sd$store_id <- "OGS-00009"
  binary_sd$release_id <- "OGS-00009-completed"
  binary_sd$analysis_label <- "Binary trait stored per SD"
  binary_sd$outcome_type <- "binary"
  binary_sd$sample_size_kind <- "total"
  binary_sd$sample_size <- 442169L
  binary_sd$n_cases <- 125001L
  binary_sd["original_sd"] <- list(NULL)
  binary_sd$original_sd_method <- "declared_standardised"
  binary_sd$original_effect_scale <- "sd"
  # An AFR Analysis (served under the `afr_analysis` scenario), for LD matched by ancestry.
  afr <- template
  afr$analysis_id <- "GCST90475090"
  afr$id <- "OGS-00011:GCST90475090"
  afr$analysis_label <- "HbA1c in African ancestry"
  afr$assigned_ancestry <- "AFR"
  world$afr_analysis <- list(afr)
  long <- afr
  long$id <- "OGS-00013:GCST90475090"
  long$store_id <- "OGS-00013"
  long$release_id <- "OGS-00013-completed"
  long$analysis_label <- "HbA1c in African ancestry, 10,000 kb stored Clumps"
  world$long_window <- list(long)
  world$analyses <- c(world$analyses, ambiguous, synthetic)
  world$binary_sd <- list(binary_sd)  # served only under the `binary_sd` scenario
  world$retired <- list(list(id = "OGS-00013:OLD1", catalog_id = "OGS-00013:OLD1",
                             superseded_by = "OGS-00014:NEW1"),
                        list(id = "OGS-00013:SPLIT", catalog_id = "OGS-00013:SPLIT",
                             superseded_by = list("OGS-00014:A", "OGS-00014:B")),
                        list(id = "OGS-00013:GONE", catalog_id = "OGS-00013:GONE", superseded_by = NULL))
  # Job scenarios (`job`): normal (succeeds at the first look), queued_running, never (stays running),
  # failed_request, failed_temporary, failed_leak (the failure echoes the caller's key), cancelled,
  # expired, ignored (the API ignored a field, and echoes the key), result_gone (410 on the result);
  # defects: bad_status, no_result, no_ndjson, bad_ndjson, short_rows, no_metadata, total_too_big,
  # total_too_small (the status and NDJSON ones echo the caller's key). `page_rows` sets the result
  # page size, `poll_after_ms` the interval the API asks for, `delay_ms` how long it takes to answer a
  # Job request, `many_stores` adds 11 Analyses in 11 GWAS Stores (OGS-02001 to OGS-02011).
  # Busy API: `busy` is a code from the errors guide (`user_queue_full` answers 429, `intake_paused` 503),
  # `busy_times` how many requests to Job routes it refuses before it recovers, `busy_after` the
  # Retry-After it sends, `busy_route` which request (submit, status or result). DELETE /api/jobs/<id> cancels a Job.
  # Scenarios, switched by POST /_fake/<setting>/<value>: `two_releases` makes GWAS Store OGS-00099
  # serve two Store Releases (listed newest-first; the API gives no order); `leak` makes errors and
  # lookup reasons echo the caller's key, as a careless server might; `plain401` answers 401 in plain
  # text; `no_analyses` answers gwasinfo with `{}`.
  world$extra_releases <- list(list(store_id = "OGS-00099", release_id = "OGS-00099-b"),
                               list(store_id = "OGS-00099", release_id = "OGS-00099-a"))
  world$many_analyses <- lapply(1:11, function(i) {
    row <- slim
    row$analysis_id <- sprintf("MANY%02d", i)
    row$store_id <- sprintf("OGS-%05d", 2000 + i)
    row$id <- paste0(row$store_id, ":", row$analysis_id)
    row$release_id <- paste0(row$store_id, "-r")
    row
  })
  world$many_releases <- lapply(world$many_analyses, function(a) list(store_id = a$store_id, release_id = a$release_id))
  world$tophits <- fake_tophits()
  world$tophits[[long$id]] <- lapply(world$tophits[[afr$id]], function(hit) {
    hit$store_id <- long$store_id
    hit$release_id <- long$release_id
    hit$analysis_label <- long$analysis_label
    hit
  })
  world$stored_clumps <- fake_stored_clumps()
  # Rho Matrices, by `<store_id>/<release_id>`: the Analyses (bare ids, as ogdb-api's `_rho` sends them), their
  # Rho and `n_null`, and the estimation `settings`. Only OGS-00011's Store Release holds one; the pair of the second and third
  # Analyses has too few shared nulls to estimate, so its Rho is NaN (sent null, ogdb-api#193).
  world$rho <- list("OGS-00011/OGS-00011-completed" = list(
    ids = c("GCST003116", "GCST90029007", "GCST90000001"),
    rho = rbind(c(1, 0.7036133, -0.25), c(0.7036133, 1, NaN), c(-0.25, NaN, 1)),
    n_null = rbind(c(0L, 120L, 40L), c(120L, 0L, 3L), c(40L, 3L, 0L)),
    settings = list(method = "pleiodb-cml", z_thresh = 2, min_nulls = 5L, n_analyses = 3L)),
    "OGS-00012/OGS-00012-completed" = list(
      ids = "GCST90000001", rho = matrix(1, 1, 1), n_null = matrix(0L, 1, 1),
      settings = list(method = "pleiodb-cml", z_thresh = 2, min_nulls = 5L, n_analyses = 1L)))
  world$variants <- fake_variants()
  # The plain release's subset capability, used by the API refusal. Its column data come from the
  # bundled releases in parity mode; no statistic is computed here.
  world$indexed_subsets <- list("OGS-00011/OGS-00011-completed" = "contract")
  # Merged rsIDs (old = current), which the Store Reader answers by the current one's variants.
  world$merged <- list(rs90001 = "rs6567160", rs90002 = "rs1421085")
  world$associations <- fake_associations()
  world$ranges <- list()
  # POST /api/align answers only recorded tables, from ogquery's answers. It never computes an
  # alignment. The long alleles exercise byte and allele-cell batching.
  align_fixture <- function(stem) {
    input <- utils::read.csv(file.path(fixture_dir, paste0(stem, "-table.csv")),
                             stringsAsFactors = FALSE, na.strings = "")
    expected <- utils::read.csv(file.path(fixture_dir, paste0(stem, "-expected.csv")),
                                stringsAsFactors = FALSE, na.strings = "",
                                colClasses = c(effect_is_alt = "logical"))
    list(keys = paste(input$chr, input$pos, input$a1, input$a2,
                      ifelse(is.na(input$ref_allele), "", input$ref_allele), sep = "\r"),
         answers = lapply(seq_len(nrow(expected)), function(i) list(
           cpra = if (is.na(expected$cpra[i])) NULL else expected$cpra[i],
           ref = if (is.na(expected$ref[i])) NULL else expected$ref[i],
           alt = if (is.na(expected$alt[i])) NULL else expected$alt[i],
           effect_is_alt = if (is.na(expected$effect_is_alt[i])) NULL else expected$effect_is_alt[i],
           status = expected$status[i])))
  }
  short <- align_fixture("align")
  long <- align_fixture("align-long")
  world$align <- list(keys = c(short$keys, long$keys), answers = c(short$answers, long$answers))
  # The Analyses the splitting tests spread queries over (first 120 synthetic, and the 11 of
  # `many_stores`) each hold the variant every one of them shares (3:1000:A:C) and one of their own.
  # The same rows are their top hits.
  held <- function(a, i, own) {
    one <- function(cpra, z) {
      fake_association(cpra, analysis_id = a$analysis_id, analysis_label = a$analysis_label,
                       association_status = "observed", eaf = 0.3, log10_p = -9 - i / 100,
                       release_id = a$release_id, rsid = ".", se = 0.01, store_id = a$store_id, z = z)
    }
    list(one(own, 6), one("3:1000:A:C", 7))
  }
  for (i in seq_len(min(n_synthetic, 120))) {
    a <- synthetic[[i]]
    world$associations[[a$id]] <- world$tophits[[a$id]] <- held(a, i, sprintf("3:%d:A:G", 2000 + i))
  }
  for (i in 1:11) {
    a <- world$many_analyses[[i]]
    world$associations[[a$id]] <- world$tophits[[a$id]] <- held(a, i, sprintf("4:%d:A:G", 100 + i))
  }
  # Rows only `POST /api/associations/range` serves (so no other query's answer changes): each of
  # the first 25 synthetic Analyses and the first MANY Analysis hold two more variants on
  # chromosome 3, 12 Mb and 25 Mb along, and one on chromosome 4.
  far <- function(a, i, cpra) held(a, i, cpra)[[1]]
  for (i in seq_len(min(n_synthetic, 25))) {
    a <- synthetic[[i]]
    world$ranges[[a$id]] <- list(far(a, i, sprintf("3:%d:A:G", 12000000 + i)),
                                 far(a, i, sprintf("3:%d:A:G", 25000000 + i)),
                                 far(a, i, sprintf("4:%d:A:G", 500 + i)))
  }
  world$ranges[["OGS-00011:GCST003116"]] <- world$tophits[["OGS-00011:GCST003116"]]  # five on chromosome 9
  # Limits: the Job routes enforce the contract's array limits (100 Analyses, 1,000 variants, 10 Store
  # Releases) as the API does; `lift_limits` lifts them, for the reference run of a split query.
  world$mode <- list(diagnostics_cap = 1000L, paging = "cursor", lift_limits = FALSE, malformed = FALSE, two_releases = FALSE, leak = FALSE,
                     plain401 = FALSE, no_analyses = FALSE, many_stores = FALSE, job = "normal",
                     page_rows = 1000L, poll_after_ms = 10, delay_ms = 0,
                     busy = "none", busy_times = 0L, busy_after = 3L, busy_route = "submit",
                     align_max_rows = 100000L, align_max_bytes = "none", align_max_allele_cells = "none",
                     align_fail = "none", align_fail_at = "none", align_change_digest = FALSE,
                     clump_candidate_cap = 400000L, overlap_release = FALSE)
  world$key <- fake_key
  world$ld_stores <- fake_ld_stores()
  if (!is.null(parity)) world <- fake_parity_world(world, parity, parity_edit)
  world
}

# A stored float32's own double, as ogdb-api's `float32_values` sends it (ogdb-api#255): 0.7036133 is sent
# 0.70361328125. NaN stays NaN.
fake_float32_double <- function(x) {
  kept <- !is.nan(x)
  x[kept] <- readBin(writeBin(as.numeric(x[kept]), raw(), size = 4), "numeric", n = sum(kept), size = 4)
  x
}

# The parity world (test-parity.R): the Data API as it would serve the example Store Releases of
# source set `set` ("three" or "completed", fixtures/parity/queries.json), from the answers
# fixtures/parity/generate.py wrote (answers.json). The fake serves those Store Releases, their
# Analyses as the catalogue would (`catalogue`), and, to each golden Job, its generated answer
# (rows and metadata, or the API's error), found by endpoint and body (parity_key()); the Job,
# paging and result routes are the usual ones. A Job request with no generated answer is a 500
# naming it, so a golden query whose requests changed fails loudly rather than reading the fake's
# own rows. `edit` changes the answers first (test-parity.R's mutation test). A set whose Sources
# carry the bundled LD Store (`ld$sources`) lists it alone as the API's LD resources (`ld$stores`),
# and its LD Jobs are answered from answers.json as the others are.
fake_parity_world <- function(world, set, edit = identity) {
  answers <- edit(read_fixture(file.path("parity", "answers.json")))
  releases <- answers$sources[[set]]
  if (is.null(releases)) stop("No parity source set `", set, "` in answers.json.")
  held <- vapply(releases, function(r) paste0(r$store_id, "/", r$release_id), "")
  world$releases <- releases
  world$analyses <- Filter(function(a) paste0(a$store_id, "/", a$release_id) %in% held, answers$catalogue)
  world$legacy <- list()
  world$retired <- list()
  world$parity <- stats::setNames(answers$answers, vapply(answers$answers, function(a) parity_key(a$endpoint, a$body), ""))
  if (set %in% unlist(answers$ld$sources)) world$ld_stores <- answers$ld$stores
  world$mode$parity <- TRUE
  world
}

# A result row as ogdb-api writes it (ndjson.py `line`): every object's keys in name order
# (`sort_keys=True`), and every number that isn't finite (NaN, Inf) null (`finite`, ogdb-api#193).
api_row <- function(x) {
  if (is.numeric(x) && length(x) > 1) x <- as.list(x)
  if (is.list(x)) {
    if (!is.null(names(x))) x <- x[order(names(x), method = "radix")]
    return(lapply(x, api_row))
  }
  if (is.numeric(x) && length(x) == 1 && !is.finite(x)) return(NULL)
  x
}

# A Job request's key among the generated answers: its endpoint and its body, every object's
# members in name order, as JSON.
parity_key <- function(endpoint, body) {
  canonical <- function(x) {
    if (!is.list(x)) return(x)
    if (!is.null(names(x))) x <- x[order(names(x), method = "radix")]
    lapply(x, canonical)
  }
  paste(endpoint, jsonlite::toJSON(canonical(body), auto_unbox = TRUE, null = "null", digits = NA))
}

# What ogdb-api says to a client that still sends `alids` (errors.py ALIDS_RENAMED, at b1cd167).
fake_alids_renamed <- paste0("alids is now variants: send `variants`, the CPRAs (chromosome:position:REF:ALT on GRCh38) ",
                             "that `alids` held as ALIDs")

# A clumped top-hits Job refused in the worker, as ogdb-api b1cd167 reports it (ld_jobs.py `_run`,
# `limits` and `refusal_detail`): AFR's Genotype Store clumps Y, read from its own sample mask, at its
# own t_far, and ogquery's `judge_chromosomes()` refuses r2 = 0.05 within 5,000 kb there. `error` is the
# worker's message; `error_detail` the body a submission's 422 carries, with the one resource's facts
# and each in `resources`.
fake_worker_refusal <- function() {
  afr <- fake_ld_stores()[[2]]
  facts <- afr[c("store", "ld_id", "kind", "ancestry", "t_far", "t_partner", "near_bp", "far_bp")]
  detail <- paste0("chromosome Y, read from its own sample mask: r2=0.05 is below t_far=0.07923954372623575: beyond ",
                   "3,000,000 bp the store holds only the Bound r\u00b2 < t_far for unstored pairs, which does not decide ",
                   "r\u0302\u00b2 \u2265 r2")
  list(error = paste0("ld_refusal (threshold_below_t_far): ", detail,
                      "; AFR (t_far 0.0349079, near_bp 3000000, far_bp 10000000, t_partner 0.01)"),
       error_detail = c(list(error = "ld_refusal", reason = "threshold_below_t_far", message = detail), facts,
                        list(resources = list(facts))))
}

# The LD Resource Registry as ogdb-api b1cd167 lists it (`GET /api/ld/stores`, ld_registry.py
# `LDStoreInfo.as_dict`): the served rows of opengwasdb-stores' ld-resources.tsv, OGL-00001 to
# OGL-00006, in that order, with each chromosome's t_far as ogquery 0.16's `t_far_of()` reads it from
# the stores themselves. EUR has two, and declares Pan-UKB its default; an ancestry with one served
# resource defaults to it (ld_registry.py `_registry`). Under the `ld_no_default` scenario EUR declares
# none; under `ld_not_ready` AMR's resource failed to open.
fake_ld_stores <- function() {
  autosomes <- as.character(1:22)
  resource <- function(ld_id, label, kind, ancestry, default, panel, n, k, t_far, by, restricted, t_partner,
                       far_bp, n_variants, licence) {
    list(store = label, ld_id = ld_id, kind = kind, status = "served", default = default, licence = licence,
         ancestry = ancestry, ready = TRUE, panel = panel, samples_sha256 = paste0(ld_id, "-samples"),
         provenance_sha256 = paste0(ld_id, "-provenance"), n = n, k = k, t_far = t_far,
         t_far_by_chromosome = as.list(by), chromosomes = as.list(names(by)), restricted_chromosomes = as.list(restricted),
         x_pars_grch38 = list(list(10001L, 2781479L), list(155701383L, 156030895L)), t_partner = t_partner,
         near_bp = 3000000L, far_bp = far_bp, n_variants = n_variants, format_version = "0.3.0",
         encoding = structure(list(), names = character()), reader_version = "0.16.0", ogld_version = "0.16.0")
  }
  # A Genotype Store holds 1-22, X, Y and MT, reading Y and MT from masks of fewer samples, whose t_far is their own.
  genotype <- function(i, ancestry, n, t_far, y, mt, n_variants) {
    by <- c(stats::setNames(rep(t_far, 23), c(autosomes, "X")), Y = y, MT = mt)
    out <- resource(sprintf("OGL-%05d", i), paste0("hgdp1kgp-v2-", ancestry, "-k10"), "genotype_store", ancestry, ancestry != "EUR",
                    paste0("hgdp1kgp-v2-", ancestry), n, 10L, t_far, by, c("Y", "MT"), 0.01, 10000000L, n_variants, "to confirm")
    out$held_haploid <- lapply(c(Y = y, MT = mt), function(far) {
      list(samples_sha256 = paste0(out$ld_id, "-haploid-samples"), provenance_sha256 = out$provenance_sha256, t_far = far)
    })
    out
  }
  list(genotype(1, "EUR", 665L, 0.03186544342507645, 0.08237154150197629, 0.04143141153081511, 8897322L),
       genotype(2, "AFR", 608L, 0.03490787269681742, 0.07923954372623575, 0.04168, 15003992L),
       genotype(3, "AMR", 341L, 0.06315151515151515, 0.1344516129032258, 0.06315151515151515, 7826850L),
       genotype(4, "EAS", 724L, 0.029228611500701263, 0.08172549019607843, 0.04288065843621399, 8119585L),
       genotype(5, "SAS", 672L, 0.03152798789712557, 0.07633699633699634, 0.042969072164948455, 9200944L),
       # Pan-UKB EUR + X: an LD Store of the autosomes and X.
       resource("OGL-00006", "panukb-EUR-X-k15-cpra", "ld_store", "EUR", TRUE, "Pan-UKB-EUR", 420542L, 15L, 0.001,
                stats::setNames(rep(0.001, 23), c(autosomes, "X")), character(), 0.001, 8032456L, 23910306L, "CC BY 4.0"))
}

# The fake LD resources hold every variant on a chromosome they hold except those whose position ends
# in 999 (so a test can ask for absent ones). r between two held variants is deterministic and
# symmetric: 1 on the diagonal, else a signed value that decays with distance. The resource holds it
# within `near_bp`, beyond that only where r^2 reaches the chromosome's `t_far`, and nothing beyond
# `far_bp` or across chromosomes (`NA`, which the API sends as null).
fake_ld_holds <- function(cpra, store) {
  parts <- strsplit(cpra, ":", fixed = TRUE)[[1]]
  parts[[1]] %in% unlist(store$chromosomes) && as.numeric(parts[[2]]) %% 1000 != 999
}
fake_ld_r <- function(a, b, store) {
  pa <- strsplit(a, ":", fixed = TRUE)[[1]]
  pb <- strsplit(b, ":", fixed = TRUE)[[1]]
  if (identical(a, b)) return(1)
  if (!identical(pa[[1]], pb[[1]])) return(NA_real_)
  x <- as.numeric(pa[[2]])
  y <- as.numeric(pb[[2]])
  d <- abs(x - y)
  if (d > store$far_bp) return(NA_real_)
  r <- ((x * y) %% 1000 / 500 - 1) * exp(-d / 2e6)
  if (d > store$near_bp && r^2 < fake_t_far_of(store, pa[[1]])) return(NA_real_)
  round(r, 6)
}
# A chromosome's own t_far (ogquery `t_far_of`), the resource's for one it has no record of.
fake_t_far_of <- function(store, chromosome) store$t_far_by_chromosome[[chromosome]] %||% store$t_far

# The window (kb) a request that gives none gets: `wanted` or the resource's reach (`far_bp`),
# whichever is less (ld_registry.py `default_window_kb`).
fake_default_window_kb <- function(far_bp, wanted) if (wanted * 1000 <= far_bp) wanted else far_bp / 1000

# Python's repr() of a float, as ogquery's refusal messages print one: the shortest that reads back.
fake_py_float <- function(x) {
  for (digits in 15:17) {
    text <- trimws(formatC(x, digits = digits, format = "g"))
    if (as.numeric(text) == x) break
  }
  text <- sub("e([+-])0?([0-9]+)$", "e\\1\\2", text)
  if (grepl("e-", text)) sub("e-([0-9])$", "e-0\\1", text) else if (!grepl("[.e]", text)) paste0(text, ".0") else text
}
# Python's `{:,}` of a whole number.
fake_py_int <- function(x) formatC(x, format = "d", big.mark = ",")

# ogquery 0.16's judgement of a clump or proxies request (ld/format/semantics.py
# `judge_partner_request`): NULL when it is answered, else `list(reason, detail)`.
fake_judge_partner <- function(r2, kb, t_far, near_bp, far_bp, t_partner, store) {
  window <- kb * 1000
  if (!(is.finite(r2) && r2 >= 0 && r2 <= 1 && is.finite(window) && window >= 0)) {
    return(list(reason = "invalid", detail = paste0("r2 must be in [0, 1] and the window finite and \u2265 0: r2=",
                                                    fake_py_float(r2), ", W=", fake_py_float(window), " bp")))
  }
  if (window > far_bp) {
    return(list(reason = "window_over_far", detail = paste0("a ", fake_py_int(round(window)), " bp window reaches past ",
                                                             fake_py_int(far_bp), " bp, where pairs are Not Measured")))
  }
  if (window > near_bp && r2 < t_far) {
    return(list(reason = "threshold_below_t_far", detail = paste0(
      "r2=", fake_py_float(r2), " is below t_far=", fake_py_float(t_far), ": beyond ", fake_py_int(near_bp),
      " bp the store holds only the Bound r\u00b2 < t_far for unstored pairs, which does not decide r\u0302\u00b2 \u2265 r2")))
  }
  if (!is.null(t_partner) && window <= near_bp && r2 < t_partner) {
    return(list(reason = "threshold_below_t_partner", detail = paste0(
      "r2=", fake_py_float(r2), " is below the t_partner=", fake_py_float(t_partner), " ", store, " records, over a window within ",
      fake_py_int(near_bp), " bp: its Partner Rows hold only the pairs at or above the Partner Floor, and a row's absence ",
      "there decides nothing below it. Ask at r2 \u2265 ", fake_py_float(t_partner), ", or read a store derived at a lower ",
      "Partner Threshold (ld-store \u00a79; partner-rows \u00a78.1)")))
  }
  NULL
}

# One Association as the API's result row (ogdb-api#221's branch: the rows ogquery's
# `resolve(include_variant_info=True)` gives, with `store_id` and `release_id`): the variant's CPRA
# and its parts, then the statistics, every one for ALT. `beta` and `pval` are ogquery's, which the
# API passes through: z * se (NaN where the SE isn't finite, as ogquery stats.py
# `association_statistics()` has it) and 10^log10_p. `source_cpra` is the CPRA the source reported,
# "." for none. Fields in name order, as the API writes them (`json.dumps(sort_keys=True)`).
#
# `sample_size`, given only for a release that scores its Imputed Associations (a Reference-Completed
# one), is the Analysis's catalogue sample size: such a release's rows carry `r2_pred` and
# `effective_n`, as ogquery's `resolve` writes them (resolve.py): an Imputed Association's score
# (0.75 here) and `effective_n` = sample size * score, "." on an observed one. A release without
# scores (`sample_size` NULL) has neither key, as the API's rows for it do (#57).
fake_association <- function(cpra, z, se, log10_p, ..., sample_size = NULL) {
  parts <- strsplit(cpra, ":", fixed = TRUE)[[1]]
  num <- function(x) suppressWarnings(as.numeric(x))
  beta <- num(z) * num(se)
  if (!is.finite(num(se))) beta <- NaN
  row <- c(list(alt = parts[[4]], beta = beta, chromosome = parts[[1]], cpra = cpra, log10_p = log10_p,
                position = as.integer(parts[[2]]), pval = 10^num(log10_p), ref = parts[[3]], se = se,
                source_cpra = ".", z = z), list(...))
  if (!is.null(sample_size)) {
    imputed <- identical(row$association_status, "imputed")
    row <- c(row, list(r2_pred = if (imputed) 0.75 else ".", effective_n = if (imputed) sample_size * 0.75 else "."))
  }
  row[sort(names(row), method = "radix")]
}

# The catalogue's sample size of the Analyses whose Imputed Associations the fake scores
# (fixtures/world.json: CAD 187,599, BMI 461,460); NA for an Analysis it never imputes.
fake_sample_size <- function(analysis) {
  known <- c(GCST003116 = 187599, GCST90029007 = 461460)
  if (analysis %in% names(known)) known[[analysis]] else NA_real_
}

# Top hits per Analysis, strongest |z| first, as the API's result rows. The numbers are literal so
# tests can state their expectations by hand: beta = z * se, pval = 10^log10_p.
fake_tophits <- function() {
  hit <- function(store, release, analysis, label, cpra, rsid, z, se, log10_p, status = "observed") {
    fake_association(cpra, z, se, log10_p, analysis_id = analysis, analysis_label = label,
                     association_status = status, eaf = 0.5, release_id = release, rsid = rsid,
                     store_id = store,
                     sample_size = if (grepl("-completed$", release)) fake_sample_size(analysis))
  }
  cad <- function(...) hit("OGS-00011", "OGS-00011-completed", "GCST003116", "Coronary artery disease", ...)
  bmi <- function(...) hit("OGS-00011", "OGS-00011-completed", "GCST90029007", "Body mass index", ...)
  ukb <- function(analysis, ...) hit("OGS-00009", "OGS-00009-completed", analysis, "ukb trait", ...)
  list(
    "OGS-00009:ukb-b-19953" = list(
      ukb("ukb-b-19953", "1:100:A:G", "rs100", 8, 0.05, -15),
      ukb("ukb-b-19953", "2:200:A:G", "rs200", -6, 0.1, -8.5)
    ),
    # Molecular Analyses carry a per-Association N on some rows (the dev API's ENSG rows do).
    "OGS-00027:ENSG00000000419" = list(
      c(hit("OGS-00027", "OGS-00027", "ENSG00000000419", "ENSG00000000419", "X:100:A:G", "rs1", -9, 0.1, -18), list(n = 30694L)),
      c(hit("OGS-00027", "OGS-00027", "ENSG00000000419", "ENSG00000000419", "X:200:A:G", "rs2", 8.6, 0.1, -17), list(n = 30508L)),
      hit("OGS-00027", "OGS-00027", "ENSG00000000419", "ENSG00000000419", "X:300:A:G", "rs3", 6, 0.1, -9)
    ),
    "OGS-00009:ukb-b-13745" = list(ukb("ukb-b-13745", "3:300:A:G", "rs300", 7, 0.02, -11)),
    "OGS-00011:GCST003116" = list(
      cad("9:22098620:A:G", "rs2891168", -20, 0.0125, -88),
      cad("9:22098575:A:G", "rs4977574", 16, 0.0125, -57),
      cad("9:22123767:A:C", "rs10738610", 10, 0.02, -23, "imputed"),
      cad("9:22106226:A:G", "rs10757275", -8, 0.05, -15),
      cad("9:22115503:A:G", "rs1333049", 5.6, 0.05, -7.5)
    ),
    "OGS-00011:GCST90029007" = list(
      bmi("16:53767042:A:C", "rs1558902", -40, 0.001, -350),
      bmi("16:53800000:A:G", "rs9939609", 6, 0.25, -8)
    ),
    # The AFR Analysis (`afr_analysis` scenario): one hit no LD Store holds (position ending 999).
    "OGS-00011:GCST90475090" = list(
      hit("OGS-00011", "OGS-00011-completed", "GCST90475090", "HbA1c in African ancestry", "1:5000:A:G", "rs51", 9, 0.02, -19),
      hit("OGS-00011", "OGS-00011-completed", "GCST90475090", "HbA1c in African ancestry", "1:5999:A:G", "rs52", 8, 0.02, -15),
      hit("OGS-00011", "OGS-00011-completed", "GCST90475090", "HbA1c in African ancestry", "1:5200:A:G", "rs53", 7, 0.02, -12)
    )
  )
}

# Stored Clumps in the world, as ogdb-api stored_clumps.py reads them from Store Releases. Leads
# are literal world data: the stored path never clumps or computes an LD statistic. OGS-00011's
# recorded window is 8,000 kb and CAD's recorded resource is Pan-UKB EUR.
fake_stored_clumps <- function() {
  recorded <- function(store, chromosome = NULL) {
    held <- if (is.null(chromosome)) store else store$held_haploid[[chromosome]]
    list(name = store$panel, kind = store$kind, format_version = store$format_version,
         samples_sha256 = held$samples_sha256, provenance_sha256 = held$provenance_sha256,
         r2 = if (is.null(chromosome)) store$t_far else held$t_far,
         ld_id = store$ld_id, label = store$store)
  }
  stores <- fake_ld_stores()
  list("OGS-00011/OGS-00011-completed" = list(
    configuration = "default", threshold = 5e-8, kb = 8000,
    ld_stores = list(EUR = recorded(stores[[6]]), AFR = recorded(stores[[2]])),
    ld_stores_y = list(AFR = recorded(stores[[2]], "Y")),
    ld_stores_mt = list(AFR = recorded(stores[[2]], "MT")),
    analyses = list(
      "OGS-00011:GCST003116" = list(
        ancestry = "EUR", leads = list(list(cpra = "9:22098620:A:G", clump_size = 4L),
                                        list(cpra = "9:22098575:A:G", clump_size = 1L)),
        hits = 5L, leads_count = 2L, absent = 0L, ambiguous = 0L, imputed = 1L, not_clumped = 0L),
      "OGS-00011:GCST90475090" = list(
        ancestry = "AFR", leads = list(list(cpra = "1:5000:A:G", clump_size = 2L)),
        hits = 3L, leads_count = 1L, absent = 0L, ambiguous = 1L, imputed = 0L, not_clumped = 0L))),
    "OGS-00013/OGS-00013-completed" = list(
      configuration = "default", threshold = 5e-8, kb = 10000,
      ld_stores = list(AFR = recorded(stores[[2]])),
      ld_stores_y = list(AFR = recorded(stores[[2]], "Y")),
      ld_stores_mt = list(AFR = recorded(stores[[2]], "MT")),
      analyses = list("OGS-00013:GCST90475090" = list(
        ancestry = "AFR", leads = list(list(cpra = "1:5000:A:G", clump_size = 2L)),
        hits = 3L, leads_count = 1L, absent = 1L, ambiguous = 0L, imputed = 0L, not_clumped = 0L))),
    # The `overlap_release` scenario: a second OGS-00011 release holding CAD too, recorded at 10,000 kb.
    "OGS-00011/OGS-00011-b" = list(
      configuration = "default", threshold = 5e-8, kb = 10000,
      ld_stores = list(EUR = recorded(stores[[6]])),
      analyses = list("OGS-00011:GCST003116" = list(
        ancestry = "EUR", leads = list(list(cpra = "9:22098620:A:G", clump_size = 5L)),
        hits = 5L, leads_count = 1L, absent = 0L, ambiguous = 0L, imputed = 0L, not_clumped = 0L))))
}

# The Analyses a second release of GWAS Store OGS-00011 holds (`overlap_release`), and its top hits.
fake_overlap_analyses <- function(world) {
  Filter(Negate(is.null), lapply(world$analyses, function(a) {
    if (!identical(a$id, "OGS-00011:GCST003116")) return(NULL)
    a$release_id <- "OGS-00011-b"
    a
  }))
}
fake_overlap_hits <- function(hits) {
  lapply(hits, function(h) { h$release_id <- "OGS-00011-b"; h })
}

# The window a default request wants of a release: its recorded one only where the threshold selects the
# Clumps tier (5e-8 or stricter; main.py `window`, `selects_clumps_tier`), else ogquery's 8,000 kb.
fake_wanted_window <- function(world, key, threshold) {
  recorded <- world$stored_clumps[[key]]$kb
  if (!is.null(recorded) && threshold <= 5e-8) recorded else 8000
}

# The stored answer for one Analysis, or NULL when its configuration doesn't match (stored_clumps.py
# `answers`), comparing the full primary, Y and MT resources, not just the primary panel.
fake_stored_answer <- function(world, id, clump, threshold, named, hits, tier = hits) {
  release_key <- if (length(hits)) paste0(hits[[1]]$store_id, "/", hits[[1]]$release_id) else ""
  release <- world$stored_clumps[[release_key]]
  entry <- release$analyses[[id]]
  if (is.null(entry) || threshold > release$threshold) return(NULL)
  # Ogquery decides `whole` against the full eligible stored tier, not the already-cut hits.
  if (threshold < release$threshold && any(!vapply(tier, fake_clears, NA, threshold = threshold))) return(NULL)
  if (!is.null(clump$kb) && clump$kb != release$kb) return(NULL)
  recorded <- release$ld_stores[[entry$ancestry]]
  if (is.null(recorded)) return(NULL)
  ancestry <- entry$ancestry
  configurations <- list(recorded)
  names(configurations) <- ""
  for (item in list(list("Y", "ld_stores_y"), list("MT", "ld_stores_mt"))) {
    other <- release[[item[[2]]]][[ancestry]]
    if (!is.null(other)) configurations[[item[[1]]]] <- other
  }
  if (!is.null(clump$r2) && any(!vapply(configurations, function(r) clump$r2 == r$r2, NA))) return(NULL)
  if (!is.null(named)) {
    identity <- function(name, kind, format, samples, provenance, r2) {
      paste(name, kind, format, samples, provenance, clump$r2 %||% r2, sep = "\r")
    }
    requested <- stats::setNames(list(identity(named$panel, named$kind, named$format_version,
                                               named$samples_sha256, named$provenance_sha256, named$t_far)), "")
    for (chromosome in c("Y", "MT")) {
      held <- named$held_haploid[[chromosome]]
      if (!is.null(held)) requested[[chromosome]] <- identity(named$panel, named$kind, named$format_version,
                                                               held$samples_sha256, held$provenance_sha256, held$t_far)
    }
    recorded_ids <- vapply(configurations, function(r) identity(r$name, r$kind, r$format_version,
                                                                r$samples_sha256, r$provenance_sha256, r$r2), "")
    if (!identical(names(requested), names(recorded_ids)) ||
        !identical(unname(as.character(requested)), unname(recorded_ids))) return(NULL)
  }
  list(entry = entry, release = release, resource = recorded)
}

# A stored Analysis's chromosome-specific r², from the release's recorded Y and MT resources.
fake_stored_r2_by <- function(release, ancestry) {
  primary <- release$ld_stores[[ancestry]]$r2
  found <- list(Y = release$ld_stores_y[[ancestry]]$r2, MT = release$ld_stores_mt[[ancestry]]$r2)
  found <- Filter(Negate(is.null), found)
  if (length(found) == 0) return(structure(list(), names = character()))
  by <- vapply(found, identity, 0)
  as.list(by[!is.na(by) & by != primary])
}

# Clumping as the API does it (plink's greedy rule): strongest score first, each lead takes every
# weaker variant not yet clumped within `kb` whose r^2 with it (fake_ld_r()) is above `r2`. Returns
# each variant's lead and r with it.
fake_clump <- function(cpras, scores, store, r2, kb) {
  lead <- rep(NA_character_, length(cpras))
  r <- rep(NA_real_, length(cpras))
  order <- order(-scores)
  position <- function(a) as.numeric(strsplit(a, ":", fixed = TRUE)[[1]][[2]])
  # One r2, or each chromosome's own (named by chromosome): no pair crosses a chromosome.
  threshold <- function(a) if (is.null(names(r2))) r2 else r2[[strsplit(a, ":", fixed = TRUE)[[1]][[1]]]]
  for (i in order) {
    if (!is.na(lead[i])) next
    lead[i] <- cpras[i]
    r[i] <- 1
    for (j in order) {
      if (!is.na(lead[j])) next
      rr <- fake_ld_r(cpras[i], cpras[j], store)
      if (!is.na(rr) && abs(position(cpras[i]) - position(cpras[j])) < kb * 1000 && rr^2 > threshold(cpras[i])) {
        lead[j] <- cpras[i]
        r[j] <- rr
      }
    }
  }
  list(lead = lead, r = r)
}

# The variant table of GWAS Store OGS-00011: one row per CPRA an rsID names, as the Data API
# answers `POST /api/variants/rsid` (ogdb-api#221's `CPRA_VARIANT_FIELDS`, with `store_id` and
# `release_id`, in name order). rs34159589 and rs1421085 are multiallelic: each names two CPRAs.
fake_variants <- function() {
  variant <- function(cpra, rsid) {
    parts <- strsplit(cpra, ":", fixed = TRUE)[[1]]
    list(alt = parts[[4]], chromosome = parts[[1]], cpra = cpra, position = as.integer(parts[[2]]),
         ref = parts[[3]], release_id = "OGS-00011-completed", rsid = rsid, store_id = "OGS-00011")
  }
  list(variant("5:75701728:A:AAAAT", "rs34159589"), variant("5:75701728:AAAAT:AAAATAAAT", "rs34159589"),
       variant("16:53767042:A:G", "rs1421085"), variant("16:53767042:T:C", "rs1421085"),
       variant("18:60161902:T:C", "rs6567160"))
}

# 1 to 22, then X, Y and MT, then any other name, as the API orders genome positions
# (ogdb-api ordering.py `chromosome_rank`).
fake_chromosome_rank <- function(chromosome) {
  rank <- suppressWarnings(as.numeric(chromosome))
  if (!is.na(rank) && rank %in% 1:22) return(rank)
  c(X = 23, Y = 24, MT = 25)[chromosome] %|na|% 100
}
`%|na|%` <- function(x, y) if (is.na(x)) y else unname(x)

# The real Data API's rules the fake's Job routes follow (ogdb-api at 9d36e76; test-parity.R tests
# each against the API's own literals).

# Rows in the API's one order (ordering.py `row_key`, planner.py:258, query_operations.py:168): GWAS
# Store, Store Release and Analysis, then genome order (chromosome, position, REF, ALT: ogquery
# ordering.py `genome_key`, which the CPRA's text orders the same way). With
# `strongest`, |z| descending (a missing z last) before genome order: top hits
# (query_operations.py:202).
fake_api_order <- function(rows, strongest = FALSE) {
  if (length(rows) < 2) return(rows)
  field <- function(name) vapply(rows, function(r) as.character(r[[name]] %||% ""), "")
  strength <- vapply(rows, function(r) fake_strength(r$z), 0)
  order <- order(field("store_id"), field("release_id"), field("analysis_id"),
                 if (strongest) -strength else rep(0, length(rows)),
                 vapply(rows, function(r) fake_chromosome_rank(r$chromosome), 0),
                 vapply(rows, function(r) as.numeric(r$position), 0), field("ref"), field("alt"), method = "radix")
  rows[order]
}

# |z|, a missing one -1 (top_hits.py `strength`).
fake_strength <- function(z) {
  z <- suppressWarnings(as.numeric(z))
  if (is.na(z)) -1 else abs(z)
}

# Whether a row's two-sided p is at most `threshold`, as the API cuts it (top_hits.py `significant`
# and `at_threshold`): |z| >= z_critical(threshold), a missing z never; a threshold of 1 keeps every
# row (PheWAS only: top hits refuse 1).
fake_clears <- function(row, threshold) {
  threshold >= 1 || fake_strength(row$z) >= fake_z_critical(threshold)
}

# ogquery stats.py `z_critical`: -qnorm(threshold / 2).
fake_z_critical <- function(threshold) -stats::qnorm(threshold / 2)

# The top-hit tiers every Store Release of the fake stores (ogquery's TOP_HIT_THRESHOLDS, which
# every real Store Release holds).
fake_top_hit_tiers <- c(5e-8, 5e-6, 5e-4)

# Each Association once (planner.py:259-266): of rows with the same GWAS Store, Store Release,
# Analysis and CPRA, the first. The fake holds no two that differ, which the API would refuse.
fake_distinct <- function(rows) {
  key <- vapply(rows, function(r) paste(r$store_id, r$release_id, r$analysis_id, r$cpra), "")
  rows[!duplicated(key)]
}

# Whether a range's chromosome is one of 1-22, X, Y or MT (schemas.py `check_chromosome`, with
# ogquery's `normalise_chromosome`: a `chr` prefix, 23-26 and M are aliases).
fake_primary_chromosome <- function(chromosome) {
  text <- toupper(sub("^chr", "", trimws(chromosome), ignore.case = TRUE))
  text %in% c(as.character(1:22), "X", "Y", "MT", "23", "24", "25", "26", "M")
}

# Associations of the variants above, per Analysis, as the API's result rows. The numbers are
# literal (the first of each Analysis as the dev Data API gave them), so tests state expectations by
# hand: beta = z * se, pval = 10^log10_p. As in the vignette, no Analysis holds the second
# 5:75701728 CPRA, and only the BMI one holds 16:53767042:A:G (the dev Data API's holds neither).
fake_associations <- function() {
  row <- function(analysis, label, cpra, rsid, eaf, z, se, log10_p, status) {
    fake_association(cpra, z, se, log10_p, analysis_id = analysis, analysis_label = label,
                     association_status = status, eaf = eaf, release_id = "OGS-00011-completed",
                     rsid = rsid, store_id = "OGS-00011", sample_size = fake_sample_size(analysis))
  }
  cad <- function(...) row("GCST003116", "Coronary artery disease", ...)
  bmi <- function(...) row("GCST90029007", "Body mass index", ...)
  list(
    "OGS-00011:GCST003116" = list(
      cad("5:75701728:A:AAAAT", "rs34159589", 0.369216, -0.3066406, 0.009841919, -0.1196913, "imputed"),
      cad("16:53767042:T:C", "rs1421085", 0.3791291, 3.0810547, 0.009628296, -2.6855665, "observed"),
      cad("18:60161902:T:C", "rs6567160", 0.25, 5.5, 0.01, -7.5, "observed"),
      # The variants of `fake_tophits()`'s BMI hits, for the vignette's BMI-to-CAD workflow.
      cad("16:53767042:A:C", "rs1558902", 0.4, 2, 0.01, -1.4, "imputed"),
      cad("16:53800000:A:G", "rs9939609", 0.3, 4, 0.01, -4.2, "observed"),
      # A missing Association of a Reference-Completed release: no statistics (NaN, which the fake
      # writes null, as the API does: ogdb-api#193) and EAF ".".
      cad("21:5000:A:G", "rs999025", ".", NaN, NaN, NaN, "missing")
    ),
    "OGS-00011:GCST90029007" = list(
      bmi("5:75701728:A:AAAAT", "rs34159589", 0.37, -12, 0.002, -33, "imputed"),
      bmi("16:53767042:T:C", "rs1421085", 0.38, 38, 0.002, -300, "observed"),
      bmi("18:60161902:T:C", "rs6567160", 0.25, 24, 0.002, -125, "observed"),
      # Not in the dev Data API: the one Analysis that holds both CPRAs of a multiallelic rsID.
      # The API sends rsid "." where a variant has no rsID.
      bmi("16:53767042:A:G", ".", 0.62, -38, 0.002, -300, "observed"),
      # The API sends eaf "." where the Store Release has none (ogquery's marker).
      bmi("21:1000:A:G", "rs999021", ".", 7, 0.01, -11.6, "observed"),
      # An infinite SE (a release before format 0.2.3 may hold one) with a finite log10_p, as
      # ogquery computes log10_p from z alone, and a NaN beta. The fake writes Inf and NaN null, as
      # the API does (ogdb-api#193).
      bmi("21:2000:A:G", "rs999022", 0.4, 6, Inf, -8.7, "observed"),
      # An EAF and a per-Association N with 17 significant digits, and a row with "." in both, so
      # one page mixes numbers and "." in each (a Ragged release's rows, as ogquery resolves them).
      c(bmi("21:3000:A:G", "rs999023", 0.05000000074505806, 5, 0.01, -6.3, "observed"), list(n = 30694.123456789012)),
      c(bmi("21:4000:A:G", "rs999024", ".", 5, 0.01, -6.3, "observed"), list(n = "."))
    )
  )
}

# The Data API's `misses` and `aliases` of a Job (ogdb-api main b1cd167, query_operations.py
# `diagnostics_of` and `lookup_diagnostics`), for the identifiers a Job was asked, in each Store Release it
# reads. The fake's variant table is `world$variants` and the CPRAs of `world$associations`; an rsID in
# `world$merged` (old = current) is an alias where its current rsID is held. A CPRA the release doesn't hold
# is `swapped_alleles` (its swap is held), `indel_absent`, `cpra_absent` (the position is held) or
# `position_absent`. Sorted by Store Release and identifier, at most `cap` of each kept, with the totals.
fake_diagnostics <- function(world, identifiers, releases, cap = 1000L) {
  same <- function(x, r) identical(x$store_id, r$store_id) && identical(x$release_id, r$release_id)
  found <- list()
  for (r in releases) {
    variants <- Filter(function(v) same(v, r), world$variants)
    held_rsids <- vapply(variants, `[[`, "", "rsid")
    held_cpras <- unique(c(vapply(variants, `[[`, "", "cpra"),
                           unlist(lapply(world$associations, function(hits) {
                             vapply(Filter(function(h) same(h, r), hits), `[[`, "", "cpra")
                           }))))
    where <- list(store_id = r$store_id, release_id = r$release_id)
    # A CPRA is named as the API canonicalises it (schemas.py `check_variant`: `chr` dropped, alleles upper case).
    canonical <- function(id) {
      if (grepl("^rs[0-9]+$", id)) return(id)
      p <- strsplit(id, ":", fixed = TRUE)[[1]]
      if (length(p) != 4) return(id)
      paste(c(toupper(sub("^chr", "", p[[1]], ignore.case = TRUE)), p[[2]], toupper(p[3:4])), collapse = ":")
    }
    for (id in unique(vapply(as.character(identifiers), canonical, ""))) {
      if (grepl("^rs[0-9]+$", id)) {
        current <- world$merged[[id]]
        if (id %in% held_rsids) next
        found[[length(found) + 1]] <- if (!is.null(current) && current %in% held_rsids) {
          c(list(kind = "alias", identifier = id, rsid = current), where)
        } else {
          c(list(kind = "miss", identifier = id, reason = "rsid_absent", cpra = NULL), where)
        }
      } else {
        if (id %in% held_cpras) next
        p <- strsplit(id, ":", fixed = TRUE)[[1]]
        swapped <- paste(p[[1]], p[[2]], p[[4]], p[[3]], sep = ":")
        position <- paste0(p[[1]], ":", p[[2]], ":")
        reason <- if (swapped %in% held_cpras) "swapped_alleles"
                  else if (nchar(p[[3]]) > 1 || nchar(p[[4]]) > 1) "indel_absent"
                  else if (any(startsWith(held_cpras, position))) "cpra_absent"
                  else "position_absent"
        found[[length(found) + 1]] <- c(list(kind = "miss", identifier = id, reason = reason,
                                             cpra = if (reason == "swapped_alleles") swapped), where)
      }
    }
  }
  order_of <- function(rows) rows[order(vapply(rows, function(x) paste(x$store_id, x$release_id, x$identifier), ""))]
  strip <- function(x) x[names(x) != "kind"]
  kind <- function(k) lapply(order_of(Filter(function(x) x$kind == k, found)), strip)
  misses <- kind("miss")
  aliases <- kind("alias")
  list(misses = as.list(utils::head(misses, cap)), misses_total = length(misses),
       aliases = as.list(utils::head(aliases, cap)), aliases_total = length(aliases))
}

served_releases <- function(world) {
  c(world$releases, if (isTRUE(world$mode$two_releases)) world$extra_releases,
    if (isTRUE(world$mode$many_stores)) world$many_releases,
    if (isTRUE(world$mode$overlap_release)) list(list(store_id = "OGS-00011", release_id = "OGS-00011-b")))
}

# When the fake Gateway's allowance window resets, in Unix seconds (2026-12-18 22:46:45 UTC).
gateway_allowance_reset <- "1797634005"

fake_api <- function(world = fake_world()) {
  app <- webfakes::new_app()
  app$use(webfakes::mw_json(simplifyVector = FALSE))
  app$locals$world <- world
  app$locals$openapi <- read_fixture("openapi.json")
  app$locals$errors <- read_fixture("errors.json")

  # Every error is the API's real body for `code` (fixtures/errors.json), sent verbatim. `edit` alters
  # it only for a scenario that plays a careless server (one that echoes the key).
  fail <- function(req, res, code, edit = identity, problems = NULL) {
    error <- req$app$locals$errors[[code]]
    # What the fake found wrong, for whoever debugs a test; never in the body.
    if (length(problems) > 0) res$set_header("X-Fake-Problems", paste(problems, collapse = "; "))
    res$set_status(error$status)$send_json(edit(error$body), auto_unbox = TRUE, null = "null", digits = NA)
  }
  authorised <- function(req, res) {
    token <- sub("^Bearer ", "", req$get_header("Authorization") %||% "")
    mode <- req$app$locals$world$mode
    accepted <- if (as_gateway(req)) fake_token else req$app$locals$world$key
    if (isTRUE(mode$plain401) && !identical(token, accepted)) {
      res$set_status(401)$set_type("text/plain")$send("Unauthorized")
      return(FALSE)
    }
    if (!identical(token, accepted)) {
      # `leak`: a careless server echoes the token in the message and as a member name.
      echo <- function(body) c(utils::modifyList(body, list(message = paste(body$message, token))),
                               stats::setNames(list("x"), token))
      fail(req, res, if (as_gateway(req)) "gateway_unauthorized" else "unauthorized",
           if (isTRUE(mode$leak)) echo else identity)
      return(FALSE)
    }
    TRUE
  }
  # `gateway`: the fake plays the OpenGWAS Gateway in front of the Data API (#18). The Gateway names
  # the user to the Data API itself, so no X-OGDB-User is needed; it refuses a token with its own
  # 401; and every answer carries the user's allowance (X-Allowance-*). `gateway = "rate_limited"`:
  # the allowance is used up, and every request gets the Gateway's 429.
  as_gateway <- function(req) !is.null(req$app$locals$world$mode$gateway) && !isFALSE(req$app$locals$world$mode$gateway)
  app$use(function(req, res) {
    if (!as_gateway(req) || startsWith(req$path, "/_fake")) return("next")
    limited <- identical(req$app$locals$world$mode$gateway, "rate_limited")
    res$set_header("X-Allowance-Limit", "100000")
    res$set_header("X-Allowance-Remaining", if (limited) "0" else "99999")
    res$set_header("X-Allowance-Reset", gateway_allowance_reset)
    if (limited) return(fail(req, res, "rate_limited"))
    "next"
  })
  needs_user <- function(req, res) {
    if (as_gateway(req)) return(TRUE)
    if (is.null(req$get_header("X-OGDB-User"))) {
      fail(req, res, "user_required")
      return(FALSE)
    }
    TRUE
  }

  # Test control: switch a scenario on for the next requests, e.g. POST /_fake/paging/offset.
  app$post("/_fake/:setting/:value", function(req, res) {
    value <- req$params$value
    req$app$locals$world$mode[[req$params$setting]] <- if (value %in% c("true", "false")) value == "true" else value
    if (req$params$setting %in% c("align_fail_at", "align_change_digest")) req$app$locals$align_calls$post <- 0L
    res$send_json(list(ok = TRUE), auto_unbox = TRUE)
  })

  # Synchronous CPRA alignment (ogdb-api align.py). The answers are the shared fixture's, in the
  # request's row order; no alignment is computed here. Info needs authentication, POST a user too.
  app$locals$align_calls <- new.env()
  app$locals$align_calls$info <- 0L
  app$locals$align_calls$post <- 0L
  align_headers <- function(res, world, post = NULL) {
    digest <- if (isTRUE(world$mode$align_change_digest) && !is.null(post) && post > 1) {
      strrep("f", 64)
    } else {
      "de4cc2da34ccd27c9d3f81f4b39df7439d5f88566d4ce49fc9bb9748d9b36032"
    }
    res$set_header("X-OGDB-Genome-Digest", digest)
    res$set_header("X-OGDB-Genome-Assembly", "GRCh38")
    res$set_header("X-OGDB-Reader-Version", "0.16.0")
    res$set_header("X-OGDB-Align-Max-Rows", as.character(world$mode$align_max_rows))
  }
  align_error <- function(res, code) {
    detail <- list(error = code, message = switch(code,
      invalid_request = "rows[0].a1 must be text, not null",
      unsupported_assembly = "Only GRCh38 is supported; 'GRCh37' was named. Nothing is guessed or lifted",
      genome_incomplete = "The server's GRCh38 byte genome lacks a primary contig a row names: 3",
      align_unavailable = "Alignment is unavailable: OGDB_GENOME names no readable GRCh38 byte genome on this server"))
    status <- switch(code, invalid_request = 400L, unsupported_assembly = 422L,
                     genome_incomplete = 500L, align_unavailable = 503L)
    body <- if (identical(code, "genome_incomplete")) detail else c(detail, list(detail = detail))
    res$set_status(status)$send_json(body, auto_unbox = TRUE, null = "null")
  }
  app$get("/api/align/info", function(req, res) {
    if (!authorised(req, res)) return()
    world <- req$app$locals$world
    req$app$locals$align_calls$info <- req$app$locals$align_calls$info + 1L
    if (identical(world$mode$align_fail, "align_unavailable")) return(align_error(res, "align_unavailable"))
    align_headers(res, world)
    info <- list(assembly = "GRCh38",
                 sequence_digest = "de4cc2da34ccd27c9d3f81f4b39df7439d5f88566d4ce49fc9bb9748d9b36032",
                 reader = "ogquery", reader_version = "0.16.0",
                 max_rows = as.integer(world$mode$align_max_rows),
                 statuses = list("ok", "ref_mismatch", "allele_not_reference", "indel_unresolved",
                                 "off_sequence", "contig_not_primary", "invalid_allele"))
    if (!identical(world$mode$align_max_bytes, "none")) info$max_bytes <- as.numeric(world$mode$align_max_bytes)
    if (!identical(world$mode$align_max_allele_cells, "none")) {
      info$max_allele_cells <- as.numeric(world$mode$align_max_allele_cells)
    }
    res$send_json(info, auto_unbox = TRUE, null = "null")
  })
  app$post("/api/align", function(req, res) {
    if (!authorised(req, res) || !needs_user(req, res)) return()
    world <- req$app$locals$world
    req$app$locals$align_calls$post <- req$app$locals$align_calls$post + 1L
    body <- req$json %||% list()
    limit <- as.integer(world$mode$align_max_rows)
    if (length(body) > limit) {
      detail <- list(error = "batch_too_large", limit = limit, rows = length(body),
                     message = paste0("The batch holds ", length(body), " rows; at most ", limit,
                                      " per request (OGDB_ALIGN_MAX_ROWS). Split it: nothing was aligned"))
      return(res$set_status(413)$send_json(c(detail, list(detail = detail)), auto_unbox = TRUE, null = "null"))
    }
    byte_limit <- if (identical(world$mode$align_max_bytes, "none")) {
      limit * 1024 + 1048576
    } else {
      as.numeric(world$mode$align_max_bytes)
    }
    if (length(req$.body) > byte_limit) {
      detail <- list(error = "batch_too_large", limit = limit,
                     message = paste0("The body is over ", byte_limit, " bytes; at most ", limit, " rows per request"))
      return(res$set_status(413)$send_json(c(detail, list(detail = detail)), auto_unbox = TRUE, null = "null"))
    }
    invalid <- function(message) {
      detail <- list(error = "invalid_request", message = message)
      res$set_status(400L)$send_json(c(detail, list(detail = detail)), auto_unbox = TRUE, null = "null")
    }
    for (i in seq_along(body)) {
      row <- body[[i]]
      if (!is.list(row) || is.null(names(row))) return(invalid(paste0("rows[", i - 1, "] must be an object")))
      for (name in c("chr", "pos", "a1", "a2")) {
        if (!name %in% names(row)) return(invalid(paste0("rows[", i - 1, "].", name, " is missing")))
      }
      chrom <- row$chr
      if (!((is.character(chrom) && length(chrom) == 1) ||
            (is.numeric(chrom) && length(chrom) == 1 && !is.na(chrom) && chrom == round(chrom)))) {
        return(invalid(paste0("rows[", i - 1, "].chr must be text or an integer, not ",
                              if (is.null(chrom)) "null" else class(chrom)[[1]])))
      }
      position <- row$pos
      if (!(is.numeric(position) && length(position) == 1 && !is.na(position) && position == round(position))) {
        return(invalid(paste0("rows[", i - 1, "].pos must be an integer, not ",
                              if (is.null(position)) "null" else class(position)[[1]])))
      }
      for (name in c("a1", "a2")) {
        value <- row[[name]]
        if (!(is.character(value) && length(value) == 1)) {
          return(invalid(paste0("rows[", i - 1, "].", name, " must be text, not ",
                                if (is.null(value)) "null" else class(value)[[1]])))
        }
      }
      if (!is.null(row$ref) && !(is.character(row$ref) && length(row$ref) == 1)) {
        return(invalid(paste0("rows[", i - 1, "].ref must be text or null")))
      }
      for (name in c("chr", "a1", "a2", "ref")) {
        value <- row[[name]]
        if (is.character(value) && nchar(value, type = "chars") > 10000) {
          return(invalid(paste0("rows[", i - 1, "].", name, " is ", nchar(value, type = "chars"),
                                " characters; at most 10000")))
        }
      }
    }
    cell_limit <- if (identical(world$mode$align_max_allele_cells, "none")) {
      20000000
    } else {
      as.numeric(world$mode$align_max_allele_cells)
    }
    text_lengths <- function(name) vapply(body, function(row) {
      value <- row[[name]]
      if (is.null(value)) 0L else nchar(value, type = "chars")
    }, 0L)
    widest <- max(c(text_lengths("a1"), text_lengths("a2"), text_lengths("ref"), 0L))
    if (widest * length(body) > cell_limit) {
      formatted <- format(cell_limit, big.mark = ",", scientific = FALSE, trim = TRUE)
      detail <- list(error = "batch_too_large", limit = limit, rows = length(body),
                     message = paste0("The longest allele (", widest, " characters) times the rows (", length(body),
                                      ") is over ", formatted,
                                      ": send rows with long alleles in smaller batches. Nothing was aligned"))
      return(res$set_status(413)$send_json(c(detail, list(detail = detail)), auto_unbox = TRUE, null = "null"))
    }
    fail_at <- if (identical(world$mode$align_fail_at, "none")) 0L else as.integer(world$mode$align_fail_at)
    if (identical(fail_at, req$app$locals$align_calls$post)) {
      detail <- list(error = "batch_too_large", limit = limit,
                     message = paste0("The body is over ", byte_limit, " bytes; at most ", limit, " rows per request"))
      return(res$set_status(413)$send_json(c(detail, list(detail = detail)), auto_unbox = TRUE, null = "null"))
    }
    if (identical(world$mode$align_fail, "batch_too_large")) {
      detail <- list(error = "batch_too_large", limit = limit,
                     message = paste0("The body is over ", byte_limit, " bytes; at most ", limit, " rows per request"))
      return(res$set_status(413)$send_json(c(detail, list(detail = detail)), auto_unbox = TRUE, null = "null"))
    }
    if (world$mode$align_fail %in% c("invalid_request", "unsupported_assembly", "genome_incomplete", "align_unavailable")) {
      return(align_error(res, world$mode$align_fail))
    }
    key <- function(row, name) as.character(row[[name]] %||% "")
    keys <- vapply(body, function(row) paste(key(row, "chr"), key(row, "pos"), key(row, "a1"),
                                             key(row, "a2"), key(row, "ref"), sep = "\r"), "")
    found <- match(keys, world$align$keys)
    if (anyNA(found)) stop("The align fake was asked for a row outside its recorded align fixtures")
    align_headers(res, world, req$app$locals$align_calls$post)
    res$send_json(world$align$answers[found], auto_unbox = TRUE, null = "null", digits = NA)
  })
  app$get("/_fake/align", function(req, res) {
    calls <- req$app$locals$align_calls
    res$send_json(list(info = calls$info, post = calls$post), auto_unbox = TRUE)
  })

  # The job protocol. A Job's status follows the number of times it has been asked about: the
  # scenario's outcome at once, or, for `queued_running`, queued twice and running once first. The
  # rows are decided at submission. Resubmitting the same query (and scenario) returns the same Job
  # with `existing: true`, as the API deduplicates.
  app$locals$jobs <- new.env()
  app$locals$job_keys <- new.env()
  app$locals$bodies <- new.env()
  app$locals$gwasinfo <- new.env()
  app$locals$events <- new.env()
  app$locals$events$log <- list()
  # The array limits are part of the request contract; a test may lift them.
  body_problems <- function(req, body, path) {
    openapi <- req$app$locals$openapi
    if (isTRUE(req$app$locals$world$mode$lift_limits)) {
      strip <- function(x) {
        if (!is.list(x)) return(x)
        x$maxItems <- NULL
        lapply(x, strip)
      }
      openapi <- strip(openapi)
    }
    request_body_problems(body, path, "post", openapi)
  }
  # What was submitted to a Job endpoint, for tests of the request itself (GET /_fake/bodies).
  received <- function(req, endpoint, body) {
    assign(paste0("b", length(ls(req$app$locals$bodies))), list(endpoint = endpoint, body = body), envir = req$app$locals$bodies)
  }
  log_event <- function(req, what, id) {
    log <- req$app$locals$events$log
    req$app$locals$events$log[[length(log) + 1]] <- list(event = what, job_id = id)
  }
  busy_refusal <- function(req, res, route) {
    mode <- req$app$locals$world$mode
    if (!identical(mode$busy_route, route)) return(FALSE)
    if (identical(mode$busy, "none") || as.integer(mode$busy_times) <= 0L) return(FALSE)
    req$app$locals$world$mode$busy_times <- as.integer(mode$busy_times) - 1L
    res$set_header("Retry-After", as.character(mode$busy_after))
    fail(req, res, mode$busy)
    TRUE
  }
  job_status_body <- function(job, mode) {
    n <- job$polls
    scenario <- job$scenario
    waiting <- identical(scenario, "queued_running")
    status <- if (isTRUE(job$cancelled)) "cancelled" else if (waiting && n <= 2) "queued" else if (waiting && n == 3) "running" else switch(scenario,
      never = "running", failed_request = , failed_temporary = , failed_leak = , failed_ld_refusal = "failed",
      cancelled = "cancelled", expired = "expired", bad_status = paste("weird", job$token), "succeeded")
    body <- list(job_id = job$id, status = status, endpoint = job$endpoint,
                 release_id = job$release_id, attempts = 1L,
                 queue_position = if (status == "queued") 4L - n else NULL,
                 poll_after_seconds = if (status %in% c("queued", "running")) job$poll_after else 0)
    if (status == "failed") {
      body$error <- switch(scenario, failed_leak = paste("worker rejected the query for", job$token),
                           "worker rejected the query")
      body$error_kind <- switch(scenario, failed_temporary = "temporary",
                                failed_leak = paste("request", job$token), "request")
      if (identical(scenario, "failed_ld_refusal")) body[c("error", "error_detail")] <- fake_worker_refusal()
    }
    if (status == "succeeded" && !identical(scenario, "no_result")) {
      rows <- length(job$rows) + if (identical(scenario, "short_rows")) 1L else 0L
      body$result <- list(
        release_id = job$release_id,
        manifest = list(row_count = rows, page_count = max(1L, ceiling(length(job$rows) / job$page_rows)),
                        releases = job$releases),
        result_url = paste0("/api/jobs/", job$id, "/result"))
      if (!identical(scenario, "no_metadata")) body$result$metadata <- job$metadata
      if (identical(scenario, "total_too_big")) body$result$metadata$total <- 99L
      if (identical(scenario, "total_too_small")) body$result$metadata$total <- 1L
    }
    list(status = status, body = body)
  }
  # Create (or find, for a resubmission) the Job for `rows` and answer 202.
  submit_job <- function(req, res, endpoint, body, rows, metadata) {
    world <- req$app$locals$world
    releases <- lapply(body$releases, function(r) list(store_id = r$store_id, release_id = r$release_id))
    token <- sub("^Bearer ", "", req$get_header("Authorization") %||% "")
    key <- paste(endpoint, world$mode$job, world$mode$page_rows, world$mode$ld_y_changed,
                 as.character(jsonlite::toJSON(body, auto_unbox = TRUE)))
    # Long bodies (1,000 variants) can't be variable names: hash them.
    key <- paste0("k", rlang::hash(key))
    existing <- exists(key, envir = req$app$locals$job_keys, inherits = FALSE)
    if (existing) {
      job <- get(get(key, envir = req$app$locals$job_keys), envir = req$app$locals$jobs)
    } else {
      id <- paste(sample(c(0:9, letters[1:6]), 32, TRUE), collapse = "")
      id <- paste(substring(id, c(1, 9, 13, 17, 21), c(8, 12, 16, 20, 32)), collapse = "-")
      job <- list(id = id, polls = 0L, scenario = world$mode$job, rows = rows, releases = releases,
                  release_id = paste(vapply(releases, function(r) paste0(r$store_id, "/", r$release_id), ""),
                                     collapse = ","),
                  page_rows = as.integer(world$mode$page_rows),
                  poll_after = as.numeric(world$mode$poll_after_ms) / 1000, token = token,
                  metadata = metadata, endpoint = endpoint,
                  served = character(), times = numeric())
      assign(id, job, envir = req$app$locals$jobs)
      assign(key, id, envir = req$app$locals$job_keys)
    }
    log_event(req, "submit", job$id)
    ignored <- if (identical(job$scenario, "ignored")) list("observed_onyl", token) else list()
    res$set_status(202)$set_header("Retry-After", "1")$set_header("Location", paste0("/api/jobs/", job$id))
    res$set_header("X-OGDB-Cost-Estimate", "1")
    now <- if (existing) job_status_body(job)$body
    accepted <- list(job_id = job$id, status_url = paste0("/api/jobs/", job$id),
                     status = if (existing) now$status else "queued",
                     query_hash = "sha256:fake", request_fingerprint = "sha256:fake", existing = existing,
                     queue_position = NULL, poll_after_seconds = job$poll_after,
                     ignored_fields = ignored)
    # A kept failure is returned as is, with its error (main.py `accepted`, b1cd167).
    if (identical(now$status, "failed")) accepted <- c(accepted, now[intersect(c("error", "error_kind", "error_detail"), names(now))])
    res$send_json(accepted, auto_unbox = TRUE, null = "null", digits = I(17))
  }
  # In the parity world (fake_parity_world()), a golden Job's generated answer: its rows and
  # metadata as a Job, or the API's error, with the body the API builds (`detail` repeating it, as
  # fixtures/errors.json records). TRUE when it answered. Each Job route asks it first, before its
  # own checks, so a golden query is always answered from answers.json, its refusals included.
  parity_job <- function(req, res, endpoint, body) {
    world <- req$app$locals$world
    if (!isTRUE(world$mode$parity)) return(FALSE)
    key <- parity_key(endpoint, body)
    found <- world$parity[[key]]
    if (is.null(found)) {
      res$set_status(500)$set_type("text/plain")$send(paste("The parity fake has no generated answer for", key))
    } else if (!is.null(found$error)) {
      error <- found$error
      # 17 significant digits, as a Job's are (submit_job()), so a double (an LD resource's t_far)
      # reaches the client as the generator wrote it.
      res$set_status(error$status)$send_json(c(error$body, list(detail = error$body)), auto_unbox = TRUE,
                                             null = "null", digits = I(17))
    } else {
      submit_job(req, res, endpoint, body, found$rows, if (length(found$metadata) > 0) found$metadata)
    }
    TRUE
  }
  # Indexed Variant Subsets as compact column chunks (ogdb-api subsets.py, `_subset`). The parity
  # routes serve the generated reads of the bundled Store Releases. A release without the name is
  # refused at submission, with the API's own message and no invented field in its error body.
  subset_unavailable <- function(res, release, name, held) {
    message <- paste0(release$store_id, " holds no Indexed Variant Subset '", name, "'; it holds ",
                      if (length(held)) paste0("'", held, "'", collapse = ", ")
                      else "none (a Ragged Store Release holds none)")
    body <- list(error = "indexed_subset_unavailable", message = message)
    res$set_status(422L)$send_json(c(body, list(detail = body)), auto_unbox = TRUE, null = "null", digits = NA)
  }
  app$post("/api/variants/subset", function(req, res) {
    if (!authorised(req, res) || !needs_user(req, res)) return()
    world <- req$app$locals$world
    body <- req$json %||% list()
    received(req, "/api/variants/subset", body)
    if (parity_job(req, res, "/api/variants/subset", body)) return()
    problems <- body_problems(req, body, "/api/variants/subset")
    if (length(problems) > 0) return(fail(req, res, "invalid_request", problems = problems))
    release <- body$releases[[1]]
    key <- paste0(release$store_id, "/", release$release_id)
    held <- world$indexed_subsets[[key]] %||% character()
    if (!body$indexed_subset %in% held) return(subset_unavailable(res, release, body$indexed_subset, held))
    submit_job(req, res, "/api/variants/subset", body,
               world$subset_identities[[key]][[body$indexed_subset]] %||% list(), list())
  })
  app$post("/api/associations/analysis", function(req, res) {
    if (!authorised(req, res) || !needs_user(req, res)) return()
    world <- req$app$locals$world
    body <- req$json %||% list()
    received(req, "/api/associations/analysis", body)
    if (parity_job(req, res, "/api/associations/analysis", body)) return()
    problems <- body_problems(req, body, "/api/associations/analysis")
    if (length(problems) > 0) return(fail(req, res, "invalid_request", problems = problems))
    if (length(body$analyses) != 1L) {
      return(fail(req, res, "invalid_query", edit = function(b) {
        b$message <- b$detail$message <- "indexed_subset reads one Analysis: name exactly one"
        b
      }))
    }
    release <- body$releases[[1]]
    key <- paste0(release$store_id, "/", release$release_id)
    held <- world$indexed_subsets[[key]] %||% character()
    if (!body$indexed_subset %in% held) return(subset_unavailable(res, release, body$indexed_subset, held))
    id <- body$analyses[[1]]
    submit_job(req, res, "/api/associations/analysis", body,
               world$subset_statistics[[key]][[id]][[body$indexed_subset]] %||% list(), list())
  })
  # A GWAS Store's Rho Matrix (ogdb-api `_check_rho`, `_rho`): one row per Analysis (`analysis_id`, `rho` and
  # `n_null` over every column, the columns being `metadata$analyses`), or the sub-matrix of `analyses`. A Store
  # Release with none is refused, 422 `rho_unavailable`.
  app$post("/api/rho", function(req, res) {
    if (!authorised(req, res) || !needs_user(req, res)) return()
    if (busy_refusal(req, res, "submit")) return()
    world <- req$app$locals$world
    body <- req$json %||% list()
    received(req, "/api/rho", body)
    if (parity_job(req, res, "/api/rho", body)) return()
    problems <- body_problems(req, body, "/api/rho")
    if (length(problems) > 0) return(fail(req, res, "invalid_request", problems = problems))
    release <- body$releases[[1]]
    # The release is selected first (an unserved one is `release_not_found`), then checked for a Rho Matrix.
    served <- vapply(served_releases(world), function(r) paste0(r$store_id, "/", r$release_id), "")
    name <- paste0(release$store_id, "/", release$release_id)
    if (!name %in% served) {
      # registry.py: `unknown release: <store_id>/<release_id>`, of the release asked for.
      return(fail(req, res, "release_not_found", edit = function(b) {
        b$message <- b$detail$message <- paste0("unknown release: ", name)
        b
      }))
    }
    held <- world$rho[[name]]
    if (is.null(held)) {
      message <- paste0(release$store_id, " holds no Rho Matrix. One is estimated from a Dense grid (a Dense Store, ",
                        "or a Hybrid's Dense Component), and this ragged Store Release carries none")
      return(fail(req, res, "rho_unavailable", edit = function(b) {
        b$message <- b$detail$message <- message
        b
      }))
    }
    # The whole matrix: og_rho() never names Analyses. Each row's `rho` and `n_null` are arrays, even for one Analysis.
    rows <- lapply(seq_along(held$ids), function(i) {
      list(analysis_id = held$ids[[i]], n_null = as.list(held$n_null[i, ]), rho = as.list(fake_float32_double(held$rho[i, ])),
           release_id = release$release_id, store_id = release$store_id)
    })
    submit_job(req, res, "/api/rho", body, rows,
               list(analyses = as.list(held$ids), n_analyses = length(held$ids), settings = held$settings))
  })
  app$post("/api/tophits", function(req, res) {
    if (!authorised(req, res) || !needs_user(req, res)) return()
    if (busy_refusal(req, res, "submit")) return()
    world <- req$app$locals$world
    body <- req$json %||% list()
    received(req, "/api/tophits", body)
    if (parity_job(req, res, "/api/tophits", body)) return()
    problems <- body_problems(req, body, "/api/tophits")
    if (length(problems) > 0) return(fail(req, res, "invalid_request", problems = problems))
    threshold <- body$threshold %||% 5e-8
    # Each Store Release's tiers are checked when the Job is submitted (query_operations.py:101-112):
    # none at or above the threshold is refused, naming the first such release's GWAS Store.
    if (!any(fake_top_hit_tiers >= threshold)) {
      store <- body$releases[[1]]$store_id %||% "configured"
      message <- paste0("threshold must be at most ", formatC(max(fake_top_hit_tiers), format = "g"),
                        ", the loosest p-value the Top-Hit Index of ", store, " holds")
      return(fail(req, res, "unsupported_threshold", edit = function(b) {
        b$message <- b$detail$message <- message
        b$indexed_thresholds <- b$detail$indexed_thresholds <- as.list(fake_top_hit_tiers)
        b
      }))
    }
    limit <- body$limit %||% 1000L
    ids <- unlist(body$analyses)
    tier_of <- stats::setNames(lapply(ids, function(id) {
      hits <- world$tophits[[id]] %||% list()
      if (isTRUE(world$mode$overlap_release) && identical(id, "OGS-00011:GCST003116")) {
        hits <- c(hits, fake_overlap_hits(hits))
      }
      if (!is.null(body$releases)) {
        wanted <- vapply(body$releases, function(r) paste0(r$store_id, "/", r$release_id), "")
        hits <- Filter(function(h) paste0(h$store_id, "/", h$release_id) %in% wanted, hits)
      }
      hits <- Filter(function(h) h$association_status == "observed" || !isTRUE(body$observed_only), hits)
      fake_api_order(hits, strongest = TRUE)
    }), ids)
    hits_of <- lapply(tier_of, function(hits) Filter(function(h) fake_clears(h, threshold), hits))
    # Stored Clumps answer per Analysis where the full recorded configuration matches; every other
    # Analysis is clumped on the fly in the same Job (stored_clumps.py `answers`, main.py `clump_plan`).
    clump <- body$clump
    if (!is.null(clump)) {
      if (length(ids) == 0) return(fail(req, res, "invalid_request", problems = "clump needs analyses"))
      named <- NULL
      if (!is.null(clump$store) || !is.null(clump$ancestry)) {
        named <- ld_find(req, res, clump)
        if (is.null(named)) return()
      }
      catalogue <- c(world$analyses, if (isTRUE(world$mode$afr_analysis)) world$afr_analysis,
                     if (isTRUE(world$mode$long_window)) world$long_window)
      ancestry_of <- function(id) {
        found <- Filter(function(a) identical(a$id, id), catalogue)
        if (length(found) == 0) "" else found[[1]]$assigned_ancestry %||% ""
      }
      resource_of <- list()
      stored_of <- list()
      unserved <- list()
      for (id in unique(ids)) {
        stored <- fake_stored_answer(world, id, clump, threshold, named, hits_of[[id]], tier_of[[id]])
        if (!is.null(stored)) { stored_of[[id]] <- stored; next }
        if (!is.null(named)) { resource_of[[id]] <- named; next }
        ancestry <- ancestry_of(id)
        default <- Filter(function(s) isTRUE(s$ready) && isTRUE(s$default) && identical(s$ancestry, ancestry), ld_served(req))
        if (length(default) == 0) unserved[[id]] <- ancestry else resource_of[[id]] <- default[[1]]
      }
      if (length(unserved) > 0) {
        shown <- paste0(names(unserved), " (", ifelse(nzchar(unlist(unserved)), unlist(unserved), "Unassigned"), ")", collapse = ", ")
        message <- paste0(length(unserved), " analysis(es) need clumping on the fly but are Unassigned or of an ancestry with no served LD resource: ",
                          shown, ". LD never falls back to another ancestry: name a `store` or `ancestry` in `clump`, or leave `clump` out")
        return(api_detail(res, 422L, list(error = "ld_ancestry_unserved",
                                          analyses = lapply(names(unserved), function(id) list(analysis = id, ancestry = if (nzchar(unserved[[id]])) unserved[[id]] else "Unassigned")),
                                          message = message)))
      }
      window <- function(store, id) {
        hits <- hits_of[[id]]
        key <- if (length(hits)) paste0(hits[[1]]$store_id, "/", hits[[1]]$release_id) else ""
        wanted <- fake_wanted_window(world, key, threshold)
        clump$kb %||% fake_default_window_kb(store$far_bp, wanted)
      }
      for (id in names(resource_of)) {
        store <- resource_of[[id]]
        decision <- fake_judge_partner(clump$r2 %||% store$t_far, window(store, id), store$t_far, store$near_bp, store$far_bp,
                                       store$t_partner, store$store)
        if (!is.null(decision)) return(refuse_ld(res, decision$reason, decision$detail, store))
      }
      # ld_clump.py caps candidate hits, not returned leads, across the computed part of one Job.
      candidates <- sum(vapply(names(resource_of), function(id) length(hits_of[[id]]), 0L))
      cap <- as.integer(world$mode$clump_candidate_cap)
      if (candidates > cap) {
        return(fail(req, res, "request_too_large", edit = function(b) {
          b$message <- b$detail$message <- paste0("top hits to clump exceed ", cap,
                                                  ": lower threshold or select fewer analyses")
          b
        }))
      }
      counts <- list(hits = 0L, leads = 0L, absent = 0L, imputed = 0L, ambiguous = 0L, not_clumped = 0L)
      reports <- list()
    }
    rows <- list()
    truncated <- FALSE
    for (id in unique(ids)) {
      hits <- hits_of[[id]]
      if (!is.null(clump)) {
        stored <- stored_of[[id]]
        if (!is.null(stored)) {
          entry <- stored$entry
          leads <- lapply(entry$leads, function(lead) {
            hit <- Filter(function(h) identical(h$cpra, lead$cpra), hits)[[1]]
            c(hit, list(clump_size = lead$clump_size, clump_source = "stored"))
          })
          tally <- list(hits = entry$hits, leads = entry$leads_count, absent = entry$absent,
                        imputed = if (isTRUE(body$observed_only)) 0L else entry$imputed,
                        ambiguous = entry$ambiguous, not_clumped = entry$not_clumped)
          counts <- Map(`+`, counts, tally)
          reports[[id]] <- c(tally, list(source = "stored", r2 = stored$resource$r2,
                                         r2_by_chromosome = fake_stored_r2_by(stored$release, entry$ancestry),
                                         kb = stored$release$kb, ld_id = stored$resource$ld_id, label = stored$resource$label))
          hits <- leads
        } else {
          store <- resource_of[[id]]
          held <- Filter(function(h) fake_ld_holds(h$cpra, store), hits)
          cpras <- vapply(held, function(h) h$cpra, "")
          by_chromosome <- unlist(store$t_far_by_chromosome)
          clumped <- fake_clump(cpras, vapply(held, function(h) abs(h$z), 0), store, clump$r2 %||% by_chromosome, window(store, id))
          leads <- held[clumped$lead == cpras]
          leads <- lapply(leads, function(h) c(h, list(clump_size = sum(clumped$lead == h$cpra), clump_source = "computed")))
          tally <- list(hits = length(hits), leads = length(leads), absent = length(hits) - length(held), imputed = 0L,
                        ambiguous = 0L, not_clumped = 0L)
          counts <- Map(`+`, counts, tally)
          differ <- if (is.null(clump$r2)) as.list(by_chromosome[by_chromosome != store$t_far]) else list()
          reports[[id]] <- c(tally, list(source = "computed", r2 = clump$r2 %||% store$t_far,
                                         r2_by_chromosome = structure(differ, names = names(differ) %||% character()),
                                         kb = window(store, id), ld_id = store$ld_id, label = store$store))
          hits <- leads
        }
      }
      if (length(hits) > limit) truncated <- TRUE
      rows <- c(rows, utils::head(hits, limit))
    }
    # Computed and stored leads share the API's Store/Release/Analysis, strength, genome order.
    rows <- fake_api_order(rows, strongest = TRUE)
    metadata <- list(threshold = threshold, observed_only = isTRUE(body$observed_only),
                     total = length(rows), truncated = truncated)
    if (!is.null(clump)) {
      used <- unique(lapply(resource_of, function(s) s[c("ancestry", "store")]))
      sources <- unique(vapply(reports, `[[`, "", "source"))
      source <- if (length(sources) == 1) sources else "mixed"
      release_key_of <- function(id) {
        hits <- hits_of[[id]]
        if (length(hits)) paste0(hits[[1]]$store_id, "/", hits[[1]]$release_id) else ""
      }
      stored_metadata <- structure(list(), names = character())
      for (id in names(stored_of)) {
        stored <- stored_of[[id]]
        key <- release_key_of(id)
        fields <- c("configuration", "threshold", "kb", "ld_stores", "ld_stores_y", "ld_stores_mt")
        item <- stored$release[intersect(fields, names(stored$release))]
        tally <- stored$entry[c("hits", "absent", "ambiguous", "imputed", "not_clumped")]
        tally$leads <- stored$entry$leads_count
        if (is.null(stored_metadata[[key]])) {
          stored_metadata[[key]] <- c(item, tally)
        } else {
          for (name in names(tally)) stored_metadata[[key]][[name]] <- stored_metadata[[key]][[name]] + tally[[name]]
        }
      }
      configurations <- unname(lapply(names(resource_of), function(id) {
        store <- resource_of[[id]]
        list(name = store$panel, kind = store$kind, format_version = store$format_version,
             samples_sha256 = store$samples_sha256, r2 = clump$r2 %||% store$t_far, kb = window(store, id))
      }))
      kb_capped <- structure(list(), names = character())
      if (is.null(clump$kb)) {
        for (id in names(resource_of)) {
          store <- resource_of[[id]]
          key <- release_key_of(id)
          wanted <- fake_wanted_window(world, key, threshold)
          if (wanted * 1000 > store$far_bp) {
            capped <- kb_capped[[key]] %||% list()
            capped[[store$ancestry]] <- window(store, id)
            kb_capped[[key]] <- capped
          }
        }
      }
      metadata$clump <- c(list(source = source, r2 = clump$r2, kb = clump$kb,
                               kb_source = if (is.null(clump$kb)) "default" else "user"), counts,
                          list(kb_capped = kb_capped,
                               ld_stores = stats::setNames(lapply(used, `[[`, "store"), vapply(used, `[[`, "", "ancestry")),
                               configurations = unique(configurations), analyses = reports, stored = stored_metadata))
    }
    submit_job(req, res, "/api/tophits", body, rows, metadata)
  })
  # Variants in Analyses. `variants` are rsIDs or CPRAs, as the API takes them; an rsID stands for
  # every CPRA it names. Rows come in the API's order (fake_api_order()), each Association once.
  app$post("/api/associations", function(req, res) {
    if (!authorised(req, res) || !needs_user(req, res)) return()
    world <- req$app$locals$world
    body <- req$json %||% list()
    received(req, "/api/associations", body)
    if (parity_job(req, res, "/api/associations", body)) return()
    problems <- body_problems(req, body, "/api/associations")
    if (length(problems) > 0) return(fail(req, res, "invalid_request", problems = problems))
    # The real API also expands rsIDs. The fake does not, so a client that skips resolving them gets
    # no rows (and the tests that look at the submitted body see CPRAs only).
    cpras <- unlist(body$variants)
    rows <- list()
    for (id in unique(unlist(body$analyses %||% body$ids))) {
      hits <- Filter(function(h) h$cpra %in% cpras, world$associations[[id]] %||% list())
      # The API's own default is to leave Imputed Associations out.
      hits <- Filter(function(h) h$association_status == "observed" || !isTRUE(body$observed_only %||% TRUE), hits)
      rows <- c(rows, hits)
    }
    metadata <- fake_diagnostics(world, cpras, body$releases, as.integer(world$mode$diagnostics_cap))
    submit_job(req, res, "/api/associations", body, fake_distinct(fake_api_order(rows)), metadata)
  })
  # rsIDs to the variants they name, in each Store Release asked for; one row per CPRA, so a
  # multiallelic rsID gives several. An rsID no variant table holds gives no row.
  app$post("/api/variants/rsid", function(req, res) {
    if (!authorised(req, res) || !needs_user(req, res)) return()
    world <- req$app$locals$world
    body <- req$json %||% list()
    received(req, "/api/variants/rsid", body)
    if (parity_job(req, res, "/api/variants/rsid", body)) return()
    problems <- body_problems(req, body, "/api/variants/rsid")
    if (length(problems) > 0) return(fail(req, res, "invalid_request", problems = problems))
    wanted <- vapply(body$releases, function(r) paste0(r$store_id, "/", r$release_id), "")
    # `RsidBody` (schemas.py `check_rsids`, `_dbsnp_rsid`): rs and a number with no leading zero.
    if (any(!grepl("^rs[1-9][0-9]*$", unlist(body$rsids)))) {
      return(fail(req, res, "invalid_query", problems = "not an rsID"))
    }
    # A merged rsID is answered by its current rsID's variants, whose rows name the current rsID.
    asked <- unlist(body$rsids)
    asked <- c(asked, unlist(world$merged[intersect(asked, names(world$merged))]))
    rows <- Filter(function(v) v$rsid %in% asked &&
                     paste0(v$store_id, "/", v$release_id) %in% wanted, world$variants)
    metadata <- fake_diagnostics(world, unlist(body$rsids), body$releases, as.integer(world$mode$diagnostics_cap))
    submit_job(req, res, "/api/variants/rsid", body, rows, metadata)
  })

  # LD, as ogdb-api b1cd167 serves it (main.py `submit_ld`, ld_models.py, ld_operations.py):
  # `GET /api/ld/stores`, and Jobs that name one LD resource by `store` (its label or `OGL-` id) or by
  # `ancestry` (that ancestry's default), never both and never neither.
  ld_served <- function(req) {
    stores <- req$app$locals$world$ld_stores
    mode <- req$app$locals$world$mode
    if (isTRUE(mode$ld_no_default)) {
      stores <- lapply(stores, function(s) { if (s$ancestry == "EUR") s$default <- FALSE; s })
    }
    if (isTRUE(mode$ld_not_ready)) {
      # A resource that fails to open is listed by its label, not ready, with why (ld_registry.py `listing`).
      stores <- lapply(stores, function(s) {
        if (s$ancestry == "AMR") list(store = s$store, ready = FALSE, error = "still building") else s
      })
    }
    if (isTRUE(mode$ld_y_changed)) {
      stores <- lapply(stores, function(s) {
        if (s$ancestry == "AFR") s$held_haploid$Y$samples_sha256 <- "different-Y-samples"
        s
      })
    }
    stores
  }
  # An error answered as ogdb-api's HTTPException with a dict detail is: the detail at the top level
  # and again under `detail` (errors.py `error_body`).
  api_detail <- function(res, status, body) {
    res$set_status(status)$send_json(c(body, list(detail = body)), auto_unbox = TRUE, null = "null", digits = NA)
  }
  # The one resource `choice` names (ld_registry.py `LDRegistry.find`), or NULL once refused.
  ld_find <- function(req, res, choice) {
    store <- choice$store
    ancestry <- choice$ancestry
    if (is.null(store) == is.null(ancestry)) {
      fail(req, res, "invalid_query", edit = function(b) {
        b$message <- b$detail$message <- "name exactly one LD Store, by store or by ancestry"
        b
      })
      return(NULL)
    }
    served <- Filter(function(s) isTRUE(s$ready), ld_served(req))
    not_found <- function(message) {
      api_detail(res, 404L, list(error = "ld_store_not_found", message = message))
      NULL
    }
    if (!is.null(ancestry)) {
      mine <- Filter(function(s) identical(s$ancestry, ancestry), served)
      default <- Filter(function(s) isTRUE(s$default), mine)
      if (length(mine) > 1 && length(default) == 0) {
        names <- paste(vapply(mine, `[[`, "", "store"), collapse = ", ")
        fail(req, res, "invalid_query", edit = function(b) {
          b$message <- b$detail$message <- paste0("ancestry ", ancestry, " has several LD Stores and no default: name one by store (", names, ")")
          b
        })
        return(NULL)
      }
      if (length(default) == 0) return(not_found(paste0("no LD Store is served for ancestry ", ancestry)))
      return(default[[1]])
    }
    found <- Filter(function(s) identical(s$store, store) || (startsWith(store, "OGL-") && identical(s$ld_id, store)), served)
    if (length(found) == 0) return(not_found(paste0("no LD Store named ", store, " is served")))
    found[[1]]
  }
  # What every LD result and refusal carries of its resource (ld_registry.py `LDStoreInfo.facts`).
  ld_facts <- function(store) store[c("store", "ld_id", "kind", "ancestry", "t_far", "t_partner", "near_bp", "far_bp")]
  # A 422 `ld_refusal` (ld_models.py `_refused`), with the resource's facts.
  refuse_ld <- function(res, reason, message, store, ...) {
    api_detail(res, 422L, c(list(error = "ld_refusal", reason = reason, message = message), ld_facts(store), list(...)))
    TRUE
  }
  chromosome_of <- function(cpra) strsplit(cpra, ":", fixed = TRUE)[[1]][[1]]
  # The judgement before any read (ld_models.py `refusal`), with the window resolved: TRUE once refused.
  ld_refused <- function(res, endpoint, body, store) {
    held <- unlist(store$chromosomes)
    cpras <- unlist(body$variants)
    # coverage_refusal: none of the chromosomes named is held.
    if (length(cpras) > 0) {
      named <- unique(vapply(cpras, chromosome_of, ""))
      if (!any(named %in% held)) {
        return(refuse_ld(res, "chromosome_not_held", paste0(
          "LD resource ", store$store, " holds none of the chromosomes the request names (",
          paste(sort(named, method = "radix"), collapse = ", "), "); it holds ", paste(held, collapse = ", ")), store))
      }
    }
    if (!endpoint %in% c("/api/ld/proxies", "/api/ld/clump")) return(FALSE)
    # _partner_decision: an unset r2 is a clump's resource's t_far, and proxies' 0.8 (LDProxiesBody).
    if (endpoint == "/api/ld/proxies") body$r2 <- body$r2 %||% 0.8
    decision <- fake_judge_partner(body$r2 %||% store$t_far, body$kb, store$t_far, store$near_bp, store$far_bp,
                                   store$t_partner, store$store)
    if (!is.null(decision)) return(refuse_ld(res, decision$reason, decision$detail, store))
    # chromosome_refusal: Y and MT of a Genotype Store, at their own t_far.
    restricted <- intersect(sort(unique(vapply(cpras, chromosome_of, "")), method = "radix"), unlist(store$restricted_chromosomes))
    for (chromosome in restricted) {
      t_far <- fake_t_far_of(store, chromosome)
      decision <- fake_judge_partner(body$r2 %||% t_far, body$kb, t_far, store$near_bp, store$far_bp, store$t_partner,
                                     paste0(store$store, ", chromosome ", chromosome))
      if (!is.null(decision)) {
        return(refuse_ld(res, decision$reason, paste0("chromosome ", chromosome, ", read from its own sample mask: ", decision$detail),
                         utils::modifyList(store, list(t_far = t_far)), chromosome = chromosome))
      }
    }
    FALSE
  }
  # `chromosomes_not_held` beside `absent`, when some chromosomes named are held and some aren't.
  not_held <- function(cpras, store) {
    missing <- sort(setdiff(unique(vapply(cpras, chromosome_of, "")), unlist(store$chromosomes)), method = "radix")
    if (length(missing) > 0) list(chromosomes_not_held = as.list(missing))
  }
  app$get("/api/ld/stores", function(req, res) {
    if (!authorised(req, res) || !needs_user(req, res)) return()
    res$send_json(list(stores = ld_served(req)), auto_unbox = TRUE, null = "null", digits = NA)
  })
  ld_job <- function(req, res, endpoint, make_rows) {
    if (!authorised(req, res) || !needs_user(req, res)) return()
    if (busy_refusal(req, res, "submit")) return()
    body <- req$json %||% list()
    received(req, endpoint, body)
    if (parity_job(req, res, endpoint, body)) return()
    # Renamed in ogdb-api#244: a body that still sends `alids` is told so (ld_models.py:146-149,
    # errors.py ALIDS_RENAMED), before anything else is checked.
    if (!is.null(body$alids) && is.null(body$variants)) {
      return(fail(req, res, "invalid_query", edit = function(b) { b$message <- b$detail$message <- fake_alids_renamed; b }))
    }
    problems <- body_problems(req, body, endpoint)
    if (length(problems) > 0) return(fail(req, res, "invalid_request", problems = problems))
    cpras <- unlist(body$variants)
    limit <- c(`/api/ld/matrix` = 500L, `/api/ld/proxies` = 1000L, `/api/ld/reflookup` = 10000L)[endpoint]
    if (!is.na(limit) && length(cpras) > limit && !isTRUE(req$app$locals$world$mode$lift_limits)) {
      return(fail(req, res, "request_too_large", edit = function(b) {
        b$message <- b$detail$message <- paste0(sub("^/api/ld/", "", endpoint), " takes at most ", fake_py_int(limit),
                                                " variants; ", fake_py_int(length(cpras)),
                                                " were given; download the Store Release and query it locally instead")
        b
      }))
    }
    if (anyDuplicated(cpras)) {
      return(fail(req, res, "invalid_query", edit = function(b) {
        b$message <- b$detail$message <- paste0("variants: variants must be distinct CPRAs: ", cpras[anyDuplicated(cpras)],
                                                " is given more than once")
        b
      }))
    }
    store <- ld_find(req, res, body)
    if (is.null(store)) return()
    # with_window: a proxies or clump window left out is min(10,000 or 8,000 kb, far_bp), and says so.
    kb_source <- NULL
    if (endpoint %in% c("/api/ld/proxies", "/api/ld/clump")) {
      kb_source <- if (is.null(body$kb)) "default" else "user"
      body$kb <- body$kb %||% fake_default_window_kb(store$far_bp, if (endpoint == "/api/ld/clump") 8000 else 10000)
    }
    if (ld_refused(res, endpoint, body, store)) return()
    held <- cpras[vapply(cpras, fake_ld_holds, NA, store = store)]
    made <- make_rows(held, store, body)
    metadata <- c(ld_facts(store), list(chosen = if (is.null(body$store)) "ancestry_default" else "user",
                                        absent = as.list(setdiff(cpras, held))),
                  if (!is.null(kb_source)) list(kb = body$kb, kb_source = kb_source), made$metadata, not_held(cpras, store))
    # The real API reports the LD resource as the Store Release a Job read.
    read <- list(list(store_id = store$store, release_id = store$store))
    submit_job(req, res, endpoint, c(req$json, list(releases = read)), made$rows, metadata)
  }
  app$post("/api/ld/matrix", function(req, res) {
    ld_job(req, res, "/api/ld/matrix", function(held, store, body) {
      # `fill`, given, stands for every pair the resource doesn't hold (ogquery `matrix(fill = )`).
      fill <- body$fill
      rows <- lapply(held, function(a) {
        parts <- strsplit(a, ":", fixed = TRUE)[[1]]
        # ld_operations.py `matrix_rows`: the CPRA, its chromosome and position, REF and ALT, and r.
        list(cpra = a, chromosome = parts[[1]], position = as.integer(parts[[2]]), ref = parts[[3]], alt = parts[[4]],
             r = lapply(held, function(b) { r <- fake_ld_r(a, b, store); if (is.na(r)) fill else r }))
      })
      list(rows = rows, metadata = list(fill = fill, variants = length(held)))
    })
  })
  # Clumping a set of variants by their scores: every held variant's row, with its lead and r with it.
  # An unset r2 is each chromosome's own t_far (ld_operations.py `ld_clump`, `_clump_groups`).
  app$post("/api/ld/clump", function(req, res) {
    ld_job(req, res, "/api/ld/clump", function(held, store, body) {
      cpras <- unlist(body$variants)
      scores <- unlist(body$scores)[match(held, cpras)]
      named <- sort(intersect(unique(vapply(cpras, chromosome_of, "")), unlist(store$chromosomes)), method = "radix")
      by_chromosome <- stats::setNames(vapply(named, function(ch) fake_t_far_of(store, ch), 0), named)
      r2 <- body$r2 %||% by_chromosome
      clumped <- fake_clump(held, scores, store, r2, body$kb)
      rows <- lapply(seq_along(held), function(i) {
        parts <- strsplit(held[[i]], ":", fixed = TRUE)[[1]]
        list(cpra = held[[i]], chromosome = parts[[1]], position = as.integer(parts[[2]]), score = scores[[i]],
             lead = clumped$lead[[i]], r = clumped$r[[i]])
      })
      used <- unique(if (is.null(body$r2)) unname(by_chromosome[unique(vapply(held, chromosome_of, ""))]) else body$r2)
      list(rows = rows, metadata = c(list(r2 = if (length(used) == 1) used, r2_source = if (is.null(body$r2)) "default" else "user",
                                          window_bp = body$kb * 1000, leads = length(unique(clumped$lead)), variants = length(held)),
                                     if (is.null(body$r2)) list(r2_by_chromosome = as.list(by_chromosome))))
    })
  })
  # Proxies of a held variant: held variants 100 bp either side and 250 bp and 300 bp away, with r of
  # sign(offset) * (1 - |offset| / 2000) (0.95, 0.875, 0.85), kept at r^2 >= `r2` (default 0.8) within
  # `kb`, strongest first. Not the matrix's r: the fake only needs proxies a test can state by hand.
  app$post("/api/ld/proxies", function(req, res) {
    ld_job(req, res, "/api/ld/proxies", function(held, store, body) {
      r2 <- body$r2 %||% 0.8
      rows <- list()
      for (a in held) {
        parts <- strsplit(a, ":", fixed = TRUE)[[1]]
        for (offset in c(-100, 100, 250, -300)) {
          proxy <- paste(parts[[1]], format(as.numeric(parts[[2]]) + offset, scientific = FALSE), "A", "G", sep = ":")
          r <- sign(offset) * (1 - abs(offset) / 2000)
          if (!fake_ld_holds(proxy, store) || identical(a, proxy) || r^2 < r2 || abs(offset) > body$kb * 1000) next
          rows[[length(rows) + 1]] <- list(query = a, proxy = proxy, r = r, r2 = r^2, distance = abs(offset))
        }
      }
      list(rows = rows, metadata = list(r2 = r2, window_bp = body$kb * 1000, variants = length(held)))
    })
  })
  # Whether the LD resource holds each CPRA asked: one row each, in the order asked.
  app$post("/api/ld/reflookup", function(req, res) {
    ld_job(req, res, "/api/ld/reflookup", function(held, store, body) {
      list(rows = lapply(unlist(body$variants), function(a) list(cpra = a, present = a %in% held)),
           metadata = list(variants = length(held)))
    })
  })
  # One variant across Analyses (`variant` is a CPRA: opengwasr resolves rsIDs itself). The rows are
  # the variant's Associations in the Analyses of the Store Releases asked for (or of `analyses`) at
  # p <= `threshold` (fake_clears()), at most `limit`, in the API's order; `total` counts those that
  # pass.
  app$post("/api/phewas", function(req, res) {
    if (!authorised(req, res) || !needs_user(req, res)) return()
    world <- req$app$locals$world
    body <- req$json %||% list()
    received(req, "/api/phewas", body)
    if (parity_job(req, res, "/api/phewas", body)) return()
    problems <- body_problems(req, body, "/api/phewas")
    if (length(problems) > 0) return(fail(req, res, "invalid_request", problems = problems))
    threshold <- body$threshold %||% 1e-8
    limit <- body$limit %||% 1000L
    held <- world$associations[unique(unlist(body$analyses)) %||% names(world$associations)]
    # Store Release by Store Release (query_operations.py:155-172): its Associations of the variant
    # at the threshold, counted into `total`, its first `limit` kept; then all of them in the API's
    # order, cut to `limit`.
    total <- 0L
    rows <- list()
    for (release in body$releases) {
      found <- list()
      for (id in names(held)) {
        found <- c(found, Filter(function(h) {
          h$cpra == body$variant && identical(h$store_id, release$store_id) && identical(h$release_id, release$release_id) &&
            fake_clears(h, threshold) && (h$association_status == "observed" || !isTRUE(body$observed_only %||% TRUE))
        }, held[[id]]))
      }
      total <- total + length(found)
      rows <- c(rows, utils::head(found, limit))
    }
    rows <- utils::head(fake_api_order(rows), limit)
    submit_job(req, res, "/api/phewas", body, rows,
               c(list(variant = body$variant, threshold = threshold, observed_only = isTRUE(body$observed_only %||% TRUE),
                      total = total, returned = length(rows), truncated = total > length(rows)),
                 fake_diagnostics(world, body$variant, body$releases, as.integer(world$mode$diagnostics_cap))))
  })
  # Every Association in a window of one chromosome, in the Analyses asked for, in the API's order. A
  # chromosome other than 1-22, X, Y or MT, and a window over 10 Mb, are refused as the API refuses
  # them (the window unless limits are lifted).
  app$post("/api/associations/range", function(req, res) {
    if (!authorised(req, res) || !needs_user(req, res)) return()
    world <- req$app$locals$world
    body <- req$json %||% list()
    received(req, "/api/associations/range", body)
    if (parity_job(req, res, "/api/associations/range", body)) return()
    problems <- body_problems(req, body, "/api/associations/range")
    if (length(problems) > 0) return(fail(req, res, "invalid_request", problems = problems))
    # The chromosome is checked with the body, before anything else: refused as a malformed request.
    if (!fake_primary_chromosome(body$chromosome)) {
      return(fail(req, res, "invalid_request", problems = "chromosome is not one of 1-22, X, Y or MT"))
    }
    if (!isTRUE(world$mode$lift_limits) && body$end - body$start + 1 > 1e7) return(fail(req, res, "request_too_large"))
    rows <- list()
    for (id in unique(unlist(body$analyses %||% body$ids))) {
      hits <- Filter(function(h) h$chromosome == body$chromosome && h$position >= body$start && h$position <= body$end &&
                       (h$association_status == "observed" || !isTRUE(body$observed_only %||% TRUE)),
                     c(world$associations[[id]], world$ranges[[id]]))
      rows <- c(rows, hits)
    }
    submit_job(req, res, "/api/associations/range", body, fake_distinct(fake_api_order(rows)), NULL)
  })
  # Positions (`chromosome:position`, a `chr` prefix optional) to the variants there, in each Store
  # Release asked for: one row per CPRA, so a position holding two alleles gives several.
  app$post("/api/variants/chrpos", function(req, res) {
    if (!authorised(req, res) || !needs_user(req, res)) return()
    world <- req$app$locals$world
    body <- req$json %||% list()
    received(req, "/api/variants/chrpos", body)
    if (parity_job(req, res, "/api/variants/chrpos", body)) return()
    problems <- body_problems(req, body, "/api/variants/chrpos")
    if (length(problems) > 0) return(fail(req, res, "invalid_request", problems = problems))
    wanted <- vapply(body$releases, function(r) paste0(r$store_id, "/", r$release_id), "")
    # A lowercase `chr` is dropped, as the API's endpoint drops it (query_operations.py `run_operation`).
    positions <- sub("^chr", "", unlist(body$positions))
    rows <- Filter(function(v) paste0(v$chromosome, ":", v$position) %in% positions &&
                     paste0(v$store_id, "/", v$release_id) %in% wanted, world$variants)
    submit_job(req, res, "/api/variants/chrpos", body, rows, NULL)
  })
  app$get("/api/jobs/:id", function(req, res) {
    if (!authorised(req, res) || !needs_user(req, res)) return()
    if (busy_refusal(req, res, "status")) return()
    # A look at Job `refuse-<code>` is answered with that error code's real body.
    if (startsWith(req$params$id, "refuse-")) return(fail(req, res, sub("^refuse-", "", req$params$id)))
    env <- req$app$locals$jobs
    if (!exists(req$params$id, envir = env, inherits = FALSE)) return(fail(req, res, "not_found"))
    arrived <- as.numeric(Sys.time())
    job <- get(req$params$id, envir = env)
    job$polls <- job$polls + 1L
    out <- job_status_body(job, req$app$locals$world$mode)
    if (identical(out$status, "succeeded")) log_event(req, "done", job$id)
    job$served <- c(job$served, out$status)
    job$times <- c(job$times, arrived)
    assign(job$id, job, envir = env)
    delay <- as.numeric(req$app$locals$world$mode$delay_ms) / 1000
    if (delay > 0) Sys.sleep(delay)
    # Exact doubles, as json.dumps() sends them: the metadata carries an LD resource's thresholds.
    res$send_json(out$body, auto_unbox = TRUE, null = "null", digits = I(17))
  })
  app$delete("/api/jobs/:id", function(req, res) {
    if (!authorised(req, res) || !needs_user(req, res)) return()
    env <- req$app$locals$jobs
    if (!exists(req$params$id, envir = env, inherits = FALSE)) return(fail(req, res, "not_found"))
    job <- get(req$params$id, envir = env)
    # A finished Job is returned unchanged: one asked about at least once has finished (`normal`).
    if (identical(job$scenario, "normal") && job$polls > 0L) {
      return(res$send_json(job_status_body(job, NULL)$body, auto_unbox = TRUE, null = "null"))
    }
    job$cancelled <- TRUE
    log_event(req, "cancel", job$id)
    assign(job$id, job, envir = env)
    res$send_json(job_status_body(job, NULL)$body, auto_unbox = TRUE, null = "null")
  })
  app$get("/api/jobs/:id/result", function(req, res) {
    if (!authorised(req, res) || !needs_user(req, res)) return()
    if (busy_refusal(req, res, "result")) return()
    env <- req$app$locals$jobs
    if (!exists(req$params$id, envir = env, inherits = FALSE)) return(fail(req, res, "not_found"))
    job <- get(req$params$id, envir = env)
    delay <- as.numeric(req$app$locals$world$mode$delay_ms) / 1000
    if (delay > 0) Sys.sleep(delay)
    if (identical(job$scenario, "result_gone")) return(fail(req, res, "result_expired"))
    page <- as.integer(sub("^page:", "", req$query$cursor %||% "page:0"))
    first <- page * job$page_rows
    rows <- job$rows[seq_along(job$rows) > first & seq_along(job$rows) <= first + job$page_rows]
    final <- first + job$page_rows >= length(job$rows)
    # Every number so that it reads back as the double the API's json.dumps() sends: 17 significant
    # digits (`digits = NA` gives only 15, which loses the last digits; json.dumps writes the shortest
    # form that reads back, 0.1 where this writes 0.10000000000000001, the same double), and a whole
    # double with its decimal point (-9.0, which jsonlite reads as a double, not the integer -9).
    lines <- vapply(rows, function(r) as.character(jsonlite::toJSON(api_row(r), auto_unbox = TRUE, null = "null",
                                                                    digits = I(17), always_decimal = TRUE)), "")
    out <- list(page_index = page, row_count = length(rows), ndjson = paste(lines, collapse = "\n"),
                next_cursor = if (final) NULL else paste0("page:", page + 1L), final = final)
    if (identical(job$scenario, "no_ndjson")) out$ndjson <- NULL
    if (identical(job$scenario, "bad_ndjson")) out$ndjson <- paste("{not json", job$token)
    res$send_json(out, auto_unbox = TRUE, null = "null")
  })
  # When the fake answered each Job's status requests (seconds), for tests of the waiting.
  # The bodies submitted to Job endpoints, oldest first.
  app$get("/_fake/gwasinfo", function(req, res) {
    env <- req$app$locals$gwasinfo
    keys <- ls(env)
    keys <- keys[order(as.integer(sub("^g", "", keys)))]
    res$send_json(lapply(keys, function(k) get(k, envir = env)), auto_unbox = TRUE, null = "null")
  })
  app$get("/_fake/bodies", function(req, res) {
    env <- req$app$locals$bodies
    keys <- ls(env)
    keys <- keys[order(as.integer(sub("^b", "", keys)))]
    # 17 significant digits: a test reads back the very double each body carried.
    res$send_json(lapply(keys, function(k) get(k, envir = env)), auto_unbox = TRUE, null = "null", digits = I(17))
  })
  # Submissions, completions (a status look that found the Job succeeded), cancellations, in the order they happened.
  app$get("/_fake/events", function(req, res) {
    res$send_json(req$app$locals$events$log, auto_unbox = TRUE)
  })
  app$get("/_fake/jobs", function(req, res) {
    env <- req$app$locals$jobs
    times <- lapply(stats::setNames(nm = ls(env)), function(id) as.list(get(id, envir = env)$times))
    res$send_json(list(times = times), auto_unbox = TRUE)
  })
  app$get("/api/status", function(req, res) {
    delay <- as.numeric(req$app$locals$world$mode$delay_ms) / 1000
    if (delay > 0) Sys.sleep(delay)
    res$send_json(req$app$locals$world$status, auto_unbox = TRUE, null = "null")
  })
  app$get("/api/user", function(req, res) {
    if (!authorised(req, res)) return()
    user <- req$app$locals$world$user
    # Through the Gateway, the user it names, unless the client sent one of its own (which it never may).
    user$user <- paste0("user:", req$get_header("X-OGDB-User") %||% if (as_gateway(req)) "gateway-user" else "unknown")
    if (isTRUE(req$app$locals$world$mode$malformed)) return(res$set_type("application/json")$send("{not json"))
    res$send_json(user, auto_unbox = TRUE, null = "null")
  })
  app$get("/api/batches", function(req, res) {
    if (!authorised(req, res)) return()
    batches <- lapply(served_releases(req$app$locals$world), function(r) c(r, list(analysis_count = 0L)))
    res$send_json(list(batches = batches, not_served = list()), auto_unbox = TRUE, null = "null")
  })

  gwasinfo <- function(req, res) {
    if (!authorised(req, res) || !needs_user(req, res)) return()
    world <- req$app$locals$world
    body <- req$json %||% list()
    if (identical(toupper(req$method), "POST")) {
      # The ids asked for, for tests of which Analyses a query looked up (GET /_fake/gwasinfo).
      assign(paste0("g", length(ls(req$app$locals$gwasinfo))), body, envir = req$app$locals$gwasinfo)
      problems <- request_body_problems(body, "/api/gwasinfo", "post", req$app$locals$openapi)
      if (length(problems) > 0) return(fail(req, res, "invalid_request", problems = problems))
    }
    if (isTRUE(world$mode$malformed)) return(res$set_type("application/json")$send("{not json"))
    if (isTRUE(world$mode$no_analyses)) return(res$set_type("application/json")$send("{}"))
    if (isTRUE(world$mode$leak)) {
      token <- sub("^Bearer ", "", req$get_header("Authorization") %||% "")
      world$legacy[["ieu-a-2"]]$reason <- paste("OpenGWAS batch ieu-a is not held by any Store; asked by", token)
    }
    analyses <- c(world$analyses, if (isTRUE(world$mode$many_stores)) world$many_analyses,
                  if (isTRUE(world$mode$binary_sd)) world$binary_sd,
                  if (isTRUE(world$mode$afr_analysis)) world$afr_analysis,
                  if (isTRUE(world$mode$long_window)) world$long_window,
                  if (isTRUE(world$mode$overlap_release)) fake_overlap_analyses(world))
    ids <- unlist(body$id %||% body$ids)
    if (!is.null(body$releases)) {
      wanted <- vapply(body$releases, function(r) paste0(r$store_id, "/", r$release_id), "")
      served <- vapply(served_releases(world), function(r) paste0(r$store_id, "/", r$release_id), "")
      unknown <- setdiff(wanted, served)
      if (length(unknown) > 0) {
        return(fail(req, res, "release_not_found"))
      }
      analyses <- Filter(function(a) paste0(a$store_id, "/", a$release_id) %in% wanted, analyses)
    }
    release_id <- paste(vapply(served_releases(world), function(r) paste0(r$store_id, "/", r$release_id), ""),
                        collapse = ",")

    if (!is.null(ids)) {
      if (length(ids) > 1000) return(fail(req, res, "invalid_request"))
      found <- fake_lookup(world, analyses, unique(ids), release_id)
      return(res$send_json(text = fake_analyses_json(found, found$analyses)))
    }
    limit <- as.integer(body$limit %||% req$query$limit %||% 100)
    after <- body$after %||% req$query$after
    offset <- as.integer(body$offset %||% 0)
    all_ids <- vapply(analyses, function(a) a$id, "")
    mode <- world$mode$paging
    start <- if (!is.null(after)) match(after, all_ids, nomatch = 0L) else offset
    if (mode == "truncating" && start > 0) analyses <- list()
    page <- analyses[seq_along(analyses) > start]
    more <- length(page) > limit
    page <- utils::head(page, limit)
    # "cursor": next_after, as the real API. "offset": total only. "truncating": total only, and
    # offset is ignored (a broken API that can't be completed).
    next_after <- if (mode == "cursor" && more) page[[length(page)]]$id else NULL
    res$send_json(text = fake_analyses_json(
      list(release_id = release_id, catalog_version = "fake", offset = start, after = after,
           limit = limit, total = length(all_ids), analyses = NULL, next_after = next_after), page))
  }
  app$get("/api/gwasinfo", gwasinfo)
  app$post("/api/gwasinfo", gwasinfo)
  app
}

# The JSON text of `body`, whose `analyses` member is `rows` (a list of Analysis rows): byte for byte what
# `jsonlite::toJSON(body, auto_unbox = TRUE, null = "null", digits = I(17))` writes (17 significant digits, as
# the Job rows are, so a floor such as 0.05000000074505806 reaches the client as the same double the API's
# JSON carries; `digits = NA` keeps 15). Serialising a row is the
# slow part of answering a catalogue page, and the same rows are served again and again, so each row is
# serialised once (keyed by its content) and the page is assembled from the pieces. `body` has an
# `analyses` member, whose value is replaced.
fake_analyses_json <- local({
  cache <- new.env()
  function(body, rows) {
    pieces <- vapply(rows, function(row) {
      key <- rlang::hash(row)
      cache[[key]] %||% (cache[[key]] <- unclass(jsonlite::toJSON(row, auto_unbox = TRUE, null = "null", digits = I(17))))
    }, "", USE.NAMES = FALSE)
    body["analyses"] <- list("@@analyses@@")
    text <- unclass(jsonlite::toJSON(body, auto_unbox = TRUE, null = "null", digits = I(17)))
    sub("\"@@analyses@@\"", paste0("[", paste(pieces, collapse = ","), "]"), text, fixed = TRUE)
  }
})

# POST /api/gwasinfo with `id`, as the real API answers it: one row per Analysis however many ids
# name it, legacy OpenGWAS ids resolved through `world$legacy`, retired and unknown ids listed.
fake_lookup <- function(world, analyses, ids, release_id) {
  row_ids <- vapply(analyses, function(a) a$id, "")
  row_analysis_ids <- vapply(analyses, function(a) a$analysis_id, "")
  found_rows <- integer()
  not_found <- character()
  retired <- list()
  opengwas <- list()
  retired_ids <- vapply(world$retired, function(r) r$id, "")
  for (id in ids) {
    if (id %in% retired_ids) {
      retired[[length(retired) + 1]] <- world$retired[[match(id, retired_ids)]]
      next
    }
    legacy <- world$legacy[[id]]
    if (!is.null(legacy)) {
      entry <- c(list(id = id, batch = sub("^([a-z]+-[a-z]+)-.*", "\\1", id)),
                 list(catalog_ids = legacy$catalog_ids %||% list()), legacy["match"], legacy["reason"])
      opengwas[[length(opengwas) + 1]] <- entry[lengths(entry) > 0 | names(entry) == "catalog_ids"]
      hits <- which(row_ids %in% unlist(legacy$catalog_ids))
    } else if (grepl(":", id, fixed = TRUE)) {
      hits <- which(row_ids == id)
    } else {
      hits <- which(row_analysis_ids == id)
    }
    if (length(hits) == 0) not_found <- c(not_found, id)
    found_rows <- c(found_rows, hits)
  }
  rows <- analyses[unique(found_rows)]
  out <- list(release_id = release_id, requested = length(ids), total = length(rows), analyses = rows,
              not_found = as.list(not_found), catalog_version = "fake", retired = retired)
  if (length(opengwas) > 0) out$opengwas <- opengwas
  out
}

