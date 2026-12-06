# run_rank.R -- build a GSEA .rnk file from an expression matrix.
#
#   Rscript R/run_rank.R --expr <file> --metadata <file> \
#     --group-col condition --contrast Treated --reference Control \
#     --out <file.rnk> [options]
#
# Options:
#   --expr <file>        genes x samples; header; first column = gene id.
#   --metadata <file>    one row per sample.
#   --id-col <name>      metadata column matching the expression colnames.
#                        Default "sample_id".
#   --group-col <name>   metadata column holding the group assignment.
#   --contrast <value>   group value forming the numerator.
#   --reference <value>  group value forming the denominator.
#   --out <file>         output .rnk
#
#   --min-value <x>      a gene must reach this to be kept. Default 1.
#   --min-samples <n>    ... in at least this many samples. Default 2.
#                        Set --min-samples 0 to skip filtering, which will
#                        usually then be refused by the tie check -- see the
#                        README.
#   --already-log        the matrix is already on a log scale.
#   --pseudocount <x>    added before log2. Default 1.
#   --max-tie-fraction <f>  refuse if the largest tied block reaches this
#                        fraction of the list. Default 0.05.
#   --map <file>         two-column id map, to collapse onto a second
#                        identifier (e.g. Ensembl -> symbol).
#   --map-from <name>    map column matching the expression gene ids.
#   --map-to <name>      map column to collapse onto.
#   --strip-versions     strip ".N" suffixes from the expression gene ids
#                        before mapping.

suppressWarnings({
  .filearg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  .here <- if (length(.filearg)) {
    dirname(normalizePath(sub("^--file=", "", .filearg[1])))
  } else {
    getwd()
  }
})

source(file.path(.here, "rank_metric.R"))
source(file.path(.here, "rnk.R"))

arg_value <- function(args, flag, default = NULL) {
  i <- which(args == flag)
  if (!length(i)) return(default)
  if (length(i) > 1L) {
    stop("[run_rank] ", flag, " given more than once.", call. = FALSE)
  }
  if (i == length(args)) {
    stop("[run_rank] ", flag, " needs a value.", call. = FALSE)
  }
  args[i + 1L]
}

read_table_any <- function(path, what) {
  if (!file.exists(path)) {
    stop("[run_rank] ", what, " not found: ", path, call. = FALSE)
  }
  sep <- if (grepl("[.]csv$", path, ignore.case = TRUE)) "," else "\t"
  df <- utils::read.delim(path, sep = sep, header = TRUE, check.names = FALSE,
                          stringsAsFactors = FALSE, comment.char = "")
  if (!nrow(df)) {
    stop("[run_rank] ", what, " has no rows: ", path, call. = FALSE)
  }
  df
}

num_arg <- function(args, flag, default, min = -Inf, max = Inf) {
  v <- suppressWarnings(as.numeric(arg_value(args, flag, default)))
  if (is.na(v) || v < min || v > max) {
    stop("[run_rank] ", flag, " must be a number in [", min, ", ", max, "].",
         call. = FALSE)
  }
  v
}

main <- function(args = commandArgs(trailingOnly = TRUE)) {
  known <- c("--expr", "--metadata", "--id-col", "--group-col", "--contrast",
             "--reference", "--out", "--min-value", "--min-samples",
             "--already-log", "--pseudocount", "--max-tie-fraction",
             "--map", "--map-from", "--map-to", "--strip-versions",
             "--help", "-h")
  unknown <- setdiff(grep("^--", args, value = TRUE), known)
  if (length(unknown)) {
    stop("[run_rank] unknown option(s): ", paste(unknown, collapse = ", "),
         "\n  Known: ", paste(known, collapse = " "), call. = FALSE)
  }
  if (!length(args) || any(c("--help", "-h") %in% args)) {
    cat("Usage: Rscript R/run_rank.R --expr <f> --metadata <f>",
        "--group-col <n>\n",
        "       --contrast <v> --reference <v> --out <f.rnk>\n",
        "       [--id-col <n>] [--min-value <x>] [--min-samples <n>]\n",
        "       [--already-log] [--pseudocount <x>]",
        "[--max-tie-fraction <f>]\n",
        "       [--map <f> --map-from <n> --map-to <n>]",
        "[--strip-versions]\n")
    return(invisible(NULL))
  }

  required <- c("--expr", "--metadata", "--group-col", "--contrast",
                "--reference", "--out")
  for (nm in required) {
    if (is.null(arg_value(args, nm))) {
      stop("[run_rank] ", nm, " is required.", call. = FALSE)
    }
  }

  expr_path <- arg_value(args, "--expr")
  out_path <- arg_value(args, "--out")
  id_col <- arg_value(args, "--id-col", "sample_id")
  group_col <- arg_value(args, "--group-col")
  contrast_v <- arg_value(args, "--contrast")
  reference_v <- arg_value(args, "--reference")

  min_value <- num_arg(args, "--min-value", "1")
  min_samples <- num_arg(args, "--min-samples", "2", min = 0)
  pseudocount <- num_arg(args, "--pseudocount", "1", min = 0)
  max_tie <- num_arg(args, "--max-tie-fraction", "0.05", min = 0, max = 1)
  already_log <- "--already-log" %in% args

  df <- read_table_any(expr_path, "expression matrix")
  gene_col <- names(df)[1L]
  value_cols <- setdiff(names(df), gene_col)
  non_num <- value_cols[!vapply(df[value_cols], is.numeric, logical(1))]
  if (length(non_num)) {
    stop("[run_rank] these column(s) are not numeric: ",
         paste(non_num, collapse = ", "),
         "\n  The first column is taken as the gene id; every other column ",
         "must be a sample.", call. = FALSE)
  }
  mat <- as.matrix(df[value_cols])
  rownames(mat) <- as.character(df[[gene_col]])

  dup <- unique(rownames(mat)[duplicated(rownames(mat))])
  if (length(dup)) {
    stop("[run_rank] ", length(dup), " duplicated gene id(s) in the ",
         "expression matrix: ", paste(utils::head(dup, 5L), collapse = ", "),
         call. = FALSE)
  }

  meta <- read_table_any(arg_value(args, "--metadata"), "sample metadata")
  for (nm in c(id_col, group_col)) {
    if (!nm %in% names(meta)) {
      stop("[run_rank] metadata has no column \"", nm, "\". Present: ",
           paste(names(meta), collapse = ", "), call. = FALSE)
    }
  }
  ids <- trimws(as.character(meta[[id_col]]))
  groups <- trimws(as.character(meta[[group_col]]))

  present <- unique(groups)
  for (v in c(contrast_v, reference_v)) {
    if (!v %in% present) {
      stop("[run_rank] no sample has ", group_col, " == \"", v, "\".\n",
           "  Values present: ", paste(present, collapse = ", "),
           call. = FALSE)
    }
  }

  contrast <- ids[groups == contrast_v]
  reference <- ids[groups == reference_v]
  miss <- setdiff(c(contrast, reference), colnames(mat))
  if (length(miss)) {
    stop("[run_rank] metadata names sample(s) that are not columns of the ",
         "matrix: ", paste(miss, collapse = ", "), call. = FALSE)
  }

  # Filter before computing the metric, not after. A gene that is absent in
  # every sample has a fold change of exactly zero, and filtering those out
  # afterwards would already have let them set the scale of the list.
  if (min_samples >= 1) {
    mat <- filter_low_expression(mat[, c(contrast, reference), drop = FALSE],
                                 min_value = min_value,
                                 min_samples = as.integer(min_samples))
    attributes(mat) <- attributes(mat)[c("dim", "dimnames")]
  } else {
    message("[run_rank] --min-samples 0: no expression filter applied. ",
            "Unexpressed genes all share a fold change of exactly zero and ",
            "form one tied block, which write_rnk() will refuse.")
  }

  fc <- log_fold_change(mat, contrast, reference,
                        already_log = already_log,
                        pseudocount = pseudocount)
  fc <- stats::setNames(as.numeric(fc), rownames(mat))

  if (!is.null(arg_value(args, "--map"))) {
    for (nm in c("--map-from", "--map-to")) {
      if (is.null(arg_value(args, nm))) {
        stop("[run_rank] --map needs ", nm, " as well.", call. = FALSE)
      }
    }
    if ("--strip-versions" %in% args) {
      names(fc) <- strip_version(names(fc))
      d <- unique(names(fc)[duplicated(names(fc))])
      if (length(d)) {
        stop("[run_rank] stripping version suffixes made ", length(d),
             " gene id(s) duplicate: ",
             paste(utils::head(d, 5L), collapse = ", "),
             "\n  Two versioned ids collapsed onto one unversioned id.",
             call. = FALSE)
      }
    }
    map <- read_table_any(arg_value(args, "--map"), "id map")
    fc <- collapse_to_symbol(fc, map, arg_value(args, "--map-from"),
                             arg_value(args, "--map-to"))
    fc <- stats::setNames(as.numeric(fc), names(fc))
  }

  write_rnk(fc, out_path, max_tie_fraction = max_tie)
  cat("[run_rank] wrote ", out_path, " (", length(fc), " genes; ",
      contrast_v, " n=", length(contrast), " vs ", reference_v, " n=",
      length(reference), ")\n", sep = "")
  invisible(TRUE)
}

if (!interactive()) main()
