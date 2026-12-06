# rank_metric.R -- build a ranking statistic from an expression matrix.
#
# A GSEA .rnk is one gene and one number per line, sorted. The number is the
# whole analysis: GSEA walks the list and accumulates a running sum, so the
# ORDER is the input and nothing downstream can see how the order was
# produced. Two properties therefore matter more than they look:
#
#   - a large block of genes with the SAME score has no order, and whatever
#     order the file happens to put them in is read as real
#   - that block lands wherever its score falls, which for a block of
#     unexpressed genes is the middle of the list -- the region the running
#     sum is most sensitive to

# Drop genes that are not expressed enough to be ranked.
#
# This is not an optional pre-filter. A gene with zero counts in every
# sample has a log fold change of exactly zero, and thousands of such genes
# form one tied block in the centre of the ranked list. Filtering them is
# the only honest way to remove that block: see `write_rnk`, which refuses
# to write it.
#
#   min_value    a gene must reach this value ...
#   min_samples  ... in at least this many samples
filter_low_expression <- function(expr, min_value = 1, min_samples = 2L,
                                  label = "filter_low_expression",
                                  verbose = TRUE) {
  if (is.null(rownames(expr))) {
    stop("[", label, "] the matrix has no rownames.", call. = FALSE)
  }
  if (min_samples > ncol(expr)) {
    stop("[", label, "] min_samples (", min_samples, ") exceeds the number ",
         "of samples (", ncol(expr), ").", call. = FALSE)
  }
  keep <- rowSums(expr >= min_value, na.rm = TRUE) >= min_samples
  if (!any(keep)) {
    stop("[", label, "] no gene reaches ", min_value, " in ", min_samples,
         " or more samples. Check that the matrix holds counts or ",
         "normalised expression, not log values or fold changes.",
         call. = FALSE)
  }
  if (verbose) {
    message("[", label, "] kept ", sum(keep), " of ", nrow(expr),
            " genes (dropped ", sum(!keep), " below ", min_value, " in ",
            min_samples, "+ samples)")
  }
  structure(expr[keep, , drop = FALSE],
            n_dropped = sum(!keep), n_kept = sum(keep))
}

# Log2 fold change of one group against a reference group.
#
#   expr        matrix of counts or normalised expression, genes x samples
#   contrast    column names forming the numerator
#   reference   column names forming the denominator
#   already_log TRUE if `expr` is already on a log scale, in which case the
#               difference of means is taken instead of the log of the ratio
#   pseudocount added before logging when already_log is FALSE
log_fold_change <- function(expr, contrast, reference, already_log = FALSE,
                            pseudocount = 1, label = "log_fold_change") {
  cols <- colnames(expr)
  if (is.null(cols)) {
    stop("[", label, "] the matrix has no colnames.", call. = FALSE)
  }
  for (nm in list(c("contrast", contrast), c("reference", reference))) {
    miss <- setdiff(nm[-1L], cols)
    if (length(miss)) {
      stop("[", label, "] these ", nm[1L], " sample(s) are not columns of ",
           "the matrix: ", paste(miss, collapse = ", "),
           "\n  Columns present: ", paste(utils::head(cols, 10L),
                                          collapse = ", "),
           if (length(cols) > 10L) ", ..." else "", call. = FALSE)
    }
  }
  both <- intersect(contrast, reference)
  if (length(both)) {
    stop("[", label, "] sample(s) appear in BOTH groups: ",
         paste(both, collapse = ", "),
         "\n  A sample cannot be its own reference.", call. = FALSE)
  }
  if (!length(contrast) || !length(reference)) {
    stop("[", label, "] both groups need at least one sample (contrast: ",
         length(contrast), ", reference: ", length(reference), ").",
         call. = FALSE)
  }

  # Replication is not optional for a statistic, and a .rnk file does not
  # record how many samples went into it. Say so here, where it can still be
  # read, because nothing downstream will.
  if (length(contrast) < 2L || length(reference) < 2L) {
    warning("[", label, "] contrast has ", length(contrast),
            " sample(s) and reference has ", length(reference),
            ". With n = 1 the fold change is a single difference, not an ",
            "estimate: it carries no information about variability and ",
            "cannot be distinguished from technical noise. The .rnk format ",
            "has nowhere to record this, so it will not be visible ",
            "downstream.", call. = FALSE)
  }

  m <- if (already_log) expr else log2(expr + pseudocount)
  fc <- rowMeans(m[, contrast, drop = FALSE]) -
        rowMeans(m[, reference, drop = FALSE])

  if (anyNA(fc)) {
    stop("[", label, "] ", sum(is.na(fc)), " fold change(s) are NA. ",
         "Check for NA in the matrix.", call. = FALSE)
  }
  structure(fc, n_contrast = length(contrast), n_reference = length(reference))
}

# Collapse a gene-level matrix or score vector onto a second identifier,
# usually Ensembl ID to gene symbol.
#
# A naive left join here multiplies rows: one source id mapping to two target
# ids yields two rows, and a later group-by hides it. The multiplication is
# reported rather than absorbed.
collapse_to_symbol <- function(x, map, from_col, to_col, fun = mean,
                               label = "collapse_to_symbol",
                               verbose = TRUE) {
  is_vec <- is.null(dim(x))
  ids <- if (is_vec) names(x) else rownames(x)
  if (is.null(ids)) {
    stop("[", label, "] input has no names to map from.", call. = FALSE)
  }
  for (nm in c(from_col, to_col)) {
    if (!nm %in% names(map)) {
      stop("[", label, "] the map has no column \"", nm, "\". Present: ",
           paste(names(map), collapse = ", "), call. = FALSE)
    }
  }

  m <- unique(data.frame(from = trimws(as.character(map[[from_col]])),
                         to = trimws(as.character(map[[to_col]])),
                         stringsAsFactors = FALSE))
  m <- m[nzchar(m$from) & nzchar(m$to) & !is.na(m$from) & !is.na(m$to), ]

  multi <- table(m$from)
  multi <- names(multi)[multi > 1L]
  multi <- intersect(multi, ids)
  if (length(multi)) {
    stop("[", label, "] ", length(multi), " source id(s) map to more than ",
         "one target id: ", paste(utils::head(multi, 5L), collapse = ", "),
         if (length(multi) > 5L) ", ..." else "",
         "\n  Joining on these multiplies rows -- the same expression ",
         "values appear under two symbols and are then averaged into both, ",
         "which a group-by afterwards makes invisible.\n",
         "  Resolve the map to one target per source before collapsing.",
         call. = FALSE)
  }

  i <- match(ids, m$from)
  unmapped <- sum(is.na(i))
  if (unmapped == length(ids)) {
    stop("[", label, "] no id was found in the map.\n",
         "  Input ids look like: ",
         paste(utils::head(ids, 3L), collapse = ", "), "\n",
         "  Map \"", from_col, "\" values look like: ",
         paste(utils::head(m$from, 3L), collapse = ", "),
         "\n  Different namespaces, or versioned against unversioned ids.",
         call. = FALSE)
  }
  keep <- !is.na(i)
  target <- m$to[i[keep]]

  if (is_vec) {
    out <- vapply(split(unname(x[keep]), target), fun, numeric(1))
  } else {
    sub <- x[keep, , drop = FALSE]
    grp <- split(seq_len(nrow(sub)), target)
    out <- t(vapply(grp, function(rows) {
      apply(sub[rows, , drop = FALSE], 2L, fun)
    }, numeric(ncol(sub))))
    colnames(out) <- colnames(sub)
  }

  n_collapsed <- sum(keep) - length(unique(target))
  if (verbose) {
    message("[", label, "] ", sum(keep), " of ", length(ids),
            " id(s) mapped -> ", length(unique(target)), " target(s) (",
            n_collapsed, " collapsed, ", unmapped, " unmapped and dropped)")
  }
  structure(out, n_unmapped = unmapped, n_collapsed = n_collapsed)
}

# Strip Ensembl version suffixes (ENSG00000141510.16 -> ENSG00000141510).
strip_version <- function(ids) sub("\\.[0-9]+$", "", as.character(ids))
