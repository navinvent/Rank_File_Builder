# rnk.R -- write and read GSEA .rnk files.
#
#   <gene>\t<score>
#
# No header, no version marker, descending by score. The file is the ordering
# and nothing else: GSEA walks it accumulating a running sum, so a block of
# genes sharing one score has no defined order and whatever order the file
# puts them in is read as signal.
#
# This file will not write such a block, and it will not disguise one.

# Report the tie structure of a score vector.
tie_report <- function(scores) {
  r <- rle(sort(unname(scores), decreasing = TRUE))
  blocks <- r$lengths[r$lengths > 1L]
  list(n = length(scores),
       n_distinct = length(unique(scores)),
       n_tied = sum(blocks),
       largest_block = if (length(blocks)) max(blocks) else 0L,
       largest_value = if (length(blocks)) {
         r$values[which.max(r$lengths)]
       } else NA_real_,
       n_blocks = length(blocks))
}

# Write a .rnk.
#
#   scores            named numeric vector. Names are gene identifiers.
#   max_tie_fraction  refuse if the LARGEST tied block is this fraction of
#                     the list or more. Default 0.05.
#
# There is no jitter option and no tie-breaking option. Adding a small random
# number to break ties produces a file whose middle is in arbitrary order,
# and seeding the generator makes that order reproducible without making it
# meaningful. Adding a secondary statistic derived from the same matrix does
# not break ties either -- rank() assigns every member of a tied block the
# same average rank, so the block survives intact and merely moves.
#
# The only honest fix for a large tied block is to remove the genes that
# create it, which for the usual case means filtering unexpressed genes
# before computing the metric. See filter_low_expression().
write_rnk <- function(scores, out_path, max_tie_fraction = 0.05,
                      label = basename(out_path)) {
  if (!grepl("\\.rnk$", out_path, ignore.case = TRUE)) {
    stop("[", label, "] output path must end in .rnk: ", out_path,
         call. = FALSE)
  }
  if (!is.numeric(scores)) {
    stop("[", label, "] scores must be numeric, not ", class(scores)[1L],
         ".", call. = FALSE)
  }
  genes <- names(scores)
  if (is.null(genes)) {
    stop("[", label, "] scores has no names. The .rnk format needs a gene ",
         "identifier per line and there is nothing to supply it.",
         call. = FALSE)
  }
  genes <- trimws(genes)

  if (!length(scores)) {
    stop("[", label, "] no scores given.", call. = FALSE)
  }
  bad <- !nzchar(genes) | is.na(genes)
  if (any(bad)) {
    stop("[", label, "] ", sum(bad), " gene name(s) are blank or NA.",
         call. = FALSE)
  }
  dup <- unique(genes[duplicated(genes)])
  if (length(dup)) {
    stop("[", label, "] ", length(dup), " duplicated gene name(s): ",
         paste(utils::head(dup, 5L), collapse = ", "),
         if (length(dup) > 5L) ", ..." else "",
         "\n  GSEA keeps the first occurrence and discards the rest without ",
         "a message. Collapse to one row per gene first -- see ",
         "collapse_to_symbol().", call. = FALSE)
  }
  if (any(grepl("[\t\r\n]", genes))) {
    stop("[", label, "] a gene name contains a tab or newline.",
         call. = FALSE)
  }
  if (!all(is.finite(scores))) {
    n <- sum(!is.finite(scores))
    stop("[", label, "] ", n, " score(s) are NA, NaN or infinite.\n",
         "  Inf usually comes from a log of zero -- add a pseudocount or ",
         "filter the gene. NaN usually comes from 0/0.\n",
         "  Affected: ", paste(utils::head(genes[!is.finite(scores)], 5L),
                               collapse = ", "), call. = FALSE)
  }

  tr <- tie_report(scores)
  frac <- tr$largest_block / tr$n

  if (frac >= max_tie_fraction) {
    stop("[", label, "] the largest tied block is ", tr$largest_block,
         " of ", tr$n, " genes (", round(100 * frac, 1), "%), at or above ",
         "the ", round(100 * max_tie_fraction, 1), "% limit.\n",
         "  Score shared by the block: ", signif(tr$largest_value, 6), "\n",
         "  Those genes have no defined order. GSEA will read them in ",
         "whatever order this file happens to put them in, and a block of ",
         "that size sits where the running sum is most sensitive.\n",
         "  This is what an unfiltered matrix looks like: genes with zero ",
         "counts everywhere all have a fold change of exactly zero.\n",
         "  Filter them before computing the metric -- ",
         "filter_low_expression() -- rather than breaking the tie. Adding ",
         "jitter reorders the block arbitrarily; adding a secondary rank ",
         "statistic moves the block without splitting it, because rank() ",
         "gives every tied value the same average rank.\n",
         "  Raise max_tie_fraction only if you can say why this many genes ",
         "legitimately share one score.", call. = FALSE)
  }
  if (tr$n_tied > 0L) {
    message("[", label, "] ", tr$n_tied, " gene(s) in ", tr$n_blocks,
            " tied block(s); largest ", tr$largest_block, " (",
            round(100 * frac, 2), "%)")
  }

  o <- order(scores, decreasing = TRUE)
  out_dir <- dirname(out_path)
  if (nzchar(out_dir) && !dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }
  con <- file(out_path, open = "wt")
  on.exit(close(con), add = TRUE)
  writeLines(paste(genes[o],
                   formatC(scores[o], digits = 6L, format = "g", width = 1L),
                   sep = "\t"), con)

  invisible(structure(out_path, n_genes = tr$n,
                      largest_tie = tr$largest_block))
}

read_rnk <- function(path, label = basename(path)) {
  if (!file.exists(path)) {
    stop("[", label, "] no such file: ", path, call. = FALSE)
  }
  lines <- readLines(path, warn = FALSE)
  lines <- lines[nzchar(trimws(lines))]
  if (!length(lines)) {
    stop("[", label, "] the file is empty.", call. = FALSE)
  }
  parts <- strsplit(lines, "\t", fixed = TRUE)
  w <- lengths(parts)
  if (any(w != 2L)) {
    i <- which(w != 2L)[1L]
    stop("[", label, "] line ", i, " has ", w[i],
         " field(s), not 2 (gene and score). A .rnk has no header.",
         call. = FALSE)
  }
  genes <- vapply(parts, `[`, character(1), 1L)
  vals <- suppressWarnings(as.numeric(vapply(parts, `[`, character(1), 2L)))
  if (anyNA(vals)) {
    i <- which(is.na(vals))[1L]
    stop("[", label, "] line ", i, " has a non-numeric score: ",
         parts[[i]][2L],
         if (i == 1L) " -- a .rnk must not have a header row." else "",
         call. = FALSE)
  }
  if (any(diff(vals) > 0)) {
    stop("[", label, "] the file is not sorted in descending score order ",
         "(first rise at line ", which(diff(vals) > 0)[1L] + 1L, ").",
         call. = FALSE)
  }
  stats::setNames(vals, genes)
}
