# run_tests.R -- self-contained test suite for Rank_File_Builder.
#
#   Rscript tests/run_tests.R
#
# Exits non-zero on any failure, and on a mismatch between the number of
# tests that ran and the number declared.

EXPECTED <- 52L

.filearg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
HERE <- if (length(.filearg)) {
  dirname(normalizePath(sub("^--file=", "", .filearg[1])))
} else getwd()
ROOT <- normalizePath(file.path(HERE, ".."))

source(file.path(ROOT, "R", "rank_metric.R"))
source(file.path(ROOT, "R", "rnk.R"))

EX <- file.path(ROOT, "example")
for (f in c("counts.tsv", "sample_metadata.csv", "id_to_symbol.tsv")) {
  if (!file.exists(file.path(EX, f))) {
    cat("BROKEN: example input missing:", f, "\n"); quit(status = 1L)
  }
}

n_run <- 0L; n_fail <- 0L
check <- function(label, ok, detail = "") {
  n_run <<- n_run + 1L
  v <- if (isTRUE(ok)) "PASS" else if (isFALSE(ok)) "FAIL" else "BROKEN"
  if (!identical(v, "PASS")) n_fail <<- n_fail + 1L
  cat(sprintf("%-7s %s%s\n", v, label,
              if (nzchar(detail)) paste0("  [", detail, "]") else ""))
}
errs <- function(expr) tryCatch({ force(expr); NULL },
                                error = function(e) conditionMessage(e))
refuses <- function(expr, pattern) {
  m <- errs(expr)
  if (is.null(m)) return(FALSE)
  grepl(pattern, m, ignore.case = TRUE)
}
warns <- function(expr, pattern) {
  w <- character(0)
  withCallingHandlers(try(force(expr), silent = TRUE),
    warning = function(x) { w <<- c(w, conditionMessage(x))
                            invokeRestart("muffleWarning") })
  any(grepl(pattern, w, ignore.case = TRUE))
}

TMP <- file.path(tempdir(), "rnk_tests")
dir.create(TMP, showWarnings = FALSE, recursive = TRUE)
on.exit(unlink(TMP, recursive = TRUE), add = TRUE)
tf <- function(x) file.path(TMP, x)

# --- fixture -----------------------------------------------------------
df <- read.delim(file.path(EX, "counts.tsv"), check.names = FALSE,
                 stringsAsFactors = FALSE)
mat <- as.matrix(df[-1L]); rownames(mat) <- df[[1L]]
meta <- read.csv(file.path(EX, "sample_metadata.csv"),
                 stringsAsFactors = FALSE)
map <- read.delim(file.path(EX, "id_to_symbol.tsv"),
                  stringsAsFactors = FALSE)
CTRL <- meta$sample_id[meta$condition == "Control"]
TREAT <- meta$sample_id[meta$condition == "Treated"]

# The example must actually contain a zero block, or the headline tests
# below pass vacuously.
n_zero_block <- sum(rowSums(mat) == 0)
if (n_zero_block < 10L) {
  cat("BROKEN: the example has only", n_zero_block, "all-zero genes;\n",
      "        the tied-block tests cannot demonstrate anything.\n")
  quit(status = 1L)
}

cat("== filter_low_expression ==\n")

f1 <- suppressMessages(filter_low_expression(mat))
check("drops genes below the threshold",
      nrow(f1) == nrow(mat) - n_zero_block,
      paste(nrow(mat), "->", nrow(f1)))
check("reports how many it dropped",
      attr(f1, "n_dropped") == n_zero_block)
check("keeps every gene when the threshold is 0",
      nrow(suppressMessages(
        filter_low_expression(mat, min_value = 0, min_samples = 1L))) ==
        nrow(mat))
check("min_samples beyond the matrix width is refused",
      refuses(filter_low_expression(mat, min_samples = 99L), "exceeds"))
check("a threshold nothing can reach is refused, not returned empty",
      refuses(filter_low_expression(mat, min_value = 1e12), "no gene reaches"),
      "an empty matrix would propagate as a zero-row rank file")
check("a matrix without rownames is refused",
      refuses(filter_low_expression(unname(mat)), "rowname"))

cat("\n== log_fold_change ==\n")

fc <- log_fold_change(mat, TREAT, CTRL)
check("returns one value per gene", length(fc) == nrow(mat))
check("a gene raised in the contrast gets a positive value",
      fc[["ENSGSYN00001"]] > 1,
      paste("logFC =", round(fc[["ENSGSYN00001"]], 2)))
check("an all-zero gene gets EXACTLY zero",
      fc[["ENSGSYN00100"]] == 0,
      "which is the whole source of the tied block")
check("already_log takes a difference instead of logging again",
      {
        lm_ <- log2(mat + 1)
        a <- log_fold_change(lm_, TREAT, CTRL, already_log = TRUE)
        max(abs(a - fc)) < 1e-12
      })
check("a sample in both groups is refused",
      refuses(log_fold_change(mat, c(TREAT, CTRL[1]), CTRL), "BOTH groups"))
check("an unknown sample name is refused by name",
      refuses(log_fold_change(mat, "NOPE", CTRL), "NOPE"))
check("an empty group is refused",
      refuses(log_fold_change(mat, character(0), CTRL), "at least one"))
check("n = 1 in either group raises a warning, not silence",
      warns(log_fold_change(mat, TREAT[1], CTRL), "n = 1|single difference"),
      "the .rnk format has nowhere to record the sample count")
check("n >= 2 in both groups does not warn",
      !warns(log_fold_change(mat, TREAT, CTRL), "n = 1"))
check("records the group sizes it used",
      attr(fc, "n_contrast") == 3L && attr(fc, "n_reference") == 3L)

cat("\n== the tied block: what write_rnk refuses ==\n")

tr <- tie_report(fc)
check("the unfiltered metric contains one large tied block",
      tr$largest_block == n_zero_block,
      paste(tr$largest_block, "of", tr$n, "genes share score",
            signif(tr$largest_value, 3)))

check("writing it is REFUSED with the block size named",
      refuses(write_rnk(fc, tf("x.rnk")), "largest tied block"))
check("the filtered metric writes without complaint",
      {
        fcf <- log_fold_change(f1, TREAT, CTRL)
        is.null(errs(suppressMessages(write_rnk(fcf, tf("good.rnk")))))
      })

# Show that the two tie-breaking strategies the source notebook used do not
# work, rather than merely asserting it.
cat("\n-- why secondary rank statistics do not break the tie --\n")
#   The source notebook built a per-SAMPLE fold-change matrix against one
#   reference column, then used rowMeans and rowVar of that matrix as
#   tie-breakers for a logFC taken from the same matrix. Reproduce that
#   shape, not a simplification of it, or the correlation below is an
#   artefact of the test rather than of the method.
fc_mat <- log2(mat + 1) - rowMeans(log2(mat[, CTRL, drop = FALSE] + 1))
mean_fc <- rowMeans(fc_mat)
var_fc <- apply(fc_mat, 1L, var)
scored <- fc +
  (rank(mean_fc) / length(mean_fc)) * 1e-3 +
  (rank(var_fc) / length(var_fc)) * 1e-3
check("rank() gives every member of a tied block the SAME average rank",
      length(unique(rank(mean_fc)[rowSums(mat) == 0])) == 1L)
check("so the block survives both tie-breakers intact",
      tie_report(scored)$largest_block == n_zero_block,
      paste("block still", tie_report(scored)$largest_block, "genes"))
check("and writing the tie-broken score is still refused",
      refuses(write_rnk(scored, tf("x.rnk")), "largest tied block"))
# With balanced groups and the reference being the reference group's own
# mean, the reference columns' deviations sum to exactly zero, so
# rowMeans(fc_mat) is logFC * n_contrast/n_total -- a scalar multiple of the
# primary signal, r = 1 exactly. Unbalanced groups or a single reference
# column give a lower r (the shape this was taken from gave 0.758), but
# never an independent statistic: every column of fc_mat is built from the
# same reference, so they all carry the signal being ranked.
check("the secondary statistic is CORRELATED with the primary signal",
      abs(cor(mean_fc, fc)) > 0.5,
      paste("r =", round(cor(mean_fc, fc), 3),
            "-- with balanced groups it is exactly logFC/2,",
            "so it cannot break a tie in logFC"))

cat("\n-- and why jitter is not a fix --\n")
set.seed(1)
jittered <- fc + rnorm(length(fc), 0, 1e-6)
check("jitter does make the tie check pass",
      is.null(errs(suppressMessages(write_rnk(jittered, tf("j.rnk"))))),
      "which is why it is not offered")
check("but a different seed gives a different order for the same data",
      {
        set.seed(1); a <- names(sort(fc + rnorm(length(fc), 0, 1e-6),
                                     decreasing = TRUE))
        set.seed(2); b <- names(sort(fc + rnorm(length(fc), 0, 1e-6),
                                     decreasing = TRUE))
        !identical(a, b)
      },
      "the middle of the list is an artefact of the seed")
check("write_rnk has no jitter or tie-break argument",
      !any(c("jitter", "tie_break", "seed") %in% names(formals(write_rnk))),
      paste("args:", paste(names(formals(write_rnk)), collapse = ", ")))

cat("\n== write_rnk / read_rnk ==\n")

fcf <- log_fold_change(f1, TREAT, CTRL)
p <- tf("good.rnk")
suppressMessages(write_rnk(fcf, p))
back <- read_rnk(p)

check("round-trips every gene", length(back) == length(fcf))
check("round-trips values to the written precision",
      max(abs(back[names(fcf)] - fcf)) < 1e-5)
check("is written in descending score order", all(diff(back) <= 0))
check("has exactly two tab-separated fields per line",
      all(lengths(strsplit(readLines(p), "\t", fixed = TRUE)) == 2L))
check("has no header row",
      !grepl("gene|score|name", readLines(p, n = 1L), ignore.case = TRUE))
check("writes no leading whitespace in the score field",
      !any(grepl("\t[[:space:]]", readLines(p))))

check("an unnamed score vector is refused",
      refuses(write_rnk(unname(fcf), tf("x.rnk")), "no names"))
check("a duplicated gene name is refused",
      {
        d <- fcf; names(d)[2] <- names(d)[1]
        refuses(write_rnk(d, tf("x.rnk")), "duplicated")
      },
      "GSEA keeps the first occurrence and discards the rest silently")
check("NA in the scores is refused",
      { d <- fcf; d[1] <- NA; refuses(write_rnk(d, tf("x.rnk")), "NA") })
check("Inf in the scores is refused, with the cause named",
      { d <- fcf; d[1] <- Inf
        refuses(write_rnk(d, tf("x.rnk")), "log of zero|infinite") })
check("a blank gene name is refused",
      { d <- fcf; names(d)[1] <- ""
        refuses(write_rnk(d, tf("x.rnk")), "blank or NA") })
check("a path not ending in .rnk is refused",
      refuses(write_rnk(fcf, tf("x.txt")), "[.]rnk"))
check("a character score vector is refused",
      refuses(write_rnk(setNames(c("a","b"), c("g1","g2")), tf("x.rnk")),
              "numeric"))

check("a file with a header row is refused on read",
      {
        writeLines(c("gene\tscore", "G1\t2", "G2\t1"), tf("hdr.rnk"))
        refuses(read_rnk(tf("hdr.rnk")), "header")
      })
check("an ascending file is refused on read",
      {
        writeLines(c("G1\t1", "G2\t2"), tf("asc.rnk"))
        refuses(read_rnk(tf("asc.rnk")), "descending")
      })
check("a three-field line is refused with its line number",
      {
        writeLines(c("G1\t2", "G2\t1\textra"), tf("wide.rnk"))
        refuses(read_rnk(tf("wide.rnk")), "line 2")
      })
check("an empty file is refused",
      { writeLines(character(0), tf("e.rnk"))
        refuses(read_rnk(tf("e.rnk")), "empty") })

cat("\n== collapse_to_symbol ==\n")

sym <- suppressMessages(collapse_to_symbol(fcf, map, "gene_id", "symbol"))
check("maps onto the target identifier",
      all(grepl("^SYN", names(sym))))
check("one source id per target leaves the count unchanged",
      length(sym) == length(fcf), paste(length(fcf), "->", length(sym)))
check("a source id mapping to TWO targets is refused, not absorbed",
      {
        m2 <- rbind(map, data.frame(gene_id = map$gene_id[1],
                                    symbol = "ALIAS"))
        refuses(collapse_to_symbol(fcf, m2, "gene_id", "symbol"),
                "more than one target")
      },
      "a left join here multiplies rows and a later group-by hides it")
check("genes mapping to the SAME target are collapsed, and counted",
      {
        m3 <- map
        m3$symbol[m3$gene_id == names(fcf)[2]] <- m3$symbol[
          m3$gene_id == names(fcf)[1]]
        r <- suppressMessages(collapse_to_symbol(fcf, m3, "gene_id",
                                                 "symbol"))
        attr(r, "n_collapsed") == 1L && length(r) == length(fcf) - 1L
      })
check("a namespace mismatch is refused with a sample from each side",
      {
        m4 <- data.frame(gene_id = c("NM_001", "NM_002"),
                         symbol = c("A", "B"))
        msg <- errs(collapse_to_symbol(fcf, m4, "gene_id", "symbol"))
        !is.null(msg) && grepl("namespace", msg, ignore.case = TRUE) &&
          grepl("NM_001", msg, fixed = TRUE)
      })
check("a misnamed map column is refused by name",
      refuses(collapse_to_symbol(fcf, map, "gene_id", "hgnc"), "hgnc"))

cat("\n== strip_version ==\n")

check("strips a trailing version suffix",
      identical(strip_version("ENSG00000141510.16"), "ENSG00000141510"))
check("leaves an unversioned id alone",
      identical(strip_version("ENSG00000141510"), "ENSG00000141510"))
check("does not strip a non-numeric suffix",
      identical(strip_version("GENE.AS1"), "GENE.AS1"))

cat("\n")
cat("tests run: ", n_run, " (expected ", EXPECTED, ")\n", sep = "")
cat("failures : ", n_fail, "\n", sep = "")
if (n_run != EXPECTED) {
  cat("BROKEN: the suite did not run the number of tests it declares.\n")
  quit(status = 1L)
}
if (n_fail > 0L) quit(status = 1L)
cat("ALL PASS\n")
