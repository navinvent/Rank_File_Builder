# Rank_File_Builder

Builds a GSEA `.rnk` file from an expression matrix and a contrast, and
**refuses to write a ranked list whose middle has no defined order** — which
is what an unfiltered matrix produces, and what the two usual fixes fail to
repair.

Base R only. No Bioconductor.

## The failure this exists to prevent

A `.rnk` is one gene and one number per line, sorted. The number is the whole
analysis: GSEA walks the list accumulating a running sum, so the **order** is
the input and nothing downstream can see how it was produced.

A gene with zero counts in every sample has a log fold change of exactly
zero. In a typical unfiltered matrix there are thousands of them, and they
all get the same score — one tied block, sitting at whatever rank zero falls
at, which for a roughly symmetric fold-change distribution is the **middle of
the list**. That is the region the running-sum statistic is most sensitive
to, and the block's internal order is whatever `sort()` happened to produce.

Measured on a matrix shaped like the one this was taken from — 10,000 genes,
8,000 of them unexpressed:

```
genes with fold change exactly 0 : 8000 of 10000
rank position of that block      : 5014 of 10000
distinct scores within it        : 1
```

So 80% of the ranked list is one tied block in the dead centre, and any gene
set whose members are mostly unexpressed takes a random walk through it.

### Neither usual fix works

**Adding a secondary rank statistic does not split the block.** `rank()`
assigns every member of a tied value the same *average* rank, so a term
built from `rank(something)` is constant across the block. The block
survives intact and merely moves. Worse, a secondary statistic computed from
the same fold-change matrix is not independent of the signal being ranked:
with balanced groups and the reference group's own mean as the reference, the
reference columns' deviations sum to exactly zero and `rowMeans(fc_matrix)`
is `logFC × n_contrast/n_total` — a scalar multiple of the primary signal,
r = 1. Unbalanced groups give a lower correlation (0.758 in the shape this
came from) but never independence, because every column is built from the
same reference.

**Adding random jitter does not fix it either.** `score + rnorm(n, 0, 1e-6)`
makes the tie check pass and puts the middle of the list in an arbitrary
order. Seeding the generator makes that order reproducible without making it
meaningful: a different seed gives a different answer for the same data.

`write_rnk()` therefore has **no jitter argument and no tie-break
argument**. It refuses when the largest tied block reaches
`max_tie_fraction` (default 5%) and names the block size, the shared score,
and the filter that actually removes the cause. The test suite demonstrates
all three of the above rather than asserting them.

## The other refusals

| Shape | Why |
|---|---|
| duplicated gene names | GSEA keeps the first occurrence and discards the rest without a message |
| `NA`, `NaN` or `Inf` scores | `Inf` is a log of zero, `NaN` is 0/0; both are a missing pseudocount or an unfiltered gene |
| an unnamed score vector | there is nothing to put in the gene column |
| a header row, on read | `.rnk` has no header; a reader that accepts one silently ranks a gene called "gene" |
| an ascending file, on read | the sort was lost or reversed |
| **n = 1 in either group** | warned, loudly: a fold change from a single pair is not an estimate, and the `.rnk` format has nowhere to record the sample count, so this will not be visible downstream |
| one source id mapping to two symbols | a left join multiplies rows — the same values appear under two symbols, are averaged into both, and a later group-by makes it invisible |
| an id namespace mismatch | refused with a sample from each side, rather than silently mapping nothing |
| stripping versions creating duplicates | two versioned ids collapsed onto one |

## Use

```sh
Rscript R/run_rank.R \
  --expr       counts.tsv \
  --metadata   sample_metadata.csv \
  --group-col  condition \
  --contrast   Treated \
  --reference  Control \
  --out        out/treated_vs_control.rnk
```

```
--expr <file>           genes x samples; header; first column = gene id
--metadata <file>       one row per sample
--id-col <name>         metadata column matching the expression colnames
                        (default sample_id)
--group-col <name>      metadata column holding the group assignment
--contrast <value>      group value forming the numerator
--reference <value>     group value forming the denominator
--out <file>            output .rnk

--min-value <x>         a gene must reach this ... (default 1)
--min-samples <n>       ... in at least this many samples (default 2).
                        0 skips filtering, which the tie check will then
                        usually refuse -- that is the point.
--already-log           the matrix is already on a log scale
--pseudocount <x>       added before log2 (default 1)
--max-tie-fraction <f>  refuse at this tied-block fraction (default 0.05)

--map <file>            two-column id map, to collapse onto a second id
--map-from <name>       map column matching the expression gene ids
--map-to <name>         map column to collapse onto
--strip-versions        strip ".N" suffixes before mapping
```

Or from R:

```r
source("R/rank_metric.R"); source("R/rnk.R")

kept <- filter_low_expression(counts, min_value = 1, min_samples = 2)
fc   <- log_fold_change(kept, contrast = treated, reference = control)
write_rnk(setNames(as.numeric(fc), rownames(kept)), "out/contrast.rnk")
```

`tie_report()` is exported, so you can look at the tie structure before
deciding what to filter:

```r
tie_report(fc)
#> $n 20000  $n_distinct 12104  $n_tied 7896  $largest_block 7891 ...
```

## Note on the metric

This builds a **log fold change**, which is the right ranking statistic when
you have no replication to estimate variance from. With real replication,
rank on a moderated test statistic instead — `limma`'s *t*, DESeq2's Wald
statistic, or the signed `-log10(p)` — which down-weights genes whose fold
change is large only because they are noisy. Those require the corresponding
package; this builder deliberately does not, so it does the thing it can do
honestly and says what it is not doing.

The filter is applied **before** the metric, not after. Filtering afterwards
would already have let the unexpressed genes set the scale of the list.

## Worked example

`example/` holds a synthetic 100-gene, 6-sample count matrix: 60 expressed
genes (15 raised in the treated group, 10 lowered) and **40 that are zero in
every sample**, so the unfiltered path reproduces the tied block.

```sh
# the default path: filters, then writes
Rscript R/run_rank.R --expr example/counts.tsv \
  --metadata example/sample_metadata.csv --group-col condition \
  --contrast Treated --reference Control --out out/example.rnk

# the unfiltered path: refused, and says why
Rscript R/run_rank.R --expr example/counts.tsv \
  --metadata example/sample_metadata.csv --group-col condition \
  --min-samples 0 \
  --contrast Treated --reference Control --out out/bad.rnk

Rscript tests/run_tests.R   # 52 tests
```

The suite refuses to start if the example ever loses its all-zero genes,
since the tied-block tests would then pass vacuously. It asserts the number
of tests that ran against a declared `EXPECTED`.

Data is synthetic — gene ids `ENSGSYN00001`–`ENSGSYN00100`, samples
`CTRL_1`–`3` and `TREAT_1`–`3`, values from a seeded RNG. No real data.

## Where to get real inputs

- **Count matrices** — GEO (https://www.ncbi.nlm.nih.gov/geo/), recount3
  (https://rna.recount.bio/)
- **Salmon / kallisto output** — aggregate transcript to gene level first
  (`tximport`), then hand the gene-level counts here
- **Gene sets, and the GSEA tool itself** —
  https://www.gsea-msigdb.org/gsea/ , which also documents the `.rnk` format
- **Id maps** — the GTF you quantified against, or Ensembl BioMart
  (https://www.ensembl.org/biomart/)

## What this does not do

- It does not run GSEA, and it does not build `.gct`/`.cls` files
  (categorical GSEA takes those instead of a `.rnk`).
- It does not fit a model or compute p-values. Log fold change only.
- It does not aggregate transcripts to genes. Do that upstream.
- It does not impute. A gene with missing values is refused, not filled.

## Files

```
R/rank_metric.R    filter_low_expression, log_fold_change,
                   collapse_to_symbol, strip_version
R/rnk.R            tie_report, write_rnk, read_rnk
R/run_rank.R       command-line entry point
example/           synthetic counts, metadata and id map
tests/run_tests.R  52 tests
```

MIT licensed. No data of any kind is included or expected to be committed.
