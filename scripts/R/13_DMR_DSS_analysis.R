#!/usr/bin/env Rscript
# =============================================================================
# MethylBench - primary differential methylation analysis (DSS + DMRcate)
# =============================================================================
# Builds the Tier 1 (sequencing platforms) and Tier 2 (+ EPIC) consensus CpG
# sets, tests Blood vs. Fibroblast per platform with a paired Beta-Binomial
# model (DSS; EPIC: paired limma on M-values), calls DMRs with DMRcate and
# summarizes cross-platform concordance.
# Figures 6, 7A/B/D; Suppl. Figures 9 and 11; with --unpaired or
# --no_smoothing: Suppl. Table S7 (sensitivity runs, tables only).
# Primary analysis: DSS with moving-average smoothing over 500 bp.
# --no_smoothing fits DSS without smoothing, so that DMRcate receives
# unsmoothed per-CpG statistics, as for EPIC (limma).
#
# Usage:
#   Rscript scripts/R/13_DMR_DSS_analysis.R \
#     --seq_path ALL_without_EPIC.csv --all_path ALL.csv \
#     --outdir results/figures/ --datadir results/dmr_dss/ [--unpaired] [--no_smoothing]
# =============================================================================

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(DSS)
  library(bsseq)
  library(BiocGenerics)
  library(GenomicRanges)
  library(DMRcate)
  library(limma)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(ComplexHeatmap)
  library(ComplexUpset)
  library(circlize)
  library(grid)
  library(scales)
})

source("scripts/R/utils/helpers.R")

option_list <- list(
  make_option("--seq_path",
    type = "character",
    default = NULL,
    help = "Path to sequencing-only matrix (ALL_without_EPIC.csv), used for Tier 1 [recommended]",
    metavar = "FILE"
  ),
  make_option("--all_path",
    type = "character",
    help = "Path to matrix with sequencing methods + EPIC (ALL.csv), used for Tier 2 [required]",
    metavar = "FILE"
  ),
  make_option("--outdir",
    type    = "character",
    default = "results/figures/",
    help    = "Output directory for figures [default: results/figures/]",
    metavar = "DIR"
  ),
  make_option("--datadir",
    type    = "character",
    default = "results/dmr_dss/",
    help    = "Output directory for DML/DMC/DMR tables [default: results/dmr_dss/]",
    metavar = "DIR"
  ),
  make_option("--min_cov",
    type    = "double",
    default = 10,
    help    = "Minimum coverage per CpG [default: 10]",
    metavar = "FLOAT"
  ),
  make_option("--min_samples",
    type    = "integer",
    default = 4,
    help    = "Minimum number of samples passing coverage [default: 4]",
    metavar = "INT"
  ),
  make_option("--fdr_cutoff",
    type    = "double",
    default = 0.05,
    help    = "FDR threshold for significant DMCs [default: 0.05]",
    metavar = "FLOAT"
  ),
  make_option("--delta_cutoff",
    type    = "double",
    default = 0.1,
    help    = "Delta-beta threshold for significant DMCs [default: 0.1]",
    metavar = "FLOAT"
  ),
  make_option("--smoothing_span",
    type    = "integer",
    default = 500,
    help    = "DSS moving-average smoothing span, bp [default: 500]",
    metavar = "INT"
  ),
  make_option("--lambda",
    type    = "double",
    default = 1000,
    help    = "DMRcate smoothing bandwidth lambda, bp [default: 1000]",
    metavar = "FLOAT"
  ),
  make_option("--C",
    type    = "double",
    default = 2,
    help    = "DMRcate scaling parameter C [default: 2]",
    metavar = "FLOAT"
  ),
  make_option("--min_cpgs",
    type    = "integer",
    default = 3,
    help    = "Minimum number of CpGs per DMR [default: 3]",
    metavar = "INT"
  ),
  make_option("--genome",
    type    = "character",
    default = "hg38",
    help    = "Genome build [default: hg38]",
    metavar = "STRING"
  ),
  make_option("--unpaired",
    action  = "store_true",
    default = FALSE,
    help    = "Sensitivity run: omit the subject term (design ~ group). Only DML/DMC/DMR tables are written; figures are skipped."
  ),
  make_option("--no_smoothing",
    action  = "store_true",
    default = FALSE,
    help    = "Sensitivity run: DSS without smoothing (DMRcate then receives unsmoothed statistics). Only DML/DMC/DMR tables are written; figures are skipped."
  )
)

opt <- parse_args(OptionParser(option_list = option_list))

if (is.null(opt$all_path)) stop("ERROR: --all_path is required")
if (!file.exists(opt$all_path)) stop(paste("File not found:", opt$all_path))
if (!is.null(opt$seq_path) && !file.exists(opt$seq_path)) stop(paste("File not found:", opt$seq_path))
if (is.null(opt$seq_path)) {
  warning("--seq_path not given: Tier 1 is built from --all_path and is therefore ",
          "restricted to CpGs present in that matrix (EPIC positions if it is ALL.csv).")
}
SEPARATE_TIER1_INPUT <- !is.null(opt$seq_path) &&
  normalizePath(opt$seq_path) != normalizePath(opt$all_path)

dir.create(opt$outdir,  recursive = TRUE, showWarnings = FALSE)
dir.create(opt$datadir, recursive = TRUE, showWarnings = FALSE)

MIN_COV       <- opt$min_cov
MIN_SAMPLES   <- opt$min_samples
FDR_CUTOFF    <- opt$fdr_cutoff
DELTA_CUTOFF  <- opt$delta_cutoff
LAMBDA        <- opt$lambda
C_PARAM       <- opt$C
MIN_CPGS      <- opt$min_cpgs
GENOME        <- opt$genome

METHOD_PREFIX <- c(
  ONT   = "ONT",
  TWIST = "TWIST",
  WGEC  = "WGEC",
  RRBS  = "RRBS"
)

METHOD_COLORS_EPIC <- METHOD_COLORS[c("ONT", "TWIST", "WGEC", "RRBS", "EPIC")]
METHOD_COLORS      <- METHOD_COLORS_EPIC[c("ONT", "TWIST", "WGEC", "RRBS")]

TISSUES <- c("Blood", "Fibro")

# ---- 1. Load matrices -------------------------------------------------------

cat("[1/8] Loading methylation matrices...\n")

load_matrix <- function(path, label) {
  cat(sprintf("  Reading %s matrix: %s\n", label, path))
  df <- fread(path, header = TRUE, sep = ",", na.strings = "NA")

  missing_coord_cols <- setdiff(c("chr", "start"), colnames(df))
  if (length(missing_coord_cols) > 0) {
    stop("[", label, "] Required coordinate columns not found: ",
         paste(missing_coord_cols, collapse = ", "))
  }

  df[, cpg_id := paste0(chr, ":", start)]
  cat(sprintf("  %s matrix: %d CpGs\n", label, nrow(df)))
  df
}

seq_df <- load_matrix(if (SEPARATE_TIER1_INPUT) opt$seq_path else opt$all_path,
                      if (SEPARATE_TIER1_INPUT) "Sequencing-only (Tier 1)" else "Combined (Tier 1 + 2)")

# ---- Helper functions -------------------------------------------------------

get_meth_cols <- function(df, method, tissue) {
  prefix <- METHOD_PREFIX[[method]]
  grep(paste0("^", prefix, "_", tissue, "[0-9]+$"), colnames(df), value = TRUE)
}

get_cov_cols <- function(df, method, tissue) {
  prefix <- METHOD_PREFIX[[method]]
  grep(paste0("^", prefix, "_cov_", tissue, "[0-9]+$"), colnames(df), value = TRUE)
}

# CpGs with coverage >= min_cov in >= min_samples samples of one tissue.
get_passing_cpgs_seq <- function(df, method, tissue,
                                 min_cov = MIN_COV, min_samples = MIN_SAMPLES) {
  cov_cols <- get_cov_cols(df, method, tissue)
  if (length(cov_cols) == 0) {
    stop(sprintf("[%s | %s] No coverage columns found.", method, tissue))
  }
  cov_mat <- as.matrix(df[, ..cov_cols])
  storage.mode(cov_mat) <- "numeric"
  pass <- rowSums(!is.na(cov_mat) & cov_mat >= min_cov) >= min_samples
  df$cpg_id[pass]
}

get_passing_cpgs_epic <- function(df, tissue, min_samples = MIN_SAMPLES) {
  beta_cols <- grep(paste0("^EPIC_", tissue, "[0-9]+$"), colnames(df), value = TRUE)
  if (length(beta_cols) == 0) {
    stop(sprintf("[EPIC | %s] No EPIC columns found.", tissue))
  }
  beta_mat <- as.matrix(df[, ..beta_cols])
  pass <- rowSums(!is.na(beta_mat)) >= min_samples
  df$cpg_id[pass]
}

# BSseq object per platform and tissue; methylated counts = round(beta * coverage).
make_bsseq_from_combined <- function(df, method, tissue) {
  beta_cols <- get_meth_cols(df, method, tissue)
  cov_cols  <- get_cov_cols(df, method, tissue)

  if (length(beta_cols) == 0) stop(sprintf("[%s | %s] No methylation columns found.", method, tissue))
  if (length(cov_cols) == 0) stop(sprintf("[%s | %s] No coverage columns found.", method, tissue))
  if (length(beta_cols) != length(cov_cols)) {
    stop(sprintf("[%s | %s] Number of methylation columns (%d) does not match number of coverage columns (%d).",
                 method, tissue, length(beta_cols), length(cov_cols)))
  }

  cov_mat <- as.matrix(df[, ..cov_cols]); storage.mode(cov_mat) <- "numeric"
  beta_mat <- as.matrix(df[, ..beta_cols]); storage.mode(beta_mat) <- "numeric"
  meth_mat <- round(beta_mat * cov_mat)

  na_mask <- is.na(cov_mat) | cov_mat <= 0
  cov_mat[na_mask] <- 0
  meth_mat[is.na(meth_mat) | na_mask] <- 0

  sample_names <- sub(paste0("^", METHOD_PREFIX[[method]], "_"), paste0(method, "_"), beta_cols)

  BSseq(
    chr         = as.character(df$chr),
    pos         = as.integer(df$start),
    M           = unname(meth_mat),
    Cov         = unname(cov_mat),
    sampleNames = sample_names
  )
}

# Subject ID = trailing number of the sample name (Blood<i> and Fibro<i> are
# the same individual).
get_subject_id <- function(sample_names) {
  m  <- regmatches(sample_names, regexec("(?:Blood|Fibro)([0-9]+)$", sample_names))
  ok <- lengths(m) == 2
  if (!all(ok)) {
    stop("get_subject_id(): could not parse subject ID from: ",
         paste(sample_names[!ok], collapse = ", "))
  }
  vapply(m, `[[`, character(1), 2)
}

# Delta beta (Blood - Fibro) from raw counts; DMLtest.multiFactor reports no
# effect size.
compute_delta_beta_bsseq <- function(bs_combined, blood_samples, fibro_samples) {
  M    <- getCoverage(bs_combined, type = "M")
  Cov  <- getCoverage(bs_combined, type = "Cov")
  beta <- M / Cov
  beta[Cov == 0] <- NA
  rowMeans(beta[, blood_samples, drop = FALSE], na.rm = TRUE) -
    rowMeans(beta[, fibro_samples, drop = FALSE], na.rm = TRUE)
}

# Paired Beta-Binomial test (design ~ subject + group, moving-average smoothing
# over --smoothing_span bp). --unpaired drops the subject term, --no_smoothing the smoothing.
run_dss_tissue_paired <- function(bs_blood, bs_fibro) {
  blood_samples <- sampleNames(bs_blood)
  fibro_samples <- sampleNames(bs_fibro)
  bs_combined   <- BiocGenerics::combine(bs_blood, bs_fibro)

  subject_ids <- get_subject_id(sampleNames(bs_combined))

  design <- data.frame(
    subject = factor(subject_ids, levels = sort(unique(subject_ids))),
    group   = factor(
      c(rep("Blood", length(blood_samples)), rep("Fibro", length(fibro_samples))),
      levels = c("Fibro", "Blood")
    )
  )

  model_formula <- if (opt$unpaired) ~ group else ~ subject + group
  fit <- DMLfit.multiFactor(bs_combined, design = design, formula = model_formula,
                            smoothing = !opt$no_smoothing, smoothing.span = opt$smoothing_span)
  test <- DMLtest.multiFactor(fit, coef = "groupBlood")

  delta_beta <- compute_delta_beta_bsseq(bs_combined, blood_samples, fibro_samples)
  stopifnot(nrow(test) == length(delta_beta))
  test$delta_beta <- delta_beta

  test
}

# DMRcate input from any per-CpG statistic (paired DSS or paired limma).
make_cpgannotated <- function(chr, pos, stat, rawpval, diff, fdr, ids = NULL) {
  gr <- GRanges(
    seqnames = chr,
    ranges   = IRanges(start = pos, width = 1),
    stat     = stat,
    rawpval  = rawpval,
    diff     = diff,
    ind.fdr  = fdr,
    is.sig   = !is.na(fdr) & fdr < FDR_CUTOFF & abs(diff) >= DELTA_CUTOFF
  )
  if (is.null(ids)) ids <- paste0(chr, ":", pos)
  names(gr) <- ids
  new("CpGannotated", ranges = gr)
}

dss_test_to_cpgannotated <- function(test_df) {
  pval_col <- intersect(c("pvals", "pval"), colnames(test_df))[1]
  make_cpgannotated(
    chr = test_df$chr, pos = test_df$pos, stat = test_df$stat,
    rawpval = test_df[[pval_col]], diff = test_df$delta_beta, fdr = test_df$fdrs
  )
}

run_dmrcate <- function(cpg_ann, method_label, lambda = LAMBDA, C = C_PARAM, min_cpgs = MIN_CPGS) {
  cat(sprintf("  [%s] DMRcate...\n", method_label))
  dmr_gr <- tryCatch(
    {
      dmr <- dmrcate(cpg_ann, lambda = lambda, C = C, min.cpgs = min_cpgs)
      extractRanges(dmr, genome = GENOME)
    },
    error = function(e) {
      cat(sprintf("    [%s] ERROR: %s\n", method_label, conditionMessage(e)))
      NULL
    }
  )
  if (is.null(dmr_gr)) {
    cat(sprintf("    [%s] 0 DMRs\n", method_label))
    return(GenomicRanges::GRanges())
  }
  cat(sprintf("    [%s] %d DMRs\n", method_label, length(dmr_gr)))
  dmr_gr
}

jaccard_generic <- function(a, b) {
  if (is.null(a) || is.null(b) || length(a) == 0 || length(b) == 0) return(NA_real_)
  length(intersect(a, b)) / length(union(a, b))
}

# Base-pair-weighted Jaccard index of two DMR sets.
jaccard_dmr <- function(gr1, gr2) {
  if (is.null(gr1) || is.null(gr2) || length(gr1) == 0 || length(gr2) == 0) return(NA_real_)
  gr1 <- GenomicRanges::reduce(gr1); gr2 <- GenomicRanges::reduce(gr2)
  inter <- GenomicRanges::intersect(gr1, gr2)
  union <- GenomicRanges::reduce(c(gr1, gr2))
  if (length(union) == 0) return(NA_real_)
  sum(width(inter)) / sum(width(union))
}

build_jaccard_mat <- function(item_list, jaccard_fun) {
  keys <- names(item_list)[vapply(item_list, function(x) !is.null(x) && length(x) > 0, logical(1))]
  if (length(keys) == 0) return(matrix(numeric(0), nrow = 0, ncol = 0))
  mat <- outer(keys, keys, Vectorize(function(i, j) jaccard_fun(item_list[[i]], item_list[[j]])))
  rownames(mat) <- colnames(mat) <- keys
  mat
}

write_jaccard <- function(mat, path) {
  if (length(mat) == 0) return(invisible(NULL))
  fwrite(as.data.table(mat, keep.rownames = "Method"), path, sep = "\t")
}

# ---- 2. Determine consensus CpG sets ----------------------------------------

cat("[2/8] Determining consensus CpG sets...\n")

passing_cpgs <- list()

for (method in names(METHOD_PREFIX)) {
  blood_pass <- get_passing_cpgs_seq(seq_df, method, "Blood")
  fibro_pass <- get_passing_cpgs_seq(seq_df, method, "Fibro")
  both_pass  <- intersect(blood_pass, fibro_pass)
  cat(sprintf("  [%s] Blood: %d | Fibro: %d | Blood ∩ Fibro: %d\n",
              method, length(blood_pass), length(fibro_pass), length(both_pass)))
  passing_cpgs[[method]] <- both_pass
}

# Tier 1: CpGs passing in both tissues on all four sequencing platforms.
# Tier 2: Tier 1 CpGs that additionally pass for EPIC.
consensus_tier1 <- Reduce(intersect, passing_cpgs[names(METHOD_PREFIX)])
combined_tier1  <- seq_df[seq_df$cpg_id %in% consensus_tier1]

if (SEPARATE_TIER1_INPUT) {
  rm(seq_df); invisible(gc())
  epic_df <- load_matrix(opt$all_path, "Sequencing + EPIC (Tier 2)")
} else {
  epic_df <- seq_df
  rm(seq_df)
}

epic_blood_pass <- get_passing_cpgs_epic(epic_df, "Blood")
epic_fibro_pass <- get_passing_cpgs_epic(epic_df, "Fibro")
epic_both_pass  <- intersect(epic_blood_pass, epic_fibro_pass)
cat(sprintf("  [EPIC] Blood: %d | Fibro: %d | Blood ∩ Fibro: %d\n",
            length(epic_blood_pass), length(epic_fibro_pass), length(epic_both_pass)))
passing_cpgs[["EPIC"]] <- epic_both_pass

consensus_tier2 <- intersect(consensus_tier1, passing_cpgs[["EPIC"]])
combined_tier2  <- epic_df[epic_df$cpg_id %in% consensus_tier2]
rm(epic_df); invisible(gc())

cat(sprintf("  Tier 1 consensus: %d CpGs\n", length(consensus_tier1)))
cat(sprintf("  Tier 2 consensus: %d CpGs (%.1f%% of Tier 1)\n",
            length(consensus_tier2), 100 * length(consensus_tier2) / length(consensus_tier1)))

if (length(consensus_tier2) > 0.9 * length(consensus_tier1)) {
  warning("Tier 2 contains more than 90% of the Tier 1 CpGs. Tier 1 is probably ",
          "restricted to EPIC positions -- check that --seq_path points to the ",
          "sequencing-only matrix (ALL_without_EPIC.csv).")
}

stopifnot(
  nrow(combined_tier1) == length(consensus_tier1),
  nrow(combined_tier2) == length(consensus_tier2)
)

fwrite(data.table(cpg_id = consensus_tier1), file.path(opt$datadir, "Tier1_consensus_CpGs.tsv"), sep = "\t")
fwrite(data.table(cpg_id = consensus_tier2), file.path(opt$datadir, "Tier2_consensus_CpGs.tsv"), sep = "\t")

# ---- 3. Build BSseq objects -------------------------------------------------

cat("[3/8] Building BSseq objects...\n")

bsseq_t1 <- list()
bsseq_t2 <- list()

for (method in names(METHOD_PREFIX)) {
  for (tissue in TISSUES) {
    key <- paste0(method, "_", tissue)
    bsseq_t1[[key]] <- make_bsseq_from_combined(combined_tier1, method, tissue)
    bsseq_t2[[key]] <- make_bsseq_from_combined(combined_tier2, method, tissue)
    cat(sprintf("  [%s] Tier1: %d CpGs | Tier2: %d CpGs | samples: %d\n",
                key, nrow(bsseq_t1[[key]]), nrow(bsseq_t2[[key]]), ncol(bsseq_t1[[key]])))
  }
}

saveRDS(bsseq_t1, file.path(opt$datadir, "BSseq_Tier1.rds"))
saveRDS(bsseq_t2, file.path(opt$datadir, "BSseq_Tier2.rds"))

# ---- 4. Paired DML/DMC + DMRcate per sequencing method (Tier 1 and Tier 2) ----

cat("[4/8] Running paired DML testing and DMRcate per sequencing method...\n")

run_tier <- function(bsseq_list, tier_label) {

  dml_list <- list()
  dmc_list <- list()
  dmr_list <- list()

  for (method in names(METHOD_PREFIX)) {
    key_blood <- paste0(method, "_Blood")
    key_fibro <- paste0(method, "_Fibro")

    cat(sprintf("  [%s | %s] DMLtest.multiFactor (%s%s)...\n", tier_label, method,
                if (opt$unpaired) "unpaired: ~group" else "paired: ~subject+group",
                if (opt$no_smoothing) ", no smoothing" else ""))

    test_df <- run_dss_tissue_paired(bsseq_list[[key_blood]], bsseq_list[[key_fibro]])
    dml_list[[method]] <- test_df

    dmc <- test_df[!is.na(test_df$fdrs) & test_df$fdrs < FDR_CUTOFF &
                     abs(test_df$delta_beta) >= DELTA_CUTOFF, , drop = FALSE]
    dmc_list[[method]] <- data.frame(
      chr = dmc$chr, pos = dmc$pos, diff = dmc$delta_beta, fdr = dmc$fdrs
    )

    cat(sprintf("    [%s | %s] %d significant DMCs\n", tier_label, method, nrow(dmc)))

    fwrite(as.data.table(test_df),
           file.path(opt$datadir, paste0(tier_label, "_DML_", method, ".tsv")), sep = "\t")
    fwrite(as.data.table(dmc_list[[method]]),
           file.path(opt$datadir, paste0(tier_label, "_DML_significant_", method, ".tsv")), sep = "\t")

    cat(sprintf("  [%s | %s] DMRcate...\n", tier_label, method))
    dmr <- run_dmrcate(dss_test_to_cpgannotated(test_df), method)
    dmr_list[[method]] <- dmr
    if (!is.null(dmr) && length(dmr) > 0) {
      fwrite(as.data.table(as.data.frame(dmr)),
             file.path(opt$datadir, paste0(tier_label, "_DMR_", method, ".tsv")), sep = "\t")
    }
  }

  saveRDS(dml_list, file.path(opt$datadir, paste0(tier_label, "_DML.rds")))
  saveRDS(dmc_list, file.path(opt$datadir, paste0(tier_label, "_DMC.rds")))
  saveRDS(dmr_list, file.path(opt$datadir, paste0(tier_label, "_DMR.rds")))

  list(dml = dml_list, dmc = dmc_list, dmr = dmr_list)
}

seq_t1 <- run_tier(bsseq_t1, "Tier1")
seq_t2 <- run_tier(bsseq_t2, "Tier2")

# ---- 5. EPIC: paired limma on M-values (Tier 2 only) ------------------------

cat("[5/8] Running paired EPIC limma-on-M-values (Tier 2)...\n")

epic_blood_cols <- grep("^EPIC_Blood[0-9]+$", colnames(combined_tier2), value = TRUE)
epic_fibro_cols <- grep("^EPIC_Fibro[0-9]+$", colnames(combined_tier2), value = TRUE)

epic_beta <- as.matrix(combined_tier2[, c(epic_blood_cols, epic_fibro_cols), with = FALSE])
rownames(epic_beta) <- combined_tier2$cpg_id
# Only CpGs with beta-values in all ten EPIC samples are tested, so that every
# tested CpG contributes all five blood-fibroblast pairs (84,299 of the 84,306
# Tier 2 CpGs). The excluded CpGs are counted as not significant for EPIC.
epic_beta <- epic_beta[complete.cases(epic_beta), , drop = FALSE]
cat(sprintf("EPIC: %d of %d Tier 2 CpGs with complete beta-values are tested\n",
            nrow(epic_beta), nrow(combined_tier2)))

# M-values; beta bounded to [0.001, 0.999] to avoid infinite values.
beta_to_m <- function(beta, offset = 0.001) {
  beta <- pmin(pmax(beta, offset), 1 - offset)
  log2(beta / (1 - beta))
}
epic_m <- beta_to_m(epic_beta)

epic_subject <- factor(get_subject_id(c(epic_blood_cols, epic_fibro_cols)))
epic_group   <- factor(
  c(rep("Blood", length(epic_blood_cols)), rep("Fibro", length(epic_fibro_cols))),
  levels = c("Fibro", "Blood")
)
epic_design <- if (opt$unpaired) model.matrix(~ epic_group) else model.matrix(~ epic_subject + epic_group)
# Significance from the moderated t-test on M-values; the |delta beta| filter
# is applied on the beta scale, as for the DSS calls.
epic_fit    <- eBayes(lmFit(epic_m, epic_design))

epic_delta_beta <- rowMeans(epic_beta[, epic_blood_cols, drop = FALSE]) -
  rowMeans(epic_beta[, epic_fibro_cols, drop = FALSE])

epic_test <- topTable(epic_fit, coef = "epic_groupBlood", number = Inf,
                       adjust.method = "BH", sort.by = "none")
epic_test$chr        <- sub(":.*", "", rownames(epic_test))
epic_test$pos        <- as.integer(sub(".*:", "", rownames(epic_test)))
epic_test$delta_beta <- epic_delta_beta[rownames(epic_test)]
epic_test$stat  <- epic_test$t
epic_test$pvals <- epic_test$P.Value
epic_test$fdrs  <- epic_test$adj.P.Val

epic_dmc <- epic_test[!is.na(epic_test$adj.P.Val) & epic_test$adj.P.Val < FDR_CUTOFF &
                        abs(epic_test$delta_beta) >= DELTA_CUTOFF, , drop = FALSE]

cat(sprintf("  [EPIC] %d significant DMCs\n", nrow(epic_dmc)))

fwrite(as.data.table(epic_test), file.path(opt$datadir, "Tier2_DML_EPIC.tsv"), sep = "\t")
fwrite(data.table(chr = epic_dmc$chr, pos = epic_dmc$pos,
                   diff = epic_dmc$delta_beta, fdr = epic_dmc$adj.P.Val),
       file.path(opt$datadir, "Tier2_DML_significant_EPIC.tsv"), sep = "\t")

cat("  [EPIC] DMRcate...\n")
epic_cpg_ann <- make_cpgannotated(
  chr = epic_test$chr, pos = epic_test$pos, stat = epic_test$t,
  rawpval = epic_test$P.Value, diff = epic_test$delta_beta, fdr = epic_test$adj.P.Val,
  ids = rownames(epic_test)
)
epic_dmr <- run_dmrcate(epic_cpg_ann, "EPIC")
if (!is.null(epic_dmr) && length(epic_dmr) > 0) {
  fwrite(as.data.table(as.data.frame(epic_dmr)),
         file.path(opt$datadir, "Tier2_DMR_EPIC.tsv"), sep = "\t")
}

seq_t2$dml[["EPIC"]] <- epic_test
seq_t2$dmc[["EPIC"]] <- data.frame(chr = epic_dmc$chr, pos = epic_dmc$pos,
                                    diff = epic_dmc$delta_beta, fdr = epic_dmc$adj.P.Val)
seq_t2$dmr[["EPIC"]] <- epic_dmr

saveRDS(seq_t2$dml, file.path(opt$datadir, "Tier2_DML_withEPIC.rds"))
saveRDS(seq_t2$dmr, file.path(opt$datadir, "Tier2_DMR_withEPIC.rds"))

if (opt$unpaired || opt$no_smoothing) {
  writeLines(capture.output(sessionInfo()), file.path(opt$datadir, "sessionInfo.txt"))
  cat("\nSensitivity run: DML/DMC/DMR tables written to ", normalizePath(opt$datadir),
      "; figures skipped.\n", sep = "")
  quit(save = "no", status = 0)
}

# ---- 6. Figure 6 -- CpG-level (DMC) concordance -----------------------------

cat("[6/8] Generating Figure 6 (CpG-level DMC concordance)...\n")

make_cpg_ids <- function(dmc_list) lapply(dmc_list, function(df) paste0(df$chr, ":", df$pos))

dmc_cpg_ids_t1 <- make_cpg_ids(seq_t1$dmc)
dmc_cpg_ids_t2 <- make_cpg_ids(seq_t2$dmc)

plot_dmc_counts <- function(dmc_list, tier_label, method_col) {
  count_df <- bind_rows(lapply(names(dmc_list), function(m) {
    df <- dmc_list[[m]]
    if (!m %in% names(method_col)) return(NULL)
    data.frame(method = m, n_hyper = sum(df$diff > 0, na.rm = TRUE),
               n_hypo = sum(df$diff < 0, na.rm = TRUE))
  })) |>
    tidyr::pivot_longer(c(n_hyper, n_hypo), names_to = "direction", values_to = "count") |>
    dplyr::mutate(
      direction = factor(direction, levels = c("n_hyper", "n_hypo"),
                          labels = c("Hypermethylated (Blood > Fibro)", "Hypomethylated (Blood < Fibro)")),
      method = factor(method, levels = names(method_col))
    )

  ggplot(count_df, aes(x = method, y = count, fill = direction)) +
    geom_col(width = 0.6) +
    scale_fill_manual(values = c("#d73027", "#4575b4")) +
    scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.05))) +
    labs(title = paste("DMC Counts:", tier_label), x = NULL, y = "#DMCs", fill = NULL) +
    theme_bw() +
    theme(legend.position = "bottom",
          plot.title = element_text(hjust = 0.5, size = 26),
          axis.text = element_text(size = 26), axis.title = element_text(size = 26),
          text = element_text(size = 26),
          axis.text.x = element_text(color = method_col[levels(count_df$method)])) +
    guides(fill = guide_legend(nrow = 2))
}

ggsave(file.path(opt$outdir, "dmc_counts_Tier1.png"),
       plot_dmc_counts(seq_t1$dmc, "Tier1", METHOD_COLORS), width = 14, height = 12, dpi = 300)
ggsave(file.path(opt$outdir, "dmc_counts_Tier2.png"),
       plot_dmc_counts(seq_t2$dmc, "Tier2", METHOD_COLORS_EPIC), width = 14, height = 12, dpi = 300)

plot_dmc_exclusivity <- function(dmc_cpg_ids, tier_label, method_col) {
  keys <- names(dmc_cpg_ids)
  all_cpgs <- unique(unlist(dmc_cpg_ids))
  membership <- sapply(dmc_cpg_ids, function(ids) all_cpgs %in% ids)

  excl_df <- bind_rows(lapply(keys, function(m) {
    my_idx <- which(membership[, m])
    n <- length(my_idx)
    if (n == 0) return(data.frame(method = m, Consensus = 0, Partial = 0, Exclusive = 0))
    rs <- rowSums(membership[my_idx, , drop = FALSE])
    data.frame(method = m,
               Consensus = sum(rs == length(keys)) / n,
               Partial   = sum(rs %in% 2:(length(keys) - 1)) / n,
               Exclusive = sum(rs == 1) / n)
  })) |>
    tidyr::pivot_longer(-method, names_to = "category", values_to = "fraction") |>
    dplyr::mutate(method = factor(method, levels = names(method_col)),
                  category = factor(category, levels = c("Consensus", "Partial", "Exclusive")))

  ggplot(excl_df, aes(x = method, y = fraction, fill = category)) +
    geom_col(width = 0.6) +
    scale_fill_manual(values = c(Consensus = "#1a9641", Partial = "#fdae61", Exclusive = "#d7191c")) +
    scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.02))) +
    labs(title = paste("DMC Exclusivity:", tier_label), x = NULL, y = "Fraction of DMCs [%]", fill = NULL) +
    theme_bw() +
    theme(legend.position = "bottom", plot.title = element_text(hjust = 0.5, size = 26),
          axis.text = element_text(size = 26), axis.title = element_text(size = 26),
          text = element_text(size = 26),
          axis.text.x = element_text(color = method_col[levels(excl_df$method)]))
}

ggsave(file.path(opt$outdir, "dmc_exclusivity_Tier1.png"),
       plot_dmc_exclusivity(dmc_cpg_ids_t1, "Tier1", METHOD_COLORS), width = 14, height = 12, dpi = 300)
ggsave(file.path(opt$outdir, "dmc_exclusivity_Tier2.png"),
       plot_dmc_exclusivity(dmc_cpg_ids_t2, "Tier2", METHOD_COLORS_EPIC), width = 14, height = 12, dpi = 300)

plot_jaccard_heatmap <- function(jmat, tier_label, method_col, level_label) {
  keys <- intersect(rownames(jmat), names(method_col))
  jmat <- jmat[keys, keys, drop = FALSE]
  col_fun <- colorRamp2(c(0, 0.5, 1), c("#f7fbff", "#6baed6", "#08306b"))
  label_colors <- method_col[keys]

  top_ann  <- HeatmapAnnotation(Method = keys, col = list(Method = setNames(method_col[keys], keys)),
                                 show_annotation_name = FALSE, show_legend = FALSE)
  left_ann <- rowAnnotation(Method = keys, col = list(Method = setNames(method_col[keys], keys)),
                             show_annotation_name = FALSE, show_legend = FALSE)

  ht <- Heatmap(
    jmat, name = "Jaccard\nIndex", col = col_fun, na_col = "grey80",
    cell_fun = function(j, i, x, y, width, height, fill) {
      val <- jmat[i, j]
      if (!is.na(val)) grid.text(sprintf("%.3f", val), x, y,
                                  gp = gpar(fontsize = 11, col = ifelse(val > 0.5, "white", "black")))
    },
    cluster_rows = FALSE, cluster_columns = FALSE,
    row_names_gp = gpar(fontsize = 12, fontface = "bold", col = label_colors),
    column_names_gp = gpar(fontsize = 12, fontface = "bold", col = label_colors),
    column_title = paste0("Pairwise ", level_label, " Jaccard Index: ", tier_label),
    column_title_gp = gpar(fontsize = 13, fontface = "bold"),
    left_annotation = left_ann, top_annotation = top_ann
  )

  png(file.path(opt$outdir, paste0("jaccard_", tolower(level_label), "_", tier_label, ".png")),
      units = "in", width = 9, height = 7, res = 500)
  draw(ht)
  dev.off()
}

jaccard_dmc_t1 <- build_jaccard_mat(dmc_cpg_ids_t1, jaccard_generic)
jaccard_dmc_t2 <- build_jaccard_mat(dmc_cpg_ids_t2, jaccard_generic)
write_jaccard(jaccard_dmc_t1, file.path(opt$datadir, "DMC_Jaccard_Tier1.tsv"))
write_jaccard(jaccard_dmc_t2, file.path(opt$datadir, "DMC_Jaccard_Tier2.tsv"))
plot_jaccard_heatmap(jaccard_dmc_t1, "Tier1", METHOD_COLORS, "DMC")
plot_jaccard_heatmap(jaccard_dmc_t2, "Tier2", METHOD_COLORS_EPIC, "DMC")

plot_dmc_upset <- function(dmc_cpg_ids, tier_label, method_col) {
  all_cpgs <- unique(unlist(dmc_cpg_ids))
  upset_data <- as.data.frame(sapply(dmc_cpg_ids, function(ids) all_cpgs %in% ids))
  keys <- names(method_col)[names(method_col) %in% colnames(upset_data)]

  assay_type <- c(ONT = "LongRead", TWIST = "ShortRead", WGEC = "ShortRead",
                   RRBS = "ShortRead", EPIC = "Array")
  stripes <- data.frame(set = keys, Assay = assay_type[keys])

  combo_key       <- do.call(paste, c(upset_data[keys], sep = "_"))
  max_combo_size  <- if (length(combo_key) > 0) max(table(combo_key)) else 1L
  safe_min_size   <- max(1L, min(10L, max_combo_size))
  if (safe_min_size < 10L) {
    cat(sprintf("  [%s] min_size reduced from 10 to %d (max achievable intersection size in this dataset)\n",
                tier_label, safe_min_size))
  }

  p <- ComplexUpset::upset(
    upset_data, intersect = keys,
    queries = c(
      lapply(keys, function(k) upset_query(set = k, fill = method_col[[k]])),
      singleton_queries(upset_data, keys, method_col, safe_min_size,
                        annotation = "Overlapping DMCs")
    ),
    set_sizes = (
      upset_set_size(geom = geom_bar(width = 0.8)) + ylab("DMCs") +
        scale_y_continuous(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
        theme(text = element_text(size = 18))
    ),
    base_annotations = list(
      "Overlapping DMCs" = (
        ComplexUpset::intersection_size(width = 0.8, counts = FALSE) +
          scale_y_continuous(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
          theme(plot.background = element_rect(fill = "lightgray", colour = "black"),
                text = element_text(size = 14))
      )
    ),
    stripes = upset_stripes(
      mapping = aes(color = Assay),
      colors = c(LongRead = "#FFE6CC", ShortRead = "#E1D5E7", Array = "#D5E8D4"),
      data = stripes
    ),
    name = "Method specific overlap", min_size = safe_min_size
  ) +
    theme(text = element_text(size = 14), axis.text = element_text(size = 12),
          axis.title = element_text(size = 13), strip.text = element_text(size = 12),
          legend.text = element_text(size = 12), legend.title = element_text(size = 13)) +
    guides(color = guide_legend(title = NULL)) +
    patchwork::plot_annotation(title = paste0("Significant DMC overlap: ", tier_label))

  ggsave(file.path(opt$outdir, paste0("upset_dmc_", tier_label, ".png")), p, width = 14, height = 7, dpi = 300)
}

plot_dmc_upset(dmc_cpg_ids_t1, "Tier1", METHOD_COLORS)
plot_dmc_upset(dmc_cpg_ids_t2, "Tier2", METHOD_COLORS_EPIC)

plot_delta_beta_scatter <- function(dml_list, tier_label, method_col) {
  methods <- names(dml_list)
  pairs   <- combn(methods, 2, simplify = FALSE)

  plot_list <- lapply(pairs, function(pair) {
    m1 <- pair[1]; m2 <- pair[2]
    df1 <- data.frame(cpg_id = paste0(dml_list[[m1]]$chr, ":", dml_list[[m1]]$pos), diff1 = dml_list[[m1]]$delta_beta)
    df2 <- data.frame(cpg_id = paste0(dml_list[[m2]]$chr, ":", dml_list[[m2]]$pos), diff2 = dml_list[[m2]]$delta_beta)
    merged <- inner_join(df1, df2, by = "cpg_id")
    r_val <- round(cor(merged$diff1, merged$diff2, method = "pearson", use = "complete.obs"), 3)

    ggplot(merged, aes(x = diff1, y = diff2)) +
      geom_hex(bins = 80) +
      scale_fill_viridis_c(option = "magma", trans = "log10", name = "CpGs (log10)") +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red", linewidth = 0.8) +
      geom_smooth(method = "lm", se = FALSE, color = "white", linewidth = 0.6) +
      annotate("text", x = -0.8, y = 0.9, label = paste0("r = ", r_val),
               hjust = 0, size = 4.5, fontface = "bold", color = "white") +
      labs(title = paste(m1, "vs.", m2),
           x = bquote(Delta*beta ~ .(m1)),
           y = bquote(Delta*beta ~ .(m2))) +
      coord_fixed(xlim = c(-1, 1), ylim = c(-1, 1)) +
      theme_bw() +
      theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
            axis.text = element_text(size = 12), axis.title = element_text(size = 12), text = element_text(size = 12))
  })

  ncols <- ceiling(sqrt(length(plot_list)))
  nrows <- ceiling(length(plot_list) / ncols)

  p_combined <- patchwork::wrap_plots(plot_list, ncol = ncols) +
    patchwork::plot_annotation(
      title = bquote(Pairwise ~ Delta*beta ~ Concordance*":" ~ .(tier_label)),
      subtitle = "All consensus CpGs | red dashed = identity line | r = Pearson",
      theme = theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 18),
                    plot.subtitle = element_text(hjust = 0.5, size = 16))
    )

  ggsave(file.path(opt$outdir, paste0("scatter_delta_beta_", tier_label, ".png")),
         p_combined, width = ncols * 4, height = nrows * 4, dpi = 300)
}

plot_delta_beta_scatter(seq_t1$dml, "Tier1", METHOD_COLORS)

plot_coverage_distribution <- function(combined_consensus, method_col, min_cov = MIN_COV) {
  cov_df <- bind_rows(lapply(names(METHOD_PREFIX), function(m) {
    cov_cols <- get_cov_cols(combined_consensus, m, "Blood")
    cov_cols <- c(cov_cols, get_cov_cols(combined_consensus, m, "Fibro"))
    cov_mat  <- as.matrix(combined_consensus[, ..cov_cols])
    data.frame(method = m, sample = rep(cov_cols, each = nrow(cov_mat)), coverage = as.vector(cov_mat))
  })) |>
    dplyr::filter(!is.na(coverage)) |>
    dplyr::mutate(method = factor(method, levels = names(METHOD_PREFIX)),
                  tissue = ifelse(grepl("Blood", sample), "Blood", "Fibro"))

  p <- ggplot(cov_df, aes(x = method, y = coverage, fill = method)) +
    geom_violin(alpha = 0.8, trim = TRUE, scale = "width") +
    geom_boxplot(width = 0.08, outlier.shape = NA, fill = "white", alpha = 0.9) +
    geom_hline(yintercept = min_cov, linetype = "dashed", color = "red", linewidth = 0.7) +
    annotate("text", x = 0.5, y = min_cov + 2, label = paste0("min cov = ", min_cov, "×"),
             hjust = 0, color = "red", size = 3.5) +
    scale_fill_manual(values = method_col[names(METHOD_PREFIX)]) +
    scale_y_log10(labels = scales::comma) +
    facet_wrap(~ tissue) +
    labs(title = "Coverage Distribution on Consensus CpG Set (Tier 1)", x = NULL, y = "Coverage (log10 scale)") +
    theme_bw() +
    theme(
      legend.position = "none",
      plot.title  = element_text(hjust = 0.5),
      axis.text   = element_text(size = 26),
      axis.title  = element_text(size = 26),
      text        = element_text(size = 26),
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, colour = method_col[names(METHOD_PREFIX)])
    )

  ggsave(file.path(opt$outdir, "coverage_distribution_consensus_Tier1.png"), p, width = 14, height = 12, dpi = 300)
}

plot_coverage_distribution(combined_tier1, METHOD_COLORS)

# ---- 7. Figure 7 -- Region-level (DMR) concordance --------------------------

cat("[7/8] Generating Figure 7 (DMR-level concordance)...\n")

make_dmr_summary <- function(dmr_list, tier_label) {
  bind_rows(lapply(names(dmr_list), function(method) {
    dmr <- dmr_list[[method]]
    if (is.null(dmr) || length(dmr) == 0) {
      return(data.frame(Tier = tier_label, Method = method, DMRs = 0L,
                         MedianWidth = NA_real_, MedianCpGs = NA_real_, PctAtMinCpGs = NA_real_))
    }
    data.frame(Tier = tier_label, Method = method, DMRs = length(dmr),
               MedianWidth = median(width(dmr), na.rm = TRUE),
               MedianCpGs  = median(dmr$no.cpgs, na.rm = TRUE),
               PctAtMinCpGs = 100 * mean(dmr$no.cpgs <= MIN_CPGS, na.rm = TRUE))
  }))
}

dmr_summary <- bind_rows(make_dmr_summary(seq_t1$dmr, "Tier1"), make_dmr_summary(seq_t2$dmr, "Tier2"))
fwrite(as.data.table(dmr_summary), file.path(opt$datadir, "DMRcate_DMR_summary.tsv"), sep = "\t")

plot_dmr_counts <- function(dmr_list, tier_label, method_col) {
  count_df <- bind_rows(lapply(names(dmr_list), function(m) {
    dmr <- dmr_list[[m]]
    if (is.null(dmr) || length(dmr) == 0 || !m %in% names(method_col)) return(NULL)
    data.frame(method = m, n_hyper = sum(dmr$meandiff > 0, na.rm = TRUE),
               n_hypo = sum(dmr$meandiff < 0, na.rm = TRUE))
  })) |>
    tidyr::pivot_longer(c(n_hyper, n_hypo), names_to = "direction", values_to = "count") |>
    dplyr::mutate(
      direction = factor(direction, levels = c("n_hyper", "n_hypo"),
                          labels = c("Hypermethylated (Blood > Fibro)", "Hypomethylated (Blood < Fibro)")),
      method = factor(method, levels = names(method_col))
    )

  ggplot(count_df, aes(x = method, y = count, fill = direction)) +
    geom_col(width = 0.6) +
    scale_fill_manual(values = c("#d73027", "#4575b4")) +
    scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.05))) +
    labs(title = paste("DMR Counts per Method:", tier_label), x = NULL, y = "#DMRs", fill = NULL) +
    theme_bw() +
    theme(legend.position = "bottom", plot.title = element_text(hjust = 0.5, size = 26),
          axis.text = element_text(size = 26), axis.title = element_text(size = 26), text = element_text(size = 26),
          axis.text.x = element_text(colour = method_col[levels(count_df$method)])) +
    guides(fill = guide_legend(nrow = 2))
}

ggsave(file.path(opt$outdir, "dmr_counts_Tier1.png"),
       plot_dmr_counts(seq_t1$dmr, "Tier1", METHOD_COLORS), width = 14, height = 12, dpi = 300)
ggsave(file.path(opt$outdir, "dmr_counts_Tier2.png"),
       plot_dmr_counts(seq_t2$dmr, "Tier2", METHOD_COLORS_EPIC), width = 14, height = 12, dpi = 300)

plot_dmr_width <- function(dmr_list, tier_label, method_col) {
  width_df <- bind_rows(lapply(names(dmr_list), function(m) {
    dmr <- dmr_list[[m]]
    if (is.null(dmr) || length(dmr) == 0 || !m %in% names(method_col)) return(NULL)
    data.frame(method = m, width_bp = width(dmr))
  })) |>
    dplyr::mutate(method = factor(method, levels = names(method_col)))

  ggplot(width_df, aes(x = method, y = width_bp, fill = method)) +
    geom_violin(alpha = 0.8, trim = TRUE, scale = "width") +
    geom_boxplot(width = 0.1, outlier.shape = NA, fill = "white", alpha = 0.8) +
    scale_fill_manual(values = method_col) +
    scale_y_log10(labels = scales::comma) +
    labs(title = paste("DMR Width Distribution:", tier_label), x = NULL, y = "DMR width (bp, log10)") +
    theme_bw() +
    theme(legend.position = "none", plot.title = element_text(hjust = 0.5, size = 26),
          axis.text = element_text(size = 26), axis.title = element_text(size = 26), text = element_text(size = 26),
          axis.text.x = element_text(colour = method_col[levels(width_df$method)]))
}

ggsave(file.path(opt$outdir, "dmr_width_Tier1.png"),
       plot_dmr_width(seq_t1$dmr, "Tier1", METHOD_COLORS), width = 14, height = 12, dpi = 300)
ggsave(file.path(opt$outdir, "dmr_width_Tier2.png"),
       plot_dmr_width(seq_t2$dmr, "Tier2", METHOD_COLORS_EPIC), width = 14, height = 12, dpi = 300)

jaccard_dmr_t1 <- build_jaccard_mat(seq_t1$dmr, jaccard_dmr)
jaccard_dmr_t2 <- build_jaccard_mat(seq_t2$dmr, jaccard_dmr)
write_jaccard(jaccard_dmr_t1, file.path(opt$datadir, "DMRcate_DMR_Jaccard_Tier1.tsv"))
write_jaccard(jaccard_dmr_t2, file.path(opt$datadir, "DMRcate_DMR_Jaccard_Tier2.tsv"))
plot_jaccard_heatmap(jaccard_dmr_t1, "Tier1", METHOD_COLORS, "DMR")
plot_jaccard_heatmap(jaccard_dmr_t2, "Tier2", METHOD_COLORS_EPIC, "DMR")

# ---- 8. Supplementary Figure 9B-E -- threshold-free rank recovery (ROC/AUC) --

cat("[8/8] Generating Supplementary Figure 9B-E (rank-recovery ROC/AUC)...\n")

# Fast exact ROC/AUC from one sort (O(n log n)).
fast_roc <- function(labels, score, grid = seq(0, 1, by = 0.001)) {
  ok <- !is.na(labels) & !is.na(score)
  labels <- labels[ok]; score <- score[ok]
  o  <- order(score, decreasing = TRUE)
  s  <- score[o]; lab <- labels[o]
  tp <- cumsum(lab); fp <- cumsum(!lab)
  P  <- tp[length(tp)]; N <- fp[length(fp)]
  if (P == 0 || N == 0) return(NULL)
  last_of_tie <- c(which(diff(s) != 0), length(s))
  fpr <- c(0, fp[last_of_tie] / N)
  tpr <- c(0, tp[last_of_tie] / P)
  auc <- sum(diff(fpr) * (head(tpr, -1) + tail(tpr, -1)) / 2)
  curve <- approx(fpr, tpr, xout = grid, ties = max, rule = 2)
  list(auc = auc, curve = data.frame(fpr = curve$x, tpr = curve$y))
}

plot_roc_vs_reference <- function(dml_list, reference, tier_label, method_col) {
  ref_df <- data.frame(
    cpg_id         = paste0(dml_list[[reference]]$chr, ":", dml_list[[reference]]$pos),
    is_dmc         = !is.na(dml_list[[reference]]$fdrs) &
      dml_list[[reference]]$fdrs < FDR_CUTOFF &
      abs(dml_list[[reference]]$delta_beta) >= DELTA_CUTOFF,
    delta_beta_ref = dml_list[[reference]]$delta_beta
  )

  methods_plot <- setdiff(names(dml_list), reference)

  res <- lapply(methods_plot, function(m) {
    df <- data.frame(cpg_id     = paste0(dml_list[[m]]$chr, ":", dml_list[[m]]$pos),
                     fdrs       = dml_list[[m]]$fdrs,
                     delta_beta = dml_list[[m]]$delta_beta)
    merged <- inner_join(ref_df, df, by = "cpg_id")
    # Direction-aware score: positive only if the direction agrees with the
    # reference platform.
    score <- -log10(merged$fdrs + 1e-300) *
      sign(merged$delta_beta) * sign(merged$delta_beta_ref)
    r <- fast_roc(merged$is_dmc, score)
    if (is.null(r)) return(NULL)
    list(curve = cbind(method = m, r$curve),
         auc   = data.frame(Tier = tier_label, Reference = reference, Method = m,
                            AUC = r$auc, n_CpGs = nrow(merged),
                            n_ref_DMCs = sum(merged$is_dmc)))
  })
  res <- Filter(Negate(is.null), res)

  roc_df <- bind_rows(lapply(res, `[[`, "curve"))
  auc_df <- bind_rows(lapply(res, `[[`, "auc"))
  label_map <- setNames(sprintf("%s (AUC = %.3f)", auc_df$Method, auc_df$AUC), auc_df$Method)

  p <- ggplot(roc_df, aes(x = fpr, y = tpr, color = method, group = method)) +
    geom_line(linewidth = 1.2) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
    scale_color_manual(values = method_col[auc_df$Method], labels = label_map[auc_df$Method]) +
    scale_x_continuous(labels = scales::percent) +
    scale_y_continuous(labels = scales::percent) +
    labs(title = paste0("DMC Recovery vs. ", reference, ": ", tier_label),
         subtitle = bquote("Score = " -log[10](FDR) %*% "direction concordance with" ~ .(reference)),
         x = "False Positive Rate (1-Specificity)", y = "True Positive Rate (Sensitivity)",
         color = NULL) +
    theme_bw() +
    theme(legend.position = c(0.7, 0.3),
          plot.title = element_text(face = "bold", hjust = 0.5, size = 26),
          plot.subtitle = element_text(hjust = 0.5, size = 18),
          axis.text = element_text(size = 26), axis.title = element_text(size = 26),
          text = element_text(size = 26))

  ggsave(file.path(opt$outdir, paste0("roc_vs_", reference, "_", tier_label, ".png")),
         p, width = 14, height = 12, dpi = 300)
  auc_df
}

auc_all <- bind_rows(lapply(names(METHOD_PREFIX), function(ref)
  plot_roc_vs_reference(seq_t1$dml, reference = ref, tier_label = "Tier1",
                        method_col = METHOD_COLORS)))
fwrite(as.data.table(auc_all), file.path(opt$datadir, "ROC_AUC_Tier1.tsv"), sep = "\t")
print(auc_all)

# ---- Save session information -----------------------------------------------

writeLines(capture.output(sessionInfo()), file.path(opt$datadir, "sessionInfo.txt"))

cat("\nDone.\n")
cat("  DML/DMC/DMR tables : ", normalizePath(opt$datadir), "\n", sep = "")
cat("  Figures            : ", normalizePath(opt$outdir), "\n", sep = "")
