#!/usr/bin/env Rscript

###############################################################################
# Configuration and dependencies
###############################################################################

# Edit the example paths locally. All coordinates are hg38, 1-based chr:position.
# Run EWAS_call.R and point Batch_and_depth to its tab-delimited output.
# The primary table contains CpG, Estimate, and P. Legacy logFC and P.Value
# columns are also accepted. The sex-only table contains CpG and raw P values.
# To also include the cell-composition sensitivity analysis, uncomment its row.
ewas_files <- c(
    Sex_only = "data/ewas_sex.tsv",
    # Cell_composition = "data/ewas_sex_cell_composition.tsv",
    Batch_and_depth = "EWAS_result.txt"
)
# Age tables: sample_id and age. Matrix TSVs: CpG IDs in the first column
# and sample IDs in the header. Discovery methylation can be limited to EWAS hits.
discovery_age_file <- "data/discovery_age.tsv"
discovery_methylation_file <- "data/discovery_methylation.tsv"
validation_inputs <- data.frame(
    Dataset = c("GSE186458", "BGI"),
    Age = c("data/gse186458_age.tsv", "data/bgi_age.tsv"),
    Methylation = c("data/gse186458_methylation.tsv", "data/bgi_methylation.tsv"),
    Depth = c("data/gse186458_depth.tsv", "data/bgi_depth.tsv"),
    Low_depth_limit = c(5L, 20L)
)
output_dir <- "results"
cpg_alpha <- 0.05

required <- c(
    "limma", "dplyr", "GenomicRanges", "IRanges", "GenomeInfoDb",
    "GenomicFeatures", "ChIPseeker", "TxDb.Hsapiens.UCSC.hg38.knownGene",
    "AnnotationDbi", "org.Hs.eg.db", "GO.db", "BiasedUrn"
)
missing_packages <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
    stop("Missing R packages: ", paste(missing_packages, collapse = ", "))
}
suppressPackageStartupMessages(library(dplyr))

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write_tsv <- function(x, filename) {
    write.table(x, file.path(output_dir, filename), sep = "\t",
                row.names = FALSE, quote = FALSE)
}

###############################################################################
# Read the EWAS results
###############################################################################

normalize_cpg <- function(cpg) {
    cpg <- trimws(cpg)
    if (anyNA(cpg) || any(!grepl("^chr[^:[:space:]]+:[0-9]+$", cpg))) {
        stop("CpG IDs must use chr:position format.")
    }
    chr <- sub(":.*$", "", cpg)
    chr[chr == "chrMT"] <- "chrM"
    pos <- suppressWarnings(as.integer(sub("^[^:]+:", "", cpg)))
    if (anyNA(pos) || any(pos < 1L)) stop("Invalid CpG positions.")
    paste0(chr, ":", pos)
}

read_ewas <- function(path) {
    x <- read.delim(path, check.names = FALSE, colClasses = "character",
                    na.strings = c("", "NA", "NaN"))
    p_column <- intersect(c("P", "P.Value"), names(x))
    if (!"CpG" %in% names(x) || !length(p_column)) {
        stop("Expected CpG and a raw P-value column (P.Value or P).")
    }
    raw_p <- x[[p_column[1L]]]
    x$P <- suppressWarnings(as.numeric(raw_p))
    if (any(!is.na(raw_p) & (!is.finite(x$P) | x$P < 0 | x$P > 1))) {
        stop("Non-missing raw P values must be finite numbers in [0, 1].")
    }
    x <- x[is.finite(x$P), , drop = FALSE]
    if (!nrow(x)) stop("No valid EWAS P values in ", path)
    x$CpG <- normalize_cpg(x$CpG)
    if (anyDuplicated(x$CpG)) stop("Duplicate tested CpG coordinates in ", path)
    x
}

models <- lapply(ewas_files, read_ewas)
primary <- models$Batch_and_depth
effect_column <- intersect(c("Estimate", "logFC"), names(primary))
if (!length(effect_column)) {
    stop("The primary EWAS table must contain Estimate (or legacy logFC).")
}
# Retain the downstream output column name for existing plotting scripts.
primary$logFC <- as.numeric(primary[[effect_column[1L]]])
primary$Bonferroni_P <- p.adjust(primary$P, method = "bonferroni")
tested <- primary %>%
    transmute(CpG, P, logFC, Bonferroni_P, significant = Bonferroni_P <= cpg_alpha,
              chr = sub(":.*$", "", CpG), pos = as.integer(sub("^[^:]+:", "", CpG)))

###############################################################################
# Compare EWAS models: Q-Q data, matched P values and Bonferroni-significant overlap
###############################################################################

neg_log10 <- function(p) -log10(pmax(p, .Machine$double.xmin))

qq_data <- bind_rows(lapply(models, function(x) {
    n <- nrow(x)
    data.frame(Expected = neg_log10((seq_len(n) - 0.5) / n),
               Observed = neg_log10(sort(x$P)))
}), .id = "Model")
write_tsv(qq_data, "qq_data.tsv")

p_pairs <- bind_rows(lapply(models[-1L], function(x) {
    baseline <- transmute(models$Sex_only, CpG, Baseline = neg_log10(P))
    adjusted <- transmute(x, CpG, Adjusted = neg_log10(P))
    inner_join(baseline, adjusted, by = "CpG")
}), .id = "Adjusted_model")
write_tsv(p_pairs, "matched_ewas_p_values.tsv")

safe_cor <- function(x, y) {
    if (length(x) < 2L || length(unique(x)) < 2L || length(unique(y)) < 2L) {
        return(NA_real_)
    }
    cor(x, y, method = "pearson")
}
p_comparison <- p_pairs %>% group_by(Adjusted_model) %>%
    summarise(n_CpG = n(), Pearson_r = safe_cor(Baseline, Adjusted), .groups = "drop")
write_tsv(p_comparison, "ewas_p_value_comparison.tsv")

# Count the occupied cells of a common 250 by 250 grid in both comparisons.
grid_width <- max(1, p_pairs$Baseline, p_pairs$Adjusted) / 250
p_density <- p_pairs %>%
    mutate(
        Baseline_bin = pmin(250L, floor(Baseline / grid_width) + 1L),
        Adjusted_bin = pmin(250L, floor(Adjusted / grid_width) + 1L),
        Baseline_center = (Baseline_bin - 0.5) * grid_width,
        Adjusted_center = (Adjusted_bin - 0.5) * grid_width
    ) %>%
    count(Adjusted_model, Baseline_center, Adjusted_center, name = "n_CpG")
write_tsv(p_density, "ewas_p_value_density.tsv")


bonferroni_hits <- lapply(models, function(x) x$CpG[p.adjust(x$P, method = "bonferroni") <= cpg_alpha])
model_groups <- c(as.list(names(bonferroni_hits)), combn(names(bonferroni_hits), 2L, simplify = FALSE))
if (length(bonferroni_hits) > 2L) {
    model_groups <- c(model_groups, list(names(bonferroni_hits)))
}
overlap <- bind_rows(lapply(model_groups, function(group) {
    data.frame(Models = paste(group, collapse = " & "),
               n_CpG = length(Reduce(intersect, bonferroni_hits[group])))
}))
write_tsv(overlap, "ewas_bonferroni_overlap.tsv")

###############################################################################
# Map tested CpGs to genes and construct the gene background
###############################################################################

txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene::TxDb.Hsapiens.UCSC.hg38.knownGene
chrom_lengths <- GenomeInfoDb::seqlengths(txdb)
if (any(tested$pos > unname(chrom_lengths[tested$chr]), na.rm = TRUE)) {
    stop("A CpG position exceeds its hg38 chromosome length.")
}

transcripts <- GenomicFeatures::transcripts(txdb)
mapped_chrom <- tested$chr %in% names(chrom_lengths) &
    tested$chr %in% as.character(GenomeInfoDb::seqnames(transcripts))
if (!any(mapped_chrom)) stop("No tested CpGs are on chromosomes with an annotated TSS.")

cpg_ranges <- GenomicRanges::GRanges(
    seqnames = tested$chr[mapped_chrom],
    ranges = IRanges::IRanges(start = tested$pos[mapped_chrom], width = 1L)
)
annotation <- as.data.frame(ChIPseeker::annotatePeak(
    cpg_ranges, TxDb = txdb, annoDb = "org.Hs.eg.db",
    tssRegion = c(-1000, 1000), verbose = FALSE
))
# Apply the same annotation to significant CpGs and the tested background.
cpg_map <- data.frame(
    CpG = paste0(annotation$seqnames, ":", annotation$start),
    ENTREZID = as.character(annotation$geneId),
    Gene = as.character(annotation$SYMBOL),
    GENENAME = as.character(annotation$GENENAME),
    Feature = as.character(annotation$annotation)
) %>%
    filter(!is.na(ENTREZID), grepl("^[0-9]+$", ENTREZID)) %>%
    distinct()
if (!nrow(cpg_map) || anyDuplicated(cpg_map$CpG)) {
    stop("Missing or duplicated CpG annotations. Check the annotation output.")
}

gene_stats <- cpg_map %>%
    inner_join(select(tested, CpG, significant), by = "CpG") %>%
    group_by(ENTREZID) %>%
    summarise(n_tested_cpg = n(), hit = any(significant), .groups = "drop") %>%
    arrange(ENTREZID)
if (!nrow(gene_stats)) stop("No tested CpGs mapped to a background gene.")

###############################################################################
# Autosomal genomic distribution and genomic feature enrichment
###############################################################################

# Bonferroni correction includes all tested CpGs before selecting autosomes.
autosomal <- data.frame(
    CpG = paste0(annotation$seqnames, ":", annotation$start),
    Feature = as.character(annotation$annotation)
) %>%
    inner_join(select(tested, CpG, chr, significant), by = "CpG") %>%
    filter(chr %in% paste0("chr", 1:22), !is.na(Feature))

feature_counts <- autosomal %>%
    filter(significant) %>%
    mutate(Feature = case_when(
        grepl("^Promoter", Feature) ~ Feature,
        TRUE ~ sub(" [(].*$", "", Feature)
    )) %>%
    count(Feature, name = "Count") %>%
    mutate(Percent = 100 * Count / sum(Count))
write_tsv(feature_counts, "significant_cpg_genomic_distribution.tsv")

region_tests <- bind_rows(lapply(c("Promoter", "Intron"), function(region) {
    in_region <- grepl(region, autosomal$Feature)
    hit <- autosomal$significant
    counts <- table(factor(hit, levels = c(TRUE, FALSE)),
                    factor(in_region, levels = c(TRUE, FALSE)))
    p <- if (all(rowSums(counts) > 0) && all(colSums(counts) > 0)) {
        fisher.test(counts)$p.value
    } else {
        NA_real_
    }
    data.frame(
        Region = region,
        Tested_in = sum(in_region), Tested_out = sum(!in_region),
        Significant_in = counts[1L, 1L], Significant_out = counts[1L, 2L],
        Nonsignificant_in = counts[2L, 1L], Nonsignificant_out = counts[2L, 2L],
        Fisher_P = p
    )
}))
write_tsv(region_tests, "promoter_intron_enrichment.tsv")

###############################################################################
# Estimate the gene selection probability and test gene sets
###############################################################################

# GOmeth-style weighting, adapted from Maksimovic et al. (2021).
# https://doi.org/10.1186/s13059-021-02388-x
# Smooth binary gene hits by the number of tested CpGs assigned to each gene.
# Use the fitted probabilities to account for CpG count bias in enrichment.
hits <- as.integer(gene_stats$hit)
counts <- gene_stats$n_tested_cpg
if (length(unique(hits)) == 1L || length(unique(counts)) == 1L) {
    gene_stats$selection_weight <- rep(mean(hits), length(hits))
} else {
    count_order <- order(counts)
    weights <- numeric(length(hits))
    weights[count_order] <- limma::tricubeMovingAverage(hits[count_order], span = 0.5)
    gene_stats$selection_weight <- ave(weights, counts, FUN = mean)
}
if (any(!is.finite(gene_stats$selection_weight) |
        gene_stats$selection_weight < 0 | gene_stats$selection_weight > 1)) {
    stop("Invalid fitted gene selection probabilities.")
}

test_gene_sets <- function(mapping, terms, gene_stats) {
    mapping <- mapping %>%
        filter(ENTREZID %in% gene_stats$ENTREZID, ID %in% terms$ID) %>%
        distinct(ENTREZID, ID)
    if (!nrow(mapping)) stop("No gene sets overlap the tested-gene background.")

    members <- split(match(mapping$ENTREZID, gene_stats$ENTREZID), mapping$ID)
    background_size <- nrow(gene_stats)
    n_draws <- sum(gene_stats$hit)
    probabilities <- pmax(gene_stats$selection_weight, .Machine$double.eps)
    sizes <- lengths(members)
    observed <- vapply(members, function(i) sum(gene_stats$hit[i]), integer(1))
    pvalues <- rep(1, length(members))

    for (j in seq_along(members)) {
        inside <- members[[j]]
        outside_size <- background_size - sizes[j]
        lower_bound <- max(0, n_draws - outside_size)
        if (observed[j] <= lower_bound) next

        odds <- mean(probabilities[inside]) / mean(probabilities[-inside])
        pvalues[j] <- BiasedUrn::pWNCHypergeo(
            observed[j] - 1L, m1 = sizes[j], m2 = outside_size,
            n = n_draws, odds = odds, lower.tail = FALSE
        )
    }
    if (any(!is.finite(pvalues) | pvalues < 0 | pvalues > 1)) {
        stop("Invalid Wallenius enrichment P values.")
    }

    data.frame(
        ID = names(members), N = unname(sizes), DE = unname(observed),
        P.DE = pvalues, FDR = p.adjust(pvalues, method = "BH")
    ) %>%
        left_join(terms, by = "ID") %>%
        relocate(Description, .after = ID) %>%
        arrange(FDR, P.DE, ID)
}

###############################################################################
# GO enrichment (BP, CC and MF share one BH adjustment)
###############################################################################

orgdb <- org.Hs.eg.db::org.Hs.eg.db
go_genes <- intersect(gene_stats$ENTREZID, AnnotationDbi::keys(orgdb, keytype = "ENTREZID"))
if (!length(go_genes)) {
  stop("None of the background Entrez genes is present in org.Hs.eg.db.")
}
go_mapping <- suppressMessages(AnnotationDbi::select(
  orgdb, keys = go_genes, keytype = "ENTREZID", columns = "GOALL"
)) %>%
  filter(!is.na(GOALL)) %>%
  transmute(ENTREZID, ID = GOALL) %>%
  distinct()
go_db <- GO.db::GO.db
go_ids <- intersect(unique(go_mapping$ID), AnnotationDbi::keys(go_db, keytype = "GOID"))
if (!length(go_ids)) {
  stop("No GO term from the background genes is present in GO.db.")
}
go_terms <- suppressMessages(AnnotationDbi::select(
  go_db, keys = go_ids, keytype = "GOID", columns = c("TERM", "ONTOLOGY")
)) %>%
  filter(!is.na(TERM)) %>%
  transmute(ID = GOID, Description = TERM, Ontology = ONTOLOGY) %>%
  distinct(ID, .keep_all = TRUE)
go_results <- test_gene_sets(go_mapping, go_terms, gene_stats)
write_tsv(go_results, "GO_enrichment.tsv")

###############################################################################
# Human KEGG enrichment (separate BH adjustment)
###############################################################################

# The KEGG mapping and pathway names are retrieved online by limma.
kegg_mapping <- limma::getGeneKEGGLinks(species.KEGG = "hsa", convert = TRUE) %>%
  filter(!is.na(GeneID), !is.na(PathwayID)) %>%
  transmute(ENTREZID = as.character(GeneID), ID = sub("^path:", "", PathwayID)) %>%
  distinct()
kegg_terms <- limma::getKEGGPathwayNames(species.KEGG = "hsa", remove.qualifier = TRUE) %>%
  transmute(ID = sub("^path:", "", PathwayID), Description) %>%
  distinct(ID, .keep_all = TRUE)
kegg_results <- test_gene_sets(kegg_mapping, kegg_terms, gene_stats)
write_tsv(kegg_results, "KEGG_enrichment.tsv")

###############################################################################
# Trace the leading KEGG pathways back to their significant CpGs
###############################################################################

top_kegg <- kegg_results %>%
    filter(DE > 0) %>%
    arrange(P.DE, ID) %>%
    slice_head(n = 5L) %>%
    select(ID, Description)
top_kegg_cpgs <- cpg_map %>%
    inner_join(select(filter(tested, significant), CpG, Bonferroni_P, logFC),
               by = "CpG") %>%
    merge(inner_join(kegg_mapping, top_kegg, by = "ID"), by = "ENTREZID") %>%
    arrange(match(ID, top_kegg$ID), Bonferroni_P, CpG)
write_tsv(top_kegg_cpgs, "kegg_top5_cpg_details.tsv")

###############################################################################
# Validate EWAS hits in two external methylation cohorts
###############################################################################

read_cpg_matrix <- function(path) {
    x <- as.matrix(read.delim(
        path, row.names = 1L, check.names = FALSE,
        colClasses = c("character", "numeric"), na.strings = c("NA", "*", "")
    ))
    rownames(x) <- normalize_cpg(rownames(x))
    if (anyDuplicated(rownames(x)) || anyDuplicated(colnames(x))) {
        stop("Duplicated CpG or sample IDs in ", path)
    }
    x
}

read_age <- function(path, sample_ids) {
    x <- read.delim(path, colClasses = c(sample_id = "character"))
    if (!all(c("sample_id", "age") %in% names(x)) ||
        anyNA(x$sample_id) || anyDuplicated(x$sample_id) || !is.numeric(x$age)) {
        stop("Expected unique sample_id values and a numeric age column in ", path)
    }
    x$age[match(sample_ids, x$sample_id)]
}

age_correlations <- function(methylation, age) {
    results <- vapply(seq_len(nrow(methylation)), function(i) {
        values <- methylation[i, ]
        keep <- is.finite(age) & is.finite(values)
        x <- age[keep]
        y <- values[keep]
        r <- safe_cor(x, y)
        p <- if (length(x) > 2L && is.finite(r)) {
            cor.test(x, y, method = "pearson")$p.value
        } else {
            NA_real_
        }
        c(N = length(x), R = r, P = p)
    }, numeric(3))
    data.frame(CpG = as.character(rownames(methylation)), t(results), row.names = NULL)
}

# Compare external Pearson directions to discovery Pearson directions.
# Discovery EWAS effect sizes are retained separately for the rank-sum analysis.
discovery_meth <- read_cpg_matrix(discovery_methylation_file)
discovery_hits <- intersect(tested$CpG[tested$significant], rownames(discovery_meth))
discovery_cor <- age_correlations(
    discovery_meth[discovery_hits, , drop = FALSE],
    read_age(discovery_age_file, colnames(discovery_meth))
)
names(discovery_cor)[2:4] <- c("Discovery_N", "Discovery_R", "Discovery_P")

validate_cohort <- function(input) {
    meth <- read_cpg_matrix(input$Methylation)
    depth <- read_cpg_matrix(input$Depth)
    age <- read_age(input$Age, colnames(meth))
    samples <- colnames(meth)[is.finite(age)]
    if (!length(samples) || !all(samples %in% colnames(depth))) {
        stop("Age-matched samples must be represented in the depth matrix for ", input$Dataset)
    }

    # Keep the original depth rule: count entries below 30 in the depth matrix.
    # GSE186458 allows fewer than 5 such entries per CpG; BGI allows fewer than 20.
    passing <- rownames(depth)[rowSums(depth < 30, na.rm = TRUE) < input$Low_depth_limit]
    cpg <- intersect(intersect(tested$CpG[tested$significant], passing), rownames(meth))
    age_correlations(meth[cpg, samples, drop = FALSE], age[match(samples, colnames(meth))]) %>%
        left_join(discovery_cor, by = "CpG") %>%
        left_join(select(tested, CpG, logFC, Bonferroni_P), by = "CpG") %>%
        mutate(
            Dataset = input$Dataset,
            Concordant = sign(R) == sign(Discovery_R),
            Nominal_significant = P < cpg_alpha,
            Validated = if_else(is.na(P) | is.na(Concordant), NA,
                                Nominal_significant & Concordant)
        )
}
validation <- bind_rows(lapply(seq_len(nrow(validation_inputs)), function(i) {
    validate_cohort(validation_inputs[i, , drop = FALSE])
}))
write_tsv(validation, "external_cpg_validation.tsv")

validation_summary <- validation %>%
    group_by(Dataset) %>%
    summarise(
        Coverage_eligible = n(),
        Pearson_tested = sum(!is.na(P)),
        Direction_comparable = sum(!is.na(Concordant)),
        Direction_concordant = sum(Concordant, na.rm = TRUE),
        Nominally_significant = sum(Nominal_significant, na.rm = TRUE),
        Validated = sum(Validated, na.rm = TRUE),
        .groups = "drop"
    )
write_tsv(validation_summary, "external_validation_summary.tsv")

# Compare discovery effect magnitudes and adjusted significance between
# validated and nonvalidated CpGs in the GSE186458 cohort.
gse_validation <- validation %>% filter(Dataset == "GSE186458", !is.na(Validated))
wilcoxon_summary <- bind_rows(lapply(c("Absolute_logFC", "Negative_log10_Bonferroni_P"),
                                    function(metric) {
    value <- if (metric == "Absolute_logFC") {
        abs(gse_validation$logFC)
    } else {
        neg_log10(gse_validation$Bonferroni_P)
    }
    x <- value[gse_validation$Validated & is.finite(value)]
    y <- value[!gse_validation$Validated & is.finite(value)]
    p <- if (length(x) && length(y) && length(unique(c(x, y))) > 1L) {
        wilcox.test(x, y)$p.value
    } else {
        NA_real_
    }
    data.frame(Metric = metric, Validated_n = length(x), Nonvalidated_n = length(y),
               Validated_mean = mean(x), Nonvalidated_mean = mean(y),
               Validated_SD = sd(x), Nonvalidated_SD = sd(y), Wilcoxon_P = p)
}))
write_tsv(wilcoxon_summary, "gse186458_validation_group_comparison.tsv")
