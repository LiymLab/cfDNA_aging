library(dplyr)

###############################################################################
# Select age-associated DMCTs and compare TCA with EWAS
###############################################################################

normalize_tca_cpg <- function(cpg) {
    cpg <- trimws(as.character(cpg))
    if (anyNA(cpg) || any(!grepl("^chr[^:[:space:]]+:[0-9]+$", cpg))) {
        stop("CpG IDs must be hg38 1-based chr:position coordinates.")
    }
    chr <- sub(":.*$", "", cpg)
    chr[chr == "chrMT"] <- "chrM"
    pos <- suppressWarnings(as.integer(sub("^[^:]+:", "", cpg)))
    if (anyNA(pos) || any(pos < 1L)) stop("Invalid CpG positions.")
    paste0(chr, ":", pos)
}

bh_valid <- function(p) {
    if (!is.numeric(p) || any(!is.na(p) & (!is.finite(p) | p < 0 | p > 1))) {
        stop("Non-missing TCA P values must be finite numbers in [0, 1].")
    }
    adjusted <- rep(NA_real_, length(p))
    tested <- !is.na(p)
    adjusted[tested] <- p.adjust(p[tested], method = "BH")
    adjusted
}

select_tca_dmcts <- function(results, ewas_significant_cpgs, alpha = 0.05) {
    marginal <- results$marginal_conditional_p
    joint <- results$joint_p
    if (is.null(rownames(marginal)) || is.null(names(joint))) {
        stop("TCA P values must retain their CpG IDs.")
    }
    cpg <- normalize_tca_cpg(rownames(marginal))
    joint_cpg <- normalize_tca_cpg(names(joint))
    if (anyDuplicated(cpg) || anyDuplicated(joint_cpg) || !setequal(cpg, joint_cpg)) {
        stop("The joint and marginal results must contain the same unique CpG IDs.")
    }

    groups <- sub("[.]age$", "", colnames(marginal))
    if (length(groups) != ncol(marginal) || anyDuplicated(groups)) {
        stop("Marginal P values must have unique cell-group column names.")
    }
    joint <- unname(joint[match(cpg, joint_cpg)])
    joint_fdr <- bh_valid(joint)
    hit_rows <- which(joint_fdr < alpha)
    joint_hits <- cpg[hit_rows]

    # Assign joint-test hits to the group(s) with the smallest raw marginal P.
    # Retain exact ties and report joint hits with no valid marginal result.
    marginal_hits <- marginal[hit_rows, , drop = FALSE]
    if (!is.numeric(marginal_hits) ||
        any(!is.na(marginal_hits) &
            (!is.finite(marginal_hits) | marginal_hits < 0 | marginal_hits > 1))) {
        stop("Non-missing marginal P values must be finite numbers in [0, 1].")
    }
    assigned <- rowSums(!is.na(marginal_hits)) > 0L
    minimum <- rep(NA_real_, length(hit_rows))
    if (any(assigned)) {
        minimum[assigned] <- apply(marginal_hits[assigned, , drop = FALSE], 1L,
                                   min, na.rm = TRUE)
    }
    assignments <- if (length(hit_rows)) {
        which(marginal_hits == minimum, arr.ind = TRUE)
    } else {
        matrix(integer(0), nrow = 0L, ncol = 2L)
    }
    dmcts <- data.frame(
        CpG = joint_hits[assignments[, 1L]],
        Group = groups[assignments[, 2L]],
        Joint_P = joint[hit_rows[assignments[, 1L]]],
        Joint_FDR = joint_fdr[hit_rows[assignments[, 1L]]],
        Marginal_P = marginal_hits[assignments]
    )

    ewas_hits <- unique(normalize_tca_cpg(ewas_significant_cpgs))
    shared <- intersect(joint_hits, ewas_hits)
    list(
        dmct_cpgs = joint_hits,
        dmcts = dmcts,
        unassigned_dmct_cpgs = joint_hits[!assigned],
        group_counts = data.frame(
            Group = groups,
            DMCTs = tabulate(assignments[, 2L], nbins = length(groups))
        ),
        joint = data.frame(CpG = cpg, P = joint, FDR = joint_fdr),
        tested_cpgs = cpg[!is.na(joint_fdr)],
        overlap = list(
            shared = shared,
            tca_only = setdiff(joint_hits, ewas_hits),
            ewas_only = setdiff(ewas_hits, joint_hits),
            counts = c(TCA = length(joint_hits), EWAS = length(ewas_hits),
                       Shared = length(shared))
        )
    )
}


###############################################################################
# Test GO and KEGG enrichment with CpG-count weighting
###############################################################################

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

enrich_tca_groups <- function(selection) {
    # Use the same mapped TCA background for all cell groups.
    tested <- selection$tested_cpgs
    if (!length(tested)) stop("There are no valid joint TCA tests.")
    chr <- sub(":.*$", "", tested)
    pos <- as.integer(sub("^[^:]+:", "", tested))
    txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene::TxDb.Hsapiens.UCSC.hg38.knownGene
    chrom_lengths <- GenomeInfoDb::seqlengths(txdb)
    if (any(pos > unname(chrom_lengths[chr]), na.rm = TRUE)) {
        stop("A CpG position exceeds its hg38 chromosome length.")
    }
    transcripts <- GenomicFeatures::transcripts(txdb)
    supported <- chr %in% names(chrom_lengths) &
        chr %in% as.character(GenomeInfoDb::seqnames(transcripts))
    if (!any(supported)) stop("No tested CpGs are on chromosomes with an annotated TSS.")

    ranges <- GenomicRanges::GRanges(
        seqnames = chr[supported],
        ranges = IRanges::IRanges(start = pos[supported], width = 1L)
    )
    annotation <- as.data.frame(ChIPseeker::annotatePeak(
        ranges, TxDb = txdb, annoDb = "org.Hs.eg.db", verbose = FALSE
    ))
    cpg_map <- data.frame(
        CpG = paste0(annotation$seqnames, ":", annotation$start),
        ENTREZID = as.character(annotation$geneId)
    ) %>%
        filter(!is.na(ENTREZID), grepl("^[0-9]+$", ENTREZID)) %>%
        distinct()
    if (!nrow(cpg_map) || anyDuplicated(cpg_map$CpG)) {
        stop("Missing or duplicated CpG annotations.")
    }
    gene_background <- cpg_map %>%
        count(ENTREZID, name = "n_tested_cpg") %>%
        arrange(ENTREZID)

    # GO ancestors are included; KEGG annotations are retrieved online.
    orgdb <- org.Hs.eg.db::org.Hs.eg.db
    go_genes <- intersect(gene_background$ENTREZID, AnnotationDbi::keys(orgdb, keytype = "ENTREZID"))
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
    kegg_mapping <- limma::getGeneKEGGLinks(species.KEGG = "hsa", convert = TRUE) %>%
        filter(!is.na(GeneID), !is.na(PathwayID)) %>%
        transmute(ENTREZID = as.character(GeneID), ID = sub("^path:", "", PathwayID)) %>%
        distinct()
    kegg_terms <- limma::getKEGGPathwayNames(species.KEGG = "hsa", remove.qualifier = TRUE) %>%
        transmute(ID = sub("^path:", "", PathwayID), Description) %>%
        distinct(ID, .keep_all = TRUE)

    # Fit a separate probability-weighting function for each group.
    # Maksimovic et al. (2021), https://doi.org/10.1186/s13059-021-02388-x
    mapped_hits <- left_join(selection$dmcts, cpg_map, by = "CpG")
    results <- lapply(selection$group_counts$Group, function(group) {
        hits <- mapped_hits$ENTREZID[mapped_hits$Group == group]
        stats <- gene_background
        stats$hit <- stats$ENTREZID %in% hits
        counts <- stats$n_tested_cpg
        indicator <- as.integer(stats$hit)

        if (length(unique(indicator)) == 1L || length(unique(counts)) == 1L) {
            stats$selection_weight <- rep(mean(indicator), nrow(stats))
        } else {
            order_by_count <- order(counts)
            weights <- numeric(nrow(stats))
            weights[order_by_count] <- limma::tricubeMovingAverage(
                indicator[order_by_count], span = 0.5
            )
            stats$selection_weight <- ave(weights, counts, FUN = mean)
        }
        if (any(!is.finite(stats$selection_weight) |
                stats$selection_weight < 0 | stats$selection_weight > 1)) {
            stop("Invalid fitted selection probabilities for ", group)
        }

        # BH is applied separately to GO and KEGG within each group.
        list(
            GO = test_gene_sets(go_mapping, go_terms, stats),
            KEGG = test_gene_sets(kegg_mapping, kegg_terms, stats)
        )
    })
    names(results) <- selection$group_counts$Group
    list(
        by_group = results,
        gene_background = gene_background,
        unmapped_dmcts = filter(mapped_hits, is.na(ENTREZID))
    )
}


###############################################################################
# Run downstream analysis on existing TCA results
###############################################################################

# tca_results: a named list containing joint_p (named numeric vector)
# and marginal_conditional_p (CpG-by-group matrix with columns such as Group_01.age).
# ewas_significant_cpgs: vector of significant EWAS CpG coordinates.
run_tca_dmct_analysis <- function(tca_results, ewas_significant_cpgs) {
    selection <- select_tca_dmcts(tca_results, ewas_significant_cpgs)
    list(selection = selection, enrichment = enrich_tca_groups(selection))
}
