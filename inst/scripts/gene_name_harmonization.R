## The gene-symbol harmonization helper actually used (via its console-logged
## invocation, `check_gene_names(df = ..., mapping = ..., colname = "Gene")`)
## to build the bundled background_MGI and background_GGI_Reactome snapshots
## (see build_background_MGI.R/build_background_GGI_Reactome.R). Maps gene symbols/
## aliases to current Ensembl/HGNC gene names via biomaRt, dropping genes with
## no mapping and keeping all candidates for multi-mapping aliases.
##
## check_gene_names() is useful when original data are gene names, and you
## want to check and transform gene names to the official version.
## gene_ensembl2name() is useful when original data are Ensembl IDs, and you
## want to transform to official gene names (not used by background_MGI/
## background_GGI_Reactome, kept here as the companion function).
check_gene_names <- function(df, mapping = NULL, colname = "gene") {
    if (is.null(mapping)) {
        ensembl <- biomaRt::useEnsembl(biomart = "ensembl", dataset = "hsapiens_gene_ensembl")
        mapping <- biomaRt::getBM(
            attributes = c(
                "ensembl_gene_id", "external_gene_name", "external_synonym",
                "hgnc_symbol", "external_gene_source", "description"
            ),
            mart = ensembl
        ) %>%
            dplyr::mutate(
                gene_upper = toupper(external_gene_name),
                synonym_upper = toupper(external_synonym)
            )
        mapping$external_synonym <- gsub("ORF(?=\\d)", "orf", mapping$external_synonym, perl = TRUE)
    }
    gene_names_upper <- unique(mapping$gene_upper)
    if (!colname %in% colnames(df)) {
        stop("The column:", colname, "is not in the colnames of df. Please check the correct [colname] for original gene column.")
    }
    all_cols <- setdiff(colnames(df), colname)

    names(df)[names(df) == colname] <- "gene"
    df$gene <- gsub("ORF(?=\\d)", "orf", df$gene, perl = TRUE)
    genes_pathway <- unique(df$gene)

    genes_checked_pw <- genes_pathway[!toupper(genes_pathway) %in% unique(gene_names_upper)]
    if (all(is.na(genes_checked_pw)) || length(genes_checked_pw) == 0) {
        cat("  All  genes are in the newest Ensembl version.\n")
        df_final <- df
        info <- list(transformed = NULL, deleted = NULL, kept = "all")
    } else {
        cat("  ", length(genes_checked_pw), "/", length(genes_pathway), "genes are not included.\n")
        genes_conversion <- mapping %>%
            dplyr::filter(synonym_upper %in% toupper(genes_checked_pw)) %>%
            dplyr::select(external_gene_name, external_synonym, gene_upper, synonym_upper) %>%
            dplyr::distinct()
        if (nrow(genes_conversion) == 0) {
            cat("  All unmapped genes:", paste(genes_checked_pw, collapse = ", "), "are not found in aliases. Delete them.\n")
            df_final <- df %>% dplyr::filter(!gene %in% genes_checked_pw)
            info <- list(transformed = NULL, deleted = genes_checked_pw, kept = setdiff(genes_pathway, genes_checked_pw))
        } else {
            genes_in <- unique(genes_conversion$external_synonym)
            genes_out <- unique(setdiff(toupper(genes_checked_pw), toupper(genes_in)))
            cat("  ", length(genes_in), "/", length(genes_checked_pw), "genes can be transformed to the newest version:\n    ", paste(genes_in, collapse = ", "), "\n")
            cat("  ", length(genes_out), "/", length(genes_checked_pw), "genes are deleted because no mapping HGNC symbol:\n    ", paste(genes_out, collapse = ", "), "\n")
            genes_pw_filter <- df %>% dplyr::filter(gene %in% genes_checked_pw)
            genes_pw_matched <- df %>% dplyr::filter(!gene %in% genes_checked_pw)
            genes_kept <- unique(genes_pw_matched$gene)
            mapped <- genes_pw_filter %>%
                dplyr::mutate(gene_upper = toupper(gene)) %>%
                dplyr::left_join(
                    genes_conversion %>% dplyr::select(external_synonym, external_gene_name, gene_upper, synonym_upper),
                    by = c("gene_upper" = "synonym_upper"), relationship = "many-to-many"
                )
            multi_match <- mapped %>%
                dplyr::group_by(gene) %>%
                dplyr::summarise(unique_targets = dplyr::n_distinct(external_gene_name[!is.na(external_gene_name) & external_gene_name != ""])) %>%
                dplyr::filter(unique_targets > 1)

            if (nrow(multi_match) > 0) {
                cat(
                    "  Those genes have multi-mapping relationship when transform to newest version. Keep all of them. They are:\n    ",
                    paste0(
                        multi_match$gene, " → ",
                        sapply(multi_match$gene, function(g) {
                            paste(unique(mapped$external_gene_name[mapped$gene == g]), collapse = ", ")
                        }),
                        collapse = "\n    "
                    ), "\n"
                )
            }
            genes_pw_filter <- mapped %>%
                dplyr::select(dplyr::all_of(all_cols), !!rlang::sym(colname) := external_gene_name) %>%
                dplyr::filter(!is.na(.data[[colname]])) %>%
                dplyr::distinct()
            genes_pw_matched <- genes_pw_matched %>%
                dplyr::rename(!!rlang::sym(colname) := gene)

            df_final <- rbind(genes_pw_matched, genes_pw_filter) %>% dplyr::distinct()
            info <- list(transformed = genes_in, deleted = genes_out, kept = genes_kept)
        }
    }
    return(list(result = df_final, info = info))
}

gene_ensembl2name <- function(df, mapping = NULL, colname = "ensembl") {
    if (is.null(mapping)) {
        ensembl <- biomaRt::useEnsembl(biomart = "ensembl", dataset = "hsapiens_gene_ensembl")
        mapping <- biomaRt::getBM(
            attributes = c(
                "ensembl_gene_id", "external_gene_name", "external_synonym",
                "hgnc_symbol", "external_gene_source", "description"
            ),
            mart = ensembl
        ) %>%
            dplyr::mutate(
                gene_upper = toupper(external_gene_name),
                synonym_upper = toupper(external_synonym)
            )
        mapping$external_synonym <- gsub("ORF(?=\\d)", "orf", mapping$external_synonym, perl = TRUE)
    }
    all_genes <- mapping %>%
        dplyr::select(ensembl_gene_id, external_gene_name, external_gene_source, description) %>%
        dplyr::distinct()
    gene_mapping <- setNames(all_genes$external_gene_name, all_genes$ensembl_gene_id)
    if (!colname %in% colnames(df)) {
        stop("The column:", colname, "is not in the colnames of df. Please check the correct [colname] for ensemble ids.")
    }
    df <- df %>% dplyr::mutate(gene = gene_mapping[.data[[colname]]])
    df_na <- df %>% dplyr::filter(is.na(gene) | gene == "")
    if (nrow(df_na) > 0) {
        ensembl_na <- unique(df_na[[colname]])
        cat(
            length(ensembl_na), "/", length(unique(df[[colname]])), "genes are not included in the background. Delete them, which are:\n  ",
            paste(ensembl_na, collapse = ", "), ".\n"
        )
        df <- df %>% dplyr::filter(!is.na(gene) & gene != "")
    }
    return(df)
}
