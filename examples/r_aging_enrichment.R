#!/usr/bin/env Rscript
# Base-R reproducible analysis cookbook for HALO static TSV exports.
# Usage: Rscript examples/r_aging_enrichment.R [path_or_base_url]

args <- commandArgs(trailingOnly = TRUE)
base_src <- if (length(args) >= 1) args[[1]] else "https://bioassembly.github.io/halo/data"

read_halo_tsv <- function(filename) {
  path <- file.path(base_src, filename)
  read.delim(path, sep = "\t", header = TRUE, stringsAsFactors = FALSE, quote = "\"", check.names = FALSE)
}

targets <- read_halo_tsv("target-profiles.tsv")
clinical <- read_halo_tsv("clinical-tractability.tsv")
senmayo <- read_halo_tsv("senmayo-sasp.tsv")
proxies <- read_halo_tsv("age-disease-proxies.tsv")

# 1. Exact one-sided Fisher test + Benjamini-Hochberg FDR for a query gene list
query_genes <- c("IL6", "IL1A", "CCL2", "CXCL1", "GDF15", "SERPINE1", "IGFBP7", "TNF", "VEGFA", "AXL", "MMP9")
universe <- targets$gene_symbol
matched <- intersect(query_genes, universe)

senmayo_in_atlas <- senmayo$halo_symbol[senmayo$in_halo_atlas == "YES"]
groups <- list(
  "CellAge: Induces senescence" = targets$gene_symbol[targets$cellage_effect == "Induces"],
  "CellAge: Inhibits senescence" = targets$gene_symbol[targets$cellage_effect == "Inhibits"],
  "GenAge Human" = targets$gene_symbol[nzchar(targets$genage_basis)],
  "SenMayo in-vivo SASP" = senmayo_in_atlas
)

res <- do.call(rbind, lapply(names(groups), function(label) {
  bg <- unique(groups[[label]])
  k <- length(intersect(matched, bg))
  m <- length(bg)
  n <- length(universe) - m
  q <- length(matched)
  mat <- matrix(c(k, m - k, q - k, n - (q - k)), nrow = 2)
  ft <- fisher.test(mat, alternative = "greater")
  data.frame(
    category = label,
    overlap = k,
    background = m,
    p_value = ft$p.value,
    stringsAsFactors = FALSE
  )
}))
res$fdr <- p.adjust(res$p_value, method = "BH")
res <- res[order(res$p_value), ]

cat("1. Exact Fisher enrichment (conditional on HALO 1,060-gene atlas):\n")
print(res, row.names = FALSE)

# 2. Multi-disease (3+ indications), non-essential approved-drug targets
dis_counts <- as.data.frame(table(ncbi_gene_id = proxies$ncbi_gene_id), stringsAsFactors = FALSE)
names(dis_counts)[2] <- "disease_count"
merged <- merge(clinical, dis_counts, by = "ncbi_gene_id")
candidates <- merged[
  merged$disease_count >= 3 &
    merged$max_clinical_stage == "APPROVAL" &
    merged$depmap_essential == "NO",
]
candidates <- candidates[order(-candidates$disease_count, candidates$gene_symbol), ]
cat(sprintf("\n2. Approved-drug, non-essential targets spanning 3+ age-related diseases: %d\n", nrow(candidates)))
print(head(candidates[, c("gene_symbol", "disease_count", "clinical_drug_count", "safety_liability_count")], 10), row.names = FALSE)
