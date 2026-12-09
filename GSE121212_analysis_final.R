# Run from the directory containing the original inputs:
# genes.txt
# heatmap3.R
# GSE121212_readcount.csv
# GSE121212_readcount.txt[.gz] or downloads it from GEO.


## Load required libraries ##
library("limma")
library("DESeq2")
library("apeglm")
library("gplots")
library("RColorBrewer")
library("dplyr")
library("ggplot2")
library("ggrepel")

## Get data — GSE121212 ##
heatmap_input <- "GSE121212_readcount.txt"
dge_input <- "GSE121212_readcount.csv"

inputs <- c("genes.txt", "heatmap3.R", heatmap_input, dge_input)

dir.create("GSE121212_outputs", showWarnings = FALSE)
output_file <- function(name) file.path("GSE121212_outputs", name)

## Genes of interest ##
genes <- read.delim("genes.txt", stringsAsFactors = FALSE)$Genes

group_levels <- c("AD_L", "AD_NL", "Healthy", "PSO_L", "PSO_NL", "AD_CL")
sample_labels <- c("AD_lesional", "AD_non.lesional", "Healthy",
                   "PSO_lesional", "PSO_non.lesional", "AD_chronic_lesion")

## HEATMAP — Figure 4 ##
heatmap_table <- read.delim(heatmap_input, check.names = FALSE)
heatmap_symbols <- as.character(heatmap_table[[1L]])
keep <- !duplicated(heatmap_symbols)
heatmap_counts <- as.matrix(heatmap_table[keep, -1L, drop = FALSE])
rownames(heatmap_counts) <- heatmap_symbols[keep]

ids <- colnames(heatmap_counts)
keys <- gsub("[.-]", "_", ids)
patterns <- c("^AD_[0-9]+_lesional$", "^(AD|CAD)_[0-9]+_non_lesional$",
              "^CTRL_[0-9]+_healthy$", "^PSO_[0-9]+_lesional$",
              "^PSO_[0-9]+_non_lesional$", "^(AD|CAD)_[0-9]+_chronic_lesion$")
groups <- rep(NA_character_, length(ids))
for (index in seq_along(patterns)) {
  groups[grepl(patterns[index], keys)] <- group_levels[index]
}
heatmap_samples <- data.frame(sample_id = ids, sample_key = keys,
                              condition = factor(groups, levels = group_levels))

voom_values <- limma::voom(heatmap_counts, plot = FALSE)$E
heatmap_matrix <- voom_values[rownames(voom_values) %in% genes, , drop = FALSE]

library(gplots)
library(RColorBrewer)
source("heatmap3.R")
draw_heatmap <- function() {
  colors <- RColorBrewer::brewer.pal(6, "Set1")
  side_colors <- matrix(colors[as.integer(heatmap_samples$condition)], ncol = 1L,
                        dimnames = list(NULL, "Sample_Category"))
  grDevices::pdf(output_file("PSO_AD_Heatmap.pdf"), width = 60, height = 40)
  on.exit(grDevices::dev.off())
  heatmap_result <- heatmap.3(
    heatmap_matrix, Colv = TRUE, Rowv = TRUE, dendrogram = "both",
    trace = "none", scale = "row", col = gplots::greenred(75),
    ColSideColors = side_colors, ColSideColorsSize = 1
  )
  graphics::legend("topright", legend = sample_labels, col = colors,
                   border = FALSE, lty = 1, lwd = 7, cex = 3, pt.cex = 1.3)
  heatmap_result
}
HM1 <- draw_heatmap()
saveRDS(HM1, output_file("heatmap_result.rds"))
write.csv(heatmap_samples[HM1$colInd, ], output_file("heatmap_sample_order.csv"),
          row.names = FALSE)

# Export sample membership in each dendrogram branch.
branch_members <- function(node, path = "root") {
  if (is.leaf(node)) {
    return(data.frame(sample_id = labels(node), tree_path = path))
  }
  children <- lapply(seq_along(node), function(index) {
    branch_members(node[[index]], paste(path, index, sep = "."))
  })
  do.call(rbind, children)
}
branches <- branch_members(HM1$colDendrogram)
branches$condition <- heatmap_samples$condition[match(branches$sample_id, heatmap_samples$sample_id)]
write.csv(branches, output_file("heatmap_branch_members.csv"), row.names = FALSE)

## DEG ANALYSIS BY DESeq2 ##
dge_table <- read.csv(dge_input, check.names = FALSE)
gene_column <- match("X", names(dge_table))
if (is.na(gene_column)) {
  first_sample <- which(grepl("^(AD|CAD|CTRL|PSO)[_.-][0-9]", names(dge_table)))[1L]
  gene_column <- first_sample - 1L
}
symbols <- as.character(dge_table[[gene_column]])
raw_counts <- as.matrix(dge_table[, seq.int(gene_column + 1L, ncol(dge_table)), drop = FALSE])
dge_ids <- colnames(raw_counts)
dge_keys <- gsub("[.-]", "_", dge_ids)
dge_groups <- heatmap_samples$condition[match(dge_keys, heatmap_samples$sample_key)]

# Sample counts for Supplementary Table S4.
sample_totals <- data.frame(
  condition = group_levels,
  in_heatmap = as.integer(table(heatmap_samples$condition)),
  in_deseq2_model = as.integer(table(dge_groups))
)
sample_totals$in_pso_contrast <- sample_totals$in_deseq2_model *
  (sample_totals$condition %in% c("PSO_L", "Healthy"))
sample_totals$in_ad_contrast <- sample_totals$in_deseq2_model *
  (sample_totals$condition %in% c("AD_L", "Healthy"))
write.csv(sample_totals, output_file("sample_counts_by_analysis.csv"), row.names = FALSE)

corrections <- c("1-Dec" = "DEC1", setNames(paste0("SEP", 1:15), paste0(1:15, "-Sep")),
                 setNames(paste0("MARCH", 1:10), paste0(1:10, "-Mar")))
needs_correction <- symbols %in% names(corrections)
symbols[needs_correction] <- unname(corrections[symbols[needs_correction]])
duplicate_rows <- which(duplicated(symbols) | duplicated(symbols, fromLast = TRUE))
keep <- rep(TRUE, length(symbols))
for (rows in split(duplicate_rows, symbols[duplicate_rows])) {
  variability <- apply(raw_counts[rows, , drop = FALSE], 1L, stats::IQR)
  keep[rows[-which.max(variability)]] <- FALSE
}
dge_counts <- raw_counts[keep, , drop = FALSE]
rownames(dge_counts) <- symbols[keep]
# The original group_by/slice_max emitted gene groups in sorted order.
dge_counts <- dge_counts[order(rownames(dge_counts), method = "radix"), , drop = FALSE]

col_data <- data.frame(condition = stats::relevel(dge_groups, ref = "Healthy"),
                       row.names = dge_ids)
dds <- DESeq2::DESeqDataSetFromMatrix(dge_counts, col_data, design = ~ condition)
keep <- rowSums(DESeq2::counts(dds) >= 10) >= 3L
dds <- DESeq2::DESeq(dds[keep, ])

coefficients <- c(PSOlesionalvsHealthy = "condition_PSO_L_vs_Healthy",
                  ADlesionalvsHealthy = "condition_AD_L_vs_Healthy")
result_files <- c(PSOlesionalvsHealthy = "Results_DEG_PSO_Lesion_vs_Healthy.csv",
                  ADlesionalvsHealthy = "Results_DEG_AD_Lesion_vs_Healthy.csv")
de_results <- setNames(vector("list", length(coefficients)), names(coefficients))
for (contrast in names(coefficients)) {
  result <- as.data.frame(DESeq2::lfcShrink(dds, coef = coefficients[[contrast]], type = "apeglm"))
  result <- result[order(result$padj), , drop = FALSE]
  result$symbol <- rownames(result)
  write.csv(result, output_file(result_files[[contrast]]))
  de_results[[contrast]] <- result
}

## VOLCANO PLOTS — Figure 5 ##

# Genes que se etiquetarán en ambos contrastes
genes_label <- c(
  "CXCL10", "IL19", "IL36A", "IL17A", "TNF", "IL1B", "IL6", "IL10",
  "IL12A","IL12B", "HLA-DPA1", "HLA-A", "CD86", "CD80", "DSG1", "DSG2",
  "DSG3", "DSG4", "FLG", "IVL", "LOR", "CCL21", "CCL19", "CCR7"
)

contrasts <- c("PSOlesionalvsHealthy", "ADlesionalvsHealthy")
padj_threshold <- 0.05

# Categorías definidas por la posición de los genes en genes.txt

# El orden conserva la prioridad del código original si un gen
# pertenece a más de una categoría.
pathways <- list(
  "Chemokin.Gene" = genes[1:19],
  "Antigen_presentation.Gene" = genes[20:28],
  "Cytokines.Gene" = genes[31:59],
  "Transcription_factors.Gene" = genes[60:64],
  "Epithelial_responder_proteins.Gene" = genes[66:73],
  "Keratinocyte_factors.Gene" = genes[74:85],
  "Keratinocyte_intracelullar_molecules.Gene" = genes[104:114],
  "Keratinocyte_differentiation_molecules.Gene" = genes[86:90],
  "Desmosome.Gene" = genes[91:103]
)

palette <- c(
  "padj<0.05" = "grey60",
  "Not Sig" = "grey40",
  "Antigen_presentation.Gene" = "#76EEC6",
  "Chemokin.Gene" = "#FFE4C4",
  "Cytokines.Gene" = "#0000EE",
  "Desmosome.Gene" = "springgreen3",
  "Epithelial_responder_proteins.Gene" = "violetred",
  "Keratinocyte_differentiation_molecules.Gene" = "darkorange",
  "Keratinocyte_factors.Gene" = "#EE3B3B",
  "Keratinocyte_intracelullar_molecules.Gene" = "deepskyblue",
  "Transcription_factors.Gene" = "#FFC125"
)

# Prepare the DESeq2 results for plotting on common axes.
results <- setNames(vector("list", length(contrasts)), contrasts)

for (i in contrasts) {
  topTags <- de_results[[i]]
  topTags$y <- -log10(topTags$padj)
  topTags$sig <- ifelse(topTags$padj < padj_threshold, "padj<0.05", "Not Sig")
  
  topTags$gene <- NA_character_
  
  for (category in names(pathways)) {
    in_category <- is.na(topTags$gene) &
      topTags$symbol %in% pathways[[category]]
    
    topTags$gene[in_category] <- category
  }
  
  plot_data <- topTags[
    is.finite(topTags$log2FoldChange) & is.finite(topTags$y),
    ,
    drop = FALSE
  ]
  
  label_data <- plot_data[
    plot_data$symbol %in% genes_label,
    ,
    drop = FALSE
  ]
  
  results[[i]] <- list(points = plot_data, labels = label_data)
}

# Usar la ventana original como mínimo e incluir las etiquetas
# de ambos contrastes en el rango visible.
all_labels <- do.call(rbind, lapply(results, function(x) x$labels))
x_limits <- range(c(-10, 10, all_labels$log2FoldChange))
y_limits <- range(c(0, 100, all_labels$y))

for (i in contrasts) {
  plot_data <- results[[i]]$points
  label_data <- results[[i]]$labels
  pathway_data <- plot_data[!is.na(plot_data$gene), , drop = FALSE]
  
  volc <- ggplot(plot_data, aes(x = log2FoldChange, y = y)) +
    geom_point(aes(colour = sig), size = 2) +
    geom_point(
      data = pathway_data,
      aes(colour = gene),
      size = 3
    ) +
    scale_colour_manual(name = NULL, values = palette) +
    coord_cartesian(xlim = x_limits, ylim = y_limits) +
    geom_hline(
      yintercept = -log10(padj_threshold),
      linetype = "dashed",
      colour = "grey20",
      linewidth = 0.5
    ) +
    geom_text_repel(
      data = label_data,
      aes(label = symbol),
      size = 3.5,
      box.padding = 0.35,
      point.padding = 0.3,
      min.segment.length = 0,
      max.overlaps = Inf,
      max.time = 2,
      segment.colour = "black",
      seed = 42
    ) +
    labs(
      title = paste("DGE Analysis", i),
      x = "log2 FC",
      y = "-log10(padj)"
    )
  
  ggsave(
    filename = output_file(paste0(i, ".pdf")),
    plot = volc,
    device = grDevices::pdf,
    width = 10,
    height = 5,
    units = "in",
    useDingbats = FALSE
  )
}
writeLines(capture.output(sessionInfo()), output_file("sessionInfo.txt"))
