# Load libraries
required_packages <- c(
  "ggplot2",
  "dplyr",
  "pheatmap"
)

for(pkg in required_packages){
  if(!require(pkg, character.only = TRUE)){
    install.packages(pkg, repos="https://cloud.r-project.org")
    library(pkg, character.only = TRUE)
  }
}

# Create output directory
if(!dir.exists("results")){
  dir.create("results")
}

# Function: analyse dataset
analyse_dataset <- function(file, comparison_name){

  cat("\n")
  cat("====================================\n")
  cat("Processing:", comparison_name, "\n")
  cat("====================================\n")

# Read data
df <- read.delim(
    file,
    stringsAsFactors = FALSE
  )

  df <- na.omit(df)

# Categorise genes
df$Status <- "Not Significant"

  df$Status[
    df$padj < 0.05 &
      df$log2FoldChange > 1
  ] <- "Upregulated"

  df$Status[
    df$padj < 0.05 &
      df$log2FoldChange < -1
  ] <- "Downregulated"

# Count DEGs
up_count <- sum(
    df$Status == "Upregulated"
  )

  down_count <- sum(
    df$Status == "Downregulated"
  )

  summary_stats <- data.frame(
    Comparison = comparison_name,
    Upregulated = up_count,
    Downregulated = down_count
  )

  write.csv(
    summary_stats,
    paste0(
      "results/",
      comparison_name,
      "_summary.csv"
    ),
    row.names = FALSE
  )

  print(summary_stats)

# Save significant genes
up_genes <- df %>%
    filter(Status == "Upregulated")

  down_genes <- df %>%
    filter(Status == "Downregulated")

  write.csv(
    up_genes,
    paste0(
      "results/",
      comparison_name,
      "_upregulated.csv"
    ),
    row.names = FALSE
  )

  write.csv(
    down_genes,
    paste0(
      "results/",
      comparison_name,
      "_downregulated.csv"
    ),
    row.names = FALSE
  )

# Top 10 genes
top10_up <- up_genes %>%
    arrange(desc(log2FoldChange)) %>%
    head(10)

  top10_down <- down_genes %>%
    arrange(log2FoldChange) %>%
    head(10)

  write.csv(
    top10_up,
    paste0(
      "results/",
      comparison_name,
      "_top10_up.csv"
    ),
    row.names = FALSE
  )

  write.csv(
    top10_down,
    paste0(
      "results/",
      comparison_name,
      "_top10_down.csv"
    ),
    row.names = FALSE
  )

# Volcano Plot
volcano <- ggplot(
    df,
    aes(
      x = log2FoldChange,
      y = -log10(padj),
      colour = Status
    )
  ) +
    geom_point(alpha = 0.7, size = 1.5) +
    scale_colour_manual(
      values = c(
        "Upregulated" = "red",
        "Downregulated" = "blue",
        "Not Significant" = "grey"
      )
    ) +
    theme_bw() +
    labs(
      title = paste(
        "Volcano Plot:",
        comparison_name
      ),
      x = "Log2 Fold Change",
      y = "-Log10 Adjusted P-value"
    )

  ggsave(
    paste0(
      "results/",
      comparison_name,
      "_volcano.png"
    ),
    volcano,
    width = 8,
    height = 6
  )

# MA Plot
ma_plot <- ggplot(
    df,
    aes(
      x = log10(baseMean + 1),
      y = log2FoldChange,
      colour = Status
    )
  ) +
    geom_point(alpha = 0.5) +
    theme_bw() +
    labs(
      title = paste(
        "MA Plot:",
        comparison_name
      ),
      x = "Log10 Mean Expression",
      y = "Log2 Fold Change"
    )

  ggsave(
    paste0(
      "results/",
      comparison_name,
      "_MAplot.png"
    ),
    ma_plot,
    width = 8,
    height = 6
  )

# P-value Histogram
hist_plot <- ggplot(
    df,
    aes(x = pvalue)
  ) +
    geom_histogram(
      bins = 50,
      fill = "steelblue",
      colour = "black"
    ) +
    theme_bw() +
    labs(
      title = paste(
        "P-value Distribution:",
        comparison_name
      ),
      x = "P-value",
      y = "Count"
    )

  ggsave(
    paste0(
      "results/",
      comparison_name,
      "_pvalue_histogram.png"
    ),
    hist_plot,
    width = 8,
    height = 6
  )

# Heatmap
top50 <- df %>%
    arrange(padj) %>%
    head(50)

  heat_matrix <- matrix(
    top50$log2FoldChange,
    ncol = 1
  )

  rownames(heat_matrix) <- top50$gene_id
  colnames(heat_matrix) <- "log2FC"

  png(
    paste0(
      "results/",
      comparison_name,
      "_heatmap.png"
    ),
    width = 900,
    height = 1200
  )

  pheatmap(
    heat_matrix,
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    color = colorRampPalette(
      c("blue","white","red")
    )(100),
    main = paste(
      "Top 50 Differentially Expressed Genes\n",
      comparison_name
    )
  )

  dev.off()

  return(summary_stats)
}

# Run analyses
result1 <- analyse_dataset(
  "Datasets/set_3/A_vs_B.deseq2.results.tsv",
  "A_vs_B"
)

result2 <- analyse_dataset(
  "Datasets/set_3/A_vs_E.deseq2.results.tsv",
  "A_vs_E"
)

# Combined summary table
combined_summary <- rbind(
  result1,
  result2
)

write.csv(
  combined_summary,
  "results/combined_summary_statistics.csv",
  row.names = FALSE
)

cat("\n")
cat("====================================\n")
cat("Analysis Complete\n")
cat("Results saved to results/\n")
cat("====================================\n")
