
# Set working directory
setwd("C:/Users/cmduncan/OneDrive - The University of Liverpool/_Thesis/3_Automation/3_1_Sonication_Replical_Biognosys_Final/Analysis/P0DTC2")

# Load packages
library(ggvenn)
library(dplyr)
library(ggplot2)
library(gridExtra)


# Matrix letters and dilution labels
matrices <- c("B", "C", "D", "E")
labels <- c("Neat", "1:5", "1:10", "1:50")

# Import data
data <- read.csv(
  "P0DTC2_only_exp5_data_no_matrix.csv",
  check.names = FALSE
)

# Store plots
plots <- list()

# Store peptide counts
results <- list()

# Loop through each dilution
for(i in seq_along(matrices)) {
  
  dil <- matrices[i]
  
  # Identify columns for each condition
  ns_cols <- paste0(dil, 1:3, "ns")
  s_cols  <- paste0(dil, 1:3, "s")
  
  # Identify peptides detected in at least 2/3 non-sonicated replicates
  non_sonicated <- data %>%
    filter(
      rowSums(!is.na(select(., all_of(ns_cols)))) >= 2
    ) %>%
    pull(Sample) %>%
    unique()
  
  # Identify peptides detected in at least 2/3 sonicated replicates
  sonicated <- data %>%
    filter(
      rowSums(!is.na(select(., all_of(s_cols)))) >= 2
    ) %>%
    pull(Sample) %>%
    unique()
  
  # Remove missing peptide identifiers
  non_sonicated <- non_sonicated[!is.na(non_sonicated)]
  sonicated <- sonicated[!is.na(sonicated)]
  
  # Create Venn list
  venn_list <- list(
    "Not Sonicated" = non_sonicated,
    "Sonicated" = sonicated
  )

  
  # Generate Venn diagram
  p <- ggvenn(
    venn_list,
    fill_color = c("#4472C4", "#ED7D31"),
    stroke_size = 0.5,
    set_name_size = 0,
    text_size = 4,
    show_percentage = FALSE
  ) +
    labs(title = paste("P0DTC2", labels[i])) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 12
      )
    )
  
  # Store plot
  plots[[i]] <- p
  
  # Store peptide counts
  results[[i]] <- data.frame(
    Dilution = labels[i],
    Sonicated = length(sonicated),
    Non_sonicated = length(non_sonicated),
    Shared = length(intersect(sonicated, non_sonicated)),
    Sonicated_only = length(setdiff(sonicated, non_sonicated)),
    Non_sonicated_only = length(setdiff(non_sonicated, sonicated))
  )
}

# Combine peptide counts
results_table <- bind_rows(results)

print(results_table)

library(grid)

legend_grob <- grid::legendGrob(
  labels = c("Not sonicated", "Sonicated"),
  pch = 22,
  gp = gpar(
    col = "black",
    fill = c("#4472C4", "#ED7D31"),
    fontsize = 11
  ),
  ncol = 2
)

#SAve
png(
  "P0DTC2_peptide_recovery_Venn_2x2.png",
  width = 1800,
  height = 1900,
  res = 300
)

gridExtra::grid.arrange(
  grobs = plots,
  ncol = 2,
  nrow = 2,
  bottom = legend_grob
)

dev.off()

# Save individual peptide count results
write.csv(
  results_table,
  "P0DTC2_peptide_recovery_counts.csv",
  row.names = FALSE
)
