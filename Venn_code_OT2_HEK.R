# Set working directory
setwd("C:/Users/cmduncan/OneDrive - The University of Liverpool/_Thesis/3_Automation/3_2_SP3_Opentrons_vs_Manual_HeLa_SN_HEK/Venn_diagrams")

# Load packages
library(ggvenn)
library(dplyr)
library(ggplot2)
library(gridExtra)
library(grid)

# Import data
data <- read.csv(
  "20240131_140106_071223_CD_SP3_vs_Opentrons_HEK.csv",
  check.names = FALSE
)


# Define replicate columns
manual_cols <- paste0("HEK_Manual_rep", 1:8)
opentrons_cols <- paste0("HEK_Opentrons_rep", 1:8)

# Identify peptides detected in at least 2/8 Manual replicates
manual <- data %>%
  filter(
    rowSums(!is.na(select(., all_of(manual_cols)))) >= 2
  ) %>%
  pull(Peptide) %>%
  unique()

# Identify peptides detected in at least 2/8 Opentrons replicates
opentrons <- data %>%
  filter(
    rowSums(!is.na(select(., all_of(opentrons_cols)))) >= 2
  ) %>%
  pull(Peptide) %>%
  unique()

# Remove missing peptide identifiers
manual <- manual[!is.na(manual)]
opentrons <- opentrons[!is.na(opentrons)]

# Create Venn list
venn_list <- list(
  "Manual" = manual,
  "Opentrons" = opentrons
)

# Generate Venn diagram
p <- ggvenn(
  venn_list,
  fill_color = c("#4472C4", "#ED7D31"),
  stroke_size = 0.5,
  set_name_size = 0,
  text_size = 5,
  show_percentage = FALSE
) +
  labs(title = "HEK293: Manual vs Opentrons") +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 14
    )
  )

# Store peptide counts
results_table <- data.frame(
  Condition = c("Manual", "Opentrons"),
  Peptide_count = c(
    length(manual),
    length(opentrons)
  )
)

# Calculate shared and condition-specific peptides
shared <- intersect(manual, opentrons)

results_table <- data.frame(
  Manual = length(manual),
  Opentrons = length(opentrons),
  Shared = length(shared),
  Manual_only = length(setdiff(manual, opentrons)),
  Opentrons_only = length(setdiff(opentrons, manual))
)

# Print peptide counts
print(results_table)

# Create legend
legend_grob <- grid::legendGrob(
  labels = c("Manual", "Opentrons"),
  pch = 22,
  gp = gpar(
    col = "black",
    fill = c("#4472C4", "#ED7D31"),
    fontsize = 11
  ),
  ncol = 2
)

# Save Venn diagram
png(
  "HEK293_Manual_vs_Opentrons_Venn.png",
  width = 1800,
  height = 1500,
  res = 300
)

gridExtra::grid.arrange(
  grobs = list(p),
  ncol = 1,
  bottom = legend_grob
)

dev.off()

# Save peptide count results
write.csv(
  results_table,
  "HEK293_Manual_vs_Opentrons_counts.csv",
  row.names = FALSE
)

