
library(dplyr)
library(corrplot)
library(viridis)


#Settings

cor_cols <- colorRampPalette(
  c(
    "#FDD0D0",
    "#FEC44F",
    "#78C679"
  )
)(200)

manual_col <- "#4472C4"
opentrons_col <- "#ED7D31"

manual_cols <- paste0("HeLa_Manual_rep", 1:8)
opentrons_cols <- paste0("HeLa_Opentrons_rep", 1:8)

sample_order <- c(manual_cols, opentrons_cols)


#Import data
data_m <- read.csv(file.choose(), check.names = FALSE)
data_o <- read.csv(file.choose(), check.names = FALSE)


#Check columns and merge peptides
stopifnot(
  all(c("Peptide", manual_cols) %in% names(data_m)),
  all(c("Peptide", opentrons_cols) %in% names(data_o))
)

data_m <- distinct(data_m, Peptide, .keep_all = TRUE)
data_o <- distinct(data_o, Peptide, .keep_all = TRUE)

combined_data <- inner_join(
  select(data_m, Peptide, all_of(manual_cols)),
  select(data_o, Peptide, all_of(opentrons_cols)),
  by = "Peptide"
) %>%
  arrange(Peptide)

cat("Matched peptides:", nrow(combined_data), "\n")
cat("Manual only:", sum(!data_m$Peptide %in% data_o$Peptide), "\n")
cat("Opentrons only:", sum(!data_o$Peptide %in% data_m$Peptide), "\n")


#Prepare intensity matrix
intensity_data <- combined_data %>%
  select(all_of(sample_order)) %>%
  mutate(across(everything(), as.numeric))

if (any(as.matrix(intensity_data) < 0, na.rm = TRUE)) {
  stop("Negative intensity values detected.")
}

cat("Missing values:",
    sum(is.na(intensity_data)),
    "\n")

#Log2 transform

intensity_data <- log2(intensity_data + 1)


#Pearson correlation matrix
cor_matrix <- cor(
  intensity_data,
  method = "pearson",
  use = "pairwise.complete.obs"
)

#Ensure sample order is preserved

cor_matrix <- cor_matrix[sample_order, sample_order]

#Label colours
label_colours <- c(
  rep(manual_col, length(manual_cols)),
  rep(opentrons_col, length(opentrons_cols))
)

#Plotting function
plot_correlation <- function() {
  
  corrplot(
    cor_matrix,
    method = "color",
    type = "full",
    order = "original",
    col = cor_cols,
    is.corr = FALSE,
    col.lim = c(0.5, 1),
    
    addCoef.col = "black",
    number.cex = 0.7,
    number.digits = 2,
    
    tl.col = label_colours,
    tl.cex = 0.9,
    tl.srt = 45,
    
    diag = FALSE,
    
    cl.pos = "r",
    cl.length = 6,
    cl.cex = 0.8,
    
    mar = c(0, 0, 3, 1),
    
    title = "HeLa: Manual vs Opentrons"
  )
}

#Display correlogram
plot_correlation()


#Save 600 DPI publication-quality PNG
png(
  "HeLa_Manual_Opentrons_Correlogram.png",
  width = 5000,
  height = 4500,
  res = 600
)

plot_correlation()

dev.off()

#Save correlation matrix
write.csv(
  round(cor_matrix, 4),
  "HeLa_Manual_Opentrons_Correlation_Matrix.csv",
  row.names = TRUE
)
