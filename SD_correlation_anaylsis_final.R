
# Load packages
library(ggplot2)
library(dplyr)


# Import data
setwd(
  "C:/Users/cmduncan/OneDrive - The University of Liverpool/_Thesis/3_Automation/3_2_SP3_Opentrons_vs_Manual_HeLa_SN_HEK/SD_Correlation"
)

# Manual
data_m <- read.csv(file.choose())

# Opentrons
data_o <- read.csv(file.choose())



# Function to process data
process_data <- function(data, condition) {
  
  # Convert NaN to NA
  data[data == "NaN"] <- NA
  
  # Keep peptides with at least 7/8 measurements
  data <- data[
    rowSums(!is.na(data[, 2:9])) >= 4,
  ]
  
  # Calculate mean intensity
  data$Mean <- rowMeans(
    data[, 2:9],
    na.rm = TRUE
  )
  
  # Calculate standard deviation
  data$SD <- apply(
    data[, 2:9],
    1,
    sd,
    na.rm = TRUE
  )
  
  # Calculate coefficient of variation
  data$CV <- (data$SD / data$Mean) * 100
  
  # Add experimental condition
  data$Condition <- condition
  
  # Keep relevant columns
  data %>%
    select(Peptide, CV, Condition)
}


# Process datasets
df_m <- process_data(data_m, "Manual")
df_o <- process_data(data_o, "Opentrons")

# Combine datasets
df_combined <- bind_rows(df_m, df_o)



# Calculate summary statistics

# Manual
median_m <- median(df_m$CV, na.rm = TRUE)
Q1_m <- quantile(df_m$CV, 0.25, na.rm = TRUE)
Q3_m <- quantile(df_m$CV, 0.75, na.rm = TRUE)

# Opentrons
median_o <- median(df_o$CV, na.rm = TRUE)
Q1_o <- quantile(df_o$CV, 0.25, na.rm = TRUE)
Q3_o <- quantile(df_o$CV, 0.75, na.rm = TRUE)


# Print summary statistics
cat(
  "Manual: Median = ",
  round(median_m, 1),
  "%; IQR = ",
  round(Q1_m, 1),
  "–",
  round(Q3_m, 1),
  "%\n",
  sep = ""
)

cat(
  "Opentrons: Median = ",
  round(median_o, 1),
  "%; IQR = ",
  round(Q1_o, 1),
  "–",
  round(Q3_o, 1),
  "%\n",
  sep = ""
)


# Determine histogram height
hist_counts <- hist(
  df_combined$CV,
  breaks = seq(
    0,
    ceiling(max(df_combined$CV, na.rm = TRUE)),
    by = 1
  ),
  plot = FALSE
)

y_max <- max(hist_counts$counts)



# Create plot

plot_test <- ggplot(
  df_combined,
  aes(
    x = CV,
    fill = Condition
  )
) +
  
  # Histogram
  geom_histogram(
    position = "identity",
    binwidth = 1,
    alpha = 0.55,
    colour = "white",
    linewidth = 0.2
  ) +
  
  # Manual median
  geom_vline(
    xintercept = median_m,
    colour = "#4472C4",
    linewidth = 0.8,
    linetype = "dashed"
  ) +
  
  # Opentrons median
  geom_vline(
    xintercept = median_o,
    colour = "#ED7D31",
    linewidth = 0.8,
    linetype = "dashed"
  ) +
  
  # Manual statistics
  annotate(
    "label",
    x = 80,
    y = y_max * 0.5,
    label = paste0(
      "Manual\n",
      "Median = ", round(median_m, 1), "%\n",
      "IQR = ", round(Q1_m, 1),
      "–", round(Q3_m, 1), "%"
    ),
    colour = "#4472C4",
    fill = "white",
    alpha = 0.95,
    size = 3.2,
    fontface = "bold",
    label.size = 0.2
  ) +
  
  # Opentrons statistics
  annotate(
    "label",
    x = 125,
    y = y_max * 0.5,
    label = paste0(
      "Opentrons\n",
      "Median = ", round(median_o, 1), "%\n",
      "IQR = ", round(Q1_o, 1),
      "–", round(Q3_o, 1), "%"
    ),
    colour = "#ED7D31",
    fill = "white",
    alpha = 0.95,
    size = 3.2,
    fontface = "bold",
    label.size = 0.2
  ) +
  
  # Colours
  scale_fill_manual(
    values = c(
      "Manual" = "#4472C4",
      "Opentrons" = "#ED7D31"
    )
  ) +
  
  # X-axis
  scale_x_continuous(
    breaks = seq(0, 150, 25),
    expand = c(0, 0)
  ) +
  
  # Display x-axis only to 150%
  # Values >150% are retained in the analysis
  coord_cartesian(
    xlim = c(0, 150)
  ) +
  
  # Labels
  labs(
    title = "HEK293 Intra-Method Peptide CV",
    x = "Peptide CV (%)",
    y = "Number of peptides",
    fill = "Method"
  ) +
  
  # Thesis-style theme
  theme_classic(base_size = 11) +
  
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 13
    ),
    
    axis.title = element_text(
      size = 11,
      colour = "grey20"
    ),
    
    axis.text = element_text(
      size = 10,
      colour = "grey20"
    ),
    
    axis.line = element_line(
      colour = "grey30",
      linewidth = 0.4
    ),
    
    axis.ticks = element_line(
      colour = "grey30",
      linewidth = 0.4
    ),
    
    legend.position = "none",
    
    #legend.title = element_blank(),
    
    #legend.text = element_text(
      #size = 10)
    ,
    
    plot.margin = margin(
      8, 8, 8, 8
    )
  )


# Display plot
plot_test


# Save figure for Word

# Note must choose correct name for data being analysed!
ggsave(
  "HeLa_CV_distribution.png",
  plot = plot_test,
  width = 17,
  height = 11,
  units = "cm",
  dpi = 600,
  bg = "white"
)

ggsave(
  "HEK_CV_distribution.png",
  plot = plot_test,
  width = 17,
  height = 11,
  units = "cm",
  dpi = 600,
  bg = "white"
)
