setwd("C:/Users/cmduncan/OneDrive - The University of Liverpool/_Thesis/3_Automation/3_1_Sonication_Replical_Biognosys_Final/Analysis/P0DTC2/pearsons")

# Matrix letters and labels
matrices <- c("B", "C", "D", "E")
labels <- c("Neat", "1:5", "1:10", "1:50")

# Save one figure containing all four plots
png("P0DTC2_correlations_2x2.png",
    width = 1800,
    height = 1800,
    res = 300)

# Arrange plots in a 2 x 2 layout
par(
  mfrow = c(2, 2),
  mar = c(3.5, 3.8, 2.0, 1.0),
  oma = c(0, 0, 0, 0),
  mgp = c(2.0, 0.6, 0),
  family = "A"
)

for(i in seq_along(matrices)) {
  
  # Import data
  filename <- paste0(
    "P0DTC2_only_exp5_data_t_no_matrix_",
    matrices[i],
    "_mean.csv"
  )
  
  data <- read.csv(filename)
  
  # Remove columns containing NA values
  data_clean <- data[, colSums(is.na(data)) == 0]
  
  # Create vectors
  vect1 <- as.numeric(data_clean[1, ])
  vect2 <- as.numeric(data_clean[2, ])
  
  # Remove non-positive values (cannot be log-transformed)
  valid <- vect1 > 0 & vect2 > 0 & 
    is.finite(vect1) & is.finite(vect2)
  
  x <- log10(vect1[valid])
  y <- log10(vect2[valid])
  
  # Correlation
  p <- cor.test(x, y)
  r <- round(unname(p$estimate), 2)
  
  # Linear regression model
  fit <- lm(y ~ x)
  
  # Predictions and 95% confidence intervals
  pred <- predict(
    fit,
    interval = "confidence",
    level = 0.95
  )
  
  # Order x values for confidence interval shading
  ord <- order(x)
  
  # Scatter plot
  plot(
    x,
    y,
    pch = 20,
    col = "black",
    cex = 0.6,
    cex.lab = 0.9,
    cex.axis = 0.8,
    cex.main = 0.9,
    xlab = expression("Sonicated (log"[10]*") Peptide Intensity"),
    ylab = expression("Not Sonicated (log"[10]*") Peptide Intensity"),
    main = paste("P0DTC2", labels[i])
  )
  
  # Shaded 95% confidence interval
  polygon(
    c(x[ord], rev(x[ord])),
    c(pred[ord, "lwr"], rev(pred[ord, "upr"])),
    col = adjustcolor("blue", alpha.f = 0.20),
    border = NA
  )
  
  # Line of best fit
  lines(
    x[ord],
    pred[ord, "fit"],
    col = "blue",
    lwd = 2
  )
  
  # Perfect correlation line
  abline(
    0, 1,
    col = "red",
    lwd = 2,
    lty = 2
  )
  
  # Redraw scatter points on top
  points(
    x,
    y,
    pch = 20,
    col = "black",
    cex = 0.6
  )
  
  # Legend
  legend(
    "topleft",
    legend = c(
      "Best fit",
      "95% CI",
      "Perfect correlation",
      paste0("r = ", r)
    ),
    col = c("blue", "blue", "red", NA),
    lty = c(1, NA, 2, NA),
    lwd = c(2, NA, 2, NA),
    pch = c(NA, 15, NA, NA),
    pt.cex = 1.2,
    pt.bg = c(NA, adjustcolor("blue", alpha.f = 0.20), NA, NA),
    bty = "n",
    cex = 0.75
  )
}

dev.off()
