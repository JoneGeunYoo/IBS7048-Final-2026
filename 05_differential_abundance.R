# Problem 5. Differential abundance
#-------------------Step 1. Load data
d <- readRDS("data/exam_data.rds")

# Extract data
counts <- as.matrix(d$counts)
metadata <- d$metadata
taxonomy <- d$taxonomy

# Check dimensions
dim(counts)
dim(metadata)
dim(taxonomy)

# Check data structure
head(metadata)
head(taxonomy)


#-------------------Step 2. Match sample and ASV IDs
# Match metadata to count table
metadata <- metadata[rownames(counts), , drop = FALSE]

# Match taxonomy to count table
taxonomy <- taxonomy[colnames(counts), , drop = FALSE]

# Verify ID matching
identical(rownames(counts), rownames(metadata))
identical(colnames(counts), rownames(taxonomy))

# Check missing family assignments
sum(is.na(taxonomy$Family))

# Check number of ASVs per family
table(taxonomy$Family)

# Check number of families
length(unique(taxonomy$Family))




#-------------------Step 3. Aggregate ASV counts by family
family_counts <- t(
  rowsum(
    t(counts),
    group = taxonomy$Family
  )
)

# Check dimensions
dim(family_counts)

# Preview family counts
family_counts[1:6, 1:5]

# Verify that total read counts are preserved
all(rowSums(family_counts) == rowSums(counts))

# Check number of zero counts
sum(family_counts == 0)




#-------------------Step 4. CLR transformation
# Add pseudocount and take natural logarithm
log_counts <- log(family_counts + 0.5)

# Calculate mean log count for each mouse
mean_log_counts <- rowMeans(log_counts)

# Center log counts within each mouse
clr_counts <- sweep(
  log_counts,
  MARGIN = 1,
  STATS = mean_log_counts,
  FUN = "-"
)

# Check dimensions
dim(clr_counts)

# Preview CLR values
round(clr_counts[1:6, 1:5], 4)

# Verify that CLR values are centered at zero
range(rowMeans(clr_counts))

# Check for non-finite values
all(is.finite(clr_counts))





#-------------------Step 5. Prepare metadata for regression
# Set reference levels
metadata$diet <- factor(
  metadata$diet,
  levels = c("Control", "Fiber")
)

metadata$batch <- factor(
  metadata$batch,
  levels = c("A", "B")
)

# Calculate original read depth
metadata$read_depth <- rowSums(counts)

# Log2 transformation
metadata$log2_depth <- log2(metadata$read_depth)

# Check metadata
head(metadata)

# Check reference levels
levels(metadata$diet)
levels(metadata$batch)

# Verify sample order
identical(rownames(metadata), rownames(clr_counts))






#-------------------Step 6. Fit a single family model
# Prepare data for one family
test_data <- metadata

test_data$CLR <- clr_counts[, "Akkermansiaceae"]

# Fit adjusted linear model
test_model <- lm(
  CLR ~ diet + batch + log2_depth,
  data = test_data
)

# Check model results
summary(test_model)

# Extract Fiber coefficient
coef(summary(test_model))["dietFiber", ]

# Extract 95% confidence interval
confint(test_model, "dietFiber")




#-------------------Step 7. Fit models for all families
family_results <- lapply(
  colnames(clr_counts),
  function(fam) {
    
    # Prepare regression data
    model_data <- metadata
    model_data$CLR <- clr_counts[, fam]
    
    # Fit adjusted linear model
    model <- lm(
      CLR ~ diet + batch + log2_depth,
      data = model_data
    )
    
    # Extract coefficient table
    coef_table <- coef(summary(model))
    
    # Extract 95% confidence interval
    ci <- confint(model, "dietFiber")
    
    # Return results
    data.frame(
      Family = fam,
      Beta = coef_table["dietFiber", "Estimate"],
      CI_lower = ci[1],
      CI_upper = ci[2],
      p_value = coef_table["dietFiber", "Pr(>|t|)"]
    )
  }
)

# Combine results into one data frame
family_results <- do.call(rbind, family_results)

# Remove row names
rownames(family_results) <- NULL

# Check results
dim(family_results)
family_results




#-------------------Step 8. Benjamini-Hochberg correction
# Adjust p-values across all families
family_results$q_value <- p.adjust(
  family_results$p_value,
  method = "BH"
)

# Sort by adjusted p-value
family_results <- family_results[
  order(family_results$q_value),
]

# Reset row names
rownames(family_results) <- NULL

# Display all results
print(family_results, digits = 5)

# Count significant families
sum(family_results$q_value < 0.05)

# Extract significant families
significant_families <- subset(
  family_results,
  q_value < 0.05
)

# Display significant families
significant_families




#-------------------Step 9. Save differential abundance results
# Create results directory
dir.create("results", showWarnings = FALSE)

# Save all family-level results
write.csv(
  family_results,
  "results/Q5_differential_abundance.csv",
  row.names = FALSE
)




#-------------------Step 10. Load packages for Figure 5
library(ggplot2)
library(ggrepel)
library(patchwork)


#-------------------Step 11. Prepare volcano plot data
volcano_data <- family_results

# Calculate -log10(q)
volcano_data$neg_log10_q <- -log10(
  volcano_data$q_value
)

# Classify differential abundance
volcano_data$Significance <- ifelse(
  volcano_data$q_value < 0.05 &
    volcano_data$Beta > 0,
  "Higher in Fiber",
  ifelse(
    volcano_data$q_value < 0.05 &
      volcano_data$Beta < 0,
    "Lower in Fiber",
    "Not significant"
  )
)

# Set factor order
volcano_data$Significance <- factor(
  volcano_data$Significance,
  levels = c(
    "Higher in Fiber",
    "Lower in Fiber",
    "Not significant"
  )
)

# Check classification
table(volcano_data$Significance)

# Check significant families
subset(
  volcano_data,
  q_value < 0.05
)

# Significance threshold
-log10(0.05)




#-------------------Step 12. Create Figure 5A
p5a <- ggplot(
  volcano_data,
  aes(
    x = Beta,
    y = neg_log10_q
  )
) +
  
  # Vertical reference line
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey55",
    linewidth = 0.5
  ) +
  
  # Horizontal significance threshold
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    color = "grey40",
    linewidth = 0.5
  ) +
  
  # Plot all families
  geom_point(
    aes(color = Significance),
    size = 3.5,
    alpha = 0.9
  ) +
  
  # Label significant families
  geom_text_repel(
    data = subset(volcano_data, q_value < 0.05),
    aes(label = Family),
    size = 3.8,
    fontface = "bold",
    box.padding = 0.6,
    point.padding = 0.4,
    max.overlaps = Inf,
    seed = 7048
  ) +
  
  # Add threshold label
  annotate(
    "text",
    x = 1.8,
    y = -log10(0.05) + 0.17,
    label = "q = 0.05",
    hjust = 1,
    size = 3.4,
    color = "grey35"
  ) +
  
  # Set colors
  scale_color_manual(
    values = c(
      "Higher in Fiber" = "#D55E00",
      "Lower in Fiber" = "#0072B2",
      "Not significant" = "grey70"
    )
  ) +
  
  # Set axis ranges
  scale_x_continuous(
    limits = c(-2, 2),
    breaks = seq(-2, 2, 0.5)
  ) +
  
  scale_y_continuous(
    limits = c(0, 6),
    breaks = seq(0, 6, 1)
  ) +
  
  # Axis labels
  labs(
    x = expression("Fiber coefficient (" * beta * ")"),
    y = expression(-log[10](q)),
    color = NULL
  ) +
  
  # Theme
  theme_classic(base_size = 12) +
  
  theme(
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    legend.position = "bottom",
    legend.text = element_text(size = 9),
    plot.margin = ggplot2::margin(10, 10, 10, 10)
  )

# Display Figure 5A
p5a




#-------------------Step 13. Identify the top family
# Identify the family with the smallest q-value
top_result <- family_results[
  which.min(family_results$q_value),
]

# Extract family name
top_family <- top_result$Family

# Check results
top_result
top_family

# Calculate exp(beta)
exp_beta <- exp(top_result$Beta)

exp_beta

# Calculate exponentiated 95% CI
exp(
  c(
    top_result$CI_lower,
    top_result$CI_upper
  )
)





#-------------------Step 14. Prepare boxplot data
boxplot_data <- metadata

# Extract CLR values of the top family
boxplot_data$CLR <- clr_counts[, top_family]

# Check data
head(boxplot_data)

# Check sample size
table(boxplot_data$diet, boxplot_data$batch)

# Calculate group means
aggregate(
  CLR ~ diet,
  data = boxplot_data,
  FUN = mean
)

# Calculate group medians
aggregate(
  CLR ~ diet,
  data = boxplot_data,
  FUN = median
)




#-------------------Step 15. Create Figure 5B
p5b <- ggplot(
  boxplot_data,
  aes(
    x = diet,
    y = CLR
  )
) +
  
  # Boxplot
  geom_boxplot(
    width = 0.55,
    fill = "grey95",
    color = "black",
    linewidth = 0.6,
    outlier.shape = NA
  ) +
  
  # Individual mice
  geom_point(
    aes(color = batch),
    position = position_jitter(
      width = 0.13,
      height = 0,
      seed = 7048
    ),
    size = 2.8,
    alpha = 0.85
  ) +
  
  # Batch colors
  scale_color_manual(
    values = c(
      "A" = "#0072B2",
      "B" = "#E69F00"
    )
  ) +
  
  # Axis labels
  labs(
    title = top_family,
    x = "Diet",
    y = "Centered log-ratio (CLR)",
    color = "Batch"
  ) +
  
  # Theme
  theme_classic(base_size = 12) +
  
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 13
    ),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    plot.margin = ggplot2::margin(10, 10, 10, 10)
  )

# Display Figure 5B
p5b





#-------------------Step 16. Combine Figure 5
Figure5 <- (p5a | p5b) +
  
  plot_layout(
    widths = c(1.25, 1)
  ) +
  
  plot_annotation(
    tag_levels = "A"
  ) &
  
  theme(
    plot.tag = element_text(
      face = "bold",
      size = 16
    )
  )

# Display combined figure
Figure5




#-------------------Step 17. Save Figure 5
dir.create("figures", showWarnings = FALSE)

ggsave(
  filename = "figures/Figure5.png",
  plot = Figure5,
  width = 12,
  height = 5.5,
  units = "in",
  dpi = 300,
  bg = "white"
)

ggsave(
  filename = "figures/Figure5.pdf",
  plot = Figure5,
  width = 12,
  height = 5.5,
  units = "in",
  bg = "white"
)
