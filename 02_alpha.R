# Problem 2. Alpha diversity
d <- readRDS("data/exam_data.rds")

counts <- as.matrix(d$counts)
metadata <- d$metadata

# Match sample IDs
metadata <- metadata[rownames(counts), ]

# Sequencing depth
metadata$depth <- rowSums(counts)

# Observed ASV richness
metadata$richness <- rowSums(counts > 0)

# Relative abundance
rel_abund <- counts / rowSums(counts)

# Shannon diversity (natural logarithm)
metadata$Shannon <- apply(rel_abund, 1, function(p) {
  p <- p[p > 0]
  -sum(p * log(p))
})

# Check results
head(metadata)

# Group means
aggregate(cbind(richness, Shannon) ~ diet,
          data = metadata,
          FUN = mean)

# Group standard deviations
aggregate(cbind(richness, Shannon) ~ diet,
          data = metadata,
          FUN = sd)



library(ggplot2)
library(patchwork)

# Diet colors
diet_colors <- c("Control" = "#2963A4",
                 "Fiber" = "#BD4C22")

# Figure 2A. Observed ASV richness
p1 <- ggplot(metadata,
             aes(x = diet, y = richness, color = diet)) +
  geom_boxplot(width = 0.55, outlier.shape = NA) +
  geom_point(aes(shape = batch),
             position = position_jitter(
               width = 0.15, height = 0, seed = 7048),
             size = 2.8, alpha = 0.85) +
  scale_color_manual(values = diet_colors) +
  scale_shape_manual(values = c("A" = 16, "B" = 17)) +
  labs(x = "Diet",
       y = "Observed ASV richness",
       title = "A",
       shape = "Batch") +
  guides(color = "none") +
  theme_classic(base_size = 14)

# Figure 2B. Shannon diversity
p2 <- ggplot(metadata,
             aes(x = diet, y = Shannon, color = diet)) +
  geom_boxplot(width = 0.55, outlier.shape = NA) +
  geom_point(aes(shape = batch),
             position = position_jitter(
               width = 0.15, height = 0, seed = 7048),
             size = 2.8, alpha = 0.85) +
  scale_color_manual(values = diet_colors) +
  scale_shape_manual(values = c("A" = 16, "B" = 17)) +
  labs(x = "Diet",
       y = "Shannon diversity",
       title = "B",
       shape = "Batch") +
  guides(color = "none") +
  theme_classic(base_size = 14)

# Combine panels
Figure2 <- (p1 + p2) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

print(Figure2)

# Save Figure 2
dir.create("figures", showWarnings = FALSE)

ggsave("figures/Figure2.png",
       plot = Figure2,
       width = 9,
       height = 5,
       dpi = 600,
       bg = "white")
#-------------------------------------------------------------
# Problem 2-b. Linear models

# Set reference levels
metadata$diet <- factor(metadata$diet,
                        levels = c("Control", "Fiber"))

metadata$batch <- factor(metadata$batch,
                         levels = c("A", "B"))

# Model 1: Unadjusted model
model1 <- lm(richness ~ diet,
             data = metadata)

# Model 2: Adjusted model
model2 <- lm(richness ~ diet + batch + log2(depth),
             data = metadata)

# Model summaries
summary(model1)
summary(model2)

# 95% confidence intervals
confint(model1)
confint(model2)


#---------------
# Problem 2-c. Residual plot

residual_data <- data.frame(
  Fitted = fitted(model2),
  Residuals = residuals(model2)
)

p_residual <- ggplot(residual_data,
                     aes(x = Fitted, y = Residuals)) +
  geom_point(size = 3,
             color = "#2963A4",
             alpha = 0.8) +
  geom_hline(yintercept = 0,
             linetype = "dashed",
             color = "red",
             linewidth = 0.7) +
  labs(x = "Fitted values",
       y = "Residuals",
       title = "Residuals vs Fitted Values") +
  theme_classic(base_size = 14)

print(p_residual)

ggsave("figures/Figure2-c.Residual_plot.png",
       plot = p_residual,
       width = 6,
       height = 5,
       dpi = 600,
       bg = "white")



#-------------------Save Problem 2 results
dir.create("results", showWarnings = FALSE)

# One row per mouse, in count-table order
alpha_table <- data.frame(sample_id = rownames(metadata), metadata,
                          row.names = NULL)
stopifnot(identical(alpha_table$sample_id, rownames(counts)),
          !anyNA(alpha_table))

# Diet summaries with sample standard deviations
group_summary <- do.call(rbind, lapply(levels(metadata$diet), function(g) {
  x <- metadata[metadata$diet == g, ]
  data.frame(diet = g, n = nrow(x),
             richness_mean = mean(x$richness), richness_sd = sd(x$richness),
             Shannon_mean = mean(x$Shannon), Shannon_sd = sd(x$Shannon))
}))

# All coefficients from both richness models
extract_terms <- function(fit, label) {
  tab <- coef(summary(fit))
  ci <- confint(fit, level = 0.95)[rownames(tab), , drop = FALSE]
  data.frame(model = label, term = rownames(tab),
             estimate = tab[, 1], std_error = tab[, 2],
             t_value = tab[, 3], p_value = tab[, 4],
             CI_lower = ci[, 1], CI_upper = ci[, 2],
             row.names = NULL)
}
model_results <- rbind(extract_terms(model1, "Unadjusted"),
                       extract_terms(model2, "Adjusted"))

write.csv(alpha_table, "results/Q2_alpha_diversity.csv", row.names = FALSE)
write.csv(group_summary, "results/Q2_group_summary.csv", row.names = FALSE)
write.csv(model_results, "results/Q2_linear_models.csv", row.names = FALSE)

print(group_summary)
print(model_results)

