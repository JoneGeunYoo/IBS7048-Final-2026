#-------------------Step 1. Load packages
library(vegan)
library(phyloseq)
library(ape)
library(ggplot2)
library(patchwork)

#-------------------Step 2. Load data
d <- readRDS("data/exam_data.rds")

counts <- as.matrix(d$counts)
metadata <- d$metadata

# Check data
dim(counts)
head(metadata)

# Check read depth
range(rowSums(counts))

# Check sample order
identical(rownames(counts), rownames(metadata))

# Match sample order
metadata <- metadata[rownames(counts), ]

identical(rownames(counts), rownames(metadata))

# Check saved tree files
list.files(recursive = TRUE,
           pattern = "\\.(nwk|newick|tre|tree)$")
#-------------------Step 3. Import rooted tree
tree <- read.tree("results/rooted_tree.nwk")

# Check rooted tree
is.rooted(tree)

# Check the number of ASVs
Ntip(tree)
ncol(counts)

# Check ASV IDs
setequal(tree$tip.label, colnames(counts))

# Check branch lengths
all(is.finite(tree$edge.length))
all(tree$edge.length >= 0)

#-------------------Step 4. Calculate Bray-Curtis distance

# Calculate relative abundance
rel_abund <- sweep(counts, 1, rowSums(counts), "/")

# Check relative abundance
range(rowSums(rel_abund))

# Calculate Bray-Curtis distance
bray_dist <- vegdist(rel_abund, method = "bray")

# Check results
summary(bray_dist)

round(as.matrix(bray_dist)[1:5, 1:5], 4)


#-------------------Step 5. Create phyloseq object
OTU <- otu_table(counts, taxa_are_rows = FALSE)

TREE <- phy_tree(tree)

ps <- phyloseq(OTU, TREE)

# Check phyloseq object
ps

# Check the number of samples and ASVs
nsamples(ps)
ntaxa(ps)

# Check ASV IDs after merging
setequal(taxa_names(ps), colnames(counts))


#-------------------Step 6. Calculate UniFrac distances
# Normalized weighted UniFrac
weighted_dist <- UniFrac(ps,
                         weighted = TRUE,
                         normalized = TRUE,
                         parallel = FALSE,
                         fast = TRUE)

# Unweighted UniFrac
unweighted_dist <- UniFrac(ps,
                           weighted = FALSE,
                           normalized = TRUE,
                           parallel = FALSE,
                           fast = TRUE)

# Check results
summary(weighted_dist)
summary(unweighted_dist)

round(as.matrix(weighted_dist)[1:5, 1:5], 4)

round(as.matrix(unweighted_dist)[1:5, 1:5], 4)


#-------------------Step 7. Perform PCoA
# Bray-Curtis
pcoa_bray <- cmdscale(bray_dist,
                      k = 2,
                      eig = TRUE)

# Weighted UniFrac
pcoa_weighted <- cmdscale(weighted_dist,
                          k = 2,
                          eig = TRUE)

# Unweighted UniFrac
pcoa_unweighted <- cmdscale(unweighted_dist,
                            k = 2,
                            eig = TRUE)

#-------------------Step 8. Check negative eigenvalues
# Check eigenvalues
pcoa_bray$eig
pcoa_weighted$eig
pcoa_unweighted$eig

# Count negative eigenvalues
sum(pcoa_bray$eig < -1e-10)
sum(pcoa_weighted$eig < -1e-10)
sum(pcoa_unweighted$eig < -1e-10)

# Check minimum eigenvalues
min(pcoa_bray$eig)
min(pcoa_weighted$eig)
min(pcoa_unweighted$eig)


#-------------------Step 9. Calculate percentage explained
# Bray-Curtis
bray_percent <- pcoa_bray$eig[1:2] /
  sum(pcoa_bray$eig[pcoa_bray$eig > 1e-10]) * 100

# Weighted UniFrac
weighted_percent <- pcoa_weighted$eig[1:2] /
  sum(pcoa_weighted$eig[pcoa_weighted$eig > 1e-10]) * 100

# Unweighted UniFrac
unweighted_percent <- pcoa_unweighted$eig[1:2] /
  sum(pcoa_unweighted$eig[pcoa_unweighted$eig > 1e-10]) * 100

# Check percentage explained
round(bray_percent, 2)
round(weighted_percent, 2)
round(unweighted_percent, 2)



#-------------------Step 10. Prepare PCoA data
# Bray-Curtis
df_bray <- data.frame(
  PCoA1 = pcoa_bray$points[, 1],
  PCoA2 = pcoa_bray$points[, 2],
  metadata[rownames(pcoa_bray$points), ]
)

# Weighted UniFrac
df_weighted <- data.frame(
  PCoA1 = pcoa_weighted$points[, 1],
  PCoA2 = pcoa_weighted$points[, 2],
  metadata[rownames(pcoa_weighted$points), ]
)

# Unweighted UniFrac
df_unweighted <- data.frame(
  PCoA1 = pcoa_unweighted$points[, 1],
  PCoA2 = pcoa_unweighted$points[, 2],
  metadata[rownames(pcoa_unweighted$points), ]
)

# Check data
head(df_bray)
head(df_weighted)
head(df_unweighted)

# Check missing values
anyNA(df_bray)
anyNA(df_weighted)
anyNA(df_unweighted)



#-------------------Step 11. Define plot settings
library(ggplot2)
library(patchwork)

# Diet colors
diet_colors <- c(
  "Control" = "#2963A4",
  "Fiber" = "#BD4C22"
)

# Batch shapes
batch_shapes <- c(
  "A" = 16,
  "B" = 17
)

# Common theme
pcoa_theme <- theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(
      size = 14,
      face = "bold",
      hjust = 0.5
    ),
    axis.title = element_text(
      size = 12,
      face = "bold"
    ),
    axis.text = element_text(
      size = 11,
      color = "black"
    ),
    legend.title = element_text(
      size = 12,
      face = "bold"
    ),
    legend.text = element_text(size = 11),
    plot.tag = element_text(
      size = 16,
      face = "bold"
    ),
    aspect.ratio = 1
  )


#-------------------Step 12. Create PCoA plots
# Figure 4A. Bray-Curtis

p4a <- ggplot(df_bray,
              aes(x = PCoA1, y = PCoA2,
                  color = diet, shape = batch)) +
  
  geom_hline(yintercept = 0,
             linetype = "dashed",
             color = "grey80") +
  
  geom_vline(xintercept = 0,
             linetype = "dashed",
             color = "grey80") +
  
  geom_point(size = 3.5, alpha = 0.85) +
  
  scale_color_manual(values = diet_colors) +
  scale_shape_manual(values = batch_shapes) +
  
  labs(
    title = "Bray-Curtis",
    x = sprintf("PCoA 1 (%.2f%%)", bray_percent[1]),
    y = sprintf("PCoA 2 (%.2f%%)", bray_percent[2]),
    color = "Diet",
    shape = "Batch"
  ) +
  
  pcoa_theme

p4a


# Figure 4B. Weighted UniFrac

p4b <- ggplot(df_weighted,
              aes(x = PCoA1, y = PCoA2,
                  color = diet, shape = batch)) +
  
  geom_hline(yintercept = 0,
             linetype = "dashed",
             color = "grey80") +
  
  geom_vline(xintercept = 0,
             linetype = "dashed",
             color = "grey80") +
  
  geom_point(size = 3.5, alpha = 0.85) +
  
  scale_color_manual(values = diet_colors) +
  scale_shape_manual(values = batch_shapes) +
  
  labs(
    title = "Weighted UniFrac",
    x = sprintf("PCoA 1 (%.2f%%)", weighted_percent[1]),
    y = sprintf("PCoA 2 (%.2f%%)", weighted_percent[2]),
    color = "Diet",
    shape = "Batch"
  ) +
  
  pcoa_theme

p4b



# Figure 4C. Unweighted UniFrac

p4c <- ggplot(df_unweighted,
              aes(x = PCoA1, y = PCoA2,
                  color = diet, shape = batch)) +
  
  geom_hline(yintercept = 0,
             linetype = "dashed",
             color = "grey80") +
  
  geom_vline(xintercept = 0,
             linetype = "dashed",
             color = "grey80") +
  
  geom_point(size = 3.5, alpha = 0.85) +
  
  scale_color_manual(values = diet_colors) +
  scale_shape_manual(values = batch_shapes) +
  
  labs(
    title = "Unweighted UniFrac",
    x = sprintf("PCoA 1 (%.2f%%)", unweighted_percent[1]),
    y = sprintf("PCoA 2 (%.2f%%)", unweighted_percent[2]),
    color = "Diet",
    shape = "Batch"
  ) +
  
  pcoa_theme

p4c




#-------------------Step 13. Combine Figure 4
Figure4 <- (p4a | p4b | p4c) +
  
  plot_layout(guides = "collect") +
  
  plot_annotation(tag_levels = "A") &
  
  theme(legend.position = "bottom")

# Display Figure 4
Figure4



#-------------------Step 14. Save Figure 4
dir.create("figures", showWarnings = FALSE)

ggsave(
  filename = "figures/Figure4.png",
  plot = Figure4,
  width = 14,
  height = 5.5,
  units = "in",
  dpi = 600,
  bg = "white"
)




#-------------------Step 15. Prepare metadata for PERMANOVA
# Calculate original read depth
metadata$depth <- rowSums(counts)[rownames(metadata)]

# Set reference levels
metadata$diet <- factor(metadata$diet,
                        levels = c("Control", "Fiber"))

metadata$batch <- factor(metadata$batch,
                         levels = c("A", "B"))

# Align metadata to each distance matrix
meta_bray <- metadata[attr(bray_dist, "Labels"), ]

meta_weighted <- metadata[attr(weighted_dist, "Labels"), ]

meta_unweighted <- metadata[attr(unweighted_dist, "Labels"), ]

# Check sample order
identical(rownames(meta_bray),
          attr(bray_dist, "Labels"))

identical(rownames(meta_weighted),
          attr(weighted_dist, "Labels"))

identical(rownames(meta_unweighted),
          attr(unweighted_dist, "Labels"))

# Check metadata
head(meta_bray)



#-------------------Step 16. Perform PERMANOVA
# Bray-Curtis

set.seed(7048)

permanova_bray <- vegan::adonis2(
  bray_dist ~ batch + log2(depth) + diet,
  data = meta_bray,
  permutations = 999,
  by = "terms",
  strata = meta_bray$batch
)

permanova_bray



# Weighted UniFrac
set.seed(7048)

permanova_weighted <- vegan::adonis2(
  weighted_dist ~ batch + log2(depth) + diet,
  data = meta_weighted,
  permutations = 999,
  by = "terms",
  strata = meta_weighted$batch
)

permanova_weighted



# Unweighted UniFrac
set.seed(7048)

permanova_unweighted <- vegan::adonis2(
  unweighted_dist ~ batch + log2(depth) + diet,
  data = meta_unweighted,
  permutations = 999,
  by = "terms",
  strata = meta_unweighted$batch
)

permanova_unweighted




#-------------------Step 17. Extract diet effects
permanova_results <- data.frame(
  
  Distance = c("Bray-Curtis",
               "Weighted UniFrac",
               "Unweighted UniFrac"),
  
  Pseudo_F = c(
    permanova_bray["diet", "F"],
    permanova_weighted["diet", "F"],
    permanova_unweighted["diet", "F"]
  ),
  
  R2 = c(
    permanova_bray["diet", "R2"],
    permanova_weighted["diet", "R2"],
    permanova_unweighted["diet", "R2"]
  ),
  
  P_value = c(
    permanova_bray["diet", "Pr(>F)"],
    permanova_weighted["diet", "Pr(>F)"],
    permanova_unweighted["diet", "Pr(>F)"]
  )
)

# Display results
permanova_results

# Save results
write.csv(permanova_results,
          "results/Q4_PERMANOVA.csv",
          row.names = FALSE)



#-------------------Step 18. Calculate multivariate dispersion
# Weighted UniFrac dispersion by diet

disp_weighted <- vegan::betadisper(
  weighted_dist,
  group = meta_weighted$diet,
  type = "median"
)

# Check results
disp_weighted

# Mean distance to group spatial median
disp_weighted$group.distances

# Check individual distances
head(disp_weighted$distances)


#-------------------Step 19. Perform permutation test
set.seed(7048)

disp_test <- vegan::permutest(
  disp_weighted,
  permutations = 999
)

# Display results
disp_test


#-------------------Step 20. Save dispersion results
# Mean distance by diet
disp_summary <- data.frame(
  Diet = names(disp_weighted$group.distances),
  
  Mean_distance = as.numeric(
    disp_weighted$group.distances
  )
)

disp_summary

# Permutation test results
disp_results <- as.data.frame(disp_test$tab)

disp_results

# Save results
write.csv(
  disp_summary,
  "results/Q4_dispersion_summary.csv",
  row.names = FALSE
)

write.csv(
  disp_results,
  "results/Q4_PERMDISP.csv",
  row.names = TRUE
)



#-------------------Step 21. Visualize dispersion
boxplot(
  disp_weighted,
  col = c("#2963A4", "#BD4C22"),
  xlab = "Diet",
  ylab = "Distance to group spatial median",
  main = "Weighted UniFrac dispersion"
)





#-------------------Step 22. Prepare original count table
# Original count table
counts_original <- as.matrix(d$counts)

# Check dimensions
dim(counts_original)

# Check original sample order
head(rownames(counts_original))

# Original read depth
original_depth <- rowSums(counts_original)

# Check read depth
range(original_depth)

# Minimum read depth
min_depth <- min(original_depth)

min_depth


#-------------------Step 23. Perform rarefaction
set.seed(7048)
counts_rare <- vegan::rrarefy(
  counts_original,
  sample = min_depth
)

# Check dimensions
dim(counts_rare)

# Check rarefied read depth
range(rowSums(counts_rare))

# Check sample order
identical(
  rownames(counts_original),
  rownames(counts_rare)
)

# Check ASV order
identical(
  colnames(counts_original),
  colnames(counts_rare)
)

# Check number of ASVs with zero total reads
sum(colSums(counts_rare) == 0)



#-------------------Step 24. Recalculate unweighted UniFrac
# Create rarefied phyloseq object
OTU_rare <- otu_table(
  counts_rare,
  taxa_are_rows = FALSE
)

ps_rare <- phyloseq(
  OTU_rare,
  TREE
)

# Check phyloseq object
ps_rare

# Check number of samples and ASVs
nsamples(ps_rare)
ntaxa(ps_rare)

# Calculate unweighted UniFrac
unweighted_rare <- UniFrac(
  ps_rare,
  weighted = FALSE,
  normalized = TRUE,
  parallel = FALSE,
  fast = TRUE
)

# Check distance matrix
round(as.matrix(unweighted_rare)[1:5, 1:5], 4)




#-------------------Step 25. PERMANOVA after rarefaction
# Align metadata
meta_rare <- metadata[
  attr(unweighted_rare, "Labels"), ]

# Retain original read depth
meta_rare$depth <- original_depth[
  rownames(meta_rare)]

# Check sample order
identical(
  rownames(meta_rare),
  attr(unweighted_rare, "Labels")
)

# Check original depth
range(meta_rare$depth)

# PERMANOVA
set.seed(7048)

permanova_rare <- vegan::adonis2(
  unweighted_rare ~ batch + log2(depth) + diet,
  data = meta_rare,
  permutations = 999,
  by = "terms",
  strata = meta_rare$batch
)

permanova_rare



#-------------------Step 26. Compare rarefaction results
rare_comparison <- data.frame(
  
  Dataset = c(
    "Original",
    "Rarefied"
  ),
  
  Pseudo_F = c(
    permanova_unweighted["diet", "F"],
    permanova_rare["diet", "F"]
  ),
  
  R2 = c(
    permanova_unweighted["diet", "R2"],
    permanova_rare["diet", "R2"]
  ),
  
  P_value = c(
    permanova_unweighted["diet", "Pr(>F)"],
    permanova_rare["diet", "Pr(>F)"]
  )
)

# Display results
rare_comparison

# Save results
write.csv(
  rare_comparison,
  "results/Q4_rarefaction_comparison.csv",
  row.names = FALSE
)

