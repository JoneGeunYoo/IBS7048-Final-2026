# Problem 1. Study design and community composition

# Check working directory
getwd()

# Create output folders
dir.create("figures", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

# Check input files
list.files("data")

#--------------------Step 1. 데이터 구조 확인---------------------------
# Load exam data
d <- readRDS("data/exam_data.rds")

# Check data structure
str(d)
#-----------------Step 2. FASTA 파일 확인 결과-------------------------------
# Load ASV sequences
dna <- Biostrings::readDNAStringSet("data/asv.fasta")

# Check ASV sequences
dna
# --------------------Problem 1(a)Step 3. 각 객체의 ID 중복 여부 확인----------------------------

# Assign data objects
counts <- d$counts
metadata <- d$metadata
taxonomy <- d$taxonomy

# Check duplicate sample IDs
anyDuplicated(rownames(counts))
anyDuplicated(rownames(metadata))

# Check duplicate ASV IDs
anyDuplicated(colnames(counts))
anyDuplicated(rownames(taxonomy))
anyDuplicated(names(dna))
#----------------------Step 4. 객체 간 ID 일치 여부 확인--------------------------------
# Check whether sample IDs match
setequal(rownames(counts), rownames(metadata))

# Check whether ASV IDs match
setequal(colnames(counts), rownames(taxonomy))
setequal(colnames(counts), names(dna))

# Check whether IDs are in the same order
identical(rownames(counts), rownames(metadata))
identical(colnames(counts), rownames(taxonomy))
identical(colnames(counts), names(dna))
#----------------------Step 5.ID 순서 재정렬 (Reordering)--------------------------
# Reorder objects according to the count table
metadata <- metadata[rownames(counts), ]
taxonomy <- taxonomy[colnames(counts), ]
dna <- dna[match(colnames(counts), names(dna))]

# Verify the order of IDs after reordering
identical(rownames(counts), rownames(metadata))
identical(colnames(counts), rownames(taxonomy))
identical(colnames(counts), names(dna))

#-------------------Step 6. Count table의 차원 및 Read depth 확인--------------------
# Check the dimensions of the count table
dim(counts)

# Calculate sequencing depth per sample
read_depth <- rowSums(counts)

# Check sequencing depth of each sample
read_depth

# Check the range of sequencing depth
range(read_depth)
#---------------- Step 7. Diet-by-batch 교차표 작성 ----------------

# Create a diet-by-batch contingency table
diet_batch <- table(metadata$diet, metadata$batch)

# Display the contingency table
diet_batch

# Add row and column totals
addmargins(diet_batch)
# Save the contingency table
write.csv(
  addmargins(diet_batch),
  "results/Problem1_diet_batch.csv"
)

#---------------- Problem 1(b) ----------------

#---------------- Step 9. Read depth와 Metadata 결합 ----------------

# Add sequencing depth to metadata
metadata$read_depth <- read_depth

# Check the first 6 rows
head(metadata)

# Check the structure of metadata
str(metadata)
#---------------- Step 10. Figure 1A 작성 ----------------

# Load ggplot2
library(ggplot2)
# Set seed for reproducible jitter
set.seed(7048)

# Create Figure 1A
p1a <- ggplot(metadata, aes(x = diet,
                            y = read_depth,
                            fill = diet)) +
  
  geom_boxplot(width = 0.55,
               alpha = 0.6,
               outlier.shape = NA) +
  
  geom_jitter(width = 0.12,
              height = 0,
              size = 2.5,
              alpha = 0.8) +
  
  facet_wrap(~ batch,
             labeller = label_both) +
  
  scale_fill_manual(values = c("Control" = "#4DBBD5",
                               "Fiber" = "#E64B35")) +
  
  labs(x = "Diet",
       y = "Sequencing depth (reads)",
       tag = "A") +
  
  theme_classic(base_size = 14) +
  
  theme(legend.position = "none",
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"),
        plot.tag = element_text(face = "bold"))

# Display Figure 1A
p1a
#---------------- Step 11. Relative abundance 계산 ----------------

# Calculate relative abundance of each ASV
relative_abundance <- sweep(counts, 1, read_depth, "/")

# Check the first 6 samples and 6 ASVs
relative_abundance[1:6, 1:6]

# Check the sum of relative abundances per sample
rowSums(relative_abundance)

# Verify that all row sums are equal to 1
all(abs(rowSums(relative_abundance) - 1) < 1e-10)
#---------------- Step 12. Family 수준의 상대풍부도 계산 ----------------

# Check the number of ASVs per family
table(taxonomy$Family)

# Aggregate ASV relative abundances at the family level
family_abundance <- t(
  rowsum(t(relative_abundance), group = taxonomy$Family)
)

# Check the dimensions
dim(family_abundance)

# Check the first 6 samples and 6 families
family_abundance[1:6, 1:6]

# Verify that relative abundances sum to 1
all(abs(rowSums(family_abundance) - 1) < 1e-10)
#---------------- Step 13. 상위 6개 Family 선정 ----------------

# Calculate mean relative abundance across all mice
family_mean <- colMeans(family_abundance)

# Sort families in descending order
family_mean <- sort(family_mean, decreasing = TRUE)

# Display mean relative abundance as percentages
round(family_mean * 100, 3)
# Select the top six families
top6_families <- names(family_mean)[1:6]

# Check the selected families
top6_families

# Check their mean relative abundances
round(family_mean[1:6] * 100, 3)

# Identify the remaining families
other_families <- setdiff(colnames(family_abundance),
                          top6_families)

# Check the number of remaining families
length(other_families)

# Combine the top six families and Other
family_top6 <- cbind(
  family_abundance[, top6_families],
  Other = rowSums(family_abundance[, other_families])
)

# Check the dimensions
dim(family_top6)

# Check the first six samples
head(family_top6)

# Verify that relative abundances sum to 1
all(abs(rowSums(family_top6) - 1) < 1e-10)




#---------------- Step 14. Long format 변환 및 Metadata 결합 ----------------

# Convert wide format to long format
family_long <- data.frame(
  Sample = rep(rownames(family_top6), each = ncol(family_top6)),
  Family = rep(colnames(family_top6), times = nrow(family_top6)),
  Abundance = as.vector(t(family_top6))
)

# Add diet and batch information
family_long$diet <- metadata[family_long$Sample, "diet"]
family_long$batch <- metadata[family_long$Sample, "batch"]

# Set family order according to mean relative abundance
family_long$Family <- factor(
  family_long$Family,
  levels = c(top6_families, "Other")
)

# Check the dimensions
dim(family_long)

# Check the first 14 rows
head(family_long, 14)

# Check for missing values
colSums(is.na(family_long))

#---------------- Step 15. Figure 1B 작성 ----------------

# Define colors for each family
family_colors <- c(
  "Lachnospiraceae"  = "#3C5488",
  "Muribaculaceae"   = "#00A087",
  "Oscillospiraceae" = "#E64B35",
  "Bacteroidaceae"   = "#4DBBD5",
  "Rikenellaceae"    = "#F39B7F",
  "Ruminococcaceae"  = "#8491B4",
  "Other"            = "#D3D3D3"
)

# Create Figure 1B
p1b <- ggplot(family_long,
              aes(x = Sample,
                  y = Abundance,
                  fill = Family)) +
  
  geom_col(width = 0.95,
           position = position_stack(reverse = TRUE)) +
  
  facet_grid(~ batch + diet,
             scales = "free_x",
             space = "free_x") +
  
  scale_fill_manual(values = family_colors) +
  
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    breaks = seq(0, 1, 0.25),
    expand = c(0, 0)
  ) +
  
  scale_x_discrete(expand = expansion(add = 0.5)) +
  
  labs(x = "Sample ID",
       y = "Relative abundance (%)",
       fill = "Family",
       tag = "B") +
  
  theme_classic(base_size = 14) +
  
  theme(
    axis.text.x = element_text(angle = 90,
                               hjust = 1,
                               vjust = 0.5,
                               size = 8),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold",
                              size = 11),
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    legend.text = element_text(size = 10),
    plot.tag = element_text(face = "bold"),
    panel.spacing.x = grid::unit(0.4, "lines")
  ) +
  
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

# Display Figure 1B
p1b


#---------------- Step 16. Figure 1A와 Figure 1B 결합 ----------------

# Load patchwork
library(patchwork)

# Combine Figure 1A and Figure 1B
figure1 <- (p1a / p1b) +
  plot_layout(heights = c(1, 1.3))

# Display the combined figure
set.seed(7048)
figure1


# Save Figure 1 as a high-resolution PNG
set.seed(7048)

ggsave(
  filename = "figures/Figure1.png",
  plot = figure1,
  width = 12,
  height = 10,
  units = "in",
  dpi = 600,
  bg = "white"
)

# Save Figure 1 as a PDF
set.seed(7048)

ggsave(
  filename = "figures/Figure1.pdf",
  plot = figure1,
  width = 12,
  height = 10,
  units = "in",
  bg = "white"
)

# Check saved figures
list.files("figures")



#---------------- Step 17. 분석 결과 저장 ----------------

# Save sequencing depth and metadata
write.csv(
  metadata,
  "results/Problem1_read_depth.csv",
  row.names = TRUE
)

# Create a family abundance summary table
family_summary <- data.frame(
  Rank = seq_along(family_mean),
  Family = names(family_mean),
  Mean_relative_abundance = as.numeric(family_mean),
  Percentage = as.numeric(family_mean) * 100
)

# Check the summary table
family_summary

# Save the summary table
write.csv(
  family_summary,
  "results/Problem1_family_mean.csv",
  row.names = FALSE
)

# Save relative abundances of all 17 families
write.csv(
  family_abundance,
  "results/Problem1_family_abundance.csv",
  row.names = TRUE
)

# Save the data used for Figure 1B
write.csv(
  family_long,
  "results/Problem1_family_top6.csv",
  row.names = FALSE
)




# Calculate sequencing depth statistics by diet and batch
depth_summary <- aggregate(
  read_depth ~ batch + diet,
  data = metadata,
  FUN = function(x) c(
    n = length(x),
    Mean = mean(x),
    SD = sd(x),
    Median = median(x),
    Min = min(x),
    Max = max(x)
  )
)

# Convert the results into a data frame
depth_summary <- data.frame(
  depth_summary[, 1:2],
  depth_summary$read_depth
)

# Display the summary statistics
depth_summary

# Save the summary statistics
write.csv(
  depth_summary,
  "results/Problem1_depth_summary.csv",
  row.names = FALSE
)


# Check all saved results
list.files("results")

# Check all saved figures
list.files("figures")
