#-------------Step 1. 패키지 및 데이터 불러오기-----------------
library(Biostrings)
library(DECIPHER)
library(phangorn)
library(ape)

d <- readRDS("data/exam_data.rds")
dna <- readDNAStringSet("data/asv.fasta")

# ASV sequence 확인
dna

# ASV 개수
length(dna)

# 서열 길이 확인
summary(width(dna))

# ASV ID 확인
head(names(dna))

# Count table과 ASV ID 일치 여부
setequal(names(dna), colnames(d$counts))

# 중복 ID 확인
anyDuplicated(names(dna))
#-------------------Step 2. Multiple Sequence Alignment---------------------------
set.seed(123)

alignment <- DECIPHER::AlignSeqs(
  dna,
  processors = 1
)

# 정렬 결과 확인
alignment

# 정렬 후 서열 길이 확인
summary(width(alignment))

#-------------------Step 3. Genetic distance calculation------------------------

# Convert aligned sequences to phyDat format
phang.align <- phangorn::phyDat(
  as(alignment, "matrix"),
  type = "DNA"
)

# Check phyDat object
phang.align

# Calculate genetic distances using JC69 model
dm <- phangorn::dist.ml(
  phang.align,
  model = "JC69"
)

# Check distance matrix
dim(as.matrix(dm))

# Display first six ASVs
as.matrix(dm)[1:6, 1:6]

# Summary of genetic distances
summary(as.vector(dm))

# Check for non-finite distances
all(is.finite(dm))

#-------------------Step 4. Neighbor-Joining tree-------------------------------

# Construct Neighbor-Joining tree
treeNJ <- phangorn::NJ(dm)

# Check tree information
treeNJ

# Number of tips
ape::Ntip(treeNJ)

# Number of internal nodes
ape::Nnode(treeNJ)

# Check whether the tree is rooted
ape::is.rooted(treeNJ)

# Preliminary tree visualization
plot(treeNJ, cex = 0.5)

#-------------------Step 5. Check negative branch lengths----------------------

# Summary of branch lengths
summary(treeNJ$edge.length)

# Minimum branch length
min(treeNJ$edge.length)

# Number of negative branch lengths
sum(treeNJ$edge.length < 0)

# Identify negative branch lengths
which(treeNJ$edge.length < 0)

# Display negative branch length values
treeNJ$edge.length[treeNJ$edge.length < 0]

# Check whether all branch lengths are finite
all(is.finite(treeNJ$edge.length))
#-------------------Step 6. Midpoint rooting-----------------------------------

# Midpoint-root the NJ tree
tree_rooted <- phangorn::midpoint(treeNJ)

# Check rooted tree
tree_rooted

# Check rooting status
ape::is.rooted(tree_rooted)

# Number of tips
ape::Ntip(tree_rooted)

# Number of internal nodes
ape::Nnode(tree_rooted)

# Plot rooted tree
plot(tree_rooted, cex = 0.5)

#-------------------Step 7. Validate rooted tree-------------------------------

# 1. Check whether the tree is rooted
ape::is.rooted(tree_rooted)

# 2. Check whether all branch lengths are finite
all(is.finite(tree_rooted$edge.length))

# 3. Check whether all branch lengths are nonnegative
all(tree_rooted$edge.length >= 0)

# 4. Check whether tip IDs match count table ASV IDs
setequal(tree_rooted$tip.label, colnames(d$counts))

# 5. Check for duplicated tip IDs
anyDuplicated(tree_rooted$tip.label)

# 6. Check number of ASVs
ape::Ntip(tree_rooted) == ncol(d$counts)

# 7. Summary of rooted branch lengths
summary(tree_rooted$edge.length)

stopifnot(
  ape::is.rooted(tree_rooted),
  length(tree_rooted$edge.length) == nrow(tree_rooted$edge),
  all(is.finite(tree_rooted$edge.length)),
  all(tree_rooted$edge.length >= 0),
  anyDuplicated(tree_rooted$tip.label) == 0,
  anyDuplicated(colnames(d$counts)) == 0,
  setequal(tree_rooted$tip.label, colnames(d$counts)),
  ape::Ntip(tree_rooted) == ncol(d$counts)
)

#-------------------Step 8. Save rooted tree----------------------------------

# Create results directory
dir.create("results", showWarnings = FALSE)

# Save rooted tree in Newick format
ape::write.tree(
  tree_rooted,
  file = "results/rooted_tree.nwk"
)

# Check whether the file exists
file.exists("results/rooted_tree.nwk")

# Read saved Newick tree
tree_check <- ape::read.tree("results/rooted_tree.nwk")

# Validate saved tree
tree_check

ape::is.rooted(tree_check)

setequal(tree_check$tip.label, colnames(d$counts))

all(is.finite(tree_check$edge.length))

all(tree_check$edge.length >= 0)




# Check taxonomy structure
str(d$taxonomy)

# Check taxonomy information
head(d$taxonomy)

# Check column names
colnames(d$taxonomy)

# Check row names
head(rownames(d$taxonomy))


#-------------------Step 9. Match taxonomy to tree tips-------------------------
# Check phylum distribution
table(d$taxonomy$Phylum, useNA = "ifany")

# Check ASV IDs
setequal(tree_rooted$tip.label, rownames(d$taxonomy))

# Match taxonomy using ASV IDs
tax_tree <- d$taxonomy[tree_rooted$tip.label, , drop = FALSE]

# Check matching order
identical(rownames(tax_tree), tree_rooted$tip.label)

# Validate matching
stopifnot(
  setequal(tree_rooted$tip.label, rownames(d$taxonomy)),
  identical(rownames(tax_tree), tree_rooted$tip.label)
)

# Extract phylum information
phylum <- tax_tree$Phylum

# Handle missing taxonomy
phylum[is.na(phylum) | phylum == ""] <- "Unclassified"

# Check phylum distribution
table(phylum)

# Check matched taxonomy
head(tax_tree)


#-------------------Step 10. Figure 3------------------------------------------
# Define phylum colors
phylum_colors <- c(
  "Firmicutes"          = "#0072B2",
  "Bacteroidota"        = "#D55E00",
  "Bacteroidetes"       = "#D55E00",
  "Proteobacteria"      = "#009E73",
  "Actinobacteriota"    = "#CC79A7",
  "Actinobacteria"      = "#CC79A7",
  "Verrucomicrobiota"   = "#8B4513",
  "Desulfobacterota"    = "#6A3D9A",
  "Campylobacterota"    = "#B8860B",
  "Unclassified"        = "#707070"
)

# Identify additional phyla
extra_phyla <- setdiff(unique(phylum), names(phylum_colors))

if (length(extra_phyla) > 0) {
  extra_colors <- setNames(
    hcl.colors(length(extra_phyla), palette = "Dark 3"),
    extra_phyla
  )
  
  phylum_colors <- c(phylum_colors, extra_colors)
}

# Assign colors to individual ASVs
tip_colors <- unname(phylum_colors[phylum])

# Select only observed phyla
observed_phyla <- sort(unique(phylum))

# Validate colors
stopifnot(!anyNA(tip_colors))

# Check assigned colors
phylum_colors[observed_phyla]


# Function for Figure 3
draw_tree <- function() {
  
  layout(
    matrix(c(1, 2), ncol = 1),
    heights = c(1, 12)
  )
  
  # Phylum legend
  par(mar = c(0, 1, 0, 1))
  
  plot.new()
  
  legend(
    "center",
    legend = observed_phyla,
    col = phylum_colors[observed_phyla],
    pch = 16,
    pt.cex = 1.3,
    cex = 0.9,
    ncol = min(3, length(observed_phyla)),
    bty = "n",
    title = "Phylum"
  )
  
  # Phylogenetic tree
  par(mar = c(1, 1, 0, 1))
  
  ape::plot.phylo(
    tree_rooted,
    type = "phylogram",
    direction = "rightwards",
    use.edge.length = TRUE,
    show.tip.label = TRUE,
    tip.color = tip_colors,
    edge.color = "#333333",
    edge.width = 1.2,
    font = 1,
    cex = 0.78,
    label.offset = 0.002,
    y.lim = c(-4, 65),
    no.margin = FALSE
  )
  
  # Branch-length scale bar
  ape::add.scale.bar(
    x = 0,
    y = -2,
    length = 0.05,
    lwd = 2,
    cex = 0.9
  )
  
  layout(1)
}

# Display Figure 3
draw_tree()







# Create figures directory
dir.create("figures", showWarnings = FALSE)

# Save PNG
png(
  filename = "figures/Figure3.png",
  width = 8,
  height = 12,
  units = "in",
  res = 600,
  bg = "white"
)

draw_tree()

dev.off()

# Save PDF
pdf(
  file = "figures/Figure3.pdf",
  width = 8,
  height = 12
)

draw_tree()

dev.off()
