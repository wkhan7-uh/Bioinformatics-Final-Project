# My aim for the final project is to compare the gene expression of antigen presentation 
# molecules between different diet groups mainly lean and obese. The organisms I am selecting 
# and comparing my RNA single cell sequencing data are mice (data from our lab) 
# and human RNA single nucleus single cell sequencing (public data set downloaded).
# My goal is to identify changes/pattern in antigen presentation in both mice and human adipose 
# tissue. I have created a folder name final project and added all my data set and R in it 
# to make it easier for accessing, loading data and saving data. 
# I will proceed with this project by analyzing data step wise as follows:
  # First mice data analysis
  # Second human data analysis
##############################Mice data analysis############################################
###############################Breakdown of step#############################################

# Dataset used is single cell RNA sequencing from fully integrated Seurat v4 R data object are 
# Available via the NCBI GEO with the primary accession code GSE182233
# Main groups of interest:
# Lean  - mice with low fat diet.
# Obese - mice fed high fat diet to make obese
# WL    - mice after weight loss.
# Aim of analysis:
# To explore  non classical MHC gene expression in cDC1 and cDC2 subset
# between the different groups in adipose tissue

# Step 1: Load libraries

library(Seurat)
library(ggplot2)
library(viridis)
library(ggpubr)
library(RColorBrewer)
library(viridisLite)
library(gplots)

# Step 2: loading the dataset and assigning a variable name "data.integrated_reduced" 
# so I can use it later in  the analysis. Setwd command lets R know the location/folder
# the data is and readRDS command actually reads/loads the file and saves it with variable 
# name I selected.
# Note: For setwd absolute path of folder containing the data was copied and for readRDS
# the absolute path of the actual dataset was added. Also make sure to convert "\" to 
# "/" brackets as it will give error. 

setwd("C:/Users/wisha/OneDrive/Desktop/Bioinformatic/R Studio")
data.integrated_reduced <- readRDS("C:/Users/wisha/OneDrive/Desktop/Bioinformatic/R Studio/data.integrated_reduced.rds")

# Step 3: # Check the assays available in the Seurat object.
# Assays contain gene expression data or other molecular measurements.
# This helps identify which datasets are available for downstream analysis.

names(data.integrated_reduced) 

# Step 4: Get the cell labels from the highlevel3 column.
# Assign these labels as the main identities of the cells in Seurat.
#Note: we are not creating new cell types or identifying cells from scratch.
# We are simply taking cell labels that already exist in the dataset 
# and telling Seurat to use them as the active cell identities.

Idents(data.integrated_reduced) <- data.integrated_reduced$highlevel3
levels(Idents(data.integrated_reduced)

# Step 5: # orig.ident: Column containing the original sample ID for each cell.
# Idents(): Assign the original sample IDs as the active identities of the cells.
# levels(): Display all the different sample IDs/groups in the dataset.
# Assign original sample IDs as the active cell identities and 
# Display all the different sample groups.

Idents(data.integrated_reduced) <- data.integrated_reduced$orig.ident
levels(Idents(data.integrated_reduced))

# Step 6: Set color scheme for the different study groups.
# cols: Stores the colors assigned to each group.
# c(): Combines all the group colors into one vector.
# Hex codes: Specify the exact color for each group.
# These colors can be used later when creating graphs and plots.

cols = c("Lean"="#878787","Obese"="#518db6","WL"="#94cc73","WC"="#e96b53")

# Step 7: # Display all the different groups (sample IDs) in the Seurat object.
# Shows the categories currently assigned as active cell identities.

levels(Idents(data.integrated_reduced))

# Step 8: Set RNA as the default assay for subsequent Seurat operations.
# Select cDC1, Cycling cDC1, and Activated cDC1 cells
# from the original dataset and save them in a new object called cDC1.
# Select cDC2, Cycling cDC2, and Activated cDC2 cells
# from the original dataset and save them in a new object called cDC2.
# and also from the original dataset and save moDCs as moDC.

DefaultAssay(data.integrated_reduced)<- "RNA"

cDC1<- subset(data.integrated_reduced, highlevel3=="cDC1"|highlevel3== "Cycling cDC1"|highlevel3== "Activated cDC1")

cDC2<- subset(data.integrated_reduced, highlevel3=="cDC2"|highlevel3== "Cycling cDC2"|highlevel3== "Activated cDC2")


#Step 9: MHC-I expression in cDC1, cDC2 and moDCs.

# Create violin plots to examine the expression of selected
# non-classical MHC-I genes in cDC1, cDC2, moDC cells 
# (H2-M3, H2-Q4, H2-Q6, H2-Q7, H2-T22, H2-T23)
# features: Genes whose expression will be examined.
# group.by: Groups cells according to their original sample ID.
# split.by: Splits the plots according to the original sample ID.
# split.plot: Displays split violin plots.
# stack: Arranges the gene plots vertically.
# flip: Changes the plot orientation.
# fill.by: Determines the colors used to fill the plots.
# cols: Uses the color scheme defined earlier.
# theme(): Adjusts the appearance of the plot.
# Keeps X-axis labels horizontal and centered.
# Makes group labels bold and italic.
# Removes the X-axis title. 

VlnPlot(cDC1, features = c("H2-M3","H2-Q4", "H2-Q6", "H2-Q7", "H2-T22", "H2-T23"), group.by = "orig.ident", split.by = "orig.ident", split.plot= T, stack=T, flip=T, fill.by="ident", cols=cols) + theme(axis.text.x = element_text(angle=0, hjust=0.5), strip.text = element_text(face="bold.italic"), axis.title.x = element_blank())
VlnPlot(cDC2, features = c("H2-M3","H2-Q4", "H2-Q6", "H2-Q7", "H2-T22", "H2-T23"), group.by = "orig.ident", split.by = "orig.ident", split.plot= T, stack=T, flip=T, fill.by="ident", cols=cols) + theme(axis.text.x = element_text(angle=0, hjust=0.5), strip.text = element_text(face="bold.italic"), axis.title.x = element_blank())
VlnPlot(moDC, features = c("H2-M3","H2-Q4", "H2-Q6", "H2-Q7", "H2-T22", "H2-T23"), group.by = "orig.ident", split.by = "orig.ident", split.plot= T, stack=T, flip=T, fill.by="ident", cols=cols) + theme(axis.text.x = element_text(angle=0, hjust=0.5), strip.text = element_text(face="bold.italic"), axis.title.x = element_blank())

##############################Human data analysis############################################
###############################Breakdown of step#############################################

# Dataset used is single cell nucleus RNA sequencing (SCP3116) paper titled 
# Selective remodeling of the adipose niche in obesity and weight loss 
# Main groups of interest:
# Lean  - individuals without obesity.
# Obese - individuals with obesity.
# WL    - individuals after weight loss.
# Aim of analysis:
# To explore  non classical MHC gene expression in cDC1 and cDC2
# between the different groups in adipose tissue

# Step 1: load libraries and dataset 
# One important detail: .h5ad is not a Seurat file, so it cannot load it using readRDS()
# As I did for mouse dataset which was in .rds format it is in h5ad which is 
# AnnData (Annotated Data) a data structure used to store single-cell
# gene expression data, commonly used in Python.
# It can stores:
# 1. Gene expression data – gene expression levels in individual cells.
# 2. Cell metadata – information about each cell, such as cell type and sample ID.
# 3. Gene metadata – information about the genes.
# 4. Dimensional reductions – coordinates used for visualisation, such as UMAP.
# So first make sure which packages required so 
# AnnData = data structure and format.
# BiocManager = package installation manager.
# anndataR = package for importing and working with AnnData files in R.
# Seurat = package for analysing and visualising single-cell data (already used for mouse 
# as well) but in this case have to convert h5ad format to seurat object first

# Install BiocManager for managing Bioconductor packages.
install.packages("BiocManager")

# Install anndataR for importing .h5ad files and save it as rds. 
# Usually we get packages from R repository by using install.packages but for this we are getting anndataR from
# bioconductors which is better step to avoid version issues

BiocManager::install("anndataR")

# Load Seurat for single-cell RNA-seq analysis.
library(Seurat)

# Load anndataR for importing AnnData (.h5ad) files.
library(anndataR)

# Load ggplot2 to customise the appearance of plots.
library(ggplot2)

# Specify the path to the downloaded human dataset.
h5ad_file <- "C:/Users/wisha/OneDrive/Desktop/Bioinformatic/Final project/global_miranda_only_scp_lite.h5ad"

# Import the AnnData file and convert it into a Seurat object.
# An error occurred when I run this code, it asked for additional installation of rhdf5
# as the data.miranda created it gave warning saying counts and data layer not found. So
# will first look at the data into additional steps before saving it into rds or going into
# step 2

# Install rhdf5 for reading HDF5-based AnnData files.
BiocManager::install("rhdf5")

data.miranda <- read_h5ad(h5ad_file, as = "Seurat")

# Save the imported Seurat object as an RDS file.
# this code saved it somewhere else, I want to save it in Bioinformatics folder so I 
# absolute file path to save it
saveRDS(data.miranda, "data.miranda.rds")

# Save the Miranda Seurat object in the folder containing the original dataset.
saveRDS(data.miranda,
        "C:/Users/wisha/OneDrive/Desktop/Bioinformatic/Final project/data.miranda.rds")

# Step 1.5: Check the imported Seurat object following the warning during import.

# Display a summary of the imported dataset.
data.miranda

# Display the available assays.
Assays(data.miranda)

# Display the available expression layers in the RNA assay.
Layers(data.miranda[["RNA"]])

# Check the dimensions of the X expression layer.
dim(LayerData(data.miranda, assay = "RNA", layer = "X"))


# Step 2: Explore the Miranda dataset and identify the cell types of interest.
# Inspect the Seurat object and its metadata to identify cDC1 and cDC2.
# The metadata inspection is important because the human dataset has a different
# organisation and annotation structure from the previous mouse dataset.

# Display the components of the Seurat object.
names(data.miranda)

# Display the available gene expression assays.
Assays(data.miranda)

# Display the active cell identities.
Idents(data.miranda)

# Display the different cell identity categories.
levels(Idents(data.miranda))

# Display the available metadata columns.
colnames(data.miranda[[]])

# Display the first six rows of cell metadata.
head(data.miranda[[]])

# Count cells in each experimental condition.
table(data.miranda$condition)

# Count cells in each broad cell type.
table(data.miranda$cell_type_level1)

# Count cells in each detailed cell type.
table(data.miranda$cell_type_level2)


# Step 3: Identify the dendritic cell populations.
# Examine the myeloid compartment because it contains dendritic cells.

# Extract the broad myeloid population.
data.myeloid <- subset(data.miranda, subset = cell_type_level1 == "Myeloid")

# Examine the detailed cell types within the myeloid population.
table(data.myeloid$cell_type_level2)

# Inspect the published cell-state annotations within the Mono_DC population.
table(data.miranda$cell_state[
  data.miranda$cell_type_level2 == "Mono_DC"
])

# The Miranda study identifies MYE4 as cDC2 and MYE9 as cDC1.
# These annotations are used to extract the two populations for analysis.


# Step 4: Extract and annotate cDC1 and cDC2.
# Extract MYE4 and MYE9 using the published cell-state annotations.

data.dc <- subset(data.miranda, subset = cell_state %in% c("MYE4", "MYE9"))

# Count cells in each selected dendritic cell population.
table(data.dc$cell_state)

# Compare the number of cells in each population across conditions.
table(data.dc$cell_state, data.dc$condition)

# Create a new metadata column for clearer dendritic cell labels.
# The original cell_state annotations are kept unchanged.
data.dc$DC_subtype <- NA

# Label MYE4 cells as cDC2.
data.dc$DC_subtype[data.dc$cell_state == "MYE4"] <- "cDC2"

# Label MYE9 cells as cDC1.
data.dc$DC_subtype[data.dc$cell_state == "MYE9"] <- "cDC1"

# Count cells in each newly labelled dendritic cell population.
table(data.dc$DC_subtype)

# Compare cDC1 and cDC2 cell numbers across experimental conditions.
table(data.dc$DC_subtype, data.dc$condition)


# Step 5: Create separate cDC1 and cDC2 objects for gene expression analysis.
# Extract each conventional dendritic cell population into a separate object.

cDC1 <- subset(data.dc, subset = DC_subtype == "cDC1")

cDC2 <- subset(data.dc, subset = DC_subtype == "cDC2")

# Check the number of cells in each experimental condition.
table(cDC1$condition)
table(cDC2$condition)

# The cDC1 population contains 103 cells:
# Lean = 10, Obese = 74 and Weightloss = 19.

# The cDC2 population contains 1,107 cells:
# Lean = 189, Obese = 829 and Weightloss = 89.


# Step 6: Inspect the RNA expression layer before plotting.
# The imported human dataset has an RNA expression layer called X.
# This differs from the standard layer names expected by some Seurat functions.

# Check the available RNA expression layers.
Layers(cDC1[["RNA"]])

# Check the class of the expression matrix.
class(LayerData(cDC1, assay = "RNA", layer = "X"))

# Check the dimensions of the expression matrix.
dim(LayerData(cDC1, assay = "RNA", layer = "X"))

# The expression matrix is stored as a sparse matrix.
# The X layer must be specified when generating the violin plots.


# Step 7: Visualise HLA and CD1D gene expression in cDC1 cells.
# Use human HLA genes instead of mouse H2 genes because this is a human dataset.
# Examine classical MHC class I, non-classical MHC class I, MHC class II
# and CD1D expression across Lean, Obese and Weightloss conditions.

# Check the experimental condition labels in the cDC1 object.
table(cDC1$condition)

# Define colours for the three experimental conditions.
# Grey = Lean, blue = Obese and green = Weightloss.

cols <- c(
  "Lean" = "#878787",
  "Obese" = "#518db6",
  "Weightloss" = "#94cc73")

# Set the active cell identities according to experimental condition.
Idents(cDC1) <- "condition"

# Create the stacked violin plot of HLA and CD1D gene expression.
p <- VlnPlot(
  cDC1,
  features = c(
    "HLA-A", "HLA-B", "HLA-C",
    "HLA-E", "HLA-F", "HLA-G",
    "HLA-DRA", "HLA-DRB1",
    "HLA-DPA1", "HLA-DPB1",
    "CD1D"
  ),
  group.by = "condition",
  stack = TRUE,
  flip = TRUE,
  fill.by = "ident",
  layer = "X"
)

# Apply the experimental condition colours to the violin plot.
p + scale_fill_manual(values = cols)


# Troubleshooting notes:
# Error 1: VlnPlot() could not find the expected RNA expression layer.
# The original plotting code produced warnings that the "data" layer was
# unavailable and an error stating that the requested layer was not found.
#
# Reason:
# The imported Miranda dataset stores its expression matrix in a layer called X.
# This differs from the standard Seurat RNA layer names.
#
# Solution:
# Inspect the available layers using Layers().
# Specify layer = "X" in VlnPlot().


# Error 2: The original colour settings were not displayed correctly.
# The first plot did not show the intended colours for Lean, Obese and Weightloss.
#
# Reason:
# The plot was not correctly matching the experimental condition labels
# to the manual colour scale.
#
# Solution:
# Set the active identities according to condition using Idents().
# Apply scale_fill_manual() directly to the generated plot.


# Error 3: The colour scale produced a warning:
# "No shared levels found between names(values) of the manual scale
# and the data's fill values."
#
# Solution:
# Set the identities to condition and apply the colour scale directly:
#
# Idents(cDC1) <- "condition"
# p <- VlnPlot(..., fill.by = "ident", layer = "X")
# p + scale_fill_manual(values = cols)


# Note:
# The original attempt using group.by = "orig.ident" and split.by = "orig.ident"
# was replaced with group.by = "condition".
# This allows direct comparison of the three experimental conditions.


# Step 8:Now doing the same analysis with cDC2 populaiton

# Visualise HLA and CD1D gene expression in cDC2 cells.
# Examine classical MHC class I, non-classical MHC class I,
# MHC class II and CD1D expression across experimental conditions.

# Check the experimental condition labels in the cDC2 object.
table(cDC2$condition)

# Set the active cell identities according to experimental condition.
Idents(cDC2) <- "condition"

# Create the stacked violin plot of HLA and CD1D gene expression.
p2 <- VlnPlot(
  cDC2,
  features = c(
    "HLA-A", "HLA-B", "HLA-C",
    "HLA-E", "HLA-F","HLA-DRA", "HLA-DRB1",
    "HLA-DPA1", "HLA-DPB1",
    "CD1D"
  ),
  group.by = "condition",
  stack = TRUE,
  flip = TRUE,
  fill.by = "ident",
  layer = "X"
)

# Apply the experimental condition colours to the violin plot.
p2 <- p2 + scale_fill_manual(values = cols)

# Display the graph in RStudio.
print(p2)

# Looking at the non multiple non classical antigen molecules and create graphs

p2 <- VlnPlot(
  cDC2,
  features = c(
    "HLA-E", "HLA-F",
    "CD1A", "CD1B", "CD1C",
    "CD1D", "MR1"
  ),
  group.by = "condition",
  stack = TRUE,
  flip = TRUE,
  fill.by = "ident",
  layer = "X"
)
p2 <- p2 + scale_fill_manual(values = cols)

print(p2)

# Save the graph as high-resolution PNG.
ggsave(
  "C:/Users/wisha/OneDrive/Desktop/Bioinformatic/Bioinformatics Final Project/cDC2_nonclassical.png",
  plot = p2,
  width = 10,
  height = 8,
  dpi = 300,
  bg = "white"
)

# Doing the same process for cDC1

p2 <- VlnPlot(
  cDC1,
  features = c(
    "HLA-E", "HLA-F",
    "CD1A", "CD1B", "CD1C",
    "CD1D", "MR1"
  ),
  group.by = "condition",
  stack = TRUE,
  flip = TRUE,
  fill.by = "ident",
  layer = "X"
)
p2 <- p2 + scale_fill_manual(values = cols)

print(p2)

# Save the graph as high-resolution PNG.
ggsave(
  "C:/Users/wisha/OneDrive/Desktop/Bioinformatic/Bioinformatics Final Project/cDC1_nonclassical.png",
  plot = p2,
  width = 10,
  height = 8,
  dpi = 300,
  bg = "white"
)

# Now looking at the classical MHCI and MHCII genes in cDC2s

p2 <- VlnPlot(
  cDC2,
  features = c(
    "HLA-A", "HLA-B", "HLA-C",
    "HLA-DRA", "HLA-DRB1", "HLA-DQA1",
    "HLA-DQB1", "HLA-DPA1", "HLA-DPB1"
  ),
  group.by = "condition",
  stack = TRUE,
  flip = TRUE,
  fill.by = "ident",
  layer = "X"
)
p2 <- p2 + scale_fill_manual(values = cols)

# Save the graph as high-resolution PNG.
ggsave(
  "C:/Users/wisha/OneDrive/Desktop/Bioinformatic/Bioinformatics Final Project/cDC2_classical.png",
  plot = p2,
  width = 10,
  height = 8,
  dpi = 300,
  bg = "white"
)

# Doing the same with cDC1

p2 <- VlnPlot(
  cDC1,
  features = c(
    "HLA-A", "HLA-B", "HLA-C",
    "HLA-DRA", "HLA-DRB1", "HLA-DQA1",
    "HLA-DQB1", "HLA-DPA1", "HLA-DPB1"
  ),
  group.by = "condition",
  stack = TRUE,
  flip = TRUE,
  fill.by = "ident",
  layer = "X"
)
p2 <- p2 + scale_fill_manual(values = cols)

print(p2)

# Save the graph as high-resolution PNG.
ggsave(
  "C:/Users/wisha/OneDrive/Desktop/Bioinformatic/Bioinformatics Final Project/cDC1_classical.png",
  plot = p2,
  width = 10,
  height = 8,
  dpi = 300,
  bg = "white"
)

# Costimulatory molecule gene expression in cDC1

p2 <- VlnPlot(
  cDC1,
  features = c(
    "CD40", "CD86", "CD80", "CD70", "ICOSLG"),
  group.by = "condition",
  stack = TRUE,
  flip = TRUE,
  fill.by = "ident",
  layer = "X"
)
p2 <- p2 + scale_fill_manual(values = cols)

print(p2)

ggsave(
  "C:/Users/wisha/OneDrive/Desktop/Bioinformatic/Bioinformatics Final Project/cDC1_costim.png",
  plot = p2,
  width = 10,
  height = 8,
  dpi = 300,
  bg = "white"
)
# Costimulatory molecule for cDC2
p2 <- VlnPlot(
  cDC2,
  features = c(
    "CD40", "CD86", "CD80", "CD70", "ICOSLG"),
  group.by = "condition",
  stack = TRUE,
  flip = TRUE,
  fill.by = "ident",
  layer = "X"
)
p2 <- p2 + scale_fill_manual(values = cols)

print(p2)

ggsave(
  "C:/Users/wisha/OneDrive/Desktop/Bioinformatic/Bioinformatics Final Project/cDC2_costim.png",
  plot = p2,
  width = 10,
  height = 8,
  dpi = 300,
  bg = "white"
)

# Doing some additional analysis for more information
# Along with gene expression, I will calculate the percentage of 
# DC population compared with other immune cells in the adipose tissue

# Count cells in each broad cell type
table(data.miranda$cell_type_level1)

# Select all immune cells
immune <- subset(
  data.miranda,
  subset = cell_type_level1 %in% c("APC", "Myeloid", "Lymphoid", "Mast")
)

# Count immune cells in each condition
table(immune$condition)

# Now we have to organise DC counts for that, I am creating a separate column which can put 
# cDC1 and cDC2 names for ease in counting
# Create the DC_subtype column
data.dc$DC_subtype <- NA

# Label MYE4 as cDC2
data.dc$DC_subtype[data.dc$cell_state == "MYE4"] <- "cDC2"

# Label MYE9 as cDC1
data.dc$DC_subtype[data.dc$cell_state == "MYE9"] <- "cDC1"

# Check the labels
table(data.dc$DC_subtype)

# Now to calculating percentage of cDC1 and cDC2 need to organise total immune count 
immune_counts <- table(immune$condition)

# Count cDC1 and cDC2 in each condition
dc_counts <- table(data.dc$DC_subtype, data.dc$condition)

# Calculate percentages
dc_percentages <- sweep(dc_counts, 2, immune_counts, "/") * 100

# Display results
round(dc_percentages, 2)

# Create the graph directly from dc_percentages
p<-ggplot(as.data.frame(as.table(dc_percentages)),
       aes(x = Var2, y = Freq, fill = Var2)) +
  
  geom_bar(stat = "identity", position = "dodge") +
  
  facet_wrap(~Var1) +
  
  scale_fill_manual(values = cols) +
  
  labs(
    title = "cDC1 and cDC2 among total immune cells",
    x = "Condition",
    y = "Percentage of immune cells (%)",
    fill = "Condition"
  ) +
  
  theme_classic()

p

# Save graph to your Bioinformatics Final Project folder
# Save the graph
ggsave(
  filename = "C:/Users/wisha/OneDrive/Desktop/Bioinformatic/Bioinformatics Final Project/cDC1_cDC2_immune_percentages.png",
  plot = p,
  device = "png",
  width = 9,
  height = 6,
  units = "in",
  dpi = 300
)
