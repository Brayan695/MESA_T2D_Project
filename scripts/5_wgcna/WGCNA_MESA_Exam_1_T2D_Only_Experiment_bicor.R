library(WGCNA)
library(flashClust)
library(readr)
library(dplyr)

options(stringsAsFactors = FALSE)
allowWGCNAThreads()

# Network settings -----

network_type = "unsigned"
soft_power = 3                          
cor_fnc = "bicor"                       
cor_options = list(maxPOutliers = 0.1)  # cap on how many points count as outliers
min_module_size = 5
autoscale = TRUE

# Load Data -----

raw = read_tsv("./data/MesaMetabolomics_PilotX01_Amide_Neg_E1/MesaMetabolomics_PilotX01_AmideNegE1_Data_20251010.txt")
raw_sample = read_tsv("./data/MesaMetabolomics_PilotX01_Amide_Neg_E1/MesaMetabolomics_PilotX01_AmideNegE1_SampleInfo_20251010.txt")
raw_T2D_subjects = read_csv("./output/patient_outcomes/Exam_1_Patient_Outcomes_T2D_Only.csv")
raw_T2D_subjects_2022 = read_csv("./output/patient_outcomes/Thru_Year_2022_Patient_Outcomes_T2D_Only.csv")

# Step 1: T2D subject IDs from the outcomes file
t2d_ids = unique(trimws(as.character(raw_T2D_subjects$`SHARE ID NUMBER`)))

# Step 2: match to subject_id in sample info, keep only TOM_ID
t2d_tom_ids = raw_sample %>%
  filter(trimws(as.character(subject_id)) %in% t2d_ids) %>%
  pull(TOM_ID) %>%
  as.character() %>%
  unique()

# Step 3: subset data columns by TOM_ID, keeping the 8 annotation columns
keep_samples = intersect(colnames(raw), t2d_tom_ids)
raw_T2D = raw[, c(colnames(raw)[1:8], keep_samples)]

# Sanity checks
cat("T2D subjects:", length(t2d_ids), "\n")
cat("TOM_IDs matched in sample info:", length(t2d_tom_ids), "\n")
cat("TOM_IDs found as data columns:", length(keep_samples), "\n")
setdiff(t2d_tom_ids, colnames(raw))  # TOM_IDs with no matching data column

annot = as.data.frame(raw_T2D[, 1:8])
intens = as.data.frame(raw_T2D[, -c(1:8)])

# Metabolite IDs: untargeted features are often unnamed, so fall back to the first ID column
ids = annot$Metabolite
ids[is.na(ids) | ids == ""] = as.character(annot[[1]])[is.na(ids) | ids == ""]
ids = make.unique(as.character(ids))

# Convert to a numeric matrix (tibbles drop rownames, matrices keep them)
intens = as.matrix(sapply(intens, function(x) suppressWarnings(as.numeric(x))))
rownames(intens) = ids

exam1_molecules = t(intens)  # samples in rows, metabolites in columns

# Missingness Filtering and Imputation -----

exam1_molecules[exam1_molecules <= 0] = NA  # zeros are below detection, not true zeros

feature_missing = colMeans(is.na(exam1_molecules))
exam1_molecules = exam1_molecules[, feature_missing <= 0.20]

sample_missing = rowMeans(is.na(exam1_molecules))
exam1_molecules = exam1_molecules[sample_missing <= 0.20, ]

cat("Kept", ncol(exam1_molecules), "metabolites and", nrow(exam1_molecules), "samples\n")

# Half-minimum imputation per metabolite (left-censored missingness)
exam1_molecules = apply(exam1_molecules, 2, function(x) {
  x[is.na(x)] = min(x, na.rm = TRUE) / 2
  x
})

# log2 transform to handle skew and dynamic range
exam1_molecules = log2(exam1_molecules)

# Data Cleaning and Outlier Removal -----

gsg = goodSamplesGenes(exam1_molecules, verbose = 3)

if (!gsg$allOK)
{
  if (sum(!gsg$goodGenes) > 0)
    printFlush(paste("Removing metabolites:", paste(colnames(exam1_molecules)[!gsg$goodGenes], collapse = ", ")))
  if (sum(!gsg$goodSamples) > 0)
    printFlush(paste("Removing samples:", paste(rownames(exam1_molecules)[!gsg$goodSamples], collapse = ", ")))
  exam1_molecules = exam1_molecules[gsg$goodSamples, gsg$goodGenes]
}

# Outlier detection by standardized sample connectivity
sample_adj = (0.5 + 0.5 * bicor(t(exam1_molecules), use = "pairwise.complete.obs", maxPOutliers = 0.1))^2
k = colSums(sample_adj) - 1
Z.k = scale(k)
outlier = as.vector(Z.k < -3)
outlierColor = ifelse(outlier, "red", "black")

sampleTree = hclust(as.dist(1 - sample_adj), method = "average")

par(cex = 0.6)
par(mar = c(0, 4, 2, 0))
plotDendroAndColors(sampleTree, colors = outlierColor, groupLabels = "Outlier (Z.k < -3)",
                    main = "Sample clustering to detect outliers", dendroLabels = FALSE)

printFlush(paste("Removing outlier samples:", paste(rownames(exam1_molecules)[outlier], collapse = ", ")))
exam1_molecules = exam1_molecules[!outlier, ]

# Autoscale (mean 0, SD 1 per metabolite) -----

if (autoscale) exam1_molecules = scale(exam1_molecules)

# Soft Threshold -----

powers = c(1:10, seq(12, 20, by = 2))

soft_pick_threshold = pickSoftThreshold(exam1_molecules,
                                        powerVector = powers,
                                        networkType = network_type,
                                        corFnc = cor_fnc,
                                        corOptions = cor_options,
                                        verbose = 3)

fit = soft_pick_threshold$fitIndices
signedR2 = -sign(fit[, 3]) * fit[, 2]

par(mfrow = c(1, 2), mar = c(5, 5, 3, 1))
plot(fit[, 1], signedR2,
     xlab = "Soft Threshold (power)", ylab = "Scale Free Topology Model Fit, signed R^2",
     type = "n", main = "Scale independence")
text(fit[, 1], signedR2, labels = fit[, 1], col = "red")
abline(h = 0.80, col = "red")
abline(v = soft_power, col = "blue", lty = 2)

plot(fit[, 1], fit[, 5],
     xlab = "Soft Threshold (power)", ylab = "Mean Connectivity",
     type = "n", main = "Mean connectivity")
text(fit[, 1], fit[, 5], labels = fit[, 1], col = "red")
abline(v = soft_power, col = "blue", lty = 2)
par(mfrow = c(1, 1))

cat("Using soft power:", soft_power, " network:", network_type, " cor:", cor_fnc, "\n")

# Adjacency and TOM -----

adjacency = adjacency(exam1_molecules,
                      power = soft_power,
                      type = network_type,
                      corFnc = cor_fnc,
                      corOptions = cor_options)

TOM = TOMsimilarity(adjacency, TOMType = network_type)
TOM.dissimilarity = 1 - TOM

# Module Construction -----

geneTree = flashClust(as.dist(TOM.dissimilarity), method = "average")

sizeGrWindow(12, 9)
plot(geneTree, xlab = "", sub = "", main = "Metabolite clustering on TOM-based dissimilarity",
     labels = FALSE, hang = 0.04)

Modules = cutreeDynamic(dendro = geneTree, distM = TOM.dissimilarity,
                        deepSplit = 2, pamRespectsDendro = FALSE,
                        minClusterSize = min_module_size)

table(Modules)  # number of metabolites per module (0 = unassigned)

ModuleColors = labels2colors(Modules)
table(ModuleColors)

plotDendroAndColors(geneTree, ModuleColors, "Module",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05,
                    main = "Metabolite dendrogram and module colors")

# Module Eigenmetabolites and Merging -----

MElist = moduleEigengenes(exam1_molecules, colors = ModuleColors)
MEs = MElist$eigengenes
head(MEs)

if (ncol(MEs) > 2) {  # need at least 2 non-grey modules to cluster or merge
  ME.dissimilarity = 1 - bicor(MEs, use = "pairwise.complete.obs", maxPOutliers = 0.1)
  
  METree = hclust(as.dist(ME.dissimilarity), method = "average")
  par(mar = c(0, 4, 2, 0))
  par(cex = 0.6)
  plot(METree, main = "Clustering of module eigenmetabolites", xlab = "", sub = "")
  abline(h = 0.25, col = "red")  # height 0.25 corresponds to correlation 0.75
  
  merge = mergeCloseModules(exam1_molecules, ModuleColors, cutHeight = 0.25,
                            corFnc = "bicor", corOptions = list(maxPOutliers = 0.1),
                            verbose = 3)
  
  mergedColors = merge$colors
  mergedMEs = merge$newMEs
  
  plotDendroAndColors(geneTree, cbind(ModuleColors, mergedColors),
                      c("Original", "Merged"),
                      dendroLabels = FALSE, hang = 0.03,
                      addGuide = TRUE, guideHang = 0.05,
                      main = "Metabolite dendrogram: original vs merged modules")
  
  table(mergedColors)
} else {
  mergedColors = ModuleColors
  mergedMEs = MEs
  cat("Fewer than 2 non-grey modules, skipping merge step\n")
}

# External Trait Matching -----

# Standardize the ID column name (handles "SHARE ID NUMBER" or "SHARE_ID_NUMBER")
fix_id = function(df) {
  id_col = grep("^SHARE[ _]ID[ _]NUMBER$", colnames(df), value = TRUE)
  df %>%
    rename(subject_id = all_of(id_col)) %>%
    mutate(subject_id = trimws(as.character(subject_id)))
}

traits_e1 = fix_id(raw_T2D_subjects)
traits_2022 = fix_id(raw_T2D_subjects_2022)

# Merge both trait files; overlapping column names get suffixes
all_traits = full_join(traits_e1, traits_2022, by = "subject_id", suffix = c("_E1", "_2022"))

# Map TOM_ID (sample) to subject_id, then align to the samples in the network
id_map = raw_sample %>%
  mutate(TOM_ID = as.character(TOM_ID),
         subject_id = trimws(as.character(subject_id))) %>%
  select(TOM_ID, subject_id)

traits = id_map %>% inner_join(all_traits, by = "subject_id")
traits = traits[match(rownames(exam1_molecules), traits$TOM_ID), ]

# All columns except the IDs become traits, coerced to numeric
trait_cols = setdiff(colnames(traits), c("subject_id", "TOM_ID"))
datTraits = as.data.frame(lapply(traits[, trait_cols], function(x) suppressWarnings(as.numeric(x))))
rownames(datTraits) = rownames(exam1_molecules)

# Drop traits that are all missing, too sparse, or constant
keep = sapply(datTraits, function(x) sum(!is.na(x)) >= 10 && length(unique(na.omit(x))) > 1)
cat("Dropped traits:", paste(names(keep)[!keep], collapse = ", "), "\n")
datTraits = datTraits[, keep, drop = FALSE]

# Module-trait association (bicor) -----

MEs = orderMEs(moduleEigengenes(exam1_molecules, colors = mergedColors)$eigengenes)

is_binary = sapply(datTraits, function(x) all(na.omit(x) %in% c(0, 1)))
cat("Binary traits:", sum(is_binary), "  Continuous traits:", sum(!is_binary), "\n")

cor_list = list(); p_list = list(); n_list = list()

# Continuous traits: robust on both sides
if (any(!is_binary)) {
  mt_cont = bicorAndPvalue(MEs, datTraits[, !is_binary, drop = FALSE],
                           use = "pairwise.complete.obs", maxPOutliers = 0.1)
  cor_list$cont = mt_cont$bicor; p_list$cont = mt_cont$p; n_list$cont = mt_cont$nObs
}

# Binary traits: robust on eigenmetabolites, standard on the 0/1 trait
# (bicor's MAD is 0 for binary variables when one class is over half the samples)
if (any(is_binary)) {
  mt_bin = bicorAndPvalue(MEs, datTraits[, is_binary, drop = FALSE],
                          use = "pairwise.complete.obs", robustY = FALSE, maxPOutliers = 0.1)
  cor_list$bin = mt_bin$bicor; p_list$bin = mt_bin$p; n_list$bin = mt_bin$nObs
}

# Recombine in the original trait order
moduleTraitCor = do.call(cbind, cor_list)[, colnames(datTraits), drop = FALSE]
moduleTraitPvalue = do.call(cbind, p_list)[, colnames(datTraits), drop = FALSE]
moduleTraitN = do.call(cbind, n_list)[, colnames(datTraits), drop = FALSE]

# FDR across all module-trait tests
moduleTraitFDR = matrix(p.adjust(moduleTraitPvalue, method = "BH"),
                        nrow = nrow(moduleTraitPvalue), dimnames = dimnames(moduleTraitPvalue))

textMatrix = paste0(signif(moduleTraitCor, 2), "\n(", signif(moduleTraitPvalue, 1), ")")
dim(textMatrix) = dim(moduleTraitCor)

# Size the plot to the number of traits
n_traits = ncol(datTraits)
sizeGrWindow(max(10, 0.6 * n_traits), max(6, 0.5 * ncol(MEs) + 3))

par(mar = c(12, 10, 3, 2))
labeledHeatmap(Matrix = moduleTraitCor,
               xLabels = paste0(colnames(datTraits), " (n=", moduleTraitN[1, ], ")"),
               yLabels = colnames(MEs),
               ySymbols = colnames(MEs),
               colorLabels = FALSE,
               colors = blueWhiteRed(50),
               textMatrix = if (n_traits <= 25) textMatrix else NULL,
               setStdMargins = FALSE,
               cex.text = 0.6,
               cex.lab.x = 0.7,
               xLabelsAngle = 60,
               zlim = c(-1, 1),
               main = "Module-trait relationships, bicor (Exam 1 + through 2022)")

# Significant associations after FDR
sig = which(moduleTraitFDR < 0.05, arr.ind = TRUE)
if (nrow(sig) > 0) {
  data.frame(module = rownames(moduleTraitCor)[sig[, 1]],
             trait = colnames(moduleTraitCor)[sig[, 2]],
             bicor = moduleTraitCor[sig],
             p = moduleTraitPvalue[sig],
             FDR = moduleTraitFDR[sig],
             n = moduleTraitN[sig]) %>%
    arrange(FDR) %>%
    print()
} else {
  cat("No module-trait associations at FDR < 0.05\n")
}

# Module Network Plot -----

library(igraph)

net_colors = mergedColors
names(net_colors) = colnames(exam1_molecules)
dimnames(TOM) = list(colnames(exam1_molecules), colnames(exam1_molecules))

# Keep only metabolites assigned to a module (drop grey)
mod_metabs = names(net_colors)[net_colors != "grey"]
tom_sub = TOM[mod_metabs, mod_metabs]
diag(tom_sub) = 0

# Edge cutoff: keep only the strongest connections (lower the 0.80 to show more edges)
edge_quantile = 0.80
tom_cut = quantile(tom_sub[upper.tri(tom_sub)], edge_quantile)
cat("TOM edge cutoff:", signif(tom_cut, 2), "\n")

edge_mat = tom_sub
edge_mat[edge_mat < tom_cut] = 0

g = graph_from_adjacency_matrix(edge_mat, mode = "undirected", weighted = TRUE, diag = FALSE)

# Node size by connectivity within its own module
kWithin = intramodularConnectivity(adjacency, net_colors)$kWithin
names(kWithin) = colnames(exam1_molecules)
k_mod = kWithin[V(g)$name]
V(g)$size = 4 + 8 * (k_mod - min(k_mod)) / (max(k_mod) - min(k_mod) + 1e-9)
V(g)$color = net_colors[V(g)$name]

# Label only the top 3 hub metabolites per module to avoid clutter
hubs = unlist(lapply(split(V(g)$name, V(g)$color), function(m) {
  m[order(kWithin[m], decreasing = TRUE)][seq_len(min(3, length(m)))]
}))
V(g)$label = ifelse(V(g)$name %in% hubs, V(g)$name, NA)

# Layout pulls strongly connected metabolites together
set.seed(1)
lay = layout_with_fr(g, weights = E(g)$weight / max(E(g)$weight))

# Shaded background for each module
groups = split(seq_len(vcount(g)), V(g)$color)

pdf("output/wgcna/WGCNA_Module_Network.pdf", width = 10, height = 10)
plot(g,
     layout = lay,
     vertex.color = V(g)$color,
     vertex.size = V(g)$size,
     vertex.label = V(g)$label,
     vertex.label.cex = 0.6,
     vertex.label.color = "black",
     vertex.frame.color = "grey30",
     edge.width = 0.5 + 4 * E(g)$weight / max(E(g)$weight),
     edge.color = adjustcolor("grey40", 0.5),
     mark.groups = groups,
     mark.col = adjustcolor(names(groups), 0.2),
     mark.border = NA,
     main = "Metabolite co-abundance network by module")
legend("topleft", legend = names(groups), fill = names(groups), bty = "n")
dev.off()

# Optional: export for Cytoscape (edges above the same cutoff)f
exportNetworkToCytoscape(tom_sub,
                         edgeFile = "output/wgcna/CytoscapeEdges.txt",
                         nodeFile = "output/wgcna/CytoscapeNodes.txt",
                         weighted = TRUE,
                         threshold = tom_cut,
                         nodeNames = mod_metabs,
                         nodeAttr = net_colors[mod_metabs])