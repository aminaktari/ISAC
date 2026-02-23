# ============================================================
# 0) LIBRAIRIES
# ============================================================
library(Seurat)
library(DoubletFinder)
library(ggplot2)

# ============================================================
# 1) LOAD 10X DATA
# ============================================================
pbmmc1.data  <- Read10X("data/control/PBMMC 1/")
pbmmc2.data  <- Read10X("data/control/PBMMC 2/")
pbmmc3.data  <- Read10X("data/control/PBMMC 3/")
patient.data <- Read10X("data/patient/filtered_feature_bc_matrix/")

# ============================================================
# 2) CREATE SEURAT OBJECTS
# ============================================================
pbmmc1 <- CreateSeuratObject(pbmmc1.data, project="PBMMC1", min.cells=3, min.features=200)
pbmmc2 <- CreateSeuratObject(pbmmc2.data, project="PBMMC2", min.cells=3, min.features=200)
pbmmc3 <- CreateSeuratObject(pbmmc3.data, project="PBMMC3", min.cells=3, min.features=200)
patient <- CreateSeuratObject(patient.data, project="PAT",    min.cells=3, min.features=200)

# ============================================================
# 3) QC: percent.mt + filtering
# ============================================================
pbmmc1[["percent.mt"]] <- PercentageFeatureSet(pbmmc1, pattern="^MT-")
pbmmc2[["percent.mt"]] <- PercentageFeatureSet(pbmmc2, pattern="^MT-")
pbmmc3[["percent.mt"]] <- PercentageFeatureSet(pbmmc3, pattern="^MT-")
patient[["percent.mt"]] <- PercentageFeatureSet(patient, pattern="^MT-")

# Filtering (CTRL)
pbmmc1 <- subset(pbmmc1, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 25)
pbmmc2 <- subset(pbmmc2, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 25)
pbmmc3 <- subset(pbmmc3, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 25)

# Filtering (PAT)
patient <- subset(patient, subset = nFeature_RNA > 200 & nFeature_RNA < 5500 & percent.mt < 20)

# ============================================================
# 4) RENAME CELLS (éviter collisions)
# ============================================================
pbmmc1 <- RenameCells(pbmmc1, add.cell.id="PB1")
pbmmc2 <- RenameCells(pbmmc2, add.cell.id="PB2")
pbmmc3 <- RenameCells(pbmmc3, add.cell.id="PB3")
patient <- RenameCells(patient, add.cell.id="PAT")

# ============================================================
# 5) SCTransform (par dataset)
# ============================================================
pbmmc1 <- SCTransform(pbmmc1, vars.to.regress="percent.mt", verbose=TRUE, variable.features.n=3000)
pbmmc2 <- SCTransform(pbmmc2, vars.to.regress="percent.mt", verbose=TRUE, variable.features.n=3000)
pbmmc3 <- SCTransform(pbmmc3, vars.to.regress="percent.mt", verbose=TRUE, variable.features.n=3000)
patient <- SCTransform(patient, vars.to.regress="percent.mt", verbose=TRUE, variable.features.n=3000)

# ============================================================
# 6) DOUBLETFINDER FUNCTION (par dataset)
# ============================================================
run_doubletfinder <- function(obj, pcs_use=1:15, res_use=0.5, doublet_rate=0.075){
  DefaultAssay(obj) <- "SCT"
  obj <- RunPCA(obj, verbose = FALSE)
  obj <- FindNeighbors(obj, dims = pcs_use)
  obj <- FindClusters(obj, resolution = res_use)
  obj <- RunUMAP(obj, dims = pcs_use)
  
  sweep.res <- DoubletFinder::paramSweep(obj, PCs = pcs_use, sct = TRUE)
  sweep.stats <- DoubletFinder::summarizeSweep(sweep.res, GT = FALSE)
  
  sweep.stats$pK <- as.numeric(as.character(sweep.stats$pK))
  pK_best <- sweep.stats$pK[which.max(sweep.stats$BCreal)]
  
  homotypic <- DoubletFinder::modelHomotypic(obj$seurat_clusters)
  nExp <- round(doublet_rate * ncol(obj))
  nExp.adj <- round(nExp * (1 - homotypic))
  
  obj <- DoubletFinder::doubletFinder(
    obj, PCs = pcs_use, pN = 0.25, pK = pK_best,
    nExp = nExp.adj, reuse.pANN = NULL, sct = TRUE
  )
  
  df_col <- grep("^DF.classifications", colnames(obj@meta.data), value = TRUE)
  df_col <- tail(df_col, 1)
  
  singlets <- subset(obj, cells = rownames(obj@meta.data)[obj@meta.data[[df_col]] == "Singlet"])
  return(list(obj=obj, singlets=singlets, df_col=df_col))
}

pcs_use <- 1:15
res_use <- 0.5
doublet_rate <- 0.075

pbmmc1_s <- run_doubletfinder(pbmmc1, pcs_use, res_use, doublet_rate)$singlets
pbmmc2_s <- run_doubletfinder(pbmmc2, pcs_use, res_use, doublet_rate)$singlets
pbmmc3_s <- run_doubletfinder(pbmmc3, pcs_use, res_use, doublet_rate)$singlets
patient_s <- run_doubletfinder(patient, pcs_use, res_use, doublet_rate)$singlets

# ============================================================
# 7) INTEGRATION SCT (Anchors + IntegrateData)
# ============================================================
obj.list <- list(pbmmc1_s, pbmmc2_s, pbmmc3_s, patient_s)

# garder une condition CTRL/PAT au niveau de chaque objet (utile)
obj.list[[1]]$condition <- "CTRL"
obj.list[[2]]$condition <- "CTRL"
obj.list[[3]]$condition <- "CTRL"
obj.list[[4]]$condition <- "PAT"

# Features d'intégration
features <- SelectIntegrationFeatures(object.list = obj.list, nfeatures = 3000)

# Préparer SCT integration
obj.list <- PrepSCTIntegration(object.list = obj.list, anchor.features = features)

# Trouver anchors
anchors <- FindIntegrationAnchors(
  object.list = obj.list,
  normalization.method = "SCT",
  anchor.features = features
)

# Intégrer
integrated <- IntegrateData(anchorset = anchors, normalization.method = "SCT")

# ============================================================
# 8) PCA + UMAP + CLUSTERING sur l'assay intégré
# ============================================================
DefaultAssay(integrated) <- "integrated"

integrated <- RunPCA(integrated, verbose = FALSE)
ElbowPlot(integrated)

dims_use <- 1:15
integrated <- FindNeighbors(integrated, dims = dims_use)
integrated <- FindClusters(integrated, resolution = 0.5)
integrated <- RunUMAP(integrated, dims = dims_use)

# UMAP plots
DimPlot(integrated, group.by = "orig.ident")
DimPlot(integrated, group.by = "condition")
DimPlot(integrated, label = TRUE) + NoLegend()

# ============================================================
# 9) SINGLE R (annotation)
#   -> on utilise RNA (normalisé) pour SingleR
# ============================================================
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("SingleR","celldex","SingleCellExperiment"),
                     ask = FALSE, update = FALSE)

library(SingleR)
library(celldex)
library(SingleCellExperiment)

DefaultAssay(integrated) <- "RNA"
integrated[["RNA"]] <- JoinLayers(integrated[["RNA"]])
integrated <- NormalizeData(integrated, verbose = FALSE)

sce_test <- as.SingleCellExperiment(integrated, assay="RNA")
ref.data <- HumanPrimaryCellAtlasData(ensembl = FALSE)

common_genes <- intersect(rownames(sce_test), rownames(ref.data))

pred <- SingleR(
  test = sce_test[common_genes, ],
  assay.type.test = 1,
  ref  = ref.data[common_genes, ],
  labels = ref.data$label.main
)

integrated$SingleR_label  <- pred$labels
integrated$SingleR_pruned <- pred$pruned.labels

DimPlot(integrated, group.by="SingleR_label", label=TRUE, repel=TRUE) + NoLegend()
DimPlot(integrated, group.by="SingleR_label", split.by="condition", repel=TRUE)

# ============================================================
# 10) PROPORTIONS CTRL vs PAT (SingleR)
# ============================================================
tab <- table(integrated$SingleR_label, integrated$condition)
prop_tab <- prop.table(tab, margin = 2)

df_prop <- as.data.frame(prop_tab)
colnames(df_prop) <- c("CellType","Condition","Proportion")

ggplot(df_prop, aes(x = CellType, y = Proportion, fill = Condition)) +
  geom_bar(stat="identity", position="dodge") +
  theme_minimal() +
  labs(title="Cell type proportions (SingleR): CTRL vs PAT",
       x="Cell type", y="Proportion") +
  theme(axis.text.x = element_text(angle=45, hjust=1))


#validation par feature plot 
# Assure-toi d'être sur RNA
DefaultAssay(integrated) <- "RNA"

# JoinLayers (Seurat v5) obligatoire si besoin
integrated[["RNA"]] <- JoinLayers(integrated[["RNA"]])

# Normalisation RNA (si pas encore fait)
integrated <- NormalizeData(integrated, verbose = FALSE)

# Liste des marqueurs principaux
markers <- c(
  "CD3D",   # T cells
  "NKG7",   # NK / cytotoxic
  "MS4A1",  # B cells
  "LYZ",    # Monocytes / myeloid
  "S100A8", # Neutrophils
  "MPO",    # Myelocytes / granulocytes
  "HBB",    # Erythroblast
  "PPBP"    # Platelets
)

# FeaturePlot multi-panel
FeaturePlot(
  integrated,
  features = markers,
  reduction = "umap",
  ncol = 4
)

#==============================================================
# find markers
#==============================================================
DefaultAssay(integrated) <- "RNA"
Idents(integrated) <- "condition"

deg_global <- FindMarkers(
  integrated,
  ident.1 = "PAT",
  ident.2 = "CTRL",
  test.use = "wilcox",
  min.pct = 0.1,
  logfc.threshold = 0.25
)

head(deg_global, 20)

DefaultAssay(integrated) <- "RNA"

celltypes <- unique(integrated$SingleR_label)
results_list <- list()

min_cells <- 3  # seuil Seurat

for (ct in celltypes) {
  
  obj_ct <- subset(integrated, subset = SingleR_label == ct)
  
  # compter cellules par condition
  n_tab <- table(obj_ct$condition)
  n_ctrl <- ifelse("CTRL" %in% names(n_tab), n_tab[["CTRL"]], 0)
  n_pat  <- ifelse("PAT"  %in% names(n_tab), n_tab[["PAT"]], 0)
  
  # skip si pas assez de cellules
  if (n_ctrl < min_cells || n_pat < min_cells) {
    message("Skip: ", ct, " (CTRL=", n_ctrl, ", PAT=", n_pat, ")")
    next
  }
  
  Idents(obj_ct) <- "condition"
  
  deg <- FindMarkers(
    obj_ct,
    ident.1 = "PAT",
    ident.2 = "CTRL",
    test.use = "wilcox",
    min.pct = 0.1,
    logfc.threshold = 0.25
  )
  
  deg$CellType <- ct
  deg$Gene <- rownames(deg)
  results_list[[ct]] <- deg
}

deg_all <- do.call(rbind, results_list)

# check
dim(deg_all)
head(deg_all[order(deg_all$p_val_adj), ], 20)
#filtration
deg_filtered <- deg_all %>%
  dplyr::filter(p_val_adj < 0.05, abs(avg_log2FC) > 1, pct.1 > 0.2 | pct.2 > 0.2)

head(deg_filtered, 20)
# ============================================
#     cell cycle
# ============================================
# 1) Travailler sur RNA
DefaultAssay(integrated) <- "RNA"
integrated[["RNA"]] <- JoinLayers(integrated[["RNA"]])
integrated <- NormalizeData(integrated, verbose = FALSE)

# 2) Charger les gènes du cycle cellulaire (Seurat)
s.genes <- cc.genes.updated.2019$s.genes
g2m.genes <- cc.genes.updated.2019$g2m.genes

# 3) Vérifier que les gènes existent dans ton dataset
s.genes <- intersect(s.genes, rownames(integrated))
g2m.genes <- intersect(g2m.genes, rownames(integrated))

length(s.genes)
length(g2m.genes)

# 4) Cell cycle scoring
integrated <- CellCycleScoring(
  integrated,
  s.features = s.genes,
  g2m.features = g2m.genes,
  set.ident = FALSE
)
# Résumé
table(integrated$Phase)

# UMAP coloré par Phase (G1/S/G2M)
DimPlot(integrated, group.by = "Phase", label = TRUE) + ggtitle("Cell Cycle Phase")

#Violin plot des scores S et G2M (CTRL vs PAT)
VlnPlot(integrated, features = c("S.Score", "G2M.Score"), group.by = "condition", pt.size = 0) +
  ggtitle("Cell cycle scores: CTRL vs PAT")
# Cycle cellulaire par type cellulaire (SingleR)
VlnPlot(integrated, features = c("S.Score", "G2M.Score"),
        group.by = "SingleR_label", pt.size = 0) +
  RotatedAxis() +
  ggtitle("Cell cycle scores by cell type (SingleR)")
# Cell cycle split CTRL/PAT par type cellulaire
VlnPlot(integrated, features = c("S.Score", "G2M.Score"),
        group.by = "SingleR_label",
        split.by = "condition", pt.size = 0) +
  RotatedAxis() +
  ggtitle("Cell cycle scores by cell type (CTRL vs PAT)")

# et que condition = CTRL/PAT existe

DimPlot(
  integrated,
  reduction = "umap",
  group.by = "Phase",
  split.by = "condition"
) + ggtitle("Cell cycle phase: CTRL vs PAT")

ctrl_obj <- subset(integrated, subset = condition == "CTRL")
pat_obj  <- subset(integrated, subset = condition == "PAT")

p_ctrl <- DimPlot(ctrl_obj, group.by = "Phase") + ggtitle("CTRL - Cell cycle phase")
p_pat  <- DimPlot(pat_obj,  group.by = "Phase") + ggtitle("PAT - Cell cycle phase")

p_ctrl
p_pat

# Tableau Phase x condition
tab <- table(integrated$condition, integrated$Phase)

# Proportions par condition
prop <- prop.table(tab, margin = 1)
df <- as.data.frame(prop)
colnames(df) <- c("Condition", "Phase", "Proportion")

ggplot(df, aes(x = Condition, y = Proportion, fill = Phase)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_y_continuous(labels = scales::percent_format()) +
  theme_minimal() +
  labs(
    title = "Cell cycle phase distribution: CTRL vs PAT",
    x = "",
    y = "Proportion"
  )
# mettre en évidence seulement G1
# Cells en G1
cells_G1 <- WhichCells(integrated, expression = Phase == "G1")

# Highlight sur UMAP (split CTRL/PAT)
DimPlot(
  integrated,
  reduction = "umap",
  cells.highlight = cells_G1,
  split.by = "condition",
  cols = "lightgrey"
) + ggtitle("Highlight G1 cells")



# mettre en évidence seulement S+G2M
cells_prolif <- WhichCells(integrated, expression = Phase %in% c("S","G2M"))

DimPlot(integrated, cells.highlight = cells_prolif, split.by="condition") +
  ggtitle("Highlight proliferating cells (S+G2M)")


ggplot(df, aes(x = Condition, y = Phase, size = Proportion, color = Proportion)) +
  geom_point() +
  theme_minimal() +
  labs(title = "Cell cycle phases: CTRL vs PAT", x = "", y = "Phase")

df_ct <- as.data.frame(table(integrated$SingleR_label, integrated$Phase, integrated$condition))
colnames(df_ct) <- c("CellType","Phase","Condition","Count")

df_ct <- df_ct %>%
  group_by(CellType, Condition) %>%
  mutate(Proportion = Count / sum(Count))

ggplot(df_ct, aes(x=CellType, y=Proportion, fill=Phase)) +
  geom_bar(stat="identity", position="fill") +
  facet_wrap(~Condition) +
  theme_minimal() +
  labs(title="Cell cycle distribution by cell type",
       y="Proportion") +
  theme(axis.text.x = element_text(angle=45, hjust=1))
# ==========================================
#     plot superposé
# ==========================================

library(ggplot2)
library(dplyr)
library(cowplot)
library(scales)

# Exemple si tu ne l’as pas encore recalculé :
df_ct <- as.data.frame(table(integrated$SingleR_label, integrated$Phase, integrated$condition))
colnames(df_ct) <- c("CellType","Phase","Condition","Count")

df_ct <- df_ct %>%
  group_by(CellType, Condition) %>%
  mutate(Proportion = Count / sum(Count)) %>%
  ungroup()

# Mettre un ordre fixe des phases
df_ct$Phase <- factor(df_ct$Phase, levels = c("G1","S","G2M"))

# Mettre un ordre fixe des conditions
df_ct$Condition <- factor(df_ct$Condition, levels = c("CTRL","PAT"))

# Plot CTRL

p_ctrl <- ggplot(df_ct %>% filter(Condition=="CTRL"),
                 aes(x=CellType, y=Proportion, fill=Phase)) +
  geom_bar(stat="identity", position="fill", width=0.8) +
  scale_y_continuous(labels = percent_format()) +
  theme_minimal(base_size = 12) +
  ggtitle("CTRL") +
  theme(
    axis.text.x = element_text(angle=45, hjust=1, size=10),
    axis.title.x = element_blank(),
    plot.title = element_text(face="bold", hjust=0.5),
    legend.position = "none"
  )

# Plot PAT
p_pat <- ggplot(df_ct %>% filter(Condition=="PAT"),
                aes(x=CellType, y=Proportion, fill=Phase)) +
  geom_bar(stat="identity", position="fill", width=0.8) +
  scale_y_continuous(labels = percent_format()) +
  theme_minimal(base_size = 12) +
  ggtitle("PAT") +
  theme(
    axis.text.x = element_text(angle=45, hjust=1, size=10),
    plot.title = element_text(face="bold", hjust=0.5),
    legend.position = "none"
  )
# Légende unique

p_legend <- ggplot(df_ct, aes(x=CellType, y=Proportion, fill=Phase)) +
  geom_bar(stat="identity") +
  theme_minimal() +
  theme(legend.position="right")

legend <- get_legend(p_legend)

#  Combiner CTRL + PAT (CTRL haut, PAT bas)

plots_combined <- plot_grid(
  p_ctrl,
  p_pat,
  ncol = 1,
  align = "v"
)
# Ajouter la légende à droite
final_plot <- plot_grid(
  plots_combined,
  legend,
  rel_widths = c(4, 0.8)
)
# Ajouter un titre général propre
final_plot2 <- ggdraw() +
  draw_label(
    "Cell cycle distribution by cell type (CTRL vs PAT)",
    fontface = "bold",
    size = 16,
    x = 0.5,
    hjust = 0.5
  ) +
  draw_plot(final_plot, y = -0.05, height = 1)

# Afficher
final_plot2




# ============================================================
# les stades des Erythroblasts
# ============================================================
ery <- subset(integrated, subset = SingleR_label == "Erythroblast")
ery
table(ery$condition)

# 2) Préparer RNA (pour marqueurs/stades)

DefaultAssay(ery) <- "RNA"
ery[["RNA"]] <- JoinLayers(ery[["RNA"]])
ery <- NormalizeData(ery, verbose = FALSE)
ery <- FindVariableFeatures(ery, nfeatures = 2000)

# 3) Refaire PCA/UMAP/Clustering sur les seuls erythroblasts
ery <- ScaleData(ery, verbose = FALSE)
ery <- RunPCA(ery, npcs = 30, verbose = FALSE)
ery <- FindNeighbors(ery, dims = 1:15)
ery <- FindClusters(ery, resolution = 0.4)
ery <- RunUMAP(ery, dims = 1:15)

DimPlot(ery, group.by = "seurat_clusters", label = TRUE) + NoLegend()
DimPlot(ery, group.by = "condition")


# 4) Marqueurs/stades erythroïdes (module scores)
ery_stage_sets <- list(
  ProE_early = c("GATA1","KLF1","TAL1","LMO2","TFRC","KIT","MYB"),
  Basophilic = c("TFRC","RPLP0","RPS18","RPL11","RPL13","RPS3","HSP90AA1"),
  PolyChrom  = c("ALAS2","SLC25A37","AHSP","FECH","HBB","HBA1","HBA2"),
  OrthoLate  = c("HBB","HBA1","HBA2","GYPA","SLC4A1","EPB42","ANK1"),
  Retic_like = c("HBB","HBA1","HBA2","BPGM","CA1","SLC4A1")
)

# Garder uniquement les gènes présents dans ton objet
ery_stage_sets_use <- lapply(ery_stage_sets, function(g) intersect(g, rownames(ery)))

# Ajouter scores
for(nm in names(ery_stage_sets_use)){
  ery <- AddModuleScore(
    object = ery,
    features = list(ery_stage_sets_use[[nm]]),
    name = paste0(nm, "_Score"),
    assay = "RNA"
  )
}

# Les colonnes créées finissent par "1"
score_cols <- grep("_Score1$", colnames(ery@meta.data), value = TRUE)

# 5) Assigner un "stade" par cellule = score max

scores_mat <- ery@meta.data[, score_cols, drop = FALSE]
ery$Ery_stage <- gsub("_Score1$", "", score_cols)[max.col(scores_mat, ties.method = "first")]
ery$Ery_stage <- factor(ery$Ery_stage,
                        levels = c("ProE_early","Basophilic","PolyChrom","OrthoLate","Retic_like"))

table(ery$Ery_stage)
table(ery$Ery_stage, ery$condition)

# Visualiser sur UMAP
DimPlot(ery, group.by = "Ery_stage", label = TRUE, repel = TRUE) + NoLegend()
DimPlot(ery, group.by = "Ery_stage", split.by = "condition")
# accumulation de cellules Retic_like (stade tardif)
# Augmentation relative des Basophilic (stade plus immature)
# forte diminution des PolyChrom (stade intermédiaire)

# 6) Validation rapide par FeaturePlot (marqueurs clés)
FeaturePlot(
  ery,
  features = c("TFRC","ALAS2","AHSP","HBB","HBA1","GYPA","SLC4A1","KLF1","GATA1"),
  ncol = 3
)
#  les marqueurs par sous-cluster (stades)
Idents(ery) <- "Ery_stage"
ery_markers <- FindAllMarkers(
  ery,
  only.pos = TRUE,
  min.pct = 0.2,
  logfc.threshold = 0.25
)
ery_markers %>% group_by(cluster) %>% slice_max(avg_log2FC, n = 10)

# ============================================================
# les stades des T cells
# ============================================================
library(dplyr)
library(Seurat)

tcell <- subset(integrated, subset = SingleR_label == "T_cells")
tcell
table(tcell$condition)

# 2) Préparer RNA
DefaultAssay(tcell) <- "RNA"
tcell[["RNA"]] <- JoinLayers(tcell[["RNA"]])
tcell <- NormalizeData(tcell, verbose = FALSE)
tcell <- FindVariableFeatures(tcell, nfeatures = 2000)

# 3) Refaire PCA/UMAP/Clustering sur T cells seulement
tcell <- ScaleData(tcell, verbose = FALSE)
tcell <- RunPCA(tcell, npcs = 30, verbose = FALSE)
tcell <- FindNeighbors(tcell, dims = 1:15)
tcell <- FindClusters(tcell, resolution = 0.4)
tcell <- RunUMAP(tcell, dims = 1:15)

DimPlot(tcell, group.by = "seurat_clusters", label = TRUE) + NoLegend()
DimPlot(tcell, group.by = "condition")

# 4) Signatures / stades T (module scores)
t_stage_sets <- list(
  Naive_T      = c("CCR7","IL7R","LTB","LEF1","TCF7","MAL"),
  Memory_T     = c("IL7R","LTB","CCR7","S100A4","IL32","LTBR"),
  Effector_T   = c("NKG7","GZMB","PRF1","GNLY","IFNG","GZMH"),
  CD8_T        = c("CD8A","CD8B","TRAC","TRBC1"),
  CD4_T        = c("IL7R","CCR7","LTB","TRAC"),
  Treg         = c("FOXP3","IL2RA","CTLA4","IKZF2","TIGIT"),
  Prolif_T     = c("MKI67","TOP2A","TYMS","STMN1","HMGB2","UBE2C")
)

# Garder uniquement les gènes présents
t_stage_sets_use <- lapply(t_stage_sets, function(g) intersect(g, rownames(tcell)))

# Ajouter scores
for(nm in names(t_stage_sets_use)){
  tcell <- AddModuleScore(
    object = tcell,
    features = list(t_stage_sets_use[[nm]]),
    name = paste0(nm, "_Score"),
    assay = "RNA"
  )
}

# Colonnes Score1 ----
score_cols <- grep("_Score1$", colnames(tcell@meta.data), value = TRUE)

# 5) Assigner un stade par cellule (score max)
scores_mat <- tcell@meta.data[, score_cols, drop = FALSE]
tcell$T_stage <- gsub("_Score1$", "", score_cols)[max.col(scores_mat, ties.method = "first")]

# Option : ordre logique (tu peux ajuster)
tcell$T_stage <- factor(
  tcell$T_stage,
  levels = c("Naive_T","Memory_T","CD4_T","CD8_T","Effector_T","Treg","Prolif_T")
)

table(tcell$T_stage)
table(tcell$T_stage, tcell$condition)

# 6) Visualiser sur UMAP
DimPlot(tcell, group.by = "T_stage", label = TRUE, repel = TRUE) + NoLegend()
DimPlot(tcell, group.by = "T_stage", split.by = "condition")

library(dplyr)
library(ggplot2)
library(scales)

# Table par condition
tab_t <- table(tcell$T_stage, tcell$condition)

# Proportions par condition (chaque colonne = 100%)
prop_t <- prop.table(tab_t, margin = 2)

# Dataframe long format pour ggplot
df_t <- as.data.frame(prop_t)
colnames(df_t) <- c("T_stage", "Condition", "Proportion")

ggplot(df_t, aes(x = Condition, y = Proportion, fill = T_stage)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_y_continuous(labels = percent_format()) +
  theme_minimal(base_size = 14) +
  labs(
    title = "T cell stage distribution (CTRL vs PAT)",
    x = "",
    y = "Proportion"
  )


# Table T_stage x condition
tab_t <- table(tcell$T_stage, tcell$condition)

# Proportions par condition (CTRL/PAT) -> colonnes = conditions
prop_t <- prop.table(tab_t, margin = 2)

# Dataframe pour ggplot
df_t <- as.data.frame(prop_t)
colnames(df_t) <- c("T_stage", "Condition", "Proportion")

# Barplot (meilleur pour comparer les distributions)
ggplot(df_t, aes(x = Condition, y = Proportion, fill = T_stage)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_y_continuous(labels = percent_format()) +
  theme_minimal(base_size = 14) +
  labs(
    title = "T cell stage distribution (CTRL vs PAT)",
    x = "",
    y = "Proportion"
  )



# 7) Validation rapide par FeaturePlot (marqueurs clés)
FeaturePlot(
  tcell,
  features = c("CCR7","IL7R","TCF7","LEF1",   # naive
               "NKG7","GZMB","PRF1","IFNG",   # effector/cytotoxic
               "CD4","CD8A","CD8B",           # CD4/CD8
               "FOXP3","IL2RA","CTLA4",       # Treg
               "MKI67","TOP2A"),              # prolif
  ncol = 4
)

# 8) Marqueurs par stade (comme pour ery)
Idents(tcell) <- "T_stage"

tcell_markers <- FindAllMarkers(
  tcell,
  only.pos = TRUE,
  min.pct = 0.2,
  logfc.threshold = 0.25
)

# Top 10 par stade
tcell_markers %>%
  group_by(cluster) %>%
  slice_max(avg_log2FC, n = 10)

# ============================================================
# B lineage stages (B/PreB/ProB) 
# ============================================================
# 1) Subset B lineage (adapter si tes labels sont légèrement différents)
bline <- subset(
  integrated,
  subset = SingleR_label %in% c("B_cell","Pre_B_cell_CD34-","Pro_B_cell_CD34+")
)

bline
table(bline$SingleR_label, bline$condition)

# 2) Préparer RNA
DefaultAssay(bline) <- "RNA"
bline[["RNA"]] <- JoinLayers(bline[["RNA"]])
bline <- NormalizeData(bline, verbose = FALSE)
bline <- FindVariableFeatures(bline, nfeatures = 2000)

# 3) PCA/UMAP/Clustering sur B lineage
bline <- ScaleData(bline, verbose = FALSE)
bline <- RunPCA(bline, npcs = 30, verbose = FALSE)
bline <- FindNeighbors(bline, dims = 1:15)
bline <- FindClusters(bline, resolution = 0.4)
bline <- RunUMAP(bline, dims = 1:15)

DimPlot(bline, group.by = "seurat_clusters", label = TRUE) + NoLegend()
DimPlot(bline, group.by = "condition")

# 4) Signatures/stades B (module scores)
b_stage_sets <- list(
  ProB_early   = c("DNTT","RAG1","RAG2","IL7R","CD34","KIT"),
  PreB         = c("VPREB1","IGLL1","CD79A","CD79B","MS4A1"),
  Mature_B     = c("MS4A1","CD74","HLA-DRA","CD37","CD22"),
  Plasma_like  = c("MZB1","XBP1","JCHAIN","SDC1","IGHG1"),
  Prolif_B     = c("MKI67","TOP2A","TYMS","UBE2C","HMGB2")
)

b_stage_sets_use <- lapply(b_stage_sets, function(g) intersect(g, rownames(bline)))

for(nm in names(b_stage_sets_use)){
  bline <- AddModuleScore(
    object = bline,
    features = list(b_stage_sets_use[[nm]]),
    name = paste0(nm, "_Score"),
    assay = "RNA"
  )
}

score_cols <- grep("_Score1$", colnames(bline@meta.data), value = TRUE)

# 5) Assigner un stade par cellule = score max
scores_mat <- bline@meta.data[, score_cols, drop = FALSE]
bline$B_stage <- gsub("_Score1$", "", score_cols)[max.col(scores_mat, ties.method = "first")]

bline$B_stage <- factor(
  bline$B_stage,
  levels = c("ProB_early","PreB","Mature_B","Plasma_like","Prolif_B")
)

table(bline$B_stage)
table(bline$B_stage, bline$condition)

# 6) UMAP stades
DimPlot(bline, group.by = "B_stage", label = TRUE, repel = TRUE) + NoLegend()
DimPlot(bline, group.by = "B_stage", split.by = "condition")

# 7) Barplot proportions (CTRL vs PAT)
df_b <- as.data.frame(table(bline$condition, bline$B_stage))
colnames(df_b) <- c("Condition","B_stage","Count")

df_b <- df_b %>%
  group_by(Condition) %>%
  mutate(Proportion = Count / sum(Count))

ggplot(df_b, aes(x = Condition, y = Proportion, fill = B_stage)) +
  geom_bar(stat="identity", position="fill") +
  scale_y_continuous(labels = percent_format()) +
  theme_minimal(base_size = 14) +
  labs(title = "B lineage stage distribution (CTRL vs PAT)", x = "", y = "Proportion")

# 8) Validation marqueurs (FeaturePlot rapide)
FeaturePlot(
  bline,
  features = c("MS4A1","CD79A","VPREB1","IGLL1","DNTT","RAG1","MKI67","MZB1"),
  ncol = 4
)

# ============================================================
# Myeloid states (Mono/Neutro/Granulo)
# ============================================================
# 1) Subset myeloid (adapter selon tes labels)
myel <- subset(
  integrated,
  subset = SingleR_label %in% c("Monocyte","Neutrophils","Myelocyte","GMP","CMP","DC","Macrophage")
)

myel
table(myel$SingleR_label, myel$condition)

# 2) Préparer RNA
DefaultAssay(myel) <- "RNA"
myel[["RNA"]] <- JoinLayers(myel[["RNA"]])
myel <- NormalizeData(myel, verbose = FALSE)
myel <- FindVariableFeatures(myel, nfeatures = 2000)

# 3) PCA/UMAP/Clustering sur myeloid
myel <- ScaleData(myel, verbose = FALSE)
myel <- RunPCA(myel, npcs = 30, verbose = FALSE)
myel <- FindNeighbors(myel, dims = 1:15)
myel <- FindClusters(myel, resolution = 0.4)
myel <- RunUMAP(myel, dims = 1:15)

DimPlot(myel, group.by = "seurat_clusters", label = TRUE) + NoLegend()
DimPlot(myel, group.by = "condition")

# 4) États myéloïdes (module scores)
myel_sets <- list(
  Mono_classical     = c("LYZ","S100A8","S100A9","FCN1","CTSS"),
  Mono_nonclassical  = c("FCGR3A","MS4A7","LST1","IFITM3"),
  Neutrophil_mature  = c("S100A8","S100A9","FCGR3B","CSF3R"),
  Granulo_immature   = c("MPO","ELANE","AZU1","PRTN3","CTSG"),
  DC_like            = c("FCER1A","CST3","CLEC10A"),
  Inflammatory       = c("IL1B","CXCL8","TNF","NFKBIA"),
  Prolif_myeloid     = c("MKI67","TOP2A","TYMS","UBE2C")
)

myel_sets_use <- lapply(myel_sets, function(g) intersect(g, rownames(myel)))

for(nm in names(myel_sets_use)){
  myel <- AddModuleScore(
    object = myel,
    features = list(myel_sets_use[[nm]]),
    name = paste0(nm, "_Score"),
    assay = "RNA"
  )
}

score_cols <- grep("_Score1$", colnames(myel@meta.data), value = TRUE)

# 5) Etat par cellule = score max
scores_mat <- myel@meta.data[, score_cols, drop = FALSE]
myel$Myeloid_state <- gsub("_Score1$", "", score_cols)[max.col(scores_mat, ties.method = "first")]

myel$Myeloid_state <- factor(
  myel$Myeloid_state,
  levels = c("Mono_classical","Mono_nonclassical","Neutrophil_mature",
             "Granulo_immature","DC_like","Inflammatory","Prolif_myeloid")
)

table(myel$Myeloid_state)
table(myel$Myeloid_state, myel$condition)

# 6) UMAP états
DimPlot(myel, group.by = "Myeloid_state", label = TRUE, repel = TRUE) + NoLegend()
DimPlot(myel, group.by = "Myeloid_state", split.by = "condition")

# 7) Barplot proportions (CTRL vs PAT)
df_m <- as.data.frame(table(myel$condition, myel$Myeloid_state))
colnames(df_m) <- c("Condition","Myeloid_state","Count")

df_m <- df_m %>%
  group_by(Condition) %>%
  mutate(Proportion = Count / sum(Count))

ggplot(df_m, aes(x = Condition, y = Proportion, fill = Myeloid_state)) +
  geom_bar(stat="identity", position="fill") +
  scale_y_continuous(labels = percent_format()) +
  theme_minimal(base_size = 14) +
  labs(title = "Myeloid state distribution (CTRL vs PAT)", x = "", y = "Proportion")

# 8) Validation FeaturePlot
FeaturePlot(
  myel,
  features = c("LYZ","FCN1","FCGR3A","S100A8","S100A9","MPO","ELANE","AZU1","IL1B","MKI67"),
  ncol = 5
)

# ============================================================
# 11) SLINGSHOT "BIOLOGICAL" (start/end forcés) + PLOTS
#     - 1 trajectoire interprétable (sens maturation)
#     - CTRL et PAT séparément
#     - Labels des stages sur le plot
#     - Pseudotime (color) + courbe(s)
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(slingshot)
  library(ggplot2)
  library(dplyr)
  library(scales)
})

if (!requireNamespace("ggrepel", quietly = TRUE)) install.packages("ggrepel")
library(ggrepel)

`%||%` <- function(a,b) if(!is.null(a)) a else b

# ---------- curves -> df for ggplot
.curves_to_df <- function(sds){
  crvs <- slingCurves(sds)
  out <- list()
  for(i in seq_along(crvs)){
    if(is.null(crvs[[i]])) next
    xy <- crvs[[i]]$s
    out[[i]] <- data.frame(
      UMAP_1 = xy[,1],
      UMAP_2 = xy[,2],
      curve  = paste0("Curve", i)
    )
  }
  bind_rows(out)
}

# ---------- choose biological start/end automatically from your ordered stage levels
# If you set factor levels in biological order, this will pick:
# start = first level present in that condition
# end   = last level present in that condition (can be multiple if you want)
.pick_start_end <- function(stage_vec, stage_levels){
  present <- intersect(stage_levels, unique(as.character(stage_vec)))
  if(length(present) < 2) return(list(start=NULL, end=NULL, present=present))
  list(start = present[1], end = present[length(present)], present=present)
}

# ---------- main plotting function (biological start forced)
plot_slingshot_biological <- function(
    obj, stage_col, condition_value,
    stage_levels,          # biological order
    reduction="umap",
    approx_points=300
){
  stopifnot(stage_col %in% colnames(obj@meta.data))
  stopifnot("condition" %in% colnames(obj@meta.data))
  stopifnot(reduction %in% names(obj@reductions))
  
  obj_cd <- subset(obj, subset = condition == condition_value)
  obj_cd <- subset(obj_cd, cells = colnames(obj_cd)[!is.na(obj_cd[[stage_col]][,1])])
  
  st <- as.character(obj_cd[[stage_col]][,1])
  pick <- .pick_start_end(st, stage_levels)
  
  if(is.null(pick$start) || is.null(pick$end) || pick$start == pick$end){
    message("Skip ", condition_value, " for ", stage_col, " (not enough stages). Present: ",
            paste(pick$present, collapse=","))
    return(NULL)
  }
  
  # IMPORTANT: force factor levels so Slingshot sees consistent order
  obj_cd[[stage_col]][,1] <- factor(as.character(obj_cd[[stage_col]][,1]), levels = stage_levels)
  
  um <- Embeddings(obj_cd, reduction = reduction)[,1:2, drop=FALSE]
  cl <- obj_cd[[stage_col]][,1]
  
  # ✅ Biological trajectory: force start and end
  sds <- slingshot(
    data = um,
    clusterLabels = cl,
    start.clus = pick$start,
    end.clus   = pick$end
  )
  
  sds <- getCurves(
    sds,
    approx_points = approx_points,
    thresh = 0.01,
    stretch = 0.8,
    allow.breaks = FALSE,
    shrink = 0.99
  )
  
  df_cells <- data.frame(
    UMAP_1 = um[,1],
    UMAP_2 = um[,2],
    Stage  = cl
  )
  
  df_cent <- df_cells %>%
    group_by(Stage) %>%
    summarise(UMAP_1 = mean(UMAP_1), UMAP_2 = mean(UMAP_2), .groups="drop")
  
  df_curves <- .curves_to_df(sds)
  
  # Stage plot
  p_stage <- ggplot(df_cells, aes(UMAP_1, UMAP_2, color = Stage)) +
    geom_point(size=0.6, alpha=0.75) +
    geom_path(data=df_curves, aes(x=UMAP_1, y=UMAP_2, group=curve),
              inherit.aes=FALSE, linewidth=1.2, color="black") +
    ggrepel::geom_text_repel(
      data=df_cent,
      aes(x=UMAP_1, y=UMAP_2, label=Stage),
      inherit.aes=FALSE,
      fontface="bold",
      size=4,
      max.overlaps=50
    ) +
    theme_minimal(base_size=14) +
    labs(
      title = paste0("Slingshot biological trajectory (", condition_value, ")"),
      subtitle = paste0("Clusters=", stage_col,
                        " | start=", pick$start,
                        " | end=", pick$end),
      x="UMAP_1", y="UMAP_2"
    )
  
  # Pseudotime (lineage 1 because we forced one main path)
  pt <- slingPseudotime(sds)
  pt1 <- as.numeric(pt[,1])
  
  df_cells$pseudotime <- pt1
  
  p_pt <- ggplot(df_cells, aes(UMAP_1, UMAP_2, color = pseudotime)) +
    geom_point(size=0.7, alpha=0.85) +
    geom_path(data=df_curves, aes(x=UMAP_1, y=UMAP_2, group=curve),
              inherit.aes=FALSE, linewidth=1.2, color="black") +
    theme_minimal(base_size=14) +
    labs(
      title = paste0("Pseudotime (", condition_value, ")"),
      subtitle = paste0("start=", pick$start, " → end=", pick$end),
      x="UMAP_1", y="UMAP_2", color="pseudotime"
    )
  
  # Quick check table: which stage is earliest / latest by pseudotime (should match biology)
  df_check <- data.frame(stage=df_cells$Stage, pt=df_cells$pseudotime) %>%
    group_by(stage) %>%
    summarise(mean_pt=mean(pt, na.rm=TRUE), median_pt=median(pt, na.rm=TRUE), n=n(), .groups="drop") %>%
    arrange(mean_pt)
  
  return(list(
    sds = sds,
    start = pick$start,
    end = pick$end,
    present_stages = pick$present,
    plot_stage = p_stage,
    plot_pseudotime = p_pt,
    check_table = df_check
  ))
}

# ---------- wrapper: run CTRL + PAT and save plots
run_slingshot_lineage_bio <- function(
    obj, stage_col, lineage_name,
    stage_levels, reduction="umap",
    approx_points=300,
    save_plots=TRUE, outdir="slingshot_plots_biological"
){
  if(save_plots && !dir.exists(outdir)) dir.create(outdir, recursive = TRUE)
  
  res_CTRL <- plot_slingshot_biological(obj, stage_col, "CTRL", stage_levels, reduction, approx_points)
  res_PAT  <- plot_slingshot_biological(obj, stage_col, "PAT",  stage_levels, reduction, approx_points)
  
  if(!is.null(res_CTRL)){
    print(res_CTRL$plot_stage)
    print(res_CTRL$plot_pseudotime)
    print(res_CTRL$check_table)
    if(save_plots){
      ggsave(file.path(outdir, paste0(lineage_name, "_CTRL_stage.png")),
             res_CTRL$plot_stage, width=9, height=6, dpi=300)
      ggsave(file.path(outdir, paste0(lineage_name, "_CTRL_pseudotime.png")),
             res_CTRL$plot_pseudotime, width=9, height=6, dpi=300)
    }
  }
  
  if(!is.null(res_PAT)){
    print(res_PAT$plot_stage)
    print(res_PAT$plot_pseudotime)
    print(res_PAT$check_table)
    if(save_plots){
      ggsave(file.path(outdir, paste0(lineage_name, "_PAT_stage.png")),
             res_PAT$plot_stage, width=9, height=6, dpi=300)
      ggsave(file.path(outdir, paste0(lineage_name, "_PAT_pseudotime.png")),
             res_PAT$plot_pseudotime, width=9, height=6, dpi=300)
    }
  }
  
  return(list(CTRL=res_CTRL, PAT=res_PAT))
}

# ============================================================
# 11A) Erythroblasts (biological order)
# ============================================================
ery_levels <- c("ProE_early","Basophilic","PolyChrom","OrthoLate","Retic_like")

ery_slingshot_bio <- run_slingshot_lineage_bio(
  obj = ery,
  stage_col = "Ery_stage",
  lineage_name = "Erythroblast",
  stage_levels = ery_levels,
  approx_points = 300,
  save_plots = TRUE
)

# ============================================================
# 11B) T cells (biological order)
#   -> c'est une simplification (T n'est pas une maturation linéaire parfaite)
#   -> on force juste un sens "naive -> effector/prolif"
# ============================================================
t_levels <- c("Naive_T","Memory_T","CD4_T","CD8_T","Effector_T","Treg","Prolif_T")

t_slingshot_bio <- run_slingshot_lineage_bio(
  obj = tcell,
  stage_col = "T_stage",
  lineage_name = "Tcells",
  stage_levels = t_levels,
  approx_points = 300,
  save_plots = TRUE
)

# ============================================================
# 11C) B lineage (biological order)
#   -> start devrait être ProB_early ou PreB si ProB absent
# ============================================================
b_levels <- c("ProB_early","PreB","Mature_B","Plasma_like","Prolif_B")

b_slingshot_bio <- run_slingshot_lineage_bio(
  obj = bline,
  stage_col = "B_stage",
  lineage_name = "Blineage",
  stage_levels = b_levels,
  approx_points = 300,
  save_plots = TRUE
)

# ============================================================
# 11D) Myeloid (ordre "plausible", à ajuster selon ton dataset)
#   -> tu peux modifier l'ordre si ta biologie est autre
# ============================================================
my_levels <- c("Granulo_immature","Neutrophil_mature","Mono_classical","Mono_nonclassical",
               "DC_like","Inflammatory","Prolif_myeloid")

my_slingshot_bio <- run_slingshot_lineage_bio(
  obj = myel,
  stage_col = "Myeloid_state",
  lineage_name = "Myeloid",
  stage_levels = my_levels,
  approx_points = 300,
  save_plots = TRUE
)

# ============================================================
# OUTPUT
# - Les images sont sauvées dans: slingshot_plots_biological/
# - Les tables "check_table" te confirment que le pseudotime suit bien l'ordre biologique
# ============================================================


# ============================================================
# PLOT COMPARATIF CTRL vs PAT (même figure) + courbes Slingshot
# Facet CTRL/PAT + courbe(s) par condition
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(slingshot)
  library(ggplot2)
  library(dplyr)
})

if (!requireNamespace("ggrepel", quietly = TRUE)) install.packages("ggrepel")
library(ggrepel)

# curves -> df
.curves_to_df <- function(sds){
  crvs <- slingCurves(sds)
  out <- list()
  for(i in seq_along(crvs)){
    if(is.null(crvs[[i]])) next
    xy <- crvs[[i]]$s
    out[[i]] <- data.frame(
      UMAP_1 = xy[,1],
      UMAP_2 = xy[,2],
      curve  = paste0("Curve", i)
    )
  }
  bind_rows(out)
}

# pick start/end from biological order (levels)
.pick_start_end <- function(stage_vec, stage_levels){
  present <- intersect(stage_levels, unique(as.character(stage_vec)))
  if(length(present) < 2) return(list(start=NULL, end=NULL, present=present))
  list(start = present[1], end = present[length(present)], present=present)
}

# ---------- MAIN: one comparative plot (facet) ----------
plot_slingshot_compare_CTRL_PAT <- function(
    obj, stage_col, stage_levels,
    reduction="umap",
    approx_points=300,
    force_biological_start=TRUE  # TRUE = start/end forcés selon l'ordre
){
  stopifnot("condition" %in% colnames(obj@meta.data))
  stopifnot(stage_col %in% colnames(obj@meta.data))
  stopifnot(reduction %in% names(obj@reductions))
  
  # data points for both conditions
  um_all <- Embeddings(obj, reduction = reduction)[,1:2, drop=FALSE]
  df_all <- data.frame(
    cell = rownames(um_all),
    UMAP_1 = um_all[,1],
    UMAP_2 = um_all[,2],
    Condition = obj$condition,
    Stage = obj[[stage_col]][,1]
  ) %>%
    filter(!is.na(Condition), !is.na(Stage)) %>%
    mutate(Stage = factor(as.character(Stage), levels = stage_levels),
           Condition = factor(as.character(Condition), levels = c("CTRL","PAT")))
  
  # compute curves per condition
  curves_all <- list()
  centroids_all <- list()
  
  for(cd in c("CTRL","PAT")){
    df_cd <- df_all %>% filter(Condition == cd)
    
    if(nrow(df_cd) < 50 || length(unique(df_cd$Stage)) < 2){
      message("Skip curves for ", cd, " (not enough cells/stages)")
      next
    }
    
    cl <- df_cd$Stage
    um <- as.matrix(df_cd[, c("UMAP_1","UMAP_2")])
    
    if(force_biological_start){
      pick <- .pick_start_end(cl, stage_levels)
      if(is.null(pick$start) || is.null(pick$end) || pick$start == pick$end){
        message("Skip curves for ", cd, " (start/end not found)")
        next
      }
      sds <- slingshot(um, clusterLabels = cl,
                       start.clus = pick$start, end.clus = pick$end)
    } else {
      # start auto (moins interprétable biologiquement)
      sds <- slingshot(um, clusterLabels = cl)
    }
    
    sds <- getCurves(sds, approx_points = approx_points,
                     thresh = 0.01, stretch = 0.8,
                     allow.breaks = FALSE, shrink = 0.99)
    
    df_curve <- .curves_to_df(sds) %>%
      mutate(Condition = cd)
    
    curves_all[[cd]] <- df_curve
    
    # centroids for labels (par condition)
    df_cent <- df_cd %>%
      group_by(Condition, Stage) %>%
      summarise(UMAP_1 = mean(UMAP_1), UMAP_2 = mean(UMAP_2), .groups="drop")
    
    centroids_all[[cd]] <- df_cent
  }
  
  df_curves <- bind_rows(curves_all)
  df_centroids <- bind_rows(centroids_all)
  
  # Plot: facet CTRL/PAT
  p <- ggplot(df_all, aes(UMAP_1, UMAP_2, color = Stage)) +
    geom_point(size=0.6, alpha=0.75) +
    geom_path(
      data = df_curves,
      aes(x=UMAP_1, y=UMAP_2, group = interaction(Condition, curve)),
      inherit.aes = FALSE,
      linewidth = 1.2,
      color = "black"
    ) +
    ggrepel::geom_text_repel(
      data = df_centroids,
      aes(x=UMAP_1, y=UMAP_2, label=Stage),
      inherit.aes = FALSE,
      fontface="bold",
      size=4,
      max.overlaps = 50
    ) +
    facet_wrap(~Condition, ncol = 2) +
    theme_minimal(base_size = 14) +
    labs(
      title = paste0("Slingshot trajectory comparison: CTRL vs PAT (", stage_col, ")"),
      subtitle = if(force_biological_start)
        "Curves fit separately per condition (biological start/end forced by stage order)"
      else
        "Curves fit separately per condition (auto-start)",
      x="UMAP_1", y="UMAP_2"
    )
  
  return(p)
}

# ============================================================
# EXEMPLES 
# ============================================================

# 1) Ery
ery_levels <- c("ProE_early","Basophilic","PolyChrom","OrthoLate","Retic_like")
p_ery <- plot_slingshot_compare_CTRL_PAT(ery, "Ery_stage", ery_levels, force_biological_start=TRUE)
p_ery

# 2) T
t_levels <- c("Naive_T","Memory_T","CD4_T","CD8_T","Effector_T","Treg","Prolif_T")
p_t <- plot_slingshot_compare_CTRL_PAT(tcell, "T_stage", t_levels, force_biological_start=TRUE)
p_t

# 3) B
b_levels <- c("ProB_early","PreB","Mature_B","Plasma_like","Prolif_B")
p_b <- plot_slingshot_compare_CTRL_PAT(bline, "B_stage", b_levels, force_biological_start=TRUE)
p_b

# 4) Myeloid
my_levels <- c("Granulo_immature","Neutrophil_mature","Mono_classical","Mono_nonclassical",
               "DC_like","Inflammatory","Prolif_myeloid")
p_m <- plot_slingshot_compare_CTRL_PAT(myel, "Myeloid_state", my_levels, force_biological_start=TRUE)
p_m

