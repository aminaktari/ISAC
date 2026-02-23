# 01. Function to load/install packages ----
# ==========================================
load_or_install <- function(pkgs){
  for(pkg in pkgs){
    if (!require(pkg, character.only = TRUE)) {
      if (!requireNamespace("BiocManager", quietly = TRUE))
        install.packages("BiocManager")
      BiocManager::install(pkg, ask = FALSE, update = FALSE)
      library(pkg, character.only = TRUE)
    }
  }
}

# 02. Packages list ----
# ====================== 
listPackages <- c(
  "Seurat",
  "conflicted",
  "dplyr",
  "tibble",
  "tidyr",
  "DT",
  
  "ggplot2"
)


# 03. Load or install packages ----
# =================================
load_or_install(listPackages)


# 04. Manage package conflicts ----
# =================================

## Functions preferred using "dplyr"
dplyrPreferred <- c(
  "select",
  "filter",
  "mutate",
  "distinct",
  "arrange",
  "inner_join",
  "right_join",
  "left_join",
  "count",
  "setdiff",
  "intersect",
  "group_by",
  "summarise",
  "reframe",
  "if_else",
  "case_when",
  "pull"
)

## Apply preferred package
lapply(dplyrPreferred, function(f) conflict_prefer(f, "dplyr"))








# 05. Clear unnecessary variables ----
# ====================================
rm(load_or_install, listPackages, dplyrPreferred)
library(Seurat)
library(dplyr)
library(Seurat)
library(patchwork)