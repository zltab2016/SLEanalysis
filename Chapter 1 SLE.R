#先加载需要的包
library(Seurat)
library(clusterProfiler)
library(org.Hs.eg.db)      # 人类数据库
library(ReactomePA)
library(openxlsx)
library(ggplot2)
library(dplyr)
library(stringr)
library(readxl)
library(ggrepel)
library(fs)
library(harmony)

################1. scRNA-seq data merging and clustering#################
#Set the working path
setwd("C:/GEOANALYSIS/SLE")
# Get the current working directory
work_dir <- getwd()
# Define the name of the folder to be created
folders <- c("saves", "data", "figures", "output")
# Create each folder directly
for (folder in folders) {
  dir.create(file.path(work_dir, folder), recursive = TRUE)
  cat(paste("Created folder:", folder, "\n"))
}

#Create a vector for reading files
## Save the file names in the folder to "dir_name"
dir_name <- list.files("./data")
## 查看"dir_name"
dir_name
## Assign names to "dir_name" based on folder names
names(dir_name) <- dir_name
## 查看赋名后的"dir_name"
print(dir_name)

# Read data and create Seurat objects with sample names
## Initialize a list for Seurat objects
scRNAlist <- list()

## Loop through each sample, read data, and create Seurat objects
for (sample in names(dir_name)) {
  # Construct the full path to the data directory
  data_path <- file.path("./data", dir_name[sample])
  
  # Read 10X data and create a Seurat object [to filter out cells with fewer than 200 genes (min.features = 200) and genes covered by fewer than 3 cells (min.cells = 3)]
  counts <- Read10X(data.dir = data_path)
  obj <- CreateSeuratObject(counts, 
                            project = sample, 
                            min.cells = 3, 
                            min.features = 200)
  
  # Overwrite orig.ident to ensure it is the folder name
  obj$orig.ident <- sample
  
  # Save to list
  scRNAlist[[sample]] <- obj
  
  # Output sample name for confirmation
  cat(paste("Processed sample:", sample, "\n"))
}

##1.4 Filter the data
#Calculate the ratio of mitochondria
for(i in 1:length(scRNAlist)){
  sc <- scRNAlist[[i]]
  
  # 计算线粒体比例
  sc[["mt_percent"]] <- PercentageFeatureSet(sc, pattern = "^MT-")
  
  scRNAlist[[i]] <- sc
  rm(sc)
}

#先普通合并然后质控作图
#Quality Control
CI <- merge(scRNAlist[[1]], y = scRNAlist[-1], add.cell.ids = names(scRNAlist))
head(colnames(CI))
unique(sapply(X = strsplit(colnames(CI), split = "_"), FUN = "[", 1))
Idents(CI) <- "orig.ident"

plot1 <- FeatureScatter(CI, feature1 = "nCount_RNA", feature2 = "mt_percent", raster=FALSE)
plot2 <- FeatureScatter(CI, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", raster=FALSE)
p1 <- CombinePlots(plots = list(plot1, plot2))#质控图1
p2 <- VlnPlot(CI, features = c("mt_percent", "nFeature_RNA", "nCount_RNA"), ncol = 3, pt.size=0)#质控图2
p3 <- VlnPlot(CI, features = c("mt_percent", "nFeature_RNA", "nCount_RNA"), ncol = 3, pt.size=0.5)#质控图3

#导出质控图
ggsave(filename = "./figures/QC Plot1.pdf", plot = p1, device = 'pdf', width = 24, height = 12, units = 'cm')
ggsave(filename = "./figures/QC Plot2.pdf", plot = p2, device = 'pdf', width = 40, height = 15, units = 'cm')
ggsave(filename = "./figures/QC Plot3.pdf", plot = p3, device = 'pdf', width = 45, height = 15, units = 'cm')
#批量过滤细胞
scRNAlist <- lapply(X = scRNAlist, FUN = function(x){
  x <- subset(x, 
              subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & 
                nCount_RNA >= 500 & 
                mt_percent < 10)
})

#合并seurat对象
scRNAlist <- merge(scRNAlist[[1]], y = scRNAlist[-1], add.cell.ids = names(scRNAlist))
#筛选高变基因与降维
scRNAlist <- NormalizeData(scRNAlist) %>% 
  FindVariableFeatures(selection.method = "vst",nfeatures = 3000) %>% 
  ScaleData() %>% 
  RunPCA(npcs = 30, verbose = T)

#harmony整合
testAB.integrated <- RunHarmony(scRNAlist, group.by.vars = "orig.ident")
#把metadata拿出来，在调好分群参数之前不要放回去
metadata <- testAB.integrated@meta.data
testAB.integrated@meta.data <- metadata
#下面是调好参数以后要做的
# 将orig.ident复制为Sample
testAB.integrated@meta.data$Sample <- testAB.integrated@meta.data$orig.ident
# 将orig.ident复制为Group，去掉数字
testAB.integrated@meta.data$Group <- gsub("[0-9]", "", testAB.integrated@meta.data$orig.ident)
# 检查修改后的 metadata
head(testAB.integrated@meta.data)

# 聚类
testAB.integrated <- FindNeighbors(testAB.integrated, reduction = "harmony", dims = 1:15) %>% FindClusters(resolution = 0.7)
# umap/tsne降维
testAB.integrated <- RunTSNE(testAB.integrated, reduction = "harmony", dims = 1:15)
testAB.integrated <- RunUMAP(testAB.integrated, reduction = "harmony", dims = 1:25)
#保存
save(testAB.integrated, file = "./saves/SLE.Rdata")

#导出marker
testAB.integrated <- JoinLayers(testAB.integrated)
CI.markers <- FindAllMarkers(testAB.integrated, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(CI.markers, file="./output/SLE的marker.csv")

#细胞命名
new.cluster.ids <- c("CD8 T","C5-B cell", "C0-CD4 T", "C0-CD4 T", "CD14 Mono", "C4-CD4 T", "Gzk-acCD8 T", "CD14 Mono",
                     "Gzh-acCD8 T", "CD16-NK cell", "CD16 Mono", "CD14 Mono", "C8-B cell", "Mgk", "DCs", "Erythrocyte",
                     "ISGhi Gzk acCD8 T", "pDC", "C14-B cell", "C10-CD4 T", "PCs")
names(new.cluster.ids) <- levels(testAB.integrated)
testAB.integrated <- RenameIdents(testAB.integrated, new.cluster.ids)
testAB.integrated$clusters <- testAB.integrated@active.ident

save(testAB.integrated, file = "./saves/SLE注释后.Rdata")

############################################做第一张图##########################################
library(Seurat)
library(clusterProfiler)
library(ReactomePA)
library(openxlsx)
library(ggplot2)
library(dplyr)
library(stringr)
library(readxl)
library(ggrepel)
library(fs)
library(showtext)
library(MySeuratWrappers)

setwd("C:/GEOANALYSIS/SLE")
testAB.integrated <- get(load(file = "./saves/SLE注释后.Rdata"))

CI.markers <- read.csv(
  "./output/SLE的marker.csv",
  header = TRUE, row.names = 1, check.names = FALSE
)

# ============================================================
# 0. 定义颜色并与 clusters 绑定
# ============================================================
my36colors <- c(
  '#E5D2DD','#53A85F','#F1BB72','#F3B1A0','#D6E7A3','#57C3F3',
  '#476D87','#E95C59','#E59CC4','#AB3282','#23452F','#BD956A',
  '#8C549C','#585658','#9FA3A8','#E0D4CA','#5F3D69','#C5DEBA',
  '#58A4C3','#E4C755','#F7F398','#AA9A59','#E63863','#E39A35',
  '#C1E6F3','#6778AE','#91D0BE','#B53E2B','#712820','#DCC1DD',
  '#CCE0F5','#CCC9E6','#625D9E','#68A180','#3A6963','#968175'
)

cluster_lvls <- sort(levels(testAB.integrated$clusters))

testAB.integrated$clusters <- factor(testAB.integrated$clusters, levels = cluster_lvls)

color_map <- setNames(my36colors[seq_along(cluster_lvls)], cluster_lvls)

# ============================================================
# 2. 导出各组/样本细胞数（不变）
# ============================================================
Table1 <- table(testAB.integrated$Group,  testAB.integrated$clusters)
Table2 <- table(testAB.integrated$Sample, testAB.integrated$clusters)
write.table(Table1, file = "./output/SLE细胞数-group.txt",  sep = "\t")
write.table(Table2, file = "./output/SLE细胞数-sample.txt", sep = "\t")

# ============================================================
# 3. 堆积图（使用 color_map）
# ============================================================

# --- 按 Group ---
df1 <- as.data.frame(Table1)
colnames(df1) <- c("Group", "Cluster", "Count")
df1 <- df1 %>%
  group_by(Group) %>%
  mutate(Percentage = Count / sum(Count) * 100)

p1 <- ggplot(df1, aes(x = Group, y = Percentage, fill = Cluster)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  scale_fill_manual(values = color_map) +
  theme_bw() +
  theme(
    axis.text.x  = element_text(angle = 45, hjust = 1, size = 12),
    legend.title = element_blank(),
    panel.grid   = element_blank()
  ) +
  ylab("Percentage (%)") + xlab("Group") +
  ggtitle("Cell Type Composition by Group")
ggsave("./figures/堆积图_by_Group.pdf", plot = p1, width = 4, height = 6)

# --- 按 Sample ---
df2 <- as.data.frame(Table2)
colnames(df2) <- c("Sample", "Cluster", "Count")
df2 <- df2 %>%
  group_by(Sample) %>%
  mutate(Percentage = Count / sum(Count) * 100)

p2 <- ggplot(df2, aes(x = Sample, y = Percentage, fill = Cluster)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  scale_fill_manual(values = color_map) +
  theme_bw() +
  theme(
    axis.text.x  = element_text(angle = 45, hjust = 1, size = 12),
    legend.title = element_blank(),
    panel.grid   = element_blank()
  ) +
  ylab("Percentage (%)") + xlab("Sample") +
  ggtitle("Cell Type Composition by Sample")
ggsave("./figures/堆积图_by_Sample.pdf", plot = p2, width = 10, height = 6)

# ============================================================
# 4. 降维图（传入 cols = color_map，与堆积图完全一致）
# ============================================================
border_theme <- theme(
  panel.border = element_rect(fill = NA, color = "black", linewidth = 1, linetype = "solid"),
  axis.text.y  = element_blank(), axis.ticks.y = element_blank(),
  axis.text.x  = element_blank(), axis.ticks.x = element_blank()
)

p_umap_all <- DimPlot(testAB.integrated, reduction = "umap", group.by = "clusters",
                      cols = color_map,                        # ← 统一颜色
                      pt.size = 0.5, label = F, repel = TRUE, raster = FALSE) +
  labs(x = "UMAP1", y = "UMAP2") + border_theme
ggsave("./figures/SLE-总的UMAP.pdf", plot = p_umap_all, width = 32, height = 25, units = "cm")

p_umap_split <- DimPlot(testAB.integrated, reduction = "umap", split.by = "Group",
                        group.by = "clusters", cols = color_map,
                        pt.size = 0.5, label = F, repel = TRUE, raster = FALSE) +
  labs(x = "UMAP1", y = "UMAP2") + border_theme
ggsave("./figures/SLE-分组UMAP.pdf", plot = p_umap_split, width = 45, height = 22, units = "cm")

p_tsne_all <- DimPlot(testAB.integrated, reduction = "tsne", group.by = "clusters",
                      cols = color_map,
                      pt.size = 0.5, label = F, repel = TRUE, raster = FALSE) +
  labs(x = "TSNE1", y = "TSNE2") + border_theme
ggsave("./figures/SLE-总的TSNE.pdf", plot = p_tsne_all, width = 32, height = 25, units = "cm")

p_tsne_split <- DimPlot(testAB.integrated, reduction = "tsne", split.by = "Group",
                        group.by = "clusters", cols = color_map,
                        pt.size = 0.5, label = F, repel = TRUE, raster = FALSE) +
  labs(x = "TSNE1", y = "TSNE2") + border_theme
ggsave("./figures/SLE-分组TSNE.pdf", plot = p_tsne_split, width = 45, height = 22, units = "cm")

p_raw_umap <- DimPlot(testAB.integrated, reduction = "umap", group.by = "seurat_clusters",
                      cols = my36colors,                       # seurat_clusters 用同一色板
                      pt.size = 0.5, label = F, repel = TRUE, raster = FALSE) +
  labs(x = "UMAP1", y = "UMAP2") + border_theme
ggsave("./figures/原始细胞群-umap.pdf", plot = p_raw_umap, width = 28, height = 25, units = "cm")

p_raw_tsne <- DimPlot(testAB.integrated, reduction = "tsne", group.by = "seurat_clusters",
                      cols = my36colors,
                      pt.size = 0.5, label = F, repel = TRUE, raster = FALSE) +
  labs(x = "TSNE1", y = "TSNE2") + border_theme
ggsave("./figures/原始细胞群-tsne.pdf", plot = p_raw_tsne, width = 28, height = 25, units = "cm")

p_by_sample <- DimPlot(testAB.integrated, reduction = "tsne", group.by = "Sample",
                       pt.size = 0.5, label = F, repel = TRUE, raster = FALSE) +
  labs(x = "TSNE1", y = "TSNE2") + border_theme
ggsave("./figures/按样本分-tsne.pdf", plot = p_by_sample, width = 14, height = 12.5, units = "cm")

p_by_group <- DimPlot(testAB.integrated, reduction = "tsne", group.by = "Group",
                      pt.size = 0.5, label = F, repel = TRUE, raster = FALSE) +
  labs(x = "TSNE1", y = "TSNE2") + border_theme
ggsave("./figures/按组别分-tsne.pdf", plot = p_by_group, width = 14, height = 12.5, units = "cm")

# ============================================================
# 5. 热图 & 点图
# ============================================================
DefaultAssay(testAB.integrated) <- "RNA"
testAB.integrated <- JoinLayers(testAB.integrated)
top5 <- CI.markers %>% 
  group_by(cluster) %>% 
  top_n(n = 5, wt = avg_log2FC)
testAB.integrated <- ScaleData(testAB.integrated,
                               features = top5$gene,
                               assay = "RNA")

Idents(testAB.integrated) <- "clusters"
testAB.integrated@active.ident <- factor(testAB.integrated@active.ident,
                                         levels = cluster_lvls)

top5 <- CI.markers %>%
  group_by(cluster) %>%
  top_n(n = 5, wt = avg_log2FC)
top5$cluster <- factor(top5$cluster, levels = cluster_lvls)
top5 <- top5 %>% arrange(cluster)

p3 <- Seurat::DoHeatmap(testAB.integrated,
                        size         = 3,
                        features     = top5$gene,
                        label        = F,
                        group.colors = color_map)
ggsave(filename = "./figures/单细胞群基因的热图.pdf",
       plot = p3, device = 'pdf', width = 40, height = 40, units = 'cm')

top5.1 <- unique(top5$gene)

p4 <- DotPlot(testAB.integrated, features = top5.1, assay = "RNA") +
  scale_color_gradient2(high = "red", mid = "lightgrey", low = "darkblue", midpoint = 0) +
  theme_classic() +
  coord_flip() +
  theme(axis.text.x = element_text(angle = -45))
ggsave(filename = "./figures/单细胞群基因的点图.pdf",
       plot = p4, device = 'pdf', width = 30, height = 40, units = 'cm')

# ============================================================
# 6. 细胞比例变化火山图
# ============================================================
showtext_auto()

make_volcano_comparison <- function(seu,
                                    exp_group,
                                    ctrl_group,
                                    out_prefix = "./figures/细胞比例变化",
                                    width = 7,
                                    height = 6) {
  
  testAB <- subset(seu, subset = Group %in% c(exp_group, ctrl_group))
  
  cat("正在比较：", exp_group, "(实验组) vs", ctrl_group, "(对照组)\n")
  print(table(testAB$Group))
  print(table(testAB$Sample, testAB$Group))
  
  Idents(testAB) <- "clusters"
  
  tb <- as.data.frame(table(Idents(testAB), testAB$Sample, testAB$Group))
  colnames(tb) <- c("cluster", "Sample", "Group", "Freq")
  
  total_per_sample <- tb %>%
    group_by(Sample, Group) %>%
    summarise(Total = sum(Freq), .groups = "drop")
  
  tb <- tb %>%
    left_join(total_per_sample, by = c("Sample", "Group")) %>%
    mutate(Percentage = round(Freq / Total * 100, 3))
  
  df_list <- lapply(unique(tb$cluster), function(cl) {
    x <- tb %>% filter(cluster == cl)
    
    samples_exp  <- unique(x$Sample[x$Group == exp_group])
    samples_ctrl <- unique(x$Sample[x$Group == ctrl_group])
    if (length(samples_exp) == 0 || length(samples_ctrl) == 0) return(NULL)
    
    perc_exp_vec  <- x$Percentage[x$Group == exp_group  & x$Freq > 0]
    perc_ctrl_vec <- x$Percentage[x$Group == ctrl_group & x$Freq > 0]
    
    freq_exp_total  <- sum(x$Freq[x$Group == exp_group])
    total_exp_all   <- sum(x$Total[x$Group == exp_group])
    freq_ctrl_total <- sum(x$Freq[x$Group == ctrl_group])
    total_ctrl_all  <- sum(x$Total[x$Group == ctrl_group])
    
    if (length(perc_exp_vec) > 1 && length(perc_ctrl_vec) > 1) {
      cat("Cluster", cl, ": 使用 t.test (多 Sample)\n")
      tt      <- t.test(perc_exp_vec, perc_ctrl_vec)
      p_val   <- tt$p.value
      diff_val  <- mean(perc_exp_vec) - mean(perc_ctrl_vec)
      mean_exp  <- mean(perc_exp_vec)
      mean_ctrl <- mean(perc_ctrl_vec)
    } else {
      cat("Cluster", cl, ": 使用 prop.test (单/少 Sample)\n")
      if (freq_exp_total == 0 && freq_ctrl_total == 0) return(NULL)
      pt        <- prop.test(c(freq_exp_total, freq_ctrl_total),
                             c(total_exp_all, total_ctrl_all),
                             correct = FALSE)
      p_val     <- pt$p.value
      diff_val  <- (freq_exp_total / total_exp_all) - (freq_ctrl_total / total_ctrl_all)
      mean_exp  <- freq_exp_total / total_exp_all * 100
      mean_ctrl <- freq_ctrl_total / total_ctrl_all * 100
    }
    
    data.frame(
      cluster    = cl,
      pval       = p_val,
      mean_exp   = mean_exp,
      mean_ctrl  = mean_ctrl,
      Difference = diff_val,
      stringsAsFactors = FALSE
    )
  })
  
  df <- do.call(rbind, df_list[!sapply(df_list, is.null)])
  rownames(df) <- df$cluster
  
  df$threshold <- factor(ifelse(df$Difference > 0, "Up", "Down"),
                         levels = c("Up", "Down"))
  
  p <- ggplot(df, aes(x = Difference, y = -log10(pval), color = threshold)) +
    geom_point(size = 2.5) +
    geom_text_repel(
      aes(label = cluster), size = 4,
      segment.color = "black", show.legend = FALSE, max.overlaps = 20
    ) +
    scale_color_manual(values = c("Up" = "#d32f2f", "Down" = "#57C3F3"), name = NULL) +
    geom_vline(xintercept = 0, lty = 3, col = "black", lwd = 0.5) +
    labs(
      title    = paste0(exp_group, " vs ", ctrl_group,
                        " (", exp_group, " - ", ctrl_group, ")"),
      subtitle = "细胞类型比例差异",
      x        = paste0("比例差异 (", exp_group, " - ", ctrl_group, ")"),
      y        = "-log10(p-value)"
    ) +
    theme_bw() +
    theme(
      plot.title           = element_text(hjust = 0.5, size = 14, face = "bold"),
      plot.subtitle        = element_text(hjust = 0.5, size = 11, color = "grey50"),
      plot.title.position  = "plot",
      legend.position      = "right",
      legend.title         = element_blank(),
      legend.text          = element_text(size = 10),
      axis.title           = element_text(size = 12),
      axis.text            = element_text(size = 11)
    )
  
  filename <- paste0(out_prefix, "_", exp_group, "_vs_", ctrl_group, ".pdf")
  ggsave(filename, plot = p, width = width, height = height, dpi = 300)
  message("已保存：", filename)
  invisible(p)
}

# ============================================================
# 7. 执行比较：只做 SLE vs HC
# ============================================================
make_volcano_comparison(
  seu        = testAB.integrated,
  exp_group  = "SLE",
  ctrl_group = "HC",
  out_prefix = "./figures/细胞比例变化"
)

############################做分布图#####################################
Idents(testAB.integrated) <- "Group"
testAB.integrated <- subset(testAB.integrated, idents = "SLE")

# I型干扰素基因（4组合并）
all_gene_features <- c(
  "PARP14", "PLSCR1", "RTP4", "LAP3", "CXCL10", "CXCL11", "HERC6", "IL15", "DDX60", "IRF2",
  "IRF1", "CD74", "GMPR", "TRIM26", "HLA-C", "PSMB8", "PSMB9", "TAP1", "CMTR1", "NCOA7",
  "SAMD9", "SAMD9L", "TMEM140", "PARP12", "NUB1",
  "ELF1", "EPSTI1", "LPAR6", "PSME1", "PSME2", "RNF31", "IRF9", "PSMA3", "IFI27", "B2M",
  "ISG20", "IL4R", "CNP", "DHX58", "IFI35", "TRIM25", "LGALS3BP", "PROCR", "OGFR", "HELZ2",
  "BST2", "MVB12A", "IFI30", "USP18", "MX1",
  "ISG15", "IFI44L", "IFI44", "GBP2", "GBP4", "CSF1", "MOV10", "TXNIP", "ADAR", "SELL",
  "CMPK2", "RSAD2", "EIF2AK2", "PNPT1", "NMI", "IFIH1", "CASP8", "SP110", "CCRL2", "UBA7",
  "CD47", "PARP9",
  "IL7", "RIPK2", "LY6E", "TDRD7", "TRIM14", "IFITM2", "IFITM1", "IFITM3", "IRF7", "TRIM21",
  "TRIM5", "UBE2L6", "BATF2", "CASP1", "IFIT2", "IFIT3", "SLC25A28", "C1S", "STAT2", "TRAFD1",
  "OAS1", "OASL"
)

DefaultAssay(testAB.integrated) <- "RNA"
library(RColorBrewer)
mycolor <- c('lightgrey', '#FFA500')

fp_theme <- theme(
  legend.position = "right",
  panel.border = element_rect(fill = NA, color = "black", linewidth = 1, linetype = "solid"),
  axis.text.y  = element_blank(), axis.ticks.y = element_blank(),
  axis.text.x  = element_blank(), axis.ticks.x = element_blank()
)

ncol_val    <- 6
nrow_val    <- 6
per_page    <- ncol_val * nrow_val          # 36个/张
n_genes     <- length(all_gene_features)   # 94
n_pages     <- ceiling(n_genes / per_page) # 3张

for (i in seq_len(n_pages)) {
  idx_start <- (i - 1) * per_page + 1
  idx_end   <- min(i * per_page, n_genes)
  genes_sub <- all_gene_features[idx_start:idx_end]
  
  # 实际行数（最后一页可能不满6行）
  nrow_actual <- ceiling(length(genes_sub) / ncol_val)
  
  p <- FeaturePlot(testAB.integrated, reduction = "tsne",
                   features = genes_sub,
                   ncol     = ncol_val,
                   raster   = T,
                   cols     = mycolor) &
    fp_theme
  
  ggsave(
    filename = paste0("./figures/I型干扰素基因分布图-", i, ".pdf"),
    plot     = p,
    device   = "pdf",
    width    = ncol_val  * 12,      # 24 cm
    height   = nrow_actual * 12,    # 满页24cm，最后页按实际行数
    units    = "cm"
  )
  
  message("已保存第 ", i, " 张，基因：", idx_start, "~", idx_end)
}


########################做热图#######################################
testAB.integrated <- get(load(file = "./saves/SLE注释后.Rdata"))

library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(pheatmap)
library(RColorBrewer)

# ============================================================
# 1. 提取平均表达值
# ============================================================
# 按 clusters 和 Group 同时做平均（关键：group.by 两个变量）
avg_expr <- AverageExpression(
  testAB.integrated,
  assay    = "RNA",
  group.by = c("clusters", "Group"),  # 生成 "clusters_Group" 列名
  return.seurat = FALSE
)$RNA

# ============================================================
# 2. 提取目标基因，过滤不在数据中的基因
# ============================================================
all_gene_features <- c(
  "PARP14", "PLSCR1", "RTP4", "LAP3", "CXCL10", "CXCL11", "HERC6", "IL15", "DDX60", "IRF2",
  "IRF1", "CD74", "GMPR", "TRIM26", "HLA-C", "PSMB8", "PSMB9", "TAP1", "CMTR1", "NCOA7",
  "SAMD9", "SAMD9L", "TMEM140", "PARP12", "NUB1",
  "ELF1", "EPSTI1", "LPAR6", "PSME1", "PSME2", "RNF31", "IRF9", "PSMA3", "IFI27", "B2M",
  "ISG20", "IL4R", "CNP", "DHX58", "IFI35", "TRIM25", "LGALS3BP", "PROCR", "OGFR", "HELZ2",
  "BST2", "MVB12A", "IFI30", "USP18", "MX1",
  "ISG15", "IFI44L", "IFI44", "GBP2", "GBP4", "CSF1", "MOV10", "TXNIP", "ADAR", "SELL",
  "CMPK2", "RSAD2", "EIF2AK2", "PNPT1", "NMI", "IFIH1", "CASP8", "SP110", "CCRL2", "UBA7",
  "CD47", "PARP9",
  "IL7", "RIPK2", "LY6E", "TDRD7", "TRIM14", "IFITM2", "IFITM1", "IFITM3", "IRF7", "TRIM21",
  "TRIM5", "UBE2L6", "BATF2", "CASP1", "IFIT2", "IFIT3", "SLC25A28", "C1S", "STAT2", "TRAFD1",
  "OAS1", "OASL"
)

genes_use <- all_gene_features[all_gene_features %in% rownames(avg_expr)]
mat <- avg_expr[genes_use, ]

# ============================================================
# 3. Z-score 标准化（按基因行标准化，与参考图一致）
# ============================================================
mat_scaled <- t(scale(t(mat)))
mat_scaled[is.nan(mat_scaled)] <- 0
mat_scaled <- pmin(pmax(mat_scaled, -6), 6)  # 截断至 [-6, 6]，与参考图色阶一致

# ============================================================
# 4. 整理列顺序：按细胞类型排列，同一细胞类型的 HC/SLE 相邻
# ============================================================
col_df <- data.frame(col_name = colnames(mat_scaled)) %>%
  mutate(
    # AverageExpression 生成的列名格式为 "clusters_Group"
    # 用最后一个 "_" 分割
    Group   = sub(".*_", "", col_name),
    Cell    = sub("_[^_]+$", "", col_name)
  ) %>%
  arrange(Cell, Group)

mat_scaled <- mat_scaled[, col_df$col_name]

# ============================================================
# 5. 构建顶部 annotation（Group 颜色条）
# ============================================================
annotation_col <- data.frame(
  Group = col_df$Group,
  row.names = col_df$col_name
)

# Group 颜色：参考图为红（SLE/pSS）和金黄（HC）
group_levels <- unique(col_df$Group)
group_colors <- setNames(
  c("#C0392B", "#D4AC0D")[seq_along(group_levels)],  # 红 / 金黄，按实际 Group 名调整
  group_levels
)
annotation_colors <- list(Group = group_colors)

# ============================================================
# 6. 基因分组间隔（灰色横条，对应4组基因）
# ============================================================
gene_group_sizes <- c(
  length(intersect(c("PARP14","PLSCR1","RTP4","LAP3","CXCL10","CXCL11","HERC6","IL15","DDX60","IRF2",
                     "IRF1","CD74","GMPR","TRIM26","HLA-C","PSMB8","PSMB9","TAP1","CMTR1","NCOA7",
                     "SAMD9","SAMD9L","TMEM140","PARP12","NUB1"), genes_use)),
  length(intersect(c("ELF1","EPSTI1","LPAR6","PSME1","PSME2","RNF31","IRF9","PSMA3","IFI27","B2M",
                     "ISG20","IL4R","CNP","DHX58","IFI35","TRIM25","LGALS3BP","PROCR","OGFR","HELZ2",
                     "BST2","MVB12A","IFI30","USP18","MX1"), genes_use)),
  length(intersect(c("ISG15","IFI44L","IFI44","GBP2","GBP4","CSF1","MOV10","TXNIP","ADAR","SELL",
                     "CMPK2","RSAD2","EIF2AK2","PNPT1","NMI","IFIH1","CASP8","SP110","CCRL2","UBA7",
                     "CD47","PARP9"), genes_use)),
  length(intersect(c("IL7","RIPK2","LY6E","TDRD7","TRIM14","IFITM2","IFITM1","IFITM3","IRF7","TRIM21",
                     "TRIM5","UBE2L6","BATF2","CASP1","IFIT2","IFIT3","SLC25A28","C1S","STAT2","TRAFD1",
                     "OAS1","OASL"), genes_use))
)
# gaps_row 是每组结束的累计行号
gaps_row <- cumsum(gene_group_sizes[-length(gene_group_sizes)])

# gaps_col：每个细胞类型结束后插入间隔
cell_counts <- table(col_df$Cell)[unique(col_df$Cell)]
gaps_col <- cumsum(cell_counts[-length(cell_counts)])

# ============================================================
# 7. 绘制热图并保存
# ============================================================
n_cols  <- ncol(mat_scaled)
n_genes <- nrow(mat_scaled)

pdf("./figures/I型干扰素基因热图.pdf",
    width  = max(14, n_cols * 0.35),   # 每列约0.35英寸
    height = max(10, n_genes * 0.18))  # 每行约0.18英寸

pheatmap(
  mat_scaled,
  color            = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
  breaks           = seq(-6, 6, length.out = 101),
  cluster_rows     = FALSE,   # 保持基因分组顺序
  cluster_cols     = FALSE,   # 保持细胞×Group顺序
  annotation_col   = annotation_col,
  annotation_colors = annotation_colors,
  gaps_row         = gaps_row,
  gaps_col         = gaps_col,
  show_colnames    = TRUE,
  show_rownames    = TRUE,
  fontsize_row     = 7,
  fontsize_col     = 7,
  angle_col        = 90,
  border_color     = NA,
  main             = "Type I Interferon Genes — Average Expression Across Cell Types (Z-score)"
)

dev.off()

message("热图已保存至 ./figures/I型干扰素基因热图.pdf")


# ============================================================
# 热图：SLE易感基因 × 细胞类型 × Group
# ============================================================
# 1. SLE易感基因列表（去重）
sle_genes <- unique(c(
  "HLA-DRB1","HLA-DQA1","HLA-DQB1","HLA-DR2","HLA-DR3","IRF5","IRF7","STAT4","TYK2","IFIH1",
  "BLK","BANK1","CD247","PTPN22","TNFSF4","TNFRSF4","TNFAIP3","TNIP1","NFKB1","REL",
  "ITGAM","FCGR2A","FCGR3B","PXK","KIAA1542","ETS1","IKZF1","RASGRP3","CSK","UBE2L3",
  "WDFY4","DNASE1L3","SDF4","RERE","IFNLR1","MTF1","IL12RB2","CD58","ETV3","FCRL5",
  "FCGR2C","FCGR2B","PRDX6","RABGAP1L","NCF2","EDEM3","RGS1","PTPRC","RNPEP","IKBKE",
  "RASSF5","IL10","TARBP1","SMYD3","ID2","LBH","SPRED2","DGUOK","BCL2L11","MCM6",
  "ARHGAP15","NEMP2","PLCL1","CTLA4","IKZF2","MIR5702","CD80","IL12A","LPP","DGKQ",
  "FAM193A","GPR78","GPX3","IL12B"
))

# 2. 提取平均表达值（复用之前的 avg_expr；若未运行请先执行前面的 AverageExpression）
genes_use2 <- sle_genes[sle_genes %in% rownames(avg_expr)]
cat("找到基因：", length(genes_use2), "/", length(sle_genes), "\n")
cat("未找到：", setdiff(sle_genes, rownames(avg_expr)), "\n")

mat2 <- avg_expr[genes_use2, ]

# 3. Z-score 标准化，截断至 [-6, 6]
mat_scaled2 <- t(scale(t(mat2)))
mat_scaled2[is.nan(mat_scaled2)] <- 0
mat_scaled2 <- pmin(pmax(mat_scaled2, -6), 6)

# 4. 列顺序（复用 col_df；若列顺序已整理直接使用）
mat_scaled2 <- mat_scaled2[, col_df$col_name]

# 5. 动态计算图片尺寸
n_cols2   <- ncol(mat_scaled2)
n_genes2  <- nrow(mat_scaled2)

col_width  <- 0.30
row_height <- 0.16
extra_w    <- 3.5
extra_h    <- 5.5

fig_width2  <- n_cols2  * col_width  + extra_w
fig_height2 <- n_genes2 * row_height + extra_h

# 6. 绘图保存
pdf("./figures/SLE易感基因热图.pdf",
    width  = fig_width2,
    height = fig_height2)

pheatmap(
  mat_scaled2,
  color             = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
  breaks            = seq(-6, 6, length.out = 101),
  cluster_rows      = FALSE,
  cluster_cols      = FALSE,
  annotation_col    = annotation_col,        # 复用之前的 Group annotation
  annotation_colors = annotation_colors,     # 复用之前的颜色设置
  gaps_col          = gaps_col,              # 复用之前的细胞类型间隔
  show_colnames     = TRUE,
  show_rownames     = TRUE,
  fontsize_row      = 8,
  fontsize_col      = 8,
  angle_col         = 90,
  border_color      = NA,
  main              = "SLE Susceptibility Genes — Average Expression by Cell Type (Z-score)"
)

dev.off()
message("热图已保存至 ./figures/SLE易感基因热图.pdf")

#######################做差异分析和富集图################################################
setwd("C:/GEOANALYSIS/SLE")

# ====================== 0. KEGG 本地数据加载 ======================
kegg_rds_path  <- "./saves/kegg_hsa_local.rds"
kegg_link_path <- "./saves/kegg_link.tsv"
kegg_name_path <- "./saves/kegg_name.tsv"
dir.create("./saves", showWarnings = FALSE, recursive = TRUE)

if (file.exists(kegg_rds_path)) {
  message(">>> 检测到 KEGG RDS 缓存，直接读取：", kegg_rds_path)
  kegg_data <- readRDS(kegg_rds_path)
} else if (file.exists(kegg_link_path) && file.exists(kegg_name_path)) {
  message(">>> 未找到 RDS 缓存，正在从 TSV 文件构建 KEGG 数据...")
  kegg_link <- read.table(kegg_link_path, sep = "\t", quote = "",
                          comment.char = "", fill = TRUE, header = FALSE,
                          stringsAsFactors = FALSE)
  kegg_name <- read.table(kegg_name_path, sep = "\t", quote = "",
                          comment.char = "", fill = TRUE, header = FALSE,
                          stringsAsFactors = FALSE)
  colnames(kegg_link) <- c("KEGG_PATHWAY", "ENTREZID")
  colnames(kegg_name) <- c("KEGG_PATHWAY", "Description")
  kegg_link$KEGG_PATHWAY <- gsub("path:", "", kegg_link$KEGG_PATHWAY)
  kegg_link$ENTREZID     <- gsub("hsa:",  "", kegg_link$ENTREZID)
  kegg_name$KEGG_PATHWAY <- gsub("path:", "", kegg_name$KEGG_PATHWAY)
  kegg_data <- list(
    KEGGPATHID2EXTID = kegg_link[, c("KEGG_PATHWAY", "ENTREZID")],
    KEGGPATHID2NAME  = kegg_name[, c("KEGG_PATHWAY", "Description")]
  )
  saveRDS(kegg_data, kegg_rds_path)
  message(">>> KEGG RDS 已保存：", kegg_rds_path)
} else {
  stop(
    "\n>>> 错误：未找到任何 KEGG 本地数据！\n",
    "    请将以下两个文件放入 ./saves/ 目录后重新运行：\n",
    "      kegg_link.tsv  来源：https://rest.kegg.jp/link/hsa/pathway\n",
    "      kegg_name.tsv  来源：https://rest.kegg.jp/list/pathway/hsa\n"
  )
}
kegg_term2gene <- kegg_data$KEGGPATHID2EXTID
kegg_term2name <- kegg_data$KEGGPATHID2NAME
message(">>> KEGG 数据加载完成，共 ", nrow(kegg_term2name), " 条 pathway")

# ====================== 1. DEG analysis ======================
testAB.integrated <- get(load(file = "./saves/SLE注释后.Rdata"))
testAB.integrated <- JoinLayers(testAB.integrated)

comparisons <- list(
  list(ident1 = "SLE", ident2 = "HC", label = "SLEvsHC")
)

# ====== 2.4.1 Raw DEG output ======
for (comp in comparisons) {
  
  output_dir_raw <- "./output/DEG analysis/Raw"
  dir.create(output_dir_raw, showWarnings = FALSE, recursive = TRUE)
  
  cell_types <- unique(testAB.integrated@meta.data$clusters)
  
  for (cell_type in cell_types) {
    subset_cells <- subset(testAB.integrated, clusters == cell_type)
    Idents(subset_cells) <- "Group"
    
    diff_genes <- FindMarkers(
      subset_cells,
      ident.1 = comp$ident1,
      ident.2 = comp$ident2,
      assay = "RNA",
      slot = "counts",
      only.pos = FALSE,
      min.pct = 0,
      logfc.threshold = 0
    )
    
    output_filename <- file.path(output_dir_raw,
                                 paste0("差异基因_", cell_type, "_", comp$label, ".csv"))
    write.csv(diff_genes, file = output_filename)
  }
  
  Idents(testAB.integrated) <- "Group"
  diff_genes_all <- FindMarkers(
    testAB.integrated,
    ident.1 = comp$ident1,
    ident.2 = comp$ident2,
    assay = "RNA",
    slot = "counts",
    only.pos = FALSE,
    min.pct = 0,
    logfc.threshold = 0
  )
  write.csv(diff_genes_all,
            file = file.path(output_dir_raw, paste0("All_cell_", comp$label, ".csv")))
}

# ====== 2.4.2 Filtered DEG output + 合并为 Excel ======
for (comp in comparisons) {
  
  output_dir_filtered <- "./output/DEG analysis/filtered"
  dir.create(output_dir_filtered, showWarnings = FALSE, recursive = TRUE)
  
  cell_types <- unique(testAB.integrated@meta.data$clusters)
  
  for (cell_type in cell_types) {
    subset_cells <- subset(testAB.integrated, clusters == cell_type)
    Idents(subset_cells) <- "Group"
    
    diff_genes <- FindMarkers(
      subset_cells,
      ident.1 = comp$ident1,
      ident.2 = comp$ident2,
      assay = "RNA",
      slot = "counts",
      only.pos = FALSE,
      min.pct = 0,
      logfc.threshold = 0
    )
    
    diff_genes_filtered <- diff_genes[diff_genes$avg_log2FC != 0 & diff_genes$p_val_adj < 0.05, ]
    write.csv(diff_genes_filtered,
              file = file.path(output_dir_filtered, paste0(cell_type, ".csv")))
  }
  
  Idents(testAB.integrated) <- "Group"
  diff_genes_all <- FindMarkers(
    testAB.integrated,
    ident.1 = comp$ident1,
    ident.2 = comp$ident2,
    assay = "RNA",
    slot = "counts",
    only.pos = FALSE,
    min.pct = 0,
    logfc.threshold = 0
  )
  diff_genes_all_filtered <- diff_genes_all[
    diff_genes_all$avg_log2FC != 0 & diff_genes_all$p_val_adj < 0.05, ]
  write.csv(diff_genes_all_filtered,
            file = file.path(output_dir_filtered, "All_cell.csv"))
  
  csv_files <- list.files(output_dir_filtered, pattern = "\\.csv$", full.names = TRUE)
  output_excel <- file.path(output_dir_filtered,
                            paste0("差异基因汇总_", comp$label, ".xlsx"))
  
  wb <- createWorkbook()
  modifyBaseFont(wb, fontName = "Times New Roman", fontSize = 11)  # ← [可调] Excel 基础字体大小
  for (csv_file in csv_files) {
    sheet_name <- substr(tools::file_path_sans_ext(basename(csv_file)), 1, 31)
    df <- read.csv(csv_file)
    addWorksheet(wb, sheet_name)
    writeData(wb, sheet = sheet_name, df)
  }
  saveWorkbook(wb, output_excel, overwrite = TRUE)
  cat("✅ 差异基因汇总Excel已生成：", output_excel, "\n")
}

# ====== 2.4.3 绘制火山图 ======
for (comp in comparisons) {
  
  input_dir       <- "./output/DEG analysis/Raw"
  output_dir_vol  <- "./figures/VolcanoPlots"
  dir.create(output_dir_vol, showWarnings = FALSE, recursive = TRUE)
  
  file_list <- dir_ls(input_dir, glob = "*.csv")
  if (length(file_list) == 0) {
    warning(paste("没有找到 CSV 文件，跳过：", comp$label)); next
  }
  
  for (file_path in file_list) {
    deg_data <- read.csv(file_path, row.names = 1)
    if (!all(c("avg_log2FC", "p_val_adj") %in% colnames(deg_data))) next
    
    deg_data <- deg_data %>%
      mutate(Significance = case_when(
        p_val_adj < 0.05 & avg_log2FC > 0 ~ "Up-regulated",
        p_val_adj < 0.05 & avg_log2FC < 0 ~ "Down-regulated",
        TRUE ~ "Not significant"
      ))
    
    top_up    <- deg_data %>% filter(Significance == "Up-regulated") %>%
      arrange(desc(avg_log2FC)) %>% head(10)
    top_down  <- deg_data %>% filter(Significance == "Down-regulated") %>%
      arrange(avg_log2FC) %>% head(10)
    top_genes <- bind_rows(top_up, top_down)
    
    plot_title <- paste0(gsub(".csv", "", basename(file_path)), " (", comp$label, ")")
    
    p <- ggplot(deg_data, aes(x = avg_log2FC, y = -log10(p_val_adj), color = Significance)) +
      geom_point(alpha = 0.6) +
      scale_color_manual(values = c("Up-regulated"    = "#B2182B",
                                    "Down-regulated"  = "#337AB7",
                                    "Not significant" = "lightgrey")) +
      geom_vline(xintercept = 0,         linetype = "dashed") +
      geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
      labs(x = "Log2FC", y = "-log10(P Value)", title = plot_title) +
      theme_minimal() +
      theme(
        legend.position  = "right",
        panel.background = element_rect(fill = "white", color = NA),
        plot.background  = element_rect(fill = "white", color = NA),
        panel.border     = element_rect(color = "black", fill = NA, size = 1)
      ) +
      geom_text_repel(data = top_genes,
                      aes(label = rownames(top_genes)),
                      size = 3,              # ← [可调] 火山图基因标签字体大小
                      show.legend = FALSE, max.overlaps = Inf)
    
    output_file <- file.path(output_dir_vol,
                             paste0(gsub(".csv", "", basename(file_path)), "_volcano.png"))
    ggsave(output_file, plot = p,
           width  = 6,    # ← [可调] 火山图宽度（英寸）
           height = 4.5,  # ← [可调] 火山图高度（英寸）
           dpi = 300, bg = "white")
    cat("✅ 火山图已保存：", output_file, "\n")
  }
}

# ====================== 2. 富集分析 ======================

perform_enrichment <- function(gene_list, species_db = "org.Hs.eg.db") {
  
  gene_entrez <- bitr(gene_list, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = species_db)
  gene_entrez <- unique(gene_entrez$ENTREZID)
  if (length(gene_entrez) == 0) return(NULL)
  
  go_res <- enrichGO(gene          = gene_entrez,
                     OrgDb         = species_db,
                     keyType       = "ENTREZID",
                     ont           = "ALL",
                     pAdjustMethod = "BH",
                     pvalueCutoff  = 1,
                     qvalueCutoff  = 1)
  
  kegg_res <- enricher(gene          = gene_entrez,
                       TERM2GENE     = kegg_term2gene,
                       TERM2NAME     = kegg_term2name,
                       pAdjustMethod = "BH",
                       pvalueCutoff  = 1,
                       qvalueCutoff  = 1)
  
  reactome_res <- enrichPathway(gene          = gene_entrez,
                                organism      = "human",
                                pAdjustMethod = "BH",
                                pvalueCutoff  = 1,
                                qvalueCutoff  = 1,
                                readable      = TRUE)
  
  entrez_to_symbol <- bitr(gene_entrez, fromType = "ENTREZID",
                           toType = "SYMBOL", OrgDb = species_db)
  
  add_gene_symbols <- function(enrich_result, already_readable = FALSE) {
    if (is.null(enrich_result) || nrow(enrich_result@result) == 0) return(NULL)
    enrich_df <- as.data.frame(enrich_result)
    
    if (!already_readable) {
      enrich_df$geneSymbol <- sapply(strsplit(enrich_df$geneID, "/"), function(ids) {
        symbols <- entrez_to_symbol$SYMBOL[match(ids, entrez_to_symbol$ENTREZID)]
        paste(symbols, collapse = "/")
      })
    } else {
      enrich_df$geneSymbol <- enrich_df$geneID
    }
    
    if ("GeneRatio" %in% colnames(enrich_df) & "BgRatio" %in% colnames(enrich_df)) {
      enrich_df$fold_enrichment <- sapply(seq_len(nrow(enrich_df)), function(i) {
        gr <- as.numeric(unlist(strsplit(enrich_df$GeneRatio[i], "/")))
        br <- as.numeric(unlist(strsplit(enrich_df$BgRatio[i],  "/")))
        if (length(gr) == 2 & length(br) == 2 & br[2] != 0 & br[1] != 0)
          (gr[1] / gr[2]) / (br[1] / br[2]) else NA
      })
    } else {
      enrich_df$fold_enrichment <- NA
    }
    
    enrich_df$filtered <- ifelse(!is.na(enrich_df$p.adjust) & enrich_df$p.adjust < 0.05,
                                 "Filtered", "Not_Filtered")
    return(enrich_df)
  }
  
  list(
    GO       = add_gene_symbols(go_res,       already_readable = FALSE),
    KEGG     = add_gene_symbols(kegg_res,     already_readable = FALSE),
    REACTOME = add_gene_symbols(reactome_res, already_readable = TRUE)
  )
}

for (comp in comparisons) {
  
  deg_dir    <- "./output/DEG analysis/filtered"
  output_dir <- "./output/DEG analysis/Enrichment_results"
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  
  csv_files <- list.files(deg_dir, pattern = "\\.csv$", full.names = TRUE)
  
  for (csv_file in csv_files) {
    file_name    <- tools::file_path_sans_ext(basename(csv_file))
    output_excel <- file.path(output_dir, paste0(file_name, ".xlsx"))
    
    deg_data <- read.csv(csv_file, row.names = 1)
    if (nrow(deg_data) == 0) next
    
    gene_all  <- rownames(deg_data)
    gene_up   <- rownames(deg_data[deg_data$avg_log2FC > 0, ])
    gene_down <- rownames(deg_data[deg_data$avg_log2FC < 0, ])
    
    enrichment_all  <- perform_enrichment(gene_all)
    enrichment_up   <- perform_enrichment(gene_up)
    enrichment_down <- perform_enrichment(gene_down)
    
    wb <- createWorkbook()
    modifyBaseFont(wb, fontName = "Times New Roman", fontSize = 11)  # ← [可调] Excel 基础字体大小
    
    write_sheet <- function(wb, sheet_name, data) {
      if (!is.null(data)) {
        addWorksheet(wb, sheet_name)
        writeData(wb, sheet = sheet_name, data)
      }
    }
    
    if (!is.null(enrichment_all))  {
      write_sheet(wb, "GO_ALL",       enrichment_all$GO)
      write_sheet(wb, "KEGG_ALL",     enrichment_all$KEGG)
      write_sheet(wb, "REACTOME_ALL", enrichment_all$REACTOME)
    }
    if (!is.null(enrichment_up))   {
      write_sheet(wb, "GO_UP",        enrichment_up$GO)
      write_sheet(wb, "KEGG_UP",      enrichment_up$KEGG)
      write_sheet(wb, "REACTOME_UP",  enrichment_up$REACTOME)
    }
    if (!is.null(enrichment_down)) {
      write_sheet(wb, "GO_DOWN",      enrichment_down$GO)
      write_sheet(wb, "KEGG_DOWN",    enrichment_down$KEGG)
      write_sheet(wb, "REACTOME_DOWN",enrichment_down$REACTOME)
    }
    
    saveWorkbook(wb, output_excel, overwrite = TRUE)
    cat("✅ 富集分析完成：", file_name, "\n")
  }
}

# ====================== 3. 气泡图 ======================
color_palette <- scale_color_gradient(low = "#337AB7", high = "#B2182B")

filter_terms <- function(df) {
  if (is.null(df) || nrow(df) == 0) return(data.frame())
  df %>% arrange(p.adjust) %>% head(25) %>%
    mutate(neg_log10_padj = -log10(p.adjust)) %>%
    arrange(desc(neg_log10_padj))
}

plot_bubble <- function(data, title, output_path) {
  if (is.null(data) || nrow(data) == 0) return()
  data$Description <- str_wrap(data$Description, width = 50)  # ← [可调] 气泡图 Y 轴标签换行宽度（字符数）
  p <- ggplot(data, aes(x = fold_enrichment,
                        y = reorder(Description, neg_log10_padj),
                        size = Count, color = neg_log10_padj)) +
    geom_point(alpha = 0.8) +
    scale_size(range = c(1, 7)) +     # ← [可调] 气泡大小范围（最小值, 最大值）
    color_palette +
    theme_minimal(base_size = 14) +   # ← [可调] 气泡图整体基础字体大小
    labs(title = title, x = "Fold Enrichment", y = "Description",
         color = "-log10(p.adjust)", size = "Gene Count") +
    theme(
      panel.background = element_rect(fill = "white", color = "black", size = 1.5),
      panel.border     = element_rect(color = "black", fill = NA, size = 1.5),
      panel.grid.major = element_line(color = "gray90", size = 0.3),
      axis.text.y      = element_text(size = 9, hjust = 1, color = "black"),  # ← [可调] 气泡图 Y 轴文字大小
      plot.background  = element_rect(fill = "white", color = NA)
    )
  ggsave(output_path, p,
         width  = 9,   # ← [可调] 气泡图宽度（英寸）
         height = 10,   # ← [可调] 气泡图高度（英寸）
         dpi = 300, bg = "white")
  cat("✅ 气泡图已保存：", output_path, "\n")
}

for (comp in comparisons) {
  
  enrichment_dir     <- "./output/DEG analysis/Enrichment_results"
  output_figures_dir <- "./figures/BubblePlots"
  dir.create(output_figures_dir, showWarnings = FALSE, recursive = TRUE)
  
  xlsx_files <- list.files(enrichment_dir, pattern = "^[^~$].*\\.xlsx$", full.names = TRUE)
  
  for (file in xlsx_files) {
    file_name     <- tools::file_path_sans_ext(basename(file))
    sheets        <- getSheetNames(file)
    go_data       <- if ("GO_ALL"       %in% sheets) read_excel(file, sheet = "GO_ALL")       else NULL
    kegg_data_xl  <- if ("KEGG_ALL"     %in% sheets) read_excel(file, sheet = "KEGG_ALL")     else NULL
    reactome_data <- if ("REACTOME_ALL" %in% sheets) read_excel(file, sheet = "REACTOME_ALL") else NULL
    
    bp_data            <- if (!is.null(go_data))       filter_terms(go_data %>% filter(ONTOLOGY == "BP")) else data.frame()
    cc_data            <- if (!is.null(go_data))       filter_terms(go_data %>% filter(ONTOLOGY == "CC")) else data.frame()
    mf_data            <- if (!is.null(go_data))       filter_terms(go_data %>% filter(ONTOLOGY == "MF")) else data.frame()
    pathway_data       <- if (!is.null(kegg_data_xl))  filter_terms(kegg_data_xl)                         else data.frame()
    reactome_plot_data <- if (!is.null(reactome_data)) filter_terms(reactome_data)                        else data.frame()
    
    plot_bubble(bp_data,            paste(file_name, "- GO BP"),            file.path(output_figures_dir, paste0(file_name, "_BP.png")))
    plot_bubble(cc_data,            paste(file_name, "- GO CC"),            file.path(output_figures_dir, paste0(file_name, "_CC.png")))
    plot_bubble(mf_data,            paste(file_name, "- GO MF"),            file.path(output_figures_dir, paste0(file_name, "_MF.png")))
    plot_bubble(pathway_data,       paste(file_name, "- KEGG Pathway"),     file.path(output_figures_dir, paste0(file_name, "_KEGG.png")))
    plot_bubble(reactome_plot_data, paste(file_name, "- REACTOME Pathway"), file.path(output_figures_dir, paste0(file_name, "_REACTOME.png")))
  }
}

cat("🎉 全部完成！\nDEG、富集分析、火山图、气泡图均已生成。\n")

# ==================== 4. FeaturePlot ====================
mycolor <- c('lightgrey', '#DD6E57')

comparisons <- list(
  list(label     = "SLEvsHC",
       deg_label = "SLEvsHC",
       groups    = c("HC", "SLE"))
)

border_theme <- theme(
  panel.border  = element_rect(fill = NA, color = "black", size = 1, linetype = "solid"),
  axis.text.y   = element_blank(), axis.ticks.y = element_blank(),
  axis.text.x   = element_blank(), axis.ticks.x = element_blank(),
  legend.position = "right"
)

for (comp in comparisons) {
  
  deg_dir    <- "./output/DEG analysis/filtered"
  output_dir <- "./figures/clustersfeature"
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  
  clusters <- unique(testAB.integrated$clusters)
  
  for (cluster in clusters) {
    
    deg_file <- file.path(deg_dir, paste0(cluster, ".csv"))
    if (!file.exists(deg_file)) {
      message("⚠️ 文件不存在，跳过: ", deg_file); next
    }
    
    deg_data <- read.csv(deg_file, row.names = 1)
    if (nrow(deg_data) == 0) {
      message("⚠️ ", cluster, " 的差异基因文件为空，跳过"); next
    }
    
    top_up_genes <- rownames(deg_data %>%
                               filter(avg_log2FC > 0.5) %>%
                               arrange(p_val_adj) %>% head(2))
    top_down_genes <- rownames(deg_data %>%
                                 filter(avg_log2FC < -0.5) %>%
                                 arrange(p_val_adj) %>% head(2))
    
    selected_genes <- c(top_up_genes, top_down_genes)
    selected_genes <- selected_genes[selected_genes %in% rownames(testAB.integrated)]
    
    if (length(selected_genes) == 0) {
      message("⚠️ 跳过 ", cluster, "：没有符合 |log2FC| > 0.5 的基因"); next
    }
    
    cluster_subset <- subset(testAB.integrated,
                             clusters == cluster & Group %in% comp$groups)
    present_groups <- unique(cluster_subset$Group)
    if (length(present_groups) < 2) {
      message("⚠️ 跳过 ", cluster, "：Group 数量不足，仅有: ",
              paste(present_groups, collapse = ", ")); next
    }
    
    n_genes    <- length(selected_genes)
    fig_height <- max(10, n_genes * 7)  # ← [可调] FeaturePlot 高度（cm），每个基因约 7 cm，最小 10 cm
    fig_width  <- 2 * 8.5               # ← [可调] FeaturePlot 宽度（cm），每列 8.5 cm，共 2 列（split.by = "Group"）
    
    p_tsne <- FeaturePlot(cluster_subset, reduction = "tsne",
                          features = selected_genes, split.by = "Group",
                          raster = FALSE, cols = mycolor) & border_theme
    ggsave(file.path(output_dir, paste0(cluster, "_tSNE_FeaturePlot.pdf")),
           plot = p_tsne, device = 'pdf',
           width  = fig_width,   # ← [可调] 见上方 fig_width 定义
           height = fig_height,  # ← [可调] 见上方 fig_height 定义
           units = 'cm')
    
    p_umap <- FeaturePlot(cluster_subset, reduction = "umap",
                          features = selected_genes, split.by = "Group",
                          raster = FALSE, cols = mycolor) & border_theme
    ggsave(file.path(output_dir, paste0(cluster, "_UMAP_FeaturePlot.pdf")),
           plot = p_umap, device = 'pdf',
           width  = fig_width,   # ← [可调] 见上方 fig_width 定义
           height = fig_height,  # ← [可调] 见上方 fig_height 定义
           units = 'cm')
    
    message("✅ 已完成: ", comp$label, " - ", cluster, "（", n_genes, " 个基因）")
  }
}
message("🎉 所有 FeaturePlot 绘制完成！")



##############cellchat################################
setwd("C:/GEOANALYSIS/SLE")

library(CellChat)
library(ggplot2)
library(ggalluvial)
library(svglite)
library(Seurat)
library(NMF)

options(stringsAsFactors = FALSE)
future::plan("multisession", workers = 10)
options(future.globals.maxSize = 10000*1024^2)

# ================== 路径管理 ==================
dir.create("./output",               showWarnings = FALSE, recursive = TRUE)
dir.create("./saves",                showWarnings = FALSE, recursive = TRUE)
dir.create("./output/cellchat",      showWarnings = FALSE, recursive = TRUE)  # ← 统一输出目录
dir.create("./output/cellchat/SLE_pathway_circle_plots", showWarnings = FALSE, recursive = TRUE)
dir.create("./output/cellchat/SLE_bubble_plots",         showWarnings = FALSE, recursive = TRUE)

# 读取分析后数据
testAB.integrated <- get(load(file = "./saves/SLE注释后.Rdata"))
testAB.integrated[["RNA"]] <- as(object = testAB.integrated[["RNA"]], Class = "Assay")

# ================== 提取 SLE 组 ==================
Idents(testAB.integrated) <- "Group"
testAB.integrated <- subset(testAB.integrated, idents = "SLE")

# 提出需要的数据
data.input <- testAB.integrated@assays$RNA@data
identity <- data.frame(group = testAB.integrated$clusters,
                       row.names = names(testAB.integrated$clusters))
unique(identity$group)

# 创建 CellChat 对象
cellchat <- createCellChat(object = data.input)
cellchat <- addMeta(cellchat, meta = identity, meta.name = "labels")
cellchat <- setIdent(cellchat, ident.use = "labels")
groupSize <- as.numeric(table(cellchat@idents))

# 加载 CellChatDB 数据库
CellChatDB <- CellChatDB.human
cellchat@DB <- CellChatDB

# 预处理
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- projectData(cellchat, PPI.human)

# 推断细胞通讯网络
cellchat <- computeCommunProb(cellchat, population.size = FALSE)
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

# 输出通讯表格 → 保存到 ./output/cellchat
df.net     <- subsetCommunication(cellchat)
df.pathway <- subsetCommunication(cellchat, slot.name = "netP")
write.csv(df.net,     "./output/cellchat/SLE_细胞间相互作用.csv",           quote = FALSE, row.names = FALSE)
write.csv(df.pathway, "./output/cellchat/SLE_细胞间相互作用_以通路为特征.csv", quote = FALSE, row.names = FALSE)

# 中心性分析与 communication pattern
cellchat <- netAnalysis_computeCentrality(cellchat)
selectK(cellchat, pattern = "outgoing")
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "outgoing", k = 4)

# ================== 批量绘图 ==================

# 1. 整体 interaction 圈图
pdf("./output/cellchat/SLE_interaction_number.pdf",
    width  = 10,  # ← [可调] 圈图宽度（英寸）
    height = 8)   # ← [可调] 圈图高度（英寸）
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T,
                 label.edge = FALSE, title.name = "Number of interactions")
dev.off()

pdf("./output/cellchat/SLE_interaction_strength.pdf",
    width  = 10,  # ← [可调] 圈图宽度（英寸）
    height = 8)   # ← [可调] 圈图高度（英寸）
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = T,
                 label.edge = FALSE, title.name = "Interaction weights/strength")
dev.off()

# 2. 每个 sender 的单独 contribution network
pdf("./output/cellchat/SLE_sender_contribution_networks.pdf",
    width  = 20,  # ← [可调] 拼图总宽度（英寸）
    height = 16)  # ← [可调] 拼图总高度（英寸）
par(mfrow = c(4, 5), xpd = TRUE)  # ← [可调] 子图排列行列数 c(行, 列)
mat <- cellchat@net$weight
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T,
                   edge.weight.max = max(mat), title.name = rownames(mat)[i])
}
dev.off()

# ================== 批量生成 Bubble Plots ==================
dir.create("./output/cellchat/SLE_bubble_plots", showWarnings = FALSE, recursive = TRUE)

celltypes <- levels(cellchat@idents)
cat("检测到", length(celltypes), "种细胞类型：", paste(celltypes, collapse = ", "), "\n")

for (src in celltypes) {
  safe_name <- gsub("[^A-Za-z0-9_]", "_", src)
  filename  <- paste0("./output/cellchat/SLE_bubble_plots/bubble_outgoing_from_", safe_name, ".pdf")
  
  pdf(filename,
      width  = 10,  # ← [可调] Bubble Plot 宽度（英寸）
      height = 10)  # ← [可调] Bubble Plot 高度（英寸）
  
  p <- netVisual_bubble(cellchat,
                        sources.use    = src,
                        targets.use    = celltypes,
                        remove.isolate = FALSE,
                        sort.by.target = TRUE) +
    ggtitle(paste("Outgoing signals from", src)) +
    scale_y_discrete(expand = c(0.015, 0)) +
    theme(
      axis.text.x = element_text(angle = 45,
                                 hjust = 1,
                                 vjust = 1,
                                 size  = 8.5),   # ← [可调] Bubble Plot X 轴文字大小
      axis.text.y = element_text(size = 9),       # ← [可调] Bubble Plot Y 轴文字大小
      plot.margin = margin(t = 12, r = 8, b = 3, l = 8, unit = "pt")
      #                    ↑ [可调] 上边距  右边距  下边距  左边距（pt）
    )
  
  print(p)
  dev.off()
  
  cat("✅ 已保存 Outgoing:", filename, "\n")
}

message("🎉 所有 Bubble Plots 已生成！")

# ================== 数据集保存 ==================
saveRDS(cellchat, file = "./saves/cellchat_SLE.rds")

cat("✅ SLE 组细胞通讯分析完成！\n")
cat("   • 所有生成的数据（CSV、PDF）已保存到 ./output/cellchat 文件夹\n")
cat("   • CellChat 数据集已保存到 ./saves/cellchat_SLE.rds\n")
