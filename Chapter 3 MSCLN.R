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
setwd("C:/GEOANALYSIS/MSCLN")
# Get the current working directory
work_dir <- getwd()
# Define the name of the folder to be created
folders <- c("saves", "data", "figures", "output")
# Create each folder directly
for (folder in folders) {
  dir.create(file.path(work_dir, folder), recursive = TRUE)
  cat(paste("Created folder:", folder, "\n"))
}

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
ggsave(filename = "./figures/QC Plot2.pdf", plot = p2, device = 'pdf', width = 60, height = 15, units = 'cm')
ggsave(filename = "./figures/QC Plot3.pdf", plot = p3, device = 'pdf', width = 65, height = 15, units = 'cm')
#批量过滤细胞
scRNAlist <- lapply(X = scRNAlist, FUN = function(x){
  x <- subset(x, 
              subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & 
                mt_percent < 20)
})

#合并seurat对象
scRNAlist <- merge(scRNAlist[[1]], y = scRNAlist[-1], add.cell.ids = names(scRNAlist))
#筛选高变基因与降维
scRNAlist <- NormalizeData(scRNAlist) %>% 
  FindVariableFeatures(selection.method = "vst",nfeatures = 2000) %>% 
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
testAB.integrated@meta.data$Group <- gsub("T[0-9]+", "T", testAB.integrated@meta.data$orig.ident)
# 检查修改后的 metadata
head(testAB.integrated@meta.data)

# 聚类
testAB.integrated <- FindNeighbors(testAB.integrated, reduction = "harmony", dims = 1:30) %>% FindClusters(resolution = 0.29)
# umap/tsne降维
testAB.integrated <- RunTSNE(testAB.integrated, reduction = "harmony", dims = 1:30)
testAB.integrated <- RunUMAP(testAB.integrated, reduction = "harmony", dims = 1:30)
#保存
save(testAB.integrated, file = "./saves/MSCLN.Rdata")

#导出marker
testAB.integrated <- JoinLayers(testAB.integrated)
CI.markers <- FindAllMarkers(testAB.integrated, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(CI.markers, file="./output/MSCLN的marker.csv")

#细胞命名
new.cluster.ids <- c("VCAN+CD14+ Mono", "GZMH+CD8+ T", "LEF1+NELL2+CD8 T", "CD4+ T", "VCAN+CD14+ Mono", "NK cell",
                     "CAMP+LTF+LCN2 Neu", "B cell", "Erythrocyte", "Plasma B", "Platelet", "CD16+ Mono", "CD8+ T",
                     "FCGR3B+GOS2+ Neu", "Proliferating T", "pDC", "GammaDelta T", "Basophil", "GZMH+CD8+ T",
                     "Mgk", "LCN2+CAMP+DEFA3+LTF+ LDN", "CD163+CD14+ Mono", "LEF1+NELL2+CD8 T", "DEFA3+PDE4D+ LDN",
                     "GammaDelta T", "GammaDelta T")
names(new.cluster.ids) <- levels(testAB.integrated)
testAB.integrated <- RenameIdents(testAB.integrated, new.cluster.ids)
testAB.integrated$clusters <- testAB.integrated@active.ident

save(testAB.integrated, file = "./saves/MSCLN注释后.Rdata")

############################################做第一张图（3.3.2的内容）##########################################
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

setwd("C:/GEOANALYSIS/MSCLN")
testAB.integrated <- get(load(file = "./saves/MSCLN注释后.Rdata"))

CI.markers <- read.csv(
  "./output/MSCLN的marker.csv",
  header = TRUE, row.names = 1, check.names = FALSE
)

# ============================================================
# 0. 定义颜色并与 clusters 绑定（自定义顺序，不按字母排序）
# ============================================================
my36colors <- c(
  '#E5D2DD','#53A85F','#F1BB72','#F3B1A0','#D6E7A3','#57C3F3',
  '#476D87','#E95C59','#E59CC4','#AB3282','#23452F','#BD956A',
  '#8C549C','#585658','#9FA3A8','#E0D4CA','#5F3D69','#C5DEBA',
  '#58A4C3','#E4C755','#F7F398','#AA9A59','#E63863','#E39A35',
  '#C1E6F3','#6778AE','#91D0BE','#B53E2B','#712820','#DCC1DD',
  '#CCE0F5','#CCC9E6','#625D9E','#68A180','#3A6963','#968175'
)

# ── 自定义 cluster 顺序（按你的注释顺序填写，不再 sort()）──
cluster_lvls <- levels(testAB.integrated$clusters)   
# 如果你有明确的顺序，直接写成：
# cluster_lvls <- c("Macrophage", "T cell", "B cell", ...)  ← 按你的注释顺序

testAB.integrated$clusters <- factor(testAB.integrated$clusters, levels = cluster_lvls)

color_map <- setNames(my36colors[seq_along(cluster_lvls)], cluster_lvls)

# ── 定义 Group 层级：preMSCT 为基准，三个 post 组依时间排列 ──
group_lvls <- c("preMSCT", "postMSCTd1", "postMSCTd7", "postMSCTm1")

testAB.integrated$Group <- factor(testAB.integrated$Group, levels = group_lvls)

# ── 定义比较对（用于后续差异分析/可视化统计标注）──
# preMSCT 为对照，三个 post 组各与其比较；post 组之间两两比较
group_comparisons <- list(
  # vs preMSCT（对照组比较）
  c("preMSCT", "postMSCTd1"),
  c("preMSCT", "postMSCTd7"),
  c("preMSCT", "postMSCTm1"),
  # post 组两两比较
  c("postMSCTd1", "postMSCTd7"),
  c("postMSCTd1", "postMSCTm1"),
  c("postMSCTd7", "postMSCTm1")
)

# ============================================================
# 2. 导出各组/样本细胞数（不变）
# ============================================================
Table1 <- table(testAB.integrated$Group,  testAB.integrated$clusters)
Table2 <- table(testAB.integrated$Sample, testAB.integrated$clusters)
write.table(Table1, file = "./output/MSCLN细胞数-group.txt",  sep = "\t")
write.table(Table2, file = "./output/MSCLN细胞数-sample.txt", sep = "\t")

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
ggsave("./figures/堆积图_by_Group.pdf", plot = p1, width = 8, height = 6)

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
ggsave("./figures/堆积图_by_Sample.pdf", plot = p2, width = 30, height = 8)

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
ggsave("./figures/MSCLN-总的UMAP.pdf", plot = p_umap_all, width = 38, height = 25, units = "cm")

p_umap_split <- DimPlot(testAB.integrated, reduction = "umap", split.by = "Group",
                        group.by = "clusters", cols = color_map,
                        pt.size = 0.5, label = F, repel = TRUE, raster = FALSE) +
  labs(x = "UMAP1", y = "UMAP2") + border_theme
ggsave("./figures/MSCLN-分组UMAP.pdf", plot = p_umap_split, width = 90, height = 22, units = "cm")

p_tsne_all <- DimPlot(testAB.integrated, reduction = "tsne", group.by = "clusters",
                      cols = color_map,
                      pt.size = 0.5, label = F, repel = TRUE, raster = FALSE) +
  labs(x = "TSNE1", y = "TSNE2") + border_theme
ggsave("./figures/MSCLN-总的TSNE.pdf", plot = p_tsne_all, width = 38, height = 25, units = "cm")

p_tsne_split <- DimPlot(testAB.integrated, reduction = "tsne", split.by = "Group",
                        group.by = "clusters", cols = color_map,
                        pt.size = 0.5, label = F, repel = TRUE, raster = FALSE) +
  labs(x = "TSNE1", y = "TSNE2") + border_theme
ggsave("./figures/MSCLN-分组TSNE.pdf", plot = p_tsne_split, width = 90, height = 22, units = "cm")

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
ggsave("./figures/按样本分-tsne.pdf", plot = p_by_sample, width = 20, height = 12.5, units = "cm")

p_by_group <- DimPlot(testAB.integrated, reduction = "tsne", group.by = "Group",
                      pt.size = 0.5, label = F, repel = TRUE, raster = FALSE) +
  labs(x = "TSNE1", y = "TSNE2") + border_theme
ggsave("./figures/按组别分-tsne.pdf", plot = p_by_group, width = 18, height = 12.5, units = "cm")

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
       plot = p3, device = 'pdf', width = 60, height = 40, units = 'cm')

top5.1 <- unique(top5$gene)

p4 <- DotPlot(testAB.integrated, features = top5.1, assay = "RNA") +
  scale_color_gradient2(high = "red", mid = "lightgrey", low = "darkblue", midpoint = 0) +
  theme_classic() +
  coord_flip() +
  theme(axis.text.x = element_text(angle = -45))
ggsave(filename = "./figures/单细胞群基因的点图.pdf",
       plot = p4, device = 'pdf', width = 40, height = 40, units = 'cm')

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
  
  cat("正在比较：", exp_group, "(实验组) vs", ctrl_group, "(对照组)\n")
  
  # ── 1. 提取两组细胞 ──
  testAB <- subset(seu, subset = Group %in% c(exp_group, ctrl_group))
  print(table(testAB$Group))
  print(table(testAB$Sample, testAB$Group))
  
  # ── 2. 计算每个 Sample 各 cluster 的比例 ──
  tb <- data.frame(table(testAB$clusters, testAB$Sample, testAB$Group))
  colnames(tb) <- c("cluster", "Sample", "Group", "Freq")
  
  # 强制转为字符型，避免 factor levels 残留导致匹配失败
  tb$cluster <- as.character(tb$cluster)
  tb$Sample  <- as.character(tb$Sample)
  tb$Group   <- as.character(tb$Group)
  
  # 只保留当前比较的两组，排除 table() 可能带入的其他 level
  tb <- tb %>% filter(Group %in% c(exp_group, ctrl_group))
  
  # 用 group_by 计算每个 Sample 的总细胞数
  tb <- tb %>%
    group_by(Sample, Group) %>%
    mutate(Total = sum(Freq)) %>%
    ungroup() %>%
    mutate(Percentage = ifelse(Total == 0, 0, round(Freq / Total, 3) * 100))
  
  cat("tb Group unique值：", unique(tb$Group), "\n")
  cat("tb 行数：", nrow(tb), "\n")
  
  # ── 3. 对每个 cluster 做 Wilcoxon 检验 ──
  df <- do.call(rbind,
                lapply(split(tb, tb$cluster), function(x) {
                  
                  perc_exp  <- x$Percentage[x$Group == exp_group]
                  perc_ctrl <- x$Percentage[x$Group == ctrl_group]
                  
                  # 样本数不足则跳过
                  if (length(perc_exp) == 0 || length(perc_ctrl) == 0) return(NULL)
                  
                  # 全部相同（如全0）则无差异
                  if (length(unique(c(perc_exp, perc_ctrl))) == 1) {
                    return(data.frame(pval = 1, Difference = 0))
                  }
                  
                  wt   <- wilcox.test(perc_exp, perc_ctrl, exact = FALSE)
                  pval <- ifelse(is.na(wt$p.value), 1, wt$p.value)
                  diff <- mean(perc_exp) - mean(perc_ctrl)
                  
                  return(data.frame(pval = pval, Difference = diff))
                })
  )
  
  df <- as.data.frame(df)
  df$threshold <- factor(ifelse(df$Difference > 0, "Up", "Down"),
                         levels = c("Up", "Down"))
  
  cat("=== df 预览 ===\n")
  print(head(df, 10))
  
  # ── 4. 绘图 ──
  p <- ggplot(df, aes(x = Difference, y = -log10(pval), color = threshold)) +
    geom_point(size = 2.5) +
    geom_text_repel(
      aes(label = rownames(df)), size = 4,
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
      plot.title          = element_text(hjust = 0.5, size = 14, face = "bold"),
      plot.subtitle       = element_text(hjust = 0.5, size = 11, color = "grey50"),
      plot.title.position = "plot",
      legend.position     = "right",
      legend.title        = element_blank(),
      legend.text         = element_text(size = 10),
      axis.title          = element_text(size = 12),
      axis.text           = element_text(size = 11)
    )
  
  filename <- paste0(out_prefix, "_", exp_group, "_vs_", ctrl_group, ".pdf")
  ggsave(filename, plot = p, width = width, height = height, dpi = 300)
  message("已保存：", filename)
  invisible(p)
}

# ============================================================
# 7. 执行比较
# ============================================================
# preMSCT 为对照组的比较
make_volcano_comparison(seu = testAB.integrated, exp_group = "postMSCTd1", ctrl_group = "preMSCT",    out_prefix = "./figures/细胞比例变化")
make_volcano_comparison(seu = testAB.integrated, exp_group = "postMSCTd7", ctrl_group = "preMSCT",    out_prefix = "./figures/细胞比例变化")
make_volcano_comparison(seu = testAB.integrated, exp_group = "postMSCTm1", ctrl_group = "preMSCT",    out_prefix = "./figures/细胞比例变化")

# post 组两两比较（以时间较晚的为 exp_group）
make_volcano_comparison(seu = testAB.integrated, exp_group = "postMSCTd7", ctrl_group = "postMSCTd1", out_prefix = "./figures/细胞比例变化")
make_volcano_comparison(seu = testAB.integrated, exp_group = "postMSCTm1", ctrl_group = "postMSCTd1", out_prefix = "./figures/细胞比例变化")
make_volcano_comparison(seu = testAB.integrated, exp_group = "postMSCTm1", ctrl_group = "postMSCTd7", out_prefix = "./figures/细胞比例变化")

#######################做差异分析和富集图（3.3.3的内容）################################################
setwd("C:/GEOANALYSIS/MSCLN")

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
testAB.integrated <- get(load(file = "./saves/MSCLN注释后.Rdata"))
testAB.integrated <- JoinLayers(testAB.integrated)

comparisons <- list(
  list(ident1 = "MSCLN", ident2 = "HC", label = "MSCLNvsHC")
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
  
  # 清理基因列表：去除 NA、空字符串、空格
  gene_list <- gene_list[!is.na(gene_list)]
  gene_list <- gene_list[nchar(trimws(gene_list)) > 0]
  
  if (length(gene_list) == 0) return(NULL)
  
  # bitr 转换，捕获错误避免中断
  gene_entrez <- tryCatch(
    bitr(gene_list, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = species_db),
    error = function(e) {
      message("⚠️ bitr 转换失败，跳过该基因列表：", conditionMessage(e))
      return(NULL)
    }
  )
  
  if (is.null(gene_entrez) || nrow(gene_entrez) == 0) return(NULL)
  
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
  list(label     = "MSCLNvsHC",
       deg_label = "MSCLNvsHC",
       groups    = c("HC", "MSCLN"))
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


#######################做差异分析和富集图################################################
setwd("C:/GEOANALYSIS/MSCLN")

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

# ====================== 辅助函数：写入空占位表 ======================
write_empty_note <- function(path, note) {
  write.csv(data.frame(Note = note), file = path, row.names = FALSE)
}

add_empty_sheet <- function(wb, sheet_name, note) {
  addWorksheet(wb, sheet_name)
  writeData(wb, sheet = sheet_name, data.frame(Note = note))
}

# ====================== 1. DEG analysis ======================
testAB.integrated <- get(load(file = "./saves/MSCLN注释后.Rdata"))
testAB.integrated <- JoinLayers(testAB.integrated)

comparisons <- list(
  list(ident1 = "postMSCTd1", ident2 = "preMSCT", label = "postMSCTd1_vs_preMSCT")
)

# ====== 2.4.1 Raw DEG output ======
for (comp in comparisons) {
  
  output_dir_raw <- "./output/DEG analysis/Raw"
  dir.create(output_dir_raw, showWarnings = FALSE, recursive = TRUE)
  
  cell_types <- unique(testAB.integrated@meta.data$clusters)
  
  for (cell_type in cell_types) {
    subset_cells <- subset(testAB.integrated, clusters == cell_type)
    subset_cells$Group <- droplevels(factor(as.character(subset_cells$Group)))
    Idents(subset_cells) <- "Group"
    
    current_groups <- levels(Idents(subset_cells))
    cat("Cell type:", cell_type, "| Groups:", paste(current_groups, collapse = ", "), "\n")
    
    output_filename <- file.path(output_dir_raw,
                                 paste0("差异基因_", cell_type, "_", comp$label, ".csv"))
    
    # 目标组不全则写空表
    if (!comp$ident1 %in% current_groups || !comp$ident2 %in% current_groups) {
      message("⚠️ 跳过 ", cell_type, "：缺少 ", comp$ident1, " 或 ", comp$ident2)
      write_empty_note(output_filename,
                       paste0(cell_type, "_无差异基因（缺少", comp$ident1, "或", comp$ident2, "组）"))
      next
    }
    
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
    write.csv(diff_genes, file = output_filename)
  }
  
  # All cell
  testAB.integrated$Group <- droplevels(factor(as.character(testAB.integrated$Group)))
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
    subset_cells$Group <- droplevels(factor(as.character(subset_cells$Group)))
    Idents(subset_cells) <- "Group"
    
    current_groups <- levels(Idents(subset_cells))
    output_filename <- file.path(output_dir_filtered, paste0(cell_type, ".csv"))
    
    # 目标组不全则写空表
    if (!comp$ident1 %in% current_groups || !comp$ident2 %in% current_groups) {
      message("⚠️ 跳过 ", cell_type, "：缺少 ", comp$ident1, " 或 ", comp$ident2)
      write_empty_note(output_filename,
                       paste0(cell_type, "_无差异基因（缺少", comp$ident1, "或", comp$ident2, "组）"))
      next
    }
    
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
    
    if (nrow(diff_genes_filtered) == 0) {
      write_empty_note(output_filename, paste0(cell_type, "_无显著差异基因（p_val_adj≥0.05）"))
    } else {
      write.csv(diff_genes_filtered, file = output_filename)
    }
  }
  
  # All cell filtered
  testAB.integrated$Group <- droplevels(factor(as.character(testAB.integrated$Group)))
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
  
  all_cell_path <- file.path(output_dir_filtered, "All_cell.csv")
  if (nrow(diff_genes_all_filtered) == 0) {
    write_empty_note(all_cell_path, "All_cell_无显著差异基因（p_val_adj≥0.05）")
  } else {
    write.csv(diff_genes_all_filtered, file = all_cell_path)
  }
  
  # 合并为 Excel
  csv_files <- list.files(output_dir_filtered, pattern = "\\.csv$", full.names = TRUE)
  output_excel <- file.path(output_dir_filtered,
                            paste0("差异基因汇总_", comp$label, ".xlsx"))
  wb <- createWorkbook()
  modifyBaseFont(wb, fontName = "Times New Roman", fontSize = 11)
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
    
    # 跳过空占位表（只有 Note 列）
    if (ncol(deg_data) == 1 && "Note" %in% colnames(deg_data)) {
      message("⚠️ 跳过空占位文件：", basename(file_path)); next
    }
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
      geom_point(alpha = 0.6, size = 0.8) +   # ← [可调] 点大小固定，不随 base_size 变化
      scale_color_manual(values = c("Up-regulated"    = "#B2182B",
                                    "Down-regulated"  = "#337AB7",
                                    "Not significant" = "lightgrey")) +
      geom_vline(xintercept = 0,            linetype = "dashed") +
      geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
      labs(x = "Log2FC", y = "-log10(P Value)", title = plot_title) +
      theme_minimal(base_size = 14) +
      theme(
        legend.title     = element_text(size = 25),
        legend.position  = "right",
        legend.text      = element_text(size = 26),  # ← [可调] 图例文字大小
        legend.key.size  = unit(0.5, "cm"),           # ← [可调] 图例色块大小
        panel.background = element_rect(fill = "white", color = NA),
        plot.background  = element_rect(fill = "white", color = NA),
        panel.border     = element_rect(color = "black", fill = NA, linewidth = 0.5),
        axis.title       = element_text(size = 29),
        axis.text        = element_text(size = 27),
        plot.title       = element_text(size = 28, hjust = 0.5)
      ) +
      geom_text_repel(data = top_genes,
                      aes(label = rownames(top_genes)),
                      size = 7,              # ← [可调] 基因标签字体大小
                      segment.size = 0.3,
                      show.legend = FALSE, max.overlaps = Inf)
    
    output_file <- file.path(output_dir_vol,
                             paste0(gsub(".csv", "", basename(file_path)), "_volcano.png"))
    ggsave(output_file, plot = p,
           width  = 6,    # ← [可调] 火山图宽度（英寸），原为 6
           height = 4.5,    # ← [可调] 火山图高度（英寸），原为 4.5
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
    
    wb <- createWorkbook()
    modifyBaseFont(wb, fontName = "Times New Roman", fontSize = 11)
    
    # 空占位表或无差异基因，直接写空富集结果
    if (ncol(deg_data) == 1 && "Note" %in% colnames(deg_data)) {
      note_msg <- paste0(file_name, "_无富集结果（差异基因为空）")
      add_empty_sheet(wb, "GO_ALL",        note_msg)
      add_empty_sheet(wb, "KEGG_ALL",      note_msg)
      add_empty_sheet(wb, "REACTOME_ALL",  note_msg)
      add_empty_sheet(wb, "GO_UP",         note_msg)
      add_empty_sheet(wb, "KEGG_UP",       note_msg)
      add_empty_sheet(wb, "REACTOME_UP",   note_msg)
      add_empty_sheet(wb, "GO_DOWN",       note_msg)
      add_empty_sheet(wb, "KEGG_DOWN",     note_msg)
      add_empty_sheet(wb, "REACTOME_DOWN", note_msg)
      saveWorkbook(wb, output_excel, overwrite = TRUE)
      message("⚠️ 空占位富集结果已写入：", file_name)
      next
    }
    
    if (nrow(deg_data) == 0) {
      note_msg <- paste0(file_name, "_无富集结果（差异基因为空）")
      add_empty_sheet(wb, "GO_ALL",        note_msg)
      add_empty_sheet(wb, "KEGG_ALL",      note_msg)
      add_empty_sheet(wb, "REACTOME_ALL",  note_msg)
      add_empty_sheet(wb, "GO_UP",         note_msg)
      add_empty_sheet(wb, "KEGG_UP",       note_msg)
      add_empty_sheet(wb, "REACTOME_UP",   note_msg)
      add_empty_sheet(wb, "GO_DOWN",       note_msg)
      add_empty_sheet(wb, "KEGG_DOWN",     note_msg)
      add_empty_sheet(wb, "REACTOME_DOWN", note_msg)
      saveWorkbook(wb, output_excel, overwrite = TRUE)
      next
    }
    
    gene_all  <- rownames(deg_data)
    gene_up   <- rownames(deg_data[deg_data$avg_log2FC > 0, ])
    gene_down <- rownames(deg_data[deg_data$avg_log2FC < 0, ])
    
    enrichment_all  <- perform_enrichment(gene_all)
    enrichment_up   <- perform_enrichment(gene_up)
    enrichment_down <- perform_enrichment(gene_down)
    
    write_sheet <- function(wb, sheet_name, data, fallback_note) {
      addWorksheet(wb, sheet_name)
      if (!is.null(data) && nrow(data) > 0) {
        writeData(wb, sheet = sheet_name, data)
      } else {
        writeData(wb, sheet = sheet_name,
                  data.frame(Note = paste0(file_name, "_", fallback_note)))
      }
    }
    
    write_sheet(wb, "GO_ALL",        if (!is.null(enrichment_all))  enrichment_all$GO       else NULL, "无GO富集结果")
    write_sheet(wb, "KEGG_ALL",      if (!is.null(enrichment_all))  enrichment_all$KEGG     else NULL, "无KEGG富集结果")
    write_sheet(wb, "REACTOME_ALL",  if (!is.null(enrichment_all))  enrichment_all$REACTOME else NULL, "无REACTOME富集结果")
    write_sheet(wb, "GO_UP",         if (!is.null(enrichment_up))   enrichment_up$GO        else NULL, "无GO上调富集结果")
    write_sheet(wb, "KEGG_UP",       if (!is.null(enrichment_up))   enrichment_up$KEGG      else NULL, "无KEGG上调富集结果")
    write_sheet(wb, "REACTOME_UP",   if (!is.null(enrichment_up))   enrichment_up$REACTOME  else NULL, "无REACTOME上调富集结果")
    write_sheet(wb, "GO_DOWN",       if (!is.null(enrichment_down)) enrichment_down$GO      else NULL, "无GO下调富集结果")
    write_sheet(wb, "KEGG_DOWN",     if (!is.null(enrichment_down)) enrichment_down$KEGG    else NULL, "无KEGG下调富集结果")
    write_sheet(wb, "REACTOME_DOWN", if (!is.null(enrichment_down)) enrichment_down$REACTOME else NULL,"无REACTOME下调富集结果")
    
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
  data$Description <- str_wrap(data$Description, width = 50)  # ← [可调] Y轴标签换行宽度
  p <- ggplot(data, aes(x = fold_enrichment,
                        y = reorder(Description, neg_log10_padj),
                        size = Count, color = neg_log10_padj)) +
    geom_point(alpha = 0.8) +
    scale_size(range = c(2, 6)) +          # ← [可调] 气泡大小范围，固定不随字体变化
    color_palette +
    theme_minimal(base_size = 15) +        # ← [可调] 整体基础字体大小
    labs(title = title, x = "Fold Enrichment", y = "Description",
         color = "-log10(p.adjust)", size = "Gene Count") +
    theme(
      panel.background  = element_rect(fill = "white", color = "black", linewidth = 1.0),  # ← [可调] 面板边框粗细，固定
      panel.border      = element_rect(color = "black", fill = NA,      linewidth = 1.0),  # ← [可调] 图框线宽，固定
      panel.grid.major  = element_line(color = "gray90",                linewidth = 0.3),  # ← [可调] 网格线粗细，固定
      axis.text.y       = element_text(size = 34, hjust = 1, color = "black"),  # ← [可调] Y轴标签字体大小，固定
      axis.text.x       = element_text(size = 34, color = "black"),             # ← [可调] X轴标签字体大小，固定
      axis.title        = element_text(size = 36),                              # ← [可调] 轴标题字体大小，固定
      plot.title        = element_text(size = 36, hjust = 0.5),                 # ← [可调] 图标题字体大小，固定
      legend.text       = element_text(size = 34),                              # ← [可调] 图例文字大小，固定
      legend.title      = element_text(size = 35),                              # ← [可调] 图例标题大小，固定
      plot.background   = element_rect(fill = "white", color = NA)
    )
  ggsave(output_path, p,
         width  = 9,    # ← [可调] 气泡图宽度（英寸）
         height = 12,   # ← [可调] 气泡图高度（英寸）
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
    
    # 跳过空占位表（只有 Note 列）
    if (!is.null(go_data)       && ncol(go_data) == 1       && "Note" %in% colnames(go_data))       go_data       <- NULL
    if (!is.null(kegg_data_xl)  && ncol(kegg_data_xl) == 1  && "Note" %in% colnames(kegg_data_xl))  kegg_data_xl  <- NULL
    if (!is.null(reactome_data) && ncol(reactome_data) == 1 && "Note" %in% colnames(reactome_data)) reactome_data <- NULL
    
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

# ── 只做 postMSCTd1 vs preMSCT ──
comparisons <- list(
  list(label     = "postMSCTd1_vs_preMSCT",
       deg_label = "postMSCTd1_vs_preMSCT",
       groups    = c("preMSCT", "postMSCTd1"))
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
    
    # 不用 row.names = 1，先正常读取再判断
    deg_data_raw <- read.csv(deg_file)
    
    # 跳过空占位表（含 Note 列）
    if ("Note" %in% colnames(deg_data_raw)) {
      message("⚠️ ", cluster, " 无差异基因，跳过 FeaturePlot"); next
    }
    
    # 确认是正常差异基因表后再设置行名
    deg_data <- deg_data_raw
    rownames(deg_data) <- deg_data[, 1]
    deg_data <- deg_data[, -1]
    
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
    fig_height <- max(10, n_genes * 7)
    fig_width  <- 2 * 8.5
    
    p_tsne <- FeaturePlot(cluster_subset, reduction = "tsne",
                          features = selected_genes, split.by = "Group",
                          raster = FALSE, cols = mycolor) & border_theme
    ggsave(file.path(output_dir, paste0(cluster, "_tSNE_FeaturePlot.pdf")),
           plot = p_tsne, device = 'pdf',
           width  = fig_width,
           height = fig_height,
           units = 'cm')
    
    p_umap <- FeaturePlot(cluster_subset, reduction = "umap",
                          features = selected_genes, split.by = "Group",
                          raster = FALSE, cols = mycolor) & border_theme
    ggsave(file.path(output_dir, paste0(cluster, "_UMAP_FeaturePlot.pdf")),
           plot = p_umap, device = 'pdf',
           width  = fig_width,
           height = fig_height,
           units = 'cm')
    
    message("✅ 已完成: ", comp$label, " - ", cluster, "（", n_genes, " 个基因）")
  }
}
message("🎉 所有 FeaturePlot 绘制完成！")

#######################做再分群（3.3.4的内容）################################################
setwd("C:/GEOANALYSIS/MSCLN")
testAB.integrated <- get(load(file = "./saves/MSCLN注释后.Rdata"))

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
################################################################################
# Subclustering Pipeline — 6 Cell Type Groups
# Clusters: B cell (7,9) | CD8T (1,2,18,22) | Mono (0,4,11,21)
#           NK (5) | CD4T (3) | pDC (15)
###############################################################################

# ──────────────────────────────────────────────────────────────────────────────
# 0. 准备：加载已注释的整合对象
# ──────────────────────────────────────────────────────────────────────────────
setwd("C:/GEOANALYSIS/MSCLN")
testAB.integrated <- get(load(file = "./saves/MSCLN注释后.Rdata"))

# 切换到 seurat_clusters 以便按编号提取
Idents(testAB.integrated) <- "seurat_clusters"


################################################################################
# ── SECTION 1: 批量提取六类细胞群 ──────────────────────────────────────────────
################################################################################

# 各细胞群对应的 cluster 编号（按需修改）
cell_type_clusters <- list(
  BCell   = c(7, 9),
  CD8T    = c(1, 2, 18, 22),
  Mono    = c(0, 4, 11, 21),
  NK      = c(5),
  CD4T    = c(3, 14),
  pDC     = c(15)
)

# 批量提取 → 存入命名列表 subset_list
subset_list <- lapply(cell_type_clusters, function(clust_ids) {
  subset(testAB.integrated, idents = clust_ids, invert = FALSE)
})

# 查看各群细胞数
sapply(subset_list, ncol)


################################################################################
# ── SECTION 2: 批量再聚类（Harmony 整合）─────────────────────────────────────
################################################################################

# 通用再聚类函数（参数集中在顶部，便于逐群调整）
recluster_subset <- function(
    obj,
    group_var    = "Sample",   # Harmony 批次变量
    nfeatures    = 2000,       # 高变基因数
    npcs         = 30,         # PCA 维数
    harmony_dims = 1:30,       # Harmony 维数
    resolution   = 0.1,        # ← 聚类分辨率（各群单独调整）
    run_tsne     = TRUE        # 是否同时跑 tSNE
) {
  obj <- obj %>%
    NormalizeData() %>%
    FindVariableFeatures(selection.method = "vst", nfeatures = nfeatures) %>%
    ScaleData() %>%
    RunPCA(npcs = npcs, verbose = FALSE) %>%
    RunHarmony(group.by.vars = group_var, plot_convergence = FALSE) %>%
    RunUMAP(reduction = "harmony", dims = harmony_dims) %>%
    FindNeighbors(reduction = "harmony", dims = harmony_dims) %>%
    FindClusters(resolution = resolution)
  
  if (run_tsne) {
    obj <- RunTSNE(obj, reduction = "harmony", dims = harmony_dims)
  }
  return(obj)
}

# ── 逐群再聚类（在此单独调整 resolution）───────────────────────────────────────
# resolution 调整建议：细胞数少 → 调低；需要更多亚群 → 调高

reclustered_list <- list()

reclustered_list[["BCell"]] <- recluster_subset(
  subset_list[["BCell"]], resolution = 0.1   # ← B 细胞分辨率
)

reclustered_list[["CD8T"]] <- recluster_subset(
  subset_list[["CD8T"]], resolution = 0.7   # ← CD8T 分辨率
)

reclustered_list[["Mono"]] <- recluster_subset(
  subset_list[["Mono"]], resolution = 0.3  # ← 单核细胞分辨率
)

reclustered_list[["NK"]] <- recluster_subset(
  subset_list[["NK"]], resolution = 0.4     # ← NK 分辨率
)

reclustered_list[["CD4T"]] <- recluster_subset(
  subset_list[["CD4T"]], resolution = 0.3    # ← CD4T 分辨率
)

reclustered_list[["pDC"]] <- recluster_subset(
  subset_list[["pDC"]], resolution = 0.5    # ← pDC 分辨率
)


################################################################################
# ── SECTION 3: 批量导出 Marker 基因 ──────────────────────────────────────────
################################################################################

for (ct in names(reclustered_list)) {
  dir.create(paste0("./output/subclusters/", ct), recursive = TRUE, showWarnings = FALSE)
  obj <- JoinLayers(reclustered_list[[ct]])
  markers <- FindAllMarkers(obj,
                            only.pos        = TRUE,
                            min.pct         = 0.25,
                            logfc.threshold = 0.25)
  write.csv(markers,
            file = paste0("./output/subclusters/", ct, "/", ct, "_markers.csv"))
  cat("Markers exported:", ct, "\n")
}

################################################################################
# ── SECTION 3.5: B细胞二次再聚类───────────────
################################################################################

# ── 3.5-1  提取亚群0、 1、4、5 ──────────────────────────────────────────────────
# seurat_clusters 此时仍是 active.ident（Section 4 命名尚未执行），可直接提取
Idents(reclustered_list[["BCell"]]) <- "seurat_clusters"

BCell_sub <- subset(reclustered_list[["BCell"]],
                    idents = c(0, 1, 4, 5),    # ← B细胞再聚类后的亚群编号
                    invert = FALSE)

# ── 3.5-2  二次再聚类（目标：6 群，调整 resolution 直至分出 6 群）─────────────
BCell_sub <- recluster_subset(
  BCell_sub,
  resolution = 0.1    # ← 调整此参数直至分出 6 群（可逐步上调）
)

# 查看当前分群数，确认是否为 6 群
cat("Current clusters:", length(levels(BCell_sub)), "\n")
# 若不是 6 群，调整上方 resolution 后重新运行 3.5-2

# ── 3.5-3  导出 Marker（输出至 BCell 专属文件夹）─────────────────────────────
BCell_sub_joined <- JoinLayers(BCell_sub)
BCell_sub_markers <- FindAllMarkers(BCell_sub_joined,
                                    only.pos        = TRUE,
                                    min.pct         = 0.25,
                                    logfc.threshold = 0.25)
write.csv(BCell_sub_markers,
          file = "./output/subclusters/BCell/BCell_sub_markers.csv")

################################################################################
# ── SECTION 3.7: Mono 二次操作 ────────────────────────────────────────────────
################################################################################

# ── 3.7-1  从 Mono 中提取特定亚群 / 或删除污染亚群 ──────────────────────────
Idents(reclustered_list[["Mono"]]) <- "seurat_clusters"

Mono_sub <- subset(reclustered_list[["Mono"]],
                   idents = c(0, 1, 6),      # ← 填入亚群编号
                   invert = FALSE)    # ← 按需切换 TRUE/FALSE

cat("Mono_sub cells:", ncol(Mono_sub), "\n")

# ── 3.7-2  二次再聚类 ────────────────────────────────────────────────────────
Mono_sub <- recluster_subset(
  Mono_sub,
  resolution = 0.4    # ← 调整此参数直至分出目标群数
)

cat("Mono_sub clusters:", length(levels(Mono_sub)), "\n")

# ── 3.7-3  导出 Marker ───────────────────────────────────────────────────────
Mono_sub_joined <- JoinLayers(Mono_sub)
Mono_sub_markers <- FindAllMarkers(Mono_sub_joined,
                                   only.pos        = TRUE,
                                   min.pct         = 0.25,
                                   logfc.threshold = 0.25)
write.csv(Mono_sub_markers,
          file = "./output/subclusters/Mono/Mono_sub_markers.csv")

################################################################################
# ── SECTION 3.8: NK 二次操作 ──────────────────────────────────────────────────
################################################################################

# ── 3.8-1  从 NK 中提取特定亚群 / 或删除污染亚群 ────────────────────────────
Idents(reclustered_list[["NK"]]) <- "seurat_clusters"

NK_sub <- subset(reclustered_list[["NK"]],
                 idents = c(0, 2, 3, 5, 6, 7),      # ← 填入亚群编号
                 invert = FALSE)    # ← 按需切换 TRUE/FALSE

cat("NK_sub cells:", ncol(NK_sub), "\n")

# ── 3.8-2  二次再聚类 ────────────────────────────────────────────────────────
NK_sub <- recluster_subset(
  NK_sub,
  resolution = 0.4    # ← 调整此参数直至分出目标群数
)

cat("NK_sub clusters:", length(levels(NK_sub)), "\n")

# ── 3.8-3  导出 Marker ───────────────────────────────────────────────────────
NK_sub_joined <- JoinLayers(NK_sub)
NK_sub_markers <- FindAllMarkers(NK_sub_joined,
                                 only.pos        = TRUE,
                                 min.pct         = 0.25,
                                 logfc.threshold = 0.25)
write.csv(NK_sub_markers,
          file = "./output/subclusters/NK/NK_sub_markers.csv")


################################################################################
# ── SECTION 3.9: CD4T 二次操作──────────────
################################################################################

# ── 3.9-1  删除亚群 4、5、8、10、11 ─────────────────────────────────────────
Idents(reclustered_list[["CD4T"]]) <- "seurat_clusters"

CD4T_clean <- subset(reclustered_list[["CD4T"]],
                     idents = c(4, 5, 8, 10, 11),   # ← 需删除的亚群编号
                     invert = TRUE)                   # invert=TRUE 表示删除这些群

cat("CD4T_clean cells:", ncol(CD4T_clean), "\n")

# ── 3.9-2  再聚类（目标：17 群）─────────────────────────────────────────────
CD4T_clean <- recluster_subset(
  CD4T_clean,
  resolution = 0.8    # ← 调整此参数直至分出 17 群
)

cat("CD4T_clean clusters:", length(levels(CD4T_clean)), "\n")
# 若不是 17 群，调整上方 resolution 后重新运行 3.9-2

# ── 3.9-3  导出 Marker ───────────────────────────────────────────────────────
CD4T_clean_joined <- JoinLayers(CD4T_clean)
CD4T_clean_markers <- FindAllMarkers(CD4T_clean_joined,
                                     only.pos        = TRUE,
                                     min.pct         = 0.25,
                                     logfc.threshold = 0.25)
write.csv(CD4T_clean_markers,
          file = "./output/subclusters/CD4T/CD4T_clean_markers.csv")


################################################################################
# ── SECTION 4: 命名亚群 ────────────────────────────────────────────────────────
################################################################################

# ╔══════════════════════════════════════════════════════════════╗
# ║  4-A  BCell                                                  ║
# ╚══════════════════════════════════════════════════════════════╝

# 删除 cluster 3
Idents(BCell_sub) <- "seurat_clusters"
BCell_final <- subset(BCell_sub, idents = c(3), invert = TRUE)
cat("BCell_final cells:", ncol(BCell_final), "\n")
cat("BCell_final clusters:", paste(levels(Idents(BCell_final)), collapse = ", "), "\n")

# 命名（查看 BCell_sub_markers.csv 后填入）
BCell_final_ids <- c(
  "0" = "AIM2+ B",   # ← 根据 marker 修改
  "1" = "FNDC3B+ B",
  "2" = "TCL1A+IGHD+ B",
  "4" = "CD11c+ZEB2+ ABC",
  "5" = "BCMA+HLA-DR+ Plasma"
)
BCell_final <- RenameIdents(BCell_final, BCell_final_ids)
BCell_final$subcluster <- BCell_final@active.ident


# ╔══════════════════════════════════════════════════════════════╗
# ║  4-B  CD8T：直接命名                                         ║
# ╚══════════════════════════════════════════════════════════════╝

# levels(reclustered_list[["CD8T"]]) 确认当前 cluster 编号
Idents(reclustered_list[["CD8T"]]) <- "seurat_clusters"
CD8T_final <- subset(reclustered_list[["CD8T"]],
                     idents = c(3, 7, 9, 12, 13, 15, 16), invert = TRUE)
cat("CD8T_final cells:", ncol(CD8T_final), "\n")
cat("CD8T_final clusters:", paste(levels(Idents(CD8T_final)), collapse = ", "), "\n")

# 命名（仅保留的 cluster）
CD8T_final_ids <- c(
  "0"  = "GZMH+CD8+ T",
  "1"  = "Naive CD8+ T",
  "2"  = "KLRD1+CD8+ T",          # ← 根据 marker 修改
  "4"  = "TCF7+CD8+ T", 
  "5"  = "GPX4+CCR7+CD8+ T", 
  "6"  = "GZMK+TOX+CD8+ T",
  "8"  = "CXCR3+GZMK+CD8+ T",
  "10" = "ZEB2+CD8+ T", 
  "11" = "TRDC+CD8+ T", 
  "14" = "ISG+ CD8+ T"
)
CD8T_final <- RenameIdents(CD8T_final, CD8T_final_ids)
CD8T_final$subcluster <- CD8T_final@active.ident

# ╔══════════════════════════════════════════════════════════════╗
# ║  4-C  Mono：直接命名                                         ║
# ╚══════════════════════════════════════════════════════════════╝

Idents(Mono_sub) <- "seurat_clusters"
Mono_final <- subset(Mono_sub, idents = c(7), invert = TRUE)
cat("Mono_final cells:", ncol(Mono_final), "\n")
cat("Mono_final clusters:", paste(levels(Idents(Mono_final)), collapse = ", "), "\n")

# 命名（仅保留的 cluster）
Mono_final_ids <- c(
  "0" = "VCAN+ Mono",
  "1" = "S100A8_S100A9+ Mono",
  "2" = "Intermediate Mono",
  "3" = "IL1B+ Mono",
  "4" = "HLA-DRA+ Mono",
  "5" = "CD163+ Mono",
  "6" = "CD16+ Mono"
)
Mono_final <- RenameIdents(Mono_final, Mono_final_ids)
Mono_final$subcluster <- Mono_final@active.ident


# ╔══════════════════════════════════════════════════════════════╗
# ║  4-D  NK                                                     ║
# ╚══════════════════════════════════════════════════════════════╝
Idents(NK_sub) <- "seurat_clusters"
NK_final <- subset(NK_sub, idents = c(3), invert = TRUE)
cat("NK_final cells:", ncol(NK_final), "\n")
cat("NK_final clusters:", paste(levels(Idents(NK_final)), collapse = ", "), "\n")

# 命名（查看 NK_sub_markers.csv 后填入）
# levels(NK_final) 确认当前剩余 cluster 编号
NK_final_ids <- c(
  "0" = "PDE4D+ NK",   # ← 根据 marker 修改
  "1" = "GZMH+CD56dim CD16+ NK",
  "2" = "IL7R+GZMK+CD56bright CD16low NK",
  "4" = "IL7R+GZMK+CD56bright CD16low NK",
  "5" = "HLA-DR+ISG+ NK",
  "6" = "SELL+CD56bright NK",
  "7" = "GZMK+KLRC2+ NK",
  "8" = "MKI67+CD56dmCD16hi NK",
  "9" = "PDE4D+ NK"
)
NK_final <- RenameIdents(NK_final, NK_final_ids)
NK_final$subcluster <- NK_final@active.ident


# ╔══════════════════════════════════════════════════════════════╗
# ║  4-E  CD4T：保留指定 cluster，然后命名                        ║
# ╚══════════════════════════════════════════════════════════════╝

# 保留 cluster 0、1、2、3、5、6、7、8、9、10、12、13、16（删除其余）
Idents(CD4T_clean) <- "seurat_clusters"
CD4T_keep <- c(0, 1, 2, 3, 5, 6, 7, 8, 9, 10, 12, 13, 16)
CD4T_final <- subset(CD4T_clean, idents = CD4T_keep, invert = FALSE)
cat("CD4T_final cells:", ncol(CD4T_final), "\n")
cat("CD4T_final clusters:", paste(levels(Idents(CD4T_final)), collapse = ", "), "\n")

# 命名（查看 CD4T_clean_markers.csv 后填入）
CD4T_final_ids <- c(
  "0"  = "Treg",    # ← 根据 marker 修改
  "1"  = "Naive T",
  "2"  = "Naive T",
  "3"  = "Th2",
  "5"  = "Tfr",
  "6"  = "Th17",
  "7"  = "Tfh",
  "8"  = "Treg",
  "9"  = "CCL5+CD4+ T",
  "10" = "CCL5+CD4+ T",
  "12" = "HMA-CD4 Teff",
  "13" = "Treg",
  "16" = "CD4+ T effector"
)
CD4T_final <- RenameIdents(CD4T_final, CD4T_final_ids)
CD4T_final$subcluster <- CD4T_final@active.ident


# ╔══════════════════════════════════════════════════════════════╗
# ║  4-F  pDC/cDC：按 cluster 编号拆分为两个对象，分别命名        ║
# ╚══════════════════════════════════════════════════════════════╝

Idents(reclustered_list[["pDC"]]) <- "seurat_clusters"

# ── pDC────────────────────────────────────────────────
pDC_final <- subset(reclustered_list[["pDC"]],
                    idents = c(1, 5, 10), invert = FALSE)
cat("pDC_final cells:", ncol(pDC_final), "\n")

dir.create("./output/subclusters/pDC", recursive = TRUE, showWarnings = FALSE)

# 命名
pDC_final_ids <- c(
  "1"  = "CLEC4C+ pDC",    # ← 根据 marker 修改
  "5"  = "LILRA4+ pDC",
  "10" = "LTK+ pDC"
)
pDC_final <- RenameIdents(pDC_final, pDC_final_ids)
pDC_final$subcluster <- pDC_final@active.ident

# ── cDC────────────────────────────────────────────
cDC_final <- subset(reclustered_list[["pDC"]],
                    idents = c(0, 3, 8, 12), invert = FALSE)
cat("cDC_final cells:", ncol(cDC_final), "\n")

dir.create("./output/subclusters/cDC", recursive = TRUE, showWarnings = FALSE)

# 命名（查看 pDC_markers.csv 后填入）
cDC_final_ids <- c(
  "0"  = "SLC8A1+ cDC2",    # ← 根据 marker 修改
  "3"  = "HLA-DRA+ cDC2",
  "8"  = "CLEC9A+ cDC1",
  "12" = "LAMP3+ mDC"
)
cDC_final <- RenameIdents(cDC_final, cDC_final_ids)
cDC_final$subcluster <- cDC_final@active.ident


################################################################################
# ── SECTION 5: 保存所有最终对象 ───────────────────────────────────────────────
################################################################################

dir.create("./saves/subclusters", recursive = TRUE, showWarnings = FALSE)

save(BCell_final,  file = "./saves/subclusters/BCell_final.Rdata")
save(CD8T_final,   file = "./saves/subclusters/CD8T_final.Rdata")
save(Mono_final,   file = "./saves/subclusters/Mono_final.Rdata")
save(NK_final,     file = "./saves/subclusters/NK_final.Rdata")
save(CD4T_final,   file = "./saves/subclusters/CD4T_final.Rdata")
save(pDC_final,    file = "./saves/subclusters/pDC_final.Rdata")
save(cDC_final,    file = "./saves/subclusters/cDC_final.Rdata")

cat("All objects saved.\n")

################################################################################
# ── SECTION 6: 各细胞群作图 ───────────────────────────────────────────────────
#   每群独立代码块，互不干扰
################################################################################
library(showtext)
library(MySeuratWrappers)
showtext_auto()

# ── 通用颜色板 ────────────────────────────────────────────────────────────────
my36colors <- c(
  '#E5D2DD','#53A85F','#F1BB72','#F3B1A0','#D6E7A3','#57C3F3',
  '#476D87','#E95C59','#E59CC4','#AB3282','#23452F','#BD956A',
  '#8C549C','#585658','#9FA3A8','#E0D4CA','#5F3D69','#C5DEBA',
  '#58A4C3','#E4C755','#F7F398','#AA9A59','#E63863','#E39A35',
  '#C1E6F3','#6778AE','#91D0BE','#B53E2B','#712820','#DCC1DD',
  '#CCE0F5','#CCC9E6','#625D9E','#68A180','#3A6963','#968175',
  # ── 扩展色（确保各群颜色不重叠）──
  '#A6761D','#E6AB02','#7570B3','#E7298A','#66A61E','#D95F02',
  '#1B9E77','#F0027F','#BF5B17','#386CB0','#F0E442','#0072B2',
  '#D55E00','#CC79A7','#009E73','#56B4E9','#E69F00','#999999'
)

# ── 各群颜色起始偏移（互不重叠，按亚群数量依次分配）──────────────────────────
# BCell(5)→1:5  CD8T(10)→6:15  Mono(7)→16:22
# NK(7)→23:29   CD4T(13)→30:42  pDC(3)→43:45  cDC(4)→46:49
color_offset <- list(
  BCell =  1,   # 5  群，占用索引  1~ 5
  CD8T  =  6,   # 10 群，占用索引  6~15
  Mono  = 16,   # 7  群，占用索引 16~22
  NK    = 23,   # 7  群，占用索引 23~29
  CD4T  = 30,   # 13 群，占用索引 30~42
  pDC   = 43,   # 3  群，占用索引 43~45
  cDC   = 46    # 4  群，占用索引 46~49
)

# ── 通用 border 主题 ──────────────────────────────────────────────────────────
border_theme <- theme(
  panel.border = element_rect(fill = NA, color = "black", linewidth = 1),
  axis.text    = element_blank(),
  axis.ticks   = element_blank()
)

# ── 通用火山图函数（同主代码逻辑，适配子群对象）────────────────────────────────
make_volcano_sub <- function(seu,
                             exp_group,
                             ctrl_group,
                             out_prefix,
                             width  = 7,
                             height = 6) {
  cat("正在比较：", exp_group, "vs", ctrl_group, "\n")
  testAB <- subset(seu, subset = Group %in% c(exp_group, ctrl_group))
  
  tb <- data.frame(table(testAB$subcluster, testAB$Sample, testAB$Group))
  colnames(tb) <- c("cluster", "Sample", "Group", "Freq")
  tb$cluster <- as.character(tb$cluster)
  tb$Sample  <- as.character(tb$Sample)
  tb$Group   <- as.character(tb$Group)
  tb <- tb %>% filter(Group %in% c(exp_group, ctrl_group))
  tb <- tb %>%
    group_by(Sample, Group) %>%
    mutate(Total = sum(Freq)) %>%
    ungroup() %>%
    mutate(Percentage = ifelse(Total == 0, 0, round(Freq / Total, 3) * 100))
  
  df <- do.call(rbind,
                lapply(split(tb, tb$cluster), function(x) {
                  perc_exp  <- x$Percentage[x$Group == exp_group]
                  perc_ctrl <- x$Percentage[x$Group == ctrl_group]
                  if (length(perc_exp) == 0 || length(perc_ctrl) == 0) return(NULL)
                  if (length(unique(c(perc_exp, perc_ctrl))) == 1)
                    return(data.frame(pval = 1, Difference = 0))
                  wt   <- wilcox.test(perc_exp, perc_ctrl, exact = FALSE)
                  pval <- ifelse(is.na(wt$p.value), 1, wt$p.value)
                  diff <- mean(perc_exp) - mean(perc_ctrl)
                  return(data.frame(pval = pval, Difference = diff))
                })
  )
  df <- as.data.frame(df)
  df$threshold <- factor(ifelse(df$Difference > 0, "Up", "Down"),
                         levels = c("Up", "Down"))
  
  p <- ggplot(df, aes(x = Difference, y = -log10(pval), color = threshold)) +
    geom_point(size = 2.5) +
    geom_text_repel(aes(label = rownames(df)), size = 4,
                    segment.color = "black", show.legend = FALSE, max.overlaps = 20) +
    scale_color_manual(values = c("Up" = "#d32f2f", "Down" = "#57C3F3"), name = NULL) +
    geom_vline(xintercept = 0, lty = 3, col = "black", lwd = 0.5) +
    labs(
      title    = paste0(exp_group, " vs ", ctrl_group),
      subtitle = "细胞类型比例差异",
      x        = paste0("比例差异 (", exp_group, " - ", ctrl_group, ")"),
      y        = "-log10(p-value)"
    ) +
    theme_bw() +
    theme(
      plot.title    = element_text(hjust = 0.5, size = 14, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey50"),
      legend.position = "right",
      axis.title    = element_text(size = 12),
      axis.text     = element_text(size = 11)
    )
  
  filename <- paste0(out_prefix, "_", exp_group, "_vs_", ctrl_group, ".pdf")
  ggsave(filename, plot = p, width = width, height = height, dpi = 300)
  message("已保存：", filename)
  invisible(p)
}

# ── Group 层级（全局统一）────────────────────────────────────────────────────
group_lvls <- c("preMSCT", "postMSCTd1", "postMSCTd7", "postMSCTm1")


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  6-A  BCell_final                                                            ║
# ╚══════════════════════════════════════════════════════════════════════════════╝
{
  obj     <- BCell_final
  ct      <- "BCell"
  fig_dir <- "./figures/subclusters/BCell"
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  
  markers <- read.csv("./output/subclusters/BCell/BCell_sub_markers.csv",
                      header = TRUE, row.names = 1, check.names = FALSE)
  
  # ── 颜色绑定 ──
  cluster_lvls <- levels(obj$subcluster)
  obj$subcluster <- factor(obj$subcluster, levels = cluster_lvls)
  offset    <- color_offset[["BCell"]]
  color_map <- setNames(my36colors[offset:(offset + length(cluster_lvls) - 1)], cluster_lvls)
  obj$Group <- factor(obj$Group, levels = group_lvls)
  Idents(obj) <- "subcluster"
  
  # ── UMAP ──
  p_umap <- DimPlot(obj, reduction = "umap", group.by = "subcluster",
                    cols = color_map, pt.size = 0.5,
                    label = FALSE, repel = TRUE, raster = FALSE) +
    labs(x = "UMAP1", y = "UMAP2") + border_theme
  ggsave(file.path(fig_dir, "UMAP_subcluster.pdf"),
         p_umap, width = 18, height = 14, units = "cm")   # ← 调整图片大小
  
  p_umap_split <- DimPlot(obj, reduction = "umap", split.by = "Group",
                          group.by = "subcluster", cols = color_map,
                          pt.size = 0.5, label = FALSE, raster = FALSE) +
    labs(x = "UMAP1", y = "UMAP2") + border_theme
  ggsave(file.path(fig_dir, "UMAP_byGroup.pdf"),
         p_umap_split, width = 60, height = 16, units = "cm")   # ← 调整图片大小
  
  # ── tSNE ──
  p_tsne <- DimPlot(obj, reduction = "tsne", group.by = "subcluster",
                    cols = color_map, pt.size = 0.5,
                    label = FALSE, repel = TRUE, raster = FALSE) +
    labs(x = "TSNE1", y = "TSNE2") + border_theme
  ggsave(file.path(fig_dir, "tSNE_subcluster.pdf"),
         p_tsne, width = 18, height = 14, units = "cm")   # ← 调整图片大小
  
  p_tsne_split <- DimPlot(obj, reduction = "tsne", split.by = "Group",
                          group.by = "subcluster", cols = color_map,
                          pt.size = 0.5, label = FALSE, raster = FALSE) +
    labs(x = "TSNE1", y = "TSNE2") + border_theme
  ggsave(file.path(fig_dir, "tSNE_byGroup.pdf"),
         p_tsne_split, width = 60, height = 16, units = "cm")   # ← 调整图片大小
  
  # ── 细胞百分比堆积图 ──
  tb_g <- as.data.frame(table(obj$Group, obj$subcluster))
  colnames(tb_g) <- c("Group", "Cluster", "Count")
  tb_g <- tb_g %>% group_by(Group) %>%
    mutate(Percentage = Count / sum(Count) * 100)
  
  p_stack_group <- ggplot(tb_g, aes(x = Group, y = Percentage, fill = Cluster)) +
    geom_bar(stat = "identity", position = "stack", width = 0.7) +
    scale_fill_manual(values = color_map) +
    theme_bw() +
    theme(axis.text.x  = element_text(angle = 45, hjust = 1, size = 12),
          legend.title = element_blank(), panel.grid = element_blank()) +
    ylab("Percentage (%)") + xlab("Group")
  ggsave(file.path(fig_dir, "堆积图_byGroup.pdf"),
         p_stack_group, width = 8, height = 6)   # ← 调整图片大小
  
  tb_s <- as.data.frame(table(obj$Sample, obj$subcluster))
  colnames(tb_s) <- c("Sample", "Cluster", "Count")
  tb_s <- tb_s %>% group_by(Sample) %>%
    mutate(Percentage = Count / sum(Count) * 100)
  
  p_stack_sample <- ggplot(tb_s, aes(x = Sample, y = Percentage, fill = Cluster)) +
    geom_bar(stat = "identity", position = "stack", width = 0.7) +
    scale_fill_manual(values = color_map) +
    theme_bw() +
    theme(axis.text.x  = element_text(angle = 45, hjust = 1, size = 12),
          legend.title = element_blank(), panel.grid = element_blank()) +
    ylab("Percentage (%)") + xlab("Sample")
  ggsave(file.path(fig_dir, "堆积图_bySample.pdf"),
         p_stack_sample, width = 20, height = 6)   # ← 调整图片大小
  
  # ── 火山图 ──
  make_volcano_sub(obj, "postMSCTd1", "preMSCT",    file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTd7", "preMSCT",    file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTm1", "preMSCT",    file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTd7", "postMSCTd1", file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTm1", "postMSCTd1", file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTm1", "postMSCTd7", file.path(fig_dir, "火山图"))
  
  # ── 热图 & 点图 ──
  DefaultAssay(obj) <- "RNA"
  obj <- JoinLayers(obj)
  top5 <- markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)
  top5$cluster <- factor(top5$cluster, levels = cluster_lvls)
  top5 <- top5 %>% arrange(cluster)
  obj <- ScaleData(obj, features = top5$gene, assay = "RNA")
  Idents(obj) <- "subcluster"
  obj@active.ident <- factor(obj@active.ident, levels = cluster_lvls)
  
  p_heatmap <- Seurat::DoHeatmap(obj,
                                 size         = 3,
                                 features     = top5$gene,
                                 label        = FALSE,
                                 group.colors = color_map)
  ggsave(file.path(fig_dir, "热图.pdf"),
         p_heatmap, width = 30, height = 20, units = "cm")   # ← 调整图片大小
  
  p_dot <- DotPlot(obj, features = unique(top5$gene), assay = "RNA") +
    scale_color_gradient2(high = "red", mid = "lightgrey",
                          low = "darkblue", midpoint = 0) +
    theme_classic() + coord_flip() +
    theme(axis.text.x = element_text(angle = -45))
  ggsave(file.path(fig_dir, "点图.pdf"),
         p_dot, width = 15, height = 20, units = "cm")   # ← 调整图片大小
  
  rm(obj, markers, top5, tb_g, tb_s,
     p_umap, p_umap_split, p_tsne, p_tsne_split,
     p_stack_group, p_stack_sample, p_heatmap, p_dot)
  cat("BCell 作图完成\n")
}


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  6-B  CD8T_final                                                             ║
# ╚══════════════════════════════════════════════════════════════════════════════╝
{
  obj     <- CD8T_final
  ct      <- "CD8T"
  fig_dir <- "./figures/subclusters/CD8T"
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  
  markers <- read.csv("./output/subclusters/CD8T/CD8T_markers.csv",
                      header = TRUE, row.names = 1, check.names = FALSE)
  
  cluster_lvls <- levels(obj$subcluster)
  obj$subcluster <- factor(obj$subcluster, levels = cluster_lvls)
  offset    <- color_offset[["CD8T"]]
  color_map <- setNames(my36colors[offset:(offset + length(cluster_lvls) - 1)], cluster_lvls)
  obj$Group <- factor(obj$Group, levels = group_lvls)
  Idents(obj) <- "subcluster"
  
  p_umap <- DimPlot(obj, reduction = "umap", group.by = "subcluster",
                    cols = color_map, pt.size = 0.5,
                    label = FALSE, repel = TRUE, raster = FALSE) +
    labs(x = "UMAP1", y = "UMAP2") + border_theme
  ggsave(file.path(fig_dir, "UMAP_subcluster.pdf"),
         p_umap, width = 18, height = 14, units = "cm")
  
  p_umap_split <- DimPlot(obj, reduction = "umap", split.by = "Group",
                          group.by = "subcluster", cols = color_map,
                          pt.size = 0.5, label = FALSE, raster = FALSE) +
    labs(x = "UMAP1", y = "UMAP2") + border_theme
  ggsave(file.path(fig_dir, "UMAP_byGroup.pdf"),
         p_umap_split, width = 60, height = 16, units = "cm")
  
  p_tsne <- DimPlot(obj, reduction = "tsne", group.by = "subcluster",
                    cols = color_map, pt.size = 0.5,
                    label = FALSE, repel = TRUE, raster = FALSE) +
    labs(x = "TSNE1", y = "TSNE2") + border_theme
  ggsave(file.path(fig_dir, "tSNE_subcluster.pdf"),
         p_tsne, width = 18, height = 14, units = "cm")
  
  p_tsne_split <- DimPlot(obj, reduction = "tsne", split.by = "Group",
                          group.by = "subcluster", cols = color_map,
                          pt.size = 0.5, label = FALSE, raster = FALSE) +
    labs(x = "TSNE1", y = "TSNE2") + border_theme
  ggsave(file.path(fig_dir, "tSNE_byGroup.pdf"),
         p_tsne_split, width = 60, height = 16, units = "cm")
  
  tb_g <- as.data.frame(table(obj$Group, obj$subcluster))
  colnames(tb_g) <- c("Group", "Cluster", "Count")
  tb_g <- tb_g %>% group_by(Group) %>%
    mutate(Percentage = Count / sum(Count) * 100)
  p_stack_group <- ggplot(tb_g, aes(x = Group, y = Percentage, fill = Cluster)) +
    geom_bar(stat = "identity", position = "stack", width = 0.7) +
    scale_fill_manual(values = color_map) + theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
          legend.title = element_blank(), panel.grid = element_blank()) +
    ylab("Percentage (%)") + xlab("Group")
  ggsave(file.path(fig_dir, "堆积图_byGroup.pdf"),
         p_stack_group, width = 8, height = 6)
  
  tb_s <- as.data.frame(table(obj$Sample, obj$subcluster))
  colnames(tb_s) <- c("Sample", "Cluster", "Count")
  tb_s <- tb_s %>% group_by(Sample) %>%
    mutate(Percentage = Count / sum(Count) * 100)
  p_stack_sample <- ggplot(tb_s, aes(x = Sample, y = Percentage, fill = Cluster)) +
    geom_bar(stat = "identity", position = "stack", width = 0.7) +
    scale_fill_manual(values = color_map) + theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
          legend.title = element_blank(), panel.grid = element_blank()) +
    ylab("Percentage (%)") + xlab("Sample")
  ggsave(file.path(fig_dir, "堆积图_bySample.pdf"),
         p_stack_sample, width = 20, height = 6)
  
  make_volcano_sub(obj, "postMSCTd1", "preMSCT",    file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTd7", "preMSCT",    file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTm1", "preMSCT",    file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTd7", "postMSCTd1", file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTm1", "postMSCTd1", file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTm1", "postMSCTd7", file.path(fig_dir, "火山图"))
  
  DefaultAssay(obj) <- "RNA"
  obj <- JoinLayers(obj)
  top5 <- markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)
  top5$cluster <- factor(top5$cluster, levels = cluster_lvls)
  top5 <- top5 %>% arrange(cluster)
  obj <- ScaleData(obj, features = top5$gene, assay = "RNA")
  Idents(obj) <- "subcluster"
  obj@active.ident <- factor(obj@active.ident, levels = cluster_lvls)
  
  p_heatmap <- Seurat::DoHeatmap(obj,
                                 size         = 3,
                                 features     = top5$gene,
                                 label        = FALSE,
                                 group.colors = color_map)
  ggsave(file.path(fig_dir, "热图.pdf"),
         p_heatmap, width = 30, height = 20, units = "cm")   # ← 调整图片大小
  
  p_dot <- DotPlot(obj, features = unique(top5$gene), assay = "RNA") +
    scale_color_gradient2(high = "red", mid = "lightgrey",
                          low = "darkblue", midpoint = 0) +
    theme_classic() + coord_flip() +
    theme(axis.text.x = element_text(angle = -45))
  ggsave(file.path(fig_dir, "点图.pdf"),
         p_dot, width = 20, height = 25, units = "cm")
  
  rm(obj, markers, top5, tb_g, tb_s,
     p_umap, p_umap_split, p_tsne, p_tsne_split,
     p_stack_group, p_stack_sample, p_heatmap, p_dot)
  cat("CD8T 作图完成\n")
}


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  6-C  Mono_final                                                             ║
# ╚══════════════════════════════════════════════════════════════════════════════╝
{
  obj     <- Mono_final
  ct      <- "Mono"
  fig_dir <- "./figures/subclusters/Mono"
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  
  markers <- read.csv("./output/subclusters/Mono/Mono_sub_markers.csv",
                      header = TRUE, row.names = 1, check.names = FALSE)
  
  cluster_lvls <- levels(obj$subcluster)
  obj$subcluster <- factor(obj$subcluster, levels = cluster_lvls)
  offset    <- color_offset[["Mono"]]
  color_map <- setNames(my36colors[offset:(offset + length(cluster_lvls) - 1)], cluster_lvls)
  obj$Group <- factor(obj$Group, levels = group_lvls)
  Idents(obj) <- "subcluster"
  
  p_umap <- DimPlot(obj, reduction = "umap", group.by = "subcluster",
                    cols = color_map, pt.size = 0.5,
                    label = FALSE, repel = TRUE, raster = FALSE) +
    labs(x = "UMAP1", y = "UMAP2") + border_theme
  ggsave(file.path(fig_dir, "UMAP_subcluster.pdf"),
         p_umap, width = 18, height = 14, units = "cm")
  
  p_umap_split <- DimPlot(obj, reduction = "umap", split.by = "Group",
                          group.by = "subcluster", cols = color_map,
                          pt.size = 0.5, label = FALSE, raster = FALSE) +
    labs(x = "UMAP1", y = "UMAP2") + border_theme
  ggsave(file.path(fig_dir, "UMAP_byGroup.pdf"),
         p_umap_split, width = 60, height = 16, units = "cm")
  
  p_tsne <- DimPlot(obj, reduction = "tsne", group.by = "subcluster",
                    cols = color_map, pt.size = 0.5,
                    label = FALSE, repel = TRUE, raster = FALSE) +
    labs(x = "TSNE1", y = "TSNE2") + border_theme
  ggsave(file.path(fig_dir, "tSNE_subcluster.pdf"),
         p_tsne, width = 18, height = 14, units = "cm")
  
  p_tsne_split <- DimPlot(obj, reduction = "tsne", split.by = "Group",
                          group.by = "subcluster", cols = color_map,
                          pt.size = 0.5, label = FALSE, raster = FALSE) +
    labs(x = "TSNE1", y = "TSNE2") + border_theme
  ggsave(file.path(fig_dir, "tSNE_byGroup.pdf"),
         p_tsne_split, width = 60, height = 16, units = "cm")
  
  tb_g <- as.data.frame(table(obj$Group, obj$subcluster))
  colnames(tb_g) <- c("Group", "Cluster", "Count")
  tb_g <- tb_g %>% group_by(Group) %>%
    mutate(Percentage = Count / sum(Count) * 100)
  p_stack_group <- ggplot(tb_g, aes(x = Group, y = Percentage, fill = Cluster)) +
    geom_bar(stat = "identity", position = "stack", width = 0.7) +
    scale_fill_manual(values = color_map) + theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
          legend.title = element_blank(), panel.grid = element_blank()) +
    ylab("Percentage (%)") + xlab("Group")
  ggsave(file.path(fig_dir, "堆积图_byGroup.pdf"),
         p_stack_group, width = 8, height = 6)
  
  tb_s <- as.data.frame(table(obj$Sample, obj$subcluster))
  colnames(tb_s) <- c("Sample", "Cluster", "Count")
  tb_s <- tb_s %>% group_by(Sample) %>%
    mutate(Percentage = Count / sum(Count) * 100)
  p_stack_sample <- ggplot(tb_s, aes(x = Sample, y = Percentage, fill = Cluster)) +
    geom_bar(stat = "identity", position = "stack", width = 0.7) +
    scale_fill_manual(values = color_map) + theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
          legend.title = element_blank(), panel.grid = element_blank()) +
    ylab("Percentage (%)") + xlab("Sample")
  ggsave(file.path(fig_dir, "堆积图_bySample.pdf"),
         p_stack_sample, width = 20, height = 6)
  
  make_volcano_sub(obj, "postMSCTd1", "preMSCT",    file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTd7", "preMSCT",    file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTm1", "preMSCT",    file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTd7", "postMSCTd1", file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTm1", "postMSCTd1", file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTm1", "postMSCTd7", file.path(fig_dir, "火山图"))
  
  DefaultAssay(obj) <- "RNA"
  obj <- JoinLayers(obj)
  top5 <- markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)
  top5$cluster <- factor(top5$cluster, levels = cluster_lvls)
  top5 <- top5 %>% arrange(cluster)
  obj <- ScaleData(obj, features = top5$gene, assay = "RNA")
  Idents(obj) <- "subcluster"
  obj@active.ident <- factor(obj@active.ident, levels = cluster_lvls)
  
  p_heatmap <- Seurat::DoHeatmap(obj,
                                 size         = 3,
                                 features     = top5$gene,
                                 label        = FALSE,
                                 group.colors = color_map)
  ggsave(file.path(fig_dir, "热图.pdf"),
         p_heatmap, width = 30, height = 20, units = "cm")   # ← 调整图片大小
  
  p_dot <- DotPlot(obj, features = unique(top5$gene), assay = "RNA") +
    scale_color_gradient2(high = "red", mid = "lightgrey",
                          low = "darkblue", midpoint = 0) +
    theme_classic() + coord_flip() +
    theme(axis.text.x = element_text(angle = -45))
  ggsave(file.path(fig_dir, "点图.pdf"),
         p_dot, width = 20, height = 25, units = "cm")
  
  rm(obj, markers, top5, tb_g, tb_s,
     p_umap, p_umap_split, p_tsne, p_tsne_split,
     p_stack_group, p_stack_sample, p_heatmap, p_dot)
  cat("Mono 作图完成\n")
}


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  6-D  NK_final                                                               ║
# ╚══════════════════════════════════════════════════════════════════════════════╝
{
  obj     <- NK_final
  ct      <- "NK"
  fig_dir <- "./figures/subclusters/NK"
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  
  markers <- read.csv("./output/subclusters/NK/NK_sub_markers.csv",
                      header = TRUE, row.names = 1, check.names = FALSE)
  
  cluster_lvls <- levels(obj$subcluster)
  obj$subcluster <- factor(obj$subcluster, levels = cluster_lvls)
  offset    <- color_offset[["NK"]]
  color_map <- setNames(my36colors[offset:(offset + length(cluster_lvls) - 1)], cluster_lvls)
  obj$Group <- factor(obj$Group, levels = group_lvls)
  Idents(obj) <- "subcluster"
  
  p_umap <- DimPlot(obj, reduction = "umap", group.by = "subcluster",
                    cols = color_map, pt.size = 0.5,
                    label = FALSE, repel = TRUE, raster = FALSE) +
    labs(x = "UMAP1", y = "UMAP2") + border_theme
  ggsave(file.path(fig_dir, "UMAP_subcluster.pdf"),
         p_umap, width = 18, height = 14, units = "cm")
  
  p_umap_split <- DimPlot(obj, reduction = "umap", split.by = "Group",
                          group.by = "subcluster", cols = color_map,
                          pt.size = 0.5, label = FALSE, raster = FALSE) +
    labs(x = "UMAP1", y = "UMAP2") + border_theme
  ggsave(file.path(fig_dir, "UMAP_byGroup.pdf"),
         p_umap_split, width = 60, height = 16, units = "cm")
  
  p_tsne <- DimPlot(obj, reduction = "tsne", group.by = "subcluster",
                    cols = color_map, pt.size = 0.5,
                    label = FALSE, repel = TRUE, raster = FALSE) +
    labs(x = "TSNE1", y = "TSNE2") + border_theme
  ggsave(file.path(fig_dir, "tSNE_subcluster.pdf"),
         p_tsne, width = 18, height = 14, units = "cm")
  
  p_tsne_split <- DimPlot(obj, reduction = "tsne", split.by = "Group",
                          group.by = "subcluster", cols = color_map,
                          pt.size = 0.5, label = FALSE, raster = FALSE) +
    labs(x = "TSNE1", y = "TSNE2") + border_theme
  ggsave(file.path(fig_dir, "tSNE_byGroup.pdf"),
         p_tsne_split, width = 60, height = 16, units = "cm")
  
  tb_g <- as.data.frame(table(obj$Group, obj$subcluster))
  colnames(tb_g) <- c("Group", "Cluster", "Count")
  tb_g <- tb_g %>% group_by(Group) %>%
    mutate(Percentage = Count / sum(Count) * 100)
  p_stack_group <- ggplot(tb_g, aes(x = Group, y = Percentage, fill = Cluster)) +
    geom_bar(stat = "identity", position = "stack", width = 0.7) +
    scale_fill_manual(values = color_map) + theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
          legend.title = element_blank(), panel.grid = element_blank()) +
    ylab("Percentage (%)") + xlab("Group")
  ggsave(file.path(fig_dir, "堆积图_byGroup.pdf"),
         p_stack_group, width = 8, height = 6)
  
  tb_s <- as.data.frame(table(obj$Sample, obj$subcluster))
  colnames(tb_s) <- c("Sample", "Cluster", "Count")
  tb_s <- tb_s %>% group_by(Sample) %>%
    mutate(Percentage = Count / sum(Count) * 100)
  p_stack_sample <- ggplot(tb_s, aes(x = Sample, y = Percentage, fill = Cluster)) +
    geom_bar(stat = "identity", position = "stack", width = 0.7) +
    scale_fill_manual(values = color_map) + theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
          legend.title = element_blank(), panel.grid = element_blank()) +
    ylab("Percentage (%)") + xlab("Sample")
  ggsave(file.path(fig_dir, "堆积图_bySample.pdf"),
         p_stack_sample, width = 20, height = 6)
  
  make_volcano_sub(obj, "postMSCTd1", "preMSCT",    file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTd7", "preMSCT",    file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTm1", "preMSCT",    file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTd7", "postMSCTd1", file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTm1", "postMSCTd1", file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTm1", "postMSCTd7", file.path(fig_dir, "火山图"))
  
  DefaultAssay(obj) <- "RNA"
  obj <- JoinLayers(obj)
  top5 <- markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)
  top5$cluster <- factor(top5$cluster, levels = cluster_lvls)
  top5 <- top5 %>% arrange(cluster)
  obj <- ScaleData(obj, features = top5$gene, assay = "RNA")
  Idents(obj) <- "subcluster"
  obj@active.ident <- factor(obj@active.ident, levels = cluster_lvls)
  
  p_heatmap <- Seurat::DoHeatmap(obj,
                                 size         = 3,
                                 features     = top5$gene,
                                 label        = FALSE,
                                 group.colors = color_map)
  ggsave(file.path(fig_dir, "热图.pdf"),
         p_heatmap, width = 30, height = 20, units = "cm")   # ← 调整图片大小
  
  p_dot <- DotPlot(obj, features = unique(top5$gene), assay = "RNA") +
    scale_color_gradient2(high = "red", mid = "lightgrey",
                          low = "darkblue", midpoint = 0) +
    theme_classic() + coord_flip() +
    theme(axis.text.x = element_text(angle = -45))
  ggsave(file.path(fig_dir, "点图.pdf"),
         p_dot, width = 20, height = 25, units = "cm")
  
  rm(obj, markers, top5, tb_g, tb_s,
     p_umap, p_umap_split, p_tsne, p_tsne_split,
     p_stack_group, p_stack_sample, p_heatmap, p_dot)
  cat("NK 作图完成\n")
}


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  6-E  CD4T_final                                                             ║
# ╚══════════════════════════════════════════════════════════════════════════════╝
{
  obj     <- CD4T_final
  ct      <- "CD4T"
  fig_dir <- "./figures/subclusters/CD4T"
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  
  markers <- read.csv("./output/subclusters/CD4T/CD4T_clean_markers.csv",
                      header = TRUE, row.names = 1, check.names = FALSE)
  
  cluster_lvls <- levels(obj$subcluster)
  obj$subcluster <- factor(obj$subcluster, levels = cluster_lvls)
  offset    <- color_offset[["CD4T"]]
  color_map <- setNames(my36colors[offset:(offset + length(cluster_lvls) - 1)], cluster_lvls)
  obj$Group <- factor(obj$Group, levels = group_lvls)
  Idents(obj) <- "subcluster"
  
  p_umap <- DimPlot(obj, reduction = "umap", group.by = "subcluster",
                    cols = color_map, pt.size = 0.5,
                    label = FALSE, repel = TRUE, raster = FALSE) +
    labs(x = "UMAP1", y = "UMAP2") + border_theme
  ggsave(file.path(fig_dir, "UMAP_subcluster.pdf"),
         p_umap, width = 18, height = 14, units = "cm")
  
  p_umap_split <- DimPlot(obj, reduction = "umap", split.by = "Group",
                          group.by = "subcluster", cols = color_map,
                          pt.size = 0.5, label = FALSE, raster = FALSE) +
    labs(x = "UMAP1", y = "UMAP2") + border_theme
  ggsave(file.path(fig_dir, "UMAP_byGroup.pdf"),
         p_umap_split, width = 60, height = 16, units = "cm")
  
  p_tsne <- DimPlot(obj, reduction = "tsne", group.by = "subcluster",
                    cols = color_map, pt.size = 0.5,
                    label = FALSE, repel = TRUE, raster = FALSE) +
    labs(x = "TSNE1", y = "TSNE2") + border_theme
  ggsave(file.path(fig_dir, "tSNE_subcluster.pdf"),
         p_tsne, width = 18, height = 14, units = "cm")
  
  p_tsne_split <- DimPlot(obj, reduction = "tsne", split.by = "Group",
                          group.by = "subcluster", cols = color_map,
                          pt.size = 0.5, label = FALSE, raster = FALSE) +
    labs(x = "TSNE1", y = "TSNE2") + border_theme
  ggsave(file.path(fig_dir, "tSNE_byGroup.pdf"),
         p_tsne_split, width = 60, height = 16, units = "cm")
  
  tb_g <- as.data.frame(table(obj$Group, obj$subcluster))
  colnames(tb_g) <- c("Group", "Cluster", "Count")
  tb_g <- tb_g %>% group_by(Group) %>%
    mutate(Percentage = Count / sum(Count) * 100)
  p_stack_group <- ggplot(tb_g, aes(x = Group, y = Percentage, fill = Cluster)) +
    geom_bar(stat = "identity", position = "stack", width = 0.7) +
    scale_fill_manual(values = color_map) + theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
          legend.title = element_blank(), panel.grid = element_blank()) +
    ylab("Percentage (%)") + xlab("Group")
  ggsave(file.path(fig_dir, "堆积图_byGroup.pdf"),
         p_stack_group, width = 8, height = 6)
  
  tb_s <- as.data.frame(table(obj$Sample, obj$subcluster))
  colnames(tb_s) <- c("Sample", "Cluster", "Count")
  tb_s <- tb_s %>% group_by(Sample) %>%
    mutate(Percentage = Count / sum(Count) * 100)
  p_stack_sample <- ggplot(tb_s, aes(x = Sample, y = Percentage, fill = Cluster)) +
    geom_bar(stat = "identity", position = "stack", width = 0.7) +
    scale_fill_manual(values = color_map) + theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
          legend.title = element_blank(), panel.grid = element_blank()) +
    ylab("Percentage (%)") + xlab("Sample")
  ggsave(file.path(fig_dir, "堆积图_bySample.pdf"),
         p_stack_sample, width = 20, height = 6)
  
  make_volcano_sub(obj, "postMSCTd1", "preMSCT",    file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTd7", "preMSCT",    file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTm1", "preMSCT",    file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTd7", "postMSCTd1", file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTm1", "postMSCTd1", file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTm1", "postMSCTd7", file.path(fig_dir, "火山图"))
  
  DefaultAssay(obj) <- "RNA"
  obj <- JoinLayers(obj)
  top5 <- markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)
  top5$cluster <- factor(top5$cluster, levels = cluster_lvls)
  top5 <- top5 %>% arrange(cluster)
  obj <- ScaleData(obj, features = top5$gene, assay = "RNA")
  Idents(obj) <- "subcluster"
  obj@active.ident <- factor(obj@active.ident, levels = cluster_lvls)
  
  p_heatmap <- Seurat::DoHeatmap(obj,
                                 size         = 3,
                                 features     = top5$gene,
                                 label        = FALSE,
                                 group.colors = color_map)
  ggsave(file.path(fig_dir, "热图.pdf"),
         p_heatmap, width = 30, height = 20, units = "cm")   # ← 调整图片大小
  
  p_dot <- DotPlot(obj, features = unique(top5$gene), assay = "RNA") +
    scale_color_gradient2(high = "red", mid = "lightgrey",
                          low = "darkblue", midpoint = 0) +
    theme_classic() + coord_flip() +
    theme(axis.text.x = element_text(angle = -45))
  ggsave(file.path(fig_dir, "点图.pdf"),
         p_dot, width = 20, height = 30, units = "cm")
  
  rm(obj, markers, top5, tb_g, tb_s,
     p_umap, p_umap_split, p_tsne, p_tsne_split,
     p_stack_group, p_stack_sample, p_heatmap, p_dot)
  cat("CD4T 作图完成\n")
}

# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  6-F  pDC_final                                                              ║
# ╚══════════════════════════════════════════════════════════════════════════════╝
{
  obj     <- pDC_final
  ct      <- "pDC"
  fig_dir <- "./figures/subclusters/pDC"
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  
  # 读取一次再聚类的 pDC marker，只取 cluster 1、5、10 对应的行
  markers <- read.csv("./output/subclusters/pDC/pDC_markers.csv",
                      header = TRUE, row.names = 1, check.names = FALSE)
  markers <- markers %>% filter(cluster %in% c(1, 5, 10))
  
  cluster_lvls <- levels(obj$subcluster)
  obj$subcluster <- factor(obj$subcluster, levels = cluster_lvls)
  offset    <- color_offset[["pDC"]]
  color_map <- setNames(my36colors[offset:(offset + length(cluster_lvls) - 1)], cluster_lvls)
  obj$Group <- factor(obj$Group, levels = group_lvls)
  Idents(obj) <- "subcluster"
  
  p_umap <- DimPlot(obj, reduction = "umap", group.by = "subcluster",
                    cols = color_map, pt.size = 0.5,
                    label = FALSE, repel = TRUE, raster = FALSE) +
    labs(x = "UMAP1", y = "UMAP2") + border_theme
  ggsave(file.path(fig_dir, "UMAP_subcluster.pdf"),
         p_umap, width = 18, height = 14, units = "cm")
  
  p_umap_split <- DimPlot(obj, reduction = "umap", split.by = "Group",
                          group.by = "subcluster", cols = color_map,
                          pt.size = 0.5, label = FALSE, raster = FALSE) +
    labs(x = "UMAP1", y = "UMAP2") + border_theme
  ggsave(file.path(fig_dir, "UMAP_byGroup.pdf"),
         p_umap_split, width = 60, height = 16, units = "cm")
  
  p_tsne <- DimPlot(obj, reduction = "tsne", group.by = "subcluster",
                    cols = color_map, pt.size = 0.5,
                    label = FALSE, repel = TRUE, raster = FALSE) +
    labs(x = "TSNE1", y = "TSNE2") + border_theme
  ggsave(file.path(fig_dir, "tSNE_subcluster.pdf"),
         p_tsne, width = 18, height = 14, units = "cm")
  
  p_tsne_split <- DimPlot(obj, reduction = "tsne", split.by = "Group",
                          group.by = "subcluster", cols = color_map,
                          pt.size = 0.5, label = FALSE, raster = FALSE) +
    labs(x = "TSNE1", y = "TSNE2") + border_theme
  ggsave(file.path(fig_dir, "tSNE_byGroup.pdf"),
         p_tsne_split, width = 60, height = 16, units = "cm")
  
  tb_g <- as.data.frame(table(obj$Group, obj$subcluster))
  colnames(tb_g) <- c("Group", "Cluster", "Count")
  tb_g <- tb_g %>% group_by(Group) %>%
    mutate(Percentage = Count / sum(Count) * 100)
  p_stack_group <- ggplot(tb_g, aes(x = Group, y = Percentage, fill = Cluster)) +
    geom_bar(stat = "identity", position = "stack", width = 0.7) +
    scale_fill_manual(values = color_map) + theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
          legend.title = element_blank(), panel.grid = element_blank()) +
    ylab("Percentage (%)") + xlab("Group")
  ggsave(file.path(fig_dir, "堆积图_byGroup.pdf"),
         p_stack_group, width = 8, height = 6)
  
  tb_s <- as.data.frame(table(obj$Sample, obj$subcluster))
  colnames(tb_s) <- c("Sample", "Cluster", "Count")
  tb_s <- tb_s %>% group_by(Sample) %>%
    mutate(Percentage = Count / sum(Count) * 100)
  p_stack_sample <- ggplot(tb_s, aes(x = Sample, y = Percentage, fill = Cluster)) +
    geom_bar(stat = "identity", position = "stack", width = 0.7) +
    scale_fill_manual(values = color_map) + theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
          legend.title = element_blank(), panel.grid = element_blank()) +
    ylab("Percentage (%)") + xlab("Sample")
  ggsave(file.path(fig_dir, "堆积图_bySample.pdf"),
         p_stack_sample, width = 20, height = 6)
  
  make_volcano_sub(obj, "postMSCTd1", "preMSCT",    file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTd7", "preMSCT",    file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTm1", "preMSCT",    file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTd7", "postMSCTd1", file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTm1", "postMSCTd1", file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTm1", "postMSCTd7", file.path(fig_dir, "火山图"))
  
  DefaultAssay(obj) <- "RNA"
  obj <- JoinLayers(obj)
  top5 <- markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)
  top5$cluster <- factor(top5$cluster, levels = cluster_lvls)
  top5 <- top5 %>% arrange(cluster)
  obj <- ScaleData(obj, features = top5$gene, assay = "RNA")
  Idents(obj) <- "subcluster"
  obj@active.ident <- factor(obj@active.ident, levels = cluster_lvls)
  
  p_heatmap <- Seurat::DoHeatmap(obj,
                                 size         = 3,
                                 features     = top5$gene,
                                 label        = FALSE,
                                 group.colors = color_map)
  ggsave(file.path(fig_dir, "热图.pdf"),
         p_heatmap, width = 30, height = 20, units = "cm")   # ← 调整图片大小
  
  p_dot <- DotPlot(obj, features = unique(top5$gene), assay = "RNA") +
    scale_color_gradient2(high = "red", mid = "lightgrey",
                          low = "darkblue", midpoint = 0) +
    theme_classic() + coord_flip() +
    theme(axis.text.x = element_text(angle = -45))
  ggsave(file.path(fig_dir, "点图.pdf"),
         p_dot, width = 20, height = 25, units = "cm")
  
  rm(obj, markers, top5, tb_g, tb_s,
     p_umap, p_umap_split, p_tsne, p_tsne_split,
     p_stack_group, p_stack_sample, p_heatmap, p_dot)
  cat("pDC 作图完成\n")
}


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║  6-G  cDC_final                                                              ║
# ╚══════════════════════════════════════════════════════════════════════════════╝
{
  obj     <- cDC_final
  ct      <- "cDC"
  fig_dir <- "./figures/subclusters/cDC"
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  
  # 读取一次再聚类的 pDC marker，只取 cluster 0、3、8、12 对应的行
  markers <- read.csv("./output/subclusters/pDC/pDC_markers.csv",
                      header = TRUE, row.names = 1, check.names = FALSE)
  markers <- markers %>% filter(cluster %in% c(0, 3, 8, 12))
  
  cluster_lvls <- levels(obj$subcluster)
  obj$subcluster <- factor(obj$subcluster, levels = cluster_lvls)
  offset    <- color_offset[["cDC"]]
  color_map <- setNames(my36colors[offset:(offset + length(cluster_lvls) - 1)], cluster_lvls)
  obj$Group <- factor(obj$Group, levels = group_lvls)
  Idents(obj) <- "subcluster"
  
  p_umap <- DimPlot(obj, reduction = "umap", group.by = "subcluster",
                    cols = color_map, pt.size = 0.5,
                    label = FALSE, repel = TRUE, raster = FALSE) +
    labs(x = "UMAP1", y = "UMAP2") + border_theme
  ggsave(file.path(fig_dir, "UMAP_subcluster.pdf"),
         p_umap, width = 18, height = 14, units = "cm")
  
  p_umap_split <- DimPlot(obj, reduction = "umap", split.by = "Group",
                          group.by = "subcluster", cols = color_map,
                          pt.size = 0.5, label = FALSE, raster = FALSE) +
    labs(x = "UMAP1", y = "UMAP2") + border_theme
  ggsave(file.path(fig_dir, "UMAP_byGroup.pdf"),
         p_umap_split, width = 60, height = 16, units = "cm")
  
  p_tsne <- DimPlot(obj, reduction = "tsne", group.by = "subcluster",
                    cols = color_map, pt.size = 0.5,
                    label = FALSE, repel = TRUE, raster = FALSE) +
    labs(x = "TSNE1", y = "TSNE2") + border_theme
  ggsave(file.path(fig_dir, "tSNE_subcluster.pdf"),
         p_tsne, width = 18, height = 14, units = "cm")
  
  p_tsne_split <- DimPlot(obj, reduction = "tsne", split.by = "Group",
                          group.by = "subcluster", cols = color_map,
                          pt.size = 0.5, label = FALSE, raster = FALSE) +
    labs(x = "TSNE1", y = "TSNE2") + border_theme
  ggsave(file.path(fig_dir, "tSNE_byGroup.pdf"),
         p_tsne_split, width = 60, height = 16, units = "cm")
  
  tb_g <- as.data.frame(table(obj$Group, obj$subcluster))
  colnames(tb_g) <- c("Group", "Cluster", "Count")
  tb_g <- tb_g %>% group_by(Group) %>%
    mutate(Percentage = Count / sum(Count) * 100)
  p_stack_group <- ggplot(tb_g, aes(x = Group, y = Percentage, fill = Cluster)) +
    geom_bar(stat = "identity", position = "stack", width = 0.7) +
    scale_fill_manual(values = color_map) + theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
          legend.title = element_blank(), panel.grid = element_blank()) +
    ylab("Percentage (%)") + xlab("Group")
  ggsave(file.path(fig_dir, "堆积图_byGroup.pdf"),
         p_stack_group, width = 8, height = 6)
  
  tb_s <- as.data.frame(table(obj$Sample, obj$subcluster))
  colnames(tb_s) <- c("Sample", "Cluster", "Count")
  tb_s <- tb_s %>% group_by(Sample) %>%
    mutate(Percentage = Count / sum(Count) * 100)
  p_stack_sample <- ggplot(tb_s, aes(x = Sample, y = Percentage, fill = Cluster)) +
    geom_bar(stat = "identity", position = "stack", width = 0.7) +
    scale_fill_manual(values = color_map) + theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
          legend.title = element_blank(), panel.grid = element_blank()) +
    ylab("Percentage (%)") + xlab("Sample")
  ggsave(file.path(fig_dir, "堆积图_bySample.pdf"),
         p_stack_sample, width = 20, height = 6)
  
  make_volcano_sub(obj, "postMSCTd1", "preMSCT",    file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTd7", "preMSCT",    file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTm1", "preMSCT",    file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTd7", "postMSCTd1", file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTm1", "postMSCTd1", file.path(fig_dir, "火山图"))
  make_volcano_sub(obj, "postMSCTm1", "postMSCTd7", file.path(fig_dir, "火山图"))
  
  DefaultAssay(obj) <- "RNA"
  obj <- JoinLayers(obj)
  top5 <- markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)
  top5$cluster <- factor(top5$cluster, levels = cluster_lvls)
  top5 <- top5 %>% arrange(cluster)
  obj <- ScaleData(obj, features = top5$gene, assay = "RNA")
  Idents(obj) <- "subcluster"
  obj@active.ident <- factor(obj@active.ident, levels = cluster_lvls)
  
  p_heatmap <- Seurat::DoHeatmap(obj,
                                 size         = 3,
                                 features     = top5$gene,
                                 label        = FALSE,
                                 group.colors = color_map)
  ggsave(file.path(fig_dir, "热图.pdf"),
         p_heatmap, width = 30, height = 20, units = "cm")   # ← 调整图片大小
  
  p_dot <- DotPlot(obj, features = unique(top5$gene), assay = "RNA") +
    scale_color_gradient2(high = "red", mid = "lightgrey",
                          low = "darkblue", midpoint = 0) +
    theme_classic() + coord_flip() +
    theme(axis.text.x = element_text(angle = -45))
  ggsave(file.path(fig_dir, "点图.pdf"),
         p_dot, width = 20, height = 25, units = "cm")
  
  rm(obj, markers, top5, tb_g, tb_s,
     p_umap, p_umap_split, p_tsne, p_tsne_split,
     p_stack_group, p_stack_sample, p_heatmap, p_dot)
  cat("cDC 作图完成\n")
}

cat("=== Section 6 全部作图完成 ===\n")

################################################################################
# 导出各细胞群 final 对象的 Marker 基因
# 依赖：Section 5 保存的 *_final.Rdata 文件
################################################################################

library(Seurat)
library(dplyr)

setwd("C:/GEOANALYSIS/MSCLN")

# ── 输出目录 ──────────────────────────────────────────────────────────────────
out_dir <- "./output/subclusters/final_markers"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── 各对象文件路径 & 输出文件名 ───────────────────────────────────────────────
targets <- list(
  list(file = "./saves/subclusters/BCell_final.Rdata",  name = "BCell"),
  list(file = "./saves/subclusters/CD8T_final.Rdata",   name = "CD8T"),
  list(file = "./saves/subclusters/Mono_final.Rdata",   name = "Mono"),
  list(file = "./saves/subclusters/NK_final.Rdata",     name = "NK"),
  list(file = "./saves/subclusters/CD4T_final.Rdata",   name = "CD4T"),
  list(file = "./saves/subclusters/pDC_final.Rdata",    name = "pDC"),
  list(file = "./saves/subclusters/cDC_final.Rdata",    name = "cDC")
)

# ── 批量导出 ──────────────────────────────────────────────────────────────────
for (t in targets) {
  cat("正在处理：", t$name, "\n")
  
  # 读取对象
  obj <- get(load(t$file))
  
  # 确保 ident 是 subcluster
  Idents(obj) <- "subcluster"
  
  # JoinLayers（Seurat v5 必须）
  DefaultAssay(obj) <- "RNA"
  obj <- JoinLayers(obj)
  
  # 导出 marker
  markers <- FindAllMarkers(obj,
                            only.pos        = TRUE,
                            min.pct         = 0.25,
                            logfc.threshold = 0.25)
  
  write.csv(markers,
            file = file.path(out_dir, paste0(t$name, "_final_markers.csv")))
  
  cat("已导出：", file.path(out_dir, paste0(t$name, "_final_markers.csv")), "\n\n")
  rm(obj, markers)
}

cat("=== 全部导出完成 ===\n")


#######################做差异分析和富集图（3.3.5和3.3.6的内容）################################################
setwd("C:/GEOANALYSIS/MSCLN")
testAB.integrated <- get(load(file = "./saves/MSCLN注释后.Rdata"))

library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(pheatmap)
library(RColorBrewer)

# ============================================================
# 只保留 postMSCTd1 和 preMSCT 两组
# ============================================================
testAB.integrated <- subset(testAB.integrated,
                            subset = Group %in% c("preMSCT", "postMSCTd1"))
testAB.integrated$Group <- droplevels(factor(as.character(testAB.integrated$Group)))

# ============================================================
# 1. 提取平均表达值
# ============================================================
avg_expr <- AverageExpression(
  testAB.integrated,
  assay    = "RNA",
  group.by = c("clusters", "Group"),
  return.seurat = FALSE
)$RNA

# ============================================================
# 4. 整理列顺序（提前定义，两张热图共用）
# ============================================================
col_df <- data.frame(col_name = colnames(avg_expr)) %>%
  mutate(
    Group = sub(".*_", "", col_name),
    Cell  = sub("_[^_]+$", "", col_name)
  ) %>%
  arrange(Cell, Group)

# ============================================================
# 5. 构建顶部 annotation（两张热图共用）
# ============================================================
annotation_col <- data.frame(
  Group = col_df$Group,
  row.names = col_df$col_name
)

group_levels <- unique(col_df$Group)
group_colors <- setNames(
  c("#C0392B", "#D4AC0D")[seq_along(group_levels)],
  group_levels
)
annotation_colors <- list(Group = group_colors)

# gaps_col：每个细胞类型结束后插入间隔（两张热图共用）
cell_counts <- table(col_df$Cell)[unique(col_df$Cell)]
gaps_col    <- cumsum(cell_counts[-length(cell_counts)])

# ============================================================
# ===== 热图一：I型干扰素基因 =====
# ============================================================
all_gene_features <- c(
  "PARP14","PLSCR1","RTP4","LAP3","CXCL10","CXCL11","HERC6","IL15","DDX60","IRF2",
  "IRF1","CD74","GMPR","TRIM26","HLA-C","PSMB8","PSMB9","TAP1","CMTR1","NCOA7",
  "SAMD9","SAMD9L","TMEM140","PARP12","NUB1",
  "ELF1","EPSTI1","LPAR6","PSME1","PSME2","RNF31","IRF9","PSMA3","IFI27","B2M",
  "ISG20","IL4R","CNP","DHX58","IFI35","TRIM25","LGALS3BP","PROCR","OGFR","HELZ2",
  "BST2","MVB12A","IFI30","USP18","MX1",
  "ISG15","IFI44L","IFI44","GBP2","GBP4","CSF1","MOV10","TXNIP","ADAR","SELL",
  "CMPK2","RSAD2","EIF2AK2","PNPT1","NMI","IFIH1","CASP8","SP110","CCRL2","UBA7",
  "CD47","PARP9",
  "IL7","RIPK2","LY6E","TDRD7","TRIM14","IFITM2","IFITM1","IFITM3","IRF7","TRIM21",
  "TRIM5","UBE2L6","BATF2","CASP1","IFIT2","IFIT3","SLC25A28","C1S","STAT2","TRAFD1",
  "OAS1","OASL"
)

genes_use <- all_gene_features[all_gene_features %in% rownames(avg_expr)]
mat <- avg_expr[genes_use, col_df$col_name]

mat_scaled <- t(scale(t(mat)))
mat_scaled[is.nan(mat_scaled)] <- 0
mat_scaled <- pmin(pmax(mat_scaled, -6), 6)

# 基因分组间隔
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
gaps_row_ifn <- cumsum(gene_group_sizes[-length(gene_group_sizes)])

n_cols  <- ncol(mat_scaled)
n_genes <- nrow(mat_scaled)

pdf("./figures/I型干扰素基因热图.pdf",
    width  = max(14, n_cols * 0.35),
    height = max(10, n_genes * 0.18))

pheatmap(
  mat_scaled,
  color             = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
  breaks            = seq(-6, 6, length.out = 101),
  cluster_rows      = FALSE,
  cluster_cols      = FALSE,
  annotation_col    = annotation_col,
  annotation_colors = annotation_colors,
  gaps_row          = gaps_row_ifn,
  gaps_col          = gaps_col,
  show_colnames     = TRUE,
  show_rownames     = TRUE,
  fontsize_row      = 10,   # ← [可调] 行标签（基因名）字体大小
  fontsize_col      = 10,   # ← [可调] 列标签（细胞类型）字体大小
  angle_col         = 90,
  border_color      = NA,
  main              = "Type I Interferon Genes — postMSCTd1 vs preMSCT (Z-score)"
)

dev.off()
message("✅ 热图已保存至 ./figures/I型干扰素基因热图.pdf")

# ============================================================
# ===== 热图二：细胞因子基因 =====
# ============================================================
cytokine_genes <- c(
  "CSF1","TNFSF8","TNFSF4","IL10","IL19","IL24","TPO","IL1A","IL1B","IL1RN",
  "IL12A","TNFSF10","EGF","IL21","IFNG2","IL15","TSLP","IL5","IL4","IL13",
  "IL17B","PRL","LTA","TNF","VEGFA","IL6","HGF","IL7","IL33","IFNK",
  "TNFSF15","IL18","IL23A","IFNG","IL22","DCN","IGF1","IL17D","TNFSF11","IL27",
  "CTF1","IL34","IL17C","TNFSF12","NOG","EBI3","PSPN","TNFSF9","CD70","TNFSF14",
  "C3","RETN","TGFB1","IL11","LIF","OSM","CSF2","CXCL6","IFNE","IL17F","IL25"
)

genes_use3 <- cytokine_genes[cytokine_genes %in% rownames(avg_expr)]
cat("细胞因子基因找到：", length(genes_use3), "/", length(cytokine_genes), "\n")
cat("未找到：", setdiff(cytokine_genes, rownames(avg_expr)), "\n")

mat3 <- avg_expr[genes_use3, col_df$col_name]

mat_scaled3 <- t(scale(t(mat3)))
mat_scaled3[is.nan(mat_scaled3)] <- 0
mat_scaled3 <- pmin(pmax(mat_scaled3, -6), 6)

n_cols3  <- ncol(mat_scaled3)
n_genes3 <- nrow(mat_scaled3)

col_width  <- 0.30   # ← [可调] 每列宽度（英寸）
row_height <- 0.18   # ← [可调] 每行高度（英寸）
extra_w    <- 3.5    # ← [可调] 额外宽度（图例等）
extra_h    <- 5.5    # ← [可调] 额外高度（标题等）

fig_width3  <- n_cols3  * col_width  + extra_w
fig_height3 <- n_genes3 * row_height + extra_h

pdf("./figures/细胞因子基因热图.pdf",
    width  = fig_width3,
    height = fig_height3)

pheatmap(
  mat_scaled3,
  color             = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
  breaks            = seq(-6, 6, length.out = 101),
  cluster_rows      = FALSE,
  cluster_cols      = FALSE,
  annotation_col    = annotation_col,
  annotation_colors = annotation_colors,
  gaps_col          = gaps_col,
  show_colnames     = TRUE,
  show_rownames     = TRUE,
  fontsize_row      = 7,   # ← [可调] 行标签（基因名）字体大小
  fontsize_col      = 7,   # ← [可调] 列标签（细胞类型）字体大小
  angle_col         = 90,
  border_color      = NA,
  main              = "Cytokine Genes — postMSCTd1 vs preMSCT (Z-score)"
)

dev.off()
message("✅ 热图已保存至 ./figures/细胞因子基因热图.pdf")


#################################细胞间通讯（3.3.7章）###############################################
#先加载需要的包
library(Seurat)
library(multtest)
library(dplyr)
library(ggplot2)
library(patchwork)
library(tidyverse)
library(presto)
library(CellChat)
library(ggalluvial)
library(svglite)
library(NMF)
library(future)
library(celldex)
library(SummarizedExperiment)
library(scater)
library(cowplot)
library(harmony)
library(monocle)
library(uwot)
library(ComplexHeatmap)

#读取分析后数据
setwd("C:/GEOANALYSIS/MSCLN")

#创建输出目录
out_dir <- "./output/cellchat"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
testAB.integrated <- get(load(file = "./saves/MSCLN注释后.Rdata"))

#分离出要比较的组别
Idents(testAB.integrated) <- "Group"
testAB.integrated.0d <- subset(testAB.integrated,idents=c("preMSCT"),invert = FALSE)
testAB.integrated.7d <- subset(testAB.integrated,idents=c("postMSCTd7"),invert = FALSE)
testAB.integrated.1d <- subset(testAB.integrated,idents=c("postMSCTd1"),invert = FALSE)
testAB.integrated.30d <- subset(testAB.integrated,idents=c("postMSCTm1"),invert = FALSE)

# Seurat v5 subset后layers会被拆分，需要JoinLayers合并为单一data layer
testAB.integrated.0d <- JoinLayers(testAB.integrated.0d, assay = "RNA")
testAB.integrated.7d <- JoinLayers(testAB.integrated.7d, assay = "RNA")
testAB.integrated.1d <- JoinLayers(testAB.integrated.1d, assay = "RNA")
testAB.integrated.30d <- JoinLayers(testAB.integrated.30d, assay = "RNA")

#提出需要的0d数据
data.input  <- LayerData(testAB.integrated.0d, assay = "RNA", layer = "data")
identity = data.frame(group =testAB.integrated.0d$clusters, row.names = names(testAB.integrated.0d$clusters)) 
unique(identity$group) # check the cell labels

#创建cellchat对象0d
cellchat <- createCellChat(object = data.input)

#把metadata信息加到CellChat0d对象中
cellchat <- addMeta(cellchat, meta = identity, meta.name = "labels")
cellchat <- setIdent(cellchat, ident.use = "labels") # set "labels" as default cell identity
levels(cellchat@idents) # show factor levels of the cell labels
groupSize <- as.numeric(table(cellchat@idents))

#加载与设定需要的CellChatDB数据库0d
CellChatDB <- CellChatDB.human
cellchat@DB <- CellChatDB # set the used database in the object

#预处理表达数据以进行细胞间相互作用分析0d
cellchat <- subsetData(cellchat) # subset the expression data of signaling genes for saving computation cost
cellchat <- identifyOverExpressedGenes(cellchat) 
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- projectData(cellchat, PPI.human)

#取某一组别后，有些细胞没有，所以需要去掉没有的部分0d
cellchat@meta$labels = droplevels(cellchat@meta$labels, exclude = setdiff(levels(cellchat@meta$labels), unique(cellchat@meta$labels)))
cellchat@idents = droplevels(cellchat@idents, exclude = setdiff(levels(cellchat@idents),unique(cellchat@idents)))

#推断细胞间相互作用网络与分析0d
cellchat <- computeCommunProb(cellchat, raw.use = T)
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

#获取所有的配受体对以及其通讯概率0d
df.net <- subsetCommunication(cellchat)
#以通路为单位提取通讯信息0d
df.pathway = subsetCommunication(cellchat,slot.name = "netP")

write.csv(df.net, file.path(out_dir, "0d-LN细胞间相互作用.csv"),quote = F,sep = ',')
write.csv(df.pathway, file.path(out_dir, "0d-LN细胞间相互作用-以通路为特征.csv"),quote = F,sep = ',')

#分析胞间通讯网络0d
cellchat <- netAnalysis_computeCentrality(cellchat) 
selectK(cellchat, pattern = "outgoing")
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "outgoing", k = 4) #这里根据上面的结果设置pattern为4，因为两种score都在7的时候下降很多
cellchat.0d <- cellchat
saveRDS(cellchat.0d, file = file.path(out_dir, "cellchat-LN-0d.rds"))

#提出需要的7d数据
data.input  <- LayerData(testAB.integrated.7d, assay = "RNA", layer = "data")
identity = data.frame(group =testAB.integrated.7d$clusters, row.names = names(testAB.integrated.7d$clusters)) 
unique(identity$group) # check the cell labels

#创建cellchat对象7d
cellchat <- createCellChat(object = data.input)

#把metadata信息加到CellChat7d对象中
cellchat <- addMeta(cellchat, meta = identity, meta.name = "labels")
cellchat <- setIdent(cellchat, ident.use = "labels") # set "labels" as default cell identity
levels(cellchat@idents) # show factor levels of the cell labels
groupSize <- as.numeric(table(cellchat@idents))

#加载与设定需要的CellChatDB数据库7d
CellChatDB <- CellChatDB.human
cellchat@DB <- CellChatDB # set the used database in the object

#预处理表达数据以进行细胞间相互作用分析7d
cellchat <- subsetData(cellchat) # subset the expression data of signaling genes for saving computation cost
cellchat <- identifyOverExpressedGenes(cellchat) 
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- projectData(cellchat, PPI.human)

#取某一组别后，有些细胞没有，所以需要去掉没有的部分7d
cellchat@meta$labels = droplevels(cellchat@meta$labels, exclude = setdiff(levels(cellchat@meta$labels), unique(cellchat@meta$labels)))
cellchat@idents = droplevels(cellchat@idents, exclude = setdiff(levels(cellchat@idents),unique(cellchat@idents)))

#推断细胞间相互作用网络与分析7d
cellchat <- computeCommunProb(cellchat, raw.use = T)
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

#获取所有的配受体对以及其通讯概率7d
df.net <- subsetCommunication(cellchat)
#以通路为单位提取通讯信息7d
df.pathway = subsetCommunication(cellchat,slot.name = "netP")

write.csv(df.net, file.path(out_dir, "7d-LN细胞间相互作用.csv"),quote = F,sep = ',')
write.csv(df.pathway, file.path(out_dir, "7d-LN细胞间相互作用-以通路为特征.csv"),quote = F,sep = ',')

#分析胞间通讯网络7d
cellchat <- netAnalysis_computeCentrality(cellchat) 
selectK(cellchat, pattern = "outgoing")
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "outgoing", k = 3) #这里根据上面的结果设置pattern为3，因为两种score都在7的时候下降很多
cellchat.7d <- cellchat
saveRDS(cellchat.7d, file = file.path(out_dir, "cellchat-LN-7d.rds"))

#提出需要的1d数据
data.input  <- LayerData(testAB.integrated.1d, assay = "RNA", layer = "data")
identity = data.frame(group =testAB.integrated.1d$clusters, row.names = names(testAB.integrated.1d$clusters)) 
unique(identity$group) # check the cell labels

#创建cellchat对象1d
cellchat <- createCellChat(object = data.input)

#把metadata信息加到CellChat1d对象中
cellchat <- addMeta(cellchat, meta = identity, meta.name = "labels")
cellchat <- setIdent(cellchat, ident.use = "labels") # set "labels" as default cell identity
levels(cellchat@idents) # show factor levels of the cell labels
groupSize <- as.numeric(table(cellchat@idents))

#加载与设定需要的CellChatDB数据库1d
CellChatDB <- CellChatDB.human
cellchat@DB <- CellChatDB # set the used database in the object

#预处理表达数据以进行细胞间相互作用分析1d
cellchat <- subsetData(cellchat) # subset the expression data of signaling genes for saving computation cost
cellchat <- identifyOverExpressedGenes(cellchat) 
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- projectData(cellchat, PPI.human)

#取某一组别后，有些细胞没有，所以需要去掉没有的部分1d
cellchat@meta$labels = droplevels(cellchat@meta$labels, exclude = setdiff(levels(cellchat@meta$labels), unique(cellchat@meta$labels)))
cellchat@idents = droplevels(cellchat@idents, exclude = setdiff(levels(cellchat@idents),unique(cellchat@idents)))

#推断细胞间相互作用网络与分析1d
cellchat <- computeCommunProb(cellchat, raw.use = T)
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

#获取所有的配受体对以及其通讯概率1d
df.net <- subsetCommunication(cellchat)
#以通路为单位提取通讯信息1d
df.pathway = subsetCommunication(cellchat,slot.name = "netP")

write.csv(df.net, file.path(out_dir, "1d-LN细胞间相互作用.csv"),quote = F,sep = ',')
write.csv(df.pathway, file.path(out_dir, "1d-LN细胞间相互作用-以通路为特征.csv"),quote = F,sep = ',')

#分析胞间通讯网络1d
cellchat <- netAnalysis_computeCentrality(cellchat) 
selectK(cellchat, pattern = "outgoing")
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "outgoing", k = 3) #这里根据上面的结果设置pattern为3，因为两种score都在7的时候下降很多
cellchat.1d <- cellchat
saveRDS(cellchat.1d, file = file.path(out_dir, "cellchat-LN-1d.rds"))

#提出需要的30d数据
data.input  <- LayerData(testAB.integrated.30d, assay = "RNA", layer = "data")
identity = data.frame(group =testAB.integrated.30d$clusters, row.names = names(testAB.integrated.30d$clusters)) 
unique(identity$group) # check the cell labels

#创建cellchat对象30d
cellchat <- createCellChat(object = data.input)

#把metadata信息加到CellChat30d对象中
cellchat <- addMeta(cellchat, meta = identity, meta.name = "labels")
cellchat <- setIdent(cellchat, ident.use = "labels") # set "labels" as default cell identity
levels(cellchat@idents) # show factor levels of the cell labels
groupSize <- as.numeric(table(cellchat@idents))

#加载与设定需要的CellChatDB数据库30d
CellChatDB <- CellChatDB.human
cellchat@DB <- CellChatDB # set the used database in the object

#预处理表达数据以进行细胞间相互作用分析30d
cellchat <- subsetData(cellchat) # subset the expression data of signaling genes for saving computation cost
cellchat <- identifyOverExpressedGenes(cellchat) 
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- projectData(cellchat, PPI.human)

#取某一组别后，有些细胞没有，所以需要去掉没有的部分30d
cellchat@meta$labels = droplevels(cellchat@meta$labels, exclude = setdiff(levels(cellchat@meta$labels), unique(cellchat@meta$labels)))
cellchat@idents = droplevels(cellchat@idents, exclude = setdiff(levels(cellchat@idents),unique(cellchat@idents)))

#推断细胞间相互作用网络与分析30d
cellchat <- computeCommunProb(cellchat, raw.use = T)
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

#获取所有的配受体对以及其通讯概率30d
df.net <- subsetCommunication(cellchat)
#以通路为单位提取通讯信息30d
df.pathway = subsetCommunication(cellchat,slot.name = "netP")

write.csv(df.net, file.path(out_dir, "30d-LN细胞间相互作用.csv"),quote = F,sep = ',')
write.csv(df.pathway, file.path(out_dir, "30d-LN细胞间相互作用-以通路为特征.csv"),quote = F,sep = ',')

#分析胞间通讯网络30d
cellchat <- netAnalysis_computeCentrality(cellchat) 
selectK(cellchat, pattern = "outgoing")
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "outgoing", k = 4) #这里根据上面的结果设置pattern为4，因为两种score都在7的时候下降很多
cellchat.30d <- cellchat
saveRDS(cellchat.30d, file = file.path(out_dir, "cellchat-LN-30d.rds"))

#====================================================================================
rds_dir <- "./output/cellchat"

# 通用ps保存函数
ps <- function(filename, plot = FALSE, w = 18, h = 9) {
  if (is.object(plot)) {
    print(plot)
  }
  plot <- recordPlot()
  pdf(file = filename, onefile = T, width = w, height = h)
  replayPlot(plot)
  dev.off()
}

# 气泡图保存的核心函数，避免重复代码
save_bubble <- function(cellchat, object.list, net.up, net.down, out_dir) {
  pairLR.use.up  <- net.up[,  "interaction_name", drop = F]
  pairLR.use.down <- net.down[, "interaction_name", drop = F]
  
  neu_list <- list(
    "CAMP+LTF+LCN2 Neu",
    "FCGR3B+GOS2+ Neu",
    "LCN2+CAMP+DEFA3+LTF+ LDN",
    "DEFA3+PDE4D+ LDN"
  )
  
  for (neu in neu_list) {
    tryCatch({
      p1 <- netVisual_bubble(cellchat, pairLR.use = pairLR.use.up,   sources.use = neu,      targets.use = c(1:20), comparison = c(1,2), angle.x = 90, remove.isolate = T, title.name = paste0("Up-regulated signaling in ",   names(object.list)[2]))
      p2 <- netVisual_bubble(cellchat, pairLR.use = pairLR.use.down,  sources.use = neu,      targets.use = c(1:20), comparison = c(1,2), angle.x = 90, remove.isolate = T, title.name = paste0("Down-regulated signaling in ", names(object.list)[2]))
      p3 <- netVisual_bubble(cellchat, pairLR.use = pairLR.use.up,   sources.use = c(1:20),  targets.use = neu,     comparison = c(1,2), angle.x = 90, remove.isolate = T, title.name = paste0("Up-regulated signaling in ",   names(object.list)[2]))
      p4 <- netVisual_bubble(cellchat, pairLR.use = pairLR.use.down,  sources.use = c(1:20),  targets.use = neu,     comparison = c(1,2), angle.x = 90, remove.isolate = T, title.name = paste0("Down-regulated signaling in ", names(object.list)[2]))
      ps(file.path(out_dir, paste0(neu, "作为发出细胞和接受细胞时的细胞通讯差异情况.pdf")),
         plot = p1 + p2 + p3 + p4, w = 20, h = 25)
    }, error = function(e) { print(paste(neu, "bubble error:", e$message)) })
  }
}

#====================================================================================
#第0天与第1天的比较
out_dir <- "./output/cellchat/0d_vs_1d"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

cellchat.0d <- readRDS(file.path(rds_dir, "cellchat-LN-0d.rds"))
cellchat.1d <- readRDS(file.path(rds_dir, "cellchat-LN-1d.rds"))
list <- sort(unique(cellchat.1d@idents))
cellchat.0d <- subsetCellChat(object = cellchat.0d, idents.use = list)
object.list <- list(Pre = cellchat.0d, Post = cellchat.1d)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))
group_names <- c("Pre", "Post")
pathway_union <- purrr::map(object.list, ~ .x@netP$pathways) %>%
  purrr::reduce(union) %>% unique()

# 中性粒细胞 diffInteraction 图
ps_w18h18 <- function(filename) ps(filename, w = 18, h = 18)
par(mfrow = c(2, 2), xpd = TRUE)
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", sources.use = "CAMP+LTF+LCN2 Neu")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", sources.use = "LCN2+CAMP+DEFA3+LTF+ LDN")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", sources.use = "FCGR3B+GOS2+ Neu")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", sources.use = "DEFA3+PDE4D+ LDN")
ps(file.path(out_dir, "02.中性粒细胞作为输出细胞时的细胞通讯差异情况.pdf"), w = 18, h = 18)

par(mfrow = c(2, 2), xpd = TRUE)
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", targets.use = "CAMP+LTF+LCN2 Neu")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", targets.use = "LCN2+CAMP+DEFA3+LTF+ LDN")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", targets.use = "FCGR3B+GOS2+ Neu")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", targets.use = "DEFA3+PDE4D+ LDN")
ps(file.path(out_dir, "02.中性粒细胞作为接受细胞时的细胞通讯差异情况.pdf"), w = 18, h = 18)

# 热图
netVisual_heatmap(cellchat, measure = "weight")
ps(file.path(out_dir, "02.需要的热图.pdf"), w = 12, h = 9)

# rankNet
gg1 <- rankNet(cellchat, mode = "comparison", stacked = T, do.stat = T)
gg2 <- rankNet(cellchat, mode = "comparison", stacked = F, do.stat = T)
ps(file.path(out_dir, "01.rankNet.pdf"), plot = gg1 + gg2, w = 12, h = 8)

# signalingRole 热图
i <- 1
cellchat.0d <- readRDS(file.path(rds_dir, "cellchat-LN-0d.rds"))
cellchat.1d <- readRDS(file.path(rds_dir, "cellchat-LN-1d.rds"))
object.list <- list(Pre = cellchat.0d, Post = cellchat.1d)
tryCatch({
  ht1 <- netAnalysis_signalingRole_heatmap(object.list[[i]],   pattern = "all", signaling = pathway_union, title = names(object.list)[i],   width = 10, height = 20, color.heatmap = "OrRd")
  ht2 <- netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "all", signaling = pathway_union, title = names(object.list)[i+1], width = 10, height = 20, color.heatmap = "OrRd")
  ht1 + ht2
  ps(file.path(out_dir, "06.signalingRole_heatmap_all.pdf"), w = 20, h = 20)
}, error = function(e) { print(paste("signalingRole_heatmap error:", e$message)) })

# 气泡图（上下调配受体对）
pos.dataset <- "Post"
features.name <- pos.dataset
cellchat <- identifyOverExpressedGenes(cellchat, group.dataset = "datasets", pos.dataset = pos.dataset,
                                       features.name = features.name, only.pos = FALSE,
                                       thresh.pc = 0.1, thresh.fc = 0.1, thresh.p = 1)
net <- netMappingDEG(cellchat, features.name = features.name)
write.csv(net, file.path(out_dir, "0dvs1d-细胞间相互作用.csv"), quote = F)
net.up   <- subsetCommunication(cellchat, net = net, datasets = "Post", ligand.logFC =  0.2, receptor.logFC = NULL)
net.down <- subsetCommunication(cellchat, net = net, datasets = "Pre",  ligand.logFC = -0.1, receptor.logFC = -0.1)
save_bubble(cellchat, object.list, net.up, net.down, out_dir)

saveRDS(cellchat, file.path(out_dir, "cellchat-1dvs0d.rds"))

#====================================================================================
#第0天与第7天的比较
out_dir <- "./output/cellchat/0d_vs_7d"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

cellchat.0d <- readRDS(file.path(rds_dir, "cellchat-LN-0d.rds"))
cellchat.7d <- readRDS(file.path(rds_dir, "cellchat-LN-7d.rds"))
list <- sort(unique(cellchat.7d@idents))
cellchat.0d <- subsetCellChat(object = cellchat.0d, idents.use = list)
object.list <- list(Pre = cellchat.0d, Post = cellchat.7d)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))
group_names <- c("Pre", "Post")
pathway_union <- purrr::map(object.list, ~ .x@netP$pathways) %>%
  purrr::reduce(union) %>% unique()

par(mfrow = c(2, 2), xpd = TRUE)
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", sources.use = "CAMP+LTF+LCN2 Neu")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", sources.use = "LCN2+CAMP+DEFA3+LTF+ LDN")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", sources.use = "FCGR3B+GOS2+ Neu")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", sources.use = "DEFA3+PDE4D+ LDN")
ps(file.path(out_dir, "02.中性粒细胞作为输出细胞时的细胞通讯差异情况.pdf"), w = 18, h = 18)

par(mfrow = c(2, 2), xpd = TRUE)
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", targets.use = "CAMP+LTF+LCN2 Neu")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", targets.use = "LCN2+CAMP+DEFA3+LTF+ LDN")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", targets.use = "FCGR3B+GOS2+ Neu")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", targets.use = "DEFA3+PDE4D+ LDN")
ps(file.path(out_dir, "02.中性粒细胞作为接受细胞时的细胞通讯差异情况.pdf"), w = 18, h = 18)

netVisual_heatmap(cellchat, measure = "weight")
ps(file.path(out_dir, "02.需要的热图.pdf"), w = 12, h = 9)

gg1 <- rankNet(cellchat, mode = "comparison", stacked = T, do.stat = T)
gg2 <- rankNet(cellchat, mode = "comparison", stacked = F, do.stat = T)
ps(file.path(out_dir, "01.rankNet.pdf"), plot = gg1 + gg2, w = 12, h = 8)

i <- 1
cellchat.0d <- readRDS(file.path(rds_dir, "cellchat-LN-0d.rds"))
cellchat.7d <- readRDS(file.path(rds_dir, "cellchat-LN-7d.rds"))
object.list <- list(Pre = cellchat.0d, Post = cellchat.7d)
tryCatch({
  ht1 <- netAnalysis_signalingRole_heatmap(object.list[[i]],   pattern = "all", signaling = pathway_union, title = names(object.list)[i],   width = 10, height = 20, color.heatmap = "OrRd")
  ht2 <- netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "all", signaling = pathway_union, title = names(object.list)[i+1], width = 10, height = 20, color.heatmap = "OrRd")
  ht1 + ht2
  ps(file.path(out_dir, "06.signalingRole_heatmap_all.pdf"), w = 20, h = 20)
}, error = function(e) { print(paste("signalingRole_heatmap error:", e$message)) })

pos.dataset <- "Post"
features.name <- pos.dataset
cellchat <- identifyOverExpressedGenes(cellchat, group.dataset = "datasets", pos.dataset = pos.dataset,
                                       features.name = features.name, only.pos = FALSE,
                                       thresh.pc = 0.1, thresh.fc = 0.1, thresh.p = 1)
net <- netMappingDEG(cellchat, features.name = features.name)
write.csv(net, file.path(out_dir, "0dvs7d-细胞间相互作用.csv"), quote = F)
net.up   <- subsetCommunication(cellchat, net = net, datasets = "Post", ligand.logFC =  0.2, receptor.logFC = NULL)
net.down <- subsetCommunication(cellchat, net = net, datasets = "Pre",  ligand.logFC = -0.1, receptor.logFC = -0.1)
save_bubble(cellchat, object.list, net.up, net.down, out_dir)

saveRDS(cellchat, file.path(out_dir, "cellchat-7dvs0d.rds"))

#====================================================================================
#第0天与第30天的比较
out_dir <- "./output/cellchat/0d_vs_30d"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

cellchat.0d  <- readRDS(file.path(rds_dir, "cellchat-LN-0d.rds"))
cellchat.30d <- readRDS(file.path(rds_dir, "cellchat-LN-30d.rds"))
list <- sort(unique(cellchat.30d@idents))
cellchat.0d <- subsetCellChat(object = cellchat.0d, idents.use = list)
object.list <- list(Pre = cellchat.0d, Post = cellchat.30d)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))
group_names <- c("Pre", "Post")
pathway_union <- purrr::map(object.list, ~ .x@netP$pathways) %>%
  purrr::reduce(union) %>% unique()

par(mfrow = c(2, 2), xpd = TRUE)
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", sources.use = "CAMP+LTF+LCN2 Neu")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", sources.use = "LCN2+CAMP+DEFA3+LTF+ LDN")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", sources.use = "FCGR3B+GOS2+ Neu")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", sources.use = "DEFA3+PDE4D+ LDN")
ps(file.path(out_dir, "02.中性粒细胞作为输出细胞时的细胞通讯差异情况.pdf"), w = 18, h = 18)

par(mfrow = c(2, 2), xpd = TRUE)
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", targets.use = "CAMP+LTF+LCN2 Neu")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", targets.use = "LCN2+CAMP+DEFA3+LTF+ LDN")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", targets.use = "FCGR3B+GOS2+ Neu")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", targets.use = "DEFA3+PDE4D+ LDN")
ps(file.path(out_dir, "02.中性粒细胞作为接受细胞时的细胞通讯差异情况.pdf"), w = 18, h = 18)

netVisual_heatmap(cellchat, measure = "weight")
ps(file.path(out_dir, "02.需要的热图.pdf"), w = 12, h = 9)

gg1 <- rankNet(cellchat, mode = "comparison", stacked = T, do.stat = T)
gg2 <- rankNet(cellchat, mode = "comparison", stacked = F, do.stat = T)
ps(file.path(out_dir, "01.rankNet.pdf"), plot = gg1 + gg2, w = 12, h = 8)

i <- 1
cellchat.0d  <- readRDS(file.path(rds_dir, "cellchat-LN-0d.rds"))
cellchat.30d <- readRDS(file.path(rds_dir, "cellchat-LN-30d.rds"))
object.list <- list(Pre = cellchat.0d, Post = cellchat.30d)
tryCatch({
  ht1 <- netAnalysis_signalingRole_heatmap(object.list[[i]],   pattern = "all", signaling = pathway_union, title = names(object.list)[i],   width = 10, height = 20, color.heatmap = "OrRd")
  ht2 <- netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "all", signaling = pathway_union, title = names(object.list)[i+1], width = 10, height = 20, color.heatmap = "OrRd")
  ht1 + ht2
  ps(file.path(out_dir, "06.signalingRole_heatmap_all.pdf"), w = 20, h = 20)
}, error = function(e) { print(paste("signalingRole_heatmap error:", e$message)) })

pos.dataset <- "Post"
features.name <- pos.dataset
cellchat <- identifyOverExpressedGenes(cellchat, group.dataset = "datasets", pos.dataset = pos.dataset,
                                       features.name = features.name, only.pos = FALSE,
                                       thresh.pc = 0.1, thresh.fc = 0.1, thresh.p = 1)
net <- netMappingDEG(cellchat, features.name = features.name)
write.csv(net, file.path(out_dir, "0dvs30d-细胞间相互作用.csv"), quote = F)
net.up   <- subsetCommunication(cellchat, net = net, datasets = "Post", ligand.logFC =  0.2, receptor.logFC = NULL)
net.down <- subsetCommunication(cellchat, net = net, datasets = "Pre",  ligand.logFC = -0.1, receptor.logFC = -0.1)
save_bubble(cellchat, object.list, net.up, net.down, out_dir)

saveRDS(cellchat, file.path(out_dir, "cellchat-30dvs0d.rds"))

#====================================================================================
#第1天与第7天的比较
out_dir <- "./output/cellchat/1d_vs_7d"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

cellchat.1d <- readRDS(file.path(rds_dir, "cellchat-LN-1d.rds"))
cellchat.7d <- readRDS(file.path(rds_dir, "cellchat-LN-7d.rds"))
list <- sort(unique(cellchat.1d@idents))
cellchat.7d <- subsetCellChat(object = cellchat.7d, idents.use = list)
object.list <- list(Pre = cellchat.1d, Post = cellchat.7d)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))
group_names <- c("Pre", "Post")
pathway_union <- purrr::map(object.list, ~ .x@netP$pathways) %>%
  purrr::reduce(union) %>% unique()

par(mfrow = c(2, 2), xpd = TRUE)
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", sources.use = "CAMP+LTF+LCN2 Neu")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", sources.use = "LCN2+CAMP+DEFA3+LTF+ LDN")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", sources.use = "FCGR3B+GOS2+ Neu")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", sources.use = "DEFA3+PDE4D+ LDN")
ps(file.path(out_dir, "02.中性粒细胞作为输出细胞时的细胞通讯差异情况.pdf"), w = 18, h = 18)

par(mfrow = c(2, 2), xpd = TRUE)
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", targets.use = "CAMP+LTF+LCN2 Neu")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", targets.use = "LCN2+CAMP+DEFA3+LTF+ LDN")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", targets.use = "FCGR3B+GOS2+ Neu")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", targets.use = "DEFA3+PDE4D+ LDN")
ps(file.path(out_dir, "02.中性粒细胞作为接受细胞时的细胞通讯差异情况.pdf"), w = 18, h = 18)

netVisual_heatmap(cellchat, measure = "weight")
ps(file.path(out_dir, "02.需要的热图.pdf"), w = 12, h = 9)

gg1 <- rankNet(cellchat, mode = "comparison", stacked = T, do.stat = T)
gg2 <- rankNet(cellchat, mode = "comparison", stacked = F, do.stat = T)
ps(file.path(out_dir, "01.rankNet.pdf"), plot = gg1 + gg2, w = 12, h = 8)

i <- 1
cellchat.1d <- readRDS(file.path(rds_dir, "cellchat-LN-1d.rds"))
cellchat.7d <- readRDS(file.path(rds_dir, "cellchat-LN-7d.rds"))
object.list <- list(Pre = cellchat.1d, Post = cellchat.7d)
tryCatch({
  ht1 <- netAnalysis_signalingRole_heatmap(object.list[[i]],   pattern = "all", signaling = pathway_union, title = names(object.list)[i],   width = 10, height = 20, color.heatmap = "OrRd")
  ht2 <- netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "all", signaling = pathway_union, title = names(object.list)[i+1], width = 10, height = 20, color.heatmap = "OrRd")
  ht1 + ht2
  ps(file.path(out_dir, "06.signalingRole_heatmap_all.pdf"), w = 20, h = 20)
}, error = function(e) { print(paste("signalingRole_heatmap error:", e$message)) })

pos.dataset <- "Post"
features.name <- pos.dataset
cellchat <- identifyOverExpressedGenes(cellchat, group.dataset = "datasets", pos.dataset = pos.dataset,
                                       features.name = features.name, only.pos = FALSE,
                                       thresh.pc = 0.1, thresh.fc = 0.1, thresh.p = 1)
net <- netMappingDEG(cellchat, features.name = features.name)
write.csv(net, file.path(out_dir, "1dvs7d-细胞间相互作用.csv"), quote = F)
net.up   <- subsetCommunication(cellchat, net = net, datasets = "Post", ligand.logFC =  0.2, receptor.logFC = NULL)
net.down <- subsetCommunication(cellchat, net = net, datasets = "Pre",  ligand.logFC = -0.1, receptor.logFC = -0.1)
save_bubble(cellchat, object.list, net.up, net.down, out_dir)

saveRDS(cellchat, file.path(out_dir, "cellchat-7dvs1d.rds"))

#====================================================================================
#第7天与第30天的比较
out_dir <- "./output/cellchat/7d_vs_30d"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

cellchat.7d  <- readRDS(file.path(rds_dir, "cellchat-LN-7d.rds"))
cellchat.30d <- readRDS(file.path(rds_dir, "cellchat-LN-30d.rds"))
list <- sort(unique(cellchat.30d@idents))
cellchat.7d <- subsetCellChat(object = cellchat.7d, idents.use = list)
object.list <- list(Pre = cellchat.7d, Post = cellchat.30d)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))
group_names <- c("Pre", "Post")
pathway_union <- purrr::map(object.list, ~ .x@netP$pathways) %>%
  purrr::reduce(union) %>% unique()

par(mfrow = c(2, 2), xpd = TRUE)
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", sources.use = "CAMP+LTF+LCN2 Neu")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", sources.use = "LCN2+CAMP+DEFA3+LTF+ LDN")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", sources.use = "FCGR3B+GOS2+ Neu")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", sources.use = "DEFA3+PDE4D+ LDN")
ps(file.path(out_dir, "02.中性粒细胞作为输出细胞时的细胞通讯差异情况.pdf"), w = 18, h = 18)

par(mfrow = c(2, 2), xpd = TRUE)
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", targets.use = "CAMP+LTF+LCN2 Neu")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", targets.use = "LCN2+CAMP+DEFA3+LTF+ LDN")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", targets.use = "FCGR3B+GOS2+ Neu")
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", targets.use = "DEFA3+PDE4D+ LDN")
ps(file.path(out_dir, "02.中性粒细胞作为接受细胞时的细胞通讯差异情况.pdf"), w = 18, h = 18)

netVisual_heatmap(cellchat, measure = "weight")
ps(file.path(out_dir, "02.需要的热图.pdf"), w = 12, h = 9)

gg1 <- rankNet(cellchat, mode = "comparison", stacked = T, do.stat = T)
gg2 <- rankNet(cellchat, mode = "comparison", stacked = F, do.stat = T)
ps(file.path(out_dir, "01.rankNet.pdf"), plot = gg1 + gg2, w = 12, h = 8)

i <- 1
cellchat.7d  <- readRDS(file.path(rds_dir, "cellchat-LN-7d.rds"))
cellchat.30d <- readRDS(file.path(rds_dir, "cellchat-LN-30d.rds"))
object.list <- list(Pre = cellchat.7d, Post = cellchat.30d)
tryCatch({
  ht1 <- netAnalysis_signalingRole_heatmap(object.list[[i]],   pattern = "all", signaling = pathway_union, title = names(object.list)[i],   width = 10, height = 20, color.heatmap = "OrRd")
  ht2 <- netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "all", signaling = pathway_union, title = names(object.list)[i+1], width = 10, height = 20, color.heatmap = "OrRd")
  ht1 + ht2
  ps(file.path(out_dir, "06.signalingRole_heatmap_all.pdf"), w = 20, h = 20)
}, error = function(e) { print(paste("signalingRole_heatmap error:", e$message)) })

pos.dataset <- "Post"
features.name <- pos.dataset
cellchat <- identifyOverExpressedGenes(cellchat, group.dataset = "datasets", pos.dataset = pos.dataset,
                                       features.name = features.name, only.pos = FALSE,
                                       thresh.pc = 0.1, thresh.fc = 0.1, thresh.p = 1)
net <- netMappingDEG(cellchat, features.name = features.name)
write.csv(net, file.path(out_dir, "7dvs30d-细胞间相互作用.csv"), quote = F)
net.up   <- subsetCommunication(cellchat, net = net, datasets = "Post", ligand.logFC =  0.2, receptor.logFC = NULL)
net.down <- subsetCommunication(cellchat, net = net, datasets = "Pre",  ligand.logFC = -0.1, receptor.logFC = -0.1)
save_bubble(cellchat, object.list, net.up, net.down, out_dir)

saveRDS(cellchat, file.path(out_dir, "cellchat-30dvs7d.rds"))

# ============================================================
# Monocle2 拟时序分析 3.3.8章节
# ============================================================
# ── 1. 载入R包 ───────────────────────────────────────────────
library(Seurat)
library(dplyr)
library(ggplot2)
library(monocle)      # Monocle 2
library(Matrix)
library(igraph)

# ── 2. 设置工作目录 & 输出文件夹 ─────────────────────────────
setwd("C:/GEOANALYSIS/MSCLN")
output_dir <- "./output/monocle_pseudotime"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# ── 3. 读取原始 Seurat 对象 ────────────────────────────────
testAB.integrated <- get(load(file = "./saves/MSCLN注释后.Rdata"))

# ── 4. 提取目标细胞亚群（4个 Neu/LDN 群） ───────────────────
Idents(testAB.integrated) <- "clusters"
target_cells <- c(
  "CAMP+LTF+LCN2 Neu",
  "FCGR3B+GOS2+ Neu",
  "LCN2+CAMP+DEFA3+LTF+ LDN",
  "DEFA3+PDE4D+ LDN"
)
sub_obj <- subset(testAB.integrated, idents = target_cells)
cat("提取后细胞数:", ncol(sub_obj), "\n")

# ── 5. 提取 counts 矩阵 (Seurat V5) ─────────────────────────
DefaultAssay(sub_obj) <- "RNA"
sub_obj <- JoinLayers(sub_obj)
count_mat <- as(as.matrix(sub_obj@assays$RNA$counts), "sparseMatrix")

# ── 6. 构建 CellDataSet ─────────────────────────────────────
pd <- new("AnnotatedDataFrame", data = sub_obj@meta.data)
fd <- new("AnnotatedDataFrame",
          data = data.frame(gene_short_name = rownames(count_mat),
                            row.names = rownames(count_mat)))
mycds <- newCellDataSet(count_mat,
                        phenoData = pd,
                        featureData = fd,
                        expressionFamily = negbinomial.size())

# ── 7. 预处理 ───────────────────────────────────────────────
mycds <- estimateSizeFactors(mycds)
mycds <- estimateDispersions(mycds, cores = 8, relative_expr = TRUE)
mycds <- detectGenes(mycds, min_expr = 0.1)

# ── 8. 激进降采样 + 严格限制高变基因（解决 C stack） ───────────
set.seed(42)
meta <- pData(mycds)
max_per_group <- 1000          # ← 极致降采样
keep_cells <- c()

for (ct in unique(meta$clusters)) {
  cells_in_group <- rownames(meta[meta$clusters == ct, ])
  n <- length(cells_in_group)
  if (n > max_per_group) {
    cells_in_group <- sample(cells_in_group, max_per_group)
  }
  keep_cells <- c(keep_cells, cells_in_group)
}

mycds_sub <- mycds[, keep_cells]
cat("降采样后细胞数:", ncol(mycds_sub), "\n")
print(table(pData(mycds_sub)$clusters))

# 严格限制 top 500 高变基因
disp_table <- dispersionTable(mycds_sub)
disp_genes <- subset(disp_table,
                     mean_expression >= 0.1 &
                       dispersion_empirical >= 1 * dispersion_fit)$gene_id

disp_genes <- head(
  disp_genes[order(-disp_table$dispersion_empirical[match(disp_genes, disp_table$gene_id)])],
  500
)

mycds_sub <- setOrderingFilter(mycds_sub, disp_genes)
cat("用于排序的高变基因数:", length(disp_genes), "\n")

# ── 9. igraph 2.0.3 兼容补丁（只需 dfs） ─────────────────────
original_dfs <- igraph::dfs
patched_dfs <- function(graph, root, neimode = NULL, mode = "out", ...) {
  if (!is.null(neimode)) mode <- neimode
  original_dfs(graph, root = root, mode = mode, ...)
}
assignInNamespace("dfs", patched_dfs, ns = "igraph")
cat("✅ igraph dfs 补丁已加载\n")

# ── 10. 降维 & 排序（关键参数已极致优化） ────────────────────
mycds_sub <- reduceDimension(mycds_sub,
                             max_components = 2,
                             method = "DDRTree",
                             ncenter = 300,          # ← 关键！
                             verbose = TRUE)

mycds_sub <- orderCells(mycds_sub)
cat("🎉 orderCells 执行成功！\n")

# ── 11. 轨迹图导出 ───────────────────────────────────────────
pdf(file = file.path(output_dir, "01_trajectory_overview.pdf"),
    width = 14, height = 9)
print(plot_cell_trajectory(mycds_sub, color_by = "clusters"))
print(plot_cell_trajectory(mycds_sub, color_by = "Pseudotime", show_backbone = FALSE))
print(plot_cell_trajectory(mycds_sub, color_by = "State"))
dev.off()

pdf(file = file.path(output_dir, "02_trajectory_facet.pdf"),
    width = 14, height = 7)
print(plot_cell_trajectory(mycds_sub, color_by = "clusters") +
        facet_wrap(~ clusters, nrow = 2, ncol = 2))
dev.off()

# ── 12. 拟时序差异基因分析（最终稳健版：使用 dplyr::filter 避免 NSE 问题） ─────
expressed_genes <- row.names(subset(fData(mycds_sub), num_cells_expressed >= 10))

diff_test_res <- differentialGeneTest(
  mycds_sub[expressed_genes, ],
  fullModelFormulaStr = "~sm.ns(Pseudotime)",
  cores = 8
)

# ── 正确添加 fData 中的表达信息 ─────────────────────────────
fd <- fData(mycds_sub)

diff_test_res <- as.data.frame(diff_test_res)   # ← 新增

diff_test_res$mean_expression     <- fd[rownames(diff_test_res), "mean_expression"]
diff_test_res$num_cells_expressed <- fd[rownames(diff_test_res), "num_cells_expressed"]
diff_test_res$gene_id <- rownames(diff_test_res)  # ← 新增

library(dplyr)

sig_genes <- diff_test_res %>%
  dplyr::filter(
    qval < 0.05,
    num_cells_expressed >= 30
  ) %>%
  dplyr::arrange(qval) %>%        # 按显著性排序
  head(50) %>%                    # 只取 top 50
  dplyr::pull(gene_id)

cat("显著拟时序基因数（过滤后）:", length(sig_genes), "\n")
cat("（原始 qval<0.05 的基因有", sum(diff_test_res$qval < 0.05, na.rm = TRUE), "个）\n")

# ── 安全绘图函数（逐批次绘制，自动跳过失败基因） ─────────────
library(cowplot)
library(parallel)

safe_plot_genes_in_pseudotime <- function(cds, genes, color_by = "clusters", cores = 4) {
  if (length(genes) == 0) {
    cat("⚠️ 没有符合条件的基因可绘制！\n")
    return(invisible(NULL))
  }
  
  cat("开始多线程绘图，共", length(genes), "个基因，使用", cores, "个核心...\n")
  
  is_windows <- .Platform$OS.type == "windows"
  
  if (is_windows) {
    cl <- makeCluster(cores)
    clusterExport(cl, varlist = c("cds", "color_by"), envir = environment())
    clusterEvalQ(cl, {
      library(monocle)
      library(ggplot2)
    })
    
    plot_list <- parLapply(cl, genes, function(g) {
      tryCatch({
        p <- plot_genes_in_pseudotime(cds[g, ],
                                      color_by = color_by,
                                      ncol = 1,
                                      min_expr = 0.1)
        list(gene = g, plot = p, success = TRUE)
      }, error = function(e) {
        list(gene = g, plot = NULL, success = FALSE, msg = e$message)
      })
    })
    
    stopCluster(cl)
    
  } else {
    plot_list <- mclapply(genes, function(g) {
      tryCatch({
        p <- plot_genes_in_pseudotime(cds[g, ],
                                      color_by = color_by,
                                      ncol = 1,
                                      min_expr = 0.1)
        list(gene = g, plot = p, success = TRUE)
      }, error = function(e) {
        list(gene = g, plot = NULL, success = FALSE, msg = e$message)
      })
    }, mc.cores = cores)
  }
  
  success_genes <- Filter(function(x) x$success, plot_list)
  fail_genes    <- Filter(function(x) !x$success, plot_list)
  
  cat("✅ 成功:", length(success_genes), "个基因\n")
  cat("❌ 失败:", length(fail_genes), "个基因\n")
  if (length(fail_genes) > 0) {
    for (f in fail_genes) message("  └─ 跳过 ", f$gene, " : ", f$msg)
  }
  
  if (length(success_genes) > 0) {
    pdf(file = file.path(output_dir, "03_genes_in_pseudotime.pdf"),
        width = 16, height = 10)
    
    plots_only <- lapply(success_genes, function(x) x$plot)
    
    for (i in seq(1, length(plots_only), by = 4)) {
      batch_plots <- plots_only[i:min(i + 3, length(plots_only))]
      tryCatch({
        combined <- cowplot::plot_grid(plotlist = batch_plots,
                                       ncol = min(4, length(batch_plots)))
        print(combined)
      }, error = function(e) {
        for (p in batch_plots) print(p)
      })
    }
    
    dev.off()
    cat("✅ 03_genes_in_pseudotime.pdf 已保存！\n")
  }
}

# 执行
safe_plot_genes_in_pseudotime(mycds_sub, sig_genes, color_by = "clusters", cores = 12)

# ── 13. BEAM 分支分析 ───────────────────────────────────────
run_BEAM_for_branch <- function(cds, bp, output_dir, cores = 8) {
  cat("正在分析分支节点", bp, "...\n")
  res <- tryCatch({
    BEAM(cds, branch_point = bp, cores = cores, progenitor_method = "duplicate")
  }, error = function(e) {
    message("分支节点 ", bp, " BEAM 分析失败: ", e$message)
    return(NULL)
  })
  if (is.null(res)) return(invisible(NULL))
  
  res <- res[order(res$qval), ]
  gene <- row.names(subset(res, qval < 0.01))
  cat(" 分支节点", bp, "显著基因数:", length(gene), "\n")
  
  if (length(gene) >= 1) {
    pdf(file = file.path(output_dir, paste0("05_BEAM_branch", bp, "_heatmap.pdf")),
        width = 10, height = 12)
    plot_genes_branched_heatmap(
      cds[gene[1:min(50, length(gene))], ],
      branch_point = bp,
      num_clusters = 4,
      cores = 1,
      use_gene_short_name = TRUE,
      show_rownames = TRUE
    )
    dev.off()
  }
}

for (bp in 1:3) {
  run_BEAM_for_branch(mycds_sub, bp = bp, output_dir = output_dir)
}

# ── 14. 保存结果 ─────────────────────────────────────────────
saveRDS(mycds_sub, file = file.path(output_dir, "mycds_pseudotime.rds"))
pse_table <- pData(mycds_sub)
write.csv(pse_table, file = file.path(output_dir, "pseudotime_metadata.csv"), row.names = TRUE)

cat("\n✅ 全部完成！所有结果已保存至:", output_dir, "\n")