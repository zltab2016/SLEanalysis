
library(DESeq2)
library(ggplot2)
library(pheatmap)
library(dplyr)
library(readxl)
library(stringr)
library(ggrepel)

# ====================== 1. 设置工作目录并创建文件夹 ======================
setwd("C:/GEOANALYSIS/日本大队列")

data_dir    <- "./data"
saves_dir   <- "./SLE_saves"
output_dir  <- "./SLE_output"
figures_dir <- "./SLE_figures"

dir.create(saves_dir,   showWarnings = FALSE, recursive = TRUE)
dir.create(output_dir,  showWarnings = FALSE, recursive = TRUE)
dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)

# ====================== 2. 读取临床信息 ======================
clinical_file <- "clinical_diagnosis_age_sex_v2.xlsx"
clinical <- read_excel(clinical_file, sheet = "clinical_diagnosis_age_sex_v2")
colnames(clinical)[1:2] <- c("sample_id", "disease")

sle_samples <- clinical %>% filter(disease == "SLE") %>% pull(sample_id)
hc_samples  <- clinical %>% filter(disease == "HC")  %>% pull(sample_id)

cat("临床数据中 SLE 样本数：", length(sle_samples), " | HC 样本数：", length(hc_samples), "\n")

# ====================== 3. 获取所有 count 文件 ======================
count_files <- list.files(data_dir, pattern = "count.*\\.txt$", full.names = TRUE, ignore.case = TRUE)
cat("共发现", length(count_files), "个count矩阵文件\n")

# ====================== 4. 批量处理（SLE vs HC） ======================
for (file_path in count_files) {
  
  cell_type <- tools::file_path_sans_ext(basename(file_path)) %>%
    str_replace_all("[-_ ]+", "_") %>%
    str_trim()
  
  cat("\n=== 处理细胞亚群：", cell_type, " (SLE vs HC) ===\n")
  
  # 读取矩阵
  raw <- read.delim(file_path, header = TRUE, sep = "\t",
                    check.names = FALSE, stringsAsFactors = FALSE)
  
  gene_anno <- raw[, 1:2]
  colnames(gene_anno) <- c("Gene_id", "symbol")
  rownames(raw) <- raw[, 1]
  raw <- raw[, -(1:2)]
  
  # 提取样本
  dis_cols <- intersect(colnames(raw), sle_samples)
  hc_cols  <- intersect(colnames(raw), hc_samples)
  
  if (length(dis_cols) == 0 || length(hc_cols) == 0) {
    cat("  跳过：未匹配到足够样本\n")
    next
  }
  
  dis_mat <- raw[, dis_cols, drop = FALSE]
  hc_mat  <- raw[, hc_cols,  drop = FALSE]
  
  colnames(hc_mat)  <- paste0("HC",  seq_len(ncol(hc_mat)))
  colnames(dis_mat) <- paste0("SLE", seq_len(ncol(dis_mat)))
  
  count_matrix <- cbind(hc_mat, dis_mat)
  
  # 保存矩阵
  matrix_out <- file.path(saves_dir, paste0(cell_type, "_SLE_HC_count.txt"))
  write.table(count_matrix, matrix_out, sep = "\t", quote = FALSE,
              row.names = TRUE, col.names = NA)
  cat("  已保存 count矩阵 →", matrix_out, "\n")
  
  # ====================== DESeq2 ======================
  colData <- data.frame(
    condition = factor(c(rep("HC", ncol(hc_mat)), rep("SLE", ncol(dis_mat))),
                       levels = c("HC", "SLE")),
    row.names = colnames(count_matrix)
  )
  
  dds <- DESeqDataSetFromMatrix(countData = count_matrix, colData = colData,
                                design = ~ condition)
  dds <- dds[rowSums(counts(dds)) >= 10, ]
  dds <- DESeq(dds)
  
  res <- results(dds, contrast = c("condition", "SLE", "HC"), alpha = 0.05)
  
  res_df <- as.data.frame(res) %>%
    mutate(
      Gene      = rownames(.),
      symbol    = gene_anno$symbol[match(Gene, gene_anno$Gene_id)],
      logFC     = log2FoldChange,
      P.Value   = pvalue,
      adj.P.Val = padj,
      pval      = padj
    ) %>%
    dplyr::select(Gene, symbol, logFC, P.Value, adj.P.Val, pval, baseMean, lfcSE, stat)
  
  out_prefix <- paste0(cell_type, "_SLE_HC")
  write.csv(res_df,
            file.path(output_dir, paste0(out_prefix, "_DESeq2_raw.csv")),
            row.names = FALSE)
  
  sig_df <- res_df %>% filter(!is.na(adj.P.Val) & adj.P.Val < 0.05 & abs(logFC) > 1)
  write.csv(sig_df,
            file.path(output_dir, paste0(out_prefix, "_DESeq2_filtered.csv")),
            row.names = FALSE)
  
  cat("  差异分析完成 → raw:", nrow(res_df), " | filtered:", nrow(sig_df), "\n")
  
  # ====================== 火山图（带前10上下调标签） ======================
  res_df$Significance <- case_when(
    res_df$adj.P.Val < 0.05 & res_df$logFC >  1 ~ "Up",
    res_df$adj.P.Val < 0.05 & res_df$logFC < -1 ~ "Down",
    TRUE ~ "NS"
  )
  
  top10_up   <- res_df %>% filter(Significance == "Up")   %>%
    arrange(desc(logFC)) %>% slice(1:10) %>% pull(symbol)
  top10_down <- res_df %>% filter(Significance == "Down") %>%
    arrange(logFC)       %>% slice(1:10) %>% pull(symbol)
  
  res_df$label <- ifelse(res_df$symbol %in% c(top10_up, top10_down),
                         res_df$symbol, NA)
  
  p_volcano <- ggplot(res_df, aes(x = logFC, y = -log10(P.Value), color = Significance)) +
    geom_point(alpha = 0.7, size = 2.8) +
    scale_color_manual(values = c("Up" = "#D1352B", "Down" = "#337AB7", "NS" = "gray80")) +
    geom_vline(xintercept = c(-1, 0, 1), linetype = "dashed", color = "gray50") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray50") +
    geom_text_repel(aes(label = label, color = Significance),
                    size = 3.2, max.overlaps = 30, segment.size = 0.3,
                    segment.color = "grey50", box.padding = 0.4, force = 2,
                    show.legend = FALSE) +
    theme_classic(base_size = 10) +
    labs(title    = paste("Volcano Plot:", cell_type, "- SLE vs HC"),
         subtitle = "adj.P.Val < 0.05 & |logFC| > 1（前10上下调基因已标注）",
         x = "logFC (SLE - HC)", y = "-log10(P.Value)", color = "Regulation") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  
  ggsave(file.path(figures_dir, paste0(out_prefix, "_labeled_volcano.pdf")),
         p_volcano, width = 11, height = 8.5)
  
  # ====================== 热图 ======================
  if (nrow(sig_df) > 0) {
    
    top_up   <- sig_df %>% filter(logFC > 0) %>% arrange(desc(logFC)) %>% slice(1:25)
    top_down <- sig_df %>% filter(logFC < 0) %>% arrange(logFC)       %>% slice(1:25)
    sel_genes <- c(top_up$Gene, top_down$Gene)
    
    vsd <- vst(dds, blind = FALSE)
    mat <- assay(vsd)[sel_genes, , drop = FALSE]
    rownames(mat) <- sig_df$symbol[match(rownames(mat), sig_df$Gene)]
    
    ann_col    <- data.frame(Group = colData$condition, row.names = colnames(mat))
    ann_colors <- list(Group = c(HC = "black", SLE = "#2C7BB6"))
    my_colors  <- colorRampPalette(c("#2166AC", "white", "#B2182B"))(100)
    my_breaks  <- seq(-6, 6, length.out = 101)
    
    cluster_rows_flag <- nrow(mat) >= 2
    
    pdf(file.path(figures_dir, paste0(out_prefix, "_top50_heatmap.pdf")),
        width = 18, height = 10)
    pheatmap(mat,
             scale             = "row",
             cluster_rows      = cluster_rows_flag,
             cluster_cols      = FALSE,
             border_color      = NA,
             breaks            = my_breaks,
             color             = my_colors,
             annotation_col    = ann_col,
             annotation_colors = ann_colors,
             show_rownames     = TRUE,
             show_colnames     = TRUE,
             fontsize_row      = 9,
             fontsize_col      = 8,
             angle_col         = 45,
             main              = paste(cell_type, "- SLE vs HC - Top 25 Up + 25 Down Genes"),
             legend_breaks     = c(-6, -4, -2, 0, 2, 4, 6),
             legend_labels     = c("-6", "-4", "-2", "0", "2", "4", "6"))
    dev.off()
  }
}

cat("\n=== SLE vs HC 全部处理完成！ ===\n")
cat("输出路径：\n")
cat("  Count矩阵 →", saves_dir,   "\n")
cat("  DEG结果   →", output_dir,  "\n")
cat("  图表       →", figures_dir, "\n")