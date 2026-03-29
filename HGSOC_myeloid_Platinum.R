library(Seurat)
library(SeuratObject)
#library(scDblFinder)
library(SingleCellExperiment)
library(harmony)
######## 1. 设置文件夹路径###############
data_path <- "F:/HGSOC/Platinum_response"

# 2. 获取所有 rds 文件的完整路径
file_list <- list.files(path = data_path, pattern = "\\.rds$", full.names = TRUE)

# 3. 循环读取并直接赋值到全局环境
for (file_path in file_list) {
  # 提取文件名（去除路径和 .rds 后缀）作为变量名
  var_name <- tools::file_path_sans_ext(basename(file_path))
  
  # 打印进度，方便监控
  message("正在读取: ", var_name)
  
  # 执行读取并赋值
  assign(var_name, readRDS(file_path))
}

# 4. 查看当前环境中的变量
# ls()

# 2. 获取当前环境中所有以 "GSE" 开头的变量名
# 如果你的变量名规律不同，可以修改 pattern 参数
dataset_names <- ls(pattern = "^GSE")

# 3. 开始循环处理
for (name in dataset_names) {
  message(">>> 正在处理: ", name)
  
  # 从变量名获取对象
  obj <- get(name)
  
  # 计算线粒体基因比例
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  
  # 计算核糖体基因比例 (建议用 ^RP[SL] 更精准，但按你的要求用 ^RP 也可以)
  obj[["percent.rb"]] <- PercentageFeatureSet(obj, pattern = "^RP")
  
  # 执行过滤
  obj <- subset(obj, subset = nCount_RNA > 500 & nCount_RNA < 25000 &
                  nFeature_RNA > 200 & nFeature_RNA < 5000 & 
                  percent.mt < 10 & percent.rb < 40)
  
  # 将处理后的对象覆盖回原变量名
  assign(name, obj)
  
  # 释放临时内存
  rm(obj)
  gc()
}

message("所有数据集质控过滤完成！")

#批量处理双胞##############
library(Seurat)
library(scDblFinder)
library(SingleCellExperiment)
library(BiocParallel)

data_path <- "F:/HGSOC/Platinum_response"
file_list <- list.files(data_path, pattern = "\\.rds$", full.names = TRUE)
bp_param <- SerialParam() 

for (f_path in file_list) {
  f_name <- basename(f_path)
  message("\n[", Sys.time(), "] 正在处理文件: ", f_name)
  
  # A. 读取数据
  seu <- readRDS(f_path)
  
  # B. 检查样本细胞数
  # 确保 orig.ident 是字符型，方便匹配
  seu$orig.ident <- as.character(seu$orig.ident)
  cell_counts <- table(seu$orig.ident)
  
  # 找出细胞数 > 100 的样本
  keep_samples <- names(cell_counts[cell_counts > 100])
  
  if (length(keep_samples) == 0) {
    message("   ⚠️ 跳过文件: 所有样本细胞数均过少。")
    next
  }
  
  # 使用 %in% 进行过滤，这种方式比 idents = ... 更不容易报错
  if (length(keep_samples) < length(cell_counts)) {
    message("   ℹ️ 剔除过小样本，保留: ", length(keep_samples), " 个样本")
    seu <- subset(seu, subset = orig.ident %in% keep_samples)
  }
  
  # C. 格式转换
  sce <- as.SingleCellExperiment(seu)
  
  # D. 运行 scDblFinder (带错误捕获)
  message("   >>> 正在鉴定双细胞...")
  result <- tryCatch({
    scDblFinder(sce, samples = "orig.ident", BPPARAM = bp_param)
  }, error = function(e) {
    message("   ❌ scDblFinder 在此文件运行失败: ", e$message)
    return(NULL)
  })
  
  if (is.null(result)) {
    rm(seu, sce)
    gc()
    next
  }
  
  # E. 结果写回
  seu$scDblFinder.class <- result$scDblFinder.class
  seu$scDblFinder.score <- result$scDblFinder.score
  
  # 仅保留单细胞
  seu_clean <- subset(seu, subset = scDblFinder.class == "singlet")
  
  # F. 覆盖保存
  message("   >>> 正在覆盖保存至: ", f_path)
  saveRDS(seu_clean, file = f_path)
  
  # G. 清理内存
  rm(seu, sce, seu_clean, result)
  gc()
}

message("\n✅ 流程全部结束。")
#######合并文件##########
#1. 设置路径并获取文件列表
data_path <- "/home/taurus/OC_singlecell_dataset/datasets"
files <- list.files(data_path, pattern = "\\.rds$", full.names = TRUE)

# 2. 批量读取为列表
message(">>> 正在读取所有处理后的文件...")
seu_list <- lapply(files, readRDS)

# 3. 使用文件名（如 GSE ID 或 HGSOC_WXP）作为 Cell ID 前缀
# 防止不同样本间的细胞条形码（Barcode）重复
dataset_names <- tools::file_path_sans_ext(basename(files))
names(seu_list) <- dataset_names

# 4. 执行合并
message(">>> 正在合并 ", length(seu_list), " 个数据集...")
combined_seu <- merge(
  x = seu_list[[1]],
  y = seu_list[-1],
  add.cell.ids = dataset_names,
  project = "HGSOC_platinum_Project"
)

# 5. 保存合并后的大对象
message(">>> 正在保存合并后的对象 (约 200万+ 细胞)...")
saveRDS(combined_seu, file = file.path(data_path, "HGSOC_platinum.rds"))

# 清理列表释放内存
rm(seu_list)
gc()

OC<- NormalizeData(OC,normalization.method = "LogNormalize", scale.factor = 10000)
OC<- FindVariableFeatures(OC, selection.method = "vst",nfeatures = 2000)

OC<- ScaleData(OC,vars.to.regress = c("percent.mt", "nCount_RNA"),
                       features = VariableFeatures(OC),
                       verbose = TRUE)
OC<- RunPCA(OC, features = VariableFeatures(OC), npcs = 50)
ElbowPlot(OC,ndims = 50)
OC<- RunHarmony(OC, 
                         group.by.vars = "datasets", 
                         max_iter=30,
                         dims.use = 1:50)
OC<- FindNeighbors(OC, reduction = "harmony", dims = 1:50)

########Normalize_scale##############
seu_obj<- subset(seu_obj, celltype_v2=="Endothelial cells")

seu_obj<- NormalizeData(seu_obj,
                          normalization.method = "LogNormalize",
                          scale.factor = 10000)
seu_obj<- FindVariableFeatures(seu_obj, 
                                 selection.method = "vst",
                                 nfeatures = 2000)
seu_obj<- ScaleData(seu_obj,vars.to.regress = c("percent.mt", "nCount_RNA"),
                       features = VariableFeatures(seu_obj),
                       verbose = TRUE)
seu_obj<- RunPCA(seu_obj,  
                   features = VariableFeatures(seu_obj),
                   npcs = 50)
ElbowPlot(seu_obj,ndims = 50)
seu_obj<- RunHarmony(seu_obj, 
                         group.by.vars = "Datasets", 
                         max_iter=20,
                         dims.use = 1:30)
seu_obj<- FindNeighbors(seu_obj,
                          reduction = "Scanorama",
                           dims = 1:30)
# library(future)
# plan("multisession", workers = 16)
#HGSOC_CD8<- FindClusters(HGSOC_CD8, resolution = 0.8,algorithm = 4)
#Small_Macro <- subset(Macro_SPP1_Clean, downsample = 5000)
seu_obj<-RunUMAP(seu_obj,
                   reduction = "Scanorama",
                   dims = 1:30)
DimPlot(seu_obj,group.by = "seurat_clusters",label = F,
        repel = F,alpha = 1,
        pt.size = 0.5,label.size = 3,shuffle = FALSE)
#########################Cellratio#####################
library(Startrac)
library(ggplot2)
library(tictoc)
library(ggpubr)
library(ComplexHeatmap)
library(RColorBrewer)
library(circlize)
library(tidyverse)
library(sscVis)
library(Seurat)
library(tidyverse)
library(readr)
library(qs)
library(BiocParallel)
register(MulticoreParam(workers = 8, progressbar = TRUE)) 
#HGSOC<- subset(OC,Histological_type=="HGSOC")
Ratio <-seu_obj@meta.data %>% 
  dplyr::count(group,celltype_v3) %>% 
  dplyr::group_by(seu_obj) %>% 
  dplyr::mutate(Freq = n/sum(n)*100)

DotPlot(seu_obj, features = markers, cols = "RdYlBu") + 
  coord_flip() +
  geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.5) +
  guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill="white"))) + 
  # 因为已经 coord_flip 了，原本的 RotatedAxis() 可能会干扰新的 X 轴，建议在 theme 中手动控制
  theme(
    panel.background = element_blank(),
    panel.border = element_rect(fill = NA, colour = "black", size = 1),
    panel.grid.major.x = element_line(color = "grey90"),
    panel.grid.major.y = element_line(color = "grey90"),
    axis.title = element_blank(),
    # 调整现在的 X 轴（细胞类型）文字
    axis.text.x = element_text(size = 10, color = "black", angle = 45, hjust = 1), 
    # 调整现在的 Y 轴（基因名）文字
    axis.text.y = element_text(size = 10, color = "black")
  )
##########Roe##############
Roe <- calTissueDist(metadata,
                      byPatient = F,
                      colname.cluster = "celltype_v4",
                      #colname.patient = "tumor_type",
                      colname.tissue = "Metastasis_model",
                      method = "chisq", 
                      min.rowSum = 0) 


Roe <- na.omit(Roe)
my_palette<-colorRampPalette(c("#313695", "#4575B4", "#74ADD1", 
                               "#ABD9E9", "#FFFFBF", 
                               "#FEE090", "#FDAE61", "#F46D43", "#D73027", "#A50026"))(100)

# 设置以1为中心的对称断点
max_abs_deviation<-max(abs(Roe-1),na.rm =TRUE)
breaks<-seq(1-max_abs_deviation,1+max_abs_deviation,
             length.out =101)

# 定义Ro/e分级标准，生成与Roe同维度的标注矩阵（关键步骤）
# 根据Ro/e值替换为对应符号
anno_matrix<-ifelse(
  Roe>1,"+++",
  ifelse(Roe>0.8&Roe<=1,"++",
         ifelse(Roe>0.2&Roe<=0.8,"+",
                ifelse(Roe>0&Roe<=0.2,"+/−","−")))
)

# 显示加减号的热图：
desired_row_order <- c("B cells","NK/T cells",
                       "Myeloid cells","Mast cells",
                       "Endothelial cells","Stromal cells","Epithelial cells")
desired_row_order <- c("B cells","CD4+ Tcells","CD8+ Tcells","NK cells",
                       "DCs","pDCs","Monocytes","Macrophages","Mast cells",
                       "Endothelial cells","Fibroblasts","Pericytes","SMCs","Epithelial cells")
desired_col_order <- c("Treatment_naive", "Chemotherapy", "PARPi", "Chemo_PARPi") 
Roe_reordered <- Roe[desired_row_order, desired_col_order,drop = FALSE]
pheatmap(Roe,
         cluster_cols = FALSE,
         cluster_rows = FALSE,
         color =my_palette,
         breaks =breaks,legend_breaks =c(-4,-2,0,1,2,4,6),#c(fivenum(Roe),1)
         display_numbers =anno_matrix # 传递标注矩阵，显示符号而非数值 
)


#转成数据框
Roe <- as.data.frame(Roe)
Roe <- na.omit(Roe)
#这是一个长数据，不妨直接使用ggplot2绘制热图
colnames(Roe) <- c('celltype','group','value')
#根据原文，把数值上限定为2
Roe$value = as.numeric(as.character(Roe$value))
Roe$value <- pmin(pmax(Roe$value, 0), 3)
Roe$value[Roe$value ==0] = 0
#保留两位小数
Roe$value = round(Roe$value, 2)
#调整一下顺序
Roe$group <- as.character(Roe$group)
dput(unique(Roe$celltype))
Roe$group <- factor(Roe$group, levels= c("Primary", "Implant_Metastasis", "Lymph_Metastasis", "Hema_Metastasis"))
Roe$celltype <- factor(Roe$celltype, levels= c("Epithelial cells", "SMCs","Pericytes","Fibroblasts", "Endothelial cells",
                                              "Mast cells","Neutrophils","Macrophages","Monocytes","pDCs","DCs","ILCs",
                                              "NK cells","CD8+ Tcells","CD4+ Tcells","Plasma cells","B cells"))
Roe$celltype <- factor(Roe$celltype, levels= c("Epithelial cells", "Stromal cells", "Endothelial cells",
                                               "Mast cells","Myeloid cells","NK/T cells","B cells"))


Roe$celltype <- factor(Roe$celltype, levels= c("Mph_10_TREM2","Mph_09_SLC2A1","Mph_08_MKI67","Mph_07_MARCO",
                                               "Mph_06_ISG15","Mph_05_IL1B","Mph_04_GPNMB","Mph_03_FOLR2",
                                               "Mph_02_CSTK","Mph_01_CCL4", "Mono_02_CD16", "Mono_01_CD14",
                                               "DC_04_LILRA4","DC_03_LAMP3","DC_02_CD1C","DC_01_CLEC9A"))
Roe$celltype <- factor(Roe$celltype, levels= c("S10_CAF_FN1", "S09_CAF_PI16","S08_CAF_ARID5B",
                                               "S07_CAF_CXCL8", "S06_CAF_POSTN", "S05_CAF_ACTA2",
                                               "S04_CAF_BNC2","S03_CAF_CA12","S02_CAF_C7"))
cc = colorRampPalette((brewer.pal(n = 7,"OrRd")))  
#使用ggplot2绘图
ggplot(Roe, aes(group, celltype)) + 
  geom_tile(aes(fill = value, fill = value),size=0.5,color = 'black') +
  scale_fill_gradient2(low = "white", high = cc(100)[60]) +
  scale_y_discrete(position = "right") +
  geom_text(aes(label=value),col ="black",size = 3) +
  theme(axis.title = element_blank(), 
        axis.ticks = element_blank(),
        axis.text.x = element_text(size = 12,angle = 45, hjust = 1,color = 'black'), 
         axis.text.y = element_text(size = 12,color = 'black')) +
  labs(fill =paste0("Ro/e "))

# 1. 统计细胞数量（假设你的 metadata 已经去除了 "Unknown" 或者你不想让它们参与检验）
# 如果含有 Unknown，建议先过滤： metadata %>% filter(Cytotoxicity_group != "Unknown")
count_df <- metadata %>%
  group_by(Cytotoxicity_group, Metastasis_model) %>%
  summarise(Count = n(), .groups = "drop")

# 2. 转换为宽格式
wide_df <- count_df %>%
  pivot_wider(names_from = Cytotoxicity_group, values_from = Count, values_fill = 0)

# 3. 修复版的 logFC 和 Fisher 检验
wide_df <- wide_df %>%
  mutate(
    Total_High = sum(High),
    Total_Low = sum(Low),
    # 修复：分母改为 Low / Total_Low
    logFC = log2((High / Total_High + 1e-5) / (Low / Total_Low + 1e-5))
  ) %>%
  rowwise() %>%
  mutate(
    p_value = fisher.test(matrix(c(High, Total_High - High,
                                   Low, Total_Low - Low), nrow = 2))$p.value
  ) %>%
  ungroup() %>%
  mutate(adj_p = p.adjust(p_value, method = "BH"))

# 4. 修复版的可视化数据准备：处理 Inf
data <- wide_df %>%
  mutate(
    # 防止 p_value 为绝对的 0 导致 -log10 出现 Inf
    p_value = ifelse(p_value == 0, 1e-300, p_value),
    Neglog10P = -log10(p_value)
  )

# 查看修复后的数据结构
print(head(data))

# 5. 绘制点图 (类似火山图)
p <- ggplot(data, aes(x = logFC, y = Neglog10P, color = Metastasis_model, label = Metastasis_model)) +
  geom_point(size = 5, alpha = 0.8) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red", linewidth = 0.7) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray", linewidth = 0.5) +
  # 调整了 text 的位置，防止和点重叠
  geom_text(size = 4, vjust = -1.5, check_overlap = TRUE, fontface = "bold") +
  scale_color_manual(values = c("Implant_Metastasis" = "#00A08A",
                                "Primary" = "#D51F26",
                                "Hema_Metastasis" = "#F98400",
                                "Lymph_Metastasis" = "#F2AD00")) +
  # 限制 Y 轴上限，防止极小的 p_value 把图表拉得太长（可选，根据出图效果决定）
  # scale_y_continuous(limits = c(0, 320)) + 
  labs(
    title = "HGSOC CD8 Cytotoxicity High vs Low across Metastasis Models",
    x = "log2 Fold Change (Enrichment of High vs Low)",
    y = "-log10(P-value)",
    color = "Metastasis Model"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    legend.position = "right",
    legend.text = element_text(size = 10)
  )

print(p)
###############cellchat################
library(CellChat)
library(patchwork)
library(Seurat)
library(SeuratData)
options(stringsAsFactors = FALSE)
options(future.globals.maxSize = 50 * 1024^3) 
data.input <- GetAssayData(seu_obj, layer = 'data')
meta.data =seu_obj@meta.data
#1.2创Cellchat对象
cellchat <- createCellChat(object = data.input, 
                           meta = meta.data, 
                           group.by = "celltype_v3")

### 1.3 加载CellChat受配体数据库
CellChatDB <- CellChatDB.human # use CellChatDB.mouse if running on mouse data
showDatabaseCategory(CellChatDB)
# Show the structure of the database
dplyr::glimpse(CellChatDB$interaction)
# use a subset of CellChatDB for cell-cell communication analysis
#CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling") # use Secreted Signaling
CellChatDB.use <- CellChatDB # simply use the default CellChatDB
cellchat@DB <- CellChatDB.use
### 1.5 对表达数据进行预处理，用于细胞间通讯分析
# subset the expression data of signaling genes for saving computation cost
cellchat<-subsetData(cellchat) # This step is necessary even if using the whole database
future::plan("multisession", workers = 16) # do parallel
#识别过表达的基因
cellchat <- identifyOverExpressedGenes(cellchat)
#识别过表达的配体受体对
cellchat <- identifyOverExpressedInteractions(cellchat)
#Part2:细胞-细胞通讯网络的推断
##Step1.计算通讯概率，推断细胞通讯网络
cellchat <- computeCommunProb(cellchat,population.size = T)
# Filter out the cell-cell communication if there are only few number of cells in certain cell groups
cellchat <- filterCommunication(cellchat, min.cells = 10)
##Step2.all the inferred cell-cell communications at the level of ligands/receptors(提取保存结果)
#df.net <- subsetCommunication(cellchat)
#write.csv(df.net, "HGSOC_Implant_FOLR2_CAF_downsample_3000_cellchat_result.csv")
#access the the inferred communications at the level of signaling pathways
#df.net1 <- subsetCommunication(cellchat,slot.name = "netP")
##Step3.计算cell-cell communication
#计算每个信号通路相关的所有配体-受体相互作用的通信结果
cellchat <- computeCommunProbPathway(cellchat)
#计算整合的细胞类型之间通信结果
cellchat<-aggregateNet(cellchat)
groupSize <- as.numeric(table(cellchat@idents))
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat@net$count, vertex.weight = groupSize,
                 weight.scale = T, label.edge= F, title.name = "Number of interactions")
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize,
                 weight.scale = T, label.edge= F, title.name = "Interaction weights")

color.use <- c("#843C39", "#8C6D31", "#E6550D", "#3182BD", "#54990F","#E7BA52", "#31A354", "#E41A1C", "#6BAED6")
mat <- as.data.frame(cellchat@net$weight)
mat <- mat[celltype_order,]#行排序
mat <- mat[,celltype_order] %>% as.matrix()

par(mfrow = c(3,3), xpd=TRUE,mar = c(1, 1, 1, 1))
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, 
                   weight.scale = T, arrow.size=0.05,
                   arrow.width=1, edge.weight.max = max(mat), 
                   title.name = rownames(mat)[i],
                   color.use = cell_col)
}

netVisual_bubble(cellchat, sources.use = c(1), 
                 targets.use = c(2,3,4,5,6,7,8,9), 
                 remove.isolate = FALSE)
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
ht1 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing",color.use = cell_col,
                                         width=8,height = 12)
ht2 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming",color.use = cell_col,
                                         width=8,height = 12)
ht1 + ht2
gg1 <- netAnalysis_signalingRole_scatter(cellchat)#所有通路


################trajectory#############
#CytoTRACE分析很简单，输入用单细胞count矩阵，数据就用之前我们用过的mouse_data
#mouse_data <- readRDS("hgsoc_.rds")
library(CytoTRACE)
exp1 <- as.matrix(mouse_data@assays$RNA$counts)
exp1 <- exp1[apply(exp1 > 0,1,sum) >= 5,]#筛选一下，表达量太低的也没什么意义，也是缩小数据
#分析很简单，CytoTRACE函数一句话,CytoTRACE函数可多线程
#如果你的数据比较大，那么分析很慢，建议开多线程
results <- CytoTRACE(exp1,ncores = 1)
#meta数据,用于可视化
phenot <- mouse_data$celltype_v4
phenot <- as.character(phenot)
names(phenot) <- rownames(mouse_data@meta.data)
emb <- mouse_data@reductions[["umap"]]@cell.embeddings
p1=plot_cell_trajectory(mouse_monocle,color_by='Pseudotime')
p2=plot_cell_trajectory(mouse_monocle,color_by='celltype_v4')
p1+p2

plotCytoTRACE(results, phenotype = phenot, emb = emb, outputDir = './')
plotCytoGenes(results, numOfGenes = 30, outputDir = './')#可视化基因
#本质和前面是一样的，只不过转移到monocle对象上了而已
#分析结果还是用上面的，应为一样，meta用monocle的
monocle_meta <- data.frame(t(mouse_monocle@reducedDimS), 
                           mouse_monocle$Pseudotime, 
                           mouse_monocle$State, 
                           mouse_monocle$celltype_v4)
colnames(monocle_meta) <- c("C1", "C2", "Pseudotime", "State", "celltype_v4")
phenot1 <- monocle_meta$celltype
phenot1 <- as.character(phenot1)
names(phenot1) <- rownames(monocle_meta)
emb_monocle <- monocle_meta[,1:2]
####作图，新建一个monocle文件夹
plotCytoTRACE(results, phenotype = phenot, emb = emb_monocle,colors = Macro_cols)

plot_cell_trajectory(sce_obj,
                     color_by = "celltype_v4",cell_size = 0.5)+scale_color_manual(values = Macro_cols)
##############monocle2##################
ounts_matrix <- LayerData(seu_obj, 
                          assay = "RNA", layer = "counts")
mouse_expr <- as.sparse(counts_matrix)
# #分组信息
mouse_idents<-seu_obj@meta.data
# #基因信息
mouse_features <-as.matrix(mouse_expr[,1])
mouse_features[,1] <-row.names(mouse_features)
colnames(mouse_features)[1] <-c("gene_short_name")
mouse_features<-data.frame(mouse_features)
# 
# 
# #创建monocle文件
mouse_idents <- new("AnnotatedDataFrame", data = mouse_idents)
mouse_features <- new("AnnotatedDataFrame", data = mouse_features)
mouse_monocle <- newCellDataSet(as.matrix(mouse_expr),
                                phenoData = mouse_idents, 
                                featureData = mouse_features, 
                                expressionFamily=negbinomial.size())

#Estimate size factors and dispersions
mouse_monocle <- estimateSizeFactors(mouse_monocle)
mouse_monocle <- estimateDispersions(mouse_monocle)
#质量控制
mouse_monocle <- detectGenes(mouse_monocle, min_expr = 0.1)#至少10%的表达，这一步完成之后，会出现num_cells_expressed这一列
print(head(fData(mouse_monocle)))
print(head(pData(mouse_monocle)))
expressed_genes <- row.names(subset(fData(mouse_monocle), num_cells_expressed >= 10))
pData(mouse_monocle)$Total_mRNAs <- Matrix::colSums(exprs(mouse_monocle))#将UMI加入cds
mouse_monocle <- mouse_monocle[,pData(mouse_monocle)$Total_mRNAs < 1e6]#阈值按照自己实际情况

#====================method3====================================================
#differentialGeneTest
cds_seu_obj <- mouse_monocle
diff_test_res <- differentialGeneTest(cds_seu_obj,
                                      fullModelFormulaStr = "~subtype")
#ordering_genes <- row.names (subset(diff_test_res, qval < 0.01))
ordering_genes <- row.names(diff_test_res)[order(diff_test_res$qval)][1:2000]
cds_DGT_seu_obj<- setOrderingFilter(cds_seu_obj, ordering_genes)
plot_ordering_genes(cds_DGT_seu_obj)

seu_obj_cds<- reduceDimension(cds_DGT_seu_obj,
                                                       max_components = 2,
                                                       reduction_method = 'DDRTree')

#HGSOC_singleron_CD4_cds<-HSGOC_platinum_Myeloid_DC_PR_cds_DGT

seu_obj_monocle2<-orderCells(seu_obj_cds)