suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(DESeq2))
suppressPackageStartupMessages(library(limma))
suppressPackageStartupMessages(library(WGCNA))
suppressPackageStartupMessages(library(clusterProfiler))
suppressPackageStartupMessages(library(ReactomePA))
suppressPackageStartupMessages(library(org.Hs.eg.db))
suppressPackageStartupMessages(library(glmnet))
suppressPackageStartupMessages(library(randomForest))
suppressPackageStartupMessages(library(caret))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(tibble))

options(stringsAsFactors = FALSE)

count0 <- fread("GSE232753.Counts_exprs.xls") |> as.data.frame()
meta0 <- fread("GSE232753_GPL24676.pdata.xls") |> as.data.frame()

rownames(count0) <- count0$geneID
count0$geneID <- NULL
count0 <- round(as.matrix(count0[, meta0$samples, drop = FALSE]))

meta0$group <- ifelse(meta0$`disease state:ch1` %in% c("none", "Control", "healthy"), "Control", "Sepsis")
meta0$group <- factor(meta0$group, levels = c("Control", "Sepsis"))
rownames(meta0) <- meta0$samples

dds <- DESeqDataSetFromMatrix(countData = count0, colData = meta0, design = ~ group)
dds <- dds[rowSums(counts(dds)) > 10, ]
dds <- DESeq(dds)
res_deseq <- results(dds, contrast = c("group", "Sepsis", "Control")) |> as.data.frame()
res_deseq$geneID <- rownames(res_deseq)

expr69528 <- fread("GSE69528_exprs.xls") |> as.data.frame()
grp69528 <- fread("GSE69528.S_C.groups.xls") |> as.data.frame()

rownames(expr69528) <- expr69528$geneID
expr69528$geneID <- NULL
expr69528 <- as.matrix(expr69528[, grp69528$samples, drop = FALSE])
grp69528$groups <- factor(grp69528$groups, levels = c("Control", "Sepsis"))

design69528 <- model.matrix(~ 0 + grp69528$groups)
colnames(design69528) <- levels(grp69528$groups)
fit69528 <- lmFit(expr69528, design69528)
cont69528 <- makeContrasts(Sepsis - Control, levels = design69528)
fit69528 <- contrasts.fit(fit69528, cont69528)
fit69528 <- eBayes(fit69528)
deg69528 <- topTable(fit69528, number = Inf, adjust.method = "BH") |> as.data.frame()
deg69528$geneID <- rownames(deg69528)
deg_use <- deg69528 |> dplyr::filter(abs(logFC) > 1, adj.P.Val < 0.05)

gene_rank <- deg69528[, c("geneID", "logFC")]
gene_rank <- gene_rank[!duplicated(gene_rank$geneID), ]
gene_rank <- gene_rank[order(gene_rank$logFC, decreasing = TRUE), ]
gene_rank_map <- bitr(gene_rank$geneID, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
gene_rank2 <- merge(gene_rank, gene_rank_map, by.x = "geneID", by.y = "SYMBOL")
gene_list <- gene_rank2$logFC
names(gene_list) <- gene_rank2$ENTREZID
gene_list <- sort(gene_list, decreasing = TRUE)
gsea_res <- gseKEGG(geneList = gene_list, organism = "hsa", pAdjustMethod = "BH", nPermSimple = 1000, verbose = FALSE) |> as.data.frame()

datExpr <- t(expr69528)
gsg <- goodSamplesGenes(datExpr, verbose = 3)
datExpr <- datExpr[, gsg$goodGenes]

power_vec <- c(1:10, 12, 14, 16, 18, 20)
sft <- pickSoftThreshold(datExpr, powerVector = power_vec, verbose = 5)
softPower <- 9
adjacency0 <- adjacency(datExpr, power = softPower)
TOM <- TOMsimilarity(adjacency0)
dissTOM <- 1 - TOM
geneTree <- hclust(as.dist(dissTOM), method = "average")
dynamicMods <- cutreeDynamic(dendro = geneTree, distM = dissTOM, deepSplit = 2, pamRespectsDendro = FALSE, minClusterSize = 30)
dynamicColors <- labels2colors(dynamicMods)
MEs <- moduleEigengenes(datExpr, colors = dynamicColors)$eigengenes
trait_df <- data.frame(Sepsis = ifelse(grp69528$groups == "Sepsis", 1, 0))
moduleTraitCor <- cor(MEs, trait_df, use = "p")
moduleTraitP <- corPvalueStudent(moduleTraitCor, nrow(datExpr))

mm_all <- data.frame(cor(datExpr, MEs, use = "p"))
colnames(mm_all) <- gsub("^ME", "MM.", colnames(mm_all))

hub_table <- gene_table |> dplyr::filter(module == best_color)
hub_table <- hub_table |> dplyr::filter(abs(GS.Sepsis) > 0.2, abs(.data[[best_mm_col]]) > 0.8)

urg_genes <- fread(urg_file) |> as.data.frame()
colnames(urg_genes)[1] <- "geneID"

intersect0 <- sort(intersect(intersect(unique(deg_use$geneID), unique(hub_table$geneID)), unique(urg_genes$geneID)))

gene_map <- bitr(intersect0, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
ego <- enrichGO(gene = unique(gene_map$ENTREZID), OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "ALL", pAdjustMethod = "BH", qvalueCutoff = 0.05, readable = TRUE) |> as.data.frame()

ekegg <- enrichKEGG(gene = unique(gene_map$ENTREZID), organism = "hsa", pAdjustMethod = "BH", qvalueCutoff = 0.05) |> as.data.frame()

ereact <- enrichPathway(gene = unique(gene_map$ENTREZID), organism = "human", pAdjustMethod = "BH", qvalueCutoff = 0.05, readable = TRUE) |> as.data.frame()

ml_seed <- fread("LASSO.features.xls") |> as.data.frame()
seed_genes <- seed_genes[seed_genes != "features"]
seed_genes <- intersect(seed_genes, rownames(expr69528))

x0 <- t(expr69528[seed_genes, , drop = FALSE])
y0 <- ifelse(grp69528$groups == "Sepsis", 1, 0)
x0 <- scale(x0)

cv_fit <- cv.glmnet(x0, y0, family = "binomial", alpha = 1, nfolds = 10)
coef0 <- coef(cv_fit, s = "lambda.min")

rf_fit <- randomForest(x = x0, y = as.factor(y0), importance = TRUE, ntree = 500)

ctrl0 <- rfeControl(functions = caretFuncs, method = "cv", number = 10)
svm_fit <- rfe(x = x0, y = as.factor(y0), sizes = c(2,4,6,8,10,12,14), rfeControl = ctrl0, method = "svmLinear")
