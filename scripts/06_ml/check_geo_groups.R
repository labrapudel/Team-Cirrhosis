# Additional pooled-control task. Does not replace A or B.
library(data.table)
library(limma)
args <- commandArgs(trailingOnly=TRUE)
out <- if(length(args)) args[1] else "data/processed/ml/geo_pooled"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
ph <- read.csv("data/raw/GSE25097_phenodata.csv",row.names=1,check.names=FALSE)
g <- ph[["tissue:ch1"]]
counts <- table(g)
stopifnot(length(g)==557,all(counts[c("tumor liver","non_tumor liver","cirrhotic liver","healthy liver")]==c(268,243,40,6)))
expr <- as.matrix(fread("data/raw/GSE25097_expression_matrix.csv"),rownames=1)
stopifnot(identical(colnames(expr),rownames(ph)),all(expr>0))
gd <- read.csv("results/geo/log2/GEO_DEG_log2_all.csv")
genes <- read.csv("data/processed/reference767.csv")$symbol
probes <- setNames(gd$probe,gd$GeneSymbol)[genes]
x <- t(normalizeBetweenArrays(log2(expr),method="quantile")[probes,])
colnames(x) <- genes
ref <- fread("data/processed/ml/geo_A/X_geoA_767_log2.csv",data.table=FALSE)
stopifnot(!anyDuplicated(rownames(x)),nrow(ref)==511,max(abs(x[ref[[1]],genes]-as.matrix(ref[,genes])))<1e-6)
y <- as.integer(g=="tumor liver")
stopifnot(sum(y==0)==289)
fwrite(data.frame(sample_id=rownames(x),group=g,label=y),file.path(out,"labels.csv"))
cover <- read.csv("data/processed/panel_coverage.csv")
for (k in c(767,563)) {
 a <- if(k==767) genes else intersect(genes,cover$gene[cover$all_three])
 z <- scale(x[,a])
 stopifnot(ncol(z)==k,all(is.finite(z)),max(abs(colMeans(z)))<1e-8,max(abs(apply(z,2,sd)-1))<1e-8)
 fwrite(data.frame(sample_id=rownames(x),z,check.names=FALSE),file.path(out,paste0("X_pooled_",k,"_zscore.csv")))
}
fwrite(data.frame(task=c("TCGA","GEO_A","GEO_B","GEO_pooled"),tumor=c(371,268,268,268),control=c(50,243,40,289),total=c(421,511,308,557)),file.path(out,"groups.csv"))
print(counts)
cat("Pooled matrices OK. GEO A overlap verified.\n")
