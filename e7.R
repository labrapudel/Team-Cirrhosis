source("scripts/06_ml/06_ml.R")
out <- "results/ml"
coef_table <- function(model,s,file) {
 b <- as.matrix(coef(model,s=s))
 write.csv(data.frame(gene=rownames(b)[-1],beta=b[-1,1]),file.path(out,file),row.names=FALSE)
}
coef_table(final_model,final_lambda,"lasso767.csv")
x <- data.table::fread("data/processed/ml/tcga/X_tcga_563_vst.csv",data.table=FALSE)
stopifnot(identical(x$sample_id,tcga$meta$sample_id),ncol(x)==564,!anyDuplicated(names(x)))
x <- as.matrix(x[-1])
stopifnot(all(is.finite(x)),max(abs(x-tcga$x[,colnames(x)]))<1e-5)
loss7 <- sapply(1:3,function(i) cv_loss(x,tcga$y,folds[,i]))
s <- lambda_grid[which.min(rowMeans(loss7))]
m <- fit_path(z_apply(x,z_fit(x)),tcga$y)
coef_table(m,s,"lasso563.csv")
saveRDS(list(model=m,lambda=s,genes=colnames(x),threshold=.5,scale="per cohort sample SD"),file.path(out,"frozen.rds"))
for(id in c("GSE63898","GSE14520","GSE144269")){
 a <- data.table::fread(paste0("data/processed/external/",id,"_X_log2.csv"),data.table=FALSE)
 stopifnot(!anyDuplicated(a$sample),setequal(names(a)[-1],colnames(x)))
 v <- as.matrix(a[,colnames(x)])
 stopifnot(all(is.finite(v)))
 p <- drop(predict(m,z_apply(v,z_fit(v)),s=s,type="response"))
 write.csv(data.frame(sample=a$sample,score=p,lambda=s),file.path(out,paste0(id,"_pred.csv")),row.names=FALSE)
}
print(s)
