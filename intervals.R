source("scripts/06_ml/06_ml.R")
set.seed(42)
ba_ci <- function(y,p,id=seq_along(y)){
 groups <- split(seq_along(y),id)
 values <- replicate(2000,{
  ix <- unlist(groups[sample.int(length(groups),replace=TRUE)],use.names=FALSE)
  mean(c(mean(p[ix][y[ix]==1]>=.5),mean(p[ix][y[ix]==0]<.5)))
 })
 quantile(values,c(.025,.975),na.rm=TRUE)
}
ci <- rbind(matrix(.5,3,2),ba_ci(tcga$y,oof_scores,patients),ba_ci(geo_a$y,scores_a),ba_ci(geo_b$y,scores_b))
write.csv(cbind(metrics,ba_low=ci[,1],ba_high=ci[,2]),"results/ml/e0_e3_intervals.csv",row.names=FALSE)
