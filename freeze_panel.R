f <- "data/processed/panel_genes.csv"
a <- read.csv(f)
ref <- read.csv("data/processed/reference767.csv")
stopifnot(nrow(ref)==767,!anyDuplicated(ref$symbol),!anyDuplicated(a$symbol),all(ref$symbol %in% a$symbol))
b <- a[match(ref$symbol,a$symbol),]
stopifnot(identical(b$direction,ref$direction))
write.csv(a,"results/geo/log2/discovery_panel.csv",row.names=FALSE)
write.csv(a[!a$symbol %in% ref$symbol,],"results/geo/log2/extra.csv",row.names=FALSE)
print(setdiff(a$symbol,ref$symbol))
write.csv(b,f,row.names=FALSE)
