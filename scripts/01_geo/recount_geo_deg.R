# Run from the repository root with Rscript.
source("config.R")

# Карточка «Пересчитать DEG GEO на log2 (limma)»
# GSE25097 (платформа GPL10687): опухоль (268) против цирроза (40).
# В прошлом семестре limma запускали на линейной шкале: logFC был разностью интенсивностей,
# а не log2-кратностью, и порог |logFC| > 1 отбирал не те гены. Здесь — пересчёт на log2
# и новое пересечение с DEG TCGA-LIHC (padj < 0.05, |log2FC| > 1).

library(limma); library(GEOquery)

PADJ <- PADJ_CUTOFF; LFC <- LFC_CUTOFF
OUT <- file.path(DIR_RESULTS, "geo", "log2"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
show <- interactive()

# ---- 1. Данные ----
expr  <- as.matrix(read.csv(file.path(DIR_RAW, "GSE25097_expression_matrix.csv"), row.names = 1, check.names = FALSE))
pheno <- read.csv(file.path(DIR_RAW, "GSE25097_phenodata.csv"), row.names = 1)
pheno <- pheno[colnames(expr), ]
group <- pheno$tissue.ch1
print(table(group))
cat("Шкала исходной матрицы (мин / медиана / макс):", signif(c(min(expr), median(expr), max(expr)), 3), "\n")
# медиана около 0,1 и максимум около 66 — линейные интенсивности; log2-данные лежали бы примерно в 2–16

# ---- 2. Аннотация платформы: зонд -> символ гена ----
gpl   <- getGEO(GEO_GPL, destdir = DIR_RAW)
annot <- Table(gpl)[, c("ID", "GeneSymbol")]
annot <- annot[!is.na(annot$GeneSymbol) & annot$GeneSymbol != "", ]

# ---- 3. limma: опухоль против цирроза ----
keep <- group %in% c("tumor liver", "cirrhotic liver")
run_limma <- function(m) {
  m <- normalizeBetweenArrays(m, method = "quantile")          # как в исходном ноутбуке
  g <- factor(group[keep], levels = c("cirrhotic liver", "tumor liver"))
  fit <- eBayes(lmFit(m[, keep], model.matrix(~ g)))
  tt <- topTable(fit, coef = 2, number = Inf, adjust.method = "BH")
  tt$probe <- rownames(tt)
  tt <- merge(tt, annot, by.x = "probe", by.y = "ID")
  tt <- tt[order(tt$P.Value), ]
  tt <- tt[!duplicated(tt$GeneSymbol), ]                        # один зонд на ген: самый значимый
  tt$sig <- "ns"
  tt$sig[tt$adj.P.Val < PADJ & tt$logFC >  LFC] <- "up"
  tt$sig[tt$adj.P.Val < PADJ & tt$logFC < -LFC] <- "down"
  tt
}
old <- run_limma(expr)          # как было: без log2 (для сравнения)
new <- run_limma(log2(expr))    # исправлено: log2 (все значения > 0, +1 не нужен)
cat("\nDEG GEO без log2 (как было):", sum(old$sig == "up"), "up,", sum(old$sig == "down"), "down\n")
cat("DEG GEO с log2 (исправлено):", sum(new$sig == "up"), "up,", sum(new$sig == "down"), "down\n")

# ---- 4. Пересечение с TCGA-LIHC ----
tcga <- read.csv(file.path(DIR_RESULTS, "tcga", "lihc_deseq2_all.csv"))
tcga <- tcga[!is.na(tcga$padj) & !is.na(tcga$Symbol) & tcga$Symbol != "", ]
tcga <- tcga[!duplicated(tcga$Symbol), ]
tcga$sig <- "ns"
tcga$sig[tcga$padj < PADJ & tcga$log2FoldChange >  LFC] <- "up"
tcga$sig[tcga$padj < PADJ & tcga$log2FoldChange < -LFC] <- "down"
cat("DEG TCGA с символом гена:", sum(tcga$sig == "up"), "up,", sum(tcga$sig == "down"),
    "down (полные числа по Ensembl: 7124 / 1736; гены без символа в пересечение не попадают)\n")

m <- merge(new[, c("GeneSymbol", "logFC", "adj.P.Val", "sig")],
           tcga[, c("Symbol", "log2FoldChange", "padj", "sig")],
           by.x = "GeneSymbol", by.y = "Symbol", suffixes = c("_geo", "_tcga"))
panel <- m[m$sig_geo != "ns" & m$sig_geo == m$sig_tcga, ]
names(panel) <- c("symbol", "geo_log2FC", "geo_padj", "direction", "tcga_log2FC", "tcga_padj", "tcga_sig")
panel <- panel[order(panel$direction, -abs(panel$geo_log2FC)), -7]
cat("\nНовая панель (общие DEG GEO и TCGA):", sum(panel$direction == "up"), "up,",
    sum(panel$direction == "down"), "down, всего", nrow(panel), "\n")
cat("Значимы в разные стороны (в панель не входят):",
    sum(m$sig_geo != "ns" & m$sig_tcga != "ns" & m$sig_geo != m$sig_tcga), "\n")

# ---- 5. Что стало со старыми 79 генами ----
v <- trimws(readLines(file.path(DIR_RESULTS, "venn", "venna.txt"), encoding = "UTF-8"))
old79 <- v[grepl("^[A-Z0-9-]+$", v)]
cmp <- data.frame(symbol = old79, in_new_panel = old79 %in% panel$symbol)
cmp <- merge(cmp, new[, c("GeneSymbol", "logFC", "adj.P.Val")], by.x = "symbol", by.y = "GeneSymbol", all.x = TRUE)
cat("Из старых", length(old79), "генов в новой панели:", sum(cmp$in_new_panel), "\n")
for (g in c("RFX5", "SULT1C2", "CPS1")) {
  r <- new[new$GeneSymbol == g, ]
  if (nrow(r) == 0) { cat(" ", g, "нет на платформе\n"); next }
  cat(sprintf("  %-8s log2FC = %6.2f  padj = %.3g  -> %s\n", g, r$logFC, r$adj.P.Val, r$sig))
}

# ---- 6. Таблицы и графики ----
write.csv(new,   file.path(OUT, "GEO_DEG_log2_all.csv"), row.names = FALSE)
write.csv(new[new$sig != "ns", ], file.path(OUT, "GEO_DEG_log2_sig.csv"), row.names = FALSE)
write.csv(panel, file.path(DIR_PROCESSED, "panel_genes.csv"), row.names = FALSE)
write.csv(cmp,   file.path(OUT, "old79_vs_new.csv"), row.names = FALSE)

draw <- function(file, w, h, f) {
  png(file.path(OUT, file), width = w, height = h, res = 150); f(); dev.off()
  if (show) tryCatch(f(), error = function(e)
    message("График ", file, " сохранён в results, но не влез в окно Plots — растяни окно"))
}
set.seed(1); s <- sample(which(keep), 30)
draw("boxplot_linear_vs_log2.png", 1800, 800, function() {
  par(mfrow = c(1, 2))
  boxplot(expr[, s], outline = FALSE, las = 2, xaxt = "n", main = "Исходные значения (линейная шкала)")
  boxplot(log2(expr[, s]), outline = FALSE, las = 2, xaxt = "n", main = "После log2")
})
draw("volcano_old_vs_new.png", 1800, 800, function() {
  par(mfrow = c(1, 2))
  for (x in list(list(old, "Без log2 (как было)"), list(new, "С log2 (исправлено)"))) {
    d <- x[[1]]; col <- c(ns = "grey75", up = "#E41A1C", down = "#377EB8")[d$sig]
    plot(d$logFC, -log10(d$adj.P.Val), pch = 20, cex = 0.4, col = col,
         xlab = "logFC", ylab = "-log10(padj)",
         main = sprintf("%s: up %d, down %d", x[[2]], sum(d$sig == "up"), sum(d$sig == "down")))
    abline(v = c(-LFC, LFC), h = -log10(PADJ), lty = 2)
  }
})
draw("venn_geo_tcga.png", 1000, 1000, function() {
  u <- union(new$GeneSymbol[new$sig != "ns"], tcga$Symbol[tcga$sig != "ns"])
  vm <- cbind(GEO = u %in% new$GeneSymbol[new$sig != "ns"], TCGA = u %in% tcga$Symbol[tcga$sig != "ns"])
  vennDiagram(vm, main = "DEG GEO (log2) и DEG TCGA")
})

writeLines(c(paste("Дата:", Sys.time()), capture.output(sessionInfo())), file.path(OUT, "run_passport.txt"))
cat("\nГотово. Результаты в папке", normalizePath(OUT), "\n")
