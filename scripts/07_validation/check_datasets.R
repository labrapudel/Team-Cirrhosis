# Run from the repository root with Rscript.
source("config.R")

# Карточка «Отобрать внешние датасеты для валидации»
# Проверяет три отобранных набора GEO: сколько образцов в каждой группе,
# в какой шкале значения (нужна ли log2) и сколько генов панели есть на платформе.
# Файлы скачиваются один раз в data/external и пригодятся в карточке «Подготовить внешние датасеты».

library(GEOquery); library(org.Hs.eg.db)
options(timeout = 3600)                     # большие файлы качаются долго

DEST  <- file.path(DIR_RAW, "external")
dir.create(DEST, recursive = TRUE, showWarnings = FALSE)
panel <- read.csv(file.path(DIR_PROCESSED, "panel_genes.csv"))   # новая панель: 767 генов
tcga  <- read.csv(file.path(DIR_RESULTS, "tcga", "lihc_deseq2_all.csv"))
panel$ensembl_id <- tcga$ENSEMBL_clean[match(panel$symbol, tcga$Symbol)]     # Ensembl ID для RNA-seq
# ENTREZ ID панели: по нему ищем гены на старых платформах, где символы устарели
panel$entrez <- suppressMessages(mapIds(org.Hs.eg.db, panel$symbol, "ENTREZID", "SYMBOL"))

# Сколько генов панели есть среди идентификаторов платформы
coverage <- function(ids) {
  found <- panel$symbol %in% ids | panel$ensembl_id %in% ids |
           (!is.na(panel$entrez) & panel$entrez %in% ids)
  cat("Генов панели на платформе:", sum(found), "из", nrow(panel), "\n")
  if (any(!found)) cat("Нет (первые 20):", head(panel$symbol[!found], 20), "\n")
  data.frame(gene = panel$symbol, found = found)
}

# Шкала: если 99-й квантиль > 50 и нет отрицательных — значения не логарифмированы
scale_check <- function(x) {
  q <- quantile(x, c(0, 0.5, 0.99), na.rm = TRUE)
  cat("Мин / медиана / 99%:", round(q, 2), "| нужна log2:", q[3] > 50 && q[1] >= 0, "\n")
}

summary_rows <- list()

# ---- 1. GSE63898: ГЦК против цирроза (задача B) ----
es <- getGEO("GSE63898", GSEMatrix = TRUE, destdir = DEST)[[1]]
grp <- pData(es)[["tissue subtype:ch1"]]
cat("\n===== GSE63898,", annotation(es), ":", ncol(es), "образцов,", nrow(es), "зондов\n")
print(table(grp))
scale_check(exprs(es))
sym <- unlist(strsplit(as.character(c(fData(es)[["Gene Symbol"]], fData(es)[["ENTREZ_GENE_ID"]])), " /// "))
cov1 <- coverage(sym)
summary_rows[[1]] <- data.frame(dataset = "GSE63898", task = "B: ГЦК vs цирроз",
  platform = annotation(es), n = ncol(es), groups = paste(names(table(grp)), table(grp), collapse = "; "),
  panel_genes = sum(cov1$found))

# ---- 2. GSE14520: опухоль против нетуморозной ткани (задача A), платформа GPL3921 ----
lst <- getGEO("GSE14520", GSEMatrix = TRUE, destdir = DEST)
es  <- lst[[grep("GPL3921", names(lst))]]
ph  <- pData(es)
tis <- ifelse(is.na(ph[["Tissue:ch1"]]), ph[["tissue:ch1"]], ph[["Tissue:ch1"]])  # в аннотации два написания
grp <- ifelse(grepl("Non-Tumor", tis), "non_tumor", "tumor")
cat("\n===== GSE14520,", annotation(es), ":", ncol(es), "образцов,", nrow(es), "зондов\n")
print(table(grp))
scale_check(exprs(es))
sym <- unlist(strsplit(as.character(c(fData(es)[["Gene Symbol"]], fData(es)[["ENTREZ_GENE_ID"]])), " /// "))
cov2 <- coverage(sym)
summary_rows[[2]] <- data.frame(dataset = "GSE14520", task = "A: опухоль vs нетуморозная",
  platform = annotation(es), n = ncol(es), groups = paste(names(table(grp)), table(grp), collapse = "; "),
  panel_genes = sum(cov2$found))

# ---- 3. GSE144269: опухоль против нетуморозной ткани, RNA-seq (задача A) ----
es  <- getGEO("GSE144269", GSEMatrix = TRUE, destdir = DEST)[[1]]   # тут только аннотация образцов
grp <- pData(es)[["tumor/non-tumor:ch1"]]
f   <- file.path(DEST, "GSE144269", "GSE144269_RSEM_GeneCounts.txt.gz")
if (!file.exists(f)) getGEOSuppFiles("GSE144269", baseDir = DEST, filter_regex = "RSEM")
cnt <- read.delim(f, check.names = FALSE)
cat("\n===== GSE144269, RNA-seq:", ncol(cnt) - 1, "образцов,", nrow(cnt), "генов\n")
print(table(grp))
scale_check(as.matrix(cnt[, -1]))
ids <- sub("\\.\\d+$", "", unlist(strsplit(cnt[[1]], "|", fixed = TRUE)))  # ENSG...|SYMBOL
cov3 <- coverage(ids)
summary_rows[[3]] <- data.frame(dataset = "GSE144269", task = "A: опухоль vs нетуморозная",
  platform = annotation(es), n = ncol(cnt) - 1, groups = paste(names(table(grp)), table(grp), collapse = "; "),
  panel_genes = sum(cov3$found))

# ---- Итог ----
res <- do.call(rbind, summary_rows)
print(res, right = FALSE)
cov <- data.frame(gene = panel$symbol, GSE63898 = cov1$found, GSE14520 = cov2$found, GSE144269 = cov3$found)
cov$all_three <- cov$GSE63898 & cov$GSE14520 & cov$GSE144269
cat("\nГенов панели во всех трёх наборах:", sum(cov$all_three), "из", nrow(cov), "\n")
write.csv(res, file.path(DIR_PROCESSED, "datasets_summary.csv"), row.names = FALSE)
write.csv(cov, file.path(DIR_PROCESSED, "panel_coverage.csv"),   row.names = FALSE)
