# Run from the repository root with Rscript.
source("config.R")

# Карточка «Подготовить внешние датасеты к валидации»
# Приводит три внешних набора GEO к единому виду для проверки модели:
#   одна строка — образец, один столбец — ген из 563 общих генов панели;
#   значения: log2-экспрессия, затем z-score по каждому гену внутри набора;
#   метка: 1 — опухоль (ГЦК), 0 — контроль (цирроз или нетуморозная ткань).
# Метки при подготовке не используются (зонд для гена выбирается по средней экспрессии),
# чтобы внешние данные не влияли на модель.

suppressPackageStartupMessages({ library(GEOquery); library(org.Hs.eg.db) })

SRC <- file.path(DIR_RAW, "external")     # матрицы, скачанные в прошлой карточке
OUT <- file.path(DIR_PROCESSED, "external"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# ---- 563 общих гена панели ----
cov   <- read.csv(file.path(DIR_PROCESSED, "panel_coverage.csv"))
genes <- cov$gene[cov$all_three]
tcga  <- read.csv(file.path(DIR_RESULTS, "tcga", "lihc_deseq2_all.csv"))
panel <- data.frame(symbol = genes,
  entrez  = unname(suppressMessages(mapIds(org.Hs.eg.db, genes, "ENTREZID", "SYMBOL"))),
  ensembl = tcga$ENSEMBL_clean[match(genes, tcga$Symbol)])
cat("Генов в панели:", nrow(panel), "\n")
stopifnot(nrow(panel) == 563)

# ---- для каждого гена панели — один зонд с наибольшей средней экспрессией ----
collapse_panel <- function(expr, ids_per_row) {
  # ids_per_row: список, для каждой строки матрицы — все её идентификаторы (символы, ENTREZ, Ensembl)
  long <- data.frame(row = rep(seq_along(ids_per_row), lengths(ids_per_row)), id = unlist(ids_per_row))
  avg  <- rowMeans(expr, na.rm = TRUE)
  pick <- sapply(seq_len(nrow(panel)), function(i) {
    rows <- unique(long$row[long$id %in% na.omit(c(panel$symbol[i], panel$entrez[i], panel$ensembl[i]))])
    if (length(rows) == 0) NA_integer_ else rows[which.max(avg[rows])]
  })
  m <- expr[pick, , drop = FALSE]
  rownames(m) <- panel$symbol
  m
}
split_ids <- function(...) {
  cols <- list(...)
  lapply(seq_along(cols[[1]]), function(i)
    trimws(unlist(strsplit(as.character(sapply(cols, `[`, i)), "///"))))
}

# ---- сохранение набора: log-матрица, z-score, метки ----
summary_rows <- list()
save_set <- function(name, task, m, label, group) {
  stopifnot(!anyNA(m), ncol(m) == length(label))
  z <- t(scale(t(m)))                                   # z-score по гену внутри набора
  if (anyNA(z)) { cat(name, ": генов с нулевым разбросом:", sum(rowSums(is.na(z)) > 0), "(z = 0)\n"); z[is.na(z)] <- 0 }
  X <- data.frame(sample = colnames(m), t(z), check.names = FALSE)
  write.csv(X, file.path(OUT, paste0(name, "_X_zscore.csv")), row.names = FALSE)
  write.csv(data.frame(sample = colnames(m), t(m), check.names = FALSE),
            file.path(OUT, paste0(name, "_X_log2.csv")), row.names = FALSE)
  write.csv(data.frame(sample = colnames(m), label = label, group = group),
            file.path(OUT, paste0(name, "_y.csv")), row.names = FALSE)
  saveRDS(list(X = t(z), y = label, group = group, task = task), file.path(OUT, paste0(name, ".rds")))
  cat(sprintf("%-10s %s: %d образцов x %d генов; опухоль %d, контроль %d\n",
              name, task, ncol(m), nrow(m), sum(label == 1), sum(label == 0)))
  summary_rows[[length(summary_rows) + 1]] <<- data.frame(dataset = name, task = task,
    samples = ncol(m), genes = nrow(m), tumor = sum(label == 1), control = sum(label == 0))
  invisible(z)
}

# ---- 1. GSE63898: ГЦК против цирроза (задача B), уже log2 ----
local_geo <- function(f) getGEO(filename = file.path(SRC, f), destdir = SRC)   # только локальные файлы, без интернета
es  <- local_geo("GSE63898_series_matrix.txt.gz")
grp <- pData(es)[["tissue subtype:ch1"]]
m   <- collapse_panel(exprs(es), split_ids(fData(es)[["Gene Symbol"]], fData(es)[["ENTREZ_GENE_ID"]]))
z1  <- save_set("GSE63898", "B", m, as.integer(grepl("carcinoma", grp)), grp)

# ---- 2. GSE14520, платформа GPL3921: опухоль против нетуморозной ткани (задача A), уже log2 ----
es  <- local_geo("GSE14520-GPL3921_series_matrix.txt.gz")
ph  <- pData(es)
tis <- ifelse(is.na(ph[["Tissue:ch1"]]), ph[["tissue:ch1"]], ph[["Tissue:ch1"]])
m   <- collapse_panel(exprs(es), split_ids(fData(es)[["Gene Symbol"]], fData(es)[["ENTREZ_GENE_ID"]]))
z2  <- save_set("GSE14520", "A", m, as.integer(!grepl("Non-Tumor", tis)), tis)

# ---- 3. GSE144269: RNA-seq counts -> log2(CPM + 1) (задача A) ----
es  <- local_geo("GSE144269_series_matrix.txt.gz")
ph  <- pData(es)
ph$col <- sub(".*\\[(.*)\\].*", "\\1", ph$title)        # «pat 10 tumor [HDV_10A_S33]» -> HDV_10A_S33
cnt <- read.delim(file.path(SRC, "GSE144269", "GSE144269_RSEM_GeneCounts.txt.gz"), check.names = FALSE)
ids <- strsplit(cnt[[1]], "|", fixed = TRUE)
ids <- lapply(ids, function(x) sub("\\.\\d+$", "", x))   # ENSG00000000003.14|TSPAN6 -> ENSG00000000003, TSPAN6
cnt <- as.matrix(cnt[, -1])
cnt <- cnt[, ph$col]                                      # порядок столбцов как в аннотации
logcpm <- log2(t(t(cnt) / colSums(cnt)) * 1e6 + 1)        # нормировка на размер библиотеки
m   <- collapse_panel(logcpm, ids)
grp <- ph[["tumor/non-tumor:ch1"]]
z3  <- save_set("GSE144269", "A", m, as.integer(grp == "tumor"), grp)

summary_df <- do.call(rbind, summary_rows)
write.csv(summary_df, file.path(OUT, "summary.csv"), row.names = FALSE)
print(summary_df)

# ---- PCA: видно ли разделение групп на генах панели ----
draw <- function() {
  par(mfrow = c(1, 3))
  sets <- list(GSE63898 = z1, GSE14520 = z2, GSE144269 = z3)
  for (nm in names(sets)) {
    y  <- readRDS(file.path(OUT, paste0(nm, ".rds")))$y
    pc <- prcomp(t(sets[[nm]]))
    ve <- round(100 * pc$sdev[1:2]^2 / sum(pc$sdev^2))
    plot(pc$x[, 1], pc$x[, 2], pch = 19, cex = 0.7, col = ifelse(y == 1, "#E41A1C", "#377EB8"),
         xlab = sprintf("PC1 (%d%%)", ve[1]), ylab = sprintf("PC2 (%d%%)", ve[2]), main = nm)
    legend("topright", c("опухоль", "контроль"), col = c("#E41A1C", "#377EB8"), pch = 19, bty = "n", cex = 0.9)
  }
}
png(file.path(OUT, "pca_external.png"), width = 2400, height = 850, res = 150); draw(); dev.off()
if (interactive()) tryCatch(draw(), error = function(e) message("PCA сохранён в results; растяни окно Plots, чтобы увидеть его здесь"))

writeLines(c(paste("Дата:", Sys.time()), "Панель: 563 общих гена (panel_coverage.csv, all_three)",
  "Зонд для гена: наибольшая средняя экспрессия; GSE144269: log2(CPM + 1); z-score по гену внутри набора",
  "", capture.output(sessionInfo())), file.path(OUT, "run_passport.txt"))
cat("Готово. Результаты в", normalizePath(OUT), "\n")
