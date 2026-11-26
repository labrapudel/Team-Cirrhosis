# Run from the repository root with Rscript.
source("config.R")

# standardize_labels_ab.R — матрицы признаков для ML, метки задач A и B, z-score и фолды CV.
# Нужны файлы: panel_genes.csv, panel_coverage.csv, GEO_DEG_log2_all.csv, GSE25097_expression_matrix.csv,
#   GSE25097_phenodata.csv, LIHC_RNAseq_SE.rds, LIHC_DESeq2_all.csv. Результат: results/tcga, geo_A, geo_B.
# Панель генов: 767 (вся панель) и 563 (есть во всех трёх внешних наборах).
#   TCGA-LIHC (обучение): VST по счётчикам, 421 образец, метка Tumor / Normal, фолды CV по patient_id.
#   GEO GSE25097 (тест):  log2 -> квантильная нормализация -> зонд гена как в пересчёте DEG;
#                         задача A — опухоль 268 против non_tumor 243; задача B — опухоль 268 против цирроза 40.
# z-score по генам: параметры (среднее, SD) считаются по обучающей части и без меток:
#   TCGA — по всем 421 образцам (на них обучается финальная модель), внутри CV — заново по обучающим фолдам
#   (функции zfit / zapply ниже); GEO — по своему набору задачи (A или B), как в дизайне ML-эксперимента
#   («каждый датасет стандартизируется отдельно»).

suppressPackageStartupMessages({
  library(SummarizedExperiment); library(DESeq2); library(limma); library(data.table)
})

# ---- параметры ----
PANEL    <- file.path(DIR_PROCESSED, "panel_genes.csv")         # 767 генов (350 up / 417 down)
COVER    <- file.path(DIR_PROCESSED, "panel_coverage.csv")              # all_three = TRUE -> 563 гена
GEO_DEG  <- file.path(file.path(DIR_RESULTS, "geo", "log2"), "GEO_DEG_log2_all.csv")    # зонд каждого гена в пересчёте DEG
GEO_EXPR <- file.path(DIR_RAW, "GSE25097_expression_matrix.csv")
GEO_PH   <- file.path(DIR_RAW, "GSE25097_phenodata.csv")
GEO_REF  <- file.path(DIR_RAW, "GEO_GSE25097_log2_qnorm_panel767.csv")   # ранее отправленная матрица (сверка)
TCGA_SE  <- file.path(DIR_RAW, "LIHC_RNAseq_SE.rds")
TCGA_DEG <- file.path(DIR_RESULTS, "tcga", "lihc_deseq2_all.csv")
OUT <- file.path(DIR_PROCESSED, "ml")
N_FOLDS <- 5; N_REPEATS <- 3
set.seed(PROJECT_SEED)
for (d in file.path(OUT, c("tcga", "geo_A", "geo_B"))) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# z-score: параметры по обучающей части, применение к любой части
zfit   <- function(X) list(mu = colMeans(X), sd = apply(X, 2, sd))
zapply <- function(X, f) sweep(sweep(X, 2, f$mu, "-"), 2, f$sd, "/")
save_x <- function(X, ids, file) fwrite(data.frame(sample_id = ids, X, check.names = FALSE), file)

# ---- 1. панель генов ----
panel <- read.csv(PANEL)
cover <- read.csv(COVER)
genes767 <- panel$symbol
genes563 <- intersect(genes767, cover$gene[cover$all_three])
cat(sprintf("Панель: %d генов (up %d, down %d); для внешней валидации: %d\n", length(genes767),
            sum(panel$direction == "up"), sum(panel$direction == "down"), length(genes563)))
stopifnot(length(genes767) == 767, sum(panel$direction == "up") == 350, length(genes563) == 563,
          !anyDuplicated(genes767))
dir_of <- setNames(panel$direction, panel$symbol)

# ---- 2. TCGA: VST и выбор генов ----
rna <- readRDS(TCGA_SE)
rna$group      <- ifelse(rna$sample_type == "Solid Tissue Normal", "Normal", "Tumor")
rna$patient_id <- substr(colnames(rna), 1, 12)
stopifnot(!anyDuplicated(paste(rna$patient_id, rna$group)))
print(table(rna$group))                                   # ожидается: Normal 50, Tumor 371
stopifnot(sum(rna$group == "Tumor") == 371, sum(rna$group == "Normal") == 50)

cnt <- assay(rna, "unstranded")
cnt <- cnt[rowSums(cnt >= 10) >= 5, ]
stopifnot(nrow(cnt) == 29340)                             # столько же генов в таблице DESeq2
set.seed(PROJECT_SEED)
vst_mat <- vst(cnt, blind = TRUE, nsub = 1000, fitType = "parametric")   # метки групп не используются

# символ -> Ensembl: то же правило, что при сборке панели (первая строка символа в таблице DESeq2),
# затем сверка с аннотацией объекта rowData(rna)$gene_name
deg <- read.csv(TCGA_DEG)
deg <- deg[!duplicated(deg$Symbol), ]
ens <- setNames(deg$Gene, deg$Symbol)[genes767]
stopifnot(!anyNA(ens), all(ens %in% rownames(vst_mat)))
stopifnot(all.equal(unname(setNames(deg$log2FoldChange, deg$Symbol)[genes767]), panel$tcga_log2FC))
name_obj <- as.character(rowData(rna)[ens, "gene_name"])
n_name_diff <- sum(name_obj != genes767)
cat("Символы панели, отличающиеся от gene_name объекта:", n_name_diff,
    if (n_name_diff) paste0("(", paste(genes767[name_obj != genes767], name_obj[name_obj != genes767], sep = "->", collapse = ", "), ")") else "", "\n")

X_tcga <- t(vst_mat[ens, ]); colnames(X_tcga) <- genes767
stopifnot(identical(rownames(X_tcga), colnames(rna)))

# метки и фолды: 5 фолдов x 3 повтора, группы по patient_id, стратификация по наличию нормы у пациента
meta_tcga <- data.frame(sample_id = colnames(rna), patient_id = rna$patient_id, group = rna$group,
                        label = as.integer(rna$group == "Tumor"))
pts <- unique(meta_tcga$patient_id)
paired <- intersect(meta_tcga$patient_id[meta_tcga$group == "Tumor"], meta_tcga$patient_id[meta_tcga$group == "Normal"])
cat("Пациентов с опухолью и нормой (парные):", length(paired), "\n")
for (r in seq_len(N_REPEATS)) {
  set.seed(42 + r)
  fp <- setNames(integer(length(pts)), pts)
  for (s in list(paired, setdiff(pts, paired))) { s <- sample(s); fp[s] <- rep_len(seq_len(N_FOLDS), length(s)) }
  meta_tcga[[paste0("fold_r", r)]] <- unname(fp[meta_tcga$patient_id])
}
fold_tab <- do.call(rbind, lapply(seq_len(N_REPEATS), function(r)
  data.frame(repeat_ = r, fold = seq_len(N_FOLDS),
             tumor  = as.vector(table(factor(meta_tcga[[paste0("fold_r", r)]][meta_tcga$group == "Tumor"], 1:N_FOLDS))),
             normal = as.vector(table(factor(meta_tcga[[paste0("fold_r", r)]][meta_tcga$group == "Normal"], 1:N_FOLDS))))))
# пациент целиком в одном фолде
for (r in seq_len(N_REPEATS)) stopifnot(all(tapply(meta_tcga[[paste0("fold_r", r)]], meta_tcga$patient_id,
                                                   function(v) length(unique(v))) == 1))

# ---- 3. GEO: log2 -> квантильная нормализация -> зонд гена ----
expr <- as.matrix(fread(GEO_EXPR), rownames = 1)              # первый столбец — ID зонда
ph   <- read.csv(GEO_PH, row.names = 1, check.names = FALSE)
stopifnot(identical(colnames(expr), rownames(ph)), all(expr > 0))
cat(sprintf("GEO: %d зондов x %d образцов; диапазон %.3f..%.1f (линейная шкала)\n",
            nrow(expr), ncol(expr), min(expr), max(expr)))
geo <- normalizeBetweenArrays(log2(expr), method = "quantile")   # как в пересчёте DEG (recount_geo_deg.R)
gd  <- read.csv(GEO_DEG)
probe <- setNames(gd$probe, gd$GeneSymbol)[genes767]
stopifnot(!anyNA(probe), all(probe %in% rownames(geo)))
stopifnot(all.equal(unname(setNames(gd$logFC, gd$GeneSymbol)[genes767]), panel$geo_log2FC))
X_geo <- t(geo[probe, ]); colnames(X_geo) <- genes767
tissue <- ph[["tissue:ch1"]]
print(table(tissue))

# сверка с матрицей, отправленной Турабу 17.11
ref_diff <- NA
if (file.exists(GEO_REF)) {
  ref <- fread(GEO_REF, data.table = FALSE)
  stopifnot(identical(ref$sample, rownames(X_geo)), identical(ref$tissue, tissue))
  ref_diff <- max(abs(as.matrix(ref[, genes767]) - X_geo))
  cat("Макс. отличие от GEO_GSE25097_log2_qnorm_panel767.csv:", format(ref_diff), "\n")
}

task_def <- list(A = c(tumor = "tumor liver", control = "non_tumor liver"),
                 B = c(tumor = "tumor liver", control = "cirrhotic liver"))
expected <- list(A = c(268, 243), B = c(268, 40))

# ---- 4. запись матриц: сырые значения, z-score, метки, параметры z ----
checks <- list()
add_check <- function(...) checks[[length(checks) + 1]] <<- data.frame(...)
dir_check <- function(X, lab, genes) {      # знак разности средних «опухоль - контроль» против direction
  dm <- colMeans(X[lab == 1, genes, drop = FALSE]) - colMeans(X[lab == 0, genes, drop = FALSE])
  ok <- ifelse(dm > 0, "up", "down") == dir_of[genes]
  list(n_ok = sum(ok), bad = genes[!ok])
}
write_set <- function(X, ids, lab, dir_out, prefix, scale_name, n_exp) {
  for (gs in list(list(n = 767, g = genes767), list(n = 563, g = genes563))) {
    Xg <- X[, gs$g, drop = FALSE]
    f  <- zfit(Xg); Z <- zapply(Xg, f)
    save_x(Xg, ids, file.path(dir_out, sprintf("X_%s_%d_%s.csv", prefix, gs$n, scale_name)))
    save_x(Z,  ids, file.path(dir_out, sprintf("X_%s_%d_zscore.csv", prefix, gs$n)))
    fwrite(data.frame(gene = gs$g, mean = f$mu, sd = f$sd), file.path(dir_out, sprintf("zparams_%s_%d.csv", prefix, gs$n)))
    dc <- dir_check(Xg, lab, gs$g)
    add_check(matrix = sprintf("%s_%d", prefix, gs$n), samples = nrow(Xg), genes = ncol(Xg),
              samples_expected = n_exp, tumor = sum(lab == 1), control = sum(lab == 0),
              na = sum(is.na(Xg)), min_sd = round(min(f$sd), 3),
              z_mean_max = signif(max(abs(colMeans(Z))), 2), z_sd_range = paste(round(range(apply(Z, 2, sd)), 6), collapse = "-"),
              direction_ok = dc$n_ok, direction_bad = paste(dc$bad, collapse = " "))
  }
}

write_set(X_tcga, meta_tcga$sample_id, meta_tcga$label, file.path(OUT, "tcga"), "tcga", "vst", 421)
fwrite(meta_tcga, file.path(OUT, "tcga", "meta_tcga.csv"))
fwrite(fold_tab, file.path(OUT, "tcga", "folds_summary.csv"))

for (tk in names(task_def)) {
  keep <- tissue %in% task_def[[tk]]
  lab  <- as.integer(tissue[keep] == task_def[[tk]][["tumor"]])
  stopifnot(sum(lab == 1) == expected[[tk]][1], sum(lab == 0) == expected[[tk]][2])
  ids  <- rownames(X_geo)[keep]
  dout <- file.path(OUT, paste0("geo_", tk))
  write_set(X_geo[keep, ], ids, lab, dout, paste0("geo", tk), "log2", sum(expected[[tk]]))
  fwrite(data.frame(sample_id = ids, tissue = tissue[keep], label = lab), file.path(dout, sprintf("meta_geo%s.csv", tk)))
}

genes_tab <- data.frame(symbol = genes767, direction = panel$direction, ensembl_tcga = unname(ens),
                        probe_geo = unname(probe), in_563 = genes767 %in% genes563)
fwrite(genes_tab, file.path(OUT, "genes_panel.csv"))
checks <- do.call(rbind, checks)
checks$ok_size <- checks$samples == checks$samples_expected
fwrite(checks, file.path(OUT, "checks.csv"))
cat("\nПроверки:\n"); print(checks[, c("matrix", "samples", "genes", "tumor", "control", "na", "min_sd",
                                        "z_mean_max", "direction_ok")], row.names = FALSE)
for (i in which(checks$direction_bad != "")) cat(sprintf("  %s: направление средних не совпало у %s\n",
                                                         checks$matrix[i], checks$direction_bad[i]))
stopifnot(all(checks$ok_size), all(checks$na == 0), all(checks$min_sd > 0))

# ---- 5. контроль качества: PCA по z-score 767 генов ----
png(file.path(OUT, "pca_matrices.png"), width = 3000, height = 1050, res = 200)
par(mfrow = c(1, 3), mar = c(4.2, 4.2, 3, 1))
pca_plot <- function(file, meta_file, title, lab_names) {
  Z <- as.matrix(fread(file, data.table = FALSE)[, -1]); lab <- fread(meta_file)$label
  pc <- prcomp(Z); ve <- round(100 * summary(pc)$importance[2, 1:2], 1)
  plot(pc$x[, 1:2], col = ifelse(lab == 1, "#C0392B", "#2E6DB4"), pch = 19, cex = 0.7,
       xlab = sprintf("PC1 (%.1f%%)", ve[1]), ylab = sprintf("PC2 (%.1f%%)", ve[2]), main = title)
  legend("topright", sprintf("%s (%d)", lab_names, c(sum(lab == 1), sum(lab == 0))),
         col = c("#C0392B", "#2E6DB4"), pch = 19, bty = "n", cex = 0.9)
}
pca_plot(file.path(OUT, "tcga", "X_tcga_767_zscore.csv"), file.path(OUT, "tcga", "meta_tcga.csv"),
         "TCGA-LIHC, 767 генов (VST, z)", c("опухоль", "норма"))
pca_plot(file.path(OUT, "geo_A", "X_geoA_767_zscore.csv"), file.path(OUT, "geo_A", "meta_geoA.csv"),
         "GEO, задача A (log2, z)", c("опухоль", "non_tumor"))
pca_plot(file.path(OUT, "geo_B", "X_geoB_767_zscore.csv"), file.path(OUT, "geo_B", "meta_geoB.csv"),
         "GEO, задача B (log2, z)", c("опухоль", "цирроз"))
dev.off()

# ---- 6. паспорт запуска ----
writeLines(c(
  paste("Дата запуска:", format(Sys.time(), "%Y-%m-%d %H:%M")),
  sprintf("Панель: %d генов (%s), для внешней валидации %d (%s, all_three)", length(genes767), PANEL, length(genes563), COVER),
  "TCGA: assay unstranded, фильтр rowSums(counts >= 10) >= 5 (29 340 генов), DESeq2::vst(blind = TRUE, nsub = 1000, parametric), seed 42",
  "TCGA: символ -> Ensembl по LIHC_DESeq2_all.csv (первая строка символа, как при сборке панели)",
  sprintf("TCGA: фолды %d x %d повтора, группы по patient_id, стратификация парных/непарных пациентов, seed 42+r", N_FOLDS, N_REPEATS),
  "GEO: log2 -> limma::normalizeBetweenArrays(quantile) по всем 37 582 зондам -> зонд гена из GEO_DEG_log2_all.csv",
  sprintf("GEO: сверка с GEO_GSE25097_log2_qnorm_panel767.csv, макс. отличие %s", format(ref_diff)),
  "Задача A: tumor liver (1) против non_tumor liver (0); задача B: tumor liver (1) против cirrhotic liver (0)",
  "z-score: (x - mean) / sd по гену; TCGA — по 421 образцу; GEO — по образцам своей задачи; метки не используются",
  "", capture.output(sessionInfo())), file.path(OUT, "run_passport.txt"))
cat("\nГотово:", normalizePath(OUT), "\n")
