# Run from the repository root with Rscript.
source("config.R")

# GO/KEGG-обогащение для DEG TCGA-LIHC (карточка «GO/KEGG-обогащение для TCGA»)
# По дизайну блока GO/KEGG: UP и DOWN отдельно, universe = все протестированные гены,
# GO по ENSEMBL, KEGG по ENTREZID, simplify для GO, dotplot и barplot.

suppressPackageStartupMessages({
  library(clusterProfiler); library(org.Hs.eg.db); library(enrichplot); library(ggplot2)
})

# ---- параметры ----
IN <- file.path(DIR_RESULTS, "tcga", "lihc_deseq2_all.csv")
sensitivity <- identical(Sys.getenv("TCGA_ENRICHMENT_MODE"), "basemean10")
OUT <- file.path(DIR_RESULTS, "enrichment", if (sensitivity) "tcga_basemean10" else "tcga")
PADJ <- PADJ_CUTOFF; LFC <- LFC_CUTOFF; MIN_BASEMEAN <- if (sensitivity) 10 else 0   # пороги DEG + фильтр слабо экспрессируемых генов
GO_ONT <- c("BP", "MF", "CC")          # BP основной, MF и CC в приложение
RUN_GSEA <- !sensitivity                      # GSEA уже посчитана в первом прогоне
set.seed(PROJECT_SEED)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# ---- списки генов ----
d <- read.csv(IN)
tested <- !is.na(d$padj)
universe_ens <- unique(d$ENSEMBL_clean[tested])
expressed <- d$baseMean >= MIN_BASEMEAN
up_ens <- unique(d$ENSEMBL_clean[tested & expressed & d$padj < PADJ & d$log2FoldChange >  LFC])
dn_ens <- unique(d$ENSEMBL_clean[tested & expressed & d$padj < PADJ & d$log2FoldChange < -LFC])
cat(sprintf("Universe: %d, UP: %d, DOWN: %d\n", length(universe_ens), length(up_ens), length(dn_ens)))
# контрольные числа проекта: 29 340 протестированных, 7 124 UP, 1 736 DOWN
# stopifnot(length(up_ens) == 7124, length(dn_ens) == 1736)
lists <- list(UP = up_ens, DOWN = dn_ens)
label <- c(UP = "повышенные в ГЦК", DOWN = "пониженные в ГЦК")

# ---- ENSEMBL -> ENTREZID для KEGG ----
map <- suppressWarnings(bitr(universe_ens, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org.Hs.eg.db))
map <- map[!duplicated(map$ENSEMBL), ]
to_entrez <- function(x) unique(map$ENTREZID[map$ENSEMBL %in% x])
universe_ez <- unique(map$ENTREZID)
mapping <- data.frame(
  list = c("universe", "UP", "DOWN"),
  n_ensembl = c(length(universe_ens), length(up_ens), length(dn_ens)),
  n_entrez  = c(length(universe_ez), length(to_entrez(up_ens)), length(to_entrez(dn_ens))))
mapping$lost_pct <- round(100 * (1 - mapping$n_entrez / mapping$n_ensembl), 1)
write.csv(mapping, file.path(OUT, "mapping_report.csv"), row.names = FALSE)

# ---- вспомогательные функции ----
n_rows <- function(res) if (is.null(res)) 0L else nrow(as.data.frame(res))
save_tab <- function(res, name) {
  df <- if (is.null(res)) data.frame() else as.data.frame(res)
  write.csv(df, file.path(OUT, paste0(name, ".csv")), row.names = FALSE)
  nrow(df)
}
style <- theme(plot.title = element_text(face = "bold", size = 12),
               axis.text.y = element_text(size = 9))
plot_pair <- function(res, name, title) {
  if (n_rows(res) == 0) return(invisible(NULL))
  p1 <- dotplot(res, showCategory = 15) + ggtitle(title) + style
  p2 <- barplot(res, showCategory = 15) + ggtitle(title) + style
  ggsave(file.path(OUT, paste0(name, "_dotplot.png")), p1, width = 20, height = 15, units = "cm", dpi = 300, bg = "white")
  ggsave(file.path(OUT, paste0(name, "_barplot.png")), p2, width = 20, height = 15, units = "cm", dpi = 300, bg = "white")
  if (interactive()) { print(p1); print(p2) }
}

# ---- ORA: GO и KEGG по UP и DOWN ----
summary_rows <- list()
add_row <- function(...) summary_rows[[length(summary_rows) + 1]] <<- data.frame(...)
for (dir in names(lists)) {
  for (ont in GO_ONT) {
    ego <- enrichGO(lists[[dir]], OrgDb = org.Hs.eg.db, keyType = "ENSEMBL", ont = ont,
                    universe = universe_ens, pAdjustMethod = "BH",
                    pvalueCutoff = 0.05, qvalueCutoff = 0.05,
                    minGSSize = 10, maxGSSize = 500, readable = TRUE)
    name <- sprintf("TCGA_%s_GO_%s", dir, ont)
    n_raw <- save_tab(ego, name); n_simp <- NA
    if (n_raw > 0) {
      egs <- simplify(ego, cutoff = 0.7, by = "p.adjust", select_fun = min)
      n_simp <- save_tab(egs, paste0(name, "_simplified"))
      if (ont == "BP") plot_pair(egs, name, sprintf("GO BP: %s гены TCGA-LIHC", label[[dir]]))
    }
    add_row(list = dir, analysis = paste0("GO_", ont), n_genes = length(lists[[dir]]),
            n_terms = n_raw, n_simplified = n_simp)
  }
  genes_ez <- to_entrez(lists[[dir]])
  ek <- enrichKEGG(genes_ez, organism = "hsa", keyType = "kegg", universe = universe_ez,
                   pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05,
                   minGSSize = 10, maxGSSize = 500)
  if (n_rows(ek) > 0) ek <- setReadable(ek, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  name <- sprintf("TCGA_%s_KEGG", dir)
  n_k <- save_tab(ek, name)
  plot_pair(ek, name, sprintf("KEGG: %s гены TCGA-LIHC", label[[dir]]))
  add_row(list = dir, analysis = "KEGG", n_genes = length(genes_ez), n_terms = n_k, n_simplified = NA)
}

# ---- GSEA GO BP по всем протестированным генам (ранжирование по stat) ----
if (RUN_GSEA) {
  gl <- d[tested & !is.na(d$stat), c("ENSEMBL_clean", "stat")]
  gl <- gl[!duplicated(gl$ENSEMBL_clean), ]
  ranks <- sort(setNames(gl$stat, gl$ENSEMBL_clean), decreasing = TRUE)
  gse <- gseGO(ranks, OrgDb = org.Hs.eg.db, keyType = "ENSEMBL", ont = "BP",
               minGSSize = 15, maxGSSize = 500, pvalueCutoff = 0.05, eps = 0, seed = TRUE, verbose = FALSE)
  n_g <- save_tab(gse, "TCGA_ALL_GSEA_GO_BP")
  if (n_g > 0) {
    p <- dotplot(gse, showCategory = 10, split = ".sign") + facet_grid(. ~ .sign) +
      ggtitle("GSEA GO BP: все гены TCGA-LIHC (ранжирование по stat)") + style
    ggsave(file.path(OUT, "TCGA_ALL_GSEA_GO_BP_dotplot.png"), p, width = 26, height = 15, units = "cm", dpi = 300, bg = "white")
    if (interactive()) print(p)
  }
  add_row(list = "ALL", analysis = "GSEA_GO_BP", n_genes = length(ranks), n_terms = n_g, n_simplified = NA)
}

# ---- сводка и паспорт запуска ----
summary_df <- do.call(rbind, summary_rows)
write.csv(summary_df, file.path(OUT, "summary.csv"), row.names = FALSE)
print(summary_df)
writeLines(c(
  paste("Дата запуска:", format(Sys.time(), "%Y-%m-%d %H:%M")),
  paste("Вход:", IN),
  sprintf("Пороги DEG: padj < %s, |log2FC| > %s", PADJ, LFC),
  sprintf("Universe (ENSEMBL): %d; UP: %d; DOWN: %d", length(universe_ens), length(up_ens), length(dn_ens)),
  "Параметры ORA: BH; pvalue и qvalue < 0,05; размер набора 10–500; simplify(cutoff = 0,7) для GO",
  "KEGG: онлайн-аннотация rest.kegg.jp на дату запуска",
  "", capture.output(sessionInfo())), file.path(OUT, "run_passport.txt"))
cat("Готово: результаты в", normalizePath(OUT), "\n")
