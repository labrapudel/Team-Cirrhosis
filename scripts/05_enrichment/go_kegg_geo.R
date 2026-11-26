# Run from the repository root with Rscript.
source("config.R")

# GO/KEGG-обогащение для DEG GEO GSE25097 (карточка «GO/KEGG-обогащение для GEO»)
# Тот же дизайн, что для TCGA (блок GO/KEGG, Агаев Т.): UP и DOWN отдельно, universe — все
# протестированные гены, simplify для GO, dotplot и barplot, GSEA по всем генам.
# Вход — DEG на log2-шкале из карточки «Пересчитать DEG GEO на log2».
# Отличие от TCGA: в GEO гены заданы символами (GPL10687), поэтому символы переводятся в ENTREZID,
# а устаревшие символы платформы дополнительно ищутся через синонимы (ALIAS).

suppressPackageStartupMessages({
  library(clusterProfiler); library(org.Hs.eg.db); library(enrichplot); library(ggplot2)
})

# ---- параметры ----
IN  <- file.path(file.path(DIR_RESULTS, "geo", "log2"), "GEO_DEG_log2_all.csv")
OUT <- file.path(DIR_RESULTS, "enrichment", "geo")
PADJ <- PADJ_CUTOFF; LFC <- LFC_CUTOFF
GO_ONT <- c("BP", "MF", "CC")
RUN_GSEA <- TRUE
set.seed(PROJECT_SEED)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# ---- списки генов ----
d <- read.csv(IN)
d <- d[!is.na(d$adj.P.Val) & d$GeneSymbol != "", ]
up_sym <- unique(d$GeneSymbol[d$adj.P.Val < PADJ & d$logFC >  LFC])
dn_sym <- unique(d$GeneSymbol[d$adj.P.Val < PADJ & d$logFC < -LFC])
cat(sprintf("Universe: %d, UP: %d, DOWN: %d\n", nrow(d), length(up_sym), length(dn_sym)))
stopifnot(length(up_sym) == 733, length(dn_sym) == 1771)   # контрольные числа пересчёта на log2

# ---- SYMBOL -> ENTREZID (сначала по символу, потом по синонимам) ----
m1 <- suppressWarnings(bitr(d$GeneSymbol, "SYMBOL", "ENTREZID", OrgDb = org.Hs.eg.db))
m1 <- m1[!duplicated(m1$SYMBOL), ]
rest <- setdiff(d$GeneSymbol, m1$SYMBOL)
m2 <- tryCatch(suppressWarnings(bitr(rest, "ALIAS", "ENTREZID", OrgDb = org.Hs.eg.db)),
               error = function(e) data.frame(ALIAS = character(), ENTREZID = character()))
m2 <- m2[!(m2$ALIAS %in% m2$ALIAS[duplicated(m2$ALIAS)]), ]   # неоднозначные синонимы отбрасываем
names(m2)[1] <- "SYMBOL"
map <- rbind(m1, m2)
to_entrez <- function(x) unique(map$ENTREZID[map$SYMBOL %in% x])
universe_ez <- unique(map$ENTREZID)
lists <- list(UP = to_entrez(up_sym), DOWN = to_entrez(dn_sym))
mapping <- data.frame(list = c("universe", "UP", "DOWN"),
  n_symbol = c(nrow(d), length(up_sym), length(dn_sym)),
  n_entrez = c(length(universe_ez), length(lists$UP), length(lists$DOWN)),
  via_alias = c(nrow(m2), sum(up_sym %in% m2$SYMBOL), sum(dn_sym %in% m2$SYMBOL)))
mapping$lost_pct <- round(100 * (1 - mapping$n_entrez / mapping$n_symbol), 1)
write.csv(mapping, file.path(OUT, "mapping_report.csv"), row.names = FALSE)
print(mapping)
label <- c(UP = "повышенные в ГЦК", DOWN = "пониженные в ГЦК")

# ---- вспомогательные функции ----
n_rows <- function(res) if (is.null(res)) 0L else nrow(as.data.frame(res))
save_tab <- function(res, name) {
  df <- if (is.null(res)) data.frame() else as.data.frame(res)
  write.csv(df, file.path(OUT, paste0(name, ".csv")), row.names = FALSE)
  nrow(df)
}
style <- theme(plot.title = element_text(face = "bold", size = 12), axis.text.y = element_text(size = 9))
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
    ego <- enrichGO(lists[[dir]], OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = ont,
                    universe = universe_ez, pAdjustMethod = "BH",
                    pvalueCutoff = 0.05, qvalueCutoff = 0.05,
                    minGSSize = 10, maxGSSize = 500, readable = TRUE)
    name <- sprintf("GEO_%s_GO_%s", dir, ont)
    n_raw <- save_tab(ego, name); n_simp <- NA
    if (n_raw > 0) {
      egs <- simplify(ego, cutoff = 0.7, by = "p.adjust", select_fun = min)
      n_simp <- save_tab(egs, paste0(name, "_simplified"))
      if (ont == "BP") plot_pair(egs, name, sprintf("GO BP: %s гены GSE25097", label[[dir]]))
    }
    add_row(list = dir, analysis = paste0("GO_", ont), n_genes = length(lists[[dir]]),
            n_terms = n_raw, n_simplified = n_simp)
  }
  ek <- enrichKEGG(lists[[dir]], organism = "hsa", keyType = "kegg", universe = universe_ez,
                   pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05,
                   minGSSize = 10, maxGSSize = 500)
  if (n_rows(ek) > 0) ek <- setReadable(ek, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  name <- sprintf("GEO_%s_KEGG", dir)
  n_k <- save_tab(ek, name)
  plot_pair(ek, name, sprintf("KEGG: %s гены GSE25097", label[[dir]]))
  add_row(list = dir, analysis = "KEGG", n_genes = length(lists[[dir]]), n_terms = n_k, n_simplified = NA)
}

# ---- GSEA GO BP по всем генам (ранжирование по t-статистике limma) ----
if (RUN_GSEA) {
  gl <- merge(d[, c("GeneSymbol", "t")], map, by.x = "GeneSymbol", by.y = "SYMBOL")
  gl <- gl[order(-abs(gl$t)), ]; gl <- gl[!duplicated(gl$ENTREZID), ]
  ranks <- sort(setNames(gl$t, gl$ENTREZID), decreasing = TRUE)
  gse <- gseGO(ranks, OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "BP",
               minGSSize = 15, maxGSSize = 500, pvalueCutoff = 0.05, eps = 0, seed = TRUE, verbose = FALSE)
  if (n_rows(gse) > 0) gse <- setReadable(gse, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  n_g <- save_tab(gse, "GEO_ALL_GSEA_GO_BP")
  if (n_g > 0) {
    p <- dotplot(gse, showCategory = 10, split = ".sign") + facet_grid(. ~ .sign) +
      ggtitle("GSEA GO BP: все гены GSE25097 (ранжирование по t)") + style
    ggsave(file.path(OUT, "GEO_ALL_GSEA_GO_BP_dotplot.png"), p, width = 26, height = 15, units = "cm", dpi = 300, bg = "white")
    if (interactive()) print(p)
    cat("GSEA: активировано", sum(gse@result$NES > 0), ", подавлено", sum(gse@result$NES < 0), "\n")
  }
  add_row(list = "ALL", analysis = "GSEA_GO_BP", n_genes = length(ranks), n_terms = n_g, n_simplified = NA)
}

# ---- сводка и паспорт запуска ----
summary_df <- do.call(rbind, summary_rows)
write.csv(summary_df, file.path(OUT, "summary.csv"), row.names = FALSE)
print(summary_df)
writeLines(c(
  paste("Дата запуска:", format(Sys.time(), "%Y-%m-%d %H:%M")),
  paste("Вход:", normalizePath(IN)),
  sprintf("Пороги DEG: padj < %s, |log2FC| > %s", PADJ, LFC),
  sprintf("Universe: %d символов, %d ENTREZID; UP: %d; DOWN: %d", nrow(d), length(universe_ez), length(up_sym), length(dn_sym)),
  "Параметры ORA: BH; pvalue и qvalue < 0,05; размер набора 10–500; simplify(cutoff = 0,7) для GO",
  "KEGG: онлайн-аннотация rest.kegg.jp на дату запуска",
  "", capture.output(sessionInfo())), file.path(OUT, "run_passport.txt"))
cat("Готово: результаты в", normalizePath(OUT), "\n")
