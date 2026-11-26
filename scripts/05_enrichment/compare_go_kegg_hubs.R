# Run from the repository root with Rscript.
source("config.R")

# Сравнение GO/KEGG GEO с хабами PPI-сети STRING (карточка «GO/KEGG-обогащение для GEO»)
# Хабы — по результатам карточки «Пересчитать PPI и хабы GEO» (Агаев Т.Р.): ../agaev_ppi_hubs_geo/results.
# Значимые термины — из go_kegg_geo.R (results/enrichment/geo). Скрипт отвечает на вопросы:
#   в каких значимых путях KEGG и терминах GO BP лежат хабы и входят ли хабы в них чаще остальных генов сети.
# Порядок запуска: go_kegg_geo.R -> ppi_hubs_geo.R (карточка Агаева) -> этот скрипт.

suppressPackageStartupMessages({ library(clusterProfiler); library(org.Hs.eg.db); library(ggplot2) })

# ---- параметры ----
HUBS <- file.path(DIR_RESULTS, "string", "geo", "log2", "node_scores.csv")   # все узлы сети с метриками и флагами хабов
ENR  <- file.path(DIR_RESULTS, "enrichment", "geo")
OUT  <- file.path(DIR_RESULTS, "hubs_vs_go_kegg")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

sc <- read.csv(HUBS)
cat(sprintf("Узлов сети: %d; хабов всей сети: %d; хабов вместе с подсетями: %d\n",
            nrow(sc), sum(sc$hub_whole_net), sum(sc$hub_any)))

# ---- 1. символы GEO -> официальные (как в go_kegg_geo.R: SYMBOL, затем однозначный ALIAS) ----
to_official <- function(x) {
  m1 <- suppressWarnings(bitr(x, "SYMBOL", "ENTREZID", OrgDb = org.Hs.eg.db)); m1 <- m1[!duplicated(m1$SYMBOL), ]
  rest <- setdiff(x, m1$SYMBOL)
  m2 <- tryCatch(suppressWarnings(bitr(rest, "ALIAS", "ENTREZID", OrgDb = org.Hs.eg.db)),
                 error = function(e) data.frame(ALIAS = character(), ENTREZID = character()))
  m2 <- m2[!(m2$ALIAS %in% m2$ALIAS[duplicated(m2$ALIAS)]), ]; names(m2)[1] <- "SYMBOL"
  m <- rbind(m1, m2)
  off <- mapIds(org.Hs.eg.db, m$ENTREZID, "SYMBOL", "ENTREZID")
  res <- setNames(x, x); res[m$SYMBOL] <- off; res
}
sc$official <- unname(to_official(sc$gene)[sc$gene])

# ---- 2. значимые термины GO BP (simplified) и KEGG GEO ----
read_enr <- function(file, source) {
  t <- read.csv(file.path(ENR, file))
  if (nrow(t) == 0) return(NULL)
  data.frame(source = source, ID = t$ID, Description = t$Description, p.adjust = t$p.adjust,
             Count = t$Count, geneID = t$geneID)
}
enr <- rbind(read_enr("GEO_UP_KEGG.csv", "KEGG_UP"), read_enr("GEO_DOWN_KEGG.csv", "KEGG_DOWN"),
             read_enr("GEO_UP_GO_BP_simplified.csv", "GO_BP_UP"),
             read_enr("GEO_DOWN_GO_BP_simplified.csv", "GO_BP_DOWN"))
genes_in <- strsplit(enr$geneID, "/")
in_terms <- function(sym, kind) which(grepl(kind, enr$source) & sapply(genes_in, function(gg) sym %in% gg))
sc$n_kegg  <- sapply(sc$official, function(s) length(in_terms(s, "KEGG")))
sc$n_go_bp <- sapply(sc$official, function(s) length(in_terms(s, "GO_BP")))
top_terms <- function(s, kind, k = 5) {
  i <- in_terms(s, kind); if (!length(i)) return("")
  i <- i[order(enr$p.adjust[i])][1:min(k, length(i))]; paste(enr$Description[i], collapse = "; ")
}

# ---- 3. хабы -> термины ----
hv <- sc[sc$hub_any, c("gene", "official", "direction", "logFC", "Degree", "n_methods_top10",
                       "n_methods_up_subnet", "n_methods_down_subnet", "robust_whole_net", "robust_subnet",
                       "n_kegg", "n_go_bp")]
names(hv)[names(hv) == "n_methods_top10"] <- "n_methods_whole_net"
hv$top_KEGG  <- sapply(hv$official, top_terms, kind = "KEGG")
hv$top_GO_BP <- sapply(hv$official, top_terms, kind = "GO_BP")
hv <- hv[order(-hv$n_methods_whole_net, hv$direction != "up",
               -pmax(hv$n_methods_up_subnet, hv$n_methods_down_subnet), -hv$Degree), ]
write.csv(hv, file.path(OUT, "hubs_vs_go_kegg.csv"), row.names = FALSE)

hub_off <- sc$official[sc$hub_any]
rob_off <- sc$official[sc$robust_whole_net | sc$robust_subnet]
enr$n_hubs   <- sapply(genes_in, function(gg) sum(hub_off %in% gg))
enr$hubs     <- sapply(genes_in, function(gg) paste(intersect(hub_off, gg), collapse = "/"))
enr$n_robust <- sapply(genes_in, function(gg) sum(rob_off %in% gg))
tw <- enr[enr$n_hubs > 0, c("source", "ID", "Description", "p.adjust", "Count", "n_hubs", "n_robust", "hubs")]
tw <- tw[order(-tw$n_hubs, tw$p.adjust), ]
write.csv(tw, file.path(OUT, "terms_with_hubs.csv"), row.names = FALSE)

# ---- 4. чаще ли хабы входят в значимые термины, чем остальные гены сети? (точный тест Фишера) ----
fisher_row <- function(set, is_hub, kind, col) {
  in_t <- sc[[col]] > 0
  ft <- fisher.test(table(factor(is_hub, c(TRUE, FALSE)), factor(in_t, c(TRUE, FALSE))))
  data.frame(hubs = set, annotation = kind, hubs_in = sum(is_hub & in_t), hubs_total = sum(is_hub),
             other_in = sum(!is_hub & in_t), other_total = sum(!is_hub),
             pct_hubs = round(100 * mean(in_t[is_hub]), 1), pct_other = round(100 * mean(in_t[!is_hub]), 1),
             odds_ratio = round(unname(ft$estimate), 2), p_value = signif(ft$p.value, 3))
}
fis <- rbind(fisher_row("вся сеть", sc$hub_whole_net, "KEGG", "n_kegg"),
             fisher_row("вся сеть", sc$hub_whole_net, "GO BP", "n_go_bp"),
             fisher_row("вся сеть + подсети", sc$hub_any, "KEGG", "n_kegg"),
             fisher_row("вся сеть + подсети", sc$hub_any, "GO BP", "n_go_bp"))
write.csv(fis, file.path(OUT, "hubs_enrichment_fisher.csv"), row.names = FALSE)
cat("\nХабы против остальных узлов сети (значимые KEGG / GO BP simplified GEO):\n"); print(fis, row.names = FALSE)

# ---- 5. график: хабы в значимых путях KEGG ----
kt <- head(tw[grepl("KEGG", tw$source) & tw$n_hubs >= 2, ], 15)
if (nrow(kt) > 0) {
  tile <- do.call(rbind, lapply(seq_len(nrow(kt)), function(i)
    data.frame(path = sprintf("%s (%s)", kt$Description[i], sub("KEGG_", "", kt$source[i])),
               gene = strsplit(kt$hubs[i], "/")[[1]])))
  tile$path <- factor(tile$path, levels = rev(unique(tile$path)))
  p2 <- ggplot(tile, aes(gene, path)) + geom_tile(fill = "#1F3864", colour = "white") +
    labs(title = "Хабы в значимых путях KEGG (GEO)", x = NULL, y = NULL) + theme_minimal(9) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file.path(OUT, "hubs_kegg.png"), p2, width = 24, height = 4 + 0.6 * nrow(kt),
         units = "cm", dpi = 300, bg = "white")
  if (interactive()) print(p2)
}

# ---- 6. сводка и паспорт ----
summ <- c(
  sprintf("Хабы (карточка «Пересчитать PPI и хабы GEO»): вся сеть %d, вместе с подсетями %d",
          sum(sc$hub_whole_net), sum(sc$hub_any)),
  sprintf("Хабы [%s] в значимых %s: %d из %d (%.1f%%) против %.1f%% у остальных узлов; OR %.2f, p = %s",
          fis$hubs, fis$annotation, fis$hubs_in, fis$hubs_total, fis$pct_hubs, fis$pct_other, fis$odds_ratio, format(fis$p_value)),
  "Топ-путей KEGG по числу хабов:",
  paste0("  ", head(with(tw[grepl("KEGG", tw$source), ], sprintf("%s [%s]: %d хабов (%s), padj %.1e",
         Description, source, n_hubs, hubs, p.adjust)), 10)))
writeLines(summ, file.path(OUT, "summary.txt")); cat("\n"); cat(summ, sep = "\n")
writeLines(c(
  paste("Дата запуска:", format(Sys.time(), "%Y-%m-%d %H:%M")),
  paste("Хабы:", normalizePath(HUBS)), paste("Обогащение:", normalizePath(ENR)),
  "Термины: значимые KEGG (UP, DOWN) и GO BP simplified (UP, DOWN) из go_kegg_geo.R",
  "Символы GEO переведены в официальные через org.Hs.eg.db (SYMBOL, затем однозначный ALIAS)",
  "Тест: точный тест Фишера, хабы против остальных узлов сети (входит / не входит хотя бы в один термин)",
  "", capture.output(sessionInfo())), file.path(OUT, "run_passport.txt"))
cat("\nГотово:", normalizePath(OUT), "\n")
