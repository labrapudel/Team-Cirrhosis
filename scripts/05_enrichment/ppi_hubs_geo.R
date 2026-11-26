# Run from the repository root with Rscript.
source("config.R")

# ppi_hubs_geo.R — PPI-сеть STRING для DEG GEO GSE25097 (log2) и хабы по методам cytoHubba.
# Нужны файлы: GEO_DEG_log2_sig.csv; файлы STRING скачиваются в data/string_cache. Результат: results/.
#   250 up + 250 down с наименьшим adj.P.Val -> STRINGdb 12.5, Homo sapiens, combined score >= 700 ->
#   топ-10 по Degree, MCC, Closeness, MNC, EPC -> устойчивые хабы = в топ-10 у >= 4 из 5 методов.
#   Дополнительно: те же метрики отдельно по подсетям повышенных и пониженных генов.
# Таблица хабов (results/node_scores.csv) используется в карточке «GO/KEGG для GEO» для сравнения.

suppressPackageStartupMessages({
  library(ggplot2); library(STRINGdb)
  library(igraph)   # последним: иначе simplify/components перекрываются другими пакетами
})

# ---- параметры ----
SIG    <- file.path(file.path(DIR_RESULTS, "geo", "log2"), "GEO_DEG_log2_sig.csv")   # DEG GEO на log2 (733 up / 1771 down)
OUT <- file.path(DIR_RESULTS, "string", "geo", "log2")
CACHE  <- file.path(DIR_RAW, "string_cache")                             # файлы STRING (скачиваются один раз)
OLD    <- file.path(DIR_RESULTS, "cytoscape", "geo")  # хабы прошлого семестра
N_PER_DIR  <- 250
SCORE      <- round(1000 * STRING_MIN_SCORE)
TOPN       <- 10
ROBUST_MIN <- 4
EPC_REPS   <- 1000
set.seed(PROJECT_SEED)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(CACHE, recursive = TRUE, showWarnings = FALSE)

# ---- 1. вход: 250 up + 250 down ----
d <- read.csv(SIG)
d <- d[!is.na(d$GeneSymbol) & d$GeneSymbol != "", ]
d <- d[order(d$adj.P.Val, -abs(d$logFC)), ]
d <- d[!duplicated(d$GeneSymbol), ]                 # один зонд на ген (с наименьшим padj)
cat(sprintf("Значимых генов: up %d, down %d\n", sum(d$sig == "up"), sum(d$sig == "down")))
stopifnot(sum(d$sig == "up") == 733, sum(d$sig == "down") == 1771)   # контрольные числа
inp <- rbind(head(d[d$sig == "up", ], N_PER_DIR), head(d[d$sig == "down", ], N_PER_DIR))
inp <- data.frame(gene = inp$GeneSymbol, direction = inp$sig, logFC = inp$logFC, padj = inp$adj.P.Val)
cat(sprintf("Вход STRING: %d генов (up %d, down %d); max padj: up %.2e, down %.2e\n", nrow(inp),
            sum(inp$direction == "up"), sum(inp$direction == "down"),
            max(inp$padj[inp$direction == "up"]), max(inp$padj[inp$direction == "down"])))

# ---- 2. STRING ----
sdb <- STRINGdb$new(version = "12.5", species = 9606, score_threshold = SCORE,
                    network_type = "full", input_directory = CACHE)
mp <- sdb$map(inp, "gene", removeUnmappedRows = FALSE)
mp <- mp[!duplicated(mp$gene), ]
unmapped <- mp$gene[is.na(mp$STRING_id)]
mp <- mp[!is.na(mp$STRING_id) & !duplicated(mp$STRING_id), ]
cat(sprintf("Сопоставлено со STRING: %d из %d (не найдено: %d)\n", nrow(mp), nrow(inp), length(unmapped)))
write.csv(mp, file.path(OUT, "string_input_500.csv"), row.names = FALSE)

ed <- sdb$get_interactions(mp$STRING_id)
ed <- ed[ed$combined_score >= SCORE, c("from", "to", "combined_score")]
id2gene <- setNames(mp$gene, mp$STRING_id)
ed$from_gene <- id2gene[ed$from]; ed$to_gene <- id2gene[ed$to]
g <- graph_from_data_frame(ed[, c("from_gene", "to_gene", "combined_score")], directed = FALSE,
                           vertices = data.frame(name = mp$gene, direction = mp$direction))
g <- igraph::simplify(g, edge.attr.comb = list(combined_score = "max"))
write.csv(as_data_frame(g, "edges"), file.path(OUT, "string_edges_700.csv"), row.names = FALSE)
g2 <- delete_vertices(g, V(g)[degree(g) == 0])      # изоляты в хабы не попадают
comp <- components(g2)
cat(sprintf("Сеть (score >= %d): %d узлов с рёбрами из %d, %d рёбер; крупнейшая компонента %d узлов\n",
            SCORE, vcount(g2), vcount(g), ecount(g2), max(comp$csize)))
ppi_p <- tryCatch(sdb$get_ppi_enrichment(mp$STRING_id)$enrichment, error = function(e) NA)
cat("PPI enrichment p-value (STRING):", format(ppi_p), "\n")

# ---- 3. метрики cytoHubba ----
methods <- c("Degree", "MCC", "Closeness", "MNC", "EPC")
hub_scores <- function(gr) {
  deg <- degree(gr)
  clo <- harmonic_centrality(gr)                    # cytoHubba Closeness = сумма 1/d(v, w)
  mnc <- sapply(V(gr), function(v) {                # Maximum Neighborhood Component
    nb <- neighbors(gr, v)
    if (length(nb) == 0) 0 else max(components(induced_subgraph(gr, nb))$csize)
  })
  mcc <- setNames(numeric(vcount(gr)), V(gr)$name)  # Maximal Clique Centrality: сумма (|C|-1)!
  for (cl in max_cliques(gr, min = 2)) mcc[cl] <- mcc[cl] + factorial(length(cl) - 1)
  epc <- numeric(vcount(gr))                        # Edge Percolated Component (p = 0,5)
  for (r in seq_len(EPC_REPS)) {
    gk <- subgraph_from_edges(gr, E(gr)[runif(ecount(gr)) < 0.5], delete.vertices = FALSE)
    cc <- components(gk); epc <- epc + cc$csize[cc$membership]
  }
  s <- data.frame(gene = V(gr)$name, direction = V(gr)$direction,
                  Degree = as.numeric(deg), MCC = as.numeric(mcc), Closeness = as.numeric(clo),
                  MNC = as.numeric(mnc), EPC = epc / EPC_REPS)
  s <- merge(s, inp[, c("gene", "logFC", "padj")], by = "gene")
  tp <- list()
  for (m in methods) {
    o <- order(-s[[m]], -s$Degree, s$gene)          # при равенстве — по Degree, затем по имени
    s[[paste0("rank_", m)]] <- match(seq_len(nrow(s)), o)
    tp[[m]] <- s$gene[o][1:TOPN]
  }
  s$n_methods_top10 <- rowSums(sapply(methods, function(m) s$gene %in% tp[[m]]))
  list(sc = s[order(-s$n_methods_top10, s$rank_Degree), ], top = tp)
}

# 3a. основной расчёт — вся сеть
set.seed(PROJECT_SEED); res <- hub_scores(g2); sc <- res$sc; top <- res$top
top_df <- data.frame(rank = 1:TOPN, top)
write.csv(top_df, file.path(OUT, "hubs_top10_by_method.csv"), row.names = FALSE)
cat("\nТоп-10 по методам (вся сеть):\n"); print(top_df)
hubs_all <- sc$gene[sc$n_methods_top10 >= 1]
robust   <- sc[sc$n_methods_top10 >= ROBUST_MIN, ]
cat(sprintf("\nВсего хабов (в топ-10 хотя бы одного метода): %d; устойчивых (>= %d из 5): %d\n",
            length(hubs_all), ROBUST_MIN, nrow(robust)))
print(robust[, c("gene", "direction", "logFC", "Degree", "n_methods_top10")], row.names = FALSE)

# 3b. дополнительно — подсети up и down. Во всей сети плотный кластер клеточного цикла (up)
#     забирает весь топ-10, поэтому хабы пониженных генов видны только в своей подсети.
sub_res <- list()
for (dd in c("up", "down")) {
  gd <- induced_subgraph(g2, V(g2)[V(g2)$direction == dd])
  gd <- delete_vertices(gd, V(gd)[degree(gd) == 0])
  set.seed(PROJECT_SEED); sub_res[[dd]] <- hub_scores(gd)
  sub_res[[dd]]$n_nodes <- vcount(gd); sub_res[[dd]]$n_edges <- ecount(gd)
  write.csv(sub_res[[dd]]$sc, file.path(OUT, sprintf("node_scores_%s_subnet.csv", dd)), row.names = FALSE)
  write.csv(data.frame(rank = 1:TOPN, sub_res[[dd]]$top), file.path(OUT, sprintf("hubs_top10_by_method_%s_subnet.csv", dd)),
            row.names = FALSE)
  r <- sub_res[[dd]]$sc; r <- r[r$n_methods_top10 >= ROBUST_MIN, ]
  cat(sprintf("\nПодсеть %s: %d узлов, %d рёбер; устойчивые хабы: %s\n", dd, vcount(gd), ecount(gd),
              paste(sprintf("%s (%d/5)", r$gene, r$n_methods_top10), collapse = ", ")))
}
sub_hubs <- function(dd, k = 1) with(sub_res[[dd]]$sc, gene[n_methods_top10 >= k])
hubs_union <- unique(c(hubs_all, sub_hubs("up"), sub_hubs("down")))

# общая таблица узлов: метрики всей сети + число методов в своей подсети + флаги хабов
nm <- function(dd) setNames(sub_res[[dd]]$sc$n_methods_top10, sub_res[[dd]]$sc$gene)
sc$n_methods_up_subnet   <- ifelse(is.na(nm("up")[sc$gene]), 0, nm("up")[sc$gene])
sc$n_methods_down_subnet <- ifelse(is.na(nm("down")[sc$gene]), 0, nm("down")[sc$gene])
sc$hub_whole_net    <- sc$n_methods_top10 >= 1
sc$hub_any          <- sc$gene %in% hubs_union
sc$robust_whole_net <- sc$n_methods_top10 >= ROBUST_MIN
sc$robust_subnet    <- pmax(sc$n_methods_up_subnet, sc$n_methods_down_subnet) >= ROBUST_MIN
write.csv(sc, file.path(OUT, "node_scores.csv"), row.names = FALSE)

ht <- sc[sc$hub_any, c("gene", "direction", "logFC", "padj", "Degree", "n_methods_top10",
                       "n_methods_up_subnet", "n_methods_down_subnet", "robust_whole_net", "robust_subnet")]
names(ht)[names(ht) == "n_methods_top10"] <- "n_methods_whole_net"
ht <- ht[order(-ht$n_methods_whole_net, ht$direction != "up",
               -pmax(ht$n_methods_up_subnet, ht$n_methods_down_subnet), -ht$Degree), ]
write.csv(ht, file.path(OUT, "hubs_table.csv"), row.names = FALSE)
rob_any <- sc$gene[sc$robust_whole_net | sc$robust_subnet]

# ---- 4. сверка с хабами прошлого семестра (Cytoscape, DEG без log2) — только для справки ----
if (dir.exists(OLD)) {
  old <- unique(unlist(lapply(list.files(OLD, "_signature\\.csv$", full.names = TRUE),
                              function(f) read.csv(f)$name)))
  ov <- data.frame(gene = sort(union(old, hubs_union)))
  ov$old_cytoscape <- ov$gene %in% old; ov$new_whole_net <- ov$gene %in% hubs_all
  ov$new_subnet <- ov$gene %in% c(sub_hubs("up"), sub_hubs("down"))
  ov$in_new_input <- ov$gene %in% inp$gene
  ov$sig_in_new_deg <- ov$gene %in% d$GeneSymbol
  write.csv(ov, file.path(OUT, "hubs_old_vs_new.csv"), row.names = FALSE)
  both <- ov$old_cytoscape & (ov$new_whole_net | ov$new_subnet)
  cat(sprintf("\nСтарые хабы Cytoscape: %d, новые (вся сеть + подсети): %d, общих: %d (%s)\n", length(old),
              length(hubs_union), sum(both), paste(ov$gene[both], collapse = ", ")))
  cat(sprintf("Старые хабы: значимы в новых DEG %d из %d, во входе сети %d\n", sum(ov$old_cytoscape & ov$sig_in_new_deg),
              length(old), sum(ov$old_cytoscape & ov$in_new_input)))
}

# ---- 5. графики ----
col_dir <- c(up = "#C0392B", down = "#2E6DB4")
gl <- delete_vertices(g2, V(g2)[components(g2)$csize[components(g2)$membership] < 3])  # без пар и одиночек
set.seed(PROJECT_SEED); lay <- layout_with_fr(gl)
is_hub <- V(gl)$name %in% hubs_union; is_rob <- V(gl)$name %in% rob_any
png(file.path(OUT, "network_hubs.png"), width = 3200, height = 3200, res = 300)
par(mar = c(0, 0, 2, 0))
plot(gl, layout = lay, vertex.label = ifelse(is_hub, V(gl)$name, NA), vertex.label.cex = 0.6,
     vertex.label.color = "black", vertex.label.font = ifelse(is_rob, 2, 1),
     vertex.color = ifelse(is_hub, col_dir[V(gl)$direction], adjustcolor(col_dir[V(gl)$direction], 0.45)),
     vertex.frame.color = ifelse(is_rob, "black", NA),
     vertex.size = 2 + 6 * sqrt(degree(gl) / max(degree(gl))), edge.color = "grey80", edge.width = 0.4,
     main = sprintf("PPI-сеть GEO GSE25097: STRING 12.5, score >= %d (%d узлов в компонентах от 3)",
                    SCORE, vcount(gl)))
legend("bottomleft", c("повышен в ГЦК", "понижен в ГЦК", "устойчивый хаб (>= 4 из 5 методов)"),
       pch = c(19, 19, 1), col = c(col_dir, "black"), bty = "n", cex = 0.8)
dev.off()

# крупный план: связи между хабами (в общей картине ядро клеточного цикла слипается)
gh <- induced_subgraph(g2, V(g2)[V(g2)$name %in% hubs_union])
gh <- delete_vertices(gh, V(gh)[degree(gh) == 0])
set.seed(PROJECT_SEED)
png(file.path(OUT, "network_hubs_core.png"), width = 2600, height = 2000, res = 300)
par(mar = c(0, 0, 2, 0))
plot(gh, layout = layout_with_fr(gh), vertex.color = col_dir[V(gh)$direction], vertex.size = 14,
     vertex.label.cex = 0.6, vertex.label.color = "white", vertex.label.font = 2,
     vertex.frame.color = ifelse(V(gh)$name %in% rob_any, "black", NA),
     edge.color = "grey60", edge.width = 0.8,
     main = sprintf("Связи между хабами (STRING >= %d): %d хабов, %d рёбер", SCORE, vcount(gh), ecount(gh)))
legend("bottomleft", c("повышен в ГЦК", "понижен в ГЦК"), pch = 19, col = col_dir, bty = "n", cex = 0.8)
dev.off()

nets <- list("вся сеть" = top, "подсеть up" = sub_res$up$top, "подсеть down" = sub_res$down$top)
hm <- do.call(rbind, lapply(names(nets), function(n) do.call(rbind, lapply(methods, function(m)
  data.frame(net = n, gene = ht$gene, method = m, in_top = ht$gene %in% nets[[n]][[m]])))))
hm$gene <- factor(hm$gene, levels = rev(ht$gene)); hm$method <- factor(hm$method, levels = methods)
hm$net <- factor(hm$net, levels = names(nets))
dir_of <- setNames(sc$direction, sc$gene)
p1 <- ggplot(hm, aes(method, gene, fill = ifelse(in_top, dir_of[as.character(gene)], "нет"))) +
  geom_tile(colour = "white") + facet_grid(. ~ net) +
  scale_fill_manual(values = c(up = "#C0392B", down = "#2E6DB4", нет = "grey92"),
                    labels = c(up = "в топ-10, up", down = "в топ-10, down", нет = "не в топ-10"), name = NULL) +
  labs(title = "Хабы GEO: в топ-10 каких методов cytoHubba", x = NULL, y = NULL) + theme_minimal(9) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(OUT, "hubs_methods.png"), p1, width = 24, height = 5 + 0.35 * nrow(ht),
       units = "cm", dpi = 300, bg = "white")
if (interactive()) print(p1)

# ---- 6. сводка и паспорт ----
summ <- c(
  sprintf("Вход: %d генов (250 up + 250 down по adj.P.Val), сопоставлено со STRING: %d", nrow(inp), nrow(mp)),
  sprintf("Не сопоставлены: %s", if (length(unmapped)) paste(unmapped, collapse = ", ") else "нет"),
  sprintf("Сеть score >= %d: %d узлов с рёбрами, %d рёбер, крупнейшая компонента %d", SCORE, vcount(g2), ecount(g2), max(comp$csize)),
  sprintf("PPI enrichment p-value: %s", format(ppi_p)),
  sprintf("Хабов (топ-10 хотя бы одного метода): %d; устойчивых (>= %d из 5): %d", length(hubs_all), ROBUST_MIN, nrow(robust)),
  sprintf("Устойчивые хабы: %s", paste(sprintf("%s (%s, %d/5)", robust$gene, robust$direction, robust$n_methods_top10), collapse = ", ")),
  unlist(lapply(c("up", "down"), function(dd) {
    r <- sub_res[[dd]]$sc; r <- r[r$n_methods_top10 >= ROBUST_MIN, ]
    sprintf("Подсеть %s (%d узлов, %d рёбер): устойчивые хабы %s", dd, sub_res[[dd]]$n_nodes, sub_res[[dd]]$n_edges,
            paste(sprintf("%s (%d/5)", r$gene, r$n_methods_top10), collapse = ", "))
  })),
  sprintf("Всего хабов (вся сеть + подсети): %d", length(hubs_union)))
writeLines(summ, file.path(OUT, "summary.txt")); cat("\n"); cat(summ, sep = "\n")
writeLines(c(
  paste("Дата запуска:", format(Sys.time(), "%Y-%m-%d %H:%M")),
  paste("Вход DEG:", normalizePath(SIG)),
  sprintf("STRINGdb %s, STRING 12.5, species 9606, network_type full, score_threshold %d", packageVersion("STRINGdb"), SCORE),
  sprintf("Отбор: %d up + %d down с наименьшим adj.P.Val, один зонд на ген", N_PER_DIR, N_PER_DIR),
  "Метрики (как cytoHubba): Degree; Closeness = сумма 1/d; MNC; MCC = сумма (|C|-1)! по максимальным кликам;",
  sprintf("  EPC = средний размер компоненты узла по %d случайным перколяциям рёбер (p = 0,5), seed 42", EPC_REPS),
  sprintf("Хаб = топ-%d хотя бы одного метода; устойчивый хаб = топ-%d у >= %d из 5 методов", TOPN, TOPN, ROBUST_MIN),
  "Подсети up и down: те же метрики на подграфах повышенных и пониженных генов",
  "", capture.output(sessionInfo())), file.path(OUT, "run_passport.txt"))
cat("\nГотово:", normalizePath(OUT), "\n")
