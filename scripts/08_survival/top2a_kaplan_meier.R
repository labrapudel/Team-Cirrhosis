# Run from the repository root with SummarizedExperiment and survival installed.
source("config.R")

rna <- readRDS(file.path(DIR_RAW, "LIHC_RNAseq_SE.rds"))
tumor <- SummarizedExperiment::colData(rna)$sample_type == "Primary Tumor"
rna <- rna[, tumor]
clinical <- as.data.frame(SummarizedExperiment::colData(rna))
top2a <- which(SummarizedExperiment::rowData(rna)$gene_name == "TOP2A")
stopifnot(length(top2a) == 1L, !anyNA(clinical$patient), !anyDuplicated(clinical$patient))
tpm <- as.numeric(SummarizedExperiment::assay(rna, "tpm_unstrand")[top2a, ])
status <- tolower(trimws(as.character(clinical$vital_status)))
event <- ifelse(status == "dead", 1L, ifelse(status == "alive", 0L, NA_integer_))
death <- suppressWarnings(as.numeric(as.character(clinical$days_to_death)))
follow <- suppressWarnings(as.numeric(as.character(clinical$days_to_last_follow_up)))
time <- ifelse(event == 1L, death, follow)
valid <- is.finite(time) & time > 0 & !is.na(event) & is.finite(tpm) & tpm >= 0
stopifnot(any(valid))
dat <- data.frame(time = time[valid] / 30.4375, event = event[valid], tpm = tpm[valid])
cutoff <- median(dat$tpm)
dat$expression <- factor(ifelse(dat$tpm > cutoff, "High", "Low"), levels = c("Low", "High"))
stopifnot(nlevels(droplevels(dat$expression)) == 2L)
fit <- survival::survfit(survival::Surv(time, event) ~ expression, data = dat, conf.int = 0.95)
test <- survival::survdiff(survival::Surv(time, event) ~ expression, data = dat)
p <- pchisq(test$chisq, df = length(test$n) - 1L, lower.tail = FALSE)

output <- file.path(DIR_RESULTS, "survival")
dir.create(output, recursive = TRUE, showWarnings = FALSE)
group_counts <- table(dat$expression)
group_events <- tapply(dat$event, dat$expression, sum)
summary_table <- data.frame(group = names(group_counts), n = as.integer(group_counts),
                            deaths = as.integer(group_events), censored = as.integer(group_counts - group_events),
                            cutoff_tpm = cutoff, log_rank_p = p,
                            excluded_total = sum(!valid))
write.csv(summary_table, file.path(output, "top2a_km_summary.csv"), row.names = FALSE)

colors <- c("#17668C", "#BC4B35")
ticks <- seq(0, floor(max(dat$time) / 24) * 24, by = 24)
png(file.path(output, "top2a_kaplan_meier_tcga_lihc.png"), width = 1680, height = 1260, res = 175)
layout(matrix(1:2), heights = c(4, 1))
par(mar = c(4.5, 5, 4.2, 1.5))
plot(fit, col = colors, lwd = 2.3, mark.time = TRUE, conf.int = TRUE, xaxt = "n",
     xlab = "Months", ylab = "Overall survival probability", ylim = c(0, 1),
     xlim = c(0, max(dat$time)), main = "TOP2A and overall survival in TCGA-LIHC")
axis(1, at = ticks)
mtext(sprintf("Median split at %.2f TPM | log-rank p = %.4g", cutoff, p), line = 0.55, cex = 0.85)
legend("topright", sprintf("%s TOP2A (n = %s)", names(group_counts), group_counts),
       col = colors, lwd = 2.3, bty = "n")
par(mar = c(1.3, 5, 0.2, 1.5))
plot.new()
plot.window(xlim = c(0, max(dat$time)), ylim = c(0.5, 3.2))
risk <- vapply(levels(dat$expression), function(group) {
  vapply(ticks, function(at) sum(dat$expression == group & dat$time >= at), integer(1))
}, integer(length(ticks)))
text(ticks, 3, ticks, cex = 0.78)
for (i in seq_along(colors)) text(ticks, 3 - i, risk[, i], col = colors[i], cex = 0.84)
mtext("At risk", side = 2, line = 2.1, las = 1, cex = 0.8)
dev.off()
print(summary_table, row.names = FALSE)
