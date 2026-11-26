# Run from the repository root after renv::restore().
source("config.R")

input_dir <- file.path(DIR_PROCESSED, "ml")
output_dir <- file.path(DIR_RESULTS, "ml")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

read_cohort <- function(folder, matrix_file, metadata_file, class_counts) {
  x <- data.table::fread(file.path(input_dir, folder, matrix_file), data.table = FALSE)
  meta <- data.table::fread(file.path(input_dir, folder, metadata_file), data.table = FALSE)
  stopifnot(identical(names(x)[1], "sample_id"), !anyDuplicated(x$sample_id),
            !anyDuplicated(meta$sample_id), setequal(x$sample_id, meta$sample_id),
            all(meta$label %in% c(0, 1)), identical(as.integer(table(meta$label)), class_counts))
  meta <- meta[match(x$sample_id, meta$sample_id), , drop = FALSE]
  markers <- as.matrix(x[-1])
  stopifnot(is.numeric(markers), all(is.finite(markers)), !anyDuplicated(colnames(markers)))
  list(x = markers, y = meta$label, meta = meta)
}

tcga <- read_cohort("tcga", "X_tcga_767_vst.csv", "meta_tcga.csv", c(50L, 371L))
geo_a <- read_cohort("geo_A", "X_geoA_767_log2.csv", "meta_geoA.csv", c(243L, 268L))
geo_b <- read_cohort("geo_B", "X_geoB_767_log2.csv", "meta_geoB.csv", c(40L, 268L))
panel <- read.csv(file.path(DIR_PROCESSED, "panel_genes.csv"))$symbol
stopifnot(length(panel) == 767L, !anyDuplicated(panel))
for (cohort in list(tcga, geo_a, geo_b)) stopifnot(setequal(colnames(cohort$x), panel))
tcga$x <- tcga$x[, panel]
geo_a$x <- geo_a$x[, panel]
geo_b$x <- geo_b$x[, panel]

folds <- as.matrix(tcga$meta[paste0("fold_r", 1:3)])
patients <- tcga$meta$patient_id
stopifnot(!anyNA(patients), all(nzchar(patients)), !anyNA(folds))
for (r in seq_len(ncol(folds))) {
  stopifnot(setequal(folds[, r], 1:5),
            all(vapply(split(folds[, r], patients), function(x) length(unique(x)) == 1L, logical(1))))
}

z_fit <- function(x) {
  sigma <- apply(x, 2, sd)
  sigma[sigma == 0] <- 1
  list(center = colMeans(x), scale = sigma)
}
z_apply <- function(x, pars) sweep(sweep(x, 2, pars$center, "-"), 2, pars$scale, "/")

lambda_grid <- 10^seq(0, -4, length.out = 60)
fit_path <- function(x, y) {
  glmnet::glmnet(x, y, family = "binomial", alpha = 1, standardize = FALSE,
                 lambda = lambda_grid)
}

cv_loss <- function(x, y, fold) {
  loss <- matrix(NA_real_, nrow(x), length(lambda_grid))
  for (held_out in sort(unique(fold))) {
    test <- fold == held_out
    pars <- z_fit(x[!test, , drop = FALSE])
    model <- fit_path(z_apply(x[!test, , drop = FALSE], pars), y[!test])
    probs <- as.matrix(predict(model, z_apply(x[test, , drop = FALSE], pars),
                               s = lambda_grid, type = "response"))
    probs <- pmin(pmax(probs, 1e-12), 1 - 1e-12)
    loss[test, ] <- -y[test] * log(probs) - (1 - y[test]) * log1p(-probs)
  }
  colMeans(loss)
}

# E1: nested grouped CV. Each outer test fold is kept out of scaling and lambda selection.
oof <- matrix(NA_real_, nrow(tcga$x), ncol(folds))
for (r in seq_len(ncol(folds))) {
  for (held_out in sort(unique(folds[, r]))) {
    test <- folds[, r] == held_out
    x_train <- tcga$x[!test, , drop = FALSE]
    lambda <- lambda_grid[which.min(cv_loss(x_train, tcga$y[!test], folds[!test, r]))]
    pars <- z_fit(x_train)
    model <- fit_path(z_apply(x_train, pars), tcga$y[!test])
    oof[test, r] <- drop(predict(model, z_apply(tcga$x[test, , drop = FALSE], pars),
                                 s = lambda, type = "response"))
  }
}
stopifnot(all(is.finite(oof)))
oof_scores <- rowMeans(oof)

# E2/E3: tune on TCGA only, then use one frozen model in both GEO tasks.
loss <- vapply(seq_len(ncol(folds)),
               function(r) cv_loss(tcga$x, tcga$y, folds[, r]), numeric(length(lambda_grid)))
final_lambda <- lambda_grid[which.min(rowMeans(loss))]
final_model <- fit_path(z_apply(tcga$x, z_fit(tcga$x)), tcga$y)
score_geo <- function(cohort) {
  # Unsupervised batch standardization is fitted separately on each GEO task.
  drop(predict(final_model, z_apply(cohort$x, z_fit(cohort$x)),
               s = final_lambda, type = "response"))
}
scores_a <- score_geo(geo_a)
scores_b <- score_geo(geo_b)

roc_auc <- function(y, score) {
  positive <- sum(y == 1)
  negative <- sum(y == 0)
  (sum(rank(score)[y == 1]) - positive * (positive + 1) / 2) / (positive * negative)
}

group_ci <- function(y, score, ids) {
  groups <- split(seq_along(y), ids)
  boot <- replicate(1000L, {
    ids <- unlist(groups[sample.int(length(groups), replace = TRUE)], use.names = FALSE)
    roc_auc(y[ids], score[ids])
  })
  unname(quantile(boot, c(0.025, 0.975), na.rm = TRUE))
}

average_precision <- function(y, score) {
  order_desc <- order(score, decreasing = TRUE)
  ends <- which(!duplicated(score[order_desc], fromLast = TRUE))
  tp <- cumsum(y[order_desc])[ends]
  sum(diff(c(0, tp)) / sum(y) * tp / ends)
}

roc_curve <- function(y, score) pROC::roc(y, score, levels = c(0, 1), direction = "<", quiet = TRUE)

measure <- function(experiment, cohort, y, scores, model, lambda = NA_real_, ids = NULL) {
  positive <- scores >= 0.5
  sensitivity <- mean(positive[y == 1])
  specificity <- mean(!positive[y == 0])
  ci <- if (model == "majority") c(0.5, 0.5) else if (!is.null(ids)) {
    group_ci(y, scores, ids)
  } else {
    as.numeric(pROC::ci.auc(roc_curve(y, scores), method = "delong"))[c(1, 3)]
  }
  data.frame(experiment, cohort, model, n = length(y), tumors = sum(y == 1),
             controls = sum(y == 0), features = if (model == "LASSO") length(panel) else 0L,
             lambda, threshold = 0.5, roc_auc = roc_auc(y, scores), ci_low = ci[1],
             ci_high = ci[2], pr_auc_ap = average_precision(y, scores),
             accuracy = mean(positive == y), balanced_accuracy = (sensitivity + specificity) / 2,
             sensitivity, specificity)
}

majority <- mean(tcga$y)
metrics <- rbind(
  measure("E0", "TCGA", tcga$y, rep(majority, length(tcga$y)), "majority"),
  measure("E0", "GEO_A", geo_a$y, rep(majority, length(geo_a$y)), "majority"),
  measure("E0", "GEO_B", geo_b$y, rep(majority, length(geo_b$y)), "majority"),
  measure("E1", "TCGA", tcga$y, oof_scores, "LASSO", ids = patients),
  measure("E2", "GEO_A", geo_a$y, scores_a, "LASSO", final_lambda),
  measure("E3", "GEO_B", geo_b$y, scores_b, "LASSO", final_lambda)
)
write.csv(metrics, file.path(output_dir, "e0_e3_metrics.csv"), row.names = FALSE)

roc_plot_data <- function(experiment, y, scores) {
  curve <- roc_curve(y, scores)
  points <- data.frame(experiment, fpr = 1 - curve$specificities, tpr = curve$sensitivities)
  points[order(points$fpr, points$tpr), ]
}
points <- rbind(roc_plot_data("E1 TCGA", tcga$y, oof_scores),
                roc_plot_data("E2 GEO A", geo_a$y, scores_a),
                roc_plot_data("E3 GEO B", geo_b$y, scores_b))
points$experiment <- factor(points$experiment, levels = c("E1 TCGA", "E2 GEO A", "E3 GEO B"),
                            labels = sprintf("%s | AUC %.4f",
                                             c("E1 TCGA", "E2 GEO A", "E3 GEO B"),
                                             metrics$roc_auc[metrics$model == "LASSO"]))
roc_plot <- ggplot2::ggplot(points, ggplot2::aes(fpr, tpr)) +
  ggplot2::geom_abline(linetype = "dashed", color = "grey60") +
  ggplot2::geom_step(color = "#1766a3", linewidth = 0.9, direction = "vh") +
  ggplot2::facet_wrap(~experiment) +
  ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  ggplot2::labs(title = "LASSO на панели из 767 генов",
                subtitle = "Пунктир показывает baseline E0. GSE25097 участвовал в отборе панели.",
                x = "1 − специфичность", y = "Чувствительность") +
  ggplot2::theme_minimal(base_size = 12)
ggplot2::ggsave(file.path(output_dir, "e0_e3_roc.png"), plot = roc_plot, width = 10, height = 4, dpi = 300)
print(metrics, row.names = FALSE, digits = 4)
