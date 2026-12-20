# Run from the repository root in the restored R environment.
source("config.R")

read_cohort <- function(folder, matrix_name, metadata_name) {
  path <- file.path(DIR_PROCESSED, "ml", folder)
  matrix_data <- data.table::fread(file.path(path, matrix_name), data.table = FALSE)
  meta <- data.table::fread(file.path(path, metadata_name), data.table = FALSE)
  stopifnot(!anyDuplicated(matrix_data$sample_id), !anyDuplicated(meta$sample_id),
            setequal(matrix_data$sample_id, meta$sample_id))
  meta <- meta[match(matrix_data$sample_id, meta$sample_id), ]
  x <- as.matrix(matrix_data[setdiff(names(matrix_data), "sample_id")])
  stopifnot(all(is.finite(x)), setequal(meta$label, c(0, 1)))
  list(x = x, y = meta$label, meta = meta)
}

tcga <- read_cohort("tcga", "X_tcga_767_vst.csv", "meta_tcga.csv")
geo_a <- read_cohort("geo_A", "X_geoA_767_log2.csv", "meta_geoA.csv")
geo_b <- read_cohort("geo_B", "X_geoB_767_log2.csv", "meta_geoB.csv")
panel <- read.csv(file.path(DIR_PROCESSED, "panel_genes.csv"))$symbol
stopifnot(length(panel) == 767L, !anyDuplicated(panel))
tcga$x <- tcga$x[, panel]
geo_a$x <- geo_a$x[, panel]
geo_b$x <- geo_b$x[, panel]
folds <- as.matrix(tcga$meta[paste0("fold_r", 1:3)])
stopifnot(!anyNA(folds), !anyNA(tcga$meta$patient_id))
for (fold in seq_len(ncol(folds))) {
  stopifnot(setequal(folds[, fold], 1:5),
            all(vapply(split(folds[, fold], tcga$meta$patient_id),
                       function(x) length(unique(x)) == 1L, logical(1))))
}

lambda_grid <- 10^seq(0, -4, length.out = 60)

scale_data <- function(x, reference) {
  sigma <- apply(reference, 2, sd)
  sigma[sigma == 0] <- 1
  sweep(sweep(x, 2, colMeans(reference), "-"), 2, sigma, "/")
}

select_genes <- function(x, y) {
  positive <- x[y == 1, , drop = FALSE]
  negative <- x[y == 0, , drop = FALSE]
  variance <- function(m) pmax(0, (colMeans(m^2) - colMeans(m)^2) * nrow(m) / (nrow(m) - 1))
  effect <- abs(colMeans(positive) - colMeans(negative))
  error <- sqrt(variance(positive) / nrow(positive) + variance(negative) / nrow(negative))
  order(-effect / pmax(error, 1e-12), colnames(x))[seq_len(length(panel))]
}

fit_predict <- function(x, y, test, lambdas, select = FALSE) {
  if (select) {
    genes <- select_genes(x, y)
    x <- x[, genes, drop = FALSE]
    test <- test[, genes, drop = FALSE]
  }
  model <- glmnet::glmnet(scale_data(x, x), y, family = "binomial", alpha = 1,
                          standardize = FALSE, lambda = lambda_grid)
  as.matrix(predict(model, scale_data(test, x), s = lambdas, type = "response"))
}

cv_loss <- function(x, y, fold, select = FALSE) {
  loss <- matrix(NA_real_, nrow(x), length(lambda_grid))
  for (held_out in sort(unique(fold))) {
    test <- fold == held_out
    p <- fit_predict(x[!test, , drop = FALSE], y[!test], x[test, , drop = FALSE],
                     lambda_grid, select)
    p <- pmin(pmax(p, 1e-12), 1 - 1e-12)
    loss[test, ] <- -y[test] * log(p) - (1 - y[test]) * log1p(-p)
  }
  colMeans(loss)
}

measure <- function(experiment, train, test, y, p, lambda = NA_real_) {
  stopifnot(length(y) == length(p), all(is.finite(p)), all(p >= 0 & p <= 1))
  prediction <- p >= 0.5
  sensitivity <- mean(prediction[y == 1])
  specificity <- mean(!prediction[y == 0])
  positives <- sum(y == 1)
  auc <- (sum(rank(p)[y == 1]) - positives * (positives + 1) / 2) / (positives * sum(y == 0))
  data.frame(experiment, train, test, n = length(y), tumors = positives, controls = sum(y == 0),
             features = length(panel), lambda, threshold = 0.5, roc_auc = auc,
             balanced_accuracy = (sensitivity + specificity) / 2, sensitivity, specificity)
}

geo_folds <- function(y) {
  fold <- integer(length(y))
  for (label in sort(unique(y))) {
    indices <- sample(which(y == label))
    fold[indices] <- rep_len(1:5, length(indices))
  }
  fold
}

# E4: reverse direction, same exploratory panel as E1–E3.
reverse_transfer <- function(geo, name) {
  loss <- replicate(3, cv_loss(geo$x, geo$y, geo_folds(geo$y)))
  lambda <- lambda_grid[which.min(rowMeans(loss))]
  # Standardize training and target cohorts separately without using target labels.
  target <- scale_data(tcga$x, tcga$x)
  model <- glmnet::glmnet(scale_data(geo$x, geo$x), geo$y, family = "binomial", alpha = 1,
                          standardize = FALSE, lambda = lambda_grid)
  p <- drop(predict(model, target, s = lambda, type = "response"))
  measure("E4", name, "TCGA", tcga$y, p, lambda)
}

results <- list(reverse_transfer(geo_a, "GEO_A"), reverse_transfer(geo_b, "GEO_B"))

# E5: raw counts, sample-wise log-CPM; select genes inside both CV levels.
rna <- readRDS(file.path(DIR_RAW, "LIHC_RNAseq_SE.rds"))
counts <- SummarizedExperiment::assay(rna, "unstranded")[, tcga$meta$sample_id, drop = FALSE]
stopifnot(identical(colnames(counts), tcga$meta$sample_id), all(colSums(counts) > 0),
          nrow(counts) >= length(panel), !anyDuplicated(rownames(counts)))
x <- t(log2(1 + sweep(counts, 2, colSums(counts), "/") * 1e6))
rm(rna, counts)
oof <- matrix(NA_real_, nrow(x), ncol(folds))
for (r in seq_len(ncol(folds))) {
  for (held_out in sort(unique(folds[, r]))) {
    test <- folds[, r] == held_out
    train <- x[!test, , drop = FALSE]
    y <- tcga$y[!test]
    lambda <- lambda_grid[which.min(cv_loss(train, y, folds[!test, r], select = TRUE))]
    oof[test, r] <- drop(fit_predict(train, y, x[test, , drop = FALSE], lambda, select = TRUE))
  }
}
results[[3]] <- measure("E5", "TCGA grouped CV", "TCGA out-of-fold", tcga$y, rowMeans(oof))

# E6: per-sample percentiles across matched genes, no fit on the target batch.
rank_samples <- function(x) {
  out <- t(apply(x, 1, rank, ties.method = "average"))
  colnames(out) <- colnames(x)
  (out - 0.5) / ncol(x)
}
x_rank <- rank_samples(tcga$x)
loss <- vapply(seq_len(ncol(folds)), function(r) cv_loss(x_rank, tcga$y, folds[, r]),
               numeric(length(lambda_grid)))
lambda <- lambda_grid[which.min(rowMeans(loss))]
for (name in c("GEO_A", "GEO_B")) {
  target <- if (name == "GEO_A") geo_a else geo_b
  p <- drop(fit_predict(x_rank, tcga$y, rank_samples(target$x), lambda))
  results[[length(results) + 1L]] <- measure("E6", "TCGA", name, target$y, p, lambda)
}

results <- do.call(rbind, results)
output <- file.path(DIR_RESULTS, "ml", "e4_e6_metrics.csv")
write.csv(results, output, row.names = FALSE)
print(results, row.names = FALSE, digits = 4)
