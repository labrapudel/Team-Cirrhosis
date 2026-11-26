# Подготовленные данные

`panel_genes.csv` содержит текущую панель из 767 генов, `panel_coverage.csv` — покрытие внешних наборов и подпанель из 563 генов. `gene_map_79.csv` сохранён для сравнения с прошлой итерацией.

Для воспроизведения E0–E3 распакуйте три архива команды `results_standardization_ab_1_tcga.zip`, `results_standardization_ab_2_geo_A.zip`, `results_standardization_ab_3_geo_B.zip` в `data/processed/ml/`, сохраняя вложенные папки `tcga/`, `geo_A/` и `geo_B/`. Альтернатива — запустить из корня `Rscript scripts/06_ml/standardize_labels_ab.R` с исходными матрицами и метаданными в `data/raw/`. Файлы матриц и построчные метки хранятся локально.
