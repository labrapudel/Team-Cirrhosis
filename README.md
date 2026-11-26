# Цирроз печени → ГЦК: анализ экспрессии генов (R)

Биоинформатический пайплайн для поиска генов, изменённых при гепатоцеллюлярной карциноме (ГЦК) на фоне цирроза.
Используются два независимых датасета: **GEO GSE25097** (микрочип, платформа GPL10687) и **TCGA-LIHC** (RNA-seq).

Команда «Цирроз печени», УрФУ, ИРИТ-РТФ, 2026. Куратор: Чернышева А.Е.
Участники: Ященко Д.Н. (тимлид), Агаев Турабхан Р.О., Ляшенко М.Р.

## Результаты MVP

| Когорта | Контраст DEG | Значимые DEG |
|---|---|---:|
| GSE25097 | Опухоль против цирроза, limma после log₂ и квантильной нормализации | 2 504 (733 UP, 1 771 DOWN) |
| TCGA-LIHC | Первичная опухоль против нетуморозной ткани, DESeq2 | 8 860 (7 124 UP, 1 736 DOWN) |

Текущая панель — 767 генов (350 UP, 417 DOWN), 563 из них доступны во всех трёх внешних наборах. Исходные результаты GEO на линейной шкале и панель из 79 генов сохранены для сверки с прошлой итерацией.

## Требования

- R 4.4.1 и Bioconductor 3.20 (версии окружения в `renv.lock`)
- RStudio или Jupyter с R-ядром (IRkernel)
- Доступ в интернет (данные скачиваются из NCBI GEO и GDC)
- Свободное место на диске: несколько ГБ для данных TCGA

## Быстрый старт

Из корня репозитория запустите в обычной сессии R:

```r
renv::restore(prompt = FALSE)
renv::status()
```

При первом запуске `.Rprofile` загружает зафиксированную версию renv. Для Jupyter зарегистрируйте отдельное ядро из той же сессии R в корне проекта, затем выберите его в обоих ноутбуках.

```r
project <- normalizePath(".", winslash = "/")
IRkernel::installspec(
  name = "team-cirrhosis-r",
  displayname = "R (Team-Cirrhosis)",
  rprofile = file.path(project, ".Rprofile")
)
```

## Порядок работы

1. Запустите [02_tcga](scripts/02_tcga/tcga_lihc.ipynb) для DESeq2 и визуализаций. Последняя ячейка вызывает командный GO/KEGG с раздельными UP/DOWN, фоном протестированных генов и GSEA.
2. Запустите [01_geo](scripts/01_geo/geo_linc.ipynb), чтобы пересчитать GEO на log₂ и обновить панель. В качестве входа можно использовать сохранённую TCGA-таблицу.
3. Из корня проекта запустите нужные [скрипты обогащения и сетей](scripts/05_enrichment). Для чувствительности TCGA к фильтру задайте переменную окружения `TCGA_ENRICHMENT_MODE=basemean10`. Порог STRING для пересчитанной сети GEO равен 0,7.
4. Для E0–E3 подготовьте [матрицы задач A/B](data/processed/README.md) и запустите `Rscript scripts/06_ml/06_ml.R`. Скрипт сохраняет [таблицу метрик и ROC](results/ml/).

| Каталог | Содержимое |
|---|---|
| [data/raw](data/raw/) | Локальные исходные данные GEO и TCGA |
| [data/processed](data/processed/) | Текущая панель, покрытие внешних когорт и локальные матрицы |
| [scripts](scripts/) | Ноутбуки и скрипты R |
| [results/geo/log2](results/geo/log2/) | DEG GEO на log₂ и сравнение с прежней итерацией |
| [results/tcga](results/tcga/) | DEG TCGA и визуализации |
| [results/enrichment](results/enrichment/) | Командные GO/KEGG и GSEA для GEO и TCGA |
| [results/string/geo/log2](results/string/geo/log2/) | Обновлённая PPI-сеть GEO и хабы |
| [results/ml](results/ml/) | Baseline и LASSO E0–E3 |

Старые файлы GEO в `results/geo/`, `results/venn/`, `results/cytoscape/` и `data/processed/gene_map_79.csv` относятся к предыдущей итерации. Для текущего MVP используются результаты GEO в `results/geo/log2/` и `data/processed/panel_genes.csv`.

## Источники

- Ritchie M.E. et al. limma // Nucleic Acids Res. 2015;43(7):e47
- Love M.I. et al. DESeq2 // Genome Biol. 2014;15:550
- Szklarczyk D. et al. STRING v11 // Nucleic Acids Res. 2019;47(D1):D607–D613
- Chin C.H. et al. cytoHubba // BMC Syst Biol. 2014;8(Suppl 4):S11
