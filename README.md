# Цирроз печени → ГЦК: анализ экспрессии генов (R)

Биоинформатический пайплайн для поиска генов, изменённых при гепатоцеллюлярной карциноме (ГЦК) на фоне цирроза.
Используются два независимых датасета: **GEO GSE25097** (микрочип, платформа GPL10687) и **TCGA-LIHC** (RNA-seq).

Команда «Цирроз печени», УрФУ, ИРИТ-РТФ, 2026. Куратор: Чернышева А.Е.
Участники: Ященко Д.Н. (тимлид), Агаев Турабхан Р.О., Ляшенко М.Р.

## Результаты на текущий момент

| Показатель | GEO GSE25097 | TCGA-LIHC |
|---|---|---|
| Сравнение | опухоль vs цирроз | опухоль (371) vs норма (50) |
| Метод | limma | DESeq2 |
| Значимых DEG | 2129 (976 UP, 1153 DOWN) | 8860 (7124 UP, 1736 DOWN) |

Пересечение: 24 общих UP-гена и 55 общих DOWN-генов (79 генов). Ген TOP2A входит в общие UP-гены и в гены-хабы обеих PPI-сетей.

## Требования

- R 4.3 или новее
- RStudio или Jupyter с R-ядром (IRkernel)
- Доступ в интернет (данные скачиваются из NCBI GEO и GDC)
- Свободное место на диске: несколько ГБ для данных TCGA

## Быстрый старт

```r
source("install_packages.R")   # 1. установить пакеты (один раз)
source("config.R")             # 2. подключить пороги и пути
```

Откройте нужный ноутбук из [scripts/](scripts/) в Jupyter с ядром R. В этой итерации перенесены исходные ноутбуки и сохранённые результаты предыдущего анализа. Единый запуск и модуль ML находятся в плане MVP.

| Раздел | Что перенесено |
|---|---|
| [scripts/01_geo](scripts/01_geo) | Ноутбук GSE25097 |
| [scripts/02_tcga](scripts/02_tcga) | Две версии ноутбука TCGA-LIHC |
| [data/processed](data/processed) | Таблица соответствий 79 генов |
| [results/geo](results/geo), [results/tcga](results/tcga) | DEG и графики |
| [results/venn](results/venn), [results/enrichment](results/enrichment) | Пересечение генов и GO/KEGG для TCGA |
| [results/string](results/string), [results/cytoscape](results/cytoscape) | Сети топ-500 и результаты cytoHubba |

## Ручные шаги (вне R)

PPI-сети строятся во внешних инструментах:

1. Взять список топ-500 DEG из `results/geo/` или `results/tcga/`.
2. Загрузить в **STRING** (организм Homo sapiens, для сохранённых выгрузок топ-500 минимальный балл около 0,7).
3. Экспортировать сеть, импортировать в **Cytoscape**.
4. Плагином **cytoHubba** посчитать метрики Degree, MCC, Closeness, MNC, EPC.
5. Сохранить результаты в `results/string/` и `results/cytoscape/`.

## Структура репозитория

```
├── README.md
├── config.R                 пороги, параметры, пути
├── install_packages.R       установка пакетов
├── data/raw/                исходные данные (не хранятся в git)
├── data/processed/          таблица соответствий генов
├── scripts/                 исходные R-ноутбуки GEO и TCGA
├── results/                 таблицы и графики
│   ├── geo/  tcga/  venn/  enrichment/  ml/
│   ├── string/{geo,tcga}/
│   └── cytoscape/{geo,tcga}/
└── reports/                 отчёт и презентация
```

## Правила именования файлов

- только латиница, строчные буквы, подчёркивания, без пробелов;
- шаблон: `датасет_содержание.расширение`, например `geo_deg_results.xlsx`, `tcga_volcano.png`;
- не хранить копии вида `файл (1)`, для версий использовать git.

## Источники

- Ritchie M.E. et al. limma // Nucleic Acids Res. 2015;43(7):e47
- Love M.I. et al. DESeq2 // Genome Biol. 2014;15:550
- Szklarczyk D. et al. STRING v11 // Nucleic Acids Res. 2019;47(D1):D607–D613
- Chin C.H. et al. cytoHubba // BMC Syst Biol. 2014;8(Suppl 4):S11
