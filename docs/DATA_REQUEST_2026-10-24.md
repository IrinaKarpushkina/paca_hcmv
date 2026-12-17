# Данные, которых не хватает для продолжения работы (24.10.2026)

> Составлено по скриптам шагов 1–9, манифестам `step00_paper_reproduction/metadata/` и handoff от 19.10.
> Ветка `vadim/step1-distal-landscape`, последний коммит `aa7606c` (19.10, VadimG2).

## 0. Что произошло при попытке скачать

Из среды Claude (и с компьютера Ирины через мост, и из облака) GEO, UCSC, eLife CDN, EBI/ENA и SRA
отвечают `403` прокси; доступны только GitHub и PyPI. Это ограничение песочницы Claude, а не серверов:
из обычного терминала Ирины (WSL / Git Bash) или с DANA всё из раздела 1 качается скриптом
`fetch_data_local.sh` (корень репозитория, ещё не запускался).

## 1. Источник известен — можно скачать самим, но побайтно сверить не с чем

Всё ложится в `_data_local/` (исключена из git). Контрольных сумм для этих файлов в репозитории нет.

| # | Файл(ы) | Куда | Источник | Размер | SHA-256 в репо | Шаги |
|---|---|---|---|---|---|---|
| 1.1 | 4 BigWig ATAC по репликам `GSM8056975–78_ATAC_HS68_{UI,HCMV}_rep{1,2}.hg19.bw` | `bw/` | GEO GSM suppl | 918 МБ | **есть** (`geo_download_list.tsv`) | 5, 6, 8, 9 |
| 1.2 | 4 BigWig H3K27ac по репликам `GSM8056987–90_H3K27ac_ChIP_HS68_*.hg19.bw` | `bw/` | GEO, URL в `geo_urls.json` | ? | нет | 5, 6, 8, 9 |
| 1.3 | 4 BigWig TEAD1 по репликам `GSM8056995–98_TEAD1_ChIP_HS68_*.hg19.bw` | `bw/` | GEO, URL в `geo_urls.json` | ? | нет | 5, 6, 9 |
| 1.4 | 8 BigWig RNA по цепям `GSM8056983–86_RNA_HS68_*.hg19.{forward,reverse}_strand.bw` | `bw/` | GEO, URL в `geo_urls.json` | ? | нет | 5, 9 |
| 1.5 | `hg19.2bit` | `bw/` | UCSC `goldenPath/hg19/bigZips/` | ~0,8 ГБ | нет | 4, 5, 6 |
| 1.6 | 2 пулированных `.hic` `GSE254737_H3K27ac_HiChIP_HS68_{UI,HCMV}_pooled.hg19.KR_normalized.hic` | `geo/` | GEO series GSE254737 (имя из `29_paradox.py`; на странице GEO не сверено) | 1,6 + 1,2 ГБ | нет | 9 |
| 1.7 | `supp3.xlsx` | `elife/` | eLife CDN (версия v1/v2/v3 неизвестна) | — | нет | упомянут в handoff, в скриптах не читается |
| 1.8 | HOMER + известные мотивы, `twoBitToFa` | окружение | bioconda `homer`, `ucsc-twobittofa` | — | версии не записаны | 4 |

Кэш `_data_local/cache/` скачивать не нужно: `element_motifs.tsv.gz` пересоздаётся стадией `motifs`
скрипта 25, `gene_features.tsv.gz` и `gene_loops.tsv.gz` — стадиями `features` и `loops` скрипта 26.

## 2. Источник или версия неизвестны — получить можно только у Вадима

| # | Что | Почему не восстановить самим | Шаги |
|---|---|---|---|
| 2.1 | `_data_local/elife/supp5.xlsx` (листы `HCMV loops - FDR < 0.01`, `Uninfected loops - FDR < 0.01`) | манифест воспроизведения (`12_package_non_geo.py`) пишет, что supp5 и supp7 **в статье не опубликованы**; откуда файл — неизвестно | 6 (стадия `loops`), через него 7 |
| 2.2 | `_data_local/ext/HRT_Atlas_Housekeeping_GenesHuman.csv` | источник и дата скачивания нигде не записаны | 8 (этап 2a) |
| 2.3 | `_data_local/bw/refGene.txt.gz` — **именно та копия** | UCSC обновляет refGene; свежая копия может дать другие TSS и длины генов | 5, 6, 8, 9 |
| 2.4 | Контрольные суммы всех файлов `_data_local/` | без них нельзя доказать, что перекачанные BigWig/`.hic` те же | 4–9 |
| 2.5 | Версии окружения шагов 4–9 (Python 3.10, pandas, numpy, scipy, statsmodels, pyBigWig, twobitreader, hicstraw, matplotlib) и HOMER | `pip freeze` есть только для шагов 1–3 (`step00_paper_reproduction/metadata/python-packages.txt`), `sessionInfo` — для R шага 3 | 4–9 |
| 2.6 | Скрипт `dl.sh`, которым качались файлы `_data_local/` | в репозитории нет | — |

## 3. Результаты, которые остались только у Вадима или на DANA

| # | Что | Где должно быть | Статус |
|---|---|---|---|
| 3.1 | `qc/viral_fraction.tsv` — доля вирусных ридов в ATAC и H3K27ac (шаг 8, этап 1) | DANA, `$ROOT/step8_normalisation/qc/` | джоб 324408; закончился ли — неизвестно |
| 3.2 | Логи джоба (`logs/28_viral_load_*.out/.err`, `env_build.log`) | DANA, `repo/logs/`, `$WORK/logs/` | неизвестно |
| 3.3 | README шага 6 | `step06_h1_explain/README.md` | отсутствует (есть только скрипт и результаты) |
| 3.4 | Незапушенные правки после `aa7606c` | клон Вадима `D:\paca_studying_hcmv` | неизвестно |
| 3.5 | Файлы из проекта claude.ai «Molecularka» (`step20…step25_*.md`, `midterm_slide_plan.md`, PDF правил DANA) | claude.ai | к репозиторию не приложены |

## 4. Не нужно скачивать — уже в git

Таблицы и отчёты шагов 1–9; матрицы counts NHDF (`step03_nhdf_external/results/step20_nhdf_qc/`);
результаты DESeq2/limma NHDF; группы H2; рисунки презентации.

Для **перезапуска шагов 1–3** дополнительно нужны (источник и SHA-256 есть, качаются `setup_workspace.sh`):
66 обработанных файлов GSE254741 (~7,5 ГБ, `step00_paper_reproduction/metadata/geo_download_list.tsv`), supp1–4, 6, 8–14
и GENCODE v19 (`non_geo_inputs_manifest.json`), чёрный список ENCODE hg19 v2, библиотеки Enrichr
`GO_Biological_Process_2023`, `KEGG_2021_Human`, `MSigDB_Hallmark_2020`; для шага 3 — `supp11-v1`,
`supp13-v1`, R-окружение `envs/r_de.yml` (msigdbr 26.1.1). Пути в скриптах 13–22 — DANA Вадима,
заменить по `SETUP.md`.

## 5. Вопросы Вадиму

1. Можешь выложить `_data_local/` целиком архивом (Google Drive / OneDrive / DANA) или хотя бы
   `cd _data_local && find . -type f | sort | xargs sha256sum > SHA256SUMS` и прислать файл?
2. Откуда `supp5.xlsx`? Манифест говорит, что supp5 и supp7 в статье не опубликованы. Это файл с сайта eLife
   (какая версия), из другой версии статьи или от авторов?
3. Откуда `HRT_Atlas_Housekeeping_GenesHuman.csv` и когда скачан? Когда скачан `refGene.txt.gz`?
4. Чем закончился джоб 324408 (шаг 8)? Если досчитал — пришли `viral_fraction.tsv` и логи; если нет — перезапускать?
5. Есть ли незапушенные изменения после `aa7606c` (19.10)? Будет ли README шага 6?
6. Можешь прислать `pip freeze` окружения WSL, где считались шаги 4–9, и версию HOMER?
7. Чем качал файлы в `_data_local/` (`dl.sh`)? Совпадает ли состав с `fetch_data_local.sh` в корне репо?
