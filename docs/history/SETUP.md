# Как восстановить рабочую папку проекта

Цель — та же структура, что у Вадима: клон репозитория и рядом рабочая папка `results/` с данными. Контекст и текущая точка обсуждения — в [`CONTEXT_HANDOFF.md`](CONTEXT_HANDOFF.md).

## 1. Что откуда берётся

| Часть | Источник | Объём |
|---|---|---|
| Код, таблицы результатов, рисунки, журнал, README шагов | `git pull` (ветка `vadim/step1-distal-landscape`) | ≈ 40 МБ |
| 12 таблиц eLife (supp1–4, 6, 8–14) + GENCODE v19 GTF → `results/data/` | скачать: `results/scripts/download_non_geo.py` (или ZIP `non_geo_inputs.zip` от Вадима) | ≈ 172 МБ |
| 66 обработанных файлов GEO (GSE254741: BigWig, narrowPeak, quant.sf, петли HiChIP) → `results/data/geo/` | скачать: `results/scripts/download_geo_portable.py` | ≈ 7,5 ГБ |
| Наборы генов Enrichr (`data/genesets/`), чёрный список ENCODE hg19 | скачиваются сами скриптами 13 и 19 при первом запуске | мало |
| NHDF (GSE284780/1), scRNA (GSE165291) | ещё не скачивались — понадобятся для H2 | — |
| Окружение Python 3.12 | `pip install -r results/metadata/python-packages.txt` | ≈ 1,5 ГБ |
| PDF курса и правила DANA | проект claude.ai «Molecularka» / материалы курса (в git не кладутся) | — |

Все загрузки сверяют размер и SHA-256 с исходными; повторный запуск пропускает уже проверенные файлы.

## 2. Быстрый путь (Linux или WSL)

```bash
mkdir molecularka && cd molecularka
git clone git@github.com:IrinaKarpushkina/paca_studying_hcmv.git
cd paca_studying_hcmv && git checkout vadim/step1-distal-landscape && cd ..

bash paca_studying_hcmv/setup_workspace.sh            # структура + все загрузки (~7,7 ГБ)
# или: bash paca_studying_hcmv/setup_workspace.sh --no-download   # только структура, без данных
```

`setup_workspace.sh` копирует `results/` из репозитория в `molecularka/results/`, раскладывает шаги 1–2 в `step1_landscape/` и `step2_model/` (скрипты — в `results/scripts/`) и запускает обе загрузки. Существующие файлы не перезаписывает.

Обновление после чужих коммитов: `git -C paca_studying_hcmv pull`, затем снова `setup_workspace.sh --no-download` (добавит только новые файлы; изменённые файлы скопировать вручную).

## 3. Итоговая структура

```text
molecularka/
├── paca_studying_hcmv/            # git; ветка vadim/step1-distal-landscape
│   ├── CONTEXT_HANDOFF.md  SETUP.md  setup_workspace.sh  README.md
│   ├── results/                   # воспроизведение статьи (код, таблицы, рисунки, журнал)
│   ├── vadim_step1_distal_landscape/   vadim_step2_buffering_model/
│   ├── docs/HCMV-external-data-audit.md
│   └── scripts/                   # регрессия Ирины
└── results/                       # рабочая папка (то же, что проект на Lustre)
    ├── data/                      # ← загрузки: supp*.xlsx, gencode.v19…gtf.gz, geo/ (66 файлов)
    ├── tables/  figures/  metadata/  logs/  lab_journal.ipynb  README.md
    ├── scripts/                   # 01–12 воспроизведение, 13–19 шаги 1–2, загрузчики
    ├── step1_landscape/           # README_step1.md + таблицы элементов/связей/генов
    └── step2_model/               # README_step2.md + модель, проверки, gene_groups_for_H2.tsv.gz
```

У Вадима в `molecularka/` есть ещё `tmp/` (мост WSL → DANA, личное), `rules/` (PDF правил DANA) и `results.zip` — для работы не нужны.

Ручной вариант без скриптов: прямые ссылки на все GEO-файлы — `results/metadata/geo_download_list.tsv`; таблицы eLife — `https://cdn.elifesciences.org/articles/101578/elife-101578-suppN-v1.xlsx`, сохранять как `results/data/elife-101578-suppN.xlsx`; GENCODE — `https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_19/gencode.v19.annotation.gtf.gz`. Подробнее — `results/TRANSFER_README.md`.

## 4. Работа на DANA

Папка проекта на Lustre повторяет `results/`: `/l/users/<user>/molecularka_reproduction_20260922/`. Перенести можно так же — клон в `/l/users/<user>/` + `setup_workspace.sh --no-download` (создаст `/l/users/<user>/results`; его можно переименовать в `molecularka_reproduction_20260922`), а загрузки запускать **заданием Slurm**, не на узле входа. Из папки, где лежит `results/`:

```bash
sbatch -p cscc-cpu-p -c 2 --mem 4G -t 04:00:00 --wrap "cd $PWD/results && python3 scripts/download_non_geo.py && python3 scripts/download_geo_portable.py"
```

Скрипты 13–17 и 19 содержат жёсткий путь Вадима; заменить один раз на фактический путь к рабочей папке (команда — из папки, где лежит `results/`):

```bash
sed -i 's#/l/users/vadim.gvozdev/molecularka_reproduction_20260922#/l/users/<user>/molecularka_reproduction_20260922#' results/scripts/1[3-9]_*.py
```

Окружение: `python3.12 -m venv envs/analysis && envs/analysis/bin/pip install -r metadata/python-packages.txt`. Правила: только раздел `cscc-cpu-p`; данные не в Home; на узлах входа с 26.09 нет Lustre — копировать через `srun -p cscc-cpu-p`; включён `noclobber`, перезапись логов — `>|`. Порядок запуска шагов: 13 → 14 → 15 → 16 → 17 → 18 → 19 (логи и время — в `results/logs/`, `lab_journal.ipynb`).

## 5. Локальные данные шагов 4–10: `_data_local/` (≈ 6,2 ГБ, в git не входит)

Каталог исключён через `.git/info/exclude`. Контрольные суммы всех файлов — `_data_local/SHA256SUMS` (копия в git: `docs/data_local/SHA256SUMS`, там же `urls.txt` и `dl.sh`)
(посчитаны 24.10.2026: `cd _data_local && find . -type f | sort | xargs sha256sum`).
Скрипта-загрузчика для этого каталога нет; источники восстановлены по `bw/urls.txt` и логам.

| файлы | источник | загружено (UTC) |
|---|---|---|
| `bw/` — 20 bigWig GSE254741 (ATAC, H3K27ac, TEAD1 по повторам; RNA по цепям), `hg19.2bit`, `refGene.txt.gz` | GEO FTP и UCSC hgdownload, список — `bw/urls.txt`, загрузчик `bw/dl.sh` (curl с докачкой) | 17.10.2026, 22:56–23:11 |
| `elife/supp3.xlsx`, `elife/supp5.xlsx` | `https://cdn.elifesciences.org/articles/101578/elife-101578-suppN-v1.xlsx` (совпадают побайтно с CDN, проверено 24.10) | 17.10.2026, 23:36 |
| `geo/*.KR_normalized.hic` (UI, HCMV) | `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE254nnn/GSE254737/suppl/` | 18.10.2026, 23:11–23:12 |
| `geo/*.loops.tsv.gz` | GSE254737 (FitHiChIP), скопированы из прогона воспроизведения | 22.09.2026 |
| `ext/HRT_Atlas_Housekeeping_GenesHuman.csv` | `https://housekeeping.unicamp.br/Housekeeping_GenesHuman.csv` (HRT Atlas; переименован) | 18.10.2026, 22:33 |
| `cache/` | производные файлы: скрипт 25 (`element_motifs`, `profiles`), скрипт 26 (`gene_features`, `gene_loops`) | — |

**Поправка к манифесту воспроизведения.** supp5 и supp7 опубликованы: у v3 и v2 ответ 404, а v1 на кластере
завершилась таймаутом чтения, и скрипт ошибочно счёл файлы отсутствующими. SHA-256 v1 (24.10.2026):
supp5 `bd2b7b7931de78e22bd006de8a3fe2282e1cb01685e0cd08bcb9ba02f79b6949` (41,6 МБ, петли HiChIP FDR < 0,01),
supp7 `a7165e64870b8fd61e106f3f8de1c046a9dd69cbd3d1b4a3dd626a041b6e60e5` (12,8 МБ).

Окружения, в которых считались шаги 4–10 (WSL conda, HOMER v5.1, VM моста, DANA), — `docs/environments/README.md`.
