# Передача проекта коллеге без доступа к DANA

Передайте **всю локальную папку `results` вместе с лежащим в ней `non_geo_inputs.zip`**. Она содержит скрипты, таблицы результатов, журнал, изображения, описания методов, манифесты загрузки и закреплённые версии пакетов. Дополнительный ZIP восполняет опубликованные исходные материалы, которые раньше оставались только на кластере.

## 1. Состав архива

`non_geo_inputs.zip`: **171615235 байт = 171,615 МБ ≈ 163,665 МиБ**.

- 12 дополнительных таблиц eLife: `data/elife-101578-supp1.xlsx`, `supp2`, `supp3`, `supp4`, `supp6`, `supp8`, `supp9`, `supp10`, `supp11`, `supp12`, `supp13`, `supp14` с тем же полным префиксом имени.
- Аннотация: `data/gencode.v19.annotation.gtf.gz`.
- Манифест с размерами и SHA-256 каждого исходного файла: `metadata/non_geo_inputs_manifest.json`.

ZIP не содержит GEO, установленных окружений, кешей или пересоздаваемых матриц сигналов. XLSX и GZ уже сжаты, поэтому архив собран без повторного сжатия. Файлы eLife 5 и 7 ранее не удалось скачать; их не было в исходном рабочем состоянии. Нужные пики и петли брались из GEO. Ограничения воспроизведения описаны в `reproduction_notes.md`.

SHA-256 всего архива:

```text
6b83342e2e7a8b7b7dbe593373c4aadc6e047a79e0b1952d8a69f9fec8af6ffd
```

Рядом также лежит `non_geo_inputs.zip.sha256`. Проверка в Linux/WSL из папки `results`:

```bash
sha256sum -c non_geo_inputs.zip.sha256
```

В PowerShell можно получить сумму через `Get-FileHash .\non_geo_inputs.zip -Algorithm SHA256` и сравнить её со значением выше.

## 2. Куда распаковать ZIP

Откройте терминал **внутри переданной папки `results`**. Распакуйте содержимое архива прямо в неё:

```bash
python -m zipfile -e non_geo_inputs.zip .
```

Здесь и далее `python` — доступный интерпретатор Python; на некоторых системах команда называется `python3`. Для распаковки и загрузки GEO сторонние библиотеки не нужны.

Правильный результат: `step00_paper_reproduction/data/gencode.v19.annotation.gtf.gz`. Не создавайте дополнительный уровень `results/non_geo_inputs/data` или `results/results/data`.

## 3. Куда и какие файлы GEO скачать

**Все 66 файлов GEO должны лежать непосредственно в `data/geo/` относительно папки `results`.** Не распределяйте их по подпапкам GSE/GSM, не переименовывайте и не распаковывайте файлы `.gz`.

Примеры полных относительных путей от папки проекта, содержащей `results`:

```text
step00_paper_reproduction/data/geo/GSM8056983_RNA_HS68_UI_rep1.hg19_TB40-BAC4.quant.sf.gz
step00_paper_reproduction/data/geo/GSM8056975_ATAC_HS68_UI_rep1.hg19.bw
step00_paper_reproduction/data/geo/GSE254735_RNA_HS68_differential_gene_expression.csv.gz
step00_paper_reproduction/data/geo/GSE254736_TEAD1_ChIP_HS68_UI.pooled.hg19.bw
step00_paper_reproduction/data/geo/GSE254737_H3K27ac_HiChIP_HS68_UI_pooled.hg19.loops.tsv.gz
```

Из папки `results` выполните:

```bash
python scripts/download_geo_portable.py
```

Скрипт определяет корень по собственному расположению, поэтому путь загрузки не зависит от текущего каталога терминала. Он читает сохранённые `metadata/download_manifest_verified.json` (58 файлов) и восемь GEO-записей из `metadata/extra_manifest.json`. Последний также содержит GENCODE, но повторно скачивать GENCODE скрипт не будет.

Скачиваются именно обработанные файлы, использованные в проекте: BigWig, quant.sf, narrowPeak, таблицы дифференциального анализа и петли. Архивы GEO целиком, SRA, FASTQ, BAM и allValidPairs не нужны. Авторизация на GEO не требуется.

Особенности скрипта:

- Два одновременных скачивания по умолчанию; можно выбрать `--workers 1` при нестабильном соединении.
- Для каждого файла сверяются размер и SHA-256 с первоначальной загрузкой на DANA.
- Повторный запуск пропускает уже проверенные файлы. Незаконченный файл скачивается заново; докачивание внутри одного файла не реализовано.
- Временное имя имеет окончание `.part`; окончательное имя присваивается только после успешной проверки.
- При несовпадении контрольной суммы скрипт сообщает ошибку, а не принимает изменившиеся данные за исходные.

Только проверить уже скачанные файлы, без сетевых запросов:

```bash
python scripts/download_geo_portable.py --verify-only
```

Успешный итог: `COMPLETE: all 66 processed GEO files match the recorded sizes and SHA-256.`

Для ручной загрузки есть точный список `metadata/geo_download_list.tsv`: относительный путь, размер, SHA-256 и прямая ссылка для каждого файла. Его можно заново получить командой:

```bash
python scripts/download_geo_portable.py --list
```

Не используйте старые `05_download_processed.py` и `07_extra_data.py` как инструкцию переноса: они относятся к первоначальному кластерному процессу и зависят от его подготовительных файлов. Новый скрипт использует готовые проверенные манифесты.

## 4. Итоговая структура

```text
results/
├── non_geo_inputs.zip
├── TRANSFER_README.md
├── data/
│   ├── geo/                         # все 66 обработанных GEO-файлов
│   ├── elife-101578-supp1.xlsx      # и остальные 11 таблиц
│   └── gencode.v19.annotation.gtf.gz
├── scripts/
│   ├── download_geo_portable.py
│   ├── plot_common.py
│   ├── 08_reproduce_tables.py
│   ├── 09_signal_heatmaps.py
│   ├── 10_expression_and_loci.py
│   └── 11_final_audit.py
├── metadata/
│   ├── download_manifest_verified.json
│   ├── extra_manifest.json
│   ├── geo_download_list.tsv
│   ├── non_geo_inputs_manifest.json
│   └── python-packages.txt
├── tables/                         # включая tx2gene_gencode19.tsv.gz
├── figures/
├── logs/
└── lab_journal.ipynb
```

Так восстанавливаются те же исходные данные и уже полученные результаты. Наличие `tables/tx2gene_gencode19.tsv.gz` обязательно: таблица соответствия транскриптов уже входит в передаваемый `results`, скачивать или пересчитывать её заново не требуется. Каталог `data/matrices/` появится при повторном запуске скрипта 09.

## 5. Окружение и повтор построения

Для анализа рекомендуется Linux или WSL с Python 3.12. Python-окружение создаётся заново; интернет понадобится для установки пакетов. Из папки `results`:

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r metadata/python-packages.txt

export MPLCONFIGDIR="$PWD/cache/matplotlib"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
mkdir -p "$MPLCONFIGDIR"

python scripts/08_reproduce_tables.py
python scripts/09_signal_heatmaps.py
python scripts/10_expression_and_loci.py
python scripts/11_final_audit.py
```

Эти команды предназначены для собственной рабочей станции/выделенной вычислительной машины. На другом кластере их необходимо поместить в задание его планировщика и соблюдать местные правила хранения данных. Файлы `.sbatch`, `lustre_env.sh`, `rerun_figures.sh` и скрипты `submit_*`/`collect_*` из истории привязаны к DANA; запускать их без адаптации на другой системе не нужно.

Повторный запуск перезаписывает построенные фигуры, часть таблиц и итоговый аудит. Если нужно сохранить полученный от нас результат как неизменный эталон, сначала сделайте отдельную копию рабочей папки либо сохраните прежние `figures`, `tables` и `metadata`.

## 6. Объём и проверка передачи

- ZIP: 171,6 МБ.
- GEO после загрузки: ровно 7467390777 байт, то есть 7,467 ГБ / 6,955 ГиБ.
- Все исходные материалы после распаковки и загрузки GEO: 7,639 ГБ.
- Пересоздаваемые матрицы: ещё около 1,570 ГБ логического объёма.
- Для окружения, матриц и временных файлов разумно оставить 25–30 ГиБ свободного места. Рекомендация для повторного расчёта — 8 ядер CPU и 32 ГиБ RAM, без GPU; фактический пик памяти исходного запуска не измерен.

Архив собран заданием Slurm 273742 в Lustre и скопирован через scp. На локальном компьютере проверены SHA-256 архива, CRC всех ZIP-записей и размеры/SHA-256 каждого вложенного исходного файла. Эти результаты зафиксированы в `logs/non_geo_local_validation.log`. Саму загрузку всех GEO на локальную машину на этом этапе не выполняли.
