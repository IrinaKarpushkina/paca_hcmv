# Восстановление рабочего состояния: ответы на вопросы (24.10.2026)

Ответы на вопросы о `_data_local/`, шаге 8, окружениях и состоянии ветки. Цель — чтобы по этому файлу,
[`SETUP.md`](../SETUP.md) (раздел 5) и содержимому GitHub можно было восстановить репозиторий до того же
состояния. Ветка `vadim/step1-distal-landscape`, коммиты `06e84d0` и `ba282db`.

## 1. Архив `_data_local/` и контрольные суммы

> Можешь выложить `_data_local/` архивом (Drive или DANA)? Или хотя бы прислать контрольные суммы: `cd _data_local && find . -type f | sort | xargs sha256sum > SHA256SUMS`.

* Целиком (≈ 6,2 ГБ) каталог не выкладывался: все тяжёлые файлы публичные и скачиваются заново.
* Контрольные суммы всех 36 файлов посчитаны 24.10.2026 командой
  `cd _data_local && find . -type f | sort | xargs sha256sum > SHA256SUMS`.
  Копия в git: [`docs/data_local/SHA256SUMS`](data_local/SHA256SUMS).
* Малый архив `_data_local/data_local_small.tar.gz` (52 МБ, не в git, передаётся вручную): `cache/`, `elife/`,
  `ext/`, `geo/*.loops.tsv.gz`, `bw/urls.txt`, `bw/dl.sh`, `SHA256SUMS`.

## 2. Откуда `supp5.xlsx`

> Откуда `supp5.xlsx`? В нашем манифесте написано, что supp5 и supp7 в статье не опубликованы. Какая это версия или источник?

| | |
|---|---|
| источник | `https://cdn.elifesciences.org/articles/101578/elife-101578-supp5-v1.xlsx` (официальный CDN eLife, версия v1) |
| проверка | 24.10.2026 скачан с CDN заново — совпадает с локальным побайтно |
| SHA-256 | `bd2b7b7931de78e22bd006de8a3fe2282e1cb01685e0cd08bcb9ba02f79b6949`, 41,6 МБ |
| содержимое | петли H3K27ac HiChIP, FDR < 0,01: README, Uninfected loops, HCMV loops, Loops only in uninfected, Loops only in HCMV |
| используется | `step06_h1_explain/scripts/26_h1_explain.py` |

**Запись в манифесте «supp5 и supp7 не опубликованы» ошибочна.** В логах кластера (`step00_paper_reproduction/logs/bootstrap-273596.log`
и др.) для v3 и v2 — 404, а для v1 — *таймаут чтения*, не 404; скрипт засчитал это как отсутствие файла.
supp7 v1 тоже опубликован: SHA-256 `a7165e64870b8fd61e106f3f8de1c046a9dd69cbd3d1b4a3dd626a041b6e60e5`, 12,8 МБ
(локально не хранится).

## 3. HRT Atlas и refGene

> Откуда `HRT_Atlas_Housekeeping_GenesHuman.csv` и когда ты скачивал его и `refGene.txt.gz`?

| файл | источник | загружен (UTC) |
|---|---|---|
| `ext/HRT_Atlas_Housekeeping_GenesHuman.csv` | `https://housekeeping.unicamp.br/Housekeeping_GenesHuman.csv` (HRT Atlas; при сохранении переименован) | 18.10.2026, 22:33 |
| `bw/refGene.txt.gz` | `https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/refGene.txt.gz` | 17.10.2026, 23:11 |

URL HRT Atlas восстановлен по логам Claude Code в WSL; refGene — из `bw/urls.txt`.

## 4. Джоб 324408 (шаг 8)

> Чем закончилась задача 324408 (шаг 8)? Если досчиталась, пришли, пожалуйста, `viral_fraction.tsv` и логи.

Досчитался: старт 19.10.2026 02:29, `DONE` 12:52 (+04). В stderr только предупреждения bowtie2 о наборе инструкций CPU.
Первая попытка 324407 упала при распаковке micromamba (`tar: Child returned status 2`).

Файлы скопированы с DANA (md5 сверены) в
[`step08_normalisation/results/dana_324408/`](../step08_normalisation/results/dana_324408/):
`viral_fraction.tsv`, `runs.tsv`, `28_viral_load_324408.out/.err`, `28_viral_load_324407.err`, README.
Инструменты: bowtie2 2.5.5, samtools 1.24, fastq-dump 3.4.1; гибридный референс hg19 + HCMV TB40/E (EF999921.1);
первые 20 млн спотов на ран.

| библиотека | вирусные риды | ядерный геном хозяина |
|---|---|---|
| ATAC, mock | 0,06 % | 97 % |
| ATAC, HCMV | **50–52 %** | 46–49 % |
| H3K27ac, mock | 0,05–0,07 % | 99 % |
| H3K27ac, HCMV | **35–36 %** | 63–64 % |

bigWig в GEO нормированы BPM по выравниванию только на hg19, поэтому вирус в знаменатель не входит: заражённые
библиотеки просто несут меньше ридов хозяина (меньшая эффективная глубина). Этап 2b (пересчёт моделей шага 7 на
сигнале, нормированном только на хозяина) не делался.

## 5. Незапушенные изменения и README шага 6

> Есть ли незапушенные изменения после `aa7606c`? Будет ли README шага 6?

* После `aa7606c` всё, что было локально, закоммичено и запушено: `06e84d0` (шаг 10, результаты джоба 324408, SETUP.md раздел 5,
  `docs/data_local/`, `docs/environments/`, README шагов 4–5, backup-слайды, handoff 20.10) и `ba282db` (этот файл). Незапушенных изменений нет.
* README шага 6 пока нет: есть `step06_h1_explain/scripts/26_h1_explain.py` и `results/report.txt`.

## 6. Окружения и HOMER

> Можешь прислать `pip freeze` окружения, где считались шаги 4–9, и версию HOMER?

Подробно — [`docs/environments/README.md`](environments/README.md), там же `pip freeze` и `conda env`.

| где | шаги | ключевые версии |
|---|---|---|
| WSL, `/home/v/miniconda3` (conda base) | 9 (нужен `hic-straw`); скорее всего 4–6 | Python 3.12.2, statsmodels 0.15.0, numpy 2.3.4, pandas 2.3.3, scipy 1.18.1, pyBigWig 0.3.26, hic-straw 1.3.1 |
| WSL, HOMER, ручная установка `configureHomer.pl` в `/mnt/d/acomys/evol` (`homer.v5.1.zip`) | 4–5 (`findMotifs.pl`, известные мотивы) | **HOMER v5.1** |
| VM моста Claude (Ubuntu 22.04) | 7, 10 | Python 3.10.12, numpy 2.2.6, pandas 2.3.3, matplotlib 3.10.9 |
| DANA, micromamba `$ROOT/envs/align` | 8 | bowtie2 2.5.5, samtools 1.24, fastq-dump 3.4.1 |

Не выяснено: в README шага 5 указан Python 3.10; какое из окружений WSL на 3.10 (`grn_env`, `sc_env`,
`scenic_stable`) использовалось, не записано (их `pip freeze` сохранены). `twobitreader` ни в одном окружении не найден.

## 7. Чем качался `_data_local/`

> Чем ты качал `_data_local/`?

Отдельного скрипта-загрузчика нет: `fetch_data_local.sh` не существует ни в одной ветке, ни в WSL, ни на DANA.
SETUP.md до 24.10 описывал только `step00_paper_reproduction/data/` (данные воспроизведения статьи).

| файлы | откуда и чем | дата (UTC) |
|---|---|---|
| `bw/`: 20 bigWig GSE254741, `hg19.2bit`, `refGene.txt.gz` | GEO FTP и UCSC, [`dl.sh`](data_local/dl.sh) (curl с докачкой) по [`urls.txt`](data_local/urls.txt) | 17.10, 22:56–23:11 |
| `elife/supp3.xlsx`, `supp5.xlsx` | CDN eLife, v1 | 17.10, 23:36 |
| `geo/*.KR_normalized.hic` (UI, HCMV) | `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE254nnn/GSE254737/suppl/` | 18.10, 23:11–23:12 |
| `geo/*.loops.tsv.gz` | GSE254737 (FitHiChIP), скопированы из прогона воспроизведения | 22.09 |
| `ext/HRT_Atlas_Housekeeping_GenesHuman.csv` | housekeeping.unicamp.br | 18.10, 22:33 |
| `cache/` | не загрузка: создаётся скриптами 25 (`element_motifs`, `profiles`) и 26 (`gene_features`, `gene_loops`) | — |

## Как восстановить `_data_local/`

```bash
mkdir -p _data_local/bw _data_local/elife _data_local/geo _data_local/ext
cp docs/data_local/urls.txt docs/data_local/dl.sh _data_local/bw/
cd _data_local/bw && until bash dl.sh | tee /dev/stderr | grep -q ALL_DONE; do :; done; cd ../..
curl -o _data_local/elife/supp3.xlsx https://cdn.elifesciences.org/articles/101578/elife-101578-supp3-v1.xlsx
curl -o _data_local/elife/supp5.xlsx https://cdn.elifesciences.org/articles/101578/elife-101578-supp5-v1.xlsx
for c in UI HCMV; do
  curl -o _data_local/geo/GSE254737_H3K27ac_HiChIP_HS68_${c}_pooled.hg19.KR_normalized.hic \
    https://ftp.ncbi.nlm.nih.gov/geo/series/GSE254nnn/GSE254737/suppl/GSE254737_H3K27ac_HiChIP_HS68_${c}_pooled.hg19.KR_normalized.hic
  curl -o _data_local/geo/GSE254737_H3K27ac_HiChIP_HS68_${c}_pooled.hg19.loops.tsv.gz \
    https://ftp.ncbi.nlm.nih.gov/geo/series/GSE254nnn/GSE254737/suppl/GSE254737_H3K27ac_HiChIP_HS68_${c}_pooled.hg19.loops.tsv.gz
done
curl -o _data_local/ext/HRT_Atlas_Housekeeping_GenesHuman.csv https://housekeeping.unicamp.br/Housekeeping_GenesHuman.csv
# cache/: пересоздать скриптами 25 и 26 или взять из data_local_small.tar.gz
cd _data_local && sha256sum -c ../docs/data_local/SHA256SUMS
```

Внешние файлы со временем могут обновиться (HRT Atlas, refGene) — тогда `sha256sum -c` покажет расхождение,
и стоит взять копию из малого архива или сверить версию. Файлы `cache/` совпадут по SHA-256, только если
пересоздавать их тем же окружением.
