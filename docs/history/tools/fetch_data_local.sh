#!/usr/bin/env bash
# Восстанавливает _data_local/ для шагов 4–9 (скрипты запускаются из корня репозитория).
# Составлено 23.10.2026 по путям в скриптах шагов 5–9 и results/metadata/geo_urls.json.
# Запуск из корня репозитория:  bash fetch_data_local.sh   (повторный запуск докачивает)
# Не проверено запуском. В конце пишет _data_local/SHA256SUMS — сверить с файлами Вадима.
set -uo pipefail
R=_data_local; mkdir -p $R/bw $R/geo $R/elife $R/ext $R/cache
GSM=https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8056nnn
get() { [ -s "$2" ] && [ ! -f "$2.part" ] && { echo "ok   $2"; return; }
        echo "get  $2"; touch "$2.part"
        curl -fL --retry 5 -C - -o "$2" "$1" && rm -f "$2.part" || echo "FAIL $1"; }

# 1. 12 BigWig по репликам: ATAC, H3K27ac, TEAD1 (HS68, GSE254741), ~3–4 ГБ
for x in 75_ATAC_HS68_UI_rep1 76_ATAC_HS68_UI_rep2 77_ATAC_HS68_HCMV_rep1 78_ATAC_HS68_HCMV_rep2 \
         87_H3K27ac_ChIP_HS68_UI_rep1 88_H3K27ac_ChIP_HS68_UI_rep2 89_H3K27ac_ChIP_HS68_HCMV_rep1 90_H3K27ac_ChIP_HS68_HCMV_rep2 \
         95_TEAD1_ChIP_HS68_UI_rep1 96_TEAD1_ChIP_HS68_UI_rep2 97_TEAD1_ChIP_HS68_HCMV_rep1 98_TEAD1_ChIP_HS68_HCMV_rep2; do
  f=GSM80569${x}.hg19.bw; get "$GSM/${f%%_*}/suppl/$f" "$R/bw/$f"; done
# 2. 8 BigWig RNA (по цепям)
for x in 83_RNA_HS68_UI_rep1 84_RNA_HS68_UI_rep2 85_RNA_HS68_HCMV_rep1 86_RNA_HS68_HCMV_rep2; do
  for s in forward reverse; do f=GSM80569${x}.hg19.${s}_strand.bw; get "$GSM/${f%%_*}/suppl/$f" "$R/bw/$f"; done; done
# 3. Геном и аннотация UCSC (refGene обновляется — версия Вадима может отличаться)
get https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.2bit       $R/bw/hg19.2bit
get https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/refGene.txt.gz $R/bw/refGene.txt.gz
# 4. Пулированные .hic HiChIP (шаг 9), ~1,6 + 1,2 ГБ — имя файла взято из 29_paradox.py
for c in UI HCMV; do f=GSE254737_H3K27ac_HiChIP_HS68_${c}_pooled.hg19.KR_normalized.hic
  get https://ftp.ncbi.nlm.nih.gov/geo/series/GSE254nnn/GSE254737/suppl/$f $R/geo/$f; done
# 5. Таблицы eLife (шаг 6 читает supp5: листы 'HCMV loops - FDR < 0.01', 'Uninfected loops - FDR < 0.01')
for n in 3 5; do for v in 1 2 3; do
  curl -fsL -o $R/elife/supp$n.xlsx https://cdn.elifesciences.org/articles/101578/elife-101578-supp$n-v$v.xlsx && { echo "ok   supp$n v$v"; break; }; done; done
# 6. Вручную: _data_local/ext/HRT_Atlas_Housekeeping_GenesHuman.csv (шаг 8; источник — уточнить у Вадима)
# 7. _data_local/cache/ не качается: element_motifs.tsv.gz создаёт `python3 vadim_step5_ebox_program/scripts/25_ebox_program.py motifs`
( cd $R && find . -type f ! -name SHA256SUMS ! -name '*.part' | sort | xargs sha256sum > SHA256SUMS ); echo "готово: $R/SHA256SUMS"
