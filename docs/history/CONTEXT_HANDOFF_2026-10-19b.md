# Handoff — 19 октября 2026, ночь (после шага 7)

> Дополняет `CONTEXT_HANDOFF_2026-10-19.md` (проект, данные, шаги 1–6, сроки — там). Здесь только новое.
> Среда этой сессии — Claude Code в WSL пользователя: `ssh dana` работает (ключ `~/.ssh/id_ed25519_dana`, хост в `~/.ssh/config`).
> Считать **не в облаке**: локально (WSL) или на DANA. DANA: `/l/users/vadim.gvozdev/molecularka_reproduction_20260922`, только Slurm, раздел `cscc-cpu-p`, `noclobber` (логи через `>|`).

## Шаг 7 — готов: механизм эффекта H1 (`vadim_step7_h1_mechanism/`, сводка `docs/step27_h1_mechanism_ru.md`)

**Ответ:** падение гена определяется **размером дистального входа**, а не его составом.
- Доля TEAD1 во входе: +0,028 [−0,057; +0,112] (н. з.). log(1+n элементов): **−0,225 [−0,268; −0,183]** (−0,035 log2 на элемент). TEAD1- и не-TEAD1-вход стоят одинаково (lA_T −0,060, lA_N −0,047).
- `smallTEAD1_manyAlt` просто имеет больше элементов (медиана 4 против 2) → «альтернативный ландшафт» не резерв, а обязательство.
- Доза-эффект по децилям контакта: +0,08 → −0,90; доля падающих 0,45 → 0,82; крайние децили −0,98 log2. Линейно по числу элементов, без насыщения.
- Индукция не придавлена (у индуцируемых генов β ≈ 0) → теряется заранее собранный энхансерный драйв, а не общий потолок транскрипции.
- Не объясняется: потерей активности своих элементов (обратный знак), мотивами/GC, промотором (эффект во всех квартилях CpG), архитектурой, удержанием петель, соседством/доменом, классом EMT, нормировкой RNA (ранговый исход тот же).
- Модулирует: штраф больше при большей потере активности элементов (+0,288) и у AT-богатых наборов (+1,069).
- NHDF: TT 72 ч −0,193, TT 96 ч −0,159, total −0,144/−0,127; в TT больше, чем в total → на уровне синтеза.
- **Механизм-формулировка:** инфекция почти равномерно снижает продуктивность дистальных элементов (H3K27ac падает везде, доступность и петли в основном сохранены); каждый вход превращается в убыток, убытки складываются; первыми отказывают слабые AT-богатые элементы — картина конкуренции за ограниченный пул коактиваторов.
- **Не доказано:** физическая причина (отвод p300/BRD4/Pol II в репликационные компартменты vs хроматин) и реальность глобального падения H3K27ac → шаг 8.

Скрипт `scripts/27_h1_mechanism.py` (стадии `core|dose|neigh|nhdf|why|final`), чистый numpy (в старой VM не было scipy/statsmodels). Рисунок `results/fig_step27_landscape_liability.png`.

## Шаг 8 — НЕ запущен: вариант 3 «артефакт нормировки» (`vadim_step8_normalisation/`)

`scripts/28_viral_load.sbatch`: гибридный индекс hg19 + HCMV TB40/E-BAC4 (EF999921.1, bowtie2), 8 библиотек ATAC/H3K27ac HS68 (UI/HCMV × 2 реплики) из SRA, q30, доля вирусных ридов, bigWig `hostnorm` (1e6/хозяйские риды) и `allnorm` (CPM). 16 CPU, 64 ГБ, ≤24 ч. Окружение conda создаётся в `$ROOT/envs/align`.

**Первые действия в новой сессии:**
1. `ssh dana 'hostname; sinfo -s -p cscc-cpu-p'` — проверить доступ; проверить, что `module load miniconda3` (или иной conda) есть, и QOS `cscc-cpu-qos` валиден (если нет — убрать строку `--qos`).
2. Получить SRR на DANA: `pip install --user pysradb; for g in GSM8056975 GSM8056976 GSM8056977 GSM8056978 GSM8056987 GSM8056988 GSM8056989 GSM8056990; do pysradb gsm-to-srr $g; done` — порядок = порядок строк `runs.tsv` в sbatch (ATAC UI r1,r2, ATAC HCMV r1,r2, K27 UI r1,r2, K27 HCMV r1,r2). Подставить вместо `SRRxxxxxxx`. Если библиотеки single-end — поправить bowtie2 (`-U`).
3. `rsync -av --exclude _data_local --exclude .git /mnt/d/paca_studying_hcmv/ dana:/l/users/vadim.gvozdev/molecularka_reproduction_20260922/repo/` → `sbatch` из `repo/`, следить `squeue -u vadim.gvozdev`.
4. **Этап 2 (локально, после джоба):** забрать `qc/viral_fraction.tsv` и `bw/*.hostnorm.bw`; пересчитать dAct на 44 012 элементах по host-нормировке, сравнить с allnorm; сигнал на промоторах housekeeping-генов; повторить ключевые модели шага 7. Решение: малая доля вирусных ридов или падение H3K27ac сохраняется при host-нормировке → вариант 3 отпадает; иначе глобальный сдвиг технический (относительные выводы шага 7 показать отдельно).

## Незакоммичено

Шаги 4–7, `docs/step27_h1_mechanism_ru.md`, `vadim_step8_normalisation/`, `connect-dana.sh`, правки README и презентации. Шаг 6 и 7 в корневой README ещё не внесены.

```bash
cd /mnt/d/paca_studying_hcmv
git add README.md vadim_midterm_presentation vadim_step4_nontead1_elements vadim_step5_ebox_program \
        vadim_step6_h1_explain vadim_step7_h1_mechanism vadim_step8_normalisation docs/step27_h1_mechanism_ru.md \
        connect-dana.sh CONTEXT_HANDOFF_2026-10-19.md CONTEXT_HANDOFF_2026-10-19b.md
git commit -m "Steps 4-7 and step 8 job: non-TEAD1 elements, E-box programme, H1 = landscape liability, normalisation audit"
git push origin vadim/step1-distal-landscape
```

## Сроки
Доклад 21/23 октября (уточнить), отчёт к сб 24 октября (≤1500 слов, ≤5 рисунков). Рисунок шага 7 — кандидат на слайд «Result 1» вместо старого `old_s6B`.
