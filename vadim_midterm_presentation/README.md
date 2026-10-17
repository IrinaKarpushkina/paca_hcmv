# Промежуточная презентация: разметка и рисунки

Доклад 3–5 минут, вт 20 или чт 22 октября 2026. Требования курса: фон и мотивация, вопрос, данные и их первичная проверка, анализы, предварительные результаты, следующие шаги. План — 8 слайдов, примерно 4,5 минуты; на слайде не больше одной панели.

Рисунки в `figures/`:
- `old_*` — одиночные панели, вырезанные из рисунков шагов 1–2 (старая техническая презентация; аннотации не включены);
- `new_*` — перерисовано крупным шрифтом из шагов 21–22 (`vadim_step3_nhdf_external/`);
- `backup_*` — для вопросов.

## Основные слайды

| № | Слайд | Рисунок | Содержание | Кто, время |
|---|---|---|---|---|
| 1 | Pre-existing regulatory landscape and loss of TEAD1-dependent expression in HCMV-infected fibroblasts | — | Авторы. В старом титуле опечатка «TEAD2» | 5 с |
| 2 | Background & research question | — | HCMV снижает связывание TEAD1, доступность и экспрессию мишеней Hippo–YAP–TEAD (Sayeed 2024). У генов есть и элементы без TEAD1. Вопрос Q4; H1 — компенсация | Ирина, 35 с |
| 3 | Data & initial inspection | `new_nhdf_pca_total.png` | HS68 GSE254741 (48 ч; RNA, ATAC, ChIP TEAD1/H3K27ac, HiChIP); воспроизведение 20/20. NHDF GSE284780/1: 12 пар TT/total; 24/24 файла; HCMV 31–64 % ридов против ≤0,3 %; PC1 = инфекция, 75 % | Ирина, 45 с |
| 4 | Approach | `old_s4D_tead1_share.png` | Элемент ATAC ∩ H3K27ac → петля HiChIP → ген (44 012 элементов, 36 514 связей, 6 264 гена); доля TEAD1-входа (медиана 0,81); OLS ΔRNA ~ ΔTEAD1 × вход без TEAD1; DESeq2, fgsea, limma (фракция × инфекция); перенос групп | Вадим, 35 с |
| 5 | Result 1: no buffering — the opposite (HS68) | `old_s6B_dRNA_vs_TEAD1_loss.png` | Взаимодействие +0,043, p = 0,004; малый терциль −0,29 (−0,26 с поправкой на класс); нужен HiChIP (окно ±100 кб: p = 0,6); контроль 731 ген не падает; элементы без TEAD1 сами теряют активность | Вадим, 55 с |
| 6 | Result 2: infection response reproduces in NHDF | `new_consistency_HS68_vs_NHDF_total96.png` | ρ 0,70–0,77 (total), 0,54–0,57 (TT); 90–98 % DEG в ту же сторону; YAP NES ≈ −2,4 во всех наборах; TEAD1, CTGF, CYR61 падают и в TT | Ирина, 35 с |
| 7 | Result 3: the landscape effect transfers to NHDF | `new_h2_transfer_forest.png` | Группы зафиксированы в HS68 до просмотра NHDF. HS68 −0,27; NHDF total −0,16 → −0,24; в 72 ч TT = total (эффект в синтезе); к 96 ч TT − total +0,11 (накопление). Положительный контроль ≈ −1 | Вадим, 45 с |
| 8 | Next steps & caveats | — | Почему падают элементы без TEAD1: ΔATAC/ΔH3K27ac, мотивы, контакт с участками потери TEAD1. Ограничения: хроматин NHDF не измерен; TT − total ≠ стабильность; 72 ч — 2 пары | оба, 25 с |

## Запасные слайды

| Вопрос | Рисунок |
|---|---|
| Ковариаты модели | `old_s6A_model_coefficients.png` |
| Неоднородность по терцилям | `old_s7_strata_full.png` |
| Функциональный класс | `old_s11_enrichment.png` |
| Контроль без TEAD1 | `old_s6D_control_noTEAD1.png` |
| TT против total по всему геному | `backup_TT_vs_total_96h.png` |
| Все наборы fgsea | `backup_fgsea_NES_full.png` |
| QC библиотек NHDF | `backup_nhdf_library_qc.png` |
| Отбор элементов | `old_s4A_element_funnel.png` |
