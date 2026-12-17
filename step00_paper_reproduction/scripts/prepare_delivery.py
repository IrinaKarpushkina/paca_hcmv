"""Assemble the journal index and local HTML gallery from completed work."""
from pathlib import Path
import json, html

root=Path(__file__).resolve().parents[1]
remote='/l/users/vadim.gvozdev/molecularka_reproduction_20260922'
local='/mnt/c/Users/User/Desktop/molecularka/results'
steps=[]
def add(title,command,conclusion,logs=(),scripts=(),summary=None):
    d=dict(title=title,command=command,conclusion=conclusion,logs=['logs/'+x for x in logs],scripts=['scripts/'+x for x in scripts])
    if summary:d['summary']=summary
    steps.append(d)
def ssh(command):return 'ssh -o BatchMode=yes dana '+repr('cd '+remote+' && '+command)
def submit(script):return ssh('sbatch scripts/'+script)

add('Чтение локальных инструкций и PDF',
    'Get-Content connect-dana.sh\npython step00_paper_reproduction/scripts/read_project_pdfs.py',
    'Прочитаны семь PDF правил (33 страницы), баш-скрипт подключения и полный силлабус CBIO7102. Растровые страницы просмотрены визуально. Требования и принятые решения: cluster_rules_review.md. Журнал отражает научные команды и административные этапы; многократные проверки состояния объединены. Для кратких административных операций приведены эквивалентные команды, восстановленные по сохранённым логам, а не побайтовая история оболочки. Скрипты анализа представлены в итоговой версии; изменения и неудачные попытки отмечены отдельно.',
    scripts=['read_project_pdfs.py'],summary='Семь PDF преобразованы в изображения; текст силлабуса сохранён в metadata/syllabus.txt. Первичная попытка текстового чтения не позволяла прочитать страницы правил, поэтому использован визуальный просмотр. Полный исходный вывод подготовительного локального этапа не сохранялся.')
add('Проверка доступа, квоты и раздела Slurm','ssh -o BatchMode=yes dana bash -s < step00_paper_reproduction/scripts/01_cluster_preflight.sh',
    'SSH работает. Мягкая квота Lustre — 2000 ГиБ. Служба sacctmgr недоступна; проверка прервалась на этом месте. Это не помешало отправке sbatch. Вычисления на узле входа не выполнялись.',
    ['01_cluster_preflight.log'],['01_cluster_preflight.sh'])
add('Каталоги только в Lustre','ssh -o BatchMode=yes dana bash -s < step00_paper_reproduction/scripts/02_cluster_setup.sh',
    'Созданы изолированные каталоги проекта в /l/users/vadim.gvozdev. Соседние проекты не изменялись. HOME не переопределялся.',
    ['02_cluster_setup.log'],['02_cluster_setup.sh'])
add('Отправка установки и инвентаризации','bash step00_paper_reproduction/scripts/submit_bootstrap.sh',
    'Отправлено задание 273596. Все кеши, окружение и временные файлы направлены в Lustre.',
    ['03_submit_bootstrap.log'],['submit_bootstrap.sh','lustre_env.sh'])
add('Установка окружения и сбор источников',submit('03_bootstrap.sbatch'),
    'Задание 273596 установило Python-пакеты и прочитало GEO/eLife. Версии зафиксированы. У дополнительных XLSX используются адреса v1: v3/v2 возвращают 404. Файлы 5 и 7 не получены из-за тайм-аутов; необходимые пики/петли доступны в GEO. Параметры установки и загрузки выполнены на вычислительном узле.',
    ['bootstrap-273596.log'],['03_bootstrap.sbatch','04_inventory.py'])
add('Наблюдение за установкой и зависимостями',ssh('squeue -u "$USER"\ntail -n 30 logs/bootstrap-273596.log'),
    'Несколько проверок объединены. Длительность установки включает загрузки и сетевые тайм-ауты. Часть заданий ожидала зависимость, что видно в сохранённых снимках очереди.',
    ['04_bootstrap_status.log','05_bootstrap_status.log','08_jobs_status.log','09_inspect_update.log','10_jobs_status.log','11_jobs_status.log','12_jobs_status.log'])
add('Отправка загрузки обработанных GEO','bash step00_paper_reproduction/scripts/submit_download.sh',
    'Отправлено задание 273598. Выбраны 58 отдельных обработанных файлов, первоначальная оценка 5,44 ГиБ. Архивы GEO целиком, SRA, FASTQ, BAM и allValidPairs не скачивались.',
    ['06_submit_download.log'],['submit_download.sh'])
add('Отправка чтения дополнительных таблиц',submit('06_inspect.sbatch'),
    'Отправлено задание 273601 для просмотра структуры листов и авторских параметров анализа.',
    ['07_submit_inspect.log'])
add('Разрешение независимой загрузки после старта инвентаризации',ssh('scontrol update JobId=273598 Dependency=after:273596\nsqueue -u "$USER"'),
    'Индексы GEO уже были записаны, поэтому загрузка смогла стартовать до окончания попыток скачать дополнительные XLSX. Повторное обновление задания просмотра оказалось ненужным: оно уже завершилось.',
    ['13_download_dependency.log','14_inspect_dependency.log'])
add('Фактическая загрузка GEO',submit('05_download.sbatch'),
    'Обработанные quant.sf, BigWig, пики, дифференциальные таблицы и петли скачаны на вычислительном узле. Размеры и SHA-256 записаны в download_manifest_verified.json.',
    ['download-273598.log'],['05_download.sbatch','05_download_processed.py'])
add('Структура и содержимое авторских таблиц',submit('06_inspect.sbatch'),
    'Изучены листы дополнительных файлов, статистические параметры и значения для рисунков 2–6. Повторные распечатки широких таблиц сокращены; полные журналы сохранены.',
    ['inspect-273601.log','15_inspection_results.log'],['06_inspect.sbatch','06_inspect_tables.py'])
add('Проверка форматов и получение оригиналов для сопоставления',
    ssh('tail -n 30 logs/download-273598.log\nzcat data/geo/GSM8056983_RNA_HS68_UI_rep1.hg19_TB40-BAC4.quant.sf.gz | head -n 5'),
    'Проверены заголовки quant.sf, координаты пиков, таблица RNA и структура петель. Оригинальные рисунки eLife получены для визуального сравнения и находятся отдельно от созданных JPEG. Команда здесь представляет этап чтения; лог также содержит состояние текущей загрузки. Оригиналы не считаются результатом воспроизведения.',
    ['16_reference_fetch.log','17_quant_header.log','19_geo_headers.log'])
add('Дополнительные сигналы повторов и GENCODE',submit('07_extra.sbatch'),
    'Задание 273605 скачало восемь ATAC BigWig отдельных повторов и GENCODE v19. Получено 196520 человеческих транскриптов. Аннотация соответствует quant.sf по полным идентификаторам с версиями.',
    ['18_submit_extra.log','extra-273605.log'],['07_extra.sbatch','07_extra_data.py'])
add('Построение панелей по опубликованным таблицам',submit('08_tables.sbatch'),
    'Задание 273617 воспроизвело категории ATAC, мотивы, дифференциальную экспрессию, пути и опубликованный контроль качества. Значения DESeq2/DiffBind/HOMER/Enrichr не переоценивались. Правило выбора мотивов явно задано. Вспомогательный plot_common.py также приведён полностью.',
    ['20_submit_tables.log','tables-273617.log'],['08_tables.sbatch','plot_common.py','08_reproduce_tables.py'])
add('Расчёт матриц ATAC и многомодальных сигналов',submit('09_signals.sbatch'),
    'Задание 273627 рассчитало 18 матриц для всех участков. Запрошены 8 CPU и 32 ГиБ RAM. Случайной подвыборки нет. Число отсутствующих хромосом равно нулю. В этом первом запуске расположение шкал ещё требовало правки; итоговый код приведён в этапе повторного построения.',
    ['21_submit_signals.log','signals-273627.log','22_initial_figures.log'],['09_signals.sbatch'])
add('Ошибка зависимости задания экспрессии',
    ssh('sbatch --dependency=afterok:273605 scripts/10_expression.sbatch'),
    'Slurm отклонил зависимость от уже завершённого и удалённого из активной памяти задания. Данные и аннотация проверены; следующий запуск отправлен без устаревшей зависимости. Это ошибка отправки, а не вычислительный результат.',
    ['23_submit_expression.log'])
add('Первый расчёт TPM и обнаружение расхождения Hippo',submit('10_expression.sbatch'),
    'Задание 273636 сопоставило все человеческие транскрипты без потерь. Проверка полного совпадения генов остановила программу: таблица содержит 42 значимых гена, рисунок — 41. Ошибка не скрыта. В итоговом коде CTGF вынесен в отдельную таблицу расхождений, а 41 ген панели задан явно.',
    ['24_expression_resubmit.log','expression-273636.log','25_expression_status.log'])
add('Исправление проверки Hippo и расположения шкал',
    submit('10_expression.sbatch')+'\n'+submit('09_signals.sbatch'),
    'Отправлены задания 273639 и 273640. Исправлена именно проверка состава панели; исходная статистика не изменялась. Для тепловых карт повторно использованы уже рассчитанные матрицы и добавлено пространство под шкалы.',
    ['26_figures_correction.log','expression-273639.log','signals-273640.log'],['09_signal_heatmaps.py'])
add('Ресурсы и копирование результатов на компьютер',
    ssh('sacct -j 273627 --format=JobID,Elapsed,MaxRSS,AllocCPUS,State\ndu -sh data envs cache figures tables\nlfs quota -u "$USER" /l')+'\n'+
    f'scp dana:{remote}/figures/*.jpg {local}/figures/\nscp -r dana:{remote}/tables/. {local}/tables/',
    'Все вычисления завершились. sacct недоступен из-за ошибки подключения к службе учёта, поэтому фактический пик RAM неизвестен. Различаются логический объём и выделенные блоки Lustre. JPEG и таблицы скопированы через scp.',
    ['27_resource_audit.log','28_collect_results.log'])
add('Окончательная правка геномных треков',submit('10_expression.sbatch'),
    'Задание 273649: расширено окно RASSF2 для показа промотора, ограничены модели генов краями окна. Пересчитаны TPM и окончательные панели 4B, 5C/D, 6E, контроль RNA. Генные модели и порядок генов заданы в скрипте; итоговые JPEG просмотрены.',
    ['29_locus_layout_fix.log','expression-273649.log'],['10_expression.sbatch','10_expression_and_loci.py'])
add('Заключительный аудит на вычислительном узле',submit('11_audit.sbatch'),
    'Задание 273653: 20 из 20 подсчётов совпали, 12 JPEG корректно открываются. Зафиксированы размеры данных, сигнальных матриц и статистика TEAD1. Подготовлены контрольные суммы. Полный статистический повтор DESeq2/DiffBind не заявляется.',
    ['30_submit_audit.log','audit-273653.log'],['11_audit.sbatch','11_final_audit.py'])
add('Передача окончательных файлов через scp',
    f'scp dana:{remote}/figures/*.jpg {local}/figures/\nscp -r dana:{remote}/tables/. {local}/tables/\nscp dana:{remote}/logs/*.log {local}/logs/\nscp dana:{remote}/metadata/final_audit.json dana:{remote}/metadata/outputs_sha256.txt {local}/metadata/\n'+ssh('squeue -u "$USER"'),
    'Окончательные JPEG, таблицы, журналы и контрольные суммы находятся в локальной папке results. В очереди не осталось заданий этой работы. Подробное соответствие панелей и расхождения изложены в reproduction_notes.md. Работа остановлена до анализа новой гипотезы.',
    ['31_final_transfer.log'])

if (root/'logs/32_delivery_validation.log').exists():
    add('Сборка и локальная проверка комплекта',
        'python step00_paper_reproduction/scripts/prepare_delivery.py\npython step00_paper_reproduction/scripts/build_lab_journal.py\npython step00_paper_reproduction/scripts/validate_delivery.py',
        'Сверены SHA-256 всех 79 переданных файлов из кластерного манифеста; проверены 12 JPEG, синтаксис Python и структура журнала. Все 42 исторических терминальных лога включены в журнал. Этот лог относится к проверке первых 22 этапов; затем добавлен текущий этап оформления. Скрипт rerun_figures.sh подготовлен для будущего запуска и не выдаётся за ранее выполненную команду. Веб-поиск и визуальный просмотр изображений не являются терминальными командами и не имеют терминального лога.',
        ['32_delivery_validation.log'],['prepare_delivery.py','build_lab_journal.py','validate_delivery.py'])
transfer_steps=root/'metadata'/'transfer_journal_steps.json'
if transfer_steps.exists():
    steps.extend(json.loads(transfer_steps.read_text(encoding='utf-8')))
(root/'metadata'/'journal_steps.json').write_text(json.dumps(steps,ensure_ascii=False,indent=2),encoding='utf-8')
captions={
'figure2AB_accessibility_categories':'2A/B · Категории доступности хроматина',
'figure2CD_ATAC_heatmaps':'2C/D · Сигналы ATAC отдельных повторов',
'figure3_motif_enrichment':'3 · Обогащение мотивов',
'figure4A_multiomics_heatmap':'4A · Совместная карта эпигеномных сигналов',
'figure4B_genomic_tracks':'4B · Локусы FRMD6 и RASSF2',
'figure5A_gene_expression':'5A · Дифференциальная экспрессия',
'figure5B_pathway_enrichment':'5B · Обогащение сигнальных путей',
'figure5C_Hippo_expression':'5C · Гены пути Hippo',
'figure5D_TEAD_expression':'5D · Экспрессия семейства TEAD',
'figure6E_GWAS_enrichment':'6E · Обогащение ассоциаций GWAS',
'QC_ATAC_published':'Контроль качества · ATAC',
'QC_RNA_PCA_and_correlation':'Контроль качества · RNA'}
cards='\n'.join(f'<section><h2>{html.escape(label)}</h2><a href="figures/{name}.jpg"><img loading="lazy" src="figures/{name}.jpg" alt="{html.escape(label)}"></a></section>' for name,label in captions.items())
page='''<!doctype html><html lang="ru"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Воспроизведение · HCMV и TEAD1</title><style>body{margin:0;background:#f4f5f7;color:#202936;font:17px/1.6 system-ui,sans-serif}main{max-width:1200px;margin:auto;padding:36px 24px}h1{font-size:32px;line-height:1.2}h2{font-size:21px}a{color:#245d94}section{background:white;margin:28px 0;padding:24px;border:1px solid #dce0e5;border-radius:10px}img{display:block;width:100%;height:auto}aside{padding:18px 22px;border-left:4px solid #b46c22;background:#fff8ea}p{max-width:1000px}</style><main><p>CBIO7102 · 22 сентября 2026</p><h1>HCMV и регуляция TEAD1</h1><p>Основные вычислительные панели из опубликованных обработанных данных. 12 JPEG; 20 из 20 контрольных подсчётов совпали.</p><p><a href="README.md">Описание</a> · <a href="reproduction_notes.md">Методы и ограничения</a> · <a href="lab_journal.ipynb">Лабораторный журнал</a> · <a href="tables/reproduction_checks_final.tsv">Численные проверки</a></p><aside>TPM и матрицы сигналов пересчитаны. Статистики DESeq2, DiffBind, HOMER, Enrichr и RELI взяты из авторских таблиц. Оформление и отдельные правила отображения отличаются от оригинала. Разночтения Hippo, GWAS и TEAD1 описаны в отчёте.</aside>'''+cards+'</main></html>'
(root/'index.html').write_text(page,encoding='utf-8')
print(f'Delivery index: {len(captions)} figures; journal registry: {len(steps)} stages.')
