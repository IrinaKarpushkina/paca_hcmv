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

add('Reading the local instructions and the PDF files',
    'Get-Content connect-dana.sh\npython step00_paper_reproduction/scripts/read_project_pdfs.py',
    'Read the seven PDF rule documents (33 pages), the connection bash script and the complete CBIO7102 syllabus. The raster pages were reviewed visually. Requirements and the decisions taken: cluster_rules_review.md. The journal records the scientific commands and the administrative stages; repeated status checks have been merged. For the short administrative operations the equivalent commands are given, reconstructed from the saved logs rather than a byte-for-byte shell history. The analysis scripts are presented in their final version; changes and failed attempts are noted separately.',
    scripts=['read_project_pdfs.py'],summary='Seven PDF files were converted to images; the syllabus text was saved to metadata/syllabus.txt. The initial attempt at text extraction could not read the rule pages, so visual inspection was used instead. The full original output of the local preparatory stage was not saved.')
add('Checking access, the quota and the Slurm partition','ssh -o BatchMode=yes dana bash -s < step00_paper_reproduction/scripts/01_cluster_preflight.sh',
    'SSH works. The Lustre soft quota is 2000 GiB. The sacctmgr service is unavailable; the check stopped at that point. This did not prevent sbatch submission. No computation was run on the login node.',
    ['01_cluster_preflight.log'],['01_cluster_preflight.sh'])
add('Directories in Lustre only','ssh -o BatchMode=yes dana bash -s < step00_paper_reproduction/scripts/02_cluster_setup.sh',
    'Isolated project directories were created in /l/users/vadim.gvozdev. Neighbouring projects were not modified. HOME was not overridden.',
    ['02_cluster_setup.log'],['02_cluster_setup.sh'])
add('Submitting the installation and the inventory','bash step00_paper_reproduction/scripts/submit_bootstrap.sh',
    'Job 273596 was submitted. All caches, the environment and the temporary files were directed to Lustre.',
    ['03_submit_bootstrap.log'],['submit_bootstrap.sh','lustre_env.sh'])
add('Installing the environment and collecting the sources',submit('03_bootstrap.sbatch'),
    'Job 273596 installed the Python packages and read GEO/eLife. The versions are pinned. The v1 addresses are used for the supplementary XLSX files: v3/v2 return 404. Files 5 and 7 were not retrieved because of timeouts; the peaks/loops that are needed are available in GEO. The installation and download operations were carried out on a compute node.',
    ['bootstrap-273596.log'],['03_bootstrap.sbatch','04_inventory.py'])
add('Monitoring the installation and the dependencies',ssh('squeue -u "$USER"\ntail -n 30 logs/bootstrap-273596.log'),
    'Several checks have been merged. The duration of the installation includes the downloads and the network timeouts. Some of the jobs were waiting on a dependency, which can be seen in the saved queue snapshots.',
    ['04_bootstrap_status.log','05_bootstrap_status.log','08_jobs_status.log','09_inspect_update.log','10_jobs_status.log','11_jobs_status.log','12_jobs_status.log'])
add('Submitting the download of the processed GEO files','bash step00_paper_reproduction/scripts/submit_download.sh',
    'Job 273598 was submitted. 58 individual processed files were selected, with an initial estimate of 5.44 GiB. Complete GEO archives, SRA, FASTQ, BAM and allValidPairs files were not downloaded.',
    ['06_submit_download.log'],['submit_download.sh'])
add('Submitting the reading of the supplementary tables',submit('06_inspect.sbatch'),
    'Job 273601 was submitted in order to inspect the structure of the sheets and the analysis parameters used by the authors.',
    ['07_submit_inspect.log'])
add('Allowing the download to proceed independently once the inventory had started',ssh('scontrol update JobId=273598 Dependency=after:273596\nsqueue -u "$USER"'),
    'The GEO indexes had already been written, so the download was able to start before the attempts to fetch the supplementary XLSX files had finished. Updating the inspection job a second time turned out to be unnecessary: it had already completed.',
    ['13_download_dependency.log','14_inspect_dependency.log'])
add('The actual GEO download',submit('05_download.sbatch'),
    'The processed quant.sf files, BigWig tracks, peaks, differential tables and loops were downloaded on a compute node. The sizes and the SHA-256 checksums were recorded in download_manifest_verified.json.',
    ['download-273598.log'],['05_download.sbatch','05_download_processed.py'])
add('Structure and contents of the tables published by the authors',submit('06_inspect.sbatch'),
    'The sheets of the supplementary files, the statistical parameters and the values behind figures 2–6 were examined. Repeated printouts of the wide tables have been shortened; the complete logs are kept.',
    ['inspect-273601.log','15_inspection_results.log'],['06_inspect.sbatch','06_inspect_tables.py'])
add('Checking the formats and fetching the originals for comparison',
    ssh('tail -n 30 logs/download-273598.log\nzcat data/geo/GSM8056983_RNA_HS68_UI_rep1.hg19_TB40-BAC4.quant.sf.gz | head -n 5'),
    'The quant.sf headers, the peak coordinates, the RNA table and the structure of the loops were checked. The original eLife figures were obtained for visual comparison and are kept separately from the JPEG files produced here. The command shown here stands for the reading stage; the log also contains the status of the download that was running at the time. The originals are not counted as a result of the reproduction.',
    ['16_reference_fetch.log','17_quant_header.log','19_geo_headers.log'])
add('Additional per-replicate signals and GENCODE',submit('07_extra.sbatch'),
    'Job 273605 downloaded eight ATAC BigWig files of the individual replicates and GENCODE v19. 196520 human transcripts were obtained. The annotation matches quant.sf on the full versioned identifiers.',
    ['18_submit_extra.log','extra-273605.log'],['07_extra.sbatch','07_extra_data.py'])
add('Building the panels from the published tables',submit('08_tables.sbatch'),
    'Job 273617 reproduced the ATAC categories, the motifs, the differential expression, the pathways and the published quality control. The DESeq2/DiffBind/HOMER/Enrichr values were not re-estimated. The motif selection rule is stated explicitly. The helper script plot_common.py is also reproduced in full.',
    ['20_submit_tables.log','tables-273617.log'],['08_tables.sbatch','plot_common.py','08_reproduce_tables.py'])
add('Computing the ATAC and multi-omic signal matrices',submit('09_signals.sbatch'),
    'Job 273627 computed 18 matrices covering all of the regions. 8 CPUs and 32 GiB of RAM were requested. There is no random subsampling. The number of missing chromosomes is zero. In this first run the placement of the colour scales still needed correction; the final code is given in the re-plotting stage.',
    ['21_submit_signals.log','signals-273627.log','22_initial_figures.log'],['09_signals.sbatch'])
add('Dependency error of the expression job',
    ssh('sbatch --dependency=afterok:273605 scripts/10_expression.sbatch'),
    'Slurm rejected a dependency on a job that had already finished and had been removed from its active memory. The data and the annotation were checked; the next run was submitted without the obsolete dependency. This is a submission error, not a computational result.',
    ['23_submit_expression.log'])
add('First TPM computation and discovery of the Hippo discrepancy',submit('10_expression.sbatch'),
    'Job 273636 matched all human transcripts without any loss. The check for an exact match of the genes halted the program: the table contains 42 significant genes, the figure 41. The error has not been concealed. In the final code CTGF is moved into a separate table of discrepancies, and the 41 genes of the panel are specified explicitly.',
    ['24_expression_resubmit.log','expression-273636.log','25_expression_status.log'])
add('Correcting the Hippo check and the placement of the colour scales',
    submit('10_expression.sbatch')+'\n'+submit('09_signals.sbatch'),
    'Jobs 273639 and 273640 were submitted. What was corrected is precisely the check on the composition of the panel; the underlying statistics were not changed. For the heatmaps the matrices that had already been computed were reused and space was added for the colour scales.',
    ['26_figures_correction.log','expression-273639.log','signals-273640.log'],['09_signal_heatmaps.py'])
add('Resource usage and copying the results to the local computer',
    ssh('sacct -j 273627 --format=JobID,Elapsed,MaxRSS,AllocCPUS,State\ndu -sh data envs cache figures tables\nlfs quota -u "$USER" /l')+'\n'+
    f'scp dana:{remote}/figures/*.jpg {local}/figures/\nscp -r dana:{remote}/tables/. {local}/tables/',
    'All of the computations finished. sacct is unavailable because of a connection error to the accounting service, so the actual peak RAM is unknown. The logical volume and the Lustre blocks that are allocated differ. The JPEG files and the tables were copied with scp.',
    ['27_resource_audit.log','28_collect_results.log'])
add('Final correction of the genomic tracks',submit('10_expression.sbatch'),
    'Job 273649: the RASSF2 window was widened so that the promoter is shown, and the gene models were clipped to the edges of the window. The TPM values and the final panels 4B, 5C/D, 6E and the RNA quality control were recomputed. The gene models and the order of the genes are specified in the script; the final JPEG files were inspected.',
    ['29_locus_layout_fix.log','expression-273649.log'],['10_expression.sbatch','10_expression_and_loci.py'])
add('Final audit on a compute node',submit('11_audit.sbatch'),
    'Job 273653: 20 out of 20 counts matched and all 12 JPEG files open correctly. The sizes of the data and of the signal matrices and the TEAD1 statistics were recorded. The checksums were prepared. No complete statistical refit of DESeq2/DiffBind is claimed.',
    ['30_submit_audit.log','audit-273653.log'],['11_audit.sbatch','11_final_audit.py'])
add('Transferring the final files with scp',
    f'scp dana:{remote}/figures/*.jpg {local}/figures/\nscp -r dana:{remote}/tables/. {local}/tables/\nscp dana:{remote}/logs/*.log {local}/logs/\nscp dana:{remote}/metadata/final_audit.json dana:{remote}/metadata/outputs_sha256.txt {local}/metadata/\n'+ssh('squeue -u "$USER"'),
    'The final JPEG files, tables, logs and checksums are in the local results folder. No jobs belonging to this work remain in the queue. The detailed correspondence of the panels and the discrepancies are set out in reproduction_notes.md. The work was stopped before any analysis of a new hypothesis.',
    ['31_final_transfer.log'])

if (root/'logs/32_delivery_validation.log').exists():
    add('Assembling and locally validating the delivery package',
        'python step00_paper_reproduction/scripts/prepare_delivery.py\npython step00_paper_reproduction/scripts/build_lab_journal.py\npython step00_paper_reproduction/scripts/validate_delivery.py',
        'The SHA-256 checksums of all 79 transferred files were verified against the manifest from the cluster; the 12 JPEG files, the Python syntax and the structure of the journal were checked. All 42 historical terminal logs are included in the journal. This log covers the validation of the first 22 stages; the current packaging stage was added afterwards. The script rerun_figures.sh is prepared for a future run and is not presented as a command that was executed earlier. Web searches and the visual inspection of images are not terminal commands and have no terminal log.',
        ['32_delivery_validation.log'],['prepare_delivery.py','build_lab_journal.py','validate_delivery.py'])
for extra in ('transfer_journal_steps.json','analysis_journal_steps.json'):
    # stages recorded after the delivery package was assembled: the non-GEO transfer and the
    # step 1 / step 2 analysis runs. They are kept as data so that this script stays the single
    # source of metadata/journal_steps.json.
    path=root/'metadata'/extra
    if path.exists():
        steps.extend(json.loads(path.read_text(encoding='utf-8')))
(root/'metadata'/'journal_steps.json').write_text(json.dumps(steps,ensure_ascii=False,indent=2),encoding='utf-8')
captions={
'figure2AB_accessibility_categories':'2A/B · Chromatin accessibility categories',
'figure2CD_ATAC_heatmaps':'2C/D · ATAC signals of the individual replicates',
'figure3_motif_enrichment':'3 · Motif enrichment',
'figure4A_multiomics_heatmap':'4A · Joint map of the epigenomic signals',
'figure4B_genomic_tracks':'4B · FRMD6 and RASSF2 loci',
'figure5A_gene_expression':'5A · Differential expression',
'figure5B_pathway_enrichment':'5B · Pathway enrichment',
'figure5C_Hippo_expression':'5C · Genes of the Hippo pathway',
'figure5D_TEAD_expression':'5D · Expression of the TEAD family',
'figure6E_GWAS_enrichment':'6E · Enrichment of GWAS associations',
'QC_ATAC_published':'Quality control · ATAC',
'QC_RNA_PCA_and_correlation':'Quality control · RNA'}
cards='\n'.join(f'<section><h2>{html.escape(label)}</h2><a href="figures/{name}.jpg"><img loading="lazy" src="figures/{name}.jpg" alt="{html.escape(label)}"></a></section>' for name,label in captions.items())
page='''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Reproduction · HCMV and TEAD1</title><style>body{margin:0;background:#f4f5f7;color:#202936;font:17px/1.6 system-ui,sans-serif}main{max-width:1200px;margin:auto;padding:36px 24px}h1{font-size:32px;line-height:1.2}h2{font-size:21px}a{color:#245d94}section{background:white;margin:28px 0;padding:24px;border:1px solid #dce0e5;border-radius:10px}img{display:block;width:100%;height:auto}aside{padding:18px 22px;border-left:4px solid #b46c22;background:#fff8ea}p{max-width:1000px}</style><main><p>CBIO7102 · 22 September 2026</p><h1>HCMV and the regulation of TEAD1</h1><p>The main computational panels derived from the published processed data. 12 JPEG files; 20 out of 20 reference counts matched.</p><p><a href="README.md">Description</a> · <a href="reproduction_notes.md">Methods and limitations</a> · <a href="lab_journal.ipynb">Lab journal</a> · <a href="tables/reproduction_checks_final.tsv">Numerical checks</a></p><aside>The TPM values and the signal matrices were recomputed. The DESeq2, DiffBind, HOMER, Enrichr and RELI statistics are taken from the tables published by the authors. The styling and some of the display conventions differ from the original. The discrepancies for Hippo, GWAS and TEAD1 are described in the report.</aside>'''+cards+'</main></html>'
(root/'index.html').write_text(page,encoding='utf-8')
print(f'Delivery index: {len(captions)} figures; journal registry: {len(steps)} stages.')
