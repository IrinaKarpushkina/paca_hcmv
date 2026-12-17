#!/usr/bin/env Rscript
# Step 21 — formal differential expression in NHDF (GSE284780 TT-seq / GSE284781 total RNA),
# cross-study consistency with HS68 48 h (Sayeed et al., eLife 101578, supp11), fgsea,
# and limma-voom fraction × infection interaction.
#
# Inputs : step03_nhdf_external/results/step20_nhdf_qc/{counts_TT,counts_total}.tsv.gz, sample_sheet.tsv
#          step00_paper_reproduction/data/geo/elife-101578-supp11-v1.xlsx, elife-101578-supp13-v1.xlsx
# Outputs: step03_nhdf_external/results/step21_nhdf_de/
#
# Design decisions (see docs/HCMV-external-data-audit.md):
#  * host genes only (ENSG); HCMV features ('gene-*') excluded before size factors;
#  * siControl libraries only; studies are analysed separately, never pooled;
#  * DESeq2 per fraction × time: 96 h ~ rep + sicontrol + cond, 72 h ~ sicontrol + cond;
#  * DEG criterion mirrors HS68 supp11: lfcThreshold = 1, padj < 0.01; also reported padj < 0.05 (no threshold);
#  * apeglm-shrunk LFC for comparisons/plots; Wald statistic (no threshold) for fgsea ranks;
#  * HS68 rank statistic = log2FoldChange / lfcSE (its 'stat' column comes from the lfcThreshold test
#    and is 0 for |LFC| < 1, unusable for ranking);
#  * limma-voom interaction: biosample as fixed block + fraction + fraction:infection,
#    TMM factors computed within each fraction, voomWithQualityWeights; robustness check with
#    duplicateCorrelation (biosample as random block). The interaction is the difference of
#    relative responses of 1-h labelled vs total RNA, not RNA stability or absolute synthesis rate.

suppressPackageStartupMessages({
  library(DESeq2); library(limma); library(edgeR); library(apeglm)
  library(fgsea); library(msigdbr); library(readxl); library(data.table); library(ggplot2)
})
set.seed(20261018)

# Run from the repository root. The eLife tables are read from the step 0 download folder.
P   <- Sys.getenv("HCMV_REPO", ".")
IN  <- file.path(P, "step03_nhdf_external", "results", "step20_nhdf_qc")
OUT <- file.path(P, "step03_nhdf_external", "results", "step21_nhdf_de")
GEO <- Sys.getenv("HCMV_PAPER_GEO", file.path(P, "step00_paper_reproduction", "data", "geo"))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
LOGF <- file.path(OUT, "report.txt")
cat("", file = LOGF)
say <- function(...) { s <- paste0(...); cat(s, "\n"); cat(s, "\n", file = LOGF, append = TRUE) }
say_tab <- function(x) { s <- capture.output(print(x, row.names = FALSE)); for (l in s) say(l) }

say("step21 NHDF DE — ", format(Sys.time()), " | DESeq2 ", as.character(packageVersion("DESeq2")),
    " | limma ", as.character(packageVersion("limma")), " | fgsea ", as.character(packageVersion("fgsea")))

# ------------------------------------------------------------------ inputs
ss <- fread(file.path(IN, "sample_sheet.tsv"))
read_counts <- function(fr) {
  d <- fread(file.path(IN, sprintf("counts_%s.tsv.gz", fr)))
  setnames(d, 1, "gene_id")
  d
}
cTT <- read_counts("TT"); cTO <- read_counts("total")
stopifnot(identical(cTT$gene_id, cTO$gene_id))
ann <- data.table(gene_id = cTT$gene_id, symbol = cTT$symbol)
ann[, key := sub("\\.\\d+$", "", gene_id)]
C <- as.matrix(cbind(cTT[, -(1:2)], cTO[, -(1:2)])); rownames(C) <- ann$gene_id
host <- grepl("^ENSG", rownames(C))
say("features: ", nrow(C), "; host ENSG: ", sum(host), "; HCMV excluded: ", sum(!host))
C <- C[host, ss$sample]; ann <- ann[host]
storage.mode(C) <- "integer"

ss[, cond := factor(cond, levels = c("mock", "infected"))]
ss[, sicontrol := factor(sicontrol)]
ss[, rep := factor(rep)]
ss[, biosample := factor(pair_id)]

# ------------------------------------------------------------------ HS68 reference (supp11)
f11 <- file.path(GEO, "elife-101578-supp11-v1.xlsx")
hs <- rbindlist(lapply(c("DEG", "Insignificant", "Low Count"), function(sh)
  as.data.table(read_excel(f11, sheet = sh))), fill = TRUE)
hs[, key := sub("\\.\\d+$", "", Geneid)]
hs <- hs[!duplicated(key)]
hs[, rank_stat := log2FoldChange / lfcSE]
hs[, dir := fifelse(classification == "DEG", fifelse(log2FoldChange > 0, "up", "down"), "ns")]
say("HS68 supp11: ", nrow(hs), " genes; ", paste(names(table(hs$classification)), table(hs$classification), collapse = ", "))

# ------------------------------------------------------------------ DESeq2 per fraction × time
de <- list(); dds_list <- list()
for (fr in c("total", "TT")) for (tt in c(72, 96)) {
  nm <- sprintf("%s_%dh", fr, tt)
  s  <- ss[fraction == fr & time == tt]
  cts <- C[, s$sample]
  cd  <- as.data.frame(s[, .(sample, cond, sicontrol, rep)]); rownames(cd) <- cd$sample
  des <- if (tt == 96) ~ rep + sicontrol + cond else ~ sicontrol + cond
  mm  <- model.matrix(des, cd)
  stopifnot(qr(mm)$rank == ncol(mm))
  keep <- rowSums(cts >= 10) >= min(table(s$cond))
  dds <- DESeqDataSetFromMatrix(cts[keep, ], cd, des)
  dds <- DESeq(dds, quiet = TRUE)
  coef <- "cond_infected_vs_mock"
  r0 <- results(dds, name = coef, alpha = 0.05)
  r1 <- results(dds, name = coef, lfcThreshold = 1, alpha = 0.01)
  sh <- lfcShrink(dds, coef = coef, type = "apeglm", quiet = TRUE)
  out <- data.table(gene_id = rownames(r0), baseMean = r0$baseMean,
                    log2FC = r0$log2FoldChange, lfcSE = r0$lfcSE, stat = r0$stat,
                    pvalue = r0$pvalue, padj = r0$padj,
                    padj_lfc1 = r1$padj, lfc_shrunk = sh$log2FoldChange)
  out <- merge(ann, out, by = "gene_id")
  out[, dir := fifelse(!is.na(padj_lfc1) & padj_lfc1 < 0.01, fifelse(log2FC > 0, "up", "down"), "ns")]
  fwrite(out[order(pvalue)], file.path(OUT, sprintf("deseq2_%s.tsv.gz", nm)), sep = "\t")
  de[[nm]] <- out; dds_list[[nm]] <- dds
  say(sprintf("DESeq2 %-9s n=%d libs, design %s, genes tested %d, size factors %s",
              nm, ncol(dds), deparse(des), nrow(dds),
              paste(sprintf("%.2f", sizeFactors(dds)), collapse = "/")))
  say(sprintf("   padj<0.05: %d (up %d, down %d) | HS68-like (|LFC|>1 test, padj<0.01): up %d, down %d",
              sum(out$padj < 0.05, na.rm = TRUE), sum(out$padj < 0.05 & out$log2FC > 0, na.rm = TRUE),
              sum(out$padj < 0.05 & out$log2FC < 0, na.rm = TRUE), sum(out$dir == "up"), sum(out$dir == "down")))
}

# ------------------------------------------------------------------ cross-study consistency
cons <- rbindlist(lapply(names(de), function(nm) {
  d <- merge(de[[nm]][!is.na(padj), .(key, lfc_shrunk, log2FC, stat, dir_n = dir)],
             hs[classification %in% c("DEG", "Insignificant"), .(key, hs_lfc = log2FoldChange, dir_h = dir)],
             by = "key")
  ov <- function(a) {          # Fisher test: HS68 DEG in direction a vs NHDF DEG in direction a
    x <- d$dir_h == a; y <- d$dir_n == a
    ft <- fisher.test(table(factor(x, c(TRUE, FALSE)), factor(y, c(TRUE, FALSE))))
    c(both = sum(x & y), hs = sum(x), nh = sum(y), OR = unname(ft$estimate), p = ft$p.value)
  }
  dn <- ov("down"); up <- ov("up")
  degh <- d$dir_h != "ns"
  data.table(nhdf = nm, n_shared = nrow(d),
             spearman_shrunk = cor(d$lfc_shrunk, d$hs_lfc, method = "spearman"),
             spearman_mle = cor(d$log2FC, d$hs_lfc, method = "spearman"),
             n_on_from_zero = sum(d$hs_lfc > 2 & abs(d$lfc_shrunk) < 0.3 & d$log2FC > 5),
             n_HS68_DEG = sum(degh),
             sign_agree_HS68_DEG = mean(sign(d$lfc_shrunk[degh]) == sign(d$hs_lfc[degh])),
             down_both = dn["both"], down_HS68 = dn["hs"], down_NHDF = dn["nh"], down_OR = dn["OR"], down_p = dn["p"],
             up_both = up["both"], up_HS68 = up["hs"], up_NHDF = up["nh"], up_OR = up["OR"], up_p = up["p"],
             discordant = sum((d$dir_h == "up" & d$dir_n == "down") | (d$dir_h == "down" & d$dir_n == "up")))
}))
fwrite(cons, file.path(OUT, "consistency_vs_HS68.tsv"), sep = "\t")
say("\nConsistency with HS68 48 h (background: genes tested in both; HS68 DEG = supp11 'DEG'):")
say_tab(cons[, .(nhdf, n_shared, rho = round(spearman_shrunk, 3), rho_mle = round(spearman_mle, 3), n_HS68_DEG,
                 sign_agree = round(sign_agree_HS68_DEG, 3),
                 down = sprintf("%d/%d/%d OR=%.1f", down_both, down_HS68, down_NHDF, down_OR),
                 up = sprintf("%d/%d/%d OR=%.1f", up_both, up_HS68, up_NHDF, up_OR), discordant)])
say("  (down/up columns: shared DEG / HS68 DEG / NHDF DEG, Fisher odds ratio)")
say("  n_on_from_zero (genes induced from ~0 counts, MLE LFC > 5 but apeglm-shrunk |LFC| < 0.3): ",
    paste(cons$nhdf, cons$n_on_from_zero, collapse = ", "))

# ------------------------------------------------------------------ fgsea
H  <- as.data.table(msigdbr(species = "Homo sapiens", collection = "H"))
C6 <- as.data.table(msigdbr(species = "Homo sapiens", collection = "C6"))
pw <- split(H$ensembl_gene, H$gs_name)
pw[["CORDENONSI_YAP_CONSERVED_SIGNATURE"]] <- C6[gs_name == "CORDENONSI_YAP_CONSERVED_SIGNATURE", ensembl_gene]
hip <- as.data.table(read_excel(file.path(GEO, "elife-101578-supp13-v1.xlsx"), sheet = "hippo_pathway_genes"))
pw[["KEGG_HIPPO_SAYEED_SUPP13"]] <- sub("\\.\\d+$", "", hip$Geneid)
pw <- lapply(pw, unique)
say("\nfgsea: ", length(pw), " gene sets (50 Hallmark + Cordenonsi YAP + KEGG Hippo from supp13)")

ranks <- c(list(HS68_48h = setNames(hs[classification %in% c("DEG", "Insignificant") & is.finite(rank_stat), rank_stat],
                                     hs[classification %in% c("DEG", "Insignificant") & is.finite(rank_stat), key])),
           lapply(de, function(d) { d <- d[!is.na(stat) & !duplicated(key)]; setNames(d$stat, d$key) }))
gs <- rbindlist(lapply(names(ranks), function(nm) {
  r <- ranks[[nm]]; r <- r[!duplicated(names(r))]
  f <- fgsea(pw, r, minSize = 15, maxSize = 500, eps = 0)
  data.table(dataset = nm, pathway = f$pathway, NES = f$NES, padj = f$padj, size = f$size)
}))
fwrite(gs, file.path(OUT, "fgsea_all.tsv"), sep = "\t")
nes <- dcast(gs, pathway ~ dataset, value.var = "NES")
pad <- dcast(gs, pathway ~ dataset, value.var = "padj")
fwrite(nes, file.path(OUT, "fgsea_NES_wide.tsv"), sep = "\t")
cols <- c("HS68_48h", "total_72h", "total_96h", "TT_72h", "TT_96h")
sig_h <- pad[HS68_48h < 0.05, pathway]
nm2 <- merge(nes, pad, by = "pathway", suffixes = c("", ".padj"))
nes_cor <- sapply(cols[-1], function(cc) cor(nes$HS68_48h, nes[[cc]], use = "complete.obs"))
say("NES correlation with HS68 across ", nrow(nes), " sets: ", paste(names(nes_cor), round(nes_cor, 2), collapse = ", "))
agree <- sapply(cols[-1], function(cc) {
  x <- nm2[pathway %in% sig_h]; mean(sign(x[[cc]]) == sign(x$HS68_48h) & x[[paste0(cc, ".padj")]] < 0.05)
})
say("HS68-significant sets (padj<0.05): ", length(sig_h), "; same sign & padj<0.05 in NHDF: ",
    paste(names(agree), round(agree, 2), collapse = ", "))
key_sets <- c("CORDENONSI_YAP_CONSERVED_SIGNATURE", "KEGG_HIPPO_SAYEED_SUPP13", "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
              "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_E2F_TARGETS")
say("Key sets (NES, padj):")
for (k in key_sets) if (k %in% nm2$pathway) {
  x <- nm2[pathway == k]
  say(sprintf("  %-44s %s", k, paste(sprintf("%s %.2f (%.1e)", cols, unlist(x[, ..cols]),
                                                unlist(x[, paste0(cols, ".padj"), with = FALSE])), collapse = " | ")))
}

# ------------------------------------------------------------------ limma-voom: fraction × infection
lv <- list()
for (tt in c(96, 72)) {
  s <- ss[time == tt]
  s[, biosample := droplevels(biosample)]
  s[, rep := droplevels(rep)]
  cts <- C[, s$sample]
  y <- DGEList(cts)
  grp <- interaction(s$fraction, s$cond)
  keep <- filterByExpr(y, group = grp)
  y <- y[keep, , keep.lib.sizes = FALSE]
  nf <- numeric(ncol(y)); names(nf) <- colnames(y)
  for (fr in c("TT", "total")) {             # TMM within fraction
    idx <- s$fraction == fr
    nf[idx] <- calcNormFactors(y[, idx])$samples$norm.factors
  }
  y$samples$norm.factors <- nf
  s[, fracTT := as.integer(fraction == "TT")]
  s[, TTxInf := fracTT * as.integer(cond == "infected")]
  X <- model.matrix(~ biosample + fracTT + TTxInf, data = s)
  stopifnot(qr(X)$rank == ncol(X))
  v <- voomWithQualityWeights(y, X, plot = FALSE)
  fit <- eBayes(lmFit(v, X), robust = TRUE)
  tab <- as.data.table(topTable(fit, coef = "TTxInf", number = Inf, sort.by = "none"), keep.rownames = "gene_id")
  # robustness: biosample as random block
  X2 <- model.matrix(as.formula(if (tt == 96) "~ rep + sicontrol + fraction * cond" else "~ sicontrol + fraction * cond"), data = s)
  v2 <- voomWithQualityWeights(y, X2, plot = FALSE)
  dc <- duplicateCorrelation(v2, X2, block = s$biosample)
  fit2 <- eBayes(lmFit(v2, X2, block = s$biosample, correlation = dc$consensus.correlation), robust = TRUE)
  icoef <- grep("fraction.*:cond", colnames(X2), value = TRUE)
  t2 <- as.data.table(topTable(fit2, coef = icoef, number = Inf, sort.by = "none"), keep.rownames = "gene_id")
  sgn <- if (grepl("fractiontotal", icoef)) -1 else 1     # make it TT − total
  tab <- merge(ann[, .(gene_id, key, symbol)], tab, by = "gene_id")
  tab[t2, on = "gene_id", `:=`(logFC_dupcor = sgn * i.logFC, adjP_dupcor = i.adj.P.Val)]
  # cross-check against DESeq2 difference of per-fraction LFCs
  dd <- merge(de[[sprintf("TT_%dh", tt)]][, .(gene_id, lTT = log2FC)], de[[sprintf("total_%dh", tt)]][, .(gene_id, lTO = log2FC)], by = "gene_id")
  tab[dd, on = "gene_id", D_deseq2 := i.lTT - i.lTO]
  setnames(tab, c("logFC", "adj.P.Val"), c("D_TT_minus_total", "adjP"))
  fwrite(tab[order(P.Value)], file.path(OUT, sprintf("limma_fraction_x_infection_%dh.tsv.gz", tt)), sep = "\t")
  lv[[as.character(tt)]] <- tab
  say(sprintf("\nlimma-voom %d h: libs %d, genes %d, residual df %d, dupCor consensus %.2f",
              tt, ncol(y), nrow(y), fit$df.residual[1], dc$consensus.correlation))
  say(sprintf("   interaction adjP<0.05: %d (TT>total %d, TT<total %d); dupCor model: %d; Spearman(D_limma, D_dupcor)=%.2f, (D_limma, D_DESeq2)=%.2f",
              sum(tab$adjP < 0.05), sum(tab$adjP < 0.05 & tab$D_TT_minus_total > 0), sum(tab$adjP < 0.05 & tab$D_TT_minus_total < 0),
              sum(tab$adjP_dupcor < 0.05), cor(tab$D_TT_minus_total, tab$logFC_dupcor, method = "spearman"),
              cor(tab$D_TT_minus_total, tab$D_deseq2, method = "spearman", use = "complete.obs")))
  say("   sample quality weights: ", paste(sprintf("%s=%.2f", sub("^(TT|total)_", "\\1:", colnames(v)), v$targets$sample.weights), collapse = " "))
}

# ------------------------------------------------------------------ TEAD/YAP targets snapshot
tg <- c("TEAD1", "CTGF", "CYR61", "ANKRD1", "AMOTL2", "AXL", "SERPINE1", "CAV1", "MYLK", "DCN")
snap <- hs[gene_name %in% tg, .(key, symbol = gene_name, HS68 = round(log2FoldChange, 2), HS68_class = classification)]
for (nm in names(de)) snap[de[[nm]], on = "key", (nm) := paste0(round(i.lfc_shrunk, 2), fifelse(i.padj < 0.05, "*", ""))]
snap[lv[["96"]], on = "key", D_96h := paste0(round(i.D_TT_minus_total, 2), fifelse(i.adjP < 0.05, "*", ""))]
fwrite(snap, file.path(OUT, "tead_targets_snapshot.tsv"), sep = "\t")
say("\nTEAD/YAP targets (shrunk LFC; * padj<0.05; D = TT − total interaction at 96 h):")
say_tab(snap[order(HS68), -"key"])

# ------------------------------------------------------------------ figures
theme_set(theme_bw(base_size = 10))
# 1. consistency scatter, total 96 h and TT 96 h
pd <- rbindlist(lapply(c("total_96h", "TT_96h", "total_72h", "TT_72h"), function(nm)
  merge(de[[nm]][!is.na(padj), .(key, nhdf = lfc_shrunk)],
        hs[classification %in% c("DEG", "Insignificant"), .(key, hs = log2FoldChange, cls = classification)], by = "key")[, panel := nm]))
pd[, panel := factor(panel, c("total_72h", "total_96h", "TT_72h", "TT_96h"))]
lab <- cons[, .(panel = factor(nhdf, levels(pd$panel)),
                txt = sprintf("rho = %.2f\nsign agree (HS68 DEG) = %.0f%%", spearman_shrunk, 100 * sign_agree_HS68_DEG))]
g <- ggplot(pd, aes(hs, nhdf)) +
  geom_point(data = pd[cls != "DEG"], colour = "grey70", size = 0.3, alpha = 0.4) +
  geom_point(data = pd[cls == "DEG"], colour = "#C0392B", size = 0.4, alpha = 0.5) +
  geom_hline(yintercept = 0, linewidth = 0.2) + geom_vline(xintercept = 0, linewidth = 0.2) +
  geom_text(data = lab, aes(x = -Inf, y = Inf, label = txt), hjust = -0.05, vjust = 1.2, size = 2.8) +
  facet_wrap(~ panel, nrow = 1) +
  labs(x = "HS68 48 h log2FC (supp11; red = HS68 DEG)", y = "NHDF log2FC (DESeq2, apeglm)")
ggsave(file.path(OUT, "fig_consistency_HS68_vs_NHDF.png"), g, width = 12, height = 3.6, dpi = 220)

# 2. NES heatmap: sets significant in HS68 or key sets
show <- union(sig_h, intersect(key_sets, nes$pathway))
hm <- melt(nm2[pathway %in% show, c("pathway", cols), with = FALSE], id.vars = "pathway", variable.name = "dataset", value.name = "NES")
pm <- melt(nm2[pathway %in% show, c("pathway", paste0(cols, ".padj")), with = FALSE], id.vars = "pathway", variable.name = "dataset", value.name = "padj")
pm[, dataset := sub("\\.padj$", "", dataset)]
hm[pm, on = .(pathway, dataset), padj := i.padj]
ord <- nm2[pathway %in% show][order(HS68_48h), pathway]
hm[, pathway := factor(sub("^HALLMARK_", "", pathway), sub("^HALLMARK_", "", ord))]
hm[, dataset := factor(dataset, cols)]
g2 <- ggplot(hm, aes(dataset, pathway, fill = NES)) + geom_tile(colour = "white") +
  geom_text(aes(label = ifelse(padj < 0.05, "*", "")), size = 3.5) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) +
  labs(x = NULL, y = NULL, title = "fgsea NES (* padj < 0.05)") + theme(axis.text.y = element_text(size = 7))
ggsave(file.path(OUT, "fig_fgsea_NES.png"), g2, width = 6.2, height = max(4, 0.17 * length(show) + 1.2), dpi = 220)

# 3. TT vs total at 96 h, coloured by interaction
t96 <- merge(de[["total_96h"]][, .(gene_id, total = lfc_shrunk)], de[["TT_96h"]][, .(gene_id, TT = lfc_shrunk)], by = "gene_id")
t96[lv[["96"]], on = "gene_id", sig := fifelse(i.adjP < 0.05, fifelse(i.D_TT_minus_total > 0, "TT > total", "TT < total"), "n.s.")]
t96[is.na(sig), sig := "not tested"]
g3 <- ggplot(t96[order(sig != "n.s.")], aes(total, TT, colour = sig)) + geom_point(size = 0.4, alpha = 0.5) +
  geom_abline(linewidth = 0.2) + scale_colour_manual(values = c("n.s." = "grey70", "not tested" = "grey90", "TT > total" = "#B2182B", "TT < total" = "#2166AC")) +
  labs(x = "total RNA log2FC inf/mock (96 h)", y = "TT-seq log2FC inf/mock (96 h)", colour = "limma interaction\nadjP < 0.05")
ggsave(file.path(OUT, "fig_TT_vs_total_96h.png"), g3, width = 5.6, height = 4.4, dpi = 220)

# 4. VST PCA per fraction (QC as in the plan)
pdf_list <- list()
for (fr in c("total", "TT")) {
  s <- ss[fraction == fr]
  cd <- as.data.frame(s[, .(sample, cond, time = factor(time), rep, sicontrol)]); rownames(cd) <- cd$sample
  d0 <- DESeqDataSetFromMatrix(C[rowSums(C[, s$sample] >= 10) >= 2, s$sample], cd, ~ 1)
  vs <- vst(d0, blind = TRUE)
  pcd <- plotPCA(vs, intgroup = c("cond", "time", "rep"), returnData = TRUE, ntop = 2000)
  pv <- round(100 * attr(pcd, "percentVar"))
  pdf_list[[fr]] <- data.table(pcd)[, `:=`(fraction = fr, xl = pv[1], yl = pv[2])]
}
pp <- rbindlist(pdf_list)
pp[, panel := sprintf("%s  (PC1 %d%%, PC2 %d%%)", fraction, xl, yl)]
g4 <- ggplot(pp, aes(PC1, PC2, colour = cond, shape = time)) + geom_point(size = 2.6) +
  facet_wrap(~ panel, scales = "free") + scale_colour_manual(values = c(mock = "#4C78A8", infected = "#E45756")) +
  labs(title = "NHDF siControl: VST PCA (top 2000 genes)")
ggsave(file.path(OUT, "fig_vst_pca.png"), g4, width = 9, height = 3.8, dpi = 220)

writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
say("\ndone -> ", OUT)
