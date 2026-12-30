# CB-045: DESeq2·edgeR·limma 에러 12가지 해결, RNA-seq 차등발현 분석에서 자주 막히는 곳
# Tutorial: https://yumingming.tistory.com/231
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

## E12 (fix) — filterByExpr() 로 저발현 유전자를 먼저 걷어낸다.
## 같은 스크립트 안에서 필터 전/후를 모두 돌려 숫자를 나란히 찍는다.

suppressPackageStartupMessages({
  library(airway)
  library(edgeR)
  library(limma)
  library(DESeq2)
})

data(airway)
counts_all <- assay(airway)
group  <- relevel(colData(airway)$dex, ref = "untrt")
design <- model.matrix(~ group)
watch  <- c("ENSG00000152583", "ENSG00000134686", "ENSG00000179094")

## --- 핵심 한 줄: 모형 행렬을 알려주고 그룹 최소 크기만큼 발현되는 유전자만 남긴다 ---
dge_all <- DGEList(counts = counts_all, group = group)
keep    <- filterByExpr(dge_all, design)
counts_flt <- counts_all[keep, ]

cat("=== filterByExpr ===\n")
cat("before:", nrow(counts_all), "genes | after:", nrow(counts_flt), "genes | removed:",
    nrow(counts_all) - nrow(counts_flt),
    sprintf("(%.1f%%)\n\n", 100 * (1 - nrow(counts_flt) / nrow(counts_all))))

run_all <- function(cnt, label) {
  dge   <- calcNormFactors(DGEList(counts = cnt, group = group))
  dge   <- estimateDisp(dge, design)
  qlfit <- glmQLFit(dge, design)
  qlf   <- glmQLFTest(qlfit, coef = 2)
  e     <- topTags(qlf, n = Inf, sort.by = "none")$table

  v  <- voom(dge, design, plot = FALSE, save.plot = TRUE)
  vt <- topTable(eBayes(lmFit(v, design)), coef = 2, number = Inf, sort.by = "none")

  dds <- DESeqDataSetFromMatrix(cnt, colData(airway), ~ dex)
  dds$dex <- relevel(dds$dex, ref = "untrt")
  res <- results(DESeq(dds, quiet = TRUE), alpha = 0.05)

  list(label = label,
       n = nrow(cnt),
       disp = dge$common.dispersion,
       dfprior = qlfit$df.prior,
       edgeR_p = min(e$PValue),
       edgeR_F = max(e$F),
       voom_drop = v$voom.line$y[1] - v$voom.line$y[length(v$voom.line$y)],
       voom_wmin = min(v$weights),
       voom_uniq = length(unique(signif(vt$P.Value, 12))),
       voom_tie  = max(table(round(vt$adj.P.Val, 4))),
       edgeR = setNames(e$FDR, rownames(e)),
       voom  = setNames(vt$adj.P.Val, rownames(vt)),
       deseq = setNames(res$padj, rownames(res)),
       ndeseq = sum(!is.na(res$padj)))
}

A <- run_all(counts_all, "unfiltered")
B <- run_all(counts_flt, "filtered  ")

line <- function(name, fa, fb) cat(sprintf("%-26s %18s %18s\n", name, fa, fb))
n_de <- function(p, a = 0.05) sum(p < a, na.rm = TRUE)

cat("=== 필터 전 / 후 비교 ===\n")
line("metric", "unfiltered", "filtered")
line("genes in matrix",        A$n, B$n)
line("edgeR common dispersion", round(A$disp, 5), round(B$disp, 5))
line("edgeR QL df.prior",       round(A$dfprior, 4), round(B$dfprior, 4))
line("voom trend y drop",       round(A$voom_drop, 4), round(B$voom_drop, 4))
line("voom min weight",         round(A$voom_wmin, 4), round(B$voom_wmin, 4))
line("voom unique raw p",       A$voom_uniq, B$voom_uniq)
line("voom largest padj tie",   A$voom_tie, B$voom_tie)
cat("\n")
line("edgeR  DE  FDR<0.05",     n_de(A$edgeR), n_de(B$edgeR))
line("edgeR  DE  FDR<0.01",     n_de(A$edgeR, .01), n_de(B$edgeR, .01))
line("edgeR  top gene raw p",   format(A$edgeR_p, digits = 4), format(B$edgeR_p, digits = 4))
line("edgeR  top gene F",       round(A$edgeR_F, 2), round(B$edgeR_F, 2))
line("edgeR  min FDR",          format(min(A$edgeR, na.rm = TRUE), digits = 4),
                                format(min(B$edgeR, na.rm = TRUE), digits = 4))
cat("\n")
line("voom   DE  FDR<0.05",     n_de(A$voom), n_de(B$voom))
line("voom   DE  FDR<0.01",     n_de(A$voom, .01), n_de(B$voom, .01))
line("voom   min adj.P",        format(min(A$voom, na.rm = TRUE), digits = 4),
                                format(min(B$voom, na.rm = TRUE), digits = 4))
cat("\n")
line("DESeq2 genes with padj",  A$ndeseq, B$ndeseq)
line("DESeq2 DE  FDR<0.05",     n_de(A$deseq), n_de(B$deseq))
line("DESeq2 DE  FDR<0.01",     n_de(A$deseq, .01), n_de(B$deseq, .01))

cat("\n=== watch gene padj (unfiltered -> filtered) ===\n")
for (g in watch)
  cat(sprintf("%-16s edgeR %9.3e -> %9.3e | voom %9.3e -> %9.3e | DESeq2 %9.3e -> %9.3e\n",
              g, A$edgeR[g], B$edgeR[g], A$voom[g], B$voom[g], A$deseq[g], B$deseq[g]))

cat("\n=== padj 분포 (quantile 0/25/50/75/100) ===\n")
qs <- function(p) paste(sprintf("%.4f", quantile(p, c(0,.25,.5,.75,1), na.rm = TRUE)), collapse = " | ")
cat("edgeR  unfiltered:", qs(A$edgeR), "\n")
cat("edgeR  filtered  :", qs(B$edgeR), "\n")
cat("voom   unfiltered:", qs(A$voom),  "\n")
cat("voom   filtered  :", qs(B$voom),  "\n")
cat("DESeq2 unfiltered:", qs(A$deseq), "\n")
cat("DESeq2 filtered  :", qs(B$deseq), "\n")
