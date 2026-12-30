# CB-045: DESeq2·edgeR·limma 에러 12가지 해결, RNA-seq 차등발현 분석에서 자주 막히는 곳
# Tutorial: https://yumingming.tistory.com/231
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

# E07-fix.R -- relevel()로 기준군(reference level)을 명시한다
suppressPackageStartupMessages({
  library(DESeq2)
  library(airway)
  library(SummarizedExperiment)
})

data(airway)

dds <- DESeqDataSet(airway, design = ~ cell + dex)
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]

# 핵심 한 줄: 대조군을 명시적으로 첫 번째 level로 보낸다
dds$dex <- relevel(dds$dex, ref = "untrt")
# 동일 효과: dds$dex <- factor(dds$dex, levels = c("untrt","trt"))

cat("== relevel 후 ==\n")
cat("levels(dds$dex):", levels(dds$dex), "\n")
cat("기준군:", levels(dds$dex)[1], "\n\n")

dds <- DESeq(dds, quiet = TRUE)

cat("== resultsNames(dds) ==\n")
print(resultsNames(dds))
cat("\n")

res <- results(dds)

cat("== results() 헤더 (mcols 설명줄) ==\n")
cat(mcols(res)$description[2], "\n\n")

genes <- c(CRISPLD2 = "ENSG00000103196",
           DUSP1    = "ENSG00000120129",
           KLF15    = "ENSG00000163884",
           PER1     = "ENSG00000179094")

cat("== 대표 유전자 log2FC (부호 정상) ==\n")
out <- data.frame(
  gene   = names(genes),
  log2FC = round(res[genes, "log2FoldChange"], 3),
  padj   = signif(res[genes, "padj"], 3),
  row.names = NULL
)
print(out)

cat("\n== 위/아래 조절 유전자 개수 (padj < 0.05) ==\n")
sig <- res[!is.na(res$padj) & res$padj < 0.05, ]
cat("up  (log2FC > 0):", sum(sig$log2FoldChange > 0), "\n")
cat("down(log2FC < 0):", sum(sig$log2FoldChange < 0), "\n\n")

# relevel을 못 쓰는 상황(이미 돌린 dds 재사용)이면 contrast로 방향을 지정한다
res2 <- results(dds, contrast = c("dex", "trt", "untrt"))
cat("== contrast = c(\"dex\",\"trt\",\"untrt\") 로 지정한 경우 ==\n")
cat(mcols(res2)$description[2], "\n")
cat("CRISPLD2 log2FC:", round(res2["ENSG00000103196", "log2FoldChange"], 3), "\n")
cat("relevel 결과와 동일한가:",
    all.equal(res$log2FoldChange, res2$log2FoldChange), "\n")
