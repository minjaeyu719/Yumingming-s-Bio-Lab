# CB-045: DESeq2·edgeR·limma 에러 12가지 해결, RNA-seq 차등발현 분석에서 자주 막히는 곳
# Tutorial: https://yumingming.tistory.com/231
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

# E07-bad.R -- reference level을 안 정하면 log2FC 부호가 뒤집힌다
# 의도: "dex 처리군(trt) vs 대조군(untrt)" 을 보고 싶다.
# 실제: airway의 dex는 levels = c("trt","untrt") 라서 trt가 기준(reference)이 된다.
suppressPackageStartupMessages({
  library(DESeq2)
  library(airway)
  library(SummarizedExperiment)
})

data(airway)

cat("== dex factor 상태 ==\n")
cat("levels(airway$dex):", levels(airway$dex), "\n")
cat("첫 번째 level(= 기준군):", levels(airway$dex)[1], "\n\n")

dds <- DESeqDataSet(airway, design = ~ cell + dex)
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]
cat("필터 후 유전자 수:", nrow(dds), "\n\n")

# relevel 없이 그대로 실행
dds <- DESeq(dds, quiet = TRUE)

cat("== resultsNames(dds) ==\n")
print(resultsNames(dds))
cat("\n")

res <- results(dds)

cat("== results() 헤더 (mcols 설명줄) ==\n")
cat(mcols(res)$description[2], "\n\n")

# CRISPLD2 는 dexamethasone 처리 시 '증가'하는 대표 유전자 (Himes et al. 2014)
genes <- c(CRISPLD2 = "ENSG00000103196",
           DUSP1    = "ENSG00000120129",
           KLF15    = "ENSG00000163884",
           PER1     = "ENSG00000179094")

cat("== 대표 유전자 log2FC (부호 주의) ==\n")
out <- data.frame(
  gene    = names(genes),
  log2FC  = round(res[genes, "log2FoldChange"], 3),
  padj    = signif(res[genes, "padj"], 3),
  row.names = NULL
)
print(out)

cat("\n== 위/아래 조절 유전자 개수 (padj < 0.05) ==\n")
sig <- res[!is.na(res$padj) & res$padj < 0.05, ]
cat("up  (log2FC > 0):", sum(sig$log2FoldChange > 0), "\n")
cat("down(log2FC < 0):", sum(sig$log2FoldChange < 0), "\n")
