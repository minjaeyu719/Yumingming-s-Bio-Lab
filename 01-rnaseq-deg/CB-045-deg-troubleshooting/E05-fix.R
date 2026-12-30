# CB-045: DESeq2·edgeR·limma 에러 12가지 해결, RNA-seq 차등발현 분석에서 자주 막히는 곳
# Tutorial: https://yumingming.tistory.com/231
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

### [E05-FIX] results() 의 name / contrast 를 올바르게 지정하는 법
### 핵심: 이름을 외우지 말고 resultsNames() 로 확인하거나, 방향을 명시하는 contrast= 를 쓴다.

suppressPackageStartupMessages({
  library(DESeq2)
  library(airway)
})

data(airway)
keep <- rowSums(assay(airway)) > 0
a <- airway[keep, ]
a <- a[head(order(rowSums(assay(a)), decreasing = TRUE), 2000), ]

dds <- DESeqDataSet(a, design = ~ cell + dex)
dds <- DESeq(dds, quiet = TRUE)

## [1] 무조건 여기서 시작한다 — 실제로 만들어진 계수 이름 확인
cat("## [1] resultsNames(dds)\n")
print(resultsNames(dds))
cat("\n## levels(dds$dex)  (첫 번째가 기준(reference))\n")
print(levels(dds$dex))

## [2] 방법 A — resultsNames() 에 있는 이름을 그대로 name= 에 넘긴다
cat("\n## [2] 방법 A: name= 에 실재하는 이름\n")
resA <- results(dds, name = "dex_untrt_vs_trt")
cat("mcols description:", mcols(resA)$description[2], "\n")
print(head(resA[order(resA$padj), c("baseMean", "log2FoldChange", "padj")], 3))

## [3] 방법 B — contrast=c(변수, 분자, 분모): 이름을 몰라도 되고 방향이 명시적이다
cat("\n## [3] 방법 B: contrast=c(\"dex\", \"trt\", \"untrt\")  (trt / untrt)\n")
resB <- results(dds, contrast = c("dex", "trt", "untrt"))
cat("mcols description:", mcols(resB)$description[2], "\n")
print(head(resB[order(resB$padj), c("baseMean", "log2FoldChange", "padj")], 3))

## [4] A 와 B 는 부호만 반대 — 같은 검정이다
cat("\n## [4] name= 결과와 contrast= 결과의 관계\n")
cat("identical p-values      :", identical(resA$pvalue, resB$pvalue), "\n")
cat("LFC 부호만 반대인가     :", all.equal(resA$log2FoldChange, -resB$log2FoldChange), "\n")

## [5] 기준 level 을 바꾸고 싶으면 relevel 후 DESeq() 를 다시 돌린다
cat("\n## [5] relevel(dds$dex, ref = \"untrt\") 후 재적합\n")
dds2 <- dds
dds2$dex <- relevel(dds2$dex, ref = "untrt")
dds2 <- DESeq(dds2, quiet = TRUE)
print(resultsNames(dds2))
resC <- results(dds2, name = "dex_trt_vs_untrt")
cat("mcols description:", mcols(resC)$description[2], "\n")

## [6] 최후의 수단 — 수치 contrast 벡터(resultsNames 순서와 길이가 같아야 한다)
cat("\n## [6] 수치 contrast 벡터\n")
cvec <- c(0, 0, 0, 0, -1)   # Intercept, cell x3, dex_untrt_vs_trt
names(cvec) <- resultsNames(dds)
print(cvec)
resD <- results(dds, contrast = cvec)
cat("방법 B 와 동일한가:", all.equal(resD$log2FoldChange, resB$log2FoldChange), "\n")

cat("\n## 요약: 유의 유전자 수 (padj < 0.05)\n")
cat("resA(name=untrt_vs_trt):", sum(resA$padj < 0.05, na.rm = TRUE), "\n")
cat("resB(contrast trt/untrt):", sum(resB$padj < 0.05, na.rm = TRUE), "\n")
