# CB-045: DESeq2·edgeR·limma 에러 12가지 해결, RNA-seq 차등발현 분석에서 자주 막히는 곳
# Tutorial: https://yumingming.tistory.com/231
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

# E03 해결: 어떤 열이 선형종속인지 먼저 진단하고, 교란된 항을 design에서 뺀다
suppressPackageStartupMessages({
  library(DESeq2)
  library(airway)
})

data(airway)
airway$dex <- relevel(airway$dex, "untrt")
airway$batch <- factor(ifelse(airway$dex == "trt", "B1", "B2"))

keep <- rowSums(assay(airway)) > 0
sub <- airway[which(keep)[1:2000], ]

# [1] 진단: 모델 행렬의 rank와 열 개수를 직접 비교한다
mm <- model.matrix(~ batch + dex, data = as.data.frame(colData(sub)))
cat("열 개수:", ncol(mm), " / rank:", qr(mm)$rank, "\n")
cat("full rank 여부:", qr(mm)$rank == ncol(mm), "\n")

# [2] 교차표로 교란 확인 — 0이 대각선으로 몰리면 두 변수는 같은 정보다
cat("\n-- batch x dex 교차표 --\n")
print(table(batch = sub$batch, dex = sub$dex))

# [3] 해결: batch와 dex는 분리 불가능하므로 batch를 뺀다
dds <- DESeqDataSet(sub, design = ~ dex)
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, contrast = c("dex", "trt", "untrt"))
cat("\n-- design = ~ dex 결과 --\n")
print(head(res[order(res$padj), c("baseMean", "log2FoldChange", "padj")], 3))

# [4] 참고: 교란이 아니라 '짝지어진' 변수라면 그대로 보정할 수 있다
mm2 <- model.matrix(~ cell + dex, data = as.data.frame(colData(sub)))
cat("\n~ cell + dex 의 rank:", qr(mm2)$rank, "/ 열 개수:", ncol(mm2), "\n")
dds2 <- DESeqDataSet(sub, design = ~ cell + dex)
dds2 <- DESeq(dds2, quiet = TRUE)
res2 <- results(dds2, contrast = c("dex", "trt", "untrt"))
cat("\n-- design = ~ cell + dex 결과 --\n")
print(head(res2[order(res2$padj), c("baseMean", "log2FoldChange", "padj")], 3))
