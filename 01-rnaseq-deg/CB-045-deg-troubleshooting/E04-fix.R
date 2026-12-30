# CB-045: DESeq2·edgeR·limma 에러 12가지 해결, RNA-seq 차등발현 분석에서 자주 막히는 곳
# Tutorial: https://yumingming.tistory.com/231
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

# E04 해결: 0을 뺀 카운트로 기준선을 만드는 poscounts, 또는 edgeR TMM으로 갈아탄다
suppressPackageStartupMessages({
  library(DESeq2)
  library(airway)
  library(edgeR)
})

data(airway)
airway$dex <- relevel(airway$dex, "untrt")
keep <- rowSums(assay(airway)) > 0
sub <- airway[which(keep)[1:2000], ]
cnt <- assay(sub)

set.seed(42)
thin <- do.call(cbind, lapply(1:3, function(i)
  matrix(rbinom(length(cnt), size = cnt, prob = 1e-3), nrow = nrow(cnt))))
thin <- thin * matrix(rbinom(length(thin), 1, 0.8), nrow = nrow(thin))
rownames(thin) <- rownames(cnt)
colnames(thin) <- paste0(rep(colnames(cnt), 3), "_r", rep(1:3, each = 8))
cd <- data.frame(dex = rep(sub$dex, 3), row.names = colnames(thin))

# [1] 진단: 필터링으로는 못 고친다 — 전 샘플 검출 유전자가 0개다
cat("전 샘플에서 검출된 유전자:", sum(rowSums(thin == 0) == 0), "개\n")
cat("90% 이상 샘플에서 검출된 유전자:", sum(rowMeans(thin > 0) >= 0.9), "개\n\n")

dds <- DESeqDataSetFromMatrix(countData = thin, colData = cd, design = ~ dex)

# [2] 해결 A: poscounts — 0이 아닌 카운트만 곱한 뒤 전체 샘플 수로 n제곱근을 취한다
dds <- estimateSizeFactors(dds, type = "poscounts")
cat("-- poscounts 크기인자(앞 6개) --\n")
print(round(head(sizeFactors(dds)), 4))

# [3] 해결 B: edgeR TMM을 크기인자로 환산해 넣는 방법
y <- DGEList(counts = thin, group = cd$dex)
y <- calcNormFactors(y, method = "TMM")
tmm_sf <- y$samples$norm.factors * y$samples$lib.size
tmm_sf <- tmm_sf / exp(mean(log(tmm_sf)))   # 기하평균 1로 정규화
cat("\n-- TMM 환산 크기인자(앞 6개) --\n")
print(round(head(tmm_sf), 4))
cat("\n두 방법의 상관계수:", round(cor(sizeFactors(dds), tmm_sf), 4), "\n")

# [4] poscounts 크기인자로 정상 분석 진행
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, contrast = c("dex", "trt", "untrt"))
cat("\n-- 상위 3개 유전자 --\n")
print(head(res[order(res$padj), c("baseMean", "log2FoldChange", "padj")], 3))
cat("\npadj < 0.05 유전자 수:", sum(res$padj < 0.05, na.rm = TRUE), "\n")
