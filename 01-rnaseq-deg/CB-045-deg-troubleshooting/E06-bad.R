# CB-045: DESeq2·edgeR·limma 에러 12가지 해결, RNA-seq 차등발현 분석에서 자주 막히는 곳
# Tutorial: https://yumingming.tistory.com/231
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

### [E06-BAD] padj 가 NA 로 가득 찬다 — 에러가 아니라 조용한 함정
### 원인 3종: baseMean == 0 / 독립 필터링(independent filtering) / Cook 거리 이상치
### DESeq2 는 아무 경고도 내지 않는다. summary() 를 읽지 않으면 끝까지 모른다.

suppressPackageStartupMessages({
  library(DESeq2)
  library(airway)
})

data(airway)

## ===== [A] 필터링 없이 63,677행 전부 넣기 (가장 흔한 방식) =====
dds <- DESeqDataSet(airway, design = ~ cell + dex)
cat("## 입력 크기:", nrow(dds), "genes x", ncol(dds), "samples\n\n")

dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, contrast = c("dex", "trt", "untrt"))

cat("## summary(res) — 여기에 이미 답이 다 적혀 있다\n")
summary(res)

cat("\n## padj 의 NA 비율\n")
print(table(is.na(res$padj)))
cat(sprintf("NA 비율: %.1f%%\n", 100 * mean(is.na(res$padj))))

cat("\n## NA 를 만든 원인별 분해\n")
n_zero  <- sum(res$baseMean == 0)
n_cooks <- sum(res$baseMean > 0 & is.na(res$pvalue))
n_filt  <- sum(!is.na(res$pvalue) & is.na(res$padj))
cat("1) baseMean == 0      (pvalue·padj 모두 NA)       :", n_zero,  "\n")
cat("2) Cook 거리 이상치    (pvalue 부터 NA)            :", n_cooks, "\n")
cat("3) 독립 필터링에 잘림  (pvalue 는 있고 padj 만 NA) :", n_filt,  "\n")
cat("합계:", n_zero + n_cooks + n_filt, "/ 전체 NA:", sum(is.na(res$padj)), "\n")

cat("\n## 독립 필터링이 잘라낸 baseMean 기준값\n")
print(metadata(res)$filterThreshold)
cat("alpha:", metadata(res)$alpha, "\n")

## summary 의 "outliers 0" 은 "이상치가 없다" 가 아니라 "검사를 안 했다" 일 수 있다.
cat("\n## 주의 — 'outliers 0' 은 이상치가 없다는 뜻이 아니다\n")
cat("maxCooks 가 계산된 유전자:", sum(!is.na(mcols(dds)$maxCooks)), "/", nrow(dds), "\n")

## ===== [B] "내 관심 유전자는 padj 가 전부 NA" =====
## 저발현 유전자만 골라 보면 pvalue 는 멀쩡한데 padj 열만 통째로 NA 다.
cat("\n\n===== [B] 관심 유전자 목록의 padj 가 100% NA =====\n")
th  <- metadata(res)$filterThreshold
goi <- head(rownames(res)[!is.na(res$pvalue) & res$baseMean > 0 & res$baseMean < th], 8)
sub <- as.data.frame(res[goi, c("baseMean", "log2FoldChange", "pvalue", "padj")])
print(sub)
cat("이 목록의 padj NA 비율:", mean(is.na(sub$padj)) * 100, "%\n")

## 여기서 padj 로 거르면 에러 없이 조용히 0행이 나온다
deg <- subset(as.data.frame(res[goi, ]), padj < 0.05)
cat("subset(padj < 0.05) 행 수:", nrow(deg), "\n")
cat("sum(padj < 0.05, na.rm = TRUE):", sum(sub$padj < 0.05, na.rm = TRUE), "\n")

## ===== [C] Cook 거리 이상치로 pvalue 부터 NA 가 되는 경우 =====
## DESeq2 는 design 셀(모델행렬의 같은 행)당 반복이 3 이상인 샘플에서만 maxCooks 를 계산한다.
## 위 [A] 의 ~cell+dex 는 8샘플이 8개 셀로 쪼개져 셀당 1개라 maxCooks 가 전부 NA 였다.
## 아래처럼 ~dex 로 셀당 3개를 만들면 그제서야 Cook 검사가 켜지고, maxCooks 가
## qf(.99, p, m-p) 를 넘는 유전자는 pvalue 부터 통째로 NA 가 된다.
cat("\n\n===== [C] 3 vs 3 서브셋 — Cook 거리 이상치 =====\n")
s <- airway[, airway$cell %in% c("N61311", "N052611", "N080611")]
s <- s[rowSums(assay(s)) >= 10, ]
cat("genes:", nrow(s), " samples:", ncol(s), "\n")
print(table(s$dex))

dds6 <- DESeq(DESeqDataSet(s, design = ~ dex), quiet = TRUE)
res6 <- results(dds6, contrast = c("dex", "trt", "untrt"))

cat("\n## summary(res6)\n")
summary(res6)
cat("\nCook 거리로 pvalue 가 NA 가 된 유전자:", sum(res6$baseMean > 0 & is.na(res6$pvalue)), "\n")

i <- which(res6$baseMean > 0 & is.na(res6$pvalue))
cat("\n## 예시 — 한 세포주(cell line)가 통째로 튀어서 버려진 유전자\n")
g <- rownames(res6)[i[1]]
cat("gene:", g, "\n")
print(data.frame(cell = as.character(dds6$cell), dex = as.character(dds6$dex),
                 norm = round(counts(dds6, normalized = TRUE)[g, ], 1)))
cat("baseMean:", round(res6$baseMean[i[1]], 1),
    " pvalue:", res6$pvalue[i[1]], " padj:", res6$padj[i[1]], "\n")
cat("maxCooks:", round(mcols(dds6)$maxCooks[i[1]], 2),
    " / cutoff qf(.99, 2, 4) =", round(qf(.99, 2, ncol(dds6) - 2), 2), "\n")
