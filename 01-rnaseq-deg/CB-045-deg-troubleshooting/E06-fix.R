# CB-045: DESeq2·edgeR·limma 에러 12가지 해결, RNA-seq 차등발현 분석에서 자주 막히는 곳
# Tutorial: https://yumingming.tistory.com/231
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

### [E06-FIX] padj 가 NA 인 이유를 확인하고 올바르게 다루는 법
### 핵심: NA 는 버그가 아니라 검정력을 지키려는 설계다. 끄는 게 아니라 읽는 게 정답.

suppressPackageStartupMessages({
  library(DESeq2)
  library(airway)
})

data(airway)

## [1] 사전 필터링 — 검정할 가치가 없는 행을 DESeq() 전에 없앤다
##     기준: 가장 작은 그룹 크기만큼의 샘플에서 count >= 10
smallestGroupSize <- min(table(airway$dex))
keep <- rowSums(counts(DESeqDataSet(airway, design = ~ 1)) >= 10) >= smallestGroupSize
cat("## [1] 사전 필터링\n")
cat("smallestGroupSize:", smallestGroupSize, "\n")
cat("필터 전:", nrow(airway), "-> 필터 후:", sum(keep), "genes\n")

dds <- DESeqDataSet(airway[keep, ], design = ~ cell + dex)
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, contrast = c("dex", "trt", "untrt"))

cat("\npadj NA 개수:", sum(is.na(res$padj)), "/", nrow(res),
    sprintf(" (%.1f%%)\n", 100 * mean(is.na(res$padj))))
cat("baseMean == 0 :", sum(res$baseMean == 0), "\n")
cat("Cook 이상치    :", sum(res$baseMean > 0 & is.na(res$pvalue)), "\n")
cat("독립 필터링    :", sum(!is.na(res$pvalue) & is.na(res$padj)), "\n")

## [2] summary() 와 metadata() 로 NA 의 출처를 항상 확인한다
cat("\n## [2] summary(res)\n")
summary(res)
cat("\nfilterThreshold(baseMean):\n"); print(metadata(res)$filterThreshold)

## [3] 독립 필터링을 끄면 padj 는 채워지지만 검정력이 떨어진다 — 끄지 마라
cat("\n## [3] independentFiltering = FALSE 와 비교\n")
res_off <- results(dds, contrast = c("dex", "trt", "untrt"),
                   independentFiltering = FALSE)
cat("기본       : padj NA", sum(is.na(res$padj)),
    " / padj<0.05 유의:", sum(res$padj < 0.05, na.rm = TRUE), "\n")
cat("필터링 OFF : padj NA", sum(is.na(res_off$padj)),
    " / padj<0.05 유의:", sum(res_off$padj < 0.05, na.rm = TRUE), "\n")
cat("-> NA 는 줄지만 유의 유전자도 줄어든다. NA 는 손해가 아니다.\n")

## [4] NA 를 안전하게 다루는 코드
##     논리 인덱싱은 NA 를 TRUE 도 FALSE 도 아닌 NA 로 남기기 때문에 두 가지로 망가진다.
cat("\n## [4] NA-안전한 DEG 추출\n")
cat("padj NA 개수:", sum(is.na(res$padj)), "\n")

cat("\n(a) DESeqResults 에 논리 인덱싱 -> 에러\n")
try(print(nrow(res[res$padj < 0.05, ])))

cat("\n(b) data.frame 으로 바꾸면 에러도 안 나고 '유령 행'이 섞인다 (더 위험)\n")
df  <- as.data.frame(res)
bad <- df[df$padj < 0.05, ]
cat("nrow:", nrow(bad), " / 그중 전부 NA 인 유령 행:", sum(is.na(bad$padj)), "\n")
print(tail(bad[, c("baseMean", "log2FoldChange", "padj")], 2))

cat("\n(c) which() 또는 subset() 이 정답\n")
cat("which() nrow:", nrow(df[which(df$padj < 0.05), ]), "\n")
cat("subset() nrow:", nrow(subset(df, padj < 0.05)), "\n")
cat("sum(padj<0.05, na.rm=TRUE):", sum(res$padj < 0.05, na.rm = TRUE), "\n")

deg <- res[which(res$padj < 0.05 & abs(res$log2FoldChange) > 1), ]
cat("최종 DEG (padj<0.05 & |LFC|>1):", nrow(deg), "\n")

## [5] Cook 거리 이상치 — 끄기 전에 반드시 눈으로 본다
cat("\n\n## [5] Cook 거리 이상치 처리 (3 vs 3)\n")
s <- airway[, airway$cell %in% c("N61311", "N052611", "N080611")]
s <- s[rowSums(assay(s)) >= 10, ]
dds6 <- DESeq(DESeqDataSet(s, design = ~ dex), quiet = TRUE)
res6 <- results(dds6, contrast = c("dex", "trt", "untrt"))
flagged <- which(res6$baseMean > 0 & is.na(res6$pvalue))
cat("Cook 으로 버려진 유전자:", length(flagged), "\n")

cat("\n(a) 먼저 카운트를 직접 본다 — 진짜 이상치인지 진짜 신호인지 판단\n")
print(data.frame(cell = as.character(dds6$cell), dex = as.character(dds6$dex),
                 norm = round(counts(dds6, normalized = TRUE)[rownames(res6)[flagged[1]], ], 1)))
cat("maxCooks:", round(mcols(dds6)$maxCooks[flagged[1]], 2),
    " cutoff:", round(qf(.99, 2, ncol(dds6) - 2), 2), "\n")

cat("\n(b) 근거가 있을 때만 cooksCutoff = FALSE 로 되살린다\n")
res6_on <- results(dds6, contrast = c("dex", "trt", "untrt"), cooksCutoff = FALSE)
cat("cooksCutoff=FALSE 후 pvalue NA:",
    sum(res6_on$baseMean > 0 & is.na(res6_on$pvalue)), "\n")
print(as.data.frame(res6_on[rownames(res6)[flagged[1]],
                            c("baseMean", "log2FoldChange", "pvalue", "padj")]))

cat("\n(c) 근본 해법 1 — 빠진 공변량을 design 에 넣는다\n")
cat("    위 유전자는 cell line 별 차이인데 design = ~dex 가 그걸 잔차로 밀어넣어\n")
cat("    Cook 거리가 튄 것이다. design 에 cell 을 넣으면 사라진다.\n")
dds6c <- DESeq(DESeqDataSet(s, design = ~ cell + dex), quiet = TRUE)
res6c <- results(dds6c, contrast = c("dex", "trt", "untrt"))
cat("design = ~dex       -> Cook NA:", length(flagged), "\n")
cat("design = ~cell+dex  -> Cook NA:", sum(res6c$baseMean > 0 & is.na(res6c$pvalue)), "\n")
cat("padj<0.05 유의 유전자:", sum(res6$padj < 0.05, na.rm = TRUE),
    "->", sum(res6c$padj < 0.05, na.rm = TRUE), "\n")

cat("\n(d) 오해 주의 — 'Cook NA 0' 은 이상치가 없다는 뜻이 아니다\n")
res8 <- results(dds, contrast = c("dex", "trt", "untrt"))
cat("8샘플 ~cell+dex -> Cook NA:", sum(res8$baseMean > 0 & is.na(res8$pvalue)), "\n")
cat("  maxCooks 가 계산된 유전자:", sum(!is.na(mcols(dds)$maxCooks)), "/", nrow(dds), "\n")
cat("  recordMaxCooks() 는 design 셀당 반복이 3 이상인 샘플에서만 Cook 을 본다.\n")
cat("  ~cell+dex 는 8샘플이 8개 셀로 쪼개져 셀당 1개 -> maxCooks 전부 NA -> 검사가 꺼진다.\n")
dds8d <- DESeq(DESeqDataSet(airway[keep, ], design = ~ dex), quiet = TRUE)
res8d <- results(dds8d, contrast = c("dex", "trt", "untrt"))
cat("같은 8샘플 ~dex (셀당 4개) -> Cook NA:",
    sum(res8d$baseMean > 0 & is.na(res8d$pvalue)), "\n")
cat("  -> 샘플을 늘려도 NA 는 오히려 늘 수 있다. 이상치 자동 대체(minReplicates = 7)는\n")
cat("     '한 design 셀 안에 7반복' 이 조건이라 airway 8샘플로는 어느 design 이든 안 켜진다.\n")

cat("\n## 최종 권장 레시피\n")
cat("1) DESeq() 전에 저발현 행 제거\n")
cat("2) summary(res) 로 outliers / low counts 줄을 반드시 읽기\n")
cat("3) padj 필터는 which() 또는 na.rm = TRUE 로\n")
cat("4) independentFiltering 은 켠 채로 둔다\n")
