# CB-045: DESeq2·edgeR·limma 에러 12가지 해결, RNA-seq 차등발현 분석에서 자주 막히는 곳
# Tutorial: https://yumingming.tistory.com/231
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

### [E05-BAD] results() contrast / name 지정 오류 재현
### DESeq2가 실제로 만든 계수 이름과 사용자가 넘긴 이름이 어긋나는 상황.

suppressPackageStartupMessages({
  library(DESeq2)
  library(airway)
})

data(airway)

## 속도만 줄이고 에러 성격은 그대로 두기 위해 발현 있는 상위 2000행만 사용
keep <- rowSums(assay(airway)) > 0
airway_sub <- airway[keep, ]
o <- order(rowSums(assay(airway_sub)), decreasing = TRUE)
airway_sub <- airway_sub[head(o, 2000), ]

dds <- DESeqDataSet(airway_sub, design = ~ cell + dex)
dds <- DESeq(dds, quiet = TRUE)

cat("## levels(dds$dex):\n")
print(levels(dds$dex))
cat("\n## resultsNames(dds):\n")
print(resultsNames(dds))

cat("\n## [실패 1] 방향을 뒤집어 name= 에 넘김 (trt_vs_untrt 라고 생각함)\n")
try(res1 <- results(dds, name = "dex_trt_vs_untrt"))

cat("\n## [실패 2] contrast 에 실제 level 이 아닌 이름(treated/untreated)을 넘김\n")
try(res2 <- results(dds, contrast = c("dex", "treated", "untreated")))

cat("\n## [실패 3] colData 에 없는 변수명(condition)을 contrast 에 넘김\n")
try(res3 <- results(dds, contrast = c("condition", "trt", "untrt")))

cat("\n## [실패 4] name= 에 3-요소 contrast 벡터를 넘김\n")
try(res4 <- results(dds, name = c("dex", "trt", "untrt")))

cat("\n## [실패 5] 오탈자 한 글자 (dex_untrt_vs_trt -> dex_untr_vs_trt)\n")
try(res5 <- results(dds, name = "dex_untr_vs_trt"))

sessionInfo()$R.version$version.string
