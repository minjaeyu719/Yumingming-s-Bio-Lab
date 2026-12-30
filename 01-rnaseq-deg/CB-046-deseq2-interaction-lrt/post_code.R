# CB-046: DESeq2 교호작용(교호항, interaction) 해석과 LRT, 에러 없이 실행돼도 잘못 해석하기 쉬운 3곳
# Tutorial: https://yumingming.tistory.com/233
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

## ---- s1_setup ----
suppressPackageStartupMessages({ library(DESeq2); library(pasilla) })
cts_file  <- system.file("extdata", "pasilla_gene_counts.tsv",
                         package = "pasilla", mustWork = TRUE)
anno_file <- system.file("extdata", "pasilla_sample_annotation.csv",
                         package = "pasilla", mustWork = TRUE)
cts <- as.matrix(read.csv(cts_file, sep = "\t", row.names = "gene_id"))
cd  <- read.csv(anno_file, row.names = 1)[, c("condition", "type")]
# 주석 쪽 이름 끝의 fb를 떼야 카운트 열 이름과 맞는다
rownames(cd) <- sub("fb", "", rownames(cd))
cts <- cts[, rownames(cd)]                       # 열 순서를 시료 시트에 맞춘다
cd$condition <- relevel(factor(cd$condition), ref = "untreated")   # 기준군 = 무처리
cd$type <- factor(sub("-", "", cd$type))         # single-read -> singleread
table(condition = cd$condition, type = cd$type)
## ---- s2_ruler ----
# 잔차 자유도 = 시료 수 - 계수 수
resid_df <- function(f, cdata) {
  mm <- model.matrix(f, data = as.data.frame(cdata))
  c(n = nrow(mm), p = ncol(mm), df = nrow(mm) - ncol(mm))
}
suppressPackageStartupMessages(library(airway)); data(airway)
se <- airway
se$dex <- relevel(se$dex, ref = "untrt")
rbind("airway  ~cell+dex"          = resid_df(~ cell + dex, colData(se)),
      "airway  ~cell+dex+cell:dex" = resid_df(~ cell + dex + cell:dex, colData(se)),
      "pasilla ~type+condition"    = resid_df(~ type + condition, cd),
      "pasilla ~type*condition"    = resid_df(~ type + condition + type:condition, cd))
# 두 번째 기준 — 가장 작은 칸의 시료 수
min(table(cd$condition, cd$type))
## ---- s3_airway ----
table(cell = se$cell, dex = se$dex)
dda <- DESeqDataSet(se, design = ~ cell + dex + cell:dex)   # 객체는 만들어진다
dda <- dda[rowSums(counts(dda)) >= 10, ]
msg <- tryCatch(DESeq(dda, quiet = TRUE), error = function(e) conditionMessage(e))
cat(msg)
## ---- s3_drop ----
# 처리 x single-read 칸의 유일한 시료
drop <- cd$condition == "treated" & cd$type == "singleread"
rownames(cd)[drop]
msg <- tryCatch(DESeqDataSetFromMatrix(cts[, !drop], cd[!drop, ],
                                       design = ~ type + condition + type:condition),
                error = function(e) conditionMessage(e))
cat(msg)
## ---- s4_main ----
dds <- DESeqDataSetFromMatrix(cts, cd, design = ~ type + condition)
dds <- dds[rowSums(counts(dds)) >= 10, ]
nrow(dds)

# (가) 가법 모형 — 두 라이브러리 방식을 합쳐 처리 효과를 본다
d_add <- DESeq(dds, quiet = TRUE)
r_add <- results(d_add, name = "condition_treated_vs_untreated", alpha = 0.05)
sum(r_add$padj < 0.05, na.rm = TRUE)

# (나) 교호작용 모형 — 계수 이름은 그대로 쓴다
d_int <- dds
design(d_int) <- ~ type + condition + type:condition
d_int <- DESeq(d_int, quiet = TRUE)
resultsNames(d_int)
r_main <- results(d_int, name = "condition_treated_vs_untreated", alpha = 0.05)
sum(r_main$padj < 0.05, na.rm = TRUE)
mcols(r_main)$description[2]
## ---- s4_overlap ----
a <- rownames(r_add)[which(r_add$padj < 0.05)]
m <- rownames(r_main)[which(r_main$padj < 0.05)]
c(shared = length(intersect(a, m)), additive_only = length(setdiff(a, m)),
  interaction_only = length(setdiff(m, a)))
ok <- complete.cases(r_add$log2FoldChange, r_main$log2FoldChange)
round(cor(r_add$log2FoldChange[ok], r_main$log2FoldChange[ok]), 3)
## ---- s5_three ----
iname <- "typesingleread.conditiontreated"
sig   <- function(r) rownames(r)[which(r$padj < 0.05)]
# 방법 1 — 주효과와 교호작용을 더한다(list 안에 c()로 묶으면 덧셈)
r_sr_list <- results(d_int, alpha = 0.05,
                     contrast = list(c("condition_treated_vs_untreated", iname)))
# 방법 2 — 기준 수준을 single-read로 바꿔 주효과가 그 칸을 가리키게 한다
d_rel <- dds
d_rel$type <- relevel(d_rel$type, ref = "singleread")
design(d_rel) <- ~ type + condition + type:condition
d_rel <- DESeq(d_rel, quiet = TRUE)
r_sr_rel <- results(d_rel, name = "condition_treated_vs_untreated", alpha = 0.05)
# 방법 3 — 두 인자를 한 인자로 합친 ~group 설계
d_grp <- dds
d_grp$group <- factor(paste(d_grp$type, d_grp$condition, sep = "_"))
design(d_grp) <- ~ group
d_grp <- DESeq(d_grp, quiet = TRUE)
r_sr_grp <- results(d_grp, alpha = 0.05,
                    contrast = c("group", "singleread_treated", "singleread_untreated"))

sapply(list(list = r_sr_list, relevel = r_sr_rel, group = r_sr_grp),
       function(r) length(sig(r)))
c(list_eq_relevel = setequal(sig(r_sr_list), sig(r_sr_rel)),
  list_eq_group   = setequal(sig(r_sr_list), sig(r_sr_grp)))
# LFC가 어긋난 유전자와, 그 유전자들의 single-read 시료 카운트
d10 <- which(abs(r_sr_list$log2FoldChange - r_sr_grp$log2FoldChange) > 1e-3)
length(d10)
all(rowSums(counts(d_int)[d10, cd$type == "singleread"]) == 0)
# paired-end 칸을 ~group으로 물어 교호작용 모형의 주효과와 비교
r_pe_grp <- results(d_grp, alpha = 0.05,
                    contrast = c("group", "pairedend_treated", "pairedend_untreated"))
length(sig(r_pe_grp))
setequal(sig(r_pe_grp), m)
## ---- s5_group ----
resultsNames(d_grp)
## ---- s6_lrt ----
dds_i <- dds
design(dds_i) <- ~ type + condition + type:condition
d_lrt <- DESeq(dds_i, test = "LRT", reduced = ~ type + condition, quiet = TRUE)
r_lrt <- results(d_lrt, alpha = 0.05)
sum(r_lrt$padj < 0.05, na.rm = TRUE)
mcols(r_lrt)$description
# 결과표를 그대로 찍으면 맨 위 두 줄이 description의 2번과 5번 줄이다
head(r_lrt, 2)
## ---- s6_wald ----
r_w <- results(d_int, name = iname, alpha = 0.05)   # 같은 계수를 Wald 검정으로
c(wald_padj  = sum(r_w$padj < 0.05, na.rm = TRUE),
  wald_raw_p = sum(r_w$pvalue < 0.05, na.rm = TRUE))
identical(sig(r_lrt), sig(r_w))
signif(max(abs(r_lrt$pvalue - r_w$pvalue), na.rm = TRUE), 3)
## ---- s6_contrast ----
r_c <- results(d_lrt, contrast = c("condition", "treated", "untreated"), alpha = 0.05)
mcols(r_c)$description[c(2, 5)]
all.equal(r_c$pvalue, r_lrt$pvalue)
r_cw <- results(d_lrt, contrast = c("condition", "treated", "untreated"),
                test = "Wald", alpha = 0.05)
sum(r_cw$padj < 0.05, na.rm = TRUE)
## ---- s6_type ----
err <- function(expr) {
  tryCatch({ force(expr); "OK" }, error = function(e) conditionMessage(e))
}
# 가법 모형에서 type을 LRT로 검정
d2 <- DESeq(dds, test = "LRT", reduced = ~ condition, quiet = TRUE)
r2 <- results(d2, alpha = 0.05)
sum(r2$padj < 0.05, na.rm = TRUE)
mcols(r2)$description[2]
# LFC 열만 type 계수로 바꾼다(p값은 그대로)
r2b <- results(d2, name = "type_singleread_vs_pairedend", alpha = 0.05)
c(as_printed = sum(r2$padj < 0.05 & abs(r2$log2FoldChange) > 1, na.rm = TRUE),
  type_coef  = sum(r2b$padj < 0.05 & abs(r2b$log2FoldChange) > 1, na.rm = TRUE))
all.equal(r2$padj, r2b$padj)
# |LFC| > 1 자체를 검정하려면 Wald 검정에 lfcThreshold를 준다
r_t1 <- results(d_add, name = "type_singleread_vs_pairedend",
                lfcThreshold = 1, alpha = 0.05)
sum(r_t1$padj < 0.05, na.rm = TRUE)
# 같은 Wald 검정에 사후 필터만 건 수, 그리고 15개가 107개 안에 드는지
r_t0 <- results(d_add, name = "type_singleread_vs_pairedend", alpha = 0.05)
sum(r_t0$padj < 0.05 & abs(r_t0$log2FoldChange) > 1, na.rm = TRUE)
all(sig(r_t1) %in% rownames(r2b)[which(r2b$padj < 0.05 & abs(r2b$log2FoldChange) > 1)])
# LRT 객체에 lfcThreshold를 주면
err(results(d2, name = "type_singleread_vs_pairedend", lfcThreshold = 1))
## ---- s6_fission ----
suppressPackageStartupMessages(library(fission)); data("fission")
# 순서형 인자면 다항 대비가 붙으니 일반 인자로 바꾼다
fission$minute <- factor(fission$minute, ordered = FALSE)
ddsTC <- DESeqDataSet(fission, design = ~ strain + minute + strain:minute)
ddsTC <- ddsTC[rowSums(counts(ddsTC)) >= 10, ]
resid_df(design(ddsTC), colData(ddsTC))
min(table(ddsTC$strain, ddsTC$minute))
# 질문: 시간에 따른 변화 양상이 균주마다 다른가(교호작용 5개를 한꺼번에)
ddsTC <- DESeq(ddsTC, test = "LRT", reduced = ~ strain + minute, quiet = TRUE)
resTC <- results(ddsTC, alpha = 0.05)
sum(resTC$padj < 0.05, na.rm = TRUE)
mcols(resTC)$description[2]
top <- resTC[order(resTC$padj),
             c("baseMean", "log2FoldChange", "stat", "pvalue", "padj")]
signif(as.data.frame(head(top, 5)), 3)
# 위 4개 유전자의 이름(패키지 주석)
mcols(rowRanges(fission))[rownames(head(top, 4)), "symbol"]
# urg2·urg3·urg1이 놓인 구간(1번 염색체)
u <- rowRanges(fission)[c("SPAC1002.17c", "SPAC1002.18", "SPAC1002.19")]
c(start = min(start(u)), end = max(end(u)), span = max(end(u)) - min(start(u)) + 1)
# urg3의 균주·시점별 정규화 카운트 기하평균
nc <- counts(ddsTC, normalized = TRUE)["SPAC1002.18", ]
round(tapply(nc, list(ddsTC$strain, ddsTC$minute), function(x) exp(mean(log(x)))))
## ---- s6_timepoints ----
for (tp in c("15", "30", "60", "120", "180")) {
  nm <- paste0("strainmut.minute", tp)
  # 교호작용 계수: 0분 대비 균주 차이의 변화
  r  <- results(ddsTC, name = nm, test = "Wald", alpha = 0.05)
  # 그 시점의 균주 차이 자체: 주효과를 더한다
  s  <- results(ddsTC, contrast = list(c("strain_mut_vs_wt", nm)),
                test = "Wald", alpha = 0.05)
  h  <- rownames(r)[which(r$padj < 0.05)]
  cat(sprintf("minute %3s | interaction coef: %-12s | strain difference: %2d genes\n",
              tp, if (length(h)) paste(h, collapse = ",") else "-",
              sum(s$padj < 0.05, na.rm = TRUE)))
}
# 15분 Wald에서 잡힌 유전자의 LRT padj
signif(resTC["SPCC613.02", "padj"], 3)
## ---- s6_atf21 ----
# atf21: 시점마다 교호작용 계수와 그 시점의 균주 차이를 나란히 본다
g_atf <- "SPBC2F12.09c"
atf <- t(sapply(c("15", "30", "60", "120", "180"), function(tp) {
  nm <- paste0("strainmut.minute", tp)
  r  <- results(ddsTC, name = nm, test = "Wald", alpha = 0.05)[g_atf, ]
  s  <- results(ddsTC, contrast = list(c("strain_mut_vs_wt", nm)),
                test = "Wald", alpha = 0.05)[g_atf, ]
  c(int_lfc = r$log2FoldChange, int_se = r$lfcSE, int_padj = r$padj,
    diff_lfc = s$log2FoldChange, diff_padj = s$padj)
}))
signif(atf, 3)
# 0분의 균주 차이 — 모든 교호작용 계수가 빼는 기준점
s0 <- results(ddsTC, name = "strain_mut_vs_wt", test = "Wald", alpha = 0.05)[g_atf, ]
signif(c(diff_lfc_0 = s0$log2FoldChange, se_0 = s0$lfcSE), 3)
# 결손 균주인데도 리드가 잡힌다 — 원시 카운트(0·30·60분, 시료 3개씩)
tapply(counts(ddsTC)[g_atf, ], list(ddsTC$strain, ddsTC$minute),
       paste, collapse = "/")[, c("0", "30", "60")]
## ---- s6_shrink ----
suppressWarnings(suppressPackageStartupMessages({ library(apeglm); library(ashr) }))
# single-read 칸의 처리 효과
cl <- list(c("condition_treated_vs_untreated", iname))
err(lfcShrink(d_int, coef = iname, type = "normal", quiet = TRUE))
err(lfcShrink(d_int, contrast = cl, type = "apeglm", quiet = TRUE))
# 옛 방식의 사전분포를 교호작용 설계에 켜면
err(DESeq(dds_i, betaPrior = TRUE, quiet = TRUE))

# 교호작용 계수 자체는 apeglm으로
s_ape <- lfcShrink(d_int, coef = iname, type = "apeglm", quiet = TRUE)
r_int <- results(d_int, name = iname, alpha = 0.05)
c(mle    = sum(abs(r_int$log2FoldChange) > 1, na.rm = TRUE),
  apeglm = sum(abs(s_ape$log2FoldChange) > 1, na.rm = TRUE))
round(c(mle    = unname(r_int["FBgn0085787", "log2FoldChange"]),
        apeglm = unname(s_ape["FBgn0085787", "log2FoldChange"])), 3)

# 계수를 더한 비교는 ashr로
s_ashr <- lfcShrink(d_int, contrast = cl, res = r_sr_list, type = "ashr", quiet = TRUE)
c(mle  = sum(abs(r_sr_list$log2FoldChange) > 1, na.rm = TRUE),
  ashr = sum(abs(s_ashr$log2FoldChange) > 1, na.rm = TRUE))
c(pvalue_same = isTRUE(all.equal(r_sr_list$pvalue, s_ashr$pvalue)),
  lfcSE_same  = isTRUE(all.equal(r_sr_list$lfcSE, s_ashr$lfcSE)))
## ---- s7_glm ----
# 교호작용 LRT 1위
g <- rownames(r_lrt)[which.min(r_lrt$pvalue)]
g
df <- data.frame(y = counts(d_lrt)[g, ], type = cd$type, condition = cd$condition,
                 sf = sizeFactors(d_lrt))
# DESeq2가 쓴 이 유전자의 분산 계수(dispersion)를 그대로 쓴다
alpha_g <- dispersions(d_lrt)[match(g, rownames(d_lrt))]
nb <- MASS::negative.binomial(1 / alpha_g)
full    <- glm(y ~ type * condition + offset(log(sf)), family = nb, data = df)
reduced <- glm(y ~ type + condition + offset(log(sf)), family = nb, data = df)
round(c(dispersion = alpha_g, dev_reduced = deviance(reduced),
        dev_full = deviance(full), glm_stat = deviance(reduced) - deviance(full),
        deseq2_stat = r_lrt[g, "stat"]), 5)
round(c(glm = unname(coef(full)[4]) / log(2), deseq2 = r_int[g, "log2FoldChange"]), 6)
# 그 분산은 유전자 자체 추정값이 아니라 추세값을 중심으로 다시 추정한 최종값이다
disp_cols <- c("dispGeneEst", "dispFit", "dispersion")
signif(unlist(mcols(d_lrt)[match(g, rownames(d_lrt)), disp_cols]), 4)
## ---- s7_relevel ----
relev <- function(obj, cond_ref, type_ref) {
  obj$condition <- relevel(obj$condition, cond_ref)
  obj$type      <- relevel(obj$type, type_ref)
  obj
}
l_both <- results(DESeq(relev(dds_i, "treated", "singleread"), test = "LRT",
                        reduced = ~ type + condition, quiet = TRUE), alpha = 0.05)
signif(c(max_stat_diff = max(abs(l_both$stat - r_lrt$stat), na.rm = TRUE),
         max_p_diff    = max(abs(l_both$pvalue - r_lrt$pvalue), na.rm = TRUE)), 3)
# 처리 인자만 기준을 바꾼다
w_cond <- DESeq(relev(dds_i, "treated", "pairedend"), quiet = TRUE)
resultsNames(w_cond)[4]
round(results(w_cond, name = resultsNames(w_cond)[4])[g, "log2FoldChange"], 4)
## ---- s7_fission ----
g2 <- rownames(resTC)[which.min(resTC$pvalue)]
a2 <- dispersions(ddsTC)[match(g2, rownames(ddsTC))]
df2 <- data.frame(y = counts(ddsTC)[g2, ], strain = ddsTC$strain,
                  minute = ddsTC$minute, sf = sizeFactors(ddsTC))
nb2 <- MASS::negative.binomial(1 / a2)
f1 <- glm(y ~ strain * minute + offset(log(sf)), family = nb2, data = df2)
f0 <- glm(y ~ strain + minute + offset(log(sf)), family = nb2, data = df2)
round(c(dispersion = a2, dev_reduced = deviance(f0), dev_full = deviance(f1),
        glm_stat = deviance(f0) - deviance(f1), deseq2_stat = resTC[g2, "stat"],
        df = length(coef(f1)) - length(coef(f0))), 5)
## ---- s8_counts ----
# leverage: 모형이 그 시료 하나에 얼마나 끌려가는가(1이면 그 점을 그대로 지난다)
data.frame(type = cd$type, condition = cd$condition,
           norm     = round(counts(d_int, normalized = TRUE)[g, ], 1),
           leverage = round(assays(d_int)[["H"]][g, ], 3),
           cooks    = round(assays(d_int)[["cooks"]][g, ], 3))
# treated1의 1 - 레버리지
signif(1 - assays(d_int)[["H"]][g, "treated1"], 2)
# Cook 거리 기본 기준선(계수 4, 시료 7)
round(qf(0.99, 4, 7 - 4), 1)
# 기준 수준만 바꿔 다시 맞춘 treated1의 Cook 거리(같은 모형, 같은 LRT)
refs <- list(c("untreated", "pairedend"), c("treated", "pairedend"),
             c("untreated", "singleread"), c("treated", "singleread"))
round(sapply(refs, function(r) {
  x <- DESeq(relev(dds_i, r[1], r[2]), quiet = TRUE)
  assays(x)[["cooks"]][g, "treated1"]
}), 2)
## ---- s8_edger ----
suppressPackageStartupMessages({ library(edgeR); library(limma) })
y   <- DGEList(counts = cts, samples = cd)
# 4번째 열이 교호작용
des <- model.matrix(~ type * condition, data = cd)
keep <- filterByExpr(y, design = des)
y   <- normLibSizes(y[keep, , keep.lib.sizes = FALSE])
y   <- estimateDisp(y, des)
tq  <- topTags(glmQLFTest(glmQLFit(y, des), coef = 4), n = Inf)$table   # QL F-검정
tl  <- topTags(glmLRT(glmFit(y, des), coef = 4), n = Inf)$table         # 고전적 LRT
v   <- voom(y, des)
# limma-voom — topTable 기본 정렬은 B 통계량이라 p값 순으로 바꾼다
tt  <- topTable(eBayes(lmFit(v, des)), coef = 4, number = Inf, sort.by = "P")
# rank는 세 검정 모두 p값 순위
data.frame(test = c("edgeR QL", "edgeR LRT", "limma-voom"),
           rank = c(match(g, rownames(tq)), match(g, rownames(tl)),
                    match(g, rownames(tt))),
           FDR = signif(c(tq[g, "FDR"], tl[g, "FDR"], tt[g, "adj.P.Val"]), 3),
           n_FDR05 = c(sum(tq$FDR < 0.05), sum(tl$FDR < 0.05),
                       sum(tt$adj.P.Val < 0.05)))
nrow(y)
