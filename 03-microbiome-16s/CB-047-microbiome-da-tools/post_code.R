# CB-047: ANCOM-BC2·MaAsLin 3·ALDEx2·DESeq2 비교, 같은 16S에서 유의 OTU 0~49개
# Tutorial: https://yumingming.tistory.com/234
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

## ---- s1_setup ----
suppressPackageStartupMessages({
  library(MicrobiomeBenchmarkData); library(SummarizedExperiment)
})
tse <- suppressMessages(
  getBenchmarkData("HMP_2012_16S_gingival_V35_subset", dryrun = FALSE)[[1]])
cts <- assay(tse, "counts")                        # OTU x 시료 raw count
site <- ifelse(tse$body_subsite == "subgingival_plaque", "sub", "supra")
meta <- data.frame(site = factor(site, levels = c("supra", "sub")),  # 기준 = 치은연상
                   row.names = colnames(cts))
dim(cts)
table(meta$site)
length(unique(tse$subject_id))                     # 피험자 수(시료마다 다른 사람)
## ---- s1_zero ----
round(mean(cts == 0), 3)                           # 표 전체에서 0의 비율
sum(rowSums(cts == 0) == 0)                        # 0이 하나도 없는 OTU 수
range(colSums(cts))                                # 시료별 리드 수
tapply(colSums(cts), meta$site, median)
## ---- s2_deseq2 ----
suppressPackageStartupMessages(library(DESeq2))
dds <- DESeqDataSetFromMatrix(cts, meta, design = ~ site)
# (가) 기본값: size factor type = "ratio"
res_ratio <- results(DESeq(dds, quiet = TRUE), name = "site_sub_vs_supra", alpha = 0.05)
# (나) 0이 많은 데이터용: type = "poscounts"
dds_pc <- estimateSizeFactors(dds, type = "poscounts")
res_pc <- results(DESeq(dds_pc, quiet = TRUE), name = "site_sub_vs_supra", alpha = 0.05)
c(ratio = sum(res_ratio$padj < 0.05, na.rm = TRUE),
  poscounts = sum(res_pc$padj < 0.05, na.rm = TRUE))
## ---- s2_sf ----
gm <- function(x) exp(mean(log(x)))                # 기하평균
sf_ratio <- sizeFactors(estimateSizeFactors(dds))
rbind(ratio = tapply(sf_ratio, meta$site, gm),
      poscounts = tapply(sizeFactors(dds_pc), meta$site, gm))
# ratio 결과의 유의 OTU 방향(양수 = 치은연하에 많음)
table(sign(res_ratio$log2FoldChange[which(res_ratio$padj < 0.05)]))
length(intersect(rownames(res_ratio)[which(res_ratio$padj < 0.05)],
                 rownames(res_pc)[which(res_pc$padj < 0.05)]))   # 두 목록에 모두 있는 OTU
# ratio의 기준이 된 9개 OTU가 시료에서 차지하는 비율
nz <- rowSums(cts == 0) == 0
tapply(colSums(cts[nz, ]) / colSums(cts), meta$site, median)
## ---- s3_ancombc2_err ----
# 민감도 분석이 안에서 doRNG를 부르므로 함께 불러 둔다(빌드 버전 경고는 숨김)
suppressWarnings(suppressPackageStartupMessages({ library(ANCOMBC); library(doRNG) }))
msg <- tryCatch(ancombc2(data = cts, meta_data = meta, fix_formula = "site",
                         verbose = FALSE),
                error = function(e) conditionMessage(e))
cat(msg)
## ---- s3_ancombc2 ----
# 메타데이터에 열을 하나 더 두면 통과한다
meta2 <- data.frame(sample = rownames(meta), site = meta$site, row.names = rownames(meta))
set.seed(123)
a2 <- ancombc2(data = cts, meta_data = meta2, fix_formula = "site", verbose = FALSE)
r <- a2$res
c(tested = nrow(r),                                # prv_cut 0.1을 통과한 OTU
  diff = sum(r$diff_sitesub),                      # holm q < 0.05
  diff_robust = sum(r$diff_robust_sitesub),        # 민감도 분석까지 통과
  BH = sum(p.adjust(r$p_sitesub, "BH") < 0.05))    # 보정만 BH로 바꾸면
## ---- s3_ss ----
# 네 번(pseudo 0, 0.1, 0.5, 1) 중 비유의였던 비율
table(ss = a2$ss_tab$ss_prim_sitesub[match(r$taxon[r$diff_sitesub], a2$ss_tab$taxon)])
## ---- s4_maaslin3 ----
suppressWarnings(suppressPackageStartupMessages(library(maaslin3)))
set.seed(123)
m3 <- maaslin3(input_data = as.data.frame(t(cts)), input_metadata = meta,
               output = "maaslin3_out", formula = "~ site",
               plot_summary_plot = FALSE, plot_associations = FALSE,
               verbosity = "ERROR")
ab <- m3$fit_data_abundance$results                # 0이 아닌 값의 크기
pv <- m3$fit_data_prevalence$results               # presence/absence
unique(na.omit(ab$null_hypothesis))                # abundance 검정의 귀무값
c(abundance = sum(ab$qval_individual < 0.1, na.rm = TRUE),
  prevalence = sum(pv$qval_individual < 0.1, na.rm = TRUE),
  min_q = min(c(ab$qval_individual, pv$qval_individual), na.rm = TRUE))
## ---- s4_scope ----
ok <- function(x) is.na(x$error) & !is.na(x$pval_individual)
sum(ok(ab)) + sum(ok(pv))                          # 함께 보정한 검정 수
# 모형마다 따로 BH를 걸었다면
c(abundance = sum(p.adjust(ab$pval_individual[ok(ab)], "BH") < 0.1),
  prevalence = sum(p.adjust(pv$pval_individual[ok(pv)], "BH") < 0.1))
min(ab$qval_joint, na.rm = TRUE)                   # 두 모형을 합친 joint q
## ---- s4_variants ----
m3_run <- function(md, f, ...) {
  set.seed(123)
  o <- maaslin3(input_data = as.data.frame(t(cts)), input_metadata = md,
                output = file.path(tempdir(), "m3_variant"), formula = f,
                plot_summary_plot = FALSE, plot_associations = FALSE,
                verbosity = "ERROR", ...)
  q <- c(o$fit_data_abundance$results$qval_individual[o$fit_data_abundance$results$metadata == "site"],
         o$fit_data_prevalence$results$qval_individual[o$fit_data_prevalence$results$metadata == "site"])
  c(hits = sum(q < 0.1, na.rm = TRUE), min_q = round(min(q, na.rm = TRUE), 3))
}
meta_d <- data.frame(site = meta$site, log_depth = log(colSums(cts)), row.names = rownames(meta))
rbind(no_median = m3_run(meta, "~ site", median_comparison_abundance = FALSE),
      read_depth = m3_run(meta_d, "~ site + log_depth"))
## ---- s5_aldex2 ----
suppressWarnings(suppressPackageStartupMessages(library(ALDEx2)))
set.seed(1)
al <- aldex(as.data.frame(cts), as.character(meta$site),
            mc.samples = 128, test = "t", effect = TRUE)
c(we = sum(al$we.eBH < 0.05), wi = sum(al$wi.eBH < 0.05),
  min_we = round(min(al$we.eBH), 3), min_wi = round(min(al$wi.eBH), 3))
sum(al$wi.eBH < 0.1)                               # 0.1 기준이라면
## ---- s5_gamma ----
# scale model: CLR이 가정한 척도에 불확실성(gamma)을 더한다
set.seed(1)
alg <- aldex(as.data.frame(cts), as.character(meta$site), mc.samples = 128,
             test = "t", effect = TRUE, gamma = 0.2)
c(we = sum(alg$we.eBH < 0.05), wi = sum(alg$wi.eBH < 0.05),
  min_we = round(min(alg$we.eBH), 3), min_wi = round(min(alg$wi.eBH), 3))
## ---- s6_overlap ----
sets <- list(DESeq2   = rownames(res_pc)[which(res_pc$padj < 0.05)],
             ANCOMBC2 = r$taxon[r$diff_sitesub],
             MaAsLin3 = union(ab$feature[which(ab$qval_individual < 0.1)],
                              pv$feature[which(pv$qval_individual < 0.1)]),
             ALDEx2   = rownames(al)[al$we.eBH < 0.05])
sapply(sets, length)
length(intersect(sets$DESeq2, sets$ANCOMBC2))      # 두 목록에 모두 있는 OTU
length(union(sets$DESeq2, sets$ANCOMBC2))
## ---- s6_effect ----
# 효과 크기를 log2, '치은연하 쪽이 양수'로 맞춘다
est <- list(DESeq2 = setNames(res_pc$log2FoldChange, rownames(res_pc)),
            ANCOMBC2 = setNames(r$lfc_sitesub / log(2), r$taxon),  # 자연로그 -> log2
            MaAsLin3 = setNames(ab$coef, ab$feature),
            ALDEx2 = setNames(-al$diff.btw, rownames(al)))         # supra - sub 이라 부호 반전
common <- Reduce(intersect, lapply(est, function(v) names(v)[!is.na(v)]))
length(common)
round(cor(sapply(est, function(v) v[common]), method = "spearman"), 2)
## ---- s6_top20 ----
pmin3 <- tapply(c(ab$pval_individual, pv$pval_individual), c(ab$feature, pv$feature),
                min, na.rm = TRUE)
top <- list(DESeq2 = rownames(res_pc)[order(res_pc$pvalue)][1:20],
            ANCOMBC2 = r$taxon[order(r$p_sitesub)][1:20],
            MaAsLin3 = names(pmin3)[order(pmin3)][1:20],
            ALDEx2 = rownames(al)[order(al$we.ep)][1:20])
sapply(top, function(a) sapply(top, function(b) length(intersect(a, b))))
## ---- s7_null ----
# 같은 부위 시료 38개를 무작위로 19 대 19로 나눠 실제 비교와 같은 설정으로 돌린다
null_split <- function(x, seed) {
  set.seed(1000 + seed)
  g <- factor(sample(rep(c("A", "B"), length.out = ncol(x))), levels = c("A", "B"))
  md <- data.frame(sample = colnames(x), grp = g, row.names = colnames(x))
  d0 <- DESeqDataSetFromMatrix(x, md, ~ grp)
  r0 <- results(DESeq(d0, quiet = TRUE), name = "grp_B_vs_A", alpha = 0.05)       # ratio
  r1 <- results(DESeq(estimateSizeFactors(d0, type = "poscounts"), quiet = TRUE),
                name = "grp_B_vs_A", alpha = 0.05)                                 # poscounts
  a  <- suppressMessages(ancombc2(data = x, meta_data = md, fix_formula = "grp",
                                  verbose = FALSE))$res
  m  <- maaslin3(input_data = as.data.frame(t(x)), input_metadata = md[, "grp", drop = FALSE],
                 output = file.path(tempdir(), paste0("null", seed, ncol(x))),
                 formula = "~ grp", plot_summary_plot = FALSE,
                 plot_associations = FALSE, verbosity = "ERROR")
  ma <- m$fit_data_abundance$results; mp <- m$fit_data_prevalence$results
  x2 <- suppressMessages(aldex(as.data.frame(x), as.character(g), mc.samples = 128,
                                test = "t", effect = TRUE))
  # 효과 크기 순위 상관(차이가 없는 데이터에서의 기준선)
  e  <- list(DE = setNames(r1$log2FoldChange, rownames(r1)), AN = setNames(a$lfc_grpB, a$taxon),
             MA = setNames(ma$coef, ma$feature), AL = setNames(x2$diff.btw, rownames(x2)))
  cm <- Reduce(intersect, lapply(e, function(v) names(v)[!is.na(v)]))
  rr <- cor(sapply(e, function(v) v[cm]), method = "spearman")
  dep <- colSums(x)                                  # 두 군의 리드 수 중앙값 비(log2)
  c(depth_log2 = round(log2(median(dep[g == "B"]) / median(dep[g == "A"])), 2),
    DESeq2_ratio = sum(r0$padj < 0.05, na.rm = TRUE),
    DESeq2 = sum(r1$padj < 0.05, na.rm = TRUE),
    ANCOMBC2 = sum(a$diff_grpB), robust = sum(a$diff_robust_grpB),
    ANCOMBC2_BH = sum(p.adjust(a$p_grpB, "BH") < 0.05),
    MaAsLin3 = length(union(ma$feature[which(ma$qval_individual < 0.1)],
                            mp$feature[which(mp$qval_individual < 0.1)])),
    ALDEx2 = sum(x2$we.eBH < 0.05),
    r_DE_AN = rr["DE", "AN"], r_DE_MA = rr["DE", "MA"], r_DE_AL = rr["DE", "AL"],
    r_AN_MA = rr["AN", "MA"], r_AN_AL = rr["AN", "AL"], r_MA_AL = rr["MA", "AL"])
}
null_otu <- do.call(rbind, lapply(c("sub", "supra"), function(s) {
  x <- cts[, meta$site == s]; x <- x[rowSums(x) > 0, ]
  t(sapply(1:10, function(k) null_split(x, k)))
}))
nrow(null_otu)
## ---- s7_null_sum ----
n <- null_otu[, 2:8]
rbind(median = apply(n, 2, median), max = apply(n, 2, max), runs_with_hits = colSums(n > 0))
## ---- s7_null_runs ----
# DESeq2나 MaAsLin 3에서 위양성이 나온 회차만, 두 군의 리드 수 비(log2)와 함께
tab <- data.frame(split = rep(c("sub", "supra"), each = 10), seed = rep(1:10, 2), null_otu[, 1:8])
tab[rowSums(tab[, c("DESeq2_ratio", "DESeq2", "MaAsLin3")]) > 0, ]
## ---- s7_null_cor ----
# 귀무 분할 20번의 효과 크기 순위 상관(중앙값과 범위)
round(apply(null_otu[, 9:14], 2, function(v) c(median = median(v), min = min(v), max = max(v))), 2)
## ---- s8_genus ----
rd <- as.data.frame(rowData(tse))
keep <- !is.na(rd$genus)
c(otu = sum(!keep), read_share = round(sum(cts[!keep, ]) / sum(cts), 3))  # genus 미정 OTU
g <- rowsum(cts[keep, ], rd$genus[keep])           # 같은 genus의 OTU 카운트를 더한다
dim(g)
round(mean(g == 0), 3)
ann <- tapply(rd$taxon_annotation[keep], rd$genus[keep], function(x) x[1])[rownames(g)]
table(ann, useNA = "ifany")
## ---- s8_genus_run ----
gd  <- results(DESeq(estimateSizeFactors(DESeqDataSetFromMatrix(g, meta, ~ site),
                                         type = "poscounts"), quiet = TRUE),
               name = "site_sub_vs_supra", alpha = 0.05)
set.seed(123)
ga2 <- suppressMessages(ancombc2(data = g, meta_data = meta2, fix_formula = "site",
                                 verbose = FALSE))$res
set.seed(123)
gm3 <- maaslin3(input_data = as.data.frame(t(g)), input_metadata = meta,
                output = "maaslin3_genus", formula = "~ site",
                plot_summary_plot = FALSE, plot_associations = FALSE, verbosity = "ERROR")
set.seed(1)
gal <- aldex(as.data.frame(g), as.character(meta$site), mc.samples = 128,
             test = "t", effect = TRUE)
gsets <- list(DESeq2 = rownames(gd)[which(gd$padj < 0.05)],
              ANCOMBC2 = ga2$taxon[ga2$diff_sitesub],
              MaAsLin3 = union(gm3$fit_data_abundance$results$feature[
                                 which(gm3$fit_data_abundance$results$qval_individual < 0.1)],
                               gm3$fit_data_prevalence$results$feature[
                                 which(gm3$fit_data_prevalence$results$qval_individual < 0.1)]),
              ALDEx2 = rownames(gal)[gal$we.eBH < 0.05])
sapply(gsets, length)
sum(ga2$diff_robust_sitesub)
intersect(gsets$DESeq2, gsets$ANCOMBC2)
## ---- s8_genus_effect ----
gest <- list(DESeq2 = setNames(gd$log2FoldChange, rownames(gd)),
             ANCOMBC2 = setNames(ga2$lfc_sitesub / log(2), ga2$taxon),
             MaAsLin3 = setNames(gm3$fit_data_abundance$results$coef,
                                 gm3$fit_data_abundance$results$feature),
             ALDEx2 = setNames(-gal$diff.btw, rownames(gal)))
gcom <- Reduce(intersect, lapply(gest, function(v) names(v)[!is.na(v)]))
length(gcom)
round(cor(sapply(gest, function(v) v[gcom]), method = "spearman"), 2)
## ---- s8_genus_bio ----
# 기대 방향: 치은연상(supra)에 호기성, 치은연하(sub)에 혐기성이 많다
called <- union(gsets$DESeq2, gsets$ANCOMBC2)
lfc <- setNames(gd$log2FoldChange, rownames(gd))
tab <- data.frame(genus = called, oxygen = ann[called],
                  DESeq2_log2FC = round(lfc[called], 2),
                  DESeq2 = called %in% gsets$DESeq2, ANCOMBC2 = called %in% gsets$ANCOMBC2)
tab$agrees <- ifelse(tab$oxygen == "aerobic", tab$DESeq2_log2FC < 0,
              ifelse(tab$oxygen == "anaerobic", tab$DESeq2_log2FC > 0, NA))
tab[order(tab$oxygen, tab$DESeq2_log2FC), ]
## ---- s8_genus_all ----
# 유의 여부와 상관없이 산소 요구성 주석이 있는 genus 전체의 방향
ox <- ann %in% c("aerobic", "anaerobic")
table(oxygen = ann[ox], direction = ifelse(lfc[rownames(g)][ox] > 0, "sub", "supra"))
# 도구마다 자기 효과 크기 부호로 매긴 기대 방향 일치 수(분모는 아래 줄)
oxg <- rownames(g)[ox]
sapply(gest, function(v) { e <- v[oxg]; ok <- !is.na(e)
  sum(ifelse(ann[oxg][ok] == "aerobic", e[ok] < 0, e[ok] > 0)) })
sapply(gest, function(v) sum(!is.na(v[oxg])))
sum(ann[oxg] == "anaerobic")                       # '모두 치은연하'라고만 답해도 맞는 수
## ---- s8_genus_base ----
# 도구마다 분모에 맞춘 기준선: 모두 치은연하로 판정했을 때 맞는 genus 수
sapply(gest, function(v) sum(ann[oxg][!is.na(v[oxg])] == "anaerobic"))
# DESeq2 기준으로 기대 방향과 어긋난 혐기성 genus의 네 도구 효과 크기(log2)
miss <- oxg[ann[oxg] == "anaerobic" & lfc[oxg] < 0]
round(sapply(gest, function(v) v[miss]), 2)
## ---- s8_genus_null ----
null_genus <- do.call(rbind, lapply(c("sub", "supra"), function(s) {
  x <- g[, meta$site == s]; x <- x[rowSums(x) > 0, ]
  t(sapply(1:10, function(k) suppressWarnings(null_split(x, k))))
}))
ng <- null_genus[, 2:8]
rbind(median = apply(ng, 2, median), max = apply(ng, 2, max), runs_with_hits = colSums(ng > 0))
## ---- s9_session ----
sapply(c("DESeq2", "ANCOMBC", "maaslin3", "ALDEx2", "MicrobiomeBenchmarkData"),
       function(p) as.character(packageVersion(p)))
