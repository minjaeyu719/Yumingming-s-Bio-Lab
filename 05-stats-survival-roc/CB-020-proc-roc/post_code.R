# CB-020: pROC 사용법, ROC 곡선·AUC와 DeLong 검정(DeLong test), 최적 컷오프 계산 (R)
# Tutorial: https://yumingming.tistory.com/106
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

# 새 본문의 코드를 순서대로 실행 (2026-12-23)
library(pROC); library(ggplot2); pdf("2026-12-real-run/plots.pdf")
data(aSAH)
head(aSAH[, c("outcome", "wfns", "s100b")], 3)
table(aSAH$outcome)
roc_s100b <- roc(response = aSAH$outcome,
                 predictor = aSAH$s100b,
                 levels = c("Good", "Poor"),
                 direction = "<")
roc_s100b
plot(roc_s100b, col = "#2E7D6B", lwd = 3, print.auc = TRUE, auc.polygon = TRUE, auc.polygon.col = "#2E7D6B22", legacy.axes = TRUE, main = "S100B ROC")
auc(roc_s100b)
ci.auc(roc_s100b)
set.seed(2025)
ci.auc(roc_s100b, method = "bootstrap")
coords(roc_s100b, x = "best", best.method = "youden", ret = c("threshold", "sensitivity", "specificity"))
all_cut <- coords(roc_s100b, x = "all", ret = c("threshold", "sensitivity", "specificity"))
tail(subset(all_cut, sensitivity >= 0.90), 1)
coords(roc_s100b, x = 0.90, input = "sensitivity", ret = c("threshold", "specificity"))
roc_wfns <- roc(aSAH$outcome, aSAH$wfns, levels = c("Good", "Poor"), direction = "<")
plot(roc_s100b, col = "#2E7D6B", lwd = 3, legacy.axes = TRUE, main = "S100B vs WFNS")
plot(roc_wfns, col = "#E76F51", lwd = 3, add = TRUE)
legend("bottomright", legend = c(sprintf("S100B (AUC %.2f)", auc(roc_s100b)), sprintf("WFNS (AUC %.2f)", auc(roc_wfns))), col = c("#2E7D6B", "#E76F51"), lwd = 3)
roc.test(roc_s100b, roc_wfns, method = "delong")
print(ggroc(list(S100B = roc_s100b, WFNS = roc_wfns)) + geom_abline(slope = 1, intercept = 1, linetype = "dashed"))
roc_rev <- roc(aSAH$outcome, aSAH$s100b, levels = c("Good", "Poor"), direction = ">"); auc(roc_rev)
coords(roc_wfns, "all", ret = c("threshold", "sensitivity", "specificity"))
write.csv(aSAH[, c("outcome", "wfns", "s100b")], "2026-12-real-run/asah.csv", row.names = FALSE)
# 양성 비율을 바꾼 정밀도
se <- all_cut$sensitivity; sp <- all_cut$specificity; p <- 0.01
data.frame(thr = all_cut$threshold, recall = se, prec36 = se*41/(se*41 + (1-sp)*72), prec1 = se*p/(se*p + (1-sp)*(1-p)))[c(6,18,30,36:41),]
c(TP = 100*26/41, FP = 9900*14/72, prec = 100*26/41/(100*26/41 + 9900*14/72))
sessionInfo()
