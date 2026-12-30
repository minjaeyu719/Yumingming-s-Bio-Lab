# CB-001: R ggplot2로 volcano plot 그리기: RNA-seq DEG 결과 시각화
# Tutorial: https://yumingming.tistory.com/10
# Blog: Yumingming's Bio Lab (Pipette & Pipeline)

# ---- block #29
library(ggplot2)
library(dplyr)
library(ggrepel)

set.seed(42)                                  # 재현성 고정
n <- 2000
log2fc <- rnorm(n, mean = 0, sd = 1.2)        # 발현 변화량
pval   <- runif(n) * exp(-3 * abs(log2fc))    # 변화가 클수록 작은 p (경향)

res <- data.frame(
  gene           = paste0("Gene", 1:n),
  log2FoldChange = log2fc,
  pvalue         = pval,
  padj           = p.adjust(pval, method = "BH")   # 다중검정 보정(BH)
)

head(res)
# ---- block #34
res <- res %>% filter(!is.na(padj))
# ---- block #37
fc_cut <- 1
p_cut  <- 0.05

res <- res %>%
  mutate(sig = case_when(
    log2FoldChange >  fc_cut & padj < p_cut ~ "Up",
    log2FoldChange < -fc_cut & padj < p_cut ~ "Down",
    TRUE                                    ~ "NS"
  ))

table(res$sig)     # 그룹별 개수 확인
# ---- block #41
ggplot(res, aes(x = log2FoldChange, y = -log10(padj))) +
  geom_point()
# ---- block #46
cols <- c("Up" = "#E76F51", "Down" = "#2E7D6B", "NS" = "grey80")

ggplot(res, aes(log2FoldChange, -log10(padj), color = sig)) +
  geom_point(alpha = 0.7, size = 1.8) +
  scale_color_manual(values = cols) +
  geom_vline(xintercept = c(-fc_cut, fc_cut), linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = -log10(p_cut),      linetype = "dashed", color = "grey50") +
  theme_minimal(base_size = 13)
# ---- block #51
top <- res %>% filter(sig != "NS") %>% arrange(padj) %>% head(10)

ggplot(res, aes(log2FoldChange, -log10(padj), color = sig)) +
  geom_point(alpha = 0.7, size = 1.8) +
  scale_color_manual(values = cols, name = NULL) +
  geom_vline(xintercept = c(-fc_cut, fc_cut), linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = -log10(p_cut),      linetype = "dashed", color = "grey50") +
  geom_text_repel(data = top, aes(label = gene), size = 3.2,
                  max.overlaps = 20, show.legend = FALSE) +
  labs(x = expression(log[2]~"fold change"),
       y = expression(-log[10]~"adjusted p")) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "top")

ggsave("volcano.png", width = 7, height = 6, dpi = 300)   # 저장
