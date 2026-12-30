# RNA-seq Differential Expression & Troubleshooting

[← Repo Root](../README.md) · [Open Web & AI Hub](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/) · [Full Blog (Auto-EN)](https://yumingming.tistory.com/?lang=en) · [✉ Email Alerts](https://follow.it/yumingming-s-bio-lab?leanpub)

Verified R/Bioconductor (`DESeq2`, `edgeR`, `limma-voom`) and Python (`PyDESeq2`) differential expression scripts, PCA QC, Volcano plots, 12 reproducible DEG errors (24 scripts), and interaction/LRT pitfall demonstrations.

> 실행 검증된 RNA-seq 차등발현(DESeq2·edgeR·limma-voom·PyDESeq2), 교호작용(interaction)·LRT, PCA QC, Volcano plot 및 12가지 에러 재현·해결(24개 스크립트) 모음입니다.

## Runnable Scripts in This Folder

| Code | Script File | Run Command (inside subfolder) | Verified Scope |
|---|---|---|---|
| `CB-046` | [CB-046-deseq2-interaction-lrt/post_code.R](CB-046-deseq2-interaction-lrt/post_code.R) | `Rscript post_code.R` | pasilla & fission — 3 silent interaction & LRT traps |
| `CB-045` | [CB-045-deg-troubleshooting/README.md](CB-045-deg-troubleshooting/README.md) | `Rscript E01-bad.R && Rscript E01-fix.R` | airway — 12 Bad vs Fix pairs (24 scripts) |
| `CB-004` | [CB-004-deseq2/deseq2_airway.R](CB-004-deseq2/deseq2_airway.R) | `Rscript deseq2_airway.R` | airway — 63,677 → 16,139 genes, 4,081 DEGs |
| `CB-010` | [CB-010-edger/post_code.R](CB-010-edger/post_code.R) | `Rscript post_code.R` | pasilla — edgeR QL F-test vs DESeq2 |
| `CB-013` | [CB-013-limma-voom/post_code.R](CB-013-limma-voom/post_code.R) | `Rscript post_code.R` | pasilla — DESeq2 vs edgeR vs limma-voom 3-tool benchmark |
| `CB-032` | [CB-032-pydeseq2/pydeseq2_airway.py](CB-032-pydeseq2/pydeseq2_airway.py) | `python pydeseq2_airway.py` | airway — PyDESeq2 0.7.0 vs R DESeq2 (94.3% DEG parity) |
| `CB-009` | [CB-009-pca-rnaseq/post_code.R](CB-009-pca-rnaseq/post_code.R) | `Rscript post_code.R` | RNA-seq sample QC with vst, plotPCA & prcomp |
| `CB-001` | [CB-001-volcano-plot/post_code.R](CB-001-volcano-plot/post_code.R) | `Rscript post_code.R` | Publication-grade DEG Volcano plot in ggplot2 |

## Linked Tutorials & English Briefs

| Code | Topic (English & Korean) | English Brief | Full Tutorial |
|---|---|---|---|
| `CB-046` | **DESeq2 interaction term & LRT: 3 silent interpretation traps**<br><sub>DESeq2 교호작용(교호항, interaction) 해석과 LRT, 에러 없이 실행돼도 잘못 해석하기 쉬운 3곳</sub> | [EN Brief](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/deseq2-interaction-lrt-pitfalls.html) | [Auto-EN](https://yumingming.tistory.com/233?lang=en) · [KR](https://yumingming.tistory.com/233) |
| `CB-045` | **12 RNA-seq DEG errors (DESeq2/edgeR/limma): 24 Bad vs Fix R scripts**<br><sub>DESeq2·edgeR·limma 에러 12가지 해결, RNA-seq 차등발현 분석에서 자주 막히는 곳</sub> | [EN Brief](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/rnaseq-deg-12-errors-troubleshooting.html) | [Auto-EN](https://yumingming.tistory.com/231?lang=en) · [KR](https://yumingming.tistory.com/231) |
| `CB-004` | **DESeq2 bulk RNA-seq DEG workflow on airway (counts to volcano)**<br><sub>DESeq2로 RNA-seq 차등발현(DEG) 분석하기 — 카운트부터 볼케이노까지 (R 실전)</sub> | [EN Brief](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/deseq2-rnaseq-airway-workflow.html) | [Auto-EN](https://yumingming.tistory.com/32?lang=en) · [KR](https://yumingming.tistory.com/32) |
| `CB-010` | **edgeR RNA-seq DEG workflow & comparison vs DESeq2 (R)**<br><sub>edgeR로 RNA-seq 차등발현(DEG) 분석하기 — DESeq2와 무엇이 다른가 (R 실전)</sub> | [EN Brief](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/edger-vs-deseq2-vs-limma-voom.html) | [Auto-EN](https://yumingming.tistory.com/77?lang=en) · [KR](https://yumingming.tistory.com/77) |
| `CB-013` | **limma-voom RNA-seq DEG benchmark vs DESeq2 & edgeR (pasilla)**<br><sub>limma-voom으로 RNA-seq 차등발현(DEG) 분석하기 — DESeq2·edgeR과 무엇이 다른가 (R 실전)</sub> | [EN Brief](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/edger-vs-deseq2-vs-limma-voom.html) | [Auto-EN](https://yumingming.tistory.com/88?lang=en) · [KR](https://yumingming.tistory.com/88) |
| `CB-032` | **PyDESeq2 0.7.0 Python RNA-seq DEG workflow & R parity benchmark**<br><sub>pydeseq2로 RNA-seq 차등발현 분석하기 — R 없이 파이썬으로 실행하는 DESeq2 (카운트부터 볼케이노 플롯까지)</sub> | [EN Brief](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/pydeseq2-python-rnaseq-guide.html) | [Auto-EN](https://yumingming.tistory.com/154?lang=en) · [KR](https://yumingming.tistory.com/154) |
| `CB-009` | **PCA sample QC for RNA-seq (vst, plotPCA, prcomp, batch effects)**<br><sub>주성분분석(PCA)으로 RNA-seq 샘플 QC하기 — vst·plotPCA·prcomp·배치효과 (R 실전)</sub> | — | [Auto-EN](https://yumingming.tistory.com/69?lang=en) · [KR](https://yumingming.tistory.com/69) |
| `CB-001` | **Volcano plot for RNA-seq DEGs in R (ggplot2)**<br><sub>R ggplot2로 volcano plot 그리기: RNA-seq DEG 결과 시각화</sub> | — | [Auto-EN](https://yumingming.tistory.com/10?lang=en) · [KR](https://yumingming.tistory.com/10) |
