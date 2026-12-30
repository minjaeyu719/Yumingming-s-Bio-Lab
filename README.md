# Pipette & Pipeline — Bioinformatics Code Bench & Open Hub

[![Open Web & AI Hub](https://img.shields.io/badge/Open_Hub-GitHub_Pages-2E7D6B?style=flat-square)](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/) [![Full Blog Auto-EN](https://img.shields.io/badge/Blog-Auto--Translated_EN-1F5B4D?style=flat-square)](https://yumingming.tistory.com/?lang=en) [![Email Alerts](https://img.shields.io/badge/Subscribe-New_Post_Alerts-E76F51?style=flat-square)](https://follow.it/yumingming-s-bio-lab?leanpub) [![License: MIT](https://img.shields.io/badge/License-MIT-5A6B67?style=flat-square)](LICENSE)

Verified, reproducible **R / Bioconductor, Python, and NGS CLI** scripts (41 runnable files across 17 project folders) and **15 open English technical briefs** accompanying **[Yumingming's Bio Lab (Pipette & Pipeline)](https://yumingming.tistory.com/?lang=en)** (233 published posts).

> **직접 실행해 검증한 RNA-seq·단일세포·마이크로바이옴·유전체 분석 코드 모음**  
> Every script has been executed on public benchmark datasets (`airway`, `pasilla`, `HMP 2012 16S`, `pbmc3k`, `GEO`). Clicking any **Auto-EN** blog link opens the full deep dive, 3200×1800 figures, and primary DOIs directly in **automatic in-place English translation** with all code blocks preserved verbatim.

## How This Repository, Open Hub & Blog Connect

```mermaid
flowchart LR
  A["Verified Code (GitHub Repo)<br/>41 R & Python Scripts"] <-->|"Direct File Links + Run Cmds"| B["Open Web & AI Hub (GitHub Pages)<br/>15 English Briefs · Benchmarks · llms.txt"]
  B -->|"Full Deep Dive & Figures (?lang=en)"| C["Yumingming's Bio Lab (Tistory)<br/>233 Posts · Auto-EN + Original KR"]
  A -->|"Step-by-Step Walkthrough (?lang=en)"| C
  C -->|"New Post Email Alerts"| D["Follow.it Subscribers"]
  B -->|"New Post Email Alerts"| D
```

---

## Flagship Empirical Benchmarks (Runnable Code + English Briefs)

| Benchmark / Guide | Key Empirical Finding | Runnable Code | English Brief | Full Deep Dive |
|---|---|---|---|---|
| **16S Differential Abundance (4 Tools)** | `ANCOM-BC2` (49, `diff_robust` 0) vs `DESeq2` (43) vs `MaAsLin 3` (0) vs `ALDEx2` (0) + 20 null splits | [post_code.R](03-microbiome-16s/CB-047-microbiome-da-tools/post_code.R) | [EN Brief](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/16s-differential-abundance-benchmark.html) | [Auto-EN](https://yumingming.tistory.com/234?lang=en) · [KR](https://yumingming.tistory.com/234) |
| **DESeq2 Interaction Term & LRT Pitfalls** | 3 zero-warning traps: main-effect drop `1,086 → 452`, LRT LFC mismatch `24 vs 107`, single-replicate leverage | [post_code.R](01-rnaseq-deg/CB-046-deseq2-interaction-lrt/post_code.R) | [EN Brief](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/deseq2-interaction-lrt-pitfalls.html) | [Auto-EN](https://yumingming.tistory.com/233?lang=en) · [KR](https://yumingming.tistory.com/233) |
| **12 RNA-seq DEG Errors (Bad vs Fix)** | 24 minimal reproducible R scripts (`E01`–`E12`) for `DESeq2`, `edgeR`, and `limma` on `airway` | [24 Scripts](01-rnaseq-deg/CB-045-deg-troubleshooting/README.md) | [EN Brief](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/rnaseq-deg-12-errors-troubleshooting.html) | [Auto-EN](https://yumingming.tistory.com/231?lang=en) · [KR](https://yumingming.tistory.com/231) |
| **DESeq2 vs edgeR vs limma-voom** | Covariate modeling (`~ type + condition`) aligns all 3 tools within ~2% (`1,112 / 1,135 / 1,131` DEGs) | [post_code.R](01-rnaseq-deg/CB-013-limma-voom/post_code.R) | [EN Brief](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/edger-vs-deseq2-vs-limma-voom.html) | [Auto-EN](https://yumingming.tistory.com/88?lang=en) · [KR](https://yumingming.tistory.com/88) |
| **PyDESeq2 0.7.0 vs R DESeq2 Parity** | Python 3.12 parity benchmark on `airway`: `3,802 / 4,030` R DEGs matched (94.3%) | [pydeseq2_airway.py](01-rnaseq-deg/CB-032-pydeseq2/pydeseq2_airway.py) | [EN Brief](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/pydeseq2-python-rnaseq-guide.html) | [Auto-EN](https://yumingming.tistory.com/154?lang=en) · [KR](https://yumingming.tistory.com/154) |

---

## Repository Navigation (Clickable Folders)

| Folder | Focus | Runnable Scripts | Guide |
|---|---|---|---|
| [`01-rnaseq-deg/`](01-rnaseq-deg/README.md) | DESeq2, edgeR, limma-voom, PyDESeq2, PCA QC, Volcano, 12 DEG errors, Interaction/LRT | 31 scripts | [Folder README](01-rnaseq-deg/README.md) |
| [`02-pathway-network/`](02-pathway-network/README.md) | clusterProfiler (GO/KEGG/ORA/GSEA), GSVA, WGCNA | 2 scripts | [Folder README](02-pathway-network/README.md) |
| [`03-microbiome-16s/`](03-microbiome-16s/README.md) | ANCOM-BC2 · MaAsLin 3 · ALDEx2 · DESeq2 4-tool benchmark, QIIME2 downstream | 3 scripts | [Folder README](03-microbiome-16s/README.md) |
| [`04-ngs-geo-cli/`](04-ngs-geo-cli/README.md) | GEOquery reanalysis, samtools/bcftools, bedtools verification | 3 scripts | [Folder README](04-ngs-geo-cli/README.md) |
| [`05-stats-survival-roc/`](05-stats-survival-roc/README.md) | Kaplan-Meier & Cox regression (`survival`), ROC/AUC & DeLong test (`pROC`) | 2 scripts | [Folder README](05-stats-survival-roc/README.md) |
| [`docs/`](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/) | Open Web & AI Search Hub (15 English Technical Briefs, searchable 46-tutorial index, `llms.txt`) | 20 live pages | [Open Hub ↗](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/) |

## Quick Start (R / Bioconductor & Python)

```r
# Core Bioconductor packages used across the RNA-seq & pathway scripts
if (!requireNamespace('BiocManager', quietly = TRUE)) install.packages('BiocManager')
BiocManager::install(c('DESeq2', 'edgeR', 'limma', 'clusterProfiler', 'GSVA', 'airway', 'pasilla'))
```

```bash
# Example: run the 16S 4-tool differential abundance benchmark or DESeq2 LRT pitfalls script
Rscript 03-microbiome-16s/CB-047-microbiome-da-tools/post_code.R
Rscript 01-rnaseq-deg/CB-046-deseq2-interaction-lrt/post_code.R
python 01-rnaseq-deg/CB-032-pydeseq2/pydeseq2_airway.py
```

---

## 15 Open English Technical Briefs (Biotech, Omics & Methods)

| ID | English Technical Brief (GitHub Pages) | Full Blog (Auto-EN / KR) |
|---|---|---|
| `CB-047` | [ANCOM-BC2 vs MaAsLin 3 vs ALDEx2 vs DESeq2: 0 to 49 Significant OTUs on the Same 16S Dataset](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/16s-differential-abundance-benchmark.html) | [Auto-EN](https://yumingming.tistory.com/234?lang=en) · [KR](https://yumingming.tistory.com/234) |
| `CB-046` | [DESeq2 Interaction Term & LRT: 3 Silent Interpretation Traps That Run Without Errors](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/deseq2-interaction-lrt-pitfalls.html) | [Auto-EN](https://yumingming.tistory.com/233?lang=en) · [KR](https://yumingming.tistory.com/233) |
| `CB-045` | [12 Reproducible RNA-seq DEG Errors in DESeq2, edgeR, and limma (With Runnable Fixes)](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/rnaseq-deg-12-errors-troubleshooting.html) | [Auto-EN](https://yumingming.tistory.com/231?lang=en) · [KR](https://yumingming.tistory.com/231) |
| `CB-013` | [DESeq2 vs edgeR vs limma-voom: Why Results Diverge—and Converge—on the Same RNA-seq Data](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/edger-vs-deseq2-vs-limma-voom.html) | [Auto-EN](https://yumingming.tistory.com/88?lang=en) · [KR](https://yumingming.tistory.com/88) |
| `CB-004` | [DESeq2 Practical Workflow on Bioconductor airway: Counts to Shrunken Volcano Plot](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/deseq2-rnaseq-airway-workflow.html) | [Auto-EN](https://yumingming.tistory.com/32?lang=en) · [KR](https://yumingming.tistory.com/32) |
| `CB-032` | [PyDESeq2 0.7.0 vs R DESeq2 Parity Benchmark on airway RNA-seq Data](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/pydeseq2-python-rnaseq-guide.html) | [Auto-EN](https://yumingming.tistory.com/154?lang=en) · [KR](https://yumingming.tistory.com/154) |
| `CB-011` | [WGCNA Co-expression Network Analysis in R: GTEx Brain Walkthrough & Why Not to Input Only DEGs](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/wgcna-coexpression-network-guide.html) | [Auto-EN](https://yumingming.tistory.com/84?lang=en) · [KR](https://yumingming.tistory.com/84) |
| `CB-005` | [clusterProfiler in R: GO, KEGG, ORA vs GSEA Enrichment on RNA-seq Results](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/clusterprofiler-go-kegg-gsea-guide.html) | [Auto-EN](https://yumingming.tistory.com/37?lang=en) · [KR](https://yumingming.tistory.com/37) |
| `RN-037` | [Virtual Cell Challenge (2025–2026): Why the #1 AI Perturbation Model Scored 0.44](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/virtual-cell-challenge-2026-review.html) | [Auto-EN](https://yumingming.tistory.com/221?lang=en) · [KR](https://yumingming.tistory.com/221) |
| `IW-046` | [OliX Pharmaceuticals 17-Year Evolution: Why Clinical cp-asiRNA Differs From 2009 asiRNA](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/olix-asirna-molecular-evolution.html) | [Auto-EN](https://yumingming.tistory.com/237?lang=en) · [KR](https://yumingming.tistory.com/237) |
| `IW-045` | [K-Sunscreen & US FDA OTC Monograph M020: Audit of Amazon Top 100 vs Korean Formulas](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/k-sunscreen-fda-otc-m020-audit.html) | [Auto-EN](https://yumingming.tistory.com/235?lang=en) · [KR](https://yumingming.tistory.com/235) |
| `RN-041` | [Intismeran (mRNA-4157) Melanoma Phase 3 (INTerpath-001): Overall HR 0.58 vs First 6 Months HR 0.99](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/intismeran-mrna-4157-melanoma-phase3.html) | [Auto-EN](https://yumingming.tistory.com/236?lang=en) · [KR](https://yumingming.tistory.com/236) |
| `RN-039` | [Alternative RNA Decoding (Nature 2026, 8,746 Substitutions): What Is Solid vs Still Unresolved](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/alternative-rna-decoding-nature-2026.html) | [Auto-EN](https://yumingming.tistory.com/229?lang=en) · [KR](https://yumingming.tistory.com/229) |
| `BG-047` | [Clinical Trials Phase 1, 2, 3 Differences: Real Medians From 25,095 Completed Trials](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/clinical-trials-phase-1-2-3-statistics.html) | [Auto-EN](https://yumingming.tistory.com/74?lang=en) · [KR](https://yumingming.tistory.com/74) |
| `BG-085` | [IHC vs IF (Immunohistochemistry vs Immunofluorescence): Principle, Protocol & Clinical Biomarkers](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/ihc-vs-if-immunostaining-guide.html) | [Auto-EN](https://yumingming.tistory.com/181?lang=en) · [KR](https://yumingming.tistory.com/181) |

---

## Complete Index of All 46 Code Bench Tutorials

| Code | Topic (English) | Runnable Script | English Brief | Full Tutorial |
|---|---|---|---|---|
| `CB-001` | **Volcano plot for RNA-seq DEGs in R (ggplot2)**<br><sub>R ggplot2로 volcano plot 그리기: RNA-seq DEG 결과 시각화</sub> | [post_code.R](01-rnaseq-deg/CB-001-volcano-plot/post_code.R) | — | [Auto-EN](https://yumingming.tistory.com/10?lang=en) · [KR](https://yumingming.tistory.com/10) |
| `CB-002` | **QIIME2 16S rRNA workflow (Docker, DADA2, diversity, taxonomy)**<br><sub>QIIME2 사용법, Docker 설치부터 16S rRNA 분석(DADA2·diversity·taxonomy)까지</sub> | [qiime2_downstream.R](03-microbiome-16s/CB-002-qiime2-16s/qiime2_downstream.R) | — | [Auto-EN](https://yumingming.tistory.com/17?lang=en) · [KR](https://yumingming.tistory.com/17) |
| `CB-003` | **phyloseq downstream 16S diversity & composition visualization (R)**<br><sub>Phyloseq로 마이크로바이옴 분석하기 — R에서 QIIME2 결과의 다양성·조성 시각화</sub> | — (inline in post) | — | [Auto-EN](https://yumingming.tistory.com/23?lang=en) · [KR](https://yumingming.tistory.com/23) |
| `CB-004` | **DESeq2 bulk RNA-seq DEG workflow on airway (counts to volcano)**<br><sub>DESeq2로 RNA-seq 차등발현(DEG) 분석하기 — 카운트부터 볼케이노까지 (R 실전)</sub> | [deseq2_airway.R](01-rnaseq-deg/CB-004-deseq2/deseq2_airway.R) | [EN Brief](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/deseq2-rnaseq-airway-workflow.html) | [Auto-EN](https://yumingming.tistory.com/32?lang=en) · [KR](https://yumingming.tistory.com/32) |
| `CB-005` | **clusterProfiler GO, KEGG, ORA & GSEA pathway enrichment (R)**<br><sub>clusterProfiler로 GO·KEGG·GSEA 농축분석하기 — DEG 목록의 생물학적 의미 해석 (R 실전)</sub> | [run_post_code.R](02-pathway-network/CB-005-clusterprofiler/run_post_code.R) | [EN Brief](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/clusterprofiler-go-kegg-gsea-guide.html) | [Auto-EN](https://yumingming.tistory.com/37?lang=en) · [KR](https://yumingming.tistory.com/37) |
| `CB-006` | **Seurat scRNA-seq tutorial on pbmc3k (QC, clustering, annotation)**<br><sub>Seurat 사용법, pbmc3k로 배우는 단일세포 RNA-seq 분석(QC·클러스터링·세포 유형 주석)</sub> | — (inline in post) | — | [Auto-EN](https://yumingming.tistory.com/49?lang=en) · [KR](https://yumingming.tistory.com/49) |
| `CB-007` | **Kaplan-Meier survival curves, log-rank test & Cox regression (R)**<br><sub>R로 카플란-마이어 생존곡선 그리기, log-rank 검정과 Cox 회귀 (survival 패키지)</sub> | [survival_km_cox.R](05-stats-survival-roc/CB-007-survival-analysis/survival_km_cox.R) | — | [Auto-EN](https://yumingming.tistory.com/59?lang=en) · [KR](https://yumingming.tistory.com/59) |
| `CB-008` | **ComplexHeatmap expression heatmaps with z-score & annotations (R)**<br><sub>ComplexHeatmap으로 발현 히트맵 그리기 — z-score부터 주석·분할까지 (R 실전)</sub> | — (inline in post) | — | [Auto-EN](https://yumingming.tistory.com/63?lang=en) · [KR](https://yumingming.tistory.com/63) |
| `CB-009` | **PCA sample QC for RNA-seq (vst, plotPCA, prcomp, batch effects)**<br><sub>주성분분석(PCA)으로 RNA-seq 샘플 QC하기 — vst·plotPCA·prcomp·배치효과 (R 실전)</sub> | [post_code.R](01-rnaseq-deg/CB-009-pca-rnaseq/post_code.R) | — | [Auto-EN](https://yumingming.tistory.com/69?lang=en) · [KR](https://yumingming.tistory.com/69) |
| `CB-010` | **edgeR RNA-seq DEG workflow & comparison vs DESeq2 (R)**<br><sub>edgeR로 RNA-seq 차등발현(DEG) 분석하기 — DESeq2와 무엇이 다른가 (R 실전)</sub> | [post_code.R](01-rnaseq-deg/CB-010-edger/post_code.R) | [EN Brief](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/edger-vs-deseq2-vs-limma-voom.html) | [Auto-EN](https://yumingming.tistory.com/77?lang=en) · [KR](https://yumingming.tistory.com/77) |
| `CB-011` | **WGCNA gene co-expression networks (GTEx modules & hub genes)**<br><sub>WGCNA로 유전자 공발현 네트워크 분석하기 — 모듈부터 허브 유전자까지 (R 실전)</sub> | — (inline in post) | [EN Brief](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/wgcna-coexpression-network-guide.html) | [Auto-EN](https://yumingming.tistory.com/84?lang=en) · [KR](https://yumingming.tistory.com/84) |
| `CB-012` | **GEOquery public gene expression download & reanalysis (R)**<br><sub>GEOquery로 GEO 공개 발현 데이터 받아서 재분석하기 (R 실전)</sub> | [geoquery_reanalysis.R](04-ngs-geo-cli/CB-012-geoquery/geoquery_reanalysis.R) | — | [Auto-EN](https://yumingming.tistory.com/87?lang=en) · [KR](https://yumingming.tistory.com/87) |
| `CB-013` | **limma-voom RNA-seq DEG benchmark vs DESeq2 & edgeR (pasilla)**<br><sub>limma-voom으로 RNA-seq 차등발현(DEG) 분석하기 — DESeq2·edgeR과 무엇이 다른가 (R 실전)</sub> | [post_code.R](01-rnaseq-deg/CB-013-limma-voom/post_code.R) | [EN Brief](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/edger-vs-deseq2-vs-limma-voom.html) | [Auto-EN](https://yumingming.tistory.com/88?lang=en) · [KR](https://yumingming.tistory.com/88) |
| `CB-014` | **ggplot2 fundamentals for biological plots (scatter, bar, boxplot)**<br><sub>ggplot2 기초 — 바이오 데이터 그래프 그리기 (산점도·막대·박스플롯, R 실전)</sub> | — (inline in post) | — | [Auto-EN](https://yumingming.tistory.com/91?lang=en) · [KR](https://yumingming.tistory.com/91) |
| `CB-015` | **tximport: importing salmon/kallisto quantifications into DESeq2**<br><sub>tximport 사용법, salmon·kallisto 정량값을 DESeq2로 불러오기 (R 실전)</sub> | — (inline in post) | — | [Auto-EN](https://yumingming.tistory.com/92?lang=en) · [KR](https://yumingming.tistory.com/92) |
| `CB-016` | **dplyr & tidyr for biological expression matrices & metadata**<br><sub>dplyr·tidyr로 생물 데이터 정리하기 — 발현행렬 결합·집계·형식 변환 (R 실전)</sub> | — (inline in post) | — | [Auto-EN](https://yumingming.tistory.com/93?lang=en) · [KR](https://yumingming.tistory.com/93) |
| `CB-017` | **pheatmap quick expression heatmaps with z-score & clustering (R)**<br><sub>pheatmap으로 발현 히트맵 빠르게 그리기 — z-score·클러스터링·주석 (R 실전)</sub> | — (inline in post) | — | [Auto-EN](https://yumingming.tistory.com/94?lang=en) · [KR](https://yumingming.tistory.com/94) |
| `CB-018` | **Core statistical tests in R (t-test, ANOVA, correlation, non-parametric)**<br><sub>R로 기초 통계 검정하기 — t-검정·ANOVA·상관·비모수 (R 실전)</sub> | — (inline in post) | — | [Auto-EN](https://yumingming.tistory.com/98?lang=en) · [KR](https://yumingming.tistory.com/98) |
| `CB-019` | **GSVA single-sample pathway activity scoring (MSigDB Hallmark, R)**<br><sub>GSVA로 샘플별 경로 활성 점수 매기기 (R 실전)</sub> | [run_gsva.R](02-pathway-network/CB-019-gsva/run_gsva.R) | — | [Auto-EN](https://yumingming.tistory.com/102?lang=en) · [KR](https://yumingming.tistory.com/102) |
| `CB-020` | **pROC: ROC curves, AUC, DeLong test & optimal cutoff selection (R)**<br><sub>pROC 사용법, ROC 곡선·AUC와 DeLong 검정(DeLong test), 최적 컷오프 계산 (R)</sub> | [post_code.R](05-stats-survival-roc/CB-020-proc-roc/post_code.R) | — | [Auto-EN](https://yumingming.tistory.com/106?lang=en) · [KR](https://yumingming.tistory.com/106) |
| `CB-021` | **monocle3 single-cell trajectory & pseudotime inference (R)**<br><sub>monocle3로 단일세포 궤적·슈도타임 분석하기 (R 실전)</sub> | — (inline in post) | — | [Auto-EN](https://yumingming.tistory.com/111?lang=en) · [KR](https://yumingming.tistory.com/111) |
| `CB-022` | **Biopython intro: FASTA/FASTQ parsing & sequence statistics**<br><sub>Biopython 입문 — FASTA·FASTQ 파싱부터 서열 통계까지 (Python for Bio)</sub> | — (inline in post) | — | [Auto-EN](https://yumingming.tistory.com/115?lang=en) · [KR](https://yumingming.tistory.com/115) |
| `CB-023` | **pandas data wrangling patterns for expression & metadata tables**<br><sub>pandas로 생물 데이터 정제하기 — 발현 행렬·메타데이터 실전 패턴 (Python for Bio)</sub> | — (inline in post) | — | [Auto-EN](https://yumingming.tistory.com/116?lang=en) · [KR](https://yumingming.tistory.com/116) |
| `CB-024` | **Scanpy scRNA-seq pipeline (QC, UMAP, Leiden clustering in Python)**<br><sub>scanpy 사용법, 단일세포 RNA-seq QC부터 UMAP·Leiden 군집화까지 (Python)</sub> | — (inline in post) | — | [Auto-EN](https://yumingming.tistory.com/117?lang=en) · [KR](https://yumingming.tistory.com/117) |
| `CB-025` | **FastQC & fastp sequencing read QC and trimming (NGS CLI 1)**<br><sub>FastQC·fastp로 시퀀싱 리드 품질검사·트리밍 (NGS Pipelines 1)</sub> | — (inline in post) | — | [Auto-EN](https://yumingming.tistory.com/118?lang=en) · [KR](https://yumingming.tistory.com/118) |
| `CB-026` | **BWA-MEM & STAR read alignment from FASTQ to BAM (NGS CLI 2)**<br><sub>BWA-MEM·STAR 사용법, FASTQ에서 BAM까지 리드 정렬 (NGS Pipelines 2)</sub> | — (inline in post) | — | [Auto-EN](https://yumingming.tistory.com/119?lang=en) · [KR](https://yumingming.tistory.com/119) |
| `CB-027` | **GATK HaplotypeCaller variant calling from BAM to VCF (NGS CLI 3)**<br><sub>GATK으로 변이 호출하기 — BAM에서 VCF까지 (NGS Pipelines 3)</sub> | — (inline in post) | — | [Auto-EN](https://yumingming.tistory.com/120?lang=en) · [KR](https://yumingming.tistory.com/120) |
| `CB-028` | **matplotlib & seaborn bioinformatics visualization (volcano, heatmap)**<br><sub>matplotlib·seaborn으로 생물 데이터 시각화 — 볼케이노 플롯·히트맵·박스플롯 그리기</sub> | — (inline in post) | — | [Auto-EN](https://yumingming.tistory.com/129?lang=en) · [KR](https://yumingming.tistory.com/129) |
| `CB-029` | **scikit-learn machine learning for bio data (classification, CV, ROC)**<br><sub>scikit-learn으로 생물 데이터 머신러닝 — 분류·교차검증·ROC</sub> | — (inline in post) | — | [Auto-EN](https://yumingming.tistory.com/136?lang=en) · [KR](https://yumingming.tistory.com/136) |
| `CB-030` | **NumPy & SciPy array operations and hypothesis testing for bio data**<br><sub>numpy·scipy로 생물 데이터 분석하기 — 배열 연산·가설검정</sub> | — (inline in post) | — | [Auto-EN](https://yumingming.tistory.com/142?lang=en) · [KR](https://yumingming.tistory.com/142) |
| `CB-031` | **samtools & bcftools BAM sorting/indexing and VCF variant filtering**<br><sub>samtools·bcftools 사용법, BAM 정렬·인덱싱과 VCF 변이 필터링</sub> | [verify_samtools_bcftools.R](04-ngs-geo-cli/CB-031-samtools-bcftools/verify_samtools_bcftools.R) | — | [Auto-EN](https://yumingming.tistory.com/148?lang=en) · [KR](https://yumingming.tistory.com/148) |
| `CB-032` | **PyDESeq2 0.7.0 Python RNA-seq DEG workflow & R parity benchmark**<br><sub>pydeseq2로 RNA-seq 차등발현 분석하기 — R 없이 파이썬으로 실행하는 DESeq2 (카운트부터 볼케이노 플롯까지)</sub> | [pydeseq2_airway.py](01-rnaseq-deg/CB-032-pydeseq2/pydeseq2_airway.py) | [EN Brief](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/pydeseq2-python-rnaseq-guide.html) | [Auto-EN](https://yumingming.tistory.com/154?lang=en) · [KR](https://yumingming.tistory.com/154) |
| `CB-033` | **salmon transcript pseudo-alignment & RNA-seq upstream quantification**<br><sub>salmon으로 전사체 정량 — 유사정렬·RNA-seq 업스트림</sub> | — (inline in post) | — | [Auto-EN](https://yumingming.tistory.com/160?lang=en) · [KR](https://yumingming.tistory.com/160) |
| `CB-034` | **GSEApy in Python: ORA (Enrichr) and preranked GSEA pathway analysis**<br><sub>gseapy 설치와 사용법, 파이썬으로 ORA(enrichr)와 GSEA(prerank) 실행하기</sub> | — (inline in post) | — | [Auto-EN](https://yumingming.tistory.com/166?lang=en) · [KR](https://yumingming.tistory.com/166) |
| `CB-035` | **Snakemake reproducible NGS pipelines (rules, wildcards, DAG)**<br><sub>Snakemake로 재현 가능한 NGS 파이프라인 만들기 — rule·wildcard·DAG</sub> | — (inline in post) | — | [Auto-EN](https://yumingming.tistory.com/172?lang=en) · [KR](https://yumingming.tistory.com/172) |
| `CB-037` | **bedtools genomic intervals (intersect, merge, coverage, closest)**<br><sub>bedtools 설치(conda)와 사용법, intersect·merge·coverage·closest 예제와 BED 포맷</sub> | [verify_bedtools.R](04-ngs-geo-cli/CB-037-bedtools/verify_bedtools.R) | — | [Auto-EN](https://yumingming.tistory.com/183?lang=en) · [KR](https://yumingming.tistory.com/183) |
| `CB-038` | **deepTools signal tracks (bamCoverage, computeMatrix, plotHeatmap)**<br><sub>deeptools — 정렬된 리드를 신호 트랙으로: bamCoverage·computeMatrix·plotHeatmap</sub> | — (inline in post) | — | [Auto-EN](https://yumingming.tistory.com/189?lang=en) · [KR](https://yumingming.tistory.com/189) |
| `CB-039` | **featureCounts & htseq-count gene-level read counting from BAM**<br><sub>featureCounts·htseq-count 사용법 — BAM에서 유전자별 리드 카운트 만들기(RNA-seq 발현 정량)</sub> | — (inline in post) | — | [Auto-EN](https://yumingming.tistory.com/195?lang=en) · [KR](https://yumingming.tistory.com/195) |
| `CB-040` | **MACS2 peak calling for ChIP-seq and ATAC-seq (callpeak, narrowPeak)**<br><sub>MACS2 피크 호출 — 정렬된 BAM에서 ChIP-seq·ATAC-seq 피크 찾기(callpeak·narrowPeak)</sub> | — (inline in post) | — | [Auto-EN](https://yumingming.tistory.com/201?lang=en) · [KR](https://yumingming.tistory.com/201) |
| `CB-041` | **snpEff & VEP variant annotation (ANN, CSQ, ClinVar, gnomAD)**<br><sub>snpEff·VEP 변이 주석 실전 — VCF에 유전자·영향·임상 주석 달기(ANN·CSQ·gnomAD)</sub> | — (inline in post) | — | [Auto-EN](https://yumingming.tistory.com/207?lang=en) · [KR](https://yumingming.tistory.com/207) |
| `CB-042` | **MultiQC aggregating FastQC, STAR, samtools & featureCounts logs**<br><sub>MultiQC 실전 — FastQC·STAR·samtools·featureCounts 로그를 리포트 하나로 집계·해석</sub> | — (inline in post) | — | [Auto-EN](https://yumingming.tistory.com/213?lang=en) · [KR](https://yumingming.tistory.com/213) |
| `CB-043` | **pysam in Python: BAM, VCF & FASTA fetch coordinates and pileup**<br><sub>pysam 사용법, 파이썬으로 BAM·VCF·FASTA 다루기(fetch 좌표계·pileup·필터링)</sub> | — (inline in post) | — | [Auto-EN](https://yumingming.tistory.com/219?lang=en) · [KR](https://yumingming.tistory.com/219) |
| `CB-044` | **Nextflow DSL2 & nf-core/rnaseq pipeline execution guide**<br><sub>Nextflow·nf-core 사용법, DSL2 채널·프로세스와 nf-core/rnaseq 실행</sub> | — (inline in post) | — | [Auto-EN](https://yumingming.tistory.com/225?lang=en) · [KR](https://yumingming.tistory.com/225) |
| `CB-045` | **12 RNA-seq DEG errors (DESeq2/edgeR/limma): 24 Bad vs Fix R scripts**<br><sub>DESeq2·edgeR·limma 에러 12가지 해결, RNA-seq 차등발현 분석에서 자주 막히는 곳</sub> | [24 scripts (E01–E12)](01-rnaseq-deg/CB-045-deg-troubleshooting/README.md) | [EN Brief](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/rnaseq-deg-12-errors-troubleshooting.html) | [Auto-EN](https://yumingming.tistory.com/231?lang=en) · [KR](https://yumingming.tistory.com/231) |
| `CB-046` | **DESeq2 interaction term & LRT: 3 silent interpretation traps**<br><sub>DESeq2 교호작용(교호항, interaction) 해석과 LRT, 에러 없이 실행돼도 잘못 해석하기 쉬운 3곳</sub> | [post_code.R](01-rnaseq-deg/CB-046-deseq2-interaction-lrt/post_code.R) | [EN Brief](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/deseq2-interaction-lrt-pitfalls.html) | [Auto-EN](https://yumingming.tistory.com/233?lang=en) · [KR](https://yumingming.tistory.com/233) |
| `CB-047` | **16S DA 4-tool benchmark: ANCOM-BC2 vs MaAsLin 3 vs ALDEx2 vs DESeq2**<br><sub>ANCOM-BC2·MaAsLin 3·ALDEx2·DESeq2 비교, 같은 16S에서 유의 OTU 0~49개</sub> | [post_code.R (+ 00_install.R)](03-microbiome-16s/CB-047-microbiome-da-tools/post_code.R) | [EN Brief](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/16s-differential-abundance-benchmark.html) | [Auto-EN](https://yumingming.tistory.com/234?lang=en) · [KR](https://yumingming.tistory.com/234) |

---

## Blog, Alerts & Contact

- **Full Blog (Auto-Translated English)**: [https://yumingming.tistory.com/?lang=en](https://yumingming.tistory.com/?lang=en) · **Korean Original**: [https://yumingming.tistory.com/](https://yumingming.tistory.com/)
- **Open Web & AI Search Hub**: [https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/) ([Benchmarks](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/benchmarks.html) · [46 Tutorials](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/code-bench.html) · [`llms.txt`](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/llms.txt))
- **New Post Email Alerts (Free)**: [Subscribe via Follow.it](https://follow.it/yumingming-s-bio-lab?leanpub)
- **Author Profile**: [LinkedIn (Minjae Yu)](https://www.linkedin.com/in/minjae-yu/) · [About Pipette & Pipeline](https://yumingming.tistory.com/16?lang=en)
- **Contact / Bug Reports**: Open a GitHub Issue or email `sscsmy12@gmail.com`

## License

All scripts in this repository are released under the [MIT License](LICENSE).
