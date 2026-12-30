# Pipette & Pipeline — Bioinformatics Code Bench

Verified, reproducible **R / Bioconductor, Python, and NGS CLI** analysis scripts accompanying **[Yumingming's Bio Lab (Pipette & Pipeline)](https://yumingming.tistory.com/)**.

🌐 **Open Web & AI Search Hub**: [minjaeyu719.github.io/Yumingming-s-Bio-Lab](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/) · [`llms.txt`](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/llms.txt) · [Empirical Benchmarks](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/benchmarks.html)

> **직접 실행해 검증한 RNA-seq·단일세포·마이크로바이옴·유전체 분석 코드 모음**  
> Every script in this repository has been executed on public benchmark datasets (`airway`, `pasilla`, `HMP 2012 16S`, `pbmc3k`, `GEO`) and paired with step-by-step explanations and pitfalls on the blog.

---

## Featured Reproducible Benchmarks

| Benchmark / Guide | Highlight | Code | Tutorial |
|---|---|---|---|
| **16S Differential Abundance 4-Tool Comparison** | `ANCOM-BC2` vs `MaAsLin 3` vs `ALDEx2` vs `DESeq2` on the same HMP 16S dataset (0–49 significant OTUs + null split false-positive test) | [Code](03-microbiome-16s/CB-047-microbiome-da-tools/post_code.R) | [Post (/234)](https://yumingming.tistory.com/234) |
| **DESeq2 Interaction Term & LRT Pitfalls** | 3 silent interpretation traps that run without throwing errors (`pasilla` & `fission` datasets) | [Code](01-rnaseq-deg/CB-046-deseq2-interaction-lrt/post_code.R) | [Post (/233)](https://yumingming.tistory.com/233) |
| **12 RNA-seq DEG Errors (Bad vs Fix)** | 24 minimal reproducible scripts (`E01`–`E12`) covering `DESeq2`, `edgeR`, and `limma` | [24 Scripts](01-rnaseq-deg/CB-045-deg-troubleshooting/) | [Post (/231)](https://yumingming.tistory.com/231) |
| **DESeq2 · edgeR · limma-voom · PyDESeq2** | End-to-end differential expression workflows on public `airway` / `pasilla` counts | [Folder](01-rnaseq-deg/) | [DESeq2 (/32)](https://yumingming.tistory.com/32) |

---

## Repository Structure

```text
pipette-pipeline-code/
├── 01-rnaseq-deg/          # DESeq2, edgeR, limma-voom, PyDESeq2, PCA, Volcano, 12 DEG errors, Interaction/LRT
├── 02-pathway-network/     # clusterProfiler (GO/KEGG/GSEA), GSVA
├── 03-microbiome-16s/      # ANCOM-BC2 · MaAsLin 3 · ALDEx2 · DESeq2 benchmark, QIIME2 downstream
├── 04-ngs-geo-cli/         # GEOquery, samtools/bcftools, bedtools verification
└── 05-stats-survival-roc/  # Kaplan-Meier / Cox regression (survival), ROC/AUC & DeLong test (pROC)
```

## Quick Start (R / Bioconductor)

```r
# Install core Bioconductor packages used across the RNA-seq tutorials
if (!requireNamespace('BiocManager', quietly = TRUE)) install.packages('BiocManager')
BiocManager::install(c('DESeq2', 'edgeR', 'limma', 'clusterProfiler', 'GSVA', 'airway', 'pasilla'))
```

---

## Complete Index of All 46 Code Bench Tutorials

| Code | Category | Tutorial (Korean) | Script in Repo |
|---|---|---|---|
| `CB-001` | 전사체·후성유전체 | [R ggplot2로 volcano plot 그리기: RNA-seq DEG 결과 시각화](https://yumingming.tistory.com/10) | `01-rnaseq-deg/CB-001-volcano-plot/` |
| `CB-002` | 마이크로바이옴 | [QIIME2 사용법, Docker 설치부터 16S rRNA 분석(DADA2·diversity·taxonomy)까지](https://yumingming.tistory.com/17) | `03-microbiome-16s/CB-002-qiime2-16s/` |
| `CB-003` | 마이크로바이옴 | [Phyloseq로 마이크로바이옴 분석하기 — R에서 QIIME2 결과의 다양성·조성 시각화](https://yumingming.tistory.com/23) | — (inline in post) |
| `CB-004` | 전사체·후성유전체 | [DESeq2로 RNA-seq 차등발현(DEG) 분석하기 — 카운트부터 볼케이노까지 (R 실전)](https://yumingming.tistory.com/32) | `01-rnaseq-deg/CB-004-deseq2/` |
| `CB-005` | 전사체·후성유전체 | [clusterProfiler로 GO·KEGG·GSEA 농축분석하기 — DEG 목록의 생물학적 의미 해석 (R 실전)](https://yumingming.tistory.com/37) | `02-pathway-network/CB-005-clusterprofiler/` |
| `CB-006` | 전사체·후성유전체 | [Seurat 사용법, pbmc3k로 배우는 단일세포 RNA-seq 분석(QC·클러스터링·세포 유형 주석)](https://yumingming.tistory.com/49) | — (inline in post) |
| `CB-007` | 환경·기초 | [R로 카플란-마이어 생존곡선 그리기, log-rank 검정과 Cox 회귀 (survival 패키지)](https://yumingming.tistory.com/59) | `05-stats-survival-roc/CB-007-survival-analysis/` |
| `CB-008` | 환경·기초 | [ComplexHeatmap으로 발현 히트맵 그리기 — z-score부터 주석·분할까지 (R 실전)](https://yumingming.tistory.com/63) | — (inline in post) |
| `CB-009` | 전사체·후성유전체 | [주성분분석(PCA)으로 RNA-seq 샘플 QC하기 — vst·plotPCA·prcomp·배치효과 (R 실전)](https://yumingming.tistory.com/69) | `01-rnaseq-deg/CB-009-pca-rnaseq/` |
| `CB-010` | 전사체·후성유전체 | [edgeR로 RNA-seq 차등발현(DEG) 분석하기 — DESeq2와 무엇이 다른가 (R 실전)](https://yumingming.tistory.com/77) | `01-rnaseq-deg/CB-010-edger/` |
| `CB-011` | 전사체·후성유전체 | [WGCNA로 유전자 공발현 네트워크 분석하기 — 모듈부터 허브 유전자까지 (R 실전)](https://yumingming.tistory.com/84) | — (inline in post) |
| `CB-012` | 환경·기초 | [GEOquery로 GEO 공개 발현 데이터 받아서 재분석하기 (R 실전)](https://yumingming.tistory.com/87) | `04-ngs-geo-cli/CB-012-geoquery/` |
| `CB-013` | 전사체·후성유전체 | [limma-voom으로 RNA-seq 차등발현(DEG) 분석하기 — DESeq2·edgeR과 무엇이 다른가 (R 실전)](https://yumingming.tistory.com/88) | `01-rnaseq-deg/CB-013-limma-voom/` |
| `CB-014` | 환경·기초 | [ggplot2 기초 — 바이오 데이터 그래프 그리기 (산점도·막대·박스플롯, R 실전)](https://yumingming.tistory.com/91) | — (inline in post) |
| `CB-015` | 전사체·후성유전체 | [tximport 사용법, salmon·kallisto 정량값을 DESeq2로 불러오기 (R 실전)](https://yumingming.tistory.com/92) | — (inline in post) |
| `CB-016` | 환경·기초 | [dplyr·tidyr로 생물 데이터 정리하기 — 발현행렬 결합·집계·형식 변환 (R 실전)](https://yumingming.tistory.com/93) | — (inline in post) |
| `CB-017` | 환경·기초 | [pheatmap으로 발현 히트맵 빠르게 그리기 — z-score·클러스터링·주석 (R 실전)](https://yumingming.tistory.com/94) | — (inline in post) |
| `CB-018` | 환경·기초 | [R로 기초 통계 검정하기 — t-검정·ANOVA·상관·비모수 (R 실전)](https://yumingming.tistory.com/98) | — (inline in post) |
| `CB-019` | 전사체·후성유전체 | [GSVA로 샘플별 경로 활성 점수 매기기 (R 실전)](https://yumingming.tistory.com/102) | `02-pathway-network/CB-019-gsva/` |
| `CB-020` | 통합 오믹스·AI | [pROC 사용법, ROC 곡선·AUC와 DeLong 검정(DeLong test), 최적 컷오프 계산 (R)](https://yumingming.tistory.com/106) | `05-stats-survival-roc/CB-020-proc-roc/` |
| `CB-021` | 전사체·후성유전체 | [monocle3로 단일세포 궤적·슈도타임 분석하기 (R 실전)](https://yumingming.tistory.com/111) | — (inline in post) |
| `CB-022` | 환경·기초 | [Biopython 입문 — FASTA·FASTQ 파싱부터 서열 통계까지 (Python for Bio)](https://yumingming.tistory.com/115) | — (inline in post) |
| `CB-023` | 환경·기초 | [pandas로 생물 데이터 정제하기 — 발현 행렬·메타데이터 실전 패턴 (Python for Bio)](https://yumingming.tistory.com/116) | — (inline in post) |
| `CB-024` | 전사체·후성유전체 | [scanpy 사용법, 단일세포 RNA-seq QC부터 UMAP·Leiden 군집화까지 (Python)](https://yumingming.tistory.com/117) | — (inline in post) |
| `CB-025` | 유전체·변이 | [FastQC·fastp로 시퀀싱 리드 품질검사·트리밍 (NGS Pipelines 1)](https://yumingming.tistory.com/118) | — (inline in post) |
| `CB-026` | 유전체·변이 | [BWA-MEM·STAR 사용법, FASTQ에서 BAM까지 리드 정렬 (NGS Pipelines 2)](https://yumingming.tistory.com/119) | — (inline in post) |
| `CB-027` | 유전체·변이 | [GATK으로 변이 호출하기 — BAM에서 VCF까지 (NGS Pipelines 3)](https://yumingming.tistory.com/120) | — (inline in post) |
| `CB-028` | 환경·기초 | [matplotlib·seaborn으로 생물 데이터 시각화 — 볼케이노 플롯·히트맵·박스플롯 그리기](https://yumingming.tistory.com/129) | — (inline in post) |
| `CB-029` | 통합 오믹스·AI | [scikit-learn으로 생물 데이터 머신러닝 — 분류·교차검증·ROC](https://yumingming.tistory.com/136) | — (inline in post) |
| `CB-030` | 환경·기초 | [numpy·scipy로 생물 데이터 분석하기 — 배열 연산·가설검정](https://yumingming.tistory.com/142) | — (inline in post) |
| `CB-031` | 유전체·변이 | [samtools·bcftools 사용법, BAM 정렬·인덱싱과 VCF 변이 필터링](https://yumingming.tistory.com/148) | `04-ngs-geo-cli/CB-031-samtools-bcftools/` |
| `CB-032` | 전사체·후성유전체 | [pydeseq2로 RNA-seq 차등발현 분석하기 — R 없이 파이썬으로 실행하는 DESeq2 (카운트부터 볼케이노 플롯까지)](https://yumingming.tistory.com/154) | `01-rnaseq-deg/CB-032-pydeseq2/` |
| `CB-033` | 전사체·후성유전체 | [salmon으로 전사체 정량 — 유사정렬·RNA-seq 업스트림](https://yumingming.tistory.com/160) | — (inline in post) |
| `CB-034` | 전사체·후성유전체 | [gseapy 설치와 사용법, 파이썬으로 ORA(enrichr)와 GSEA(prerank) 실행하기](https://yumingming.tistory.com/166) | — (inline in post) |
| `CB-035` | 환경·기초 | [Snakemake로 재현 가능한 NGS 파이프라인 만들기 — rule·wildcard·DAG](https://yumingming.tistory.com/172) | — (inline in post) |
| `CB-037` | 유전체·변이 | [bedtools 설치(conda)와 사용법, intersect·merge·coverage·closest 예제와 BED 포맷](https://yumingming.tistory.com/183) | `04-ngs-geo-cli/CB-037-bedtools/` |
| `CB-038` | 전사체·후성유전체 | [deeptools — 정렬된 리드를 신호 트랙으로: bamCoverage·computeMatrix·plotHeatmap](https://yumingming.tistory.com/189) | — (inline in post) |
| `CB-039` | 전사체·후성유전체 | [featureCounts·htseq-count 사용법 — BAM에서 유전자별 리드 카운트 만들기(RNA-seq 발현 정량)](https://yumingming.tistory.com/195) | — (inline in post) |
| `CB-040` | 전사체·후성유전체 | [MACS2 피크 호출 — 정렬된 BAM에서 ChIP-seq·ATAC-seq 피크 찾기(callpeak·narrowPeak)](https://yumingming.tistory.com/201) | — (inline in post) |
| `CB-041` | 유전체·변이 | [snpEff·VEP 변이 주석 실전 — VCF에 유전자·영향·임상 주석 달기(ANN·CSQ·gnomAD)](https://yumingming.tistory.com/207) | — (inline in post) |
| `CB-042` | 환경·기초 | [MultiQC 실전 — FastQC·STAR·samtools·featureCounts 로그를 리포트 하나로 집계·해석](https://yumingming.tistory.com/213) | — (inline in post) |
| `CB-043` | 유전체·변이 | [pysam 사용법, 파이썬으로 BAM·VCF·FASTA 다루기(fetch 좌표계·pileup·필터링)](https://yumingming.tistory.com/219) | — (inline in post) |
| `CB-044` | 환경·기초 | [Nextflow·nf-core 사용법, DSL2 채널·프로세스와 nf-core/rnaseq 실행](https://yumingming.tistory.com/225) | — (inline in post) |
| `CB-045` | 전사체·후성유전체 | [DESeq2·edgeR·limma 에러 12가지 해결, RNA-seq 차등발현 분석에서 자주 막히는 곳](https://yumingming.tistory.com/231) | `01-rnaseq-deg/CB-045-deg-troubleshooting/` (24 scripts) |
| `CB-046` | 전사체·후성유전체 | [DESeq2 교호작용(교호항, interaction) 해석과 LRT, 에러 없이 실행돼도 잘못 해석하기 쉬운 3곳](https://yumingming.tistory.com/233) | `01-rnaseq-deg/CB-046-deseq2-interaction-lrt/` |
| `CB-047` | 마이크로바이옴 | [ANCOM-BC2·MaAsLin 3·ALDEx2·DESeq2 비교, 같은 16S에서 유의 OTU 0~49개](https://yumingming.tistory.com/234) | `03-microbiome-16s/CB-047-microbiome-da-tools/` |

---

## Blog & Contact

- **Blog**: [Yumingming's Bio Lab (Pipette & Pipeline)](https://yumingming.tistory.com/)
- **Open Web & AI Search Hub**: [https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/) (`llms.txt` · Empirical Benchmarks · Searchable 46-Tutorial Index)
- **RSS Feed**: `https://yumingming.tistory.com/rss`
- **About**: [Pipette & Pipeline 소개](https://yumingming.tistory.com/16)
- **Contact / Bug Reports**: Open a GitHub Issue or email `sscsmy12@gmail.com`

## License

All scripts in this repository are released under the [MIT License](LICENSE).
