# RNA-seq DEG Troubleshooting — 12 Reproducible Errors (`DESeq2` · `edgeR` · `limma`)

[← 01-rnaseq-deg](../README.md) · [← Repo Root](../../README.md) · [English Brief](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/rnaseq-deg-12-errors-troubleshooting.html) · [Full Guide (Auto-EN)](https://yumingming.tistory.com/231?lang=en)

Minimal reproducible examples (`E01-bad.R` → `E01-fix.R` through `E12-bad.R` → `E12-fix.R`) demonstrating 12 common RNA-seq differential expression errors and silent analytical pitfalls on the Bioconductor `airway` dataset.

- **English Technical Brief**: [12 Reproducible RNA-seq DEG Errors in DESeq2, edgeR, and limma](https://minjaeyu719.github.io/Yumingming-s-Bio-Lab/posts/rnaseq-deg-12-errors-troubleshooting.html)
- **Full Deep Dive (Auto-Translated English)**: [yumingming.tistory.com/231?lang=en](https://yumingming.tistory.com/231?lang=en)
- **Full Deep Dive (Korean Original)**: [DESeq2·edgeR·limma 에러 12가지 해결, RNA-seq 차등발현 분석에서 자주 막히는 곳](https://yumingming.tistory.com/231)

## Quick Index of All 24 Scripts

| Case | Reproduces Error / Trap | Verified Fix |
|---|---|---|
| `E01` | [E01-bad.R](E01-bad.R) | [E01-fix.R](E01-fix.R) |
| `E02` | [E02-bad.R](E02-bad.R) | [E02-fix.R](E02-fix.R) |
| `E03` | [E03-bad.R](E03-bad.R) | [E03-fix.R](E03-fix.R) |
| `E04` | [E04-bad.R](E04-bad.R) | [E04-fix.R](E04-fix.R) |
| `E05` | [E05-bad.R](E05-bad.R) | [E05-fix.R](E05-fix.R) |
| `E06` | [E06-bad.R](E06-bad.R) | [E06-fix.R](E06-fix.R) |
| `E07` | [E07-bad.R](E07-bad.R) | [E07-fix.R](E07-fix.R) |
| `E08` | [E08-bad.R](E08-bad.R) | [E08-fix.R](E08-fix.R) |
| `E09` | [E09-bad.R](E09-bad.R) | [E09-fix.R](E09-fix.R) |
| `E10` | [E10-bad.R](E10-bad.R) | [E10-fix.R](E10-fix.R) |
| `E11` | [E11-bad.R](E11-bad.R) | [E11-fix.R](E11-fix.R) |
| `E12` | [E12-bad.R](E12-bad.R) | [E12-fix.R](E12-fix.R) |

## Usage

```bash
Rscript E01-bad.R   # reproduces the error or silent pitfall
Rscript E01-fix.R   # runs the verified fix
```
