# RNA-seq DEG Troubleshooting — 12 Reproducible Errors (`DESeq2` · `edgeR` · `limma`)

Minimal reproducible examples (`E01-bad.R` → `E01-fix.R` through `E12-bad.R` → `E12-fix.R`) demonstrating 12 common RNA-seq differential expression errors and silent analytical pitfalls on the Bioconductor `airway` dataset.

Full Korean walkthrough with output explanations and quick-lookup table:
- **[DESeq2·edgeR·limma 에러 12가지 해결, RNA-seq 차등발현 분석에서 자주 막히는 곳](https://yumingming.tistory.com/231)**

## Usage

```bash
Rscript E01-bad.R   # reproduces the error or silent pitfall
Rscript E01-fix.R   # runs the verified fix
```
