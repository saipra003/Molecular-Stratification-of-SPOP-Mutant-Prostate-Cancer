# Molecular Stratification of SPOP-Mutant Prostate Cancer

Analysis code for **"Molecular Stratification of SPOP-Mutant Prostate Cancer
Uncovers Wnt Signaling and Replication Stress Signatures in Diverse Patient
Populations"** (*Cell Reports*).

---

## Requirements

R ≥ 4.3.2. The published results were generated with R 4.3.2, DESeq2 1.40.2 and
clusterProfiler 4.8.0.

```r
install.packages(c(
  "tidyverse", "readxl", "writexl", "data.table", "vroom", "aod", "ggplot2"
))

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c(
  "DESeq2", "apeglm", "biomaRt", "clusterProfiler",
  "org.Hs.eg.db", "enrichplot", "DOSE", "ComplexHeatmap"
))
```

`biomaRt` (Ensembl → HGNC mapping) and `clusterProfiler`'s KEGG queries require
network access.

## License

Released under the MIT License — see [LICENSE](LICENSE).

## Citation

Rizwan K\*, Manikonda SPR\*, Dowst H, Castro P, Ruiz Echartea ME, Coarfa C,
Ittmann M, Zarrin-Khameh N, Huang Q, Mims M, Kaochar S. *Molecular
Stratification of SPOP-Mutant Prostate Cancer Uncovers Wnt Signaling and
Replication Stress Signatures in Diverse Patient Populations.* Cell Reports.

\*Equal contribution.
