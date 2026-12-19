# HelixForge Curated Benchmark Datasets (`data/`)

These lightweight, reproducible biological datasets accompany **[COURSE_GUIDE.md](../COURSE_GUIDE.md)**, the four course worksheets in **[`labs/`](../labs/)**, and the Python companion notebook [`labs/helixforge_python_companion.ipynb`](../labs/helixforge_python_companion.ipynb).

| File | Format | Intended Modules / Labs | Description |
|---|---|---|---|
| `globins.fasta` | Multi-FASTA (Protein) | Alignment & MSA, BLAST, Phylogenetics (Lab 1 & 4) | Vertebrate Hemoglobin alpha-chain (HBA) orthologs (Human, Chimp, Mouse, Zebrafish) |
| `tp53_cds_pair.fasta` | Multi-FASTA (DNA CDS) | Phylogenetics `dN/dS`, Bayesian K2P MCMC (Lab 4) | Aligned in-frame coding sequences demonstrating purifying selection |
| `promoters_tata.fasta` | Multi-FASTA (DNA) | Gibbs & EM Motif Discovery (Lab 2) | Unaligned eukaryotic promoter segments containing a conserved TATA-box (`TATAAAAG`) |
| `sample_reads.fastq` | FASTQ (Phred+33) | Genomics FASTQ QC (Lab 4) | Synthetic Illumina-style reads with high 5′ quality and realistic 3′ quality decay |
| `pbmc_expression.csv` | Tabular CSV | Genomics scRNA-seq PCA & k-Means (Lab 4) | 24-cell single-cell marker expression matrix across 4 immune cell lineages |
| `lipinski_drugs.csv` | Tabular CSV | SMILES Cheminformatics & Docking (Lab 3 & 4) | Reference small-molecule drugs (Aspirin, Caffeine, Ibuprofen, Penicillin G, Atorvastatin) |

All files are plain UTF-8 text and can be pasted directly into HelixForge web inputs or loaded programmatically in Python via `pathlib.Path("data/<file>")`.
