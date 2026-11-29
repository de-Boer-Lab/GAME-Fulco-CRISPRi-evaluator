## Evaluator Data

This folder contains the raw input data and processed files used by the Fulco CRISPRi evaluator. 

---

## Files

### Raw inputs (from the Fulco et al. 2019 supplementary data)

| File | Description |
|---|---|
| `41588_2019_538_MOESM3_ESM.xlsx` | Original supplementary data file from the publication. |
| `Supplementary Table 3a. Data for E-G pairs.csv` | 4,914 enhancer–gene (E–G) pairs with coordinates, measured fractional change in gene expression, significance, and effect-size statistics. |
| `Supplementary Table 5b. Human gene annotations from RefSeq collapsed to a single consensus annotation per gene.csv` | Consensus RefSeq annotations (chr, start, end, gene, strand) for 24,671 human genes; `Parse_Fulco_inputData.py` uses the entries for the 30 genes tested in Table 3a. |

### Processed files (produced by `Parse_Fulco_inputData.py`)

| File | Description |
|---|---|
| `fulco_evaluator_coordinates.parquet` | 4,882 E-G pairs with element coordinates (`chr`, `start`, `end`), measured fractional expression change, target gene coordinates (`gene_chr`, `gene_start`, `gene_end`, `strand`), the TSS (`tss`: `gene_start` on the + strand, `gene_end − 1` on the − strand), distance from element to TSS, and the 4,000,001 bp sequence window (`sequence_start`, `sequence_end`) centred on the TSS. The drop from 4,914 to 4,882 reflects E-G pairs whose elements fall outside the ±2 Mb window. |
| `fulco_reference_gene_sequence.parquet` | One reference sequence per tested gene (30 rows). Each sequence is 4,000,001 bp, pulled from `tss − 2,000,000` to `tss + 2,000,001` (half-open) on hg19. Stored as `Gene`, `sequence`, `strand`. |

### Scripts

| File | Description |
|---|---|
| `Parse_Fulco_inputData.py` | Generates the two parquet files above from the supplementary tables. Requires `pandas`, `pyarrow`, `pysam`, `matplotlib` and `seaborn` (imported, though the plotting code is commented out), and a local hg19 FASTA (`hg19.fa`). |

---

## Reference Genome

All coordinates and reference sequences use **hg19 / GRCh37**. The parse script reads sequences from a local FASTA at `hg19.fa` via `pysam`; update the `fasta_path` variable at the top of `Parse_Fulco_inputData.py` to point to your copy.

---

## Regenerating the Processed Files

```bash
python Parse_Fulco_inputData.py
```

This will rebuild `fulco_evaluator_coordinates.parquet` and `fulco_reference_gene_sequence.parquet` from the two supplementary CSVs. All input and output paths in the script (the hg19 FASTA, both supplementary CSVs and both parquets) are hardcoded and need updating before re-running it.

The supplementary CSVs are `;`-separated and use `,` as the decimal separator; the Evaluator converts the measured `Fraction change in gene expr` values to floats when scoring.
 
