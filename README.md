# Fulco CRISPRi Evaluator

To evaluate models’ abilities to predict long range interactions for synthetic modifications we included the Fulco et al. CRISPRi dataset (https://www.nature.com/articles/s41588-019-0538-0#Sec19). Endogenous enhancers are synthetically repressed and their effects on 30 unique genes are measured in K562 cells.

## Important Links

- Main GAME Repository: [de-Boer-Lab/Genomic-API-for-Model-Evaluation](https://github.com/de-Boer-Lab/Genomic-API-for-Model-Evaluation)
- GAME Documentation: [ReadTheDocs](https://genomic-api-for-model-evaluation-documentation.readthedocs.io)
- Pre-built Evaluator container image and data: [Hugging Face](https://huggingface.co/datasets/deBoerLab/FulcoCRISPRi)
- List of all [GAME Modules](https://github.com/de-Boer-Lab/GAME_modules)

---

## How It Works

For all 30 genes in the dataset, the Evaluator:

1. Builds a request containing the reference gene sequence and one shuffled-enhancer variant per enhancer–gene pair
2. Negotiates serialization format (JSON or MsgPack) with the predictor
3. POSTs sequences to the Predictor's `/predict` endpoint
4. Computes the predicted fractional change in expression: `(predicted - reference) / reference`
5. Calculates Pearson *r* against measured CRISPRi fractional changes
6. Saves per-gene metrics and a final averaged Pearson *r* across all genes


### Run Evaluator using Apptainer container

Download container and evaluator data from Hugging Face (see [Important Links](#important-links) above), then run:

```bash
apptainer run --containall \
  -B /absolute/path/to/evaluator_data:/evaluator_data \
  -B /absolute/path/to/predictions:/predictions \
  fulco_evaluator.sif <predictor_ip> <predictor_port> /predictions
```

### Container Build

Building is optional: you only need to build if you don't already have `fulco_evaluator.sif` or if you have changed the code. Build from inside `Fulco_CRISPRi/`, since the `.def` copies the Python files with paths relative to that folder (the build pulls `python:3.13-slim` and pip packages, so it needs internet access):

```bash
cd Fulco_CRISPRi
apptainer build fulco_evaluator.sif fulco_evaluator.def
```

`evaluator_data/` is not built into the image; bind it at runtime as shown above.

---

## Arguments

| Argument | Description |
|---|---|
| `predictor_ip` | IP address or hostname of the predictor server |
| `predictor_port` | Port the predictor is listening on |
| `output_dir` | Output path inside the container (the mount target of the `-B …:/predictions` bind, i.e. `/predictions`); prediction JSONs and the summary CSV are written here |

`/evaluator_data` must contain `fulco_reference_gene_sequence.parquet` and `fulco_evaluator_coordinates.parquet`.

---

## Request Structure

One POST request is sent per gene (30 total), due to large sequence sizes. Each request contains:

- **One reference sequence** (ID `<GENE>_reference_seq`) — a 4,000,001 bp window from `fulco_reference_gene_sequence.parquet`: the gene's TSS ± 2,000,000 bp (the TSS is `gene_start` for + strand genes and `gene_end − 1` for − strand genes)
- **One shuffled-enhancer sequence per enhancer–gene pair** (ID `<GENE>_<Element name>`, e.g. `GENE_genic|chr19:48812505-48813005`; 122–285 per gene, 4,882 in total) — The file `fulco_evaluator_coordinates.parquet` contains the coordinates for each enhancer. The Evaluator `data_loader.py` code will shuffle the bases of the target enhancer in-place to represent "inactivation" (the rest of the sequence remains unchanged). A fixed random seed (`seed=42`) is used for reproducibility.

**Strand handling:** If the gene is on the negative strand, the reverse complement of the full 4,000,001 bp window is taken — both for the reference sequence and for each shuffled-enhancer sequence — after the enhancer shuffling is applied. This ensures sequences are always presented in the 5'→3' direction of the gene.

`prediction_ranges` gives the gene body relative to the sequence window, and is the same for every sequence in a request: `[2000000, 2000000 + gene length)` (half-open). Because the window is centred on the TSS and reverse-complemented for − strand genes, the gene always starts at position 2,000,000 and runs forward. This requests predictions for the gene in its native context, or with the shuffled enhancer.


Each request payload follows this structure:

```json
{
  "readout": "point",
  "prediction_tasks": [
    {
      "name": "GENE",
      "type": "expression",
      "cell_type": "K562",
      "scale": "linear",
      "species": "homo_sapiens"
    }
  ],
  "sequences": {
    "GENE_reference_seq": "<4,000,001 bp sequence>",
    "GENE_genic|chr19:48812505-48813005": "<4,000,001 bp sequence with this enhancer shuffled>",
    ...
  },
  "prediction_ranges": {
    "GENE_reference_seq": [2000000, 2000000 + gene_length],
    "GENE_genic|chr19:48812505-48813005": [2000000, 2000000 + gene_length],
    ...
  }
}
```

Requests are sent as JSON; the Evaluator asks for MessagePack responses (`application/msgpack`) and falls back to JSON if the Predictor does not support it.

---

## Outputs

All outputs are written to `output_dir`:

| File | Description |
|---|---|
| `<EVALUATOR_NAME>_<Gene>_predictions_from_<PREDICTOR_NAME>.json` | Raw predictions returned by the Predictor, one file per gene (30 files) |
| `evaluation_summary_<EVALUATOR_NAME>.csv` | Tab-separated summary, appended to on each run: one `pearson_r` row per gene (description `Fulco CRISPRi (<Gene>)`), then a final row with the average across all genes (description `Average Pearson Correlation across all genes for CRISPRi`) |

`<EVALUATOR_NAME>` is `fulco_crispri_<build timestamp>` inside the container (from the Apptainer build date, e.g. `fulco_crispri_20261029-203516_EDT`) and `fulco_crispri_dev` outside it.

---

## Scoring and NaN policy

For each gene, predictions are matched to the measured values by sequence ID, and the predicted fractional change `(predicted - reference) / reference` is correlated with the measured CRISPRi fractional change. Pairs without a measured value or with a missing fractional change are dropped first. If either the predicted or the measured values have zero variance, the gene's r is reported as 0.0.

A gene's value is written as `NaN` if its task returned an error, any prediction value is null, the reference prediction (`<GENE>_reference_seq`) is missing, `scale_prediction_actual` is `log` (this Evaluator needs linear predictions; a missing or unrecognized scale is treated as linear), or the correlation cannot be computed. If scoring raises an error, a `NaN` row is still written, with `predictor_name` set to `UnknownPredictor`.

No row is written for a gene if the Predictor does not return HTTP 200 for it, or if a task (other than one that returned an error) has a different number of predictions from the number of sequences sent. The raw response is still saved.

The final average is reported only if all 30 genes have a numeric r; otherwise it is `NaN`. The final row is always written.

---

## Directory Structure

```
Fulco_CRISPRi/
├── Fulco_evaluator.py                  # Main entry point
├── config.py                           # Settings (name, paths, formats, retries)
├── data_loader.py                      # Loads parquet files, builds request payload
├── evaluator_content_handler.py        # Format negotiation, HTTP POST, deserialization
├── evaluator_metrics_calculator.py     # Pearson r calculation and CSV output
├── fulco_evaluator.def                 # Apptainer container definition
└── evaluator_data/                     # Input data (see evaluator_data/README.md)
    ├── README.md
    ├── fulco_reference_gene_sequence.parquet   # Required: 30 reference sequences (4,000,001 bp, hg19)
    ├── fulco_evaluator_coordinates.parquet     # Required: 4,882 enhancer–gene pairs + measured effects
    ├── Parse_Fulco_inputData.py                # Builds the two parquets
    ├── Supplementary Table 3a. Data for E-G pairs.csv
    ├── Supplementary Table 5b. Human gene annotations from RefSeq collapsed to a single consensus annotation per gene.csv
    └── 41588_2019_538_MOESM3_ESM.xlsx          # Original Fulco et al. 2019 supplementary file
```

---


