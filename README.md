# Gene expression study - Effects of an intermittent fasting diet on individuals with metabolic syndrome

## Intermittent Fasting - Data Filtering

Preprocessing and sample-selection workflow for an intermittent fasting (IF) transcriptomic dataset. Starting from a multi-diet dataset, this step isolates samples from individuals whose **first assigned diet** was intermittent fasting and exports the corresponding count matrix and sample metadata.

### Filtering Criteria

* **Inclusion rule:** Retain only samples from individuals who completed **intermittent fasting first** (avoiding carryover/order effects from prior dietary arms).
* **Filtering script:** `filterdata.R`

### Repository Structure

```text
.
├── README.md
├── filterdata.R
├── data/
│   └── raw_data/              # Untouched source files
└── filtered_data/
    ├── filtered_gene_counts   # Subsetted gene expression matrix
    └── filtered_metadata      # Subsetted sample metadata (after column cleanup)
```

### Usage

Run the filtering script from the project root in RStudio or via CLI:

```bash
Rscript filterdata.R
```

### Outputs

| File | Location | Description |
| :--- | :--- | :--- |
| `filtered_gene_counts` | `filtered_data/` | Gene counts restricted to the `Gene` column and selected IF-first samples |
| `filtered_metadata` | `filtered_data/` | Sample metadata filtered to the selected cohort with unwanted columns removed |

### Notes

* Keep `data/raw_data/` immutable as the single source of truth.
* Confirm sample ID alignment between `filtered_metadata` and `filtered_gene_counts` before running downstream differential expression or normalization.
