# Raw input files: sources and verification

The six analysis inputs are not versioned in this repository (`data/**` is
ignored). `CHECKSUMS.sha256` is versioned instead, so the exact data version a
result was produced from is recorded in git even though the data is not.

## Verify a local copy

```bash
cd data/raw && shasum -a 256 -c CHECKSUMS.sha256
```

## Files and origin

All six come from the authors' analysis repository and the accompanying
preprint:

- <https://github.com/matthewkarlhoward/HaloTag-MOR_DMS_analysis>

| File | Origin |
| --- | --- |
| `01_variant_scores.csv` | Supplementary variant-level scores: per-ligand effect, SE and LFSR, surface expression, ligand-free signalling, supplied variant PCA coordinates |
| `02_dose_response_scores.csv` | Supplementary concentration-response parameters per variant |
| `03_position_summary.csv` | Supplementary per-position summaries, including mean missense effects per ligand |
| `04_position_lof_gof.csv` | Supplementary per-position loss- and gain-of-function calls |
| `05_ligand_summary.csv` | Per-ligand metadata: chemotype, efficacy class, WT cAMP and TRUPATH pharmacology, supplied PCA loadings |
| `raw_smiles.tsv` | Ligand structures, one canonical SMILES per panel ligand |

`raw_smiles.tsv` was assembled for this project rather than taken from a
supplementary table, so it is the one input without an upstream checksum to
compare against. Its structures are audited against external identifiers in
`data/reference/ligand_identifiers.csv`; see section 0.5 of
`notebooks/00_data_audit.ipynb`.

Notebook 05 additionally reads structural models (`data/raw/8efq.cif` and a
cached copy of PDB 9PXW). These are downloaded from RCSB at first use and are
not part of the checksum list, because they are retrieved by accession rather
than supplied with the preprint.
