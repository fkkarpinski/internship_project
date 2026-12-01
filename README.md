# Internship project: reanalysis of HaloTag-MOR deep mutational scanning

Reanalysis of a deep mutational scanning (DMS) dataset for the mu-opioid receptor
(MOR), in which ~10,000 receptor variants were scored against 15 opioid ligands.
The project first reproduces the original authors' variant PCA, then asks an
additional question: does the chemical similarity of two ligands explain the
similarity of their mutational profiles, beyond what agonist efficacy already
explains?

## Layout

```text
data/        Local input and intermediate data (ignored by Git)
notebooks/   Exploratory analysis and experiment notes
results/     Generated figures and tables (ignored by Git)
src/         Reusable Python code in internship_project/
```

## Setup

Python 3.11 or newer.

```bash
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt
jupyter lab
```

## Input data

The input files are not in this repository. Put these six files in `data/raw/`:

| File | Contents |
| --- | --- |
| `01_variant_scores.csv` | Per-variant effect, SE and LFSR for 15 ligands, plus surface expression |
| `02_dose_response_scores.csv` | Dose-response parameters per variant |
| `03_position_summary.csv` | Per-position summaries, including mean missense effects |
| `04_position_lof_gof.csv` | Per-position loss- and gain-of-function calls |
| `05_ligand_summary.csv` | Per-ligand metadata, including WT TRUPATH Gi1 Emax |
| `raw_smiles.tsv` | SMILES structure for each of the 15 ligands |

Source: the authors' analysis repository,
[matthewkarlhoward/HaloTag-MOR_DMS_analysis](https://github.com/matthewkarlhoward/HaloTag-MOR_DMS_analysis),
and the accompanying preprint. Each notebook locates the project root by looking
for `pyproject.toml` next to `data/raw/`, so it raises `FileNotFoundError` if the
data is missing.

## Running the analysis

Run the notebooks in order; later notebooks depend on files that earlier ones write.

| Notebook | What it does |
| --- | --- |
| `00_data_audit.ipynb` | Import and QC: column and ligand validation, variant types, missingness, effect/SE/LFSR consistency, cohort definitions, synonymous reference distributions. Reconstructs the authors' PCA cohort (5,519 complete missense variants, positions 65-355). |
| `01_reproduce_ligand_profiles.ipynb` | The reproduction: variant PCA on the standardised 5,519 x 15 effect matrix, compared against the supplied scores and loadings; explained variance; associations with surface expression and WT Emax; per-position mean profiles and the ligand profile correlation matrix. |
| `02_ligand_chemistry.ipynb` | The additional question: RDKit descriptors and Morgan fingerprints, Tanimoto similarity, and a test of whether chemical similarity predicts profile similarity after controlling for efficacy. |
| `03_naloxone_naltrexone.ipynb` | Follow-up on one ligand pair that is chemically close with a similar Emax but has a lower profile correlation than expected. |

Notebook 01 writes to `results/01_reproduce_ligand_profiles/`, including
`ligand_profile_pairs.csv` and `position_mean_effects.csv`, which notebooks 02
and 03 read. Notebook 02 writes to `results/02_ligand_chemistry/`.

## Status and limitations

Work in progress. The reproduction of the authors' PCA matches the supplied
coordinates to ~1e-13 and reproduces the published explained variance. The
additional chemistry result is not statistically significant (ligand-level
permutation p = 0.08 over 14 ligands and 91 pairs) and is sensitive to the
exclusion of single ligands, so it should be read as exploratory. Notebook 03 is
hypothesis-generating: its positions were selected after inspecting the same
data, and no per-position significance test has been applied yet. Measurement
reliability is not yet quantified, which matters because the two ligands compared
in notebook 03 have mutational effects barely larger than the synonymous-variant
noise.
