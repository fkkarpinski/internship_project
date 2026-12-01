# Internship project: reanalysis of HaloTag-MOR deep mutational scanning

Reanalysis of a deep mutational scanning (DMS) dataset for the human mu-opioid
receptor (MOR), in which about 10,000 receptor variants were scored against 15
opioid ligands. The project reproduces the original authors' variant PCA,
quantifies how much of each pairwise profile correlation is measurement noise,
and then asks an additional question: does the chemical similarity of two
ligands predict the similarity of their mutational profiles, beyond what agonist
efficacy already predicts?

## Layout

```text
data/raw/        Analysis inputs (not versioned) plus CHECKSUMS.sha256 and SOURCES.md
data/reference/  Small versioned reference metadata: external ligand identifiers
notebooks/       The analysis, run in order 00 to 05
results/         Generated tables, figures and run manifests
src/             Code shared by the notebooks, in internship_project/
```

## Setup

Python 3.11 or newer.

```bash
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt
jupyter lab
```

No installation step is needed for `src/`: each notebook walks up from its own
working directory to find the project root and adds `src/` to `sys.path`.

## Input data

The input files are not in this repository. Put these six files in `data/raw/`:

| File | Contents |
| --- | --- |
| `01_variant_scores.csv` | Per-variant effect, SE and LFSR for 15 ligands, plus surface expression, ligand-free signalling and the supplied variant PCA coordinates |
| `02_dose_response_scores.csv` | Dose-response parameters per variant |
| `03_position_summary.csv` | Per-position summaries, including mean missense effects |
| `04_position_lof_gof.csv` | Per-position loss- and gain-of-function calls |
| `05_ligand_summary.csv` | Per-ligand metadata, including WT TRUPATH Gi1 Emax and the supplied PCA loadings |
| `raw_smiles.tsv` | SMILES structure for each of the 15 ligands |

Source: the authors' analysis repository,
[matthewkarlhoward/HaloTag-MOR_DMS_analysis](https://github.com/matthewkarlhoward/HaloTag-MOR_DMS_analysis),
and the accompanying preprint. See `data/raw/SOURCES.md` for per-file origin.

`data/` is gitignored, so `data/raw/CHECKSUMS.sha256` is versioned in its place:
it records which data version a result was produced from. Verify a local copy
with

```bash
cd data/raw && shasum -a 256 -c CHECKSUMS.sha256
```

Notebook 00 performs the same check at load time and raises on a mismatch.
Notebook 05 additionally uses structural models (`8efq.cif` and PDB 9PXW, the
latter downloaded and cached on first use), which are not covered by the
checksums because they are retrieved by accession.

## Running the analysis

Run the notebooks in order; later notebooks read files that earlier ones write
and verify their hashes against the upstream run manifest, so a stale file
cannot be mixed with a fresh one.

| Notebook | What it does |
| --- | --- |
| `00_data_audit.ipynb` | Import and QC: checksums, column and ligand validation, variant types, missingness, effect/SE/LFSR consistency, the authors' cohort (5,519 complete missense variants over positions 65-355), the synonymous reference. Then **split-half measurement reliability** for all 15 ligands, the resulting attenuation ceiling on every pair correlation, an audit of `raw_smiles.tsv` against external InChIKeys, and what LFSR can and cannot do about the noise. |
| `01_reproduce_ligand_profiles.ipynb` | The reproduction: variant PCA on the standardised 5,519 x 15 matrix against the supplied coordinates and loadings, explained variance, associations with surface expression and WT Emax, per-position mean profiles, the ligand profile correlation matrix. Closes the `-0.969` vs `-0.96` discrepancy arithmetically and propagates the measurement error in Emax. |
| `02_ligand_chemistry.ipynb` | The additional question: RDKit descriptors and fingerprints, Tanimoto similarity, the efficacy-controlled model with a ligand-level permutation test, a jackknife interval, a power statement, the Emax bootstrap, the test after removing the shared sensitivity component, and a 450-specification grid. |
| `03_naloxone_naltrexone.ipynb` | One ligand pair that is chemically close with a similar Emax but a lower profile correlation than expected. A **paired t-test at each of the 291 positions** with Benjamini-Hochberg correction replaces the earlier effect-size ranking. |
| `04_candidate_positions_ligand_panel.ipynb` | Three positions from the earlier ranking, examined across the full 15-ligand panel. Carries a note on their standing under the test added in notebook 03. |
| `05_structural_overview.ipynb` | Structural context for those three positions in active and latent MOR-Gi complexes. Needs `biopython` and `py3Dmol`, and internet access on first run. |

Each notebook writes a `manifest.json` next to its outputs, recording input and
output SHA-256 hashes, the Python and package versions, the cohort definition and
the random seeds.

## Findings

**The reproduction holds.** The variant PCA matches the supplied variant
coordinates to 3e-14 and the supplied ligand loadings to 4e-13, and reproduces
the published explained variance (49.1%, 10.2%). The per-position means match
the supplied summary to 1e-16. The PC1-against-expression association
reproduces as -0.512 against -0.51.

**The `-0.96` discrepancy is closed.** The reproduced Spearman rho between the
PC2 loading and WT Emax is -0.9692, against -0.96 in the preprint. On 14 untied
ranks, rho can only take values spaced 0.0022 apart, and -0.96 exactly is not
one of them. Ten of the 13 possible single transpositions of adjacent ranks land
on a value that prints as -0.96, and the ligands involved have Emax values
separated by less than one SEM. This is rounding and tie-breaking, not a failed
reproduction.

**Measurement reliability is now quantified.** Split-half reliability of the
position-mean profiles runs from 0.84 (naloxone) to 0.93 (PZM21). It correlates
with efficacy (Spearman rho = 0.73, p = 0.003), so pair correlations involving
low-efficacy ligands are attenuated more than others. That is a multiplicative
distortion, which no additive linear term in Emax can remove.

**Naloxone against naltrexone, reframed.** Their profiles correlate at 0.718
with a measurement ceiling of 0.852, so attenuation explains about half the gap
from 1 and the disattenuated correlation is 0.84. But 0.718 is **not** a low
correlation for this panel. Like for like: observed 0.718 against a
morphinan-pair median of 0.616 and a panel median of 0.651; disattenuated 0.843
against 0.687 and 0.722. The pair ranks 13th of 15 morphinan pairs, so these two
are each other's nearest neighbour by a wide margin.

The real asymmetry is elsewhere. Naloxone is the least typical profile in the
whole panel (mean disattenuated r of 0.280 to the other 14) and naltrexone the
second least (0.493) - they are the only antagonists - but naloxone sits 0.213
further out than naltrexone. That gap is what produces the opposite-signed
residuals in notebook 02, and it is the thing worth explaining. The original
motivation, "two similar ligands correlate surprisingly little", does not hold.

Of the 291 positions, 11 pass a paired t-test at FDR 0.05 and 2 survive
Bonferroni. Only 4 of the 10 positions previously reported as the largest
absolute differences survive: A177 and Y168 in particular do not, because their
large position means come with the largest within-position spreads in the
comparison. Notebooks 04 and 05 were built on A177, Y168 and N276, and all three
carry a note to that effect.

**The chemistry question.** On the reference specification the partial
correlation is 0.252 with a ligand-level permutation p of 0.081, a jackknife 95%
interval of [-0.20, 0.54], and a leave-one-ligand-out range of 0.10 to 0.27. With
14 ligands the smallest partial correlation detectable at 80% power is about
0.73, so that p-value says almost nothing about whether the effect is real.
Across 450 specifications the sign is positive in 85% of cases, median 0.283,
and 52% reach p < 0.05. Two choices dominate. Removing the leading shared
sensitivity component - the test the hypothesis actually implies - roughly
doubles the median partial correlation and raises the significant share from 40%
to 82%. But adding a single "both molecules are morphinans" indicator to the
controls collapses the median to 0.026, and a binary same-chemotype predictor
performs as well as any fingerprint while physicochemical descriptor distance
carries nothing.

The defensible claim is therefore narrower than the question posed: ligands
sharing the morphinan scaffold have more similar ligand-specific profiles than
efficacy alone predicts, and that is clearest once shared sensitivity is removed.
The stronger claim, that graded chemical similarity predicts profile similarity,
is not supported.

## Limitations

- The chemistry hypothesis and its reference specification were both chosen after
  inspecting these data. Notebook 03's positions come from the residuals of
  notebook 02 fitted to the same data, and its ligand pair was chosen from 105.
  Nothing here is confirmatory.
- Fourteen ligands, six of them morphinans, is too small and too unbalanced to
  separate scaffold class from graded similarity.
- `tp_emax` enters three notebooks as a point value with SEMs of 2.0 to 12.0 on
  a 0-100 scale at n = 6. The bootstraps in sections 1.4.2 and 2.7 propagate that
  error but do not correct for it.
- Effects are normalised functional DMS scores referenced to within-screen
  synonymous variants, not absolute activity, affinity or efficacy.
- The reproduction covers the numerical content of Figure 5. It does not
  reproduce the KDE panels as rendered figures, the R heatmap clustering, or the
  separate position-level PCA.
