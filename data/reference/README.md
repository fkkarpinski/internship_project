# Reference identifiers

`ligand_identifiers.csv` resolves each of the 15 panel ligands to an external
chemical identifier, so that `data/raw/raw_smiles.tsv` can be audited rather
than trusted. It is versioned in this repository because it is small reference
metadata, not research data.

| Column | Meaning |
| --- | --- |
| `ligand` | The name used in `05_ligand_summary.csv` and `raw_smiles.tsv` |
| `common_name` | The name queried at PubChem, where it differs from `ligand` |
| `pubchem_cid` | PubChem compound identifier |
| `inchikey` | Standard InChIKey, including the stereochemistry layer |
| `molecular_formula` | PubChem molecular formula |
| `lookup_method` | `name` if resolved by compound name, `inchikey` if resolved from the structure |
| `source` | The PubChem REST endpoint used |

Retrieved from PubChem on 2026-12-01 via
`https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/{name,inchikey}/.../property/InChIKey,MolecularFormula/CSV`.

Fourteen ligands resolved by name. `C6guano` is a research compound with no
PubChem name entry: its identifier was resolved in the opposite direction, by
submitting the InChIKey computed from the local SMILES, which returned
CID 10363696, `C23H39N5O`,
*N*-[6-(diaminomethylideneamino)hexyl]-*N*-[1-(2-phenylethyl)piperidin-4-yl]propanamide.
That is a guanidino-hexyl fentanyl analogue, consistent with the `fentanyl`
chemotype and with the "C6 guanidine" abbreviation, but the name-to-structure
link rests on that agreement rather than on an independent record.

Section 0.5 of `notebooks/00_data_audit.ipynb` recomputes the InChIKey of every
local SMILES string and compares it with this table, so a silent error in one
structure fails the audit instead of propagating into notebook 02.
