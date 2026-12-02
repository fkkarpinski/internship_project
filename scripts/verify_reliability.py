"""Independent re-computation of measurement reliability, disattenuated
correlations and per-position naloxone-naltrexone tests.

Deliberately does not import the project package, so that it checks
notebook 00 and 03 rather than repeating them. Reads data/raw/, writes
results/verify_reliability/.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "verify_reliability"
OUT.mkdir(parents=True, exist_ok=True)
SEED, N_REP, N_BOOT = 20261202, 200, 2000

v = pd.read_csv(ROOT / "data/raw/01_variant_scores.csv", low_memory=False)
lig = pd.read_csv(ROOT / "data/raw/05_ligand_summary.csv").set_index("ligand")
L = [c[:-7] for c in v.columns if c.endswith("_effect") and c not in ("surface_effect", "NoLigand_effect")]
assert len(L) == 15, L
E_COLS = [f"{x}_effect" for x in L]
coh = v[(v.type == "missense") & v.position.between(65, 355)].dropna(subset=E_COLS).copy()
assert len(coh) == 5519 and coh.position.nunique() == 291
coh = coh.sort_values(["position", "mutation"]).reset_index(drop=True)
Y = coh[E_COLS].to_numpy()
pos = coh.position.to_numpy()
upos, pos_idx = np.unique(pos, return_inverse=True)
groups = [np.flatnonzero(pos_idx == k) for k in range(len(upos))]

def half_means(rng):
    """Random within-position split; returns (291 x 15) means for halves A and B."""
    A = np.empty((len(groups), len(L))); B = np.empty_like(A)
    for k, g in enumerate(groups):
        p = rng.permutation(g); h = len(p) // 2
        A[k] = Y[p[:h]].mean(0); B[k] = Y[p[h:]].mean(0)
    return A, B

def corr_cols(X, Z):
    X = (X - X.mean(0)) / X.std(0); Z = (Z - Z.mean(0)) / Z.std(0)
    return X.T @ Z / len(X)

rng = np.random.default_rng(SEED)
rel_draws, cross_draws = [], []
for _ in range(N_REP):
    A, B = half_means(rng)
    C = corr_cols(A, B)                       # C[i,j] = corr(lig i half A, lig j half B)
    r_half = np.diag(C)
    rel_draws.append(2 * r_half / (1 + r_half))  # Spearman-Brown
    # cross-half disattenuation: no shared variants between the two halves, so
    # error correlated within a variant cannot inflate the numerator
    Cs = (C + C.T) / 2
    cross_draws.append(Cs / np.sqrt(np.outer(r_half, r_half)))
rel_draws = np.array(rel_draws); cross_draws = np.array(cross_draws)

rel = pd.DataFrame({
    "reliability": np.median(rel_draws, 0),
    "ci_low": np.percentile(rel_draws, 2.5, 0),
    "ci_high": np.percentile(rel_draws, 97.5, 0),
}, index=L)
rel["tp_emax"] = lig.loc[L, "tp_emax"]; rel["efficacy_class"] = lig.loc[L, "efficacy_class"]
rel = rel.sort_values("reliability")
rel.to_csv(OUT / "ligand_reliability.csv", index_label="ligand")

full = pd.DataFrame(np.vstack([Y[g].mean(0) for g in groups]), columns=L)
R = full.corr()
rows = []
for i, a in enumerate(L):
    for j in range(i + 1, len(L)):
        b = L[j]
        ceil = np.sqrt(rel.loc[a, "reliability"] * rel.loc[b, "reliability"])
        cd = cross_draws[:, i, j]
        rows.append(dict(ligand_a=a, ligand_b=b, observed_r=R.loc[a, b], ceiling=ceil,
                         disattenuated_r=R.loc[a, b] / ceil,
                         crosshalf_disattenuated_r=np.median(cd)))
pairs = pd.DataFrame(rows)

# Bootstrap over positions for the naloxone/naltrexone pair (resample the 291
# positions with replacement, re-run one split per draw)
ia, ib = L.index("Naloxone"), L.index("Naltrexone")
bs, bs_cross = [], []
rngb = np.random.default_rng(SEED + 1)
A0, B0 = zip(*[half_means(rngb) for _ in range(50)])
for _ in range(N_BOOT):
    s = rngb.integers(0, len(groups), len(groups)); m = rngb.integers(0, 50)
    A, B = A0[m][s], B0[m][s]
    F = full.to_numpy()[s]
    rA = np.corrcoef(A[:, ia], B[:, ia])[0, 1]; rB = np.corrcoef(A[:, ib], B[:, ib])[0, 1]
    relA, relB = 2 * rA / (1 + rA), 2 * rB / (1 + rB)
    bs.append(np.corrcoef(F[:, ia], F[:, ib])[0, 1] / np.sqrt(relA * relB))
    cross = (np.corrcoef(A[:, ia], B[:, ib])[0, 1] + np.corrcoef(B[:, ia], A[:, ib])[0, 1]) / 2
    bs_cross.append(cross / np.sqrt(rA * rB))
bs, bs_cross = np.array(bs), np.array(bs_cross)
pd.DataFrame({"disattenuated_r": bs, "crosshalf_disattenuated_r": bs_cross}).to_csv(
    OUT / "naloxone_naltrexone_bootstrap.csv", index=False)
pairs.to_csv(OUT / "pair_disattenuated_r.csv", index=False)

# Per-position paired t-test on variant-level deltas, BH-FDR over 291 positions
coh["delta"] = coh["Naloxone_effect"] - coh["Naltrexone_effect"]
g = coh.groupby("position")["delta"]
pt = pd.DataFrame({"n": g.size(), "mean_delta": g.mean(), "sd_delta": g.std(ddof=1)})
pt["t"] = pt.mean_delta / (pt.sd_delta / np.sqrt(pt.n))
pt["p"] = 2 * stats.t.sf(pt.t.abs(), pt.n - 1)
pt["q_bh"] = stats.false_discovery_control(pt.p, method="bh")
pt["passes_fdr_0.05"] = pt.q_bh < 0.05
pt["passes_bonferroni_0.05"] = pt.p * len(pt) < 0.05
pt["abs_rank"] = pt.mean_delta.abs().rank(ascending=False).astype(int)
wt = coh.groupby("position")["wildtype"].first()
pt["residue"] = wt + pt.index.astype(int).astype(str)
pt.to_csv(OUT / "position_tests.csv")

# ---------- report ----------
pd.set_option("display.width", 200)
print(rel.round(3).to_string())
nn = pairs[pairs[["ligand_a", "ligand_b"]].apply(set, axis=1) == {"Naloxone", "Naltrexone"}].iloc[0]
print("\nNalox/Naltrex:", nn.to_dict())
print(f"bootstrap disattenuated r: median {np.median(bs):.3f}, 95% CI "
      f"[{np.percentile(bs,2.5):.3f}, {np.percentile(bs,97.5):.3f}], P(>=1) = {(bs>=1).mean():.4f}")
print(f"bootstrap cross-half r: median {np.median(bs_cross):.3f}, 95% CI "
      f"[{np.percentile(bs_cross,2.5):.3f}, {np.percentile(bs_cross,97.5):.3f}]")
mor = lig.chemotype
pairs["both_morph"] = pairs.ligand_a.map(mor).eq("morphinan") & pairs.ligand_b.map(mor).eq("morphinan")
print("\nDisattenuated r: panel median %.3f, morphinan-pair median %.3f, n>=1: %d"
      % (pairs.disattenuated_r.median(), pairs[pairs.both_morph].disattenuated_r.median(), (pairs.disattenuated_r >= 1).sum()))
print("Rank of nal/ntx among 105 pairs by disattenuated r (1=highest):",
      int((pairs.disattenuated_r > nn.disattenuated_r).sum()) + 1)
print(pairs.sort_values("disattenuated_r", ascending=False).head(8).round(3).to_string())
print("rho(reliability, Emax):", stats.spearmanr(rel.reliability, rel.tp_emax, nan_policy="omit"))
print("\nTop-10 by |mean delta|:")
print(pt.sort_values("abs_rank").head(10)[["residue", "mean_delta", "t", "p", "q_bh", "passes_fdr_0.05", "passes_bonferroni_0.05"]].round(4).to_string())
print("\nAll FDR passes:", pt[pt["passes_fdr_0.05"]].sort_values("p")["residue"].tolist())
print("Bonferroni passes:", pt[pt["passes_bonferroni_0.05"]]["residue"].tolist())
print("corr(nal delta-error proxy): corr of variant-level SE-scaled residuals nal vs ntx:",
      round(np.corrcoef(coh.Naloxone_effect - coh.groupby('position').Naloxone_effect.transform('mean'),
                        coh.Naltrexone_effect - coh.groupby('position').Naltrexone_effect.transform('mean'))[0,1], 3))
