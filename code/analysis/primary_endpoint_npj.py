"""Primary endpoint of the npj Precision Oncology manuscript.

Spearman correlation between ex vivo viability at 48 h and RECIST best response
(CR > PR > SD > PD) across the 13 matched courses in pairs_npj.csv. Reported with the
sign chosen so that a positive rho means lower ex vivo viability accompanied better response.

  95% CI  patient-level cluster bootstrap, the same resampling as make_fig3_v5.py
          (4000 resamples, seed 20260818), so the two scripts cannot disagree
  exact p each patient's block of outcomes permuted between patients contributing the same
          number of courses; every such permutation is enumerated
"""
import itertools
import numpy as np, pandas as pd
from scipy import stats

SEED, B = 20260818, 4000
p = pd.read_csv("pairs_npj.csv")
X = -p.mts_pct_of_control.to_numpy(float)       # lower viability = larger X
Y = p["rank"].to_numpy(float)                   # CR 3, PR 2, SD 1, PD 0
g = p.study_id.to_numpy()
ids = list(dict.fromkeys(g))
idx = [np.flatnonzero(g == i) for i in ids]

rho = stats.spearmanr(X, Y)[0]

picks = np.random.default_rng(SEED).integers(0, len(ids), size=(B, len(ids)))
out = []
for b in range(B):
    sel = np.concatenate([idx[k] for k in picks[b]])
    if len(np.unique(X[sel])) < 2 or len(np.unique(Y[sel])) < 2:
        continue
    out.append(stats.spearmanr(X[sel], Y[sel])[0])
lo, hi = np.percentile(out, [2.5, 97.5])

blk = {i: Y[g == i] for i in ids}
size_class = {}
for i in ids:
    size_class.setdefault(len(blk[i]), []).append(i)
obs = abs(rho); hits = total = 0
for combo in itertools.product(*[itertools.permutations(v) for v in size_class.values()]):
    mp = {}
    for v, pm in zip(size_class.values(), combo):
        mp.update(zip(v, pm))
    yy = np.empty_like(Y)
    for i in ids:
        yy[g == i] = blk[mp[i]]
    total += 1
    hits += abs(stats.spearmanr(X, yy)[0]) >= obs - 1e-12

print(f"primary endpoint: {len(p)} courses, {len(ids)} patients")
print(f"primary endpoint: rho={rho:+.4f}  CI {lo:+.4f} to {hi:+.4f}  "
      f"exact p={hits / total:.4f} ({hits}/{total} permutations)")
