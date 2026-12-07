"""
n2o_xover_network_fit.py
------------------------
Diagnostic least-squares fit of the N2O crossover network: one value per
cruise, solved for all cruises at once, so that value_i / value_j matches every
measured pair offset as closely as possible.

This is NOT the toolbox's per-cruise "weighted mean offset", which averages one
cruise's offsets against its references while treating each reference as
correct. Here the references' own offsets are solved for at the same time.
The Atlas applies no corrections; this is a diagnostic only.

Method
  * Work in logs: ln(offset_ij) = a_i - a_j, sigma_ij = sd_ij / offset_ij.
  * Each unordered pair enters once. When both directions were run
    (A vs B and B vs A), they are combined as an inverse-variance mean of
    ln(offset_AB) and -ln(offset_BA), keeping the mean sigma (the two runs
    share most of their data, so they are not independent).
  * The basins are not connected by any crossover, so each basin is solved
    separately, with one anchor cruise held at 1.
  * Uncertainties come from (A^T W A)^-1, scaled up by the reduced chi-square
    when it exceeds 1 (i.e. when the network doesn't close within the sds).

Input: figures/N2O_crossover_pairs.csv from plot_n2o_xover_summary.py
(only rows with chosen_run True and excluded False are used).

Usage:
  python n2o_xover_network_fit.py [--pairs CSV] [--all-pairs] [--p16s-bonnie]
    --all-pairs    keep crossovers that rest on one station of either cruise,
                   and the discounted P02E vs P03E pair
    --p16s-bonnie  scale the P16S 2014 pairs by 1.016 (Bonnie's version) until
                   the P16S crossovers are rerun
"""

import argparse
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))

# Anchor for each connected group: the first PMEL cruise in this list that the
# group contains. The Atlantic splits into two groups with no crossover between
# them (A16N 2013/2023, OVIDE, A17 | A10, A16S 2013, A13.5 2010).
ANCHOR_PRIORITY = ["33RO20130803",   # A16N 2013
                   "33RO20131223",   # A16S 2013
                   "33RO20161119",   # P18 2016
                   "33RO20180423"]   # I07N 2018
BASIN = {"Atlantic": {"33RO20100308", "33RO20110926", "29AH20120622", "29HE20130320",
                      "33RO20130803", "33RO20131223", "325020210316", "325020210420",
                      "33RO20230306", "33RO20230413"},
         "Indian": {"33RO20180423", "325020190403", "49NZ20191205", "33RR20230722"}}
DISCOUNT = {frozenset({"33RR20220613", "49NZ20051031"})}  # P02E vs P03E (QC report §4.1)
P16S = "320620140320"


def load(path, all_pairs, p16s_bonnie):
    df = pd.read_csv(path, dtype={"expocode": str, "reference": str})
    df = df[df.chosen_run & ~df.excluded].copy()
    if not all_pairs:
        single = (df.n_stations_cruise == 1) | (df.n_stations_ref == 1)
        disc = df.apply(lambda r: frozenset({r.expocode, r.reference}) in DISCOUNT, axis=1)
        df = df[~single & ~disc]
    if p16s_bonnie:
        df.loc[df.expocode == P16S, "offset"] *= 1.016
        df.loc[df.reference == P16S, "offset"] /= 1.016
    df["y"] = np.log(df.offset)
    df["s"] = df.sd / df.offset
    # combine the two directions of each pair, oriented i < j
    rows = []
    for key, g in df.groupby(df.apply(lambda r: tuple(sorted((r.expocode, r.reference))), axis=1)):
        i, j = key
        y = np.where(g.expocode == i, g.y, -g.y)
        w = 1 / g.s.values ** 2
        rows.append(dict(i=i, j=j, y=np.sum(w * y) / w.sum(), s=g.s.mean(), n_runs=len(g),
                         label_i=g.cruise.iloc[0] if g.expocode.iloc[0] == i else g.ref_cruise.iloc[0],
                         label_j=g.ref_cruise.iloc[0] if g.expocode.iloc[0] == i else g.cruise.iloc[0]))
    return pd.DataFrame(rows), df


def components(pairs):
    adj = {}
    for r in pairs.itertuples():
        adj.setdefault(r.i, set()).add(r.j)
        adj.setdefault(r.j, set()).add(r.i)
    seen, comps = set(), []
    for n in adj:
        if n in seen:
            continue
        stack, comp = [n], set()
        while stack:
            k = stack.pop()
            if k in comp:
                continue
            comp.add(k)
            stack.extend(adj[k] - comp)
        seen |= comp
        comps.append(comp)
    return comps


def solve(pairs, members, anchor):
    cr = sorted(members - {anchor})
    idx = {c: k for k, c in enumerate(cr)}
    sub = pairs[pairs.i.isin(members) & pairs.j.isin(members)].reset_index(drop=True)
    A = np.zeros((len(sub), len(cr)))
    for n, r in sub.iterrows():
        if r.i in idx:
            A[n, idx[r.i]] += 1
        if r.j in idx:
            A[n, idx[r.j]] -= 1
    W = np.diag(1 / sub.s.values ** 2)
    N = A.T @ W @ A
    a = np.linalg.solve(N, A.T @ W @ sub.y.values)
    res = sub.y.values - A @ a
    dof = len(sub) - len(cr)
    chi2 = float(res @ W @ res)
    scale = max(1.0, chi2 / dof) if dof > 0 else 1.0
    cov = np.linalg.inv(N) * scale
    sol = pd.DataFrame({"expocode": cr, "a": a, "se": np.sqrt(np.diag(cov))})
    sol = pd.concat([sol, pd.DataFrame([{"expocode": anchor, "a": 0.0, "se": 0.0}])])
    sol["value"] = np.exp(sol.a)
    sol["value_se"] = sol.value * sol.se
    sub["fit"] = A @ a
    sub["resid_pct"] = 100 * (np.exp(res) - 1)
    sub["resid_sigma"] = res / sub.s
    return sol, sub, chi2, dof


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pairs", default=os.path.join(HERE, "figures", "N2O_crossover_pairs.csv"))
    ap.add_argument("--all-pairs", action="store_true")
    ap.add_argument("--p16s-bonnie", action="store_true")
    ap.add_argument("--out", default=None, help="CSV for the per-cruise values (optional)")
    a = ap.parse_args()

    pairs, raw = load(a.pairs, a.all_pairs, a.p16s_bonnie)
    labels = dict(zip(raw.expocode, raw.cruise)) | dict(zip(raw.reference, raw.ref_cruise))
    out = []
    for comp in components(pairs):
        basin = next((b for b, m in BASIN.items() if comp & m), "Pacific and Southern Ocean")
        anchor = next((c for c in ANCHOR_PRIORITY if c in comp), sorted(comp)[0])
        sol, sub, chi2, dof = solve(pairs, comp, anchor)
        sol["basin"] = basin
        sol["anchor"] = labels.get(anchor, anchor)
        sol["cruise"] = sol.expocode.map(labels)
        out.append(sol)
        print(f"\n== {basin}: anchor {labels.get(anchor)} = 1; {len(sub)} pairs, "
              f"{len(comp)} cruises, chi2/dof = {chi2:.1f}/{dof}"
              + (f" = {chi2/dof:.1f}" if dof else " (no redundancy: fit is exact)"))
        for r in sol.sort_values("value").itertuples():
            print(f"   {r.cruise:14s} {r.value:6.3f} ± {r.value_se:.3f}")
        print("   residuals (measured / fitted - 1):")
        for r in sub.reindex(sub.resid_sigma.abs().sort_values(ascending=False).index).itertuples():
            print(f"     {labels[r.i]:>14s} / {labels[r.j]:<14s} measured {np.exp(r.y):.3f}  "
                  f"fit {np.exp(r.fit):.3f}  resid {r.resid_pct:+5.1f}% ({r.resid_sigma:+.1f} sd)")
    if a.out:
        pd.concat(out)[["basin", "anchor", "cruise", "expocode", "value", "value_se"]].to_csv(a.out, index=False)


if __name__ == "__main__":
    main()
