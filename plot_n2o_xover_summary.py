"""
plot_n2o_xover_summary.py
-------------------------
Summary figure of the pairwise deep-water N2O crossover offsets for the
GO-SHIP N2O Atlas (manuscript §3.1), built from the individual crossover runs
in goshipxovers/<expocode>_N2Oref/ rather than GOSHIP_N2O_crossover_summary.csv.

For each cruise it reads, from one chosen run (depth limit, search radius,
latest date):
  n2o_Xresults.mat  RESULT rows: [offset, stdw, flag, reference decimal year]
  n2o_XID.mat       ID: reference expocodes, same order as RESULT
  n2o/<expo>_vs_<ref>_n2o_figdata.mat   station counts (tt1, tt2), distance

Only folders ending in "_N2Oref" are used. The GLODAP-referenced folders
(bare expocodes) and the numbered folders 1-19 (an older version) are ignored.

Outputs (in --outdir, default ./figures):
  N2O_crossover_offsets.png / .pdf   the figure
  N2O_crossover_pairs.csv            every pair from every run found, with a
                                     column saying whether it is in the figure

Usage:
  python plot_n2o_xover_summary.py [--outdir DIR] [--include-excluded]
"""

import argparse
import glob
import os
import re

import numpy as np
import pandas as pd
import scipy.io as sio
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
XDIR = os.path.join(HERE, "goshipxovers")

# --------------------------------------------------------------------------
# Cruise metadata (QC report §2 and §5)
# --------------------------------------------------------------------------
LABELS = {
    "33RO20100308": "A13.5 2010", "33RO20110926": "A10 2011",
    "29AH20120622": "OVIDE 2012", "29HE20130320": "A17 2013",
    "33RO20130803": "A16N 2013", "33RO20131223": "A16S 2013",
    "325020210316": "A20 2021", "325020210420": "A22 2021",
    "33RO20230306": "A16N 2023 L1", "33RO20230413": "A16N 2023 L2",
    "33H320240201": "A13.5 2024", "33RO20200321": "A13.5 2020",
    "49NZ20051031": "P03E 2005", "49NZ20070724": "P01 2007",
    "320620140320": "P16S 2014", "33RO20150410": "P16N 2015 L1",
    "33RO20150525": "P16N 2015 L2", "096U20160426": "P15S 2016",
    "33RO20161119": "P18 2016", "33RR20220430": "P02W 2022",
    "33RR20220613": "P02E 2022", "320620180309": "S04P 2018",
    "096U20180111": "SR03 2018",
    "33RO20180423": "I07N 2018", "325020190403": "I06S 2019",
    "49NZ20191205": "I08N 2019", "33RR20230722": "I05 2023",
    "325020240221": "I08S 2024", "325020250321": "I09N 2025",
    "33HQ20150809": "ARC01 2015",
}

ATLANTIC = {"33RO20100308", "33RO20110926", "29AH20120622", "29HE20130320",
            "33RO20130803", "33RO20131223", "325020210316", "325020210420",
            "33RO20230306", "33RO20230413", "33H320240201", "33RO20200321"}
PACIFIC = {"49NZ20051031", "49NZ20070724", "320620140320", "33RO20150410",
           "33RO20150525", "096U20160426", "33RO20161119", "33RR20220430",
           "33RR20220613", "320620180309", "096U20180111"}
INDIAN = {"33RO20180423", "325020190403", "49NZ20191205", "33RR20230722",
          "325020240221", "325020250321"}
BASINS = [("Atlantic", ATLANTIC), ("Pacific and Southern Ocean", PACIFIC),
          ("Indian", INDIAN)]

# Analytical method of each cruise (default: shipboard purge-and-trap GC-ECD)
HEADSPACE = {"29AH20120622", "29HE20130320"}
IRMS = {"49NZ20051031", "49NZ20070724", "49NZ20191205", "33HQ20150809"}

def method(expo):
    if expo in IRMS:
        return "Shore-based IRMS"
    if expo in HEADSPACE:
        return "Shore-based headspace GC-ECD"
    return "Shipboard GC-ECD"

# Excluded from the data product (QC report §5.1, §5.3). Left out of the
# figure unless --include-excluded; always written to the CSV.
EXCLUDED = {"325020240221", "325020250321", "33H320240201", "33RO20200321"}

# PMEL reference cruises (Bullister-era PMEL N2O). By default the figure shows
# each other cruise against these, not every pair. A13.5 2010 (experimental N2O)
# and A16N 2023 (after Bullister) are left out of the reference set.
REFERENCES = {"33RO20110926",   # A10 2011
              "33RO20130803",   # A16N 2013
              "33RO20131223",   # A16S 2013
              "33RO20150410",   # P16N 2015 leg 1
              "33RO20150525",   # P16N 2015 leg 2
              "33RO20161119",   # P18 2016
              "33RO20180423"}   # I07N 2018

# Placeholder data, to be rerun (QC report §4.1, §5.2)
PLACEHOLDER = {
    "320620140320": "CCHDO values; rerun with Bonnie's version (x1.016)",
    "49NZ20051031": "rerun on the 13 Nov hydrofiles",
    "49NZ20070724": "rerun on the 13 Nov hydrofiles",
}

# Run to use for each cruise: (depth limit in m, search radius in degrees).
# Default: 1500 m; 2 degrees in the Atlantic, 5 degrees elsewhere.
# If the preferred radius is missing, the smallest radius at that depth is used.
OVERRIDES = {
    "29HE20130320": (1000, 2),    # A17: few deep samples
    "49NZ20051031": (1500, 10),   # P03E: 5 deg rests on station 94 alone
}

def preferred(expo):
    if expo in OVERRIDES:
        return OVERRIDES[expo]
    return (1500, 2) if expo in ATLANTIC else (1500, 5)

STD_FLOOR = 0.01  # the toolbox floors stdw at 0.01 (single-station crossovers)

# --------------------------------------------------------------------------
# Reading
# --------------------------------------------------------------------------
RUN_RE = re.compile(r"(\d+)m_(\d+)degrees$")

def list_runs(expo):
    """{(depth, radius): latest date folder} for one cruise."""
    runs = {}
    base = os.path.join(XDIR, f"{expo}_N2Oref", "XoverRESULTS_DENSITY")
    for rd in glob.glob(os.path.join(base, "*m_*degrees")):
        m = RUN_RE.search(rd)
        if not m:
            continue
        dates = sorted(d for d in glob.glob(os.path.join(rd, "20*"))
                       if os.path.exists(os.path.join(d, "n2o_Xresults.mat")))
        if dates:
            runs[(int(m.group(1)), int(m.group(2)))] = dates[-1]
    return runs

def choose_run(expo, runs):
    depth, radius = preferred(expo)
    if (depth, radius) in runs:
        return (depth, radius)
    same_depth = sorted(k for k in runs if k[0] == depth)
    if same_depth:
        return same_depth[0]
    return sorted(runs)[0] if runs else None

def read_run(expo, folder):
    res = sio.loadmat(os.path.join(folder, "n2o_Xresults.mat"), squeeze_me=True)["RESULT"]
    ids = sio.loadmat(os.path.join(folder, "n2o_XID.mat"), squeeze_me=True)["ID"]
    res = np.atleast_2d(res)
    ids = np.atleast_1d(ids)
    rows = []
    for r, ref in zip(res, ids):
        ref = str(ref).strip()
        n1 = n2 = dist = np.nan
        fd = os.path.join(folder, "n2o", f"{expo}_vs_{ref}_n2o_figdata.mat")
        if os.path.exists(fd):
            f = sio.loadmat(fd, squeeze_me=True, struct_as_record=False)["figdata"]
            n1, n2, dist = f.tt1, f.tt2, f.dis
        rows.append(dict(offset=float(r[0]), sd=float(r[1]), flag=r[2],
                         ref_year=float(r[3]), reference=ref,
                         n_stations_cruise=n1, n_stations_ref=n2,
                         max_dist_km=dist))
    return rows

def collect():
    records = []
    for d in sorted(glob.glob(os.path.join(XDIR, "*_N2Oref"))):
        expo = os.path.basename(d)[: -len("_N2Oref")]
        runs = list_runs(expo)
        chosen = choose_run(expo, runs)
        for (depth, radius), folder in sorted(runs.items()):
            for row in read_run(expo, folder):
                row.update(expocode=expo, depth_m=depth, radius_deg=radius,
                           run_date=os.path.basename(folder),
                           chosen_run=(depth, radius) == chosen)
                records.append(row)
    df = pd.DataFrame(records)
    if df.empty:
        return df
    df = df[np.isfinite(df.offset)]
    df["cruise"] = df.expocode.map(LABELS).fillna(df.expocode)
    df["ref_cruise"] = df.reference.map(LABELS).fillna(df.reference)
    df["method"] = df.expocode.map(method)
    df["ref_method"] = df.reference.map(method)
    df["sd_is_floor"] = np.isclose(df.sd, STD_FLOOR, rtol=0, atol=1e-6)
    df["single_station"] = (df.n_stations_cruise == 1) | (df.n_stations_ref == 1)
    df["excluded"] = df.expocode.isin(EXCLUDED) | df.reference.isin(EXCLUDED)
    df["placeholder"] = (df.expocode.map(PLACEHOLDER).fillna(
        df.reference.map(PLACEHOLDER)).fillna(""))
    return df

# --------------------------------------------------------------------------
# Figure
# --------------------------------------------------------------------------
COLORS = {"Shipboard GC-ECD": "#257de0",
          "Shore-based headspace GC-ECD": "#f47230",
          "Shore-based IRMS": "#00b894"}
MARKERS = {"Shipboard GC-ECD": "o",
           "Shore-based headspace GC-ECD": "s",
           "Shore-based IRMS": "D"}
XLIM = (0.82, 1.18)

# Same font order as niskin (src/niskin/style.py). Copernicus/ESSD want one
# embedded family, as TrueType (pdf.fonttype 42). macOS ships Helvetica Neue
# as a .ttc collection, which matplotlib can't embed as TrueType, so in that
# case the PDF falls back to Type 3 embedding (still embedded, one family).
PREFERRED_FONTS = ("Inter", "Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans")

def pick_font():
    from matplotlib import font_manager as fm
    names = {f.name for f in fm.fontManager.ttflist}
    family = next((f for f in PREFERRED_FONTS if f in names), "DejaVu Sans")
    path = fm.findfont(fm.FontProperties(family=family), fallback_to_default=True)
    fonttype = 3 if path.lower().endswith(".ttc") else 42
    if fonttype == 3:
        print(f"Font {family} is a .ttc collection ({os.path.basename(path)}); "
              "PDF uses Type 3 embedding. Install Inter for TrueType embedding.")
    return family, fonttype

def basin_of(expo):
    for name, members in BASINS:
        if expo in members:
            return name
    return None

KIND_ORDER = {"refcheck": 0, "vsref": 1, "noref": 2, "all": 1}
KIND_LABEL = {"refcheck": "PMEL references", "vsref": "vs PMEL reference",
              "noref": "no PMEL crossover"}

def select_pmel(sel):
    """Each non-reference cruise against the PMEL references it crosses, plus
    one row per pair of references, plus cruises that cross no reference."""
    ref_ref = sel[sel.expocode.isin(REFERENCES) & sel.reference.isin(REFERENCES)].copy()
    # one direction per reference pair: the later cruise against the earlier one
    # (expocodes end in the start date, yyyymmdd)
    ref_ref = ref_ref[ref_ref.expocode.str[-8:] > ref_ref.reference.str[-8:]]
    ref_ref = ref_ref.assign(kind="refcheck")
    vs = sel[~sel.expocode.isin(REFERENCES) & sel.reference.isin(REFERENCES)].assign(kind="vsref")
    orphans = set(sel.expocode) - REFERENCES - set(vs.expocode)
    no = sel[sel.expocode.isin(orphans)].assign(kind="noref")
    return pd.concat([ref_ref, vs, no])

def plot(df, outdir, include_excluded=False, all_pairs=False):
    sel = df[df.chosen_run].copy()
    if not include_excluded:
        sel = sel[~sel.excluded]
    sel["basin"] = sel.expocode.map(basin_of)
    sel = sel.dropna(subset=["basin"])
    sel["year"] = sel.expocode.str[-8:-4].astype(int)
    sel = sel.assign(kind="all") if all_pairs else select_pmel(sel)
    sel["korder"] = sel.kind.map(KIND_ORDER)

    panels = []
    for name, _ in BASINS:
        sub = sel[sel.basin == name].sort_values(["korder", "year", "cruise", "ref_year"])
        if len(sub):
            panels.append((name, sub))

    family, fonttype = pick_font()
    mpl.rcParams.update({
        "font.family": [family],
        "font.size": 8, "axes.linewidth": 0.6,
        "xtick.major.width": 0.6, "ytick.major.width": 0,
        "axes.edgecolor": "#888888", "xtick.color": "#444444",
        "ytick.color": "#222222", "axes.labelcolor": "#222222",
        "pdf.fonttype": fonttype,
        "mathtext.default": "regular",   # subscripts in the text font, as in niskin
    })
    heights = [len(s) + 1.2 for _, s in panels]
    fig, axes = plt.subplots(len(panels), 1, sharex=True,
                             figsize=(7.2, 0.19 * sum(heights) + 1.5),
                             gridspec_kw=dict(height_ratios=heights, hspace=0.12 if all_pairs else 0.32))
    axes = np.atleast_1d(axes)

    for ax, (name, sub) in zip(axes, panels):
        y = np.arange(len(sub))[::-1]
        ax.axvspan(0.97, 1.03, color="#eeeeee", zorder=0, lw=0)
        ax.axvline(1, color="#888888", lw=0.8, zorder=1)
        for yi, (_, r) in zip(y, sub.iterrows()):
            c, mk = COLORS[r.method], MARKERS[r.method]
            hollow = r.single_station or r.sd_is_floor
            x = np.clip(r.offset, *XLIM)
            if XLIM[0] < r.offset < XLIM[1]:
                ax.errorbar(r.offset, yi, xerr=r.sd, fmt="none", ecolor=c,
                            elinewidth=1.2, capsize=0, zorder=2)
                ax.plot(r.offset, yi, mk, ms=5.5, mec=c, mew=1.2,
                        mfc="white" if hollow else c, zorder=3)
            else:  # off-scale: arrow at the edge with the value
                dx = 0.012 if r.offset > XLIM[1] else -0.012
                ax.annotate(f"{r.offset:.2f}", xy=(x, yi), xytext=(x - 3 * dx, yi),
                            ha="right" if dx > 0 else "left", va="center",
                            fontsize=7, color="#444444",
                            arrowprops=dict(arrowstyle="-|>", color=c, lw=1))
        labels = []
        for _, r in sub.iterrows():
            n = ("" if np.isnan(r.n_stations_cruise)
                 else f"  ({int(r.n_stations_cruise)}/{int(r.n_stations_ref)})")
            d1 = "†" if r.expocode in PLACEHOLDER else ""
            d2 = "†" if r.reference in PLACEHOLDER else ""
            extra = f", {r.depth_m} m, {r.radius_deg}°" if (
                (r.depth_m, r.radius_deg) != (1500, 2 if r.expocode in ATLANTIC else 5)) else ""
            labels.append(f"{r.cruise}{d1} vs {r.ref_cruise}{d2}{n}{extra}")
        ax.set_yticks(y)
        ax.set_yticklabels(labels)
        ax.set_ylim(-0.8, len(sub) - 0.2)
        if not all_pairs:  # dotted separators and small labels between groups
            kinds = list(sub.kind)
            for k in range(len(kinds)):
                if k == 0 or kinds[k] != kinds[k - 1]:
                    top = y[k] + 0.5
                    if k > 0:
                        ax.axhline(top, color="#bbbbbb", lw=0.6, ls=":", zorder=1)
                    ax.text(XLIM[1], top - 0.05, KIND_LABEL[kinds[k]], ha="right", va="top",
                            fontsize=6.5, color="#777777", style="italic")
        ax.set_title(name, loc="left", fontsize=8.5, fontweight="bold", pad=3)
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
        ax.grid(axis="x", color="#dddddd", lw=0.5, zorder=0)
        ax.set_axisbelow(True)

    axes[-1].set_xlim(*XLIM)
    axes[-1].set_xlabel("Deep-water N$_2$O offset, cruise / reference "
                        "(multiplicative; ±1 sd)")

    handles = [Line2D([], [], ls="none", marker=MARKERS[m], ms=5.5, mfc=COLORS[m],
                      mec=COLORS[m], label=m) for m in COLORS]
    handles.append(Line2D([], [], ls="none", marker="o", ms=5.5, mfc="white",
                          mec="#666666", label="One station on either side, or sd at the 0.01 floor"))
    fig.legend(handles=handles, loc="upper center", ncol=2, frameon=False,
               fontsize=7, bbox_to_anchor=(0.55, 1.0))

    notes = ["Shaded band: ±3%. (n/m): stations of the cruise / of the reference in the crossover."]
    if not all_pairs:
        notes.append("PMEL references: " + ", ".join(LABELS[e] for e in sorted(
            REFERENCES, key=lambda e: LABELS[e])) + ". Each other cruise is shown against the "
            "references it crosses; cruises crossing none are shown against their own partners.")
    notes += [
             "Default run: $\\sigma_4$ surfaces below 1500 m, stations within 2° (Atlantic) or 5° (elsewhere); other runs labelled."]
    none = sorted(LABELS[d.split("_")[0]] for d in
                  (os.path.basename(p) for p in glob.glob(os.path.join(XDIR, "*_N2Oref")))
                  if d.split("_")[0] not in set(df.expocode) | set(df.reference)
                  and (include_excluded or d.split("_")[0] not in EXCLUDED))
    if none:
        notes.append("No crossover with another N$_2$O cruise: " + ", ".join(none) + ".")
    ph = sorted({(LABELS[e], t) for e, t in PLACEHOLDER.items()
                 if e in set(sel.expocode) | set(sel.reference)})
    if ph:
        notes.append("† Placeholder: " + "; ".join(f"{l}, {t}" for l, t in ph) + ".")
    import textwrap
    notes = [textwrap.fill(t, 125, subsequent_indent="   ") for t in notes]
    nlines = sum(t.count("\n") + 1 for t in notes)
    fig.text(0.02, 0.005, "\n".join(notes), fontsize=6.5, color="#555555",
             ha="left", va="bottom")

    fig.subplots_adjust(left=0.47, right=0.97,
                        top=1 - 0.55 / fig.get_figheight(),
                        bottom=(0.6 + 0.12 * nlines) / fig.get_figheight())
    os.makedirs(outdir, exist_ok=True)
    stem = "N2O_crossover_offsets_allpairs" if all_pairs else "N2O_crossover_offsets"
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(outdir, f"{stem}.{ext}"), dpi=300)
    plt.close(fig)
    return sel

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", default=os.path.join(HERE, "figures"))
    ap.add_argument("--include-excluded", action="store_true",
                    help="also plot cruises excluded from the data product")
    ap.add_argument("--all-pairs", action="store_true",
                    help="plot every pair in both directions (the earlier version) "
                         "instead of each cruise against the PMEL references")
    a = ap.parse_args()

    df = collect()
    shown = plot(df, a.outdir, a.include_excluded, a.all_pairs)
    df["in_figure"] = df.index.isin(shown.index)
    cols = ["cruise", "expocode", "ref_cruise", "reference", "offset", "sd",
            "sd_is_floor", "single_station", "n_stations_cruise", "n_stations_ref", "max_dist_km",
            "depth_m", "radius_deg", "run_date", "chosen_run", "method",
            "ref_method", "excluded", "placeholder", "in_figure"]
    df[cols].sort_values(["expocode", "depth_m", "radius_deg", "reference"]).to_csv(
        os.path.join(a.outdir, "N2O_crossover_pairs.csv"), index=False)
    print(f"{len(df)} pairs read from {df.expocode.nunique()} cruises; "
          f"{len(shown)} shown. Output in {a.outdir}")

if __name__ == "__main__":
    main()
