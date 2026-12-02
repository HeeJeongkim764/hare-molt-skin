"""근연종 어구티 DNA 비교 그림 (fig7–fig9). 그림 안 글자는 영어."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402
from matplotlib.patches import FancyArrow, Patch, Rectangle  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

from . import agouti_dna as A  # noqa: E402
from .figures import GRID, TEXT, TEXT2  # noqa: E402  (공통 rcParams 적용)

BROWN, WHITE = "#f47230", "#257de0"          # 겨울 갈색 / 겨울 흰색 (발현 분석의 B / W 색과 같음)
GENO = {"WW": WHITE, "BW": "#b8b8b8", "BB": BROWN}
POP_COL = {"WA": "#4a4a4a", "OR": "#9a9a9a", "MT": "#d4d4d4"}
LINEAGE = {"jackrabbit": "#7b4fd0", "jackrabbit-like": "#c3a6ef", "boreal": "#00a383", "outgroup": "#999999"}
LINEAGE_LABEL = {"jackrabbit": "black-tailed jackrabbit", "jackrabbit-like": "snowshoe, jackrabbit-like mtDNA",
                 "boreal": "snowshoe, boreal mtDNA"}


def _col_of(pos, x):
    return int(np.abs(pos - x).argmin())


def fig7_agouti(ag, tract_hit, path):
    pos, H, groups, s = ag["pos"], ag["H"], ag["groups"], ag["samples"]
    brown_type = (H[:, groups == "brown"].mean(1) >= H[:, groups == "white"].mean(1)).astype(np.int8)
    M = (H == brown_type[:, None]).astype(int).T            # 하플로타입 × 위치, 1 = 갈색 무리에 흔한 대립유전자
    order = [i for i in ag["upgma_order"] if groups[i] == "brown"] + [i for i in ag["upgma_order"] if groups[i] == "white"]
    pops = np.repeat(s["population"].values, 2)

    fig = plt.figure(figsize=(13, 9.2))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.35, 1], width_ratios=[1.5, 0.9, 1.1], hspace=0.55, wspace=0.38)
    ax = fig.add_subplot(gs[0, :])
    ax.imshow(M[order], aspect="auto", interpolation="nearest", cmap=ListedColormap(["#ececec", "#3a3a3a"]),
              extent=(-0.5, len(pos) - 0.5, len(order) - 0.5, -0.5))
    # 왼쪽 띠: 무리, 개체군
    for k, i in enumerate(order):
        ax.add_patch(Rectangle((-14, k - 0.5), 6, 1, color=BROWN if groups[i] == "brown" else WHITE, clip_on=False, lw=0))
        ax.add_patch(Rectangle((-7, k - 0.5), 6, 1, color=POP_COL.get(pops[i], "#cccccc"), clip_on=False, lw=0))
    ax.set_xlim(-0.5, len(pos) - 0.5)
    nb = int((groups == "brown").sum())
    ax.axhline(nb - 0.5, color="white", lw=2)
    ax.set_yticks([nb / 2, nb + (len(order) - nb) / 2])
    ax.set_yticklabels([f"winter-brown\nhaplotypes\n(n={nb})", f"winter-white\nhaplotypes\n(n={len(order) - nb})"])
    ax.tick_params(axis="y", pad=34, length=0)
    targets = np.arange(5.3e6, 5.85e6, 0.1e6)
    ax.set_xticks([_col_of(pos, x) for x in targets])
    ax.set_xticklabels([f"{x / 1e6:.1f}" for x in targets])
    ax.set_xlabel("variant sites in genome order (chr4 position, Mb; columns not to scale)")
    asip_c = _col_of(pos, (A.ASIP["start"] + A.ASIP["end"]) / 2)
    focal_c = _col_of(pos, A.FOCAL_SITE)
    for c in (asip_c, focal_c):
        ax.plot([c, c], [-0.5, len(order) - 0.5], color="#00a383", lw=1.2, ls=(0, (3, 2)))
    ax.text(asip_c - 1, -11, "ASIP gene", ha="right", va="bottom", fontsize=8.5, color=TEXT)
    ax.text(focal_c + 1, -11, "colour-associated site", ha="left", va="bottom", fontsize=8.5, color=TEXT)
    if len(tract_hit):
        a, b = _col_of(pos, tract_hit.iloc[0]["start"]), _col_of(pos, tract_hit.iloc[0]["end"])
        ax.plot([a, b], [-4, -4], color=LINEAGE["jackrabbit"], lw=5, clip_on=False, solid_capstyle="butt")
        ax.text(a - 2, -4, "jackrabbit introgression tract (209 kb, WA genome)", ha="right", va="center",
                fontsize=8.5, color=TEXT)
    ax.set_ylim(len(order) - 0.5, -14)
    ax.set_title("A  Agouti region: 212 haplotypes from 106 snowshoe hares", loc="left", pad=8)
    leg = [Patch(color="#3a3a3a", label="allele typical of brown group"),
           Patch(color="#ececec", label="allele typical of white group")] + \
          [Patch(color=c, label=f"{p} hares") for p, c in POP_COL.items()]
    ax.legend(handles=leg, ncol=5, loc="upper center", bbox_to_anchor=(0.5, -0.17), fontsize=8.5, handlelength=1)
    for sp in ax.spines.values():
        sp.set_visible(False)

    # B. EHH
    ax = fig.add_subplot(gs[1, 0])
    e = ag["ehh"]
    for allele, col in (("brown", BROWN), ("white", WHITE)):
        n = int(ag["ehh_ext"].query("allele == @allele")["n_haplotypes"].iloc[0])
        for side in ("left", "right"):
            d = e[(e["allele"] == allele) & (e["side"] == side)].sort_values("distance")
            ax.step(d["position"] / 1e6, d["ehh"], where="post", color=col, lw=2,
                    label=f"{allele} allele (n={n})" if side == "left" else None)
    ax.axvline(A.FOCAL_SITE / 1e6, color=TEXT2, ls="--", lw=1)
    ax.axhline(0.5, color=GRID, lw=1, zorder=0)
    ax.add_patch(Rectangle((A.ASIP["start"] / 1e6, -0.1), (A.ASIP["end"] - A.ASIP["start"]) / 1e6, 0.05,
                           color=TEXT, clip_on=False))
    ax.annotate("ASIP", (A.ASIP["start"] / 1e6, -0.075), (A.ASIP["start"] / 1e6 - 0.06, -0.075),
                va="center", fontsize=8.5, arrowprops=dict(arrowstyle="-", color=TEXT2, lw=0.8))
    ax.set_ylim(-0.12, 1.03)
    ax.set_xlabel("chr4 position (Mb)")
    ax.set_ylabel("EHH (pairs still identical)")
    ax.set_title("B  Haplotype length around colour site", loc="left")
    ax.legend(loc="upper right", fontsize=8.5)

    # C. diversity
    ax = fig.add_subplot(gs[1, 1])
    div = ag["div"].set_index("measure")
    lab = ["within\nbrown", "within\nwhite", "between\nbrown–white"]
    keys = ["pi_within_brown", "pi_within_white", "dxy_brown_vs_white"]
    vals = [div.loc[k, "estimate"] for k in keys]
    errs = [div.loc[k, "jackknife_se"] for k in keys]
    ax.bar(range(3), vals, yerr=errs, color=[BROWN, WHITE, "#6d6d6d"], width=0.62, capsize=3,
           error_kw=dict(ecolor=TEXT2, lw=1))
    for i, v in enumerate(vals):
        ax.text(i, v + errs[i] + 0.015, f"{v:.3f}", ha="center", fontsize=8.5, color=TEXT)
    ax.set_xticks(range(3))
    ax.set_xticklabels(lab, fontsize=8.5)
    ax.set_ylabel("pairwise difference per variant site")
    ax.set_ylim(0, max(vals) * 1.25)
    ax.set_title("C  Diversity (±jackknife SE)", loc="left")

    # D. genotypes by population
    ax = fig.add_subplot(gs[1, 2])
    gt = ag["gt"].set_index("population")
    y = np.arange(len(gt))[::-1]
    left = np.zeros(len(gt))
    for g in ("WW", "BW", "BB"):
        v = gt[g].values
        ax.barh(y, v, left=left, color=GENO[g], height=0.6, label=g, edgecolor="white", lw=1.5)
        for yi, l, w in zip(y, left, v):
            if w >= 3:
                ax.text(l + w / 2, yi, str(w), ha="center", va="center", fontsize=8.5,
                        color="white" if g != "BW" else TEXT)
        left += v
    ax.set_yticks(y)
    ax.set_yticklabels([f"{p} (n={n})" for p, n in zip(gt.index, gt["n"])])
    ax.set_xlabel("individuals")
    ax.set_title("D  Genotype at colour site", loc="left")
    ax.legend(ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.17), fontsize=8.5, handlelength=1)
    fig.text(0.01, -0.01, "Panel hares (24, chosen by the original study as homozygous winter-white) are included in D, "
             "so frequencies are not random-sample estimates. Data: Jones et al. 2020 Am Nat (Dryad 8gtht76km).",
             fontsize=7.5, color=TEXT2)
    fig.savefig(path)
    plt.close(fig)


def _layout(tree, node, x0, ys, xs, counter=None):
    counter = [0] if counter is None else counter
    if node not in tree:
        ys[node], xs[node] = counter[0], x0
        counter[0] += 1
        return ys[node]
    kids = [(_layout(tree, c, x0 + w, ys, xs, counter), c) for c, w in tree[node]]
    ys[node] = np.mean([k for k, _ in kids])
    xs[node] = x0
    return ys[node]


def fig8_mt_tree(mt, path):
    tree, ind = mt["tree"], mt["ind"].set_index("mt_id")
    start = [c for c, _ in tree["root"] if c != "rabbit"][0]
    ys, xs = {}, {}
    _layout(tree, start, 0.0, ys, xs)
    fig = plt.figure(figsize=(12.5, 11))
    gs = fig.add_gridspec(2, 2, width_ratios=[2.3, 1], height_ratios=[1, 1.3], wspace=0.35, hspace=0.3)
    ax = fig.add_subplot(gs[:, 0])
    stack = [start]
    while stack:
        n = stack.pop()
        if n in tree:
            cy = [ys[c] for c, _ in tree[n]]
            ax.plot([xs[n], xs[n]], [min(cy), max(cy)], color="#8a8a8a", lw=1)
            for c, _ in tree[n]:
                ax.plot([xs[n], xs[c]], [ys[c], ys[c]], color="#8a8a8a", lw=1)
                stack.append(c)
    xmax = max(xs.values())
    for leaf, y in ys.items():
        if leaf in tree:
            continue
        r = ind.loc[leaf]
        ax.scatter(xs[leaf], y, s=28, color=LINEAGE.get(r["mt_lineage"], "#999"), zorder=3, lw=0)
        ax.text(xmax * 1.03, y, leaf, va="center", fontsize=7, color=TEXT)
        if r["genotype_focal"] == r["genotype_focal"] and r["genotype_focal"]:
            nb = int(r["n_brown_alleles_focal"])
            for k, col in enumerate([BROWN] * nb + [WHITE] * (2 - nb)):
                ax.scatter(xmax * 1.42 + k * xmax * 0.035, y, s=20, color=col, lw=0, zorder=3)
    ax.text(xmax * 1.42 + xmax * 0.017, -1.6, "Agouti\ncopies", ha="center", va="bottom", fontsize=8, color=TEXT)
    n_leaf = sum(1 for l in ys if l not in tree)
    ax.set_ylim(n_leaf + 1.5, -2.5)
    ax.set_xlim(-xmax * 0.02, xmax * 1.55)
    ax.plot([0, 0.005], [n_leaf + 0.8] * 2, color=TEXT, lw=1.5)
    ax.text(0.0025, n_leaf + 0.4, "0.005 substitutions/site", ha="center", va="bottom", fontsize=8, color=TEXT)
    ax.set_yticks([])
    ax.set_xticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title("A  Mitochondrial genomes, neighbour-joining tree", loc="left")
    leg = [Line2D([], [], marker="o", ls="", color=c, label=LINEAGE_LABEL[k], markersize=6)
           for k, c in LINEAGE.items() if k in LINEAGE_LABEL]
    leg += [Line2D([], [], marker="o", ls="", color=BROWN, label="Agouti brown allele", markersize=5),
            Line2D([], [], marker="o", ls="", color=WHITE, label="Agouti white allele", markersize=5)]
    ax.legend(handles=leg, loc="upper left", bbox_to_anchor=(0.0, 0.93), fontsize=8.5)
    ax.text(0, -2.2, "rooted with European rabbit (outgroup, not shown)", fontsize=8, color=TEXT2)

    ax = fig.add_subplot(gs[0, 1])
    xt = mt["xtab"]
    wa = xt[xt["population"] == "WA"].set_index("mt_lineage")
    if len(wa):
        y = np.arange(len(wa))[::-1]
        left = np.zeros(len(wa))
        for g in ("WW", "BW", "BB"):
            v = wa[g].values
            ax.barh(y, v, left=left, color=GENO[g], height=0.55, label=g, edgecolor="white", lw=1.5)
            for yi, l, w in zip(y, left, v):
                if w > 0:
                    ax.text(l + w / 2, yi, str(w), ha="center", va="center", fontsize=9,
                            color="white" if g != "BW" else TEXT)
            left += v
        ax.set_yticks(y)
        ax.set_yticklabels([f"{k}\nmtDNA" for k in wa.index])
        ax.set_xlabel("WA hares")
        t = mt["tests"]
        if len(t):
            ax.text(0, -0.75, f"Mann–Whitney p = {t.iloc[0]['p_value']:.2f}\nFisher (carrier) p = {t.iloc[1]['p_value']:.2f}",
                    fontsize=8.5, color=TEXT, va="top")
        ax.set_ylim(-1.4, len(wa) - 0.4)
        ax.legend(ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.22), fontsize=8.5, handlelength=1)
    ax.set_title("B  Agouti genotype by mtDNA lineage", loc="left")
    fig.savefig(path)
    plt.close(fig)


def fig9_tracts(tracts, hit, row, path):
    fig = plt.figure(figsize=(12.5, 5.6))
    gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.35], wspace=0.25)
    ax = fig.add_subplot(gs[0])
    lg = np.log10(tracts["length"])
    bins = np.arange(np.floor(lg.min() * 10) / 10, lg.max() + 0.1, 0.05)
    ax.hist(lg, bins=bins, color="#b9b9b9", edgecolor="white", lw=0.6)
    med = np.log10(row["median_length"])
    ax.axvline(med, color=TEXT2, ls="--", lw=1)
    ax.text(med, ax.get_ylim()[1] * 0.97, f" median {row['median_length'] / 1000:.1f} kb", fontsize=8.5,
            color=TEXT2, va="top")
    if len(hit):
        a = np.log10(row["agouti_tract_length"])
        ax.axvline(a, color=LINEAGE["jackrabbit"], lw=2)
        ax.annotate(f"Agouti tract\n{row['agouti_tract_length'] / 1000:.0f} kb\nrank {row['agouti_tract_rank']} of "
                    f"{row['n_tracts']:,}\n(top {row['agouti_tract_top_percent']:.1f}%)",
                    (a, ax.get_ylim()[1] * 0.45), (a - 0.75, ax.get_ylim()[1] * 0.6), fontsize=8.5, color=TEXT,
                    arrowprops=dict(arrowstyle="-|>", color=TEXT, lw=1))
    ticks = [4, 4.5, 5, 5.5]
    ax.set_xticks(ticks)
    ax.set_xticklabels(["10 kb", "32 kb", "100 kb", "316 kb"])
    ax.set_xlabel("introgression tract length (log scale)")
    ax.set_ylabel("number of tracts")
    ax.set_title("A  Jackrabbit-derived tracts in a winter-brown WA genome", loc="left")

    ax = fig.add_subplot(gs[1])
    chroms = sorted(tracts["chrom"].unique(), key=lambda c: (not c.isdigit(), int(c) if c.isdigit() else 0, c))
    for i, c in enumerate(chroms):
        t = tracts[tracts["chrom"] == c]
        ax.plot([0, t["end"].max() / 1e6], [i, i], color=GRID, lw=5, solid_capstyle="round", zorder=0)
        for r in t.itertuples():
            is_ag = len(hit) and r.chrom == hit.iloc[0]["chrom"] and r.start == hit.iloc[0]["start"]
            ax.plot([r.start / 1e6, max(r.end / 1e6, r.start / 1e6 + 0.25)], [i, i],
                    color=LINEAGE["jackrabbit"] if is_ag else "#6d6d6d", lw=9 if is_ag else 4,
                    solid_capstyle="butt", zorder=3 if is_ag else 2)
    ax.set_yticks(range(len(chroms)))
    ax.set_yticklabels([f"chr{c}" for c in chroms], fontsize=8)
    ax.set_ylim(len(chroms) - 0.4, -0.6)
    ax.set_xlabel("position (Mb; grey bar = extent of tracts on that chromosome)")
    if len(hit):
        i = chroms.index(hit.iloc[0]["chrom"])
        ax.annotate("Agouti", (hit.iloc[0]["end"] / 1e6, i), (hit.iloc[0]["end"] / 1e6 + 12, i + 1.2),
                    fontsize=8.5, color=TEXT, arrowprops=dict(arrowstyle="-|>", color=TEXT, lw=1))
    ax.set_title(f"B  {row['n_tracts']:,} tracts, {row['total_bp'] / 1e6:.1f} Mb in total", loc="left")
    fig.savefig(path)
    plt.close(fig)
