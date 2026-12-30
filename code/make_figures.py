"""Figures 1-4 of the mutually exclusive exon paper.
Usage: python make_figures.py [data folder] [output folder]
All numbers are computed from the project tables."""
import sys
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch
from scipy.special import expit

HERE = Path(__file__).resolve().parent if "__file__" in globals() else Path(".")
T = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parent / "data"
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE.parent / "output"
OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.family": "DejaVu Sans", "text.hinting": "default", "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7, "axes.spines.top": False,
    "axes.spines.right": False, "axes.linewidth": .7, "xtick.major.width": .7, "ytick.major.width": .7,
    "legend.frameon": False, "savefig.dpi": 400, "pdf.fonttype": 42, "axes.titlelocation": "left"})
W = 6.85  # 174 mm, two-column width
TW5, TW3 = "#0F7C7C", "#D9822B"          # 5' twin, 3' twin
AMINO, SYN, INK = "#1F5FA8", "#8A8A8A", "#222222"   # amino-acid-changing, synonymous/3rd position, combined
SW = "#A3246E"
TIS = [("brain", "Brain (GTEx)"), ("vbrain", "Brain (VastDB)"), ("heart", "Heart (GTEx)"), ("muscle", "Muscle (GTEx)")]

P = pd.read_csv(T / "conservation_by_pair.csv")
S = pd.read_csv(T / "swap_pairs.csv")
LR = pd.read_csv(T / "long_read_check.csv")

# ---------- statistics ----------
def counts(cls):
    out = []
    for q, r in P.iterrows():
        for c, cols in cls.items():
            a, b, ea, eb = r[list(cols)]
            if a + b > 0 and ea > 0 and eb > 0: out.append((q, c, a, b, np.log(ea / eb)))
    return pd.DataFrame(out, columns="q c ox oy off".split())

def interaction(D, t, num, B):
    """Conditional binomial model. Returns rate ratio (always used / never used) for `num`, for the
    reference class, and their ratio, each with a gene-bootstrap 95% interval."""
    x = 2 * P[t].values - 1; D = D[np.isfinite(x[D.q.values])]; x0 = x[D.q.values]
    z = (D.c == num).values * 1.; X = np.c_[x0 * (1 - z), x0 * z]; n = (D.ox + D.oy).values
    ox, off = D.ox.values, D.off.values; gi = pd.factorize(P.g.values[D.q.values])[0]; K = gi.max() + 1
    rg = np.random.default_rng(1)
    def fit(w):
        b = np.zeros(2)
        for _ in range(25):
            p = expit(off + X @ b)
            b += np.clip(np.linalg.solve(X.T @ ((w * n * p * (1 - p))[:, None] * X) + 1e-9 * np.eye(2), X.T @ (w * (ox - n * p))), -2, 2)
        return b
    b = fit(np.ones(len(D)))
    bs = np.array([fit(np.bincount(rg.integers(0, K, K), minlength=K)[gi] * 1.) for _ in range(B)])
    e = lambda p, v: (np.exp(p), *np.exp(np.percentile(v, [2.5, 97.5])))
    return dict(n=D.q.nunique(), num=e(b[1], bs[:, 1]), ref=e(b[0], bs[:, 0]), ratio=e(b[1] - b[0], bs[:, 1] - bs[:, 0]))

def slope(t, c, B=2000, drop=()):
    d = P[P[t].notna() & ~P.g.isin(drop)]; x = (2 * d[t] - 1).values; y = (d[f"phyloP100way_{c}_x"] - d[f"phyloP100way_{c}_y"]).values
    gi = pd.factorize(d.g)[0]; K = gi.max() + 1; rg = np.random.default_rng(1)
    g = lambda w: (w * x * y).sum() / (w * x * x).sum()
    bs = [g(np.bincount(rg.integers(0, K, K), minlength=K)[gi]) for _ in range(B)]
    return (len(d), g(np.ones(len(d))), *np.percentile(bs, [2.5, 97.5]))

def used_vs_other(cols, t="brain", keep=None):
    """Values of the more and the less used twin for pairs with a clear main twin (share <0.3 or >0.7)."""
    z = P[(P[t] - .5).abs() > .2]
    if keep: z = z.dropna(subset=keep)
    u = z[t].values > .5
    return z, [(np.where(u, z[c + "_x"], z[c + "_y"]), np.where(u, z[c + "_y"], z[c + "_x"])) for c in cols]

def letter(ax, s, dx=-.18, dy=1.04): ax.text(dx, dy, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="left")
def save(fig, name): fig.savefig(OUT / f"{name}.png", bbox_inches=None); return fig
fmt = lambda v: "%.2f (%.2f–%.2f)" % tuple(v)

# ---------- Figure 1 ----------
def fig1():
    fig = plt.figure(figsize=(W, 4.4))
    a = fig.add_axes([.03, .65, .95, .32]); a.set(xlim=(0, 100), ylim=(0, 30)); a.axis("off")
    letter(a, "a", 0, .93)
    def ex(x, y, w, c, t="", tc="white"): a.add_patch(Rectangle((x, y - 2.2), w, 4.4, fc=c, ec="none", zorder=3)); a.text(x + w / 2, y, t, ha="center", va="center", color=tc, fontsize=7, zorder=4)
    G = "#D5D5D5"; y = 15
    a.plot([4, 43], [y, y], color=INK, lw=.8, zorder=1)
    ex(4, y, 6, G); ex(15, y, 7, TW5); ex(26, y, 7, TW3); ex(37, y, 6, G)
    for x0, x1, s, c in ((10, 15, 1, TW5), (22, 37, 1, TW5), (10, 26, -1, TW3), (33, 37, -1, TW3)):
        m = (x0 + x1) / 2; h = 6 if x1 - x0 > 6 else 3.5
        a.plot([x0, m, x1], [y + s * 2.2, y + s * (2.2 + h), y + s * 2.2], color=c, lw=1)
    a.text(18.5, 24.6, "5′ twin", ha="center", color=TW5); a.text(29.5, 4.2, "3′ twin", ha="center", color="#A85A10")
    a.text(23.5, 29.5, "One gene, two alternative exons", ha="center", va="center", fontsize=8)
    for yy, c, t in ((22, TW5, "mRNA with the 5′ twin"), (7.5, TW3, "mRNA with the 3′ twin")):
        ex(47, yy, 5, G); ex(52, yy, 7, c); ex(59, yy, 5, G); a.text(55.5, yy + 3.9, t, ha="center", fontsize=7)
    a.text(55.5, 16.6, "one or the other, not both", ha="center", va="center", fontsize=7, style="italic")
    a.text(68, 29.5, "Compared within each pair", ha="left", va="center", fontsize=8)
    for yy, h, t in ((22.5, "Use", "junction reads, by tissue"), (14.5, "Evolution", "phyloP; dN, dS (9 mammals)"), (6.5, "People", "missense and synonymous\nvariants in gnomAD")):
        a.text(68, yy, h, fontweight="bold", va="center", fontsize=7); a.text(78, yy, t, va="center", fontsize=7)
    st = np.where(S.strand == "+", 1, -1)
    U = pd.DataFrame({t: np.where(st > 0, S[f"A_share_junction_{t}"], 1 - S[f"A_share_junction_{t}"]) for t in ("brain", "heart", "muscle")})
    call = lambda t: np.where(U[t] >= .7, "A", np.where(U[t] <= .3, "B", np.where(U[t].notna(), "mix", "na")))   # main twin: >=70% / <=30%
    pos = [.075, .295, .515]; info = {}
    for k, (p, t1, t2) in enumerate(zip(pos, ("brain", "brain", "heart"), ("heart", "muscle", "muscle"))):
        ax = fig.add_axes([p, .19, .145, .145 * W / 4.4])
        ok = np.isin(call(t1), ["A", "B", "mix"]) & np.isin(call(t2), ["A", "B", "mix"])
        sw = ok & np.isin(call(t1), ["A", "B"]) & np.isin(call(t2), ["A", "B"]) & (call(t1) != call(t2))
        for x in (0, .7): ax.add_patch(Rectangle((x, .7 - x), .3, .3, fc="#F3E3EC", ec="none", zorder=0))
        ax.plot([0, 1], [0, 1], color="#BBBBBB", lw=.7, zorder=1)
        ax.scatter(U[t1][ok & ~sw], U[t2][ok & ~sw], s=9, fc="none", ec="#5A5A5A", lw=.6, clip_on=False, zorder=3)
        ax.scatter(U[t1][sw], U[t2][sw], s=17, marker="D", fc=SW, ec="white", lw=.4, clip_on=False, zorder=4)
        ax.set(xlim=(-.04, 1.04), ylim=(-.04, 1.04), xticks=[0, .5, 1], yticks=[0, .5, 1], xticklabels=["0", "50", "100"], yticklabels=["0", "50", "100"], xlabel=f"{t1.capitalize()} (%)")
        ax.set_ylabel(f"{t2.capitalize()} (%)", labelpad=1)
        ax.set_title(f"{sw.sum()} of {ok.sum()} pairs switch", fontsize=7); info[t1, t2] = (int(sw.sum()), int(ok.sum()))
        if k == 0: letter(ax, "b", -.46, 1.22); a0 = ax
    fig.text(.367, .505, "Share of the 5′ twin", ha="center", fontsize=8)
    h = [plt.Line2D([], [], ls="", marker="D", mfc=SW, mec="white", ms=5), plt.Line2D([], [], ls="", marker="o", mfc="none", mec="#5A5A5A", ms=3.5)]
    fig.legend(h, ["main twin differs (≥70% vs ≤30%)", "other pairs"], loc="lower left", bbox_to_anchor=(.10, .0), ncols=2, handletextpad=.2)
    # c
    m = pd.DataFrame({t: call(t) for t in U}).apply(lambda r: {"A", "B"} <= set(r), axis=1).values
    H = U[m].copy(); H["g"] = S.gene[m].values; H["A"] = S.exon_A[m].values; H = H.sort_values(["brain", "muscle"]).reset_index(drop=True)
    d = H.g.duplicated(keep=False); H.loc[d, "g"] = [f"{g} {'①②'[i]}" for i, g in enumerate(H.g[d])]
    ax = fig.add_axes([.815, .075, .165, .455]); V = H[["brain", "heart", "muscle"]].values
    cm = matplotlib.colors.LinearSegmentedColormap.from_list("tw", [TW3, "#F7F7F7", TW5]); ax.imshow(V, cmap=cm, vmin=0, vmax=1, aspect="auto")
    for i in range(len(V)):
        for j in range(3):
            v = V[i, j]; ax.text(j, i, "–" if np.isnan(v) else f"{100*v:.0f}", ha="center", va="center", fontsize=7, color="white" if v > .8 else INK)
    ax.set_xticks(range(3), ["Brain", "Heart", "Muscle"]); ax.set_yticks(range(len(V)), [g for g in H.g], style="italic"); ax.tick_params(length=0)
    ax.xaxis.tick_top(); [s.set_visible(False) for s in ax.spines.values()]
    ax.set_xlabel("Share of the 5′ twin (%)", labelpad=4); letter(ax, "c", -.72, 1.06)
    print("fig1", info, len(H)); print(H.round(3).to_string())
    return save(fig, "figure1_twin_exon_use")

# ---------- Figure 2 ----------
def forest(ax, rows, ref, xlabel, colors, markers, labels, off, ticks, lim, log=True):
    ys = np.arange(len(rows))[::-1]
    for k in range(len(colors)):
        for y, r in zip(ys, rows):
            m, lo, hi = r[k]; ax.plot([lo, hi], [y + off[k]] * 2, color=colors[k], lw=1.3, solid_capstyle="butt")
            ax.plot(m, y + off[k], marker=markers[k], color=colors[k], ms=5, mec="white", mew=.4, ls="", label=labels[k] if y == ys[0] else None)
    ax.axvline(ref, color="#999999", lw=.7, ls=(0, (4, 3)), zorder=0)
    if log: ax.set_xscale("log")
    ax.set_xlim(*lim); ax.set_xticks(ticks, [f"{t:g}" for t in ticks]); ax.minorticks_off(); ax.set_ylim(-.55, len(rows) - .45); ax.set_xlabel(xlabel)

def pairplot(ax, more, less, ticks, lim, f, color, better_low):
    x, y = f(less), f(more); ax.plot(f(np.array(lim)), f(np.array(lim)), color="#BBBBBB", lw=.7, zorder=1)
    ax.scatter(x, y, s=10, fc=color, ec="white", lw=.3, alpha=.8, zorder=3, clip_on=False)
    l = f(np.array(lim)); pad = .03 * (l[1] - l[0]); ax.set_xlim(l[0] - pad, l[1] + pad); ax.set_ylim(l[0] - pad, l[1] + pad)
    ax.set_xticks(f(np.array(ticks)), [f"{t:g}" for t in ticks]); ax.set_yticks(f(np.array(ticks)), [f"{t:g}" for t in ticks]); ax.set_aspect("equal")

TOP3 = ("RPE", "FGFR3", "PFKP")   # most influential genes in the dN/dS analysis
LIM = (1.15, 11)   # upper axis limits for dN and dS in the codeml version (main figure)
def codeml_table():
    """Tree-wide codeml counts (M0, F3x4), one row per row of P; pairs without a fit or with dS > 10 are blank."""
    c = pd.read_csv(T / "codeml_by_pair.csv"); assert (c.A.values == P.A.values).all() and (c.B.values == P.B.values).all()
    bad = c.dS_main_x.isna() | c.dS_main_y.isna() | (c[["dS_main_x", "dS_main_y"]].max(axis=1) > 10)
    k = {f"{n}_{s}": c[f"{n}_main_{s}"].mask(bad) for s in "xy" for n in ("Nd", "Sd", "N", "S")}
    return pd.DataFrame({f"cm{n}_{s}": k[f"{n}_{s}"] for s in "xy" for n in ("Nd", "Sd", "N", "S")}, index=P.index)

def fig2(method="codeml"):
    """method: 'counts' (Nei-Gojobori comparisons with human) or 'codeml' (whole tree, model M0)."""
    cm = method == "codeml"; N = ["cmNd", "cmSd", "cmN", "cmS"] if cm else ["Nd", "Sd", "Ns", "Ss"]
    if cm and "cmNd_x" not in P: P[codeml_table().columns] = codeml_table()
    fig = plt.figure(figsize=(W, 5.2)); sq = lambda v: np.sqrt(np.asarray(v, float))
    z, ((nu, no), (su, so), (nsu, nso), (ssu, sso)) = used_vs_other(N, keep=[N[0] + "_x"])
    dNu, dNo, dSu, dSo = nu / nsu, no / nso, su / ssu, so / sso
    print("fig2c", len(z), z.g.nunique(), "dN lower/higher/tie", (dNu < dNo).sum(), (dNu > dNo).sum(), (dNu == dNo).sum(), "dS", (dSu < dSo).sum(), (dSu > dSo).sum(), (dSu == dSo).sum(), "max", dNu.max(), dNo.max(), dSu.max(), dSo.max())
    x0 = [.085, .375]; axs = [fig.add_axes([x, .115, .22, .22 * W / 5.2]) for x in x0]
    tn, ln, ts, ls = ([0, .05, .2, .5, 1], LIM[0], [0, .5, 2, 4, 8], LIM[1]) if cm else ([0, .01, .05, .1, .2], .31, [0, .02, .1, .2, .4], .57)
    pairplot(axs[0], dNu, dNo, tn, [0, ln], sq, AMINO, True); pairplot(axs[1], dSu, dSo, ts, [0, ls], sq, SYN, True)
    for ax, u, o, t in ((axs[0], dNu, dNo, "Amino-acid changes (dN)"), (axs[1], dSu, dSo, "Synonymous changes (dS)")):
        ax.set_xlabel("Less used twin (brain)"); ax.set_ylabel("More used twin (brain)", labelpad=2); ax.set_title(t)
        ax.text(.03, .97, f"faster in {(u > o).sum()}", transform=ax.transAxes, va="top", fontsize=7); ax.text(.99, .07, f"slower in {(u < o).sum()}", transform=ax.transAxes, ha="right", fontsize=7)
    letter(axs[0], "c", -.36, 1.08)
    # b
    D = counts({c: (N[k] + "_x", N[k] + "_y", N[k + 2] + "_x", N[k + 2] + "_y") for k, c in enumerate("NS")}); rows = list(TIS)
    R = [interaction(D, t, "N", 1000) for t, _ in TIS]
    if cm:   # pre-specified check: leave out the three most influential genes
        rows.insert(1, ("brain", "Brain (GTEx),\nwithout 3 genes")); R.insert(1, interaction(D[~D.q.map(P.g).isin(TOP3)], "brain", "N", 1000))
    ax = fig.add_axes([.775, .115, .21, .22 * W / 5.2]); forest(ax, [(r["num"], r["ref"], r["ratio"]) for r in R], 1, "Rate, always-used ÷\nnever-used twin", [AMINO, SYN, INK], ["o", "s", "D"], ["dN", "dS", "dN ÷ dS"], [.24, 0, -.24], [.2, .5, 1, 2] if cm else [.1, .2, .5, 1], (.11, 2.4) if cm else (.085, 1.6))
    ax.set_yticks(range(len(R))[::-1], [l if "\n" in l else f"{l}\n{r['n']} pairs" for (_, l), r in zip(rows, R)]); letter(ax, "d", -.62, 1.08); fig.legend(*ax.get_legend_handles_labels(), loc="lower right", bbox_to_anchor=(1.0, .41), ncols=3, handletextpad=0, columnspacing=.6)
    for (t, l), r in zip(rows, R): print("fig2d", method, t, l, r["n"], fmt(r["num"]), fmt(r["ref"]), fmt(r["ratio"]))
    # c
    z, ((pu, po),) = used_vs_other(["phyloP100way_12"]); ax = fig.add_axes([.085, .60, .25, .25 * W / 5.2])
    pairplot(ax, pu, po, [0, 2, 4, 6, 8], [-.5, 9.6], np.asarray, AMINO, False); ax.set_xlabel("Less used twin (brain)"); ax.set_ylabel("More used twin (brain)", labelpad=2); ax.set_title("phyloP, codon positions 1, 2")
    ax.text(.03, .97, f"higher in {(pu > po).sum()}", transform=ax.transAxes, va="top", fontsize=7); ax.text(.98, .03, f"lower in {(pu < po).sum()}", transform=ax.transAxes, ha="right", fontsize=7); letter(ax, "a", -.32, 1.08)
    print("fig2a phyloP", len(z), (pu > po).sum(), min(pu.min(), po.min()), max(pu.max(), po.max()))
    # d
    Q = [(slope(t, "12"), slope(t, "3")) for t, _ in TIS]; lab = [l for _, l in TIS]
    Q.insert(1, tuple(slope("brain", c, drop=TOP3) for c in ("12", "3"))); lab.insert(1, "Brain (GTEx),\nwithout 3 genes"); ax = fig.add_axes([.52, .60, .28, .25 * W / 5.2])
    forest(ax, [(a[1:], b[1:]) for a, b in Q], 0, "phyloP difference, always-used − never-used twin", [AMINO, SYN], ["o", "s"], ["codon positions 1, 2", "codon position 3"], [.14, -.14], [0, 1, 2], (-.45, 2.6), log=False)
    ax.set_yticks(range(5)[::-1], [l if "\n" in l else f"{l}\n{q[0][0]} pairs" for l, q in zip(lab, Q)]); letter(ax, "b", -.44, 1.08); ax.legend(loc="upper left", bbox_to_anchor=(1.03, 1.0), handletextpad=0)
    for t, q in zip(lab, Q): print("fig2b phyloP", t, q[0][0], np.round(q[0][1:], 2), np.round(q[1][1:], 2))
    return save(fig, "figure2_evolution" if cm else "figure2_evolution_counts")

# ---------- Figure 3 ----------
def table_counts(name, cls):
    """Counts per pair, class and (optionally) CpG stratum, in the layout that interaction() reads."""
    d = pd.read_csv(T / name); idx = {k: q for q, k in enumerate(zip(P.g, P.A, P.B))}
    d["q"] = [idx[k] for k in zip(d.g, d.A, d.B)]
    d = d[(d.exp_A > 0) & (d.exp_B > 0) & (d.obs_A + d.obs_B > 0)]
    return pd.DataFrame(dict(q=d.q, c=d[cls], ox=d.obs_A, oy=d.obs_B, off=np.log(d.exp_A / d.exp_B))).reset_index(drop=True)

def fig3():
    fig = plt.figure(figsize=(W, 2.75)); D = table_counts("paired_coding_variants_by_cpg.csv", "cls")
    R = [interaction(D, t, "mis", 2000) for t, _ in TIS]; tk = [.7, .8, .9, 1, 1.1, 1.2]
    ax = fig.add_axes([.155, .22, .25, .60]); forest(ax, [(r["num"], r["ref"]) for r in R], 1, "Variants, always-used ÷\nnever-used twin", [AMINO, SYN], ["o", "s"], ["missense", "synonymous"], [.14, -.14], tk, (.67, 1.24))
    ax.set_yticks(range(4)[::-1], [f"{l}\n{r['n']} pairs" for (_, l), r in zip(TIS, R)]); letter(ax, "a", -.58, 1.10); fig.legend(*ax.get_legend_handles_labels(), loc="lower left", bbox_to_anchor=(.145, .83), ncols=2, handletextpad=0, columnspacing=.8)
    ax = fig.add_axes([.45, .22, .20, .60]); forest(ax, [(r["ratio"],) for r in R], 1, "Missense ratio ÷\nsynonymous ratio", [INK], ["D"], [None], [0], [.7, .8, .9, 1, 1.2], (.66, 1.24)); ax.set_yticks(range(4)[::-1], [""] * 4); letter(ax, "b", -.10, 1.10)
    for y, r in zip(range(4)[::-1], R): ax.text(.68, y + .2, fmt(r["ratio"]), fontsize=7, va="bottom")
    for (t, _), r in zip(TIS, R): print("fig3", t, r["n"], fmt(r["num"]), fmt(r["ref"]), fmt(r["ratio"]))
    ax = fig.add_axes([.81, .22, .175, .60]); r = interaction(table_counts("paired_missense_by_conserved_residue.csv", "residue"), "brain", "conserved", 1000); V = [r["num"], r["ref"], r["ratio"]]; print("fig3c", r["n"], *map(fmt, V))
    for y, (m, lo, hi), c, mk in zip((2, 1, 0), V, (AMINO, AMINO, INK), ("o", "o", "D")):
        ax.plot([lo, hi], [y, y], color=c, lw=1.3); ax.plot(m, y, mk, color=c, mfc="white" if y == 1 else c, ms=5, mew=1.1)
    ax.axvline(1, color="#999999", lw=.7, ls=(0, (4, 3)), zorder=0); ax.set_xscale("log"); ax.minorticks_off(); ax.set(xlim=(.54, 1.45), ylim=(-.55, 2.55)); ax.set_xticks([.6, .8, 1, 1.2, 1.4], ["0.6", "0.8", "1", "1.2", "1.4"])
    ax.set_yticks([2, 1, 0], ["Unchanged\nin mammals", "Changed\nin mammals", "Unchanged ÷\nchanged"]); ax.set_xlabel("Missense, always-used\n÷ never-used twin"); ax.set_title("Brain (GTEx), by residue", fontsize=7); letter(ax, "c", -.72, 1.10)
    return save(fig, "figure3_human_variants")

# ---------- Figure 4 ----------
def wilson(k, n, z=1.96):
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d; return max(0, c - h), min(1, c + h)

def fig4():
    fig = plt.figure(figsize=(W, 5.0)); a = fig.add_axes([.03, .52, .94, .45]); a.axis("off"); a.set(xlim=(47663300, 47669800), ylim=(0, 30)); letter(a, "a", 0, .93)
    E = {"25": (47663677, 47663734), "26": (47664885, 47664975), "27": (47665942, 47666032), "28": (47669215, 47669417)}; col = {"26": TW5, "27": TW3}; y = 21
    a.plot([47663677, 47669417], [y, y], color=INK, lw=.8, zorder=1)
    for k, (s, e) in E.items():
        a.add_patch(Rectangle((s, y - 1.6), e - s + 1, 3.2, fc=col.get(k, "#9A9A9A"), ec="none", zorder=3))
    for (p, q), s, c in (((E["25"][1], E["26"][0]), 1, TW5), ((E["26"][1], E["28"][0]), 1, TW5), ((E["25"][1], E["27"][0]), -1, TW3), ((E["27"][1], E["28"][0]), -1, TW3)):
        if s > 0: a.plot([p, (p + q) / 2, q], [y + 1.6, y + 5, y + 1.6], color=c, lw=1)
        else: a.plot([p, (p + q) / 2, q], [y - 1.6, y - 4.4, y - 1.6], color=c, lw=1)
    a.text(47663705, y + 2.6, "25", ha="center", fontsize=7); a.text(47669316, y + 2.6, "28", ha="center", fontsize=7)
    a.text(47664930, y + 2.6, "26", ha="center", fontsize=7, color=TW5); a.text(47665987, y + 4.0, "27", ha="center", fontsize=7, color="#A85A10")
    a.text(47666700, 29.2, "PHKB", style="italic", ha="center", va="center", fontsize=8); a.plot([47668917, 47669417], [15.2, 15.2], color=INK, lw=1.2); a.text(47669167, 13.0, "500 bp", ha="center", va="center", fontsize=7)
    # zooms: x scale 26 plot-units per bp
    var = {"26": [(47664891, 47664901, "2751289", "11-bp deletion"), (47664969, 47664970, "3696175", "1-bp insertion"), (47664976, 47664976, "2775476", "splice donor")],
           "27": [(47665940, 47665940, "1424135", "splice acceptor"), (47665970, 47665974, "3001696", "5-bp deletion"), (47666020, 47666020, "1070588", "1-bp deletion"), (47666027, 47666058, "3012240", "32-bp deletion")]}
    ctr = {"26": 47664870, "27": 47668230}; sc = 21; yy = 7.2
    for k in ("26", "27"):
        s, e = E[k]; f = lambda x: ctr[k] + (x - (s + e) / 2) * sc
        a.plot([f(s - 14), f(e + 27)], [yy, yy], color=INK, lw=.8); a.add_patch(Rectangle((f(s - .5), yy - 1.5), (e - s + 1) * sc, 3, fc=col[k], ec="none", zorder=3))
        a.plot([s, f(s - .5)], [y - 1.6, yy + 1.5], color="#AAAAAA", lw=.6, ls=":", zorder=0); a.plot([e, f(e + .5)], [y - 1.6, yy + 1.5], color="#AAAAAA", lw=.6, ls=":", zorder=0)
        a.text(f((s + e) / 2), yy, f"exon {k}, 91 nt", ha="center", va="center", color="white" if k == "26" else INK, fontsize=7, zorder=5)
        lx = {"26": [47664050, 47665150, 47665980], "27": [47666950, 47667750, 47668560, 47669420]}[k]
        for (p, q, i, t), x in zip(var[k], lx):
            m = f((p + q) / 2); a.plot([f(p - .5), f(q + .5)], [yy - 2.1] * 2, color="#B3261E", lw=2, solid_capstyle="butt"); a.plot([m, x], [yy - 2.2, yy - 4.3], color="#B3261E", lw=.7)
            a.text(x, yy - 4.6, f"{t}\n{i}", ha="center", va="top", fontsize=7, linespacing=1.15)
    # b
    L = LR[LR.iloc[:, 0] == "PHKB"].copy(); L.columns = ["g", "lx", "ly", "id", "t", "a", "b", "both", "neither", "lr", "jn", "px", "A", "B"]
    assert {(47664885, 47664975)} == {tuple(map(int, s.split("-"))) for s in L.A}
    L = L.sort_values(["jn"], ascending=False); L = pd.concat([L[L.t == "muscle"], L[L.t == "heart"], L[L.t == "liver"], L[~L.t.isin(["muscle", "heart", "liver"])]]); n = len(L); ys = np.arange(n)[::-1]
    ax = fig.add_axes([.17, .085, .56, .335]); letter(ax, "b", -.25, 1.03)
    for yv, r in zip(ys, L.itertuples()):
        N = r.a + r.b; lo, hi = wilson(r.a, N); ax.plot([100 * lo, 100 * hi], [yv - .17] * 2, color=TW5, lw=1); ax.plot(100 * r.a / N, yv - .17, "o", mfc="white", mec=TW5, ms=4.5, mew=1.1, clip_on=False, zorder=4)
        ax.plot(100 * r.jn, yv + .17, "D", color=TW5, ms=4.5, clip_on=False, zorder=4); ax.text(1.04, yv, f"{r.a} / {r.b}", transform=ax.get_yaxis_transform(), va="center", fontsize=7)
    if n: ax.axhspan(ys[2] - .5, ys[2] + .5, color="#EFEFEF", zorder=0)
    ax.set_yticks(ys, [t.capitalize() for t in L.t]); ax.set(xlim=(-2, 100), ylim=(-.6, n - .4), xticks=[0, 25, 50, 75, 100], xlabel="Share of exon 26 (%)"); ax.text(1.04, n - .1, "Long reads\nexon 26 / 27", transform=ax.get_yaxis_transform(), va="bottom", fontsize=7)
    h = [plt.Line2D([], [], ls="", marker="D", color=TW5, ms=4.5), plt.Line2D([], [], ls="-", lw=1, color=TW5, marker="o", mfc="white", ms=4.5)]; ax.legend(h, ["GTEx junction reads", "ENCODE long reads, 95% interval"], loc="lower right")
    print("fig4b"); print(L[["t", "a", "b", "lr", "jn"]].round(4).to_string())
    return save(fig, "figure4_PHKB")

if __name__ == "__main__":
    for f in (fig1, fig2, fig3, fig4): f()
