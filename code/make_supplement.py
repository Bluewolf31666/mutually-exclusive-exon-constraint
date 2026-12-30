"""Supplementary Tables S1-S6 and Figures S1-S2 of the mutually exclusive exon paper.
Usage: python make_supplement.py [data folder] [output folder]
Every statistic is recomputed here from the data folder, except the few marked "reported" in Table S3,
which need codeml itself."""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment, PatternFill, Border, Side
from openpyxl.utils import get_column_letter
from mxe_stats import rows, interaction, multi, slope, sign, boot_weights

HERE = Path(__file__).resolve().parent
T = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parent / "data"
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE.parent / "output"
DN3 = ["PFKP", "RPE", "FGFR3"]
USES = [("brain", "Brain, GTEx"), ("vbrain", "Adult brain, VastDB"), ("heart", "Heart, GTEx"), ("muscle", "Skeletal muscle, GTEx")]
PLAN, SENS, POST = "planned", "planned sensitivity check", "added after the result was known"

P = pd.read_csv(T / "conservation_by_pair.csv"); C = pd.read_csv(T / "codeml_by_pair.csv"); S = pd.read_csv(T / "swap_pairs.csv")
V = pd.read_csv(T / "vastdb_swap_pairs.csv"); W = pd.read_csv(T / "why_tests_by_pair.csv"); N = pd.read_csv(T / "swap_pairs_new_data.csv")
assert (P.A == C.A).all() and (P.B == C.B).all() and (W.g == P.g).all() and (W.misox == P.misox).all()
for d in (S, V, N): d["key"] = d.chrom + ":" + d.exon_A + "|" + d.chrom + ":" + d.exon_B
P["key"] = P.A + "|" + P.B; G = P.g

def length(s): a = s.str.split(":").str[-1].str.split("-", expand=True).astype(int); return a[1] - a[0] + 1

# ------------------------------------------------------------------ Table S1
def table_s1():
    o = S[["gene", "chrom", "strand", "exon_A", "exon_B"]].copy()
    o["length_A"], o["length_B"] = length(S.exon_A), length(S.exon_B)
    o["annotation_A"], o["annotation_B"], o["protein_identity"] = S.A_annotation, S.B_annotation, S.protein_identity
    call = {}
    for t in ("brain", "heart", "muscle", "liver"):
        x = S[f"A_share_junction_{t}"]; o[f"share_A_GTEx_{t}"] = x
        if t != "liver": call[t] = np.select([x >= .7, x <= .3, x.notna()], ["A", "B", "mixed"], "")
    v = V.set_index("key").reindex(S.key)
    for a, b in (("adult_brain", "adult_brain"), ("heart", "heart"), ("muscle", "muscle"), ("liver", "liver")): o[f"share_A_VastDB_{b}"] = v[a].round(3).values
    for t in call: o[f"main_twin_{t}"] = call[t]
    o["main_twin_switches"] = ["yes" if {"A", "B"} <= {call[t][i] for t in call} else "no" for i in range(len(o))]
    k = set(P.key); o["in_variant_and_divergence_analyses"] = ["yes" if q in k else "no" for q in S.key]
    return o

# ------------------------------------------------------------------ Table S2
def codeml_ok(v="main", dsmax=10):
    d = C[[f"dS_{v}_x", f"dS_{v}_y"]]; return d.notna().all(axis=1) & (d.max(axis=1) <= dsmax)

def codeml_rows(v="main", dsmax=10):
    D = rows(C, [("N", f"Nd_{v}_x", f"Nd_{v}_y", f"N_{v}_x", f"N_{v}_y"), ("S", f"Sd_{v}_x", f"Sd_{v}_y", f"S_{v}_x", f"S_{v}_y")], 1e-3)
    return D[D.q.map(codeml_ok(v, dsmax))]

def table_s2():
    al = json.load(open(T / "codeml_alignments.json")); sp = {a["exon_A"] + "|" + a["exon_B"]: sorted(set(a["alignment_A"]) - {"human"}) for a in al}
    o = pd.DataFrame(dict(gene=G, exon_A=P.A, exon_B=P.B, share_A_GTEx_brain=P.brain, share_A_VastDB_adult_brain=P.vbrain, share_A_GTEx_heart=P.heart, share_A_GTEx_muscle=P.muscle, LOEUF=P.loeuf))
    for s, t in (("x", "A"), ("y", "B")): o[f"phyloP100way_codon12_{t}"], o[f"phyloP100way_codon3_{t}"] = P[f"phyloP100way_12_{s}"], P[f"phyloP100way_3_{s}"]
    for s, t in (("x", "A"), ("y", "B")): o[f"phyloP470way_codon12_{t}"], o[f"phastCons100way_codon12_{t}"] = P[f"phyloP470way_12_{s}"], P[f"phastCons100way_12_{s}"]
    o["species_besides_human"] = [len(sp[k]) for k in P.key]; assert (o.species_besides_human == C.n_species).all()
    o["species"] = ["; ".join(x.replace("_", " ") for x in sp[k]) for k in P.key]
    ok = codeml_ok(); o["codeml_status"] = np.select([ok, C.n_species < 3], ["used", "not run: fewer than 3 species"], "excluded: tree-wide dS above 10")
    for s, t in (("x", "A"), ("y", "B")):
        for a, b in (("w", "omega"), ("Nd", "nonsyn_changes"), ("Sd", "syn_changes"), ("N", "nonsyn_sites"), ("S", "syn_sites"), ("dS", "dS")): o[f"codeml_{b}_{t}"] = C[f"{a}_main_{s}"]
    for s, t in (("x", "A"), ("y", "B")):
        for a, b in (("Nd", "nonsyn_changes"), ("Sd", "syn_changes"), ("Ns", "nonsyn_sites"), ("Ss", "syn_sites")): o[f"NeiGojobori_{b}_{t}"] = P[f"{a}_{s}"]
    return o

# ------------------------------------------------------------------ Table S3
def phylop(sel, use="brain", c="12", B=2000, score="phyloP100way"):
    d = P[sel]; return slope(d[use], d[f"{score}_{c}_x"] - d[f"{score}_{c}_y"], d.g, B)

def table_s3():
    a = []
    def ph(label, sel, use, status, score="phyloP100way"):
        x, y = phylop(sel, use, "12", score=score), phylop(sel, use, "3", score=score)
        a.append((label, dict(USES)[use], x[3], *x[:3], *y[:3], status))
    al = pd.Series(True, index=P.index); no = lambda g: ~G.isin(g)
    for u, _ in USES: ph("All pairs", al, u, PLAN)
    ph("LOEUF below 0.6 only", P.loeuf < .6, "brain", POST)
    ph("phyloP470way (mammals) in place of phyloP100way", al, "brain", PLAN, "phyloP470way")
    ph("phastCons100way in place of phyloP100way", al, "brain", PLAN, "phastCons100way")
    for g in DN3: ph(f"Without {g}", no([g]), "brain", POST)
    for u, _ in USES: ph("Without PFKP, RPE and FGFR3", no(DN3), u, POST)
    ph("Without SLC38A12, TTLL9 and RPE (most influence on phyloP)", no(["SLC38A12", "TTLL9", "RPE"]), "brain", POST)
    ph("Without all five genes named above", no(DN3 + ["SLC38A12", "TTLL9"]), "brain", POST)
    a = pd.DataFrame(a, columns=["analysis", "use_measured_in", "pairs", "codon12_difference", "codon12_low95", "codon12_high95", "codon3_difference", "codon3_low95", "codon3_high95", "status"])
    b = []
    def dv(method, label, D, use, status):
        r = interaction(D, P[use], G, "N", 1000); b.append((method, label, dict(USES)[use], r["pairs"], *r["num"], *r["ref"], *r["ratio"], r["p"], status))
    M, NG = "codeml (M0)", "Nei-Gojobori counts"; D = codeml_rows(); gene = lambda D: D.q.map(G)
    for u, _ in USES: dv(M, "Main settings (F3x4)", D, u, PLAN if u == "brain" else SENS)
    dv(M, "F1x4 codon frequencies", codeml_rows("F1x4"), "brain", SENS)
    dv(M, "Other order of cow, dog and horse", codeml_rows("tree2"), "brain", SENS)
    dv(M, "Pairs with 5 or more species", D[D.q.map(C.n_species) >= 5], "brain", SENS)
    dv(M, "Without RPE, FGFR3 and PFKP", D[~gene(D).isin(DN3)], "brain", SENS)
    dv(M, "Without PFKP", D[~gene(D).isin(["PFKP"])], "brain", POST)
    lr = np.minimum(length(P.A), length(P.B)) / np.maximum(length(P.A), length(P.B))
    dv(M, "Twin lengths within twofold", D[D.q.map(lr) >= .5], "brain", POST)
    dv(M, "Kappa fixed at the median (2.96)", codeml_rows("kfix"), "brain", POST)
    dv(M, "No limit on dS", codeml_rows("main", 1e9), "brain", POST)
    E = rows(P, [("N", "Nd_x", "Nd_y", "Ns_x", "Ns_y"), ("S", "Sd_x", "Sd_y", "Ss_x", "Ss_y")])
    for u, _ in USES: dv(NG, "All pairs", E, u, PLAN)
    dv(NG, "Without RPE, FGFR3 and PFKP", E[~gene(E).isin(DN3)], "brain", POST)
    dv(NG, "LOEUF below 0.6 only", E[E.q.map(P.loeuf) < .6], "brain", POST)
    b = pd.DataFrame(b, columns=["method", "analysis", "use_measured_in", "pairs", "nonsyn_ratio", "nonsyn_low95", "nonsyn_high95", "syn_ratio", "syn_low95", "syn_high95", "ratio_of_ratios", "ratio_low95", "ratio_high95", "P", "status"]); b["P"] = [v if v > 0 else "<0.002" for v in b.P]
    j = pd.read_csv(T / "codeml_joined_exons.csv"); c = []
    for s, d in j.groupby("set", sort=False):
        u, l = (d[d.exons == e].iloc[0] for e in ("more used", "less used")); c.append((s.replace(" (post hoc)", ""), int(u.n_pairs), u.w, l.w, u.w / l.w, u.Nd, u.Sd, l.Nd, l.Sd, int(u["cod"]), int(l["cod"]), POST if "post hoc" in s else SENS))
    c = pd.DataFrame(c, columns=["exons_joined", "pairs", "omega_more_used", "omega_less_used", "ratio", "nonsyn_changes_more_used", "syn_changes_more_used", "nonsyn_changes_less_used", "syn_changes_less_used", "codons_more_used", "codons_less_used", "status"])
    ok = codeml_ok(); e = []
    for l, x, y, k, st in (("phyloP100way, codon positions 1 and 2: more used twin higher", P.phyloP100way_12_x, P.phyloP100way_12_y, None, POST), ("codeml dN/dS: more used twin lower", -C.w_main_x, -C.w_main_y, ok, POST), ("Nei-Gojobori dN/dS: more used twin lower", -P.dnds_x, -P.dnds_y, None, POST)):
        k = pd.Series(True, index=P.index) if k is None else k; r = sign(P.brain[k], x[k], y[k]); e.append((l, r["higher"] + r["lower"] + r["equal"], r["higher"], r["lower"], r["equal"], r["p"], st))
    e = pd.DataFrame(e, columns=["comparison_in_pairs_with_a_clear_main_twin_in_brain", "pairs", "as_stated", "opposite", "equal", "sign_test_P", "status"])
    return a, b, c, e

def leave_out():
    """Leave-one-gene-out values and the least favourable series: at each step the gene that supports the result most is removed."""
    d = P[P.brain.notna()]; f = lambda D, c="12", B=0: slope(D.brain, D[f"phyloP100way_{c}_x"] - D[f"phyloP100way_{c}_y"], D.g, B)
    one = pd.DataFrame([(g, f(d[d.g != g])[0], f(d[d.g != g], "3")[0]) for g in d.g.unique()], columns=["gene_left_out", "codon12_difference", "codon3_difference"]).sort_values("codon12_difference")
    D, s = d, [(0, "none", *f(d, B=20000))]
    for i in range(1, 21):
        g = min(D.g.unique(), key=lambda g: f(D[D.g != g])[0]); D = D[D.g != g]; s.append((i, g, *f(D, B=20000)))
    return one, pd.DataFrame(s, columns=["genes_removed", "gene_removed_at_this_step", "codon12_difference", "low95", "high95", "pairs_left"])

# ------------------------------------------------------------------ Table S4
def table_s4():
    Q = pd.read_csv(T / "paired_coding_variants_by_cpg.csv"); R = pd.read_csv(T / "paired_missense_by_conserved_residue.csv"); qi = {k: i for i, k in enumerate(P.key)}
    for d in (Q, R): d["q"] = (d.A + "|" + d.B).map(qi)
    o = pd.DataFrame(dict(gene=G, exon_A=P.A, exon_B=P.B, share_A_GTEx_brain=P.brain, share_A_VastDB_adult_brain=P.vbrain, share_A_GTEx_heart=P.heart, share_A_GTEx_muscle=P.muscle, LOEUF=P.loeuf))
    for c, cl in (("mis", "missense"), ("syn", "synonymous")):
        for cp, cn in ((False, "nonCpG"), (True, "CpG_transition")):
            z = Q[(Q.cls == c) & (Q.cpg == cp)].set_index("q").reindex(range(len(P)))
            for s in "AB": o[f"{cl}_{cn}_observed_{s}"], o[f"{cl}_{cn}_expected_{s}"] = z[f"obs_{s}"].values, z[f"exp_{s}"].values
    for r in ("conserved", "changed"):
        z = R[R.residue == r].set_index("q").reindex(range(len(P)))
        for s in "AB": o[f"missense_{r}_residue_observed_{s}"], o[f"missense_{r}_residue_expected_{s}"] = z[f"obs_{s}"].values, z[f"exp_{s}"].values
    def lt(d, lab): d = d[(d.obs_A + d.obs_B > 0) & (d.exp_A > 0) & (d.exp_B > 0)]; return pd.DataFrame(dict(q=d.q, c=d[lab], ox=d.obs_A, oy=d.obs_B, off=np.log(d.exp_A / d.exp_B)))
    m = []; L = lambda r, k, l: (r["pairs"], *r["num"], *r["ref"], *r["ratio"])
    def two(label, c1, c2, use, D, num, B, status, iv=95, uselab=None, share=None):
        sh = P[use] if share is None else share; r = interaction(D, sh, G, num, B); rr = r if iv == 95 else interaction(D, sh, G, num, B, iv)
        m.append((label, uselab or dict(USES)[use], r["pairs"], c1, *r["num"], c2, *r["ref"], *rr["ratio"], f"{iv}%", status))
    A1 = "comparison rule written after both separate values were known"
    for u, l in USES: two("Missense against synonymous", "missense", "synonymous", u, lt(Q, "cls"), "mis", 2000, A1)
    two("Missense against synonymous, without CpG transitions", "missense", "synonymous", "brain", lt(Q[~Q.cpg], "cls"), "mis", 2000, POST)
    two("Missense against synonymous, CpG transitions only", "missense", "synonymous", "brain", lt(Q[Q.cpg], "cls"), "mis", 2000, POST)
    two("Missense by residue conservation", "residue identical in all mammals", "residue changed", "brain", lt(R, "residue"), "conserved", 1000, PLAN)
    H = rows(W, [("h", "hiox", "hioy", "hiex", "hiey"), ("l", "loox", "looy", "loex", "loey")]); two("Missense by AlphaMissense class", "0.564 or higher", "below 0.34", "brain", H, "h", 2000, PLAN, 98.75)
    H = rows(W, [("d", "diffox", "diffoy", "diffex", "diffey"), ("s", "sameox", "sameoy", "sameex", "sameey")]); H = H[H.q.map(W.id) >= .3]
    two("Missense by residue shared between twins (identity 30% or higher)", "residue differs between twins", "residue is the same", "brain", H, "d", 2000, PLAN, 98.75)
    M = rows(P, [("m", "misox", "misoy", "misex", "misey")]); Y = rows(P, [("m", "synox", "synoy", "synex", "syney")])
    H = M.assign(c=np.where(M.q.map(W.top == "brain"), "b", "o")); two("Missense by tissue of highest gene expression", "brain", "other", "brain", H, "b", 2000, PLAN, 98.75)
    for DD, n, st in ((M, "Missense", PLAN), (Y, "Synonymous", PLAN + " (control)")):
        H = DD.assign(c=np.where(DD.q.map(P.loeuf < .6), "a", "b")); two(f"{n} by gene constraint", "LOEUF below 0.6", "LOEUF 0.6 or higher", "brain", H, "a", 2000, st, 98.75)
    n = N.drop_duplicates("key").set_index("key"); v = V.set_index("key"); ns = lambda c: P.key.map(n[f"A_share_short-read {c}"]).values; vs = lambda c: P.key.map(v[c]).values
    j = []
    def joint(label, l1, l2, x, y, iv, status):
        r = multi(M, np.c_[x, y], G, 2000); q = multi(M, np.c_[x, y], G, 2000, iv); j.append((label, r["pairs"], l1, *r["est"][0], l2, *r["est"][1], *q["ratio"], f"{iv}%", status))
    joint("Brain and heart use", "brain, GTEx", "heart, GTEx", P.brain, P.heart, 95, "rule written after the calculation")
    joint("Brain and muscle use", "brain, GTEx", "skeletal muscle, GTEx", P.brain, P.muscle, 95, "rule written after the calculation")
    joint("Fetal and adult cortex, public RNA-seq", "fetal cortex", "adult motor cortex", ns("brain, fetal cortex"), ns("motor cortex"), 97.5, PLAN + "; result opposite to the prediction")
    joint("Neurons and oligodendrocyte lineage, public RNA-seq", "neurons", "oligodendrocyte lineage", ns("brain, adult neurons"), ns("brain, oligodendrocyte lineage"), 97.5, PLAN)
    joint("Fetal and adult brain, VastDB", "fetal brain", "adult brain", vs("fetal_brain"), vs("adult_brain"), 97.5, PLAN)
    joint("Neurons and oligodendrocytes, VastDB", "neurons", "oligodendrocytes", vs("neuron"), vs("oligo"), 97.5, PLAN)
    q = []; Z = pd.read_csv(T / "paired_splice_variants.csv"); ZZ = rows(Z, [("m", "ox", "oy", "ex", "ey")])
    for t, l, st in (("med", "median over all tissues", PLAN + ", first main test"), ("brain", "brain, GTEx", "planned, reported beside the main test"), ("heart", "heart, GTEx", "planned, reported beside the main test"), ("muscle", "skeletal muscle, GTEx", "planned, reported beside the main test")):
        r = multi(ZZ, Z[t], Z.g, 2000); q.append(("Splice-site variants, LOEUF below 0.6", l, r["pairs"], r["count"], *r["est"][0], st))
    for DD, nme in ((M, "Missense variants"), (Y, "Synonymous variants")):
        r = multi(DD, ns("motor cortex"), G, 2000); q.append((nme, "adult motor cortex, public RNA-seq", r["pairs"], r["count"], *r["est"][0], PLAN))
    m = pd.DataFrame(m, columns=["comparison", "use_measured_in", "pairs", "class_1", "ratio_1", "low95_1", "high95_1", "class_2", "ratio_2", "low95_2", "high95_2", "ratio_1_over_2", "low", "high", "interval_of_last_ratio", "status"])
    j = pd.DataFrame(j, columns=["missense_model_with_two_shares", "pairs", "use_1", "ratio_1", "low95_1", "high95_1", "use_2", "ratio_2", "low95_2", "high95_2", "ratio_1_over_2", "low", "high", "interval_of_last_ratio", "status"])
    q = pd.DataFrame(q, columns=["variants", "use_measured_in", "pairs", "variant_count", "ratio", "low95", "high95", "status"])
    return o, m, j, q

# ------------------------------------------------------------------ Table S5
def table_s5():
    R = pd.read_csv(T / "second_phkb_scan.csv"); D = pd.read_csv(T / "second_phkb_disease_tissue.csv")
    f = lambda s: "; ".join(f"{k}: {v if not isinstance(v, list) else str(v[0]) + ' (' + str(v[1]) + ' reads)'}" for k, v in json.loads(s).items())
    cl = {"low": "share below 10%", "borderline": "share 10 to 20%, not counted", "used": "share 20% or higher", "cannot judge": "affected tissue not measured"}
    o = pd.DataFrame(dict(gene=R.gene, twin_with_variant=R.exon, annotation=R.annotation, ClinVar_variation_ID=R.vid, position_GRCh38=R.pos, ref=R.ref, alt=R.alt, consequence=R.mc.str.replace("_", " "), classification=R.sig.str.replace("_", " "), listed_disease=R.disease.str.replace("_", " ").str.replace("|", "; "),
        share_in_affected_tissue_GTEx=R.use.map(f), other_measurements_of_share=R.other.map(f), result=R["class"].map(cl), review_stars=R.stars, submitting_laboratories=R.n_labs, laboratory=R.labs))
    s = []
    for l, k in (("Loss-of-function variant classified pathogenic or likely pathogenic, in one twin only", R["class"].notna()), ("Share in the affected tissue could be measured", R["class"] != "cannot judge"), ("Share below 10% in every affected tissue", R["class"] == "low"),
                 ("At most one review star, one laboratory and no patient described in the record", (R["class"] == "low") & (R.stars <= 1) & (R.n_labs == 1))): s.append((l, R.vid[k].nunique(), R.gene[k].nunique(), R.pair[k].nunique()))
    s = pd.DataFrame(s, columns=["step", "variants", "genes", "pairs"])
    u = R[R["class"] == "used"].drop_duplicates("vid"); weak = lambda d: int(((d.stars <= 1) & (d.n_labs == 1)).sum()); lo = R[R["class"] == "low"].drop_duplicates("vid")
    e = pd.DataFrame([("Twin with a share below 10% in the affected tissue", weak(lo), len(lo)), ("Twin with a share of 20% or higher", weak(u), len(u))], columns=["group", "at_most_one_star_and_one_laboratory", "variants"])
    j = pd.DataFrame([
        ("PHKB", "2751289, 3696175, 2775476", "Glycogen storage disease IXb", "liver 0.4%", "none", "All criteria met", "Kept as a single example. The gene would not meet the rule if muscle (79%) were counted as an affected tissue. The classifications have not been shown to be wrong."),
        ("LDB3", "3654209, 464289, 4704645, 2720857, 4697472", "Myofibrillar myopathy 4", "skeletal muscle 0.3%", "heart 57% to 65%", "All criteria met", "Not the same pattern. The exon is used in heart, and loss of both copies causes a childhood cardiomyopathy (doi:10.1038/s41431-022-01204-9). The listed disease name, not clearly the classification, disagrees with exon use."),
        ("SCN8A", "413875", "Early infantile epileptic encephalopathy", "adult cortex 8.9%", "fetal cortex 62%; VastDB adult brain 23%", "All criteria met", "Not the same pattern. The disease begins in infancy, when the exon is used more. The fetal value was looked up after the screen."),
        ("SCN8A", "489373, 1163053", "Early infantile epileptic encephalopathy; not provided", "adult cortex 8.9%", "fetal cortex 62%", "Evidence criterion not met", "Two or three review stars and more than one laboratory.")],
        columns=["gene", "ClinVar_variation_IDs", "listed_disease", "share_in_affected_tissue", "share_elsewhere", "screen", "review_after_the_screen"])
    t = D.rename(columns={"disease_tissues": "affected_tissues", "gtex_tissues": "GTEx_tissues_used", "basis": "disease_used_for_the_choice", "unmeasured": "affected_tissue_without_data"})
    return s, j, o, t, e

# ------------------------------------------------------------------ Table S6
def table_s6():
    R = [
     ("Rule 4", "2026-12-25", "Variant counts by exon role", "Splice-site variants, share taken as the median over tissues (first main test)", "95% interval below 1", "0.75 (0.38 to 1.39), 128 variants", "Inconclusive", "Results"),
     ("Rule 5", "2026-12-25", "The splice-site result, including the values by tissue", "Missense variants, brain share", "95% interval below 1, and synonymous variants without an effect of the same size", "0.88 (0.81 to 0.96); synonymous 1.01 (0.91 to 1.11). With CpG strata 0.88 (0.80 to 0.95)", "Met", "Results, Figure 3"),
     ("Rule 6", "2026-12-25", "The missense result", "Missense by AlphaMissense class", "98.75% interval of the ratio excludes 1 (four tests)", "0.77 against 1.03, ratio 0.74 (0.55 to 0.96)", "Met", "Results"),
     ("Rule 6", "2026-12-25", "The missense result", "Missense at residues that differ or agree between twins", "98.75% interval of the ratio excludes 1", "0.87 against 0.79, ratio 1.10 (0.86 to 1.37)", "Not resolved", "Table S4 only"),
     ("Rule 6", "2026-12-25", "The missense result", "Missense in genes expressed most in brain", "98.75% interval of the ratio excludes 1", "0.60 against 0.90, ratio 0.67 (0.46 to 1.59), 12 pairs in the first group", "Not resolved", "Table S4 only"),
     ("Rule 6", "2026-12-25", "The missense result", "Missense in genes with LOEUF below 0.6", "98.75% interval of the ratio excludes 1", "0.76 against 1.01, ratio 0.75 (0.61 to 0.90)", "Met", "Results"),
     ("Rule 7", "2026-12-25", "The result itself: written after the calculation", "Brain against heart, and brain against muscle, in one model", "No claim of a stronger brain effect if the 95% interval includes 1", "0.85 (0.65 to 1.05) and 0.89 (0.74 to 1.01)", "Not resolved", "Results"),
     ("Rule 8", "2026-12-25", "All results above", "Adult motor cortex outside GTEx", "95% interval below 1", "0.87 (0.80 to 0.93)", "Met", "Table S4 only"),
     ("Rule 8", "2026-12-25", "All results above", "Fetal against adult cortex. Prediction: stronger for fetal use", "97.5% interval of the ratio excludes 1", "Ratio 1.36 (1.07 to 1.78)", "Opposite to the prediction", "Results, exploratory"),
     ("Rule 8", "2026-12-25", "All results above", "Neurons against oligodendrocyte lineage. Prediction: stronger for neurons", "97.5% interval of the ratio excludes 1", "Ratio 0.83 (0.70 to 0.97)", "Met", "Table S4 only"),
     ("Rule 10", "2026-12-28", "All results above", "VastDB adult brain share, missense", "95% interval below 1", "0.84 (0.75 to 0.93)", "Met", "Results"),
     ("Rule 10", "2026-12-28", "All results above", "VastDB: fetal against adult brain; neurons against oligodendrocytes", "97.5% interval of the ratio excludes 1", "1.74 (1.26 to 2.56); 0.73 (0.42 to 1.35), 20 pairs", "Same as Rule 8; not resolved", "Results; Table S4 only"),
     ("Rule 11", "2026-12-28", "Both separate values (0.88 and 1.01)", "Missense against synonymous, tested directly", "95% interval below 1. Not counted as new confirmation", "0.88 (0.78 to 0.99)", "Met, close to 1", "Results, Figure 3"),
     ("Rule 11", "2026-12-28", "Human variant results. No divergence data", "dN/dS by Nei-Gojobori counts", "95% interval below 1", "0.39 (0.20 to 0.70)", "Met", "Results"),
     ("Rule 11", "2026-12-28", "Human variant results", "Missense by residue conservation among mammals", "95% interval of the ratio excludes 1", "0.73 (0.58 to 0.95)", "Met", "Results, Figure 3"),
     ("Rule 11, addition", "2026-12-28", "The Nei-Gojobori result", "phyloP100way at codon positions 1 and 2, position 3 as control", "95% interval above 0", "1.57 (0.98 to 2.16); control 0.25 (-0.08 to 0.55)", "Met", "Results, Figure 2"),
     ("Rule 12", "2026-12-28", "The three PHKB variants; counts of loss-of-function variants in LDB3; SNAP25 use in brain", "Screen of all pairs for the PHKB pattern", "Count genes that meet all criteria. No claim about how common without the denominator", "PHKB, LDB3 and SCN8A in 29 measurable pairs. PHKB alone after review", "No widespread pattern", "Results, Table S5"),
     ("Rule 13", "2026-12-28", "The Nei-Gojobori and phyloP results", "dN/dS by codeml, same sequences", "95% interval below 1: holds; includes 1: not resolved. Reported either way", "0.46 (0.24 to 0.93)", "Met, close to 1", "Results, Figure 2"),
     ("Rule 13", "2026-12-28", "The Nei-Gojobori and phyloP results", "codeml without RPE, FGFR3 and PFKP", "Sensitivity check", "0.61 (0.31 to 1.17)", "Not resolved", "Results, Figure 2"),
     ("Rule 13", "2026-12-28", "The Nei-Gojobori and phyloP results", "codeml on joined exons, 55 pairs", "Sensitivity check", "dN/dS 0.210 for more used and 0.210 for less used twins", "No difference", "Results"),
     ("None", "2026-12-28", "All results above", "phyloP without influential genes", "None: a check of a known result", "1.41 (0.83 to 2.02) without PFKP, RPE and FGFR3", "Difference remains", "Results, Figures 2 and S1"),
     ("Rule 1", "2026-12-25", "Number of exons by role", "Splice-site variants in mutually exclusive exons against other less-used exons", "Ratio 0.67 or lower and 95% interval below 1", "0.80 (0.64 to 1.00)", "Inconclusive", "Not in the paper"),
     ("Rule 2", "2026-12-25", "Disagreement between junction reads and pext", "Which of junction reads and pext agrees with long reads", "95% interval above 50%", "80% (68 to 92) with ENCODE long reads; 65% (49 to 79) with other long reads", "Not established", "Not in the paper"),
     ("Rule 9", "2026-12-25", "Low use of the exon in whole muscle", "COL13A1 twin use at the neuromuscular junction", "At least 10 informative reads", "4 informative reads", "Stopped, no conclusion", "Not in the paper")]
    return pd.DataFrame(R, columns=["rule", "date_written", "known_when_the_rule_was_written", "test", "decision_rule", "result", "outcome", "where_reported"])

# ------------------------------------------------------------------ Figures
BLUE, GREY, INK = "#1F5FA8", "#7A7A7A", "#222222"
def style():
    plt.rcParams.update({"font.family": "DejaVu Sans", "text.hinting": "default", "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7.5, "legend.fontsize": 7.5,
        "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .7, "xtick.major.width": .7, "ytick.major.width": .7, "legend.frameon": False, "savefig.dpi": 400, "axes.titlelocation": "left"})
def letter(fig, x, y, s): fig.text(x, y, s, fontsize=10, fontweight="bold", va="top", ha="left")

def figure_s1(s3a, one, gr):
    style(); fig = plt.figure(figsize=(7.0, 5.6)); a = s3a[(s3a.use_measured_in == "Brain, GTEx") & (s3a.analysis.str.startswith("Without") | (s3a.analysis == "All pairs"))]
    lab = {"All pairs": "All pairs", "Without PFKP, RPE and FGFR3": "Without PFKP, RPE, FGFR3", "Without SLC38A12, TTLL9 and RPE (most influence on phyloP)": "Without SLC38A12, TTLL9, RPE", "Without all five genes named above": "Without all five genes"}
    ax = fig.add_axes([.315, .60, .40, .345]); y = np.arange(len(a))[::-1]
    for (c, col, mk, dy, l) in (("codon12", BLUE, "o", .15, "codon positions 1 and 2"), ("codon3", GREY, "s", -.15, "codon position 3 (control)")):
        ax.hlines(y + dy, a[f"{c}_low95"], a[f"{c}_high95"], color=col, lw=1.3); ax.plot(a[f"{c}_difference"], y + dy, mk, color=col, ms=4.8, mec="white", mew=.4, label=l)
    ax.axvline(0, color="#999999", lw=.7, ls=(0, (4, 3)), zorder=0); ax.set_yticks(y, [f"{lab.get(t, t)}  ({n})" for t, n in zip(a.analysis, a.pairs)]); ax.set_xlim(-.4, 2.4); ax.set_ylim(-.6, len(a) - .4)
    ax.set_xlabel("phyloP difference, always-used minus never-used twin"); ax.legend(loc="center left", bbox_to_anchor=(1.02, .5)); letter(fig, .01, .985, "a")
    ax = fig.add_axes([.085, .09, .38, .37]); r = np.arange(1, len(one) + 1)
    ax.plot(r, one.codon12_difference, "o", color=BLUE, ms=3, mew=0); ax.plot(r, one.codon3_difference.values, "s", color=GREY, ms=2.6, mew=0); ax.axhline(0, color="#999999", lw=.7, ls=(0, (4, 3)), zorder=0)
    ax.set_ylim(-.3, 2.3); ax.set_xlim(-1, len(one) + 2); ax.set_xticks([1, 22, 44, 66, 88]); ax.set_xlabel("Gene left out (88, ordered by effect)"); ax.set_ylabel("phyloP difference")
    for i in range(3): ax.annotate(one.gene_left_out.iloc[i], (r[i], one.codon12_difference.iloc[i]), xytext=(9 + 9 * i, .73 + .2 * i), fontsize=7, style="italic", arrowprops=dict(arrowstyle="-", lw=.5, color=INK, shrinkB=2), va="center")
    letter(fig, .01, .50, "b")
    ax = fig.add_axes([.60, .09, .38, .37]); ax.fill_between(gr.genes_removed, gr.low95, gr.high95, color=BLUE, alpha=.18, lw=0); ax.plot(gr.genes_removed, gr.codon12_difference, "-o", color=BLUE, ms=3, lw=1)
    k = gr[gr.low95 <= 0].iloc[0]; ax.axhline(0, color="#999999", lw=.7, ls=(0, (4, 3)), zorder=0); ax.axvline(k.genes_removed, color=INK, lw=.7, ls=":", ymax=.62)
    ax.annotate(f"interval reaches 0\nafter {int(k.genes_removed)} genes", (k.genes_removed, 1.4), ha="center", va="bottom", fontsize=7.5)
    ax.set_ylim(-.3, 2.3); ax.set_xlim(-.5, 20.5); ax.set_xticks([0, 5, 10, 15, 20]); ax.set_xlabel("Genes removed, most supportive first"); ax.set_ylabel("phyloP difference"); letter(fig, .525, .50, "c")
    fig.savefig(OUT / "figureS1_phyloP_without_genes.png"); return fig

def figure_s2(b, c):
    style(); fig = plt.figure(figsize=(7.0, 5.4)); ax = fig.add_axes([.375, .085, .335, .845]); y = 0; yt = []; yl = []
    grp = [("codeml", b[b.method.str.startswith("codeml")]), ("Nei-Gojobori counts", b[b.method.str.startswith("Nei")])]
    for h, d in grp:
        ax.text(-1.10, y, h, transform=ax.get_yaxis_transform(), fontweight="bold", va="center", fontsize=8); y -= 1
        for r in d.itertuples():
            f = r.status != POST; big = r.ratio_high95 > 4
            ax.plot([r.ratio_low95, min(r.ratio_high95, 4)], [y, y], color=BLUE, lw=1.3)
            if big: ax.annotate("", (4.15, y), (3.4, y), arrowprops=dict(arrowstyle="->", color=BLUE, lw=1.3))
            ax.plot(r.ratio_of_ratios, y, "o", ms=5, mfc=BLUE if f else "white", mec=BLUE, mew=1.1)
            ax.text(1.03, y, f"{r.ratio_of_ratios:.2f} ({r.ratio_low95:.2f}–{r.ratio_high95:.2f})", transform=ax.get_yaxis_transform(), va="center", fontsize=7.5); ax.text(1.62, y, str(r.pairs), transform=ax.get_yaxis_transform(), va="center", ha="center", fontsize=7.5)
            yt.append(y); yl.append(r.analysis if r.use_measured_in == "Brain, GTEx" else f"{r.analysis}: {r.use_measured_in}"); y -= 1
        y -= .4
    ax.text(-1.10, y, "codeml, exons joined into one alignment", transform=ax.get_yaxis_transform(), fontweight="bold", va="center", fontsize=8); y -= 1
    for r in c.itertuples():
        ax.plot(r.ratio, y, "D", ms=4.8, mfc=INK if r.status != POST else "white", mec=INK, mew=1.1); ax.text(1.03, y, f"{r.ratio:.2f} ({r.omega_more_used:.3f} vs {r.omega_less_used:.3f})", transform=ax.get_yaxis_transform(), va="center", fontsize=7.5); ax.text(1.62, y, str(r.pairs), transform=ax.get_yaxis_transform(), va="center", ha="center", fontsize=7.5)
        yt.append(y); yl.append({"all clear pairs": "All pairs with a clear main twin", "length within 2-fold": "Twin lengths within twofold", "length within 2-fold, minus PFKP": "Twin lengths within twofold, no PFKP"}[r.exons_joined]); y -= 1
    ax.axvline(1, color="#999999", lw=.7, ls=(0, (4, 3)), zorder=0); ax.set_xscale("log"); ax.set_xlim(.1, 4.2); ax.set_xticks([.125, .25, .5, 1, 2, 4], ["0.125", "0.25", "0.5", "1", "2", "4"]); ax.minorticks_off(); ax.set_ylim(y + .4, .6)
    ax.set_yticks(yt, yl); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); ax.set_xlabel("Nonsynonymous ratio ÷ synonymous ratio")
    ax.text(1.03, .9, "Ratio (95% interval)", transform=ax.get_yaxis_transform(), va="center", fontsize=7.5); ax.text(1.62, .9, "Pairs", transform=ax.get_yaxis_transform(), va="center", ha="center", fontsize=7.5)
    h = [plt.Line2D([], [], ls="", marker="o", mfc=BLUE, mec=BLUE, ms=5), plt.Line2D([], [], ls="", marker="o", mfc="white", mec=BLUE, ms=5)]
    fig.legend(h, ["rule or setting fixed before the run", "added after the result was known"], loc="upper left", bbox_to_anchor=(.0, 1.0), ncols=2, handletextpad=.1, columnspacing=1)
    fig.savefig(OUT / "figureS2_divergence_checks.png"); return fig

# ------------------------------------------------------------------ Workbook
def workbook(sheets, path):
    wb = Workbook(); wb.remove(wb.active); F = lambda **k: Font(name="Arial", size=k.pop("size", 10), **k); fill = PatternFill("solid", fgColor="DCE6F1"); line = Border(bottom=Side(style="thin", color="7F7F7F"))
    for name, title, notes, parts in sheets:
        ws = wb.create_sheet(name); ws["A1"] = title; ws["A1"].font = F(bold=True, size=12); r = 2; widths = {}
        for n in notes: ws.cell(r, 1, n).font = F(color="404040"); r += 1
        for head, d in parts:
            r += 1
            if head: ws.cell(r, 1, head).font = F(bold=True); r += 1
            top = r
            for j, c in enumerate(d.columns, 1):
                x = ws.cell(r, j, str(c).replace("_", " ")); x.font = F(bold=True); x.fill = fill; x.border = line; x.alignment = Alignment(wrap_text=True, vertical="top")
            for row in d.itertuples(index=False):
                r += 1
                for j, v in enumerate(row, 1):
                    if v is None or (isinstance(v, float) and not np.isfinite(v)): continue
                    v = v.item() if hasattr(v, "item") else v; x = ws.cell(r, j, v); x.font = F()
                    if isinstance(v, str): x.data_type = "s"; x.alignment = Alignment(wrap_text=len(v) > 45, vertical="top")
                    elif isinstance(v, float): x.number_format = "0.000" if abs(v) < 1000 else "0.0"; x.alignment = Alignment(vertical="top")
                    else: x.alignment = Alignment(vertical="top")
            for j, c in enumerate(d.columns, 1):
                m = max([max(map(len, str(c).replace("_", " ").split()))] + [len(str(v)) if not isinstance(v, float) else 7 for v in d[c].dropna()]); widths[j] = max(widths.get(j, 0), min(max(m + 2, 10), 48))
            if len(parts) == 1: ws.freeze_panes = ws.cell(top + 1, 2); ws.auto_filter.ref = f"A{top}:{get_column_letter(len(d.columns))}{r}"
            r += 1
        for j, w in widths.items(): ws.column_dimensions[get_column_letter(j)].width = w
        ws.sheet_view.showGridLines = False
    wb.save(path)

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    s1, s2 = table_s1(), table_s2(); s3 = table_s3(); one, gr = leave_out(); s4 = table_s4(); s5 = table_s5(); s6 = table_s6()
    AB = "Twin A is the exon with the lower genomic coordinate. A share is the fraction of junction reads for either twin that carry twin A. Coordinates are GRCh38, 1-based and inclusive."
    RR = "A ratio is the modelled rate in an always-used twin divided by the rate in a never-used twin. It is not a dN/dS value. Intervals come from resampling genes."
    MC = "Values are recomputed by the deposited script. Interval ends can differ slightly from those first reported (main text and Table S6), because resampling is random. The largest differences are in the smallest groups."
    contents = pd.DataFrame([("Table S1", "The 124 mutually exclusive pairs: coordinates, annotation and use by tissue"), ("Table S2", "Conservation scores and divergence for the 99 pairs that entered the variant and divergence analyses"), ("Table S3", "Checks of the conservation and divergence results, including leaving out influential genes"),
        ("Table S4a", "Observed and expected gnomAD variants by pair"), ("Table S4b", "Results of the human variant models"), ("Table S5a", "Screen for the PHKB pattern: counts, reviewed genes and affected tissues"), ("Table S5b", "Screen for the PHKB pattern: every variant"), ("Table S6", "Every test in this project on these pairs, with its rule, date and outcome")], columns=["sheet", "content"])
    sheets = [("Contents", "Supplementary Tables", ["Within human genes, the more-used exon of a mutually exclusive pair evolves under stronger constraint", "Licence: CC BY-NC 4.0. Tables S1, S2, S4a, S5a and S5b hold means over samples computed from VastDB."], [(None, contents)]),
        ("Table S1", "Table S1. The 124 mutually exclusive exon pairs", [AB, "Main twin: A if the GTEx share is 70% or higher, B if 30% or lower, otherwise mixed. Empty cells were not measurable. VastDB values are given only where both exons match a VastDB event exactly."], [(None, s1)]),
        ("Table S2", "Table S2. Conservation and divergence by pair", [AB, "phyloP and phastCons values are means over codon positions 1 and 2, or 3, without the first base and the last three bases of the exon. codeml values are model M0 estimates over the whole tree, with F3x4 codon frequencies (PAML 4.10.10).", "Nei-Gojobori values are differences from human summed over species, not corrected for multiple hits. Pairs with codeml status other than 'used' did not enter the codeml models."], [(None, s2)]),
        ("Table S3", "Table S3. Checks of the conservation and divergence results", ["Status says whether the analysis was written down before it was run or added after the result was known.", RR, MC],
            [("a. phyloP difference, always-used minus never-used twin", s3[0]), ("b. Nonsynonymous and synonymous divergence", s3[1]), ("c. dN/dS from codeml when exons are joined into one alignment (values from codeml, not recomputed)", s3[2]), ("d. Direction within pairs that have a clear main twin in brain (share below 30% or above 70%)", s3[3]),
             ("e. phyloP difference at codon positions 1 and 2 when genes are removed one after another, each time the gene that supports the result most (20,000 resamplings)", gr), ("f. phyloP difference with each gene left out in turn (GTEx brain use)", one)]),
        ("Table S4a", "Table S4a. Observed and expected gnomAD v4.1 variants by pair", [AB, "Expected counts come from trinucleotide rates in introns. They are relative, so only the ratio between twins has meaning. CpG transitions form their own stratum.", "Conserved residues are identical in all aligned mammals. This split needs at least five species, so some pairs are empty."], [(None, s4[0])]),
        ("Table S4b", "Table S4b. Human variant models", [RR, "All rows use the same gnomAD variants, so rows with other sources of exon use are not independent.", MC], [("a. Two classes of variants compared in one model", s4[1]), ("b. Two measurements of use in one model, missense variants", s4[2]), ("c. Single models", s4[3])]),
        ("Table S5a", "Table S5a. Screen of all 124 pairs for the PHKB pattern: summary", ["Affected tissues were assigned from the disease name before exon use was looked at. No wider literature search for patients was made.", "Meeting the criteria does not show that a classification is wrong."],
            [("a. Variants left after each step", s5[0]), ("b. Genes that reached the 10% threshold, and what the review found", s5[1]), ("c. How often evidence is weak in rarely used and in used twins (patient reports not considered)", s5[4]), ("d. Affected tissue assigned to each gene", s5[3])]),
        ("Table S5b", "Table S5b. Screen of all 124 pairs for the PHKB pattern: every variant", ["ClinVar release of 21 December 2026. A variant can appear twice when its exon belongs to two pairs.", "Long-read values here pool several public sources, including GTEx Nanopore reads that disagree with the other sources for some similar twins. The main text uses ENCODE long reads only."], [(None, s5[2])]),
        ("Table S6", "Table S6. Tests in the order of their rules", ["Rules were written in a dated project file and were not registered publicly. Rule numbers follow that file. The last three rows are tests on these exons that are not part of the paper.", "Results are as first reported in the project."], [(None, s6)])]
    workbook(sheets, OUT / "Supplementary_Tables_S1-S6.xlsx")
    f1, f2 = figure_s1(s3[0], one, gr), figure_s2(s3[1], s3[2])
    return dict(s1=s1, s2=s2, s3=s3, one=one, gr=gr, s4=s4, s5=s5, s6=s6, figs=(f1, f2))

if __name__ == "__main__": main()
