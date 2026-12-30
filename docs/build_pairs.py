#!/usr/bin/env python3
"""Build docs/pairs.json (and embed the same data in docs/index.html) from the
public tables in data/.

Source tables
  data/swap_pairs.csv           the 124 human MXE pairs (coordinates, annotation, use, ClinVar)
  data/conservation_by_pair.csv 99 pairs: phyloP, phastCons, Nei-Gojobori counts, LOEUF
  data/codeml_by_pair.csv       codeml M0 estimates by pair

Usage: python docs/build_pairs.py
No third-party packages are needed.
"""
import csv
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
DATA = ROOT / "data"


def num(v):
    """CSV cell -> float or None."""
    if v is None:
        return None
    v = v.strip()
    if not v or v.lower() == "na":
        return None
    return float(v)


def rnd(v, nd=3):
    return None if v is None else round(v, nd)


def length(coord):
    a, b = coord.split("-")
    return int(b) - int(a) + 1


def main_twin(share):
    if share is None:
        return None
    if share >= 0.7:
        return "A"
    if share <= 0.3:
        return "B"
    return "mixed"


def load():
    with open(DATA / "swap_pairs.csv", newline="") as fh:
        S = list(csv.DictReader(fh))
    with open(DATA / "conservation_by_pair.csv", newline="") as fh:
        P = {(r["g"], r["A"], r["B"]): r for r in csv.DictReader(fh)}
    with open(DATA / "codeml_by_pair.csv", newline="") as fh:
        C = {(r["g"], r["A"], r["B"]): r for r in csv.DictReader(fh)}

    pairs = []
    for r in S:
        key = (r["gene"], f'{r["chrom"]}:{r["exon_A"]}', f'{r["chrom"]}:{r["exon_B"]}')
        p = P.get(key)
        c = C.get(key)

        br = num(r["A_share_junction_brain"])
        he = num(r["A_share_junction_heart"])
        mu = num(r["A_share_junction_muscle"])
        li = num(r["A_share_junction_liver"])
        calls = [main_twin(x) for x in (br, he, mu)]
        sw = int({"A", "B"} <= {x for x in calls if x in ("A", "B")})

        item = {
            "g": r["gene"],
            "c": r["chrom"],
            "s": r["strand"],
            "a": r["exon_A"],
            "b": r["exon_B"],
            "la": length(r["exon_A"]),
            "lb": length(r["exon_B"]),
            "aa": r["A_annotation"],
            "ba": r["B_annotation"],
            "pid": num(r["protein_identity"]),
            "br": None if br is None else round(br, 4),
            "he": None if he is None else round(he, 4),
            "mu": None if mu is None else round(mu, 4),
            "li": None if li is None else round(li, 4),
            "cva": [int(r["A_ClinVar_plp"]), int(r["A_ClinVar_vus"]), int(r["A_ClinVar_conf"]), int(r["A_ClinVar_ben"])],
            "cvb": [int(r["B_ClinVar_plp"]), int(r["B_ClinVar_vus"]), int(r["B_ClinVar_conf"]), int(r["B_ClinVar_ben"])],
            "sw": sw,
            "cons": int(p is not None),
        }
        if p is not None:
            item.update({
                "lo": rnd(num(p["loeuf"]), 3),
                "p12a": rnd(num(p["phyloP100way_12_x"]), 2),
                "p12b": rnd(num(p["phyloP100way_12_y"]), 2),
                "p3a": rnd(num(p["phyloP100way_3_x"]), 2),
                "p3b": rnd(num(p["phyloP100way_3_y"]), 2),
                "nga": rnd(num(p["dnds_x"]), 4),
                "ngb": rnd(num(p["dnds_y"]), 4),
            })
        if c is not None:
            ds_a, ds_b = num(c["dS_main_x"]), num(c["dS_main_y"])
            wa, wb = num(c["w_main_x"]), num(c["w_main_y"])
            if None not in (ds_a, ds_b, wa, wb) and max(ds_a, ds_b) <= 10:
                item.update({
                    "wa": rnd(wa, 4),
                    "wb": rnd(wb, 4),
                    "dsa": rnd(ds_a, 3),
                    "dsb": rnd(ds_b, 3),
                    "ns": int(float(c["n_species"])),
                })
        pairs.append(item)
    return pairs


def main():
    pairs = load()
    payload = json.dumps(pairs, ensure_ascii=False, separators=(",", ":"))
    (HERE / "pairs.json").write_text(payload + "\n", encoding="utf-8")

    index = HERE / "index.html"
    if index.exists():
        html = index.read_text(encoding="utf-8")
        new, n = re.subn(
            r'(<script id="pairs-data" type="application/json">).*?(</script>)',
            lambda m: m.group(1) + payload + m.group(2),
            html,
            flags=re.S,
        )
        if n:
            index.write_text(new, encoding="utf-8")
    print(f"wrote {len(pairs)} pairs, {len(payload):,} bytes")


if __name__ == "__main__":
    main()
