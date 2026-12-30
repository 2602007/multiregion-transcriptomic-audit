"""Independent, offline cross-checks of Tables 4, S5 and S6 (v0.6.9 and v0.6.10)."""
import argparse
import csv
import hashlib
import io
import math
import statistics
import zipfile
from pathlib import Path

CORE = {"Dorsolateral Prefrontal Cortex", "Hippocampus", "Middle Temporal Gyrus"}


def require(condition, label):
    if not condition:
        raise ValueError(label)


def identify(raw):
    """Identify the exact release by content, independent of the local filename."""
    manifest = Path(__file__).resolve().parents[1] / "manifests" / "source_data.sha256"
    digest = hashlib.sha256(raw).hexdigest()
    for line in manifest.read_text(encoding="ascii").splitlines():
        expected, name = line.split()
        if digest == expected and name in ("Source_Data_v0.6.9.zip", "Source_Data_v0.6.10.zip"):
            print("Archive", name)
            return name
    raise ValueError("Unknown SHA-256. Use the original v0.6.9 or v0.6.10 Source Data ZIP without recompression.")


def load(path):
    raw = path.read_bytes()
    identify(raw)
    tables = {}
    with zipfile.ZipFile(io.BytesIO(raw)) as archive:
        for name in ("Table2", "Table4", "TableS5", "TableS6", "Fig1", "Fig4", "Fig5"):
            for section in archive.read(name + ".txt").decode().strip().split("\n\n"):
                title, body = section.split("\n", 1)
                tables[name, title[1:-1]] = list(csv.DictReader(io.StringIO(body), delimiter="\t"))
    return tables


def decompose(pairs):
    """Each pair contains absolute intermediate/M1 and final/M1 ratios."""
    counts = [0] * 5
    for mid, end in pairs:
        require(0 < mid < math.inf and 0 <= end < .70, "Invalid attenuation path")
        first, second = mid < .70, end < .70 * mid
        counts[{(True, False): 0, (False, True): 1,
                (True, True): 2, (False, False): 3}[first, second]] += 1
        counts[4] += end < mid < 1
    return counts


def paths(d):
    rows = d["TableS5", "M3 attenuation ratios"]
    total = sum(int(r["n"]) for r in d["Table2", "strict joint classifications"] if r["M3"] == "1")
    require(len(rows) == total > 0, "M3 denominator")
    for mid in ("M2", "M4"):
        counts = decompose((float(r[f"abs_{mid}_M1"]), float(r["abs_M3_M1"])) for r in rows)
        summary = next(r for r in d["TableS5", "block 1"] if mid in r["Order"])
        expected = [str(v) for v in counts[:3]] + [
            f"{counts[3]} ({100*counts[3]/total:.2f}%)", f"{counts[4]}/{total}"]
        require(list(summary.values())[1:] == expected, f"Table S5 path via {mid}")
        print("PASS path via", mid, "first only / second only / both / neither / both decreased", counts)


def tvd(a, b):
    require(len(a) == len(b) and all(math.isclose(sum(x), 1) for x in (a, b)), "Weight vectors")
    return sum(abs(x - y) for x, y in zip(a, b)) / 2


def percentage(x):
    return f"{100*x:.2f}%"


def crossings(ratios):
    return sum(x < .70 or x > 1.30 for x in ratios)


def msbb(d, design, n, rows):
    weights = [r for r in d["Table4", "MSBB weights"] if r["design"] == design]
    require(len(weights) == n, "MSBB region count")
    total = sum(int(r["n"]) for r in weights)
    vectors = [[float(r[k]) for r in weights] for k in ("wA", "wB", "wC")]
    for i, r in enumerate(weights):
        target = (int(r["n"]) / total, 1 / n, int(r["region"] in CORE) / len(CORE))
        require(all(math.isclose(v[i], t) for v, t in zip(vectors, target)), "MSBB weight")
    a, b, c = vectors
    distances = [percentage(tvd(a, b)), percentage(tvd(b, c))]
    for label, key, dist in zip(("A → B", "B → C"), ("B_A", "C_B"), distances):
        ref = next(r for r in d["Table4", "block 2"] if r["Contrast"] == f"{n}-region {label}")
        x = [abs(float(r[key])) for r in rows]
        require(ref["TVD"] == dist and
                ref["Median shift"] == percentage(statistics.median(abs(v-1) for v in x)) and
                ref["Lower (<0.70)"] == f"{sum(v < .70 for v in x)}/{len(x)}" and
                ref["Higher (>1.30)"] == f"{sum(v > 1.30 for v in x)}/{len(x)}", ref["Contrast"])
    for axis in ("NTrSum", "PLQ_Mn", "Pooled"):
        subset = [r for r in rows if axis == "Pooled" or r["axis"] == axis]
        ref = next(r for r in d["Table4", "block 1"] if r["Design & axis"] == f"{n}-region · {axis}")
        ratios = [(abs(float(r["M3_M1"])), abs(float(r["M4_M1"]))) for r in subset]
        down = sum(min(pair) < .70 for pair in ratios)
        up = sum(max(pair) > 1.30 for pair in ratios)
        for col, k in (("Strict down", down), ("Strict up (post hoc)", up)):
            suffix = f" ({percentage(k/len(subset))})" if axis == "Pooled" else ""
            require(ref[col] == f"{k}/{len(subset)}{suffix}", f"Table 4 {design} {axis} {col}")
        print("PASS Table 4", design, axis, "strict / down / up", len(subset), down, up)
    return distances


def directions(d):
    for pos, (design, n) in enumerate((("SEA", 6), ("A", 4), ("B", 17))):
        if design == "SEA":
            support = d["Fig1", "a"]
            dist = []
            for cell in sorted({r["cell"] for r in support}):
                sizes = [int(r["eligible"]) for r in support if r["cell"] == cell]
                dist.append(tvd([x/sum(sizes) for x in sizes], [1/n]*n))
            distances = [f"{100*min(dist):.2f}–{percentage(max(dist))}", percentage(1-3/n)]
            rows = d["Fig4", "strict contrast diagnostics"]
            forward = [abs(float(r["B_M1"])/float(r["A_M1"])) for r in rows]
        else:
            rows = [r for r in d["Fig5", "strict MSBB contrasts"] if r["design"] == design]
            distances = msbb(d, design, n, rows)
            forward = [abs(float(r["B_A"])) for r in rows]
        counts = [crossings(forward), crossings(1/x for x in forward),
                  crossings(abs(float(r["C_B"])) for r in rows)]
        ref = d["TableS5", "block 2"][pos]
        expected = [f"{v}/{len(rows):,}" for v in counts] + distances
        require(list(ref.values())[1:] == expected, f"Table S5 direction {design}")
        print("PASS Table S5", design, "A→B / B→A / B→C / TVD(A,B) / TVD(B,C)", *expected)


def eligibility(d):
    rows = d["TableS6", "Lookup multiplicities"]
    ref = d["TableS6", "Symbol eligibility"][0]
    size = sum(int(r["genes"]) for r in rows)
    only = [r for r in rows if r["Mic_only"] == "1"]
    affected = sum(int(r["genes"]) for r in only if int(r["pTau_unmatched"]) + int(r["ABeta_unmatched"]))
    require(size == int(ref["SEA_AD_symbols"]) == int(ref["six_class_symbols"]) - 1 and
            sum(int(r["genes"]) for r in only) == int(ref["Mic_only_genes"]) and
            affected == int(ref["Mic_only_genes_with_hits"]), "Table S6 eligibility")
    for idx, axes in enumerate([["pTau"], ["ABeta"], ["pTau", "ABeta"]]):
        missing = [0, 0]
        matched = 0
        for r in rows:
            mult = int(r["genes"])
            for axis in axes:
                missing[int(r["Mic_only"])] += mult * int(r[axis + "_unmatched"])
                matched += mult * int(r[axis + "_pair"])
        counts = [matched + sum(missing), missing[1], missing[0], matched]
        require(list(d["TableS6", "block 1"][idx].values())[1:] ==
                [f"{v:,}" for v in counts], "Table S6 matching")
        print("PASS Table S6", "+".join(axes), "total / microglia only / other class / matched", counts)


def self_test():
    # Synthetic examples include strict boundaries and a direction-dependent crossing.
    require(decompose([(.6, .5), (.95, .5), (.5, .3), (.8, .6)]) == [1, 1, 1, 1, 4], "Paths")
    require(crossings([.70, 1.30, .75]) == 0 and crossings([1/.75]) == 1, "Directions")
    require(tvd([.5, .5], [1, 0]) == .5, "TVD")
    print("PASS synthetic path, threshold, direction and weight checks")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", nargs="?", type=Path, help="Original v0.6.9 or v0.6.10 Source Data ZIP")
    args = parser.parse_args()
    try:
        self_test()
        if args.source:
            tables = load(args.source)
            paths(tables)
            directions(tables)
            eligibility(tables)
    except (OSError, ValueError, KeyError, StopIteration, ZeroDivisionError) as err:
        raise SystemExit(f"FAIL {type(err).__name__} {err}")
