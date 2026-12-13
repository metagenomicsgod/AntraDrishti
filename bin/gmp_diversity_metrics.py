#!/usr/bin/env python3
"""Alpha and beta diversity metrics, ordination and rank tests used across AntraDrishti.

Pure Python (no NumPy) so every step runs in the core environment. Definitions follow the
packages the TB gut-microbiome literature cites:

* Chao1 (bias-corrected) and ACE (rare threshold 10): vegan ``estimateR`` / scikit-bio.
* Good's coverage, inverse Simpson, Fisher's alpha: scikit-bio / vegan ``fisher.alpha``.
* Evar evenness (Smith & Wilson 1996), Gini dominance and low-abundance rarity (detection
  0.2 %): the R ``microbiome`` package (``evenness``, ``dominance``/``inequality``, ``rarity``).
* Jensen-Shannon distance (square root of the base-2 divergence), Aitchison distance
  (Euclidean distance after a centred log-ratio transform with a pseudocount).
* NMDS (Kruskal stress-1, SMACOF with monotone regression), ANOSIM (Clarke 1993),
  Kruskal-Wallis and Wilcoxon rank-sum (Mann-Whitney) tests as in R ``kruskal.test`` /
  ``wilcox.test``.

Chao1, ACE, Good's coverage and Fisher's alpha need integer read counts; they are reported as
missing (None) for tables that hold relative abundances.
"""

from __future__ import annotations

import math
import random
from itertools import combinations

LOW_ABUNDANCE_DETECTION = 0.002  # microbiome::rarity(index = "low_abundance") default (0.2 %)
ACE_RARE_THRESHOLD = 10

# [key, button label, axis name, decimals, needs integer counts]
ALPHA_DEFINITIONS = [
    ["observed", "Observed ASVs / features", "Observed features", 0, False],
    ["chao1", "Chao1", "Chao1 richness (bias-corrected)", 1, True],
    ["ace", "ACE", "ACE richness", 1, True],
    ["shannon", "Shannon", "Shannon index", 3, False],
    ["simpson", "Simpson", "Simpson index (1 − D)", 3, False],
    ["inverse_simpson", "Inverse Simpson", "Inverse Simpson (1 / D)", 2, False],
    ["pielou", "Pielou", "Pielou evenness", 3, False],
    ["evar", "Evar", "Evar evenness", 3, False],
    ["fisher_alpha", "Fisher's alpha", "Fisher's alpha", 2, True],
    ["gini_dominance", "Gini", "Gini dominance", 3, False],
    ["low_abundance_rarity", "Low-abundance rarity", "Low-abundance rarity (taxa < 0.2 %)", 3, False],
    ["goods_coverage", "Good's coverage", "Good's coverage", 4, True],
]


def is_counts(values: list[float]) -> bool:
    return all(abs(v - round(v)) < 1e-9 for v in values) and sum(values) > 0


def chao1(counts: list[float]) -> float | None:
    if not is_counts(counts):
        return None
    observed = sum(c > 0 for c in counts)
    f1 = sum(round(c) == 1 for c in counts)
    f2 = sum(round(c) == 2 for c in counts)
    return observed + f1 * (f1 - 1) / (2 * (f2 + 1))


def ace(counts: list[float], rare_threshold: int = ACE_RARE_THRESHOLD) -> float | None:
    if not is_counts(counts):
        return None
    ints = [round(c) for c in counts if c > 0]
    rare = [c for c in ints if c <= rare_threshold]
    s_abund = sum(c > rare_threshold for c in ints)
    if not rare:
        return float(s_abund)
    n_rare = sum(rare)
    f1 = sum(c == 1 for c in rare)
    if f1 == n_rare:  # every rare read is a singleton: coverage estimate is zero
        return None
    coverage = 1 - f1 / n_rare
    s_rare = len(rare)
    top = sum(i * (i - 1) * sum(c == i for c in rare) for i in range(1, rare_threshold + 1))
    gamma = max(s_rare / coverage * top / (n_rare * (n_rare - 1)) - 1, 0.0)
    return s_abund + s_rare / coverage + f1 / coverage * gamma


def goods_coverage(counts: list[float]) -> float | None:
    if not is_counts(counts):
        return None
    return 1 - sum(round(c) == 1 for c in counts) / sum(counts)


def fisher_alpha(counts: list[float]) -> float | None:
    """Solve S = a ln(1 + N / a) for a (vegan fisher.alpha)."""
    if not is_counts(counts):
        return None
    s = sum(c > 0 for c in counts)
    n = sum(counts)
    if s < 1 or s >= n:  # every read a different taxon: alpha is unbounded
        return None
    f = lambda a: a * math.log(1 + n / a) - s  # noqa: E731  increasing in a
    lo, hi = 1e-9, 1.0
    while f(hi) < 0:
        hi *= 2
        if hi > 1e12:
            return None
    for _ in range(200):
        mid = (lo + hi) / 2
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def evar(values: list[float]) -> float | None:
    present = [v for v in values if v > 0]
    if len(present) < 2:
        return None
    logs = [math.log(v) for v in present]
    mean = sum(logs) / len(logs)
    variance = sum((x - mean) ** 2 for x in logs) / len(logs)
    return 1 - 2 / math.pi * math.atan(variance)


def gini(values: list[float]) -> float | None:
    """Gini coefficient over every feature of the table (zeros included), as microbiome::inequality."""
    n = len(values)
    total = sum(values)
    if n < 2 or total <= 0:
        return None
    ordered = sorted(values)
    weighted = sum((i + 1) * v for i, v in enumerate(ordered))
    return (2 * weighted) / (n * total) - (n + 1) / n


def alpha_metrics(values: list[float]) -> dict[str, float | None]:
    total = sum(values)
    rel = [v / total for v in values] if total else [0.0] * len(values)
    observed = sum(v > 0 for v in values)
    shannon = -sum(p * math.log(p) for p in rel if p > 0)
    dominance = sum(p * p for p in rel)
    return {
        "observed": observed,
        "chao1": chao1(values),
        "ace": ace(values),
        "shannon": shannon,
        "simpson": 1 - dominance if total else None,
        "inverse_simpson": 1 / dominance if dominance else None,
        "pielou": shannon / math.log(observed) if observed > 1 else None,
        "evar": evar(values),
        "fisher_alpha": fisher_alpha(values),
        "gini_dominance": gini(values),
        "low_abundance_rarity": sum(p for p in rel if 0 < p < LOW_ABUNDANCE_DETECTION) if total else None,
        "goods_coverage": goods_coverage(values),
    }


# ---------------------------------------------------------------- beta distances

def relative(values: list[float]) -> list[float]:
    total = sum(values)
    return [v / total for v in values] if total else [0.0] * len(values)


def jensen_shannon(a: list[float], b: list[float]) -> float:
    """Square root of the Jensen-Shannon divergence (log base 2), bounded by 0 and 1."""
    p, q = relative(a), relative(b)
    divergence = 0.0
    for x, y in zip(p, q):
        m = (x + y) / 2
        if x > 0:
            divergence += 0.5 * x * math.log2(x / m)
        if y > 0:
            divergence += 0.5 * y * math.log2(y / m)
    return math.sqrt(max(divergence, 0.0))


def clr(values: list[float], pseudocount: float) -> list[float]:
    logs = [math.log(v + pseudocount) for v in values]
    mean = sum(logs) / len(logs)
    return [x - mean for x in logs]


def euclidean(a: list[float], b: list[float]) -> float:
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))


def aitchison_matrix(matrix: list[list[float]], pseudocount: float) -> list[list[float]]:
    transformed = [clr(row, pseudocount) for row in matrix]
    n = len(transformed)
    result = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i):
            result[i][j] = result[j][i] = euclidean(transformed[i], transformed[j])
    return result


# ---------------------------------------------------------------- NMDS

def _monotone(order: list[int], values: list[float]) -> list[float]:
    """Pool-adjacent-violators: non-decreasing fit of values taken in `order`."""
    blocks: list[list[float]] = []  # [sum, count]
    for index in order:
        blocks.append([values[index], 1.0])
        while len(blocks) > 1 and blocks[-2][0] / blocks[-2][1] > blocks[-1][0] / blocks[-1][1]:
            s, c = blocks.pop()
            blocks[-1][0] += s
            blocks[-1][1] += c
    fitted = [0.0] * len(values)
    position = 0
    for s, c in blocks:
        for _ in range(int(c)):
            fitted[order[position]] = s / c
            position += 1
    return fitted


def nmds(distances: list[list[float]], start: list[list[float]] | None = None, tries: int = 5,
         iterations: int = 200, seed: int = 17) -> tuple[list[list[float]], float | None]:
    """Two-dimensional non-metric MDS (Kruskal stress-1). Returns coordinates and the best stress."""
    n = len(distances)
    if n < 3:
        return [[0.0, 0.0] for _ in range(n)], None
    pairs = [(i, j) for i in range(n) for j in range(i)]
    dissim = [distances[i][j] for i, j in pairs]
    order = sorted(range(len(pairs)), key=lambda k: dissim[k])
    rng = random.Random(seed)
    starts = ([start] if start else []) + [[[rng.uniform(-1, 1), rng.uniform(-1, 1)] for _ in range(n)]
                                           for _ in range(max(1, tries - (1 if start else 0)))]
    best: tuple[float, list[list[float]]] | None = None
    for init in starts:
        x = [row[:2] for row in init]
        stress = math.inf
        for _ in range(iterations):
            d = [math.dist(x[i], x[j]) for i, j in pairs]
            fitted = _monotone(order, d)
            scale = math.sqrt(sum(v * v for v in d)) or 1.0
            new_stress = math.sqrt(sum((a - b) ** 2 for a, b in zip(d, fitted)) / (sum(v * v for v in d) or 1.0))
            if stress - new_stress < 1e-7:
                stress = min(stress, new_stress)
                break
            stress = new_stress
            fit_norm = math.sqrt(sum(v * v for v in fitted)) or 1.0
            target = {pair: value * scale / fit_norm for pair, value in zip(pairs, fitted)}
            # Guttman transform (unit weights)
            moved = [[0.0, 0.0] for _ in range(n)]
            for (i, j), dist_ij in zip(pairs, d):
                ratio = target[(i, j)] / dist_ij if dist_ij > 1e-12 else 0.0
                for axis in range(2):
                    delta = ratio * (x[i][axis] - x[j][axis])
                    moved[i][axis] += delta
                    moved[j][axis] -= delta
            x = [[v / n for v in row] for row in moved]
        if best is None or stress < best[0]:
            best = (stress, x)
    assert best is not None
    stress, coords = best
    centre = [sum(p[a] for p in coords) / n for a in range(2)]
    return [[p[0] - centre[0], p[1] - centre[1]] for p in coords], stress


# ---------------------------------------------------------------- tests

def ranks(values: list[float]) -> list[float]:
    order = sorted(range(len(values)), key=lambda i: values[i])
    result = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        for k in range(i, j + 1):
            result[order[k]] = (i + j) / 2 + 1
        i = j + 1
    return result


def anosim(distances: list[list[float]], labels: list[str], permutations: int,
           rng: random.Random) -> dict:
    n = len(labels)
    pairs = [(i, j) for i in range(n) for j in range(i)]
    r = ranks([distances[i][j] for i, j in pairs])

    def statistic(lab: list[str]) -> float:
        within = [rk for (i, j), rk in zip(pairs, r) if lab[i] == lab[j]]
        between = [rk for (i, j), rk in zip(pairs, r) if lab[i] != lab[j]]
        if not within or not between:
            return 0.0
        return (sum(between) / len(between) - sum(within) / len(within)) / (n * (n - 1) / 4)

    observed = statistic(labels)
    shuffled = list(labels)
    hits = 1
    for _ in range(permutations):
        rng.shuffle(shuffled)
        if statistic(shuffled) >= observed - 1e-12:
            hits += 1
    return {"r": observed, "p_value": hits / (permutations + 1), "permutations": permutations}


def _gamma_q(a: float, x: float) -> float:
    """Upper regularised incomplete gamma Q(a, x)."""
    if x <= 0:
        return 1.0
    if x < a + 1:
        term = total = 1 / a
        k = a
        for _ in range(500):
            k += 1
            term *= x / k
            total += term
            if abs(term) < abs(total) * 1e-15:
                break
        return max(0.0, 1 - total * math.exp(-x + a * math.log(x) - math.lgamma(a)))
    b = x + 1 - a
    c = 1 / 1e-300
    d = 1 / b
    h = d
    for i in range(1, 500):
        an = -i * (i - a)
        b += 2
        d = an * d + b
        d = 1e-300 if abs(d) < 1e-300 else d
        c = b + an / c
        c = 1e-300 if abs(c) < 1e-300 else c
        d = 1 / d
        delta = d * c
        h *= delta
        if abs(delta - 1) < 1e-15:
            break
    return min(1.0, math.exp(-x + a * math.log(x) - math.lgamma(a)) * h)


def chi2_sf(statistic: float, df: int) -> float:
    return _gamma_q(df / 2, statistic / 2)


def normal_sf(z: float) -> float:
    return 0.5 * math.erfc(z / math.sqrt(2))


def kruskal_wallis(values: list[float], labels: list[str]) -> dict:
    groups = sorted(set(labels))
    n = len(values)
    if len(groups) < 2 or n < 3:
        return {"h": None, "df": None, "p_value": None}
    r = ranks(values)
    h = 12 / (n * (n + 1)) * sum(
        sum(rk for rk, g in zip(r, labels) if g == group) ** 2 / labels.count(group) for group in groups) - 3 * (n + 1)
    ties = {}
    for v in values:
        ties[v] = ties.get(v, 0) + 1
    correction = 1 - sum(t ** 3 - t for t in ties.values()) / (n ** 3 - n)
    if correction <= 0:
        return {"h": 0.0, "df": len(groups) - 1, "p_value": 1.0}
    h /= correction
    return {"h": h, "df": len(groups) - 1, "p_value": chi2_sf(h, len(groups) - 1)}


def rank_sum(x: list[float], y: list[float]) -> dict:
    """Two-sided Wilcoxon rank-sum / Mann-Whitney U (exact without ties when n1, n2 < 50, as R)."""
    n1, n2 = len(x), len(y)
    if not n1 or not n2:
        return {"w": None, "p_value": None, "method": ""}
    combined = x + y
    r = ranks(combined)
    w = sum(r[:n1]) - n1 * (n1 + 1) / 2
    tied = len(set(combined)) < len(combined)
    if not tied and n1 < 50 and n2 < 50:
        # Number of arrangements with statistic u: f(m, k, u) = f(m-1, k, u-k) + f(m, k-1, u)
        f: dict = {}

        def ways(m: int, k: int, u: int) -> int:
            if u < 0:
                return 0
            if m == 0 or k == 0:
                return 1 if u == 0 else 0
            key = (m, k, u)
            if key not in f:
                f[key] = ways(m - 1, k, u - k) + ways(m, k - 1, u)
            return f[key]

        total = math.comb(n1 + n2, n1)
        low = min(w, n1 * n2 - w)
        cumulative = sum(ways(n1, n2, u) for u in range(int(math.floor(low)) + 1))
        return {"w": w, "p_value": min(1.0, 2 * cumulative / total), "method": "exact"}
    ties = {}
    for v in combined:
        ties[v] = ties.get(v, 0) + 1
    n = n1 + n2
    sigma = math.sqrt(n1 * n2 / 12 * ((n + 1) - sum(t ** 3 - t for t in ties.values()) / (n * (n - 1))))
    if sigma == 0:
        return {"w": w, "p_value": 1.0, "method": "normal approximation"}
    z = w - n1 * n2 / 2
    z = (z - math.copysign(0.5, z)) / sigma if z else 0.0
    return {"w": w, "p_value": min(1.0, 2 * normal_sf(abs(z))), "method": "normal approximation"}


def bh(p_values: list[float | None]) -> list[float | None]:
    indexed = [(p, i) for i, p in enumerate(p_values) if p is not None]
    result: list[float | None] = [None] * len(p_values)
    running = 1.0
    m = len(indexed)
    for rank, (p, i) in reversed(list(enumerate(sorted(indexed), start=1))):
        running = min(running, p * m / rank)
        result[i] = running
    return result


def alpha_group_tests(rows: list[dict], group_key: str, metrics: list[str], order: list[str]) -> list[dict]:
    """Kruskal-Wallis across groups, then pairwise rank-sum tests (BH within each metric)."""
    out = []
    for metric in metrics:
        usable = [(row[group_key], row[metric]) for row in rows if row.get(metric) is not None and row.get(group_key)]
        if len({g for g, _ in usable}) < 2:
            continue
        labels = [g for g, _ in usable]
        values = [v for _, v in usable]
        overall = kruskal_wallis(values, labels)
        block = [{"metric": metric, "comparison": "all groups", "test": "Kruskal-Wallis",
                  "statistic": overall["h"], "p_value": overall["p_value"],
                  "n": len(values)}]
        groups = [g for g in order if g in labels] + sorted(set(labels) - set(order))
        for a, b in combinations(groups, 2):
            test = rank_sum([v for g, v in usable if g == a], [v for g, v in usable if g == b])
            block.append({"metric": metric, "comparison": f"{a} vs {b}", "test": f"Wilcoxon rank-sum ({test['method']})",
                          "statistic": test["w"], "p_value": test["p_value"],
                          "n": labels.count(a) + labels.count(b)})
        pairwise = [row for row in block if row["comparison"] != "all groups"]
        for row, q in zip(pairwise, bh([row["p_value"] for row in pairwise])):
            row["q_value"] = q
        block[0]["q_value"] = None
        out.extend(block)
    return out
