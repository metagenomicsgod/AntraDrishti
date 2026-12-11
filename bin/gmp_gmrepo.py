#!/usr/bin/env python3
"""Compare a study's 16S genera with GMrepo's curated disease-marker taxa.

GMrepo (https://gmrepo.humangut.info) curates human gut projects and, for
selected projects, reports LEfSe marker taxa between two phenotypes (184
comparisons, such as Health vs a disease or one disease vs another).
AntraDrishti can fetch any such phenotype
comparison into a dated local snapshot and ask, for every GMrepo marker genus:

* is the genus present in this study, and in which of the two user-matched
  groups is it higher?
* does a permutation test on this study's samples support that difference?
* does the direction agree with what the GMrepo project(s) reported?

Important limits, also printed in the report:

* GMrepo markers come from other cohorts, other sequencing methods (16S of a
  different region or shotgun metagenomics) and other processing.  Agreement
  or disagreement is context for interpretation, not validation.
* No GMrepo licence statement was found, so snapshots are fetched on the
  user's machine and never committed to the AntraDrishti repository.
* GMrepo's API is the one its own website uses and is not a documented public
  API; the snapshot records exactly what was fetched and when.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import random
import re
import sys
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SNAPSHOTS = ROOT / "references" / "gmrepo"
API = "https://gmrepo.humangut.info/api"
SITE = "https://gmrepo.humangut.info"
CITATION = ("Dai D, et al. GMrepo v2: a curated human gut microbiome database with special focus "
            "on disease markers and cross-dataset comparison. Nucleic Acids Res. 2022;50(D1):D777-D784. "
            "doi:10.1093/nar/gkab1019")
USER_AGENT = "AntraDrishti-reference-installer/1.0"
MESH = re.compile(r"^D\d{6,9}$")
COLUMNS = ["project_id", "experiment_type", "taxon_rank", "ncbi_taxon_id", "scientific_name", "lda",
           "enriched_in", "conflict", "nrproj"]
PSEUDO = 0.01  # percent; keeps log2 ratios finite when a group mean is zero


# ------------------------------------------------------------------ fetching ---

def _post(endpoint: str, body: dict, timeout: int = 60) -> dict:
    request = urllib.request.Request(
        f"{API}/{endpoint}/", data=json.dumps(body).encode("utf-8"), method="POST",
        headers={"Content-Type": "application/json", "User-Agent": USER_AGENT})
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return json.loads(response.read().decode("utf-8"))


def list_comparisons() -> list[dict]:
    """All GMrepo phenotype comparisons that have curated marker taxa."""
    data = _post("get_all_phenotype_comparisons", {})
    rows = data.get("data") or []
    return [{"mesh_id1": r["phenotype1"], "term1": r["phenotype1_term"], "mesh_id2": r["phenotype2"],
             "term2": r["phenotype2_term"], "projects": r.get("projects"), "markers": r.get("markers")}
            for r in rows]


def snapshot_path(mesh_id1: str, mesh_id2: str, directory: Path = SNAPSHOTS) -> Path:
    if not (MESH.match(mesh_id1) and MESH.match(mesh_id2)):
        raise ValueError("GMrepo comparisons are identified by two MeSH IDs (letter D and digits), as shown by 'list'")
    return directory / f"{mesh_id1}_vs_{mesh_id2}.tsv"


def write_snapshot(details: dict, mesh_id1: str, mesh_id2: str, directory: Path = SNAPSHOTS) -> dict:
    """Write the marker rows and a provenance record; returns the provenance."""
    stats = details.get("stats") or {}
    rows = details.get("alldata") or []
    if not rows:
        raise RuntimeError(f"GMrepo returned no marker taxa for {mesh_id1} vs {mesh_id2}")
    term1, term2 = stats.get("phenotype1_term", mesh_id1), stats.get("phenotype2_term", mesh_id2)
    path = snapshot_path(mesh_id1, mesh_id2, directory)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(COLUMNS)
        for row in sorted(rows, key=lambda r: (r.get("taxon_rank_level", ""), r.get("scientific_name", ""), r.get("project_id", ""))):
            lda = float(row.get("LDA") or 0.0)
            writer.writerow([row.get("project_id", ""), row.get("experiment_type", ""), row.get("taxon_rank_level", ""),
                             row.get("ncbi_taxon_id", ""), row.get("scientific_name", ""), f"{lda:.6f}",
                             term2 if lda > 0 else term1, row.get("conflict", ""), row.get("nrproj", "")])
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    provenance = {
        "source": "GMrepo", "site": SITE,
        "comparison_url": f"{SITE}/phenotypes/comparisons/{mesh_id1}/{mesh_id2}",
        "api_endpoint": f"{API}/getPhenotypeComparisonsDetails/",
        "request": {"mesh_id1": mesh_id1, "mesh_id2": mesh_id2},
        "fetched_at_utc": datetime.now(timezone.utc).replace(microsecond=0).isoformat(),
        "phenotype1": {"mesh_id": mesh_id1, "term": term1},
        "phenotype2": {"mesh_id": mesh_id2, "term": term2},
        "direction_rule": f"LDA < 0: enriched in {term1}; LDA > 0: enriched in {term2} (GMrepo convention)",
        "method": "LEfSe per curated project (GMrepo)",
        "projects": details.get("projects") or [],
        "stats": stats, "rows": len(rows), "file": path.name, "sha256": digest,
        "citation": CITATION,
        "terms": ("No licence statement was found on the GMrepo website or documentation. This snapshot is for "
                  "local research use; do not redistribute it. Cite GMrepo when using it."),
    }
    path.with_suffix(".json").write_text(json.dumps(provenance, indent=2), encoding="utf-8")
    return provenance


def fetch_comparison(mesh_id1: str, mesh_id2: str, directory: Path = SNAPSHOTS) -> dict:
    snapshot_path(mesh_id1, mesh_id2, directory)  # validates the IDs before any request
    details = _post("getPhenotypeComparisonsDetails", {"mesh_id1": mesh_id1, "mesh_id2": mesh_id2})
    return write_snapshot(details, mesh_id1, mesh_id2, directory)


def installed_snapshots(directory: Path = SNAPSHOTS) -> list[dict]:
    result = []
    for meta in sorted(directory.glob("D*_vs_D*.json")):
        try:
            data = json.loads(meta.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        table = meta.with_suffix(".tsv")
        if table.is_file() and hashlib.sha256(table.read_bytes()).hexdigest() == data.get("sha256"):
            result.append({**data, "path": str(table)})
    return result


# ------------------------------------------------------------------ matching ---

def name_key(name: str) -> str:
    """Comparable genus key: no rank prefix, brackets, GTDB suffix or case."""
    text = re.sub(r"^[a-z]__", "", str(name or "").strip())
    text = text.replace("[", "").replace("]", "")
    text = re.sub(r"_[A-Z]+$", "", text)  # GTDB placeholder suffix, e.g. Blautia_A
    return text.strip().lower()


def loose_key(name: str) -> str:
    """First word only, for SILVA group names such as 'Clostridium sensu stricto 1'."""
    key = name_key(name)
    return re.split(r"[\s\-]", key, maxsplit=1)[0] if key else ""


def load_markers(path: Path) -> dict:
    """Genus-level GMrepo markers, one entry per genus with every project's LDA."""
    meta_path = path.with_suffix(".json")
    meta = json.loads(meta_path.read_text(encoding="utf-8")) if meta_path.is_file() else {}
    term1 = meta.get("phenotype1", {}).get("term", "phenotype 1")
    term2 = meta.get("phenotype2", {}).get("term", "phenotype 2")
    genera: dict[str, dict] = {}
    skipped_species = 0
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["taxon_rank"] != "genus":
                # GMrepo's species rows for some comparisons carry genus names; genus rows are used instead.
                skipped_species += 1
                continue
            entry = genera.setdefault(name_key(row["scientific_name"]), {
                "genus": row["scientific_name"], "ncbi_taxon_id": row["ncbi_taxon_id"], "entries": []})
            entry["entries"].append({"project_id": row["project_id"], "assay": row["experiment_type"],
                                     "lda": float(row["lda"])})
    for entry in genera.values():
        signs = {e["lda"] > 0 for e in entry["entries"]}
        entry["direction"] = "mixed" if len(signs) > 1 else ("phenotype2" if True in signs else "phenotype1")
        entry["enriched_in"] = {"phenotype1": term1, "phenotype2": term2,
                                "mixed": "GMrepo projects disagree"}[entry["direction"]]
    return {"term1": term1, "term2": term2, "meta": meta, "genera": genera, "skipped_species_rows": skipped_species}


# ------------------------------------------------------------------ statistics ---

def permutation_p(a: list[float], b: list[float], permutations: int, rng: random.Random) -> float:
    """Two-sided permutation test on the difference in means."""
    if not a or not b:
        return float("nan")
    observed = abs(sum(a) / len(a) - sum(b) / len(b))
    pooled = a + b
    hits = 0
    for _ in range(permutations):
        rng.shuffle(pooled)
        x, y = pooled[:len(a)], pooled[len(a):]
        if abs(sum(x) / len(x) - sum(y) / len(y)) >= observed - 1e-12:
            hits += 1
    return (hits + 1) / (permutations + 1)


def bh(pvalues: list[float]) -> list[float]:
    indexed = [(p, i) for i, p in enumerate(pvalues) if not math.isnan(p)]
    q = [float("nan")] * len(pvalues)
    running = 1.0
    for rank, (p, i) in reversed(list(enumerate(sorted(indexed), 1))):
        running = min(running, p * len(indexed) / rank)
        q[i] = running
    return q


def compare(markers: dict, genus_rows: list[dict], samples: list[str], group_of, group1: str, group2: str,
            permutations: int = 999, seed: int = 17, alpha: float = 0.05, min_group: int = 3) -> dict:
    """Test every study genus between the two matched groups and line them up with GMrepo markers.

    ``group1`` is the study group the user matched to GMrepo phenotype 1 (the reference, often Health)
    and ``group2`` the one matched to phenotype 2.  Groups are never inferred.
    """
    members1 = [s for s in samples if group_of(s) == group1]
    members2 = [s for s in samples if group_of(s) == group2]
    testable = len(members1) >= min_group and len(members2) >= min_group
    rng = random.Random(seed)
    tested = []
    for row in genus_rows:
        a = [row["sample_percent"].get(s, 0.0) for s in members1]
        b = [row["sample_percent"].get(s, 0.0) for s in members2]
        if not any(a) and not any(b):
            continue
        mean1, mean2 = sum(a) / len(a) if a else 0.0, sum(b) / len(b) if b else 0.0
        tested.append({
            "taxon": row["taxon"], "mean1": mean1, "mean2": mean2,
            "prevalence1": sum(v > 0 for v in a), "prevalence2": sum(v > 0 for v in b),
            "log2_ratio": math.log2((mean2 + PSEUDO) / (mean1 + PSEUDO)),
            "p_value": permutation_p(a, b, permutations, rng) if testable else float("nan"),
        })
    for row, q in zip(tested, bh([r["p_value"] for r in tested])):
        row["q_value"] = q
        row["higher_in"] = group2 if row["mean2"] > row["mean1"] else group1 if row["mean1"] > row["mean2"] else "equal"

    exact = {name_key(r["taxon"]): r for r in tested}
    loose: dict[str, list[dict]] = {}
    for r in tested:
        if not r["taxon"].lower().startswith("unclassified"):
            loose.setdefault(loose_key(r["taxon"]), []).append(r)
    term1, term2 = markers["term1"], markers["term2"]
    comparison = []
    matched_taxa: set[str] = set()
    for key, marker in sorted(markers["genera"].items(), key=lambda kv: kv[1]["genus"].lower()):
        hits = [exact[key]] if key in exact else loose.get(key, [])
        match = "exact" if key in exact else ("similar name" if hits else "not found")
        gm_dir = marker["direction"]
        lda = "; ".join(f'{e["project_id"]} ({e["assay"]}): {e["lda"]:+.2f}' for e in marker["entries"])
        record = {"gmrepo_genus": marker["genus"], "ncbi_taxon_id": marker["ncbi_taxon_id"],
                  "gmrepo_enriched_in": marker["enriched_in"], "gmrepo_lda": lda,
                  "gmrepo_projects": len({e["project_id"] for e in marker["entries"]}),
                  "match": match, "study_taxa": ", ".join(h["taxon"] for h in hits)}
        if not hits:
            record.update(verdict="Not detected in this study", study_higher_in="", mean1=None, mean2=None,
                          prevalence1=None, prevalence2=None, p_value=None, q_value=None, log2_ratio=None)
            comparison.append(record)
            continue
        matched_taxa.update(h["taxon"] for h in hits)
        best = max(hits, key=lambda h: h["mean1"] + h["mean2"]) if len(hits) > 1 else hits[0]
        mean1 = sum(h["mean1"] for h in hits)
        mean2 = sum(h["mean2"] for h in hits)
        q = best["q_value"] if len(hits) == 1 else min((h["q_value"] for h in hits if not math.isnan(h["q_value"])), default=float("nan"))
        p = best["p_value"] if len(hits) == 1 else float("nan")
        study_dir = "phenotype2" if mean2 > mean1 else "phenotype1" if mean1 > mean2 else "equal"
        higher = group2 if study_dir == "phenotype2" else group1 if study_dir == "phenotype1" else "equal"
        significant = not math.isnan(q) and q < alpha
        if gm_dir == "mixed":
            verdict = "GMrepo projects disagree"
        elif not testable:
            verdict = "Too few samples to test"
        elif study_dir == "equal":
            verdict = "No difference in this study"
        elif study_dir == gm_dir:
            verdict = "Same direction, supported (q < %.2g)" % alpha if significant else "Same direction, not significant"
        else:
            verdict = "Opposite direction, significant" if significant else "Opposite direction, not significant"
        record.update(verdict=verdict, study_higher_in=higher, mean1=mean1, mean2=mean2,
                      # With several similar-named study genera, prevalence is that of the most abundant one.
                      prevalence1=best["prevalence1"], prevalence2=best["prevalence2"],
                      p_value=p, q_value=q, log2_ratio=math.log2((mean2 + PSEUDO) / (mean1 + PSEUDO)))
        comparison.append(record)

    novel = [r for r in tested if r["taxon"] not in matched_taxa and not math.isnan(r["q_value"]) and r["q_value"] < alpha]
    novel.sort(key=lambda r: (r["q_value"], -abs(r["log2_ratio"])))
    counts: dict[str, int] = {}
    for record in comparison:
        counts[record["verdict"]] = counts.get(record["verdict"], 0) + 1
    meta = markers["meta"]
    return {
        "status": "AVAILABLE", "term1": term1, "term2": term2, "group1": group1, "group2": group2,
        "n1": len(members1), "n2": len(members2), "testable": testable, "permutations": permutations,
        "seed": seed, "alpha": alpha, "genera_tested": len(tested),
        "markers": len(comparison), "verdict_counts": counts, "comparison": comparison,
        "study_only_significant": novel,
        "snapshot": {k: meta.get(k) for k in ("comparison_url", "fetched_at_utc", "sha256", "projects", "citation", "terms")},
        "skipped_species_rows": markers["skipped_species_rows"],
        "caveat": ("GMrepo markers come from other cohorts, sequencing methods and processing (LEfSe per project). "
                   "Agreement or disagreement is context for interpretation, not validation, and nothing here is a "
                   "diagnosis or individual risk estimate."),
    }


# Matching study group names to GMrepo phenotypes (MeSH terms). Used only to *suggest* a match or
# a comparison, which the user confirms. Short names live in an editable config file so any study
# can add its own abbreviations; the general rules below need no list.
ALIASES_FILE = ROOT / "config" / "gmrepo_phenotype_aliases.json"


def _norm_label(value: str) -> str:
    return re.sub(r"[\s_]+", " ", str(value or "").strip().lower())


def load_aliases(path: Path = ALIASES_FILE) -> dict[str, set[str]]:
    try:
        raw = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return {_norm_label(term): {_norm_label(a) for a in names}
            for term, names in raw.items() if not term.startswith("_") and isinstance(names, list)}


def term_names(term: str, aliases: dict[str, set[str]] | None = None) -> set[str]:
    """Every name a study group might use for a GMrepo phenotype."""
    aliases = load_aliases() if aliases is None else aliases
    t = _norm_label(term)
    names = {t}
    if ", " in t:  # MeSH inversion: "colitis, ulcerative" -> "ulcerative colitis"
        head, _, tail = t.partition(", ")
        names.add(f"{tail} {head}")
    for name in list(names):
        names |= {name.replace("neoplasms", "cancer"), name.replace("neoplasms", "tumour"),
                  name.replace("neoplasms", "tumor"), name.replace(" diseases", " disease"),
                  name.replace(" infections", " infection"), name.rstrip("s")}
    names |= aliases.get(t, set())
    return {n for n in names if n}


def suggest_groups(term1: str, term2: str, groups: list[str],
                   aliases: dict[str, set[str]] | None = None) -> dict:
    """Suggest which study groups match GMrepo phenotype 1 and 2, from their names only.

    Returns {"group1": str, "group2": [str], "basis": str}. An empty answer means no confident
    suggestion: the user must choose. Suggestions are never applied without the user seeing them.
    """
    aliases = load_aliases() if aliases is None else aliases
    a1, a2 = term_names(term1, aliases), term_names(term2, aliases)
    hits1 = [g for g in groups if _norm_label(g) in a1]
    hits2 = [g for g in groups if _norm_label(g) in a2 and g not in hits1]
    group1 = hits1[0] if len(hits1) == 1 else ""
    return {"group1": group1, "group2": hits2,
            "basis": "Suggested from group names; check before running." if (group1 or hits2) else ""}


def suggest_comparisons(comparisons: list[dict], groups: list[str], limit: int = 12) -> list[dict]:
    """GMrepo comparisons whose phenotypes match the study's group names, best first.

    A comparison where both phenotypes match a group ranks above one where only the second
    (usually the disease) does; ties go to comparisons with more marker taxa.
    """
    aliases = load_aliases()
    found = []
    for c in comparisons:
        match = suggest_groups(c["term1"], c["term2"], groups, aliases)
        if not match["group2"]:
            continue
        score = 2 if match["group1"] else 1
        found.append({**c, "group1": match["group1"], "group2": match["group2"], "score": score})
    found.sort(key=lambda c: (-c["score"], -(c.get("markers") or 0), c["term2"].lower()))
    return found[:limit]


def compare_many(markers: dict, genus_rows: list[dict], samples: list[str], group_of, group1: str,
                 groups2: list[str], permutations: int = 999, seed: int = 17, alpha: float = 0.05) -> dict:
    """Compare one reference group (GMrepo phenotype 1) with each of several study groups."""
    results = [compare(markers, genus_rows, samples, group_of, group1, g2, permutations, seed, alpha)
               for g2 in groups2]
    first = results[0]
    return {"status": "AVAILABLE", "term1": first["term1"], "term2": first["term2"], "group1": group1,
            "groups2": list(groups2), "permutations": permutations, "seed": seed, "alpha": alpha,
            "markers": first["markers"], "snapshot": first["snapshot"], "caveat": first["caveat"],
            "comparisons": results}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    listing = sub.add_parser("list", help="list GMrepo phenotype comparisons with marker taxa")
    listing.add_argument("--search", default="", help="only comparisons whose phenotype names contain this text")
    suggest = sub.add_parser("suggest", help="comparisons that match your study's group names")
    suggest.add_argument("groups", nargs="+", help="your study group names, e.g. Control IBD")
    fetch = sub.add_parser("fetch", help="save one comparison as a local snapshot")
    fetch.add_argument("mesh_id1", help="phenotype 1 MeSH ID (from 'list' or 'suggest'), e.g. D006262 for Health")
    fetch.add_argument("mesh_id2", help="phenotype 2 MeSH ID (from 'list' or 'suggest')")
    fetch.add_argument("--directory", type=Path, default=SNAPSHOTS)
    args = parser.parse_args()

    def show(row: dict, extra: str = "") -> None:
        print(f'{row["mesh_id1"]} {row["mesh_id2"]}  {row["term1"]} vs {row["term2"]}  '
              f'({row["projects"]} project(s), {row["markers"]} markers){extra}')

    if args.command == "list":
        needle = args.search.strip().lower()
        for row in sorted(list_comparisons(), key=lambda r: (r["term1"], r["term2"])):
            if not needle or needle in f'{row["term1"]} {row["term2"]}'.lower():
                show(row)
        return 0
    if args.command == "suggest":
        matches = suggest_comparisons(list_comparisons(), args.groups)
        if not matches:
            print("No GMrepo comparison matches these group names; use 'list --search <condition>'.")
        for row in matches:
            show(row, f'  -> {row["term1"]} = {row["group1"] or "(choose)"}, {row["term2"]} = {", ".join(row["group2"])}')
        return 0
    provenance = fetch_comparison(args.mesh_id1, args.mesh_id2, args.directory)
    print(json.dumps({k: provenance[k] for k in ("phenotype1", "phenotype2", "rows", "file", "sha256", "fetched_at_utc")}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
