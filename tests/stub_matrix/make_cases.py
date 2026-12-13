"""Build synthetic inputs and parameter sets for the AntraDrishti stub-run matrix (tests/stub_matrix/run.sh).

Everything here is synthetic: tiny FASTQ/BAM placeholders and dummy reference files.
Usage: python3 make_cases.py <matrix_dir>
"""
import csv
import gzip
import json
import sys
from pathlib import Path

ROOT = Path(sys.argv[1]).resolve()
DATA = ROOT / "data"
CASES = ROOT / "cases"
COLUMNS = ["sample_id", "library_id", "r1", "r2", "bam", "analysis_mode", "marker_type", "read_type",
           "layout", "platform", "barcode", "run_id", "chip_type", "primer_set", "region",
           "primer_status", "control_type"]


def fastq(rel: str) -> str:
    path = DATA / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as handle:
        # Varied per-base qualities, as real reads have; a flat quality string is refused for DADA2.
        for i in range(3):
            handle.write(f"@read{i}\nACGTACGTAC\n+\nIHGF?<850+\n")
    return str(path)


def bam(rel: str) -> str:
    path = DATA / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wb") as handle:
        handle.write(b"BAM\x01" + b"\x00" * 32)
    return str(path)


def dummy(rel: str, text: str = "synthetic\n") -> str:
    path = DATA / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return str(path)


SILVA = dummy("refs/silva.qza")
GTDB = dummy("refs/gtdb.qza")
GG2 = dummy("refs/gg2.qza")
NCBI = dummy("refs/ncbi.qza")
SEPP = dummy("refs/sepp.qza")
MOCK = dummy("refs/mock.tsv", "taxon\tabundance\nk__Bacteria\t1\n")
GMREPO = dummy("refs/gmrepo_markers.tsv", "taxon\tphenotype\n")
dummy("refs/gmrepo_markers.json", "{}\n")
TARGET_RESULTS = dummy("refs/target_results.tsv", "sample\tspecies\treads\n")
TARGET_REF = dummy("refs/target_ref.fasta", ">a\nACGT\n")
TARGET_REF_META = dummy("refs/target_ref_meta.tsv", "accession\tspecies\n")
TARGET_FUNCTION = dummy("refs/target_function.tsv", "species\tfunction\n")
DB_MANIFEST = dummy("refs/databases.yml", "databases: {}\n")


def row(sample, library, mode="generic_16s", r1="", r2="", bam_path="", marker="16s",
        layout="paired", platform="illumina", barcode="", primer="already_trimmed"):
    return {"sample_id": sample, "library_id": library, "r1": r1, "r2": r2, "bam": bam_path,
            "analysis_mode": mode, "marker_type": marker, "read_type": "short", "layout": layout,
            "platform": platform, "barcode": barcode, "run_id": "RUN1", "chip_type": "NA",
            "primer_set": "NA", "region": "V4", "primer_status": primer, "control_type": "sample"}


def ion_pair(sample, n, folder="chip1", as_bam=False):
    make = (lambda rel: bam(rel.replace(".fastq.gz", ".bam"))) if as_bam else fastq
    community = make(f"{folder}/IonCode_{n:04d}.fastq.gz")
    target = make(f"{folder}/IonCode_{n + 1:04d}.fastq.gz")
    key = "bam_path" if as_bam else "r1"
    return [
        row(sample, f"{sample}_16S", "combined_16s_target_panel", marker="16s", layout="single",
            platform="iontorrent", barcode=f"IonCode_{n:04d}", **{key: community}),
        row(sample, f"{sample}_TARGET", "combined_16s_target_panel", marker="target_species", layout="single",
            platform="iontorrent", barcode=f"IonCode_{n + 1:04d}", **{key: target}),
    ]


def metadata(samples, groups=("Control", "Case")):
    path = DATA / f"metadata_{samples[0]}_{len(samples)}_{len(groups)}.csv"
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["sample_id", "group", "control_type"])
        for i, sample in enumerate(samples):
            writer.writerow([sample, groups[i % len(groups)], "sample"])
    return str(path)


def longitudinal_metadata(samples, timepoints=("Before", "Day 30", "After")):
    """Two subjects per group, each sampled at every timepoint (samples grouped by subject)."""
    path = DATA / f"metadata_longitudinal_{samples[0]}_{len(samples)}.csv"
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["sample_id", "group", "subject_id", "timepoint", "control_type"])
        for i, sample in enumerate(samples):
            subject = i // len(timepoints)
            writer.writerow([sample, ("Control", "Case")[subject % 2], f"SUBJ{subject + 1}",
                             timepoints[i % len(timepoints)], "sample"])
    return str(path)


def paired(sample, folder="illumina", primer="already_trimmed", stem=None):
    stem = stem or sample
    return row(sample, f"{sample}_16S", r1=fastq(f"{folder}/{stem}_R1.fastq.gz"),
               r2=fastq(f"{folder}/{stem}_R2.fastq.gz"), primer=primer)


def single(sample, folder="illumina_se", primer="already_trimmed"):
    return row(sample, f"{sample}_16S", r1=fastq(f"{folder}/{sample}.fastq.gz"), layout="single", primer=primer)


GEN = ["G01", "G02", "G03", "G04", "G05", "G06"]
ALL_DB = {"gtdb_ssu_classifier": GTDB, "greengenes2_classifier": GG2, "ncbi_16s_classifier": NCBI}
FULL_STATS = {"qiime_sampling_depth": 1000, "run_ancombc2": True, "mock_expected_composition": MOCK,
              "gmrepo_markers": GMREPO, "gmrepo_group1": "Control", "gmrepo_group2": "Case",
              "database_manifest": DB_MANIFEST, "sepp_reference": SEPP}
PRIMERS = {"primer_forward": "GTGCCAGCMGCCGCGGTAA", "primer_reverse": "GGACTACHVGGGTWTCTAAT"}

cases = {
    "g01_paired_trimmed_silva_nometa": (
        [paired(s) for s in GEN], {"analysis_mode": "generic_16s"}),
    "g02_paired_primers_alldb_fullstats": (
        [paired(s, primer="present") for s in GEN],
        {"analysis_mode": "generic_16s", "metadata": metadata(GEN), **ALL_DB, **FULL_STATS, **PRIMERS}),
    "g03_single_primers_meta_silvaprimary": (
        [single(s, primer="present") for s in GEN],
        {"analysis_mode": "generic_16s", "metadata": metadata(GEN), "taxonomy_primary": "silva",
         "run_picrust2": False, "primer_forward": PRIMERS["primer_forward"]}),
    "g04_one_single_end_sample": (
        [single("G01", folder="one_se")], {"analysis_mode": "generic_16s"}),
    "g05_bam_and_fastq_mix_meta": (
        [paired("G01"), single("G02"),
         row("G03", "G03_16S", bam_path=bam("bams/G03.bam"), layout="paired"),
         row("G04", "G04_16S", bam_path=bam("bams/G04.bam"), layout="single")],
        {"analysis_mode": "generic_16s", "metadata": metadata(GEN[:4]), "qiime_sampling_depth": 500}),
    "g06_same_file_names_two_runs": (
        [paired("G01", folder="runA", stem="S1"), paired("G02", folder="runB", stem="S1"),
         paired("G03", folder="runC", stem="S1")],
        {"analysis_mode": "generic_16s", "metadata": metadata(GEN[:3])}),
    "g07_deblur_two_db_gg2_primary": (
        [paired(s) for s in GEN],
        {"analysis_mode": "generic_16s", "amplicon_denoiser": "deblur", "deblur_trim_length": 250,
         "greengenes2_classifier": GG2, "taxonomy_primary": "greengenes2", "metadata": metadata(GEN)}),
    "g08_one_paired_sample_meta_one_group": (
        [paired("G01", folder="one_pe")],
        {"analysis_mode": "generic_16s", "metadata": metadata(["G01"], groups=("Only",)),
         "qiime_sampling_depth": 100, "run_ancombc2": True}),
    "g09_mixed_primer_status": (
        [paired("G01", primer="present"), paired("G02"), single("G03", primer="present"), single("G04")],
        {"analysis_mode": "generic_16s", **PRIMERS}),
    "g11_unoise3_single_and_paired_meta": (
        [paired("G01"), paired("G02"), single("G03"), single("G04")],
        {"analysis_mode": "generic_16s", "amplicon_denoiser": "unoise3", "unoise_minsize": 4,
         "metadata": metadata(GEN[:4])}),
    "g12_longitudinal_timepoints_core_diversity": (
        [paired(s) for s in GEN],
        {"analysis_mode": "generic_16s", "metadata": longitudinal_metadata(GEN),
         "timepoint_order": "Before,Day 30,After", "timepoint_baseline": "Before", "qiime_sampling_depth": 500}),
    "g10_validate_only": (
        [paired(s) for s in GEN[:2]], {"validate_only": True}),
    "c01_vendor_results_silva_nometa": (
        ion_pair("P01", 1) + ion_pair("P02", 3),
        {"analysis_mode": "combined_16s_target_panel", "ion_target_results": TARGET_RESULTS}),
    "c02_reference_mapping_full": (
        sum((ion_pair(f"P{i:02d}", 2 * i) for i in range(1, 7)), []),
        {"analysis_mode": "combined_16s_target_panel", "metadata": metadata([f"P{i:02d}" for i in range(1, 7)]),
         "ion_target_reference": TARGET_REF, "ion_target_reference_metadata": TARGET_REF_META,
         "run_target_function": True, "ion_target_function_database": TARGET_FUNCTION,
         "gtdb_ssu_classifier": GTDB, "greengenes2_classifier": GG2, **FULL_STATS}),
    "c03_panel_screen_meta": (
        ion_pair("P01", 1) + ion_pair("P02", 3) + ion_pair("P03", 5),
        {"analysis_mode": "combined_16s_target_panel", "ion_target_strategy": "16s_panel_screen",
         "metadata": metadata(["P01", "P02", "P03"])}),
    "c04_bam_two_chips_same_names": (
        ion_pair("P01", 1, folder="chipA", as_bam=True) + ion_pair("P02", 1, folder="chipB", as_bam=True),
        {"analysis_mode": "combined_16s_target_panel", "ion_target_results": TARGET_RESULTS,
         "metadata": metadata(["P01", "P02"])}),
    "c05_one_sample_mapping": (
        ion_pair("P01", 1, folder="chip_one"),
        {"analysis_mode": "combined_16s_target_panel", "ion_target_reference": TARGET_REF,
         "ion_target_reference_metadata": TARGET_REF_META}),
    "c06_legacy_mode_name": (
        [{**r, "analysis_mode": "ion_ampliseq_microbiome_health"} for r in ion_pair("P01", 1, folder="chip_legacy")],
        {"analysis_mode": "ion_ampliseq_microbiome_health", "ion_target_results": TARGET_RESULTS}),
}

for name, (rows, params) in cases.items():
    case_dir = CASES / name
    case_dir.mkdir(parents=True, exist_ok=True)
    with (case_dir / "samplesheet.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    full = {"input": str(case_dir / "samplesheet.csv"), "outdir": str(case_dir / "results"),
            "read_type": "short", "silva_classifier": SILVA, **params}
    (case_dir / "params.json").write_text(json.dumps(full, indent=2), encoding="utf-8")
print("\n".join(cases))
