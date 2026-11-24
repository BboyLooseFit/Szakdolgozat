#!/usr/bin/env python3
"""Build per-method and combined summaries for the top10 binning comparison."""

from __future__ import annotations

import argparse
import csv
import gzip
import re
import statistics
from pathlib import Path
from typing import Iterable

# This file lives in <repo>/scripts/, so the repository root is its parent.
REPO_ROOT = Path(__file__).resolve().parents[1]

METHODS = [
    {"key": "semibin2", "label": "SemiBin2 2.5.0", "config_sample_id": "top10"},
    {"key": "comebin", "label": "COMEBin 1.1.0", "config_sample_id": "top10_comebin"},
]

# Keep this schema compatible with results/semibin2/10_reference_summary.tsv.
REFERENCE_COLUMNS = [
    "sample_id",
    "bacterium_name",
    "reference_accession",
    "relative_abundance_fraction",
    "relative_abundance_percent",
    "MeSS_reads_estimate",
    "simulated_reads_from_MeSS_BAM",
    "sample_total_reads",
    "sample_total_bases_bp",
    "sample_mean_read_length_bp",
    "sample_min_read_length_bp",
    "sample_max_read_length_bp",
    "MeSS_bases",
    "binning_tool",
    "best_candidate_bin",
    "FastANI_ANI_percent",
    "FastANI_reference_fragment_fraction_percent",
    "identifiable_0_1",
    "CheckM2_completeness_percent",
    "CheckM2_contamination_percent",
    "CheckM2_strain_heterogeneity",
    "QUAST_genome_fraction_percent",
    "QUAST_contig_count",
    "QUAST_total_assembly_length_bp",
    "QUAST_N50_bp",
    "QUAST_NG50_bp",
    "reference_genome_size_bp",
    "reference_GC_percent",
    "sequencing_technology",
    "simulation_model",
    "target_mean_read_length_bp",
    "simulation_accuracy",
    "simulation_ratio",
    "global_seed",
]

COMPARISON_COLUMNS = REFERENCE_COLUMNS.copy()
COMPARISON_COLUMNS.insert(COMPARISON_COLUMNS.index("identifiable_0_1"), "reciprocal_best_hit_0_1")
COMPARISON_COLUMNS.insert(COMPARISON_COLUMNS.index("QUAST_genome_fraction_percent"), "QUAST_misassemblies")

METHOD_SUMMARY_COLUMNS = [
    "binning_tool",
    "number_of_bins",
    "bins_with_CheckM2_results",
    "binned_contig_count",
    "assembly_contig_count",
    "binned_contig_percent",
    "binned_bases_bp",
    "assembly_bases_bp",
    "binned_bases_percent",
    "CheckM2_medium_quality_bins",
    "CheckM2_high_quality_candidates",
    "identifiable_references",
    "total_references",
    "mean_identifiable_QUAST_genome_fraction_percent",
]

BIN_QUALITY_COLUMNS = [
    "bin_id",
    "bin_file",
    "contig_count",
    "total_length_bp",
    "N50_bp",
    "GC_percent",
    "CheckM2_completeness_percent",
    "CheckM2_contamination_percent",
    "CheckM2_strain_heterogeneity",
    "CheckM2_completeness_model",
    "FastANI_best_reference",
    "FastANI_ANI_percent",
    "FastANI_bin_fragment_fraction_percent",
    "reciprocal_best_hit_0_1",
    "identifiable_0_1",
]


def read_tsv(path: Path, *, required: bool = True) -> list[dict[str, str]]:
    if not path.is_file():
        if required:
            raise FileNotFoundError(f"Required TSV file not found: {path}")
        return []
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_config(path: Path, sample_id: str) -> dict[str, str]:
    rows = read_tsv(path)
    matches = [row for row in rows if row.get("sample_id") == sample_id]
    if len(matches) != 1:
        raise ValueError(
            f"Expected exactly one row for sample_id={sample_id!r} in {path}; found {len(matches)}."
        )
    return matches[0]


def resolve_path(value: str, root: Path) -> Path:
    path = Path(value).expanduser()
    if not path.is_absolute():
        path = root / path
    return path.resolve()


def accession_from(value: str) -> str | None:
    match = re.search(r"GCF_\d+\.\d+", str(value))
    return match.group(0) if match else None


def bin_name_from(value: str) -> str:
    name = Path(str(value)).name
    for suffix in (".fasta.gz", ".fna.gz", ".fa.gz", ".fasta", ".fna", ".fa"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return name


def number(value: object, decimals: int = 2) -> str:
    try:
        return f"{float(value):.{decimals}f}"
    except (TypeError, ValueError):
        return "NA"


def index_by_accession(rows: Iterable[dict[str, str]], fields: list[str]) -> dict[str, dict[str, str]]:
    indexed: dict[str, dict[str, str]] = {}
    for row in rows:
        for field in fields:
            accession = accession_from(row.get(field, ""))
            if accession:
                indexed[accession] = row
                break
    return indexed


def read_fastani(path: Path, reverse: bool = False) -> list[dict[str, object]]:
    """Read native headerless FastANI five-column output."""
    rows: list[dict[str, object]] = []
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 5:
                continue
            try:
                ani = float(fields[2])
                matched = int(fields[3])
                total = int(fields[4])
            except ValueError:
                continue
            if total <= 0:
                continue
            if reverse:
                accession = accession_from(fields[0])
                bin_id = bin_name_from(fields[1])
            else:
                bin_id = bin_name_from(fields[0])
                accession = accession_from(fields[1])
            if accession and bin_id:
                rows.append({
                    "accession": accession,
                    "bin": bin_id,
                    "ani": ani,
                    "matched": matched,
                    "total": total,
                    "fraction": 100.0 * matched / total,
                })
    return rows


def best_hits(forward_rows: list[dict[str, object]], reverse_rows: list[dict[str, object]]):
    forward_best: dict[str, dict[str, object]] = {}
    reverse_best: dict[str, dict[str, object]] = {}
    for row in forward_rows:
        bin_id = str(row["bin"])
        if bin_id not in forward_best or float(row["ani"]) > float(forward_best[bin_id]["ani"]):
            forward_best[bin_id] = row
    for row in reverse_rows:
        accession = str(row["accession"])
        if accession not in reverse_best or float(row["ani"]) > float(reverse_best[accession]["ani"]):
            reverse_best[accession] = row
    return forward_best, reverse_best


def read_quast_report(path: Path | None) -> dict[str, str]:
    if path is None or not path.is_file():
        return {}
    metrics: dict[str, str] = {}
    with path.open(newline="", encoding="utf-8") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if len(row) >= 2:
                metrics[row[0].strip()] = row[1].strip()
    return metrics


def find_quast_report(quast_dir: Path, bin_id: str, accession: str) -> Path | None:
    candidates = [
        quast_dir / "reports" / f"{bin_id}_vs_{accession}" / "report.tsv",
        quast_dir / "reports" / bin_id / "report.tsv",
    ]
    return next((path for path in candidates if path.is_file()), None)


def fastq_statistics(path: Path) -> dict[str, object]:
    opener = gzip.open if path.name.endswith(".gz") else open
    count = total_bases = 0
    min_len: int | None = None
    max_len = 0
    with opener(path, "rt", encoding="utf-8") as handle:
        while True:
            header = handle.readline()
            if not header:
                break
            sequence = handle.readline().rstrip("\r\n")
            plus = handle.readline()
            quality = handle.readline()
            if not sequence or not plus or not quality or not header.startswith("@") or not plus.startswith("+"):
                raise ValueError(f"Invalid or incomplete FASTQ record in {path}")
            length = len(sequence)
            count += 1
            total_bases += length
            min_len = length if min_len is None else min(min_len, length)
            max_len = max(max_len, length)
    return {
        "read_count": count,
        "total_bases": total_bases,
        "mean_length": total_bases / count if count else 0,
        "min_length": min_len if min_len is not None else "NA",
        "max_length": max_len if count else "NA",
    }


def find_fastq(sample_dir: Path, sample_id: str) -> Path:
    fastq_dir = sample_dir / "fastq"
    for suffix in (".fq.gz", ".fastq.gz", ".fq", ".fastq"):
        candidate = fastq_dir / f"{sample_id}{suffix}"
        if candidate.is_file():
            return candidate
    # The configured sample ID may differ from the actual MeSS filename.
    candidates = sorted(list(fastq_dir.glob("*.fq.gz")) + list(fastq_dir.glob("*.fastq.gz")) + list(fastq_dir.glob("*.fq")) + list(fastq_dir.glob("*.fastq")))
    if len(candidates) == 1:
        return candidates[0]
    raise FileNotFoundError(f"FASTQ for sample {sample_id} not found unambiguously in {fastq_dir}")


def fasta_sequences(path: Path):
    """Yield (contig_id, sequence) from plain or gzipped FASTA."""
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as handle:
        contig_id = None
        parts: list[str] = []
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if contig_id is not None:
                    yield contig_id, "".join(parts)
                contig_id = line[1:].split()[0]
                parts = []
            else:
                if contig_id is None:
                    raise ValueError(f"FASTA sequence before header in {path}")
                parts.append(line)
        if contig_id is not None:
            yield contig_id, "".join(parts)


def fasta_file_metrics(path: Path) -> dict[str, object]:
    lengths: list[int] = []
    gc = bases = 0
    for _contig_id, sequence in fasta_sequences(path):
        length = len(sequence)
        lengths.append(length)
        upper = sequence.upper()
        gc += upper.count("G") + upper.count("C")
        bases += sum(upper.count(base) for base in "ACGT")
    total = sum(lengths)
    n50 = 0
    cumulative = 0
    for length in sorted(lengths, reverse=True):
        cumulative += length
        if cumulative >= total / 2:
            n50 = length
            break
    return {
        "contig_count": len(lengths),
        "total_length_bp": total,
        "n50_bp": n50,
        "gc_percent": 100.0 * gc / bases if bases else "NA",
    }


def fasta_directory_metrics(bin_dir: Path) -> tuple[list[Path], int, set[str], int]:
    suffixes = (".fa", ".fna", ".fasta", ".fa.gz", ".fna.gz", ".fasta.gz")
    files = sorted(path for path in bin_dir.iterdir() if path.is_file() and path.name.endswith(suffixes))
    if not files:
        raise FileNotFoundError(f"No FASTA bins found in {bin_dir}")
    all_ids: set[str] = set()
    total_bp = 0
    for fasta in files:
        for contig_id, sequence in fasta_sequences(fasta):
            all_ids.add(contig_id)
            total_bp += len(sequence)
    return files, len(all_ids), all_ids, total_bp


def assembly_statistics(path: Path) -> tuple[int, int]:
    count = total_bp = 0
    for _contig_id, sequence in fasta_sequences(path):
        count += 1
        total_bp += len(sequence)
    return count, total_bp


def write_tsv(path: Path, columns: list[str], rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, default=Path.home() / "szakdolgozat" / "MeSS")
    parser.add_argument("--sample-id", default="top10", help="MeSS sample identifier")
    parser.add_argument("--results-root", type=Path, default=REPO_ROOT / "results")
    parser.add_argument("--force", action="store_true", help="Allow replacing output files")
    args = parser.parse_args()

    data_root = args.data_root.expanduser().resolve()
    if not data_root.is_dir():
        raise NotADirectoryError(data_root)
    results_root = args.results_root.expanduser()
    if not results_root.is_absolute():
        results_root = REPO_ROOT / results_root
    results_root = results_root.resolve()

    config_dir = REPO_ROOT / "config"
    simulation = read_config(config_dir / "simulation_parameters.tsv", args.sample_id)
    community_file = resolve_path(simulation["community_file"], data_root)
    sample_dir = resolve_path(simulation["output_dir"], data_root)
    community_rows = read_tsv(community_file)
    if len(community_rows) != 10:
        print(f"WARNING: expected 10 reference rows, found {len(community_rows)}")

    taxonomy = index_by_accession(read_tsv(sample_dir / "assembly_finder/taxonomy.tsv"), ["accession"])
    assemblies = index_by_accession(read_tsv(sample_dir / "assembly_finder/assembly_summary.tsv"), ["accession", "assembly_accession", "assembly_name"])
    coverage = index_by_accession(read_tsv(sample_dir / "coverages.tsv"), ["fasta", "accession"])

    read_stats_path = data_root / "results/qc/fastani/simulated_reads_by_reference.tsv"
    read_stats = index_by_accession(read_tsv(read_stats_path), ["reference_accession"])
    fastq_file = find_fastq(sample_dir, args.sample_id)
    fq_stats = fastq_statistics(fastq_file)
    sample_total_reads = str(fq_stats["read_count"])

    assembly_path = resolve_path("results/assembly/top10/flye/assembly.fasta", data_root)
    assembly_contigs, assembly_bp = assembly_statistics(assembly_path)

    # Refuse to overwrite any existing deliverable unless --force was supplied.
    expected_outputs = [
        results_root / "comebin" / "10_reference_summary.tsv",
        results_root / "comebin" / "bin_quality_summary.tsv",
        results_root / "comparison" / "10_reference_binning_comparison.tsv",
        results_root / "comparison" / "binning_method_summary.tsv",
    ]
    existing = [path for path in expected_outputs if path.exists()]
    if existing and not args.force:
        raise FileExistsError(
            "Output file(s) already exist; no files were changed. Use --force only after backing them up:\n"
            + "\n".join(str(path) for path in existing)
        )

    all_reference_rows: list[dict[str, object]] = []
    method_summary_rows: list[dict[str, object]] = []
    comebin_bin_rows: list[dict[str, object]] = []

    for method in METHODS:
        sid = method["config_sample_id"]
        fastani_config = read_config(config_dir / "fastani_parameters.tsv", sid)
        quast_config = read_config(config_dir / "quast_parameters.tsv", sid)
        checkm_config = read_config(config_dir / "checkm2_parameters.tsv", sid)

        bins_dir = resolve_path(fastani_config["bins_dir"], data_root)
        fastani_dir = resolve_path(fastani_config["output_dir"], data_root)
        checkm_dir = resolve_path(checkm_config["output_dir"], data_root)
        quast_dir = resolve_path(quast_config["output_dir"], data_root)

        forward_file = fastani_dir / "bin_vs_reference.tsv"
        reverse_file = fastani_dir / "reference_vs_bins.tsv"
        checkm_file = checkm_dir / "quality_report.tsv"
        for required in (bins_dir, forward_file, reverse_file, checkm_file):
            if not required.exists():
                raise FileNotFoundError(f"Required {method['label']} result is missing: {required}")

        forward_best, reverse_best = best_hits(
            read_fastani(forward_file), read_fastani(reverse_file, reverse=True)
        )
        minimum_ani = float(fastani_config["minimum_ani"])
        minimum_fraction = float(fastani_config["minimum_reference_fragment_fraction"])
        checkm_rows = read_tsv(checkm_file)
        checkm_by_bin = {
            bin_name_from(row.get("Name", "")): row
            for row in checkm_rows if row.get("Name")
        }

        bin_files, binned_contigs, binned_ids, binned_bp = fasta_directory_metrics(bins_dir)
        medium_bins = high_candidates = 0
        for cm in checkm_by_bin.values():
            try:
                completeness = float(cm.get("Completeness", "nan"))
                contamination = float(cm.get("Contamination", "nan"))
            except (TypeError, ValueError):
                continue
            # Keep medium and high candidates as separate, exclusive groups.
            # High candidates still require separate rRNA/tRNA checks before
            # they can be described as MIMAG high-quality MAGs.
            if 50 <= completeness < 90 and contamination < 10:
                medium_bins += 1
            if completeness > 90 and contamination < 5:
                high_candidates += 1

        method_rows: list[dict[str, object]] = []
        genome_fractions: list[float] = []
        for community in community_rows:
            accession = accession_from(community.get("accession", ""))
            if not accession:
                continue
            meta = assemblies.get(accession, {})
            tax = taxonomy.get(accession, {})
            cov = coverage.get(accession, {})
            read = read_stats.get(accession, {})
            organism = tax.get("name") or meta.get("biosample.description.organism_name") or "NA"

            try:
                abundance_value = float(community.get("seq_abundance", "nan"))
                abundance_fraction = f"{abundance_value:.6f}"
                abundance_percent = f"{abundance_value * 100:.3f}"
            except (TypeError, ValueError):
                abundance_fraction = abundance_percent = "NA"

            reverse_hit = reverse_best.get(accession, {})
            candidate = str(reverse_hit.get("bin", "NA"))
            reciprocal = bool(
                candidate != "NA"
                and candidate in forward_best
                and str(forward_best[candidate]["accession"]) == accession
            )
            ani = float(reverse_hit.get("ani", 0.0)) if reverse_hit else 0.0
            fraction = float(reverse_hit.get("fraction", 0.0)) if reverse_hit else 0.0
            identifiable = bool(reciprocal and ani >= minimum_ani and fraction >= minimum_fraction)
            cm = checkm_by_bin.get(candidate, {}) if identifiable else {}
            quast = read_quast_report(find_quast_report(quast_dir, candidate, accession)) if identifiable else {}

            reference_size = meta.get("total_sequence_length") or cov.get("seq_len", "NA")
            row = {
                "sample_id": community.get("sample", args.sample_id),
                "bacterium_name": organism,
                "reference_accession": accession,
                "relative_abundance_fraction": abundance_fraction,
                "relative_abundance_percent": abundance_percent,
                "MeSS_reads_estimate": number(read.get("MeSS_reads_estimate") or cov.get("reads")),
                "simulated_reads_from_MeSS_BAM": read.get("primary_mapped_reads", "NA"),
                "sample_total_reads": sample_total_reads,
                "sample_total_bases_bp": str(fq_stats["total_bases"]),
                "sample_mean_read_length_bp": number(fq_stats["mean_length"], 1),
                "sample_min_read_length_bp": str(fq_stats["min_length"]),
                "sample_max_read_length_bp": str(fq_stats["max_length"]),
                "MeSS_bases": read.get("MeSS_bases") or cov.get("bases", "NA"),
                "binning_tool": method["label"],
                "best_candidate_bin": candidate,
                "FastANI_ANI_percent": number(ani) if reverse_hit else "NA",
                "FastANI_reference_fragment_fraction_percent": number(fraction) if reverse_hit else "NA",
                "identifiable_0_1": str(int(identifiable)),
                "CheckM2_completeness_percent": number(cm.get("Completeness")),
                "CheckM2_contamination_percent": number(cm.get("Contamination")),
                "CheckM2_strain_heterogeneity": cm.get("Strain heterogeneity", "NA"),
                "QUAST_genome_fraction_percent": quast.get("Genome fraction (%)", "NA"),
                "QUAST_contig_count": quast.get("# contigs", "NA"),
                "QUAST_total_assembly_length_bp": quast.get("Total length", "NA"),
                "QUAST_N50_bp": quast.get("N50", "NA"),
                "QUAST_NG50_bp": quast.get("NG50", "NA"),
                "reference_genome_size_bp": reference_size,
                "reference_GC_percent": meta.get("gc_percent", "NA"),
                "sequencing_technology": simulation.get("technology", "NA").upper(),
                "simulation_model": simulation.get("model", "NA"),
                "target_mean_read_length_bp": simulation.get("mean_length_bp", "NA"),
                "simulation_accuracy": simulation.get("accuracy", "NA"),
                "simulation_ratio": simulation.get("ratio", "NA"),
                "global_seed": simulation.get("seed", "NA"),
            }
            method_rows.append(row)
            comparison_row = dict(row)
            comparison_row["reciprocal_best_hit_0_1"] = str(int(reciprocal))
            comparison_row["QUAST_misassemblies"] = quast.get("# misassemblies", "NA")
            all_reference_rows.append(comparison_row)
            try:
                gf = float(quast.get("Genome fraction (%)", ""))
                genome_fractions.append(gf)
            except (TypeError, ValueError):
                pass

        # Per-method quality overview.
        method_identifiable = sum(int(row["identifiable_0_1"]) for row in method_rows)
        binned_contig_pct = 100.0 * binned_contigs / assembly_contigs if assembly_contigs else 0.0
        binned_bp_pct = 100.0 * binned_bp / assembly_bp if assembly_bp else 0.0
        method_summary_rows.append({
            "binning_tool": method["label"],
            "number_of_bins": len(bin_files),
            "bins_with_CheckM2_results": len(checkm_by_bin),
            "binned_contig_count": binned_contigs,
            "assembly_contig_count": assembly_contigs,
            "binned_contig_percent": f"{binned_contig_pct:.2f}",
            "binned_bases_bp": binned_bp,
            "assembly_bases_bp": assembly_bp,
            "binned_bases_percent": f"{binned_bp_pct:.2f}",
            "CheckM2_medium_quality_bins": medium_bins,
            "CheckM2_high_quality_candidates": high_candidates,
            "identifiable_references": method_identifiable,
            "total_references": len(method_rows),
            "mean_identifiable_QUAST_genome_fraction_percent": f"{statistics.mean(genome_fractions):.3f}" if genome_fractions else "NA",
        })

        if method["key"] == "comebin":
            for fasta in bin_files:
                bin_id = bin_name_from(fasta.name)
                metrics = fasta_file_metrics(fasta)
                cm = checkm_by_bin.get(bin_id, {})
                hit = forward_best.get(bin_id, {})
                accession = str(hit.get("accession", "NA"))
                ani = float(hit.get("ani", 0.0)) if hit else 0.0
                fraction = float(hit.get("fraction", 0.0)) if hit else 0.0
                reciprocal = bool(
                    hit
                    and accession in reverse_best
                    and str(reverse_best[accession]["bin"]) == bin_id
                )
                identifiable = bool(
                    reciprocal and ani >= minimum_ani and fraction >= minimum_fraction
                )
                comebin_bin_rows.append({
                    "bin_id": bin_id,
                    "bin_file": fasta.name,
                    "contig_count": metrics["contig_count"],
                    "total_length_bp": metrics["total_length_bp"],
                    "N50_bp": metrics["n50_bp"],
                    "GC_percent": number(metrics["gc_percent"]),
                    "CheckM2_completeness_percent": cm.get("Completeness", "NA"),
                    "CheckM2_contamination_percent": cm.get("Contamination", "NA"),
                    "CheckM2_strain_heterogeneity": cm.get("Strain heterogeneity", "NA"),
                    "CheckM2_completeness_model": cm.get("Completeness_Model_Used", "NA"),
                    "FastANI_best_reference": accession,
                    "FastANI_ANI_percent": number(ani) if hit else "NA",
                    # This is the fraction of the bin (the FastANI query)
                    # represented in the reference, not reference coverage.
                    "FastANI_bin_fragment_fraction_percent": number(fraction) if hit else "NA",
                    "reciprocal_best_hit_0_1": str(int(reciprocal)),
                    "identifiable_0_1": str(int(identifiable)),
                })

        print(
            f"{method['label']}: bins={len(bin_files)}, binned_contigs={binned_contigs}/{assembly_contigs}, "
            f"identifiable_references={method_identifiable}/{len(method_rows)}"
        )

    if len(all_reference_rows) != len(community_rows) * len(METHODS):
        raise RuntimeError(
            f"Expected {len(community_rows) * len(METHODS)} comparison rows, got {len(all_reference_rows)}"
        )

    # Per-method COMEBin deliverables, matching the existing SemiBin2 layout.
    write_tsv(results_root / "comebin" / "10_reference_summary.tsv", REFERENCE_COLUMNS,
              [row for row in all_reference_rows if row["binning_tool"] == "COMEBin 1.1.0"])
    write_tsv(results_root / "comebin" / "bin_quality_summary.tsv", BIN_QUALITY_COLUMNS, comebin_bin_rows)
    write_tsv(results_root / "comparison" / "10_reference_binning_comparison.tsv", COMPARISON_COLUMNS, all_reference_rows)
    write_tsv(results_root / "comparison" / "binning_method_summary.tsv", METHOD_SUMMARY_COLUMNS, method_summary_rows)

    print(f"\nCOMEBin reference summary: {results_root / 'comebin' / '10_reference_summary.tsv'}")
    print(f"COMEBin bin quality: {results_root / 'comebin' / 'bin_quality_summary.tsv'}")
    print(f"Combined reference comparison: {results_root / 'comparison' / '10_reference_binning_comparison.tsv'}")
    print(f"Method summary: {results_root / 'comparison' / 'binning_method_summary.tsv'}")
    print(f"Reference comparison rows: {len(all_reference_rows)}")
    print("Comparison summary generation completed.")


if __name__ == "__main__":
    main()
