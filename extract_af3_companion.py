"""Export one AF3 companion-data row per ranked seed/sample."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from decimal import Decimal
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parent
SCALARS = ("ptm", "iptm", "fraction_disordered", "has_clash")
BY_CHAIN = ("chain_ptm", "chain_iptm")
MATRICES = ("chain_pair_iptm", "chain_pair_pae_min")
CHAINS = ("A", "B")
HEADER = (
    "filename", "job", "seed", "sample", "ranking_score", *SCALARS,
    *(f"{key}_{chain}" for key in BY_CHAIN for chain in CHAINS),
    *(f"{key}_{a}{b}" for key in MATRICES for a in CHAINS for b in CHAINS),
    "mean_atom_plddt_cif", "mean_atom_plddt_cif_A", "mean_atom_plddt_cif_B",
)


def mean_plddt(model):
    columns = []
    sums = {b"A": 0.0, b"B": 0.0}
    counts = dict.fromkeys(sums, 0)
    indices = None
    for line in model.read_bytes().splitlines():
        if line.startswith(b"_atom_site."):
            columns.append(line.strip())
        elif line.startswith((b"ATOM ", b"HETATM ")):
            if indices is None:
                indices = (columns.index(b"_atom_site.label_asym_id"),
                           columns.index(b"_atom_site.B_iso_or_equiv"))
            chain_index, score_index = indices
            fields = line.split()
            chain = fields[chain_index]
            sums[chain] += float(fields[score_index])
            counts[chain] += 1
    if not all(counts.values()):
        raise ValueError(f"Expected confidence values for chains A and B in {model}")
    return (sum(sums.values()) / sum(counts.values()),
            *(sums[chain] / counts[chain] for chain in (b"A", b"B")))


def collect_job(job):
    ranking_csv = job / f"{job.name}_ranking_scores.csv"
    rows = []
    expected = set()
    with ranking_csv.open(newline="", encoding="utf-8-sig") as handle:
        for record in csv.DictReader(handle):
            seed, sample = record["seed"], record["sample"]
            ranking_score = record["ranking_score"]
            if not Decimal(ranking_score).is_finite():
                raise ValueError(f"Invalid ranking score for {job.name} seed {seed} sample {sample}")
            folder = job / f"seed-{seed}_sample-{sample}"
            stem = f"{job.name}_{folder.name}"
            model = folder / f"{stem}_model.cif"
            if model in expected:
                raise ValueError(f"Duplicate ranking entry for {model}")
            expected.add(model)
            with (folder / f"{stem}_summary_confidences.json").open(encoding="utf-8") as source:
                summary = json.load(source)
            rows.append((model.name, job.name, seed, sample, ranking_score,
                         *(summary[key] for key in SCALARS),
                         *(summary[key][i] for key in BY_CHAIN for i in range(2)),
                         *(summary[key][i][j] for key in MATRICES for i in range(2) for j in range(2)),
                         *mean_plddt(model)))
    if not rows or expected != set(job.glob("seed-*/*_model.cif")):
        raise ValueError(f"Ranking CSV and sampled CIF files do not match in {job}")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=ROOT / "af3_gpcr_dimer_models" / "output")
    parser.add_argument("--output", type=Path, default=ROOT / "int_iscore_gpcr_dimer" / "af3_companion.csv")
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    jobs = sorted(path for path in args.input.iterdir() if path.is_dir())
    if not jobs or not 1 <= args.workers <= 61:
        parser.error("Need at least one job and 1-61 workers")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_suffix(".csv.tmp")
    total = 0
    with temporary.open("w", newline="", encoding="utf-8") as handle, \
            ProcessPoolExecutor(max_workers=min(args.workers, len(jobs))) as pool:
        writer = csv.writer(handle)
        writer.writerow(HEADER)
        for index, rows in enumerate(pool.map(collect_job, jobs), 1):
            writer.writerows(rows)
            total += len(rows)
            if index % 50 == 0 or index == len(jobs):
                print(f"jobs={index}/{len(jobs)} samples={total}", flush=True)
    temporary.replace(args.output)


if __name__ == "__main__":
    main()
