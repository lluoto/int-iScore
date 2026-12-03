"""Build af3_samples_final.csv keyed on the 33,100 AF3 sampling models.

Joins base int-iScore scores, EC/Frustratometer backfill, orientation and AF3
companion metrics. Top-level ranked model copies are excluded. Metrics that are
not yet available are left blank and tagged with an explicit status.
"""

import argparse
import csv
import re
from pathlib import Path

PROJECT = Path(__file__).resolve().parent
RESULTS = PROJECT / "int_iscore_gpcr_dimer"
MODELS = PROJECT / "af3_gpcr_dimer_models" / "output"
SAMPLE_RE = re.compile(r"_seed-\d+_sample-\d+_model\.cif$")
ERROR_RE = re.compile(r"^(\S+_model\.cif) (ec|frustration)$")

BASE_METRICS = ("dope", "soap", "sc", "cpscore", "bsa", "pairs",
                "interface_residues", "ramachandran")
ORIENTATION = ("orientation_score", "bundle_score", "tm_median_score", "angle_deg",
               "Ta", "Tb", "tm_cosines", "annotation_a", "annotation_b")
COMPANION = ("ranking_score", "ptm", "iptm", "fraction_disordered", "has_clash",
             "chain_ptm_A", "chain_ptm_B", "chain_iptm_A", "chain_iptm_B",
             "chain_pair_iptm_AA", "chain_pair_iptm_AB", "chain_pair_iptm_BA",
             "chain_pair_iptm_BB", "chain_pair_pae_min_AA", "chain_pair_pae_min_AB",
             "chain_pair_pae_min_BA", "chain_pair_pae_min_BB",
             "mean_atom_plddt_cif", "mean_atom_plddt_cif_A", "mean_atom_plddt_cif_B")
HEADER = ("filename", "job", "seed", "sample",
          *BASE_METRICS, "base_status",
          "ec", "ec_status", "ec_detail",
          "frustration", "frustration_status", "frustration_detail",
          *ORIENTATION, "orientation_status", "orientation_detail",
          *COMPANION, "companion_status")


def read_csv(path):
    if not path.exists() or not path.stat().st_size:
        return []
    raw = path.read_bytes()
    if not raw.endswith(b"\n"):
        raw = raw[:raw.rfind(b"\n") + 1]
    text = raw.decode("utf-8-sig")
    reader = csv.DictReader(text.splitlines())
    rows = []
    for row in reader:
        if None in row:
            raise ValueError(f"Incomplete CSV row in {path}: {row.get(None)}")
        rows.append(row)
    return rows


def metric_field(rows, failed, filename, metric):
    key = (filename, metric)
    if key in rows:
        value, status = rows[key]
        if status == "ok":
            return value, "ok", ""
        return "", status or "missing", status or ""
    if key in failed:
        return "", "failed", failed[key]
    return "", "missing", "pending_backfill"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=RESULTS)
    parser.add_argument("--models", type=Path, default=MODELS)
    parser.add_argument("--output", type=Path, default=RESULTS / "af3_samples_final.csv")
    parser.add_argument("--report", type=Path, default=RESULTS / "af3_samples_final_report.txt")
    args = parser.parse_args()
    res = args.results

    base = {}
    ranked_base = []
    for row in read_csv(res / "af3_all_results.csv"):
        if SAMPLE_RE.search(row["filename"]):
            base[row["filename"]] = row
        else:
            ranked_base.append(row["filename"])

    orientation = {}
    ranked_orientation = 0
    for row in read_csv(res / "af3_orientation.csv"):
        if SAMPLE_RE.search(row["filename"]):
            orientation[row["filename"]] = row
        else:
            ranked_orientation += 1

    companion = {}
    for row in read_csv(res / "af3_companion.csv"):
        companion[row["filename"]] = row

    raw_rank = {}
    if args.models.is_dir():
        for job in sorted(path for path in args.models.iterdir() if path.is_dir()):
            ranking_csv = job / f"{job.name}_ranking_scores.csv"
            if not ranking_csv.is_file():
                continue
            for row in read_csv(ranking_csv):
                raw_rank[(job.name, row["seed"], row["sample"])] = row["ranking_score"]

    disk_samples = {path.name for path in args.models.rglob("*_model.cif")
                    if path.parent.name.startswith("seed-")} if args.models.is_dir() else set()

    ec_rows = {}
    ec_duplicates = []
    for row in read_csv(res / "af3_ec_frustration.csv"):
        key = (row["filename"], row["metric"])
        if key in ec_rows:
            ec_duplicates.append(key)
        ec_rows[key] = (row["value"], row["status"])

    failed = {}
    errors_path = res / "af3_ec_frustration.errors.log"
    if errors_path.exists():
        lines = errors_path.read_text(encoding="utf-8", errors="replace").splitlines()
        for index, line in enumerate(lines):
            match = ERROR_RE.match(line.strip())
            if match:
                detail = lines[index + 1].strip() if index + 1 < len(lines) else "error"
                failed[(match.group(1), match.group(2))] = detail

    expected = set(base)
    records = []
    rank_mismatch = []
    for filename, brow in base.items():
        crow = companion.get(filename)
        orow = orientation.get(filename)
        if crow is None:
            raise ValueError(f"Missing companion row for {filename}")
        record = {"filename": filename,
                  "job": crow["job"], "seed": crow["seed"], "sample": crow["sample"]}
        complete = True
        for metric in BASE_METRICS:
            value = brow.get(metric, "")
            if value.strip() == "":
                complete = False
            record[metric] = value
        record["base_status"] = "ok" if complete else "missing"

        for metric in ("ec", "frustration"):
            value, status, detail = metric_field(ec_rows, failed, filename, metric)
            record[metric] = value
            record[f"{metric}_status"] = status
            record[f"{metric}_detail"] = detail

        if orow is None:
            for column in ORIENTATION:
                record[column] = ""
            record["orientation_status"] = "missing"
            record["orientation_detail"] = "not_in_orientation_table"
        else:
            for column in ORIENTATION:
                record[column] = orow.get(column, "")
            record["orientation_status"] = orow.get("status", "missing")
            record["orientation_detail"] = orow.get("detail", "")

        for column in COMPANION:
            record[column] = crow.get(column, "")
        record["companion_status"] = "ok"

        raw = raw_rank.get((record["job"], record["seed"], record["sample"]))
        if raw is not None and raw != record["ranking_score"]:
            rank_mismatch.append(filename)
        records.append(record)

    records.sort(key=lambda r: (r["job"], int(r["seed"]), int(r["sample"])))

    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_suffix(".csv.tmp")
    with temporary.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=HEADER)
        writer.writeheader()
        writer.writerows(records)
    temporary.replace(args.output)

    final_keys = {r["filename"] for r in records}
    duplicate_keys = len(records) - len(final_keys)
    missing_keys = sorted(expected - final_keys)
    missing_base = sorted(expected - set(base))
    missing_orientation = sorted(expected - set(orientation))
    missing_companion = sorted(expected - set(companion))

    def tally(metric):
        counts = {}
        for r in records:
            counts[r[f"{metric}_status"]] = counts.get(r[f"{metric}_status"], 0) + 1
        return counts

    q7 = [r for r in records if r["orientation_status"] != "ok"]
    q7_jobs = {}
    for r in q7:
        q7_jobs[r["job"]] = q7_jobs.get(r["job"], 0) + 1

    lines = []
    lines.append("AF3 GPCR dimer sampling-model master table")
    lines.append(f"final_rows={len(records)} expected_samples={len(expected)}")
    lines.append(f"duplicate_keys={duplicate_keys} missing_keys={len(missing_keys)}")
    lines.append(f"excluded_ranked_copies_base={len(ranked_base)} "
                 f"excluded_ranked_copies_orientation={ranked_orientation}")
    lines.append(f"base_metric_complete={sum(r['base_status']=='ok' for r in records)} "
                 f"base_missing={sum(r['base_status']!='ok' for r in records)}")
    lines.append(f"base_missing_keys={len(missing_base)} "
                 f"orientation_missing_keys={len(missing_orientation)} "
                 f"companion_missing_keys={len(missing_companion)}")
    lines.append(f"ec_status={tally('ec')}")
    lines.append(f"frustration_status={tally('frustration')}")
    orientation_status = {}
    for r in records:
        orientation_status[r["orientation_status"]] = orientation_status.get(r["orientation_status"], 0) + 1
    lines.append(f"orientation_status={orientation_status}")
    lines.append(f"companion_status_ok={sum(r['companion_status']=='ok' for r in records)}")
    lines.append(f"ec_duplicate_keys={len(ec_duplicates)} backfill_failed_keys={len(failed)}")
    lines.append(f"ranking_score_raw_mismatches={len(rank_mismatch)} raw_ranking_entries={len(raw_rank)}")
    if disk_samples:
        lines.append(f"disk_sample_keys={len(disk_samples)} "
                     f"final_missing_from_disk={len(final_keys - disk_samples)} "
                     f"disk_missing_from_final={len(disk_samples - final_keys)}")
    lines.append(f"orientation_not_ok_by_job={q7_jobs}")
    for r in q7[:3]:
        lines.append(f"  example_unscored={r['filename']} detail={r['orientation_detail']}")
    if missing_keys:
        lines.append(f"missing_key_examples={missing_keys[:10]}")
    report = "\n".join(lines) + "\n"
    args.report.write_text(report, encoding="utf-8")
    print(report, end="")


if __name__ == "__main__":
    main()
