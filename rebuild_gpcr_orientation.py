"""Recalculate signed GPCR bundle and TM1-TM7 orientation from AF3 CIFs."""

import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
import csv
import json
import os
from pathlib import Path
import re
from urllib.error import HTTPError
from urllib.request import urlopen

PROJECT = Path(__file__).resolve().parent
CA_LINE = re.compile(rb"^ATOM[ \t]+\d+[ \t]+C[ \t]+CA[ \t]+[^\r\n]+", re.MULTILINE)
TMS = [f"TM{i}" for i in range(1, 8)]
HEADER = ["filename", "orientation_score", "bundle_score", "tm_median_score", "angle_deg",
          "Ta", "Tb", "tm_cosines", "annotation_a", "annotation_b", "status", "detail"]


def get_json(url):
    for attempt in range(3):
        try:
            with urlopen(url, timeout=12) as response:
                return json.load(response)
        except OSError as error:
            if attempt == 2 or (isinstance(error, HTTPError) and error.code in (400, 404)):
                raise


def annotate(accession):
    try:
        protein = get_json(f"https://gpcrdb.org/services/protein/accession/{accession}/")
        entry = protein["entry_name"]
        residues = get_json(f"https://gpcrdb.org/services/residues/extended/{entry}/")
        positions = [[r["sequence_number"] for r in residues if r["protein_segment"] == tm] for tm in TMS]
        if all(len(p) >= 8 for p in positions):
            return accession, [protein["sequence"], positions, f"GPCRdb:{entry}"], None
        gpcrdb_error = "missing TM segments"
    except (OSError, ValueError, KeyError, TypeError) as error:
        gpcrdb_error = str(error)

    try:
        entry = get_json(f"https://rest.uniprot.org/uniprotkb/{accession}.json")
        locations = [(f["location"]["start"]["value"], f["location"]["end"]["value"])
                     for f in entry.get("features", []) if f["type"] == "Transmembrane"]
        if len(locations) == 7:
            return accession, [entry["sequence"]["value"],
                               [list(range(a, b + 1)) for a, b in sorted(locations)],
                               f"UniProt:{accession}"], None
        uniprot_error = f"{len(locations)} annotated TM segments"
    except (OSError, ValueError, KeyError, TypeError) as error:
        uniprot_error = str(error)
    return accession, None, f"GPCRdb: {gpcrdb_error}, UniProt: {uniprot_error}"


def read_ca(path):
    from Bio.Data.PDBData import protein_letters_3to1

    chains = {b"A": {}, b"B": {}}
    for match in CA_LINE.finditer(path.read_bytes()):
        fields = match[0].split()
        chain = chains.get(fields[6])
        if chain is not None:
            chain[int(fields[8])] = (protein_letters_3to1.get(fields[5].decode(), "X"),
                                     tuple(map(float, fields[10:13])))
    if not all(chains.values()):
        raise ValueError("Missing C-alpha atoms for chain A or B")
    return tuple(chains.values())


def map_positions(atoms, annotation):
    from Bio.Align import PairwiseAligner

    reference, helices, _ = annotation
    ids = sorted(atoms)
    sequence = "".join(atoms[i][0] for i in ids)
    start = reference.find(sequence)
    if start >= 0 and reference.find(sequence, start + 1) == -1:
        mapping = {start + i + 1: label for i, label in enumerate(ids)}
    else:
        aligner = PairwiseAligner(mode="local", match_score=3, mismatch_score=-3,
                                  open_gap_score=-8, extend_gap_score=-1)
        alignment = aligner.align(reference, sequence)[0]
        mapping = {}
        identities = 0
        for ref_span, model_span in zip(*alignment.aligned):
            for r, m in zip(range(*ref_span), range(*model_span)):
                mapping[r + 1] = ids[m]
                identities += reference[r] == sequence[m]
        if len(mapping) < 0.90 * len(ids) or identities < 0.95 * len(mapping):
            raise ValueError("AF3 chain sequence does not match reference annotation")
    positions = [[mapping[p] for p in helix if p in mapping] for helix in helices]
    if any(len(p) < 8 or len(p) < 0.6 * len(h) for p, h in zip(positions, helices)):
        raise ValueError("Insufficient AF3 coverage of annotated TM1-TM7")
    return positions


def directed_axes(atoms, helices):
    import numpy as np

    vectors = []
    for i, helix in enumerate(helices):
        xyz = np.array([atoms[p][1] for p in helix])
        delta = xyz[-4:].mean(axis=0) - xyz[:4].mean(axis=0)
        axis = np.linalg.svd(xyz - xyz.mean(axis=0), full_matrices=False)[2][0]
        if axis @ delta < 0:
            axis = -axis
        # GPCR helices alternate crossings. TM1 runs extracellular to intracellular.
        vectors.append(axis if i % 2 == 0 else -axis)
    vectors = np.array(vectors)
    mean = vectors.mean(axis=0)
    length = np.linalg.norm(mean)
    if not length:
        raise ValueError("Undefined directed bundle axis")
    return mean / length, vectors


def calculate(atoms, positions):
    import numpy as np

    (ta, tm_a), (tb, tm_b) = (directed_axes(chain, helices) for chain, helices in zip(atoms, positions))
    bundle = float(np.clip(ta @ tb, -1, 1))
    dots = np.clip(np.sum(tm_a * tm_b, axis=1), -1, 1)
    median = float(np.median(dots))
    return [(bundle + median) / 2, bundle, median, float(np.degrees(np.arccos(bundle))),
            json.dumps(ta.tolist()), json.dumps(tb.tolist()), json.dumps(dict(zip(TMS, dots.tolist())))]


def score_job(job, files, annotations, failures):
    accessions = job.name.upper().split("-")
    try:
        a, b = accessions
        if a not in annotations or b not in annotations:
            raise ValueError(", ".join(f"{key}: {failures.get(key, 'annotation unavailable')}"
                                       for key in (a, b) if key not in annotations))
        references = annotations[a], annotations[b]
        ranked_atoms = read_ca(job / f"{job.name}_model.cif")
        positions = []
        for atoms, ref, accession in zip(ranked_atoms, references, accessions):
            try:
                positions.append(map_positions(atoms, ref))
            except (ValueError, IndexError) as error:
                raise ValueError(f"{accession}: {error}") from error
    except (OSError, ValueError, IndexError) as error:
        return [[path.name, *([""] * 9), "unscored", str(error)] for path in files]

    rows = []
    for path in files:
        try:
            atoms = ranked_atoms if path.parent == job else read_ca(path)
            values = calculate(atoms, positions)
            rows.append([path.name, *values, references[0][2], references[1][2], "ok", ""])
        except (KeyError, OSError, ValueError, IndexError) as error:
            rows.append([path.name, *([""] * 9), "unscored", str(error)])
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=PROJECT / "af3_gpcr_dimer_models" / "output")
    parser.add_argument("--output", type=Path, default=PROJECT / "int_iscore_gpcr_dimer" / "af3_orientation.csv")
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--only", nargs="+", help="Optional AF3 job directory names")
    parser.add_argument("--samples-only", action="store_true", help="Skip top-level ranked model copies")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    jobs = sorted(p for p in args.input.iterdir() if p.is_dir() and (not args.only or p.name in args.only))
    if not jobs:
        parser.error("No AF3 job directories found")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    cache = args.output.parent / "gpcr_tm_annotations.json"
    annotations = json.loads(cache.read_text(encoding="utf-8")) if cache.is_file() else {}
    accessions = {accession for job in jobs for accession in job.name.upper().split("-")}
    failures = {}
    with ThreadPoolExecutor(max_workers=8) as pool:
        for accession, annotation, error in pool.map(annotate, sorted(accessions - annotations.keys())):
            if error:
                failures[accession] = error
            else:
                annotations[accession] = annotation
    tmp_cache = cache.with_suffix(".tmp")
    tmp_cache.write_text(json.dumps(annotations, sort_keys=True), encoding="utf-8")
    tmp_cache.replace(cache)
    print(f"jobs={len(jobs)} receptors_annotated={len(accessions & annotations.keys())}/{len(accessions)} "
          f"annotation_errors={failures}", flush=True)

    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    tmp_output = args.output.with_suffix(".tmp")
    verified = {}
    if tmp_output.is_file():
        with tmp_output.open(newline="", encoding="utf-8") as fh:
            reader = csv.reader(fh)
            if next(reader, []) == HEADER:
                for row in reader:
                    if len(row) == len(HEADER) and row[-2] == "ok":
                        verified[row[0]] = row
    resumed = []
    remaining = []
    for job in jobs:
        pattern = "seed-*/*_model.cif" if args.samples_only else "**/*_model.cif"
        files = sorted(job.glob(pattern))
        names = [path.name for path in files]
        if names and all(name in verified for name in names):
            resumed.extend(verified[name] for name in names)
        else:
            remaining.append((job, files))
    first_pass = tmp_output.with_suffix(".resume")
    with first_pass.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(HEADER)
        writer.writerows(resumed)
    first_pass.replace(tmp_output)
    print(f"resumed_models={len(resumed)} remaining_jobs={len(remaining)}", flush=True)
    unscored = 0
    total = len(resumed)
    with tmp_output.open("a", newline="", encoding="utf-8") as fh, ProcessPoolExecutor(args.workers) as pool:
        writer = csv.writer(fh)
        for count, rows in enumerate(pool.map(score_job, (job for job, _ in remaining),
                                              (files for _, files in remaining), [annotations] * len(remaining),
                                              [failures] * len(remaining)), 1):
            writer.writerows(rows)
            fh.flush()
            unscored += sum(row[-2] != "ok" for row in rows)
            total += len(rows)
            if count % 25 == 0 or count == len(remaining):
                print(f"remaining_jobs_processed={count}/{len(remaining)} models={total} unscored={unscored}", flush=True)
    tmp_output.replace(args.output)
    return int(bool(unscored))


if __name__ == "__main__":
    raise SystemExit(main())
