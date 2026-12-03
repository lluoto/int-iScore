"""Score a nested AF3 model batch and resume from its result CSV."""

import argparse
import csv
from collections import defaultdict
import math
import multiprocessing as mp
import msvcrt
import os
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import time
import traceback

PROJECT = Path(__file__).resolve().parent
HEADER = ("filename", "dope", "soap", "sc", "ec", "cpscore", "bsa",
          "interface_residues", "pairs", "ramachandran")
NUMERIC = (1, 2, 3, 4, 5, 6, 8)


def init_worker(output):
    os.chdir(output)
    from modeller import log

    log.none()


def score(path, chains, args):
    from int_iscore.modes.af3_nonref import process_nonref_file

    try:
        row = process_nonref_file(str(path), chains, args, strict=True)
        if not all(math.isfinite(float(row[i])) for i in NUMERIC):
            raise ValueError("Non-finite score")
        return row, None
    except Exception:
        return None, traceback.format_exc()


def load_checkpoint(path):
    done = {}
    if not path.exists() or not path.stat().st_size:
        return done
    with path.open("rb") as fh:
        fh.seek(-1, os.SEEK_END)
        if fh.read(1) != b"\n":
            raise ValueError(f"Incomplete final CSV line in {path}; inspect before resuming")
    with path.open(encoding="utf-8", newline="") as fh:
        reader = csv.reader(fh, strict=True)
        if tuple(next(reader, ())) != HEADER:
            raise ValueError(f"Unexpected CSV header in {path}")
        for row in reader:
            if len(row) != len(HEADER) or not row[0] or row[0] in done:
                raise ValueError(f"Invalid or duplicate CSV row at line {reader.line_num}")
            try:
                valid = all(math.isfinite(float(row[i])) for i in NUMERIC)
            except ValueError:
                valid = False
            if not valid:
                raise ValueError(f"Invalid numeric score at line {reader.line_num}")
            done[row[0]] = row
    return done


def group_models(paths, reuse_ranked):
    aliases = {}
    if reuse_ranked:
        for ranked in paths.values():
            job = ranked.parent
            if ranked.name != f"{job.name}_model.cif":
                continue
            atoms = atom_records(ranked)
            if not atoms:
                continue
            for sample in sorted(job.glob(f"seed-*_sample-*/{job.name}_seed-*_sample-*_model.cif")):
                if paths.get(sample.name) != sample:
                    continue
                if atom_records(sample) == atoms:
                    aliases[ranked.name] = sample.name
                    break
    groups = defaultdict(list)
    for name in paths:
        groups[aliases.get(name, name)].append(name)
    return groups


def atom_records(path):
    return b"\n".join(line for line in path.read_bytes().splitlines()
                      if line.startswith((b"ATOM ", b"HETATM ")))


def run(args, paths, output, checkpoint):
    done = load_checkpoint(checkpoint)
    if args.previous_results and not checkpoint.exists():
        previous = load_checkpoint(args.previous_results)
        old_root = args.previous_input.resolve()
        input_root = args.input.resolve()
        for name in previous.keys() & paths.keys():
            current = paths[name]
            old = old_root / current.relative_to(input_root)
            if old.is_file() and old.stat().st_size == current.stat().st_size:
                if old.read_bytes() == current.read_bytes():
                    done[name] = previous[name]
        print(f"verified_previous_scores={len(done)}", flush=True)
        if done and not args.dry_run:
            temporary = checkpoint.with_suffix(".import.tmp")
            with temporary.open("w", encoding="utf-8", newline="") as fh:
                writer = csv.writer(fh)
                writer.writerow(HEADER)
                writer.writerows(done[name] for name in paths if name in done)
            temporary.replace(checkpoint)
    groups = group_models(paths, args.reuse_ranked)
    pending = {}
    reused = []
    for representative, names in groups.items():
        missing = [name for name in names if name not in done]
        if not missing:
            continue
        existing = next((done[name] for name in names if name in done), None)
        if existing is None:
            pending[paths[representative]] = missing
        else:
            reused.extend([name, *existing[1:]] for name in missing)
    extra = len(done.keys() - paths.keys())
    completed = len(done) - extra
    print(f"found={len(paths)} completed={completed} pending={len(paths) - completed} "
          f"ranked_matches={len(paths) - len(groups)} score_tasks={len(pending)} "
          f"checkpoint_reuse={len(reused)} extra_csv_rows={extra}", flush=True)
    if args.dry_run or (not pending and not reused):
        return 0
    if extra:
        raise ValueError("CSV contains models outside this input. Choose a separate --output directory.")
    if args.limit:
        pending = dict(list(pending.items())[:args.limit])

    with checkpoint.open("a", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh)
        if fh.tell() == 0:
            writer.writerow(HEADER)
        writer.writerows(reused)
    if not pending:
        return 0

    os.environ["INT_ISCORE_USE_CPP_MDS"] = "1"
    os.environ["INT_ISCORE_USE_CPP_SCORE"] = "1"
    os.environ.pop("INT_ISCORE_USE_SC_BACKEND", None)
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[key] = "1"

    from int_iscore.core.parser import parse_chain_specification

    chains = parse_chain_specification(args.chains)
    (output / "all_pdb").mkdir(exist_ok=True)
    workers = min(args.workers, len(pending))
    print(f"scoring={len(pending)} workers={workers}", flush=True)
    started = time.monotonic()
    failed = 0
    with checkpoint.open("a", encoding="utf-8", newline="") as fh, \
            (output / "af3_errors.log").open("a", encoding="utf-8") as errors:
        writer = csv.writer(fh)
        with ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context("spawn"),
                                 initializer=init_worker, initargs=(output,)) as pool:
            futures = {pool.submit(score, path, chains, args): path for path in pending}
            try:
                for count, future in enumerate(as_completed(futures), 1):
                    row, error = future.result()
                    if error:
                        failed += 1
                        errors.write(f"=== {futures[future]} ===\n{error}\n")
                        errors.flush()
                    else:
                        writer.writerows([name, *row[1:]] for name in pending[futures[future]])
                        fh.flush()
                    if count == 1 or count % 50 == 0 or count == len(pending):
                        minutes = (time.monotonic() - started) / 60
                        print(f"processed={count}/{len(pending)} failed={failed} "
                              f"rate={count / minutes:.1f}/min", flush=True)
            finally:
                for future in futures:
                    future.cancel()
    return int(failed > 0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=PROJECT / "out_af3_cif" / "output")
    parser.add_argument("--output", type=Path, default=PROJECT / "int_iscore_af3",
                        help="Use a separate directory when changing input or scoring settings")
    parser.add_argument("--chains", nargs="+", default=["A", ":", "B"])
    parser.add_argument("--workers", type=int, default=20)
    parser.add_argument("--pattern", default="**/*_model.cif")
    parser.add_argument("--limit", type=int, help="Run at most this many new scoring tasks")
    parser.add_argument("--reuse-ranked", action="store_true",
                        help="Reuse scores for a ranked AF3 CIF and its same-job sample with identical atom records")
    parser.add_argument("--dry-run", action="store_true", help="Verify CSV and report coverage")
    parser.add_argument("--previous-results", type=Path)
    parser.add_argument("--previous-input", type=Path)
    parser.add_argument("--pdb2pqr-path", type=Path)
    parser.add_argument("--apbs-path", type=Path)
    args = parser.parse_args()
    if bool(args.previous_results) != bool(args.previous_input):
        parser.error("Specify --previous-results and --previous-input together")
    if not 1 <= args.workers <= 61 or (args.limit is not None and args.limit < 1):
        parser.error("--workers must be 1-61 and --limit must be positive")
    for key in ("pdb2pqr_path", "apbs_path"):
        value = getattr(args, key)
        if value is not None:
            setattr(args, key, str(value.resolve()))

    paths = {}
    for path in sorted(args.input.resolve().glob(args.pattern)):
        if path.is_file():
            if path.name in paths:
                parser.error(f"Duplicate model filename: {path.name}")
            paths[path.name] = path
    if not paths:
        parser.error(f"No models found under {args.input}")
    output = args.output.resolve()
    checkpoint = output / "af3_all_results.csv"
    try:
        if args.dry_run:
            return run(args, paths, output, checkpoint)
        output.mkdir(parents=True, exist_ok=True)
        with (output / ".af3.lock").open("a+b") as lock:
            lock.seek(0)
            try:
                msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
            except OSError:
                parser.error(f"Another scoring run holds the output lock in {output}")
            return run(args, paths, output, checkpoint)
    except (ValueError, csv.Error) as error:
        parser.error(str(error))


if __name__ == "__main__":
    raise SystemExit(main())
