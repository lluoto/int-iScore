"""Backfill EC and configurational frustration from retained AF3 PDB files."""

import argparse
import ast
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import ExitStack
import csv
import math
import msvcrt
from pathlib import Path
from tempfile import TemporaryDirectory
import traceback

from run_af3_full import PROJECT


def evaluate(pdb, cif, interface, metrics):
    from int_iscore.core.metrics import compute_frustration_score
    from int_iscore.utils.external_sc_ec import calculate_ec_msms

    if not pdb.is_file():
        from modeller import Environ, Model, log

        log.none()
        with TemporaryDirectory(prefix="af3_pdb_") as directory:
            converted = Path(directory) / "model.pdb"
            try:
                Model(Environ(), file=str(cif)).write(file=str(converted))
            except Exception:
                return [], [(metric, traceback.format_exc()) for metric in metrics]
            return evaluate(converted, cif, interface, metrics)

    scores, errors = [], []
    for metric in metrics:
        try:
            value = (calculate_ec_msms(pdb, ast.literal_eval(interface)) if metric == "ec"
                     else compute_frustration_score(str(pdb), ["B"], strict=True))
            if value is not None and not math.isfinite(value):
                raise ValueError(f"Non-finite {metric} result")
            scores.append((metric, value, "ok" if value is not None else "no_interface"))
        except Exception:
            errors.append((metric, traceback.format_exc()))
    return scores, errors


def run(args):
    models = {path.name: path for path in args.input.resolve().rglob("*_model.cif")}

    with args.source.open(encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    if args.samples_only:
        rows = [row for row in rows
                if (model := models.get(row["filename"])) is None or model.parent.name.startswith("seed-")]
    done = set()
    if args.output.exists() and args.output.stat().st_size:
        with args.output.open(encoding="utf-8", newline="") as fh:
            done = {(row["filename"], row["metric"]) for row in csv.DictReader(fh, strict=True)}
    if args.orientation_input:
        from int_iscore.core.orientation import OUTPUT_COLUMNS, compute_orientation_from_row

        topology = {}
        with args.orientation_input.open(encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh)
            if "filename" not in (reader.fieldnames or []):
                raise ValueError("Orientation input requires a filename column")
            for row in reader:
                name = row["filename"]
                if name in topology:
                    raise ValueError(f"Duplicate orientation input for {name}")
                topology[name] = compute_orientation_from_row(row, strict=True)
        names = {row["filename"] for row in rows}
        records = [(name, metric, scores[metric], "ok") for name, scores in topology.items()
                   if name in names for metric in OUTPUT_COLUMNS if (name, metric) not in done]
        if records:
            with args.output.open("a", encoding="utf-8", newline="") as fh:
                writer = csv.writer(fh)
                if fh.tell() == 0:
                    writer.writerow(["filename", "metric", "value", "status"])
                writer.writerows(records)
        print(f"orientation_matched={len(names & topology.keys())} orientation_missing={len(names - topology.keys())}", flush=True)
        if args.orientation_only:
            return 0
    tasks = []
    for row in rows:
        name = row["filename"]
        for metric in args.metrics:
            if (name, metric) not in done:
                tasks.append((name, models.get(name), row["interface_residues"], metric))
    if args.limit:
        tasks = tasks[:args.limit]
    counts = {}
    for task in tasks:
        counts[task[3]] = counts.get(task[3], 0) + 1
    worker_limit = {"ec": args.ec_workers, "frustration": args.frustration_workers}
    print(f"pending_metrics={counts} ec_workers={args.ec_workers} "
          f"frustration_workers={args.frustration_workers}", flush=True)
    if not tasks:
        return 0

    failed = 0
    with ExitStack() as stack:
        pools = {metric: stack.enter_context(ProcessPoolExecutor(
                     max_workers=min(worker_limit.get(metric, args.workers), count)))
                 for metric, count in counts.items()}
        with args.output.open("a", encoding="utf-8", newline="") as fh, \
                args.output.with_suffix(".errors.log").open("a", encoding="utf-8") as log:
            writer = csv.writer(fh)
            if fh.tell() == 0:
                writer.writerow(["filename", "metric", "value", "status"])
                fh.flush()
            futures = {}
            for name, cif, interface, metric in tasks:
                if cif is None:
                    log.write(f"{name}: source CIF missing\n")
                    failed += 1
                    continue
                candidates = [folder.resolve() / f"{cif.parent.name}_{cif.stem}.pdb" for folder in args.pdb_dir]
                pdb = next((path for path in candidates if path.is_file()), candidates[0])
                futures[pools[metric].submit(evaluate, pdb, cif, interface, [metric])] = (name, metric)
            for count, future in enumerate(as_completed(futures), 1):
                name, metric = futures[future]
                scores, errors = future.result()
                writer.writerows((name, *score) for score in scores)
                fh.flush()
                for error_metric, error in errors:
                    log.write(f"{name} {error_metric}\n{error}\n")
                    failed += 1
                log.flush()
                if count == 1 or count % 50 == 0 or count == len(futures):
                    print(f"processed={count}/{len(futures)} failed={failed}", flush=True)
    return int(failed != 0)


def main():
    results = PROJECT / "int_iscore_af3"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=results / "af3_all_results.csv")
    parser.add_argument("--input", type=Path, default=PROJECT / "out_af3_cif" / "output")
    parser.add_argument("--output", type=Path, default=results / "af3_ec_frustration.csv")
    parser.add_argument("--pdb-dir", type=Path, nargs="+",
                        default=[results / "all_pdb", Path(r"C:\code\int-iScore\src\all_pdb")])
    parser.add_argument("--metrics", nargs="+", choices=["ec", "frustration"],
                        default=["ec", "frustration"])
    parser.add_argument("--orientation-input", type=Path,
                        help="CSV with filename, Ta, Tb, TMi_A and TMi_B")
    parser.add_argument("--orientation-only", action="store_true")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--ec-workers", type=int,
                        help="EC (APBS) pool size; memory-bound, keep small")
    parser.add_argument("--frustration-workers", type=int,
                        help="Frustratometer pool size; memory-light, can be large")
    parser.add_argument("--samples-only", action="store_true", help="Skip top-level ranked model copies")
    parser.add_argument("--limit", type=int)
    parser.add_argument("--after-pid", type=int, help="Wait for the base scoring process to finish")
    args = parser.parse_args()
    if args.orientation_only and not args.orientation_input:
        parser.error("--orientation-only requires --orientation-input")
    if args.ec_workers is None:
        args.ec_workers = args.workers
    if args.frustration_workers is None:
        args.frustration_workers = args.workers
    if not (1 <= args.workers <= 61 and 1 <= args.ec_workers <= 61
            and 1 <= args.frustration_workers <= 61) or (args.limit is not None and args.limit < 1):
        parser.error("Invalid --workers/--ec-workers/--frustration-workers or --limit")
    if args.output.resolve() == args.source.resolve():
        parser.error("--output must differ from --source")
    if args.after_pid:
        import ctypes
        from ctypes import wintypes

        kernel = ctypes.WinDLL("kernel32", use_last_error=True)
        kernel.OpenProcess.argtypes = (wintypes.DWORD, wintypes.BOOL, wintypes.DWORD)
        kernel.OpenProcess.restype = wintypes.HANDLE
        kernel.WaitForSingleObject.argtypes = (wintypes.HANDLE, wintypes.DWORD)
        kernel.WaitForSingleObject.restype = wintypes.DWORD
        kernel.CloseHandle.argtypes = (wintypes.HANDLE,)
        handle = kernel.OpenProcess(0x00100000, False, args.after_pid)
        if handle:
            try:
                print(f"Waiting for base scoring process {args.after_pid}", flush=True)
                if kernel.WaitForSingleObject(handle, 0xFFFFFFFF) != 0:
                    raise ctypes.WinError(ctypes.get_last_error())
            finally:
                kernel.CloseHandle(handle)
        elif ctypes.get_last_error() != 87:
            raise ctypes.WinError(ctypes.get_last_error())
    with args.output.with_suffix(".lock").open("a+b") as lock:
        lock.seek(0)
        msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
        return run(args)


if __name__ == "__main__":
    raise SystemExit(main())
