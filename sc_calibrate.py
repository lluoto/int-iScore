#!/usr/bin/env python3
"""Calibration harness: Python Connolly SC vs C++ mds port.

Both paths share interface selection, trim and scoring; only the Connolly
surface generation differs. Prints per-stage statistics and dot parity.

Usage:
    python sc_calibrate.py <pdb> <chain1> <chain2> [--python-only]
"""

from __future__ import annotations

import argparse
import os
import sys
import time
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

os.environ.setdefault("INT_ISCORE_USE_CPP_MDS", "1")

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))

from int_iscore.utils import sc_calculator as sc
from int_iscore.utils import connolly


def surface_stats(pdb, chain1, chain2, use_cpp_mds):
    atoms1 = sc.read_pdb_atoms(pdb, [chain1])
    atoms2 = sc.read_pdb_atoms(pdb, [chain2])
    iface1, iface2 = sc.calculate_interface_atoms(atoms1, atoms2, sc.INTERFACE_DISTANCE)
    coords = np.array([a["xyz"] for a in iface1 + iface2], dtype=float)
    radii = np.array([a["radius"] for a in iface1 + iface2], dtype=float)
    mol = np.array([1] * len(iface1) + [2] * len(iface2), dtype=np.int32)

    t0 = time.perf_counter()
    dots, normals, flags, dot_mol = sc._generate_surface(
        float(sc.PROBE_RADIUS), coords, radii, mol, float(sc.DOT_DENSITY), use_cpp_mds)
    mds_time = time.perf_counter() - t0

    buried = flags == connolly.BURIED_FLAG
    d1_all = dots[(dot_mol == 1) & buried]
    n1_all = normals[(dot_mol == 1) & buried]
    d2_all = dots[(dot_mol == 2) & buried]
    n2_all = normals[(dot_mol == 2) & buried]

    if len(d1_all) < 5 or len(d2_all) < 5:
        return None

    _, idx2 = cKDTree(d2_all).query(d1_all)
    mask1 = np.linalg.norm(d1_all - d2_all[idx2], axis=1) <= sc.TRIM
    _, idx1 = cKDTree(d1_all).query(d2_all)
    mask2 = np.linalg.norm(d2_all - d1_all[idx1], axis=1) <= sc.TRIM
    d1, n1 = d1_all[mask1], n1_all[mask1]
    d2, n2 = d2_all[mask2], n2_all[mask2]

    s_ab = sc._score(d1, n1, d2, n2, sc.WEIGHT)
    s_ba = sc._score(d2, n2, d1, n1, sc.WEIGHT)
    t_score = time.perf_counter() - t0 - mds_time
    out = {
        "n_iface": (len(iface1), len(iface2)),
        "n_dots": len(dots),
        "n_dots_m1": int(((dot_mol == 1)).sum()),
        "n_buried": (len(d1_all), len(d2_all)),
        "n_trimmed": (len(d1), len(d2)),
        "sc": 0.5 * (s_ab + s_ba),
        "mds_time": mds_time,
        "score_time": t_score,
        "dots": dots,
        "flags": flags,
        "dot_mol": dot_mol,
    }
    if use_cpp_mds:
        from int_iscore.utils import sc_backend
        t0 = time.perf_counter()
        sc_val, stats = sc_backend.score_surface(
            dots, normals, flags, dot_mol, float(sc.WEIGHT), float(sc.TRIM))
        out["score_time"] = time.perf_counter() - t0
        out["sc"] = float(sc_val)
        out["n_buried"] = (stats["n_buried_m1"], stats["n_buried_m2"])
        out["n_trimmed"] = (stats["n_trimmed_m1"], stats["n_trimmed_m2"])
    return out


def fmt(value):
    if isinstance(value, tuple):
        return "/".join(str(v) for v in value)
    if isinstance(value, float):
        return f"{value:.4f}"
    return str(value)


def dot_parity(a, b):
    if a is None or b is None:
        return "-"
    if len(a["dots"]) == 0 or len(b["dots"]) == 0:
        return "-"
    _, idx = cKDTree(b["dots"]).query(a["dots"])
    same = np.linalg.norm(a["dots"] - b["dots"][idx], axis=1) < 1e-6
    extra_point_equal = len(a["dots"]) == len(b["dots"])
    flag_match = (a["flags"] == b["flags"][idx]).mean()
    return f"pts {same.mean():.4%} ({int(same.sum())}/{len(a['dots'])}), flags {flag_match:.4%}, count_eq={extra_point_equal}"


def main(argv=None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("pdb")
    parser.add_argument("chain1")
    parser.add_argument("chain2")
    parser.add_argument("--python-only", action="store_true")
    args = parser.parse_args(argv)

    py = surface_stats(args.pdb, args.chain1, args.chain2, False)
    if py is None:
        print(f"{args.pdb} {args.chain1}-{args.chain2}: no interface")
        return 1

    cpp = None
    if not args.python_only:
        try:
            cpp = surface_stats(args.pdb, args.chain1, args.chain2, True)
        except Exception as exc:
            print(f"[WARN] c++ mds unavailable: {type(exc).__name__}: {exc}", file=sys.stderr)

    print(f"{args.pdb} {args.chain1}-{args.chain2}")
    rows = [
        ("n_iface", fmt(py["n_iface"]), fmt(cpp["n_iface"]) if cpp else "-"),
        ("n_dots", fmt(py["n_dots"]), fmt(cpp["n_dots"]) if cpp else "-"),
        ("n_buried", fmt(py["n_buried"]), fmt(cpp["n_buried"]) if cpp else "-"),
        ("n_trimmed", fmt(py["n_trimmed"]), fmt(cpp["n_trimmed"]) if cpp else "-"),
        ("Sc", fmt(py["sc"]), fmt(cpp["sc"]) if cpp else "-"),
        ("mds_s", f"{py['mds_time']:.2f}", f"{cpp['mds_time']:.2f}" if cpp else "-"),
        ("score_s", f"{py['score_time']:.3f}", f"{cpp['score_time']:.3f}" if cpp else "-"),
        ("speedup", "-", f"{py['mds_time']/cpp['mds_time']:.1f}x mds" if cpp else "-"),
        ("parity", "-", dot_parity(py, cpp) if cpp else "-"),
    ]
    print(f"{'stage':<12}{'python':>16}{'c++':>16}")
    for stage, a, b in rows:
        print(f"{stage:<12}{a:>16}{b:>16}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
