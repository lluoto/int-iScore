"""Orientation score for protein complexes.

Orientation score = 1/2 * Bundle score + 1/2 * TM median score

Bundle score       = Ta . Tb = cos(theta)
TM median score    = median[ TMi(chain A, r) * TMi(chain B, r) ]

Conventions
-----------
* The default uses the raw cosine of the directed topology axes.
  ``invert_direction=True`` is available for legacy data.
* TMi values are paired by shared numeric residue ID. Only residue IDs
  present in both chains contribute to the median.

The module also provides a CSV batch entry point::

    python -m int_iscore.core.orientation --input jobs.csv --output result.csv
"""

from __future__ import annotations

import argparse
import ast
import csv
import json
import math
import sys
from pathlib import Path
from statistics import median
from typing import Dict, Iterable, Mapping, Sequence

DEFAULT_INVERT_DIRECTION = False
DEFAULT_BUNDLE_WEIGHT = 0.5
DEFAULT_TM_WEIGHT = 0.5

VECTOR_ALIASES = {
    "a": ("Ta", "TA", "ta", "bundle_a", "bundle_A", "bundle_score_a"),
    "b": ("Tb", "TB", "tb", "bundle_b", "bundle_B", "bundle_score_b"),
}
VECTOR_XYZ_ALIASES = {
    "a": (("Ta_x", "Ta_y", "Ta_z"), ("TA_x", "TA_y", "TA_z"), ("ta_x", "ta_y", "ta_z")),
    "b": (("Tb_x", "Tb_y", "Tb_z"), ("TB_x", "TB_y", "TB_z"), ("tb_x", "tb_y", "tb_z")),
}
TMI_ALIASES = {
    "a": ("tm_a", "TMi_A", "tmi_a", "TMi_a", "a_tmi", "tm_a_dict", "TMi_a"),
    "b": ("tm_b", "TMi_B", "tmi_b", "TMi_b", "b_tmi", "tm_b_dict", "TMi_b"),
}
OUTPUT_COLUMNS = ("orientation_score", "bundle_score", "tm_median_score")


def _literal_loads(text: str):
    try:
        return json.loads(text)
    except (json.JSONDecodeError, TypeError):
        return ast.literal_eval(text)


def _as_vector(value) -> tuple[float, float, float]:
    if isinstance(value, str):
        text = value.strip()
        if not text:
            raise ValueError("empty vector")
        if text.startswith("[") or text.startswith("{"):
            value = _literal_loads(text)
        else:
            value = [p for p in text.replace(";", ",").split(",") if p.strip()]
    if isinstance(value, Mapping):
        return (float(value["x"]), float(value["y"]), float(value["z"]))
    if isinstance(value, Sequence) and not isinstance(value, (str, bytes)):
        if len(value) != 3:
            raise ValueError(f"vector must have 3 components, got {len(value)}")
        return (float(value[0]), float(value[1]), float(value[2]))
    raise TypeError(f"unsupported vector value: {value!r}")


def bundle_score(Ta, Tb, invert_direction: bool = DEFAULT_INVERT_DIRECTION) -> float:
    """Return Ta.Tb = cos(theta), negated when the direction convention is inverted."""
    a = _as_vector(Ta)
    b = _as_vector(Tb)
    norm_a = math.sqrt(sum(x * x for x in a))
    norm_b = math.sqrt(sum(x * x for x in b))
    if norm_a == 0.0 or norm_b == 0.0:
        return 0.0
    cos_theta = sum(x * y for x, y in zip(a, b)) / (norm_a * norm_b)
    cos_theta = max(-1.0, min(1.0, cos_theta))
    return -cos_theta if invert_direction else cos_theta


def parse_tmi(value) -> Dict[int, float]:
    """Parse per-residue TMi values into {residue_id: TMi}."""
    if value is None:
        return {}
    if isinstance(value, Mapping):
        return {int(k): float(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return {i + 1: float(v) for i, v in enumerate(value)}
    if not isinstance(value, str):
        raise TypeError(f"unsupported TMi value: {value!r}")

    text = value.strip()
    if not text:
        return {}
    if text.startswith("{"):
        raw = _literal_loads(text)
        return {int(k): float(v) for k, v in raw.items()}
    if text.startswith("["):
        raw = _literal_loads(text)
        return {i + 1: float(v) for i, v in enumerate(raw)}

    result: Dict[int, float] = {}
    for token in text.replace(";", ",").split(","):
        token = token.strip()
        if not token:
            continue
        if ":" in token:
            res_id, score = token.split(":", 1)
        elif "=" in token:
            res_id, score = token.split("=", 1)
        elif "\t" in token:
            res_id, score = token.split("\t", 1)
        else:
            raise ValueError(f"cannot parse TMi token: {token!r}")
        result[int(float(res_id))] = float(score)
    return result


def tm_median_score(tm_a, tm_b) -> float:
    """Median of TMi(chain A) * TMi(chain B) over shared residue IDs."""
    residues_a = parse_tmi(tm_a)
    residues_b = parse_tmi(tm_b)
    shared = sorted(set(residues_a) & set(residues_b))
    if not shared:
        return 0.0
    products = [residues_a[res] * residues_b[res] for res in shared]
    return float(median(products))


def orientation_score(
    Ta,
    Tb,
    tm_a,
    tm_b,
    invert_direction: bool = DEFAULT_INVERT_DIRECTION,
    bundle_weight: float = DEFAULT_BUNDLE_WEIGHT,
    tm_weight: float = DEFAULT_TM_WEIGHT,
) -> float:
    """Return 1/2 * Bundle score + 1/2 * TM median score."""
    bundle = bundle_score(Ta, Tb, invert_direction=invert_direction)
    tm_median = tm_median_score(tm_a, tm_b)
    return bundle_weight * bundle + tm_weight * tm_median


def compute_orientation(
    Ta,
    Tb,
    tm_a,
    tm_b,
    invert_direction: bool = DEFAULT_INVERT_DIRECTION,
    bundle_weight: float = DEFAULT_BUNDLE_WEIGHT,
    tm_weight: float = DEFAULT_TM_WEIGHT,
) -> Dict[str, float]:
    """Return the orientation score together with its two components."""
    bundle = bundle_score(Ta, Tb, invert_direction=invert_direction)
    tm_median = tm_median_score(tm_a, tm_b)
    return {
        "orientation_score": bundle_weight * bundle + tm_weight * tm_median,
        "bundle_score": bundle,
        "tm_median_score": tm_median,
    }


def _is_missing(value) -> bool:
    if value is None:
        return True
    if isinstance(value, str):
        return not value.strip()
    if isinstance(value, float):
        return math.isnan(value)
    return False


def _first_present(row: Mapping[str, str], names: Iterable[str]):
    for name in names:
        if name in row and not _is_missing(row[name]):
            return row[name]
    return None


def _vector_from_row(row: Mapping[str, str], chain: str):
    direct = _first_present(row, VECTOR_ALIASES[chain])
    if direct is not None:
        return direct
    for triple in VECTOR_XYZ_ALIASES[chain]:
        if all(name in row and not _is_missing(row[name]) for name in triple):
            return [row[name] for name in triple]
    return None


def compute_orientation_from_row(
    row: Mapping[str, str],
    invert_direction: bool = DEFAULT_INVERT_DIRECTION,
    bundle_weight: float = DEFAULT_BUNDLE_WEIGHT,
    tm_weight: float = DEFAULT_TM_WEIGHT,
    *,
    strict: bool = False,
) -> Dict[str, float]:
    Ta = _vector_from_row(row, "a")
    Tb = _vector_from_row(row, "b")
    tm_a = _first_present(row, TMI_ALIASES["a"])
    tm_b = _first_present(row, TMI_ALIASES["b"])
    if Ta is None or Tb is None or tm_a is None or tm_b is None:
        if strict:
            raise ValueError("Missing Ta, Tb, TMi_A or TMi_B")
        return {column: 0.0 for column in OUTPUT_COLUMNS}
    if strict:
        Ta, Tb = _as_vector(Ta), _as_vector(Tb)
        for axis in (Ta, Tb):
            length = math.hypot(*axis)
            if not math.isfinite(length) or not length:
                raise ValueError("Topology axes must be finite and nonzero")
        tm_a, tm_b = parse_tmi(tm_a), parse_tmi(tm_b)
        shared = tm_a.keys() & tm_b.keys()
        if not shared or not all(math.isfinite(tm_a[r] * tm_b[r]) for r in shared):
            raise ValueError("No valid shared residue-ID pairing for TMi")
    return compute_orientation(
        Ta, Tb, tm_a, tm_b,
        invert_direction=invert_direction,
        bundle_weight=bundle_weight,
        tm_weight=tm_weight,
    )


def process_csv(
    input_csv: str,
    output_csv: str,
    invert_direction: bool = DEFAULT_INVERT_DIRECTION,
    bundle_weight: float = DEFAULT_BUNDLE_WEIGHT,
    tm_weight: float = DEFAULT_TM_WEIGHT,
) -> int:
    """Append orientation columns to every row of a CSV file."""
    with open(input_csv, newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise SystemExit(f"empty CSV: {input_csv}")
        fieldnames = list(reader.fieldnames)
        for column in OUTPUT_COLUMNS:
            if column not in fieldnames:
                fieldnames.append(column)
        rows = []
        for row in reader:
            row.update(compute_orientation_from_row(
                row,
                invert_direction=invert_direction,
                bundle_weight=bundle_weight,
                tm_weight=tm_weight,
                strict=True,
            ))
            rows.append(row)

    with open(output_csv, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Orientation score = 1/2 Bundle + 1/2 TM median",
    )
    parser.add_argument("-i", "--input", required=True,
                        help="Input CSV with Ta/Tb vectors and per-residue TMi columns")
    parser.add_argument("-o", "--output", required=True, help="Output CSV path")
    direction = parser.add_mutually_exclusive_group()
    direction.add_argument("--keep-direction", action="store_true", help="Use raw Ta.Tb (default)")
    direction.add_argument("--invert-direction", action="store_true", help="Negate Ta.Tb for legacy data")
    parser.add_argument("--bundle-weight", type=float, default=DEFAULT_BUNDLE_WEIGHT)
    parser.add_argument("--tm-weight", type=float, default=DEFAULT_TM_WEIGHT)
    return parser


def main(argv=None) -> int:
    args = _build_parser().parse_args(argv)
    count = process_csv(
        args.input,
        args.output,
        invert_direction=args.invert_direction,
        bundle_weight=args.bundle_weight,
        tm_weight=args.tm_weight,
    )
    print(f"[INFO] orientation scored {count} rows -> {args.output}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
