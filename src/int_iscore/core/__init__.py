"""
Core module initialization.
"""

try:
    from .metrics import (
        procheck_analysis,
        count_clashes,
        calculate_sasa,
        extract_atoms,
        contact_detect,
        dp2_and_cpscore,
        convert_and_soap,
        calculate_dockq,
        _read_contpref,
    )
    _metrics_available = True
except ImportError:
    _metrics_available = False
    procheck_analysis = None
    count_clashes = None
    calculate_sasa = None
    extract_atoms = None
    contact_detect = None
    dp2_and_cpscore = None
    convert_and_soap = None
    calculate_dockq = None
    _read_contpref = None

from .parser import (
    parse_config,
    create_base_parser,
    parse_af3_args,
    parse_md_args,
    parse_nonref_args,
    parse_single_args,
)

from .orientation import (
    bundle_score,
    tm_median_score,
    orientation_score,
    compute_orientation,
)

__all__ = [
    "procheck_analysis",
    "count_clashes",
    "calculate_sasa",
    "extract_atoms",
    "contact_detect",
    "dp2_and_cpscore",
    "convert_and_soap",
    "calculate_dockq",
    "_read_contpref",
    "parse_config",
    "create_base_parser",
    "parse_af3_args",
    "parse_md_args",
    "parse_nonref_args",
    "parse_single_args",
    "bundle_score",
    "tm_median_score",
    "orientation_score",
    "compute_orientation",
    "_metrics_available",
]
