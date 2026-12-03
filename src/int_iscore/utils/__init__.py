"""
Utility functions for int-iScore.
"""

from .sc_ec import (
    calculate_sc,
    calculate_sc_pair,
    get_interface_atoms,
    check_sc_available,
)
from .sc_calculator import (
    calculate_sc_from_pdb,
    calculate_sc_batch,
    calculate_interface_atoms,
    PROBE_RADIUS,
    DOT_DENSITY,
    WEIGHT,
)
try:
    from .analysis import (
        load_csv_data,
        calculate_correlation_weights,
        generate_weights_from_csv,
        analyze_csv_correlations,
        create_int_score_pipeline,
        add_orientation_scores,
        DEFAULT_WEIGHTS,
        DEFAULT_FEATURE_COLUMNS,
    )
    _analysis_available = True
except ImportError:
    _analysis_available = False
    load_csv_data = None
    calculate_correlation_weights = None
    generate_weights_from_csv = None
    analyze_csv_correlations = None
    create_int_score_pipeline = None
    add_orientation_scores = None
    DEFAULT_WEIGHTS = None
    DEFAULT_FEATURE_COLUMNS = None

__all__ = [
    "calculate_sc",
    "calculate_sc_pair",
    "get_interface_atoms",
    "check_sc_available",
    "calculate_sc_from_pdb",
    "calculate_sc_batch",
    "calculate_interface_atoms",
    "PROBE_RADIUS",
    "DOT_DENSITY",
    "WEIGHT",
    "load_csv_data",
    "calculate_correlation_weights",
    "generate_weights_from_csv",
    "analyze_csv_correlations",
    "create_int_score_pipeline",
    "add_orientation_scores",
    "DEFAULT_WEIGHTS",
    "DEFAULT_FEATURE_COLUMNS",
    "_analysis_available",
]
