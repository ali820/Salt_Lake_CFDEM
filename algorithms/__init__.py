"""Reference algorithm implementations for the Salt Lake Drainage Channel CFD–DEM study.

Package: `algorithms`
Companion manuscript:
    "Contact cohesion control on particle release and transport at a warm-permafrost
    channel bank toe: Field, laboratory and CFD–DEM study" (Engineering Geology submission).

Design principles
-----------------
1. **Self-contained and testable without restricted raw data.** Core functions operate on
   NumPy arrays or standard CSV files and are exercised by unit tests using synthetic
   inputs in `tests/test_algorithms_reference.py`.
2. **Transparent equation mapping.** Each function names the corresponding equation
   number and section in the companion manuscript.
3. **Prescribed constant cohesion.** The model does not solve heat transfer online; each
   simulation uses one prescribed cohesion value (gamma) held constant over the run.
4. **Descriptive three-seed statistics.** Multi-seed summaries report arithmetic means
   and sample standard deviations (ddof=1, n_s = 3). No hypothesis tests are implied.
"""

from algorithms.cohesion import (  # noqa: F401
    gamma_from_relative_ice_content,
    mohr_envelope_fit,
    near_thaw_cohesion_from_samples,
    shear_window_statistics,
)
from algorithms.orthophoto_alignment import (  # noqa: F401
    apply_similarity,
    fit_similarity_transform,
    leave_one_group_out_similarity_rmse,
)
from algorithms.particle_release import (  # noqa: F401
    interval_mean_rate,
    source_particle_ids,
    summarise_seed_counts,
    track_first_crossings,
)
from algorithms.section_datum import (  # noqa: F401
    channel_morphology_residuals,
    near_bench_vertical_offset,
    reference_crossing_width,
)
from algorithms.thermal_thaw import (  # noqa: F401
    active_layer_thaw_depth,
    daily_maximum_thaw_series,
)

__all__ = [
    "active_layer_thaw_depth",
    "apply_similarity",
    "channel_morphology_residuals",
    "daily_maximum_thaw_series",
    "fit_similarity_transform",
    "gamma_from_relative_ice_content",
    "interval_mean_rate",
    "leave_one_group_out_similarity_rmse",
    "mohr_envelope_fit",
    "near_bench_vertical_offset",
    "near_thaw_cohesion_from_samples",
    "reference_crossing_width",
    "shear_window_statistics",
    "source_particle_ids",
    "summarise_seed_counts",
    "track_first_crossings",
]
