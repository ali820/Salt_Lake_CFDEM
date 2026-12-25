"""Orthophoto-assisted 2D similarity alignment and horizontal sampling (Section 2.3, Note 1).

Workflow implemented
--------------------
1. Match SIFT features in four 80 m x 80 m outer-corner patches excluding the active channel
   (mutual nearest neighbours, geometric consensus, duplicate removal, spatial balancing;
   for QSH-3 an ungated displacement cluster is used when the displacement-gated model
   fails spatial hold-out screening).
2. Fit a 2D similarity transform (scale + rotation + translation) in local double-precision
   coordinates mapping a 2022 image point to its 2023 position:

       p_23 = F(p_22) = s * R(theta) * p_22 + t.

3. Sample the aligned 2023 DSM elevation at a 2022 reference coordinate ``p`` at ``F(p)``
   (the original vertical plane is retained; NO additional vertical shift is fitted at
   this stage). Residual near-bench vertical offsets are quantified separately by
   ``algorithms.section_datum.near_bench_vertical_offset``.

Only horizontal coordinate mapping is performed here: vertical datum sensitivity is a
separate diagnostic and cannot be separated into SfM distortion vs datum bias vs real
settlement without independent ground control.
"""

from __future__ import annotations

from typing import Sequence

import numpy as np


def fit_similarity_transform(src_xy: Sequence[Sequence[float]], dst_xy: Sequence[Sequence[float]]) -> dict:
    """Closed-form least-squares 2D similarity transform mapping ``src`` -> ``dst``.

    ``dst = scale * R(rotation_rad) @ src + translation``, where ``R`` is a proper
    rotation matrix (no reflection).

    Returns
    -------
    dict with keys ``scale``, ``rotation_rad``, ``translation_xy`` (length-2 list),
    ``rmse_m`` and ``n_points``.
    """
    p = np.asarray(src_xy, dtype=float)
    q = np.asarray(dst_xy, dtype=float)
    if p.ndim != 2 or p.shape[1] != 2 or q.shape != p.shape or p.shape[0] < 2:
        raise ValueError("src_xy and dst_xy must have shape (N, 2) with N >= 2")
    p_mean = np.mean(p, axis=0)
    q_mean = np.mean(q, axis=0)
    pc = p - p_mean
    qc = q - q_mean
    # Solve q ≈ A p with A = [[a, -b], [b, a]], translation handled via centroids
    hxx = float(np.sum(pc[:, 0] * qc[:, 0] + pc[:, 1] * qc[:, 1]))
    hxy = float(np.sum(pc[:, 0] * qc[:, 1] - pc[:, 1] * qc[:, 0]))
    norm_p = float(np.sum(pc ** 2))
    if norm_p <= 0:
        raise ValueError("Source points are degenerate (zero variance)")
    a = hxx / norm_p
    b = hxy / norm_p
    A = np.array([[a, -b], [b, a]], dtype=float)
    t = q_mean - A @ p_mean
    pred = (p @ A.T) + t
    res = np.linalg.norm(q - pred, axis=1)
    scale = float(np.hypot(a, b))
    theta = float(np.arctan2(b, a))
    return {
        "scale": scale,
        "rotation_rad": theta,
        "matrix": A.tolist(),
        "translation_xy": t.tolist(),
        "rmse_m": float(np.sqrt(np.mean(res ** 2))),
        "n_points": int(p.shape[0]),
    }


def apply_similarity(points_xy: Sequence[Sequence[float]], transform: dict) -> np.ndarray:
    """Map input coordinates ``points_xy`` through a transform dict from :func:`fit_similarity_transform`.

    Note on point sampling: if ``transform`` maps 2022 reference points ``p_22`` to 2023
    orthophoto positions ``p_23 = F(p_22)``, then evaluating the 2023 DSM at
    ``F(p_22)`` for a regular grid of ``p_22`` coordinates produces the aligned 2023
    surface on the 2022 coordinate grid (``z_23_aligned(p) = z_23(F(p))``).
    """
    pts = np.asarray(points_xy, dtype=float)
    if pts.shape[-1] != 2:
        raise ValueError("points_xy must have last dimension 2")
    A = np.asarray(transform["matrix"], dtype=float)
    t = np.asarray(transform["translation_xy"], dtype=float)
    return pts @ A.T + t


def leave_one_group_out_similarity_rmse(
    src_xy: Sequence[Sequence[float]],
    dst_xy: Sequence[Sequence[float]],
    group_labels: Sequence,
) -> dict:
    """Four-fold (or general k-fold) leave-one-group-out RMSE summary.

    Fits a similarity transform with one spatial group held out at a time and computes
    RMSE on the held-out group. Returns each fold's RMSE, point count, their arithmetic
    mean (``mean_of_fold_rmse_m``) and the ``pooled_rmse_m`` over all held-out predictions.
    """
    p = np.asarray(src_xy, dtype=float)
    q = np.asarray(dst_xy, dtype=float)
    labels = np.asarray(group_labels)
    if labels.shape[0] != p.shape[0]:
        raise ValueError("group_labels must match number of points")
    fold_rmse = []
    fold_n = []
    all_res_sq = []
    for g in sorted(set(labels.tolist()), key=str):
        test = labels == g
        train = ~test
        tr = fit_similarity_transform(p[train], q[train]) if np.sum(train) >= 2 else None
        if tr is None:
            raise ValueError(f"Not enough training points when holding out group {g}")
        pred = apply_similarity(p[test], tr)
        r = np.linalg.norm(q[test] - pred, axis=1)
        fold_rmse.append(float(np.sqrt(np.mean(r ** 2))))
        fold_n.append(int(np.sum(test)))
        all_res_sq.extend((r ** 2).tolist())
    return {
        "fold_rmse_m": fold_rmse,
        "fold_n": fold_n,
        "mean_of_fold_rmse_m": float(np.mean(fold_rmse)),
        "pooled_rmse_m": float(np.sqrt(np.mean(all_res_sq))),
        "n_folds": len(fold_rmse),
        "n_total_points": int(p.shape[0]),
    }
