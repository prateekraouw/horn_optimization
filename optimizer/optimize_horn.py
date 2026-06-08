#!/usr/bin/env python3
"""Bayesian optimizer for FLUKA horn design using TRC/REC geometry.

Optimizes the horn inner conductor shape by varying pz0_MeV, p0_MeV,
horn current, neck width, and eccentricity. The shape is computed from exact
trajectory equations and discretized into either circular TRC segments or
elliptical REC segments for FLUKA.

Objective: maximize fixed-lattice 4D accepted pion/muon count at AP0, with a
small useful-flux term and Twiss beta penalty.
"""

from __future__ import annotations

import argparse
import csv
import os
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import optuna
import pandas as pd
from scipy.integrate import quad

BASE_DIR = Path(__file__).resolve().parent
PROJECT_DIR = BASE_DIR.parent
DEFAULT_TEMPLATE = BASE_DIR / "template.inp"
DEFAULT_FLUPRO = "/home/prateek/muon/fluka"

# --- Physics constants ---
EV_TO_KGMS = 5.344286e-28
Q_CHARGE = 1.602e-19
MU0 = 4 * np.pi * 1e-7

# --- Geometry constants ---
CIRCULAR_NUM_SEGMENTS = 50
ELLIPTICAL_NUM_SEGMENTS = 300
SHELL_THICKNESS_CM = 0.2
HORN_Z_TRANSLATION_CM = 45.0  # T0001/T0002 Z offset
HORN_EXIT_DETECTOR_OFFSET_CM = 10.0
AP0_OFFSET_CM = 150.0
AP0_RADIUS_CM = 10.0
OUTER_GAP_CM = 5.0  # gap between inner conductor outer surface and outer conductor
TARGET_RADIUS_CM = 0.6
NECK_START_Z_CM = -25.0
NECK_END_Z_CM = 0.0
CIRCULAR_ECCENTRICITY = 1.0
CIRCULAR_ECC_TOL = 1.0e-6
MIN_REC_SEGMENT_CM = 0.01

# --- Beam quality constants ---
TARGET_ACCEPTANCE = 0.2  # cm·rad  4D phase-space acceptance boundary
TARGET_ALPHA_X = 0.0
TARGET_ALPHA_Y = 0.0
TARGET_BETA_X_CM = 70.0
TARGET_BETA_Y_CM = 70.0
K_MEV_PER_KA = 0.05995

# --- Sampler constants ---
N_WARMUP_TRIALS = 10  # Sobol QMC startup trials before model-based TPE


@dataclass(frozen=True)
class GeometryResult:
    neck_text: str
    horn_text: str
    lut_text: str | None
    horn_end_z_cm: float
    max_outer_r_cm: float
    body_count: int
    geometry_kind: str


def horn_radius_profile(
    pz0_MeV: float, p0_MeV: float, current_kA: float, r0_cm: float
) -> tuple[np.ndarray, np.ndarray]:
    """Compute horn radius trajectory in local z/r coordinates [cm]."""
    if r0_cm <= TARGET_RADIUS_CM:
        raise ValueError(
            f"neck_inner_cm must exceed target radius ({TARGET_RADIUS_CM:.2f} cm)"
        )
    if pz0_MeV >= p0_MeV:
        raise ValueError("pz0_MeV must be < p0_MeV")
    if pz0_MeV <= 0.0:
        raise ValueError("pz0_MeV must be positive")
    if current_kA <= 0.0:
        raise ValueError("current_kA must be positive")

    I_amps = current_kA * 1000.0
    pz0 = pz0_MeV * 1e6 * EV_TO_KGMS
    p0 = p0_MeV * 1e6 * EV_TO_KGMS
    r0_m = r0_cm / 100.0
    k = (MU0 * Q_CHARGE * I_amps) / (2 * np.pi)

    exponent = (p0 - pz0) / k
    if exponent > 20:
        raise ValueError(f"Horn flare too large (exponent={exponent:.1f})")
    if exponent < 0.01:
        raise ValueError(f"Horn flare too small (exponent={exponent:.4f})")

    phi0 = np.arcsin(pz0 / p0)

    def integrand_phi(phi):
        return (r0_m * p0 / k) * np.sin(phi) * np.exp((p0 * np.sin(phi) - pz0) / k)

    # Build r(z) trajectory by integrating over angle
    phis = np.linspace(phi0, np.pi / 2.0, 500)
    z_vals, r_vals = [], []
    for phi in phis:
        z, _ = quad(integrand_phi, phi0, phi)
        r = r0_m * np.exp((p0 * np.sin(phi) - pz0) / k)
        z_vals.append(z)
        r_vals.append(r)

    z_cm = np.asarray(z_vals) * 100.0
    r_cm = np.asarray(r_vals) * 100.0
    z_cm[0] = 0.0
    return z_cm, r_cm


def validate_profile(z_cm: np.ndarray, r_cm: np.ndarray) -> None:
    if z_cm[-1] <= 1.0:
        raise ValueError(f"Horn too short: {z_cm[-1]:.2f} cm")
    if z_cm[-1] > 3000.0:
        raise ValueError(f"Horn too long: {z_cm[-1]:.2f} cm")
    if np.any(~np.isfinite(z_cm)) or np.any(~np.isfinite(r_cm)):
        raise ValueError("Non-finite horn profile")
    if np.any(r_cm <= 0.0):
        raise ValueError("Non-positive horn radius")


def neck_axis_ratio_from_eps(eps_neck: float) -> float:
    """Map neck eps to a/b axis ratio. eps_neck < 0 gives a < b."""
    if eps_neck > 0.0:
        raise ValueError("eps_neck must be <= 0.0")
    if eps_neck <= -1.0:
        raise ValueError("eps_neck must be > -1.0")
    return (1.0 + eps_neck) ** 2


def _neck_is_circular(eps_neck: float) -> bool:
    return abs(eps_neck) <= CIRCULAR_ECC_TOL


def _horn_is_circular(eccentricity: float) -> bool:
    return abs(eccentricity - CIRCULAR_ECCENTRICITY) <= CIRCULAR_ECC_TOL


def axis_ratio_at_z(
    z_cm: float,
    horn_end_z_cm: float,
    neck_axis_ratio: float,
    eccentricity: float,
) -> float:
    """Cubic-Hermite transition from neck axis ratio to horn-end ratio."""
    if eccentricity < 1.0:
        raise ValueError("eccentricity must be >= 1.0")
    if neck_axis_ratio <= 0.0:
        raise ValueError("neck_axis_ratio must be positive")
    if z_cm <= NECK_END_Z_CM:
        return neck_axis_ratio
    t = np.clip((z_cm - NECK_END_Z_CM) / horn_end_z_cm, 0.0, 1.0)
    smooth_t = t * t * (3.0 - 2.0 * t)
    return neck_axis_ratio + (eccentricity - neck_axis_ratio) * smooth_t


def ellipse_axes(radius_cm: float, axis_ratio: float) -> tuple[float, float]:
    """Area-preserving ellipse semi-axes with a/b = axis_ratio."""
    if radius_cm <= 0.0:
        raise ValueError("radius must be positive")
    scale = np.sqrt(axis_ratio)
    return radius_cm * scale, radius_cm / scale


def max_ellipse_axis(radius_cm: float, axis_ratio: float) -> float:
    scale = np.sqrt(axis_ratio)
    return radius_cm * max(scale, 1.0 / scale)


def format_rec(
    name: str, z_base_cm: float, z_len_cm: float, a_cm: float, b_cm: float
) -> str:
    return (
        f"REC {name:<8s}     0.0 0.0 {z_base_cm:10.4f}"
        f"   0.0 0.0 {z_len_cm:10.4f}"
        f"   {a_cm:10.4f} 0.0 0.0   0.0 {b_cm:10.4f} 0.0"
    )


def generate_region_union(terms: list[str], first_prefix: str) -> str:
    lines = []
    for i in range(0, len(terms), 6):
        prefix = first_prefix if i == 0 else "               "
        lines.append(prefix + " | " + " | ".join(terms[i : i + 6]))
    return "\n".join(lines)


def generate_exclusions(names: list[str]) -> str:
    return "\n".join(
        "               " + " ".join(f"-{name}" for name in names[i : i + 7])
        for i in range(0, len(names), 7)
    )


def generate_dynamic_regions(body_count: int) -> tuple[str, str, str]:
    inner = [f"H1I{i:03d}" for i in range(body_count)]
    outer = [f"H1O{i:03d}" for i in range(body_count)]
    r0003 = generate_region_union(
        [f"+{o} -{inn}" for inn, o in zip(inner, outer)], "R0003        5"
    )
    return (
        r0003,
        generate_exclusions(outer),
        generate_region_union([f"+{name}" for name in inner], "               "),
    )


def generate_circular_trc_geometry(
    z_profile_cm: np.ndarray, r_profile_cm: np.ndarray, neck_inner_cm: float
) -> GeometryResult:
    """Generate circular 50-segment TRC geometry."""
    validate_profile(z_profile_cm, r_profile_cm)
    z_grid_cm = np.linspace(
        z_profile_cm[0], z_profile_cm[-1], CIRCULAR_NUM_SEGMENTS + 1
    )
    r_grid_cm = np.interp(z_grid_cm, z_profile_cm, r_profile_cm)
    z_grid_cm[0] = 0.0
    z_cm = np.round(z_grid_cm, 4)
    r_in_cm = np.round(r_grid_cm, 4)
    r_out_cm = np.round(r_grid_cm + SHELL_THICKNESS_CM, 4)

    if np.max(r_out_cm) > 500.0:
        raise ValueError(f"Horn radius too large: {np.max(r_out_cm):.2f} cm")

    neck_outer_cm = neck_inner_cm + SHELL_THICKNESS_CM
    neck_text = "\n".join(
        [
            "$start_transform T0002",
            f"ZCC B000204    0 0 {neck_inner_cm:.4f}",
            "$end_transform",
            "$start_transform T0002",
            f"ZCC B000206    0 0 {neck_outer_cm:.4f}",
            "$end_transform",
        ]
    )

    lines = ["$start_transform T0001"]
    for i in range(CIRCULAR_NUM_SEGMENTS):
        z_base = z_cm[i]
        z_len = np.round(z_cm[i + 1] - z_cm[i], 4)
        if z_len <= 0:
            raise ValueError(f"Non-positive TRC length at segment {i}")

        lines.append(
            f"TRC H1I{i:03d}     0.0 0.0 {z_base:10.4f}"
            f"   0.0 0.0 {z_len:10.4f}"
            f"   {r_in_cm[i]:10.4f} {r_in_cm[i + 1]:10.4f}"
        )
        lines.append(
            f"TRC H1O{i:03d}     0.0 0.0 {z_base:10.4f}"
            f"   0.0 0.0 {z_len:10.4f}"
            f"   {r_out_cm[i]:10.4f} {r_out_cm[i + 1]:10.4f}"
        )
    lines.append("$end_transform")

    return GeometryResult(
        neck_text=neck_text,
        horn_text="\n".join(lines),
        lut_text=None,
        horn_end_z_cm=float(z_cm[-1]),
        max_outer_r_cm=float(np.max(r_out_cm)),
        body_count=CIRCULAR_NUM_SEGMENTS,
        geometry_kind="TRC",
    )


def generate_elliptical_rec_geometry(
    z_profile_cm: np.ndarray,
    r_profile_cm: np.ndarray,
    neck_inner_cm: float,
    eccentricity: float,
    eps_neck: float,
) -> GeometryResult:
    """Generate 300-segment REC geometry for any non-fully-circular case."""
    validate_profile(z_profile_cm, r_profile_cm)
    neck_axis_ratio = neck_axis_ratio_from_eps(eps_neck)
    z_grid_cm = np.linspace(
        z_profile_cm[0], z_profile_cm[-1], ELLIPTICAL_NUM_SEGMENTS + 1
    )
    z_grid_cm = np.round(z_grid_cm, 4)
    z_grid_cm[0] = 0.0
    horn_end_z_cm = float(z_grid_cm[-1])
    neck_outer_cm = neck_inner_cm + SHELL_THICKNESS_CM
    a_neck_in, b_neck_in = ellipse_axes(neck_inner_cm, neck_axis_ratio)
    a_neck_out, b_neck_out = ellipse_axes(neck_outer_cm, neck_axis_ratio)
    narrow_neck = min(a_neck_in, b_neck_in)
    if narrow_neck <= TARGET_RADIUS_CM + 0.05:
        raise ValueError(
            f"Neck narrow axis {narrow_neck:.4f} cm clips target "
            f"(r={TARGET_RADIUS_CM:.2f} cm)"
        )

    neck_text = "\n".join(
        [
            "$start_transform T0002",
            format_rec(
                "B000204",
                NECK_START_Z_CM,
                NECK_END_Z_CM - NECK_START_Z_CM,
                a_neck_in,
                b_neck_in,
            ),
            format_rec(
                "B000206",
                NECK_START_Z_CM,
                NECK_END_Z_CM - NECK_START_Z_CM,
                a_neck_out,
                b_neck_out,
            ),
            "$end_transform",
        ]
    )

    max_outer_r_cm = max(a_neck_out, b_neck_out)
    lines = ["$start_transform T0001"]
    lut_rows = ["# z_cm  a_cm  b_cm"]
    lut_rows.append(
        f"{0.5 * (NECK_START_Z_CM + NECK_END_Z_CM):.4f}  "
        f"{a_neck_in:.6f}  {b_neck_in:.6f}"
    )

    for i in range(ELLIPTICAL_NUM_SEGMENTS):
        z_base = float(z_grid_cm[i])
        z_len = float(np.round(z_grid_cm[i + 1] - z_grid_cm[i], 4))
        if z_len < MIN_REC_SEGMENT_CM:
            raise ValueError(
                f"REC segment {i} too short: {z_len:.6f} cm "
                f"(minimum {MIN_REC_SEGMENT_CM} cm). "
                f"Horn may be too short for {ELLIPTICAL_NUM_SEGMENTS} segments."
            )
        z_mid = z_base + 0.5 * z_len
        radius_mid = float(np.interp(z_mid, z_profile_cm, r_profile_cm))
        axis_ratio = axis_ratio_at_z(
            z_mid, horn_end_z_cm, neck_axis_ratio, eccentricity
        )
        a_inner, b_inner = ellipse_axes(radius_mid, axis_ratio)
        a_outer, b_outer = ellipse_axes(radius_mid + SHELL_THICKNESS_CM, axis_ratio)
        lines.append(format_rec(f"H1I{i:03d}", z_base, z_len, a_inner, b_inner))
        lines.append(format_rec(f"H1O{i:03d}", z_base, z_len, a_outer, b_outer))
        lut_rows.append(f"{z_mid:.4f}  {a_inner:.6f}  {b_inner:.6f}")
        max_outer_r_cm = max(
            max_outer_r_cm,
            max(a_outer, b_outer),
        )

    if max_outer_r_cm > 500.0:
        raise ValueError(f"Horn radius too large: {max_outer_r_cm:.2f} cm")

    lines.append("$end_transform")
    neck_circ = _neck_is_circular(eps_neck)
    horn_circ = _horn_is_circular(eccentricity)
    if neck_circ:
        kind = "REC_circ_neck"
    elif horn_circ:
        kind = "REC_circ_horn"
    else:
        kind = "REC_two_stage"

    return GeometryResult(
        neck_text=neck_text,
        horn_text="\n".join(lines),
        lut_text="\n".join(lut_rows) + "\n",
        horn_end_z_cm=horn_end_z_cm,
        max_outer_r_cm=float(max_outer_r_cm),
        body_count=ELLIPTICAL_NUM_SEGMENTS,
        geometry_kind=kind,
    )


def generate_horn_geometry(
    pz0_MeV: float,
    p0_MeV: float,
    current_kA: float,
    neck_inner_cm: float,
    eccentricity: float,
    eps_neck: float = 0.0,
) -> GeometryResult:
    z_profile_cm, r_profile_cm = horn_radius_profile(
        pz0_MeV, p0_MeV, current_kA, neck_inner_cm
    )
    if _neck_is_circular(eps_neck) and _horn_is_circular(eccentricity):
        return generate_circular_trc_geometry(z_profile_cm, r_profile_cm, neck_inner_cm)
    return generate_elliptical_rec_geometry(
        z_profile_cm, r_profile_cm, neck_inner_cm, eccentricity, eps_neck
    )


def fill_template(
    template_text: str,
    geometry: GeometryResult,
    primaries: int,
) -> str:
    """Fill template.inp placeholders with generated geometry."""
    outer_cyl_r = geometry.max_outer_r_cm + OUTER_GAP_CM
    # T0005 has the same 3 deg rotation as T0001/T0002 but no explicit
    # translation.  A T0001/T0002 local-z value maps to T0005 local z by
    # adding the 45 cm horn translation.  This is not a global-Z coordinate.
    horn_end_t0005_z = HORN_Z_TRANSLATION_CM + geometry.horn_end_z_cm
    argon_start_z = HORN_Z_TRANSLATION_CM + NECK_START_Z_CM
    argon_end_z = horn_end_t0005_z + 1.0
    t0009_z = horn_end_t0005_z + HORN_EXIT_DETECTOR_OFFSET_CM
    ap0_center_z = horn_end_t0005_z + AP0_OFFSET_CM
    ap0_x_center = ap0_center_z * np.tan(np.deg2rad(3.0))
    r0003_region, h1o_exclusions, reg1_h1i_terms = generate_dynamic_regions(
        geometry.body_count
    )

    text = template_text
    text = text.replace("{NECK_GEOMETRY}", geometry.neck_text)
    text = text.replace("{HORN_GEOMETRY}", geometry.horn_text)
    text = text.replace("{H1_END_Z}", f"{geometry.horn_end_z_cm:.4f}")
    text = text.replace("{H1OUTZCC_RADIUS}", f"{outer_cyl_r:.1f}")
    text = text.replace("{ARGON_START_Z}", f"{argon_start_z:.4f}")
    text = text.replace("{ARGON_END_Z}", f"{argon_end_z:.1f}")
    text = text.replace("{T0009_Z}", f"{t0009_z:.4f}")
    text = text.replace("{AP0_Z_MINUS}", f"{ap0_center_z - 1.0:.4f}")
    text = text.replace("{AP0_Z_PLUS}", f"{ap0_center_z + 1.0:.4f}")
    text = text.replace("{AP0_X_CENTER}", f"{ap0_x_center:.4f}")
    text = text.replace("{AP0_RADIUS}", f"{AP0_RADIUS_CM:.4f}")
    text = text.replace("{R0003_REGION}", r0003_region)
    text = text.replace("{H1O_EXCLUSIONS}", h1o_exclusions)
    text = text.replace("{REG1_H1I_TERMS}", reg1_h1i_terms)
    text = text.replace("{SCORING_Z_MINUS}", "-0.1")
    text = text.replace("{SCORING_Z_PLUS}", "0.1")
    text = text.replace("{PRIMARIES}", f"{primaries}.")
    return text


def validate_generated_input(text: str, geometry: GeometryResult) -> None:
    """Catch internal template/body mismatches before launching FLUKA."""
    if "{" in text or "}" in text:
        raise ValueError("Unresolved template placeholder remains in input")
    if geometry.geometry_kind == "TRC":
        n_inner = text.count("\nTRC H1I")
        n_outer = text.count("\nTRC H1O")
        n_rec_inner = text.count("\nREC H1I")
    else:
        n_inner = text.count("\nREC H1I")
        n_outer = text.count("\nREC H1O")
        n_rec_inner = n_inner
    if n_inner != geometry.body_count or n_outer != geometry.body_count:
        raise ValueError(
            f"Body count mismatch: inner={n_inner}, outer={n_outer}, expected={geometry.body_count}"
        )
    if geometry.geometry_kind.startswith("REC") and n_rec_inner != ELLIPTICAL_NUM_SEGMENTS:
        raise ValueError("REC designs must contain exactly 300 H1I bodies")
    if "R0011        5 | +AP0WALL +AP0WIN" not in text:
        raise ValueError("AP0 output-window region R0011 missing")


def write_fieldpars(path: Path, current_kA: float, direction: int = 1) -> None:
    """Write FieldPars.dat for the FLUKA magnetic field routine."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", dir=path.parent, delete=False) as tmp:
        tmp.write(f"{current_kA:.1f}, {direction}\n")
        tmp.flush()
        os.fsync(tmp.fileno())
        temp_name = tmp.name
    os.replace(temp_name, path)


def atomic_write(path: Path, content: str) -> None:
    """Atomically write text to a file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", dir=path.parent, delete=False) as tmp:
        tmp.write(content)
        tmp.flush()
        os.fsync(tmp.fileno())
        temp_name = tmp.name
    os.replace(temp_name, path)


def locate_score_file(trial_dir: Path, stem: str) -> Path:
    """Find the AP0 output-window file from a FLUKA run."""
    candidates = sorted(trial_dir.glob(f"{stem}001_ap0window.txt"))
    if candidates:
        return candidates[0]
    candidates = sorted(trial_dir.glob("*ap0window.txt"))
    if candidates:
        return candidates[0]
    for run_dir in sorted(trial_dir.glob("fluka_*")):
        if run_dir.is_dir():
            nested = sorted(run_dir.glob("*ap0window.txt"))
            if nested:
                return nested[0]
    return trial_dir / f"{stem}001_ap0window.txt"


def twiss_and_acceptance(
    u: np.ndarray, up: np.ndarray, target_eps: float = TARGET_ACCEPTANCE
) -> tuple[float, float, np.ndarray]:
    """Compute Twiss alpha/beta and acceptance mask for one phase-space plane.

    Returns (alpha, beta, inside_mask). Falls back to (0, 1, all-True) for
    degenerate samples.
    """
    if len(u) < 4:
        return 0.0, 1.0, np.ones(len(u), dtype=bool)

    uc = u - np.mean(u)
    upc = up - np.mean(up)
    cov = np.cov(np.vstack([uc, upc]))
    sig_u2, sig_up2, sig_uup = cov[0, 0], cov[1, 1], cov[0, 1]
    eps_rms = np.sqrt(max(sig_u2 * sig_up2 - sig_uup**2, 0.0))

    if eps_rms < 1e-12:
        return 0.0, 1.0, np.ones(len(u), dtype=bool)

    alpha = -sig_uup / eps_rms
    beta = sig_u2 / eps_rms
    gamma = sig_up2 / eps_rms

    invariant = gamma * uc**2 + 2.0 * alpha * uc * upc + beta * upc**2
    return alpha, beta, invariant < target_eps


def fixed_acceptance_mask(
    u: np.ndarray,
    up: np.ndarray,
    alpha: float,
    beta: float,
    target_eps: float = TARGET_ACCEPTANCE,
) -> np.ndarray:
    """Return mask inside a fixed downstream acceptance ellipse."""
    if len(u) == 0:
        return np.zeros(0, dtype=bool)

    uc = u - np.mean(u)
    upc = up - np.mean(up)
    gamma = (1.0 + alpha**2) / beta
    invariant = gamma * uc**2 + 2.0 * alpha * uc * upc + beta * upc**2
    return invariant < target_eps


def score_simulation(
    score_path: Path,
    momentum_mode: str,
    p_min_gev: float,
    p_max_gev: float,
    target_alpha_x: float = TARGET_ALPHA_X,
    target_beta_x_cm: float = TARGET_BETA_X_CM,
    target_alpha_y: float = TARGET_ALPHA_Y,
    target_beta_y_cm: float = TARGET_BETA_Y_CM,
) -> tuple[float, int, int, int, int, float, float, float, float, float]:
    """Score AP0 output-window particles.

    The objective prioritizes the number of forward pions/muons inside the
    fixed 4D cooling-channel acceptance, with a small flux term to avoid a flat
    score when n_4d is sparse. A Twiss beta penalty suppresses high-yield
    designs with poor downstream optics. Protons are ignored.
    """
    _ZERO = (0.0, 0, 0, 0, 0, 1.0, 0.0, 1.0, 0.0, 1.0)
    columns = [
        "EventID",
        "region",
        "PType",
        "E",
        "ke",
        "Weight",
        "x",
        "y",
        "z",
        "cx",
        "cy",
        "cz",
        "p",
        "time",
    ]
    try:
        df = pd.read_csv(
            score_path, sep=r"\s+", names=columns, header=None, engine="python"
        )
    except (FileNotFoundError, pd.errors.EmptyDataError):
        return _ZERO

    if df.empty:
        return _ZERO

    df = df.replace([np.inf, -np.inf], np.nan).dropna()
    df = df[df["cz"] != 0].copy()
    if df.empty:
        return _ZERO

    df["pz"] = df["p"] * df["cz"]
    if momentum_mode == "total":
        momentum = df["p"]
    elif momentum_mode == "pz":
        momentum = df["pz"]
    else:
        raise ValueError(f"Unsupported momentum_mode: {momentum_mode}")

    useful_mask = (
        df["PType"].isin([10, 11, 13, 14])
        & (df["cz"] > 0.0)
        & (momentum >= p_min_gev)
        & (momentum <= p_max_gev)
    )
    filtered = df[useful_mask]
    useful_count = int(len(filtered))

    if filtered.empty:
        return _ZERO

    n_pi = int(filtered["PType"].isin([13, 14]).sum())
    n_mu = int(filtered["PType"].isin([10, 11]).sum())

    # Transverse slopes (radians)
    xp = (filtered["cx"] / filtered["cz"]).to_numpy()
    yp = (filtered["cy"] / filtered["cz"]).to_numpy()

    alpha_x, beta_x, _mask_x = twiss_and_acceptance(filtered["x"].to_numpy(), xp)
    alpha_y, beta_y, _mask_y = twiss_and_acceptance(filtered["y"].to_numpy(), yp)

    fixed_mask_x = fixed_acceptance_mask(
        filtered["x"].to_numpy(), xp, target_alpha_x, target_beta_x_cm
    )
    fixed_mask_y = fixed_acceptance_mask(
        filtered["y"].to_numpy(), yp, target_alpha_y, target_beta_y_cm
    )

    n_4d = int((fixed_mask_x & fixed_mask_y).sum())
    beta_penalty = float(
        np.exp(
            -0.5 * ((beta_x - target_beta_x_cm) / target_beta_x_cm) ** 2
            -0.5 * ((beta_y - target_beta_y_cm) / target_beta_y_cm) ** 2
        )
    )
    score = (float(n_4d) + 0.1 * float(useful_count)) * beta_penalty

    return (
        score,
        n_pi,
        n_mu,
        n_4d,
        useful_count,
        alpha_x,
        beta_x,
        alpha_y,
        beta_y,
        beta_penalty,
    )


def read_fluka_errors(trial_dir: Path) -> str:
    """Extract error details from FLUKA output files."""
    for pattern in ("*.err", "*.out", "*.log"):
        for path in sorted(trial_dir.glob(pattern)):
            try:
                text = path.read_text(errors="ignore")
            except OSError:
                continue
            for line in reversed(text.splitlines()):
                line = line.strip()
                if any(
                    kw in line
                    for kw in (
                        "Abort called",
                        "Null body",
                        "INCONSISTENT BODY",
                        "Run stopped",
                        "GEOMETRY ERROR",
                    )
                ):
                    return f"{path.name}: {line}"
    return ""


def validate_magfld_lut_reader(build_dir: Path) -> None:
    """Ensure magfld.f reads the REC ellipse LUT via FLUKA aux-file lookup."""
    magfld_path = build_dir / "magfld.f"
    if not magfld_path.exists():
        raise FileNotFoundError(f"magfld source not found: {magfld_path}")
    text = magfld_path.read_text(errors="ignore")
    fixed_reader = "CALL OAUXFI('ellipse_lut.dat', 45, 'OLD', IERR)"
    if fixed_reader not in text:
        raise RuntimeError(
            "Broken magfld.f: ellipse_lut.dat is not opened with OAUXFI. "
            "REC trials would run with the quadrupole correction disabled."
        )


def ellipse_lut_runtime_status(trial_dir: Path) -> bool | None:
    """Return True if FLUKA loaded the LUT, False if it missed it, None if unknown."""
    paths = []
    for pattern in ("*.log", "*.out"):
        paths.extend(sorted(trial_dir.glob(pattern)))
    for run_dir in sorted(trial_dir.glob("fluka_*")):
        if run_dir.is_dir():
            for pattern in ("*.log", "*.out"):
                paths.extend(sorted(run_dir.glob(pattern)))

    saw_missing = False
    for path in paths:
        try:
            text = path.read_text(errors="ignore")
        except OSError:
            continue
        if "Ellipse LUT:" in text:
            return True
        if "ellipse_lut.dat not found" in text:
            saw_missing = True
    if saw_missing:
        return False
    return None


def build_fluka_executable(build_dir: Path, env: dict[str, str]) -> Path:
    """Build the custom FLUKA executable."""
    validate_magfld_lut_reader(build_dir)
    subprocess.run(["make", "clean"], cwd=build_dir, env=env, check=False)
    subprocess.run(["make"], cwd=build_dir, env=env, check=True)
    exe = build_dir / "flukamy"
    if not exe.exists():
        raise FileNotFoundError(f"Build failed: {exe} not found")
    return exe


def append_log(log_path: Path, row: dict) -> None:
    """Append a row to the CSV study log."""
    fieldnames = [
        "timestamp",
        "trial",
        "state",
        "score",
        "best_trial",
        "best_score",
        "p0_MeV",
        "pz0_MeV",
        "delta_MeV",
        "delta_upper_MeV",
        "delta_over_k",
        "current_kA",
        "neck_inner_cm",
        "neck_outer_cm",
        "neck_mode",
        "horn_mode",
        "eps_neck",
        "neck_axis_ratio",
        "eccentricity",
        "eccentricity_discretised",
        "geometry_kind",
        "body_count",
        "horn_end_z_cm",
        "max_outer_r_cm",
        "momentum_mode",
        "p_min_gev",
        "p_max_gev",
        "n_pi_plus",
        "n_mu_plus",
        "n_4d",
        "useful_count",
        "beta_penalty",
        "alpha_x",
        "beta_x",
        "alpha_y",
        "beta_y",
        "returncode",
        "duration_s",
        "error",
    ]
    log_path.parent.mkdir(parents=True, exist_ok=True)
    file_exists = log_path.exists()
    with log_path.open("a", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        if not file_exists:
            writer.writeheader()
        writer.writerow({k: row.get(k, "") for k in fieldnames})


def make_csv_callback(log_path: Path):
    """Create an Optuna callback that logs each trial to CSV."""

    def callback(study: optuna.Study, trial: optuna.trial.FrozenTrial) -> None:
        try:
            best = study.best_trial
            best_num, best_val = best.number, best.value
        except ValueError:
            best_num, best_val = "", ""

        append_log(
            log_path,
            {
                "timestamp": time.strftime("%Y-%m-%dT%H:%M:%S"),
                "trial": trial.number,
                "state": trial.state.name,
                "score": trial.value if trial.value is not None else "",
                "best_trial": best_num,
                "best_score": best_val,
                "p0_MeV": trial.params.get("p0_MeV", ""),
                "pz0_MeV": trial.user_attrs.get("pz0_MeV", ""),
                "delta_MeV": trial.params.get("delta_MeV", ""),
                "delta_upper_MeV": trial.user_attrs.get("delta_upper_MeV", ""),
                "delta_over_k": trial.user_attrs.get("delta_over_k", ""),
                "current_kA": trial.params.get("current_kA", ""),
                "neck_inner_cm": trial.params.get("neck_inner_cm", ""),
                "neck_outer_cm": trial.user_attrs.get("neck_outer_cm", ""),
                "neck_mode": trial.params.get("neck_mode", ""),
                "horn_mode": trial.params.get("horn_mode", ""),
                "eps_neck": trial.params.get("eps_neck", trial.user_attrs.get("eps_neck", "")),
                "neck_axis_ratio": trial.user_attrs.get("neck_axis_ratio", ""),
                "eccentricity": trial.params.get(
                    "eccentricity", trial.user_attrs.get("eccentricity", "")
                ),
                "eccentricity_discretised": trial.user_attrs.get(
                    "eccentricity_discretised", ""
                ),
                "geometry_kind": trial.user_attrs.get("geometry_kind", ""),
                "body_count": trial.user_attrs.get("body_count", ""),
                "horn_end_z_cm": trial.user_attrs.get("horn_end_z_cm", ""),
                "max_outer_r_cm": trial.user_attrs.get("max_outer_r_cm", ""),
                "momentum_mode": trial.user_attrs.get("momentum_mode", ""),
                "p_min_gev": trial.user_attrs.get("p_min_gev", ""),
                "p_max_gev": trial.user_attrs.get("p_max_gev", ""),
                "n_pi_plus": trial.user_attrs.get("n_pi_plus", ""),
                "n_mu_plus": trial.user_attrs.get("n_mu_plus", ""),
                "n_4d": trial.user_attrs.get("n_4d", ""),
                "useful_count": trial.user_attrs.get("useful_count", ""),
                "beta_penalty": trial.user_attrs.get("beta_penalty", ""),
                "alpha_x": trial.user_attrs.get("alpha_x", ""),
                "beta_x": trial.user_attrs.get("beta_x", ""),
                "alpha_y": trial.user_attrs.get("alpha_y", ""),
                "beta_y": trial.user_attrs.get("beta_y", ""),
                "returncode": trial.user_attrs.get("returncode", ""),
                "duration_s": trial.user_attrs.get("duration_s", ""),
                "error": trial.user_attrs.get("error", ""),
            },
        )

    return callback


def make_tpe_sampler(seed: int | None) -> optuna.samplers.TPESampler:
    """Create the post-warm-up TPE sampler."""
    return optuna.samplers.TPESampler(
        seed=seed,
        n_startup_trials=0,
        multivariate=True,
        warn_independent_sampling=False,
    )


def make_sampler_callback(seed: int | None):
    """Switch from Sobol QMC warm-up to TPE after enough completed trials.

    This directly replaces study.sampler and is intended for n_jobs=1.
    """
    switched = False

    def callback(study: optuna.Study, trial: optuna.trial.FrozenTrial) -> None:
        nonlocal switched
        if isinstance(study.sampler, optuna.samplers.TPESampler):
            switched = True
            return
        if switched:
            return
        completed = sum(
            t.state == optuna.trial.TrialState.COMPLETE for t in study.trials
        )
        if completed < N_WARMUP_TRIALS:
            return
        study.sampler = make_tpe_sampler(seed)
        switched = True
        print(f"\nSampler handoff: Sobol QMC -> TPE after {completed} completed trials")

    return callback


def _read_progress(trial_dir: Path, stem: str) -> tuple[int, bool]:
    """Return (particles_scored_at_ap0, fluka_simulation_done).

    ap0window.txt is written by mgdraw as particles cross the AP0 window.
    'done' is True once FLUKA logs "Total number of primaries run:" in .out.
    """
    scored = 0
    score_file = trial_dir / f"{stem}001_ap0window.txt"
    if score_file.exists():
        try:
            with score_file.open() as f:
                scored = sum(1 for _ in f)
        except OSError:
            pass

    done = False
    out_file = trial_dir / f"{stem}001.out"
    if out_file.exists():
        try:
            if "Total number of primaries run:" in out_file.read_text(errors="ignore"):
                done = True
        except OSError:
            pass

    return scored, done


def run_fluka_with_progress(
    cmd: list[str],
    cwd: Path,
    env: dict[str, str],
    trial_num: int,
    total_trials: int,
    primaries: int,
    timeout: int = 3600,
) -> int:
    """Run FLUKA via Popen and print live trial/primary progress. Returns returncode."""
    stem = cwd.name
    proc = subprocess.Popen(
        cmd,
        cwd=cwd,
        env=env,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    start = time.time()
    try:
        while True:
            elapsed = time.time() - start
            ret = proc.poll()
            scored, sim_done = _read_progress(cwd, stem)
            status = "sim done, cleanup..." if sim_done else "running"
            sys.stdout.write(
                f"\r  [Trial {trial_num + 1}/{total_trials}]  "
                f"particles scored: {scored}  "
                f"elapsed: {elapsed:.0f}s  [{status}]   "
            )
            sys.stdout.flush()
            if ret is not None:
                break
            if elapsed > timeout:
                proc.kill()
                proc.wait()
                sys.stdout.write("\n")
                raise subprocess.TimeoutExpired(cmd, timeout)
            time.sleep(2)
    finally:
        sys.stdout.write("\n")
        sys.stdout.flush()
    return proc.returncode


def build_objective(
    template_text: str,
    trial_root: Path,
    rfluka_exec: str,
    fluka_exec: str,
    primaries: int,
    env: dict[str, str],
    momentum_mode: str,
    p_min_gev: float,
    p_max_gev: float,
    p0_min_mev: float,
    p0_max_mev: float,
    delta_min_mev: float,
    delta_max_mev: float,
    max_delta_over_k: float,
    current_min_ka: float,
    current_max_ka: float,
    neck_min_cm: float,
    neck_max_cm: float,
    eps_neck_min: float,
    eccentricity_min: float,
    eccentricity_max: float,
    target_alpha_x: float,
    target_beta_x_cm: float,
    target_alpha_y: float,
    target_beta_y_cm: float,
    total_trials: int = 0,
):
    """Build the Optuna objective function."""

    def objective(trial: optuna.Trial) -> float:
        t0 = time.time()

        # --- Parameter sampling ---
        # Low-momentum capture is now optimized directly around the requested
        # 200-300 MeV/c band.  The neck radius is sampled independently but is
        # also passed into the horn-trajectory generator as the initial radius,
        # so the neck cylinder and first TRC segment stay geometrically matched.
        p0_MeV = trial.suggest_float("p0_MeV", p0_min_mev, p0_max_mev)
        current_kA = trial.suggest_float("current_kA", current_min_ka, current_max_ka)
        delta_upper = min(delta_max_mev, max_delta_over_k * K_MEV_PER_KA * current_kA)
        if delta_upper <= delta_min_mev:
            raise optuna.TrialPruned()
        delta_MeV = trial.suggest_float("delta_MeV", delta_min_mev, delta_upper)
        neck_inner_cm = trial.suggest_float("neck_inner_cm", neck_min_cm, neck_max_cm)
        neck_outer_cm = neck_inner_cm + SHELL_THICKNESS_CM
        neck_mode = trial.suggest_categorical(
            "neck_mode", ["circular", "elliptical"]
        )
        horn_mode = trial.suggest_categorical(
            "horn_mode", ["circular", "elliptical"]
        )

        if neck_mode == "circular":
            eps_neck = 0.0
            trial.set_user_attr("eps_neck", eps_neck)
        else:
            eps_neck = trial.suggest_float("eps_neck", eps_neck_min, 0.0)

        neck_axis_ratio = neck_axis_ratio_from_eps(eps_neck)
        neck_scale = np.sqrt(neck_axis_ratio)
        narrow_neck = neck_inner_cm * min(neck_scale, 1.0 / neck_scale)
        if narrow_neck <= TARGET_RADIUS_CM + 0.05:
            raise optuna.TrialPruned()

        if horn_mode == "circular":
            eccentricity = CIRCULAR_ECCENTRICITY
            trial.set_user_attr("eccentricity", eccentricity)
        else:
            eccentricity = trial.suggest_float(
                "eccentricity", eccentricity_min, eccentricity_max
            )
            if abs(eccentricity - CIRCULAR_ECCENTRICITY) <= CIRCULAR_ECC_TOL:
                eccentricity = CIRCULAR_ECCENTRICITY

        if eccentricity < 1.0:
            raise optuna.TrialPruned()
        trial.set_user_attr("eccentricity_discretised", eccentricity)
        trial.set_user_attr("neck_axis_ratio", round(neck_axis_ratio, 6))

        pz0_MeV = p0_MeV - delta_MeV
        trial.set_user_attr("pz0_MeV", round(pz0_MeV, 2))
        trial.set_user_attr("delta_upper_MeV", round(delta_upper, 4))
        trial.set_user_attr(
            "delta_over_k", round(delta_MeV / (K_MEV_PER_KA * current_kA), 4)
        )
        trial.set_user_attr("neck_outer_cm", round(neck_outer_cm, 4))
        trial.set_user_attr("momentum_mode", momentum_mode)
        trial.set_user_attr("p_min_gev", p_min_gev)
        trial.set_user_attr("p_max_gev", p_max_gev)

        pz0_si = pz0_MeV * 1e6 * EV_TO_KGMS
        p0_si = p0_MeV * 1e6 * EV_TO_KGMS
        i_amps = current_kA * 1000.0
        k_si = (MU0 * Q_CHARGE * i_amps) / (2 * np.pi)
        exponent = (p0_si - pz0_si) / k_si
        if exponent > 18.0 or exponent < 0.02:
            trial.set_user_attr(
                "error",
                f"pre-flight: exponent={exponent:.3f} out of range [0.02, 18]",
            )
            trial.set_user_attr("duration_s", round(time.time() - t0, 1))
            raise optuna.TrialPruned()

        trial_name = f"trial_{trial.number}"
        trial_dir = trial_root / trial_name
        trial_dir.mkdir(parents=True, exist_ok=True)
        input_path = trial_dir / f"{trial_name}.inp"

        error_msg = ""
        returncode = -1
        score = 0.0
        n_pi, n_mu, n_4d, useful_count = 0, 0, 0, 0
        alpha_x, beta_x, alpha_y, beta_y = 0.0, 1.0, 0.0, 1.0
        beta_penalty = 1.0
        horn_end_z, max_outer_r = 0.0, 0.0
        geometry_kind = ""
        body_count = 0

        try:
            # Generate geometry — raises ValueError for invalid configs
            geometry = generate_horn_geometry(
                pz0_MeV,
                p0_MeV,
                current_kA,
                neck_inner_cm,
                eccentricity,
                eps_neck,
            )
            horn_end_z = geometry.horn_end_z_cm
            max_outer_r = geometry.max_outer_r_cm
            geometry_kind = geometry.geometry_kind
            body_count = geometry.body_count

            inp_text = fill_template(
                template_text,
                geometry,
                primaries,
            )
            validate_generated_input(inp_text, geometry)
            atomic_write(input_path, inp_text)
            write_fieldpars(trial_dir / "FieldPars.dat", current_kA)
            lut_path = trial_dir / "ellipse_lut.dat"
            if geometry.lut_text is None:
                if lut_path.exists():
                    lut_path.unlink()
            else:
                atomic_write(lut_path, geometry.lut_text)

            # Run FLUKA
            returncode = run_fluka_with_progress(
                cmd=[rfluka_exec, "-e", fluka_exec, "-M", "1", trial_name],
                cwd=trial_dir,
                env=env,
                trial_num=trial.number,
                total_trials=total_trials,
                primaries=primaries,
                timeout=3600,
            )
            error_msg = read_fluka_errors(trial_dir)

            if geometry.lut_text is not None:
                lut_status = ellipse_lut_runtime_status(trial_dir)
                if lut_status is not True:
                    if lut_status is False:
                        error_msg = (
                            "REC trial invalid: FLUKA did not load "
                            "ellipse_lut.dat; elliptical quadrupole disabled"
                        )
                    else:
                        error_msg = (
                            "REC trial invalid: could not confirm "
                            "ellipse_lut.dat was loaded"
                        )
                    raise RuntimeError(error_msg)

            score_path = locate_score_file(trial_dir, trial_name)
            (
                score,
                n_pi,
                n_mu,
                n_4d,
                useful_count,
                alpha_x,
                beta_x,
                alpha_y,
                beta_y,
                beta_penalty,
            ) = (
                score_simulation(
                    score_path,
                    momentum_mode=momentum_mode,
                    p_min_gev=p_min_gev,
                    p_max_gev=p_max_gev,
                    target_alpha_x=target_alpha_x,
                    target_beta_x_cm=target_beta_x_cm,
                    target_alpha_y=target_alpha_y,
                    target_beta_y_cm=target_beta_y_cm,
                )
            )

        except subprocess.TimeoutExpired:
            error_msg = "FLUKA timed out after 3600s"

        except ValueError as exc:
            # Geometry is invalid — don't waste sampler budget, prune immediately
            error_msg = f"geometry: {exc}"
            trial.set_user_attr("error", error_msg)
            # Record duration before raising so the finally block still runs
            trial.set_user_attr("duration_s", round(time.time() - t0, 1))
            raise optuna.TrialPruned()

        except Exception as exc:
            error_msg = str(exc)

        finally:
            duration = time.time() - t0
            trial.set_user_attr("horn_end_z_cm", round(horn_end_z, 2))
            trial.set_user_attr("max_outer_r_cm", round(max_outer_r, 2))
            trial.set_user_attr("geometry_kind", geometry_kind)
            trial.set_user_attr("body_count", body_count)
            trial.set_user_attr("n_pi_plus", n_pi)
            trial.set_user_attr("n_mu_plus", n_mu)
            trial.set_user_attr("n_4d", n_4d)
            trial.set_user_attr("useful_count", useful_count)
            trial.set_user_attr("alpha_x", round(alpha_x, 4))
            trial.set_user_attr("beta_x", round(beta_x, 4))
            trial.set_user_attr("alpha_y", round(alpha_y, 4))
            trial.set_user_attr("beta_y", round(beta_y, 4))
            trial.set_user_attr("beta_penalty", round(beta_penalty, 6))
            trial.set_user_attr("returncode", returncode)
            trial.set_user_attr("duration_s", round(duration, 1))
            trial.set_user_attr("error", error_msg)

        return score

    return objective


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--trials", type=int, default=20)
    p.add_argument(
        "--timeout", type=int, default=None, help="Optuna timeout in seconds"
    )
    p.add_argument("--seed", type=int, default=None)
    p.add_argument(
        "--primaries",
        type=int,
        default=10000,
        help="Number of primary particles per FLUKA run",
    )
    p.add_argument("--template", type=Path, default=DEFAULT_TEMPLATE)
    p.add_argument(
        "--study-log",
        type=Path,
        default=BASE_DIR / "study_ap0_modes.csv",
    )
    p.add_argument("--study-name", default="horn_ap0_modes_scan")
    p.add_argument("--trial-root", type=Path, default=BASE_DIR / "trials")
    p.add_argument(
        "--momentum-mode",
        choices=("total", "pz"),
        default="total",
        help="Momentum coordinate used for the scoring window.",
    )
    p.add_argument("--p-min", type=float, default=0.15, help="Minimum momentum [GeV/c].")
    p.add_argument("--p-max", type=float, default=0.60, help="Maximum momentum [GeV/c].")
    p.add_argument(
        "--p0-min", type=float, default=180.0, help="Minimum design p0 [MeV/c]."
    )
    p.add_argument(
        "--p0-max", type=float, default=450.0, help="Maximum design p0 [MeV/c]."
    )
    p.add_argument(
        "--delta-min",
        type=float,
        default=2.0,
        help="Minimum p0-pz0 design momentum transfer [MeV/c].",
    )
    p.add_argument(
        "--delta-max",
        type=float,
        default=120.0,
        help="Maximum p0-pz0 design momentum transfer [MeV/c].",
    )
    p.add_argument(
        "--max-delta-over-k",
        type=float,
        default=2.0,
        help=(
            "Current-dependent geometry cap: effective delta upper bound is "
            "min(--delta-max, --max-delta-over-k * k), with k ~= 0.05995*I[kA] MeV/c."
        ),
    )
    p.add_argument(
        "--current-min", type=float, default=50.0, help="Minimum horn current [kA]."
    )
    p.add_argument(
        "--current-max", type=float, default=250.0, help="Maximum horn current [kA]."
    )
    p.add_argument(
        "--neck-min",
        type=float,
        default=1.0,
        help="Minimum inner neck and horn-start radius [cm].",
    )
    p.add_argument(
        "--neck-max",
        type=float,
        default=2.0,
        help="Maximum inner neck and horn-start radius [cm].",
    )
    p.add_argument(
        "--eps-neck-min",
        type=float,
        default=-0.4,
        help=(
            "Minimum neck ellipticity. 0.0 is circular; negative values make "
            "a<b in the neck."
        ),
    )
    p.add_argument(
        "--eccentricity-min",
        type=float,
        default=1.0,
        help="Minimum horn-end axis ratio a/b. Exactly 1.0 uses circular TRC geometry.",
    )
    p.add_argument(
        "--eccentricity-max",
        type=float,
        default=1.8,
        help="Maximum horn-end axis ratio a/b. Values >1 use 300 REC bodies.",
    )
    p.add_argument("--target-alpha-x", type=float, default=TARGET_ALPHA_X)
    p.add_argument("--target-alpha-y", type=float, default=TARGET_ALPHA_Y)
    p.add_argument("--target-beta-x", type=float, default=TARGET_BETA_X_CM)
    p.add_argument("--target-beta-y", type=float, default=TARGET_BETA_Y_CM)
    p.add_argument(
        "--rfluka", default=None, help="Path to rfluka (default: $FLUPRO/flutil/rfluka)"
    )
    p.add_argument("--fluka-exec", type=Path, default=PROJECT_DIR / "build" / "flukamy")
    p.add_argument("--build-dir", type=Path, default=PROJECT_DIR / "build")
    p.add_argument(
        "--no-build", action="store_true", help="Skip rebuilding the FLUKA executable"
    )
    return p.parse_args()


def main() -> int:
    args = parse_args()

    if args.p_min >= args.p_max:
        raise ValueError("--p-min must be smaller than --p-max")
    if args.p0_min >= args.p0_max:
        raise ValueError("--p0-min must be smaller than --p0-max")
    if args.delta_min >= args.delta_max:
        raise ValueError("--delta-min must be smaller than --delta-max")
    if args.delta_max >= args.p0_min:
        raise ValueError("--delta-max must be smaller than --p0-min")
    if args.max_delta_over_k <= 0.0:
        raise ValueError("--max-delta-over-k must be positive")
    if args.current_min >= args.current_max:
        raise ValueError("--current-min must be smaller than --current-max")
    if args.max_delta_over_k * K_MEV_PER_KA * args.current_max <= args.delta_min:
        raise ValueError(
            "--max-delta-over-k and --current-max leave no valid delta range"
        )
    if args.neck_min <= TARGET_RADIUS_CM:
        raise ValueError(
            f"--neck-min must exceed target radius ({TARGET_RADIUS_CM:.2f} cm)"
        )
    if args.neck_min >= args.neck_max:
        raise ValueError("--neck-min must be smaller than --neck-max")
    if args.eps_neck_min > 0.0:
        raise ValueError("--eps-neck-min must be <= 0")
    if args.eps_neck_min <= -1.0:
        raise ValueError("--eps-neck-min must be > -1")
    if args.eccentricity_min < 1.0:
        raise ValueError("--eccentricity-min must be >= 1.0")
    if args.eccentricity_min > args.eccentricity_max:
        raise ValueError("--eccentricity-min must be <= --eccentricity-max")

    env = os.environ.copy()
    env.setdefault("FLUPRO", DEFAULT_FLUPRO)
    env["FLUFOR"] = "gfortran"

    # Resolve executables
    rfluka = args.rfluka or os.path.join(env["FLUPRO"], "flutil", "rfluka")
    if not Path(rfluka).exists():
        raise FileNotFoundError(f"rfluka not found: {rfluka}")

    if not args.no_build:
        print("Building FLUKA executable...")
        build_fluka_executable(args.build_dir, env)
    else:
        validate_magfld_lut_reader(args.build_dir)
    fluka_exec = str(args.fluka_exec.resolve())
    if not Path(fluka_exec).exists():
        raise FileNotFoundError(f"FLUKA executable not found: {fluka_exec}")

    # Load and validate template
    if not args.template.exists():
        raise FileNotFoundError(f"Template not found: {args.template}")
    template_text = args.template.read_text()
    for ph in (
        "{NECK_GEOMETRY}",
        "{HORN_GEOMETRY}",
        "{H1_END_Z}",
        "{H1OUTZCC_RADIUS}",
        "{ARGON_START_Z}",
        "{ARGON_END_Z}",
        "{T0009_Z}",
        "{AP0_Z_MINUS}",
        "{AP0_Z_PLUS}",
        "{AP0_X_CENTER}",
        "{AP0_RADIUS}",
        "{R0003_REGION}",
        "{H1O_EXCLUSIONS}",
        "{REG1_H1I_TERMS}",
        "{SCORING_Z_MINUS}",
        "{SCORING_Z_PLUS}",
        "{PRIMARIES}",
    ):
        if ph not in template_text:
            raise RuntimeError(f"Template missing placeholder: {ph}")

    # ------------------------------------------------------------------
    # Sampler strategy
    # ------------------------------------------------------------------
    # Sobol QMC gives uniform early coverage; after N_WARMUP_TRIALS completed
    # trials, the callback switches the study sampler to model-based TPE.  The
    # wrapped TPE handles categorical branches and conditional parameters that
    # QMC cannot sample jointly.
    # ------------------------------------------------------------------
    tpe_sampler = make_tpe_sampler(args.seed)
    sampler = optuna.samplers.QMCSampler(
        qmc_type="sobol",
        scramble=True,
        seed=args.seed,
        independent_sampler=tpe_sampler,
        warn_independent_sampling=False,
    )

    pruner = optuna.pruners.MedianPruner(
        n_startup_trials=10,
        n_warmup_steps=0,
        interval_steps=1,
    )

    study = optuna.create_study(
        direction="maximize",
        sampler=sampler,
        pruner=pruner,
        study_name=args.study_name,
    )
    completed_before_start = sum(
        t.state == optuna.trial.TrialState.COMPLETE for t in study.trials
    )
    if completed_before_start >= N_WARMUP_TRIALS:
        study.sampler = make_tpe_sampler(args.seed)

    objective = build_objective(
        template_text=template_text,
        trial_root=args.trial_root,
        rfluka_exec=rfluka,
        fluka_exec=fluka_exec,
        primaries=args.primaries,
        env=env,
        momentum_mode=args.momentum_mode,
        p_min_gev=args.p_min,
        p_max_gev=args.p_max,
        p0_min_mev=args.p0_min,
        p0_max_mev=args.p0_max,
        delta_min_mev=args.delta_min,
        delta_max_mev=args.delta_max,
        max_delta_over_k=args.max_delta_over_k,
        current_min_ka=args.current_min,
        current_max_ka=args.current_max,
        neck_min_cm=args.neck_min,
        neck_max_cm=args.neck_max,
        eps_neck_min=args.eps_neck_min,
        eccentricity_min=args.eccentricity_min,
        eccentricity_max=args.eccentricity_max,
        target_alpha_x=args.target_alpha_x,
        target_beta_x_cm=args.target_beta_x,
        target_alpha_y=args.target_alpha_y,
        target_beta_y_cm=args.target_beta_y,
        total_trials=args.trials,
    )

    sampler_cb = make_sampler_callback(args.seed)

    print(
        f"Starting optimization: {args.trials} trials, {args.primaries} primaries each"
    )
    print(
        f"Sampler: Sobol QMC warm-up for {N_WARMUP_TRIALS} completed trials, "
        "then multivariate TPE"
    )
    print(
        f"Scoring: {args.momentum_mode} momentum in [{args.p_min:.3f}, {args.p_max:.3f}] GeV/c\n"
        f"  score = (n_4d + 0.1 * useful_count) * beta_penalty\n"
        f"  n_4d uses fixed lattice: alpha=({args.target_alpha_x:.2f}, {args.target_alpha_y:.2f}), "
        f"beta=({args.target_beta_x:.1f}, {args.target_beta_y:.1f}) cm, "
        f"eps={TARGET_ACCEPTANCE} cm rad"
    )
    print(
        f"Search bounds: p0=[{args.p0_min:.1f}, {args.p0_max:.1f}] MeV/c, "
        f"delta=[{args.delta_min:.1f}, min({args.delta_max:.1f}, {args.max_delta_over_k:.2f}*k)] MeV/c, "
        f"current=[{args.current_min:.1f}, {args.current_max:.1f}] kA, "
        f"neck=[{args.neck_min:.2f}, {args.neck_max:.2f}] cm, "
        f"eps_neck=[{args.eps_neck_min:.3f}, 0.000], "
        f"eccentricity=[{args.eccentricity_min:.3f}, {args.eccentricity_max:.3f}]"
    )
    print("Storage: in-memory only; CSV log is written separately")
    print(f"Log: {args.study_log}")

    study.optimize(
        objective,
        n_trials=args.trials,
        timeout=args.timeout,
        callbacks=[make_csv_callback(args.study_log), sampler_cb],
        n_jobs=1,
        gc_after_trial=True,
    )

    if not study.trials:
        print("No trials completed.")
        return 1

    # Filter to completed trials only for best-trial display
    completed = [t for t in study.trials if t.state == optuna.trial.TrialState.COMPLETE]
    if not completed:
        print("No trials completed successfully.")
        return 1

    best = study.best_trial
    eps_neck_val = best.params.get("eps_neck", best.user_attrs.get("eps_neck", 0.0))
    ecc_val = best.params.get("eccentricity", best.user_attrs.get("eccentricity", 1.0))
    print(f"\n{'=' * 60}")
    print(f"Best trial: {best.number}")
    print(f"Best score: {best.value:.4f}")
    print(f"Parameters:")
    print(f"  p0_MeV:     {best.params['p0_MeV']:.2f}")
    print(f"  delta_MeV:  {best.params['delta_MeV']:.2f}  (p0 - pz0)")
    print(f"  delta/k:    {best.user_attrs['delta_over_k']:.4f}")
    print(f"  pz0_MeV:    {best.user_attrs['pz0_MeV']:.2f}")
    print(f"  current_kA: {best.params['current_kA']:.1f}")
    print(f"  neck_inner_cm: {best.params['neck_inner_cm']:.4f}")
    print(f"  neck_outer_cm: {best.user_attrs['neck_outer_cm']:.4f}")
    print(f"  neck_mode:  {best.params['neck_mode']}")
    print(f"  eps_neck:   {eps_neck_val:.4f}")
    print(f"  neck a/b:   {best.user_attrs['neck_axis_ratio']:.6f}")
    print(f"  horn_mode:  {best.params['horn_mode']}")
    print(f"  eccentricity: {ecc_val:.4f}")
    print(f"Geometry:")
    print(f"  kind:           {best.user_attrs.get('geometry_kind', '')}")
    print(f"  body_count:     {best.user_attrs.get('body_count', '')}")
    print(f"  horn_end_z_cm:  {best.user_attrs['horn_end_z_cm']:.2f}")
    print(f"  max_outer_r_cm: {best.user_attrs['max_outer_r_cm']:.2f}")
    print(f"Yield:")
    print(f"  pi+/pi-:   {best.user_attrs['n_pi_plus']}")
    print(f"  mu+/mu-:   {best.user_attrs['n_mu_plus']}")
    print(f"  n_4d:      {best.user_attrs['n_4d']}  (fixed-lattice acceptance count)")
    print(f"  useful:    {best.user_attrs.get('useful_count', '')}")
    print(f"  beta_pen:  {best.user_attrs.get('beta_penalty', 1.0):.4f}")
    print(f"Beam quality (x / y):")
    print(
        f"  alpha:     {best.user_attrs['alpha_x']:.4f} / {best.user_attrs['alpha_y']:.4f}"
        f"  (target: 0)"
    )
    print(
        f"  beta [cm]: {best.user_attrs['beta_x']:.2f} / {best.user_attrs['beta_y']:.2f}"
    )
    if best.user_attrs.get("error"):
        print(f"  error: {best.user_attrs['error']}")
    print(f"{'=' * 60}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
