#!/usr/bin/env python3
# Run the reproducible full-scale synthetic checkerboard validation.
# Reference: https://doi.org/10.26443/seismica.v5i2.3245

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path


REPOSITORY = Path(__file__).resolve().parents[1]
PROJECT = REPOSITORY / "Tomo_Inversion_profile" / "Tomo_Inversion_profile"
CODES = PROJECT / "codes"
GENERATOR = PROJECT / "generate_checkerboard.py"
OUTPUT_FIGURE = REPOSITORY / "validation" / "synthetic_checkerboard_recovery.png"

PERIODS = [round(4.0 - 0.1 * index, 1) for index in range(38)]
N_PATHS = 90
N_CELLS = 65
BLOCK_CELLS = 15
BLOCK_PERIODS = 12
CONTRAST = 0.10
BACKGROUND_VELOCITY = 0.75
NOISE_FRACTION = 0.02
RANDOM_SEED = 314159
DENSE_STATION_COUNT = 11
SPARSE_STATION_COUNT = 4
DENSE_END_FRACTION = 0.48
SPARSE_START_FRACTION = 0.58
WAVELENGTH_QC = 1.0


def _load_generator_module():
    spec = importlib.util.spec_from_file_location("checkerboard_generator", GENERATOR)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not load {GENERATOR}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def write_profile_topography(path: Path) -> None:
    start_lat, start_lon = 61.34, -139.23
    end_lat, end_lon = 61.45, -139.06
    path.write_text(
        f"{N_CELLS}\n1\n{N_CELLS}\n0.0\n"
        + "".join(
            f"{start_lat + (end_lat - start_lat) * (index / (N_CELLS - 1)):.8f} "
            f"{start_lon + (end_lon - start_lon) * (index / (N_CELLS - 1)):.8f} "
            f"{1000.0 + 100.0 * math.sin(index * math.pi / 18.0):.4f} 0.0 0.0 "
            f"{100.0 + 100.0 * math.sin(index * math.pi / 18.0):.4f} 1 {index + 1}\n"
            for index in range(N_CELLS)
        ),
        encoding="utf-8",
    )


def write_config(root: Path, iterations: int, threads: int) -> Path:
    topography = root / "synthetic_profile_topography.txt"
    write_profile_topography(topography)
    data_directory = root / "synthetic_paths"
    results_directory = root / "inversion_results"
    config = root / "checkerboard_full_scale.dat"
    records = [
        f"{iterations} ! MCMC iterations",
        "100 ! save every N iterations",
        f"{threads} ! temperature chains",
        "1.15 ! temperature multiplier",
        f"{threads} ! OpenMP threads",
        "-179 ! Fortran random seed",
        "0.35 1.15 0.025 ! velocity lower/upper/proposal sigma (km/s)",
        "1 ! use supplied travel-time uncertainties",
        "0.0 0.5 0.01 ! unused error prior a",
        "0.0 0.5 0.01 ! unused error prior b",
        "0.0 0.5 0.01 ! unused error prior c",
        "0.0 4.0 1.5 ! node movement prior",
        "4 80 ! minimum and maximum parameter nodes",
        str(topography),
        "0.23 ! nominal profile grid spacing (km)",
        str(data_directory),
        f"{N_PATHS} ! synthetic station-pair paths",
        f"{len(PERIODS)} ! periods",
        "40 ! discard first 40 saved models",
        str(results_directory),
        " ".join(f"{period:.1f}" for period in PERIODS),
        f"{BLOCK_CELLS} {BLOCK_PERIODS} {CONTRAST} {BACKGROUND_VELOCITY} "
        f"{NOISE_FRACTION} {RANDOM_SEED} ! checkerboard controls",
        f"{DENSE_STATION_COUNT} {SPARSE_STATION_COUNT} {DENSE_END_FRACTION} "
        f"{SPARSE_START_FRACTION} ! dense/sparse station layout",
        f"{WAVELENGTH_QC} ! minimum path length in wavelengths",
    ]
    config.write_text("\n".join(records) + "\n", encoding="utf-8")
    return config


def load_model(path: Path, nfreq: int, ny: int):
    import numpy as np

    values = np.loadtxt(path, skiprows=1)
    if values.size != nfreq * ny * 2:
        raise ValueError(f"Expected {nfreq * ny * 2} mean/std values, got {values.size}.")
    values = values.reshape(nfreq, ny, 2)
    return values[:, :, 0], values[:, :, 1]


def make_figure(config, recovered, truth, distances_km, station_distances_km, elapsed_seconds: float) -> tuple[float, float]:
    import matplotlib.pyplot as plt
    import numpy as np

    rmse = float(np.sqrt(np.mean((recovered - truth) ** 2)))
    correlation = float(np.corrcoef(truth.ravel(), recovered.ravel())[0, 1])
    true_plot = truth[::-1, :]
    recovered_plot = recovered[::-1, :]
    difference = recovered_plot - true_plot
    period_axis = np.asarray(PERIODS[::-1])
    distance_axis = np.asarray(distances_km)

    figure, axes = plt.subplots(
        1,
        3,
        figsize=(15.2, 5.8),
        constrained_layout=True,
        sharey=True,
    )
    low = BACKGROUND_VELOCITY * (1.0 - CONTRAST)
    high = BACKGROUND_VELOCITY * (1.0 + CONTRAST)
    for ax, image in zip(
        axes[:2],
        (true_plot, recovered_plot),
    ):
        mesh = ax.pcolormesh(
            distance_axis,
            period_axis,
            image,
            shading="nearest",
            cmap="RdBu_r",
            vmin=low,
            vmax=high,
        )
        ax.set_xlabel("Distance along synthetic profile (km)")
        for station_distance in station_distances_km:
            ax.axvline(station_distance, color="black", alpha=0.14, linewidth=0.55, zorder=3)
        rug_y = float(period_axis.max()) + 0.18
        ax.scatter(
            station_distances_km,
            [rug_y] * len(station_distances_km),
            marker="v",
            s=22,
            color="black",
            clip_on=False,
            zorder=5,
        )
        ax.set_ylim(rug_y + 0.10, 0.0)
        ax.xaxis.set_label_position("top")
        ax.xaxis.tick_top()
        ax.tick_params(axis="x", labelbottom=False, bottom=False, labeltop=True, top=True)
        figure.colorbar(mesh, ax=ax, label="Group velocity (km/s)")

    difference_limit = max(float(np.max(np.abs(difference))), 0.02)
    mesh = axes[2].pcolormesh(
        distance_axis,
        period_axis,
        difference,
        shading="nearest",
        cmap="RdBu_r",
        vmin=-difference_limit,
        vmax=difference_limit,
    )
    axes[2].set_xlabel("Distance along synthetic profile (km)")
    for station_distance in station_distances_km:
        axes[2].axvline(station_distance, color="black", alpha=0.14, linewidth=0.55, zorder=3)
    rug_y = float(period_axis.max()) + 0.18
    axes[2].scatter(
        station_distances_km,
        [rug_y] * len(station_distances_km),
        marker="v",
        s=22,
        color="black",
        clip_on=False,
        zorder=5,
        label="stations",
    )
    axes[2].set_ylim(rug_y + 0.10, 0.0)
    axes[2].xaxis.set_label_position("top")
    axes[2].xaxis.tick_top()
    axes[2].tick_params(axis="x", labelbottom=False, bottom=False, labeltop=True, top=True)
    figure.supylabel("Period (s)")
    figure.colorbar(mesh, ax=axes[2], label="Velocity difference (km/s)")
    OUTPUT_FIGURE.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(OUTPUT_FIGURE, dpi=180)
    plt.close(figure)
    return rmse, correlation


def run(iterations: int, threads: int) -> dict:
    generator = _load_generator_module()
    started = time.monotonic()
    with tempfile.TemporaryDirectory(prefix="synthetic-checkerboard-full-") as temporary:
        root = Path(temporary)
        config_path = write_config(root, iterations, threads)
        config = generator.read_config(config_path)
        _, profile = generator.read_profile(config["topography"], config["grid_spacing_km"])
        generator.generate(config_path)

        build_environment = os.environ.copy()
        build_environment["OMP_NUM_THREADS"] = str(threads)
        subprocess.run(["make", "clean"], cwd=CODES, check=True, env=build_environment)
        subprocess.run(["make", "-j2"], cwd=CODES, check=True, env=build_environment)
        try:
            run_log_path = root / "full_scale_run.log"
            with run_log_path.open("w", encoding="utf-8") as run_log:
                subprocess.run(
                    [str(CODES / "trans_D_tomo_profile"), str(config_path)],
                    cwd=CODES,
                    check=True,
                    env=build_environment,
                    stdout=run_log,
                    stderr=subprocess.STDOUT,
                )
                subprocess.run(
                    [str(CODES / "grid_models"), str(config_path)],
                    cwd=CODES,
                    check=True,
                    env=build_environment,
                    stdout=run_log,
                    stderr=subprocess.STDOUT,
                )
            recovered, recovered_std = load_model(
                root / "inversion_results" / "grid_model.out", len(PERIODS), N_CELLS
            )
            import numpy as np

            truth = np.array(
                [
                    [generator.checkerboard_velocity(config, ifreq, cell) for cell in range(N_CELLS)]
                    for ifreq in range(len(PERIODS))
                ]
            )
            elapsed = time.monotonic() - started
            distances = [cell["center_km"] for cell in profile["cells"]]
            station_rows = [
                line.split()
                for line in (root / "inversion_results" / "checkerboard_stations.out").read_text().splitlines()
                if line and not line.startswith("#")
            ]
            station_distances = [float(row[1]) for row in station_rows]
            qc_records = [
                line.strip()
                for line in (root / "inversion_results" / "checkerboard_qc.txt").read_text().splitlines()
                if line.strip() and not line.startswith("#")
            ]
            qc_summary = {
                "wavelength_threshold": float(qc_records[0]),
                "accepted_observations": int(qc_records[1]),
                "rejected_observations": int(qc_records[2]),
            }
            rmse, correlation = make_figure(
                {"iterations": iterations}, recovered, truth, distances, station_distances, elapsed
            )
            summary = {
                "iterations": iterations,
                "temperature_chains": threads,
                "threads": threads,
                "paths": N_PATHS,
                "station_count": len(station_rows),
                "dense_station_count": DENSE_STATION_COUNT,
                "sparse_station_count": SPARSE_STATION_COUNT,
                "dense_region_end_fraction": DENSE_END_FRACTION,
                "sparse_region_start_fraction": SPARSE_START_FRACTION,
                "periods": PERIODS,
                "profile_cells": N_CELLS,
                "synthetic_profile_length_km": round(profile["edges"][-1], 3),
                "checkerboard_block_cells": BLOCK_CELLS,
                "checkerboard_block_periods": BLOCK_PERIODS,
                "fractional_contrast": CONTRAST,
                "background_velocity_km_s": BACKGROUND_VELOCITY,
                "travel_time_noise_fraction_1sigma": NOISE_FRACTION,
                "qc": qc_summary,
                "seed": RANDOM_SEED,
                "elapsed_seconds": round(elapsed, 2),
                "velocity_rmse_km_s": round(rmse, 6),
                "velocity_correlation": round(correlation, 6),
                "median_posterior_std_km_s": round(float(np.median(recovered_std)), 6),
                "figure": str(OUTPUT_FIGURE.relative_to(REPOSITORY)),
            }
        finally:
            subprocess.run(["make", "clean"], cwd=CODES, check=True, env=build_environment)

    print(f"Full-scale checkerboard completed in {summary['elapsed_seconds'] / 60:.1f} minutes.")
    print(f"Velocity RMSE: {summary['velocity_rmse_km_s']:.4f} km/s")
    print(f"True/recovered correlation: {summary['velocity_correlation']:.4f}")
    print(
        f"1-lambda QC: {summary['qc']['accepted_observations']} retained, "
        f"{summary['qc']['rejected_observations']} rejected observations."
    )
    print(f"Figure: {OUTPUT_FIGURE}")
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--iterations", type=int, default=20_000, help="MCMC iteration count (default: 20000)")
    parser.add_argument(
        "--threads",
        type=int,
        default=min(16, os.cpu_count() or 1),
        help="OpenMP threads and temperature chains to run concurrently (default: up to 16)",
    )
    args = parser.parse_args()
    if args.iterations < 1_000:
        parser.error("full-scale validation requires at least 1000 iterations")
    if args.threads < 1 or args.threads > 16:
        parser.error("threads must be between 1 and 16")
    try:
        run(args.iterations, args.threads)
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        print(f"Full-scale checkerboard failed: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
