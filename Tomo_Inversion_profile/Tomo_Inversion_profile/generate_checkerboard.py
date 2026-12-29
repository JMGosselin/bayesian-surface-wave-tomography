#!/usr/bin/env python3
# Generate synthetic checkerboard profile-ray data for the tomography workflow.
# Reference: https://doi.org/10.26443/seismica.v5i2.3245

from __future__ import annotations

import math
import random
import sys
from pathlib import Path


EARTH_RADIUS_KM = 6371.0088


def _records(config_path: Path) -> list[str]:
    records = []
    for line_number, raw_line in enumerate(config_path.read_text().splitlines(), 1):
        line = raw_line.split("!", 1)[0].strip()
        if line:
            records.append(line)
    if len(records) < 22:
        raise ValueError(
            f"{config_path} needs the standard 20 input records, a period list, "
            "and checkerboard settings."
        )
    return records


def read_config(config_path: Path) -> dict:
    records = _records(config_path)
    npath = int(records[16].split()[0])
    nfreq = int(records[17].split()[0])
    config = {
        "npath": npath,
        "nfreq": nfreq,
        "error_type": int(records[7].split()[0]),
        "topography": Path(records[13]),
        "grid_spacing_km": float(records[14].split()[0]),
        "data_directory": Path(records[15]),
        "results_directory": Path(records[19]),
        "periods": [float(value) for value in records[20].split()],
    }
    checkerboard = records[21].split()
    if len(checkerboard) != 6:
        raise ValueError(
            "Checkerboard settings must be: block_cells block_periods "
            "fractional_contrast background_velocity_km_s noise_fraction seed."
        )
    config.update(
        block_cells=int(checkerboard[0]),
        block_periods=int(checkerboard[1]),
        contrast=float(checkerboard[2]),
        background_velocity=float(checkerboard[3]),
        noise_fraction=float(checkerboard[4]),
        seed=int(checkerboard[5]),
    )
    default_station_count = math.ceil(math.sqrt(2 * npath)) + 2
    default_dense_count = max(2, math.ceil(default_station_count * 0.7))
    default_sparse_count = max(2, default_station_count - default_dense_count)
    station_settings = (
        records[22].split()
        if len(records) > 22
        else [str(default_dense_count), str(default_sparse_count), "0.48", "0.58"]
    )
    if len(station_settings) != 4:
        raise ValueError("Station settings must be: dense_count sparse_count dense_end sparse_start.")
    config.update(
        dense_station_count=int(station_settings[0]),
        sparse_station_count=int(station_settings[1]),
        dense_end_fraction=float(station_settings[2]),
        sparse_start_fraction=float(station_settings[3]),
        wavelength_qc=float(records[23].split()[0]) if len(records) > 23 else 1.0,
    )
    if npath < 1 or nfreq < 1:
        raise ValueError("The configured path and frequency counts must be positive.")
    if config["error_type"] != 1:
        raise ValueError("Synthetic checkerboard configs must set error type to 1 (use supplied errors).")
    if len(config["periods"]) != nfreq:
        raise ValueError(
            f"The config specifies {nfreq} frequencies but lists "
            f"{len(config['periods'])} periods."
        )
    if config["block_cells"] < 1 or config["block_periods"] < 1:
        raise ValueError("Checkerboard block sizes must be positive integers.")
    if config["background_velocity"] <= 0 or not 0 <= config["contrast"] < 1:
        raise ValueError("Velocity must be positive and contrast must be in [0, 1).")
    if config["noise_fraction"] < 0:
        raise ValueError("The noise fraction cannot be negative.")
    if config["dense_station_count"] < 2 or config["sparse_station_count"] < 2:
        raise ValueError("At least two stations are required in each spacing region.")
    if not 0 < config["dense_end_fraction"] < config["sparse_start_fraction"] < 1:
        raise ValueError("Station region fractions must satisfy 0 < dense_end < sparse_start < 1.")
    if config["wavelength_qc"] <= 0:
        raise ValueError("The wavelength QC threshold must be positive.")
    return config


def read_profile(path: Path, grid_spacing_km: float) -> tuple[int, list[dict]]:
    lines = [line.split() for line in path.read_text().splitlines() if line.strip()]
    if len(lines) < 4:
        raise ValueError(f"Topography grid {path} is missing its header.")
    cell_count, nx, ny = (int(lines[index][0]) for index in range(3))
    if nx != 1:
        raise ValueError(
            f"Checkerboard path generation currently expects a 1-D profile grid; got nx={nx}."
        )
    if cell_count != nx * ny or len(lines) != 4 + cell_count:
        raise ValueError(
            f"Topography grid {path} declares {cell_count} cells ({nx} x {ny}) "
            f"but contains {max(0, len(lines) - 4)} cell rows."
        )
    cells = []
    for row_number, fields in enumerate(lines[4:], 1):
        if len(fields) < 8:
            raise ValueError(f"Malformed topography cell row {row_number} in {path}.")
        cells.append(
            {
                "lat": float(fields[0]),
                "lon": float(fields[1]),
                "i": int(float(fields[6])),
                "j": int(float(fields[7])),
            }
        )
    cells.sort(key=lambda cell: (cell["i"], cell["j"]))
    expected_j = list(range(1, ny + 1))
    if [cell["j"] for cell in cells] != expected_j:
        raise ValueError("The topography profile rows must cover j=1..ny exactly once.")
    gaps = [_distance_km(a, b) for a, b in zip(cells, cells[1:])]
    gaps = [gap if gap > 1e-8 else grid_spacing_km for gap in gaps]
    if not gaps:
        gaps = [grid_spacing_km]
    centers = [0.0]
    for gap in gaps:
        centers.append(centers[-1] + gap)
    edges = [centers[0] - gaps[0] / 2]
    edges.extend((centers[i - 1] + centers[i]) / 2 for i in range(1, ny))
    edges.append(centers[-1] + gaps[-1] / 2)
    offset = edges[0]
    edges = [edge - offset for edge in edges]
    centers = [center - offset for center in centers]
    profile_cells = [{**cell, "center_km": centers[index]} for index, cell in enumerate(cells)]
    return ny, {"cells": profile_cells, "edges": edges}


def _distance_km(a: dict, b: dict) -> float:
    lat1, lat2 = math.radians(a["lat"]), math.radians(b["lat"])
    dlat = lat2 - lat1
    dlon = math.radians(b["lon"] - a["lon"])
    haversine = math.sin(dlat / 2) ** 2 + math.cos(lat1) * math.cos(lat2) * math.sin(dlon / 2) ** 2
    return 2 * EARTH_RADIUS_KM * math.asin(min(1.0, math.sqrt(haversine)))


def _coordinate_at(distance_km: float, cells: list[dict]) -> tuple[float, float]:
    if distance_km <= cells[0]["center_km"]:
        return cells[0]["lat"], cells[0]["lon"]
    if distance_km >= cells[-1]["center_km"]:
        return cells[-1]["lat"], cells[-1]["lon"]
    for left, right in zip(cells, cells[1:]):
        if left["center_km"] <= distance_km <= right["center_km"]:
            span = right["center_km"] - left["center_km"]
            ratio = (distance_km - left["center_km"]) / span if span else 0.0
            return (
                left["lat"] + ratio * (right["lat"] - left["lat"]),
                left["lon"] + ratio * (right["lon"] - left["lon"]),
            )
    return cells[-1]["lat"], cells[-1]["lon"]


def checkerboard_velocity(config: dict, frequency_index: int, cell_index: int) -> float:
    parity = frequency_index // config["block_periods"] + cell_index // config["block_cells"]
    sign = 1.0 if parity % 2 == 0 else -1.0
    return config["background_velocity"] * (1.0 + sign * config["contrast"])


def generate(config_path: Path) -> tuple[int, int]:
    config = read_config(config_path)
    ny, profile = read_profile(config["topography"], config["grid_spacing_km"])
    cells = profile["cells"]
    edges = profile["edges"]
    profile_length = edges[-1]
    if profile_length <= 0:
        raise ValueError("The profile grid has no positive along-profile length.")

    data_dir = config["data_directory"]
    results_dir = config["results_directory"]
    data_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)
    rng = random.Random(config["seed"])

    dense = [
        0.03 + (config["dense_end_fraction"] - 0.03) * index / (config["dense_station_count"] - 1)
        for index in range(config["dense_station_count"])
    ]
    sparse = [
        config["sparse_start_fraction"]
        + (0.97 - config["sparse_start_fraction"]) * index / (config["sparse_station_count"] - 1)
        for index in range(config["sparse_station_count"])
    ]
    station_fractions = dense + sparse
    station_count = len(station_fractions)
    station_pairs = [
        (station_fractions[left], station_fractions[right])
        for left in range(station_count)
        for right in range(left + 1, station_count)
    ]
    if config["npath"] > len(station_pairs):
        raise ValueError(
            f"Configured {config['npath']} paths but only {len(station_pairs)} unique station pairs exist."
        )
    ray_pairs = rng.sample(station_pairs, config["npath"])

    station_path = results_dir / "checkerboard_stations.out"
    with station_path.open("w", encoding="utf-8") as stations:
        stations.write("# station_index distance_km profile_fraction latitude longitude\n")
        for station_index, fraction in enumerate(station_fractions, 1):
            lat, lon = _coordinate_at(edges[0] + fraction * profile_length, cells)
            stations.write(
                f"{station_index} {fraction * profile_length:.8f} {fraction:.8f} {lat:.8f} {lon:.8f}\n"
            )

    truth_path = results_dir / "checkerboard_truth.out"
    with truth_path.open("w", encoding="utf-8") as truth:
        truth.write("# period_s cell_index velocity_km_s\n")
        for ifreq, period in enumerate(config["periods"]):
            for cell_index in range(ny):
                velocity = checkerboard_velocity(config, ifreq, cell_index)
                truth.write(f"{period:.6f} {cell_index + 1:d} {velocity:.8f}\n")

    manifest = []
    accepted_observations = 0
    rejected_observations = 0
    for path_index in range(config["npath"]):
        start_fraction, end_fraction = ray_pairs[path_index]
        ray_start = edges[0] + start_fraction * profile_length
        ray_end = min(edges[-1], edges[0] + end_fraction * profile_length)
        if ray_end - ray_start <= 0:
            raise ValueError(f"Generated path {path_index + 1} has zero length.")
        ray_length = ray_end - ray_start

        weights = [max(0.0, min(ray_end, edges[j + 1]) - max(ray_start, edges[j])) for j in range(ny)]
        start_lat, start_lon = _coordinate_at(ray_start, cells)
        end_lat, end_lon = _coordinate_at(ray_end, cells)
        filename = f"path_{path_index + 1:04d}.txt"
        manifest.append(filename)
        path_file = data_dir / filename
        with path_file.open("w", encoding="utf-8") as output:
            output.write(f"{start_lat:.8f} {start_lon:.8f} {end_lat:.8f} {end_lon:.8f}\n")
            output.write(f"{sum(weight > 0 for weight in weights):d}\n")
            output.write("1\n")
            output.write(f"{ny:d}\n")
            output.write(f"{config['nfreq']:d}\n")
            for ifreq, period in enumerate(config["periods"]):
                travel_time = sum(
                    weight / checkerboard_velocity(config, ifreq, cell_index)
                    for cell_index, weight in enumerate(weights)
                )
                travel_time_sigma = max(1e-6, config["noise_fraction"] * travel_time)
                noisy_travel_time = travel_time + rng.gauss(0.0, travel_time_sigma)
                effective_group_velocity = ray_length / travel_time
                wavelength = period * effective_group_velocity
                if ray_length < config["wavelength_qc"] * wavelength:
                    output.write(f"{period:.6f} -1.0 {travel_time_sigma:.8f}\n")
                    rejected_observations += 1
                else:
                    output.write(f"{period:.6f} {noisy_travel_time:.8f} {travel_time_sigma:.8f}\n")
                    accepted_observations += 1
            for cell, weight in zip(cells, weights):
                output.write(f"{cell['lat']:.8f} {cell['lon']:.8f} {weight:.10f} 0.0\n")

    (data_dir / "contents.txt").write_text("".join(f"{name}\n" for name in manifest), encoding="utf-8")
    qc_path = results_dir / "checkerboard_qc.txt"
    qc_path.write_text(
        "# wavelength threshold (lambda)\n"
        f"{config['wavelength_qc']:.3f}\n"
        f"# accepted observations\n{accepted_observations}\n"
        f"# rejected observations\n{rejected_observations}\n",
        encoding="utf-8",
    )
    print(f"Generated {len(manifest)} paths x {config['nfreq']} periods in {data_dir}")
    print(
        f"1-lambda QC retained {accepted_observations} and rejected "
        f"{rejected_observations} of {accepted_observations + rejected_observations} observations."
    )
    print(f"Checkerboard truth written to {truth_path}")
    return len(manifest), config["nfreq"]


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    if len(args) != 1 or args[0] in {"-h", "--help"}:
        print(f"Usage: {Path(sys.argv[0]).name} MASTER_CONFIG")
        return 0 if args and args[0] in {"-h", "--help"} else 2
    try:
        generate(Path(args[0]))
    except (OSError, ValueError, IndexError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
