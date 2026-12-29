#!/usr/bin/env python3
# Run a small synthetic checkerboard inversion from generation through postprocessing.
# Reference: https://doi.org/10.26443/seismica.v5i2.3245

from __future__ import annotations

import math
import subprocess
import tempfile
from pathlib import Path


REPOSITORY = Path(__file__).resolve().parents[1]
PROJECT = REPOSITORY / "Tomo_Inversion_profile" / "Tomo_Inversion_profile"
CODES = PROJECT / "codes"
GENERATOR = PROJECT / "generate_checkerboard.py"


def write_fixture(root: Path) -> Path:
    ny = 12
    topo = root / "topography_profile.txt"
    with topo.open("w", encoding="utf-8") as output:
        output.write(f"{ny}\n1\n{ny}\n0.0\n")
        for j in range(1, ny + 1):
            latitude = 61.30 + (j - 1) * 0.001
            output.write(f"{latitude:.8f} -139.10000000 0.0 0.0 0.0 0.0 1 {j}\n")

    periods = [1.0, 0.9, 0.8, 0.7, 0.6, 0.5]
    data_dir = root / "paths"
    results_dir = root / "results"
    config = root / "smoke_input.dat"
    config.write_text(
        "\n".join(
            [
                "16 ! iterations",
                "1 ! save interval",
                "4 ! temperatures",
                "1.05 ! temperature factor",
                "1 ! OpenMP threads",
                "-17 ! seed",
                "0.3 1.2 0.02 ! velocity prior",
                "1 ! use supplied travel-time uncertainties",
                "0.02 0.05 0.01",
                "0.02 0.05 0.01",
                "0.02 0.05 0.01",
                "0.0 3.0 1.0 ! node movement",
                "4 8 ! min/max nodes",
                str(topo),
                "0.1 ! grid spacing km",
                str(data_dir),
                "24 ! paths",
                f"{len(periods)} ! periods",
                "0 ! burn-in",
                str(results_dir),
                " ".join(str(period) for period in periods),
                "3 2 0.12 0.75 0.02 12345 ! checkerboard controls",
                "11 4 0.48 0.58 ! dense/sparse station layout",
                "1.0 ! wavelength QC threshold",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    return config


def main() -> int:
    with tempfile.TemporaryDirectory(prefix="tomo-checkerboard-") as temporary:
        config = write_fixture(Path(temporary))
        subprocess.run(["python3", str(GENERATOR), str(config)], check=True)

        data_dir = config.parent / "paths"
        generated_names = (data_dir / "contents.txt").read_text(encoding="utf-8").splitlines()
        assert len(generated_names) == 24
        manifest = []
        for index, generated_name in enumerate(generated_names, 1):
            custom_name = f"ray_{index:04d}.dat"
            (data_dir / generated_name).rename(data_dir / custom_name)
            manifest.append(custom_name)
        (data_dir / "contents.txt").write_text("\n".join(manifest) + "\n", encoding="utf-8")
        assert manifest[0] == "ray_0001.dat" and manifest[-1] == "ray_0024.dat"

        checkerboard = (config.parent / "results" / "checkerboard_truth.out").read_text().splitlines()[1:]
        truth = {}
        for line in checkerboard:
            period, cell, velocity = line.split()
            truth[(float(period), int(cell))] = float(velocity)
        saw_noise = False
        saw_qc_rejection = False
        accepted_by_period = {}
        for filename in manifest:
            path_lines = (data_dir / filename).read_text(encoding="utf-8").splitlines()
            ny = int(path_lines[3])
            nfreq = int(path_lines[4])
            rows = [line.split() for line in path_lines[5 : 5 + nfreq]]
            weights = [float(line.split()[2]) for line in path_lines[5 + nfreq : 5 + nfreq + ny]]
            for period_text, travel_time_text, sigma_text in rows:
                period = float(period_text)
                if float(travel_time_text) < 0:
                    saw_qc_rejection = True
                    continue
                expected = sum(weight / truth[(period, cell + 1)] for cell, weight in enumerate(weights))
                sigma = float(sigma_text)
                assert sigma > 0
                residual = float(travel_time_text) - expected
                assert abs(residual) < 6 * sigma
                saw_noise |= abs(residual) > 1e-8
                accepted_by_period[period] = accepted_by_period.get(period, 0) + 1
        assert saw_noise
        assert saw_qc_rejection
        assert len(accepted_by_period) == nfreq

        subprocess.run(["make", "clean"], cwd=CODES, check=True)
        subprocess.run(["make", "-j2"], cwd=CODES, check=True)
        subprocess.run([str(CODES / "trans_D_tomo_profile"), str(config)], cwd=CODES, check=True)
        subprocess.run([str(CODES / "grid_models"), str(config)], cwd=CODES, check=True)

        results = config.parent / "results"
        for output_name in ("misfit.out", "model.out", "grid_model.out"):
            output_file = results / output_name
            assert output_file.exists() and output_file.stat().st_size > 0, output_file

        subprocess.run(["make", "clean"], cwd=CODES, check=True)
    print("Checkerboard generation, inversion, and postprocessing smoke test passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
