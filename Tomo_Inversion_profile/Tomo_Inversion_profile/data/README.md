# Supplying a dataset

No dispersion measurements, path files, topography matrices, or inversion outputs are bundled. The inversion reads **processed path-integral files**, not raw dispersion curves. Prepare data for each profile and keep the files together as follows:

```text
data/
├── README.md
├── topography_matrix.txt       # provide locally; do not commit study data
└── path_measurements/
    ├── contents.txt             # ordered list of ray filenames
    ├── ray_001.txt              # provide locally
    └── ...
```

Set these three records in `codes/tomo_input.dat` (relative to the `codes/` working directory):

- Topography file: `../data/topography_matrix.txt`
- Path-data directory: `../data/path_measurements/`
- Path count: number of filenames in `contents.txt`

The `contents.txt` manifest has one filename per line, in the desired path order. Names are arbitrary; every listed file must exist. Do not put headers, comments, or blank lines in the manifest.

## Topography matrix

The text matrix starts with four records: total cell count, `nx`, `ny`, and the minimum elevation value. Each subsequent row contains:

```text
latitude longitude topography ice_thickness water_thickness earth_thickness ix iy
```

There must be exactly `nx * ny` cell rows, and `ix, iy` must identify each grid cell once. Keep the cell ordering and geographic coordinates consistent with the sensitivity rows in every ray file. A profile uses `nx = 1`; `ny` is the number of along-profile cells.

## One path file

The file format is positional and whitespace-delimited:

1. `lat1 lon1 lat2 lon2` — path endpoints.
2. `ngrid` — number of non-zero sensitivity cells (retained for compatibility).
3. `nx`.
4. `ny`.
5. `nfreq` — number of period records that follow.
6. Exactly `nfreq` rows of `period_s observed_travel_time_s travel_time_sigma_s`.
7. Exactly `nx * ny` sensitivity rows of `latitude longitude path_length_km azimuth_degrees`.

The travel-time observation is compared with the path integral of predicted slowness. The third value in each period row must be a positive uncertainty when error type `1` is set in the master config. To mark a period as absent after preprocessing/QC, use a negative travel-time value; the inversion skips such picks. The configured `nfreq` must agree with every path file. The ray sensitivity lengths should sum to the geometric path length, within numerical tolerance.

## Organizing raw dispersion picks before conversion

Keep original dispersion curves separately from the derived files above, for example under a local-only `data/raw_dispersion/` directory with one curve file per station pair. The text exports used by the original preprocessing had a header and then one whitespace-delimited row per pick in this order:

```text
station_id_1 station_id_2 period_s group_velocity_km_s producer_field_5 lon1 lat1 lon2 lat2
```

The former parser read columns 1–4 and 6–9; it did not define/use column 5. Preserve raw files unchanged and verify the exact columns/units from the software that produced your curves; this package does not read or convert raw curves. Make a separate preprocessing step that:

1. validates station-pair IDs and coordinates;
2. filters or interpolates picks onto the ordered period list in `tomo_input.dat`;
3. applies the desired QC (for example, rejecting paths shorter than one wavelength, `L < T * c_g`);
4. converts velocity to travel time using each path's segment lengths, and writes period rows plus grid-aligned sensitivity rows in the path-file schema above;
5. writes every derived filename to `contents.txt` and sets matching `npath`/`nfreq` values in the master config.

Raw curves, converted ray files, topography, and results should stay outside version control unless separately cleared for release. The synthetic generator in `generate_checkerboard.py` creates only simulated test inputs; it is not a converter for real dispersion measurements.
