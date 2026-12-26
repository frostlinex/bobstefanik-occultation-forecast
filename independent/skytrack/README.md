# Independent sky geometry for event 121716

Start with [the prediction and limitations](report.md). All calculations here are for 27 December 2026 and use fixed, archived inputs. The example is a synthetic point on the reference ellipsoid.

## Offline use

Python 3.12.11 was used with the four libraries in [requirements.txt](requirements.txt). With those installed, run the following from this directory. No remote service is contacted.

```sh
python -B station.py --lon=-2.908103829 --lat=51.586937509 --height-m=0
python -B validate.py
```

The example returns closest passage at 06:28:18.000 UTC with essentially zero impact, a star altitude of 43.743°, Sun altitude of −15.729° and a geometric central duration of 0.41437 s. Use `--dr dr3` to compare catalogues, or `--diameter-km` to change the assumed circular silhouette. The default is Gaia DR4 and 6.593 km.

* Longitudes are east-positive, latitudes geodetic north-positive, in decimal degrees. Height is metres above the WGS84 ellipsoid. An orthometric height needs a local geoid correction. Near Britain, a 100 m increase changes projected impact by about −65 m.
* `center_minus_site_cross_km` is positive when the ephemeris center lies northeast of the site in the sky plane. Multiply by `surface_km_per_plane_km` for the approximate perpendicular distance **on the ground near the track**. This factor varies with position.
* `shadow_velocity_EN_km_s` is the site-relative projected velocity in ICRF tangent axes. Its positive normal is (−vN, vE) divided by speed. The `positive_ground_normal_EN` components are in the local terrestrial tangent plane.
* A reported geometric overlap requires the star above the geometric horizon and a nonzero chord of the assumed disk. It ignores sky brightness, atmospheric refraction, obstructions, star size, diffraction, exposure, shape and any physical offset from the ephemeris center.

## Files and checks

| File | Purpose |
|---|---|
| [skytrack.csv](skytrack.csv) | 605 time samples on the center, projected tangent edges, solar and lunar circumstances, velocity and formal errors. Columns beginning with `page_` use the published map at that same label. Comparison offsets use the recalculated nearest pass at the published location. |
| [skytrack.geojson](skytrack.geojson) | WGS84 center, positive and negative circular tangencies, and page center. Line strings follow increasing time. Missing tangencies near the limb are omitted. Use the calculator for precise local values. |
| [verification.json](verification.json) | Six WGS84 points, their ECEF and GCRS vectors in km, signed normals, H1 checks at three times each, and 19 geocentric checks. |
| [uncertainty.json](uncertainty.json) and [twilight.json](twilight.json) | Star positions, covariance, map diagnostics, control-star statistics and solar crossings. |
| [orbit_check.json](orbit_check.json), [orbit_residuals.csv](orbit_residuals.csv) and [ccd_check.json](ccd_check.json) | Gaia-only propagation, heliocentric Gaia minus JPL residuals, and sensitivity to weighting and transits. |
| [coefficients.json](coefficients.json) and [validation](coefficients_validation.json) | Portable time polynomials for local implementations. The exact comparison routine is in [coefficients.py](coefficients.py). |
| [data](data/) | Frozen mission and ephemeris inputs, query records, kernels and source digests. |

The archive's [SHA-256 manifest](SHA256SUMS) covers the source, frozen inputs, report and outputs. Verify it before any regeneration with `shasum -a 256 -c SHA256SUMS` or `sha256sum -c SHA256SUMS`. Run `python -B rerun.py` in a working copy to repeat everything offline using one numerical thread. It replaces generated tables. Small floating-point differences across machines can alter file hashes.

The archival helpers are optional. [fetch.py](fetch.py) records how selected web inputs were retrieved and requires requests. [freeze_inputs.py](freeze_inputs.py) extracts inputs from the parent archive's original `raw/` tree. [trim_spk.py](trim_spk.py) uses spiceypy to subset full source kernels. The frozen inputs already include the needed extracts. These helpers are absent from the offline execution path.
