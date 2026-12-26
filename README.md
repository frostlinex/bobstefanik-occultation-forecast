# Pre-Event Occultation Forecasts for Candidate Binary Asteroid (5549) Bobstefanik

Timestamped pre-event observing forecast, offline station calculator, and independent Gaia DR4 sky-track verification for the **27 December 2026** stellar occultation by **(5549) Bobstefanik** (Gaia DR4 star `3894474175608117376`, `G = 10.86`), together with 2027 corridor forecasts led by **17 May 2027** (Sumoto, Japan).

**No occultation in this repository has been observed.** This archive is released prior to the 27 December 2026 `06:28 UTC` crossing strictly as a falsifiable pre-event geometric prediction.

## Prior work and what this archive adds

- **Already published (credit to prior authors):** [GaiaMoons (IMCCE)](https://gaiamoons.imcce.fr/occ.php?p=121716) and Liberato et al. (2026) already flagged `(5549) Bobstefanik` as a low-confidence suspected astrometric binary (`Priority 2`, single Gaia window, `SNR = 1.6`, wobble period `27.48 ± 0.79 h`) and published the primary occultation prediction (**event 121716**) using Gaia DR3 star coordinates, with no companion sky-plane position (`radius2 = 0`) and only unphased separation/size intervals.
- **What is new here:**
  1. **Updated Gaia DR4 + JPL #65 primary ground track:** Replaces the DR3 star coordinates with Gaia DR4 and solves topocentric light-time geometry directly. Near Ireland and Britain, this shifts the nominal ephemeris center roughly **2.23 km northeast on the ground** (`1.69 km` in the sky plane) and **0.36 s later** than the published DR3 centerline.
  2. **Signed, phased secondary-chord prediction:** Based on a photometric circular-orbit fit for the candidate companion (`a ≈ 15.22 km`, equal-density spheres of diameters `6.27 km` and `2.05 km`), the secondary lies `−10.14 km` east and `+4.01 km` north of the primary at closest approach (`7.19 mas` at `PA 291.6°`, `−1.56 km` cross-track). For a station intersecting both disks, this predicts a short secondary disappearance **after** the primary midpoint (`+0.595 to +0.727 s` across model variants), shifted southwest back toward the older DR3 line.
  3. **2027 corridor scan:** An independent Gaia DR4 (`G ≤ 15.5`) scan of the JPL #65 trajectory through the end of 2027 recovers all eight pre-existing GaiaMoons events and flags 39 dark tracks (22 crossing land), including a slow `5.28 km/s` crossing on **17 May 2027** near Sumoto, Japan (`Gaia DR4 3793668235154015104`, `G = 14.77`).

## Key numbers for 27 December 2026 (`~06:28 UTC`)

| Reference MPC site | Primary mid-time (UTC) | Primary chord | Secondary mid-time (UTC) | Secondary chord | Star / Sun alt |
|---|---|---:|---|---:|---:|
| `J41` · Raheny (Dublin) | `06:28:01.108` | `0.370 s` | `06:28:01.770` | `0.075 s` | `+42.1° / −18.2°` |
| `Y82` · Broad Chalke (UK) | `06:28:23.272` | `0.380 s` | `06:28:23.935` | geometric miss (`0.23 km`) | `+44.2° / −15.0°` |

- At `J41`, `26/27` model variants yield two chords, with relative delay `+0.595` to `+0.727 s`. A `20 ms` exposure drops `~89–90%` of stellar flux under the Fresnel + finite-star simulation (`0.068 mas` stellar disk); a `100 ms` exposure dilutes the dip to `~38–79%` depending on sampling phase.
- **Honest uncertainties:** At `J41`, the secondary chord lies only `0.20 km` inside the nominal limb, smaller than the formal geocentric `1σ` across-track uncertainty (`0.33 km`) and the Gaia-only transit jackknife (`0.83 km` across-track). Non-spherical shape, center-of-light offsets, component-label reversal, or an alternative orbital alias can move or eliminate the secondary chord at any single site.

## Key numbers for 17 May 2027 (`~14:52 UTC`)

| Reference MPC site | Primary mid-time (UTC) | Primary chord | Secondary mid-time (UTC) | Secondary chord |
|---|---|---:|---|---:|
| `361` · Sumoto (Japan) | `14:51:52.682` | `1.039 s` | `14:51:53.707` | `0.279 s` |
| `D61` · Suntopia Marina | `14:51:53.207` | `1.142 s` | `14:51:54.232` | geometric miss |

All `27/27` reference model variants give two geometric chords at `361` (delay `0.92–1.21 s`), though the `0.33 km` limb margin is smaller than the `0.51 km` formal across-track uncertainty and the `91%`-illuminated Moon sits `~28°` away.

## Repository contents

- [`reports/occultation/Observing-note.md`](reports/occultation/Observing-note.md) — Main observing note for 27 December 2026 and 17 May 2027, including diffraction, exposure, and uncertainty analysis.
- [`reports/occultation/Station.html`](reports/occultation/Station.html) — Self-contained offline HTML/JS calculator: enter any WGS84 latitude, longitude, and ellipsoidal height to compute local primary/secondary times and chords.
- [`reports/occultation/2026-12-27.md`](reports/occultation/2026-12-27.md) — Earlier pre-ZTF chronological relative-vector note (retained verbatim for provenance; use `Observing-note.md` and `Station.html` for station timing).
- [`independent/skytrack/report.md`](independent/skytrack/report.md) — Independent from-scratch Gaia DR4 + JPL #65 sky-track verification, with full offline code, frozen inputs, `SHA256SUMS`, and [`Bobstefanik_20261227_skytrack.zip`](independent/skytrack/Bobstefanik_20261227_skytrack.zip) (`.sha256` included).
- [`derived/occultation/conditional_121716.kml`](derived/occultation/conditional_121716.kml) — Conditional primary and secondary ground lines for 27 December 2026 (Google Earth / GIS).
- [`derived/occultation/station_summary.csv`](derived/occultation/station_summary.csv), [`station_variants.csv`](derived/occultation/station_variants.csv), [`examples.csv`](derived/occultation/examples.csv), [`opportunities.csv`](derived/occultation/opportunities.csv), [`corridor/path_018.csv.gz`](derived/occultation/corridor/path_018.csv.gz), [`wave/convergence.csv`](derived/occultation/wave/convergence.csv) — Station tables, model variants, 2027 dark tracks, and Fresnel convergence data.
- [`scripts/occ_station.py`](scripts/occ_station.py), [`scripts/occ_wave.py`](scripts/occ_wave.py), [`prereg/11-sky-crossmatch.md`](prereg/11-sky-crossmatch.md) — Station solver, Babinet/Fresnel wave diffraction solver, and preregistered corridor scan note.

## Offline verification

To verify the independent sky-track package offline:

```sh
cd independent/skytrack
shasum -a 256 -c Bobstefanik_20261227_skytrack.zip.sha256
shasum -a 256 -c SHA256SUMS
python -B station.py --lon=-2.908103829 --lat=51.586937509 --height-m=0
python -B validate.py
```

## License

MIT License — see [`LICENSE`](LICENSE).
