# Two predicted stellar occultations by (5549) Bobstefanik

Prepared 26 December 2026 UTC. **No occultation in this note has been observed.** The star, the speed, the event date and the path matter separately. The signal to look for is an interruption of **the background star** by the large object, a return to normal, then a shorter interruption from a possible companion. The following forecasts assume two equal-density opaque spheres in the post-fit circular solution. The nominal ephemeris follows their barycentre.

[Calculate a station offline](Station.html) · [All 39 dark events](../../derived/occultation/examples.csv) · [Independent sky calculation](../../independent/skytrack/report.md) · [Delimited station forecasts](../../derived/occultation/station_summary.csv)

## 27 December 2026 · Ireland, southern Britain, northern France

The published [GaiaMoons event 121716](https://gaiamoons.imcce.fr/occ.php?p=121716) uses an earlier stellar solution. The star is **Gaia DR4 3894474175608117376**, G 10.86, catalogue ICRS position 184.156639°, +5.701826° at J2017.5. The nominal geocentric nearest passage is 06:30:18.31 UTC. **The tracks over Ireland and southern Britain pass about two minutes earlier.** Near Britain the combined JPL #65 and DR4 solution is roughly 1.69 km to the northeast in the shadow plane, about 2.23 km on the ground, and 0.36 s later than the old centre. The companion hypothesis shifts the smaller silhouette back toward the old line.

| Published MPC position | Primary mid-time UTC | Chord | Secondary mid-time UTC | Chord | Star / Sun |
|---|---|---:|---|---:|---:|
| J41 · Raheny | 06:28:01.108 | 0.370 s | 06:28:01.770 | 0.075 s | +42.1° / −18.2° |
| Y82 · Broad Chalke | 06:28:23.272 | 0.380 s | 06:28:23.935 | geometric miss | +44.2° / −15.0° |

These are reference coordinates from the [MPC observatory table](https://minorplanetcenter.net/iau/lists/ObsCodes.html). Coordinates may be rounded, stale or displaced from a recording site. The table implies no instrument access, planned observations or permission to visit. Enter the actual WGS84 position and ellipsoidal height. Millisecond output allows comparison between models and exposures. Absolute timing is less certain.

At J41 the second track is **only 0.20 km inside the limb** in the projected plane. A shift to the southwest by that amount can remove the geometric overlap. At Y82 it misses by just 0.23 km. With the sky path fixed, 26 of 27 model variants give two chords at J41 and one gives two at Y82. The relative delay at J41 runs from +0.595 to +0.727 s. Near J41 multiply an across-track sky-plane distance by 1.32 to get a ground distance. A positive shift moves the track toward a bearing of 42° there.

The formal projected combination of orbital and stellar uncertainties at Earth's centre is about 0.33 km (one standard deviation). A separate orbit determination using the Gaia CCD records agrees in the across direction to 0.02 km. Removing individual transits gives a jackknife sensitivity of 0.83 km across and 3.53 km along. The two solutions can share observations. Center-of-light offsets, the physical silhouettes, along-path timing, a wrong pole, or a different component assignment can swamp the nominal margins. See the [independent report](../../independent/skytrack/report.md) and the [earlier pre-ZTF relative prediction](2026-12-27.md). The earlier note is retained for chronology. For station timing use the updated calculation here.

## 17 May 2027 · Sumoto, Japan

In an expanded corridor search, **Gaia DR4 3793668235154015104**, G 14.77, catalogue ICRS 172.439126°, −1.864026° at J2017.5, has a particularly slow projected crossing. At MPC 361 the local speed is 5.28 km/s. All 27 reference model variations give two geometric chords when the line of sight and JPL trajectory are held fixed. The delay range is 0.92–1.21 s. The limb margin is only 0.33 km, smaller than the formal 0.51 km geocentric across-track uncertainty. Companion invisibility at one site alone would be inconclusive.

| Published MPC position | Primary mid-time UTC | Chord | Secondary mid-time UTC | Chord |
|---|---|---:|---|---:|
| 361 · Sumoto | 14:51:52.682 | 1.039 s | 14:51:53.707 | 0.279 s |
| D61 · Suntopia Marina | 14:51:53.207 | 1.142 s | 14:51:54.232 | geometric miss |

The star is near 23° altitude. The Moon is about 91% illuminated, 32° above the horizon and roughly 28° from the star. A faint target, extinction and background will make high cadence challenging. The reference 361 height reconstructed from rounded parallax constants is −14 m. Use a measured site position. Recalculate with updated astrometry closer to the date. This event is absent from the eight-entry local GaiaMoons snapshot for this object. No claim of prediction priority follows.

## What would be convincing

* Synchronized, uninterrupted high-speed measurements from **multiple independent sightlines** would give the strongest test. Include a baseline on each side, record even nulls, and save raw frames, exposure timing conventions, dead time, time provenance, position, comparison stars, sky and camera settings. Establish that the setup could see the predicted short dip before interpreting a non-detection.
* In Ireland a nominal 0.075 s second chord can span just a few frames. With 20 ms sampling and adequate throughput it could be resolved. A flat 450–750 nm photon weighting, finite, uniformly bright stellar disk and projected circular opaque disks give a deepest 20 ms exposure losing 89–90% of the **stellar** light at the J41 reference point. A 100 ms camera with no dead time gives about 38–79%, depending on sampling phase. These simulations omit flux from the asteroid, sky and blends, scintillation, detector noise and real bandpass. Durations alone do not predict observability.
* A genuine two-shadow record should match the signed sequence, separation and timing at each actual site. Compare a single irregular limb, a stellar pair, finite-source structure, scintillation, tracking, clouds, saturation, clock steps and dead time. Repeated translated copies of a single pattern would raise a double-star concern. Use multiple chords to test spatial separation. Overlapping chords do not necessarily yield two distinct dips. Absence of one chord without constraining the path is weak evidence.

## Search, coverage and checks

The [prespecified corridor](../../prereg/11-sky-crossmatch.md) covers 26 December 2026 through the end of 2027. 499 overlapping cones follow a 114.44° arc of [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) solution 65. The [Gaia archive](https://gea.esac.esa.int/archive/) returned 46,250 unique DR4 stars with G ≤ 15.5, 44,557 with proper motion. Among 325 geocentric close approaches inside the broad screen, 228 were within an Earth radius plus a 160 km guard band. The nominal center crosses Earth in 220 cases. Of those, eight lack proper motion. At least one point on 39 tracks has star altitude ≥20° and the Sun below −10°. Twenty-two sample at least one land pixel there, 19 with proper motion and RUWE ≤1.4, and 16 meet the stricter 25° / −18° land test. Two very late, daylight-only tracks use the last IERS corrections held fixed for less than one day. Two of the 39 dark tracks lack proper motion. A missing motion is treated as zero to make incompleteness explicit.

The [all-encounter table](../../derived/occultation/opportunities.csv) retains bright daylight crossings, formal uncertainties, geometry and model-dependent relative offsets. Earth crossings use the reference ellipsoid. Land flags use the 1 km GLOBE mask bundled with global-land-mask 1.0.0 at discrete path samples. First-to-last times can span water or unobservable intervals. Tiny islands can be missed. This is neither a census of reachable sites nor a calibrated probability of success.

All eight pre-existing [GaiaMoons](https://gaiamoons.imcce.fr/) entries were recovered by the wider search. Against 81 finer JPL times per event, the hourly interpolation differed by at most 6.9 m in space and 2.5 m in perpendicular closest approach. Test of 3,954 positions sampled on the nominal, primary and secondary lines gave a maximum cross discrepancy of 1.61 m, including the independent December solution. The JavaScript and Python solvers agreed on 1,296 station–model cases, including chord duration differences below one microsecond. These tests verify implementation. The physical uncertainty is much larger.

The [wave solver](../../scripts/occ_wave.py) applies the Fresnel integral to two disjoint projected pupils via Babinet's principle. It adds the complex scattered fields before squaring. A second polar integral on 72 off-axis and central test cases agreed to 0.000085 in field amplitude. Refined 67-wavelength and 96-source-point results at 0.25 ms spacing changed by ≤0.0015 in normalized flux at 20 ms in the four plotted station cases. Stellar diameters of 0.068 and 0.008 mas use the Gaia DR3 GSP-Phot radius and parallax of matched field stars, with FLAME values retained for comparison. See [the diffraction treatment and finite-exposure considerations](https://iopscience.iop.org/article/10.1088/1538-3873/aa971f) and [numerical convergence](../../derived/occultation/wave/convergence.csv).

[Complete station solver](../../scripts/occ_station.py) · [Prediction variants](../../derived/occultation/station_variants.csv) · [December conditional center lines](../../derived/occultation/conditional_121716.kml) · [May 17 track table](../../derived/occultation/corridor/path_018.csv.gz) · [Independent offline reproduction archive](../../independent/skytrack/Bobstefanik_20261227_skytrack.zip)
