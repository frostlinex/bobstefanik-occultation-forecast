# (5549) Bobstefanik · 27 December 2026
## Independent occultation check for GaiaMoons event 121716

**The predicted geometry supports an Earth crossing.** The nominal center passes over Ireland around 06:27:53–06:28:02 UTC, then southern Britain and northern France. Near Ireland and Britain the new calculation puts it **about 2.23 km northeast** of the [published GaiaMoons line](https://gaiamoons.imcce.fr/occ.php?p=121716), about **0.36 s later** at the same location. Geocentric closest approach is 06:30:18.31 UTC. By then the Sun is about 1.5° above the horizon at the shadow center.

This is a prediction using inputs obtained on 26 December 2026. The line follows the JPL #65 ephemeris center against Gaia DR4 star 3894474175608117376. The displacement of any actual silhouette from that center is unknown.

### Nominal points and visibility

These are calculated positions on the WGS84 ellipsoid, height zero. Positive longitudes are east. All times are UTC. Rows sample the path, including open water.

| Time | Longitude | Latitude | Star altitude | Sun altitude | Moon altitude |
|---|---:|---:|---:|---:|---:|
| 06:27:53 | −7.84761° | 54.27328° | 41.3° | −19.4° | 38.0° |
| 06:27:58 | −6.81086° | 53.72811° | 41.8° | −18.6° | 37.8° |
| 06:28:13 | −3.85054° | 52.11654° | 43.3° | −16.5° | 37.0° |
| 06:28:18 | −2.90810° | 51.58694° | 43.7° | −15.7° | 36.7° |
| 06:28:23 | −1.98537° | 51.06095° | 44.2° | −15.0° | 36.4° |
| 06:28:38 | +0.67725° | 49.50355° | 45.4° | −12.8° | 35.5° |
| 06:28:48 | +2.37538° | 48.48138° | 46.1° | −11.4° | 34.7° |

The star has Gaia DR4 G = 10.86. The 85% illuminated Moon is roughly 42° away. The moving center meets Sun altitudes of −18°, −12°, −6° and 0° at 06:28:02, 06:28:44, 06:29:26 and 06:30:08 respectively. These are geometric solar-center altitudes. Cloud, terrain, local sky brightness and instrument performance are unassessed.

A **6.593 km circular silhouette**, the map's size assumption, projects to about **8.69 km across the ground** in Britain. The central duration is about **0.414 s** at a site-relative projected speed of 15.91 km/s. A grazing chord is shorter. A 50 ms exposure spans 0.80 km of the projected path. The [Fresnel scale](https://iopscience.iop.org/article/10.3847/2041-8213/ab74d9) at 550 nm is 0.29 km, crossed in 18 ms. The calculator reports geometric contacts only.

### Why the center moves

At the [published map](https://gaiamoons.imcce.fr/occ.php?p=121716) point for 06:28:18 UTC, longitude −2.856032° and latitude 51.530351°, the recalculated center lies 1.694 km to the northeast in the sky plane. The local projection multiplies that distance by 1.318. With DR3 retained the residual is 0.543 km. Changing the star to DR4 adds 1.150 km.

* The site's high-precision stellar position **already includes annual parallax**. Omitting parallax from a fresh DR4 calculation would move the shadow by 1.51 km across and 12.88 km along the track.
* DR4 shifts the propagated star by +0.124 mas east and −0.951 mas north relative to DR3. Among 215 nearby control stars of similar brightness the median shift is −0.042 and −0.971 mas. The target's change is consistent with a local catalogue difference.
* The map constants agree with apparent angular separation times range about 0.295 s after the displayed second. Multiplying the apparent angle by geometric range changes the transverse scale by about 0.415 km here. The calculation instead solves the equality of directions separately at each ground point, including its light travel time.

### Reliability

At the 06:28:18 test point, formal JPL and Gaia errors give **0.32 km across the sky plane**, about **0.42 km on the ground**, and **0.083 s** in time at one standard deviation. The 19 geocentric and 18 topocentric [Horizons](https://ssd.jpl.nasa.gov/horizons/manual.html) checks agree within 0.0018 mas per coordinate. This tests the geometry with the same orbit.

A separate [Gaia DR4 orbital](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4sso/sec_cu4sso_processingsteps/ssec_cu4sso_orbits.html) calculation differs from JPL by about +0.02 km across and −0.82 km along the projected path. Yet deleting one Gaia transit at a time gives a jackknife sensitivity of **0.83 km across and 3.53 km along**, much larger than the Gaia-only formal uncertainty. The two orbit solutions may share observations. Systematic model errors, the relation between measured and physical centers, and the actual limb shape remain open. No calibrated probability of a hit follows from the formal ellipse.

[Track CSV](skytrack.csv) · [GeoJSON](skytrack.geojson) · [Offline calculator and conventions](README.md) · [Numerical method](METHOD.md) · [Station checks](verification.json)
