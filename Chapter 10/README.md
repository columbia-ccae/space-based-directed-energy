# Chapter 10: Orbit Selection and Launch Architectures

Mission analyses for power beaming with MATLAB's satellite-scenario tools (access, links, constellations, eclipses) and Earth–space propagation losses after ITU-R P.618.

```matlab
cd('Chapter 10/Matlab')
earth_space_losses_vs_elevation
```

All scripts need the Satellite Communications Toolbox (R2021a or later); the satellite scenarios also need the Aerospace Toolbox. The eclipse analyses (the two space-to-Earth scripts and the space-to-space script) need R2023b, the cislunar script R2024a; before R2026b, its Moon ephemeris also needs data installed once with `aeroDataPackage`. The 3-D scenario viewer opens only in a desktop session; without it, the scripts still produce all results.

The propagation scripts need the ITU-R maps of rain, cloud and water vapour, which MathWorks distributes and which are not part of this repository. `get_itu_maps()`, called by each script, downloads the right set for your release once (P.618-14, about 350 MB, from R2026a; otherwise P.618-13, about 70 MB) into `<userpath>/ITU-R_maps` and adds it to the path.

## Earth–space propagation

| Script | What it computes | Main result |
|---|---|---|
| `earth_space_losses_vs_exceedance.m` | Total loss vs the percentage of the year it is exceeded, at 2.45, 5.8 and 10 GHz and 30° elevation, for Columbia University and a site in South Sudan | 10 GHz at 99.9 % availability: 2.0 dB (Columbia), 4.1 dB (South Sudan), almost all rain |
| `earth_space_losses_vs_elevation.m` | Gas, cloud, rain and scintillation losses vs elevation, 30 GHz, South Sudan | 30.9 dB at 5°, 7.7 dB at zenith |
| `earth_space_losses_two_sites.m` | Total loss vs elevation at 2.45, 5.8 and 10 GHz for both sites (the book's Figure 16) | At 5°: 1.2 / 1.9 / 3.6 dB (Columbia), 1.8 / 3.0 / 5.8 dB (South Sudan) |
| `earth_space_gas_attenuation_vs_frequency.m` | Gas attenuation from 2 to 55 GHz at 5° elevation (the book's Figure 15) | 0.37 / 0.48 / 0.76 dB at 2.45 / 5.8 / 10 GHz; 17.6 dB at the 22 GHz water line; 313 dB at 55 GHz |
| `earth_space_losses_single_point.m` | All loss components for one case: 55 GHz, 5°, exceeded 0.001 % of the year | About 630 dB, half gas (the 60 GHz oxygen band), half tropical rain |
| `p618_losses.m` | Helper: P.618 components and total at one site | — |

P.618 combines the components as Ag + √((Ar + Ac)² + As²), each at its own percentage, which is why they do not simply add up. The site parameters, such as the South Sudan rain rate of 62 mm/h, come from the ITU-R maps. Releases before R2026a use the older maps and give somewhat different values (about 700 dB in the 55 GHz case).

## Satellite scenarios

| Script | Scenario | Main result |
|---|---|---|
| `space_to_space_power_beaming.m` | Satellite at 11,000 km beaming to one at 1,000 km, both at 55° (the book's Figure 12), with the eclipses of the receiver | Windows 7.6 h a day (31.5 %, as in the book); 1–2 µW received |
| `space_to_earth_beaming_simplified.m` | Two satellites (2,000 and 10,000 km) with nadir-pointing antennas over Columbia University | Either satellite in view 14.5 % of the day; sunlit satellite over a dark site 5.4 % |
| `space_to_earth_beaming_latency_tot.m` | The same with time on top for 0°, 10° and 30° minimum elevation, eclipses, latency and Doppler per pass | Satellite 2 at 0°: 28.3 % of the day; latency 7–41 ms |
| `time_on_top_vs_altitude.m` | Time on top over Columbia University for altitudes of 1000–36,000 km over a year (the book's Figure 9) | 28.4 / 35.2 / 42.1 % at 10,000 / 20,000 / 36,000 km |
| `sbs_constellation_space_to_earth.m` | 24 satellites in 3 planes at 20,000 km over 30 days, seen from three sites | 8.5–9.5 satellites in view on average; takes a few minutes |
| `sbs_two_satellites_two_ground_stations.m` | Two satellites at 10,000 km relaying to Columbia University and Kirtland AFB (the book's Figure 13) | Whole chain in view 6.5 % of the day (62.8 % at GEO altitude) |
| `cislunar_trajectory_analysis.m` | A satellite at GEO altitude (55°) beaming to the near side of the Moon and to a probe on a free-return trajectory | Moon in view 98.8 % of the time; 2.6–4.9×10⁻⁹ mW/cm² at 95 GHz |

With 3 m dishes at 10 GHz, only about 10⁻¹⁰ of the 12 kW crosses 10,000 km; useful power needs much larger apertures, such as the rectenna of Chapter 9. In the space-to-space script the beaming windows are limited to 15,000 km (`R_max`), which gives the book's 31.5 %; line of sight alone gives 12.9 h. The cislunar script takes the dish gains from the 3 m diameter (48 and 67 dBi) rather than the 90 dB of the book's Table 2, so its power densities are lower than the book's. The lunar probe's initial state and propagator settings come from the MathWorks example *Model a Lunar Free-Return Trajectory in Satellite Scenario Using Numerical Orbit Propagation*.
