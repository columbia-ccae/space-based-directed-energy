# Chapter 8: Communication, Telemetry and Propulsion System

Models for operating a space-based solar power platform: a network of ground stations, the orbit drift caused by solar radiation pressure and the propellant to correct it, and the push a battery thermal runaway could give a satellite. The scripts in `Matlab/` need only base MATLAB; with the Mapping Toolbox, the ground-station map shows filled land areas instead of coastlines.

```matlab
cd('Chapter 8/Matlab')
ground_control_network
```

| Script | What it does | Main result |
|---|---|---|
| `ground_control_network.m` | Visibility of a satellite at 10,000 km from 127 candidate sites on land over 2 days; adds stations until availability is at least 95 % and no outage exceeds 900 s (the book's Table 1) | 8 stations, 100 % availability |
| `sbsp_srp_drift.m` | Orbit with and without solar radiation pressure on a Sun-tracking array of 100–10,000 m² over 30 days in GEO (or MEO), with Earth's shadow (the book's Figure 10) | For 2000 m²: eccentricity +0.0036 and a daily along-track swing of ±303 km |
| `sbsp_stationkeeping_propellant.m` | Monthly Δv and propellant to cancel that eccentricity growth, for 20–2000 m² arrays at 2000 to 36,000 km | 1300 m²: 2.9–3.6 m/s and 0.54–0.67 kg per month |
| `battery_thrust_plots_toolbox_free.m` | Impulse and Δv from a thermal runaway of a 0.5 kg cell on a 100 kg satellite, with a Monte Carlo of the uncertain parameters | 20.9 N·s and 0.21 m/s nominal; median 0.15 m/s |

The ground-station model uses Kepler motion with J2 drift and the WGS-84 ellipsoid; the candidates are grid points on land, not existing stations, and the greedy selection finds a small set rather than the smallest. The drift script treats the array as a flat plate facing the Sun. Its force has a nearly constant direction over an orbit, so the eccentricity grows steadily and the satellite swings about its slot instead of drifting away. The station-keeping estimate is an upper bound: cancelling that growth costs ¾ of the radiation-pressure impulse. The thermal-runaway parameters are assumed distributions that illustrate the method.

With `write_csv = true`, `sbsp_srp_drift.m` writes the two data files in `Matlab/`: the along-track offset and radiation-pressure acceleration of a 2000 m² GEO platform over 30 days (`sbsp_alongtrack_GEO_A2000_mass4000.csv`), and the weekly station-keeping Δv, about 1.3 m/s (`sbsp_weekly_dv_GEO.csv`).

References: D. A. Vallado, *Fundamentals of Astrodynamics and Applications*, 4th ed., 2013; H. D. Curtis, *Orbital Mechanics for Engineering Students*, 4th ed., 2020; O. Montenbruck and E. Gill, *Satellite Orbits*, 2000.
