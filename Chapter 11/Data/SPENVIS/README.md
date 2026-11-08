# SPENVIS results

Results of our runs of [SPENVIS](https://www.spenvis.oma.be) 4.6.11 for a circular orbit at 10,000 km and 54.75° inclination, used in Chapters 11 and 12. SPENVIS is developed and operated by the Royal Belgian Institute for Space Aeronomy (BIRA-IASB) for the European Space Agency, and its terms of use apply to these files. The PDFs are prints of the SPENVIS report pages.

| Folder | Content |
|---|---|
| `Step 3.1 …`, `Step 3.2 …`, `Step 3.3 …` | First runs (March 2023): orbit, AE9/AP9 trapped radiation, SAPPHIRE and ESP-PSYCHIC solar protons |
| `EQFLUX …` | JPL equivalent fluences of a Spectrolab XTJ Prime cell for CMG coverglass of 0–8 mil, one report per thickness |
| `MC-SCREAM …` | Geant4/MULASSIS input and results of the NIEL-based damage calculation |
| `Run 1 - 1 year/`, `Run 2 - 20 years/` | The final runs (August–September 2023): orbit, AE9/AP9 spectra and solar-particle fluences |
| top level | Copies of the main reports for 1 and 20 years |

To repeat the runs with a free SPENVIS account: an Earth orbit starting 2 February 2025 09:00 UT, apogee and perigee 10,000 km, inclination 54.75°, argument of perigee 90°, true anomaly 202°, for 365 or 7300 days; AE9/AP9 in Monte Carlo mode (10 runs, 95th percentile, IGRF 2012 and Olson–Pfitzer quiet field); SAPPHIRE and ESP-PSYCHIC total and worst-event fluences at 95 % confidence with magnetic shielding; EQFLUX with CMG at 2.55 g/cm³.

The text tables (`spenvis_*.txt`) start with keyword records followed by the data: `sao` is the trajectory, `att` the attitude, `tri` the AE9/AP9 spectra, `sef` and `seo` the solar-particle fluences and their geomagnetic attenuation. Fluxes are in cm⁻² s⁻¹ (per MeV for differential flux) and fluences in cm⁻².

Some things to be aware of. The solar-particle tables were saved only for the 20-year runs; for one year there are reports but no tables, and none for the PSYCHIC worst event. The top-level report in `Step 3.2` is at the 90th percentile, all other AE9/AP9 runs at the 95th. The MC-SCREAM run used only 100 primary particles, so its dose (1.19×10¹³ ± 0.88×10¹³ MeV/g) is a demonstration only. The EQFLUX plots are the same in every coverglass folder, since each shows all thicknesses.
