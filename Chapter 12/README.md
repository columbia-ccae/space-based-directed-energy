# Chapter 12: Radiation Effects and Reliability of Electronic Components

Scripts and spreadsheets on atomic oxygen, cosmic rays, photon interactions and displacement damage. The scripts in `Matlab/` need only base MATLAB and find their data in `Data/` from any folder.

```matlab
cd('Chapter 12/Matlab')
AO_model_LEO
```

| Script | What it does | Main result |
|---|---|---|
| `AO_model_LEO.m` | Atomic-oxygen density, ram flux and erosion of Kapton and SiO₂ from 200 to 2000 km at solar minimum and maximum | Kapton erodes about 470 µm per year at 400 km at solar maximum |
| `auger_sd750_cosmic_ray_spectrum.m` | Cosmic-ray energy spectrum above 10¹⁷ eV from the Pierre Auger open data | Spectral index 3.27; E³J ≈ 2×10²⁴ eV² m⁻² s⁻¹ sr⁻¹ at 10¹⁸ eV |
| `photon_interaction_dominance_analytic.m` | Approximate photoelectric, Compton and pair-production cross sections; set `Z` to change the element | Silicon: Compton dominates from 57 keV to 14.4 MeV |
| `photon_interaction_xcom_silicon.m` | The same from NIST XCOM data for silicon | Attenuation coefficients and the dominant process |
| `pv_degradation_vs_altitude.m` | Pmax of an Emcore ATJ cell vs altitude, 1,000 to 36,000 km, behind 2 to 5 mil of coverglass for 1 and 15 years, from the workbook's AE9/AP9 spectra with ddd-scream (Chapter 11); the book's Figures 11–14 | Protons dominate up to about 20,000 km; after 1 year behind 3 mil, Pmax falls by 47 % at 7,000 km and by 7 % at 20,000 km |

The atomic-oxygen model is a simple teaching model, not an atmosphere model such as NRLMSISE-00. The analytic photon script shows where each process dominates; for numbers, use XCOM.

`Data/PierreAuger/` holds the SD750 event summary of the [Pierre Auger Observatory open data](https://doi.org/10.5281/zenodo.6867688) (54,481 events, 2014–2018, 10 % of the full data; CC BY-SA 4.0), and `Data/NIST-XCOM/` the XCOM output for silicon (M. J. Berger et al., NIST Standard Reference Database 8).

## Spreadsheets

`Textbook Working File Space Radiation NIEL and SCREAM Tool v1.xlsx` collects the radiation analysis: trapped-particle spectra for circular orbits from 1,000 to 36,000 km (our SPENVIS runs, AE9/AP9 at 55°, 1 and 15 years), NIEL from the [SR-NIEL calculator](https://www.sr-niel.org) (Boschini, Rancoita, Tacconi), and the SCREAM end-of-life analysis. `Textbook Working File Nuclear Stopping Power v1.xlsx` holds nuclear stopping powers, also from SR-NIEL.

The SCREAM results on the NEW SCREAM and SCREAM Findings sheets are superseded by `Matlab/pv_degradation_vs_altitude.m`, which recomputes them from the same spectra: in the workbook, the electron values use the proton degradation curve, and the proton doses are too low below about 16,000 km.

The scripts in `Graphics/` draw the workbooks' own figures and save them as PNG files: the displacement energy vs lattice constant, with values read from Fig. 6 of A. Ionascut-Nedelcescu et al., *IEEE Trans. Nucl. Sci.* 49, 2733 (2002), and the nuclear stopping powers, with the equations of the SR-NIEL calculator. `plot_niel_profiles.m` draws the book's Figure 8, the NIEL of protons and electrons in six semiconductors, from the workbook's SR-NIEL sheet; unlike the workbook's own proton chart, it plots every material against the energy. `plot_integral_fluence.m` draws the four charts of the Summary IntFlux sheet, the 1-year integral fluence of trapped protons and electrons vs energy in the inner and outer Van Allen belts (the book's Chapter 11 Figures 16–19); the workbook labels these values "spectral fluence (MeV⁻¹ cm⁻²)", but they are integral fluences (cm⁻²).

The NEW SCREAM sheet also shows figures from:
- T. W. Woike, "EOL performance comparison of GaAs/Ge and Si BSF/R solar arrays", NASA, 1993 ([NTRS 19940006926](https://ntrs.nasa.gov/citations/19940006926));
- T. W. Kerslake and E. D. Gustafson, "On-orbit performance degradation of the International Space Station P6 photovoltaic arrays", NASA TM, 2003, Fig. 2 ([NTRS 20030068268](https://ntrs.nasa.gov/citations/20030068268));
- A. R. Lozinski et al., "Solar cell degradation due to proton belt enhancements during electric orbit raising to GEO", *Space Weather* 17, 1059 (2019), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/);
- S. R. Messenger et al., "SCREAM: A new code for solar cell degradation prediction using the displacement damage dose approach", 35th IEEE PVSC, 2010, Fig. 11 ([doi:10.1109/PVSC.2010.5614713](https://doi.org/10.1109/PVSC.2010.5614713)).
