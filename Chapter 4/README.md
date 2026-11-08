# Chapter 4: Electrical Power System

Solar-cell models for space-based solar power, a third-party Shockley–Queisser calculator, and the chapter's working spreadsheet. The scripts need only base MATLAB.

## Solar-cell scripts

```matlab
cd('Chapter 4/Matlab')
SBSP_PV_Comparison_Efficiency_Bandgap_IncidenceAngle
```

| Script | What it does | Main result |
|---|---|---|
| `SBSP_PV_Comparison_Efficiency_Bandgap_IncidenceAngle.m` | Si, GaAs and perovskite cells in AM0 light: efficiency and output vs incidence angle (the book's Figures 10–11) | Si 20.4 %, GaAs 27.1 %, perovskite 20.9 % |
| `SBSP_PV_Model_GaAs_Si_Perovskite.m` | The same comparison in compact form | Same efficiencies; 49 % of the output left at 60° |
| `pv_tech_parameters.m` | Cell parameters shared by the two scripts above | — |
| `advanced_solar_mj_sq_fresnel.m` | Shockley–Queisser limit vs bandgap, angle losses, best bandgaps for 2 and 3 junctions | 30.6 % at 1.26 eV; 44.6 % (2J); 51.8 % (3J) |
| `MJ_GaInP_GaAs_Ge_AM0_angle.m` | GaInP/GaAs/Ge triple-junction cell vs incidence angle | 33.1 %, Voc 3.16 V, current limited by the GaAs subcell |

The Sun is modelled as a 5778 K blackbody at 1 AU (1351.5 W/m² over the scripts' wavelength range), not the ASTM E-490 spectrum. The saturation current is the radiative limit at 300 K, divided in the single-junction scripts by an assumed external radiative efficiency. The cell parameters are illustrative values within published ranges, not data of specific cells; perovskite and Si differ by only 0.5 percentage points, about the uncertainty of the parameters. The multi-junction scripts use simple estimates of Voc and fill factor, so their 2J and 3J optima are a few points above the rigorous detailed-balance values (about 42 % and 49 %), and the triple-junction fill factor of 0.95 is optimistic.

## Shockley–Queisser calculator

```matlab
cd('Chapter 4/Library/ShockleyQueisser')
addpath Data Geometries Materials
genFigs          % example figures; set figNo (1-7) at the top of genFigs.m
```

The default spectrum is AM1.5. For space, use the blackbody Sun, for example `ShockleyQueisser('sun','blackbody')`, which gives 126 mW/cm² where AM0 has about 136 mW/cm². See the package README for its author and license.

## Spreadsheet

`Textbook Working File PV Technology v1.xlsx` covers energy and photon flux, electrical properties of cells, sun position, the ASHRAE clear-sky model, a one-dimensional Earth–atmosphere climate model, panel design and PV economics. Each of its figures is drawn by a script in `Graphics/` (`plot_<topic>.m`), which saves the PNG next to it.

Shuo Wang's [VoltammetrySimulator](https://github.com/wangshuoleon/VoltammetrySimulator), a cyclic-voltammetry GUI we used for this chapter (S. Wang et al., *J. Chem. Educ.* 2017), is available from its author and not included here.
