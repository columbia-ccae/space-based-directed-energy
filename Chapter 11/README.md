# Chapter 11: The Space Environment

Data and code for the radiation analysis of a space-based solar power platform in medium Earth orbit.

[`Data/SPENVIS/`](Data/SPENVIS/) holds the results of our runs of [SPENVIS](https://www.spenvis.oma.be), the space environment system of ESA operated by BIRA-IASB, for a circular orbit at 10,000 km and 54.75°: trapped protons and electrons (AE9/AP9), solar protons (SAPPHIRE, ESP-PSYCHIC) and solar-cell damage (EQFLUX, MC-SCREAM). Its README describes the runs and the files. Chapter 12 uses the same data.

[`Matlab/ddd-scream/`](Matlab/ddd-scream/) is our implementation of the displacement damage dose method of the U.S. Naval Research Laboratory (NRL). It computes the spectra behind the coverglass and the back of a solar cell, the damage dose, and the remaining cell power; see its README.

```matlab
cd('Chapter 11/Matlab/ddd-scream')
P = readmatrix('validation/eqflux_protons.csv', 'NumHeaderLines', 3);     % trapped protons at 10,000 km
Q = readmatrix('validation/eqflux_electrons.csv', 'NumHeaderLines', 3);   % and electrons
R = ddd_scream(P(:, [1 3]), Q(:, [1 3]), 'Front', {'CMG', 152.4; 'DC 93-500', 25.4});
R.r                                                                       % remaining Pmax
```

## Not included

NRL's SCREAM program (Messenger et al., 35th IEEE PVSC, 2010), which the book also uses, is not public; SPENVIS offers MC-SCREAM, and ddd-scream does the same calculation. Our SCREAM input files are not included either; the trapped-particle spectra for circular orbits from 1,000 to 36,000 km are on the altitude sheets of the Chapter 12 NIEL and SCREAM Tool workbook, and `Chapter 12/Graphics/plot_integral_fluence.m` draws them (the book's Figures 16–19).

The COMSOL particle-tracing illustrations were made with COMSOL Multiphysics 6.1 and its Particle Tracing Module, from two Application Library models: *Motion of Trapped Protons in Earth's Magnetic Field* (10 MeV protons, 30° pitch angle) and *Ion Range Benchmark* (proton energies from 1 keV to 100 MeV, with GaAs, GaN and a coverglass added). Our model files are not included.
