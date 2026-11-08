# ddd-scream: tests and validation

`runtests('tests')` runs 38 tests in about 5 s (MATLAB R2026b, November 2026). The most important ones check the transport against independent calculations: the number of particles leaving a shield matches those entering above the cutoff energy, a forward calculation that follows each particle through the stack gives the same dose within 1 %, a layer split in two gives the same result, and without a shield the result is exactly half the incident spectrum. Other tests check the data against NIST reference values and published NIEL values, the accuracy of the material approximations, the degradation formulas, the input handling, and that MATLAB's Code Analyzer reports nothing. To test the tests, we planted eight typical bugs one at a time (for example a missing Jacobian, reversed layers or ignored densities); each was caught by at least two tests.

`validation/validate_eqflux.m` compares ddd-scream with the JPL equivalent-fluence method in SPENVIS EQFLUX, for the same 10,000 km spectra and CMG coverglass. The EQFLUX fluences are converted to dose with the NIEL at 10 MeV (protons) and 1 MeV (electrons). The two methods use different damage data, so the levels differ, but the dependence on coverglass thickness is the same:

| Coverglass (mil) | 0 | 1 | 2 | 3 | 6 | 12 | 20 | 30 | 60 |
|---|---|---|---|---|---|---|---|---|---|
| Protons, ddd-scream / EQFLUX | 0.32 | 0.44 | 0.48 | 0.37 | 0.36 | 0.37 | 0.51 | 0.52 | 0.68 |
| Electrons, ddd-scream / EQFLUX | 1.19 | 1.26 | 1.36 | 1.37 | 1.25 | 1.26 | 1.29 | 1.31 | 1.25 |

Not done yet: a comparison with a Monte Carlo transport code run with enough particles.
