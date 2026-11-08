# ddd-scream

Solar-cell degradation in space with the displacement damage dose (DDD) method of the U.S. Naval Research Laboratory (NRL). We wrote it from published sources; it does what NRL's SCREAM program does (Messenger et al., 2010) but contains none of its code or data. It needs only base MATLAB.

Run it from this folder. The example uses the trapped-particle spectra at 10,000 km from our SPENVIS run, shipped in `validation/` (columns: lower and upper energy, integral fluence, fluence in the interval):

```matlab
P = readmatrix('validation/eqflux_protons.csv', 'NumHeaderLines', 3);
Q = readmatrix('validation/eqflux_electrons.csv', 'NumHeaderLines', 3);
R = ddd_scream(P(:, [1 3]), Q(:, [1 3]));    % 2 mil CMG, back shielded, Emcore ATJ: R.r = 0.23
R = ddd_scream(P(:, [1 3]), Q(:, [1 3]), 'Front', {'CMG', 152.4; 'DC 93-500', 25.4});   % R.r = 0.54
```

Spectra can also be read from files in SCREAM's input format (energy in MeV in column A, one integral spectrum per further column, starting in row 5), and several sources, time series, back shields, other cells and parameters can be given:

```matlab
R = ddd_scream({'TrP.xlsx', 'SEP.xlsx'}, 'TrE.xlsx', ...
        'Front', {'MgF2', 0.1; 'CMG', 152.4; 'DC 93-500', 50.8}, ...   % outermost first, thickness in µm
        'Back', {'Ge', 140; 'Kapton', 50}, 'Cell', 'GaAs/Ge SJ (MPTB)', 'Parameter', 'Voc');
```

`R` contains the proton and electron doses (front, back and total), the remaining fraction of the cell parameter, the spectra at the cell, and how much fluence lies above the last energy of each spectrum. `help ddd_scream` lists all options. The tests run with `runtests('tests')`; [VALIDATION.md](VALIDATION.md) describes them and a comparison with SPENVIS EQFLUX.

## Method

Particles slow down continuously along straight paths through the layers (Haffner 1967, Burrell 1964, as used by NRL). A particle that leaves the stack with energy E′ at angle θ entered each layer with the energy E₀ for which R(E₀) = R(E′) + t/cos θ, so the spectrum at the cell is f(E′) = ½ ∫₀¹ g(E₀) ∏ S(E₀)/S(E′) d(cos θ), half of the omnidirectional fluence arriving through each side. The proton dose is ∫ f·NIEL dE; the electron dose is normalized to 1 MeV with an exponent n, NIEL(1 MeV)^(1−n) ∫ f·NIELⁿ dE. Each particle has its own degradation curve, P/P0 = 1 − C log₁₀(1 + D/Dx), and the electron dose is converted to the proton dose with the same effect before the two are added (Messenger et al., 2010).

By default the ranges are NIST's CSDA ranges (path lengths). With `'Range', 'projected'` the code uses projected proton ranges, as SRIM tables do; for the 10,000 km spectra this gives 4–8 % less proton dose behind 1–12 mil of CMG and 10 % less behind 12 mil of germanium.

## Data

`data/materials.csv` lists 39 shield materials. All tables come from NIST ESTAR and PSTAR (Standard Reference Database 124): electrons always for the material's own composition; protons from the material's PSTAR table where NIST has one, as a mixture of PSTAR tables for DC 93-500, Kevlar and carbon-fibre epoxy, and otherwise from a similar material scaled with the Bethe formula (GaAs, InP, MgF₂, ITO, In₂O₃, ZnO, Ta and three alloys). The tests measure these approximations: mixtures agree with NIST within 4 %; scaling within 3 % above 5 MeV and 8 % at 0.5–5 MeV, but up to 50 % below 0.5 MeV for dissimilar materials. Densities are NIST's, except CMG (2.55 g/cm³, as in SPENVIS), DC 93-500 (1.08), fused silica (2.20) and MgF₂ (3.148).

`data/niel_*.csv` holds the NIEL tables: GaAs from our runs of the [SR-NIEL calculator](https://www.sr-niel.org) (Boschini, Rancoita, Tacconi; displacement threshold 10 eV), and GaAs, Si and InP from NRL (Summers et al., 1993). `data/cells.csv` holds the published degradation curves listed below, each with the NIEL it was fitted with. The Spectrolab values printed in NASA/CP-2007-214494 repeat those of the Emcore cell and are not used.

| Cell | Parameters | Source |
|---|---|---|
| Emcore ATJ | Pmax | Walters et al. (2007), Fig. 8 |
| GaAs/Ge single junction (MPTB) | Isc, Voc, Imp, Vmp, Pmax | Walters, Morton and Messenger (2004), Table 1 |
| Spectrolab 3J, 3J EOL, 2J, 2J EOL; Tecstar 3J | Pmax | Walters, Morton and Messenger (2004), Table 3 |
| Azur 3G28; GaAs/Ge single junction | Pmax | Baur et al. (2013) |

To add a material, a NIEL table or a cell, add a line or a file in `data/`.

## Limits

The paths are straight and without straggling, so low-energy electrons are approximate. Protons below 1 keV and electrons below 10 keV are not counted. A degradation curve is only as good as the ground data behind it, and must be used with the NIEL it was fitted with. There is no graphical interface.

## References

- C. Baur et al., "NIEL dose dependence for solar cells irradiated with electrons and protons", ICATPP 2013, [arXiv:1312.0402](https://arxiv.org/abs/1312.0402).
- M. J. Berger et al., ESTAR and PSTAR, NIST Standard Reference Database 124, <https://physics.nist.gov/PhysRefData/Star/Text/>.
- M. O. Burrell, "The calculation of proton penetration and dose rates", NASA SP-71, 1964.
- W. Haffner, *Radiation and Shielding in Space*, Academic Press, 1967.
- S. R. Messenger, E. M. Jackson, J. H. Warner and R. J. Walters, "SCREAM: A new code for solar cell degradation prediction using the displacement damage dose approach", 35th IEEE Photovoltaic Specialists Conference, 2010.
- G. P. Summers, E. A. Burke, P. Shapiro, S. R. Messenger and R. J. Walters, "Damage correlations in semiconductors exposed to gamma, electron and proton radiations", *IEEE Trans. Nucl. Sci.* 40, 1372 (1993).
- R. J. Walters, T. L. Morton and S. R. Messenger, NASA/TP-2004-213338, 2004, [NTRS 20050071537](https://ntrs.nasa.gov/citations/20050071537).
- R. J. Walters et al., NASA/CP-2007-214494, pp. 24–31, 2007, [NTRS 20090022289](https://ntrs.nasa.gov/citations/20090022289).
