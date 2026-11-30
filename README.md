# Space-Based Directed Energy: support material

MATLAB code and data for the book

> A. R. Peters and M. Preindl, *Space-Based Directed Energy: Power Electronic Systems, Science & Solutions*, Springer Nature.

With it you can rerun and extend the book's analyses of orbits, solar power generation, thermal control and batteries, structures, ground control and station keeping, power beaming, mission scenarios and the space radiation environment.

Each chapter has a folder with its own README. Inside, `Matlab/` holds our scripts, `Library/` third-party code, `Data/` data sets, and `Graphics/` the scripts that draw the figures in the chapter's spreadsheets. Some material used for the book could not be included; the chapter READMEs say what is missing.

| Folder | Chapter | Contents |
|---|---|---|
| [Chapter 3](Chapter%203/) | Orbital Mechanics for Space-Based Power Systems | From a TLE to the orbit and ground track; two interactive orbit viewers |
| [Chapter 4](Chapter%204/) | Electrical Power System | Solar cells in AM0 light vs incidence angle; multi-junction cells; Shockley–Queisser limit; PV spreadsheet |
| [Chapter 6](Chapter%206/) | Thermal Control System | 4-node thermal network; radiator sizing; loop heat pipe; battery degradation |
| [Chapter 7](Chapter%207/) | Structures and Mechanisms System | Launch vibration stress; vibration of a large steered array |
| [Chapter 8](Chapter%208/) | Communication, Telemetry and Propulsion System | Ground-station network; solar-radiation-pressure drift; station keeping; thrust from a battery thermal runaway |
| [Chapter 9](Chapter%209/) | Power Beaming | End-to-end link budget for microwave power beaming |
| [Chapter 10](Chapter%2010/) | Orbit Selection and Launch Architectures | Satellite scenarios (access, links, constellations, eclipses); Earth–space propagation losses |
| [Chapter 11](Chapter%2011/) | The Space Environment | SPENVIS radiation data; ddd-scream, our solar-cell degradation code |
| [Chapter 12](Chapter%2012/) | Radiation Effects and Reliability of Electronic Components | Atomic oxygen; cosmic-ray spectrum; photon interactions; NIEL spreadsheets |

## Running the code

Clone the repository, start MATLAB, change into a script's folder and run it by name:

```matlab
cd('Chapter 6/Matlab')
thermal_nodal_example_clean_4_node_SBSP
```

Parameters are at the top of each script. Most scripts start with `clear; clc; close all`.

Everything was tested with MATLAB R2026b, and most scripts need only base MATLAB R2019b or later. The exceptions are in Chapter 3 (Aerospace and Optimization Toolboxes for two of the orbit tools), Chapter 8 (Mapping Toolbox, optional) and Chapter 10 (Satellite Communications and Aerospace Toolboxes, partly R2023b or R2024a); the chapter READMEs have the details. The spreadsheets open in Excel or LibreOffice.

## License

© 2026 A. R. Peters and M. Preindl. Licensed under [CC BY-SA 4.0](LICENSE.md), except the third-party material listed in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md). The ITU-R maps used in Chapter 10 are not included; `get_itu_maps.m` downloads them.

## Citation

If you use this material, please cite the book.

## Disclaimer

The code accompanies the book for teaching and research. The models are simplified on purpose; the chapter READMEs give their main assumptions. The material is provided as is, without warranty of any kind.

We used Claude Opus 5.5 (Anthropic) to help review and refine the code before publication. All content was written or reviewed by us.

## Contact

Questions and corrections are welcome as issues and merge requests in the repository [https://gitlab.com/ccae-public/space-based-directed-energy](https://gitlab.com/ccae-public/space-based-directed-energy).
