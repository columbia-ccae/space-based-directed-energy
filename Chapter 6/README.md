# Chapter 6: Thermal Control System

First-order models of the thermal control of a space-based solar power platform, and of the temperature and ageing of its Li-ion batteries. The scripts in `Matlab/` need only base MATLAB; their parameters are at the top.

```matlab
cd('Chapter 6/Matlab')
thermal_nodal_example_clean_4_node_SBSP
```

## Thermal control

| Script | What it does | Main result |
|---|---|---|
| `thermal_nodal_example_clean_4_node_SBSP.m` | Four-node network (electronics, cold plate, transport line, 3 m² radiator): steady state, radiator-area trade, a pulsed load, and orbit-dependent heating | Steady state 40.2 / 0.2 / −14.8 / −24.8 °C with 550 W rejected; pulse peak 174 °C, 81 °C with a thermal buffer; radiator mean −8.0 °C in sunlight, −19.2 °C in eclipse |
| `tcs_radiator_vs_collector_area.m` | Radiator area needed for the waste heat of a 20–1300 m² collector at 300, 350 and 400 K (the book's Figure 3) | 42.05 m² for 20 m² and 2733.16 m² for 1300 m² at 300 K |
| `loop_heat_pipe_performance.m` | Capillary limit of a loop heat pipe vs line length for ammonia, propylene and ethane (the book's Table 1) | At 1 m / 5 m: ammonia 2.2 / 0.93 kW, propylene 0.72 / 0.33 kW, ethane 0.78 / 0.35 kW |

The pulse case is meant to show a problem: the 1500 W pulse must cross a 0.08 K/W interface, which alone costs 120 K. A 10 kJ/K buffer at the electronics (phase-change material, or about 11 kg of aluminium) keeps the peak at 81 °C; the same buffer at the cold plate barely helps, and a 0.02 K/W interface also works. In the orbit case the solar heat on the radiator follows the cosine of the angle from the subsolar point; set `solar_model = 'step'` for a constant 200 W in sunlight (−3.3 / −15.4 °C). The radiator sizing assumes a one-sided radiator facing a 0 K sink. The heat-pipe geometry is illustrative, and only the capillary limit is modelled.

## Batteries

| Script | What it does |
|---|---|
| `electrolyte_arrhenius_rates.m`, `electrolyte_arrhenius_rates_subplots.m` | Rate constants of the four thermal-abuse reactions of a LiCoO₂/graphite cell vs temperature (5×10⁻⁹ s⁻¹ at 300 K and 0.35 s⁻¹ at 450 K for the fastest) |
| `electrolyte_abuse_kinetics.m` | Their Arrhenius parameters, from Kim, Pesaran and Spotnitz, *J. Power Sources* 170, 476 (2007) |
| `battery_capacity_fade_vs_duty_cycle.m` | Linear capacity fade over 1000 cycles at 20, 50 and 80 % duty (the book's Figure 14) |
| `battery_degradation_across_orbits.m` | Capacity over a 10-year mission in LEO, MEO and GEO; 80 % is reached after 0.6, 9.3 and 6.3 years |
| `battery_orbital_thermal_profiles.m` | Illustrative battery temperature over a day in LEO, MEO and GEO (the book's Figure 15) |
| `liion_thermal_degradation_model.m` | Fade per cycle scaled by an Arrhenius factor; its rate plot is the book's Figure 12 |
| `battery_multi_orbit_thermal_coupling.m` | The same with orbit-averaged temperatures; after 1000 cycles 0.43 (LEO), 0.30 (MEO) and 0.28 (GEO) of the capacity remain (not in the book) |

In `battery_degradation_across_orbits.m` the fade per cycle depends on the depth of discharge, fitted to two commercial-cell points (about 450 cycles to 80 % at 80 % depth, 5000 at 20 %). LEO fades fastest per year because of its many cycles, which is why LEO missions use low depths of discharge. The other fade rates are illustrative.
