# Chapter 7: Structures and Mechanisms System

Structural models of a space-based solar power platform: the stress in a component bracket during launch, and the vibration of a large array wing when it is steered. The scripts in `Matlab/` need only base MATLAB.

```matlab
cd('Chapter 7/Matlab')
launch_stress_model
```

| Script | What it does | Main result |
|---|---|---|
| `launch_stress_model.m` | A 5 kg component on a 120 Hz mount under a GEVS-like random vibration and a sine check; stress and factor of safety of an aluminium bracket | 7.44 g_rms in, 13.6 g_rms out; 65.7 MPa rms, FoS 1.40 (the book's Section 7.3.3.1); sine peaks 20.0 / 180.9 / 16.4 MPa (Table 3) |
| `SBSP_Array_Oscillation_Model_with_Modal_Analysis.m` | A 20 m array wing as a chain of rigid segments and springs, steered through 30°: modes, stress and tip deflection vs steering rate (Figures 12–13) | First mode 0.058 Hz; at 2 °/s, 14.4 MPa at the root and 2.2 m tip deflection |
| `plot_peak_stress_vs_steering_rate.m` | Peak stress vs steering rate with the allowable and fatigue limits (Figure 14); run it after an array model, whose workspace it uses | Margin about 2.6 |
| `SBSP_Array_Oscillation_Model_with_Modal_Analysis_1300m2_array.m` | The same model for a 1300 m² array as one 1083 m strip | First mode period 14 h; the tip lags the command by hundreds of metres |

The launch model takes the mount's natural frequency as an input, for example from a modal test; the bracket stands for the strength element of the load path. The array panel is a sandwich with the bending stiffness of a 10 mm plate and a mass of 3.3 kg/m²; set `t_face = thickness/2` for a solid plate. Steering starts and stops instantly, the worst case for vibration.

The array model is linear. From 2 °/s up the tip deflects more than 10 % of the wing length, and the scripts flag these results as not accurate. A single 1083 m strip is far too flexible to steer as one piece, so a 1300 m² array needs another layout, such as several shorter wings or a stiffened frame.

`SMS calculations basic v1.xlsx` holds the parameters behind the array models (segments, mass, inertia, joint stiffness) for aluminium and composite panels.

References for the launch model: NASA GSFC-STD-7000 (GEVS); ECSS-E-ST-32-10; C. M. Harris and A. G. Piersol, *Harris' Shock and Vibration Handbook*; D. J. Inman, *Engineering Vibration*.
