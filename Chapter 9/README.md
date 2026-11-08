# Chapter 9: Power Beaming

`Matlab/power_beaming_end2end.m` computes the end-to-end link of a microwave power beam, from millimetres to lunar distance. It needs only base MATLAB (R2019b or later).

```matlab
cd('Chapter 9/Matlab')
power_beaming_end2end
```

The inputs are set at the top of the script: frequencies of 0.915, 2.45, 5.8 and 10 GHz, distances from 1 mm to 400,000 km, 1 MW of transmit power, three transmitters (isotropic, a 2 × 2 m horn, a 10 m dish), a 1 km² rectenna with 80 % efficiency, and the atmosphere (vacuum, clear air, light or heavy rain).

The script plots the propagation loss, the total link loss of each transmitter (with the near field shaded) and the received power at 2.45 GHz, and prints the antenna gains and far-field distances. At 2.45 GHz the horn has 33.4 dBi, the dish 46.0 dBi and the rectenna 88.3 dBi. A 10 m dish at geostationary distance delivers 2.8 dBW (about 1.9 W) of the 1 MW.

Close to the transmitter the Friis equation would give more power than is sent. The script therefore uses the Goubau beam-collection efficiency for the horn and the dish, η(1 − e^(−τ²)) with τ² = A_t·A_r/(λR)², and for the isotropic radiator the share of its power that falls on the rectenna. Both reduce to Friis in the far field. As in the book (Section 9.2), the free-space loss is set to 0 dB closer than λ/4π.

The atmosphere is kept simple: a clear-air gas loss of about 0.003 dB/km over a 15 km slab, and ITU-R P.838-3 rain over a 5 km path. Heavy rain (25 mm/h) costs 0.02 dB at 2.45 GHz and 3.2 dB at 10 GHz. For real link budgets, use ITU-R P.676 and P.618, as the Chapter 10 scripts do.

References: C. A. Balanis, *Antenna Theory*, 4th ed., Wiley, 2016; D. M. Pozar, *Microwave Engineering*, 4th ed., Wiley, 2011; ITU-R P.838-3.
