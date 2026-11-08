# OrbitSimulator

Interactive 3-D orbit propagation (Kepler or Runge–Kutta) around a rotating Earth, with ground track. By Ziad Saad (Zewail City), from [File Exchange 69094](https://www.mathworks.com/matlabcentral/fileexchange/69094-3-d-orbit-simulator-with-ground-track), BSD 3-Clause (`license.txt`). Usage: see the [Chapter 3 README](../../README.md).

We added the example TLE file `iss_2008_example_tle.txt` and changed the following, as noted in the code: Earth-radius checks use 6371 km (6731 km rejected low orbits such as the ISS); TLE input gives the true anomaly in the right quadrant and accepts 3-line files; graphics handles work in current MATLAB; `orbitelem.m` uses the textbook RAAN quadrant rule; circular and equatorial state vectors are accepted, and the start mean anomaly is right for ν > 180°; the ground-track map has north up. The original's logo images are not included.
