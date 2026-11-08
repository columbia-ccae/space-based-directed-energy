# Chapter 3: Orbital Mechanics for Space-Based Power Systems

Three third-party tools for describing and visualising an orbit, adapted for the book. Each folder in `Library/` has a README with its source, license and our changes.

| Folder | What it does | Needs |
|---|---|---|
| [OrbitCalculator](Library/OrbitCalculator/) | From a two-line element set (TLE) to Kepler elements, state vector, 3-D orbit and ground track | Aerospace Toolbox for Step 2 |
| [OrbitSimulator](Library/OrbitSimulator/) | Interactive 3-D orbit propagation around a rotating Earth, with ground track | Optimization Toolbox for TLE input only |
| [Orbits](Library/Orbits/) | Interactive view of how inclination, RAAN and argument of perigee orient an orbit | — |

## Orbit Calculator

```matlab
cd('Chapter 3/Library/OrbitCalculator')
Step1_OrbitalElements2OrbitStateVector   % Kepler elements; orbit in its plane with the state vector
Step2_OrbitStateVector2ECR               % 3-D orbit in ECI coordinates and ground track
```

The example satellite is the ISS on 20 September 2008. To use another one, add its TLE (for example from [CelesTrak](https://celestrak.org)) as a new branch in `getSatelliteTLE.m` and set `ID` at the top of both scripts:

```matlab
elseif (ID == 12345)
    TLE = { 'NAME'; '<line 1>'; '<line 2>' };
```

The scripts use two-body motion with μ = 398 600.4418 km³/s². The semi-major axis follows from the TLE's mean motion, so it differs slightly from the SGP4 mean elements.

## OrbitSimulator

```matlab
cd('Chapter 3/Library/OrbitSimulator')
OrbitSimulator
```

Choose Kepler's equation or a Runge–Kutta solver, enter the orbit as a state vector, as orbital elements or as a TLE file (`iss_2008_example_tle.txt` is an example), set the number of revolutions and the speed, and press Calculate. The GUI animates the orbit and draws the ground track.

## Orbits

```matlab
cd('Chapter 3/Library/Orbits')
orbits
```

Enter the argument of perigee, RAAN and inclination in degrees and the apogee and perigee altitudes in miles, then press Plot Orbit. Drag to rotate, right-click to zoom; Help prints the instructions.
