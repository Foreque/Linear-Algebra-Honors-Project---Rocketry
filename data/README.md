# data/

Reference inputs for the simulator and generated datasets.

## Required inputs

| File | Used in | Source |
|---|---|---|
| `AeroTech_L1940X.eng` | Stage 4 (thrust curve, burn time, propellant mass) | ThrustCurve.org, AeroTech L1940X, RASP format, manufacturer data |
| `Z2_CD-Mach_Curve_UNMEASURED.CSV` | `loadRasAero.m` (Cd vs. Mach, power-on and power-off, alpha = 0) | RasAero II aero export for Zenith 2 |
| `Z2_FullFlightData.CSV` | `loadRasAero.m` (density and speed of sound backed out vs. altitude) | RasAero II flight-sim export for Zenith 2 |

## Generated (not tracked by git)

`stage5_out.mat` is written by `sim/Stage_5.m` and read by `analysis/extract_Cd.m`. Run Stage 5 first.

Motor reference values from ThrustCurve.org: total impulse 4329.2 N·s, average thrust 1939.3 N, burn time 2.2 s, total mass 3856 g, propellant mass 1825 g.

## Notes

- Record the RasAero II version and the export date when the RasAero CSVs are regenerated.
- The Cd curve that generates synthetic data is the ground truth for the twin experiment. Do not edit it by hand.
