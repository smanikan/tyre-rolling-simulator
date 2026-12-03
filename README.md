# Tyre rolling simulator

Finite-element model of a passenger-car tyre (generic 205/55 R16, all layers) built with [FElupe](https://github.com/adtzlr/felupe), and a browser app that shows the deformed tyre in 3D with the strain, contact pressure and temperature anywhere on it.

<p align="center"><img src="docs/tyre_orbit.gif" width="560" alt="Deformed tyre at 2.2 bar, 4 kN and 100 km/h, coloured by circumferential strain on the tread surface (FE rainbow), deformation magnified 3 times"><br><sub>2.2 bar, 4 kN, 100 km/h: circumferential strain on the tread surface, deformation ×3</sub></p>

**Run the app:** Windows: double-click `Start_Tyre_App.bat`. Any system: `python serve.py`. Needs Python 3 only (no packages) and a browser; works offline. If GitHub Pages is enabled for this repository, the app also runs online from `index.html`.

## What the app shows

| Scenario | Controls | Computed |
|---|---|---|
| Free rolling | inflation 1.8–3.0 bar, wheel load, speed 0–140 km/h | deflection, footprint and contact pressure, rolling radius, strain in every layer over one revolution, rolling loss |
| Heat-up (live in the app) | running time (1 min to steady), ambient temperature, rubber loss factor ×, air cooling × | temperature in the cross-section and over the tyre, heating power, peak temperature against time, hot-inflation estimate |
| Braking / traction | longitudinal force | strain change under a brake torque (tread stuck, μ = 1) |
| Cornering | lateral force | strain change under a side force (tread stuck, μ = 1) |
| Road bump | bump position | strain and wheel forces as a 10 mm bump passes through the footprint |

Display: strain component (circumferential, lateral, shear) or temperature; layer (inner liner, carcass, belt level, outer surface); colour map — default FE rainbow in 12 bands (blue = minimum, red = maximum, as in Abaqus/ANSYS), plus smooth rainbow, jet, turbo and 17 other diverging and sequential maps, reversible; cut-away and ×3 deformation; roll animation; click the unrolled map to pick a point.

## Model

- **Geometry:** 8 layers (inner liner, carcass, two steel belts, cap ply, undertread, two tread layers); rib tread with four circumferential grooves, 9 mm deep.
- **Materials:** nearly incompressible Neo-Hooke rubber; cord plies as fibre-reinforced layers (k/8 (I4 − 1)² per cord family). Values are assumed generic ones, listed in the app and in `model/settings.json`.
- **Free rolling:** quarter model (20,764 hexahedra) — inflation on a fixed rim, centrifugal load of the rotation, road pushed up (frictionless). A point of the tyre passes every angle of the loaded state once per revolution.
- **Braking, cornering, bump:** full tyre (2.2 bar, about 4 kN, at rest). The road is shifted along or across the rolling direction with the tread stuck to it; the bump is a rigid cylinder (radius 25 mm, 10 mm high) at fixed axle height, one static state per position.
- **Heating:** rubber hysteresis per revolution (stress–strain cycle of each ring × loss factor) × revolutions per second, then transient conduction across the section with air convection inside and outside and heat loss to the rim. Solved in the browser, so all heating controls are live.

## Limits

- Quasi-static: the centrifugal load is the only speed effect on the deformation; no inertia of the rolling motion, no standing waves, no temperature-dependent stiffness.
- Above about 150 km/h the model finds no equilibrium, so speed stops at 140 km/h (100 km/h at 1.8 bar).
- Braking and cornering are the stuck-tread (small slip) state; no sliding zone. The bump case is frictionless and static.
- The model's hysteresis gives about 0.2 % rolling resistance, below the ~1 % of real car tyres, so temperature rises are low; use "Rubber loss ×" to calibrate.
- Geometry and materials are generic, not calibrated against a real tyre. Read the numbers as estimates and trends.

## Recompute

Edit `model/settings.json` (moduli, loss factors, densities, cord stiffness and angles, grooves, road friction, bump size, pressures, speeds, deflections), then run `Recompute_All_Cases.bat` or

```
pip install -r requirements.txt
python model/run_all.py
```

This takes several hours and about 6 GB RAM; it writes the new results into `app/`.

| File | Purpose |
|---|---|
| `model/tyre2.py` | mesh, materials, solver: `free`, `brake`, `corner`, `cleat` modes |
| `model/post2.py` | strains in the local frame, footprint, rolling radius, hysteresis source and thermal matrices for the app |
| `model/build_app2.py` | copies results into `app/` and writes `app/config.js` |
| `model/run_all.py` | runs every case from `settings.json` |
| `app/` | the viewer (three.js r128, MIT licence) and the computed results |

## Author

Suraj Manikandan, Luxembourg Institute of Science and Technology (LIST).

## Licence

MIT, see `LICENSE`. three.js and OrbitControls © three.js authors, MIT licence.
