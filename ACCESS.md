# Water access in a finite silica film

The topology effect persists with an exposed surface and a glass backing. A periodic Neovius film at 65% void limits geometrically accessible volume under ideal conditions. A repeated defect can undermine that advantage. External water can also mimic the optical response of near-surface filling.

![Accessible cavities and angle-dependent reflection](water_access.png)

## Which pores can liquid reach from above?

The [finite-slab simulation](access.csv) labels face-connected voids touching the top. The bottom is blocked. Mirror symmetry in both lateral directions represents a repeating array. The eight surface cuts are uniformly spaced phases over one period. Symmetry relates some cuts, so the reported ranges are scenario ranges. They are not confidence intervals. At 150 nm thickness, three and six periods correspond to 50 and 25 nm pitches.

| Geometry | Periods | Mean accessible fraction of pore volume |
|---|---:|---:|
| Neovius 65% | 3 | 14.37% |
| Neovius 65% | 6 | 7.18% |
| Neovius 67.5% | 6 | 100% |
| I-WP 65% | 6 | 99.99% |
| Neovius 65% with repeated bore | 6 | 53.05% |
| Neovius 65% with repeated slit | 6 | 54.23% |

The intact 65% result ranges from 4.17% to 10.54% for six periods. A 120-voxel pitch gave 7.19% on average versus 7.18% at 160. Independent binary propagation reproduced the component labels for two cuts. The bore is 5% of a pitch in diameter and repeats once per lateral cell. The slit is 2.5% of a pitch wide. These are deliberately dense full-depth defects, not sparse random damage. At this scale connectivity alone cannot predict liquid entry, trapped gas, molecular transport, adsorption or condensation.

## What could a reflectance measurement distinguish?

For each of 16 surface cuts, compare three placements of exactly the same water volume in or on a six-period, 150 nm, 65% Neovius coating. The uniform case is a mathematical control that allows water into isolated cavities. The external case keeps all pores dry. Positive numbers indicate increased reflection. Values below use 16 depth bins per period.

| Water placement | Mean change at 0° (percentage points) | Mean change at 60° | First reversal |
|---|---:|---:|---:|
| Top-connected cavities filled | +0.293 | −0.507 | 37.1–41.6° |
| Same fraction of every pore layer filled | −0.093 | −0.174 | None through 75° |
| External film, 3.1–10.3 nm | +0.257 | −0.489 | 37.7–42.5° |

The reversal alone cannot identify pore filling. At 120 nm thickness even the sign of the average normal-incidence change differs from the 150 nm result in the eight-cut sweep. Measure thickness independently. Include a dense silica witness exposed to the same environment, and measure uptake separately from reflectance. The next computational test should vary the spacing of isolated defects and screen for disconnected cavities that remain protected.

## Reproduction

Run access.py, wet.py, depth_check.py, overlayer.py and wet_plot.py in order after downloading the project files. Use Python with NumPy 2+, pandas, SciPy, pvlib and matplotlib. For example, run `uv run --with pvlib --with matplotlib --with "numpy>=2" python wet_plot.py` to regenerate the angle plot after the preceding steps.

[Wet sweep](wet.csv) uses four slices per period and 0–100% filling of accessible volume. Each slice uses an isotropic Bruggeman approximation, with Lorentz–Lorenz as a sensitivity check. Assumed lossless refractive indices are 1, 1.333, 1.46 and 1.52 for air, water, silica and glass. The earlier dry calculation used a 3D dielectric tensor. Here use paired wet and dry predictions from the same layered approximation. Solar weighting uses ASTM G173 global irradiance over 400–1100 nm and unpolarized thin-film interference. No scattering, dispersion, drying dynamics or device yield is modeled.

[Depth verification](depth_check.csv) compares 4, 16 and 40 bins per period. Mean surface-fill shifts at 16 and 40 bins agree within 0.001 percentage point at both test angles. [Angle sweep](angle_wet.csv) and [external water control](overlayer.csv) bracket sign changes in five-degree increments and refine each crossing numerically.
