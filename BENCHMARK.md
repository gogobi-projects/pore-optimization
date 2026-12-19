# Does Neovius outperform simpler pores?

For this screen, advance rounded cubic cavities and retain face-centered cubic (FCC) spheres as a reference. The rounded design gives up 1.3% in minimum modulus compared with FCC spheres and gains 50% through the thickness. Both have lower simulated moisture access than Neovius under the strongest matched variations. These are idealized geometric controls. No commercial coating or experimental sample was tested.

![Stiffness and access comparison](benchmark.png)

## Dry reference structures

| Geometry | Actual void fraction | Minimum E | Through E | Reflectance 0° | Reflectance 60° |
| --- | ---: | ---: | ---: | ---: | ---: |
| Spherical cavities, FCC | 59.90% | 0.1952 | 0.1952 | 0.999% | 2.651% |
| Rounded cubic cavities | 59.99% | 0.1927 | 0.2929 | 1.000% | 2.653% |
| Neovius | 60.10% | 0.1852 | 0.2335 | 1.003% | 2.658% |
| Straight triangular channels | 60.00% | 0.1278 | 0.4000 | 1.052% | 3.045% |

[Ideal-cell results](benchmark.csv) use the [3D solver](VOLUME.md) and normalize Young's modulus to solid silica. FCC places spherical cavities at corners and face centers. Rounded cubes use one fourth-power superellipsoid per cubic cell. Straight channels are open through the film and serve as a mechanical and optical reference only. Their axial modulus equals the solid fraction in this model. The two markers coincide for FCC. Stiffness cannot establish fracture or scratch resistance.

All three mesh pairs gave the same ordering in minimum modulus. The finest cubic grid has 48 voxels per period. The triangular channel grid has 96 per pitch. In a [bias check](benchmark_bias.csv) at 40 voxels per period Neovius had the most solid material and still ranked behind both closed controls. The optical spread among the closed structures was below 0.007 percentage points at both angles on the finest mesh. Do not infer an optical winner from that margin. The calculation assumes a lossless dry 150 nm layer on glass and solar weighting over 400–1100 nm.

## Matched wall variations

The earlier [disorder amplitude](DISORDER.md) depends on the Neovius equation. To compare geometries we convert each geometry's scalar field to percentile ranks within an ideal unit cell. We perturb these ranks with the same smooth noise field and readjust the threshold to fix porosity at 60%. The three rank amplitudes of 0.03, 0.06 and 0.09 moved the solid–air boundary enough to switch approximately 2.4%, 4.8% and 7.2% of all voxels respectively. These amplitudes use a different scale from the earlier sweep.

The [16 paired patterns](benchmark_access.csv) cover eight surface cuts, two by two lateral cells and six periods through the thickness. At the highest amplitude, mean top-accessible fractions were 9.64% for FCC, 9.65% for rounded cubes and 31.41% for Neovius. FCC had lower access than Neovius in 16/16 pairs and rounded cubes in 15/16. Only Neovius seed 6 formed a top-to-glass path. One event is insufficient to estimate leak probabilities.

Repeating the first eight patterns at 96 versus 64 voxels per pitch gave mean accessible fractions of 9.60% versus 9.59% for FCC, 8.82% versus 8.82% for rounded cubes and 39.89% versus 39.63% for Neovius. Both controls beat Neovius in all eight pairs on both grids. These are repeated patterns, not additional trials.

Holding cell pitch and porosity fixed leaves cavity size, number, interfacial area and local wall displacement unmatched. The access test checks geometric connectivity only. The elastic and optical calculations use undisturbed geometries. The next discriminating test is to match pore size or specific interface area and then evaluate local stress and connectivity on the same perturbed films.

## Reproduction

Run benchmark.py, benchmark_bias.py, benchmark_access.py, benchmark_plot.py and volume_check.py in this directory using Python with NumPy 2+, pandas, SciPy, pvlib and matplotlib. For example, run `uv run --with pandas --with matplotlib python -B benchmark_plot.py` to check paired outcomes and recreate the graph from the archived files. The full periodic check includes the new controls. [Summary data](benchmark_summary.csv) are for the 64-voxel sweep.
