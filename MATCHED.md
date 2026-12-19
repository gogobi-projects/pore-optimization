# Cavity volume, thin walls and local stress

Keep rounded cubic cavities and face-centered cubic (FCC) spheres in the next comparison. **There is no single mechanical winner.** Rounded cavities have the lowest upper-tail tensile stress under compression and combined loading. Spheres lead under pure shear. The moisture ranking depends on whether the grid resolves thin walls.

![Stress factors and water access](matched.png)

## Local stress under unit loads

The [periodic calculations](stress.csv) use the ideal 60% void structures in [the original benchmark](BENCHMARK.md). Multiplying all lengths by the same factor preserves dimensionless linear elastic response under prescribed macroscopic stress. We can therefore reuse the bulk cells at different pitches. This does not hold for fracture, finite films or contact stresses.

Values are the 99th percentile of maximum principal stress across solid elements, normalized by applied stress magnitude for single-component loads. Combined loading uses unit normal compression plus 0.3 shear. Lower values indicate fewer high tensile stresses in this statistic.

| Load | Rounded | FCC | Neovius |
| --- | ---: | ---: | ---: |
| Through-thickness compression | 0.66 | 2.72 | 1.24 |
| Compression plus shear | 1.23 | 2.89 | 1.91 |
| Through-thickness tension | 4.78 | 6.93 | 5.00 |
| Face diagonal tension | 7.50 | 7.20 | 6.81 |
| Body diagonal tension | 5.48 | 5.82 | 7.96 |
| Pure shear | 9.96 | 7.34 | 8.95 |

All three grids (32, 40, 48) agree on the leader for compression, combined loading and shear. Some tensile rankings switch. The finest values above use element-average stresses, mirror-related shear signs and the homogenized compliance. Checks recover unit stress in dense silica, the applied volume-average stress and the original axial modulus. Local peaks near voxel corners remain mesh-sensitive. No failure stress or abrasion life was calculated.

## What matching pore size means

At 25 nm reference pitch the film would be 200 × 200 × 150 nm. The primary comparison uses 8 rounded, 5 FCC or 4 Neovius periods across the same width. Each periodic cell contains 1, 4 or 8 air components respectively on the primary grids. This matches nominal mean volume per cavity within 2.4%. A 60% void fraction is enforced in perturbed films. Pitch and surface cut can leave slight differences in pristine films.

Two Neovius cavities hold over 99.9% of pore volume. Counting the six tiny pockets as equal cavities is misleading. A second test matches the large cavities to within 3% by using six lateral repeats and a pitch near 1.26 times the rounded pitch. The width shrinks by 5–6.25%, with lateral resampling of the noise. At grid 50 only the two large cavities are resolved. This secondary comparison is approximate.

The first eight perturbations use the same continuous noise and rank amplitude 0.09 as the earlier benchmark, now on a larger area. About 7.2% of voxels change phase. The smaller original repetitions used a different domain and noise spectrum. Differences between experiments cannot be attributed solely to size.

## Numerical sensitivity changes the conclusion

| Design or check | Coarse access | Finer access | Paths to glass, coarse / finer |
| --- | ---: | ---: | ---: |
| Rounded, original sampling | 54.9% | 15.5% | 7/8 · 1/8 |
| Rounded, shifted sampling | 8.9% | 8.8% | 0/8 · 0/8 |
| Rounded, wall check | 10.7% | 10.0% | 0/8 · 0/8 |
| FCC | 19.1% | 19.1% | 0/8 · 0/8 |
| Neovius, mean volume | 38.2% | 37.5% | 4/8 · 4/8 |
| Neovius, large cavities | 41.3% | 77.9% | 5/8 · 8/8 |

[Paired results](paired_size.csv) use 30 and 40 samples per rounded pitch. Shifting sampling from voxel centers to corners places samples on lateral wall centers and recomputes discrete ranks. The [wall check](wall.csv) retains the original voxels and inserts connectivity tests at the separating planes. For a unit cube the smallest continuous rank at a rounded-pore wall equals the volume of the fourth-power ball of radius one half, about 0.81025. Using that minimum everywhere on the plane deliberately admits some questionable passages. With linearly interpolated noise, no sampled glass path survives. This supports a sampling artifact but does not establish impermeability. The other geometries have not undergone equivalent wall checks.

The next test should refine interfaces adaptively on all three geometries and couple local stress and pore access on the same damaged specimens. Physical water entry, trapped gas and molecular transport remain unmodeled.

## Reproduce

Use the Python environment in the project README with NumPy 2+, pandas, SciPy and matplotlib. Run stress.py, size_match.py, major.py, registration.py, wall.py and matched_plot.py in sequence. The main size study stores 16 coarse and eight finer seeds. The paired summary uses only seeds 0–7. The larger-grid runs can require substantial RAM. Recreate the graph from saved data with `uv run --with pandas --with matplotlib python -B matched_plot.py`.
