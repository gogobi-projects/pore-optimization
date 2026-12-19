# Compression, shear and direction

**Prediction for a controlled test.** At a bulk shear-to-normal stress ratio of 0.60, the lower tensile stress switches from face-centered cubic (FCC) spheres for loading along the cell axis to rounded cavities for loading at 45°. All three meshes reproduce that ordering of the 99th percentile. The effect depends on the statistic, orientation and load mix. It is a reason to measure direction in the [lab protocol](LAB_PROTOCOL.md).

![Shear loading sweep](loading.png)

| In-plane shear direction | Rounded cubes | FCC spheres | Neovius |
| --- | ---: | ---: | ---: |
| 0° | 3.82 | 3.49 | 3.92 |
| 45° | 2.52 | 3.54 | 4.48 |

The table shows the finest-grid 99th percentile of maximum principal stress in solid elements, divided by applied normal compression, at ratio 0.60. Rotation reduces this statistic by about 34% for rounded cavities. Absolute values vary with grid spacing. The plotted lines connect discrete simulations. The highlighted ratio was selected after inspecting the sweep and needs independent validation.

## Reproduction

Use the [periodic elasticity calculation](MATCHED.md) with nominal 60% porosity. Impose normal stress σzz = −1 and shear components σxz = r cos θ and σyz = r sin θ with all other applied components zero. Sample nine ratios from 0 through 2 and five angles at each of three resolutions for three structures. Check that a doubled input doubles the stress, quarter-turn symmetry is preserved and the archived compression and combined results are recovered. [All 405 cases](loading.csv) include the 95th, 99th and 99.9th percentiles. The graph shows two directions up to ratio 1.

Run `uv run --with scipy --with pandas python -B loading.py` and `uv run --with matplotlib --with pandas python -B loading_plot.py` from the project directory.

## Limits of inference

In linear elasticity, multiplying the normal stress by a positive factor scales the local stresses equally at fixed angle and ratio. The normal_scale column is the reciprocal of the 99th percentile factor. If a common local tensile threshold were assumed for this percentile, multiplying it by normal_scale would give a nominal compression scale. There is no measured failure threshold here. This is a bulk stress screen without a moving tip, crack growth, disorder, residual stress or substrate interface. A force reading cannot be converted into this stress ratio without calibrating the contact field. Do not multiply the elastic result by the [prescribed groove depths](GROOVE.md) to predict scratch force.
