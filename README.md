# Pore mechanics for photovoltaic cover coatings

Can changing the arrangement of silica at fixed air fraction raise the stiffness of the weakest loading direction while preserving effective refractive index?

This is a separate study from [the optical wear experiments](https://github.com/gogobi-projects/solar-cooling/tree/f3aa16c846062e6042438c88f33fd539f91758b0). Those simulations prescribed the damage. Here the first step is to quantify what the material structure changes mechanically.

## Experimental validation plan

Start with the [lab protocol](LAB_PROTOCOL.md) and [blank 27-coupon run sheet](pilot_blank.csv). Use the [slot-current model and noise worksheet](SENSITIVITY.md) to qualify the readout. The first session checks whether a narrow opening in silica on conductive glass gives a detectable electrochemical signal. No laboratory measurements have been collected. Use the [directional stress study](LOADING.md) to design the subsequent architecture comparison.

## Groove depth and thin walls

With intermediate wall checks, the median shallowest groove connecting the surface to glass was 67% of film thickness for rounded cavities and 44% for FCC spheres on the finer grid. [Groove results and limitations](GROOVE.md) cover eight films per geometry. The grooves are prescribed, so this measures geometric vulnerability only.

## Matched cavity size and stress

Rounded cubes gave lower local tensile stress under compression, while FCC spheres performed better under shear. The predicted paths through thin walls changed with grid placement. [See the paired experiments and wall checks](MATCHED.md) before interpreting the earlier moisture ranking.

## Matched pore comparison

At 60% nominal porosity, two simpler closed-pore structures outperformed Neovius in minimum stiffness and limited geometric access under matched wall variations. Rounded cubic cavities gave the highest through-thickness stiffness of the three. [Read the benchmark and its limitations](BENCHMARK.md).

![Matched structure comparison](benchmark.png)

## Neovius porosity study

At the highest disorder level tested across all three porosities, a connected path from the film surface to the glass appeared in 23 of 24 simulated Neovius films at 65% porosity, 3 of 24 at 62.5%, and 0 of 24 at 60%. More extreme variations opened paths even at 60%. These are geometric simulations. Physical water uptake, wear resistance and field lifetime remain unverified.

![Disorder and pinhole results](disorder.png)

| Study | What it tests |
| --- | --- |
| [Defect tolerance](DISORDER.md) | Wall variations, sparse pinholes and equal silica budgets |
| [Water access](ACCESS.md) | Surface cuts, wet reflectance and external water |
| [Three-dimensional geometry](VOLUME.md) | Directional stiffness, dry reflection and pore connectivity |
| [Two-dimensional pilot](#pilot-result) | Pore shape and lattice arrangement |

## Check the archived results

Run these commands from the project directory with uv. The first checks the included data, code syntax and local links. The second compares the 3D solver with a full periodic assembly. Each study links to instructions for rerunning its simulations.

```sh
uv run --with pandas --with "numpy>=2" python -B verify_results.py
uv run --with pandas --with scipy --with "numpy>=2" python -B volume_check.py
```

## Pilot result

At 65% air fraction, a near-square pore increased axial stiffness by 17.5% relative to a circular pore while lowering minimum directional stiffness by 18.1% on the 80 by 80 mesh. The refractive index changed by about 0.0017. The directions of both mechanical effects persisted across all three meshes. The ranking of circles and mildly rounded squares in the weakest direction changed with resolution. Treat that comparison as unresolved.

| Pore exponent | Effective index | Axial E | Minimum E | Shear G |
| --- | ---: | ---: | ---: | ---: |
| 2 (circle) | 1.1474 | 0.1726 | 0.0296 | 0.00804 |
| 3 | 1.1489 | 0.1961 | 0.0296 | 0.00795 |
| 4 | 1.1491 | 0.1999 | 0.0282 | 0.00754 |
| 8 (near-square) | 1.1491 | 0.2027 | 0.0242 | 0.00642 |

Moduli are divided by the Young's modulus of solid silica. Index is a quasistatic estimate. No optical transmission, fracture, hardness or abrasion rate was calculated.

## Reproduce

Run `uv run --with scipy --with pandas python -B cells.py` to regenerate [cells.csv](cells.csv). The solver uses periodic bilinear quadrilateral elements, 2 by 2 Gauss integration and periodic displacement and electric potential corrections. A square cell contains one centered superelliptical hole. Equal pixel counts preserve porosity, with fourfold rotation to handle ties. A plane-stress calculation uses an assumed solid Poisson ratio of 0.17 and a pore-to-solid stiffness ratio of 1e-6, checked against 1e-8 on the finest mesh. Directional compliance is sampled every degree. The dielectric calculation assumes air and silica indices of 1 and 1.46. These are idealized inputs.

Checks cover homogeneous response, the exact series and parallel dielectric response of a laminate, matrix symmetry, positivity and fourfold dielectric symmetry. Grid refinement tests geometry discretization as well as the numerical solver.

## Circular pore arrangements

The near-triangular layout passed the original screen of at least 10% higher minimum directional modulus and less than 0.005 change in effective index. At 120 pixels per horizontal pitch the minimum modulus rose from 0.03055 to 0.09413 times solid Young's modulus. The horizontal modulus fell from 0.17092 to 0.09413. This is useful for uncertain load directions, with a real cost under horizontal loading.

![Layouts, directional stiffness and paired perturbations](lattice.png)

| Layout and mesh | Minimum E relative to square | Shear G relative to square | Largest index gap | Local stress statistic relative to square |
| --- | ---: | ---: | ---: | ---: |
| Half-row shift, unchanged spacing, 80 | 1.73 | 1.83 | 0.00755 | 0.845 |
| Near-triangular, 80 | 3.06 | 3.58 | 0.00206 | 0.577 |
| Near-triangular, 120 | 3.08 | 3.64 | 0.00190 | 0.553 |

The simple half-row shift failed the optical limit. The subsequent near-triangular geometry uses a half-row shift with row spacing near sqrt(3)/2 times horizontal pitch. Grid heights of 34, 52, 70 and 104 for widths of 40, 60, 80 and 120 approximate this ratio while preserving 65% void area exactly. A 100 by 86 tile was excluded because quadrant rounding changed porosity. Each two-by-two periodic array contains four pores. Normalize the physical area per pore equally across lattices to match equivalent pore radius. The continuum model is scale independent. The pixelated circles differ slightly between grids.

All ten paired trials at width 60 exceeded the stiffness threshold (2.53 to 3.60 times the paired square minimum) and stayed within the index limit (largest gap 0.00380). Seeds 0 through 9 apply the same integer offsets from −2 to +2 pixels per coordinate to each pair. This matches errors as fractions of horizontal pitch. At equal pore area the physical offsets are about 7% larger in the near-triangular layout. These small repeating cells cannot establish manufacturing reliability.

The stress statistic is the largest across 36 loading angles of the 99th percentile of element-average maximum principal stress in solid pixels under unit macroscopic uniaxial tension. It is sensitive to mesh and interface representation. The solver checks that the local average reproduces the effective tensor. It also checks square-cell replication against the pilot. Index gap compares the extremes of the two principal index ranges. Neither broadband transmission nor fracture was simulated.

Run cells.py, stagger.py, triangular.py and compare.py in sequence using the environment above with matplotlib added. See [initial shift](aligned.csv), [refinement](triangular.csv), [perturbed cells](triangular_disorder.csv) and [paired ratios](paired.csv).

Square and triangular perforation patterns already have [published mechanical comparisons](https://fti.neep.wisc.edu/fti.neep.wisc.edu/pdf/fdm1035.pdf). Use this result as a benchmark. The next test should examine three-dimensional connectivity, including aligned channels versus intersecting pores, at matched porosity and effective index. Check out-of-plane loads and optical anisotropy before interpreting this result as relevant to wear.

## Three-dimensional study

See [3D mechanics, reflectance and pore connectivity](VOLUME.md) for the follow-up experiments and reproduction steps.

## Finite-film moisture study

See [water access and optical controls](ACCESS.md) for the glass-backed simulations and the external-water comparison.

## Defect tolerance

[Disorder, sparse pinholes and equal silica budget](DISORDER.md) compares three target porosities.
