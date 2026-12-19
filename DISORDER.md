# How robust are the isolated cavities?

The 60% void Neovius design is the strongest candidate in this screen. Lower porosity reduced connected paths to glass even when the coating was made thinner to keep the silica volume constant. The 65% design remains a useful control. These simulations measure geometric access. They cannot establish water uptake, corrosion, service life or manufacturing yield.

![Disorder and pinhole comparison](disorder.png)

## Matched variations in wall geometry

Each trial uses a film two periods across in both lateral directions and six periods deep, with periodic sides, an open top and glass below. The base score is the absolute Neovius field from [the 3D study](VOLUME.md). Add a smooth perturbation made from 12 random Fourier modes, normalized to zero mean and unit standard deviation. The stated amplitude is the RMS change in that dimensionless score. It has no calibrated conversion to wall thickness. Reset the threshold for each geometry to preserve target porosity. Reuse the same patterns and top cuts across designs. At large amplitudes some walls can disappear completely.

The table reports how many of 24 patterns had any face-connected path from top to glass, followed by mean accessible fraction of total pore volume. The main grid uses 80 voxels per pitch.

| Amplitude | 60% void | 62.5% void | 65% void |
|---|---|---|---|
| 0.08 | 0/24 · 7.3% | 0/24 · 7.8% | 2/24 · 31.9% |
| 0.12 | 0/24 · 7.4% | 0/24 · 13.1% | 12/24 · 53.8% |
| 0.18 | 0/24 · 10.2% | 1/24 · 24.9% | 19/24 · 67.2% |
| 0.24 | 0/24 · 14.8% | 3/24 · 37.3% | 23/24 · 87.5% |

At 60% void, amplitudes 0.30, 0.36 and 0.42 produced 1, 4 and 12 paths in 24 trials. Those are sampled outcomes, not a universal threshold. At 65% void and amplitude 0.12 the 48-voxel mesh gave 11 paths versus 12 on the main mesh. Weak disorder was more sensitive to resolution. At 0.04 mean access fell from 13.0% to 8.5% on refinement. Eight new patterns at 120 voxels and amplitude 0.12 produced 0, 0 and 6 paths at increasing porosity. This changes both seed and mesh, so it tests the ranking only. The small repeat area does not capture rare defects over a module.

## Equal silica budget and optical trade-off

At fixed thickness the 60% design contains 14.3% more silica per area than the 65% design. With a 25 nm pitch, reducing the 60% design from 150 to 131.25 nm keeps the nominal solid volume equivalent to 52.5 nm of dense silica. The thinner film still had zero paths in 24 trials at both 0.12 and 0.24. At 0.24 its mean accessible fraction rose to 16.7%. The 150 nm, 65% baseline reached 87.5%.

| Ideal geometry | Minimum E / solid E | Dry reflectance at 0° | Dry reflectance at 60° |
|---|---:|---:|---:|
| 65%, 150 nm | 0.142 | 1.116% | 2.862% |
| 62.5%, 150 nm | 0.160 | 1.052% | 2.742% |
| 60%, 150 nm | 0.184 | 1.000% | 2.654% |
| 60%, 131.25 nm | 0.184 | 0.807% | 3.444% |

The 40-voxel bulk stiffness and dielectric estimates describe ideal cells only. Film thickness affects the thin-film interference calculation, not the bulk modulus. The optical model uses dry 400–1100 nm solar-weighted reflection on glass as in the 3D study. The equal-budget coating reflects less head-on and more at 60°. This comparison cannot select the best annual yield.

## Sparse bores

In the 65% film, a cylindrical bore of diameter 5% of a pitch was placed at 32 lateral positions per cut across eight cuts. At one bore per 10 by 10 periods, full penetration raised mean accessible volume from 7.19% to 7.79% while exposing an average of 0.394% of the glass area. For bores stopping at 91.7% of film depth, 75/256 placements still connected to the glass through existing cavities. At 95.8% depth this rose to 153/256. The 80-voxel calculations gave 77 and 155 respectively. This illustrates why to measure both accessible volume and glass contact. The bore is an idealized geometry. At a 25 nm pitch its diameter would be 1.25 nm and continuum liquid access is uncertain.

The sparse model counts newly connected cavity volumes and drilled solid once per bore. It checks that affected cavities stay inside a three-by-three patch, then scales intact area for larger spacings. Direct relabeling verified selected three-pitch cases. Wall variations and bores were tested separately. Their interactions and the effect of defect spacing in larger irregular films remain open.

## Reproduction

Use Python with NumPy 2+, SciPy, pandas, matplotlib and pvlib. Run rough.py, rough_refine.py, rough_stress.py, rough_extreme.py, rough_holdout.py, pinholes.py, margin.py, equal_silica.py and disorder_plot.py in this directory. Example command is `uv run --with pvlib --with matplotlib --with "numpy>=2" python disorder_plot.py`.

[Main results](disorder_summary.csv) · [Fresh patterns](rough_holdout.csv) · [Extreme variations](rough_extreme.csv) · [Bore placements](pinholes.csv) · [Ideal cells](margin.csv) · [Equal-budget trials](equal_silica.csv)
