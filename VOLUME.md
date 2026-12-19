# Three-dimensional silica coatings

**Key finding.** Near 67% void fraction, the modeled Neovius sheet changes from isolated air cavities to two connected air networks. This creates a way to test whether pore access affects optical stability under humidity. A real film can expose cut cavities at its surfaces. The periodic model cannot establish moisture exclusion or wear life.

![Three-dimensional geometry and optical trade-offs](volume.png)

## What survived the move to 3D?

Minimum directional Young's modulus is 3.05 times higher for near-triangular channels than square ones at 65% porosity. Both layouts have the same through-thickness modulus. The original >10% minimum stiffness and <0.005 index-change targets hold for this channel comparison on both finer grids, comparing corresponding principal axes.

The sheet designs were an exploratory follow-up. The 65% Neovius sheet delivers another 57% in minimum stiffness over triangular channels while sacrificing 44% through the thickness. It **fails** the index screen. At 67.5% void the in-plane indices are close, but through-thickness index still differs by 0.033. No full index match is claimed. At the higher porosity the minimum stiffness of I-WP and Neovius is too close to rank reliably.

| Model | Void % | Min E | Through E | In-plane index | Normal R | R at 60° |
|---|---:|---:|---:|---:|---:|---:|
| Square channels | 65.00 | 0.0304 | 0.3500 | 1.1474 | 1.213% | 3.372% |
| Triangular channels | 65.00 | 0.0926 | 0.3500 | 1.1486–1.1495 | 1.199% | 3.327% |
| Neovius sheet | 65.01 | 0.1457 | 0.1958 | 1.1601 | 1.117% | 2.864% |
| Neovius sheet | 67.51 | 0.1224 | 0.1769 | 1.1485 | 1.204% | 3.034% |
| I-WP sheet | 67.51 | 0.1229 | 0.1449 | 1.1480 | 1.208% | 3.043% |

E is relative to solid silica. R is front-surface power reflectance. The geometric models are idealized cosine level sets. The silica sheet is a band around zero level, so physical wall thickness varies. Elasticity and conductivity of periodic surfaces have [prior literature](https://experts.illinois.edu/en/publications/effective-conductivities-and-elastic-moduli-of-novel-foams-with-t/). The comparison does not establish novelty.

## How close are the air passages to closing?

With a, b and c the cosines of the three periodic coordinates, the Neovius pores occupy |3(a+b+c)+4abc| above a threshold. The field has a saddle at a=1, b=c=−0.75 with value 0.75. Sampling above this level gives roughly 67.1% air on the 160 and 200 grids. The [connectivity sweep](neck.csv) directly checks periodic paths using face neighbors and net translations around loops. Eight isolated air regions persist at 65% on every grid. At 67.5%, grids 60 and 80 still report isolated regions, but 100, 120, 160 and 200 find two networks spanning all three axes. Resolution matters near the transition. The finest mechanical grid is only 50 for Neovius, so small passages remain a numerical uncertainty.

## Reproduction and checks

Run volume.py, adjusted.py, volume_check.py, connectivity.py, neck.py, reflection.py and volume_plot.py in order from this directory. Use Python with numpy>=2, scipy, pandas, pvlib, matplotlib and scikit-image. Example command for the mechanical sweep is `uv run --with scipy --with pandas python -B volume.py`.

- [Mechanical sweep](volume.csv) and [additional meshes](adjusted.csv) use periodic trilinear elements with eight-point integration and symmetry planes. Void elements carry zero stiffness. Solid Poisson ratio is 0.17. Subwavelength dielectric constants are 1 and 1.46 squared. Straight channels use one element through the invariant axis. Complete shells of tied voxels preserve cubic symmetry at a small cost in porosity accuracy.
- Checks include dense silica, a dielectric laminate, axial channel identities and 2D dielectric agreement. A separate full-periodic assembly using the same element routine agreed within 1e-8 on five small cubic geometries. A 50,000-direction sweep verified the directional compliance extrema on those cells. These are numerical checks only.
- [Reflectance](reflection.csv) uses one 150 nm lossless film on semi-infinite glass of index 1.52. Fresnel interference uses principal dielectric axes, unpolarized light and the average of the two principal incidence planes. The spectrum is ASTM G173 global irradiance from pvlib over 400–1100 nm. Checks include zero thickness and matched glass. No scattering, finite pore scale, dispersion, substrate coupling in elasticity, cracking or module energy is modeled.

## Next experiment

Test whether the connectivity change produces a measurable wet optical response. Cut finite films at multiple heights and label pores accessible from the air side with glass blocking the back. Compare dry and partially or fully filled accessible regions, including an I-WP control. Quantify sensitivity to thickness, pore pitch and defects. A connected path alone says nothing about condensation kinetics. Keep mechanical strength and scratch resistance separate from stiffness.
