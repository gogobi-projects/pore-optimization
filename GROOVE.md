# When does a surface groove connect to glass?

**Rounded cavities tolerate the deepest prescribed grooves in this screen.** This is a geometric comparison. It does not establish the load required to create a groove, whether liquid enters a connected void, or whether a real film prevents corrosion.

![Groove depth versus geometric access to the glass](groove.png)

## Eight paired films per geometry

Each simulated film has 60% void volume. The [matched-size study](MATCHED.md) defines the geometries and the common high-disorder patterns. This comparison matches the nominal mean cavity volume, including the six tiny Neovius cavities. The dominant Neovius cavities are larger. We did not repeat the separate large-cavity matching scenario here.

For a nominal 200 × 200 × 150 nm sample, cut one 5 nm wide rectangular groove spanning either horizontal axis. Each starting position is a separate trial on the same original film. The first-path depth is the shallowest cut anywhere that produces a continuous void from air to glass. An existing path counts as zero. A position fraction averages overlapping locations and both orientations. These are not independent samples or failure probabilities.

| Geometry | Median first depth, finer grid | Range | Positions connected at 50% depth | At 75% depth |
| --- | ---: | ---: | ---: | ---: |
| Rounded cubes | 67.3% | 52.1–89.6% | 0% | 14.2% |
| Face-centered cubic spheres | 44.4% | 27.5–60.4% | 23.9% | 84.2% |
| Neovius | 1.0% | 0–32.5% | 82.9% | 99.6% |

Four of eight Neovius films were already connected on the finer grid. The 1.0% median lies between zero and the next observed value of 2.1%. Rounded cavities had a deeper first path than spheres in seven of eight paired films. In seed 3 the order reversed. [Per-film results](groove_summary.csv) include the median over positions as a separate statistic.

## Thin walls and checks

- The original [coarse](size_30.csv) and [finer](size_40.csv) masks use 30 and 40 samples per rounded pitch. Keep the mask and check every face-neighbor link at one quarter, one half and three quarters of its length. Use the continuous geometry with a rank lookup from a 200-per-pitch reference cell, linear interpolation of the disorder field, periodic sides and a blocked glass boundary. A failed probe removes that link. This resolves some false connections but cannot add missed openings between grid lines.
- With these checks, mean accessible pore volume before damage was 9.0% and 8.8% for rounded cavities, 19.1% and 19.1% for spheres, and 36.3% and 36.5% for Neovius. In particular the previous coarse rounded result of 54.9% is unreliable. [Shifted sampling](shifted_groove.csv) at coarse resolution recomputes the mask and probes from the dense reference. Median first depths were 65.6%, 44.7% and 0%, respectively. Shifted sampling also changes threshold calibration. The three comparisons share seeds.
- [Additional probes](probe_check.csv) on seed 0 left first depths unchanged from four to eight subdivisions in all three designs. The check is deliberately limited to one seed. The numerical ranking still needs independent microstructure data.
- The cut opens all connections incident to excavated voxels. A new path occurs when its floor or side touches a pore already connected to glass, or the groove cuts through. Flooding from the bottom once yields a threshold for each one-voxel line. Taking the minimum over neighboring lines models wider grooves. A separate sparse graph calculation reproduced the thresholds in 3,696 explicit small-grid cut tests with periodic sides and blocked links.

## Reproduction

Run groove.py, groove_check.py and shifted_groove.py using Python 3.13 with NumPy, SciPy, pandas and Numba. For example, use `uv run --python 3.13 --with numba --with pandas --with scipy python -B groove.py`. The [coarse](groove_30.csv) and [finer](groove_40.csv) archives store line thresholds in voxel layers. Subdivision 1 skips probes, 2 uses the midpoint and 4 is the primary comparison. Rebuild the fixed-width results with `uv run --with pandas --with matplotlib python -B groove_plot.py`.

Next, test finite scratches and vary the slide direction relative to pore rows. For experiments, measure actual groove dimensions and probe penetration separately from scratch force. The [ideal-cell stress results](MATCHED.md) favor spheres under pure shear, so damage creation could reverse the ranking.
