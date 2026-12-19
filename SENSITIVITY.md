# Can the assay resolve a scratch-sized opening?

**Check a patterned opening before the full pilot.** A 1 mm long, 1 µm wide slot recessed 150 nm produced about 14.4 nA in this simulation. That is 0.42% of the modeled bare-glass electrode current. The original 5% dense-film screen would allow up to 171 nA in this case. It guards against gross leakage only. Stability of the difference between matched controls matters more than the absolute background.

![Predicted slot currents and required variation](slot.png)

## Before committing the 27 coupons

1. Follow the [lab protocol](LAB_PROTOCOL.md) for the cell and readout. Use the same fixed aperture, range, scan settings, timing and E* throughout. Qualify a dense film with an exposed slot comparable to the intended scratch. Verify slot length, width, continuity and exposed ITO by imaging. Use a larger slot as a troubleshooting control if the intended slot cannot be detected. Passing only the larger opening does not qualify the smaller one.
2. After the initial instrument check, copy [noise_blank.csv](noise_blank.csv) outside the repository. Collect at least six pairs of separate dense-film and sham sites, remounting for every measurement. This adds 12 measurements before Stage 1. Use fresh matched sites on spare witnesses if available. Reverse the order within alternate pairs. Repeated scans of one mounting cannot estimate this variation. Mark qc as yes only for technically acceptable runs. Preserve failed readings and their reasons. Record the same aperture used in the pilot.
3. For each site subtract the supporting-electrolyte current from the probe current in µA. The worksheet tool converts these differences to nA, subtracts sham from dense within pairs and calculates the sample standard deviation of those gaps. Use the larger of that scatter and an independently established positive instrumental floor for the paired difference. Obtain the latter from the facility at the actual settings. A display digit alone does not establish it. Check for drift manually. The floor measures variation rather than a persistent offset.
4. Before Stage 1, compare the observed slot signal above each control with three times that floor. If separation is marginal, improve the assay and requalify. During Stage 1, calculate three paired slot-minus-control gaps across blocks for each of dense, intact and sham. Require positive gaps in every block and a mean gap above three times the larger of its sample SD and the paired floor. Require the original block checks too. If the candidate already passes substantial probe current intact, a patterned opening on the same candidate material may be needed to test incremental access. Plan that as a separate revision.
5. This is a proposed conservative feasibility screen. Three blocks cannot validate a detection limit. A pass distinguishes a known opening from controls. It cannot demonstrate that a negative scratch result excludes a smaller path. A failure means the chosen readout is inconclusive.

Run with standard Python from this folder, replacing uppercase placeholders with measured values and paths. Use the same aperture and µA input convention in both sheets. Never enter the simulated slot current as a measured floor.

```sh
python noise.py NOISE.csv INSTRUMENT_FLOOR_nA
python pilot.py PILOT.csv SCORED.csv
python sensitivity.py PILOT.csv PAIRED_FLOOR_nA SEPARATION.csv
```

The last command takes the number printed by the first. It tests only control separation. The [pilot score](pilot.py) and raw tracks still determine the depth-response analysis. Run each script with `--test` for synthetic checks.

## Model scope and checks

The [calculation](slot.py) represents an infinitely long strip in cross section, multiplying flux per unit length by 1 mm. The bottom of the slot is electroactive. Its walls and the surrounding coated plane are insulating. The ideal reversible one-electron boundary uses equal oxidized and reduced diffusivities with no migration, adsorption, kinetic loss, convection, dependence on surface charge or capacitive background. The 5 nm scenario extrapolates continuum transport and is especially uncertain. A continuous exposed strip is a much more favorable pathway than isolated pores. Finite-length end currents, intact-film transport and real ITO kinetics can change the result.

The aqueous concentration is 0.5 mM and the scan rate 20 mV/s, following the proposed assay. The model cycles from −0.20 to +0.20 V relative to the formal potential at 298.15 K. This span is a simulation input only. Set actual instrument limits with the trained operator. Evaluate the second forward scan at the planar reference peak for a 3 mm circular aperture. A [published FcMeOH electrochemistry study](https://doi.org/10.1021/acs.analchem.7b03121) uses 780 µm²/s as a diffusion coefficient. Here it is a scenario value, not a measurement in our electrolyte. At 500–1,000 µm²/s the coarse 1 µm recessed-slot result spans 9.5–18.0 nA. See also [cyclic voltammetry at band electrodes](https://www.sciencedirect.com/science/article/pii/0022072886870048) and the [silica-on-ITO probe method](https://doi.org/10.1021/acs.langmuir.1c02854).

The finite-volume solver uses backward Euler steps, graded cells, a symmetry plane and distant no-flux boundaries. It checks mass balance, the reversible planar first peak and peak position. The fine planar peak differs from the analytic current by 0.11%. Doubling spatial and time resolution changed recessed currents by less than 0.75%. Doubling the outer-domain parameter had negligible effect. These checks address numerical error only.

Reproduce [the table](slot.csv) and graph with `uv run --with scipy --with pandas python -B slot.py` and `uv run --with pandas --with matplotlib python -B slot_plot.py`.
