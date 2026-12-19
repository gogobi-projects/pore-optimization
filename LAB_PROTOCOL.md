# Lab notebook • Scratch depth and access through silica on glass

**Status — proposed pilot, revision 2.** No samples have been made or tested here. Save a dated copy before starting. The [blank run sheet](pilot_blank.csv) contains assignments only. Record operator, facility, experiment date, specimen source, methods revision and raw-data directory in the run log.

## Decision to make

Can a scratch in a nominally 150 nm silica film increase transport of a dissolved electrochemical probe to the buried interface before the groove visibly cuts through? A positive result establishes a useful measurement. It cannot identify an individual water path or prove a pore-shape ranking.

Use indium tin oxide (ITO) coated glass as a conductive witness substrate. Use matching plain glass witnesses for optical measurements. The ITO interface can change adhesion and fracture behavior. Ordinary porous silica can establish assay sensitivity. Testing the computational ranking requires verified three-dimensional architectures.

## Start at UNT

- Ask [Dr. Chyan's Interfacial Electrochemistry and Materials Research Laboratory](https://cos.unt.edu/chemistry/iemr.html) about the three-electrode assay, masking, ITO compatibility and access to coated coupons.
- [UNT Tribology](https://research.unt.edu/ammpi/tribology/facilities.html) lists KLA nanoindentation and scratch testing. Ask about lateral-force calibration, shallow tracks in 150 nm films, available tips and compatible coupon dimensions.
- [UNT Materials Research Facility](https://mrf.research.unt.edu/tools-instruments.html) lists AFM and variable-angle ellipsometry. Ask about residual groove profiles and thickness maps.

Instrument availability, training, fabrication capability and booking have not been confirmed. Use the facility's approved operating, chemical handling, sample acceptance and waste procedures. Have a trained operator approve the fixture, tip, load range, solutions and potential limits before running. This is an exploratory method. [ASTM C1624](https://store.astm.org/c1624-22.html) describes ceramic coating scratch testing and the importance of tip geometry and load. No standards compliance is claimed.

## Stage 0 — one feasibility session

1. Obtain spare bare ITO, dense silica on ITO, dense silica on ITO with a patterned opening, and a porous silica witness. Start with existing films if possible. Ask the film provider for composition, deposition and cure records. Use a masked strip to preserve an electrical contact outside the wetted area. Confirm continuity before and after scratching. Keep the contact, edges and reverse face dry.
2. Agree on one cell opening and track length. A starting layout is a 3 mm diameter gasket centered on a 1 mm track. Verify the gasket clears both track ends. Photograph the aperture with a scale. Test for leakage around the gasket. Bare controls use the same opening.
3. Under operator supervision, make separate single-pass test tracks on sacrificial films using a calibrated diamond tip. Record tip ID, measured radius and shape, speed, normal and lateral force traces, environment and cleaning history. Start at the lowest stable load and increase on fresh tracks within the approved range. Use an initial speed of 10 µm/s if supported. Stop increasing when substrate damage or large spalls appear. Determine the required loads empirically for each film. Do not transfer force settings from the dimensionless stress calculation.
4. Measure residual profiles as described below. Choose fixed loads that bracket 25%, 50% and 75% of local thickness. Check for drift on a second spare coupon. If the tool cannot resolve these depths, report its usable range and revise the targets before starting the blocks.
5. Test the detector with dense silica and a known opening exposing ITO. Prefer a patterned slot matching the length and approximate width of a measured track, prepared by the facility. Inspect the exposed ITO and measure slot area. A whole bare electrode alone cannot establish sensitivity to a narrow track. If even the matched opening is undetectable, shrink the wetted area or use a localized electrochemical cell and repeat qualification. If the intact porous reference responds like bare ITO, it has little dynamic range for a scratch assay. Seek a less permeable film.

**Stop here if the controls cannot be separated.** Do not order custom architectures until the method works. A matched window is still a much larger opening than a single nanoscopic path. A negative assay cannot exclude isolated channels.

## Stage 0B — verify control separation

Follow the [sensitivity study and calibration instructions](SENSITIVITY.md) before allocating the full pilot. Use the [six-pair worksheet](noise_blank.csv) for 12 additional measurements on fresh sites, with a new mounting each time. The proposed 1 µm exposed slot could give less than 0.5% of the bare current. Establish a measured floor for paired differences and check a slot matching the target. The 5% background limit below only screens gross leakage.

## Stage 1 — 27 independent coupons

Use three independent preparation blocks, preferably different coating batches tested on separate days. Each block has nine coupons. If all coupons share a batch, label results as within-batch repeatability. Use the [randomized order](pilot_blank.csv) with bare ITO at the start and end. Keep the treatment key separate from the analyst reviewing images and traces.

| Run-sheet role | One coupon per role per block | Purpose |
| --- | --- | --- |
| bare_start, bare_end | Bare ITO | Normalize current and detect drift |
| dense | Dense silica with no intended openings | Check leakage and background |
| window | Dense silica with the measured open slot | Check small-feature sensitivity |
| intact | Unmodified candidate film | Detect pre-existing access |
| sham | Candidate, same mounting and imaging with tip lifted | Handling baseline |
| d25, d50, d75 | One candidate coupon per target, one track each | Depth response |

Copy the blank CSV outside the public repository before entering any lab data. Use coupon codes for filenames. Keep raw curves and images with instrument metadata. Record failures, deviations, pH, temperature, reference type, gasket diameter, time since scratch and timing of solution changes in notes or linked logs. Never replace a rejected run without retaining its record.

### A. Measure and damage

1. Before scratching, map thickness at five locations by ellipsometry using an independently measured bare-substrate optical model. Cross-check on a film step or cross section. Save fit residuals and uncertainty. Measure roughness and photograph defects. Use the local thickness in the track region. Mark the sample axis. In a random film, call it the stage axis.
2. Apply one constant-load pass to the assigned coupon. Log normal and tangential forces separately. Record sliding direction and median forces over the central 80% of the track. Also save abrupt changes and their positions. Recheck the tip and a reference surface between blocks.
3. After a fixed recovery interval, proposed 10 minutes, acquire AFM or calibrated profilometer sections at 10%, 30%, 50%, 70% and 90% of track length. Level against intact shoulders outside pile-up. Record depth from that plane to the floor, width, cracks and spallation. Save every section. Use their median for depth_nm and width_um, and record the maximum depth in notes. If the probe cannot reach the floor, classify depth as unresolved and obtain a suitable cross section.
4. Inspect the entire track for breakthrough and delamination. Record exposed_ito, crack and spall as yes, no or uncertain. Separate direct ITO exposure from possible transport through remaining film. Treat even one resolved breakthrough as a direct-exposure case. Check the ITO connection again. Do not quietly drop damaged coupons. Flag uncertain cases and keep them out of mechanistic claims.

### B. Measure probe access

This assay adapts the [published silica-on-ITO cyclic voltammetry method, Film Characterization section](https://wrap.warwick.ac.uk/id/eprint/162955/1/acs.langmuir.1c02854.pdf#page=3). Timing, scan settings, acceptance limits and scratch design below are proposed pilot choices.

1. Use the coated ITO as working electrode, platinum gauze counter and Ag/AgCl reference. The paper used a 4 M KCl reference fill. Record the actual reference. Use lab-prepared 0.1 M sodium nitrate supporting electrolyte and a second solution containing 0.5 mM ferrocenemethanol in that same electrolyte. Check the solution identity and expiry with the operator.
2. On a spare bare electrode first, establish an approved stable potential window enclosing the probe oxidation and return wave with no interfering substrate reaction. Start at 20 mV/s. Record potential bounds versus the actual reference and the oxidation peak potential E* from the second forward sweep. Freeze E*, the window, scan rate, sampling interval, solution volumes and temperature target for all three blocks. Check the electrolyte blank. Do not select a new peak separately on each coated specimen.
3. Mount the coupon in the same gasket. Check for bubbles and leaks. Equilibrate 120 s in supporting electrolyte and collect three cycles. Without moving the gasket, exchange the solution with three cell volumes of probe solution. Equilibrate another 120 s and collect three identical cycles. Use fresh aliquots and the same exchange sequence throughout. Keep all curves. Log the second forward-sweep current at E* in µA for each solution, with oxidation positive. Use the same interpolation rule throughout. Repeated cycles do not add independent coupons.
4. Check for reference drift, current clipping, unstable baselines, gasket bypass, loss of electrical contact and visible damage outside the test region. Enter control_ok as yes only if technical checks pass. A real material failure is an observation, not a technical exclusion. Mark failed measurements and document why. Do not impute missing currents as zero.

### C. Score and interpret

Use Python 3 from the project directory. These commands create new output files and leave the template intact.

```sh
python pilot.py --test
python pilot.py /path/to/completed.csv /path/to/scored.csv
```

The script requires a complete 27-row pilot. For incomplete blocks preserve the raw file, report missing observations and repeat the failed block separately. The score is the probe-minus-electrolyte current per wetted area divided by the mean of the two bare controls in that block. Report normalized response and the difference from sham. This is a transport signal, not a fraction of wetted pores. A diffusion field around a small opening need not scale with area.

Provisional block checks require bare-control drift at most 15% of their mean, absolute dense-film response at most 5% of the reference, a matched window above dense, intact and sham controls, and technical checks passed throughout. Run the [paired separation check](SENSITIVITY.md) with sensitivity.py and review the traces manually. Treat unresolved separation as inconclusive even if the automated screen passes.

Plot each block's sham-adjusted response versus **measured** depth divided by local thickness. Mark breakthrough, cracks and delamination separately. Show individual points and block differences. With three blocks this is a pilot for variance and detection limits. Do not claim a universal critical depth. A rising signal restricted to exposed ITO supports direct breakthrough. A reproducible rise before verified exposure motivates cross-sectional imaging to find cracks or connected cavities. Repeat with independently prepared films before drawing mechanistic conclusions.

## Stage 2 — architecture test

Proceed only with verified geometries. Target 150 nm films at 60% void fraction. Compare rounded cubic cavities and face-centered cubic spherical cavities, with Neovius optional. Verify thickness, solid fraction, cavity-size distribution, connectivity, wall thickness, surface chemistry and orientation using matched witnesses, cross-sectional microscopy and suitable 3D reconstruction. The [model's cavity-size caveat](MATCHED.md) matters. A generic sol-gel coating cannot establish an architecture comparison.

Use the pilot variance to plan independent batch replication. Randomize architecture, direction and load within blocks. Test tracks parallel to a pore row and at 45° on separate specimens. Compare at both equal applied load and equal measured residual depth. Record the lateral-to-normal force ratio as a separate instrument reading. The [loading study](LOADING.md) uses bulk stress ratios. A calibrated contact model is needed to relate these quantities.

The computational groove is 5 nm wide in a 200 nm periodic field. A millimeter laboratory track can intersect many more defects. Rerun the geometry comparison with the actual measured widths, lengths, tip profile and defect statistics before comparing thresholds. For optical validation, measure dry and controlled-humidity spectra on matching plain-glass witnesses using an illuminated area appropriate to the damaged patch. A single narrow track can be invisible to a large optical spot. Include an external-water control as described in the [access study](ACCESS.md).
