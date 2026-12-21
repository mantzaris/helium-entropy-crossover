# PHYS | How energy resolution moves the phonon-roton crossover in helium-4

Phase 2, investigation 2 of 2. Execution brief for Codex Desktop. All paths are relative to the repository root unless absolute.

**Central question.** At a specified energy resolution, when does the strongest roton-region concentration of thermally occupied modes overtake the phonon-region concentration? Can dispersion geometry predict that temperature and its changes with resolution and pressure? Which parts survive a realistic measurement model?

**Independent contribution sought.** Define a crossover without an arbitrary histogram origin, derive conditions for a single crossing, and test a quantitative prediction for its location and uncertainty. Separate mode occupation, thermodynamic response and instrument intensity. This study must stand if all inverse-entropy optimization and every learned score are removed.

**Do first.** Start the search for independent data and source provenance while building the reference integration and analytical fixtures. Preserve the adverse phase 1 comparison. All new formulae below are targets for derivation and falsification, not established findings of this project.

| Deliverable | Required location |
|---|---|
| Independent study root | `studies/physics/` |
| Main research report | `studies/physics/report/PHYSICS_FINDINGS_REPORT.pdf` |
| Full derivations and computational evidence | `studies/physics/report/PHYSICS_TECHNICAL_APPENDIX.pdf` |
| Working sources | `studies/physics/report/src/` |
| Evidence index | `studies/physics/results/PHYS_claims.csv` |
| Label scheme | `PHYS-T01` for analytical results, `PHYS-E01` for experiments, `PHYS-F01` for figures, `PHYS-A01` for appendix items |

## Operating instructions for local Codex

Work from `/home/meow/Documents/repos/helium-entropy-crossover` on `main`. Verify the origin against [mantzaris/helium-entropy-crossover](https://github.com/mantzaris/helium-entropy-crossover). The authors have commissioned **two independent investigations**. Complete the research, implementation, checks, figures and reports in this file. A run ending with a proposal, empty scaffolding or a collection of plots is incomplete. A well-supported negative result is a valid research conclusion. Never manufacture a second paper.

### Read and preserve the existing investigation

1. Read applicable `AGENTS.md`, `README.md`, `docs/status.md` including the last entries, `docs/decision.md` and `docs/deviations.md`. Record local and upstream revisions, existing edits, private files, data access and free disk space.
2. Read `plan/HELIUM_RESEARCH_PLAN.md` then `plan/HELIUM_COMPUTATIONAL_PLAN.md` for phase 1 definitions. Read `docs/protocol.md`, `docs/reproduce.md`, `docs/prior_work.md`, `data/manifest.csv`, `results/protocol/locked_protocol.json` and `results/claim_matrix.csv`. Read `report/HELIUM_FINDINGS_REPORT.pdf` and the pertinent proofs, controls and limitations in `report/HELIUM_TECHNICAL_APPENDIX.pdf`. Editable sources are under `report/src/`.
3. For a combined assignment, read `plan2/01_INVERSE_ENTROPY_MATHEMATICS.md` then `plan2/02_HELIUM_SPECTRAL_PHYSICS.md` before coding. This read order does not impose a scientific dependency. In a single-track run proceed even if the other plan is absent. Phase 2 governs new work. Preserve the old locks, failed predictions and definitions exactly.
4. Locate authorized inputs using `HELIUM_SOURCE_ROOT`, normally `$HOME/Documents/Latex/RafaelDomenikosResearch`. Read `concepts/notes.txt` and `concepts/helium_generative_entropy_rebirth_note.pdf` for Rafael's motivation. Check `concepts/histogram_pressure_temperature.html`, `mynotes/Helium_merit_checks`, `.external/public/` and `.external/rafael-helium` against the manifest as applicable. The upstream [Domenikos release](https://github.com/RDomenikos/Generative-Entropy-Superfluid-Helium/tree/601f6a6472ff1352e9b9ebb0dae6ba6842c641d9) is pinned. Keep source files and private correspondence local. Missing inputs block only the claims that require them.
5. Verify the baseline using read-only checks or an ignored, isolated export under `runs/plan2/`. Inspect legacy entry points for writes before invoking them. Follow `docs/reproduce.md` for the appropriate level, including `scripts/verify_sources.py` when inputs exist and `scripts/check_assessment.py` when the full packet exists. Do not edit existing reports, release inventories or original data. Never run a legacy writer over the validated checkout. Do not recreate old locks, adjust old cutoffs, refit everything or overwrite phase 1 products. Log checks, mismatches and their implications.

All previous temperatures, the five reserved pressures (1.25, 3.75, 7.50, 12.50 and 17.50 atm), archived external comparisons and released assessments are seen evidence. A changed observable on the same source is a new analysis of familiar data. Reserve the term independent experimental validation for genuinely independent measurements with an appropriate observation model.

### Order of work when both studies are assigned

Run a single shared inventory. Start the external source search early, then work on the MATH exact examples and PHYS analytical fixtures. Freeze the two protocols separately. Alternate independent milestones so that a slow solver, a source request or a missing viewer does not stall both reports. Save the first verified report as soon as it is ready. Finish the second study even if the first is already publishable. Keep a short log of what was reused and what was computed afresh.

### Git, compute and resumption

```bash
cd /home/meow/Documents/repos/helium-entropy-crossover
git status --short --branch
git branch --show-current
git remote get-url origin
git log -5 --oneline --decorate
git fetch origin main
git rev-list --left-right --count HEAD...origin/main
git log --oneline --stat origin/main..HEAD
git diff --cached --stat
```

- Use only `main`. Never create a branch or worktree, force-push, reset, rewrite unpublished history, discard changes or include unrelated staged files. If on another branch, protect the working tree and resolve the mismatch before editing. A failed fetch leaves remote status unverified. Continue local research when safe.
- After substantial verified milestones, stage only named project products, review their content and commit locally on `main`. Keep the two tracks in separate commits. Never use `git add .`. In particular `plan2/` may be unignored. Keep plans, source tables, private paths, unlicensed material, environments, caches and logs out of releases. If another process is editing the repository, avoid overlapping writes and serialize commits.
- **Check the whole outgoing history before every push.** At planning time local `996d963` contains private review material above public `eab06fc`. Pushing a descendant would disclose the private commit even if the latest diff looks safe. The limited earlier release does not clear this history. Respect the latest repository release instructions. When a milestone and every outgoing commit are cleared for publication, push to `origin main` using Git and the existing GitHub CLI access, then compare the remote hash with the intended commit. Otherwise record the withheld push and exact reason, keep working locally and report the release dependency. Do not work around it.
- Reuse the project's Python environment and pinned dependencies. Put any necessary additions in a separate reproducible environment. Start with four CPU workers and one BLAS/OpenMP thread each, measuring memory on a small batch first. The optional external NVIDIA RTX 5000 Ada 32 GB connects over Thunderbolt. Use it only for suitable batches after identifying the correct device, testing double-precision parity and measuring a material end-to-end speedup including transfer. Keep a CPU path. Exact arithmetic and final certification stay on CPU. No paid compute.
- Use content-addressed or hash-checked, resumable runs under `runs/plan2/<track>/<run_id>/` with atomic output writes. Record configuration, code revision plus dirty diff hash if applicable, input digests, software, seeds, elapsed time, failed jobs and retries. Resume only when dependencies match. Maintain a short `STATUS.md` per track listing the last verified step, remaining issues and the exact next command. Advance the other track while data or computations are pending.

## P0. Reconstruct the physical evidence and its limits

Inspect `src/helium_entropy/physics.py`, `mechanisms.py`, `external.py`, `extensions.py`, `controls.py` and `protocol.py`. Review `scripts/observation.py`, `bridge.py`, `calorimetry.py`, `sensitivity.py` and `noise.py`. Trace all units and interpolation conventions to their definitions. Make a table mapping quantities to source, normalization, temperature dependence, observation rule and valid range.

| Phase 1 checkpoint to reproduce | Evidence under `results/` | Constraint on interpretation |
|---|---|---|
| At 2.50 atm and 0.70 K, the high-momentum sector contributes about 4.065% of excitation counts and 92.558% of normal response | `reference.csv`, `reference_paths.csv` | These are different integrals over the same modeled excitations. State exactly where the sector split is made. |
| High and low sector population equality near 1.05079 K, normal-response equality near 0.53885 K and a slope marker near 0.63 to 0.64 K | `observables.csv`, `resolution.csv`, `reference.csv` | Recover the original slope definition. None is automatically the temperature at which two local spectral peaks exchange dominance. |
| At native width 0.015625 K the old sector peak switch is near 0.70178 K. With 0.050 K Gaussian standard deviation it moves to about 0.79136 K | `blur.csv`, `blur_states.csv`, `resolution.csv` | These use the historical selector and bin origin. Keep that convention for replication. |
| In 20 linear settings the median absolute prediction error falls from about 14.174 to 6.485 mK with a sampled geometry correction. For PCHIP it rises from about 5.25 to 7.13 mK | `resolution.csv`, error columns grouped by kind and phase | An interpolant-specific improvement cannot establish a general law. |
| The original adaptive-score tracking test had four favorable directions, a censored case at 17.50 atm and a median absolute mismatch bounded around 0.12944 to 0.15570 K against 0.020 K | `mechanisms.csv`, `decisions.csv`, `reserved_markers.csv` | Preserve the failed magnitude test and the alternative search result. A new marker cannot retroactively pass the old test. |
| External saturated vapor pressure (SVP) dispersion gave a native sector crossover near 0.73281 K, versus an old smooth estimate near 0.75338 K, and roughly 0.72837 to 0.81276 K from fine to coarse | `external_switch.csv`, `external_forecasts.csv`, `external_validation.csv` | This is a calculation from an external spectrum. It is already seen and is distinct from direct measurement of the proposed crossover. |

Independently recalculate at least the raw shares, the sharp and blurred native switches and one external SVP row. Check the old width and pressure integer encodings. Use unrounded columns for all new computations. For example the linear sampled error median from the CSV is about 6.484874 mK. Explain any display-level difference from the earlier report. Show the direct residual and the root bracket, retaining any rounding discrepancy. Do not infer new physics from merely reproducing these rows.

### P0.1. Literature, data and novelty review

Read the relevant source sections, follow citations forward and backward, verify corrections and document search terms, dates and access limitations. Use the following starting points.

- [Domenikos, Chew and Leong](https://arxiv.org/abs/2604.24802v1) and Rafael's notes. State which observation motivated this study and what the original work actually proposed.
- [Godfrin and coauthors, Physical Review B 103, 104516](https://doi.org/10.1103/PhysRevB.103.104516) and [versioned preprint and ancillary data](https://arxiv.org/abs/2012.09067v1). Check compilation, extrapolation and fit details in `.external/public/2020-Dispersion-paper-v6d.tex`. Record whether a column is measured, fitted, partly extrapolated or calculated.
- [Brooks and Donnelly](https://doi.org/10.1063/1.555549), [Donnelly and Barenghi](https://doi.org/10.1063/1.556028), [Greywall](https://doi.org/10.1103/PhysRevB.18.2127) and the [correction](https://doi.org/10.1103/PhysRevB.21.1329). Check physical paths, units, low-temperature coverage and provenance before quantitative comparison.
- Investigate [Normal-Fluid Densities in Liquid Helium II under Pressure](https://doi.org/10.1103/PhysRev.186.255) as a lead. Establish the temperature range, resolution, method and data availability. Do not assume that its measurements span the proposed crossover.
- [Van Hove on singularities in the frequency distribution](https://doi.org/10.1103/PhysRev.89.1189) and the [Saumard and Wellner review of log-concavity](https://pmc.ncbi.nlm.nih.gov/articles/PMC4847755/), especially Proposition 2.3 and convolution closure. Identify the standard ingredients before assessing what is new in the helium application.

Search specifically for helium-4 quasiparticle population maxima, roton density of states, pressure-dependent gap and effective mass, phonon dispersion curvature, Landau normal density, instrumental line shapes, neutron energy gain and loss, finite-resolution peak competition, concentration functions, monotone likelihood ratios and previous claims about 0.7 K. Check whether the proposed crossover or the whole resolution curve has already been derived or measured. Record nearest equation, overlap, missing comparison and change in novelty in `literature/novelty.csv`. Maintain `literature/data_inventory.csv` with DOI, version, raw versus derived status, pressure convention, temperature, momentum and energy coverage, uncertainties, independence, reuse terms, digest and usable test. Do not contact authors or distribute sources without permission.

## P1. Fix the physical definitions before searching for peaks

Set $E_P(q)=\varepsilon_P(q)/k_B$ in kelvin, with $q$ the magnitude of wave vector. Use SI internally for dimensional outputs. Convert inverse angstroms to inverse meters and meV to kelvin explicitly. Use $P$ for pressure and $T$ for thermodynamic temperature. Preserve the distinction between a frozen dispersion and a supplied $E_{P,T}(q)$. For the primary theorem and primary forecasts freeze the viewer spectrum at 0.35 K where supported. For a static outside source use its documented spectrum and temperature. Record any exception before prediction. Repeat on the temperature-dependent model as a separate stress test.

For one isotropic branch and one mode per wave vector, use

$$
C=\frac{1}{2\pi^2},\qquad d\mu=C q^2\,dq,\qquad
n(E,T)=\frac{1}{\exp(E/T)-1}.
$$

Compute the following per unit volume, declaring cutoffs and all conversions.

$$
N=\int n\,d\mu,\qquad
\rho_n=\frac{\hbar^2}{3 k_B T}\int q^2 n(1+n)\,d\mu,\qquad
U=k_B\int E n\,d\mu.
$$

For temperature-independent energies compute

$$
c_V=k_B\int (E/T)^2 n(1+n)\,d\mu,\qquad
s=k_B\int[(E/T)n-\log(1-e^{-E/T})]\,d\mu.
$$

Check $dU/dT=c_V$ on the frozen model. Report extra derivative terms and path assumptions if the input changes with temperature or volume. Do not call a derivative along an isobar a fixed-volume measurement. Convert to molar quantities only with a documented molar volume. Evaluate the $q\to0$ limits analytically, use stable Bose factors such as `expm1`, and bound truncation effects. Keep SI factors through response calculations even when they cancel in ratios.

Use the historical sampled maxon to divide low and high momentum sectors for legacy comparisons. Repeat with a fitted maxon, shifts of the cut and an excluded neighborhood. Separate the sector contributions to population, normal density, energy, heat capacity and entropy. Label equality temperatures $T_N$ and $T_\rho$, the previous slope statistic by its exact legacy definition, and historical binned sector competition $T_D$. None of these definitions is a phase transition criterion.

### P1.1. New primary observable with no histogram origin

Push the occupied measure $n(E_P(q),T)d\mu$ into energy. At center $x$, width $w>0$ and resolution standard deviation $\sigma$, define

$$
H_T(x;w,\sigma)=\int K_{w,\sigma}(x-E_P(q))\,n(E_P(q),T)\,d\mu,
$$

$$
K_{w,\sigma}(z)=
\Phi((z+w/2)/\sigma)-\Phi((z-w/2)/\sigma).
$$

Here $\Phi$ is the standard normal CDF. At $\sigma=0$ use the indicator of a width-$w$ window with a stated endpoint convention. Evaluate any singular endpoint by integration, with a separate convention for atoms. At positive blur retain full tails, including negative recorded energy where the mathematical kernel places it. Model a real instrument's cut separately. A sliding window mass is not a disjoint histogram probability to be added across centers.

For the primary calculation use **all momenta in both windows**. Keep the admissible centers in separated energy bands measured in kelvin,

$$
X_L=[w/2,5-w/2],\qquad X_H=[7+w/2,10-w/2].
$$

Define

$$
A_L(T)=\max_{x\in X_L}H_T(x),\qquad A_H(T)=\max_{x\in X_H}H_T(x),\qquad
R(T)=\log A_H(T)-\log A_L(T).
$$

The proposed $T_*(P,w,\sigma)$ is the first upward zero of $R$ in the supported temperature domain. Store all roots and bracketing intervals, endpoints, tied maximizing centers, center trajectories, local curvature where meaningful and sector composition of each maximum. Label nonpositive, absent, interval-valued, multiple or boundary cases without forcing a point estimate. Report the global maximum over the remaining energy range, including the maxon and any tail competitor. If the two named regions are both subordinate to a third peak, call this only a two-band crossover. Identify phonons and rotons by the contributing $q$ ranges and local dispersion, not energy labels alone.

Fix the bands before observing the new grid. Vary each edge independently by 0.25 and 0.50 K where meaningful, retain separation and check the roton minimum remains in the intended range. Report any band that loses its physical interpretation, especially at high pressure. Also compare predeclared pressure-dependent bands based only on the local dispersion. Keep them secondary.

### P1.2. Separate changes of definition

Construct a two-by-two comparison using the same integrator, spectrum, width, blur, temperature grid and energy search bands. Switch one factor at a time.

| Spectral contribution | Fixed histogram centers at each origin | Continuously moving center |
|---|---|---|
| Each peak uses its own momentum sector | Legacy-like competition with common band restrictions | Removes histogram origin while retaining the sector selector |
| Total spectrum in each energy band | Tests selector change at fixed bins | Primary $T_*$ |

First recover the unrestricted legacy sector result exactly. Quantify the effect of imposing bands as a separate step. Decompose differences into selector, origin and interaction effects, with matched root availability. Compare the continuous maximum with the upper envelope over dense origins for each band. Taking the median of binned crossing temperatures is a different operation. Report both and explain their difference.


## P2. Derive the predictions before evaluating the new pressure grid

### P2.1. Single-crossing theorem and a temperature error bound

Treat this as a proof target with explicit hypotheses. Establish conditions guaranteeing positive finite window masses, existence of maximizing centers, continuity in temperature, and strict ordering. Account for singular densities at stationary points without evaluating an infinite pointwise density.

1. For $E>0$ show

$$
\psi_T(E)=\partial_T\log n(E,T)
=\frac{E}{T^2(1-e^{-E/T})}
$$

is strictly increasing in $E$. For $T_2>T_1$, prove $n(E,T_2)/n(E,T_1)$ is increasing. Explain the low-energy limit and integrability in the acoustic branch.

2. For unblurred windows with disjoint supports establish the proposed lower bound

$$
R(T_2)-R(T_1)\ \geq\
\int_{T_1}^{T_2}[\psi_t(7)-\psi_t(5)]\,dt.
$$

Compare the high optimizing center at $T_1$ and the low optimizing center at $T_2$. This avoids differentiating a moving maximizer at a tie. Check that supremum and support assumptions suffice. A positive slope bound proves at most one zero. A sign bracket is also needed for existence.

3. With blur, use log-concavity of a top hat convolved with a Gaussian. Establish the monotone likelihood ratio in energy of two translated windows. For a common temperature-independent base measure, compare the expectation of the Bose tilt ratio under their two normalized weights. Prove the implication for the optimized ratio and characterize strictness, including degenerate single-energy measures. The sharp support bound in step 2 cannot be reused after Gaussian leakage without a new argument. Derive an appropriate bound or report only monotonicity.
4. Extend cautiously to a fixed nonnegative detection weight and to discrete centers. Test where assumptions fail for different sector measures, temperature-dependent dispersion, a variable response function, finite acceptance, double-peaked kernels and additive backgrounds. Give an explicit counterexample when a broader claim is false. A temperature-dependent common normalization cancels in the ratio.
5. If $\sup_T|\widehat R(T)-R(T)|\leq\eta$ and a valid lower slope bound is $\lambda>0$, derive a root displacement bound $\eta/\lambda$ on the verified bracket. Use interval signs or perturbation envelopes if no uniform bound is available. Distinguish certified bounds, numerical refinement estimates and physical uncertainty. Plot examples of close and poorly resolved crossings.

### P2.2. Local dispersion theory with a finite resolution

Derive the density of states by summing all momentum preimages. Away from stationary points use $C\sum_j q_j^2/|E'(q_j)|$. Treat the roton edge by a change of variable. Near zero let $E=bq+\cdots$ and near the roton minimum let $E=\Delta+a(q-q_r)^2+\cdots$ with $a>0$. Declare $a=E''(q_r)/2$ and the wave-vector units. Include both roton sides when present.

Let $M=\max_{y>0}y^2/(e^y-1)$, with the positive interior stationary point found independently. In the narrow-window regime, provided the optima lie inside the chosen bands and the edge term dominates, test

$$
A_L\simeq \frac{C T^2 w}{b^3}M,\qquad
A_H\simeq C q_r^2 n(\Delta,T)\sqrt{\frac{w}{a}}\,\mathcal A(\sigma/w),
$$

$$
\mathcal A(s)=\sup_z\int_0^\infty u^{-1/2}
\left[\Phi\left(\frac{z+1/2-u}{s}\right)-
\Phi\left(\frac{z-1/2-u}{s}\right)\right]du.
$$

- Recover $\mathcal A(0)=2$ by the limiting window. Compute the optimizing displacement as well as the amplitude. Derive and test $\mathcal A(s)\sim c_\infty/\sqrt{s}$ for $s\gg1$ while $w\ll\sigma\ll T$. Obtain $c_\infty$ by a scaled integral and a second numerical method. A blur much wider than the bin should suppress the leading width dependence. Distinguish varying $w$ at fixed $\sigma$ from fixed $\sigma/w$.
- Derive the implicit crossing equation using exact Bose occupation first. Then compare the dilute limit $n(\Delta,T)\simeq e^{-\Delta/T}$. In the sharp, dilute, smooth model, check the leading sensitivity

$$
\frac{dT_*}{d\log w}\simeq\frac{T_*^2}{2(\Delta-2T_*)}.
$$

State the range of validity, and study the full Bose derivative, the blur term and pressure derivatives through $b,\Delta,q_r,a$. Use nearby pressure differences only within the source's measured support. No derivative if the interpolation uncertainty overwhelms it.

- Quantify first corrections from regular energy roots, acoustic nonlinearity, finite width, Bose variation over the edge, cubic or quartic roton terms and the finite momentum cutoff. Obtain coefficients analytically when possible. Validate by switching each term on and off in known synthetic dispersions. The full numerical integral is the reference for this model comparison.
- Test a generalized minimum $E-\Delta\propto |q-q_r|^\nu$ for $\nu=1,2,4$ and a minimum at $q=0$ where the phase-space factor changes. Predict the corresponding powers of $w$ and derive the role of dimension or degeneracy only if supported by the measure. This is a controlled generalization. Tie any physical analogy to a sourced system.

### P2.3. Sampling, resolution and order of limits

A sampled smooth parabola interpolated by chords can create a cusp. Derive the leading crossover between edge mass proportional to $w$ and to $\sqrt{w}$ near a momentum step $h_q$, using the scale $a h_q^2$. Include the subcell location of the minimum. Examine an exact midpoint producing equal samples and a possible flat segment. Treat any resulting atomic contribution explicitly.

Compare analytic dispersion, piecewise linear, shape-preserving cubic (PCHIP), and a locally constrained smooth minimum joined to the measured spectrum. Inspect derivative continuity, false extrema and extrapolation. Refine $h_q$ at fixed $w$, then shrink $w$ at fixed $h_q$, then vary them jointly. Test collapse against $w/(a h_q^2)$ and $\sigma/(a h_q^2)$. Estimate effective exponents from local slopes with a stated fitting interval. The apparent law may depend on the order of limits. Distinguish an interpolation artifact from an experimentally rounded edge.

## P3. Implement an independent numerical reference

Use `studies/physics/` for all new files. Create `src/`, `configs/`, `derivations/`, `literature/`, `tests/`, `results/`, `figures/` and `report/src/`. Keep local source copies outside these outputs. Build two calculation paths that can disagree usefully.

1. **Momentum-space reference.** Split at measured nodes, stationary points, kinks, sector boundaries and preimages of each sharp edge. Integrate occupied masses directly on monotone pieces by high-order quadrature with adaptive checks. For a blurred window integrate the Gaussian CDF difference at quadrature points. Check cancellation for far tails. Keep all branches.
2. **Independent energy-space calculation.** Construct the cumulative occupied mass by monotone inversion or direct integration with the square-root singularity removed. For a sharp window subtract cumulative masses at its endpoints. For positive blur convolve with a normalized kernel and integrate the resulting window. Independently double grid density and energy padding. Compare analytic limiting cases before trusting a fast interpolation table.
3. **Global center search.** Scan every band, include endpoints and every relevant edge contact such as $\Delta\pm w/2$, refine all local maxima and retain close competitors. Verify against a second dense search, especially for piecewise linear and flat segments. Do not assume the peak lies at the roton node or that one local optimizer is global. Bound the remaining center error by grid refinement or an envelope on interval masses.
4. **Temperature search.** Start with the common 0.35 to 1.20 K domain only where the spectrum supports it. Use 0.01 K spacing, refine near small ratios, changes of maximizing center, local extrema and sign changes. Bracket roots, then solve to numerical tolerance. Where uniqueness is unproved, search adaptively for missed zeros and tangencies. Refine separately on each side of a discontinuity. Use only the true tabulated resolution for a discrete temperature source unless an explicitly tested interpolation is introduced. A censored root stays censored.
5. **Convergence.** Compare quadrature orders 16, 32, 64 and an adaptive subset. On smooth fixtures aim for relative mass agreement below $10^{-7}$ away from zero and root agreement within 0.1 mK on the primary reference cases. Define absolute floors on negligible terms. Check $N$, $\rho_n$, $U$ and frozen $c_V$ invariance under pure repartition, targeting relative error below $10^{-8}$ when well conditioned. Report the actual error if larger. Tolerances on algorithms are distinct from physical accuracy.

Before the pressure tests, create `configs/protocol.json` and a hashed forecast table. Record primary endpoints, widths, blur conventions, pressure and interpolation choices, center ranges, reference model, tolerances, exclusions, relevant uncertainty and exact decision rule. Save local geometry inputs and forecasts before running the corresponding full integrals. Fit the acoustic slope and roton parameters only from dispersion or independent sound data. Use the old 0.076 inverse angstrom half-span as the primary local roton fit where supported. Freeze the acoustic fit range by node density and source coverage, compare at least two alternative ranges as sensitivity tests and save the fit residuals. For previously inspected sources call this a frozen model comparison. Seal genuinely new datasets or unused columns separately and explain what earlier work has already seen. Record subsequent changes as exploratory.


## P4. Execute the experiments in order

### PHYS-E01. Analytical fixtures and independent checks

Use a pure phonon branch with a known cutoff, a symmetric parabolic shell with both sides, a cusp made of two straight lines, a sampled parabola with a tunable offset, a flat cell and a mixed dispersion with a third competing maximum. Include cases with no crossing, a boundary root and a changing maximizing center. Check the standard low-temperature powers of the acoustic contributions to $N$, $c_V$ and $\rho_n$. Verify the dilute roton powers and leading constants independently.

For a reproducible numerical check of the dimensionless integral substitute $u=v^2$. At $s=1$ expect approximately 1.00061 for $\mathcal A(s)$. At $s=16$ and 64 expect about 1.02105 and 1.02113 for $\sqrt{s}\mathcal A(s)$. These are preliminary quadrature targets, not data or a proof. Recalculate with a second algorithm and derive the limiting integral. Record disagreement rather than adjusting the definition to match the check.

### PHYS-E02. Reference resolution sweep

At 2.50 atm run the frozen and original temperature-dependent spectra separately. Use the historical snapshot where defined and record the reference temperature. Repeat on the external SVP spectrum.

- Start with $w=k/256$ K for $k=1,2,4,8,16$ and $\sigma=0,0.005,0.020,0.050$ K. Add $\sigma/w=0.25,0.5,1,2,4$ where the local asymptotics are meaningful. State whether resolution is standard deviation or full width at half maximum. Never silently interchange them.
- For fixed bins use origins $0,1/4,1/2,3/4$ of a bin, then 32 and 128 evenly spaced origins on the critical cases. Compare the exact legacy phase convention with the physical edge position. Include energy clipping and underflow as separate variations. Store the range of $T_D$ and every matched comparison with $T_*$.
- For the continuous selector run the same widths, kernels and interpolants. Compare the direct integral with the sharp dilute theory, exact Bose edge model, blur-corrected model, sampled geometry model and local model plus regular background. Keep calibration parameters fixed across comparisons. Show where a correction helps and where it hurts.
- Extend the synthetic widths to span at least two decades on either side of $a h_q^2$ where numerically reliable. Use at least four momentum spacings and offsets of 0, 0.125, 0.25, 0.375 and 0.5 of a step. On experimental spectra indicate which refinements are interpolations of the same data.
- Perform interventions on the roton gap, curvature, acoustic slope, sector weight and blur separately. Choose perturbations from source errors when available. Otherwise use clearly labeled model perturbations of 1%, 2% and 5% where admissible. Rejoin smoothly, check for artificial extrema, predict the sign and magnitude from P2, then compare with a complete reintegration. Include phonon-only, roton-only, dilute and frozen controls.

### PHYS-E03. Pressure transfer within the existing model

Use all phase 1 development pressures and then the five previously reserved pressures with their original labels. Run the native, fine and coarse widths at minimum at all supported pressures. Extend to the full grid where stable. Save separate versions for frozen and temperature-dependent dispersion. State whether any pressure came from interpolation in the viewer. Validate the pressure and temperature units against the loader. Use a geometry-derived prediction with no fitted switching temperature at the evaluation pressure.

For every pressure tabulate the full-integration root, predicted root, signed discrepancy, native-to-fine and coarse-minus-fine shifts, interval if censored, slope near the root, highest competitor and interpolation spread. Include two simple baselines, a fixed 0.70 K value and no shift with width. Add a development-only pressure trend where justified. Any fitted trend must exclude the target pressure and related variants. Compare matched errors within pressure first. Do not count widths, phases or temperatures as independent pressure replicates.

### PHYS-E04. External dispersion and incomplete data

1. Load `.external/public/anc/DispersionP0allRange.txt` as tab-separated Latin-1 with two header rows. Inspect every column and placeholder. Verify the nominal 0 to 3.6 inverse angstrom range and 0.002 spacing. Convert meV by multiplying by $1.602176634\times10^{-22}/k_B$ for energies in kelvin. Recover the original 0.076 inverse angstrom half-span used to estimate local geometry, then vary the fit window. Repeat the full continuous-window calculation. Explicitly describe the source's interpolation and extrapolation.
2. Load `.external/public/anc/DispersionAllPressures.txt` as UTF-16, tab-separated with three header rows. Pair energy and error columns correctly for 0, 0.51, 1.02, 2.01, 5.01, 10.01 and 24.08 bar. Check `results/external_inventory.csv`. Rows start at approximately 0.15 inverse angstrom, with 18 to 40 missing energy entries per pressure in the existing inventory. Never replace placeholders by zero. Preserve a mask for every operation.
3. **Test missing-data reconstruction before transfer.** Restrict the complete SVP spectrum to the sparse momentum supports and masks. Use a blinded calculation that receives only the retained values and independently permitted low-momentum information. For each mask reconstruct using acoustic slope plus an admissible smooth join, a second constrained dispersion fit and a conservative envelope of completions. Require $E(0)=0$, positive acoustic slope, no fabricated low-energy extrema and continuity at the join. Use independent ultrasonic information where available, tracking any shared input via `results/sound.csv`. Fit internal gaps without crossing physical extrema blindly. Bound missing high-momentum weight. Do not extrapolate an unconstrained spline to zero.
4. Compare the reconstructed spectra with the complete SVP curve only after saving the reconstruction, across slopes, roton parameters, both window masses, $T_*$, shift with width and response integrals. Include masked contiguous intervals and a deliberately adverse gap around the minimum. Distinguish mask-recovery testing from independent helium validation. If one SVP spectrum is the only complete reference, say explicitly that it cannot establish universal coverage.
5. Carry supported methods to the measured pressure columns. Propagate the range of admissible small-$q$ completions. If point predictions fail the prespecified recovery criterion, supply intervals or a local roton-only conclusion. Mark estimates based on a model ensemble as sensitivity ranges unless a rigorous enclosure is proved. Do not force a full crossover prediction from an unsupported phonon branch.
6. Convert using 1 atm = 1.01325 bar, checking absolute, gauge and SVP conventions separately. Match pressure, temperature and thermodynamic path. Never equate SVP with an arbitrary 0 atm viewer coordinate. The 24.08 bar column exceeds the prior viewer's pressure support. Analyze it independently if justified. Do not extrapolate the viewer.

### PHYS-E05. Independent thermodynamic or instrumental evidence

Search for newly usable low-temperature normal-density, superfluid-fraction, sound, entropy, heat-capacity or resolved spectral measurements. Keep a source dependency map. Verify the actual data range and uncertainty, investigate whether the same dispersion or fit was used in the published reduction, and save only licensed derived summaries. For digitized points preserve figure identity, calibration, extraction error and a second verification. If raw measurements cannot be obtained, record the search and finish the model tests.

- Reproduce `results/calorimetry.csv` as a comparison with a corrected empirical fit. Check fixed molar volume, pressure-to-volume conversion, units and any pressure or temperature path correction. Keep calculated ancillary thermodynamics, empirical fits and independent measured points in separate panels. Estimate $c_P-c_V$ only with justified inputs. Never differentiate sparse data to create an apparently precise marker.
- For normal density compare the modeled value or fraction with matched data and appropriate density. Use derivative features only when spacing, resolution and uncertainty support them. Compare whole curves and uncertainty, including calibration and correlated errors. Derive any proposed mapping from thermodynamic observables to $T_*$ before testing it. Agreement of a bulk integral tests dispersion consistency and need not locate a spectral maximum.
- The occupied density $n\,d\mu$ is not a neutron scattering intensity. Derive a separate measurement equation if data permit. Include dynamic structure factor, branch weight, momentum acceptance, sign of energy transfer, detailed balance, creation versus annihilation factors, background, linewidth and instrument resolution. Check whether a low-temperature signal would be detectable. Test realistic and idealized kernels separately. Never call synthetic count draws experimental measurements.
- If a genuinely independent observation can directly test the prediction, lock its predicted interval before opening the outcome. If access or response calibration fails, identify the minimal missing information and provide a feasible measurement specification. Keep this distinction visible in the abstract-length summary of the report.

### PHYS-E06. Uncertainty, calibration and negative controls

Propagate separately numerical error, interpolation dependence, momentum sampling, missing coverage, physical measurement uncertainty, kernel uncertainty and parameter estimation. Preserve reported covariance. If covariance is missing compare plausible correlated calibration shifts with independent perturbations as scenarios. Do not resample interpolated nodes as independent observations. For stochastic propagation start with 200 draws and increase to at least 1,000 on the headline cases or until quantile stability is documented. Report seed, failure fraction, quantile convergence and physical rejection rules.

For a detector count model use disjoint channels or event-level draws. Recompute overlapping sliding windows from the same events, including their correlations. Estimate center-selection bias and root uncertainty on synthetic truths. Use unsmoothed noise as a negative control. If an estimated correction needs tuning, separate development and evaluation by whole spectrum or pressure. Do not reuse the five old pressures as a new blind test.

### P4.1. Quantitative decision rule to freeze

Use the following proposed engineering tolerances for this study, or justify a replacement from independently documented resolution **before** evaluation. They are separate from the old adaptive tracking criterion.

- For a precise model claim, require a verified crossing bracket, numerical root variation at most 0.1 mK on headline reference cases, correct peak attribution and stability to the prespecified center bands. If the bands change which feature is identified, limit the claim accordingly.
- For missing-data transfer, aim for a worst absolute SVP recovery error at most 0.010 K across the primary sparse masks, native, fine and coarse widths at zero blur. Report all failures. A failed mask requires qualification of that pressure and a justified interval or a limited claim. Do not discard it to improve an aggregate.
- For a useful local prediction, summarize the median absolute error within each eligible pressure for the primary sharp widths $k=2,4,16$, then the median across pressures with equal weight. Aim for at most 0.010 K in the latter and a reduction of at least 25% from the uncorrected sharp dilute approximation on matched cases with a nonzero baseline error. Also report the worst pressure, missing cases, no-shift baseline and all blur results separately. If the baseline is essentially exact, use absolute errors and state that an improvement claim is unresolved.
- Test the sign of each coarse-minus-fine shift whose numerical and physical uncertainty excludes zero. Report the signed shift error, median absolute shift error, denominator and number unresolved. Direction alone is insufficient for a quantitative claim. Keep the full-source comparison separate from pressure-transfer and measured-data comparisons.
- A model passing these targets establishes performance in that setting only. For real measurements use source-appropriate errors, calibration and an independent protocol. If the physical uncertainty exceeds the tolerance, report that the experiment cannot distinguish the alternatives at that level.


## P5. Follow the evidence

| Observation | Required next calculation | Interpretation to defend |
|---|---|---|
| Unique crossing and accurate local predictions | Test actual pressure transfer, a finite-width response, another interpolation and a system outside the original fit. Quantify where the approximation breaks. | A conditional resolution law for specified spectra and kernels. Extend breadth only where predictions transfer. |
| Root is robust but analytic shifts are inaccurate | Compare exact Bose occupation, background roots, finite-width asymmetry, nonparabolic terms and sampling one at a time. Recompute parameters locally without fitting a target crossing. | Separate a good definition of the phenomenon from a weak predictive formula. |
| Binned shift shrinks with moving centers | Hold the sector definition fixed, vary the origin density, isolate the maximizer location and recheck with smooth dispersion | Report the size of the origin artifact and residual width dependence. |
| An apparent switch disappears, a third feature wins or results depend on arbitrary bands | Verify search completeness, show competing maxima and track their momentum composition. Extend the domain only where the source allows. | Give presence and absence regions or a restricted two-band comparison. Do not assert a global switch. |
| A frozen common-measure case violates monotonicity | Audit sign conventions, quadrature at edges, changes in support, center constraints and likelihood-ratio assumptions. Seek a minimal analytic counterexample. | Repair the theorem or the implementation before using it. Preserve the failing fixture. |
| Masks, pressure conversion or interpolation dominate | Bound missing sectors, report spectra separately, use the observable supported by the data and quantify the needed precision | A limitation or uncertainty result may be the main physical finding. |
| Calorimetry agrees while the crossover lacks direct validation | Quantify how two compatible spectra can give similar bulk response but different $T_*$, and specify a discriminating measurement | Distinguish consistency with bulk physics from an observed crossover. |
| A learned-score relation looks promising again | Compare once against the old frozen predictions and the old negative test, then request genuinely new calibration data in the report | Preserve the original conclusion. A post hoc correlation is exploratory. |

If the core calculations are solid, attempt two extensions. First construct a pair of admissible dispersions agreeing within the available bulk-response uncertainty but predicting distinguishable window crossings, or bound their possible separation. Second test whether an independently sourced spectrum with a different geometry supports the generalized edge law. Prioritize these over additional scans of the same histogram. Scope any claim about generality to the tested systems.

## P6. Produce the physics report

Lead with a one-page answer on which quantity switches, at what resolution, under which assumptions and how independently it has been tested. Follow with the physical model and evidence map, single-crossing result, local predictions, comparison across resolutions and pressures, uncertainty, independent tests, adverse results and a proposed decisive measurement. Keep all discussion of learned entropy to a short motivation and a clearly labeled retrospective appendix comparison. Leave inverse identification theorems to MATH.

| Figure | Content and comparison |
|---|---|
| PHYS-F01 | Dispersion with maxon, roton and low-$q$ fit, occupied spectrum at temperatures bracketing the crossover, window positions, and sector count versus normal response. Distinguish the equality temperatures. |
| PHYS-F02 | Fixed-origin versus moving windows in the two-by-two design, with $R(T)$, roots, uncertainties, band boundaries and strongest third competitor. |
| PHYS-F03 | Map of $T_*$ against width and blur with measured-support limits. Show predicted and integrated slices, residuals, absence regions, and where blur dominates width. |
| PHYS-F04 | Dimensionless edge amplitude and optimizer location, estimated width exponents, mesh refinement and collapse versus $w/(a h_q^2)$. Include the unfavorable PCHIP comparison. |
| PHYS-F05 | Pressure-by-pressure prediction and residual plots with matched native and shifted results. Use distinct symbols for internal spectra, external reconstructions, missing roots and extrapolation limits. |
| PHYS-F06 | SVP masking and recovery. Show missing coverage, low-momentum completions, roton fits, root recovery and uncertainty by pressure. Include the worst supported case. |
| PHYS-F07 | Direct observations if available, then independent consistency checks with residuals. Otherwise show the measurement model and distinguishable predictions. Label each source by evidence type. |

Provide tables of units and conventions, dispersion parameters with uncertainties, all primary roots and pressure errors, external-data eligibility and the decision for each claim. Include the previous adverse tracking test in the appendix. Select the strongest three or four figures for a possible paper and explain why the others remain supporting evidence. For each row in `results/PHYS_claims.csv` include ID, statement, evidence type, assumptions, status, input, command, uncertainty, derivation, table, figure, closest prior result and limitation.

### P6.1. Required runnable interface and completion test

Implement the following interface or thin wrappers with these names. These are new commands to build. Use the project environment from the repository root. The forecast step must operate only on permitted geometry and development information. The `all` command must validate the forecast receipt and resume eligible work without overwriting the frozen inputs.

```bash
python studies/physics/run.py audit
python studies/physics/run.py fixtures
python studies/physics/run.py freeze
python studies/physics/run.py forecast
python studies/physics/run.py all --resume
python -m pytest -q studies/physics/tests
python studies/physics/run.py verify
python studies/physics/run.py report
python studies/physics/run.py verify --reports
```

Document fresh-output, synthetic-only and optional external-data runs. Checkpoint after the source audit and fixtures, after the independent integration tests, after forecast lock, after evaluation and after report verification. An acceptable closeout includes derivations or explicit counterexamples, an independent numerical cross-check, a resolution comparison separated from histogram origin, a pressure and data-quality analysis, an honest external-evidence status and the separate PHYS report and appendix. Explicitly answer **what is intrinsic to the dispersion, what is defined by resolution, what has been measured and whether a standalone physics paper is justified**. For a sufficiently deep helium-specific result also assess Physical Review B.

### Quality checks and the joint handoff

- Every primary table or figure must be reproducible from a versioned command and a machine-readable input table. Provide vector PDF and 300 dpi or better PNG, plotted coordinates, a complete caption with units, source and uncertainty definition, and a short interpretation. Use consistent symbols, accessible colors plus line styles, clear panel letters, meaningful titles and legible axes at print size. Keep diagnostic failures visible. Use composite panels when they answer one question.
- Generate report numbers from checked tables. Include a one-page executive summary, statement of new contributions, strongest competing explanation, comparison with previous work, negative evidence, limitations, claim-by-claim uncertainty and a reproducibility index. Put full proofs, control grids, sensitivity, retries, broad figure gallery and failed cases in the technical appendix. Each report must be intelligible on its own. Write research reports for the authors. Do not draft, submit or upload journal papers.
- Supply editable report sources, a local bibliography and a working build command. Verify numerical joins from claim to table to figure, rerun tests and a clean replay of the central conclusions with a separate output directory. Open rendered PDF pages, inspect labels, clipping, fonts, tables and references, fix layout and recheck. Record any checks that could not be run. Preserve evidence for dissenting results.
- Maintain `studies/README.md` linking each finished report, appendix, code, commands and latest status. In the index link every central result to the relevant track, with a single primary owner. MATH owns inverse compatibility, uncertainty in entropy rankings and the general theorems. PHYS owns the spectral observation rule, asymptotics, pressure tests and response comparisons. Maintain `studies/overlap.csv` with columns `asset_id,description,primary_owner,source,phase1_status,math_use,physics_use,attribution,license,shared_limit`. Shared loaders, spectra, definitions and validation controls are legitimate. Count a result once. Attribute any reuse, cite the companion analysis when available, and avoid duplicate prose or presenting the same central figure twice.
- At the end update `studies/decision.md`. For each direction give the strongest defensible sentence, its decisive evidence, closest prior result, main reviewer objection, unresolved dependency, journal fit and fastest scientifically defensible next step. Rank the two by readiness and by upside separately. Recommend two distinct submissions, one primary plus a deferred study, one combined paper, or neither. Explain what could change the decision. Prioritize a ready contribution for Rafael without delaying it for a speculative second study. Consider Physical Review E first and Physical Review Research only when the breadth and new evidence support it. Exclude JSTAT. No promise of acceptance.
- In a standalone run finish the assigned report and leave the other entry as pending if needed. In a combined run deliver both reports and both appendices before final synthesis. Give the user actual file paths, the main findings and uncertainties, test results, commit IDs, remote verification or withheld status and a concise list of genuine blockers. A shared decision memo cannot substitute for either research report.
