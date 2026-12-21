# MATH | Which entropy rankings are identified by inverse maximum entropy?

Phase 2, investigation 1 of 2. Execution brief for Codex Desktop. All paths are relative to the repository root unless absolute.

**Central question.** If several concave trace entropies explain the same constrained probability tables, which statements about the order of their entropy scores and the location of a maximum are forced by the observations? What additional observation would resolve an ambiguous comparison?

**Independent contribution sought.** Derive and compute sharp bounds on rankings and attainable peaks under explicit assumptions. Construct generators that attain the bounds, certify exclusions and determine when rankings survive despite functional nonuniqueness. The main result must make sense if every helium example is removed. Helium is an application with known model misspecification.

**Do first.** Verify the small exact examples and the literature boundary. Then implement the gap construction and the joint ranking problem. Do not spend the first run refitting the phase 1 basis models. The statements marked as targets in this brief are proposed mathematics. Prove, correct or refute them before reporting them as findings.

| Deliverable | Required location |
|---|---|
| Independent study root | `studies/mathematics/` |
| Main research report | `studies/mathematics/report/MATH_FINDINGS_REPORT.pdf` |
| Full proofs and computational evidence | `studies/mathematics/report/MATH_TECHNICAL_APPENDIX.pdf` |
| Working sources | `studies/mathematics/report/src/` |
| Evidence index | `studies/mathematics/results/MATH_claims.csv` |
| Label scheme | `MATH-T01` for theorems, `MATH-E01` for experiments, `MATH-F01` for figures, `MATH-A01` for appendix items |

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

## M0. Establish what has already been proved

Inspect `src/helium_entropy/inverse.py`, `rankings.py`, `comparison.py`, `trajectory.py` and related source, `scripts/certify_grid.py`, `scripts/verify_orders.py` and `scripts/check_continuations.py`. Map the proof dependencies in `docs/derivations/` and the legacy appendix. Reconcile these checkpoints with the saved evidence before building on them.

| Phase 1 observation to verify | Evidence under `results/` | Boundary on its use |
|---|---|---|
| 86 temperatures times three feature settings (F7, log and F5) times two supports give 516 finite obstruction cases | `order_grid.csv`, `order_active.csv`, `witness.csv` | Exact certificates concern the represented finite inputs and the specified strict trace class. Rounding, uncertain spectra and new features require new analysis. |
| A seven-pair example at 0.70 K gives a total variation (TV) floor around 0.03193%, versus achieved radial basis function (RBF) error near 1.421% | `packing.csv`, `joint_packing.csv`, `models.csv` | Distinguish elementary, packed and moment bounds. A lower bound much smaller than a fit error does not explain that error. |
| At the smaller archived RBF cap near 0.175239786, about 95.81% of trajectory cost lies above the cap | `forced.csv`, `path_verification.csv` | This is a penalty contribution, not the fraction of score uncertainty. Check the actual domain and normalization. |
| A continuation forcing a 0.90 K maximum preserves the relevant forward solutions | `forced.csv`, `identifiability.csv`, `rankings.csv` | Its cost falls approximately 67.12% relative to the archived path and is about 8.72e-6 above the enlarged-family optimum. Report both denominators. This does not prove a second optimum inside the old basis family. |
| Finite candidate graphs and order tests already constrain possible peaks | `graph.csv`, `localization.csv`, `shared_exact.csv` | Check the six native candidates at the 1% allowance, compare the one coarse candidate, and verify what the percentage measures. A library search gives a different feasible set from a functional optimization. |

Recompute at least one positive rational certificate and the two cost comparisons from their primitive rows. Separate exact arithmetic, reproducible finite computations and claims about an underlying continuum. Store a one-page baseline audit and discrepancy table. If the old case cannot be regenerated, mark the affected application as unverified and continue with the independent theory.

### M0.1. Conduct a novelty review before naming a theorem

Read the full relevant sections of the following entry points, inspect their references and subsequent citations, and check versions and corrections.

- [Domenikos, Chew and Leong, pinned preprint](https://arxiv.org/abs/2604.24802v1). Check the supplement, particularly the assumptions around Lemma 5.3 and Theorem 5.6. Distinguish the paper's mathematical claims from its implementation and from our inverse specification.
- [Zozor and Bercher on inverse maximum entropy](https://pmc.ncbi.nlm.nih.gov/articles/PMC8303987/). Compare ordering, equal probabilities and functional construction in Section 2.2. Follow [Kesavan and Kapur](https://doi.org/10.1109/21.44019) and [Canosa and coauthors](https://doi.org/10.1016/j.physa.2005.11.044) as relevant.
- [Taylor, Hendrickx and Glineur on smooth strongly convex interpolation](https://arxiv.org/abs/1502.05666). Apply their conditions to the negative generator. Establish exactly which one-dimensional inequalities follow immediately.
- [Chan and coauthors on inverse optimization](https://doi.org/10.1287/opre.2022.0382). Trace work on noisy observations, identification, model sets and experimental design.

Expand to majorization and Schur concavity, revealed preference, partial identification, robust ordinal regression, the bathtub principle and bounded-derivative interpolation. Search for sharp rankings over admissible utilities, simultaneous possible winners, curvature-constrained trace form and entropy estimation from finitely many maximizers. For each candidate contribution, record nearest theorem, page or equation, assumptions, overlap, actual gap and counterexample in `literature/novelty.csv`. Include search terms, dates and access limitations. An existing interpolation theorem or continuous rearrangement argument is a tool. Identify precisely what the combination adds. If the principal result is already known, replicate it, reframe the remaining contribution and say so.

## M1. Define the inverse problem and freeze the tests

For state $s$, let $p_s$ be a **fixed** probability vector over allowed coordinates, $F_s$ an $n_s$ by $k_s$ matrix with rows $f_{si}^\top$, and $b_s=F_s^\top p_s$ unless an independently measured moment is specified. Define

$$
\mathcal P_s=\{q\geq 0:\ \mathbf 1^\top q=1,\ F_s^\top q=b_s\},
\qquad S_G(q)=\sum_i G(q_i).
$$

Remove structural zeros before defining the feasible set. Retain genuine boundary zeros. Check normalization, masks, moment feasibility, redundant multipliers and effective rank. Do not alter a table by rounding or renormalization without logging the effect. Handle near-equalities separately from exact ties.

Distinguish three estimands throughout.

1. **Shared generator.** One $G$ explains every state. All observations constrain the same derivative. This is the primary scientific case.
2. **State-specific generators.** Each state has its own $G_s$ with the same explicit scale convention. Cross-state raw scores can depend on how that convention is chosen. This is the main falsification control.
3. **Coupled path.** Different $G_s$ obey a stated distance or regularization budget. Record the metric, the grid, units and how the bound relates to the optimum in the same class. Study whether the path assumption supplies the identification.

For the new bounded-curvature problem choose the following normalized family, with inequalities holding almost everywhere.

$$
G\in C^{1,1}[0,1],\quad G(0)=G(1)=0,\quad
\kappa=-G'',\quad 0<m\leq\kappa\leq L,\quad
\int_0^1\kappa(t)\,dt=1,\qquad m\leq 1\leq L.
$$

Explain why affine changes and positive rescaling preserve forward optimizers, and state which comparisons survive them. Handle unequal vector lengths explicitly when adding a constant per component. This normalization fixes derivative range and endpoints. The native archived coefficients use their own normalization. Never transfer a numerical budget through a change of scale without proving the mapping. Shannon entropy has singular curvature at zero and needs a separate control. For $m=L=1$ the only admissible generator is $G_0(u)=u(1-u)/2$. Handle $m=1$ or $L=1$ as degenerate as well.

Prove the finite KKT characterization, including necessity under the actual polyhedral constraints. With $d=G'$ and $z_{si}=\alpha_s+f_{si}^\top\lambda_s$, test

$$
d(p_{si})=z_{si}\quad(p_{si}>0),\qquad d(0)\leq z_{si}\quad(p_{si}=0).
$$

Use the right derivative at zero and the left derivative at one. Prove sufficiency and uniqueness by strong concavity. Shared probability values use one derivative even across states, although state multipliers may differ. Check fixed faces and rank deficiency. Classify results as incompatible, compatible with a forced order, compatible with ambiguity, or unresolved. An empty feasible set supplies no ranking.

Before examining new large grids, write `configs/protocol.json` with primary classes, hypotheses, grids, sample counts, seeds, solver error budget, strict-margin rule, path metric, exclusion rules, secondary checks and reserved synthetic families. Hash inputs and protocol. Store later amendments separately with reasons. This is a prospective computational record for the new tests only.


## M2. Prove the sharp extension result and its limits

Work through these targets in order. Write complete proofs in `derivations/`, implement exact regression tests, and search for boundary cases that invalidate any statement. Preserve the repaired statement and the counterexample if necessary.

### M2.1. Unobserved upper interval

Start with the Green function representation

$$
G(u)=\int_0^1 [\min(u,t)-ut]\,\kappa(t)\,dt.
$$

Assume all observed coordinates are at most $a<1$. Hold the curvature fixed on $[0,a]$ and fix total curvature. Set $h=1-a$, $A=1-\int_0^a\kappa(t)\,dt$ and $D=(A-mh)/(L-m)$ when $L>m$. Feasibility requires $0\leq D\leq h$.

1. Show that a change in the unobserved curvature adds $u\int_a^1(1-t)\delta\kappa(t)\,dt$ to $G(u)$ for $u\leq a$. Every normalized table therefore gains the same additive score for a **shared** change. Recheck global forward optimality using the multipliers, including competitors outside $[0,a]$. The proof must not assume all possible competitors lie below the cap.
2. Place the available excess curvature at the start or end of the interval. Derive both endpoint values for the tail integral and test the proposed sharp width $W=(L-m)D(h-D)$. Show attainability and characterize degenerate endpoints. Clarify the difference between holding curvature fixed, holding raw derivatives fixed and holding function values fixed.
3. For independent generators, derive joint attainable score intervals, the exact possible-winner test, robust winners and ties. For coupled generators give a separate constrained calculation. Never add widths as if independent when the generator is shared.
4. Check the rational example $E=(0,1,2,3)$, $p=(0.40,0.30,0.20,0.10)$, $q=(0.34,0.28,0.22,0.16)$ with respective means 1 and 1.2. Under $G_0$ the scores are 0.350 and 0.366. With $a=0.4$, $m=0.5$, $L=1.5$ and unit observed curvature, verify $D=0.30$, $W=0.09$ and offsets of up to 0.045 in either direction from the centered extension. Exhibit the state-specific reversal. Prove that majorization protects the order under every shared strictly concave generator.

### M2.2. Interior gaps under a shared generator

The previous cancellation leaves a harder question. Can two functions which agree in derivative at **every observed probability** give opposite rankings while each function explains every state?

Sort the union of distinct probabilities and the endpoints as $0=x_0<\dots<x_J=1$. Put $g_i=G(x_i)$, $d_i=G'(x_i)$, $h_i=x_{i+1}-x_i$ and $D_i=(d_i-d_{i+1}-mh_i)/(L-m)$. Derive the following proposed exact interpolation test for $L>m$.

$$
0\leq D_i\leq h_i,\qquad
\frac{D_i^2}{2}\leq B_i\leq h_iD_i-\frac{D_i^2}{2},
\qquad
g_{i+1}-g_i=d_i h_i-\frac{m h_i^2}{2}-(L-m)B_i.
$$

Here $B_i$ is the integral of the normalized excess curvature against distance to the right endpoint. Prove necessity by rearrangement and sufficiency by sliding an interval of high curvature of length $D_i$ inside each gap. Show how to reconstruct the interval location from $B_i$. Treat zero-length high or low pieces without division by zero. Link adjacent gaps, impose both endpoint values and $d_0-d_J=1$, and show the resulting derivative is Lipschitz. Intersect with the KKT equations. Compare the proof explicitly with smooth convex interpolation theory.

**Exact four-outcome benchmark.** Use $i=0,1,2,3$ and the same two features $(i,i^2)$ in both forward problems. Set

$$
p=(13,11,7,1)/32,\qquad q=(15,9,5,3)/32.
$$

They have the same first moment $7/8$, different second moments $3/2$ and $7/4$, respectively, and a common quadratic score $171/512$. Use each table's own two moment values. The feasible sets must retain a free dimension. Establish that each table is quadratic in $i$ and prove stationarity under $G_0$.

For $r\in\{-1,+1\}$ let $I_j=[j/32,(j+1)/32)$ and construct **one shared generator per sign** using

$$
\kappa_r(t)=1+\frac{r}{2}
\big(\mathbf 1_{I_1}-\mathbf 1_{I_2}-\mathbf 1_{I_{15}}+\mathbf 1_{I_{16}}\big)(t).
$$

Check total and first moments of the curvature perturbation, derivative equality at the observed knots and endpoints, strict global optimality, and the target difference $S_{G_r}(p)-S_{G_r}(q)=r/2048$. Verify with independent fractions-only integration and constrained forward optimization. The second pair of intervals compensates the endpoint effect. Distinguish this feasible pair from a proof of the extremal width. Test whether the ambiguity survives small perturbations of moments and finite measurement precision. Report which equalities cease to be exact. Include the example even if the full ranking theory has to be narrowed.

### M2.3. A characterization that goes beyond an example

For fixed derivatives, let $c_{si}=\#\{j:p_{sj}>x_i\}$ and $v_i=g_{i+1}-g_i$. Prove $S_G(p_s)=\sum_i c_{si}v_i$ and derive score difference bounds over gap intervals $\ell_i\le v_i\le u_i$ with $\sum_i v_i=0$. Give an exact greedy solution for one contrast by filling remaining capacity in sorted coefficient order. Handle ties and characterize zero width on the active face. Specifically test whether a contrast is constant precisely when its coefficient is constant over freely exchangeable gaps, accounting for endpoints that force all slack to zero. Verify against a general LP and exact enumeration of small polytopes.

**Sharp benchmark for the same four-outcome pair.** Fix $m=1/2$, $L=3/2$ and $d_i=1/2-x_i$ at all observed knots and both endpoints. Check the candidate interval $[-1/512,1/512]$ for $S_G(p)-S_G(q)$. The only nonzero count contrasts occur in the gaps with left endpoints $1/32,5/32,9/32,13/32$ and lengths $2/32$. Their signs in order are $-1,+1,+1,-1$. Verify the allowed increment deviation $1/2048$ in each gap, show simultaneous attainment is compatible with the endpoint sum, and construct both maximizing and minimizing functions. Compare exact arithmetic with a separately implemented LP. The simple two-pair perturbation in M2.2 is a smaller witness. This sharp benchmark fixes the derivatives, which is additional information beyond observing the maximizing tables.

Then release the derivatives and solve over all compatible normalized generators. Identify what is lost when derivative values are latent. Compare the nested cases of observed derivatives, derivatives known only up to multipliers, and known probability order alone. Include a majorization certificate where available and an incomparable case whose order is nevertheless identified by KKT information. If no such instance is found, give search coverage and avoid a universal inference.

## M3. Compute simultaneous rankings, uncertainty and remedies

### M3.1. Joint optimization

Implement a sparse LP for fixed derivatives and a convex quadratically constrained or second-order cone formulation for unknown derivatives. Use an appropriate solver with an independent feasibility checker. The existing QP solver alone does not certify arbitrary cone constraints. Pin additional tools separately, document solver versions, scaling and tolerance. Exploit the representation by gap increments and block sparsity. Scale tiny intervals, compare logically equal knots exactly and report any separate tolerance-based clustering experiment.

Compute the minimum and maximum of each primary contrast $S_s-S_t$ over a **single** feasible set $\mathcal C$. For each possible winner $j$, solve

$$
\gamma_j=\max_{G\in\mathcal C,\,z}\ z
\quad\text{subject to}\quad S_j-S_k\geq z\quad(k\ne j).
$$

Replace $G$ by a joint path where appropriate. A positive feasible margin proves a possible strict winner. A certified negative upper bound excludes even a tie. Resolve exact zeros by a separate feasibility or symbolic check. A forced strict winner needs a positive lower bound against every rival. Do not infer joint attainability by combining different pairwise witnesses. Search for a small example where pairwise testing overstates the winner set. Compare feasible ranks by exact permutation enumeration for at most six states. Report inner and outer sets when a bound is open.

For each main optimum save the generator, multipliers, active intervals, primal residuals, dual bound and gap, independently reconstructed scores, and forward regret. Use exact rational or interval checks for small cases. For large problems distinguish independently bounded conclusions from solver-supported estimates. An infeasibility status, time limit or near-zero float is insufficient for a mathematical impossibility claim. Add tests that deliberately corrupt a witness, sign, normalization and tie group.

### M3.2. Inexact reconstruction

For fixed feasible observed tables allow $|d(p_i)-z_i|\leq\epsilon$ at positive coordinates and $d(0)-z_i\leq\epsilon$ at boundary zeros. Derive the minimum compatible residual and check, under the shared moment constraints, the proposed forward regret bound

$$
0\leq \max_{q\in\mathcal P_s}S_G(q)-S_G(p_s)
\leq \min\{2\epsilon,\ n_s\epsilon^2/(2m)\}.
$$

Prove it via the stationarity residual and strong concavity. Test when it is loose. Plot winner sets against absolute residual and against excess over the minimum residual. Explain which scores concern the observed tables and which use recomputed maximizers. Treat uncertainty in probabilities, changing supports, moment measurement errors and approximate stationarity as separate problems. Optimize over uncertain knots only with a justified formulation. A perturbation sample gives sensitivity, not a worst-case bound.

### M3.3. Which additional information helps?

1. Derive a version of the score anchored entirely on the observed domain. For a common $a>0$ containing all scores' coordinates, test

$$
J_a(p;G)=\frac{S_G(p)-G(a)/a}{G(a/2)-G(a)/2}.
$$

Assume $G(0)=0$ and normalized tables. Prove that the denominator is positive, establish invariance under positive scale and addition of a linear term, and check tail cancellation for state-specific extensions. Include the anchor knots in the optimization. Use bisection or a validated fractional formulation as needed. Vary the common cap, check small denominators and show what interior ambiguity remains. Avoid assigning thermodynamic units to this diagnostic.
2. Compare independent extensions, one shared extension and a coupled family. For a common grid use, for example, a sum of squared successive derivative differences weighted by knot intervals and state spacing. Report it as a discrete budget. Compute the least budget making each winner possible, the unconstrained best path cost and the premium. Compare full domain and observed domain after removing affine freedom. For a claimed continuous metric prove the passage to the continuum or bound discretization errors.
3. Design an additional observation. Compare derivative information inside the largest gap, another constrained distribution with a new moment and a direct calibrated score contrast. For each feasible probe on small cases partition possible responses, compute worst remaining contrast width or possible-winner count, and choose the minimax probe. Compare with the midpoint and uniform designs on reserved systems. If discretized, quantify refinement error. Separate a mathematical oracle from a physically measurable probe. A useful negative finding would show why extra observations of optimizers still fail to calibrate scores.


## M4. Run the evidence program in sequence

Use `studies/mathematics/` as the root for all paths in this section. Create `src/`, `configs/`, `tests/`, `derivations/`, `literature/`, `results/`, `figures/` and `report/src/` as needed. Keep tests independent of the old helium viewer wherever possible.

| Stage | Minimum experiment | What to retain |
|---|---|---|
| MATH-E01 | Both exact examples in M2, plus permutations, a point mass on a constrained face, repeated values, duplicated features, inconsistent order and the degenerate quadratic class | Rational witnesses, moment ranks, analytic versus solver checks, corrected statements |
| MATH-E02 | Compare greedy, LP, convex interpolation and explicit reconstruction on small cases with 3 to 8 coordinates and 2 to 6 states. Include at least 100 distinct feasible examples and 20 deliberately impossible controls with proof of impossibility | Every feasible contrast, computed winner, dual gap and failure. Test exact planted-score coverage. |
| MATH-E03 | Generate families with 8, 32 and 128 levels, using equispaced and irregular energies. Use a mean alone and a mean plus second moment. Include at least 9 states per path | Full probability tables for fixtures, multipliers, moments, true generator, true ranking, predicted intervals and allowed winners |
| MATH-E04 | Vary curvature bounds, stationarity error, path budget, number of observing states and additional probes. Compare state-specific, shared, coupled and anchored analyses | Width, midpoint bias, forced-order fraction, possible-winner count, worst rank displacement and computation cost |
| MATH-E05 | Test a reserved family outside the development generator basis and repeat with sparse probability faces and measured-count perturbations | Clean and perturbed results, coverage, failures by state, winner recovery and sensitivity to unseen generators |
| MATH-E06 | Re-examine the helium obstruction, archived continuation and selected valid forward solutions under the new distinction between target and maximizer | Eligibility, class mismatch, comparison against phase 1 and upper or lower bounds with provenance |

### M4.1. Reproducible construction and numerical standards

- Start with $G_0$ and smooth known curvature $\kappa(u)=1+\delta(2u-1)$ for $\delta=-0.45,0,0.45$. Construct positive tables by solving $G'(p_i)=\alpha+\lambda^\top f_i$ with normalization, clipping to a boundary only under the correct KKT sign. Independently minimize the negative entropy and compare. For $G_0$ verify the interior formula analytically. Use a symmetric multiplier sequence through zero for a known central maximum, an off-center sequence, a repeated state for ties, and a two-feature path with crossing Lorenz curves. Record the actual true rankings.
- As an independent example beyond energy-only spectra, use a finite grid of locations with mean and second-moment constraints or a finite graph with degree and distance features. Choose an explicit physical or statistical interpretation and avoid feature saturation. Reserve a piecewise-curvature family with interior switches and a new feature layout until after the protocol freeze. Generate synthetic truths within each tested class or mark deliberate misspecification.
- Default sensitivity grid $(m,L)=(1,1),(0.9,1.1),(0.5,1.5),(0.1,3),(0.01,10)$. Use the exact compatible case, then residual increments $10^{-8},10^{-6},10^{-4},10^{-2}$ above the estimated minimum. Repeat budget increments of 0, 1%, 5% and 20% above a positive best cost. Use predeclared absolute increments if the optimum is zero. For counts use multinomial totals $10^3,10^4,10^5$ and at least 100 seeded repeats on representative small systems. Record whether moments are recomputed. Never label a perturbed input as an exact recovery test.
- Use a balanced core grid and one-factor sweeps plus the key interactions of curvature with noise and path coupling with anchoring. Start with 10 pilot paths, then collect at least 30 independent paths per primary random condition. Expand across seeds until the principal descriptive rates have useful precision or report explicit Monte Carlo uncertainty and the resource limit. Treat the path as the sampling unit. Report denominators including solver failures. Deterministic grids do not have sampling error bars.
- Aim for normalized primal residuals below $10^{-8}$, independent forward score agreement within $10^{-8}$ and a primal-dual gap below $10^{-7}$ on well-scaled cases. Tighten for small margins and compare solver tolerances at least tenfold apart. Use validated bounds for sign decisions. Check exact inclusion of every planted truth on noiseless in-class examples, nesting when feasible classes expand and permutation invariance. Investigate even one false exclusion before accepting aggregate plots.

### M4.2. Helium as a limited application

Use 0.50, 0.63, 0.70, 0.90 and 1.10 K where available and then the archived 61-state path. Verify which probabilities are targets, which are reoptimized and which are only stored approximations. Check feature set, support, moments and scale directly. Do not claim zero-residual compatibility for the obstructed targets. If the generated forward solutions also fail the new strict curvature class, record the minimum accommodation required or use a separately verified compatible generator. Never transfer a conclusion about the constructed large class to a particular RBF, spline or polynomial parameterization.

Compare original score path, exact or bounded attainable bands, tail-only continuation, common anchoring and path regularization. Mark the archived and forced maxima and both objective comparators. Validate exact finite claims on the original grid. For scale, coarsen only as a named diagnostic with a refinement test. Where necessary use constraint generation, solve small supports exactly and bound the remaining cases. Never turn a subsample of knots into a full-grid certificate. Leave new dispersion physics to PHYS.

## M5. Follow the evidence

| Observation | Required next calculation | Permitted conclusion |
|---|---|---|
| Shared ambiguity survives the derivative and KKT checks | Construct explicit extremizers, verify forward optimality independently, vary moment paths, bound the size of a stable neighborhood or demonstrate fragility | State the class and size of ambiguity. Distinguish existence from typical prevalence. |
| Ambiguity occurs only with independent continuations in a data set | Test majorization, count-coefficient constancy and anchoring. Compare fixed versus free multipliers and vary the common cap | Identify the freedom responsible and give positive conditions protecting the order. |
| The class is empty | Separate feature-order failure, derivative bounds, shared constraints, tied values and boundary signs. Produce a witness or a lower bound on relaxation | Give a compatibility result. Leave the ranking undefined until a new class is explicitly studied. |
| Bounds straddle zero | Reconstruct candidates, rescale, use exact small arithmetic or validated intervals, obtain both a feasible lower and safe upper margin | Report possible, excluded and unresolved labels separately. |
| Anchoring makes the result look unique | Vary the cap, insert interior perturbations, change scale and compare with a directly added observation | Explain whether identification came from evidence or the convention. |
| Theory is known or helium adds little | Pursue the simultaneous winner criterion, fixed-gap characterization or minimax probe result. Test the non-helium examples again | Recommend a methods paper only with substantive additional insight. Otherwise retain the result as a supporting analysis. |

For a strong core result, attempt two deeper extensions in this order. First derive sharp sensitivity to bounded derivative error, including a counterexample to uniform stability if it fails. Second ask when a sequence of increasingly dense probability knots forces score intervals to contract. For fixed derivatives bound the contrast width by the sum of gap widths weighted by absolute count contrasts. Test the candidate bound $(L-m)\max_i h_i/2$ by using $\sum_i c_{si}h_i=1$ for each normalized table. Check whether a better constant is possible. State how dimension and unconstrained regions enter. Test a refining sequence and a sequence with a persistent hole. Do not let these extensions delay completion of the core report.

## M6. Produce the mathematics report

Use a compact first-page conclusion and a theorem dependency table. Order the report as problem and previous work, sharp positive and negative results, worked examples, simultaneous optimization, synthetic tests, limited helium application, remedy and limitations. For each result identify assumptions, proof location, executable witness, applicability and whether it is new. Put the full proofs and residual audit in the appendix.

| Figure | Content and comparison |
|---|---|
| MATH-F01 | Four panels for the exact shared reversal. Show both probability vectors and moments, curvature on the four altered cells, derivative agreement at knots, and the signed score changes. Include the exact rational difference. |
| MATH-F02 | Tail extensions and interior gaps side by side. Plot observed cap, reconstructed values, full-domain curvature and score bands. Compare common and independent changes. |
| MATH-F03 | Pairwise interval matrix beside joint possible-winner margins. Mark true winners, exact ties and unresolved signs. Include a protected order and an ambiguous order. |
| MATH-F04 | Widths and forced-order fractions across curvature, residual and path budgets. Show incompatibility separately from zero width. Include seeded uncertainty where justified. |
| MATH-F05 | Which extra observation helps most. Compare worst remaining width and number of possible winners for anchoring, midpoint, uniform and minimax probes, including a failure case. |
| MATH-F06 | Helium application. Contrast archived costs and enlarged-family costs, measured-domain versus full-domain penalties and any admissible score bands. Explicitly label changes of class. |

Provide tables of theorem scope, nearest prior work, example certificates, solver verification and claim status. Shortlist the two or three figures that carry the argument. Keep the rest available. For each row in `results/MATH_claims.csv` include an ID, statement, assumptions, status, proof, input, command, numerical check, figure, closest precedent and strongest limitation.

### M6.1. Required runnable interface and completion test

Implement the following interface or provide thin wrappers with these names. These are new commands to build. Run them from the repository root in the project environment. The fixture stage must finish before the new protocol freeze. Use saved phase 1 definitions only for the baseline. The `all` command must resume a valid frozen run and include reserved tests once eligible. It must never silently replace a lock.

```bash
python studies/mathematics/run.py audit
python studies/mathematics/run.py fixtures
python studies/mathematics/run.py freeze
python studies/mathematics/run.py all --resume
python -m pytest -q studies/mathematics/tests
python studies/mathematics/run.py verify
python studies/mathematics/run.py report
python studies/mathematics/run.py verify --reports
```

Document separate fresh-output, synthetic-only and optional helium runs. Checkpoint after M0 and exact examples, after the tested solver, after the frozen evidence program and after the report replay. An acceptable closeout contains a proof or corrected counterexample for each main target, verified benchmarks, a winner analysis independent of helium, a scoped application or recorded access limitation and the separate MATH report and appendix. Explicitly answer **what can be learned from maximizers alone, what extra information resolves, and whether the result warrants a standalone paper**.

### Quality checks and the joint handoff

- Every primary table or figure must be reproducible from a versioned command and a machine-readable input table. Provide vector PDF and 300 dpi or better PNG, plotted coordinates, a complete caption with units, source and uncertainty definition, and a short interpretation. Use consistent symbols, accessible colors plus line styles, clear panel letters, meaningful titles and legible axes at print size. Keep diagnostic failures visible. Use composite panels when they answer one question.
- Generate report numbers from checked tables. Include a one-page executive summary, statement of new contributions, strongest competing explanation, comparison with previous work, negative evidence, limitations, claim-by-claim uncertainty and a reproducibility index. Put full proofs, control grids, sensitivity, retries, broad figure gallery and failed cases in the technical appendix. Each report must be intelligible on its own. Write research reports for the authors. Do not draft, submit or upload journal papers.
- Supply editable report sources, a local bibliography and a working build command. Verify numerical joins from claim to table to figure, rerun tests and a clean replay of the central conclusions with a separate output directory. Open rendered PDF pages, inspect labels, clipping, fonts, tables and references, fix layout and recheck. Record any checks that could not be run. Preserve evidence for dissenting results.
- Maintain `studies/README.md` linking each finished report, appendix, code, commands and latest status. In the index link every central result to the relevant track, with a single primary owner. MATH owns inverse compatibility, uncertainty in entropy rankings and the general theorems. PHYS owns the spectral observation rule, asymptotics, pressure tests and response comparisons. Maintain `studies/overlap.csv` with columns `asset_id,description,primary_owner,source,phase1_status,math_use,physics_use,attribution,license,shared_limit`. Shared loaders, spectra, definitions and validation controls are legitimate. Count a result once. Attribute any reuse, cite the companion analysis when available, and avoid duplicate prose or presenting the same central figure twice.
- At the end update `studies/decision.md`. For each direction give the strongest defensible sentence, its decisive evidence, closest prior result, main reviewer objection, unresolved dependency, journal fit and fastest scientifically defensible next step. Rank the two by readiness and by upside separately. Recommend two distinct submissions, one primary plus a deferred study, one combined paper, or neither. Explain what could change the decision. Prioritize a ready contribution for Rafael without delaying it for a speculative second study. Consider Physical Review E first and Physical Review Research only when the breadth and new evidence support it. Exclude JSTAT. No promise of acceptance.
- In a standalone run finish the assigned report and leave the other entry as pending if needed. In a combined run deliver both reports and both appendices before final synthesis. Give the user actual file paths, the main findings and uncertainties, test results, commit IDs, remote verification or withheld status and a concise list of genuine blockers. A shared decision memo cannot substitute for either research report.
