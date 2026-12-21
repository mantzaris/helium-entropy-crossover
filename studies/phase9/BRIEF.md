# Phase 9. Three independent investigations and full manuscript drafts

You are the local Codex Desktop research agent. Execute this assignment through verification, manuscript drafting and packaging. Begin with the existing research checkout. The authors are independently editing PRE and PRB. Their work must continue uninterrupted.

## 1. Mandate and destinations

Local repository: `/home/meow/Documents/repos/helium-entropy-crossover`

Repository identity: https://github.com/mantzaris/helium-entropy-crossover

Pilot program: `/home/meow/Documents/Codex/2026-12-18/new-chat/outputs/helium_paper_pilots.py`

The checkout was at `2317bfbb30e1a8934c42fdd2445ead282a15daa0` when this brief was prepared. Inspect the actual state, keep later changes, and use the local research material. The public subset is incomplete.

| Priority | Scientific question | Research directory | Manuscript directory |
|---|---|---|---|
| A | When does increasing Renyi order lower the temperature of maximum energy-bin entropy? | `studies/phase9/physica_a/` | `papers/PhysicaA/` |
| B | How does choosing and calibrating a helium heat-capacity series affect an engineering calculation? | `studies/phase9/cryogenics/` | `papers/Cryogenics/` |
| C | What can exact calorimetry and momentum-sensitive measurements identify about a nonmonotone dispersion? | `studies/phase9/normal_density/` | `papers/JLTP/` |

Physica A and Cryogenics are the requested targets. Journal of Low Temperature Physics (JLTP) is a provisional target for C. Evaluate whether a different physics journal would be stronger after seeing the findings. Keep the specified directory names stable.

Deliver three full, readable first drafts for private scientific author review, each with its own results and a separate honest publication decision. Complete the investigatory work before writing the corresponding scientific conclusions. An unsuccessful hypothesis is an acceptable outcome. Write the strongest defensible account of it, mark a weak draft for internal review and explain what it lacks. Never manufacture a publishable story or use one work's results to fill a gap in another.

## 2. Protect concurrent author work

1. Inspect applicable repository instructions, `git status --short --branch`, current HEAD, the index, local branches, tracked remote and existing destinations. Record the starting versions. Work on local `main` only. Create no other branches. Do not pull, switch away from author work, stash, reset, clean, rebase, amend or rewrite history. Do not push or publish anything. The checkout contains private ancestor `996d963`. Preserve it.
2. Your tracked write scope is `studies/phase9/`, `papers/PhysicaA/`, `papers/Cryogenics/` and `papers/JLTP/`. Use ignored `runs/phase9/` for temporary work and local exports. Keep every other path read-only, including `papers/PRE/`, `papers/PRB/`, `papers/README.md`, prior studies, tests, manifests, `plan/`, untracked `plan2/`, and collaborator inputs. Do not run old generators with their original output paths. Do not compile PRE or PRB in place. If any new destination already exists, inspect and resume safely without overwriting human work.
3. Make a read-only baseline record of relevant versions and checksums. If authors edit other files during execution, leave those edits exactly as found. Never revert changes to make verification pass. Compare your own commit paths separately from unrelated changes and check for simultaneous changes to your inputs.
4. Stage explicit owned files only. Inspect each staged diff and use path-limited commits so a pre-existing staged author change cannot enter your commit. Commit substantial verified milestones on local main. If an index conflict or branch change prevents a safe commit, preserve the work and continue independent analysis where safe. No broad staging, uploading, external communication or public release.
5. Keep restricted data, private notes, extracted source rows, PDFs from publishers, raw caches, virtual environments and logs out of commits and handoff archives. Respect input licenses and record permissions still to be confirmed. Use source locators, content digests and reproducible extraction instructions.

## 3. Read and reproduce before extending

Read in this order. Use repository-relative paths unless absolute.

1. `papers/README.md`, then both existing journals' `main.tex`, `supplement.tex`, `references.bib`, `review/REVIEWER_NOTES.md` and `review/evidence.csv`. Check figures and captions for overlap. Use their current state plus the Phase 8 baseline if revisions are in progress.
2. `studies/phase6/README.md`, `studies/phase6/AUTHOR_DECISIONS.md`, `studies/phase6/CONTRIBUTION_MAP.csv` and both Phase 6 research and technical reports. Follow cited proof records, discrepancies and evidence files. Inspect the original `docs/decision.md`, `docs/prior_work.md` and `report/src/technical.tex`, especially G.1-G.6.
3. A uses `results/resolution.csv`, `results/exponents.csv`, `results/chain.csv`, `src/helium_entropy/physics.py`, `src/helium_entropy/mechanisms.py`, `src/helium_entropy/extensions.py`, `studies/physics/phase4/src/histogram.py`, `studies/physics/phase4/results/target_grid.csv` and `runs/phase4/private/p*.npy`. B uses the Phase 5 and 6 physics results, source crosswalk, `studies/physics/phase6/src/b6source.py` and `runs/phase5/sources/db`. C uses the Phase 6 physical definitions, exact-interval argument, `src/helium_entropy/external.py` and `.external/public/anc/DispersionP0allRange.txt`.
4. Read the pilot script in full. The inspected version has SHA-256 `a67b5c566f2f598f3563b911c012c050962db2cfcef18818a8c8c89c4688412c`. Review any differences. Run it from the repository root using the existing environment.

```bash
cd /home/meow/Documents/repos/helium-entropy-crossover
.venv/bin/python -B /home/meow/Documents/Codex/2026-12-18/new-chat/outputs/helium_paper_pilots.py .
```

If the external script is unavailable, implement the three pilot checks from this brief and report that the original script was unavailable. If inputs are missing, recover them from authorized local sources or permitted published originals, checking versions. Reconstruct targets in isolated scratch if necessary. Never substitute the target distributions for missing original fitted forward arrays. Record any substitutions and their effect. Proceed with unaffected work.

## 4. Research organization and standards

Create `studies/phase9/README.md` as the index, `PROTOCOL.md`, `OVERLAP.csv`, `DECISIONS.md` and `VERIFICATION.md` in the same directory. Preserve this assignment there as `BRIEF.md`. Each track gets a README, source, configurations, tests, derivations, literature notes, numerical results, figures and a separate findings report. Use a shared directory only for genuinely common utilities. Provide a documented command per track and one reproducible entry point for all three. The final research code must run without the external pilot script.

- Freeze the extension protocol before new sweeps. State known pilot values, hypotheses, controls, held-back tests, error metrics, tie rules, physical domains and decision criteria. All existing project evidence is previously seen. Record changes to this protocol and disclose exploratory selection.
- Search primary literature for each track and verify identifiers, equations and what the sources actually establish. For the closest papers record the precise overlap, remaining gap and any novelty claim that must be narrowed. Check publisher guidance for each target. Keep a dated access log. Report inaccessible material honestly and use reliable available alternatives. Never invent citations, permissions or experimental inputs.
- Reproduce the baseline and verify headline results through a different derivation, algorithm or implementation. Repeating a script tests reproducibility only. State that computational checks are machine-assisted. Do not label them as independent human review.
- Start on CPU with the existing project environment. Check the connected NVIDIA RTX 5000 Ada 32 GB eGPU over Thunderbolt only if a real bottleneck merits testing. Benchmark including transfers, verify agreement with float64 CPU calculations and use the GPU only for a demonstrated gain. No driver changes or paid compute. Time representative jobs, checkpoint progress and prioritize decisive experiments over large sweeps. Keep working on other tracks if a particular input or calculation is blocked.

### Contribution boundaries

PRE owns common-generator inverse optimality, entropy-ranking and simultaneous-winner results, spin classifications and the conditional reconstruction analysis. PRB owns optimized-window crossing order, finite-heat non-identifiability, the fixed-pair reversals, the pooled calorimetric certificate, the nine-reading result, pressure-marker failure and detector analysis.

Map relevant main, appendix and supplemental results to the new questions in `OVERLAP.csv`. Identify reused data and methods openly, including the original contribution of George-Rafael Domenikos. Do not recycle manuscript text, claim older controls as new discoveries, or count common data as independent confirmation. Keep the three papers independently intelligible. Cross-reference companion work accurately according to its actual publication status.

## 5. A. Physica A

Working title: *Entropy-order dependence of spectral maxima in thermally occupied bosonic systems*

### Reproduction

For normalized occupied energy-bin masses \(p_i(T)\), use natural logarithms and define

\[
 H_\alpha(T)=\frac{\log\sum_i p_i(T)^\alpha}{1-\alpha},
 \qquad \mathcal T_\alpha=\arg\max_{T\in I} H_\alpha(T).
\]

Treat \(\mathcal T_\alpha\) as a set until uniqueness is established. Use Shannon at 1 and minus the log of the largest probability at infinity. Explain the distinction between an energy-histogram entropy and the thermodynamic entropy of helium.

- Reproduce the 60 settings at 2.50 atm, comprising five widths, four origins and three interpolants. Check the seven orders \(1,1.5,2,3,5,10,\infty\) in the original window. The pilot reports 60 nonincreasing sequences and a median Shannon to min-entropy shift of 210 mK, ranging from 130 to 270 mK.
- At 15.625 mK bin width reproduce 22 pressure slices, 0.35 through 1.20 K at 10 mK steps, with 41 orders. Use 1 through 4 by 0.125, then 4.5 through 8 by 0.5, then 10, 12, 16, 24, 32, 50, 100 and infinity. The pilot found zero increases across 880 dependent adjacent comparisons. At 2.50 atm the seven peak locations are 0.94, 0.87, 0.80, 0.78, 0.77, 0.73 and 0.70 K. Check the actual maxima, near ties, secondary peaks and boundary cases. Distinguish pressure labels from independent experiments.
- Verify the opposite trend for the three-bin Bose system with energies \((1,2,4)\), degeneracies \((1,1,15)\), and \(p_i\propto g_i/(\exp(E_i/T)-1)\). The pilot gives \(T_2^*=1.379565716\) and \(T_\infty^*=1/\log 2\). Prove global optimality analytically using \(x=\exp(1/T)\) and a polynomial sign analysis.

### Investigation

1. Explain direction of motion. For smooth positive bins and a unique nondegenerate interior maximum, derive \(dT^*/d\alpha=-H_{T\alpha}/H_{TT}\). Test the sign criterion from the covariance of \(\log p_i\) and \(\partial_T\log p_i\) with weights proportional to \(p_i^\alpha\) at stationarity. Establish the hypotheses and treat the Shannon limit separately. Address mode switches and tied global maxima without differentiating through a switch.
2. Seek a sufficient condition with physical meaning. Start with disjoint bands \(p=((1-x)u,xv)\) and fixed conditional shapes. Derive the optimal mixing fraction and how the two conditional Renyi entropies order the maximizing temperature when \(x(T)\) increases. Then quantify errors due to changing shapes, overlap or background. Test an actual prediction on a withheld model or parameter family.
3. Derive the edge powers for \(E-E_0\sim c|k-k_0|^\nu\) in transverse dimension \(d_\perp\). For \(0<\beta=d_\perp/\nu<1\), study \(\alpha_c=1/(1-\beta)\), including the logarithmic borderline. Explicitly test whether this asymptotic result helps predict the finite-temperature maximum. Credit known generalized dimensions and inverse-square-root examples. Avoid identifying an entropy-order threshold with a thermodynamic phase transition.
4. Compare frozen and temperature-varying dispersions, bin widths from 3.90625 to 62.5 mK, shifted origins, linear and smooth interpolants, and representative Gaussian blur levels. For frozen inputs refine temperature and competing extrema directly. For moving input with only a 10 mK grid, label interpolation as model dependence. Never imply unsupported measurement precision. Test acoustic-only, gapped-chain, continuous roton-shell and counterexample controls. Add a genuinely different spectrum or analytically solvable benchmark. Investigate a dimensionless collapse only with a baseline and an out-of-fit check.
5. If the trend breaks, localize the first robust violation, distinguish grid artifacts from true branch changes, and report both regimes. If it survives, state the tested domain and give theoretical conditions or a quantitative model. A finite sweep cannot certify monotonicity on a continuum.

### Displays and decision

Build new figures for the entropy curves and their maxima, pressure by order with missing regions marked, mechanism versus actual migration, resolution sensitivity and a counterexample. Tabulate effect sizes, ties and control results. Recommend an independent submission if a defensible mechanism, classification or out-of-fit prediction adds to the descriptive pattern. A plot of the 880 comparisons alone is insufficient.

## 6. B. Cryogenics

Working title: *Thermometric sensitivity of thermal calculations for subkelvin liquid helium-4*

### Reproduction

Re-extract the 66 historical readings from Donnelly and Barenghi, Table 7.1, and check series membership, units, exponents, temperature scales and corrections. The restricted series counts for Greywall, Wiebes and Phillips are 28, 10 and 28. Trace the original reports and the Greywall erratum. Check which corrections the compilation already incorporated. Do not apply one twice.

First use the compiled saturation capacity \(C_s\) directly. Interpolate \(C_s/T^3\) with a shape-preserving piecewise cubic, multiply back by \(T^3\) and integrate over 0.40 to 0.80 K. Independently check by exact piecewise polynomial integration or separate quadrature.

| Series | Pilot integral in mJ/mol |
|---|---:|
| Greywall | 10.847233 |
| Wiebes | 11.232669 |
| Phillips | 11.064979 |

Check the span relative to Greywall of 3.5533%. Reproduce the illustrative temperature-axis shifts in the same source order. The span is about 1.9685% for \((-1,+1,0)\) mK and 5.1624% for \((+1,-1,0)\) mK. These calculations use fixed tabulated heat values. They are sensitivity examples with no estimated probability or assigned laboratory fault.

### Investigation

1. Specify one useful engineering decision before tuning. A good example is the predicted final temperature for a known heat pulse, with the calibration needed to keep that prediction within a stated illustrative tolerance. Specify the liquid quantity, thermodynamic path and apparatus assumptions. Give the primary outcome in mK and energy units. Test a range of physically consistent operating points.
2. Separate \(Q_s=\int C_s\,dT\), \(\Delta S=\int C_s/T\,dT\), \(\Delta H=Q_s+\int V_m\,dp_{\rm sat}\), and a true fixed-volume calculation using \(C_V\). Explain when each expression applies. Use consistent pressure and volume units and a documented property source. A sealed cell, saturated liquid and evaporating bath can require different balances. Include vapor, mass exchange, vessel heat capacity and heat leaks when required by the chosen example, or restrict it explicitly to an idealized liquid contribution.
3. Compare intervals 0.40-0.80, 0.45-0.55, 0.65-0.75 and 0.70-0.80 K. Stay within each source's measured support after shifts. Compare interpolation of \(C_s\), \(\log C_s\) and \(C_s/T^3\), linear interpolation, the recommended compilation curve and an independently motivated property model valid in the same phase and range. Check uneven sampling with common-grid and downsampling controls. Identify common input ancestry.
4. Derive sensitivity of forward heat and inverse final temperature to offsets, gains, end temperatures and volume or pressure. Under a nonlinear calibration \(T_{\rm true}=f(T_{\rm read})\), examine the effect on the inferred heat capacity through the temperature differential as well as on the abscissa. Compare source-wide, shared and differential offsets, gain, curvature, and defensible correlated-error scenarios. Separate instrument and interpolation uncertainty. Keep deterministic bounds separate from simulations using explicitly assumed distributions. Do not treat tabulated percentages as independent Gaussian standard deviations by default.
5. Withhold entire series and temperature blocks, estimate prediction errors, and investigate whether one practical calibration strategy or placement of a small number of new measurements reduces the worst-case error on unused cases. Benchmark against simple alternatives. Include at least one synthetic recovery experiment with known truth. If the historical spread disappears under credible harmonization, quantify that result and revise the title and conclusion.

### Displays and decision

Provide a reusable offline calculation with documented inputs and tests. Plot source differences, heat integrals, temperature errors for the example device or idealized liquid, and calibration tolerance versus operating interval. Give an uncertainty budget and a table of explicit operating recommendations with conditions. Assess full article versus technical note. If no practical conclusion survives, mark the draft as an internal sensitivity study. Keep PRB's minimax and nine-reading results as background only.

## 7. C. Normal density and inverse dispersion

Working title: *Identical calorimetry and distinct normal-fluid responses in isotropic excitation spectra*

### Reproduction

Work initially with a temperature-independent isotropic dispersion, fixed cutoff, a single mode per wave vector, and a finite, integrable radial measure. State wave-vector units, energy convention \(E=\epsilon/k_B\), all dimensional prefactors and the low-energy conditions. Reproduce the Godfrin all-range SVP composite using the exact ancillary version in the repository.

Let \(k\) be in inverse angstroms and \(E\) in kelvin. On \(1.5\leq k\leq2.2\) define

\[
 K(k)^3=k^3+sB(E(k)),\qquad
 B(E)=64[u(1-u)]^3,\qquad
 u=\operatorname{clip}((E-8.7)/1.6,0,1).
\]

Use the identity outside and set \(\widetilde E(K(k))=E(k)\). Check both endpoint energies, positivity and invertibility. Test \(s=0.001,0.01\) in inverse cubic angstroms. At 0.70 K the pilot relative changes in normal density are about +30.72 and +307.20 ppm. Reproduce the six thermal checks between 0.35 and 0.85 K and the near-machine-precision heat agreement. Verify signs and absolute quantities against independent integrations in the transformed coordinate.

### Investigation

1. Prove or correct the energy-measure identity. The volume difference for an energy test function \(F\) reduces to \((s/3)\int F(E)\,dB(E)\) along the modified segment. State the conditions for cancellation and extend to the relevant measures and integrable weights. Distinguish analytic equality at every temperature from agreement at a few numerical points.
2. Analyze why the extra momentum weighting in \(\rho_n\) breaks this invariance. Derive a first variation, sign or strict inequality if available, and a constructive inverse result. Check whether the gap, local effective mass, sound speed and cutoff can all remain fixed. State which dispersion anchors actually move.
3. For energies with several monotone inverse branches, characterize what is identified. Study signed sums of cubes from enclosed phase volume and fifth powers from the momentum-weighted measure. Prove the transform inversion needed for each observable under explicit hypotheses. Test one, two and three inverse branches, with and without one known branch. Use Jacobian rank and an explicit admissible construction where possible. Treat local identifiability, global uniqueness and stability as distinct questions. Avoid assuming that counting constraints proves nonuniqueness.
4. Sweep deformation sign, amplitude, support, smoothness and location. Include the identity, a monotone control, a smooth analytic dispersion and alternative interpolants. Check \(K'>0\), branch ordering, cutoffs and physical units. Quantify energy shifts at actual measured momenta alongside the size of the response change. Keep relative pair agreement separate from absolute experimental fit. If enforcing measured knots or physical curvature suppresses the effect, show by how much. Never label an arbitrary deformation experimentally admissible.
5. Evaluate whether adding a momentum-sensitive measurement breaks the degeneracy. Treat second sound only within a justified hydrodynamic regime with a consistent equation of state. If that bridge is unsupported, keep it as a future test. Explain explicitly why the energy-only window crossing stays unchanged when its entire energy measure is preserved, in contrast to PRB's finite-data question.

### Displays and decision

Show original and deformed dispersions with a magnified difference, preserved cumulative radial energy measure, signed normal-density change versus temperature, deformation restrictions versus response, and the branch identification result. Require a substantial theorem, useful bound or rigorous new physical distinction beyond the familiar fact that heat capacity measures a density of states. If the construction is already known, identify the strongest remaining distinct result or recommend holding the draft.

## 8. Literature starting points

Search beyond these leads. Verify titles, editions, DOI metadata and specific statements against original sources. Identify the closest precedents and read the relevant sections before claiming a gap.

- Shared origins include [Domenikos, Chew and Leong](https://arxiv.org/abs/2604.24802) and the [archived helium computation](https://github.com/RDomenikos/Generative-Entropy-Superfluid-Helium/tree/601f6a6472ff1352e9b9ebb0dae6ba6842c641d9). Credit the separate supplied pressure fits where used.
- For A check [Van Hove](https://doi.org/10.1103/PhysRev.89.1189), [Hentschel and Procaccia](https://doi.org/10.1016/0167-2789(83)90235-X), [Canosa, Rossignoli and Portesi](https://doi.org/10.1016/j.physa.2005.11.044), the square-root example in [Ott, Multifractals](https://doi.org/10.1017/CBO9780511803260.011), and work on conditional Renyi entropy, effective numbers, thermal majorization and the order dependence of entropy extrema.
- For B check [Donnelly and Barenghi](https://doi.org/10.1063/1.556028), [the Oregon source key](https://pages.uoregon.edu/rjd/vapor8.htm), [Greywall](https://doi.org/10.1103/PhysRevB.18.2127), [the erratum](https://doi.org/10.1103/PhysRevB.21.1329), the original Phillips and Wiebes sources, [Sun, Yang and Huang](https://doi.org/10.1016/j.cryogenics.2026.104335), relevant thermometer scales, helium property correlations and subkelvin calorimeter validation studies.
- For B and C check [Godfrin et al.](https://doi.org/10.1103/PhysRevB.103.104516) and [versioned ancillary data](https://arxiv.org/abs/2012.09067v1). For C inspect [Hague](https://arxiv.org/abs/cond-mat/0703812), [Ming et al.](https://doi.org/10.1209/epl/i2003-00288-6), inversion of phonon densities, equimeasurable dispersion relations, inverse-branch transformations, momentum moments and Landau's normal-fluid formula.
- Consult the current official instructions for [Physica A](https://www.sciencedirect.com/journal/physica-a-statistical-mechanics-and-its-applications/publish/guide-for-authors), [Cryogenics](https://www.sciencedirect.com/journal/cryogenics/publish/guide-for-authors) and [Journal of Low Temperature Physics](https://link.springer.com/journal/10909/submission-guidelines). Follow updated official links if moved. Record the checked version or any unconfirmed requirements. A blocked website must not halt the research or drafting.

## 9. Draft and package all three papers

Create each manuscript directly in its own specified sibling directory. Reserve the directories early, then finish all three investigations and the overlap review before finalizing the drafts. Each project must contain the following.

- `main.tex` and `main.pdf` with a complete abstract, introduction and relationship to prior work, physical definitions, mathematical development, methods, results, validation and controls, limitations, discussion, specific conclusions and inline appendices.
- `supplement.tex` and `supplement.pdf` for longer derivations, auxiliary cases, numerical checks, uncertainty analysis, adverse findings and detailed reproducibility. Use a single local `references.bib` per project and resolve citations in each document independently.
- `figures/` containing only the project's active local assets. Include editable LaTeX tables directly in the two TeX files. No external body fragments, paths to other projects, symbolic links, shell escape or runtime data downloads. Include permitted, necessary nonstandard class or bibliography style files and licenses when appropriate.
- `README.md` with build instructions, provisional status and author decisions. Include private `review/REVIEWER_NOTES.md`, `review/evidence.csv` and `review/reserve/`. Connect each central claim, displayed number and figure to its calculation, inputs, script, assumptions and numerical tolerance. Keep source IDs in TeX comments. Keep internal work notes out of the scientific manuscript.

Write actual journal prose from the first abstract sentence through the conclusion. Avoid section-planning bullets, empty placeholders for results, internal phase narratives, inflated priority language and unexplained precision. Give proofs for central results and make the articles readable without the supplements. Include important negative controls next to the claims they qualify. Reserve the broader exploration for supplements and private reports. Use the cited publisher's current LaTeX approach. Check the installed `elsarticle` class for A and B. For C obtain a permitted official current Springer Nature template if appropriate. If unavailable, provide a compiling conventional fallback and identify its status in the README. Do not label a fallback compliant.

Use George-Rafael Domenikos first and Alexander V. Mantzaris second as provisional author-review bylines consistent with the existing work. Reuse their verified spelling, affiliations, emails and ORCID comments from the Phase 8 sources. The previous third-author instruction covered PRB. List Emmanouil D. Rogdakis as a possible contributor for the new helium work in the private decisions record pending author confirmation. Follow any later explicit authorship instructions and never invent participation or consent. Do not invent funding, corresponding-author roles, CRediT statements, approvals, AI disclosures or data availability. Record actual tool use and flag required author statements privately. Prepare anonymized variants only if required.

Design fresh, publication-quality figures with descriptive captions, units, meaningful tolerances, legible labels, panel letters, colorblind-safe distinguishing marks and clear separation between model predictions, historical observations and synthetic examples. Prefer vector PDF. Inspect actual printed sizes, zoomed equations and grayscale readability. Retain useful alternatives, failed forecasts and sensitivity sweeps in the research record. No filler or fixed figure quota.

## 10. Verification and completion

1. Verify the analytical derivations, units, limiting cases and numerical claims against an independent calculation where practical. Record failed cases and unresolved gaps. Test a fresh run of each new pipeline in isolated output locations. Run relevant regression tests while directing caches and writes away from the original research. Distinguish exact, bounded, empirical and conjectural findings.
2. Compile all six documents from clean temporary copies in each build order. Resolve missing figures, citations, bibliography entries, broken references, overflow and float issues. Inspect every rendered page, including figure axes and captions, and compare the final displayed numbers to the result records. Record any remaining defects.
3. Produce three self-contained editable ZIPs and a separate private author-review archive under `runs/phase9/exports/`. Include current previews in the editable packages. Exclude private review notes, restricted inputs and prior papers from those packages. Verify extracted builds after removing previews and auxiliary files. Generate SHA-256 checksums. Keep the actual editable source and compiled PDFs in the repository's three new paper directories.
4. Commit substantial milestones separately on local main. Suggested sequence is protocol and pilot replay, each of the three research tracks, each of the three draft projects, then integrated verification and decisions. Check every commit against the allowed paths and verify that PRE, PRB and any unrelated author work remain untouched by your changes.
5. In `studies/phase9/DECISIONS.md` compare the five papers. Give each new paper a recommendation of proceed, revise or hold, with the strongest verified result, closest prior work, overlap risks, remaining validation, and the most important decision for the authors. Rank by both scientific contribution and speed to a defensible submission.

Finish with direct absolute local links to the three editable projects, six PDFs, research reports, decision record, verification and archives. Summarize reproduced and revised pilot results separately from discoveries, important failures, CPU or GPU use, elapsed time, test counts, actual commits and outstanding limitations. Make clear that the authors retain submission and release decisions. Do not stop after writing a plan, creating directories, reproducing the pilot or preparing outlines.

