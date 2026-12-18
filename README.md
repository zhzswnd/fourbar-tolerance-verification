# R12 | Local rocker-angle envelopes and full-cycle vertex tests for planar four-bar linkages with dimensional tolerances

Research data and calculation records for the article by Zhiyang Huang. This standalone deposit excludes manuscript files, earlier paper archives, third-party articles and the private reference library. The numerical results use specified mechanisms and constructed tests. No new bench measurements are included. See literature/source_map.md for source locations.

## Reproduce the archived results

Download this repository using **Code → Download ZIP** and extract it, or clone it with Git.
From the repository root, run the following commands with Python 3.9 or later.

    python unpack.py
    cd R12
    python -B code/paper_counts.py
    python -B robust/published.py

The first command uses only the Python standard library. It decodes archive.b64, checks the exact release digest and the 169 individual file hashes, saves MMT_R12_research_data.zip and extracts it into a new R12 directory. The deposit includes compressed run records and rendered figures. The two computation commands require the dependencies described below.

The SHA-256 digest of MMT_R12_research_data.zip is
`434873053caae6bd74189b95a0668df1fae521e248939c22b101a897808c3f21`.

The [browse](browse/) directory provides the text files for online inspection. Use the extracted R12 directory for reproduction. To cite the data, include the author, article title, R12 and the Git commit identifier.

## File map and verification scope

| Directory | Content |
| --- | --- |
| code, results | Core proofs and solvers, reconciled counts, numerical bounds |
| methods, trials | Exact predicates, interval comparisons and recorded timing runs |
| extension, survey | Working intervals, constructed boxes and phase witnesses |
| design, robust | Allocation, closure perturbations and published clearance example |
| figures | Figure data and plots |
| literature | Source locations |

    python -B code/paper_counts.py
    python -B robust/published.py

The first command reconciles the six repetitions, the integer root audit, the grid and the survey. It also recomputes the equality certificate. The second checks all ten displayed angular spans and the contact interval in Section S22. The output files in results use the same names as the scripts. The absolute differences compare printed spans with recomputed values. These calculations are separate from the 486 boxes.

In the Lean 4.19.0 environment below, run lake env lean on code/Circle.lean and code/SmallBox.lean. The latter proves the localization implication under the bounds in Proposition 6. The numerical solver, differentiability and compactness hypotheses are outside these checks.

## Main results and fast checks

Use CPython 3.9.13 or a compatible newer Python with assertions enabled. Use SymPy 1.14.0, mpmath 1.3.0, NumPy 2.0.2 and Matplotlib 3.9.4 for the full suite. The first group requires only the standard library.

    python -B code/verify_contacts.py
    python -B code/local_edge.py
    python -B code/independent.py
    python -B code/a17_certificate.py
    python -B code/witness.py
    python -B design/bound.py
    python -B design/audit.py

1. Proposition 3 and S11. The independent rational reconstruction checks 51 distinct positive certificates in results/contact.json. There are 44 distinct benchmark boxes and seven design boxes. The separate counterexample is unresolved by this sufficient test. Its strict separation is established in S2 and S9. To regenerate the original contact estimates run python -B code/contact.py with SymPy available. The input search uses floating point only to propose witnesses. To check all rational signs in the local lower test use local_edge.py.
2. S9. The first two rows of results/gap_intervals.json bound the two small-crank examples. The A17 script validates a full-cycle derivative certificate. The witness script independently checks the three rejected design endpoints from S10.
3. S13. The lower bound applies to positive continuous half-widths under the specified caps. Full-cycle feasibility still requires checking the upper-bound candidate. See design/README.md for the separate dominance audit and grid data. Its reverse classification order differs from that of the original search.

## Solvers and computational studies

    python -B code/full_boundary.py
    python -B code/replay.py benchmark V6-edge-only-violation
    python -B code/replay.py limits
    python -B code/sturm_audit.py
    python -B design/bound.py --full
    python -B design/audit.py --passes
    python -B methods/verify.py
    python -B methods/point_check.py
    python -B methods/benchmark.py methods/recorded --check-only

Use methods/README.md for command working directories and the benchmark protocol. The output directory argument is relative to the current working directory. The separate comparison in S12 has four repeated serial calls per method and case. The cold-start measurements in the older evidence package are separate. methods/endpoint.py provides the general six- and twelve-degree tests. methods/degrees.py encloses tangents for rational angles in degrees. The centered interface in code/sextic.py is retained for the original 65 queries and design scripts. code/sturm_audit.py repeats root proposals, checks them with integer arithmetic, and writes results/sturm.json. Cases counted in both input collections are repeated deliberately.

To regenerate the 65 decisions and eight precision controls use code/replay.py benchmark and code/replay.py precision. Regenerate the S10 brackets using code/allocation.py and the S13 grid search using design/grid.py. The 65 inputs are in code/benchmark_cases.json. All exact matched inputs are in methods/inputs.json.

## Graphics and proof sources

Figures 1 and 2 and Figure S1 are constructed from Typst and SVG. For the remaining figures run the following in order.

    python -B code/envelope.py
    python -B code/local_plot.py
    python -B design/plot.py

Figure 3 uses local_margin.csv and window.csv, Figure 4 uses cycle.csv and cycle_margin.csv, and Figure 5 uses the design data. The lower envelope in cycle.csv includes stationary ground, crank and rocker candidates. Edge codes 0, 1, 2 and 4 denote vertex, ground, crank and rocker, respectively. The plotted samples do not determine a pass. The scientific-visualization workflow and software reference are documented in design/README.md.




## Additional checks and reproduction

The manuscript uses the six-method comparison in trials/recorded. The earlier four-method comparison in methods/recorded supplies the separate S12 table. No timings are pooled. Assertions are required throughout. Run from the extracted root. The first two checks use only standard-library arithmetic.

    python -B code/family_series.py
    python -B code/equality.py
    python -B survey/audit.py
    python -B survey/contacts.py --check
    python -B survey/second.py
    python -B trials/audit.py

The survey audit recreates the 486 boxes and the classification counts. The contact check verifies the stored comparisons and local witnesses. The second check uses different contact equations and rational intervals, including the 0.04012 mm rejection. The trials audit checks kernel hashes and schedule balance, replays the 36 determinate interval records, verifies the four fixed-box comparisons and checks the 173 cross-comparisons against archived decisions. Some checks rewrite derived summaries. To rerun the experiments use a separate, writable copy and an unused directory name for the timing series.

    python -B code/edge_screen.py
    python -B survey/sample.py
    python -B survey/contacts.py
    python -B survey/compare.py
    python -B trials/cross.py
    python -B trials/matched.py fresh
    python -B trials/controls.py fresh
    python -B trials/queries.py fresh

The first five commands replace the corresponding working-copy outputs. The last three create a new run in trials/fresh. The archived audit reads trials/recorded. Exact values and the number of queries are the comparison targets. Elapsed times depend on hardware and other activity. Use the solve function in trials/ablate.py with settings['O6'] for pruned full-cycle tests. The vertices-only option requires a valid certificate for the same box and nominal linkage and applies only to symmetric full-cycle bands.

The proof in S14 is analytic. The series program checks coefficients with rational arithmetic. The equality proof in S16 is separate from the sign-cell solver. The preceding Lean source code/Pruning.lean is limited to the five lemmas named in results/Pruning.txt.


## Local omissions, restricted phases and reuse

Run these from the root of a writable extracted copy. The first command reconstructs all 486 strict local comparisons in extension/local.json and checks the four extra controls separately. The direct survey evidence is distinct from the 416 grid witnesses in survey/contacts.jsonl. The two window commands implement the chart restriction and check it again by rational polynomial coefficient bounds. Neither phase sampling nor the plot is used to accept an interval.

    python -B extension/local.py
    python -B extension/window.py
    python -B extension/window_bound.py
    python -B extension/cache.py
    python -B extension/variants.py

The last two commands report the paired trace analysis and the three stationary tests from S18. The reuse estimates share the original durations in trials/recorded/queries.jsonl. Add --measure to cache.py to remeasure the witness-only setup, or to variants.py to perform all 1,458 stationary checks again. This replaces timing data. Keep the distributed records intact for comparison. The earlier queries_summary.json refers to full versus vertex-only calls before caching.

For the proof of Theorem 2 run lake env lean on code/Switch.lean under the same Lean 4.19.0 and mathlib installation as Pruning.lean. Six results are listed in results/Switch.txt. The theorem two_sided derives a contradiction from the signs of a continuous comparison and the geometric consequences of its zeros in two open intervals. The written derivation supplies those hypotheses. The complete mechanism model is not formalized.

## Closure displacement, working strokes and independent checks

Run with assertions enabled from the extracted root.

    python -B robust/allocate.py
    python -B robust/window_disk.py
    python -B robust/prediction.py
    python -B robust/stroke.py
    python -B robust/coefficients.py

* Table 3 and S19. The first command checks the zero-floor allocation and its positive-floor control.
* S20. The second program bounds differences from the 75 mm setting when the two configurations admit separate closure displacements. The plotting program regenerates the nominal values in Fig. S2. No sensor data are used.
* Section 4.3 and S21. The stroke program holds the nominal reference fixed, bounds the errors over each endpoint face and the middle section, and repeats this on a second geometry without full rotation. It also tests the radial slack of Section 4.2 and recomputes the survey bounds over entire cycles. These interval routines are specific to the stated examples. The general cycle solver retains its full-revolution regularity check.
* S12. The last command checks the six-degree predicate generator at seven rational arguments on both charts of eight inputs, using an independent Cartesian calculation. The integer Sturm checks in code/sturm_audit.py address roots of supplied polynomials. The two checks have distinct scopes.
* In the same Lean 4.19.0 environment, run lake env lean on code/Robust.lean and code/Window.lean. The dependencies of the three results in each file are recorded in results/Robust.txt and results/Window.txt. Window.lean covers the choice of a strict allowance, persistence on a closed neighborhood and the implication of endpoint signs. The mechanical hypotheses are derived in the manuscript.

## Scope of the supplied records

The reference numbers in both documents follow the order of first appearance in the manuscript. The order of entries in REFERENCES.bib is the same. The source map links to the papers and the dataset description. Copies of the publications and the local library are excluded. All 39 public nominal vectors are in code/benchmark_cases.json under public-fixed. The 486 stratified boxes are a separate constructed set. Shared origins and repeated queries preclude a population interpretation of the counts.