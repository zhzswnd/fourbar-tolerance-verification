# Akhadkar linkage | Reciprocal index and allocation

All lengths are in mm. The nominal vector is (254, 108, 279.4, 270.5). The half-widths of ground, crank, coupler and rocker have individual caps (0.50, 0.30, 0.50, 0.50), floor 0.02 and, in the grid calculation only, step 0.02. The floor and step are illustrative design assumptions. The assigned symmetric angular limit is 2 arctan(1/300). The outer box already satisfies the other requirements specified in the manuscript. All subboxes inherit them.

The index J = 1/h_d + 1/h_a + w_b/h_b + 1/h_c has units of inverse mm. Equal weights correspond to w_b = 1. No machining method, process capability, price, tolerance grade or measurement data are assumed. The optimization quantifies trade-offs under a specified mathematical objective.

## Reproduction from R9/

Use Python 3.9 or later, assertions enabled. The short independent checks use only the standard library.

    python -B design/bound.py
    python -B design/audit.py

The first checks the global continuous lower bound using exact rational intervals with outward square-root bounds. The second enumerates all 234375 grid points, starting only with the proposed objective values and selected witnesses. It checks that each point either cannot improve any of the listed results or violates the lower angular bound at the prescribed vertex at a rational phase. For the latter, an independent nominal unit-direction enclosure uses an integer square root at scale 10^38. The trial vector is affine in the square root, so an upper bound on the squared closure norm follows by checking both endpoints. This audit assumes the selected passes until the next checks are run.

With SymPy 1.14.0, in a writable copy, run

    python -B design/bound.py --full
    python -B design/grid.py
    python -B design/audit.py --passes

The first command adds the complete sextic verification for the continuous candidate. Its archived standard output is bound.json. The grid script replaces grid.json, front.csv and weights.csv. Its console output is recorded in grid.log. The final command also runs the unreduced full-cycle test for each distinct reported grid design and the continuous candidate, archived in audit.log. The two full-cycle tests share polynomial root sign processing. Independent checks here cover the continuous lower bound, grid dominance and strict rejection witnesses.

The five non-dominated pairs have totals 1.26 through 1.34 at increments of 0.02. The grid search tests strictly improving candidates in order, with exact objective comparisons via integer weights. Ties use lexicographic order. It calls the full test 13 times, and 21759 further allocations are rejected at t = 1/5. The audit starts with the final frontier and weighted optima, so it can bypass more candidates than the search. Its 212652 weakly dominated or tied points and 21723 strict rejections account separately for the same 234375 allocations. These are different counts for two different algorithms.

The optional search.py uses mpmath only for exploratory initialization of a candidate near a stationary point at the adverse vertex. The candidate widths were truncated to 12 decimal places and the phase and multiplier rounded. The proof in certificate.typ and bound.py is global over all admissible allocations and assumes no stationary or uniqueness condition. The reported narrow interval bounds the best objective value, not every coordinate of a minimizer or real-world production accuracy.

## Figure and software

Run python -B design/plot.py from R9/ with Matplotlib 3.9.4. It writes tradeoff.svg, tradeoff.pdf and tradeoff.png. Intended manuscript width 162 mm, height 78 mm with an axis break over the empty range 16 to 31 inverse mm. SVG text is outlined. PDF embeds TrueType fonts. Journal-specific production checks are pending. Figure data are front.csv, weights.csv, bound.json and the largest passing proportional parameter in ../results/allocation.jsonl. The d,a,b,c fields of both CSV files count steps of 0.02 mm. S and J are exact rationals in mm and inverse mm respectively. No smoothing, interpolation or random sampling is used.

Accessible description. The equal-weight grid frontier has five points. Reducing total half-width from 1.34 to 1.26 mm lowers the index from 32.33 to 12.94 inverse mm. A near-optimal continuous allocation reaches 12.90. Raising the coupler weight from one quarter to four increases its selected grid half-width from 0.16 to 0.44 mm. All bar segments report widths in link order.

Figure preparation used the scientific-visualization workflow described by T. Kassis, V. Agarwal, Y. He, D. Patel and A. M. Brueckner, [Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents](https://doi.org/10.48550/arXiv.2609.00065), 2026, arXiv v2.


