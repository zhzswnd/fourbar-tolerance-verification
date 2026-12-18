# Figure S1 | Closed phase charts and exact sign cells

Purpose: make the full-cycle part of Proposition 2 visible. This 157 × 63 mm diagram is a mathematical illustration, not an empirical trace or an angle grid. Code: `phase_cells.typ`, used by the supplement and `Figure_S1.typ`; rendered by Typst 0.15.1 with OpenAI tools assistance in writing the code. It is not a generative bitmap.

In panel (a), use $u=s(1-t^2,2t)/(1+t^2)$, with $-1\le t\le1$. For s=+1 the arc goes from the bottom seam through the right midpoint to the top seam. For s=−1 it goes from the top seam through the left midpoint to the bottom seam. Both arrows are counterclockwise. Angle labels are in radians; t is dimensionless. The curves are drawn with cubic quarter-circle approximations for display; the proof uses the exact rational map, not drawing coordinates.

Panel (b) uses only the exact polynomials in the example in S1: $p=t(2t-1)^2,\ q=2t-1$. Their displayed open-cell representatives are −1/2, 1/4 and 3/4; signs are constant across each corresponding cell. The square seam markers at −1 and 1 are retained even though neither example polynomial vanishes there. The filled root markers at 0 and 1/2 are evaluated separately by the closed walk. The open walk skips those evaluations by Corollary 1. At 1/2 the multiplicities are 2 and 1. This example uses p and q as local scalar names, not the vector of four lengths. A joint event is tested on the original gates, not inferred from an eliminant alone.

The audit checks the exposed native sign entries against independent rational arithmetic, the endpoint and midpoint correspondences and the assembled PDF. Dashed and solid arcs plus open circles, solid circles and squares distinguish the constructions in monochrome. Label sizes are 9–10.5 pt at the final width. The review rendering is not the source data.


