= S13. Global bounds for the reciprocal objective

All lengths here are in mm. For the tighter Akhadkar band let $H=(0.5,0.3,0.5,0.5)$ be the vector of caps. We minimize $Psi=sum_i 1\/h_i$ on feasible boxes with $0.02<=h_i<=H_i$. The minimum exists by compactness and continuity. The lower bound below holds even without the floor, provided every width is positive.

#strong[One necessary phase.] Fix $t=0.208974627$ on the positive chart and let $bold(italic(e))$ be the lower trial direction at that phase. Its vertical component exceeds $0.9993$. The vertex $(D-h_d,A+h_a,B+h_b,C-h_c)$ must satisfy
$
 norm(bold(italic(W))(h)) &>= B+h_b, \
 bold(italic(W))(h) &= (D-h_d) bold(italic(i)) - (A+h_a) bold(italic(u)) + (C-h_c) bold(italic(e)).
$
For a reference vector $p$, write $delta=h-p$, $r=norm(bold(italic(W))(p))>0$ and $g=r-B-p_b$. Put $bold(italic(v))_d=bold(italic(i))$, $bold(italic(v))_a=bold(italic(u))$, $bold(italic(v))_c=bold(italic(e))$, $alpha_b=1$ and $alpha_i=bold(italic(W))(p) dot.op bold(italic(v))_i\/r$ for $i eq.not b$. Set $bold(italic(y))=sum_(i eq.not b) delta_i bold(italic(v))_i$. Since $norm(bold(italic(y)))^2 <= 3 sum_i delta_i^2$, using $x <= r+(x^2-r^2)\/(2r)$ at $x=norm(bold(italic(W))(p)-bold(italic(y)))$ yields
$
 sum_i alpha_i delta_i <= g + 3\/(2r) sum_i delta_i^2 .
$

#strong[Global certificate.] The identity $1\/h_i = 1\/p_i-delta_i\/p_i^2+delta_i^2\/(p_i^2 h_i)$ and the caps imply for every $lambda>0$
$
 Psi(h) &>= Psi(p)-lambda g + sum_i (L_i delta_i + Q_i delta_i^2), \
 L_i &= lambda alpha_i - 1\/p_i^2, quad Q_i=1\/(H_i p_i^2)-3 lambda\/(2 r).
$
Take $lambda=12.78375609$ and
$ p=(0.365407395743,0.3,0.279686022066,0.306917841781). $
These inputs were selected numerically near a stationary design with the crank at its cap. No optimality condition is assumed. Using S1, enclose each square root of a rational endpoint $z$ between $m 10^(-40)$ and $(m+1)10^(-40)$ with $m=floor(sqrt(floor(10^80 z)))$. Rational interval arithmetic gives $0<g<2.055 times 10^(-12)$, $Q_i>14$, $L_a<0$ and $abs(L_i)<2 times 10^(-9)$ for $i eq.not a$. Since $delta_a<=0$, its contribution is nonnegative. Completing squares for the other indices and verifying the whole cycle at $p$ gives
$
 12.90364364330 < Psi(p)-lambda g-sum_(i eq.not a) frac(L_i^2,4Q_i) <= min Psi <= Psi(p) < 12.90364364334 .
$
The lower bound uses only the specified vertex and phase. The upper bound uses all 56 candidate–chart pairs and 520 sign cells. Both certificates are reproduced by #raw("design/bound.py --full") with Python.

#strong[Discrete alternatives.] With a 0.02 mm step and floor there are $25^3 times 15=234,375$ allocations. Scan totals in decreasing order. At each total scan by increasing $Psi$ until a feasible box is found or the best cost at a larger total can no longer be improved. This retains all nondominated objective pairs. For each additional coupler weight, scan all allocations by increasing weighted index until the first feasible box. Ties use lexicographic link order. Across these searches, 212,603 allocations were bypassed by objective comparisons, 21,759 failed the same vertex test at $t=1\/5$, and the complete test classified 13 more (nine passes, four rejections). Each allocation was counted once. A separate audit checks every grid point against the final objective values or a rational-phase rejection. The unreduced residual test confirms all nine grid passes and the continuous candidate, with the same root sign routines as the sextic test.
