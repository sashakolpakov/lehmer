# Matching conjugates to a geometric word's grid at several strides

Write E_D(m) for the fair collision entropy of the first m binary powers of T in Q[T]/D. Let P be the monic irreducible polynomial of a nonzero algebraic unit α, of degree d, and write H(P)=ln M(P) for its logarithmic Mahler measure. At a sufficiently slow original prime mark of width m and entropy E=hm, each marked irreducible factor P of the full doubled plateau satisfies E_P(m)≤2E, d≪E/ln(2+1/h) and H(P)≪h. These are the existing full-mask and native height estimates. The argument below applies as well when these three native bounds are given directly.

## What the separate power lanes buy

For a positive integer q set β=α^q, e=[Q(α):Q(β)] and n=⌊m/q⌋. Thus e≤q and the degree of β is d/e. Whenever q/e≤c/h for a sufficiently small absolute c, there is an injection of the d roots into the qn-th roots of unity with
\[
  \sum_i |\alpha_i-\zeta_i|^2\ll h/q. \tag{1}
\]
The q-th powers of the chosen nodes belong to distinct n-grid fibres for different conjugates of β. Exactly e chosen nodes lie above each selected n-grid node. Different values of q may use different assignments.

Indeed 1,α,…,α^{e−1} form a Q(β)-basis. Place n sites in each of the first e residue classes modulo q. These actual disjoint native subwords add directly, so their collision probabilities multiply. Adding the remaining independent sites can only reduce the collision probability, by the convolution contraction in ℓ². Therefore eE_β(n)≤E_α(m)≤2E. Moreover q≤cd/h and m/q≥(e/q)(m/d)(d/e)≥(E/(cd))(d/e). For sufficiently small h this ensures n≥8d/e and n≍m/q. Thus E_β(n)/n≪qh/e, small by the choice of c.

For the native power-basis Grams G_j of β the ratios 1+s_j=det(G_{j+1})/det(G_j) decrease. The one-bit entropy increment is at least c' min(s_j,1). Summing these increments from d/e to j≥n/3 and applying the endpoint determinant identity in the longer prefix or suffix through each site bounds every leverage of the n-site word by O(qh/e), including the first column after the word by s_n≤s_{n−1}. The finite-cycle comparison consequently assigns distinct n-grid nodes ω to the d/e conjugates β', with total squared error O(qh/e).

Write θ=arg(β'/ω)∈[−π,π] using one consistent choice per fibre. For each actual root α' above β', assign ζ=(α'/|α'|)exp(−iθ/q). Then ζ^q=ω, and the e distinct roots above β' give different branches. Furthermore |α'−ζ|≤C|β'−ω|/q, since ||β'|−1| and |θ| are bounded by C|β'−ω| and 1/2≤|β'|≤2 by the small matching cost. Summing the repeated bounds proves (1). The nearest-grid map t↦⌊tm/(qn)+1/2⌋ injects the qn indices into the m-grid and costs at most π/m at each point. The squared bound after rounding is O(h/q+d/m²).

In particular q=⌊c/h⌋ gives O(h²) for any P irrespective of degree drop. More precisely put t=⌊c/h⌋ and start q=t, then replace q by te(q). Each q divides the next (relative degrees divide at successive multiples), and q≤td, so a fixed point q=te occurs. At this stride the m-grid cost is O(h²/e) since de≤d²≪E². Markov's inequality after enlarging an angular interval by r at each end therefore bounds its original root count by the full m-grid count plus O(1+(E²/e)^{1/3}). This is only an upper comparison with the full grid. At a power-stable P, e=1.

## A discriminant estimate for the angular part

There is also a source-independent estimate separating the unavoidable radial displacement. Let P be any squarefree monic integral unit polynomial of degree d≥1 and logarithmic Mahler measure H. At every N≥C₀d, for an absolute C₀, its root arguments admit an injection into the N-grid with squared circular-distance cost at most
\[
  C\,[d\ln(2N)+NH]^{3/2}/N^2. \tag{2}
\]
Distances in turns or radians change only the absolute constant. In a slow original word this is O(h² ln(2E)^{3/2}/√E) for a marked irreducible factor: d ln(2m)≪E ln(2E) and mH≪E. The sharper distinction between (2) and (1) is the prescribed qth-power fibres in (1). For complex root matching the radial term can be added explicitly. With r_i=|α_i| one has |α_i−ζ_i|²=(r_i−1)²+r_i|α_i/r_i−ζ_i|² exactly. The radial sum is a lower bound for any matching onto the circle.

To prove (2), write a_i=exp(−|ln r_i|)α_i/r_i for the radially folded roots and p_j=Σ_i a_i^j. Let ρ=exp(−1/N). Expanding the logarithm gives Σ_{j≥1}ρ^j|p_j|²/j=−Σ_{i,l}ln|1−ρa_i conjugate(a_l)|. Each diagonal is at most ln(1/(1−ρ)). For distinct indices,
\[
  |1-a_i\overline{a_l}|\ge
  |\alpha_i-\alpha_l|/[\max(1,r_i)\max(1,r_l)].
\]
For radii on opposite sides this is equality; on the same side square and use (1−u²)(1−v²)≥0 at folded radii u,v≤1. Also |1−ρz|≥√ρ|1−z| for |z|≤1 by squaring. Since |disc P|≥1, the off-diagonal contribution sums to at most 2(d−1)H+d(d−1)/(2N). For 1≤R≤N this proves
\[
  \sum_{j=1}^R |p_j|^2/j \ll d\ln(2N)+dH.                                 \tag{3}
\]

Number grid bins cyclically. Start each argument in its floor bin and move it clockwise to the first unoccupied bin. There is a final empty bin as N>d. Each final empty bin was always empty: no argument crossed it. Hence a maximal occupied run of k consecutive bins contains exactly k original arguments. Its total squared angular cost is O(k³/N²), also for a run crossing the origin.

In a dyadic band K≤k<2K set R=⌊N/(32K)⌋. With C₀ large, R≥2 and KR≍N. Declare a run bad if at least k/2 of its original radii have |ln r_i|>1/(100R). On such a run Σ|ln r_i|≥k/(200R)≫k²/N. Since the full sum is 2H, summing over all bad runs of all sizes costs Σ_bad k²≪NH. In particular each bad run has k≪√(NH).

Use normalized Lebesgue measure on R/Z. Write F_R for the Fejér kernel, with integral one and Fourier multipliers (1−|j|/R)_+. It is ≥cR at circular distance ≤1/(8R) by its sine formula. The Poisson-smoothed counting measure µ places the Poisson kernel of radius |a_i| at arg α_i for each root (point mass if |a_i|=1); its jth Fourier coefficient is p_j up to conjugation. If |ln r_i|≤1/(100R), that kernel gives an absolute positive mass to turns of distance ≤1/(32R) from its center. This follows by integrating (1−u²)/[(1−u)^2+2u(1−cos(2πv))] over |v|≤1/(32R), using 1−u≤1/(100R). On a good run at least k/2 roots have this property and each original argument is within k/N≤1/(16R) of *every* point in that run. Hence F_R*µ≥c₁kR throughout the run. Choose C₀ so large that c₁kR≥2d. Parseval, positivity, and disjointness of same-band run arcs imply
\[
  R\sum_{\text{good runs in band}} k^2
  \ll\int|F_R*\mu-d|^2\le 2\sum_{1\le j<R}|p_j|^2.
\]
Indeed the lower integral per run is ≫(k/N)(kR)²≫Rk². Divide by R and use (3), giving Σ_good,band k²≪d ln(2N)+dH. With L=d ln(2N)+NH, every run has k≪√L. Therefore Σ_bad k³≪L^{3/2}, and the good-run sum is bounded by C L Σ_{dyadic K≤C√L}K≪L^{3/2}. This proves (2).

At the fixed stride q=te used above, (2) even isolates the radial baseline at the improved scale h²/e. Apply (2) to the minimal polynomial of β at N=n. Its degree is d/e, its logarithmic Mahler measure is (q/e)H(P)=O(1), and n≍E/e tends to infinity as h tends to zero since e≤d≪E/ln(2+1/h). The powered angular cost is O(ln(2n)^{3/2}/√n)=o(1). Lifting costs e/q² times this amount. Rounding the grid adds O(d/m²)=o(h²/e) since de/E²→0. Thus the minimum squared complex cost equals Σ_i(|α_i|−1)²+o(h²/e). Each upper-bound assignment has the prescribed branch counts before the final rounding. The radial baseline is O(H(P)²/e), as each distinct powered conjugate accounts for e equal root moduli and Σ_i|ln|α_i||=2H(P).

Neither comparison bounds fair entropy from below by a fixed fraction of the original width. The matching of conjugates alone does not identify a Galois-invariant set of grid nodes or a way of re-encoding a longer word in the original binary word.

## Comparison of the finite scattering determinant before any infinite-section bound

Fix \(0<\rho<1\), an integer \(k\ge1\), and \(n=d+k\). For a complex vector \(a=(a_i)_{i=1}^d\) with \(|a_i|\le1\), set
\[
 f_a(z)=\prod_{i=1}^d(1-\rho\overline{a_i}z),\qquad
 I_{\rho,k}(a)=\ln\det T_k(|f_a|^2).
\]
Here \(T_k(w)\) is the Gram of \(1,z,\ldots,z^{k-1}\) for the weight \(w\) and normalized circle measure \(dt/(2\pi)\). Equation (11) in [the finite scattering identity](../research/lehmer-mahler-measure/how-binary-occupancy-in-one-interval-controls-mahler-measure.md#retaining-the-spectral-cancellation) identifies this log determinant with the integral of the difference between the spectral counts of the Hankel product and its compression.

For two such vectors \(b,c\), put \(g(t)=\ln|f_b(e^{it})/f_c(e^{it})|\). Jensen's formula gives \(\int g=0\). Set \(U(g)=\inf_{s\in\mathbb R}\{ks+n\int(g-s)_+\}\). Then
\[
 -2U(-g)\le I_{\rho,k}(b)-I_{\rho,k}(c)\le2U(g),\qquad
 |I_{\rho,k}(b)-I_{\rho,k}(c)|\le n\|g\|_1.                             \tag{4}
\]
Writing \(p_j(a)=\sum_i a_i^j\), Parseval also bounds the absolute difference in (4) by
\[
 n\left(\frac12\sum_{j\ge1}\frac{\rho^{2j}}{j^2}
             |p_j(b)-p_j(c)|^2\right)^{1/2}.                           \tag{5}
\]
The difference of the folded power sums is taken before its squared norm.

Let \(J_k:\mathbb C^k\to\mathbb C^n\) embed the first \(k\) coefficient coordinates. For \(|u|=1\), multiplication by \(z\) modulo \(z^n-u\) is a unitary cyclic shift \(S_u\). Multiplication by \(f_a\) on \(J_k\mathbb C^k\) has output degree at most \(n-1\). Thus \(f_a(S_u)J_k\) is exactly ordinary coefficient convolution, independent of the twist, with Gram \(T_k(|f_a|^2)\). Because \(f_c\) is nonzero on the circle,
\[
 f_b(S_u)J_k=(f_b/f_c)(S_u)f_c(S_u)J_k .
\]
The \(k\)-dimensional volume on the left is at most the volume of \(f_c(S_u)J_k\) times the norm of the \(k\)th exterior power of the normal matrix \((f_b/f_c)(S_u)\). Its log exterior norm is the sum of the \(k\) largest \(g(\arg z)\) over \(z^n=u\). For every real \(s\) the sum is at most \(ks+\sum_{z^n=u}(g(\arg z)-s)_+\). The log Gram determinant is twice the log volume. Averaging \(u\) over the circle and then minimizing \(s\) proves the upper inequality in (4). Exchange \(b,c\) for the lower one. Taking \(s=0\) gives the absolute bound since \(\int g_+=\int(-g)_+=\|g\|_1/2\). Expanding the absolutely convergent series of each logarithm proves (5).

## The cost of replacing the folded angles and radii

Set \(b_i=a_i\) for the folded roots used in (3). Assign an argument \(\phi_i\) to each original argument \(\theta_i\), let \(\delta_i\in[0,\pi]\) be their circular distance in radians, and write \(\zeta_i=e^{i\phi_i}\). For \(F_r(t)=\ln|1-re^{it}|\), its derivative has one sign on \((0,\pi)\) and the opposite sign on \((\pi,2\pi)\). Hence
\[
 \|F'_r\|_1=\frac1\pi\ln\frac{1+r}{1-r},\qquad
 \|\partial_{\ln r}F_r\|_1\le1.
\]
For the second bound, \(\partial_{\ln r}F_r=(1-P_r)/2\), where \(P_r\) is the positive Poisson kernel of integral one. Translating in \(t\) and integrating in \(\ln r\) now give
\[
 |I_{\rho,k}(b)-I_{\rho,k}(\zeta)|
 \le n\left[2H+\frac1\pi\ln\frac{1+\rho}{1-\rho}\sum_i\delta_i\right].    \tag{6}
\]
The cost \(2H=\sum_i|\ln|\alpha_i||\) bounds the change of folded radii to unit radius and can be omitted for comparison with \(c_i=|b_i|\zeta_i\). When \(H\to0\), changing these radii costs \(o(d)\) for \(k=d\), even if they dominate the squared root-matching distance.

For a squarefree unit polynomial and grid size \(N\ge C_0d\), the same assignment as (2) gives
\[
 \sum_i\delta_i\ll [d\ln(2N)+NH]/N.                                   \tag{7}
\]
Indeed each occupied run of \(l\) bins contributes at most \(2\pi l^2/N\). Bad runs already satisfy \(\sum_{\rm bad}l^2\ll NH\). In each dyadic band \(K\le l<2K\), the good runs satisfy \(\sum l^2\ll R^{-1}\sum_{j\le R}|p_j(b)|^2\), with \(R=\lfloor N/(32K)\rfloor\ge2\). For each fixed \(j\), geometric summation gives \(\sum_{K:R\ge j}1/R\ll1/j\), uniformly through rounding. Sum over bands before applying (3). This proves (7) without a further logarithm for the number of bands. It also proves (2) from the single inequality \(\sum l^3\le(\max l)\sum l^2\).

At \(\rho=e^{-1/d}\) and \(k=d\), (6)–(7) give the finite comparison
\[
 \frac1d |I_{\rho,d}(b)-I_{\rho,d}(\zeta)|
 \ll H+\ln(2d)\,[d\ln(2N)/N+H].                                      \tag{8}
\]
If the right side stays bounded, an \(O(d)\) bound for either integral is equivalent to one for the other, with the additional constant in (8). If it tends to zero, their normalized difference tends to zero. The bound on the right still depends on the comparison grid, degree and Mahler measure.

## An integral grid model with a large cancelled determinant

Even a single Galois orbit on the grid can have an unbounded normalized integral while every power in a growing initial range preserves its degree. Use the [irreducible cyclotomic construction at linear width](../research/lehmer-mahler-measure/a-degree-uniform-count-for-binary-sums-at-every-width-of-a-small-salem-number.md#an-irreducible-cyclotomic-obstruction-at-linear-width). Let \(v=\prod_{y<\ell\le y^{3/2}}\ell\), over primes, \(d=\varphi(v)\), and \(P=\Phi_v\). Mertens' product theorem gives \(v/d\to 3/2\). Write \(A_t\) for the first \(t\) original power-basis remainder columns modulo \(P\), with \(G_t=A_t A_t^*\). Evaluation on the primitive \(v\)th roots sends \(A_v\) to \(d\) distinct rows of the full \(v\)-Fourier matrix, whose row Gram is \(vI_d\). The evaluation matrix on the first \(d\) powers has squared absolute determinant \(|\operatorname{disc}\Phi_v|\). Hence the cyclotomic discriminant formula gives
\[
 \ln\det G_v
 =d\ln v-\ln|\operatorname{disc}\Phi_v|
 =d\sum_{\ell\mid v}\frac{\ln\ell}{\ell-1}
 =\big(\tfrac12+o(1)\big)d\ln y .
\]
The last asymptotic follows by partial summation from the prime number theorem. Since \(v<2d\) eventually, \(G_{2d}\succeq G_v\). The complementary-minor identity in the occupancy note gives \(\det T_d(|P|^2)=\det G_{2d}\). Equation (12) of that note bounds the damping loss by \(-d^2\ln(e^{-1/d})=d\), and \(H=0\). Thus the actual cancelled integral satisfies
\[
 I_{e^{-1/d},d}(\operatorname{roots}\Phi_v)
       \ge\big(\tfrac12+o(1)\big)d\ln y-d\gg d\ln\ln d .              \tag{9}
\]
Here \(\ln v\sim y^{3/2}\) and \(v/d\to3/2\). No use of the uncancelled trace-energy upper bound is made.

Take \(N\) any large multiple of \(v\,\operatorname{lcm}(1,\ldots,\lfloor y\rfloor)\). The roots themselves lie on the \(N\)-grid. For every \(1\le q\le y\) their \(q\)th powers remain distinct and belong to the \(N/q\)-grid, since every such \(q\) is coprime to \(v\). Thus the angular and radial costs and all these stride fitting costs are zero. The grid can also be taken large enough for the bound in (8) to tend to zero. These integral irreducibles are cyclotomic and eventually lose degree when one takes further powers; they do not supply nontorsion power-stable factors or a high-order prime mark at the specified original logarithmic width. The lower bound (9) shows that angular fitting over a growing initial range, even with Galois invariance and separation on the order grid, leaves an arithmetic problem for the selected grid subset.

## The exact grid quantity as singular distortion

For distinct assigned grid nodes \(\zeta_i\), set \(P_J(T)=\prod_i(T-\zeta_i)\) and form the square Vandermonde matrix \(V=(\zeta_i^j)_{1\le i\le d,\ 0\le j<d}\). Write \(U=\operatorname{diag}(\zeta_i^d)\) and \(X=V^{-1}UV\). The second block of \(d\) evaluation columns is \(UV\). Therefore the first \(2d\) remainders in the \(P_J\) power basis are the columns of \([I\ \ X]\). Complementary minors give
\[
 \ln\det T_d(|P_J|^2)=\ln\det(I+XX^*)=
 d\ln2+\sum_{i=1}^d\ln\cosh\big(\ln\sigma_i(X)\big).                  \tag{10}
\]
Indeed \(|\det X|=1\), so \(\sum_i\ln\sigma_i(X)=0\), and \(\ln(1+s^2)=\ln2+\ln s+\ln\cosh(\ln s)\). The finite Schur sum and pointwise radial comparison in (12) of the occupancy note hold at arbitrary complex nodes on the circle, so \(\ln\det T_d(|P_J|^2)-I_{e^{-1/d},d}(\zeta)\) lies in \([0,d]\). By \(|u|-\ln2\le\ln\cosh u\le|u|\), the grid integral is \(O(d)\) exactly when \(\sum_i|\ln\sigma_i(X)|=O(d)\), with absolute additive constants after division by \(d\). This identity describes an explicit finite Fourier matrix for the model. A uniform bound on its singular distortion for grid subsets attached to nontorsion power-stable units remains unproved.
