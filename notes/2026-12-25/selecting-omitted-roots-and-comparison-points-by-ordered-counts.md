# Selecting omitted roots and comparison points by ordered counts

## A finite growth test

Take an odd prime $p$, $n=\lceil\log_2p\rceil$ and an element $x$ of order at least $n$ modulo $p$. For independent fair bits let

~~~math
       g=-\frac1n\ln\max_y
             \Pr\left\{\sum_{j=0}^{n-1}\xi_j x^j=y\right\}.
~~~

Use [any winning factor of the binary coincidences](the-negative-weights-of-an-integral-circle-quadrature.md#one-test-selected-by-binary-coincidences-in-the-prime-cycle). Each ordered pair of distinct words with equal sum votes for each distinct monic irreducible factor of its difference polynomial vanishing at $x$ modulo $p$. The cases of an empty list or a cyclotomic or nonreciprocal winner already give $g\gg1$. For a reciprocal nontorsion winner $P$ of degree $d$, list its roots $z_i$ and their arguments in turns $\theta_i\in[0,1)$. Write $e(t)=\exp(2\pi i t)$.

Choose a subset $S$ of root indices to omit and a list of $M$ arbitrary points $e(y_j)$ on the circle, allowing repetitions. A comparison point cannot be a zero of $P$. The list and the subset may each be empty. Define

~~~math
 \begin{aligned}
   F(t)&=\#\{i\in S:\theta_i\le t\}-\#\{j:y_j\le t\}
                                   -(|S|-M)t,
   \\ \Omega&=\sup F-\inf F,
   \\ Y&=\frac1d\left(\sum_{i\notin S}\ln\frac{d}{|P'(z_i)|}
                         -\sum_{j=1}^M\ln|P(e(y_j))|\right).
 \end{aligned}                                                       \tag{1}
~~~

Use one-sided limits throughout a full turn, including the limit just before zero. Both sums in $Y$ are signed. The size of the derivative at an omitted index does not enter $Y$.

**Theorem.** Call $A\ge1$ admissible if some choice satisfies

~~~math
       \Omega\le A,\qquad M\le d A^4\ln(2+A),\qquad
                       Y\le A\ln(2+A).
                                                                         \tag{2}
~~~

Then, with absolute constants,

~~~math
     \boxed{\displaystyle
       \frac1n\ln\left|\sum_{j=0}^{n-1}\{0,x^j\}\right|
                   \ge g\gg A^{-3}.}                                  \tag{3}
~~~

There is an [ordered dynamic program](#a-finite-selection-algorithm) with polynomially many states in $d$ that produces a choice within a constant factor of the least admissible $A$. This refers to selection after the winning factor has been obtained. The cost of exact algebraic comparisons is separate.

Unlike a restriction on pairs **within** $S$, (2) allows $S$ to contain all $d$ roots. Even a very dense group may be removed if the comparison points compensate for its count and meet the product bound. The test uses one polynomial interpolation formula. It avoids the search over numerators in the [permanent estimate](choosing-a-polynomial-from-the-root-angles-and-a-residue-budget.md#a-bound-with-no-polynomial-to-guess). Neither estimate currently gives a uniform constant on every winner.

### A direct consequence for maxima on gaps

Sort all arguments in cyclic order, allowing zero gaps. Split the $d$ successive gaps into blocks of at most $b$ consecutive gaps. For a block $I$ of $b_I$ gaps take $m_I=\max_{t\in I}|P(e(t))|$ on the closed arc they cover. Put

~~~math
      L=\left(-\frac1d\sum_I b_I\ln m_I\right)_+ .
~~~

If all $m_I>0$, take $S$ to be the full set and put $b_I$ copies of a maximizer in each block. The running count difference is bounded in magnitude by $b$ from a block boundary, with oscillation at most $2b$. This remains true with coincident endpoints by counting the simultaneous jumps together. Thus

~~~math
                 g\gg\left(b+\frac{L}{\ln(2+L)}\right)^{-3}.           \tag{4}
~~~

The same estimate follows for any cut of the cyclic list since changing the cut only changes the origin and an additive constant of $F$. For example, a bounded block size and a geometric mean of the maxima bounded below give exponential growth. The bound is vacuous if a block maximum is zero.

For **any** nontorsion algebraic unit with minimal polynomial $P$ and small $H=\ln M(P)>0$, set $U=H^{-1/3}$. An implication of the proof is

~~~math
       \prod_I m_I^{b_I/d}\le \exp(-c U\ln U)
                         \qquad (b\le c' U),                          \tag{5}
~~~

with absolute $c,c'>0$. This includes off-circle conjugates at their actual arguments. It also includes zero maxima.

## Simultaneous signed inequalities

Allow fractional choices $0\le x_i\le1$ in place of membership in $S$ and any finite positive measure $\lambda$ of mass $M$ on the circle in place of the comparison list. Thus $F$ counts the signed measure

~~~math
               \rho=\sum_i x_i\delta_{\theta_i}-\lambda
~~~

and subtracts its linear drift, and

~~~math
       Y=\frac1d\sum_i(1-x_i)\ln\frac d{|P'(z_i)|}
                        -\frac1d\int\ln|P(e(y))|\,d\lambda(y).
~~~

It is enough to consider a finite log integral, since otherwise $Y=+\infty$.

**Claim.** For sufficiently small $H$ and every $T_0\le T\le U^4$ with an absolute lower endpoint $T_0>1$,

~~~math
      \boxed{\displaystyle
       M\le c_0 d T\ln T
           \quad\Longrightarrow\quad
       c_1 U\ln T\le Y+C\Omega\ln T .}                               \tag{6}
~~~

Here $c_0,c_1,C>0$ are absolute. In particular this gives (5) by taking $T=U^4$ and $b\le c'U$. To see (3), if a sequence violated it, $g A^3\to0$ and hence $g\to0$. By the [vote and peak comparison](negative-weights-after-deleting-the-largest-terms.md#a-growth-test-on-the-original-roots), the winners have $H\ll g$ and $H\to0$. Thus $A=o(U)$, so (2) satisfies the hypothesis of (6) with $T=U^4$ and its right side is $o(U\ln U)$, a contradiction. The support bound follows by summing the atom probabilities.

### The common density

We include the arithmetic input to specify which comparisons are simultaneous. Use normalized Lebesgue measure $dt$ on the circle. Write $V(t)=-\ln|1-e(t)|$ and let $\mu$ be the sum of the Poisson probabilities of the roots folded to $z_i/\max(1,|z_i|)^2$, with atoms at unit roots. Then $`\ln|P(e(t))|=H-V*\mu(t)`$.

At width $\lfloor Td\rfloor$ use the [common density estimates (3)–(4)](../2026-12-18/negative-moments-with-an-arbitrary-integral-numerator.md#the-arithmetic-estimate-at-the-optimizing-density). There is a density $\nu$ of mass $d$ and a nonnegative error $\bar h$ such that, for $`B=\int \nu(V*\nu)`$ and $w=\nu/d$,

~~~math
 \begin{aligned}
     &0\le w\le T+1,\qquad B\gg dU\ln T,\qquad
                 H+\bar h\ll\frac B{dT\ln T},
     \\ &V*\nu\le V*\mu+\bar h,\qquad
                         \int w\ln|P|\le H+\bar h-B/d .
 \end{aligned}                                                       \tag{7}
~~~

The potential inequality holds pointwise, by continuity away from upward log singularities. For every nonzero complex polynomial $Q$ of degree at most $d$ with no zero among the $z_i$, put $J(Q)=(\prod_i|Q(z_i)|)^{1/d}$. Folding each of the roots of $Q$ in the potential inequality gives

~~~math
           \int w\ln|Q/P|\ge
              \ln J(Q)+B/d-2(H+\bar h).                             \tag{8}
~~~

This is the [complex numerator argument (10)](choosing-a-polynomial-from-the-root-angles-and-a-residue-budget.md#why-the-ratio-controls-the-binary-count). No integrality of $Q$ is used. We will also use (7) directly against $\lambda$.

### One free phase in the interpolation formula

First fix an ordinary subset $S$ and let $L$ be its complement, $k=|L|$. Write $P_E(X)=\prod_{i\in E}(X-z_i)$. If $k>0$, choose any $j_0\in L$ and put

~~~math
           Q(X)=P_L(X)\sum_{j\in L}\frac{c_j}{X-z_j},
       \quad c_{j_0}=e(v),\qquad c_j=1/k\quad(j\ne j_0).
~~~

The polynomial has degree at most $k-1$. We can choose $v$ so that

~~~math
              \ln J(Q)\ge \frac1d\sum_{j\in L}
                      \ln\frac{|P'(z_j)|}{d}-\ln2-H .               \tag{9}
~~~

In fact $Q(z_j)=c_j P_L'(z_j)$ for $j\in L$. At $i\in S$ the circle mean in $v$ of the log modulus of the rational sum is at least $-\ln|z_i-z_{j_0}|\ge-\ln2-H$ by the mean log formula for a linear polynomial. Multiplying the factors $|P_L(z_i)|$ over $i\in S$ supplies exactly the factors $|P_S(z_j)|$ over $j\in L$ needed to change $|P_L'(z_j)|$ to $|P'(z_j)|$. Averaging and using $|c_j|\ge1/d$ proves (9). In particular the selected $Q$ misses all roots of $P$.

On the unit circle $Q/P$ equals the rational sum divided by $P_S$. The [half-power bound for simple poles (10)](counting-actual-root-angles-after-erasures-and-motion.md#residues-and-circular-means) and $\sum_j |c_j|\le2$ give

~~~math
       \int w\ln\left|\sum_{j\in L}\frac{c_j}{e(t)-z_j}\right|
             \le 2\ln\left((T+1)\int
                    \left|\sum_{j\in L}\frac{c_j}{e(t)-z_j}\right|^{1/2}
                    dt\right)\ll\ln T .
~~~

Also $`|e(t)-z_i|\ge\sqrt{|z_i|}\,|e(t)-e(\theta_i)|`$, by squaring. Hence

~~~math
        -\ln|P_S(e(t))|\le
                 \sum_{i\in S}V(t-\theta_i)+H/2
~~~

since the sum of the negative log radii is $H$. If $k=0$, take $Q=1$ with the constant one in place of the rational sum. Combining with (8)–(9) gives

~~~math
       \frac B d\le
          \frac1d\sum_{i\notin S}\ln\frac d{|P'(z_i)|}
          +\int w(t)\sum_{i\in S} V(t-\theta_i)\,dt
          +O(\ln T+H+\bar h).
~~~

The same $w$ works for every subset. Average this inequality over a random subset with inclusion probabilities $x_i$. By (7) the contribution of the comparison measure satisfies

~~~math
       \int w(V*\lambda)
          \le \frac{M}{d}(H+\bar h)
                       -\frac1d\int\ln|P(e(y))|\,d\lambda(y).
~~~

Consequently

~~~math
       \frac B d\le Y+\int w(V*\rho)
                   +\frac{M}{d}(H+\bar h)+O(\ln T+H+\bar h).
                                                                         \tag{10}
~~~

Choosing $c_0$ small enough in (6) absorbs the mass term into $B/(4d)$. The remaining error is $o(B/d)$ uniformly over the stated range as $H\to0$.

### The cost of moving the comparison points

The centered count $F$ after subtracting the linear drift is periodic, with distributional derivative $`\rho-\rho(\mathbb T)\,dt`$. The nonconstant Fourier coefficients of $V$ are $1/(2|n|)$. Thus $`V*\rho`$ is $-\pi$ times the harmonic conjugate of $F$ for the convention with multiplier $`-i\mathop{\mathrm{sgn}}(n)`$.

If $\Omega=0$ this convolution vanishes. Otherwise let $G$ be analytic in the disk whose real part has boundary values $F$ minus the midpoint of its range and with $\Im G(0)=0$. Its real part is the Poisson extension and is bounded in magnitude by $\Omega/2$. Therefore

~~~math
          \Re\exp(iG/\Omega)\ge
                    \cos(1/2)\exp(-\Im G/\Omega).
~~~

Take circular means and pass to the boundary by Fatou. The imaginary parts converge in $L^2$ by the Fourier formula, so one may pass along an almost everywhere convergent sequence. Since the real part of $\exp(iG(0)/\Omega)$ is at most one,

~~~math
             \int \exp\left(\frac{V*\rho}{\pi\Omega}\right)
                           \le\sec(1/2).
~~~

Jensen under the probability density $w$ gives

~~~math
                 \int w(V*\rho)
                    \le \pi\Omega\ln((T+1)\sec(1/2)).
~~~

Together with (10) this proves (6). In particular the discrepancy costs only a logarithm in $T$ even for highly concentrated comparison points.

## A finite selection algorithm

Allow the fractional variables and arbitrary measures in (2). Up to an absolute factor in $A$, the same optimum is attained by an ordinary subset and a finite list on an explicit set of circle points. At a fixed bound on $A$ the state transitions take $O_A(d^2)$ arithmetic and comparison operations on algebraic quantities, given the roots and the candidates. We do not bound the bit cost of representing these quantities or comparing them.

### Rounding both lists

First round the $x_i$ in angular order. If $X_j$ is their prefix sum, take membership at $j$ equal to

~~~math
          \lfloor X_j+v\rfloor-\lfloor X_{j-1}+v\rfloor
~~~

for uniform $v\in[0,1)$. The expectation is $x_j$. The prefix error has oscillation at most one and absolute total error at most one. Removing the new linear drift therefore changes $\Omega$ by at most two. One choice of $v$ does not increase the signed derivative sum.

Round $\lambda$ independently by the same rule on its cumulative mass. More explicitly put a point at the first location where the cumulative mass reaches each positive level $l-v$ with $l$ a positive integer and $l-v\le M$. The expected counting measure is $\lambda$ by the prefix identity, and the same oscillation bound holds. Choose a realization not decreasing the total log of the comparison values. This is possible by integrability and the expectation identity. The new count is at most $M+1$. If a level coincides with total mass approached only at the end of a turn, discard that null event. A realization with finite log sum avoids unit roots of $P$. The total oscillation increase for the two roundings is at most four.

### Removing continuous choices

Try positive dyadic integer bounds $a=1,2,4,\ldots$. For a trial put

~~~math
                    J=d a^4\lceil\log_2(2+a)\rceil .
~~~

We search over the integer drift $h=|S|-M$ in $[-J,d]$. The resulting mass automatically satisfies $M\le d+J$. If the trial is at least $16$ times an admissible fractional bound, the rounded choice has its drift in this range.

Partition the circle at every root argument and at all multiples of $1/J$. Include the boundaries and all critical points of $|P(e(t))|^2$ as candidates, discarding zeros of $P$ from the comparison candidates. This gives $O(J)$ locations since the squared modulus is a nonconstant trigonometric polynomial of degree $d$. It is nonconstant by the nonzero constant and leading coefficients of $P$.

Keep all comparison points already on boundaries. For each open cell move its entire comparison mass to a maximizer on the closed cell. This does not increase $Y$. To bound the change in $\Omega$, first ignore the linear drift in the cell. The count only decreases between its endpoints, both before and after the move. Its new values inside the cell lie between the original value just after the left endpoint and the original value just before the right endpoint. This covers the one-sided limits when mass moves to an endpoint. Work on the periodic lift so movement to the right endpoint of the last cell is counted at one. Resetting the cut adds only a constant to the count. Restoring the drift costs at most $|h|/J\le1$ at either extreme. Thus $\Omega$ increases by at most two. This reasoning uses distinct boundary locations and permits arbitrary ties of root arguments.

### Ordered search with a product as the objective

For a fixed drift $h$, at each event location $t$ use $\lfloor ht\rfloor$ in place of $ht$ for **both** limits of the corrected count. The error is at most one. The extrema of the unrounded count occur at these one-sided limits since the function is affine between events. Include the initial and terminal corrected values zero. The floors require only comparisons with rational turns, hence comparisons with roots of unity.

Try each integer interval $[l,l+a]$ containing zero. The state at a prefix is just the uncorrected count $r$, the number of omissions minus the number of comparison points so far. Keep its minimum product

~~~math
          \frac{\prod_{\text{retained }i}d/|P'(z_i)|}
               {\prod_{\text{comparison }j}|P(e(y_j))|}.
~~~

Start at $r=0$ with product one. At a location $t$ with $n_t$ root indices, use the following transition.

1. Require both $r-\lfloor ht\rfloor$ and $r'-\lfloor ht\rfloor$ to lie in the interval for the incoming and outgoing states $r,r'$.
2. Try $j=0,\ldots,n_t$ omissions. Among ties omit the $j$ smallest derivative magnitudes. This minimizes the product for a fixed $j$. The number of comparison points at this location must be $r+j-r'$. Reject negative values and reject a positive value if comparisons are forbidden there.
3. Multiply by the retained factors and divide by $|P(e(t))|$ to the indicated multiplicity when positive. Keep only the least product for $r'$.

All products are positive and the future constraints for this drift depend only on the state. Thus the minimum is exact by induction on the prefix. Require final state $h$ and final product at most $(2+a)^{ad}$. This last test is exactly $Y\le a\ln(2+a)$. Backtracking gives the selected roots and the comparison multiplicities.

The trial interval has $a+1$ possible lower endpoints. At each location, for each interval and drift, there are at most $(a+1)^2$ state pairs and $n_t+1$ omission counts. Precompute the retained products for each count and comparison powers through $n_t+a$. Since $\sum n_t=d$, the transitions over all drifts cost $O((a+1)^3 J^2)$ operations. After sorting, the floors for one drift can be formed by sweeping the ordered rational turns with denominator $|h|$ when nonzero. The candidate values can be evaluated in $O(dJ)$ operations. The [reference implementation and exhaustive checks](verify_ordered_root_selection.py) cover the ordered transitions for one drift, with the offsets and positive factors supplied as inputs.

A fractional admissible choice of bound $A$ passes by any trial $a\ge16A$, since rounding the lists, moving to candidates and rounding the drift increase the required interval width by at most eight in total. Conversely any successful trial satisfies (2) with $A=O(a)$ since the actual oscillation is at most $a+2$ and $M\le d+J$. The empty choice has $`Y=\ln d-d^{-1}\ln|\mathop{\mathrm{disc}}P|\le\ln d`$ by the nonzero integral discriminant. Therefore the first successful trial occurs by $a=O(1+\ln d)$ and yields a choice within an absolute factor of the fractional optimum.

The finite optimization is for a **given** winning polynomial. A bound for its optimum by one absolute constant as the degree and the prime vary would prove uniform exponential growth. That bound remains open.

## A bound using total angular motion

There is a second way to compare the two lists in (1). It allows a large count discrepancy on short arcs. Let $\Theta=\sum_i\delta_{\theta_i}$. Use shortest distances on the circle of length one. For two positive measures of the same mass let $W_1$ be the least **total** distance over all couplings, without dividing by the mass. For example, for $d$ points on each side it is the minimum of

~~~math
                 \sum_{j=1}^d\mathop{\mathrm{dist}}(t_j,y_{\pi(j)})       \tag{11}
~~~

over permutations $\pi$, by the decomposition of doubly stochastic matrices into convex combinations of permutations.

Here are two consequences for the same binary exponent $g$. Set $`G=\{t:|P(e(t))|\ge1\}`$, nonempty by the mean logarithm. Write $\ln^+ x=\max(0,\ln x)$. Then

~~~math
 \boxed{\displaystyle
 g\gg\left(1+\sum_i\min\left\{
          \mathop{\mathrm{dist}}(\theta_i,G),
          \ \frac1d\ln^+\frac d{|P'(z_i)|}\right\}\right)^{-3}.}       \tag{12}
~~~

For a separate test, let $\Gamma$ be **any** mixture of uniform measure and uniform measures on complete sets of primitive roots of unity, with total mass $d$. Then

~~~math
              \boxed{\displaystyle g\gg(1+W_1(\Theta,\Gamma))^{-3}.} \tag{13}
~~~

In particular take $`\Gamma=d\,dt`$. For the minimal polynomials of any sequence of nontorsion units with $H=\ln M(P)\to0$ we must have

~~~math
 \inf_{a\in\mathbb R}\int_0^1
    \left|\#\{i:\theta_i\le t\}-d\cdot t-a\right|\,dt\gg H^{-1/3}.         \tag{14}
~~~

This improves the constant lower bound at the [first absolute moment](../2026-12-22/weak-norms-of-the-discrepancy-and-the-logarithm.md#the-lower-bounds). It also forces total distance $\gg H^{-1/3}$ in every matching to the vertices of any rotated regular $d$-gon. The cost from the vertices to uniform mass is at most $1/4$ by spreading each vertex over its centered arc.

The derivative option in (12) matters even for actual winners. An [explicit family below](#why-the-distance-to-the-superlevel-set-alone-can-be-large) has bounded cost in both tests, yet the total distance to $G$ grows linearly with the degree. We have no uniform bound for the better test on all winners.

### A stability estimate for the optimizing density

For mass $D>0$ and $b>D$, let $\Pi_b\mu$ be the maximizing density $v$ in

~~~math
 \sup_{0\le v\le b,\ \int v=D}
       \{B(\mu,v)-\tfrac12\mathcal E(v)\},\qquad
 B(u,v)=\int(V*u)v,\qquad
 \mathcal E(v)=B(v,v)=\sum_{k\ge1}|\widehat v(k)|^2/k .
~~~

Here $\mu$ is any positive measure of mass $D$. The equality follows from the Fourier coefficients of the kernel $V$ used in (7), obtained by expanding $-\ln|1-r e(t)|$ and letting $r$ increase to one. The feasible set is weak star compact in $L^\infty$, the potential of $\mu$ is integrable and the energy tail beyond $K$ is at most $bD/K$ by Parseval. Strict concavity at fixed mass gives uniqueness. In fact weak convergence of positive sources gives convergence of their potentials in $L^2$ by dominated convergence of the square summable Fourier series coefficients. Thus the maximizers converge weak star and their energies converge.

**Stability theorem.** With $\nu_j=\Pi_b\mu_j$ for two sources of mass $D$,

~~~math
      \boxed{\displaystyle
       \mathcal E(\nu_1-\nu_2)\ll b W_1(\mu_1,\mu_2).}                \tag{15}
~~~

The implicit constant is absolute. No separation of the points or bound on their multiplicities is required.

First record two facts about a single optimizer $\nu$. For a smooth strictly positive source the potential $`p=V*(\mu-\nu)`$ is continuous and

~~~math
     B(\mu-\nu,v-\nu)\le0\qquad\text{for every feasible }v .
~~~

By shifting mass from lower to higher levels of $p$, there is a threshold $c$ such that $\nu=b$ almost everywhere on $`\{p>c\}`$ and $\nu=0$ almost everywhere on $`\{p<c\}`$. In fact $p\ge c$. Write $P_r$ for the Poisson operator with multiplier $\exp(-r|k|)$ and $L$ for the multiplier $|k|$. Then $2Lp=\mu-\nu$. Pair this identity with $(c-p)_+$. The left side is nonpositive by taking the $L^2$ limit of $2(p-P_rp)/r$ as $r\downarrow0$. Indeed symmetrizing the integral gives differences of $p$ times differences of a decreasing function of $p$, against a positive kernel. The right side would be positive on a nonempty open sublevel set. Thus

~~~math
     p=h-\bar h,\qquad h\ge0,\qquad h(b-\nu)=0,\qquad \bar h=\int h .
~~~

At any point $y$ with $h(y)=0$ and $0<r\le1/2$,

~~~math
    P_rh(y)\le br/2,\qquad
    \mu\{t:\mathop{\mathrm{dist}}(t,y)\le3r\}\ll br .                  \tag{16}
~~~

The first assertion follows by integrating $\partial_r P_rh=P_r(\nu-\mu)/2$. For the second use

~~~math
  K_r(t)=V(t)-P_rV(t)+r/2
       =\tfrac12\ln\left(1+\frac{\sinh^2(r/2)}{\sin^2\pi t}\right).
~~~

This kernel is positive, of mean $r/2$, and bounded below by an absolute positive constant for $`\mathop{\mathrm{dist}}(t,0)\le3r`$. At $y$ we have $`K_r*(\mu-\nu)=h-P_r h\le0`$ and $`K_r*\nu\le br/2`$.

We will also need, for $b\ge C_0 D$ with $C_0$ sufficiently large,

~~~math
      \bar h\ll \mathcal E(\nu)/b,\qquad
                   V*\nu\le V*\mu+\bar h\quad\text{everywhere}.     \tag{17}
~~~

For each component $I$ of $`\{h>0\}`$ let $\ell=|I|\le D/b$. At its endpoint (16) with $r=\ell$ gives $\int_I h\ll b\ell^2$ since the Poisson kernel is $\gg1/\ell$ throughout the arc. On $I$ and for $\ell\le r\le2\ell$ we have $P_r\nu\gg b$ by the same kernel estimate. Parseval gives
$`\mathcal E(\nu)=\int_0^\infty\|P_r\nu-D\|_2^2\,dr\gg b^2\sum_I\ell^2`$
using the disjoint spatial intervals. This proves (17) for smooth sources.

For a general source first apply $P_s$ and let $s\downarrow0$. Pass to a convergent subsequence of bounded means $\bar h$. The potential convergence above gives $L^2$ convergence of $h$, preserving nonnegativity and, by weak star convergence of the densities, the zero integral of $h(b-\nu)$. To obtain the pointwise assertion in (17), apply $P_r$ to the almost everywhere inequality and use $P_r V\le V+r/2$. Now let $r\downarrow0$, using continuity of $`V*\nu`$.

### Proof of stability

Take smooth strictly positive sources first. Add the two first variation inequalities to get

~~~math
      \mathcal E(\nu_1-\nu_2)\le B(\mu_1-\mu_2,\nu_1-\nu_2).
~~~

Let $F,G_0$ be periodic primitives of $\mu_1-\mu_2,\nu_1-\nu_2$ respectively. Write $\Delta_r F(x)=F(x+r)-F(x)$. By Fourier expansion the right hand side is

~~~math
       \pi^2\int_0^{1/2}\int_0^1
        \frac{\Delta_r F(x)\,\Delta_r G_0(x)}{\sin^2(\pi r)}\,dx\,dr. \tag{18}
~~~

Indeed the integral of $\sin^2(\pi kr)/\sin^2(\pi r)$ from zero to $1/2$ is $|k|/2$. The same formula with $G_0$ in both slots gives the left hand side.

Fix a large absolute $A$. On $|\Delta_r F|\le A br$ use $uv\le(u^2+v^2)/2$ to absorb at most half the energy on the left. The remaining integral is $\ll b\int|F-a|$ for any constant $a$. In fact on this set

~~~math
 |\Delta_r F(x)|^2\ll_A
   \min(|F(x)-a|^2,b^2 r^2)+\min(|F(x+r)-a|^2,b^2r^2),
~~~

and $`\int_0^\infty\min(s^2,b^2r^2)\,dr/r^2=2b|s|`$.

On $|\Delta_r F|>A br$ ignore arcs $I=(x,x+r]$ with $\Delta_r G_0=0$. Otherwise at least one of the two densities is below $b$ on a set of positive measure in $I$. Its $h$ vanishes at some point there. By (16) the corresponding source has mass at most $Cbr$ even on the entire $r$-neighborhood of $I$. For $A>2C$ this must be the lighter source on $I$. In **any** coupling, mass at least $|\Delta_r F|/2$ must therefore travel from $I$ to outside its $r$-neighborhood, orienting the coupling from heavier to lighter. For a fixed pair of endpoints each endpoint belongs to $I$ for a set of $x$ of length $r$. Hence for a coupling $\pi$,

~~~math
 \int_{\{|\Delta_r F|>A br,\ \Delta_r G_0\ne0\}}
       |\Delta_r F(x)|\,dx
       \le4r\,\pi\{(s,t):\mathop{\mathrm{dist}}(s,t)\ge r\}.
~~~

Since $|\Delta_r G_0|\le br$, this part of (18) costs at most a constant times $b$ times the total cost of $\pi$, by integration in $r$.

Finally $\inf_a\int|F-a|=W_1(\mu_1,\mu_2)$. For the lower bound on transport cost take a median $a$ and a periodic Lipschitz function whose derivative is $`\mathop{\mathrm{sgn}}(F-a)`$, adjusted within $[-1,1]$ on ties to have mean zero. Integrate by parts and use the Lipschitz bound against any coupling. Conversely cut the circle where $F=a$ and match increasing quantiles on the line. The mass crossing each point in this matching equals the absolute difference of the two cumulative counts there, so the cost on the line is $\int|F-a|$. This proves (15). Common Poisson smoothing preserves the bound since adding the same random angle to both endpoints cannot raise the cost. As the smoothing vanishes the costs converge by the triangle inequality, and the primitives converge in $L^1$ up to constants. This extends both formulas to arbitrary positive measures, including atoms.

The scale in (15) is sharp. Take the two sources equal to $b$ on $[0,a]$ and $[a,2a]$ respectively and zero elsewhere, with $a=D/b$ small. They are their own optimizers. Translation costs $Da$ and the Fourier coefficients of the difference have magnitude $\gg D$ for $1/(4a)\le k\le1/(2a)$, giving energy $\gg D^2$.

A radial change satisfies an even simpler bound. If a point of mass $w$ is replaced by its Poisson distribution at depth $u$, the potential changes in $L^1$ by at most $wu$, since $K_u$ is positive of mean $u/2$. For simultaneous replacements the first variation bound and $|\nu_1-\nu_2|\le b$ give

~~~math
                   \mathcal E(\nu_1-\nu_2)\le b\sum_i w_i u_i .     \tag{19}
~~~

### From transportation to the binary count

Keep $x_i,\lambda,Y$ from the [fractional comparison](#simultaneous-signed-inequalities). In addition allow finitely many monic integer polynomials $Q$ coprime to $P$ with nonzero constant terms, in nonnegative real weights $c_Q$. Write $\Theta_Q$ for their root angle measures with multiplicity. Put

~~~math
 \begin{aligned}
  \sigma&=\sum_i x_i\delta_{\theta_i},&
  \gamma&=\lambda+\sum_Q c_Q\Theta_Q,&
  L_*&=\sum_Q c_Q\ln M(Q),
  \\ s&=\sigma(\mathbb T),& m&=\gamma(\mathbb T)\le d,&
  R_*&=\frac1d\sum_Q c_Q\ln|\mathrm{Res}(P,Q)|\ge0 .
 \end{aligned}
~~~

Pad the smaller of $\sigma,\gamma$ with uniform mass to balance them, and let $W$ be their resulting $W_1$, taken as zero for two empty measures. In particular, in the absence of the $Q$ terms, $W$ is the integral of the absolute deviation of $F$ in (1) from its median.

**Claim.** For every minimal polynomial of a nontorsion unit of sufficiently small $H$, simultaneously for all these choices and $T_0\le T\le U^4$,

~~~math
          \boxed{\displaystyle
          c U\ln T+R_*\le Y+C T(W+L_*).}                            \tag{20}
~~~

Use the folded source $\mu$ from (7) and $b=d+\lfloor Td\rfloor$. The optimizer $\nu=\Pi_b\mu$ is the density of (7) by the [variational formula](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error). Write $B_0=\mathcal E(\nu)\gg dU\ln T$. Let $\mu_i$ be the Poisson probability of $z_i$ and $\mu_Q$ the corresponding sum for $Q$. Form the comparison source

~~~math
      \eta=\sum_i(1-x_i)\mu_i+\lambda+\sum_Q c_Q\mu_Q+(s-m)_+\,dt .
~~~

Set $\tau=\max(m-s,0)$ and $b'=b+\tau$. The original source padded by $`\tau\,dt`$ has optimizer $\nu+\tau$ at cap $b'$. Indeed its potential difference is unchanged and $h$ is supported where the new density attains $b'$ up to null sets, proving the first variation inequality. Both sources have mass $d+\tau\le2d$. Let $\nu'=\Pi_{b'}\eta$. Unfold just the omitted roots, match their angles with padding, then fold the $Q$ terms. By (15), (19) and the triangle inequality for the square root of energy,

~~~math
       \delta=\mathcal E(\nu-\nu')\ll b'(H+W+L_*).
~~~

Here uniform densities contribute zero energy and $\sum_i|\ln|z_i||=2H$. For each $Q$ the corresponding sum is at most $2\ln M(Q)$ by its nonzero integral constant term.

By polarization, (17) applied to $\eta$, and $\mathcal E(\nu')\le2B_0+2\delta$,

~~~math
 \frac{B_0}2\le B(\nu,\nu')+\frac\delta2
       \le B(\nu,\eta)+O\left(\frac{B_0+\delta}{T}\right)+\frac\delta2 .
                                                                         \tag{21}
~~~

It remains to estimate $B(\nu,\eta)$. The contribution of $\lambda$ is bounded by $`\lambda(\mathbb T)(H+\bar h)-\int\ln|P|\,d\lambda`$ from (7). Write $b_z=\max(1,|z|)$ and $a_z=z/b_z^2$. The elementary inequality

~~~math
       |1-\overline{a_z}a_w|\ge |z-w|/(b_z b_w)
~~~

follows by squaring, with equality when the moduli straddle one. The Poisson pairing of two folded points is $-\ln|1-\overline{a_z}a_w|$ by the Fourier expansion. Thus integrating (7) against the folded roots of $Q$ gives

~~~math
       B(\nu,\mu_Q)\le (\deg Q)(H+\bar h)+d\ln M(Q)
                                          -\ln|\mathrm{Res}(P,Q)|.
~~~

For a retained root we first smooth by $P_{1/b}$ at cost at most one, since $`\|\nu\|_\infty\le b`$ and $`\|V-P_{1/b}V\|_1\le1/b`$. With $r=\exp(-1/b)$ this gives

~~~math
 \begin{aligned}
    B(\nu,\mu_i)
       &\le 1+\bar h-\sum_j\ln|1-r\overline{a_{z_i}}a_{z_j}|
       \\ &\le \ln\frac d{|P'(z_i)|}+(d-2)\ln b_{z_i}
                                     +H+\bar h+O(\ln T).
 \end{aligned}
~~~

Indeed the diagonal costs at most $\ln(2b)$, and off the diagonal use $`|1-ru|\ge\sqrt r\,|1-u|`$ for $|u|\le1$. Summation gives

~~~math
    B(\nu,\eta)\le d(Y-R_*+L_*)+O(d(H+\bar h+\ln T)).
~~~

In (21) take $T_0$ large to absorb $O(B_0/T)$ and $d\bar h$ using (7). The terms $d\ln T$ and $dTH$ are $o(B_0)$ uniformly as $H\to0$, since $TH/(U\ln T)\le1/\ln(U^4)$ for $T_0>e$. This proves (20).

For (12) take no $Q$ terms. At each index where distance wins, omit the root and put one comparison point at a nearest point of $G$. Else retain the root. Then $Y$ is bounded above by the derivative part of the chosen sum, and $W$ by the distance part. For (13) omit all roots and use the appropriate cyclotomic polynomials, with uniform mass supplied by padding. Countable mixtures follow by replacing their tails by uniform mass and taking limits in $W_1$. Now $`Y=L_*=0`$. With $T=T_0$, the right side of (20) in each case is bounded by a constant times the corresponding cost. This proves (14) using the median formula. For the prime conclusions, failure of either bound along a sequence would give $g\to0$, $H\ll g$ by the [vote comparison](negative-weights-after-deleting-the-largest-terms.md#a-growth-test-on-the-original-roots), and the corresponding cost $o(U)$, a contradiction.

One can minimize the cost in (13) to within an absolute additive constant by a finite linear program. For primitive order $q$, inclusion and exclusion on divisors bounds the normalized cumulative deviation by $\tau(q)/\phi(q)$, with $\tau(q)$ the divisor count. This is $O(q^{-1/2})$ since $q/\phi(q)\le\tau(q)$ and $\tau(q)\ll q^{1/4}$. For the latter, $a+1\le p^{a/4}$ for primes $p\ge16$, and for each smaller prime the ratio is bounded over $a$. Thus replacing all orders above $d^2$ by uniform mass costs $O(1)$ in total. Move both measures to the left endpoints of $d$ equal bins at total cost at most two. The variables are the nonnegative masses of the orders, the uniform mass and the nonnegative flows between bins. The row sums are the root counts, the column sums are linear in the mixture masses, and the objective is total circular distance. The additive error is uniform over the choices.

### Why the distance to the superlevel set alone can be large

Here is a family on which $`\sum_i\mathop{\mathrm{dist}}(\theta_i,G)\asymp d`$ even for actual winners. Put

~~~math
    Q=X^3-X-1,\qquad A=X^3+X^2-1=-X^3Q(1/X),\qquad
                 F_N=X^N Q-A .
~~~

Take large $N\equiv1\bmod L$ where $L$ is the least common multiple of orders $m$ with $\phi(m)\le12$. This set is finite by the divisor estimates above.

The polynomial $Q$ has one real root $\beta$ between one and two, and a conjugate pair of modulus $\beta^{-1/2}$, by its two critical values and the product of its roots. On the circle $f=A/Q$ has modulus one and winding number $1-2=-1$, by the zeros inside. A smooth lifted argument $\psi(t)$ in turns satisfies $\psi(t+1)=\psi(t)-1$. Hence $Nt-\psi(t)$ is strictly increasing for large $N$, giving exactly $N+1$ simple unit roots, with count $N|I|+O(1)$ on every arc $I$. There is a real root approaching $\beta$, by opposite signs on either side of $\beta$ inside $(1,2)$. Reciprocity gives its inverse, accounting for all $d=N+3$ roots.

To exclude a primitive $m$-th root $\zeta$, suppose $\zeta^N=f(\zeta)$. When $m$ is odd, $\zeta^2$ is also primitive. When $m\equiv2\bmod4$, so is $-\zeta^2$. When $4\mid m$, so is $-\zeta$. Applying the corresponding conjugation, and using odd $N$, gives respectively

~~~math
  f(\zeta^2)=f(\zeta)^2,\qquad
  f(-\zeta^2)=-f(\zeta)^2,\qquad
  f(-\zeta)=-f(\zeta).
~~~

Each equation clears to a nonzero integer polynomial of degree at most twelve, as is seen by evaluating at $2$. Thus $\phi(m)\le12$ and $\zeta^N=\zeta$. But $(XQ-A)/X^2=t^2-t-4$ for $t=X+X^{-1}$. This irreducible quadratic has a root above two, impossible for a sum of a root of unity and its inverse since all its conjugates lie in $[-2,2]$. Hence there is no cyclotomic factor. The irreducible factor containing the real root above one must contain its inverse by the unit constant term. Any remaining monic factor would have all roots on the circle and hence be cyclotomic by Kronecker's theorem. Thus $F_N$ is irreducible.

At $\cos(2\pi t)=-3/4$ we have $|Q(e(t))|^2=1/8$. A fixed open arc there satisfies $|F_N(e(t))|\le2|Q(e(t))|<1$. A smaller closed arc in its interior contains $\gg N$ roots a fixed positive distance from $G$. Yet $`W_1(\Theta,d\,dt)=O(1)`$ by the count on every arc. Also $|F_N'(z)|\gg N$ at all unit roots by the positive minimum of $|Q|$ there. The two real roots can be charged their distances. Thus the minimum in (12) also gives bounded total cost.

Finally fix any such $N$. There are arbitrarily large primes $p$ with a root $x$ of $F_N$ modulo $p$. Evaluate at a sufficiently large multiple of all primes below any prescribed cutoff and use $F_N(0)=1$. For a nonzero signed word polynomial $D$ of length $n=\lceil\log_2p\rceil$ with $D(x)=0$ modulo $p$,

~~~math
            p\mid\mathrm{Res}(F_N,D),\qquad
            |\mathrm{Res}(F_N,D)|\le n^d M(F_N)^{n-1}\lt p
~~~

for sufficiently large $p$, since $M(F_N)<2$ and $d$ is fixed. Hence $F_N\mid D$. Taking $D=X^j-1$ excludes orders $1\le j<n$. There are collisions by $2^n>p$, and every collision votes for $F_N$, so it is a winner. Here $M(F_N)\to\beta>1$ as $N\to\infty$. This disproves a uniform bound for the distance sum alone and gives no counterexample to exponential growth.
