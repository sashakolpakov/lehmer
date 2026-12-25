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
