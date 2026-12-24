# Independent binary readings at many powers of one multiplier

## A Cartesian product inside the joint image

At length $n=2^j$, let $`s_j`$ be the minimum normalized log binary count over $n$-bit primes $p$ and multipliers $x$ of order at least $n$. Write

~~~math
  S_n(z)=\ln\left|\sum_{i=0}^{n-1}\{0,z^i\}\right|,\quad
  S=S_n(x),\quad s=S/n,\quad J=\ln n,\quad L=\ln(1/s).
~~~

Use the retained lengths $`i^3s_i\ge j^3s_j`$ for $`j<i\le2j`$ and a near-minimizer $`s\le(1+O(1/j))s_j`$. Suppose $s\to0$. Constants can depend on the fixed tolerance in this last comparison.

Let $\alpha$ be the [retained algebraic lift](../2026-12-23/retained-ordinary-minima-at-arbitrarily-slow-rates.md#excluding-the-other-nontorsion-factors) reducing to $x$, with minimal polynomial $P$, degree $d$ and log Mahler measure $H$. Put $X=S-nH$. For each positive integer $t$ write $`P_t`$ for the minimal polynomial of $\alpha^t$ and put

~~~math
 e_t=[\mathbb Q(\alpha):\mathbb Q(\alpha^t)],\qquad
 d_t=d/e_t,\qquad H_t=tH/e_t,\qquad b_t=\frac{1+\ln t/L}{e_t}.
~~~

Here $`d_t,H_t`$ are the degree and log measure of $`P_t`$, by counting extensions of each embedding.

**Theorem.** Take any finite nonempty set $I$ of distinct positive exponents with $`\sum_{t\in I} H_t\le c`$ for a sufficiently small absolute constant $c>0$. Write $`k=|I|`$ and $`W=\sum_{t\in I} b_t`$. There are sets $`0\in B_t\subseteq\mathbb F_p`$ and a center $`y\in\mathbb F_p^I`$ such that

~~~math
 \boxed{\displaystyle
     y+\prod_{t\in I} B_t
       \ \subseteq
       \ \left\{ \left(\sum_{i=0}^{n-1}\epsilon_i x^{ti}\right)_{t\in I}:
                                   \epsilon\in\{0,1\}^n \right\}.}    \tag{1}
~~~

The coordinates may be prescribed independently. For a common integer $D\ll WX$ the sizes satisfy

~~~math
  (n-D)H_t-O\big(X\sqrt{W b_t}\big)
         \le\ln|B_t|\le S_n(x^t)\le nH_t+O(Xb_t).
                                                                        \tag{2}
~~~

In particular $`\ln|B_t|=(1-o(1))S_n(x^t)`$ uniformly, even for the smallest coordinate. The sets $`B_t`$ can be used at every center permitted in [the rounding argument](#one-binary-word-for-all-the-choices). The polynomial used to define those centers may depend on the entire list $I$.

For example, $I$ can be the whole interval $1\le t\le\lfloor c'/\sqrt s\rfloor$, or any list with $`\sum_{t\in I}t\le c'/s`$ for small fixed $c'$. When $1\in I$ we can fix the first coordinate throughout, leaving a product in **one fiber at $x$**. For exact minimizers the interval example gives a product of size at least $\exp(c''n)$ in that fiber, as shown below. A count across different powers still leaves open uniform exponential growth at $x$ alone.

## The cost of the powered factors

For monic integral $R$ with unit constant term write $`d_R=\deg R`$, $`H_R=\ln M(R)`$ and $`\mathcal T_R(i)`$ for its integral multiples in $i$ positions. Use the log covolumes in their spans and the excesses

~~~math
          t_i(R)=\ln\det\mathcal T_R(i)
                    =(i-d_R)H_R+E_R(i-d_R),\qquad i\ge d_R .
~~~

The excess is nonnegative, nondecreasing and concave, by Jensen on each monic orthogonal residual and shifting the preceding trial. The [retained estimates (2), (8)](../2026-12-23/retained-ordinary-minima-at-arbitrarily-slow-rates.md#excluding-the-other-nontorsion-factors) and [the two losses at retained lengths](../2026-12-23/the-loss-on-both-sides-of-a-retained-length.md#two-counts-from-the-same-multiplier) give

~~~math
   H\sim s,\qquad 0\lt X\ll S/J,\qquad dL\ll Xs^{1/3},
                 \qquad E_P(n)\ll X .
                                                                        \tag{3}
~~~

In particular $dJ=o(S)$. By the [degree lower bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution), $s\gg(\ln J/J)^3$, using $d\le n$ and finiteness at bounded degree and bounded measure.

We have $`e_t\le t`$ by the equation for $\alpha$ over $\mathbb Q(\alpha^t)$. Thus $`H_t\ge H`$, $k\ll1/s$ and $`t\ll e_t/s`$, giving $`b_t\ll1`$. Also

~~~math
            W\ll s^{-1/2},\qquad WX=o(n),\qquad \sqrt W X=o(S).
                                                                        \tag{4}
~~~

Indeed for $t\le s^{-1/2}$ sum the bounded weights. Above this cutoff use $(1+\ln t/L)/t\ll\sqrt s$ and $`\sum t/e_t\ll1/s`$. The last two assertions follow from (3) and $s^{-1/4}/J=o(1)$.

Each binary partition at $x^t$ equals the partition at $\alpha^t$. A nonzero difference at $\alpha^t$ vanishing after reduction would have absolute norm at least $p$ and at most $`\exp(nH_t+d_t\ln n)<p`$ by (3) and small $c$. The same argument on $T^a-1$ for $`1\le a<n`$ gives order at least $n$ at $x^t$.

By [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) with power $t$ and row width $2n$,

~~~math
         e_t E_{P_t}(n)
             \le E_P(2tn)+d H_t
             \ll X(1+\ln t/L).
                                                                        \tag{5}
~~~

The first $`e_t`$ powered layers there are all $`P_t`$ since precisely $`e_t`$ conjugates map to each powered root. The others are constant. The last bound uses [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) since $\ln(n/d)\gg L$. Now $`d_t\ll Xb_t`$, so the [zonotope estimate (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) gives the upper bound in (2).

## A stable multiple of the product

Set $`Q=\prod_{t\in I}P_t`$. The factors are pairwise coprime since their roots have distinct absolute logarithmic Weil heights $tH/d$. Thus $`d_Q\ll WX`$. For $`d_Q<i\le n`$,

~~~math
                 t_i(Q)\le\sum_{t\in I}t_i(P_t)\le iH_Q+O(WX).
~~~

Indeed the lattices of multiples of two coprime factors intersect in the lattice for their product. Their sum has full rank and determinant at least one. Apply the [intersection and sum inequality (7)](one-polynomial-for-all-missing-binary-remainders.md#two-determinant-comparisons) without a prime restriction and use (5).

Fix $\lambda=10^{-6}$, $`c<\lambda/4`$ and a sufficiently small fixed $\delta>0$. For $\lceil\delta n\rceil\le i\le\lfloor2\delta n\rfloor$ choose the greatest-rank minimum of

~~~math
          \ln\det M+\lambda(i-\mathop{\rm rank}M),
                               \qquad M\subseteq\mathcal T_Q(i).
~~~

The trial of all fitting shifts costs $`iH_Q+O(WX)`$. For rank $r$ one has $`\ln\det M\ge r H_Q`$ by integer echelon form and Jensen on each orthogonalized row, a real multiple of $Q$ with nonzero integral leading coefficient. Hence the codimensions are $O(WX)=o(n)$. By [nesting and the consecutive width argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) two consecutive widths $m,m+1$ have the same codimension $D$. At $m$ the optimizer is $`\mathcal T_V(m)`$ for a primitive integral multiple $V$ of $Q$ of degree $D$, by saturation in the ambient coordinate lattice and Gauss's lemma. Its leading and constant coefficients have modulus one since Jensen gives $`H_V\le H_Q+O(WX/n)<\ln 2`$. Take it monic.

By comparison with the trial, then concavity at the longer width,

~~~math
              D\ll WX,\qquad E_V(m-D)\ll WX,\qquad E_V(n)\ll WX.
                                                                        \tag{6}
~~~

The [dual and endpoint bounds (2)](../2026-12-23/a-stable-recurrence-with-few-extra-roots.md#the-dual-and-the-endpoint-projections) hold with price $\lambda$. Indeed testing the kernel of a primitive dual sublattice gives its rank-$`h`$ determinant lower bound $e^{-\lambda h}$. Testing the lattice omitting the last shift gives the increment upper bound $\lambda$, which persists by concavity.

## The marginal determinant without a loss of order D

We claim that for each $t\in I$, putting $`A_t=V/P_t`$, at both $i=m$ and $i=n$ one has

~~~math
       \boxed{\displaystyle
           t_i(V)-t_i(A_t)\ge(i-D)H_t-O\big(X\sqrt{W b_t}\big).}      \tag{7}
~~~

In particular no $`P_t`$ is repeated in $V$. The right side at $m$ is strictly positive by (3)–(4), $`H_t\ge H`$ and $`b_t\ll1`$. If $`P_t`$ were repeated, $`A_t`$ would still be a multiple of $Q$, with strictly smaller cost at $m$.

Write $`A=A_t`$, $u=i-D$ and $`v=u+d_A`$. Use normalized measure on the unit circle, the kernel $`K(\theta)=-\ln|1-e^{2\pi {\rm i}\theta}|`$ in turns, the pairing $`\mathcal B(\mu,z)=\int(K*\mu)z`$ and $`\|z\|^2=\mathcal B(z,z)`$. Put $`\mu_t`$ equal to the sum of the Poisson probabilities of the roots of $`P_t`$ folded by reflection into the closed disk, with atoms for roots on the circle. Thus $`\ln|P_t|=H_t-K*\mu_t`$ almost everywhere.

Use the circular unitary ensemble on $u$ points, with density $`|\det(z_a^{b-1})_{a,b=1}^u|^2/u!`$. Tilt it by $`\prod_a |A(z_a)|^2`$ and normalize. Its one-point intensity is $v-\nu$ for a nonnegative trigonometric polynomial $\nu$ of mass $`d_A`$. Explicitly $\nu$ is the squared norm of the projection of $(1,z,\ldots,z^{v-1})$ off the complex span of the first $u$ coefficient shifts of $A$. By the [projector estimate (11)–(12)](the-original-powers-at-one-center-and-a-fourier-test-for-the-middle-positions.md#the-fourier-estimate-for-the-projector),

~~~math
                        \|\nu\|^2\ll E_A(u)+d_A.
~~~

Indeed take the test function $`K*\nu`$ there. It has mean zero and its squared half-derivative seminorm is $`\|\nu\|^2/2`$ by the nonconstant Fourier multipliers $`1/(2|j|)`$ of $K$.

Under this tilted law, the expectation of $`\prod_a|P_t(z_a)|^2`$ is $`\exp(2uH_t+2E_V(u)-2E_A(u))`$ by the same Gram determinant identity. Jensen and the intensity formula give

~~~math
                      E_V(u)\ge E_A(u)+\mathcal B(\mu_t,\nu).
                                                                        \tag{8}
~~~

The logarithmic poles are integrable against the bounded intensity. In particular this step does not require coprimality of $A$ and $`P_t`$.

The [circle optimizer (6)](../2026-12-23/joint-readings-and-fixed-powers-at-the-leading-rate.md#covolumes-and-circle-densities) for $`P_t`$ at width $n$ gives a density $\eta$ with $`\|\eta\|^2\ll X b_t`$ and $`K*(\mu_t-\eta)\ge-O(X b_t/n)`$, by (5). As $\nu\ge0$, Cauchy–Schwarz gives

~~~math
 E_A(u)-E_V(u)
       \ll\sqrt{X b_t(E_A(u)+D)}+D Xb_t/n .
~~~

First absorb half of $`E_A(u)`$ by the square inequality to get $`E_A(u)\ll WX`$ by (6) and $`b_t\le W`$. Substituting back gives $`E_A(u)-E_V(u)\ll X\sqrt{W b_t}`$. The shift to $`E_A(u+d_t)`$ costs at most $`d_t E_A(u)/u=O(d_t)`$ by concavity and (4). The linear terms in (7) contribute $`u H_t-d_t H_A`$, with $`H_A\le H_V=O(1)`$ and $`d_t\ll Xb_t`$. This proves (7).

## One binary word for all the choices

Let $\Pi$ be orthogonal projection off the span of $`\mathcal T_V(n)`$. For each $t\in I$, the projected lattice

~~~math
           \Gamma_t=\Pi\mathcal T_{A_t}(n)
~~~

has rank $`d_t`$ and determinant $`\exp(t_n(A_t)-t_n(V))`$. Indeed the integer kernel of projection on that lattice of multiples is $`\mathcal T_V(n)`$ by monic division. Complete a basis of this primitive kernel to a basis before projecting.

An $h$-dimensional central section of $[-1,1]^n$ has volume at least $\exp(-O(h))$. To see this take a standard Gaussian in that subspace. Its coordinate variances $`p_i`$ are at most one and sum to $h$. By the [Gaussian strip inequality](../2026-12-22/a-support-lower-bound-at-the-minimum.md#two-scales-of-random-means) the negative log probability of belonging to the cube is $`O(\sum_i p_i)`$ since a centered normal of variance $p\le1$ has negative log probability $O(p)$ of lying in $[-1,1]$. Its density on the subspace is bounded by one.

Consequently $`\Gamma_t`$ has at least

~~~math
  \exp\left(t_n(V)-t_n(A_t)-O(d_t\ln(2k))\right)
~~~

points of sup norm at most $0.005/k$. Indeed average the lattice count in translates of the section of half this radius over a fundamental cell, then subtract one of the points from the others, keeping zero. Here $`d_t\ln(2k)\ll Xb_t`$ by (3). For each such lattice point choose a lift $`v_t\in\mathcal T_{A_t}(n)`$, choosing zero at zero. Take $`B_t`$ to consist of the values $`v_t(x^t)`$.

**Any** integral vector $a$ of length $n$ admitting a real representative within $0.005$ in sup norm of $\mathbf 1/2$ modulo the real multiples of $V$ can serve as center, with $`y_t=a(x^t)`$. Such a vector exists by the [projected cell argument (7)](../2026-12-23/an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#an-integer-center-and-the-passage-to-bits) since the endpoint bounds give cost $`\pi\sqrt{2\lambda}<0.005`$. For any choice of the lifts, $`a+\sum_t v_t`$ has a real representative within $0.01$ of the half vector by adding the projected points. The [covering estimate (3)](../2026-12-23/an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#a-covering-estimate) applies by the dual and endpoint bounds and small fixed $\delta$. Subtract an integral multiple of $V$ to come within $1.47$ of that real representative. Every resulting entry is an integer within $1.48$ of $1/2$, hence a bit.

Since $`P_j\mid A_t`$ for $j\ne t$, each lift changes only its own coordinate. The values in $`B_t`$ are distinct for distinct projected points. Indeed fix all other choices and use the resulting two binary words. Equality at $x^t$ would imply equality modulo $`P_t`$ by the norm test above. The two lifts would then differ by a multiple of both $`P_t`$ and $`A_t`$, hence of $V$ by the nonrepetition proved after (7). This contradicts distinct projections. Equation (7) now gives (1)–(2). The relative error tends to zero by (3)–(4) and $`nH_t\ge nH\sim S`$.

## The entire initial interval at exact minima

Suppose $`s=s_j`$ and let $K=\lfloor c'/\sqrt{s}\rfloor$ for small fixed $c'>0$. We verify that for $`I=\{1,\ldots,K\}`$, fixing the first coordinate in (1) still leaves a Cartesian product with log size $\gg n$.

First $P$ cannot be a polynomial in $T^b$ for any $b>1$. Otherwise $\theta=\alpha^b$ has degree $d/b$ and log measure $H$. Splitting positions modulo $b$ gives a direct sum over $\mathbb Q(\theta)$, so the count at $\alpha$ is the product of the shorter counts at $\theta$. This product strictly exceeds the length-$`n`$ count at $\theta$. Indeed the latter count is at most the product and hence below $2^n$. Take a nonzero difference of colliding words at $\theta$ with shortest possible support interval. Shift it so that its two extreme nonzero sites straddle the first cut in the concatenation of the shorter blocks. This is possible since the difference has at least two nonzero sites. Its restriction to the first block cannot vanish at $\theta$ by minimality of the interval. Thus two distinct tuples of block readings have the same concatenation. The count at $\theta$ and the order test transfer to $x^b$ by $`nH+(d/b)\ln(2n)<\ln p`$. This contradicts minimality.

The [Galois argument (6)–(8)](../2026-12-23/how-many-powers-of-an-entropy-minimizer-can-still-be-slow.md#a-cyclic-group-and-the-orders-of-the-conjugate-ratios) now gives at least $5K/8$ exponents $t\le K$ with $`e_t=1`$. Its inputs are exclusion of the substitutions just proved and exclusion of a nontorsion unit of degree at most $d$ and log measure at most $H/2$. The latter follows from the [retained measure bound](../2026-12-23/retained-ordinary-minima-at-arbitrarily-slow-rates.md#excluding-the-other-nontorsion-factors) since $dJ=o(S)$ and $H\sim s$. These exponents have sum $\gg K^2$ even after deleting $1$. Thus (2) gives log size $\gg nH K^2\gg n$ as asserted.
