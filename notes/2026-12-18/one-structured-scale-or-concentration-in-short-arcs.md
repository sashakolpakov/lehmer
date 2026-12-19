# One structured scale or concentration in short arcs

This note removes the comparable-rate assumption from the [additive energy test](from-additive-energy-of-conjugate-angles-to-a-binary-mask.md). It also gives an alternative without a spacing assumption. Arbitrarily many different rates may occur.

Let $\alpha$ be a nontorsion unit of log Mahler measure $H\to0$. For all its contracting conjugates use the notation

~~~math
        z_i=\exp(-H w_i-2\pi\mathrm i\vartheta_i),
           \qquad w_i>0,\quad \sum_i w_i=1.
~~~

Angles and arc lengths are in turns. Mass means the sum of the $w_i$. As before, $P_\alpha(t)$ is the limiting log per site of the exponential cosine moment on the character torus of $\mathbb Z[\alpha]$. We examine a fixed positive loss in the critical pressure estimate,

~~~math
                          P_\alpha(H)\ge\epsilon H                    \tag{1}
~~~

for fixed $0<\epsilon<1$. There is a direct signed-count version of the result below.

## The alternatives

Under (1), at least one of the following holds.

* **One scale with additive structure.** On a subsequence there is a conjugation-invariant list of mass bounded below by a positive constant. All its weights are in one interval $(2^{-j-1},2^{-j}]$, where $j$ can vary. Round its angles down in units of $1/\lceil 2^j/H\rceil$ using representatives in $[0,1)$. The set of rounded integers has bounded doubling and bounded multiplicities. If $r$ is the list size, every arc of length $\rho/r$ contains a bounded number of these angles for some $0<\rho\le1$ with $\ln(1/\rho)=o(\ln(1/H))$.
* **Concentration.** For every fixed $K\ge2$, there is a constant $\kappa_K>0$ such that for all sufficiently late units there are disjoint arcs $J$ with assigned nonempty groups of conjugates inside them, of respective masses $b_J$, satisfying

~~~math
       \boxed{\displaystyle
        \sum_J b_J\ge\epsilon/2,\qquad |J|\le H^{\kappa_K} b_J,\qquad
                 \max_{i\ \mathrm{assigned\ to}\ J} w_i\le b_J/K.}     \tag{2}
~~~

Thus a single heavy root cannot account for a group. The exponent can depend on $K$.

If distinct conjugates have no root-of-unity quotient, both alternatives can be required to use only roots with

~~~math
                 w_i>B/d,\qquad B\ge1,\qquad
                        HB^3/\ln(2B)\longrightarrow0,                \tag{3}
~~~

at degree $d$. Here any such cutoff sequence may be specified before applying the result.

In the first alternative let $h$ be the log mass of the list, so $h\asymp H$. Then $P_\alpha(h)=o(h)$. For nonzero $x$ in an odd prime cycle, suppose $r\ln(1/H)=o(NH)$ and all signed returns at $x$ on $N$ sites have at most $\exp(o(NH))$ readings at $\alpha$. A uniform random mask of $\lfloor Nh/\ln2\rfloor$ sites then has at least $\exp(Nh-o(NH))$ distinct binary sums with probability tending to one. The hypotheses do not assert that $h/H\to1$.

For the signed-count version let $Z$ sum $(H/2)^{|v|}$ on the signed returns at $x$ with digits $0,1,-1$ and weight the number of occupied sites. Under the same reading bound, $\ln Z\ge 2\epsilon NH$ implies (1) eventually. Indeed each reading contributes at most the partition at reading zero at the unit, by Fourier inversion with nonnegative factors $1+H\cos y$. Bounding these factors by $e^{H\cos y}$ and using [the finite-width pressure inequality](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#pressure-and-coefficients) gives $\ln Z\le NP_\alpha(H)+o(NH)$.


## Estimating interactions between scales

Fix a sublist $S$. The restriction we use in this section is

~~~math
    \sum_{\substack{i\in S,\ \vartheta_i\in J\\ w_i\le b}} w_i
                   \le C(b+|J|/\rho)                                 \tag{4}
~~~

for every arc $J$ and every $0<b\le1$, with $C$ fixed and $0<\rho\le1$. This bounds only weights below the indicated cutoff. Write $S_j$ for its part in $2^{-j-1}<w_i\le2^{-j}$, $j\ge0$, and $W_j$ for the mass of that part. Round the angles there with $Q_j=\lceil 2^j/H\rceil$ as above. Let $E_j$ count quadruples of **indices** of $S_j$ giving equal integer pair sums after rounding. Put

~~~math
    \eta=\max_j 2^{-3j}E_j,\qquad
    f_j(x)=\frac1H\sum_{i\in S_j}\sinh(Hw_i)
                              P_{Hw_i}(x-2\pi\vartheta_i),
     \qquad P_s(x)=\frac{\sinh s}{\cosh s-\cos x}.
~~~

Use normalized circle measure and $f=\sum_j f_j$. Provided $H\le\rho$, for every integer $D\ge1$ we claim

~~~math
       \boxed{\displaystyle
             H\|f*f\|_2^2\ll_C D^2\eta^{1/3}+2^{-D}+H/\rho.}          \tag{5}
~~~

First $`\|f_j\|_1\ll W_j`$. For $s$ comparable to $H2^{-j}$ and $b\le2^{-j}$, the estimate

~~~math
       \sup_x\sum_{\substack{i\in S\\w_i\le b}}w_i P_s(x-2\pi\vartheta_i)
                    \ll_C b/s+1/\rho                                \tag{6}
~~~

follows by summing on the arc of radius $s$ and then successive doubled arcs. On the annulus of radius $2^k s$ the kernel is $O(2^{-2k}/s)$ and the mass is $O_C(b+2^k s/\rho)$. The same bound applies if each kernel parameter is individually comparable to $s$.

It follows that $`\|f_j\|_\infty\ll_C1/H`$. Write $`U_j=\sqrt H\|f_j*f_j\|_2`$. The $L^1$ and supremum bounds on the convolution give $U_j\ll_C W_j^{3/2}$. Also,

~~~math
            U_j^2\ll 2^{-3j} E_j.
~~~

In fact the Poisson convolution expansion has weight $O(2^{-4j})$ per quadruple before the kernel of parameter comparable to $1/Q_j$. At rounded difference $u$ this kernel is $O(Q_j/(1+\mathrm{dist}(u,Q_j\mathbb Z)^2))$. There are at most $E_j$ quadruples per difference by Cauchy–Schwarz for the pair-sum counts, including multiplicities, and the denominator weights sum to $O(1)$ for $|u|\le2Q_j$.

Combining the two bounds gives $U_j\ll_C W_j\eta^{1/6}$. By Cauchy–Schwarz on Fourier coefficients,

~~~math
     \sqrt H\left\|\sum_{|j-k|\lt D} f_j*f_k\right\|_2
        \le \sum_{|j-k|\lt D}\sqrt{U_jU_k}
        \le 2D\sum_j U_j\ll_C D\eta^{1/6}.
~~~

For the remaining pairs use (6) **once for the entire tail**. In $`f_j*\sum_{k\ge j+D} f_k`$ fix a root of $S_j$. The other root has weight at most $2^{-j-D}$, and after convolution the kernel parameter is comparable to $H2^{-j}$. Consequently

~~~math
    \left\|f_j*\sum_{k\ge j+D} f_k\right\|_\infty
                    \ll_C W_j(2^{-D}/H+1/\rho).
~~~

Sum over $j$ and include both orders. The resulting sum has $L^1$ norm $O(1)$ by positivity and total mass at most one. Bounding its squared norm by the product of these two bounds proves (5). No factor counting the occupied scales occurs.


## A sufficient condition for the full pressure estimate

In particular suppose the complete list satisfies (4) with $H/\rho\to0$, and

~~~math
                         \max_j W_j\to0 .
~~~

Then $P_\alpha(H)=o(H)$ and at all widths $n$ the signed return partition at $\alpha$ satisfies

~~~math
  0\le\frac1{nH}\ln\sum_{\sum_i v_i\alpha^i=0}
                  (\lambda H/2)^{|v|}\le(\lambda-1)_++o(1)
~~~

for bounded $\lambda\ge0$, with digits $0,1,-1$. In fact the near-pair bound in (5) can use $\sum_j U_j\ll_C\sqrt{\max W_j}$ directly. Taking limits in (5) first in the sequence and then in $D$ gives $`H\|f*f\|_2^2=o(1)`$. The [Blaschke comparison](the-fourth-moment-from-products-of-conjugates.md#from-a-sum-of-poisson-kernels-to-a-blaschke-product) then gives a vanishing normalized fourth moment, and the [pressure and coefficient bounds](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#pressure-and-coefficients) apply. The same proof works with $\eta\to0$ in place of $\max W_j\to0$.

The condition allows the mass to be spread over a growing number of scales entirely above the cutoff in (3). It does not require any individual scale to contain a positive fraction of the degree.

## Deleting concentrated groups

Suppose the concentration assertion fails. Then for some fixed $K\ge2$ and each integer $m\ge1$ there are arbitrarily late units without the groups in (2) at exponent $1/m$. Choose a subsequence of such units with $m\to\infty$ and set $\rho=H^{1/m}$ on it. Then $H/\rho\to0$ and $\ln(1/\rho)=o(\ln(1/H))$.

Initially take all roots, or just the roots in (3) when using that refinement. As long as (4) fails with $C=4K$, take a violating pair $J,b$ and remove from the current list all roots in the sum on the left of (4), and their complex conjugates. The first group has mass $u>4K(b+|J|/\rho)$. Its reflected group has the same mass. Each removed root has weight at most $u/(4K)$. This terminates since each step removes at least one root.

Consider the union of all chosen closed arcs and their reflections. One may take the arcs closed since adding endpoints preserves the violation. Its length is at most $\rho/(2K)$, because the masses $u$ sum to at most one over the deletion steps, even when the two groups in a step overlap. Merge intersecting arcs into connected components. Each is an arc since the union does not fill the circle. Assign to a component all the removed roots it contains. Each original arc or reflection carries its entire specified group in that component, and each root was specified at most twice. Thus a component of assigned mass $b_J$ has length at most $\rho b_J/(2K)$ and each assigned root has weight at most $b_J/(4K)$. If the total removed mass were at least $\epsilon/2$, this would give the excluded groups. Hence strictly less was removed.

Let $S$ be the surviving list on which (4) holds. Add back the light roots excluded initially in the refinement (3), if any, and call the result $S^+$. Its log mass $h_+$ is at least $(1-\epsilon/2)H$. The list is conjugation invariant. Only $S$ needs to satisfy (4).

## Forcing one scale

We claim $\liminf\eta>0$ on this subsequence. Otherwise take a further subsequence with $\eta\to0$. First take limits in (5) at fixed $D$ and then let $D$ tend to infinity. This gives $`H\|f*f\|_2^2=o(1)`$. The light roots if present contribute a function $f_0^{\rm light}$ of the same form. By [the arithmetic convolution estimate (4)](the-fourth-moment-from-products-of-conjugates.md#passing-to-the-contracting-roots-below-a-cutoff),

~~~math
   H\|f_0^{\rm light}*f_0^{\rm light}\|_2^2
                    \ll HB^3/\ln(2B)=o(1).
~~~

The Fourier $\ell^4$ triangle inequality gives $`H\|f^+*f^+\|_2^2=o(1)`$ for the combined function, also after replacing the normalization $1/H$ by $1/h_+$.

As in the [sublist projection calculation](the-fourth-moment-from-products-of-conjugates.md#a-pressure-bound-for-the-mass-below-the-cutoff), the Blaschke comparison implies that the normalized projection column $v$ for $S^+$ satisfies $h_+\sum_{i\ge1}v_i^4=o(1)$. The [fourth moment theorem](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md) gives $P_\alpha(h_+)=o(H)$. Since pressure is 1-Lipschitz, $P_\alpha(H)\le\epsilon H/2+o(H)$, contradicting (1).

Choose a scale $j$ at each unit with $E_j\gg 2^{3j}$. By (4), each arc of length $\rho 2^{-j}$ contains $O_K(1)$ members of $S_j$. Thus rounded multiplicities are bounded, since $1/Q_j\le H 2^{-j}$. The set of distinct rounded integers has energy $\gg_K 2^{3j}$ with a constant also depending on the lower bound for $\eta$. As a set of size $s$ has energy at most $s^3$, there are $\asymp 2^j$ distinct integers and their energy is a positive fraction of the maximum.


Apply the [energy-to-progression argument](from-additive-energy-of-conjugate-angles-to-a-binary-mask.md#passing-from-additive-counts-to-a-progression) in the integers. A subset of size $\gg 2^j$ lies in a translated progression of bounded rank and volume $O(2^j)$. Take one corresponding root per element and add the complex conjugates. The added rounded integers are negatives of the original integers up to an additive offset in $`\{0,Q_j,Q_j-1\}`$. A symmetric progression obtained by allowing both signs on the coefficients and adjoining those offsets and the translate as extra generators still has bounded rank and volume $O(2^j)$. Its sum with itself has size $O(2^j)$ by doubling the coefficient ranges, giving bounded doubling for the chosen set. Its list size $r$ is comparable to $2^j$, and its mass is bounded below by a positive constant.

## Bounded occupancy in place of separation

For clarity we check the minor modification of the [progression denominator proof](from-additive-energy-of-conjugate-angles-to-a-binary-mask.md#a-denominator-for-a-progression-of-angles) needed here. The selected list has $h\asymp H$ and at most $C_0$ angles on any arc of length $\rho'/r$, where $C_0$ is fixed and $\rho'$ differs from $\rho$ by at most a fixed factor. Its errors in turns after dividing the progression by $Q_j$ are $O(h/r)$.

In that proof use $\sigma=\rho'/(100 C_0(k+1+B'))$, with $k$ the progression rank including offsets and $B'$ the approximation factor in units $h/r$. For a nonzero lattice vector of norm at most $\sigma$, write $q$ for the integer in its first coordinate $qh/r$. Then $q\ne0$ and all the angles are in $|q|$ arcs of length at most $2\rho'/(100C_0|q|)$. Subdivide these into arcs of length at most $\rho'/r$. They contain at most $C_0|q|+r/50$ angles, so $|q|\ge r/(2C_0)$. This replaces the lower separation $h/2$ of the small vectors' first coordinates by $h/(2C_0)$. All logarithmic estimates are unchanged. At the final rounding step the angular error is $o(\rho'/r)$, so each residue has at most $C_0$ roots. This suffices for the bounded rate per residue in the [grid pressure theorem](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md) and the [binary mask bound](the-optimal-binary-mask-size-on-an-arbitrary-angular-grid.md). In particular the denominator $m$ has $\ln(r/(mh))\le\ln(1/H)+O(1)$ as required by the width hypothesis.

This proves the alternatives. They constrain sequences with a critical pressure loss. In the first alternative the list obtained may carry only part of the log measure. In the second there is no estimate here for the cost of the concentrated groups. Neither alternative rules out $H\to0$.
