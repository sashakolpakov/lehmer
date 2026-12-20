# Simultaneous grid steps with small remaining correlations

We choose the steps of finitely many angular grids so that a part missing any one of the grids has small correlations at **all fixed integer combinations involving a missing step**. This applies to the continuous covariance on any of its assigned grids and to the discrete projection on the unassigned roots. The steps may grow by different factors.

## Statement

Let $H\to0$ and let $U$ be a finite conjugation-invariant set of distinct points $z=e^{-h_z+\mathrm i\theta_z}$ with $h_z>0$ and $h(U)\le H$, where $h(V)=\sum_{z\in V}h_z$. Write $d(y)$ for distance to $2\pi\mathbb Z$. Use the [grid parameter](the-critical-pressure-from-a-moving-gaussian-covariance.md#the-grid-test)

~~~math
       \beta_m(V)=\max_{z\in V}d(m\theta_z)
                   +3m\max_{l\bmod m}\sum_{z\in V:\,l(z)=l}h_z ,
~~~

with nearest grid index $l(z)$ and value zero on the empty set. Fix $K\ge1$ and $a>0$. Suppose there are conjugation-invariant sets $Y_j\subseteq U$ with $\beta_{m_j}(Y_j)\le H^a$ for $1\le j\le K$. They can overlap. Put $Z=U\setminus\bigcup_j Y_j$.

**Theorem.** Given $\epsilon>0$, from any subsequence we can pass to a further subsequence and discard at most $\epsilon H$ log mass. Partition the retained points into conjugation-invariant parts $Y_M$ indexed by subsets $`M\subseteq\{1,\ldots,K\}`$, with $Z'=Y_\varnothing$. The nonempty parts each have mass comparable to $H$. Each retained point of $Y_j$ belongs to a part with $j\in M$, so $Z'\subseteq Z$. There are a fixed $a'>0$ and positive integers $m'_j$ satisfying

~~~math
      m_j\mid m'_j,\qquad m'_j\le m_j H^{-a+a'},\qquad
      \beta_{m'_j}\left(\bigcup_{M:\,j\in M}Y_M\right)\le H^{a'} .     \tag{1}
~~~

For any fixed $0\ne \ell\in\mathbb Z^K$ let $`k=\sum_j\ell_j m'_j`$. Then $k\ne0$ eventually, and

~~~math
 \boxed{\begin{aligned}
   \int e^{\mathrm i k y}\,d\nu_{M,p}(y)&=o(1)
      &&(p\in M,\quad \mathop{\mathrm{supp}}\ell\not\subseteq M),
   \\ b^{Z'}_{|k|}&=o(H).
 \end{aligned}}                                                       \tag{2}
~~~

Here $\nu_{M,p}$ is the [continuous covariance measure](grid-transfer-for-the-continuous-covariance.md#statement) of mass two for a nonempty part $Y_M$ using the grid $`m'_p`$. This includes choosing the largest assigned denominator after changing the steps. We write $b^V=\Pi_V e_0$, where $\Pi_V$ projects onto the span in $\ell^2(\mathbb N_0)$ of the real and imaginary parts of the sequences $`(z^i)_{i\ge0}`$ for $z\in V$. Use zero on the empty set. All choices are simultaneous for every fixed $\ell$.

If $\sum_i|b_i^Z|^4=o(H^3)$, this remains true for $Z'$ by [inheritance of fourth sums](choosing-a-grid-step-for-the-remaining-projection.md#fourth-sums-after-removing-arbitrary-roots). Likewise an initial square sum $\sum_{1\le i\le R}|b_i^Z|^2=o(H)$ is inherited through every $R'=o(R)$ by [the initial square sum bound](choosing-a-grid-step-for-the-remaining-projection.md#initial-square-sums-are-also-inherited). Neither assumption is used for (2).

## Maximizing memberships

Combine the [membership construction](separating-finitely-many-grids-with-integer-polynomials.md#increasing-the-set-of-memberships) with the [enlargement of a nearly maximal grid](choosing-a-grid-step-for-the-remaining-projection.md#enlarging-a-nearly-maximal-grid). Consider conjugation-invariant enlargements $Y_j\subseteq P_j\subseteq U$ and steps $n_j$ with

~~~math
      m_j\mid n_j,\qquad n_j\le m_j H^{-a+c},\qquad
                  \beta_{n_j}(P_j)\le H^c
~~~

for some common fixed $0<c\le a$. Take the supremum $\Theta$ of all subsequential limits of $\sum_j h(P_j)/H$ over these choices, allowing different fixed exponents on different subsequences. The original sets are admissible and the score is at most $K$. Fix $0<\delta<\epsilon/(4K)$. Pass to a subsequence with score converging to a value greater than $\Theta-\delta$, and fix such choices and their exponent $c$.

Put $s=H^{2c/5}$. For each $j$ consider subsets of $U\setminus P_j$ lying in

~~~math
                  d(n_j\theta_z-t)\le s
~~~

for an arbitrary $t$, with selected mass at most $s/n_j$ in each of the $n_j$ component arcs. For every fixed integer $L\ge1$, the union of any $L$ such subsets for the same $j$, including their reflections, has mass at most $2\delta H$ eventually, uniformly over the choices and $j$.

Indeed, for centers $t_1,\ldots,t_L$ take $Q=\lfloor H^{-c/(5L)}\rfloor$. Pigeonholing the multiples numbered $0,\ldots,Q^L$ in $Q^L$ equal boxes on the torus gives an integer $1\le q\le H^{-c/5}$ with $d(qt_i)\le2\pi/Q$ for all $i$. Add the union and its reflections to $P_j$ and use step $qn_j$. The new angular error is at most $2\pi/Q+qs$ on the added roots and at most $qH^c$ on the old ones. For each center $t_i$ the old arc numbered $l$ maps to index $ql$ plus the nearest integer to $qt_i/(2\pi)$, modulo $qn_j$. Thus different arcs for that center have distinct new indices. The scaled cell mass term is at most $qH^c+6Lqs$, allowing for reflections. All bounds hold with exponent $c/(10L)$, including the step bounds for all grids. If the claimed mass bound failed infinitely often, the score would increase by more than $2\delta$ there. Passing to a convergent subsequence would contradict $\Theta$.

Choose $L\to\infty$ slowly so that this conclusion still holds. For each $j$ in turn, among the remaining points outside $P_j$ remove a subset of maximal mass of the indicated kind and its reflection. Repeat $L$ times, recomputing the maximum each time. This discards at most $2K\delta H$ mass. For every $j$ the final maximum is at most $H/L=o(H)$, since each of the $L$ removals for that $j$ cost at least the final maximum. In particular

~~~math
    \sup_t\ \max_V h(V)=o(H)                                         \tag{3}
~~~

where $V$ is any subset of retained points outside $P_j$ with the angular and cell mass restrictions just given. Partition the survivors by exact membership in the $P_j$. Pass to a subsequence with all mass fractions converging and discard the parts of limiting fraction zero. This costs $o(H)$ more, and (3) survives.

## Small mass on translated arcs

Use $N=\lfloor H^{-c/2}\rfloor$, so $Ns\to\infty$. For a surviving nonempty part $V=Y_M$ of mass $h\asymp H$, take the following measures $\mu$ of bounded mass.

* If $M\ne\varnothing$, take the continuous covariance measure at any $n_p$ with $p\in M$.
* If $M=\varnothing$, take the [discrete spectral measure](avoiding-resonances-on-the-remaining-conjugates.md#the-spectral-measure-of-the-discrete-projection) divided by $h$. Its Fourier coefficients are $b^V_{|k|}/h$.

For every $j\notin M$ and fixed positive integer $u$, with $r=u n_j$, we have

~~~math
             \sup_t\mu\{y:d(ry-t)\le 1/N\}=o(1).                    \tag{4}
~~~

Here is the transfer argument with arbitrary centers. At each center $(t+2\pi l)/r$ draw a short arc of radius $1/(Nr)$ and a large arc of radius $s/r$. Discard indices whose large arc has more than $s/r$ mass of $V$. There are at most $rh/s$ such indices. Both densities are $O(1/h)$ by the [continuous density bound (4)](grid-transfer-for-the-continuous-covariance.md#the-spectral-density-on-the-line) and the discrete formula $|1-e^{-h}B|^2/h$ for the normalized Blaschke product $B$. Thus discarded short arcs cost $O(1/(Ns))$.

Let $V_1$ be the roots of $V$ in the retained large arcs, together with their reflections. Grouping $l$ by residue modulo $u$ before reflection gives $u$ systems with denominator $n_j$, angular radius $s/u$ after multiplication by $n_j$, and cell mass at most $s/(u n_j)$. Since $j\notin M$, (3) gives $h(V_1)=o(H)$.

In the continuous case apply the [factorization and variation estimate](grid-transfer-for-the-continuous-covariance.md#transfer-to-the-second-grid) with $V_1$ as the near set. In each old grid cell factor the line product into near and far factors. The integrated periodized squared deviation from one of the near products, summed over cells, is $2h(V_1)$. For the far products let $F$ be that sum of periodized squared deviations. Then $\int F\le2h$ and on the union $J$ of the retained arcs of radius $s/(2r)$,

~~~math
                     \int_J |F'|\ll rh/s .
~~~

Indeed each far root is at circular distance at least $s/(2r)$ there, so integration of its derivative bound over the periods costs $O(rh_z/s)$. Averaging on each component of $J$ and adding its variation gives an integral $O(h/(Ns))$ of $F$ on the retained short arcs. The product inequality $|1-AB|^2\le2|1-A|^2+2|1-B|^2$ for unit complex numbers now gives (4) after division by $h$. In the discrete case the [translated arc calculation](choosing-a-grid-step-for-the-remaining-projection.md#from-a-translated-arc-to-a-grid) gives the same estimates on the circle for $|1-B|^2$, with near integral at most $2h(V_1)$. The additional constant term $(1-e^{-h})^2/h$ in the density is $O(h)$.

## Independent choices of multiples

Choose $D_1,\ldots,D_K$ independently and uniformly among integers in $[N/2,N]$ and put $`m'_j=D_j n_j`$. Each old cell index is multiplied by $D_j$ because $D_j H^c\to0$. Thus (1) holds with $a'=c/2$. For any assigned $p$ the continuous measure at $`m'_p`$ is exactly the one used at $n_p$. Indeed the partition into occupied cells and the centers themselves are unchanged, and the [periodized formula (3)](grid-transfer-for-the-continuous-covariance.md#the-spectral-density-on-the-line) depends only on the roots grouped in those cells with angles lifted near their centers. In particular all measures in (4) are fixed before choosing the multiples.

Write $`\widehat\mu(k)=\int e^{\mathrm i k y}\,d\mu(y)`$. For every integer $w$ and $r=u n_j$ as in (4),

~~~math
     \frac1N\sum_{|D|\le N}|\widehat\mu(w+Dr)|^2
       \ll \mu(\mathbb T)\sup_t\mu\{y:d(ry-t)\le 1/N\}=o(1).          \tag{5}
~~~

To see uniformity in $w$, majorize the sum by twice the sum with Fejér weights $`(1-|D|/(2N))_+`$. After integration against $\mu\otimes\mu$ the kernel is the Fejér kernel at $r(y-y')$ times the phase $e^{\mathrm i w(y-y')}$. Take absolute values and use the kernel bound $CN/(1+N^2d(r(y-y'))^2)$. Summing over shells of width $1/N$ gives (5).

Now fix $\ell$ as in (2) and a missing $j$ with $\ell_j\ne0$. Condition on every multiplier except $D_j$. Formula (5) applies with $u=|\ell_j|$ and $`w=\sum_{i\ne j}\ell_i m'_i`$, so the mean squared Fourier coefficient tends to zero. For each fixed nonzero $\ell$ the probability of $k=0$ is also $O(1/N)$ by conditioning on any one index in its support. Sum the squared coefficients and the indicators of zero combinations for $`0<\|\ell\|_\infty\le T`$, over all applicable parts and choices of assigned grids. For each fixed $T$ the expectation tends to zero. Take $T\to\infty$ slowly and choose a realization with sum tending to zero. This proves (2).
