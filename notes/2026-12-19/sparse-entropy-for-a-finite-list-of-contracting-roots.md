# Sparse entropy for a finite list of contracting roots

A common double root imposes two conditions on a signed relation. Both contribute to the entropy lower bound.

## Statement

Let $S$ be a finite multiset in $0<|z|<1$, invariant under conjugation with multiplicity. Write

~~~math
      H=\sum_{z\in S}-\ln|z|,\qquad
      Q_S(T)=\prod_{z\in S}(T-z).
~~~

Write $[W]_S$ for the remainder of a real polynomial $W$ modulo $Q_S$. At a root of multiplicity $r$ the reading records the values of $W,W',\ldots,W^{(r-1)}$.

**Theorem.** Along every sequence $0<H\to0$, for independent Bernoulli or Poisson digits of mean $\lambda H$ with fixed $\lambda>0$, uniformly in all $n\ge1$,

~~~math
  \boxed{\displaystyle
     \mathsf H\left(\left[\sum_{i=0}^{n-1} B_i T^i\right]_S\right)
                              \ge (1-o(1))nH.}                       \tag{1}
~~~

Logarithms and entropies use nats. This holds also if $\lambda$ varies in a compact subinterval of $(0,\infty)$. When the mean $p>0$ satisfies $p/H\to0$,

~~~math
    \inf_{n\ge1}
      \frac{\mathsf H([\sum_{i\lt n}B_i T^i]_S)}{np}
                            \longrightarrow\infty.                   \tag{2}
~~~

One may instead take any list outside the closed disk, counting $\ln|z|$ and reversing the word. Inversion of a nonzero root preserves multiplicity in the reversed polynomial.

## The independent auxiliary sum

For any fixed $\epsilon>0$ sufficiently small, from any sequence as above one can extract a subsequence and fix an integer $K$ such that for **every** fixed $\theta>0$ there exist independent steps $Y_j$ whose sum $Y$ satisfies

~~~math
        \mathsf H(Y)\ge(1-C\sqrt\epsilon)wH,\qquad
        \sum_j\Pr(Y_j\ne0)\le\theta wH .                              \tag{3}
~~~

This holds at every sufficiently late multiset and every sufficiently large $w$ there. A step is the reading of a sum of at most $K$ signed monomials of degrees below $w$, allowing repetitions. Here $C$ is absolute. We verify the changes to the [auxiliary sum construction](sparse-poisson-digits-carry-the-full-entropy.md#an-auxiliary-sum-with-few-independent-steps) because entropy could decrease if distinct evaluations were simply merged.

### Discrete projection and grid selection

For a submultiset, replace the sequences $`(z^k)_{k\ge0}`$ by these sequences together with their derivatives in $z$ up to one less than the selected multiplicity, taking real and imaginary parts. The orthogonal complement after complexification consists of the Hardy functions with those zeros and multiplicities. Equivalently it is $B H^2$ for the finite Blaschke product with the same multiset of zeros. Indeed one can divide by each Blaschke factor successively, preserving the boundary norm. Thus all the [discrete projection identities](avoiding-resonances-on-the-remaining-conjugates.md#the-spectral-measure-of-the-discrete-projection) hold, including the formula $1-B(0)B$ for the projection of the first coordinate when $B(0)>0$.

The [large fourth moment lemma](a-grid-piece-from-a-large-fourth-moment.md#statement) extends with the same exponents. At a **fixed** multiset perturb the log radii slightly, keeping conjugation, until the points are distinct. The normalized fourth moment converges because the Blaschke products converge uniformly on the circle and hence the projection columns converge in $\ell^2$. Apply the lemma with half the threshold. The resulting denominators are bounded at the fixed multiset, since a nonempty selected cell has mass at least half the smallest original value of $-\ln|z|$. Pass to a constant denominator and selected sublist and take the limit. The selected angles stay away from ties.

Consequently the [selection of grids and a remainder](the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#selecting-the-two-sets-of-roots) applies to labelled copies of the roots. A union or a difference of labelled sublists counts each label once. Conjugation interchanges matching labels at conjugate points. The remainder has projection column of fourth sum $o(H^3)$, and the discarded mass before separation is at most $2\epsilon H+o(H)$.

### Continuous grid coordinates

For each occupied cell at spacing $m$, write $z=e^{2\pi i b/m}e^{-\xi_z/m}$ in the [grid coordinates](the-critical-pressure-from-a-moving-gaussian-covariance.md#coordinates-at-the-grid-spacing). Replace the diagonal block for $r$ copies of one root by $D_z=\xi_z I+N_r$, with ones on the first subdiagonal of $N_r$ and zeros elsewhere. Use the first basis vector of each block as input. With the direct sum $D$ and the resulting column $u$ put

~~~math
    G=\int_0^\infty e^{-tD}u u^*e^{-tD^*}\,dt,\qquad
    A=G^{-1/2}DG^{1/2},\qquad v=G^{-1/2}u.
~~~

The functions $t^j e^{-\xi_z t}$, $0\le j<r$, are linearly independent over all blocks by the distinct poles and their orders after Laplace transformation. Thus $G$ is positive definite. Differentiation gives $`A+A^*=vv^*`$ and $`\|v\|^2=2\Re\mathop{\mathrm{tr}}D`$. In a unitary triangularization the strictly upper entries of $A$ equal those of $`vv^*`$ in that basis, so the same grid norm bound follows. The contribution of each power $T^k$ is still determined by its reading, since the entries before normalization are constant multiples of $k^j z^k$. These are the values of the iterated operator $`T\,d/dT`$ on that power.

The [transfer between two grids](grid-transfer-for-the-continuous-covariance.md#statement) remains valid. For a fixed first grid perturb each repeated $\xi_z$ to distinct points $\xi_z+j s$ for $0\le j<r$ and real $s\downarrow0$. In each cluster apply the invertible change from values to successive divided differences. The resulting functions are

~~~math
         e^{-t\xi_z}\frac{(e^{-st}-1)^j}{s^j j!}
               \longrightarrow e^{-t\xi_z}(-t)^j/j! .
~~~

Convergence holds also in $L^2$ by exponential domination. Their initial columns converge to $u$, and the generators in these coordinates have diagonal $\xi_z+j s$ and subdiagonal one, by differentiation. The normalized matrices and columns therefore converge to $A,v$. An invertible change before Gram normalization changes the normalized realization only by a unitary map, since $`(C G C^*)^{-1/2}C G^{1/2}`$ is unitary.

In particular the moments of the cell spectral measures converge, hence the measures converge weakly. The uniform density bound at fixed positive mass passes to the limit, so the finite arc boundaries for any second denominator have measure zero. Take a constant selected sublist along a subsequence in the transfer estimate at that denominator. This proves the same estimate with multiplicities. The perturbations have been used only for geometric estimates.

### Choosing the labels without a pressure assumption

In the [grid separation proof](separating-finitely-many-grids-with-integer-polynomials.md#increasing-the-set-of-memberships), the character mean is used to choose bounded multipliers $1\le u\le U$ in factors $1-T^{u m_j}$. The spectral tests and operator bounds hold for every such choice. Here take $U=1$ and $u=1$ throughout, omitting the character requirement. The membership procedure still applies with the transfer just proved. For the [remaining roots](avoiding-resonances-on-the-remaining-conjugates.md#choosing-the-differences) the mean condition only restricts the available differences. Take all differences available, so their fraction is one. The exceptional arc estimate counts the Blaschke factors with multiplicity, and the averaging estimate (6) there supplies the required differences.

Thus (3) and (4) of the [joint construction](the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#labels-for-the-walk) give the bounded integer labels and operators with the same tolerances. Their coefficient one-norm bound $K$ is fixed before choosing the coin rate or the rounding interval. Use the deterministic schedule with fixed positive outer signs. Equality modulo $Q_S$ determines every component of the transformed sum and the discrete projection of every polynomial remainder used in the information estimates. Division by powers of $T$ is valid since $Q_S(0)\ne0$. Hence the [two information bounds (10) and (14)](the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#one-observation-and-two-information-sums) hold for this exact observation. Taking the width limit first and choosing the two schedule parameters as in the [independent step estimate](sparse-poisson-digits-carry-the-full-entropy.md#an-auxiliary-sum-with-few-independent-steps) proves (3).


## Removing the entropy upper bound

At fixed $S$ let $h(t)$ be the entropy rate per position with Poisson digits of mean $t$, and $u(t)$ that of the difference of two independent such sums. Both are infima over widths by concatenation. They are nondecreasing in $t$ by independent addition and $u(t)\le2h(t)$. The laws at finite widths are discrete with finite entropy, even for transcendental nodes.

It suffices to consider subsequences where $h(\lambda H)/H$ is bounded, say by $B$. For any fixed $0<c\le\lambda$, use the [translation cost inequalities (5)–(7)](sparse-poisson-digits-carry-the-full-entropy.md#the-cost-of-translating-poisson-noise) with $t=cH$ and $w=\lfloor(1-\epsilon)n\rfloor$. They only require the additive group and injective multiplication by $T$. Average over the $n-w+1$ locations of (3) as in that proof. For one signed monomial, the upper bound on mean divergence after splitting the noise into $K$ copies is

~~~math
        \frac{K\,\mathsf H(W_{t/K})}{(n-w+1)t},
~~~

where $W$ denotes the difference noise on the full width. Its upper limit in width is at most $2KB/(\epsilon c)$ by the rate bounds above. Summing over at most $K$ terms per nonzero step gives

~~~math
        \frac{u(cH)}H\ge (1-\epsilon)
           \left(1-C\sqrt\epsilon-\frac{2K^2B\theta}{\epsilon c}\right).
~~~

Take the lower limit on the extracted subsequence, send $\theta$ to zero and then $\epsilon$ to zero. Starting with a subsequence attaining the lower limit gives $\liminf u(cH)/H\ge1$ for every such $c$.

For independent copies $X,Y,Z$ of a positive sum, $(X+Z,Y+Z)$ determines $X-Y$ and conditionally has entropy at least that of $Z$. Thus $2h(2t)\ge u(t)+h(t)$. Iteration at $t=\lambda H/2,\lambda H/4,\ldots$ gives $\liminf h(\lambda H)/H\ge1-2^{-j}$ for each fixed number $j$ of iterations. This proves (1) for Poisson digits. Monotonicity gives uniformity over the stated compact intervals.

If $p/H\to0$, add $\lceil cH/p\rceil$ independent Poisson readings for any fixed $c>0$. The result has entropy at least $(1-o(1))nH$ by (1), so the lower limit in (2) is at least $1/c$. Let $c\downarrow0$. The [Poisson to Bernoulli coupling](sparse-poisson-digits-carry-the-full-entropy.md#transferring-the-entropy-to-ordinary-digits) costs $O(np^2\ln(1/p))=o(np)$ at every width. This proves both assertions for Bernoulli digits as well.
