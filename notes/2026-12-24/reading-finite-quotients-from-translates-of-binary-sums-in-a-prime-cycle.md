# Reading finite quotients from translates of binary sums in a prime cycle

## One prescribed lag

At an odd prime $p$ put $`n=\lceil\log_2p\rceil`$ and take $`x\in\mathbb F_p^\times`$ of order at least $n$. Write

~~~math
   A_J=\sum_{i\in J}\{0,x^i\},\qquad
   B_q=A_{\{0\le i\lt n:q\mid i\}},\qquad
   m=\lfloor n/2\rfloor,\qquad
   J_n=[\lfloor n/8\rfloor,\lfloor 3n/8\rfloor)\cap\mathbb Z .
~~~

**Criterion.** Uniform exponential growth of $`|A_{[0,n)}|`$ is equivalent to the existence of one fixed integer $q\ge2$ such that, on a density-one set of primes, every sufficiently large eligible input satisfies

~~~math
        \boxed{\displaystyle
                (x^m-1) A_{J_n}\not\subseteq B_q-B_q .}              \tag{*}
~~~

It suffices to test $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$. The left side uses the **same bits** twice, on two intervals separated by the prescribed shift $m$. The right side permits independent choices at each multiple of $q$. The [proof at the end](#why-one-prescribed-lag-suffices) uses a simultaneous inclusion for bounded gaps of lags. Establishing (*) remains open.

## A probability at a single stride

Choose two independent fair binary words on the middle $\lfloor n/2\rfloor$ consecutive positions of $[0,n)$ and write $U,V$ for their sums. Define

~~~math
        D_q(p,x)=\Pr\{(U+B_q)\cap(V+B_q)\ne\varnothing\}.
~~~

The following are equivalent.

1. For some absolute $c>0$ every eligible input at every sufficiently large prime has $`\ln|A_{[0,n)}|\ge cn`$.
2. For some fixed $q\ge2$, on a density-one set of primes,
   $`\sup_x D_q(p,x)\to0`$. It suffices to take $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$.

Under the first condition the probability even decays exponentially for all sufficiently large fixed strides. Indeed the middle word has log support at least $cn/2-O(1)$ by concatenation and translation of the positions. By the [support and largest atom estimate (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), conditioning on $V$ gives

~~~math
    D_q(p,x)\le |B_q-B_q|\max_y\Pr(U=y)
            \le 3^{\lceil n/q\rceil}\exp(-cn/192+O(1)).
~~~

Conversely, if uniform growth fails, for **every** fixed $Q$ there are fixed positive integers $`k_1,\ldots,k_Q`$ and a constant $\kappa>0$ such that on a positive proportion of the primes in every sufficiently large dyadic interval, a single multiplier in the restricted range satisfies

~~~math
      \boxed{\displaystyle
          D_q(p,x)=1/k_q+O(e^{-\kappa n})\qquad (1\le q\le Q).}       \tag{1}
~~~

Moreover $`k_q\mid k_t`$ for $q\mid t$. The integers need not be bounded independently of the chosen algebraic input. Establishing the vanishing in condition 2 remains open.

## The quotient and the law on a smaller block

Fix a nontorsion algebraic unit $\alpha$ of degree $d$ and log Mahler measure $H>0$. Fix $q$ with $qH$ sufficiently small and $\mathbb Q(\alpha^q)=\mathbb Q(\alpha)$. Work first at $\alpha$ in place of $x$. Put

~~~math
   O=\mathbb Z[\alpha],\quad \beta=\alpha^q,\quad O_q=\mathbb Z[\beta],
   \quad J_a=\{0\le i\lt n:i\equiv a\bmod q\},\quad L_a=\alpha^a O_q .
~~~

For any nonempty $`F\subseteq\{0,\ldots,q-1\}`$ put

~~~math
      B_F=\sum_{a\in F} A_{J_a},\qquad
      L_F=\sum_{a\in F} L_a,\qquad k_F=[O:L_F].
~~~

In this notation $`B_q`$ above is $`B_{\{0\}}`$ at stride $q$. Each $`L_a`$ has full rank and $`\beta L_a=L_a`$.

The assertions below also work after coloring, as follows. Fix any integer $1\le r\le(qH)^{-1/200}$. For all sufficiently large $n$ there is one partition of each $`J_a`$ into $r$ colors, with sets $`J_{a,c}`$, such that

~~~math
       \ln|A_{J_{a,c}}|=\ln|A_{J_a}|-d\ln r+O(d(qH)^{1/40}).          \tag{2}
~~~

Use $B$ for $`B_F`$ or for $`\sum_{a\in F} A_{J_{a,c_a}}`$ with **any** choice of one color in each row. The choices of $F$ and colors come after the partitions.

Take $M$ to be the sums on a middle block of $\lfloor\sqrt n\rfloor$ positions. For all large $n$, the test

~~~math
   u\sim v \quad\Longleftrightarrow\quad (u+B)\cap(v+B)\ne\varnothing
                    \qquad(u,v\in M)                                 \tag{3}
~~~

is an equivalence relation. Its classes are exactly the cosets of $`L_F`$ met by $M$, and all $`k_F`$ classes occur. All translates in each class have a common point. The class containing zero is the identity, and the test

~~~math
                   u+v-w\in B-B                                     \tag{4}
~~~

recovers the addition table $[u]+[v]=[w]$ of $`O/L_F`$. For example the number of classes killed by any integer $h$ can now be read in the finite cycle without computing a defining polynomial.

These tests apply to any fixed finite collection of strides as above. The same set $M$ represents every class even modulo the intersection of all their lattices. Simultaneous tests give that quotient, with the natural maps to the individual ones. In particular the maps $`O/O_t\to O/O_q`$ for $q\mid t$ are recovered on the same words.

## A neighborhood in the binary readings of a color

Use real embedding coordinates of the field, with one plane per complex pair. Let $`T_n`$ apply the embeddings and then scale the component of $z=\sigma(\alpha)$ by

~~~math
     1\quad(|z|<1),\qquad z^{1-n}\quad(|z|>1),\qquad
                 1/n\quad(|z|=1).
~~~

Write $`Z_J=\sum_{i\in J}[-\alpha^i/2,\alpha^i/2]`$ for the real zonotope. The sets $`T_n Z_{J_a}`$ are bounded and contain a fixed ball around zero for all sufficiently large $n$. The constants here and all starting lengths may depend on the fixed unit and stride.

Boundedness follows by geometric summation. For the ball, suppose unit functionals give support values tending to zero and pass to a limiting unit functional. The first $d$ columns of the row force its contracting part to vanish by Vandermonde independence for the distinct conjugates of $\beta$. The last $d$ columns, read backwards along a subsequence with fixed terminal residue, force the expanding part to vanish in the same way. The total absolute contribution of those two parts tends to zero by boundedness. On the neutral part the mean absolute value of a fixed linear combination of the powers of the distinct unit-modulus conjugates of $\beta$ must then tend to zero. Its mean square also tends to zero by boundedness, contradicting geometric summation of the cross terms unless every coefficient vanishes.

Apply the [sharp partition construction (7)–(10)](the-sharp-cost-of-partitioning-the-powers-of-a-unit.md#extending-the-colors-and-keeping-volume) to each row at the unit $\beta$, whose log measure is $qH$. Multiplication by $\alpha^a$ identifies its power lattice with $`L_a`$. For each color $`J=J_{a,c}`$ the construction gives an exterior part $E\subseteq J$ with

~~~math
 \begin{aligned}
   \ln \mathop{\mathrm{vol}} Z_E
       &=\ln\mathop{\mathrm{vol}} Z_{J_a}-d\ln r+O(d(qH)^{1/40}),
    \\ L_a\cap(\mu_J+\tfrac12 Z_E)&\subseteq A_J,
                  \qquad \mu_J=\tfrac12\sum_{i\in J}\alpha^i .
 \end{aligned}                                                       \tag{5}
~~~

Here $1/2$ is below the allowed factor in that construction. The one-color case follows from its digit enlargement proof at one copy. The count lower bound in (2) follows from (7) and (10) there. We give the matching upper bound.

Indeed $J\setminus E$ lies in a block of fixed length in the middle half, so $`T_n Z_{J\setminus E}`$ has diameter $o(1)$. The body $`T_n Z_E`$ lies in a fixed ball and has volume bounded below by (5) and the full-row ball bound. Thus it contains a fixed ball around zero, by bounding volume by the width in any direction times a fixed projection bound. The lattice $`T_n L_a`$ has a fundamental cell around zero of diameter $o(1)$, using the basis $\alpha^a\beta^{j+i}$ for $`0\le i<d`$ and $j=\lfloor n/(2q)\rfloor$. Consequently the cells at all points in $`T_n A_J`$ are contained in a translate of $`(1+o(1))T_n Z_E`$. This gives the upper bound in (2) by (5) and the full-row count comparison (3) and its proof in the sharp partition theorem.

In particular, rounding $`T_n\mu_J`$ to that lattice in (5) gives $`y_J\in A_J`$ and a constant $\rho>0$ such that

~~~math
            \{y_J+g:g\in L_a,\ \|T_n g\|\le \rho\}\subseteq A_J .     \tag{6}
~~~

One may take the same $\rho$ for the finitely many choices. The inclusion also holds for the whole row since it contains a color.

There is a larger range if the error in (2) is replaced by $O(d(rqH)^{1/6})$. For $2\le r\le c/(qH)$ with a sufficiently small absolute $c$, use the [partition up to the reciprocal log measure](partitioning-the-powers-up-to-the-reciprocal-log-measure.md#one-partition-for-all-digit-choices) on each row. Its (1) gives this count directly. Its (8) gives a positive normalized volume lower bound for each retained exterior, and its (11) at a single active color gives the second inclusion of (5) with the center taken on that color before redistribution. The same ball and lattice argument gives (6) on these original sites and hence on the final color. All quotient tests use only (6).

## Adding rows and reading the quotient

Fix an anchor $`a_0\in F`$. Choose fixed representatives of $`L_F/L_{a_0}`$ expressed as sums of elements of the other $`L_a`$. For $`g\in L_F`$, use the representative of $\beta^{-j}g$ with $j=\lfloor n/(2q)\rfloor$ and multiply each summand by $\beta^j$. These summands have $`T_n`$-norm $o(1)$ uniformly, since their unshifted values range over finite sets. Subtracting them from $g$ leaves an element of $`L_{a_0}`$. Summing (6) therefore gives $`y_B\in B`$ with

~~~math
            y_B+\{g\in L_F:\|T_ng\|\le \rho/2\}\subseteq B
                                      \subseteq L_F .                \tag{7}
~~~

All $`T_n`$-images of $M$ have norm $o(1)$ by the middle location and the sublinear length. Thus (7) proves (3)–(4) in both directions. In a class represented by $v$, the point $`v+y_B`$ belongs to every $u+B$ from that class, by using $g=v-u$. In fact any middle block of length tending to infinity and $o(n)$ works.

For surjectivity even onto a simultaneous quotient, take a positive integer $N$ such that $NO$ lies in every lattice in the finite collection. The powers of $\alpha$ modulo $NO$ repeat periodically since $\alpha$ is a unit. Every sufficiently long block thus contains at least $N$ copies modulo $NO$ of each power-basis element. Their binary sums cover $O/NO$, proving the assertion. This also explains why no ideal property of $`L_F`$ in $O$ is required.

## The middle half and the probability

Let $U,V$ now be the independent readings of the middle **half**. The components of $`T_n(U-V)`$ off the unit circle are exponentially small deterministically. In each real coordinate on the unit circle the difference is a sum of independent centered variables bounded by $1/n$ in absolute value. By Hoeffding's inequality, outside an event of probability $O(e^{-\kappa n})$ one has $`\|T_n(U-V)\|\le \rho/2`$, for some $\kappa>0$. Thus (7) gives

~~~math
      \Pr\{U-V\in B-B\}
        =\Pr\{U-V\in L_F\}+O(e^{-\kappa n})
        =1/k_F+O(e^{-\kappa n}).                                   \tag{8}
~~~

For the last equality, fix a length sufficient for the surjectivity just proved. Each consecutive block of this length has a distribution modulo $NO$ with a fixed positive fraction of uniform measure as a summand, since every residue is hit by at least one word. Convolution of linearly many independent blocks leaves exponentially small total variation distance from uniform, decreasing $\kappa$ if necessary. The same argument gives the reciprocal of the index of the intersection for the event that **all** the prescribed difference tests hold. No independence between tests is used.

There is also a bounded covering statement with no exceptional words. The $`T_n`$-images of every middle-half reading lie in a fixed ball. Partition that ball into boundedly many sets of diameter at most $\rho/2$, and partition the readings further by coset modulo $`L_F`$. By (7), within each resulting part the translates $u+B$ all share a point. Thus a bounded number of points meets the entire family, independently of $n$.

## Returning to prime cycles

Assume uniform growth fails and fix $Q$. By the [small-measure implication](../2026-12-19/the-full-small-measure-constant-for-binary-sums-at-every-prime.md) and [removal of torsion quotients](../2026-12-18/the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#simultaneous-sharpness) choose $\alpha$ with arbitrarily small positive $H$ and degree preserved at every power. Take $QH$ sufficiently small for all preceding arguments. The [order estimate for a fixed source](../2026-12-15/ordinary-subset-sum-growth-through-orders-above-the-square-root.md#a-fixed-power-gain-for-each-algebraic-source) gives a square reduction $x$ of order above $\sqrt p$ on a positive proportion of every sufficiently large dyadic interval of primes.

Every equality used in (2)–(4) and (8) is preserved in both directions at this reduction. A nonzero discrepancy has absolute norm at most $`(5n)^d e^{nH}<p`$ for all sufficiently large bit lengths, while its reduction to zero would force divisibility by $p$. The common points above are themselves sums of two readings, so the covering statement transfers too. Taking $`F=\{0\}`$ in (8) proves (1) with $`k_q=[O:O_q]`$. Divisibility follows from $`O_t\subseteq O_q`$ for $q\mid t$.

Thus the finite tests recover the actual quotient groups, even from separate near-optimal colors of each row. The [index gain for row counts](the-index-gain-from-several-rows-of-a-sparse-progression.md#the-row-counts-and-the-suborders) concerns a varying lift at its original width. Here the source is fixed before the width tends to infinity, allowing the exact tests and exponential error in (8).

## One fixed integer sends almost all differences into every stride

One can replace decay to zero by a fixed threshold. Uniform growth is equivalent to the following statement.

There exist an integer $q\ge2$ and a set $\mathcal P$ of primes of relative density one such that **for every fixed positive integer $N$** there is a bound $`p_0(N)`$ for which

~~~math
          \Pr\{N(U-V)\in B_q-B_q\}\le\tfrac12                       \tag{9}
~~~

for every $p\in\mathcal P$ above that bound and every eligible $x$. As before one may restrict the orders to $(\sqrt p,(p-1)/2]$. The prime set is common to all $N$.

Indeed multiplication by a fixed $N$ is invertible modulo every sufficiently large prime. Under growth the largest atom argument at the start applies verbatim to $NU$ after conditioning on $V$, and gives exponential decay on all primes for a sufficiently large fixed $q$.

For the converse, under failure of growth fix any $Q\ge2$, take the same fixed source as in (1) and choose a single positive integer $N$ with $`NO\subseteq\bigcap_{q\le Q}O_q`$, for example the least common multiple of their indices. For each selected reduction the same $x$ satisfies

~~~math
        \Pr\{N(U-V)\in B_q-B_q\ \text{for every }1\le q\le Q\}
                        \ge 1-O(e^{-\kappa' n})                      \tag{10}
~~~

for some $\kappa'>0$ independent of the prime. At the unit all congruences now hold identically. Apply the concentration estimate before (8) with threshold $`\min_q\rho_q/(2N)`$ for the unscaled difference, using the radii in (7) at the individual strides. Then (7) supplies the desired representations, which survive reduction. The positive proportion of selected primes in each large dyadic interval precludes (9) even if the density-one set is allowed to depend on $N$.

There is also a version with a **single translate of the sums**. Under failure one may choose $N$ and the source so that, on the same type of positive proportion of primes, there exists one $`y\in\mathbb F_p`$ with

~~~math
               \Pr\{y+NU\in\bigcap_{q\le Q} B_q\}
                               \ge 1-O(e^{-\kappa' n}).               \tag{11}
~~~

Take the stride $t=\mathop{\mathrm{lcm}}(1,\ldots,Q)$, choosing the unit in advance with $tH$ sufficiently small, and take $`NO\subseteq O_t`$. The proof of (10) applies at stride $t$ and in fact gives $`y_{B_t}+N(U-V)\in B_t`$ by (7). Average over $V$ and fix one value $v$ achieving at least this probability. Use $`y=y_{B_t}-Nv`$ and $`B_t\subseteq B_q`$ for every $q\le Q$. In the other direction the largest atom bound under growth applies uniformly in $y$, with $`|B_q|`$ in place of $`|B_q-B_q|`$.

## Exact inclusion with a difference of two powers

There is a deterministic version with a fixed lag in place of the integer $N$. In fact many lags work with **the same center**.

Suppose uniform growth fails. For every fixed $Q\ge2$ there are a fixed integer $K\ge1$ and a set $\mathcal D$ of positive integers with bounded gaps such that the following holds on a positive proportion of the primes in each sufficiently large dyadic interval. There exist a single $x$ in the restricted order range and a single $`y\in\mathbb F_p`$ with

~~~math
       \boxed{\displaystyle
        y+(x^m-1)A_{[K,n-K-m)}
                \subseteq\bigcap_{q\le Q}B_q
             \quad (m\in\mathcal D,\ m\le n-2K).}                    \tag{12}
~~~

We can require all lags in $\mathcal D$ to be multiples of $\mathop{\mathrm{lcm}}(1,\ldots,Q)$. For any fixed one of these lags the input omits just a constant number of sites. This specializes the [general affine scale at fixed extra length](../2026-12-23/exact-affine-embeddings-into-every-stride-with-fixed-extra-length.md#independent-targets-at-several-powers) to the difference of two powers with coefficients $1,-1$.

Use $t,\alpha,N$ as in the proof of (11). Work at the unit and apply (7) to the row of multiples of $t$, with center $`y_{B_t}`$ and radius $\rho/2$. Choose a positive multiple $\ell$ of $t$ with $\alpha^\ell=1$ modulo $NO$, possible by finiteness and invertibility. For a fixed small $\epsilon>0$ take

~~~math
       \mathcal D=\{m\in\ell\mathbb Z_{>0}:
            |z^m-1|<\epsilon\ \text{for every neutral conjugate }z\}.
~~~

This has bounded gaps. Indeed in the product of circles take the compact closure of the integer powers of the tuple $`(z^\ell)_z`$. Finitely many translates of the indicated open neighborhood of the identity by powers of that tuple cover the closure, by density and compactness. Subtracting one of their finitely many exponents from any sufficiently large integer produces a positive return time. With no neutral conjugates all positive multiples of $\ell$ work.

For any $`u\in A_{[K,n-K-m)}`$, the element $g=(\alpha^m-1)u$ belongs to $`NO\subseteq O_t`$. The two words contributing to $g$ are both supported inside $[K,n-K)$. In a contracting coordinate of $`T_n g`$ the absolute value is at most $`2|z|^K/(1-|z|)`$, and in an expanding one it is at most $`2|z|^{-K}/(1-|z|^{-1})`$. In each neutral coordinate it is at most $\epsilon$, by retaining the factor $z^m-1$ and using the normalization $1/n$. Choose $\epsilon$ small and $K$ large, depending only on the fixed data, so these bounds imply $`\|T_n g\|\le\rho/2`$. Equation (7) places $`y_{B_t}+g`$ in $`B_t`$ for every such word and lag. Reducing gives (12).

Consequently uniform growth is equivalent to the existence of one fixed $q\ge2$ such that, on a density-one set of primes, every sufficiently large eligible input satisfies

~~~math
       y+(x^m-1) A_{[b,n-b-m)}\not\subseteq B_q
        \qquad (y\in\mathbb F_p,\ 1\le m\le n/2),\qquad
                  b=\lfloor\sqrt n\rfloor.                          \tag{13}
~~~

The restricted order range still suffices. In fact under growth the interval on the left always has length at least $n/3$ for large $n$. Four translates of it cover the positions, so its log count is at least $cn/4$. The scalar is nonzero by the order condition. Choose $q>4\ln2/c$ and use $`|B_q|\le2^{\lceil n/q\rceil}`$. Under failure take $Q=q$ and any fixed lag from (12), using $b\ge K$ eventually. Even checking (13) only for $m$ in a prescribed interval of consecutive positive lags of length tending to infinity inside $[1,n/2]$ suffices, since $\mathcal D$ has bounded gaps.

## Why one prescribed lag suffices

Under uniform growth, five translates of $`J_n`$ cover $[0,n)$ for large $n$. Hence $`\ln|A_{J_n}|\ge cn/5`$, and the scalar $x^m-1$ is nonzero by the order hypothesis. Take $q>5\ln3/c$ and use $`|B_q-B_q|\le 3^{\lceil n/q\rceil}`$ to prove (*).

Conversely, under failure of growth fix any proposed $q$ and use (12) at $Q=q$. Take the unbounded sequence of bit lengths $n=2m$ with $m\in\mathcal D$. Now the prescribed lag is exactly $m$, and $`J_n\subseteq[K,n-K-m)`$ for all large $n$ in the sequence. By the empty word $`y\in B_q`$. Subtracting $y$ in (12) gives

~~~math
                      (x^m-1) A_{J_n}\subseteq B_q-B_q
~~~

on a fixed positive proportion of the primes in each of these dyadic intervals, at multipliers in the restricted order range. This contradicts density one even if the sequence of bit lengths is sparse. Indeed a density-zero set of primes occupies a vanishing fraction of the primes in $[2^{n-1},2^n)$ by the prime number theorem.
