# Reading the first bit of a geometric subset sum

Take independent fair bits $`b_0,\ldots,b_{n-1}`$. Given their sum $`\sum_{j<n} b_j x^j`$ and the multiplier $`x`$, let $`A_n(x)`$ be the largest probability of guessing $`b_0`$ correctly. Set $`n=\lfloor(\log p)/10\rfloor`$, with natural logarithms. Lehmer's conjecture is equivalent to the following assertion.

**There is a fixed $`\eta>0`$ such that, on a density-one set of primes, every $`x\in\mathbb F_p^\times`$ of order at least $`(\log_2 p)^2`$ has $`A_n(x)\ge1/2+\eta`$.**

The statistic uses one ordinary subset sum in the additive cyclic group. For each $`t\in\mathbb F_p`$ write $`h_t`$ for the number of words on positions $`1,\ldots,n-1`$ whose sum is $`t`$. Counting the better guess at each residue gives
```math
 A_n(x)=\frac{1}{2^n}\sum_t\max(h_t,h_{t-1})
       =\frac12+\frac1{2^{n+1}}\sum_t |h_t-h_{t-1}|.                       \tag{1}
```
Pairs of words with opposite first bits and the same sum can be matched independently at each residue. The largest fraction of all words which can be matched is $`2(1-A_n(x))`$. Equivalently, for each positive integer $`k`$ count the runs of consecutive residues with $`h_t\ge k`$, giving full or empty levels a count of zero. The sum of these counts over $`k`$ equals half the variation in (1), since every proper run has two ends.

For a nontorsion algebraic unit $`\alpha`$, apply the same guessing rule to equality of algebraic numbers. The limit $`A_\infty(\alpha)=\lim_n A_n(\alpha)`$ exists. If $`H=\log M(\alpha)>0`$, then in every degree
```math
 A_\infty(\alpha)\ge\frac12+\frac{1-e^{-2H}}2,\qquad
 A_\infty(\alpha)=\frac12+\sqrt{\frac H\pi}+O(H^{3/2})\quad(H\downarrow0). \tag{2}
```
The error constant is absolute. The word-length limit is taken for each unit separately. The expansion gives a quantitative implication if units of arbitrarily small positive $`H`$ exist.

## The first sign and its linear predictor

Replace the bits by independent fair signs $`\epsilon_j=2b_j-1`$. This is an invertible affine change of the observed sum. Write $`S_n=\sum_{j<n}\epsilon_j\alpha^j`$, $`F_n`$ for its Shannon entropy in nats, and $`m_n=\mathbb E(\epsilon_0\mid S_n)`$. Then $`A_n=(1+\mathbb E|m_n|)/2`$ and $`I_n=F_n-F_{n-1}`$ is the mutual information of the first sign and the sum. Indeed the tail conditional on the first sign is a translate of $`\alpha S_{n-1}`$ in law. Adding the next independent sign makes both the optimal accuracy and the mutual information decrease weakly. Thus $`I_n\to g=\lim_n F_n/n`$. The elementary algebraic-lattice support estimate gives $`g\le H`$. In the Minkowski embedding the number of possible points is at most $`C_\alpha(n+1)^{O_\alpha(1)}e^{nH}`$ by the product of the embedding bounds for the word. [Breuillard–Varjú, Theorem 5 and its support upper bound](https://arxiv.org/pdf/1510.04043#page=3).

Represent multiplication by $`\alpha`$ on its strictly contracting conjugates by a real matrix $`B`$, with one real plane for each complex pair. The vector $`v`$ representing 1 is cyclic by the Vandermonde determinant. The absolute determinant is $`e^{-H}`$ since $`\alpha`$ is a unit. Let $`G=\sum_{j\ge0} B^j vv^{\mathsf T}(B^j)^{\mathsf T}`$. Stability and cyclicity make $`G`$ finite and positive definite. Put $`u_j=G^{-1/2}B^jv`$ and $`D=G^{-1/2}BG^{1/2}`$. Since $`G-BGB^{\mathsf T}=vv^{\mathsf T}`$, we have
```math
 \sum_{j\ge0}u_ju_j^{\mathsf T}=I,\qquad DD^{\mathsf T}=I-u_0u_0^{\mathsf T},
 \qquad d^2:=\|u_0\|^2=1-e^{-2H},\qquad \|u_j\|\le d.
```
The last two statements follow by taking determinants and using $`\|D\|\le1`$. [Stable companion and Gramian identities](binary-entropy-at-small-mahler-measure.md#stable-companion-and-entropy).

Put $`c_j=u_0^{\mathsf T}u_j`$ and $`L_n=\sum_{j<n} c_j\epsilon_j`$. This is a real linear functional of the contracting conjugates of $`S_n`$, hence determined by the observed value. We have
```math
 c_0=d^2,\qquad \max_j|c_j|\le d^2,\qquad
 \sum_{j\ge0}c_j^2=d^2,\qquad \mathbb E[m_nL_n]=\mathbb E[\epsilon_0 L_n]=d^2.
```
Cauchy–Schwarz and $`|m_n|\le1`$ give $`\mathbb E|m_n|\ge\mathbb E m_n^2\ge d^2`$, proving the first bound in (2).

For the sharper estimate write $`e_n=\mathbb E(m_n-L_n)^2`$. The divergence of a sign of conditional mean $`t`$ from the fair sign is at least $`t^2/2+t^4/12`$ by its Taylor expansion, also at the endpoints by continuity. Averaging gives $`2I_n\ge\mathbb E(m_n^2+m_n^4/6)`$. The convex tangent inequality for $`t^4`$ gives
```math
 \mathbb E m_n^4\ge \mathbb E L_n^4-4(\mathbb E L_n^6)^{1/2}\sqrt{e_n}.
```
The sixth moment of a Rademacher sum is at most 15 times the cube of its variance, as follows by expanding and bounding by the Gaussian pairings. Its fourth moment is three times the squared variance minus $`2\sum_{j<n}c_j^4`$, where $`\sum_{j<n}c_j^4\le d^6`$. Let $`e=\limsup_n e_n`$. Since $`\mathbb E L_n^2\to d^2`$ and $`g\le H`$, the preceding two inequalities give
```math
 e\le 2H-d^2-\tfrac12 d^4+O(d^6+d^3\sqrt e)=O(d^6+d^3\sqrt e).
```
Here $`2H=-\log(1-d^2)`$. Solving the quadratic inequality in $`\sqrt e`$ gives $`\sqrt e=O(d^3)`$ for small $`d`$.

## The mean absolute value of the linear predictor

Write $`L=\sum_{j\ge0}c_j\epsilon_j`$, the squared-mean limit of $`L_n`$, and put $`w_j=c_j/d`$. These weights satisfy $`\sum w_j^2=1`$ and $`|w_j|\le d`$. For a standard Gaussian $`Z`$,
```math
 \left|\mathbb E|L/d|-\mathbb E|Z|\right|\le C d^2.                         \tag{3}
```
Use $`\mathbb E|Y|=(2/\pi)\int_0^\infty(1-\mathbb E\cos(tY))\,dt/t^2`$, which follows by scaling the cosine integral and integrating over $`Y`$. The characteristic function of $`L/d`$ is $`\prod_j\cos(w_jt)`$. For $`0\le t\le 1/d`$, expanding $`\log\cos`$ bounds its difference from $`e^{-t^2/2}`$ by $`C e^{-t^2/2}t^4\sum_j w_j^4`$. The integral of the difference against $`dt/t^2`$ on this interval is $`O(d^2)`$.

For $`t\ge1/d`$ the weighted arithmetic–geometric mean inequality bounds the absolute product by $`\sum_{j:w_j\ne0}w_j^2|\cos(w_jt)|^{1/w_j^2}`$. For infinite products apply the finite inequality with the remaining weight on 1 and pass to the limit. Write $`w=|w_j|`$. On $`|wt-k\pi|\le\pi/2`$ the unweighted term is at most $`\exp(-(t-k\pi/w)^2/2)`$. The part with $`k=0`$ contributes a Gaussian tail. Each $`k\ge1`$ contributes $`O(w^2/k^2)`$ after integration against $`dt/t^2`$. Summing over lobes and weights gives $`O(\sum_j w_j^4)+O(e^{-1/(4d^2)})=O(d^2)`$. The Gaussian tail obeys the same bound. This proves (3).

It follows that $`\mathbb E|L|=d\sqrt{2/\pi}+O(d^3)`$. The squared-mean comparison with $`m_n`$ proves (2). Guessing the sign of $`L_n`$ incurs at most $`\mathbb E|m_n-L_n|`$ additional error, so this explicit linear rule also attains the expansion up to $`O(H^{3/2})`$ in the long-word limit. The convergence time may depend on the unit.

## Transferring the test to a prime cycle

Let $`A_*`$ be the infimum of $`A_\infty(\alpha)`$ over all nontorsion algebraic units. For the stated logarithmic length the minimum of $`A_n(x)`$ over eligible $`x`$ is at least $`A_*`$ on a density-one set of primes. For each $`\varepsilon>0`$ that minimum is at most $`A_*+\varepsilon`$ on a set of positive lower prime density.

For the first statement take $`D_0=\lceil\log(2X)/10\rceil`$ on $`X<p\le2X`$. Outside $`O(D_0^4 9^{D_0})`$ primes, all equalities of binary words of degree at most $`D_0`$ at a fixed residue are exactly the equalities at one complex root of an irreducible signed-word factor, unless the partition has no collisions. The transfer preserves the entire labeled partition, hence also (1). The excluded prime count is $`o(X/\log X)`$. Remove any initial power of the indeterminate from the signed word. The residue $`x`$ is nonzero and both extreme coefficients of the remaining word are $`\pm1`$, so each of its noncyclotomic irreducible factors gives a nontorsion unit. A cyclotomic factor of degree at most $`D_0`$ has order $`k\le 2D_0^2`$, since $`\varphi(k)^2\ge k/2`$ by the prime-power formula. Its modular roots have order dividing $`k`$, below the eligibility cutoff. Collision-free words decode perfectly. [Breuillard–Varjú, Claims 1–2](https://arxiv.org/pdf/1810.13363#page=5).

For the second statement take a fixed unit with $`A_\infty(\alpha)<A_*+\varepsilon`$. The primes splitting completely in its Galois closure have positive density. Reduction is a function of the native sum, so the accuracy at a reduced root is at most $`A_n(\alpha)`$, eventually below $`A_*+\varepsilon`$. In each dyad primes at which a reduced root has order at most $`(\log_2(2X))^2`$ divide the product of the nonzero norms of $`\alpha^j-1`$ through this cutoff. Its logarithm is polynomial in $`\log X`$, so deleting these primes preserves the positive density.

In fact for this fixed unit the labeled partition agrees at every reduced root outside a density-zero set. Each of the at most $`3^n`$ signed differences with nonzero native value has log absolute norm at most $`[\mathbb Q(\alpha):\mathbb Q]\log n+nH`$ by the embedding bounds. The product of these norms through the dyad's longest window has at most $`X^{(\log3)/10+o(1)}`$ prime divisors there. Thus on the remaining splitting primes the accuracy actually converges to $`A_\infty(\alpha)`$. Formula (2) shows that $`A_*>1/2`$ is equivalent to a positive Mahler gap. A fixed positive prediction advantage for all eligible multipliers on a density-one set of primes remains unproved.
