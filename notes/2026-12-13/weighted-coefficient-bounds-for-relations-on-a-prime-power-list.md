# Weighted coefficient bounds for relations on a prime power list

Let $`P`$ be the minimal polynomial of a nontorsion algebraic unit and put $`H=\ln M(P)`$. For every complex polynomial $`F(T)=1+\sum_{j=1}^L a_jT^j`$ divisible by $`P`$, and every nondecreasing list $`0<w_1\le\cdots\le w_L`$, one has

```math
                 \sum_{j=1}^L w_j|a_j|^2
                 \ \ge\ \left(\sum_{j=1}^L e^{-2Hj}/w_j\right)^{-1}.    \tag{1}
```

At a fixed Salem number, the infinite-width infimum with $`w_j=j`$ is exactly $`1/[-\ln(1-e^{-2H})]`$. A multiscale version of (1) gives the same leading asymptotic $`1/\ln(1/H)`$ over *all* signatures as $`H\to0`$. The estimate has a finite cyclic-group formulation and leaves open the uniform positive lower bound in that formulation.

## Prefix sums for the contracting Blaschke product

Form the finite Blaschke product $`B(z)=\sum_{j\ge0} b_j z^j`$ with one zero for each strictly contracting conjugate. Choose the phase so that $`b_0=b=e^{-H}>0`$. The unit norm identity gives this value of $`b`$. On the circle $`|B|=1`$, and $`F/B`$ is analytic on the closed disk. Thus the circle mean of $`F\overline B`$ is $`1/b`$, giving

```math
                \sum_{j=1}^L a_j\overline{b_j}=(1-b^2)/b .
```

Set $`A(z)=(b+z)/(1+bz)`$. Then $`B=A\circ\phi`$ for a disk self-map fixing zero. For each $`k`$, the first $`k+1`$ coefficients of $`B`$ are those of the degree-$`k`$ Taylor truncation of $`A`$ composed with $`\phi`$. Composition by $`\phi`$ contracts the Hardy norm. Indeed the harmonic extension of the squared boundary modulus of any polynomial majorizes its squared modulus in the disk. Composing this majorant with $`\phi`$ and using the mean-value identity on smaller circles gives the contraction. Dropping the equal constant coefficients yields

```math
       \sum_{j=1}^k |b_j|^2\le (1-b^2)^2\sum_{j=1}^k b^{2j-2}.
```

This is the coefficient subordination inequality. Summation by parts with the decreasing weights $`1/w_j`$ preserves it at every finite width. Weighted Cauchy–Schwarz in the circle-mean identity gives (1). [Rogosinski, *On the Coefficients of Subordinate Functions*](https://doi.org/10.1112/plms/s2-48.1.48)

There is a probability interpretation at every positive height. Give a positive integer $`j`$ mass $`|b_j|^2/(1-b^2)`$. Parseval normalizes the masses. The prefix estimate yields $`\Pr(J>k)\ge b^{2k}=e^{-2Hk}`$ at every $`k\ge0`$. Equality holds throughout for a single contracting root. Thus the squared coefficients of the analytic extremizer retain at least geometric tail mass in all signatures, even when individual coefficients vanish.

## Equality for a fixed Salem source

Write $`D_w(P)`$ for the infimum on the left of (1) over all finite widths. Suppose the positive weights are nondecreasing, $`w_j^{1/j}\to1`$, $`\sup_j w_{j+1}/w_j<\infty`$ and $`\sum_j1/w_j=\infty`$. For a Salem number $`\alpha=e^H`$,

```math
                 D_w(P)=\left(\sum_{j\ge1}e^{-2Hj}/w_j\right)^{-1}.       \tag{2}
```

In fact the single interpolation constraint at $`\beta=e^{-H}`$ has precisely this infimum. At width $`m`$ the minimizer has $`a_j=-\beta^j/(w_j\sum_{i=1}^m\beta^{2i}/w_i)`$. Start with any such polynomial of nearly optimal cost. Interpolate also at the exterior root $`\gamma=\beta^{-1}`$ by adding a multiple of $`(z-\beta)(z/\gamma)^N`$. The coefficient is fixed by the previous polynomial's value at $`\gamma`$ and $`\gamma-\beta`$. The correction has norm tending to zero as $`N\to\infty`$, by subexponential growth of the weights.

For each compact conjugate $`\zeta_i`$ put $`S_m=\sum_{j=1}^m1/w_j`$ and use
```math
       U_{i,m}(z)=\frac1{S_m}\sum_{j=1}^m\frac{(z\overline\zeta_i)^j}{w_j}.
```
It has value one at its own node, tends to zero at the other nodes by summation by parts, and has weighted norm $`S_m^{-1/2}`$. Multiply by $`(z-\beta)(z-\gamma)/[(\zeta_i-\beta)(\zeta_i-\gamma)]`$. The bounded ratios of consecutive weights ensure that this fixed polynomial multiplication is bounded in the weighted norm. The new interpolation matrix tends to the identity on the finite set of compact conjugates. A bounded linear combination therefore cancels the remaining values and has arbitrarily small norm. The constant term and the two real root constraints are preserved. Real coefficients give the same infimum by conjugation and averaging.

For $`w_j=j`$, the series in (2) is $`-\ln(1-e^{-2H})`$. For $`w_j=j(1+\ln j)`$, it is $`\ln\ln(1/H)+O(1)`$ as $`H\to0`$. Indeed truncation at $`1/H`$ changes the sum by a bounded amount, by $`1-e^{-2Hj}\le 2Hj`$ on the initial segment and a geometric tail estimate beyond it. The integral test evaluates the truncated sum. Both fixed weights therefore give a cost tending to zero along any hypothetical Salem sequence approaching one.

## An estimate uniform over all signatures

For each positive integer $`R`$ write $`D_R(P)`$ for the infimum with $`w_j=\min(j,R)`$, and put $`u=e^{2H}-1`$. The unweighted infimum $`D_1(P)=u`$ follows from the Hardy interpolation formula for all contracting roots. Equivalently the analytic extremizer after imposing the interior roots is $`B/b`$, and the unit-circle and exterior constraints can be imposed on polynomial approximants at arbitrarily small unweighted cost. Consequently (1) gives

```math
 \left(\frac1{Ru}+\sum_{j\lt R}\frac1j\right)^{-1}
      \le D_R(P)\le R u.                                               \tag{3}
```

The first bound follows by splitting the geometric series at $`R`$, and the second by comparing weights with the constant $`R`$. [Unweighted interpolation and the finite polynomial limit](the-mahler-measure-from-a-ratio-of-two-prime-cycle-laplacians.md)

Define
```math
          A(P)=\sup_{R\ge1}\min\left(D_R(P),\frac1{\ln(2+R)}\right).
```
Uniformly over all nontorsion unit polynomials as $`H\to0`$, one has
```math
                         A(P)\,\ln(1/H)\longrightarrow1.               \tag{4}
```
For the lower bound take $`R=\lceil1/u\rceil`$ in (3). Both entries of the minimum are then bounded below by $`1/[\ln(1/u)+O(1)]`$. For the upper bound put $`t=\ln(1/u)`$. For $`R\le1/(ut^2)`$ the bound $`Ru\le t^{-2}`$ suffices. Above that scale the logarithmic term is at most $`1/(t-2\ln t)`$. Finally $`u\sim2H`$. The choice of cutoff in this statistic resolves logarithmic differences between measures.

The cap matters if one wants a uniform upper estimate over all signatures. Put $`Q(T)=T^2-T-1`$, with larger root $`\theta`$. For every odd prime $`q`$, $`P_q(T)=Q(T^q)`$ is irreducible and $`M(P_q)=\theta`$. To see irreducibility, $`\theta`$ is not a $`q`$th power in $`K=\mathbb Q(\sqrt5)`$. Such a power root would be an algebraic integer whose trace $`\theta^{1/q}-\theta^{-1/q}`$ is strictly between zero and one. If $`T^q-\theta`$ had a factor of degree $`0<e<q`$ over $`K`$, the norm of one of its roots from a degree-$`e`$ extension (taking an irreducible factor) would have $`q`$th power $`\theta^e`$. Bézout's identity would then give a $`q`$th root of $`\theta`$ in $`K`$. The tower law now proves the assertion. The roots of $`P_q`$ are the complete sets of $`q`$th roots of the two original roots, which gives its measure.

With the uncapped weight $`w_j=j`$, one has $`D_w(P_q)=qD_w(Q)`$. Averaging a multiple of $`P_q`$ over multiplication of its argument by all $`q`$th roots of unity projects onto exponents divisible by $`q`$ and decreases the cost. The projected polynomial is $`f(T^q)`$, with $`Q\mid f`$, and its cost is $`q`$ times that of $`f`$. Substitution proves the reverse inequality. The uncapped quantity is consequently unbounded even on this fixed-measure family.

## A finite test on the cyclic group

For an odd prime $`p`$ put $`n=\lceil\log_2 p\rceil`$. Retain $`x\in\mathbb F_p^\times`$ when the $`2n`$ jumps $`\pm x^j`$, $`0\le j<n`$, are distinct and their undirected additive Cayley graph has distance greater than $`n^3`$ from zero to $`1/2`$. Form the real span $`V`$ of the integral coefficient vectors of degree below $`n`$, of coefficient one-norm at most $`n`$, which vanish at $`x`$ modulo $`p`$. Compute $`D_R(p,x)`$ by minimizing $`\sum_{j=1}^{n-1}\min(j,R)|a_j|^2`$ over $`(1,a_1,\ldots,a_{n-1})\in V`$. An empty feasible set has cost infinity. Define $`A(p,x)`$ by the same capped supremum as $`A(P)`$. It suffices to take $`1\le R\le n`$, since the weights become constant in $`R`$ thereafter.

Lehmer's conjecture is equivalent to the existence of an absolute positive lower bound for $`A(p,x)`$ over all sufficiently large retained prime marks. At such a mark the distance inverse gives one marked nontorsion unit polynomial $`P`$ with $`(M(P)^{n-1}/p)^{1/d}\ll\sqrt{\ln(2n)}/n^2`$, where $`d=\deg P\le n`$. A vector used to form $`V`$ vanishes at every root of $`P`$ since any nonzero value has absolute norm at most $`n^d M(P)^{n-1}<p`$ and divisible by $`p`$. Thus $`A(p,x)\ge A(P)`$. If Lehmer holds, already $`R=1`$ gives the asserted positive lower bound. Without Lehmer, Voutier's bound $`H\gg(\ln(3n))^{-3}`$ and (3) at $`R=\lceil1/u\rceil`$ give unconditionally

```math
                    A(p,x)\ge\frac1{3\ln\ln n+O(1)}.                   \tag{5}
```

For $`u`$ bounded below, $`R=1`$ handles the same assertion. Also (1) gives the fixed-weight cost with $`w_j=j(1+\ln j)`$ at least $`1/[\ln\ln\ln n+O(1)]`$ for sufficiently large $`n`$, with the bound for $`H`$ just given. [Retained prime lift and norm bound](a-distance-and-two-laplacians-on-the-prime-cycle-for-the-full-mahler-gap.md#from-the-distance-to-an-approximating-character) · [Voutier's effective degree bound](https://arxiv.org/abs/1211.3110)

Conversely fix a nontorsion unit with $`M(P)<\sqrt2`$. There are arbitrarily large primes where $`P`$ has a root and every sufficiently large such prime and root is retained. The same elementary norm argument applies with $`P`$ fixed. As soon as $`n`$ exceeds its coefficient one-norm and degree, every shift of $`P`$ fitting the window belongs to $`V`$. Those shifts span all multiples of $`P`$ in that window, giving equality of the two spaces. For each fixed $`R`$ the observable tends to $`D_R(P)`$ along these primes. The contribution of all $`R>K`$ to either supremum is at most $`1/\ln(2+K)`$, so $`A(p,x)\to A(P)`$. By (4), a failure of Lehmer would yield retained prime marks with $`A(p,x)\to0`$. The explicit lower bound (5) still tends to zero. [Retention at reducing primes](a-distance-and-two-laplacians-on-the-prime-cycle-for-the-full-mahler-gap.md#reaching-the-limiting-value)

## Using only differences of ordinary binary words

One may replace the real span by the convex hull of the actual ternary rows $`v`$ satisfying $`\sum_{j=1}^{n-1}v_jx^j=1`$. Each row records an equality of two ordinary binary sums whose bits at the initial position differ. Let $`E_R`$ be the infimum of $`\sum_j\min(j,R)|\mathbb E v_j|^2`$ over probability distributions on these rows, and define $`A_{\rm bin}`$ from $`E_R`$ by the same supremum and cap as above. Repetition of rows realizes rational weights. At a native unit allow all finite widths. Every mean row gives a multiple $`1-\sum_j(\mathbb E v_j)T^j`$ of $`P`$. Moreover the binary-fiber covariance estimate gives $`E_1\le2H/(1-2H)`$ for $`0<H<1/2`$. Hence $`E_R\ge D_R(P)`$ and $`E_R\le R E_1`$ show that (4) holds for $`A_{\rm bin}`$ as well, with the same leading coefficient. [Binary-fiber construction, equations (2) and (5)](one-sided-signed-representations-that-detect-the-full-mahler-measure.md)

This version implies an explicit finite-group growth estimate. At any odd prime, fix $`0<\tau\le1`$ and permit only rows with at most $`s=\lfloor\tau(n-1)\rfloor`$ occupied positive sites. Call the resulting capped statistic $`A_{\rm bin,s}(p,x)`$. If it is at least $`\delta>0`$, some integer $`R`$ satisfies $`R\le e^{1/\delta}`$ and $`E_R\ge\delta`$. The restricted unweighted cost is at least $`c=\delta e^{-1/\delta}`$. This also bounds below the unrestricted unweighted cost on the first $`s+1`$ sites, since all its rows are permitted. The first-bit information bound therefore gives
```math
 \ln|\Sigma_n(x)|\ \ge\ (s+1)J\!\left(\sqrt{c/(1+c)}\right),
 \qquad J(t)=\tfrac12[(1+t)\ln(1+t)+(1-t)\ln(1-t)].
```
The conclusion includes an empty row set, since in that case the initial bit is determined on the shorter prefix. [Finite information inequality](one-sided-signed-representations-that-detect-the-full-mahler-measure.md#constructing-the-integer-ensemble-from-binary-fibers)

For each fixed $`0<\epsilon<1`$ one can fix $`\tau>0`$ so small that $`2[h_2(\tau)+\tau\ln2]<\epsilon\ln2`$, where $`h_2`$ is binary entropy in nats and $`\tau<1/2`$. On every sufficiently large dyad $`X<p\le2X`$, outside at most $`X^\epsilon`$ primes, all these rows at any one multiplier $`x`$ of order greater than $`2n^2`$ have a common marked nontorsion unit factor when the set of rows is nonempty. Indeed there are at most $`\exp(n[h_2(\tau)+\tau\ln2]+o(n))`$ candidates. Choose any anchor, one of its irreducible factors, and a second row coprime to that factor. Their nonzero integral resultant has logarithm $`O(n\ln n)`$ by the coefficient norm bounds. Deleting its prime divisors, for all such triples, costs at most the stated number by the strict entropy margin. Outside this set any factor of the anchor marked at $`x`$ divides every observed row. Its unit endpoints follow from those of the anchor, and the order bound excludes cyclotomic factors of degree below $`n`$. The two possible adjacent binary widths in a dyad cost a constant factor. [Common-factor sieve and the order bound](a-sparse-sign-count-test-at-the-original-binary-width.md#a-common-factor-for-the-sparse-rows)

Thus Lehmer's conjecture is equivalent to a positive lower bound for $`A_{\rm bin,s}(p,x)`$ on these high-order marks after such a deletion. Under Lehmer the lower bound follows from (1) at $`R=1`$. In the other direction, fix a native source of small measure. Completely split primes have positive density, and the possible primes up to $`2X`$ supporting a reduction of order at most $`2\lceil\log_2(2X)\rceil^2`$ divide the product of the finitely many nonzero integers $`N(\alpha^k-1)`$ up to that order cutoff. Their total logarithm is $`O_\alpha((\ln X)^4)`$. Thus high-order reductions survive even the prescribed deletion on every sufficiently large dyad. Every fixed finite native ensemble fits the $`s`$-site cap there for large $`X`$. For finitely many scales $`R\le K`$, reduction therefore bounds the limiting capped costs from above by the corresponding native costs. Larger scales contribute at most $`1/\ln(2+K)`$. Taking $`K\to\infty`$ and using the native asymptotic gives arbitrarily small values if Lehmer fails. At the primes outside the sieve the unconditional lower bound (5) also holds, now for this statistic computed solely from binary collisions. [Fixed-source splitting argument](a-sparse-sign-count-test-at-the-original-binary-width.md#a-common-factor-for-the-sparse-rows)

## Slower divergence for the same binary test

There is an equivalent binary test with an inverse double logarithm in place of (4). Take $`w_j=j(1+\ln j)`$, put $`S(R)=\sum_{j\le R}1/w_j`$, and at scale $`R`$ use weights $`\min(w_j,R)`$. Call the signed-row cost $`E_R^{(w)}`$ and define
```math
               A_w=\sup_{R\ge1}\min\{E_R^{(w)},1/S(R)\}.                \tag{6}
```
Here $`R`$ ranges over positive integers. At finite width the weights stabilize once $`R\ge\max_{j<n}w_j`$, after which the outer cap decreases. Since $`w_j\ge j`$, (1) gives the native lower bound $`E_R^{(w)}\ge[1/(Ru)+S(R)]^{-1}`$. The native upper bound $`E_R^{(w)}\le R[u+O(H^2)]`$ follows from the unweighted signed-row estimate. With $`T=1/u`$, first choose $`R=\lceil T\rceil`$ for the lower bound. For the upper bound split the scales at $`T/S(\lceil T\rceil)^2`$. The integral estimate $`S(R)=\ln(1+\ln R)+O(1)`$ shows that the new splitting scale and $`T`$ have asymptotic ratio one under $`S`$. Consequently
```math
              A_w\,\ln\ln(1/H)\longrightarrow1
                    \quad\text{uniformly as }H\to0.                      \tag{7}
```
The argument uses only the total height and applies in every signature. The same sparse-row sieve, with the same exceptional primes, makes an absolute positive lower bound in (6) equivalent to Lehmer. Large $`R`$ are discarded uniformly because $`S(R)\to\infty`$. Outside that sieve, (6) is unconditionally at least $`1/[\ln\ln\ln n+O(1)]`$ for all sufficiently large $`n`$. Indeed take $`R=\lceil1/u\rceil`$ for the common native factor and use $`1/u\ll(\ln(3n))^3`$.

If the reciprocal weights were summable, the same definition would produce a positive floor for arithmetic reasons as weak as (1) alone. For any native $`H>0`$, sending $`R\to\infty`$ gives a lower bound $`1/\sum_j1/w_j`$ in (6) for weights $`w_j\ge j`$. Thus the divergence of $`S`$ has a precise role in detecting small measure. The double logarithm in (7) still diverges, leaving the conjectural bound open.
