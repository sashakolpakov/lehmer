# Two short subset counts in one full-width count

For a field element $`z`$, let $`Y_m(z)`$ be the number of distinct sums of subsets of $`1,z,\ldots,z^{m-1}`$. At an odd prime $`p`$ put $`n=\lceil\log_2 p\rceil`$ and $`X=2^{n-1}`$. All assertions about numbers of exceptional primes concern $`X<p\le2X`$ as $`n\to\infty`$. Natural logarithms are denoted by $`\ln`$.

Fix $`0<b<1/\log_2 3`$. Outside at most $`X^{b\log_2 3+o(1)}`$ primes the following statement holds **simultaneously**. Take a prime index $`j`$, integers $`k=\lfloor n/j\rfloor`$ and $`r=n-kj`$ with $`3\le k\le n/(\ln n)^6`$ and $`0<r<j`$. Suppose $`y=z^j`$ in $`\mathbb F_p^\times`$, the order of $`y`$ exceeds $`2(k+1)^2`$, and $`Y_k(y)<2^k`$. Set

~~~math
                   K=Y_k(y),\qquad L=Y_{k+1}(y),\qquad Z=Y_n(z).
~~~

If $`Z\le p^b`$, then the entire partition of the binary words by their sum is the independent product of $`j-r`$ width-$`k`$ partitions and $`r`$ width-$`k+1`$ partitions at $`y`$, according to exponents modulo $`j`$. In particular

~~~math
                  Z=K^{j-r}L^r,\qquad K\le L\le 2K.                         \tag{1}
~~~

The same conclusion holds if the predicted product is at most $`p^b`$, since it always bounds $`Z`$ from above. Thus seeing even one prime divisor of $`Z`$ with positive valuation less than $`\min(r,j-r)`$ proves $`Z>p^b`$ on these primes. The statement is about the cardinality of the ordinary support.

There is a single choice of $`j=j(n)`$, made before testing any multiplier, for which (1) determines both $`K`$ and $`L`$ uniquely from $`Z`$. It has $`k\asymp\sqrt{n\log n}`$, and $`\min(r,j-r)\gg\sqrt n/(\ln n)^{3/2}`$. Even with this one index and the further order restriction $`\mathrm{ord}_p(y)>\sqrt p/\ln p`$, the lower tail of the full-width counts detects the original optimal growth exponent.

## Lifting the short collision

Trim an initial monomial from a nonzero signed binary difference vanishing at $`y`$ and normalize its leading sign. The result is a monic integer unit polynomial of degree below $`k`$. Some monic irreducible factor $`P`$ vanishes at $`y`$ modulo $`p`$. It is nontorsion since $`\varphi(m)^2\ge m/2`$ and a root of $`\Phi_m`$ has order dividing $`m`$ after reduction. The totient estimate follows prime power by prime power, with only $`2^1`$ costing a factor two. By the coefficient square norm of the signed polynomial and Jensen's inequality, $`M(P)\le\sqrt k`$. For each signed difference $`D`$ of width at most $`k+1`$ with $`P\nmid D`$ one has

~~~math
             \ln|\mathrm{Res}(P,D)|
             \le(\deg P)\ln(k+1)+k\ln M(P)=O(k\ln(k+1))=o(\ln p).
~~~

It follows that the short partitions at a complex root $`\alpha`$ of $`P`$ are exactly the two partitions at $`y`$. Each equality at $`\alpha`$ descends by divisibility.

The polynomial $`Q(T)=P(T^j)`$ is irreducible uniformly in this range. Otherwise the prime-binomial criterion and the extension degree formula give $`\alpha=\beta^j`$ for $`\beta\in\mathbb Q(\alpha)`$. This $`\beta`$ is a nontorsion unit of the same degree as $`\alpha`$ and has log measure $`\ln M(P)/j`$. Voutier's lower bound, with the finitely many small degrees covered by the bounded-degree height gap, gives $`\ln M(\beta)\gg(\ln(2k))^{-3}`$. This would imply $`j\ll(\ln(2k))^4`$, whereas $`j>n/(k+1)\gg(\ln n)^6`$. At a root $`\gamma`$ with $`\gamma^j=\alpha`$, the powers through $`\gamma^{j-1}`$ are linearly independent over $`\mathbb Q(\alpha)`$. Summing the contributions of positions in the $`j`$ residue classes gives exactly $`W=K^{j-r}L^r`$ different native endpoints. All native equalities descend to $`z`$, a root of $`Q`$ modulo $`p`$. [Prime-binomial criterion, Theorem 8.2](https://arxiv.org/pdf/0904.3057#page=27) · [Voutier's measure bound](https://doi.org/10.4064/aa-74-1-81-95)

## Counting the exceptional primes

The possible labels $`(P,k,j)`$ number $`X^{o(1)}`$. For each $`k`$ there are at most $`k3^k`$ factors from signed words, and the largest $`k`$ is $`o(n)`$. A signed difference $`F`$ of width $`n`$ that is nonzero at a root of $`Q`$ has nonzero integral resultant with $`Q`$. Its log absolute value is at most $`(\deg Q)\ln n+(n-1)\ln M(P)=O(n\ln n)`$, since $`M(Q)=M(P)`$ and $`j\deg P<n`$. It can vanish after reduction at only $`O(\ln n)`$ dyadic primes, each with at most $`n`$ possible roots of $`Q`$.

If $`W>2(2X)^b`$, choose one binary representative of each of the $`W`$ endpoints. Two independent uniform representatives agree natively with probability $`1/W`$. At any reduced root having $`Z\le p^b`$ their probability of agreeing after reduction is at least $`1/Z`$ by Cauchy–Schwarz. The excess is at least $`1/(2Z)`$. Summing this excess over prime-root pairs costs $`O(n\ln n)`$ per label by the resultant bound for distinct representatives and averaging. Thus labels in this range contribute at most $`X^{b+o(1)}`$ exceptional primes.

For $`W\le2(2X)^b`$, the difference set of the native support has size at most $`W^{\log_2 3}`$. This binary-cube inequality holds for subset sums in every abelian group. For each distinct nonzero difference choose one signed representative and exclude its dyadic resultant divisors. Any other word representing the same difference reduces to the same value at $`z`$, since the two polynomials agree at $`\gamma`$. All labels together cost at most $`X^{b\log_2 3+o(1)}`$ primes. At all remaining roots distinct native endpoints remain distinct. [Binary-cube inequality and proof](../../research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md#how-many-signed-differences-a-binary-support-can-have)

## Uniqueness of the two counts

Suppose two positive-integer pairs $`(K,L),(K',L')`$ satisfy (1), both with the second member between the first and twice the first and at most $`2^{k+1}`$. Since $`\gcd(j,r)=1`$, prime valuations give a reduced positive fraction $`A/B`$ with

~~~math
          K'/K=(A/B)^r,\qquad L'/L=(A/B)^{r-j}.
~~~

Indeed the valuation differences solve $`(j-r)\Delta_K+r\Delta_L=0`$. The ratio of the two short growth factors gives $`|\ln(A/B)|\le(\ln2)/j`$. If $`A\ne B`$, their smaller member is at least $`(2^{1/j}-1)^{-1}`$, since they differ by at least one. Also $`B^r\mid K`$ and $`A^{j-r}\mid L`$. Thus uniqueness follows whenever

~~~math
             2^{k+1} \lt (2^{1/j}-1)^{-\max(r,j-r)} .                    \tag{2}
~~~

The left side can be replaced by $`2Z^{1/j}`$, since $`K\le Z^{1/j}`$ and $`L\le2Z^{1/j}`$.

For a specific index at every sufficiently large width put $`J=\lceil3\sqrt{n/\log_2 n}\rceil`$ and $`u=\lfloor J/(100\ln J)\rfloor`$. Choose the least prime $`j\in[J,2J]`$ dividing none of $`n-u,\ldots,n+u`$. Each such integer has at most two distinct prime divisors at least $`J`$, since $`J^3>2n`$. The prime number theorem gives $`(1+o(1))J/\ln J`$ primes in the interval, so the choice exists. It ensures $`\min(r,j-r)>u`$. Also $`k\le n/J`$, whereas the base-two logarithm of the right side of (2) is at least $`(J/2)(\log_2 J+O(1))`$. This exceeds $`n/J+1`$ for all sufficiently large $`n`$. The short widths thus grow as $`\sqrt{n\log n}`$. The choice $`b=1/2`$ costs at most $`X^{0.79249}`$ exceptional primes for every sufficiently large dyad.

## What the last three widths can detect

When $`Z\le p^b`$ at one of the retained primes, padding any shorter word with zeros restricts the full partition to its prefix. For $`0\le v\le r`$ this gives $`Y_{kj+v}(z)=K^{j-v}L^v`$. The generating polynomial on this interval and the two adjacent readings therefore satisfy

~~~math
 \sum_{v=0}^rY_{kj+v}(z)T^v
       =K^j\sum_{v=0}^r ((L/K)T)^v,\qquad
 \frac{Y_n(z)}{Y_{n-1}(z)}=\frac LK .
~~~

The ratio and (1) recover $`K`$ as the positive $`j`$th root of $`Y_n(z)(Y_{n-1}(z)/Y_n(z))^r`$, then recover $`L`$. This two-reading conclusion applies throughout $`k\le n/(\ln n)^6`$ whenever the specified index exists. If $`r\ge2`$, the entirely local inequality

~~~math
                         Y_n(z)Y_{n-2}(z)\ne Y_{n-1}(z)^2
~~~

forces $`Y_n(z)>p^b`$. More generally, the same inference holds if any three successive counts on this interval violate the geometric-progression identity. At the single prescribed index the interval has length at least $`u+1`$.

## The lower tail with a single prescribed index

Use the above $`j(n)`$. At $`p`$ let $`T_p`$ be the least $`Y_n(z)`$ among the tested $`z`$ with $`\mathrm{ord}_p(z^j)>\sqrt p/\ln p`$, with default $`p`$ if none exists. Write

~~~math
 \eta=\inf_\alpha\lim_{m\to\infty}\frac{\log_2 Y_m(\alpha)}m ,
~~~

where $`\alpha`$ ranges over nontorsion algebraic units. These limits are infima by concatenation of words. The positive-growth assertion for ordinary prime-field subset sums is equivalent to $`\eta>0`$, and the degree-ten benchmark gives $`\eta<1/4`$. [Growth rates and prime-field formulation](../2026-12-16/ordinary-subset-sums-at-separated-divisors-of-a-shifted-prime.md)

At $`b=1/2`$ each prime outside the stated exceptional set satisfies $`T_p\ge p^\eta`$. Indeed the two native counts in (1) are at least $`2^{\eta k}`$ and $`2^{\eta(k+1)}`$, so the product is at least $`2^{\eta n}`$. Every reading above the square-root cutoff already exceeds $`p^\eta`$.

Conversely, for every $`\delta>\eta`$, a positive proportion depending on $`\delta`$ of primes in **every** sufficiently large dyad satisfy $`T_p<p^\delta`$. Choose one fixed unit $`\alpha`$ with limiting rate below some $`\delta'<\min(\delta,1/2)`$. For all large $`k`$ its short counts obey $`Y_t(\alpha)\le2^{\delta't}`$ at $`t=k,k+1`$. There is a positive proportion of primes where its minimal polynomial has a root $`y`$ over the prime field, for instance the completely split primes of its fixed splitting field. The proportion removed by $`j\mid p-1`$ tends to zero by Brun–Titchmarsh at this single moving prime $`j`$. To exclude low order take $`V=\lceil\sqrt{2X}/\ln X\rceil`$. Any root of order at most $`V`$ forces $`p`$ to divide the nonzero product of the norms of $`\alpha^i-1`$ for $`1\le i\le V`$. Its log absolute value is $`O_\alpha(V^2)`$ by direct evaluation on conjugates. The excluded primes therefore number $`O_\alpha(X/(\ln X)^3)`$. The surviving order exceeds both required cutoffs for all large $`n`$. [Chebotarev density theorem](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf#page=6) · [Brun–Titchmarsh](https://ford126.web.illinois.edu/sieve2023.pdf#page=45)

Each remaining $`y`$ has a unique $`j`$th root $`z`$ in $`\mathbb F_p^\times`$. Native equalities at $`\alpha`$ survive at $`y`$, so $`Y_k(y)<2^k`$ and the elementary product upper bound gives $`Y_n(z)\le2^{\delta' n}<p^\delta`$ eventually. Removing the exceptional primes of (1) still leaves a positive proportion. In particular, on these witnesses both short counts recover from the full-width integer. Thus it would suffice, for one fixed $`0<\delta<1/2`$, to show that the proportion of primes admitting a tested count below $`p^\delta`$ in which **every** prime divisor occurs more than $`u`$ times tends to zero along a sequence of dyads. The product theorem proves the divisibility restriction. The frequency estimate needed for a positive gap remains open.
