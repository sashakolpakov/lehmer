# Exact lifting and prime moments of ordinary subset sums

At an odd prime $`p`$ use $`n=\lceil\log_2p\rceil`$ digits. Let $`S_p`$ be the set of nonzero multipliers of order at least $`(\log_2p)\log_2\log_2\log_2p`$. Write $`Y_p(x)`$ for the number of distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. Let $`c_p(x)`$ be the probability that two independent uniform binary words give equal sums. For real $`s\ge1`$ form

~~~math
 A_s(X)=\frac{1}{\pi(2X)-\pi(X)}
            \sum_{X\lt p\le2X}\ \sum_{x\in S_p} c_p(x)^s .
~~~

The inner sum counts every eligible multiplier. Write $`c_m(P)`$ for the collision probability at a complex root of a monic irreducible polynomial $`P`$ of a nontorsion algebraic unit, using $`m`$ digits. Put $`\eta=\inf_P\lim_{m\to\infty}(-\log_2 c_m(P))/m`$.

**Theorem.** For every real $`1\le s\le4`$,

~~~math
                    A_s(X)=X^{-\min\{s-1,s\eta\}+o(1)} .
~~~

In particular $`A_2(X)=X^{-2\eta+o(1)}`$. A positive uniform Mahler gap is equivalent to a positive decay exponent in this mean. Equivalently, for some $`s>1`$ close to one the exponent is exactly $`s-1`$, the value for uniformly distributed endpoints. If $`\eta>0`$ the transition occurs at $`s=1/(1-\eta)`$. The same moment formula for $`Y_p(x)^{-1}`$ itself is proved below, with the native support growth rate in place of the collision entropy. An unconditional shrinking range of moments already has the uniform-endpoint exponent. [Order cutoff, definition of a bad prime and Theorem 4](https://arxiv.org/pdf/1810.13363#page=2)

There is an unconditional estimate for the error made by lifting actual collisions. Start with the diagonal probability $`2^{-n}`$. Define $`b_p(x)`$ as the maximum of this and the values $`c_n(P)`$ over monic nontorsion irreducible factors of nonzero differences of two width-$`n`$ words with $`P(x)=0\bmod p`$. Then

~~~math
 0\le b_p(x)\le c_p(x),\qquad
 \frac{\sum_{X\lt p\le2X}\sum_{x\in S_p}(c_p(x)-b_p(x))^2}{\pi(2X)-\pi(X)}
          \le X^{-1+o(1)}.                                            \tag{1}
~~~

The distinct-endpoint argument below improves this to **exact agreement of every binary word equality at the full width** whenever $`Y_p(x)\le p^\delta`$, for each fixed $`0<\delta<1/2`$, outside $`X^{2\delta+o(1)}`$ primes per dyad. In particular, if the signed word returns at an eligible $`x`$ have no common nontorsion irreducible factor vanishing at $`x`$, then $`Y_p(x)>p^\delta`$ at every remaining prime.

For each fixed $`0<\sigma<1/2`$, at most $`X^{2\sigma+o(1)}`$ primes in the dyad admit any eligible $`x`$ with error greater than $`p^{-\sigma}`$. Outside these primes, if $`Y_p(x)\le p^\delta`$ with $`0<\delta<\sigma`$, then a single nontorsion irreducible factor accounts for at least a fraction $`1-p^{-(\sigma-\delta)}`$ of **all pairs of words colliding at this same multiplier**. Indeed $`c_p(x)\ge1/Y_p(x)`$, the diagonal alone is too small, and the characteristic-zero collision event is contained in the modular event.

## The native rate and lower bounds

Concatenation gives $`c_{a+b}(P)\ge c_a(P)c_b(P)`$. Thus the defining limit at each $`P`$ is its infimum over widths, and $`c_n(P)\le2^{-n\eta}`$. With $`H=\log M(P)`$, the native binary atom bound gives $`c_n(P)\le e^{-n I(H)}`$, where

~~~math
 I(H)=\tfrac12[(1+v)\log(1+v)+(1-v)\log(1-v)],\qquad
 v=\sqrt{1-e^{-2H}} .
~~~

The collision probability is at most the largest atom. The function $`I`$ is positive on $`(0,\infty)`$ and increases to $`\log2`$. Conversely the number of native endpoints at fixed $`P`$ is at most $`e^{nH+O_P(\log n)}`$, so $`c_n(P)\ge e^{-nH-O_P(\log n)}`$. These bounds prove that $`\eta>0`$ exactly when the nontrivial unit measures are uniformly bounded away from one. The degree-ten benchmark gives $`\eta\le\log_2(1.1763)<1/4`$. [Native binary atom estimate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Endpoint packing, Lemma 5](https://arxiv.org/pdf/1810.13363#page=4)

At every prime $`\sum_{x\in S_p}c_p(x)\le n+1`$. A nonzero word difference has at most $`n-1`$ roots, and the zero difference, of probability $`2^{-n}`$, contributes at most $`p2^{-n}`$. Also $`c_p(x)\ge1/p`$. There are at most $`p^{o(1)}`$ ineligible residues, by summing all integers up to the order cutoff. This gives $`A_s(X)\gg_s X^{1-s}`$.

For any fixed $`P`$ choose a unit root $`\alpha`$. Completely split primes of its splitting field occupy a positive limiting proportion of each dyadic interval. Primes where a reduced root has order below the cutoff divide the product of the nonzero $`|N(\alpha^j-1)|`$ over $`j`$ up to the largest cutoff in the interval. Its logarithm is polynomial in $`\log X`$, since $`|N(\alpha^j-1)|\le2^{\deg P}M(P)^j`$. Removing these primes costs a vanishing proportion. A remaining reduced root satisfies $`c_p(x)\ge c_n(P)`$. Taking fixed units arbitrarily close to the infimum gives the lower exponent bound from $`X^{-s\eta}`$. [Splitting primes and multiplicative order, Lemma 6](https://arxiv.org/pdf/1810.13363#page=4)

## Counting reductions of bounded-measure factors

Fix $`B>2`$. At each of the at most two widths in a dyad list the nontorsion monic irreducible unit polynomials of degree below $`n`$ and measure at most $`B`$. The list has $`\exp(O_B(n/\log(2n)))=X^{o_B(1)}`$ entries. Call a residue marked if it is a root of some listed polynomial. [Bounded-measure census](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

For one listed $`P`$ and a sampled word difference $`F`$, an extra modular equality at a root of $`P`$ requires $`P\nmid F`$ and $`p\mid\mathop{\mathrm{Res}}(P,F)`$. This nonzero integer has log magnitude at most $`n\log n+n\log B`$ by evaluation at the conjugates. Consequently the sum over all primes and all reduced roots in the dyad of the probability of these extra equalities is $`X^{o(1)}`$ per $`P`$, including the factor $`n`$ for the number of roots. The zero difference is already a native equality. Summing over the list gives

~~~math
 \frac{\sum_{X\lt p\le2X}\sum_P\sum_{x\in S_p:P(x)=0\bmod p}
                         (c_p(x)-c_n(P))}{\pi(2X)-\pi(X)}
           \le X^{-1+o_B(1)}.                                          \tag{2}
~~~

For every marked $`x`$, $`b_p(x)\ge c_n(P)`$ at each of its listed polynomials, even if $`P`$ divides no nonzero difference, in which case $`c_n(P)=2^{-n}`$. As $`z^s`$ is $`s`$-Lipschitz on $`[0,1]`$, (2) and $`c_n(P)\le2^{-n\eta}`$ bound the marked contribution to $`A_s`$ by $`X^{-s\eta+o_B(1)}+X^{-1+o_B(1)}`$. The marked contribution to (1) is at most the bound in (2).

## The second moment away from the list

Two independent sampled differences $`F,G`$ give the second moment by counting their common roots in $`S_p`$. Tuples with at least one zero difference contribute $`O(n2^{-n})`$ at each prime, by the first-moment bound. For a nonzero pair remove the monic rational gcd, after ignoring signs and powers of $`T`$. The resultant of the two coprime cofactors is a nonzero integer of log magnitude $`O(n^2+n\log n)`$. This follows from their degrees and their measures at most $`\sqrt n`$ by Jensen and Parseval. For each pair only $`O(n^2)`$ prime–root incidences per dyad can come from primes dividing this resultant: it has $`O(n)`$ such prime divisors and a nonzero signed difference has at most $`n`$ roots in each prime field. Taking expectations before summing over primes costs only $`X^{-1+o(1)}`$ in the mean.

At a remaining common root a primitive irreducible factor $`P`$ of both words vanishes there. All such factors are monic units after the normalization. If $`P`$ is nontorsion and the root unmarked, then $`M(P)>B`$. Conditional on the first nonzero word, the sum of the degrees of its distinct factors is below $`n`$, and the independent second word meets each such factor with probability at most $`e^{-nI(\log B)}`$. This bounds the high-measure part at every prime by $`n e^{-nI(\log B)}`$.

If $`P=\Phi_j`$ is cyclotomic of degree $`d<n`$, then $`j\le2n^2`$ by $`\varphi(j)^2\ge j/2`$. At an eligible root, $`j`$ is at least the order cutoff. Landau's totient bound yields, uniformly in this range,

~~~math
 d=\varphi(j)\ \ge\ (e^{-\gamma}-o(1))\frac{j}{\log\log j}
      \ \ge\ \left(\frac{e^{-\gamma}}{\log 2}-o(1)\right)n .
~~~

Indeed the cutoff is $`(1/\log2+o(1))n\log\log n`$, and $`\log\log j\le\log\log n+O(1)`$. Here $`\gamma`$ is Euler's constant, and $`e^{-\gamma}/\log2>1/2`$. The first $`d`$ bit positions have distinct native sums by linear independence. Conditioning on the other bits makes the largest atom at most $`2^{-d}`$, so the chance that *both* differences meet this factor is at most $`2^{-2d}`$. The polynomially many $`j`$ and roots give total contribution $`O(X^{-1})`$. [Landau's totient theorem](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/209/0/114968/large-values-of-n-varphi-n-and-sigma-n-n)

If $`U_s`$ is the unmarked contribution to $`A_s`$, these estimates give $`U_2\le X^{-I(\log B)/\log2+o_B(1)}`$. For $`1\le s\le2`$, Hölder gives $`U_s\le U_1^{2-s}U_2^{s-1}`$, and $`U_1=O(\log X)`$. For $`s\ge2`$, $`U_s\le U_2`$. Adding the marked estimate and then allowing arbitrarily large fixed $`B`$ gives the moment law because $`4\eta<1`$. Similarly the unmarked contribution to (1) is at most $`U_2`$. Combining with (2) and sending $`B`$ to infinity gives (1). The constant $`B`$ is fixed before taking $`X\to\infty`$ in each estimate.

## Exact lifting of the entire binary partition below the square root

**For each fixed $`0<\delta<1/2`$, outside at most $`X^{2\delta+o(1)}`$ primes in $`X<p\le2X`$, every eligible $`x`$ with $`Y_p(x)\le p^\delta`$ has a unique monic irreducible nontorsion unit polynomial $`P`$ with $`P(x)=0\bmod p`$ for which the full width-$`n`$ binary partition at a complex root agrees with the one at $`x`$.** In particular every two ordinary words collide at $`x`$ exactly when $`P`$ divides their difference. The degree satisfies $`\deg P\le\delta\log_2p`$, and $`I(\log M(P))\le\delta\log2`$. This statement concerns even endpoints represented by just one word.

To prove it, change the sampling rule at a listed polynomial $`P`$. Let $`K_P`$ be its number of distinct native width-$`n`$ endpoints. Fix one binary representative per endpoint and sample two representatives independently and uniformly from the $`K_P`$ choices. Their native collision probability is $`1/K_P`$. Every modular endpoint at a reduced root $`x`$ is reached, so the new collision probability $`d_{P,p,x}`$ satisfies $`d_{P,p,x}\ge1/Y_p(x)`$. The nonnegative difference $`d_{P,p,x}-1/K_P`$ obeys exactly the aggregate bound (2), summed over all listed $`P`$ and their marked roots: for two different representatives their resultant with $`P`$ is nonzero and satisfies the same size estimate, regardless of the sampling weights.

If the surjection onto the modular endpoints fails to be injective and $`Y=Y_p(x)`$, its off-diagonal probability is at least $`1/(2Y^2)`$. For $`K_P\ge2Y`$ this follows already from $`1/Y-1/K_P`$. For $`K_P<2Y`$ two distinct representatives mapping together contribute $`2/K_P^2`$. Thus there are at most $`X^{2\delta+o_B(1)}`$ primes with a marked small-support root where even one listed $`P`$ at that root fails to lift the full partition.

Unmarked small-support roots have $`c_p(x)\ge p^{-\delta}`$. Their primes number at most $`X^{1+2\delta-I(\log B)/\log2+o_B(1)}`$ by the unmarked second moment. Pick $`B`$ arbitrarily large to get the claimed limiting exponent. For uniqueness any exact lift has $`K_P=Y`$. Its first $`\min(n,\deg P)`$ powers are independent over $`\mathbb Q`$, giving the degree bound. The native atom estimate gives the claimed measure bound, since $`K_P\ge e^{nI(\log M(P))}`$. This puts every possible exact lift in a fixed bounded-measure list depending on $`\delta`$, because $`I(H)\uparrow\log2`$. Distinct polynomials in this list share a modular root only at a prime dividing their nonzero resultant. Summing its $`O(n^2)`$ log-magnitude bound over $`X^{o(1)}`$ pairs costs only $`X^{o(1)}`$ additional primes.

## The moment law for the number of distinct sums

Write $`Y_m(P)`$ for the native number of endpoints and $`\eta_{\rm supp}=\inf_P\lim_{m\to\infty}m^{-1}\log_2Y_m(P)`$. The same range of real moments satisfies

~~~math
 \frac{\sum_{X\lt p\le2X}\sum_{x\in S_p}Y_p(x)^{-s}}{\pi(2X)-\pi(X)}
                 = X^{-\min\{s-1,s\eta_{\rm supp}\}+o(1)} ,
                      \qquad 1\le s\le4 .                              \tag{3}
~~~

Indeed $`Y_m(P)`$ is submultiplicative in the width, so $`Y_n(P)\ge2^{n\eta_{\rm supp}}`$. At a marked root, the distinct-representative estimate just proved bounds $`0\le Y_p(x)^{-1}-K_P^{-1}\le d_{P,p,x}-1/K_P`$. Combining the Lipschitz bound and the list size gives the marked upper estimate with $`\eta_{\rm supp}`$. On the complement use $`Y_p(x)^{-1}\le c_p(x)`$ and the preceding unmarked moment bounds. The two lower bounds follow from $`Y_p(x)\le p`$ and $`Y_p(x)\le Y_n(P)`$ at the splitting primes of each fixed unit. The same packing estimate gives $`\eta_{\rm supp}<1/4`$. Positivity of $`\eta_{\rm supp}`$ is equivalent to the usual gap by the native atom and packing inequalities. No equality between $`\eta_{\rm supp}`$ and the collision entropy exponent $`\eta`$ is assumed.

At $`s=2`$, any upper bound $`O(X^{-\epsilon})`$ for the mean in (3) would already give $`\eta_{\rm supp}\ge\epsilon/2`$. For $`0<\delta<\epsilon/2`$, at most $`X^{1-\epsilon+2\delta+o(1)}`$ primes in a dyad could then have any eligible multiplier with fewer than $`p^\delta`$ distinct sums. An independent fixed saving remains open.

### The full inverse-square estimate away from small-measure roots

There is a fixed cutoff for which the remaining multipliers already attain the uniform-endpoint exponent. For fixed $`B>1`$ let $`S_p^{>B}`$ consist of the elements of $`S_p`$ that are not roots modulo $`p`$ of any monic irreducible nontorsion unit polynomial of degree below $`n`$ and measure at most $`B`$. Write $`\eta_{\rm supp}(>B)`$ for the infimum of the native support rates over such units of measure strictly above $`B`$, now allowing every degree. Then

~~~math
 \frac{\sum_{X\lt p\le2X}\sum_{x\in S_p^{>B}}Y_p(x)^{-2}}{\pi(2X)-\pi(X)}
       =X^{-\min\{1,2\eta_{\rm supp}(>B)\}+o_B(1)} .
~~~

The same formula holds for $`c_p(x)^2`$ with the native collision rate $`\eta(>B)`$. To see the upper bound, use a second fixed cutoff $`C>\max(B,2)`$. Surviving roots marked at $`C`$ belong to the list with $`B<M(P)\le C`$. Apply (2) or its distinct-representative version there, and the unmarked second-moment bound elsewhere. Send $`C`$ to infinity after taking the upper limit. For the lower bound, at most $`X^{o_B(1)}`$ eligible multipliers per prime are removed, leaving the contribution of order at least $`X^{-1}`$. For each fixed nontorsion unit polynomial $`P`$ above the cutoff, a reduced root of $`P`$ can meet one of the removed polynomials only at a prime dividing their nonzero resultant. The census and the resultant size bound exclude at most $`X^{o_B(1)}`$ primes in the dyad for this fixed $`P`$. Its remaining eligible split reductions still have positive prime density and give the other lower bound.

In particular take $`B=\phi=(1+\sqrt5)/2`$. Both native rates on the surviving list are at least $`I(\log\phi)/\log2>1/2`$. Indeed $`v^2=1/\phi>8/13`$ in the formula for $`I`$. The first three terms $`v^2/2+v^4/12+v^6/30`$ already exceed $`347/1000>(\log2)/2`$, and all later terms are positive. Thus both restricted prime means are exactly $`X^{-1+o(1)}`$. Only the removed roots can prevent a fixed power saving in the full second moment.

### Lowering the multiplicative-order requirement for distinct sums

The distinct-sum formula (3) continues to hold if $`S_p`$ includes **every multiplier of order at least $`n`$**. At this lower order cutoff, the exact-partition conclusion still holds with a unique irreducible unit polynomial, allowing roots of unity. For $`0<\delta<1/(5\log2)`$ the unique lift is nontorsion. Consequently for each fixed $`0<\delta<\eta_{\rm supp}`$ at most $`X^{2\delta+o(1)}`$ primes in the dyad have an order-at-least-$`n`$ multiplier with $`Y_p(x)\le p^\delta`$. For each $`\delta>\eta_{\rm supp}`$ such primes have positive lower density, already at the published higher order cutoff. Strictness at $`\delta=\eta_{\rm supp}`$ is unnecessary.

Indeed enlarge the list to include every cyclotomic polynomial of degree below $`n`$, at most $`2n^2`$ entries. The unmarked second-moment argument now has no cyclotomic common factor to count. For the new marked roots the distinct-endpoint comparison still costs $`X^{-1+o(1)}`$. Their native supports satisfy $`Y_n(\Phi_j)\ge e^{n/5}`$: at a reduced root of order at least $`n`$ the first $`n`$ complex powers are distinct roots of unity, and the entropy bound for such sets applies. Thus their contribution to (3) is bounded by $`X^{-s/(5\log2)+o(1)}+X^{-1+o(1)}`$, which is absorbed since $`\eta_{\rm supp}<1/4<1/(5\log2)`$. The proof of exact partition lifting and pairwise uniqueness works with the enlarged list. At a smaller support than $`e^{n/5}`$ an exact lift cannot be cyclotomic. If $`\delta<\eta_{\rm supp}`$, a nontorsion exact lift would also have too many sums, since $`Y_n(P)\ge2^{n\eta_{\rm supp}}`$. The fixed splitting-prime lower bound proves the positive-density direction. [Entropy of subsets of distinct roots of unity](../2026-12-11/an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md)

### A smaller exceptional set for small support

For $`0<\delta\le1/(16\log2)`$ the number of exceptional primes for exact nontorsion lifting is at most $`X^{(\log_2 3)\delta+o(1)}`$ already at the lower order cutoff $`n`$. This uses two additional properties of the ordinary binary sumset. At every sufficiently large prime a root of order at least $`n`$ with $`Y_p(x)<e^{n/16}`$ has a nontorsion unit mark of measure below $`e^{7/25}`$ and degree below $`n`$. Also for the native set $`S`$ of $`K_P`$ subset sums, the difference set satisfies $`|S-S|\le K_P^{\log_2 3}`$. [All-prime marking at this threshold](../2026-12-15/the-ordinary-subset-sum-determinant-at-a-reducing-prime.md#an-exponential-count-outside-a-short-list-at-every-prime) · [Difference-set bound for binary cubes](../../research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md#how-many-signed-differences-a-binary-support-can-have)

Indeed $`p^\delta<e^{n/16}`$ here for odd $`p`$. Use the fixed bounded-measure list containing all possible marks and exact lifts. For $`K_P>2(2X)^\delta`$ the excess probability in the representative experiment is at least $`1/(2Y_p(x))`$ whenever $`Y_p(x)\le p^\delta`$, so these failures cost at most $`X^{\delta+o(1)}`$ primes. For smaller $`K_P`$ represent every nonzero difference in $`S-S`$ by one signed polynomial. Failure of injectivity makes at least one of these differences zero at the reduced root. Its nonzero resultant with $`P`$ has the bound used in (2). The cost for this $`P`$ is $`X^{(\log_2 3)\delta+o(1)}`$, and the list has subpower size. The same argument holds on the marked locus at any fixed $`\delta<1/\log_2 3`$. For the stated small-$`\delta`$ result the all-prime mark ensures that every small-support multiplier belongs to that locus.

## A range of moments that already has the uniform-endpoint exponent

Let $`L(X)=(\log\log\log X/\log\log X)^3`$ at sufficiently large $`X`$. For every fixed $`0<\kappa\le9/(4\log2)`$, take $`s_X=1+\kappa L(X)`$. Unconditionally,

~~~math
 \frac{\log A_{s_X}(X)}{(s_X-1)\log X}\longrightarrow-1,\qquad
 \frac{\log\!\left(
   \dfrac{\sum_{X\lt p\le2X}\sum_{x\in S_p}Y_p(x)^{-s_X}}
         {\pi(2X)-\pi(X)}\right)}{(s_X-1)\log X}\longrightarrow-1 .
~~~

Thus the exponent for uniform endpoints is attained on a specified shrinking scale. Extending it to any one fixed $`s>1`$ near one would prove a positive gap.

For fixed $`B`$, Louboutin's asymptotic degree bound gives $`\log M(P)\ge(9/4-o(1))L(X)`$ throughout the list, using finiteness at bounded degree and ultimately decreasing $`(\log\log d)/\log d`$. Since $`I(H)/H\to1`$ as $`H\downarrow0`$, every listed $`c_n(P)`$ is at most $`\exp(-(9/4-o(1))nL(X))`$. To sum this estimate at the required precision, first use only degrees $`d\le4nL(X)`$. Their number is $`\exp(o_B(nL(X)))`$ by the census at this smaller cutoff. For $`4nL(X)<d<n`$ instead use $`c_n(P)\le2^{-d}`$ by the first $`d`$ independent powers. At each degree the census costs $`\exp(o_B(d))`$, uniformly here. The factors $`d`$ for the number of reduced roots and $`n`$ for the number of degrees are negligible. This bounds the entire marked contribution to either moment by $`X^{-(9/(4\log2)-o_B(1))L(X)}`$, using (2) and its distinct-representative version. The Lipschitz constants stay bounded. [Louboutin's asymptotic constant, reviewed by Dubickas](https://www.numdam.org/item/JTNB_1998__10_2_301_0.pdf#page=3)

On the complement, Hölder bounds both moments by $`(n+1)^{2-s_X}U_2^{s_X-1}`$, with $`n`$ replaced by its maximum on the dyad. The factor $`n+1`$ has negligible logarithm compared to $`L(X)\log X`$. Let $`B`$ range over arbitrarily large fixed constants after taking the upper limit, so that $`I(\log B)/\log2`$ tends to one. The matching lower estimate is $`|S_p|p^{-s_X}`$ at each prime. This proves both limits. For the distinct-sum limit the same proof allows all orders at least $`n`$, by the cyclotomic support bound above.

## One cusp coefficient involving only the original bits

The second moment also has a holomorphic realization with a nonnegative single coefficient. At $`x`$ write $`a=(1,x,\ldots,x^{n-1})`$, $`m=2n`$ and $`W_x=(a,-a)^\perp\subset\mathbb F_p^m`$ for the ordinary dot product. For any hyperplane $`W`$ put

~~~math
  T_W(z)=\sum_{\substack{v\in(2\mathbb Z+1)^m\\v\bmod p\in W}}q^{\|v\|_2^2},
        \qquad q=e^{2\pi i z}.
~~~

Let $`O`$ be the orthogonal group of the standard quadratic form over $`\mathbb F_p`$ and put $`g_x=T_{W_x}-\mathbb E_{u\in O}T_{uW_x}`$, with uniform $`u`$. The form $`J_p=\sum_{x\in S_p}g_x^2`$ is cuspidal of weight $`2n`$ and trivial character on $`\Gamma_0(16p^2)`$. Its coefficient at $`4n`$ satisfies

~~~math
      16^{-n}[q^{4n}]J_p\ge0,\qquad
      \left|16^{-n}[q^{4n}]J_p-\sum_{x\in S_p}c_p(x)^2\right|
                      \ll n/p .
~~~

In particular its normalized prime mean has exponent $`-2\eta`$ in base $`X`$. A power saving in that mean would prove exponential growth of ordinary subset sums.

For the transformation law impose odd coordinates by inclusion and exclusion on even-coordinate conditions. Each resulting lattice contains $`2p\mathbb Z^m`$. With twice the dot product its determinant is $`2^m`$ times a square, and its theta series has weight $`n`$ on $`\Gamma_0(16p^2)`$ with character determined by $`(-1)^n`$. Replacing $`W_x`$ by $`uW_x`$ gives the same genus term by term. At $`p`$ lift $`u`$ to an integral $`p`$-adic isometry, and at all other primes the lattices coincide locally, including the conditions at two. Thus the differences of the theta series are cuspidal. Squaring removes the common quadratic character. [Original odd-coordinate theta series](../2026-12-15/the-first-coefficient-of-a-modular-form-for-cyclic-subset-collisions.md) · [Orthogonal averaging and the local lift](a-prime-mean-of-one-modular-fourier-coefficient-for-the-first-drop.md#isolating-the-coefficient-of-a-cusp-form)

Every odd vector has squared norm at least $`m`$. At equality its coordinates are signs, and writing them as $`2u_i-1`$ recovers two ordinary binary words. Hence $`[q^m]T_{W_x}=4^n c_p(x)`$. Write $`v_x`$ for the corresponding normalized coefficient of the orbit average. Each sign vector has nonzero norm $`m\bmod p`$ for large $`p`$. Its orbit is the full sphere of that norm by Witt's theorem, of size $`p^{m-1}+O(p^{m/2})`$ by quadratic Gauss sums. The intersection of a hyperplane with the sphere has at most $`2p^{m-2}`$ points by the polynomial root bound. Thus $`0\le v_x\ll1/p`$ uniformly. Since all lower coefficients vanish, $`16^{-n}[q^{4n}]J_p=\sum_x(c_p(x)-v_x)^2`$. Use $`\sum_x c_p(x)\le n+1`$ and $`|S_p|\le p`$ to get the stated error.

Restricting the defining sum of $`J_p`$ to $`x\in S_p^{>\phi}`$ gives another cusp form of the same weight and level. The identical coefficient comparison has error $`O(n/p)`$, since the summands in the first-moment bound are nonnegative. The golden-ratio estimate therefore bounds the prime mean of this normalized nonnegative coefficient by $`X^{-1+o(1)}`$. The cusp forms indexed by the removed roots give the entire remaining contribution for the positive-gap question.
