# How many exceptional multipliers come from power preimages?

Fix a monic irreducible polynomial $`P\in\mathbb Z[X]`$ of degree $`d`$ whose roots are nontorsion units. Put $`H=\log M(P)`$. Fix $`C,A>0`$ with $`CH<1`$. Call $`y\in\mathbb F_p^\times`$ exceptional here if it has order at least $`(\log_2 p)^2`$ and there is **no** integer polynomial of degree at most $`C\log p`$ and coefficient height at most $`(\log p)^A`$ whose value on every lift of $`y`$ is $`p\bmod p^2`$. [The marked polynomial criterion](a-single-polynomial-detects-the-marked-obstruction-modulo-p-squared.md).

For a sufficiently small positive $`c=c(P,C,A)`$, put $`B=\lfloor c\log X/\log\log X\rfloor`$. For $`X\le p\le2X`$ let $`Y_p`$ be the set of eligible $`y`$ satisfying $`P(y^b)=0\bmod p`$ for at least one $`1\le b\le B`$. The following estimates concern this explicit subset of exceptional multipliers.

* The dyadic prime mean of $`|Y_p|`$ is $`\Theta_P(B)`$ as $`X\to\infty`$.
* For every fixed $`\delta>0`$ and all sufficiently large $`X`$, at least $`X/(\log X)^{1+\delta}`$ primes in the dyad have

```math
         |Y_p|\ \ge\ \log X\,\exp\left(c_{P,\delta}
                  \frac{\log\log X}{\log\log\log X}\right)
```

for some $`c_{P,\delta}>0`$. The threshold for $`X`$ can also depend on $`C,A`$. In particular, if Lehmer fails, such primes occur for every fixed pair of certificate budgets $`C,A`$. The first estimate bounds only the residues obtained from this fixed $`P`$ and its power preimages. A different source could contribute other exceptions. The fixed-primorial argument gives a complementary positive-density conclusion for each prescribed constant multiple of $`B`$. [Fixed primorials](how-many-small-ramified-fields-represent-residues-at-one-prime.md#how-many-arbitrary-exceptions-the-equivalence-permits).

Consequently one may allow up to $`(\log p)(\log\log p)^J`$ exceptional multipliers at each tested prime, for any fixed $`J\ge0`$. One may also omit $`o(X/(\log X)^{1+\delta})`$ primes along an unbounded sequence of dyads, for any fixed $`\delta>0`$. Existence of fixed certificate budgets covering all remaining eligible residues is still equivalent to Lehmer. The forward direction is the original uniform criterion. If Lehmer fails, first fix $`P`$ for those budgets. The second estimate then exceeds both allowances in every sufficiently large dyad.

## A common lift for all short polynomials

At the primes under consideration $`p\nmid b\,\mathrm{disc}(P)`$ for large $`X`$. Since the roots of $`P`$ are units, $`P(X^b)`$ is squarefree modulo $`p`$. Let $`Q`$ be the monic irreducible factor over the rationals that vanishes at $`y`$. Its degree is at most $`bd`$ and $`\log M(Q)\le H`$. Let $`\beta`$ be any root. If an integer polynomial $`F`$ in the indicated budgets vanishes at $`y\bmod p`$ but $`F(\beta)\ne0`$, its norm is a nonzero integer divisible by $`p`$ and satisfies

```math
  \log |N(F(\beta))|
      \le bd\log((1+C\log p)(\log p)^A)+CH\log p\lt\log p.
```

The strict inequality follows from $`CH<1`$ by choosing $`c`$ small. Thus $`Q\mid F`$. Hensel lifting the simple root of $`Q`$ gives one residue modulo $`p^2`$ at which **all** such $`F`$ vanish. This proves the asserted inclusion in the exceptional set.

## The average number of preimages

Set $`K=\mathbb Q(\alpha)`$ for one root $`\alpha`$ of $`P`$, and let $`h_K>0`$ be the least positive absolute logarithmic Weil height in $`K^\times`$, which exists by Northcott finiteness. Every rational irreducible factor of $`P(X^b)`$ has a root $`\beta`$ with $`\beta^b=\alpha`$, by conjugacy. If $`e=[K(\beta):K]`$, the norm of $`\beta`$ to $`K`$ is $`\beta^e`$ times a root of unity. This gives $`e h(\alpha)/b\ge h_K`$. Since each factor has degree $`ed`$, the number of factors is at most $`h(\alpha)/h_K`$, independently of $`b`$.

For the root field $`E`$ of one such factor of degree $`d'`$, Mahler's discriminant inequality gives $`\log|\Delta_E|\le d'\log d'+2(d'-1)H`$. Apply the Chebotarev Brun–Titchmarsh bound to the identity extension $`E/E`$. It counts prime ideals of $`E`$ of norm at most $`2X`$ by $`O(X/\log X)`$ with an absolute constant, once $`\log X`$ exceeds a sufficiently large absolute multiple of $`1+\log|\Delta_E|+d'\log(2d')`$. This holds for all $`b\le B`$ after decreasing $`c`$. Each of the distinct linear factors modulo $`p`$ gives a different prime ideal of norm $`p`$, since the reduction is squarefree. Summing the prime-ideal bound over the bounded number of fields for each $`b`$ gives the asserted upper mean. [Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/1606.09238#page=3).

For the lower mean, the primes admitting a root $`x_0`$ of $`P`$ have positive limiting proportion, and the order of every such root exceeds $`(\log_2 p)^2`$ outside $`O_P((\log X)^4)`$ primes in the dyad. For the latter estimate count prime divisors of the product of the nonzero norms of $`\alpha^j-1`$ for $`j\le(\log_2(2X))^2`$. On a fixed positive proportion of the dyadic primes admitting roots, there are $`\gg_P B`$ exponents $`b\le B`$ coprime to $`p-1`$, by the earlier prime-average sieve. Their distinct $`b`$th roots of $`x_0`$ have the order of $`x_0`$. This proves the lower bound. [Coprime-exponent sieve and prime averages](how-often-is-an-affine-almost-invariant-vector-exceptionally-stable.md#a-prime-average-criterion-for-lehmer).

## The prime mean through every fixed power of the logarithm

The arithmetic preimage count has the same order at longer exponents. Fix $`A_0>0`$ and take any integer $`1\le B\le(\log X)^{A_0}`$. Count each residue $`y`$ just once, requiring it to be eligible and $`P(y^b)=0\bmod p`$ for some $`b\le B`$. Its dyadic prime mean is $`\Theta_{P,A_0}(B)`$, uniformly in $`B`$. An application at these longer lengths requires a separate reason why the roots are exceptional for the test in question. The short-polynomial norm bound above applies in its stated range.

For $`s\ge1`$ take one root field $`E=\mathbb Q(\beta)`$ of $`P(X^s)`$, choosing $`\beta^s=\alpha`$ as above. For each $`t`$ put $`K_t=K(\zeta_t)`$, which is abelian over the fixed $`K=\mathbb Q(\alpha)`$. With $`e=[K_t(\beta):K_t]`$, the nontorsion norm of $`\beta`$ to $`K_t`$ has height $`e h(\alpha)/s`$. The uniform positive lower bound on nontorsion heights in abelian extensions of $`K`$ gives $`e\gg_P s`$. Using $`[E:\mathbb Q]\le ds`$ and $`[K_t:\mathbb Q]\ge\varphi(t)`$ yields

```math
                    [E(\zeta_t):E]\gg_P\varphi(t).
```

The same estimate includes $`t=1`$. [Amoroso and Zannier, relative height bound, Theorem 1.1](https://iris.unito.it/retrieve/5b05af7c-a919-4761-8619-e3353b682320/AbelianoLMS2.pdf#page=2).

Write $`S_p(t)`$ for the number of roots of $`P\bmod p`$ which are $`t`$th powers in $`\mathbb F_p^\times`$ if $`t\mid p-1`$, and set $`S_p(t)=0`$ otherwise. For every $`s\mid t`$ and every prime in the dyad, the $`S_p(t)`$ roots give $`sS_p(t)`$ distinct roots of $`P(X^s)`$ when $`t\mid p-1`$. Each supplies a distinct degree-one prime in its root field, split completely in $`E(\zeta_t)/E`$. Indeed $`p\equiv1\bmod t`$, and squarefree reduction identifies each linear factor with a prime ideal. There are $`O_P(1)`$ fields counted with their irreducible factors by the norm argument above.

The extension $`E(\zeta_t)/E`$ is abelian. Its characters have finite conductor dividing $`tO_E`$. To see this, extend each character from the Galois subgroup of $`(\mathbb Z/t)^\times`$ to a Dirichlet character of that group. Frobenius on $`\zeta_t`$ raises it to the ideal norm. The pulled-back character is trivial on a principal ideal generated by a totally positive element congruent to one modulo $`tO_E`$, since its norm is one modulo $`t`$. This is precisely the ray-class conductor bound, with infinite places included in the ray modulus. [Milne, *Class Field Theory*, conductor and ray class fields](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=167).

Set $`Y=c_{P,A_0}\log X/\log\log X`$ for a sufficiently small positive constant. The identity-class estimate of Thorner and Zaman applies to the abelian extension with base $`E`$, uniformly for $`t\le B`$ and $`s\le Y`$. The log discriminant of $`E`$ and the degree times its log degree are both $`O_P(s\log(2s))`$. The log of the largest conductor norm is at most $`ds\log t`$. Thus the sum of all three parameters is within the required small absolute multiple of $`\log X`$. It follows that the dyadic prime mean of $`S_p(t)`$ is $`O_{P,A_0}(1/(s\varphi(t)))`$ for **every** divisor $`s\mid t`$ with $`s\le Y`$. [Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/1606.09238#page=3).

For fixed $`b,p`$ write $`g=\gcd(b,p-1)`$. A root $`x`$ has either zero preimages under the $`b`$th power or exactly $`g`$. In the second case it is a $`t`$th power for every $`t\mid g`$, and $`\sum_{t\mid g}\varphi(t)=g`$. Therefore the total number of preimages is at most $`\sum_{t\mid b}\varphi(t)S_p(t)`$. Summing over $`b\le B`$ and taking prime means bounds the count by

```math
                O_{P,A_0}\left(B\sum_{t\le B}\frac1{t\,s(t)}\right)
```

for any eligible choice of the divisor $`s(t)`$. Write $`t=uv`$, where $`v`$ is the full part supported on primes at most $`Y`$. If $`v\le Y`$, take $`s(t)=v`$. The resulting reciprocal sum is at most $`\zeta(2)\prod_{Y<\ell\le B}(1-1/\ell)^{-1}=O_{A_0}(1)`$ by Mertens' theorem. When $`v>Y`$, write $`R=\log(2B)`$. For large $`X`$, $`R^2\le Y`$. A prime factor of $`v`$ at least $`R`$ is itself eligible. Otherwise multiply its prime factors, with multiplicities, until the product first reaches $`R`$. This gives $`R\le s(t)\le Y`$. The remaining reciprocal sum is at most $`\sum_{t\le B}1/(tR)=O(1)`$, proving the upper mean.

For the lower bound, the dyadic root primes have a limiting positive proportion $`\rho_P`$. For any fixed large $`z`$, the upper dyadic mean over all primes of $`\sum_{\ell\mid p-1,\,\ell>z}1/\ell`$ is $`O(1/z)`$ by Brun–Titchmarsh up to $`\sqrt X`$, with vanishing contribution beyond it. Take $`z`$ large enough depending on $`P`$. Markov's inequality leaves a positive fraction of root primes on which that sum is at most one quarter of $`V_z=\prod_{\ell\le z}(1-1/\ell)`$. A fixed wheel gives $`BV_z+O_z(1)`$ exponents $`b\le B`$ avoiding every prime up to $`z`$. At most $`BV_z/4`$ of these can have another prime divisor of $`p-1`$. Thus $`\gg_P B`$ exponents are coprime to $`p-1`$, with $`b=1`$ sufficient for bounded $`B`$. Removing primes where any root of $`P`$ has order at most $`\max(B,(\log_2(2X))^2)`$ costs only $`(\log X)^{O_{P,A_0}(1)}`$ primes by the earlier norm product. The surviving exponents yield distinct eligible preimages of a single root, as required.

## Many branches at the same prime

Take $`m=\prod_{\ell\le\eta\log\log X}\ell`$ over primes, for a fixed sufficiently small $`\eta>0`$. Its logarithm is $`(\eta+o(1))\log\log X`$ by the prime number theorem. The splitting field $`L`$ of $`P(X^m)`$ is obtained by adjoining $`\zeta_m`$ and an $`m`$th root of each of the $`d`$ conjugates to the fixed splitting field of $`P`$. Its degree $`D`$ is $`O_P(m^{d+1})`$. Only primes dividing $`m\,\mathrm{disc}(P)`$ can ramify, by differentiating $`P(X^m)`$ and using $`P(0)=\pm1`$. The local different bound at a prime $`\ell`$ with ramification index $`e_\ell`$ gives $`v_\ell(\Delta_L)/D\le1+v_\ell(e_\ell)\le1+v_\ell(D)`$, since the field is Galois. Consequently $`|\Delta_L|^{1/D}\le D\prod_{\ell\mid m\,\mathrm{disc}(P)}\ell\ll_P Dm`$.

Effective Chebotarev now gives $`(1+o(1))X/(D\log X)`$ completely split primes in the dyad. In detail, the Lagarias–Odlyzko estimate with Stark's exceptional-zero bound applies for $`\log X\ge10D(\log|\Delta_L|)^2`$. For the identity class its absolute error up to $`u=X,2X`$ is bounded by an absolute constant times $`\mathrm{li}(u^\beta)/D+u\exp(-c_0\sqrt{\log u/D})`$, where $`1-\beta\gg1/\max(|\Delta_L|^{1/D},\log|\Delta_L|)`$. Taking $`\eta<1/(10(d+2))`$ makes both errors $`o(X/(D\log X))`$. Also impose $`\eta<\delta/(2(d+1))`$. [Kurlberg, Luca and Shparlinski, Lemma 2](https://kurlberg.github.io/eprints/FixPoint_x%5Ex.pdf#page=6).

Discard the preceding order exceptions and the primes with $`\omega(p-1)>6\log\log X`$, where $`\omega`$ counts distinct prime divisors. The latter cost $`O(X(\log X)^{1-6\log2})`$, since $`\sum_{j\le2X}2^{\omega(j)}=O(X\log X)`$ by divisor counting. The discarded primes are $`o(X/(D\log X))`$, so at least $`X/(\log X)^{1+\delta}`$ primes remain. At each such prime, fix a root $`x_0`$ of $`P`$. The field splitting ensures $`m\mid p-1`$ and $`x_0`$ is an $`m`$th power.

For each divisor $`t\mid m`$, choose $`u\le B/t`$ coprime to $`p-1`$ and put $`b=tu`$. There are exactly $`t`$ solutions of $`y^b=x_0`$ in $`\mathbb F_p^\times`$. Each has order at least that of $`x_0`$ and the sets for different $`b`$ are disjoint since $`B\lt\mathop{\mathrm{ord}}(x_0)`$. We recover $`t=\gcd(b,p-1)`$, so the exponent sets for different divisors are disjoint as well.

Uniformly in $`t`$, the number of admissible $`u\le U=B/t`$ is $`\gg U/\log\log\log X`$. For clarity, sieve out the divisors of $`p-1`$ up to $`z=16\log\log X`$, with wheel density $`V=\prod_{\ell\mid p-1,\,\ell\le z}(1-1/\ell)\gg1/\log z`$ by Mertens' theorem. This leaves $`UV+O(2^{\pi(z)})`$ choices. For each larger prime divisor $`\ell`$, at most $`UV/\ell+O(2^{\pi(z)})`$ of these multiples of $`\ell`$ remain. Their reciprocal sum is at most $`6/16`$. The accumulated error is $`(\log X)^{o(1)}=o(UV)`$ even at $`t=m`$. Summing the $`t`$ choices of root over these exponents gives $`|Y_p|\gg B\tau(m)/\log\log\log X`$. Since $`\log\tau(m)=\pi(\eta\log\log X)\log2`$, the asserted bound follows.

## Which rational changes of variable preserve small measure?

A height bound for points on curves limits attempts to replace the powers by other rational correspondences. Suppose $`\alpha,\beta\ne0`$ are algebraic numbers, at least one nontorsion, of degrees $`d_1,d_2`$ and logarithmic Mahler measures $`H_1,H_2`$. Let a rational irreducible plane curve of degree $`e`$ through this pair meet the torus. Put $`e'=\max(e,16)`$. If

```math
   \frac{H_1}{d_1}+\frac{H_2}{d_2}
      \lt\frac{1.2\cdot10^{-16}}{e}
              \frac{(\log\log e')^{11}}{(\log e')^{13}},
```

then the curve in the torus is a union of Galois-conjugate translates of a subtorus by torsion points. Its Laurent equation is a monomial unit times $`\Phi_q(X^aY^b)`$ for a primitive integer pair $`(a,b)`$. Indeed the left side bounds $`h(1:\alpha:\beta)`$ from above. Pontreau's Theorem 2 bounds that height from below by the right side on every rationally irreducible curve which is not a torsion curve. Rational irreducibility groups the parallel geometric translates in one cyclotomic orbit. [Pontreau, Theorem 2](https://www.impan.pl/shop/en/publication/transaction/download/product/82160#page=2).

In particular, the graph of a nonconstant rational function $`Y=f(X)`$ satisfying the inequality has $`\varphi(q)|b|=1`$ by its degree in $`Y`$, hence $`f(X)=\pm X^j`$ for a nonzero integer $`j`$. Among rational Möbius transformations only $`\pm X`$ and $`\pm X^{-1}`$ survive at bounded total measures and sufficiently large degree, even when the coefficients of the transformation vary.
