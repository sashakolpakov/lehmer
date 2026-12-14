# When collisions at two prime roots force growth at every preimage

For a prime $p$, put $n=\lceil\log_2p\rceil$ and $a=\lfloor\log_2n\rfloor$. Let $z$ have order at least $n$ in $\mathbb F_p^\times$. Write $Y_t(y)$ for the number of distinct binary sums of $1,y,\ldots,y^{t-1}$. A collision means $Y_t(y)<2^t$. Let $D_t(y)$ be the largest number of positions on which every binary sum is distinct, so $Y_t(y)\ge 2^{D_t(y)}$.

**Suppose two distinct $`q`$th roots of $z$ both have a collision at width $a$, where $q$ is prime and $(\log(2a))^4<q\le a$.** At every sufficiently large $p$, every $y$ satisfying $y^s=z$ with $1\le s\le a$ obeys
```math
                        D_t(y)\ge\frac{qt}{8a}
                  \qquad(1\le t\le a).                                \tag{1}
```
In particular if $q\ge\kappa a$, all these preimages have at least $2^{\kappa t/8}$ ordinary subset sums at every prefix. Exponents $s$ range over composites as well as primes, whether or not all $s$ roots exist. The two-root hypothesis only asks for one collision at each root, and their colliding words may be different.

There is also a converse to the construction of quadratically many slow preimages of one residue. Define
```math
 B_a(z)=\#\{(s,y):1\le s\le a,\ y^s=z,\ Y_a(y)<2^a\}.
```
If $B_a(z)\ge\varepsilon a^2$ for fixed $\varepsilon>0$, every such preimage at every sufficiently large prime satisfies $D_t(y)\ge c_\varepsilon t$ for all $1\le t\le a$. The constant is independent of the center. More quantitatively, for sufficiently small $\tau>0$ and all sufficiently large $p$, uniformly in both parameters,
```math
 \min_{s\le a,\ y^s=z,\ 1\le t\le a}\frac{D_t(y)}t<\tau
 \quad\Longrightarrow\quad
 B_a(z)\ll a^2\exp\!\left[-\frac1{30}
       \sqrt{\log(1/\tau)\log\log(1/\tau)}\right].                     \tag{2}
```
Here and below the preimage indices are positive. The count uses the absolute scale $a^2$. The number of roots actually present in the field can be smaller. [Quadratic construction from a slow source](quadratically-many-slow-multipliers-at-the-natural-prime-width.md)

## What a single short collision gives every root

Fix one place of the algebraic closure above $p$. Suppose $y_0^r=z$ with $1\le r\le a$ and $Y_v(y_0)<2^v$ for some $v\le a$. Trim a nonzero signed difference attaining this collision to get a monic polynomial with constant coefficient $\pm1$. One of its roots $\theta$ reduces to $y_0$ at the chosen place. Then $\theta$ is a unit of degree less than $v$, its maximum conjugate modulus is strictly less than two by geometric summation, and its log Mahler measure is at most $(\log a)/2$ by the coefficient two-norm bound. It is nontorsion since its reduction has order at least $n$, whereas a root of unity of degree below $a$ has order at most $2a^2$. Put $\gamma=\theta^r$ and $d=[\mathbb Q(\gamma):\mathbb Q]<v$. We claim that every $s,y,t$ in (1) satisfies
```math
                       D_t(y)\ge\frac{t}{4d(r+1)}.                     \tag{3}
```

If $Y_a(y)=2^a$, all its prefixes are dissociated. Otherwise lift $y$ by the same procedure to a unit $\beta$. Every signed relation of width at most $a$ at $y$ holds at $\beta$, since a nonzero norm would be divisible by $p$ and bounded by $a^a\exp(a(\log a)/2)<p$. In addition $\beta^s=\theta^r$. If their difference were nonzero, its norm in $\mathbb Q(\beta,\theta)$ would be divisible by $p$. For degrees $d_1,d_2$ and logarithmic Mahler measures $H_1,H_2$ of the two lifts the logarithm of its absolute norm is at most
```math
               d_1d_2\log2+s d_2H_1+r d_1H_2
                         \le a^2(\log2+\log a)<\log p .
```
These inequalities hold uniformly for sufficiently large $p$, because $n\ge2^a$. [Exact transfer of binary relations](the-exact-binary-count-at-all-but-one-prime-root-of-a-residue.md#lifting-a-collision-at-a-root)

Let $K=\mathbb Q(\gamma)$. In its unit group modulo roots of unity, write the class of $\gamma$ as $m$ times a primitive vector. Thus $\gamma=\zeta\gamma_0^m$ with $\zeta$ torsion and $\gamma_0$ a unit of $K$. A homomorphism of the unit group to $\mathbb Z$ takes $\gamma$ to $m>0$. With $e=[K(\beta):K]$, the relative norm of $\beta^s=\gamma$ gives $s\mid em$, hence $e/s\ge1/m$. Put $R=\max_\sigma|\sigma\gamma|$. By the house bound at $\gamma_0$, $\log R\ge m(\log2)/(4d)$; multiplication by a root of unity preserves each conjugate modulus. Also $1<R<2^r$. For $g=\lceil(\log2)/\log R\rceil$ it follows that
```math
              mg\le m+4d\le 4d(r+1).
```
[Dimitrov's Schinzel–Zassenhaus theorem](https://annals.math.princeton.edu/articles/22975)

Partition the first $t$ positions by their exponent modulo $s$. Of the $s$ classes, the first $e$ contain at least $te/s$ sites in total because their lengths are the largest. In each retain the first site and every $`g`$th site thereafter, skipping empty classes. The resulting coefficient sums in powers of $\gamma$ have distinct values. Indeed at an embedding with modulus $R$ the largest term of a nonzero difference strictly exceeds the sum of all smaller moduli when the ratio is $R^g\ge2$. Across these $e$ classes, $1,\beta,\ldots,\beta^{e-1}$ are independent over $K$. Their retained sites are therefore jointly dissociated. There are at least $te/(sg)\ge t/(mg)$, which proves (3) after reduction.

By the prime-root product theorem, if two distinct $`q`$th roots collide then $z$ itself has a collision at width $\lceil a/q\rceil$. Indeed the existence of two roots gives all $q$ roots, and otherwise the class product would be $2^a$ at all but at most one. Take $r=1$ and $d<\lceil a/q\rceil$, so $d\le a/q$. Equation (3) proves (1). [Prime-root product theorem](the-exact-binary-count-at-all-but-one-prime-root-of-a-residue.md)

## Passing to shorter widths

There is an absolute $w_0$ such that the prime-root product theorem also holds at every intermediate width $w_0\le w\le a$, with a prime $q$ satisfying $(\log(2w))^4<q\le w$ and a center of order at least $n$. The same proof works: collision lifts have degree below $w$ and log measure at most $(\log w)/2$, while all norm comparisons and the exclusion of torsion follow from the ambient width $a$. If a lift contained $\zeta_q$, the relative height bound over $\mathbb Q(\zeta_q)$ would give
```math
            H\ge c(q-1)
                       \left(\frac{\log\log(5w)}{\log(2w)}\right)^3 .
```
This exceeds $(\log w)/2$ in the indicated range once $w\ge w_0$. With this exclusion, common $`q`$th powers and prime-degree irreducibility give the same result for labeled partitions. Thus among the $q$ preimages of each center, at most one can collide at width $w$ while its $`q`$th power has no collision at width $\lceil w/q\rceil$. We will only apply this statement above $w_0$. [Relative height bound, Theorem 1.1 bis](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0.pdf#page=16) · [Prime-degree argument](the-exact-binary-count-at-all-but-one-prime-root-of-a-residue.md#identifying-the-coset-and-its-entire-partition)

The following quantitative statement produces a short relation for the center. There exist absolute $C,M_0,p_0$ such that for all $M\ge M_0$ and all primes $p\ge p_0$,
```math
 B_a(z)>Ca^2\exp\!\left[-\frac19\sqrt{\log M\log\log M}\right]
 \quad\Longrightarrow\quad
 \begin{gathered}
  y_0^r=z,\qquad 1\le r\le M,
  \\ Y_v(y_0)<2^v,\qquad v\le\min(a,\lceil M^{3/2}\rceil)
 \end{gathered}                                                        \tag{4}
```
for some $y_0,r,v$. In particular the single algebraic unit $\gamma=\theta^r$ in the proof of (3) then has degree at most $M^{3/2}$ and works simultaneously for every colliding preimage.

Fix a real $M>w_0$ sufficiently large, put $\delta=M^{-1/2}$, and restrict first to $\delta a\le s\le a$. Start at $r=s$, and while $r>M$ take its largest prime factor $q$. Put $d_0=s/r$ and $w=\lceil a/d_0\rceil$, so $r\le w\le2r/\delta$. Allow a step when
```math
            q>B=\exp\!\sqrt{\log M\log\log M},\qquad
                          q>(\log(4r/\delta))^4 .                     \tag{5}
```
Then replace $r$ by $r/q$ and $y^{d_0}$ by $y^{d_0q}$. Their widths satisfy $\lceil w/q\rceil=\lceil a/(d_0q)\rceil$. Each center down this list has order at least that of $z$. If $q$ divides $p-1$, the nonempty $q$-fibers are full. At this step at most $s/q$ original preimages can lose a collision: there are at most $s/(d_0q)$ possible centers, at most one exceptional $`q`$th root per center, and at most $d_0$ choices of original root above it. If $q$ does not divide $p-1$, all preimages for this $s$ together number at most $s/q$, since $\gcd(s,p-1)\le s/q$.

Except for the pairs counted below, any original collision therefore reaches a collision at a preimage of residual index $r\le M$. That collision has width $v=\lceil ar/s\rceil$, and its unit $\gamma$ from (3) has degree $d<v$, hence $d\le r/\delta\le M/\delta$. One such collision gives, at **all** preimages and all widths $t\le a$,
```math
                       D_t(y)/t\ge\delta/(4M(M+1)).                   \tag{6}
```

## Counting the pairs removed in the descent

The indices $s<\delta a$ account for at most $\delta^2a^2$ pairs. All exceptional choices at allowed steps together cost at most
```math
  \sum_{q>B}\frac1q\sum_{s\le a}s\,v_q(s)
      \le a^2\sum_{q>B}\frac{1}{q(q-1)}\ll a^2/B .
```
Here $v_q$ is the prime valuation. The estimates count an index with fewer actual roots at most as often as if all $s$ occurred.

If (5) fails with $q\le B$, then $s$ has a divisor $r>M$ all of whose prime factors are at most $B$. The total weight of multiples of any $r$ is $`\sum_{s\le a,\,r\mid s}s\le a^2/r`$. Writing $P^+(r)$ for its largest prime factor, the reciprocal tail satisfies
```math
 \sum_{r>M,\,P^+(r)\le B}\frac1r
 \le M^{-\sigma}\prod_{\ell\le B}(1-\ell^{\sigma-1})^{-1},
               \qquad \sigma=\frac{\log\log M}{8\log B},
```
with the product over primes. The logarithm of the Euler product is $O(B^\sigma\log\log(3B))$, by the prime harmonic sum bound and $\sigma\le1/2$. Since $B^\sigma=(\log M)^{1/8}$, the tail is at most $\exp(-\sqrt{\log M\log\log M}/9)$ for sufficiently large $M$.

If (5) fails with $q\le(\log(4r/\delta))^4$, take dyadic blocks $U<r\le2U$, starting at $U=M$. Throughout a block the largest prime is at most $C(\log U)^4$ for an absolute $C$. The same Euler product with $\sigma=1/8$ has logarithm $O((\log U)^{1/2})$, even by summing $j^{-7/8}$ over all integers up to $C(\log U)^4$. Its reciprocal tail on this block is $O(U^{-1/9})$, and the dyadic sum is $O(M^{-1/9})$.

Together the three error bounds prove (4) with an absolute constant. Set $M=\tau^{-1/3}$. The lower bound in (6) exceeds $\tau$ for sufficiently small $\tau$. If any preimage fails that rate at any prefix, every colliding pair was therefore removed. Summing the bounds above gives (2), since $\sqrt{\log M\log\log M}/9$ eventually exceeds $\sqrt{\log(1/\tau)\log\log(1/\tau)}/30$. Conversely, for a given $\varepsilon$, choose $\tau$ making the upper bound less than $\varepsilon a^2$. This gives the asserted positive rate for a center with at least that many colliding preimages. For centers with fewer collisions the unrestricted uniform lower bound remains open.

## A stronger estimate from a small support count

For all sufficiently large primes and all sufficiently small positive $\tau$, with absolute thresholds, a single prefix with small ordinary support implies
```math
 \min_{1\le s\le a,\ y^s=z,\ 1\le t\le a}\frac{\log Y_t(y)}{t}<\tau
 \quad\Longrightarrow\quad
 B_a(z)\ll a^2\exp\!\left[-\frac1{120}\tau^{-1/6}\log(1/\tau)\right].  \tag{7}
```
The logarithm is natural. Equation (2) also applies when the only evidence of slow growth is a small maximal set of dissociated positions. The stronger decay in (7) uses the observed count of all ordinary sums.

Suppose the hypothesis on $B_a(z)$ in (4) holds for a parameter $M$. It produces a unit $\gamma$ of degree $d\le M^{3/2}$. At every preimage colliding at width $a$, the proof of (3) gives a nontorsion unit $\beta$ with $\beta^s=\gamma$ and $Y_t(y)=Y_t(\beta)$ for every $t\le a$. Write $K=\mathbb Q(\gamma)$, $L=\mathbb Q(\beta)$, $e=[L:K]$, and $\nu=N_{L/K}(\beta)$. Then $\nu^s=\gamma^e$, so $\nu$ is a nontorsion unit in $K$. For the absolute logarithmic Weil height $h$, the power identity gives $h(\nu)=e h(\beta)$. Hence the logarithmic Mahler measures satisfy
```math
 H(\beta)=[L:\mathbb Q]h(\beta)=d h(\nu)\ge H(\nu),
 \qquad [\mathbb Q(\nu):\mathbb Q]\le d.
```
The ordinary binary support bound gives $\log Y_t(\beta)/t\ge(1-\exp(-2H(\beta)))/2$ at every positive width. The degree bound for $\nu$ therefore applies uniformly even when $s$ or the degree of $\beta$ is large. [Binary support bound](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint)

Put $\lambda=\log(1/\tau)$, $\log M=\tau^{-1/3}\lambda/50$ and $D=M^{3/2}$. For a nontorsion unit of degree $j\ge16$, Voutier gives $H>(\log\log j/\log j)^3/4$. The ratio decreases on $[16,\infty)$. The finitely many degrees below 16 have an absolute positive floor for $H$, by Northcott's theorem. For sufficiently small $\tau$ we have $\log\log D\ge\lambda/3$ and $\log D=3\tau^{-1/3}\lambda/100$. Thus every nontorsion unit of degree at most $D$ has $H>4\tau$. This gives $\log Y_t(y)/t\ge(1-e^{-8\tau})/2>\tau$ at each colliding preimage. Every preimage with $Y_a(y)=2^a$ has rate $\log 2$ at every prefix. [Voutier's degree bound, Theorem](https://arxiv.org/abs/1211.3110)

Consequently a prefix satisfying the hypothesis of (7) forces the hypothesis on $B_a(z)$ in (4) to fail. For sufficiently small $\tau$, also $\log\log M\ge\lambda/3$, giving $\sqrt{\log M\log\log M}/9\ge\tau^{-1/6}\lambda/(9\sqrt{150})>\tau^{-1/6}\lambda/120$. Substitution in (4) proves (7). The upper bound counts colliding preimages of the particular center. It leaves open the existence of centers with a single arbitrarily slow preimage.
