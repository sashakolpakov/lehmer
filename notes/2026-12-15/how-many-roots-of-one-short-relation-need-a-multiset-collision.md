# How many roots of one short relation need a multiset collision?

The numerical prime-field test can ask for a collision on only one in 180,000 eligible multipliers with the same short-word equalities. There is also a test asking for just one representative from each nonempty class. It uses the original windows whenever the associated permutation group has rank at most 340,000, in any degree.

For a prime $p$, write $n=\lceil\log_2 p\rceil$, $v=\lfloor\sqrt n\rfloor$, $Q=2^v$, and $E=10^{100}$. Let $S_t(x)$ consist of the ordinary subset sums of the first $t$ powers of $x$ in $\mathbb F_p$. Use the multipliers $x$ of order greater than $\sqrt{8p}$ satisfying

~~~math
       2^{(E-1)n}< |S_n(x)|^{100E}\le |Q S_{n+v}(x)|^{100E}<2^{(E+1)n}.
~~~

Here $QS$ is the $Q$-fold sumset. Put two such multipliers in the same class if they induce the same equality partition on digit words in $`\{0,\ldots,Q\}^n`$. A collision at arity $j$ and scale $s\ge1$ means that two different $j$-multisets from the indices of the first

~~~math
              T_j(p,s)=\left\lfloor\frac{j}{32}(128p/s)^{1/(2j)}\right\rfloor
~~~

powers have equal sums. A multiplier is counted once if it has a collision at some $2\le j\le m$.

Each of the following assertions, for some fixed integer $m\ge2$ on a density-one set of sufficiently large primes, suffices for uniform exponential growth of the ordinary subset sums.

* In every nonempty class at least $1/180000$ of its members have a collision at scale one.
* In every nonempty class at least one member has a collision at scale $s=\max(1,\kappa/340000)$. For its common lifted irreducible polynomial $P$ and a root $\alpha$, $\kappa$ is the number of distinct irreducible factors of $P$ over $\mathbb Q(\alpha)$. This integer is computable by finite factorization and is at most $\deg P$. Replacing $\kappa$ by $\deg P$ gives another sufficient test.

Both collision assertions remain open. The estimates below apply to a source chosen when uniform growth fails and give explicit bounds for its exceptional root and prime counts. [Original simultaneous collision criterion and calibrated source](how-far-distinct-multiset-sums-can-persist-in-a-slow-prime-cycle.md#a-single-numerical-band-in-the-original-finite-group-suffices)

## Which roots occur together

At a band multiplier $x$, the bounded-word lift produces a monic irreducible $P$ with $P(x)=0\bmod p$, of degree less than $n$ and coefficient height less than $Q$. Every difference of two digit words on $n$ sites with digits from $0$ through $Q$ vanishes at $x$ if and only if $P$ divides its polynomial. Thus the polynomial determines the partition. Conversely, $P$ itself is such a difference, so equal partitions for two multipliers force each lifted polynomial to divide the other. The classes therefore correspond exactly to the lifted polynomials. [Extraction and equality of digit partitions](a-short-balanced-collision-from-the-large-digit-count-at-one-prime.md#marking-one-nontorsion-unit)

Suppose uniform growth fails and fix $m$. The calibrated-source construction gives a nontorsion unit $\alpha$ with fixed polynomial $P$ of degree $d$ and log Mahler measure $H<71/10000$. All sufficiently large scalar reductions satisfy the two size inequalities, and no two distinct native $j$-multisets have the same sum for $2\le j\le m$, at any span. For these primes $P$ itself fits in the digit difference box. At an eligible root the extracted polynomial divides $P$, so it equals $P$. Conversely, the class contains only roots of $P$. For this fixed polynomial let $r_p$ be the number of distinct roots in $\mathbb F_p$, and $u_p$ the number of its eligible roots. [Power selection and native sparse exclusion](a-prime-power-test-for-sparse-relations-in-the-determinant-degree-series.md#a-composite-exponent-with-a-smaller-cost)

By Chebotarev the log-weighted first and second moments of $r_p$ through $X$, divided by $X$, tend to $1$ and $\kappa$, respectively. Indeed, outside finitely many primes $r_p$ counts fixed points of a Frobenius permutation on the roots. Burnside's lemma applied to the roots and to their ordered pairs gives the two limits. For a transitive action the orbits on ordered pairs correspond to the orbits of a point stabilizer on the roots, hence to the factors over $\mathbb Q(\alpha)$. [Frobenius factorization and prime densities](https://websites.math.leidenuniv.nl/algebra/chebotarev.pdf)

A scalar root of order at most $\sqrt{8p}$ contributes its $\log p$ to the log norm of $\alpha^b-1$ for some $1\le b\le\sqrt{8X}$. Apart from finitely many primes, distinct roots correspond to distinct degree-one primes. Summing the norm bounds $d\log2+bH$ gives total weight at most $(4H+o(1))X$. Thus $\sum_{p\le X}u_p\log p\ge(1-4H-o(1))X$. Cauchy–Schwarz using $u_p\le r_p$ gives the distinct-prime estimate

~~~math
         \sum_{p\le X:\,u_p>0}\log p\ge
                      \left(\frac{(1-4H)^2}{\kappa}-o(1)\right)X.       \tag{1}
~~~

All limits fix $P$ before $X$ tends to infinity. Discarding a relative-density-zero set of rational primes costs $o(X)$ even in the root counts, since $r_p\le d$.

## Cost of the nontrivial equal sums

For fixed $s\ge1$ let $V_s(X)$ be the number of collision-bearing eligible roots of $P$ through $X$, weighting each by $\log p$. For each $j$ put $w=T_j(X,s)$ using the same real formula at $X$. Normalize two multisets giving a collision by subtracting their common least index from every index on both sides. Orient them with a zero index on the first side. With $t$ available indices there are at most

~~~math
                  K_j(t)=\binom{t+j-2}{j-1}\binom{t+j-1}{j}
~~~

such ordered pairs, since one zero on the first side is prescribed. This exact count before discarding identical pairs includes an orientation of every nontrivial collision. Each difference polynomial $W$ from a nonidentical pair is nonzero at $\alpha$ by the native exclusion. Every occurrence at a scalar prime contributes its $\log p$ to $\log|N(W(\alpha))|$, with total at most $d\log(2j)+bH$ if $b$ is the largest index used. The sum of $b$ over the pairs before discarding is $(w-1)K_j(w)-\sum_{t=1}^{w-1}K_j(t)$ by counting the pairs with maximum below each level. Its leading term is $[(2j-1)/(2j)]w^{2j}/((j-1)!j!)$. The $d$ term has order $O_{j,P}(w^{2j-1})=o(X)$. Thus

~~~math
  \limsup_{X\to\infty}\frac{V_s(X)}{X}
   \le \frac{128H}{s}\sum_{j=2}^m\frac{2j-1}{2j}
                              \frac{(j/32)^{2j}}{(j-1)!j!}
   < \frac{b_0}{s},\qquad
      b_0=\frac{71}{10000\cdot1024}\left(\frac34+\frac1{79}\right).   \tag{2}
~~~

Indeed $a_j=(j/32)^{2j}/((j-1)!j!)$ has $a_2=1/131072$ and $a_{j+1}/a_j=(1+1/j)^{2j+1}/1024<1/80$, since $(1+1/j)^{2j}<e^2$ and $1+1/j\le3/2$. The tail from $j=3$ therefore sums to less than $a_2/79$.

With $h=71/10000$, direct rational comparisons give $180000b_0<1-4h$ and $170000b_0<(1-4h)^2$. The first proposed assertion would give $V_1(X)\ge(1-4H-o(1))X/180000$, contrary to (2).

The calibrated $P$ is reciprocal by the small-measure reduction, since $e^H<6/5$. At every sufficiently large eligible prime, $x$ and $x^{-1}$ are distinct roots in the same class. Their orders are equal, and a collision at one transfers to the other by reversing each index $i\mapsto T_j(p,s)-1-i$ on both sides. The one-representative assertion therefore contributes at least two colliding roots at every prime counted in (1). Since $\kappa/s\le340000$, (2) is strictly smaller than twice the lower bound in (1). This proves the second reduction. [Reciprocity at small measure](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

## A degree cutoff from many relative factors

For every normalized reciprocal nontorsion unit polynomial of degree $d>2$, there is an unconditional estimate

~~~math
           \log M(P)\ge
             \frac{2\cdot10^{-21}\sqrt{\kappa-2}}{[\log(3d^2)]^{13}}.  \tag{3}
~~~

Here normalization means that no quotient of distinct roots is a root of unity. Besides the two singleton orbits of $\alpha$ and $\alpha^{-1}$ under the stabilizer of $\alpha$, there are $\kappa-2$ orbits on $d-2$ roots. Choose a root $\beta$ in an orbit of size $t\le(d-2)/(\kappa-2)$. The pair $\alpha,\beta$ is multiplicatively independent. Indeed a dependence would give $\alpha^u=\beta^v$ with both exponents nonzero. Their common positive absolute logarithmic height forces $|u|=|v|$, making $\beta/\alpha$ or $\beta/\alpha^{-1}$ a root of unity. Both are excluded. The absolute field degree of the pair is $dt$, while each coordinate has height $\log M(P)/d$. Pontreau's bound on the geometric mean of two independent heights is $2\cdot10^{-21}(dt)^{-1/2}[\log(3dt)]^{-13}$. Multiplying by $d$ and using the upper bound on $t$ proves (3). [Pontreau, Corollaire I.1](https://www.impan.pl/shop/en/publication/transaction/download/product/82160#page=3)

In particular the normalized sources in the collision reduction have $\kappa\le 2+(10^{21}H/2)^2[\log(3d^2)]^{26}$. The loss in the window for a single representative is at most polylogarithmic in the degree. There is also a finite stopping rule on the subclass $\kappa\ge2+d^\delta$ for any specified $\delta>0$. At a fixed measure threshold $e^B>1$, take $D$ with $\log(3D^2)>52/\delta$ and $2\cdot10^{-21}D^{\delta/2}>B[\log(3D^2)]^{13}$. The quotient on the left of this latter comparison after division by the logarithmic power increases thereafter by differentiation. Thus all members of this class in degrees $d\ge D$ have $M(P)>e^B$ and Gram determinant ratio greater than $e^{2B}$. The remaining finite lists below $D$ can be enumerated. [Gram ratio lower bound](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

In generating-function terms the entire contribution of this subclass extends to every complex argument. Write $F_\delta(z)=\sum_d c_{d,\delta}z^{d^2}$ with $c_{d,\delta}=\sum_P R(P)^{-d^2}$ on the restricted admissible list. There are at most $e^{d^2}$ polynomials at degree $d$. For any specified $q>1$ take the preceding cutoff at $B=1+(\log q)/2$. Then $c_{d,\delta}q^{d^2}\le e^{-d^2}$ at every $d\ge D$, an effective tail bound on the whole disk $|z|\le q$. The coefficients for the complementary orbit ranks still enter the unrestricted series. [Full determinant degree series and coefficient-box count](a-finite-degree-cutoff-from-one-arc-of-the-determinant-series.md#what-the-coefficients-actually-measure)

For example $D=10^{300}$ works at $\delta=1/2$ and $B=1$, since $\log(3D^2)<2000$ and $2000^{13}<10^{43}<2\cdot10^{54}$. The subclass contains admissible inputs of unbounded degrees. For a power of two $l\ge8$ take a primitive $`(4l)`$th root $\zeta$ and $t=1+\zeta+\zeta^{-1}$. Its totally real Galois field has degree $l$. The conjugates of $t$ include one in $(-2,2)$, so $t^2-4$ cannot be a square in that field. The polynomial of a solution of $\alpha+\alpha^{-1}=t$ therefore has degree $2l$ and is

~~~math
          P(X)=X^l\,2\mathcal T_l((X+X^{-1}-1)/2),
~~~

where $\mathcal T_l(\cos\theta)=\cos(l\theta)$ is the Chebyshev polynomial. Indeed the $l$ values of $\zeta+\zeta^{-1}$ are the roots of the monic polynomial $2\mathcal T_l(Y/2)$. On $|X|=1$ the absolute value of $P$ is at most $2((3+\sqrt5)/2)^l<2^{2l+1}$ by the Chebyshev formula on $[-3/2,1/2]$. Hence all its coefficients meet the admissible bound. The conjugate with largest trace has a unique largest root modulus since all traces lie above $-2$ and the largest exceeds two. Its root-of-unity quotient class is a singleton, so transitivity makes all such classes singletons. Every automorphism fixing $\alpha$ fixes the Galois trace field pointwise. Its orbits on the roots have size at most two, giving $\kappa\ge l$. This yields unbounded examples with $\kappa\ge2+\sqrt d$.
