# Balanced returns forced by one outer annulus on the original list

Let $g_0,\ldots,g_{a-1}$ be sites of $\mathbb F_p$. Write $F$ for the fraction of frequencies $v$ satisfying
```math
                   \left|\sum_{j\lt a}e^{2\pi i v g_j/p}\right|\ge a-1 .
```

Choose **any** submask, partition it into cells $J_b$, and prescribe $0\le k_b\le |J_b|$ for each cell. Choose a subset uniformly among those with exactly $k_b$ sites in each cell. Write $W=\prod_b\binom{|J_b|}{k_b}$ for the number of choices. The probability that two independent choices have equal endpoint is at least $F/4$. In particular if $W>4/F$, two different choices have the same endpoint. All cell counts agree in that collision. These assertions hold simultaneously over all partitions and profiles.

For one counted frequency rotate the phases by their mean direction. Write $\theta_j\in[-\pi,\pi]$ for the resulting angles and $D_j=1-\cos\theta_j$. Then $D=\sum_jD_j\le1$, so $|\theta_j|\le\pi/2$ and $\theta_j^2\le(\pi^2/4)D_j$. The last inequality follows by the secant bound for $\sin$ on $[0,\pi/4]$ in $1-\cos\theta=2\sin^2(\theta/2)$. The case $a=1$ is immediate.

In a cell of size $m\ge3$ let $T$ be the sum of angles at a uniformly chosen $k$-subset. The sample indicator covariances give
```math
       \mathrm{Var}(T)=\frac{k(m-k)}{m(m-1)}
                 \sum_{j\in J_b}(\theta_j-\bar\theta_b)^2 .
```
The prefactor is at most $1/3$. Thus $1-|\mathbb E e^{iT}|\le\tfrac12\mathrm{Var}(T)\le(\pi^2/24)\sum_{j\in J_b}D_j$. In a two-site cell choosing one site, the real part of its mean phase is $1-(D_i+D_j)/2$. Every other cell of size at most two gives a deterministic choice. Each cell therefore has modulus at least $1-\sum_{j\in J_b}D_j/2$. Independence between cells gives a product at least $1-D/2\ge1/2$. The original rotation contributes only the deterministic phase of the prescribed total number of sites. Parseval gives the collision assertion. The constant $1/2$ in the pointwise modulus bound is attained for two angles $-\pi/3,\pi/3$ on the circle when one must be chosen.

For powers $g_j=x^j$ at a mark with positive spectral fraction $F$, every $k$ with $\binom ak>4/F$ forces a nonzero balanced signed return with at most $2k$ nonzero coefficients. Choosing cells by residue modulo any prescribed positive integer $h$ additionally forces divisibility of the return polynomial by $T^h-1$, whenever its corresponding profile size exceeds $4/F$. This holds because the sum of the difference coefficients in each residue class vanishes. For instance, if $F\ge e^{-u a}$ with fixed $0<u<\ln2$ and $0<s<1/2$ satisfies $-s\ln s-(1-s)\ln(1-s)>u$, the single cell with $k=\lceil sa\rceil$ gives such a balanced return for all sufficiently large $a$. As $u\downarrow0$, for each fixed $\epsilon>0$ one may take $s=(1+\epsilon)u/\ln(1/u)$.

## A bound on ordinary binary collisions at every lag

For any graph on the original positions with maximum degree $\Delta$, use its edges as generators $g_j-g_i$, with orientation arbitrary, and choose an independent fair bit on each edge. Its collision probability is at least $4^{-\Delta}F$. In fact for every counted $v$, the modulus of its edge factor is
```math
       \left|\cos((\theta_i-\theta_j)/2)\right|
             \ge 1-(D_i+D_j)/2\ge 2^{-(D_i+D_j)} .
```
The last inequality is the chord bound for the convex function $2^{-t}$ on $[0,1]$. Multiplying the edge estimates, squaring and using Parseval proves the assertion.

For $g_j=x^j$ and any lag $l$ with $x^l\ne1$, choose edges $(j,j+l)$ for any subset of the admissible indices $j$. Their generators are $(x^l-1)x^j$, a common nonzero scalar times the original powers. They have maximum degree at most two. Thus the fair ordinary collision probability on **every** mask of the first $a-l$ positions is at least $F/16$. For disjoint edges it is at least $F/4$. In particular if the multiplicative order of $x$ is at least $a$, any $m\le a/2$ permits disjoint edges $(j,j+a-m)$ for $0\le j<m$. Writing $C_m(x)$ for the fair collision probability on the first $m$ powers gives
```math
         C_m(x)\ge F/4\quad(2m\le a),\qquad
         C_m(x)\ge F/16\quad(m\le a-1).                               \tag{1}
```
For arbitrary original masks, a nonzero signed return is forced on any $m$ of the first $a-1$ sites once $2^m>16/F$. Equation (1) permits $2^m>4/F$ for consecutive short prefixes of length at most $a/2$.

## One finite catalogue covering all the primes at a given confidence

Fix $0<\rho\le1$, put $m=\lceil\log_2(8/\rho)\rceil$, and suppose $2m\le a$. Form a catalogue of complex numbers by enumerating the roots of all nonzero signed polynomials of degree less than $m$ and keeping just the roots $z$ with $C_m(z)\ge\rho/4$. The collision here uses the native powers $1,z,\ldots,z^{m-1}$. There are at most $8(m-1)/\rho$ entries, counting distinct conjugates. Moreover the distinct monic nonconstant minimal polynomials in the catalogue satisfy
```math
                    \sum_f \ln M(f)\le \frac{4\ln m}{\rho}.             \tag{2}
```

Indeed the difference $V$ of two random fair binary words vanishes identically with probability $2^{-m}\le\rho/8$. Every retained $z$ is a root of the nonzero random polynomial with probability at least $\rho/8$. Each such polynomial has at most $m-1$ distinct roots. Its Mahler measure is at most $\sqrt m$ by the coefficient two-norm, and the logarithmic measures of its irreducible factors are nonnegative and additive with multiplicity. Taking expectations of the root count and of the logarithmic measure proves both claims.

At the prescribed short width $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$, **every** multiplier of order at least $\lceil\log_2p\rceil$ with $F\ge\rho$ reduces a catalogue entry. Indeed (1) implies a signed return in the first $m$ sites. Its marked irreducible factor gives a native unit with exactly the same binary equalities at all submasks, including that prefix. Cyclotomic factors are excluded by the order. The catalogue depends only on $\rho$ and is shared across primes and widths with $2m\le a$. For $\rho=e^{-ua}$ and fixed $0<u<(\ln2)/2$, its size is $O_u(a e^{ua})$. At smaller confidence levels the same proof with $m=\lceil\log_2(32/\rho)\rceil\le a-1$ gives $32(m-1)/\rho$ entries. [Lift at every short-prefix mark](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix) · [The annulus rate on the prescribed width](the-outer-annulus-count-on-the-original-short-power-list.md)

There is a direct prime-field bound of the same size at **any** width $a$, without algebraic lifting or a restriction on $p$ other than distinct powers in the list. For any fixed prime, the sum over all $x\in\mathbb F_p$ of $C_m(x)-2^{-m}$ is at most $m-1$ since a nonzero signed difference has degree less than $m$ and stays nonzero modulo $p$. Thus at most $8(m-1)/\rho$ distinct marks of order at least $a$ have $F\ge\rho$ for $2m\le a$. For every multiplicative subgroup of size $q\ge2^a$, the same absolute bound applies to all its generators. In particular if $0<u<\ln2$ is fixed and $\rho=e^{-ua}$, an exponentially small fraction of the generators can have $F\ge\rho$. One elementary verification uses $q/\varphi(q)\le \omega(q)+1\le1+\log_2q$: for the $i$-th smallest prime divisor, the ratio $p_i/(p_i-1)$ is at most $(i+1)/i$. Thus the exceptional fraction is $O_u(a^2\exp[-(\ln2-u)a])$, uniformly for $q\ge2^a$. The catalogue and the fraction bound permit exceptional individual generators as $a$ increases.

## How many returns and which exponent gcds are forced

In the prescribed layer product of size $W$, some endpoint has at least $WF/4$ representatives: the largest fiber proportion is at least the collision probability. A real affine subspace of dimension $b$ intersects the binary cube in at most $2^b$ points, because restriction to an appropriate choice of $b$ coordinates is injective on that subspace. Subtracting one representative therefore gives at least $\lceil\log_2(WF/4)\rceil$ linearly independent signed returns whenever this number is positive. Each respects every prescribed cell count. This applies in particular to the returns divisible by $T^h-1$ above.

For a positive integer $r$ and $j_0\ge0$, take $m$ sites $j_0,j_0+r,\ldots,j_0+(m-1)r$ among the first $a-1$ positions. Assume the order of $x$ is at least $a\ge2$. Two independent fair binary words on these sites have a collision whose nonzero difference has exponent support of gcd exactly $r$ after translating its smallest exponent to zero, with probability at least
```math
                   F/16-m^2 2^{-\lfloor m/2\rfloor}
                   \qquad (m\ge2).                                     \tag{3}
```
Indeed the collision probability is at least $F/16$ by the lag-one graph bound. In row coordinates, if the random difference has at least two nonzero coefficients and the gcd of their gaps exceeds one, its support lies in a single class modulo some prime $l\le m$. A zero or singleton support is also contained in one parity class. For a given prime and class there are at least $\lfloor m/2\rfloor$ sites outside the class, whose independent coefficients all vanish with probability at most $2^{-\lfloor m/2\rfloor}$. The sum of the numbers of classes over primes $l\le m$ is at most $m^2$. This proves (3). The gcd is that of the observed difference polynomial, and its irreducible marked factor can have a different gcd.

Consequently, if $F\ge e^{-ua}$ for fixed $u>0$, for every integer $r$ with $2ru<\ln 2$ and every initial residue $0\le j_0<r$, at least $(1/16-o(1))F$ of all fair pairs on the maximal such row give collisions with exponent gcd exactly $r$. In fact (3) applies uniformly to any growing set of $r$ for which $\lfloor m/2\rfloor\ln2-2\ln m-\ln(1/F)$ tends uniformly to positive infinity. These are simultaneous consequences of one measured annulus.

## The sharp generic count on every sufficiently large family of multipliers

Assume $a\ge2$ and $a^2<p$. Let $X$ be any nonempty set of distinct nonzero multipliers, and write $F(x)$ for the same annulus fraction at the first $a$ powers of $x$. There are absolute constants in
```math
   \frac1{|X|}\sum_{x\in X}F(x)
       \le \exp[-(a/2)\ln a+O(a)]
                  + \frac{(a-1)\exp(2a+O(1))}{|X|}.                    \tag{4}
```
For every $x$, one has $F(x)\ge\exp[-(a/2)\ln a-O(a)]$. Thus on **every** family of size at least $\exp[(a/2)\ln a-Ka]$ for fixed $K$, outside a fraction at most $e^{-a}$ one has
```math
                          -\ln F(x)=(a/2)\ln a+O_K(a).
```
The family may be a consecutive interval of distinct powers of a single multiplier, or its subgroup generators. This gives the leading term of the annulus count even when the chosen family varies with the prime.

For a positive integer $k<p$, sample $k$ of the $a$ positions independently with replacement. Put $D(k)$ equal to the probability that two such samples have the same vector of occupancy counts in the $a$ labelled positions. Write $M_x(k)$ for the probability that their evaluated sums agree at $x$. The corresponding mean $2k$-th Fourier moment gives $M_x(k)\ge F(x)(1-1/a)^{2k}$. When the two occupancy vectors differ, their difference polynomial is nonzero modulo $p$ since $k<p$. It has at most $a-1$ roots. Consequently
```math
         \sum_{x\in X} (M_x(k)-D(k))\le a-1 .
```
For $k=ab$ the occupancy collision is at most its largest atom, $(ab)!/[a^{ab}(b!)^a]$. Equal counts maximize this multinomial mass by balancing any pair differing by at least two. Put $b=a$ and use Stirling's formula to obtain $D(a^2)\le\exp[-(a/2)\ln a+O(a)]$. Also $(1-1/a)^{-2a^2}=\exp(2a+O(1))$, giving (4). For any fixed $u>0$, choosing instead a sufficiently large fixed $b=b(u)$ gives $D(ab)\le e^{-2ua}$ for all large $a$, since the $a$-th root of the largest atom tends to $e^{-b}b^b/b!$. The annulus penalty $(1-1/a)^{-2ab}$ stays bounded. Thus at any prime with $ab<p$, only $O_u(a e^{ua})$ distinct multipliers can have $F(x)\ge e^{-ua}$, now for arbitrary fixed $u$.

For the universal lower bound divide the unit circle in turns into $K_a=\lceil2\pi\sqrt a\rceil$ half-open intervals. Place each frequency in the product box of its $a-1$ difference phases $v(x^j-1)/p$ for $1\le j<a$. Some box contains at least $p/K_a^{a-1}$ frequencies. Subtract one frequency in that box from all the others and itself. At each resulting frequency all these difference phases have principal angle at most $1/\sqrt a$ in absolute value. Relative to the phase at the first position the total real-part loss is at most $1/2$, so these distinct frequencies belong to the measured annulus. The bound follows, and Markov's inequality applied to (4) proves the statement for families. These estimates locate the typical count while the all-multiplier positive exponential rate remains open.
