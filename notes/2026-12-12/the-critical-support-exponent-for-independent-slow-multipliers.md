# The critical support exponent for independent slow multipliers

For a nontorsion algebraic unit $\alpha$ put
```math
 b(\alpha)=\lim_{m\to\infty}\frac{\log|S_m(\alpha)|}{m\log2},\qquad
 S_m(\alpha)=\left\{\sum_{j=0}^{m-1}e_j\alpha^j:e_j\in\{0,1\}\right\}.
```
Concatenation makes the logarithm of the cardinality subadditive, so the limit equals the infimum. A rational line is a one-dimensional rational subspace of $\overline{\mathbb Q}^{\times}/\mu_\infty$, written additively. Let $`b_*`$ be the infimum of $s$ for which infinitely many different rational lines contain a nontorsion unit with $b(\alpha)<s$.

At each prime put $n=\lfloor\log_2p\rfloor$. Form the graph of marks $x\in\mathbb F_p^\times$ with order greater than $(\log p)^2$ and $|S_n(x)|\le p^\delta$. Join distinct marks when $x^i=y^j$ with nonzero exponents of absolute value at most $(\log p)^2$.

- For every $`0<\delta<b_*`$ the graph has bounded independence number on a set of primes of relative density one.
- For every $`\delta>b_*`$ and every $R$, primes with graph independence number greater than $R$ have positive lower relative density.

Moreover $`b_*\le0.328186033`$. The exact upper bound below is the base-two logarithm of a particular two-variable Mahler measure. Whether $`b_*>0`$ remains equivalent to Lehmer's conjecture. At every specified $\delta>0$, including $`\delta=b_*`$, bounded independence on a density-one set is equivalent to finiteness of the lines carrying a unit with $b(\alpha)<\delta$. Thus the endpoint is determined by the distribution of native rates strictly below it. [Graph criterion for Lehmer's conjecture](multiplicative-energy-of-the-set-of-slow-prime-field-multipliers.md#a-graph-criterion-for-the-remaining-conjecture).

The existing prime-mean argument gives a stronger summed lower-density obstruction under failure of Lehmer. The limiting class-size distribution uses a finite set of units in cyclotomic extensions of bounded stable degree. Here the strict native threshold identifies the relevant lines even at the equality case, and the explicit curve bounds the possible location of this threshold. [Prime means and summed lower densities](../2026-12-11/how-often-many-distinct-slow-multiplicative-lines-occur.md) · [Limiting class-size distributions and finite cyclotomic representatives](../2026-12-11/the-limiting-sizes-of-all-slow-multiplicative-classes-in-a-prime-field.md).

## From native lines to prime-field marks

Whenever infinitely many lines carry a unit with rate strictly below $\delta$, choose $R+1$ nontorsion units $\alpha_i$ on distinct lines with $b(\alpha_i)<\delta$. Take primes splitting completely in their common normal closure, a set of positive density. For large $p$ their reductions satisfy $|S_n(x_i)|\le|S_n(\alpha_i)|\le p^\delta$. On $Y<p\le2Y$ the nonzero differences $\alpha_i^a-1$ and $\alpha_i^a-\alpha_j^b$ for $i\ne j$ and nonzero exponents of size at most $(\log(2Y))^2$ have absolute norms with logarithms $O_{\boldsymbol\alpha}((\log Y)^2)$. The differences are integral even for negative exponents. There are $O_R((\log Y)^4)$ norms. Their prime divisors in these dyads have relative density zero, and the surviving split primes have independent sets of size $R+1$.

For the converse suppose only finitely many lines carry a unit with rate strictly below $\delta$. Thus $`\delta\le b_*`$. Assume temporarily that $\delta<1/(1+\log_2 3)$. On $Y<p\le2Y$ the signed prefix catalogue of width $k=\lfloor\delta\log_2(2Y)\rfloor+1$ has at most $Y^{\delta\log_2 3+o(1)}$ roots. Every slow mark lifts to a root of degree at most $k$ at a common place above $p$. A torsion lift would have order $O(k\log(3k))<(\log p)^2$ for large $p$. [Signed prefix lifting](subset-sums-of-products-of-two-unrelated-slow-multipliers.md#lifting-the-slow-multipliers).

Choose one binary word per native endpoint at each catalogue label $\alpha$ and either possible width. Sampling those words uniformly, twice independently, gives native collision probability $1/|S_n(\alpha)|$. Any difference nonzero at $\alpha$ has nonzero absolute norm with logarithm at most $d_\alpha\log n+(n-1)\log M(\alpha)$. Its signed host gives $\log M(\alpha)\le\tfrac12\log k$. Thus the expected number of dyadic prime divisors is $O(\log\log Y)$. Removing primes where the excess collision probability can exceed $(2Y)^{-\delta}/\log Y$ anywhere in the catalogue costs at most $Y^{(1+\log_2 3)\delta+o(1)}$. On the remaining primes, Cauchy–Schwarz on the modular support of these representatives gives
```math
 \frac1{|S_n(\alpha)|}\ge\frac1{|S_n(x)|}-\frac{(2Y)^{-\delta}}{\log Y}.
```
At each slow mark we have $|S_n(\alpha)|\le(1+O(1/\log Y))|S_n(x)|$. The shared-digit inequality $|S_{a+b-1}(\alpha)|\le|S_a(\alpha)||S_b(\alpha)|/2$ iterated on blocks of width $n$ gives $|S_n(\alpha)|\ge2\cdot 2^{(n-1)b(\alpha)}$. If $b(\alpha)\ge\delta$, then $2^{n+1}>p$ gives
```math
 |S_n(\alpha)|\ge2\cdot 2^{(n-1)\delta}
                   >2^{1-2\delta}p^\delta .
```
Since $\delta<1/(1+\log_2 3)<1/2$, this contradicts the modular bound with its vanishing relative error. Hence all lifts have $b(\alpha)<\delta$, even if $`\delta=b_*`$, and belong to the stipulated finite set of lines. [Shared-digit inequality for binary supports](../../solved-conjectures/research/lehmer-mahler-measure/one-shared-digit-in-binary-subset-sums.md#counting-along-the-cut).

Their measures also have a uniform cap. The native binary maximum atom is at most $e^{-n I(\log M(\alpha))}$, where $I$ increases to $\log2$. Thus $n I(\log M(\alpha))\le\log |S_n(\alpha)|\le(\delta+o(1))\log p$. Since $\delta<1$, this bounds $\log M(\alpha)$ in terms of $\delta$. On each line two such lifts of degrees at most $k$ have equal nonzero powers with exponents of size $O_\delta(k)$, eventually at most $(\log p)^2$. The reductions from each line therefore form a clique. The upper bound for $`b_*`$ below is less than $1/(1+\log_2 3)$, so the temporary restriction is automatic. [Finite-word atom estimate and linear common-power bound](subset-sums-of-products-of-two-unrelated-slow-multipliers.md).

## Exact counts and Frobenius on a finite set of units

Suppose the number $N_\delta$ of rational lines containing a nontorsion unit of binary rate strictly below $\delta$ is finite. Then $N_\delta$ is the smallest possible density-one upper bound for the graph independence number. More precisely, its complete prime distribution agrees outside a density-zero set with a class function of Frobenius in a fixed finite Galois extension. In particular its individual values have rational prime densities, and $N_\delta$ occurs at all surviving completely split primes.

Use the previously established finite cyclotomic representatives. On each fixed line, at every fixed cap $B$ for $H(\beta)=\log M(\beta)$, each unit is a full-degree radical of some $v=\beta^e$ in a finite set. Full degree gives $H(v)=H(\beta)$ and $b(v)=b(\beta)$ by interleaving the $e$ independent power-basis coordinates. Here $I(H(\beta))\le b(\beta)\log 2$ and $`\delta\le b_*<1`$ give a single cap for all units with $b(\beta)<\delta$. Take the representatives of rate strictly below $\delta$ on the $N_\delta$ lines and include their conjugates to obtain a Galois-stable finite set $V$. Let $L$ be its normal closure. If $V$ is empty, the graph is empty on the good primes. [Finite cyclotomic representatives and full-degree radicals](../2026-12-11/the-limiting-sizes-of-all-slow-multiplicative-classes-in-a-prime-field.md#the-unique-power-on-each-line-over-a-cyclotomic-field).

At an unramified prime fix a place of $L$ over $p$. Outside the finitely many primes where distinct seeds have equal reductions, the reduction of $v\in V$ belongs to $\mathbb F_p$ precisely when its Frobenius element fixes $v$. On the good primes from the lifting argument every slow mark $x$ has a lift $\beta$ with $b(\beta)<\delta$; some $v=\beta^e\in V$ on its line reduces to $x^e\in\mathbb F_p$. In the other direction, every Frobenius-fixed $v$ produces a mark of support at most $p^\delta$ for large $p$ by its fixed native rate. Outside a further density-zero set all these reductions have the required order and pairs on distinct lines avoid the common-power equations, by the finite norm calculation above. Within each line all slow marks assigned to it form a clique. It follows that the independence number equals the number of lines on which Frobenius fixes at least one element of $V$. This count is invariant under conjugating Frobenius. Chebotarev gives the asserted densities, with the identity attaining all $N_\delta$ lines.

## A specialization with linearly many distinct lines

Consider
```math
 P(X,Y)=1+X+(1+X+X^2)Y+(X+X^2)Y^2 .
```
For every sufficiently large $m$, the nontorsion roots of $P(T,T^m)$ occupy at least $c_P m$ rational lines for a constant $c_P>0$. This specialization is monic with constant term one. Each irreducible factor has Mahler measure at most $M(P(T,T^m))$, and Lawton's theorem gives convergence of this upper bound to $M(P)$. For every fixed unit $\alpha$, embedding lattice counting gives $|S_n(\alpha)|\ll_\alpha(n+1)^{d_\alpha}M(\alpha)^n$, whence $b(\alpha)\le\log_2 M(\alpha)$. It follows that $`b_*\le\log_2 M(P)`$. Each $\delta$ exceeding this bound and each sufficiently large fixed $m$ give a positive-density set of primes with an independent set of at least $c_Pm$ slow marks. [Lawton's specialization theorem](https://doi.org/10.1016/0022-314X(83)90063-X) · [Boyd and Mossinghoff's bivariate examples](https://doi.org/10.1080/10586458.2005.10128936) · [Native embedding lattice bound](../../solved-conjectures/research/lehmer-mahler-measure/counting-multipliers-in-one-interval-of-binary-subset-sum-sizes.md#interpolating-between-native-support-sizes).

The same Boyd threshold already appears in the lower bound for the prime mean and the construction of independent source families outside bounded-rank multiplicative progressions. Our count below applies within each sufficiently large single specialization. [Boyd's limit point and the prime mean](../../solved-conjectures/research/lehmer-mahler-measure/the-mean-small-binary-support-count-at-boyds-limit-point.md) · [Independent families from Boyd's curve](../../solved-conjectures/research/lehmer-mahler-measure/exceptional-binary-multipliers-outside-bounded-rank-multiplicative-progressions.md#independent-families-of-algebraic-sources).

The polynomial $P$ is absolutely irreducible. Its coefficients as a quadratic in $Y$ are relatively prime and its discriminant $X^4-2X^3-5X^2-2X+1$ is nonsquare, as comparison with $(X^2-X+c)^2$ shows. Its exponent vectors span the plane. For a rational line let $G$ consist of its preimage in $\overline{\mathbb Q}^\times$, including the roots of unity. The group $G^2$ has rank two. We claim that $P=0$ has $O_P(1)$ points in $G^2$, uniformly in the line.

At any such point partition the seven monomial values into minimal zero-sum blocks. Dividing each block by one of its terms gives a nondegenerate unit equation. The tuple of remaining monomial ratios lies in a group of rank at most two, the image of $G^2$ under a monomial map. The number of ratio tuples for each block depends only on its length and the rank, by the uniform unit-equation theorem. There are finitely many partitions. [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://annals.math.princeton.edu/2002/155-3/p04).

The exponent differences inside these blocks must together span a plane. Otherwise they lie on a single primitive integral direction $(a,b)$. Every block polynomial is then a monomial times a Laurent polynomial in $X^aY^b$ vanishing at the same value of this character. This gives $P$ a binomial factor, contrary to absolute irreducibility and two-dimensional support. Once the ratios have been fixed, two independent exponent differences determine at most the absolute value of their determinant many torus points, by Smith normal form. This proves the uniform bound, which also bounds the total number of torsion points of $P$ since every $G^2$ contains them.

For $m>2$ the specialization has degree $2m+2$ and seven distinct monomials. Its nonzero roots have multiplicity at most six, since vanishing through the sixth logarithmic derivative at any nonzero point would give a singular Vandermonde matrix on the seven exponents. Thus there are $\gg m$ distinct roots. For each root $\alpha$, the pair $(\alpha,\alpha^m)$ lies on $P=0$. The uniform group bound allows $O_P(1)$ torsion roots in total and at most $O_P(1)$ roots on each rational line. This yields the claimed number of distinct lines independently of any repetition among the specialized Mahler measures.

Across all coprime positive $a,b\in[D/2,D]$ the same argument yields $\gg_P D^3$ individual rational lines in degree at most $4D$. There are $\gg D^2$ slopes. Each specialization has degree $2a+2b$, and after collecting possible equal exponents the derivative argument gives multiplicity at most six. Its torsion roots number $O_P(1)$ since $T\mapsto(T^a,T^b)$ is injective and the curve has finitely many torsion points. Finally a nontorsion point $(z,w)=(\beta^a,\beta^b)$ determines the positive coprime slope by $z^b=w^a$, and it determines $\beta$ by Bézout's identity. Thus the per-line $O_P(1)$ bound on curve points holds across the entire family. The degree bound then gives $\gg_P D^2$ orbits up to conjugacy, agreeing with the earlier count.

## The integral giving the upper bound

Jensen's formula and integration over level sets give
```math
 \log M(P)=\frac2\pi\int_0^\infty
 \arcsin\left(\frac{1}{2(\sqrt{1+\cosh^2 u}+\cosh u)}\right)\,du .
```
Indeed $P/(XY)=1+X+X^{-1}+Y+Y^{-1}+XY+(XY)^{-1}$. At $X=e^{2it}$ average first over the phase of $Y$. The leading-coefficient term $\log|1+X|$ has integral zero. The remaining integrand on $0\le t\le\pi/2$ is $\mathop{\rm arcosh}|c-1/(4c)|$ when its argument exceeds one and zero otherwise, with $c=\cos t$. Its superlevel set at height $u>0$ has length $\arcsin((2(\sqrt{1+\cosh^2u}+\cosh u))^{-1})$. This gives the formula.

The argument of the inverse sine is at most $1/(4\cosh u)$ and at most $1/4$. On this interval $\arcsin z\le 4z/\sqrt{15}$. Since $\int_0^\infty(\cosh u)^{-1}du=\pi/2$, this yields $\log M(P)\le1/\sqrt{15}<\log 2/(1+\log_2 3)$.

Numerically $\log_2 M(P)=0.3281860323352752852\ldots$. For the rounded upper bound, interval integration over $[0,60]$ gives the integral before its prefactor in $[0.3573266695226118280145919,0.3573266695226118280145921]$. On the tail the integrand is at most $e^{-u}$, since $\arcsin z\le2z$ here. The enclosure uses 110-bit ball arithmetic on the smooth integral, accepting a complex integration ball only when the square root avoids its cut and the argument of the inverse sine has modulus less than one.

