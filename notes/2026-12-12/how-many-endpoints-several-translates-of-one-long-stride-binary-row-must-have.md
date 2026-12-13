# How many endpoints several translates of one long-stride binary row must have

Let $\alpha$ be a nontorsion algebraic unit, $g\ge1$, $a\ne0$, $r=\gcd(g,a)$, $\beta=\alpha^g$ and $w=\alpha^a$. Use $m\ge2$ positions in a binary row and take $s\ge2$ rows. Put
```math
 S=S_m(\beta),\qquad T=S+wS+\cdots+w^{s-1}S .
```
There is an absolute $C$ such that the following bounds hold as soon as
```math
 \frac gr>C s^2\big(s+\log(2ms)\big)
       \left(\frac{\log(3ms)}{\log\log(3ms)}\right)^3 .             \tag{1}
```
If $|S|<2^m$, then $|T|=|S|^s$ and every endpoint determines its ordered tuple of row endpoints uniquely. If $|S|=2^m$, then $|T|\ge(s+1)^m$. In particular three translates give $|T|\ge|S|^2$ without an assumption on the row support. For fixed $s$ the required residue order is $O_s(\log^4(3m)/(\log\log(3m))^3)$.

On a set of primes of relative density one these support bounds hold at **every** $x\in\mathbb F_p^\times$ of order greater than $(\log p)^2$, simultaneously for all tested boxes fitting the ordinary width $n=\lfloor\log_2p\rfloor$. The conditions are (1) and $g(m-1)+(s-1)|a|<n$, translating the positions by a common integer if necessary. One may enlarge $C$ to ensure $g/r>10s$, so the positions are distinct. The local transfer below also covers multipliers whose full $n$-position support is large.

## When a row already has a collision

Write $\gamma=\alpha^r$ and $h$ for the absolute logarithmic height. Bézout gives $\mathbb Q(\beta,w)=\mathbb Q(\gamma)$. If $|S|<2^m$ there is a nonzero signed row polynomial vanishing at $\beta$. Thus $d_\beta=\deg\beta<m$ and $H(\beta)=d_\beta h(\beta)\le(\log m)/2$ by Parseval and Jensen. Any collision in $T$ which is not already zero separately in every row gives a nonzero polynomial in $w$ over $\mathbb Q(\beta)$ of degree at most $s-1$. Therefore
```math
 e=[\mathbb Q(\gamma):\mathbb Q(\beta)]\le s-1,\qquad
 \deg\gamma=e d_\beta\lt ms,\qquad
 (g/r)H(\gamma)=eH(\beta).
```
By Dobrowolski this is impossible already for $g/r>C_1 s\log(2m)(\log(3ms)/\log\log(3ms))^3$. Each ordered tuple of row endpoints consequently gives a distinct sum. In this case every probability distribution on the row endpoints also retains its full ordered-tuple information, and the collision probability for independent equal laws is the $s$-th power of the single-row collision probability. [Dobrowolski's inequality](https://doi.org/10.4064/aa-34-4-391-401) · [Earlier two-row residue-order test](primitive-newton-polygons-and-two-arithmetic-progressions-in-a-signed-return.md#two-rows-in-a-signed-return)

## One irreducible factor for all remaining collisions

A difference of two labeled grid words is a signed integer polynomial $F(Z,W)$ in the $m$ by $s$ coefficient rectangle. Consider the primitive rationally irreducible factors through $(\beta,w)$ of **all** the nonzero such differences. Remove monomials and identify associates in the Laurent ring. Under (1) this collection contains at most one factor.

In fact each factor $G$ has bidegrees strictly below $(m,s)$ and bivariate logarithmic Mahler measure $h_G\le\frac12\log(ms)$. This follows from Parseval, multiplicativity and nonnegativity of the logarithmic measure of every nonzero integer polynomial. Any two distinct rationally irreducible factors have no common geometric curve component; the orbit of a shared absolute component would give a shared rational factor. Their common torus point generates $\mathbb Q(\gamma)$, and its full conjugacy orbit is counted among the isolated intersection points. The rectangular mixed-volume bound therefore gives $\deg\gamma\le2(m-1)(s-1)$. At least one factor has positive $W$-degree since two distinct irreducible vertical factors cannot vanish at $\beta$. Its specialization at $\beta$ is not identically zero because otherwise the minimal polynomial of $\beta$ divides it. Thus $e=[\mathbb Q(\gamma):\mathbb Q(\beta)]\le s-1$. [Mixed-volume bound for isolated solutions](https://www.sciencedirect.com/science/article/pii/S000187080800073X)

If one factor is vertical it supplies $H(\beta)\le\frac12\log(ms)$. Otherwise form the nonzero resultant of the two factors in $W$. Its roots include $\beta$. For scalar polynomials $P,Q$ of degrees $j,k$ their root product gives
```math
 |\mathop{\mathrm{Res}}(P,Q)|\le2^{jk}M(P)^kM(Q)^j
```
by $|u-v|\le2\max(1,|u|)\max(1,|v|)$. Apply this for almost every $Z$ on the unit circle and integrate the logarithm. Fubini gives $H(\beta)\le (s-1)^2\log2+(s-1)\log(ms)$. Since $(g/r)H(\gamma)=eH(\beta)$, Dobrowolski contradicts (1) for sufficiently large absolute $C$. This proves uniqueness.

If no factor occurs, all $2^{ms}$ words have distinct endpoints. Otherwise denote the unique factor by $G$. For every signed difference in the box, vanishing at $(\beta,w)$ is exactly divisibility by $G$ in the rational Laurent ring. The grid therefore has exactly the labeled word partition obtained by taking formal residues modulo $G$. If the input $\alpha$ is reciprocal, inversion and translation of any signed difference give another signed difference in the same box through the point. The inverse of $G$ appears among its factors and vanishes there by conjugacy. Hence $G$ is reciprocal up to a Laurent unit. The uniqueness and the support inequalities above apply even without this last symmetry.

## How many endpoints the quotient distinguishes

Suppose $|S|=2^m$ and some collision occurs. Its unique $G$ has $W$-degree $j\ge1$, because a vertical factor vanishing at $\beta$ would require every signed coefficient row of a collision to vanish there separately. In the rational algebra obtained by reduction modulo $G$, the $mj$ monomials in any $j$ consecutive complete rows are linearly independent over $\mathbb Q$. A nonzero linear combination of them has $W$-span less than $j$, whereas the span of a product of nonzero Laurent polynomials is the sum of their spans.

For $t$ disjoint blocks of $h$ independent vectors in any rational vector space the number of subset sums is at least $(1+t)^h$. One may project to $\mathbb Q^h$ preserving all the block bases, by avoiding the finitely many zero determinants. For a general list, its number of subset sums is at least the number of independent sublists. Upon adjoining a vector, each occupied line parallel to it gains at least one endpoint, giving the deletion and contraction recurrence for the latter number. To count independent sublists, fix an allocation $k_1+\cdots+k_t=k$ of choices among bases, and from a basis following $l$ choices take at least $\binom{h-l}{k_i}$ unordered choices independent modulo their span. Summing the products over allocations gives the claim by the multinomial theorem. [Independent-sublist proof for basis blocks](what-one-binary-partition-determines-about-its-algebraic-sources.md#how-many-different-minimal-polynomials-can-share-a-finite-partition)

Applying this with one row per block proves $(s+1)^m$. With blocks of $j$ rows it gives $(1+\lfloor s/j\rfloor)^{mj}$. These are lower bounds on the original support, since its partition agrees with that in the rational quotient for all signed differences in the box.

The same quotient supplies an exact linear reading over $\mathbb F_2$. If $G$ has bidegree $(i,j)$ after removing monomials, every vertex coefficient of $G$ has magnitude one. Indeed a generic linear functional exposing that vertex selects a unique product coefficient in a signed host divisible by $G$. Thus $\bar G=G\bmod 2$ preserves its coordinate spans. Multiples of $\bar G$ in the $m$ by $s$ rectangle form a subspace of dimension $(m-i)(s-j)$, since the lowest and highest exponents in each variable add in a nonzero product. The residue of a fair binary word modulo $\bar G$ is consequently uniform on a vector space of dimension $mj+si-ij$. Any original endpoint determines this residue because every signed collision is a multiple of the primitive $G$ over the integers by Gauss's lemma. In particular its largest probability and the grid collision probability are each at most $2^{-mj-si+ij}$. This counts the restrictions imposed by the factor even when its boundary polynomials have small Mahler measure.

## Lifting each rectangle at all its high-order marks

Work in the dyad $2^n<p<2^{n+1}$. For each fitting tuple $(g,a,m,s)$ the translated grid occupies at most $ms\le2ns/g<n/5$ positions. It has at most $3^{ms}$ signed difference polynomials, each of degree below $n$. For each nonzero difference remove its initial monomial and fix its sign. Its endpoint coefficients are units, so every irreducible factor $P$ over the integers can be taken monic with unit constant coefficient and has $M(P)\le\sqrt{ms}$. There are at most $n3^{ms}$ such factors counting the candidates with repetition.

For each candidate $P$ and difference $J$ in the same box with $P\nmid J$, exclude the prime divisors of the nonzero integer $`\mathop{\mathrm{Res}}(P,J)`$. Root evaluation bounds its log absolute value by $n\log(ms)+n\log M(P)=O(n\log n)$. The exponents and side lengths have only polynomially many possibilities on this dyad. Consequently the total number of excluded primes is at most $n^{O(1)}9^{n/5}$, a vanishing fraction of the primes there. At a surviving prime either $x$ has no nonzero box relation, or an irreducible factor $P$ of one such relation reduces to zero at $x$. Every other zero difference at $x$ must then be divisible by $P$, and every difference divisible by $P$ reduces to zero there. Thus any root of $P$ gives exactly the same labeled partition on the rectangle. A cyclotomic factor of degree below $n$ has order $q\ll n^{3/2}$, using $\varphi(q)\gg q^{2/3}$ from the prime-power formula. Since the order of its reduction divides $q$, the high-order test excludes it. Apply the characteristic-zero result to a root of $P$. This transfer does not require a prior estimate on the full support.

For any fixed $\eta>0$ the same argument works for all boxes of distinct positions containing at most $(1/\log_2 9-\eta)n$ positions, whether or not (1) holds. This gives their labeled characteristic-zero partitions at each high-order mark where a collision occurs. At every sufficiently large prime, with no prime exceptions, one may instead test every box whose translated span is bounded by $D$ with $(D+1)^{2(D+1)}<p$: the nonzero resultant bound above is then below $p$, using the sharper bounds $\deg P,\deg J\le D$ and $ms\le D+1$ for distinct positions. This is a shorter-width variant of the existing deterministic lifting mechanism. [Deterministic shorter-width comparison](the-entire-small-support-spectrum-in-one-prime-cycle-at-full-width.md#every-partition-at-every-prime-beyond-an-explicit-bound)

There is also a sparse test at larger strides. Fix $0<\kappa<1/3$, $\varepsilon>0$ and an upper bound $ms=o(\log p)$ uniform on a prime dyad. Outside a density-zero set of primes, the same support law holds for every $x$ of order greater than $p^{\kappa+\varepsilon}$ and every tuple obeying (1) with $g,|a|\le p^\kappa$. The translated sections now have degree $p^{\kappa+o(1)}$ and there are $p^{2\kappa+o(1)}$ choices of tuples and signed pairs. Each nonzero resultant has log absolute value at most $\deg(P)\log(ms)+\deg(J)H(P)=p^{\kappa+o(1)}$. This costs at most $Y^{3\kappa+o(1)}$ exceptional primes on $Y<p\le2Y$. The elementary bound $\varphi(q)\gg_\eta q^{1-\eta}$ for each fixed $\eta>0$ follows by the prime-power formula, since $l-1\ge l^{1-\eta}$ for all sufficiently large primes $l$. Thus a cyclotomic label of degree $p^{\kappa+o(1)}$ has order less than $p^{\kappa+\varepsilon}$ for all sufficiently large $p$. Fixing $a=1$ allows every $\kappa<1/2$, because there are then only $p^{\kappa+o(1)}$ tuples and signed pairs.

Where a reciprocal lift is needed below, the original full-word theorem supplies one at all sufficiently slow high-order inputs, e.g. at cutoff $p^{33/100}$. Alternatively a lifted row of support at most $2^{33m/100}$ forces $M(\beta)$ below the plastic number by the finite atom bound. Then $H(\alpha)\le H(\beta)$ since $[\mathbb Q(\alpha):\mathbb Q(\beta)]\le g$, so $\alpha$ is reciprocal as well. [Reciprocity for slow inputs](a-cyclotomic-resultant-test-for-the-number-of-components-sharing-one-binary-partition.md#one-resultant-in-the-small-exponent-range)

## A simultaneous collision estimate for every number of rows

Let $c_m$ be the collision probability of a fair row and $c_{m,s}$ that of independent fair words on the entire rectangle. On the same prime set, simultaneously for every high-order mark and every fitting tuple satisfying (1),

```math
 \begin{split}
 |S|<2^m &: \qquad c_{m,s}=c_m^s,
 \\ |S|=2^m &: \qquad
 c_{m,s}\le\left(\frac{\binom{2s}{s}}{4^s}\right)^m .
 \end{split}
```

In particular the two-row collision probability in excess of separate collisions is at most $(3/8)^m$, without any reciprocity assumption. This estimate concerns the distribution of endpoint masses and complements the separate lower bound on support size.

For a free row, use the characteristic-zero quotient with the identical labeled partition, or the full box of independent formal symbols if there was no collision. In this model the additive group generated by the grid vectors is finitely generated and torsion free. Give its compact dual torus Haar probability measure. In each individual row the $m$ vectors are rationally independent, so their joint character values on the dual torus are Haar on the full $m$-torus. This follows either from Smith normal form or because every nontrivial monomial in those characters has zero integral. Denote the fair row laws in the model by $\mu_j$. Parseval and Hölder give

```math
 c_{m,s}=\int\prod_{j=1}^s|\widehat\mu_j|^2
 \le\prod_{j=1}^s\left(\int|\widehat\mu_j|^{2s}\right)^{1/s}
 =\left(\int_0^1|\cos(\pi t)|^{2s}\,dt\right)^m.
```

The last integral is $\binom{2s}{s}/4^s$ by its constant Fourier coefficient. Equality of the entire word partition transfers its collision probability back to the original field. The nonfree row case follows from exact independence of the row endpoint choices proved above. For an actual prime-field mark the left side is the ordinary Fourier average
```math
 \frac1p\sum_{\xi\in\mathbb F_p}
 \prod_{j=0}^{s-1}\prod_{i=0}^{m-1}
       \cos^2\!\left(\frac{\pi}{p}[\xi x^{gi+aj}]_p\right),
```
where any integer representative can be used. Thus the estimate controls the simultaneous Fourier overlap of these specific rows.

For words with exactly $\ell=\lfloor m/2\rfloor$ ones in each row there is a more precise comparison. Fix $s$. In the free-row case their grid collision probability is bounded by
```math
 (B_s+o(1))\sqrt m
       \left(\frac{\binom{2s}{s}}{4^s}\right)^m,\qquad
 B_s=\sqrt{2s}\,(2\pi\lambda_s)^{-(2s-1)/2}(\pi/2)^s,\qquad
 \lambda_s=\frac{s}{2(2s-1)}.
```
Indeed Hölder for each balanced row law again gives its aligned-row $2s$-th Fourier moment as an upper bound. In that comparison use two independent fair arrays of $s$ rows. Coordinatewise equality of the column sums has probability $(\binom{2s}{s}/4^s)^m$. Given this event, complement the second array. The columns become independent uniform $s$-subsets of $2s$ positions. The first $2s-1$ row margins determine the last, and their target vector consists of $\ell$ and $m-\ell$ entries, each within $1/2$ of its mean $m/2$. The single-column covariance on these first $2s-1$ coordinates is $\lambda_s(I-\mathbf1\mathbf1^{\mathsf T}/(2s))$, of determinant $\lambda_s^{2s-1}/(2s)$. The support differences generate $\mathbb Z^{2s-1}$ by exchanging any index with the omitted index. Fourier inversion therefore gives margin probability asymptotic to $\sqrt{2s}(2\pi m\lambda_s)^{-(2s-1)/2}$: the characteristic function has modulus less than one away from the identity, and its quadratic expansion there gives the Gaussian integral after rescaling by $\sqrt m$. Dividing by the unconditional probability $(\binom m\ell/2^m)^{2s}\sim(2/(\pi m))^s$ proves the estimate. In the nonfree case the exact product law persists for the conditioned single-row laws.

## Collision probabilities and a factor of width one

Suppose $\alpha$ is reciprocal. For exactly two rows, write $c_m$ for the collision probability of two independent fair row words evaluated at $\beta$, and $c_{m,2}$ for that of two independent fair grid words. Under (1),
```math
 0\le c_{m,2}-c_m^2\le m^{O(1)}(3/8)^m .
```
Any collision beyond separate row collisions has two nonzero row values, with signed difference polynomials $U,V$. By the two-row residue-order theorem the autocorrelations $U(Z)U(Z^{-1})$ and $V(Z)V(Z^{-1})$ must agree identically. For fixed nonzero $U$, the possible $V$ are obtained by distributing factors between each irreducible factor and its inverse, shifting, and choosing a sign. A reciprocal irreducible keeps its multiplicity. Each pair of nonreciprocal irreducibles with combined multiplicity $k$ contributes at most $k+1\le2^k$ possibilities. Their total combined multiplicity is at most $\log m/(2\log\theta)$, where $\theta$ is the plastic number, by the measure bound $M(U)\le\sqrt m$ and Smyth's theorem for each nonreciprocal factor. There are at most $2m$ shifts and signs. Thus the number of choices is polynomial in $m$. [Two-row autocorrelation test](primitive-newton-polygons-and-two-arithmetic-progressions-in-a-signed-return.md#two-rows-in-a-signed-return) · [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

The constant autocorrelation coefficient determines the number $k$ of occupied sites. A specified difference word with $k$ occupied sites has probability $2^{-m-k}$. For random $U$, this $k$ has the binomial distribution of parameters $m,1/2$. Averaging gives the stated $(3/8)^m$. For the unrestricted event of equal autocorrelations the exponential rate is exact since $U=V$ already has probability $(3/8)^m$. The zero polynomial contributes only when both differences are identically zero.

There is a separate full-area estimate using the boundary of $G$. Write $A_0(Z)$ for its nonzero lowest $W$-row, removing any monomial in $Z$. Its two extreme coefficients have magnitude one. In fact a generic exposing linear functional for each associated vertex of $G$ selects a unique vertex in each factor of its signed host. Their integer coefficients multiply to a sign. Normalize the leading sign of $A_0$ and put $H_0=\log M(A_0)$. If $A_0$ is a monomial take $H_0=0$. Put $I(H)=u\mathop{\mathrm{arctanh}}(u)-H$ at $u=\sqrt{1-e^{-2H}}$. The collision probability of the whole fair grid is bounded above by
```math
             2^{-mj}\exp\big(-m(s-j)I(H_0)\big).
```
To see this, conditioned on the previous coefficient rows of a signed difference $F$, its next row must occupy a prescribed residue modulo $A_0$ for the quotient coefficients of $F/G$ to remain Laurent polynomials. Formal division from the lowest $W$-row gives the prescribed residue recursively. Each difference row has largest residue probability at most that of a fair binary row, by conditioning on its subtracted binary word. The native atom estimate bounds this by $\exp(-mI(H_0))$, including reducible $A_0$. After $s-j$ successful rows the quotient is completely determined, as its $W$-degree is at most $s-1-j$. The final $j$ rows have prescribed full coefficient vectors, each of probability at most $2^{-m}$. This proves the inequality. [Finite-word atom estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

If $j=1$, write $G=A_0(Z)+WA_1(Z)$ with possible Laurent monomials restored. Reciprocity makes $A_1$ a shifted signed reversal of $A_0$, and irreducibility makes the two rows coprime. If $A_0$ is a monomial, $G$ is a signed binomial $W\pm Z^u$ after normalization. Vanishing at $(\beta,w)$ and nontorsion give $a=gu$, contrary to (1). Otherwise a reciprocal irreducible factor of $A_0$ would divide both rows, so $A_0$ has a nonreciprocal factor and $M(A_0)\ge\theta$. It follows that $|T|\ge2^m\exp(m(s-1)I(\log\theta))$, exponential in the full number of positions with an absolute rate even when the factor varies. Factors of $W$-degree at least two, with boundary rows of small measure, are not covered by that last estimate at the same rate. The support theorem still counts the specified translates. Its stride requirement allows them to occupy only a fraction of an arbitrary full interval and does not supply a uniform lower exponent at every ordinary multiplier.

## A strict two-row bound at reciprocal inputs

For a reciprocal input with a free row under (1), two rows satisfy
```math
 c_{m,2}\le B^m,\qquad
 B=\frac{2+e^{-4/5}}8 < \frac13 .
```
Thus their support has at least $B^{-m}$ endpoints. If the box has no collision, its collision probability is $4^{-m}$ and the bound holds directly. Otherwise the unique factor has $W$-degree one. With its rows $A_0,A_1$ as above, a difference $U+WV$ vanishes exactly when $U=A_0 Q$ and $V=A_1 Q$ for the same Laurent polynomial $Q$. Hence $U$ determines $V$. Moreover $|A_0|=|A_1|$ on the circle, so the two signed words have the same squared coefficient norm, equivalently the same number of occupied sites. For a fair binary difference write $p(U)$ for its probability. Then $p(U)=p(V)$ for every such pair. Summing $p(U)^2$ over the possible $U$ gives
```math
 c_{m,2}\le (3/8)^m\,\Pr(A_0\mid U_*),
```
where the tilted word $`U_*`$ has independent digits zero with probability $2/3$ and each sign with probability $1/6$.

Here is a quantitative bound on the tilted probability at every monic integral unit polynomial of measure at least $\theta$. Use the normalized contracting companion with $AA^{\mathsf T}=I-(1-a^2)vv^{\mathsf T}$ and $|\det A|=a=1/M(A_0)$. The original polynomial annihilates $A$. Set $a_0=\sqrt{3/5}$, so $a\le1/\theta<a_0$, put $\delta_0=\sqrt{1-a_0^2}$ and use the update $Y\mapsto AY+2a_0\delta_0 Dv$ for one tilted digit $D$. Starting from standard Gaussian density, the one-step ratio to that density depends only on $y=Y\cdot v$. Multiplying the ratio by $a$ and bounding each shifted Gaussian at variance $a^2$ by its unnormalized exponential at the larger variance $a_0^2$ gives, with $t=\delta_0 y/a_0$,
```math
 e^{-t^2/2}\left(\frac23+\frac{e^{-4/5}}3\cosh(2t)\right)
 \le \rho,\qquad \rho=\frac{2+e^{-4/5}}3 .
```
Indeed the ratios of the even Taylor coefficients of $\cosh(2t)-1$ to those of $e^{t^2/2}-1$ are $4^k/(2k-1)!!$ for $k\ge1$, with maximum $16/3$. We have $1+2e^{4/5}>16/3$, proving the inequality. Iterating gives Gaussian envelope $(\rho/a)^m$ times standard Gaussian density. Each tilted residue maps to one center of a component Gaussian whose peak is $a^{-m}$ times the original peak; its total weight is therefore at most $\rho^m$. Multiplication of all digits by the chosen translation scale does not change equality of polynomial residues. This proves the bound for $B$. [Contracting companion and tilted differences](../../solved-conjectures/research/lehmer-mahler-measure/biased-binary-differences-and-the-largest-polynomial-residue-class.md#the-biased-difference-and-the-gaussian-comparison)

For $s\ge2$ with $j=1$, impose the first $s-2$ successive row congruences, then bound the last pair at its prescribed value in the quotient. The two-row difference distribution attains its largest mass at zero by Cauchy–Schwarz, since it is the difference of two independent identically distributed endpoint sums. Thus $c_{m,s}\le B^m\exp(-m(s-2)I(\log\theta))$. When $j\ge2$, each of $t=\lfloor s/2\rfloor$ disjoint pairs of rows consists of $2m$ independent monomials in the quotient. The basis-block and Fourier arguments give $|T|\ge(1+t)^{2m}$ and $c_{m,s}\le(\binom{2t}{t}/4^t)^{2m}$, ignoring any remaining row. Consequently at reciprocal free-row inputs one has $c_{m,s}\le(C_2/s)^m$ for an absolute $C_2$, and $|T|\ge(1+\lfloor s/2\rfloor)^{2m}$ for all sufficiently large $s$ under (1). Higher-degree factors with small boundary measure are the case where the argument has yet to give a rate uniform in the full area $ms$.

