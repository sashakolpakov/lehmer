# Using cyclotomic partition asymptotics to bound the last exceptional degree

There is a count at ordinary degree $N$ for which a single small-measure polynomial of degree $d$ makes a permanent contribution proportional to $d$. Consequently an upper bound on a **lower limit**, with no effective onset, gives a numerical last degree. At threshold $6/5$ the contribution from the known catalogue has limit 56. If another admissible polynomial has measure below $6/5$, the lower limit is at least 168. The missing estimate concerns the full count over squarefree integer polynomials.

## Two finite counts

Let $C_N$ count squarefree products of cyclotomic polynomials of total degree $N$, with $C_0=1$. Write $\varphi$ for Euler's totient. Boyd and Montgomery proved, for constants $a,b>0$,

```math
 C(z)=\sum_{N\ge0}C_Nz^N=\prod_{m\ge1}(1+z^{\varphi(m)}),\qquad
 C_N\sim a N^{-3/4}\exp(b\sqrt N),\qquad
 b=\sqrt{2}\,\zeta(2)\sqrt{\zeta(3)/\zeta(6)}.
```

The distinct-factor version matters because the determinant estimate below uses squarefreeness. To compute $C_N$, only $m\le2N^2$ need be considered, by $m\le2\varphi(m)^2$. [Boyd and Montgomery, *Cyclotomic partitions*](https://www.degruyterbrill.com/document/doi/10.1515/9783110848632/html) · [Statement of the distinct-factor asymptotic](https://portal.mardi4nfdi.de/wiki/Item:Q3474727)

For a squarefree monic integer polynomial $F$ of degree $N$ with $|F(0)|=1$, let $R(F)=\Delta_{N^2}(F)/\Delta_{N^2-1}(F)$, where $\Delta_j$ is the Gram determinant of the coefficient vectors of $F,XF,\ldots,X^{j-1}F$. Fix $1<T<2$. Count $F$ when $R(F)<T^2$. Let $U_T(N)$ be their number. Among the roots of $F$ which are not roots of unity, declare two equivalent when their quotient is a root of unity. Let $w(F)$ be the number of equivalence classes. Define

```math
 W_T(N)=\sum_{F:\,R(F)<T^2} w(F)^2,\qquad
 L_T=\liminf_{N\to\infty}\frac{b\,W_T(N)}{2\sqrt N\,C_N}.
```

The sum ranges over the same degree-$N$ inputs as $U_T(N)$. Both counts are finite computations. Indeed $M(F)\le\sqrt{R(F)}$, so a passing polynomial has $|[X^i]F|\le T\binom Ni$. The root-of-unity tests for roots and their pairwise quotients need only orders through $2N^4$, since their degrees are at most $N^2$. The square in the weight counts ordered pairs of classes, including the diagonal.

## A contribution at every sufficiently large degree

Take an admissible $P$ of degree $d$ with $M(P)<T$. Here admissibility means monic, irreducible, reciprocal, of even degree at least eight, with unit constant term, coefficients bounded by $2^{d+1}$ and no root-of-unity quotient between distinct roots. For $j\ge1$ and any squarefree cyclotomic product $H$ of degree $N-dj$, form

```math
                         F(X)=P(X^j)H(X).
```

It is squarefree and $M(F)=M(P)$. Its $dj$ nontorsion roots form exactly $d$ classes, one over each root of $P$. The cyclotomic factors of $F$ recover $H$. The gcd of the positive exponents in $P$ is one, since a larger gcd would supply two roots with a torsion quotient. The corresponding gcd for the remaining factor is therefore $j$, which recovers $P$. This proves disjointness even for different inputs at the same degree.

All of these products pass the determinant test once $N$ is sufficiently large for the fixed $P$. This is uniform in $j$ and $H$. The squarefree Gram bound is

```math
 0\le \log\sqrt{R(F)}-\log M(F)
 \le\frac{(N-1)\log M(F)+(N/2)\log(N^2+N)}{N^2}.
```

The right side tends to zero at fixed measure. This step explains the strict measure threshold, including when $T$ is itself a Mahler measure. [Squarefree determinant estimate](reading-the-degree-cutoff-from-a-determinant-count.md)

Boyd and Montgomery's asymptotic gives, for each fixed $d$,

```math
 \sum_{j\ge1,\,dj\le N} C_{N-dj}
      \sim \frac{2}{bd}\sqrt N\,C_N.                         \tag{1}
```

Indeed, uniformly for $h\le A\sqrt N$ at fixed $A$, one has $C_{N-h}/C_N=(1+o(1))\exp(-bh/(2\sqrt N))$. On $0\le h\le N/2$ this ratio is at most a constant times the same exponential. On $h>N/2$ it is exponentially small in $\sqrt N$ up to a polynomial factor, including $h=N$. Summation along multiples of $d$ is now a Riemann sum, and the part past $A\sqrt N$ has an exponentially decreasing bound in $A$. Multiplying (1) by the weight $d^2$ and taking any finite set of distinct inputs proves

```math
                   L_T\ \ge\ \sum_{P:\,M(P)<T}\deg P .        \tag{2}
```

Here the sum is over the admissible list and may be infinite. Reflection pairs $P(X)$ with the distinct $P(-X)$ at the same degree. Thus **any proved bound $L_T\le K<\infty$ leaves only degrees $d\le\lfloor K/2\rfloor$ to check**. Above that cutoff $M(P)\ge T$ and hence $R(P)\ge T^2$. Taking the minimum with the finitely many exact ratios below the cutoff gives a uniform positive margin above one.

## Calibrating the upper bound at six fifths

The existing census through stable degree 55 supplies exactly four templates, two of degree 10 and two of degree 18, related in pairs by reflection. Stable degree of a root $\alpha$ means $\min_{m\ge1}[\mathbb Q(\alpha^m):\mathbb Q]$. Every noncyclotomic irreducible of stable degree at most 55 and measure below $6/5$ is a substitution of one of the four templates. All of those substitutions are irreducible. Their measures lie between $7/6$ and $6/5$, so two cannot occur in a passing product. [Census, substitution classification and exact checks](the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65)

It follows that the weighted count restricted to inputs whose noncyclotomic factors have stable degree at most 55 is **exactly**

```math
    2\cdot10^2\sum_{j\ge1} C_{N-10j}
      +2\cdot18^2\sum_{j\ge1} C_{N-18j}
```

at all sufficiently large $N$, setting $C_h=0$ for $h<0$. The restricted unweighted count has the same expression with the two squared degrees removed and with $C_N$ added. In the normalization $b/(2\sqrt N C_N)$ their limits are respectively $56$ and $2/10+2/18=14/45$. The restricted class allows unbounded ordinary degree.

For the full count there are two possibilities. If an additional admissible $P$ has $M(P)<6/5$, then $d\ge56$ and its reflection adds the same contribution, so (2) gives $L_{6/5}\ge56+112=168$. If no such $P$ exists, every passing noncyclotomic factor has stable degree at most 55. In fact the product of conjugates within each torsion-quotient class gives a power-stable unit of that stable degree and the same Mahler measure. At measure below $6/5$ the low-degree and reciprocity bounds put its polynomial on the admissible list. Hence the restricted formula gives the full limit in this case. [Class-product reduction](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

Thus a proof of $L_{6/5}<168$ would finish the search for all admissible polynomials below measure $6/5$. More generally, a bound $L_{6/5}\le K$ forces **every additional degree** to satisfy $d\le\lfloor(K-56)/2\rfloor$. The known four already have $R(P)>36/25$ at their own degrees. [Exact Gram comparisons](reading-the-degree-cutoff-from-a-determinant-count.md#an-exact-evaluation-on-an-infinite-family)

There is a version using only integer counts. Call the explicit two-sum expression above $W_{55}(N)$. If $W_{6/5}(N)\le A W_{55}(N)$ along any unbounded sequence for a fixed $A\ge1$, every additional degree satisfies

```math
                             d\le\lfloor 28(A-1)\rfloor .       \tag{4}
```

For example, a factor of ten would leave degrees through 252; any fixed factor below three would leave no degree beyond the existing census. No rate of convergence enters (4). The expression for $W_{55}$ already counts exactly the classified inputs at $N=1024$, because their measures are below $119/100$ and the uniform Gram error there is less than $\log(120/119)$. At that degree $C_N=160692216950397253528816439604906$ and $W_{55}(N)=168055564784846782966541732221803824$. Both integers can be computed by truncating the product for $C(z)$ before using the two sums. [Uniform padding threshold](reading-the-degree-cutoff-from-a-determinant-count.md#an-exact-evaluation-on-an-infinite-family)

In fact the normalized full count at $6/5$ always has a limit in $[56,\infty]$. Infinitely many admissible polynomials below the threshold force divergence by (2). If one of them has $M(P)^2<6/5$, the two-substitution calculation below gives divergence as well, since each product has positive weight. In the remaining case there are finitely many admissible polynomials below the threshold and each has measure at least $\sqrt{6/5}$. The class-product reduction then bounds the stable degrees of all passing factors. At most one noncyclotomic factor can occur. The bounded-stable-degree classification gives finitely many templates $B$, with irreducible substitutions $B(X^j)$ allowed on a periodic set of positive integers of density $\rho_B$. Their measures are strictly below the threshold, so padding by any squarefree cyclotomic product passes uniformly for large $N$. In (1), restricting $j$ to this periodic set multiplies the asymptotic by $\rho_B$, by summing over its residue classes. If $s_B$ is the stable degree, all these substitutions have $s_B$ nontorsion root classes. The resulting full limit is $\sum_B\rho_B s_B^2/\deg B$. This proves existence of the limit without determining which alternative holds. [Finite templates and periodic substitution indices](the-rational-degree-series-at-bounded-stable-degree.md#the-degree-series-for-products-of-distinct-factors)

## A weaker upper bound suffices for a positive gap

The unweighted count also gives a test. For any $a_0\ge0$, suppose $U_T(N)=O(N^{a_0}C_N)$ along even one unbounded sequence of integers $N$. Put $k=\lfloor2a_0\rfloor+1$. Then every admissible $P$ satisfies

```math
                         R(P)\ge M(P)^2\ge T^{2/k}.             \tag{3}
```

To prove this, suppose $M(P)^k<T$. Take $k$ distinct positive integers $j_1<\cdots<j_k$ and multiply their substitutions $P(X^{j_i})$ by any squarefree cyclotomic product of the complementary degree. The substitutions are pairwise coprime. For a common root $\gamma$, the houses of $\gamma^{j_i}$ and $\gamma^{j_l}$ would be equal because they are conjugates, while these houses are distinct powers of the house of $\gamma$, which exceeds one. Thus different index sets yield different products. All pass for sufficiently large $N$. Their exact degree series before applying the Gram test is

```math
               C(z)\frac{z^{dk(k+1)/2}}{\prod_{i=1}^k(1-z^{di})}.
```

Its coefficient at $N$ is asymptotic to $C_N N^{k/2}(2/(bd))^k/k!$. To see this, write the exponents from the denominator as $h=d\sum_{i=1}^k i t_i+dk(k+1)/2$, $t_i\ge0$. The same bounds as in (1) apply, with a $k$-dimensional Riemann sum on $t_i/\sqrt N$. Its integral is $\prod_{i=1}^k 2/(bdi)$. The exponential bounds control its tail since the number of tuples through weight $h$ is $O_{d,k}((1+h)^k)$. Since $k/2>a_0$, this contradicts the proposed upper estimate on every unbounded sequence. [Unpadded substitution count](reading-the-degree-cutoff-from-a-determinant-count.md#a-polynomial-upper-bound-would-also-suffice)

For example, $U_{6/5}(N)=o(N C_N)$ along one unbounded sequence would already give $R(P)\ge6/5$ in every admissible degree, by the two-substitution lower bound. An estimate as precise as $\log U_T(N)=b\sqrt N+o(\sqrt N)$ could still allow the relative factor $\exp(N^{1/4})$, which exceeds every polynomial. The Boyd–Montgomery asymptotic supplies $C_N$. Dubickas and Konyagin obtain the purely cyclotomic count in a range where the allowable measure tends to one with the degree. Their upper estimate at fixed $T=6/5$ allows exponential growth on the degree scale. An upper bound on the unrestricted weighted or unweighted count at the scales above remains open. [Dubickas and Konyagin, main theorem](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3)
