# The Freiman dimension and the degree at small Abel defect

Let $p$ be an $m$-bit prime, $b$ any positive integer, $z$ a nonzero residue and $y=z^b$ of multiplicative order at least $m$. Use natural logarithms. Put

~~~math
 \begin{gathered}
 B_l=\sum_{i=0}^{l-1}\{0,y^i\},\qquad B=B_m,\qquad S=\ln|B|,\qquad s=S/m,
 \\ f(a)=\ln(|B+aB|/|B|),\quad K=f(1),\quad
 \Lambda=\ln(|B_{2m}|/|B|),\quad r=1-1/m,
 \\ F=\frac{\sum_{j=1}^m r^{j-1}f(z^j)}{\sum_{j=1}^m j r^{j-1}},
 \qquad D=bmF-\Lambda .
 \end{gathered}
~~~

Assume $s\le\rho$ for a sufficiently small absolute constant $\rho>0$ and $m$ sufficiently large. We use the [finite Tauberian inequality and defect bound (3), (4), (7)](an-integer-denominator-for-a-small-abel-average-at-double-length.md#the-remaining-divergence-question). In particular $D\ge0$.

Let $R$ be the dimension over $`\mathbb F_p`$ of the space of functions $`g:B\to\mathbb F_p`$ with $g(0)=0$ preserving all two-term additive equalities in $B$. Let $`R_0`$ be the corresponding dimension for maps into $\mathbb Q$. These dimensions use the ordinary binary sums themselves. There is an absolute bound

~~~math
 \boxed{\displaystyle D(\Lambda+D)\gg b^2 K^2\gg b^2 R^2,
                    \qquad R\ge R_0.}                                 \tag{1}
~~~

**Small defects.** Fix $`0\le\theta<1`$ and $A>0$. Suppose $D\le A m^\theta$. At **every** such prime for sufficiently large $m$ there is a nontorsion algebraic unit $\beta$ reducing to $y$, of degree $d$, and a unit $\gamma\in\mathbb Q(\beta)$ reducing to $z$, with

~~~math
 \boxed{\begin{gathered}
    \gamma^b=\beta,\quad \ln M(\gamma)=\frac{\ln M(\beta)}b\le s/b,
    \\ d\le R_0\le R\ll \frac{\sqrt{D(\Lambda+D)}}b
                      \ll_A \frac{m^{(1+\theta)/2}}b .
 \end{gathered}}                                                       \tag{2}
~~~

In particular a bounded defect gives $`d\le R\ll_A\sqrt S/b`$ and $D\gg b^2d^2/S$. These estimates also force

~~~math
 \boxed{\displaystyle
    \frac{s}{b}\ge\left(\frac{18}{(1+\theta)^3}-o(1)\right)
                     \left(\frac{\ln\ln m}{\ln m}\right)^3 .}          \tag{3}
~~~

Thus throughout $s/b\le C(\ln\ln m/\ln m)^3$ with fixed $`C<18`$, some positive power of $m$ is a lower bound for $D$. The estimates are uniform in $b$. The result leaves open divergence of $D$ when $s$ tends to zero more slowly, or when $s$ is small and fixed.

The proof also lifts every multiplier producing even a single nontrivial collision between two binary rows, together with all such collisions. It uses a direct saturation argument for small integer relations. The [earlier inverse from one ordinary doubling](../2026-12-15/how-far-one-ordinary-binary-doubling-lifts-the-digit-alphabet.md) supplies a larger protected alphabet via lattice slopes and applies to much larger $K$ if an error in the count is allowed.

## The dimension of the actual equations

A function counted in $R$ is determined by its values on the $m$ generators. Indeed adding one bit at a time uses only equalities $u+v=(u+v)+0$ with all four entries in $B$. The complete constraints on these values are the rows

~~~math
 \mathcal C=\left\{c\in\{-2,-1,0,1,2\}^m:\sum_i c_i y^i=0\right\}.
~~~

Every such row is a difference of two pairs of binary words. Conversely these constraints ensure well-defined values on single words and then preservation of all the equalities. Thus $R$ is the codimension of the row span modulo $p$, and $`R_0`$ its rational counterpart. The rank can only decrease under reduction.

Take the quotient of $`\mathbb F_p^m`$ by the span of these rows. Denote the images of the coordinate vectors by $`v_i`$ and their binary sumset by $U$. Evaluation at $y$ factors through the quotient, and the rows ensure that the partitions for binary words and pairs of binary words are unchanged. In particular $`|U|=|B|`$ and $`|U+U|=|B+B|`$.

Choose a basis among the $`v_i`$ and let $C$ be its binary cube. Since $`2^R\le|B|`$ and $`|B|^2<p`$, the [cube inequality over a prime field (4)](../2026-12-14/how-much-each-modular-gcd-degree-adds-when-a-binary-power-list-doubles.md#a-binary-cube-in-characteristic-p) gives

~~~math
                    |U+U+C|\ge 2^R |B|.
~~~

Adjoin the basis directions to $U+U$ one at a time. Before adding $`\{0,v_i\}`$ the set is a sum with $`\{0,v_i,2v_i\}`$ as one summand. On each line in direction $`v_i`$ it is a union of cyclic intervals of length at least three. Each component grows by at most one, so each adjoining costs at most a factor $4/3$. Consequently

~~~math
                  K\ge R\ln(3/2).                                    \tag{4}
~~~

By the triangle inequality $K=f(zz^{-1})\le 2f(z)$. The cited defect bound gives $D(\Lambda+D)\gg b^2 f(z)^2$, proving (1).

There is a simultaneous version for any $a\ne0$. Quotient $`\mathbb F_p^{2m}`$ by the span of all differences of binary words on the concatenated list $`(y^i,ay^i)_{0\le i<m}`$ having equal endpoint. If the dimension is $R(a)$, the two individual image sumsets both have size $`|B|`$ and their sum has size $`|B+aB|`$. Now $`2^{R(a)}\le |B+aB|\le|B|^2`$, and $`|B|^3<p`$. In the same proof each chosen direction contributes at least a two-point interval, so adjoining it costs at most $3/2$. This gives $f(a)\ge R(a)\ln(4/3)$. The defect bound therefore gives $D(\Lambda+D)\gg b^2 R(z)^2$ directly.

## Why the rational gcd still vanishes at this prime

Write $q\cdot B$ for the sum of $q$ copies of $B$. The [binary digit-place estimate](../2026-12-15/how-far-one-ordinary-binary-doubling-lifts-the-digit-alphabet.md#choosing-the-slope-from-the-binary-observations) gives

~~~math
              \ln|q\cdot B|\le S+4\lceil\log_2(q+1)\rceil K .
~~~

By (1), $D\le A m^\theta$ and $\Lambda\le S$, we have $K\ln m=o(m)$. Hence

~~~math
         |4m\cdot B_{2m}|\le |4m\cdot B|^2
                               \le \exp(2S+o(m))\lt p .                  \tag{5}
~~~

Regard the rows of $\mathcal C$ as polynomials of degree below $m$. In width $2m$ let $V$ be the rational span of all their shifts by $0,\ldots,m-1$. **Every integral point of $V$ vanishes at $y$ modulo $p$.** Otherwise the integral points map onto the prime group. Choose a basis of $V$ from the shifted rows. By subtracting integer multiples of these basis vectors, reduce the real coordinates of any integral point in this basis to $[-1/2,1/2]$. The result is still integral with unchanged residue. There are at most $2m$ basis vectors and their entries have magnitude at most two, so the new ordinary coordinates have magnitude at most $2m$. The readings are contained in a translate of $`4m\cdot B_{2m}`$, contradicting (5).

There is a nonzero binary difference in $\mathcal C$ because $`S<m\ln2`$. After trimming its initial zeros and choosing its sign we get a monic row $W$ with constant term $\pm1$. Let $G$ be the monic rational gcd of the nonzero rows. It is integral with constant term $\pm1$, and $`\deg G\le R_0`$ since all rows are multiples of it.

We have $G\in V$. In a polynomial Bézout expression reduce the multipliers of the rows other than $W$ modulo $W$. Subtracting those products from $G$ leaves a multiple of $W$ of degree below $m+\deg W$, so its multiplier also has degree below $m$. All shifts used belong to $V$. Thus $G(y)=0$ in $`\mathbb F_p`$.

Choose any monic irreducible factor $P$ of $G$ with $P(y)=0$ and let $\beta$ be a root. Then $`d=\deg P\le R_0`$, and reduction $\beta\mapsto y$ on $\mathbb Z[\beta]$ preserves the entire binary and ternary partitions in both directions. Indeed every modular difference in either alphabet lies in $\mathcal C$, and divisibility by $P$ implies modular vanishing. The root is nontorsion. Otherwise its order $q$ would be at least $m$ and $`d=\varphi(q)\ge q/(1+\log_2 q)`$, impossible by the power bound on $R$. For the totient inequality the $i$-th distinct prime factor is at least $i+1$, so the product of the factors $l/(l-1)$ is at most one plus the number of distinct primes.

## Identifying the noncyclotomic part

Let $`G_1`$ be the monic rational gcd of just the signed binary differences vanishing at $y$ on the $m$ sites. Then $`P\mid G\mid G_1`$. With $H=\ln M(\beta)$ we claim

~~~math
            H\le \ln M(G_1)\le s,\qquad
            G_1/P\text{ is a product of cyclotomic polynomials}.     \tag{6}
~~~

The binary partition modulo $`G_1`$ is exactly the one at $y$, by definition and $`P\mid G_1`$. Apply the [contracting volume argument (5) and its converse](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) to the contracting roots of $`G_1`$ including multiplicity. To detail the extension, take Taylor coefficients up to one below the multiplicity at each selected root, with conjugate symmetry. Multiplication by the variable is contracting and the constant vector $1$ is cyclic by interpolation. The determinant loss on these coordinates is the sum of $`-\ln|\lambda|`$ over the selected roots with multiplicities. If the total reaches $1/50$, either one real singleton or conjugate pair has loss at least $1/100$, giving distinct binary readings on every 140th position by geometric domination, or one can stop at a total in $[1/100,1/50)$, adding the Taylor orders successively at each root. In the latter case the volume bound gives $S\ge m/100$. Both contradict small $s$. On the full contracting list the loss is therefore below $1/50$ and the volume bound gives $`S\ge m\ln M(G_1)`$, by the unit constant term.

The [uniform binary count (1)](a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums) at $\beta$ gives $S=mH+O(d\ln(2m))$. Thus

~~~math
           0\le \ln M(G_1/P)\ll d\ln(2m)/m
                          \ll_A m^{-(1-\theta)/2}\ln(2m).
~~~

Any nontorsion irreducible unit factor through degree $m$ has log measure $\gg (\ln\ln m/\ln m)^3$ by the [degree bound (3)](the-second-term-in-the-fourth-root-bound.md). This proves (6), including the absence of repeated copies of $P$. In particular the actual noncyclotomic polynomial is uniquely determined already by the ordinary binary collisions.

The same $P$ can be used in the [common-field construction](one-field-for-all-the-multipliers-that-lower-the-cost-of-two-rows.md#a-common-factor-for-all-the-widths) at its ordinary threshold $v=\ln\sqrt2+\tfrac12\ln(1/s)$. In fact the log covolume of all fitting shifts of $P$ in width $m$ satisfies

~~~math
                       V_m(P)\le mH+\tfrac d2\ln m .
~~~

To see this, use the $d$ rows of powers $0,\ldots,m-1$ at its conjugates. Their maximal minors are proportional to the complementary minors of the shift lattice, since the two row spaces are orthogonal under the bilinear pairing. The factor in absolute value is $`\sqrt{|\mathop{\mathrm{disc}} P|}\ge1`$ by the initial Vandermonde minor and the complementary triangular minor. Now apply Cauchy–Binet and the row norm bound. For any polynomial $`f_*`$ in (6) of that construction, its log covolume is at most $`4C_v`$, where the [ordinary comparison](the-abel-bound-for-two-rows-without-a-prefix-condition.md#lifting-the-ordinary-set) gives $`C_v\le 2S`$. Also $`\deg f_*\le2C_v/v`$. If $P$ and $`f_*`$ were coprime, their two shift lattices would sum to a full-rank sublattice of the reading kernel since the sum of the degrees is below $m$. This would give $`\ln p\le V_m(P)+V_m(f_*)\le 9S+o(m)`$ by the determinant inequality there. Thus $P$ divides every $`f_*`$, as required.

## Every colliding multiplier and a root of the original unit

Put $`E=(B-B)\setminus\{0\}`$. The set of residues $a\ne0$ for which $`|B+aB|<|B|^2`$ is exactly $E/E$. Every member of $E$ lifts to a signed sum at $\beta$. The lift is independent of its representation by the ternary partition. For any comparison of two products of $k$ signed sums, a nonzero difference in $\mathbb Z[\beta]$ has log absolute norm bounded by

~~~math
                        d\ln2+k(d\ln m+mH).
~~~

This follows embedding by embedding. A nonzero difference reducing to zero would have norm divisible by $p$. Since $d\ln m=o(m)$ and $H\le\rho$, all comparisons for $k\le4$ transfer exactly for small enough $\rho$. In particular taking quotients gives a well-defined lift $\ell:E/E\to\mathbb Q(\beta)^\times$ preserving every two-factor product equality, by clearing denominators. All two-row collisions at each such multiplier are preserved in both directions, by the same comparison. The reduction on these fractions uses denominators with nonzero residue. Also $R(a)\ge d$ for every $a\in E/E$. Indeed the rational analogue of the joint quotient maps onto $\mathbb Q(\beta)$ via the two lifted lists, since the first $d$ powers in the first list are a basis. Reduction of the defining matrix modulo $p$ can only increase the quotient dimension.

We have $`b\ll_A m^{(1+\theta)/2}`$ by (1) and $R\ge1$. Also $S\ge mH\gg m(\ln\ln m/\ln m)^3$, so $D=o(S)$. The [absolute error in (4)](an-integer-denominator-for-a-small-abel-average-at-double-length.md#a-finite-tauberian-inequality-for-subadditive-sequences) at endpoint $bm$ gives for $1\le j\le b\le m$,

~~~math
 f(z^j)\le j F+O\!\left(\frac{\sqrt{D(\Lambda+D)}}{b}\right)
          \le \frac{\Lambda+D}{m}+O(\sqrt{D(S+D)})=o(S).
~~~

Consequently $z,z^2,\ldots,z^b$ all lie in $E/E$. Since $\ell(1)=1$ and $\ell(y)=\beta$, the two-factor identities give $\gamma^b=\beta$ for $\gamma=\ell(z)$. No comparison of products of length $b$ is needed. This element and its inverse are integral by the monic equations over the ring of integers with right sides $\beta$ and $\beta^{-1}$. The fields generated by $\gamma$ and $\beta$ coincide, so taking the $b$-th power multiplies log Mahler measure by $b$. This proves (2).

In fact the binary supports at $\beta$ through width $2m$ and the mixed supports at $\beta,\gamma^j$ for $1\le j\le m$ all transfer, whether or not $z^j$ belongs to $E/E$. Each difference has log norm at most $d\ln(2m)+2mH$ when nonzero, using $`|\sigma\gamma|^b=|\sigma\beta|`$ at every embedding $\sigma$. This is below $\ln p$.

Finally put $a=(1+\theta)/2$. For sequences with $s/b\to0$, the unit $\gamma$ has log measure tending to zero, so $d\to\infty$. Applying the same degree bound to $\gamma$ with $`d\ll_A m^a`$ yields

~~~math
       \frac{s}{b}\ge\ln M(\gamma)
          \ge\left(\frac{9}{4a^3}-o(1)\right)
                       (\ln\ln m/\ln m)^3.
~~~

Here $\ln\ln d/\ln d$ is decreasing for large $d$. Sequences violating (3) would necessarily have $s/b\to0$, so this proves the uniform assertion. For any fixed $`C<18`$, choose $`0<\theta<1`$ with $18/(1+\theta)^3>C$ and take $A=1$. This proves the stated power lower bound.
