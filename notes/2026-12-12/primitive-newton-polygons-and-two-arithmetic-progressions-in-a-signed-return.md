# Primitive Newton polygons and two arithmetic progressions in a signed return

Every sufficiently slow reciprocal algebraic unit is a zero of a signed return that lifts to an absolutely irreducible reciprocal Laurent polynomial in two primitive variables. Its Newton polygon is a parallelogram of lattice width at most two with exactly four boundary lattice points. Every edge polynomial is a signed binomial of lattice length one. A uniform positive lower bound for the measures of the nontorsion factors of these sections would imply Lehmer's conjecture.

The lattice area still gives arithmetic information. In the construction below, a root of the original reciprocal return has degree strictly smaller than the area of the primitive parallelogram. More generally, for two rows of a signed return supported on arithmetic progressions of common step, an autocorrelation calculation bounds the degree of a power of the input by twice the length of its rows. It also bounds the additive order of their displacement modulo their common step. All statements concern individual irreducible factors, even if the signed return has many other factors.

## Two rows in a signed return

Let $\alpha$ be a nontorsion algebraic unit conjugate to its inverse. Suppose $g\ge1$, $a\in\mathbb Z$ and

```math
 U(\alpha^g)+\alpha^a V(\alpha^g)=0
```

for nonzero integer polynomials $U,V$ of degrees at most $m$. A monomial shift of a row is absorbed into $a$ and a common shift of the return. Thus $m$ measures the span of each row in units of its step. Put $U^\iota(Z)=U(Z^{-1})$ and likewise for $V$. Assume the two row values are nonzero and $D=UU^\iota-VV^\iota$ is not identically zero. With $r=\gcd(g,a)$, $\beta=\alpha^g$ and $\gamma=\alpha^r$ we have

```math
 \mathbb Q(\gamma)=\mathbb Q(\beta),\qquad
 \deg\beta\le 2m,\qquad
 \frac gr H(\gamma)=H(\beta)
     \le \log\big(\|U\|_2^2+\|V\|_2^2\big),
```

where $H(x)=\log M(x)$ and the norms are Euclidean norms of coefficient vectors. In particular, for signed coefficients,

```math
 \frac g{\gcd(g,a)}
   \ll \frac{\log^4(3m)}{(\log\log(3m))^3},\qquad
 H(\alpha)\gg
   \left(\frac{\log\log(3m)}{\log(3m)}\right)^3 .
```

These constants are absolute. If $V$ is a signed monomial, shift it to a constant. Both hypotheses then hold whenever $U$ has at least two terms. This gives a bound for a return with an arbitrary exceptional term and every other term in a single progression of length $m+1$.

Indeed, the return at $\alpha^{-1}$ and the original return give $D(\beta)=0$. Clearing powers of $Z$ gives a nonzero integer polynomial of degree at most $2m$. On the unit circle the absolute value of $D$ is bounded by $|U|^2+|V|^2$. Jensen's inequality for the circle average and Parseval bound its logarithmic Mahler measure by the stated coefficient norm. The primitive minimal polynomial of $\beta$ is an integer factor, so it satisfies this upper bound too. Both $\gamma^{g/r}=\beta$ and $\gamma^{a/r}=-U(\beta)/V(\beta)$ belong to $\mathbb Q(\beta)$. Bézout gives $\gamma$ itself. The two degrees are equal, hence $H(\beta)=(g/r)H(\gamma)$. With signed coefficients the displayed upper bound is at most $\log(2m+2)$. Apply Dobrowolski's lower bound to $\gamma$ of degree at most $2m$. This bounds $g/r$, the additive order of $a$ modulo $g$. [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

For the bound directly at $\alpha$, take $K=\mathbb Q(\beta)$, $E=\mathbb Q(\alpha)$, $e=[E:K]$, and $v=N_{E/K}(\alpha)$. We have $v^g=\beta^e$, so $v$ is a nontorsion algebraic unit and its absolute logarithmic height is $e$ times that of $\alpha$. Hence $H(\alpha)=[K:\mathbb Q]h(v)\ge H(v)$, and $\deg v\le2m$. Apply Dobrowolski to $v$, absorbing bounded degrees into the constant. Dimitrov gives the simple explicit alternative $H(\alpha)\ge(\log 2)/(8m)$, since $M(v)$ is at least its house. For a constant $V$ of modulus one and nonmonomial $U$, the outermost coefficient of $UU^\iota$ is nonzero at a nonzero exponent, as required. [Dimitrov's house bound](https://annals.math.princeton.edu/articles/22975)

For fixed $m$ there are only finitely many possible values of $\beta$ for signed rows satisfying these hypotheses. The bound for $g/r$ then leaves only finitely many possible $\gamma$. In particular the original inputs lie on finitely many rational multiplicative lines, independently of the spacing or shift. When $D$ is identically zero, the autocorrelation supplies no annihilating polynomial. Reflected blocks give entire families in that case. The existing separated-block estimate treats their off-circle conjugates. [Autocorrelations of two sparse blocks](../2026-12-11/how-two-sparse-blocks-at-arbitrary-positions-force-conjugates-onto-the-circle.md) · [Reciprocal trinomial pairs](../../solved-conjectures/research/lehmer-mahler-measure/the-mahler-mass-of-each-factor-in-reciprocal-trinomial-pairs.md)

## Several rows and isolated torus points

Let $F(Z,W)$ have signed coefficients and bidegree $(m,s)$ after removing its initial monomial, where $m,s\ge1$. Suppose $F$ and $F^\iota(Z,W)=F(Z^{-1},W^{-1})$ have no common curve component in the complex torus. Given $F(\alpha^g,\alpha^a)=0$ at a reciprocal unit, the point $(\beta,w)=(\alpha^g,\alpha^a)$ also belongs to the zero set of $F^\iota$. All such torus intersections are isolated. Their total count with multiplicities is at most $2ms$, the normalized mixed volume of two copies of the containing rectangle. Bézout for the exponents gives $\mathbb Q(\beta,w)=\mathbb Q(\alpha^r)$ for $r=\gcd(g,a)$. All conjugate points are counted, so
```math
 \deg(\alpha^r)\le2ms,\qquad H(\alpha)\ge\frac{\log2}{8ms}.
```
For the second assertion take the relative norm to $\mathbb Q(\alpha^r)$ as above. [Bernstein's bound on isolated torus solutions](https://www.sciencedirect.com/science/article/pii/S000187080800073X)

For fixed $s$ the residue order $g/r$ still satisfies the preceding polylogarithmic bound with a constant depending only on $s$. Indeed put $F^\vee=Z^mW^sF^\iota$. After removing monomial factors, the resultant of $F$ and $F^\vee$ in $W$ is nonzero and vanishes at $\beta$. On the unit circle each row of its Sylvester matrix has Euclidean norm at most $(m+1)\sqrt{s+1}$. Hadamard's determinant inequality gives $H(\beta)\le2s\log((m+1)\sqrt{s+1})$. The $W$-polynomial $F(\beta,W)$ cannot vanish identically, as the minimal polynomial of the reciprocal $\beta$ would then be a common vertical factor of $F$ and $F^\vee$. Thus $[\mathbb Q(\alpha^r):\mathbb Q(\beta)]\le s$. The identical absolute-height calculation gives $(g/r)H(\alpha^r)\le sH(\beta)$, and Dobrowolski applies in degree at most $2ms$.

In any rank $k$, suppose $k$ rational Laurent-polynomial return equations have an isolated common torus point $(\alpha^{e_1},\ldots,\alpha^{e_k})$. If $v=\gcd(e_1,\ldots,e_k)>0$, this point generates $\mathbb Q(\alpha^v)$ by Bézout. Its degree is at most the normalized mixed volume $V$ of the $k$ Newton polytopes by the same count of isolated conjugate points. Hence $H(\alpha)\ge(\log2)/(4V)$ by the relative norm and Dimitrov. Primitivity of the exponents means $v=1$ and bounds the degree of the original input itself. This estimate applies to any isolated point even when there are additional positive-dimensional components elsewhere. It requires separate equations that isolate the point. The following reciprocal construction explains the limitation of an individual hypersurface.

## A primitive parallelogram for an original return

Let $f(T)$ be any signed polynomial with $f(\alpha)=0$ at such a reciprocal unit. Strip its initial monomial. It has degree $d$, nonzero constant term and at least three terms, since a signed binomial has only torsion roots. Write $c$ for its leading sign and $`f^*(T)=T^d f(1/T)`$. The polynomial

```math
 U_0(T)=f(T)+T^{d+1}f^*(T)
```

is a reciprocal signed return of degree $N=2d+1$. Its blocks have disjoint supports, and the two consecutive central terms are $cT^d+cT^{d+1}$. Subtract these terms to give $A(T)$. Let $g$ be the gcd of its nonzero exponents. It divides $N$, and $\gcd(g,d)=1$. Write $q=N/g$ and $B(T^g)=A(T)$. The primitive two-variable polynomial and its section are

```math
 F(Z,W)=B(Z)+cW+cZ^qW^{-1},\qquad U_0(T)=F(T^g,T^d).
```

The section maps its monomials to distinct exponents and preserves their signs. Its direction $(g,d)$ is primitive. The support differences of $F$ generate $\mathbb Z^2$ because the exponents of $B$ have gcd one and $W$ is present. The four vertices are $(0,0),(0,1),(q,0),(q,-1)$. They form a parallelogram of area $q$ in the lattice of its support, or normalized volume $2q$. Its two side directions $(0,1),(q,-1)$ are primitive, so its only boundary lattice points are its four vertices. All other monomials are on its central diagonal. Inversion around the center of the parallelogram exchanges the $W$ terms and reverses $B$, so $F$ is reciprocal.

The polynomial is absolutely irreducible. As a quadratic in $W$ after clearing $W^{-1}$, its discriminant is $B(Z)^2-4Z^q$. A rational square would have a square root $L\in\mathbb C[Z^{\pm1}]$ by integral closedness. Then $(B-L)(B+L)=4Z^q$ would force both factors to be Laurent monomials, so $B$ would have at most two terms. In fact $U_0$ has at least six terms, four of which remain after the central pair is removed. The quadratic has unit leading coefficient in the Laurent ring, proving the assertion.

The special role of the central pair allows reconstruction of the input. Write $f(T)=C(T^g)+cT^d$. The polynomial $C$ has at least two terms and degree at most $\lfloor d/g\rfloor=(q-1)/2$, using that $g$ divides $2d+1$. With $\beta=\alpha^g$ the reciprocal equations give

```math
 C(\beta)C(\beta^{-1})=1,\qquad
 \alpha=\frac{\beta^q}{C(\beta)^2},\qquad
 [\mathbb Q(\alpha):\mathbb Q]\le 2\deg C\le q-1 .
```

The middle identity follows from $qg-2d=1$. The possible inputs for fixed $q$ are finite, since $\beta$ satisfies the displayed autocorrelation equation for one of finitely many nonmonomial signed $C$. Thus the area is an integer bound on the degree of the actual root, even when the two powers used in the specialization are very large. The bound on $g$ from the two-row theorem applies with $m=\deg C$ and $r=1$.

For example, Lehmer's degree-ten polynomial divides $f(T)=1-T^3-T^6-T^{18}+T^{19}$. Here $g=3$, $q=13$ and $C(Z)=1-Z-Z^2-Z^6$. The autocorrelation polynomial factors as

```math
 Z^6(C(Z)C(Z^{-1})-1)
 =-(Z^2+Z+1)
 (Z^{10}-2Z^9+2Z^7-Z^6-Z^5-Z^4+2Z^3-2Z+1).
```

The degree-ten factor is the minimal polynomial of the cube of Lehmer's number, since the reconstruction gives equality of the fields. The bound from the primitive area in this example is $12$.

## What polygon data alone can imply

For every nontorsion algebraic unit with $H(\alpha)<\log2$ there is a nonzero signed polynomial vanishing at $\alpha$. Indeed, for fixed $\alpha$ the number of distinct values of the width-$`n`$ binary words is $O_\alpha((n+1)^{\deg\alpha}M(\alpha)^n)$, eventually less than $2^n$. Below the plastic number every nontorsion algebraic integer is reciprocal by Smyth. Thus, if a sequence of nontorsion units tends to measure one, each sufficiently late unit is a root of a section of the absolutely irreducible parallelograms just constructed. The areas must tend to infinity by their degree bounds and Northcott. Conversely Lehmer's conjecture gives a uniform positive factor gap for all these sections. This proves the claimed equivalence for this family. The four primitive edges, bounded lattice width and injectivity on support are compatible with unbounded area. The known theorem for a fixed tempered polygon polynomial allows its constant to depend on that polynomial. [Native embedding bound](../../solved-conjectures/research/lehmer-mahler-measure/counting-multipliers-in-one-interval-of-binary-subset-sum-sizes.md#interpolating-between-native-support-sizes) · [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169) · [Fixed tempered polynomial](../../solved-conjectures/research/lehmer-mahler-measure/factor-degrees-on-tempered-curves-and-dehn-filling-trace-fields.md)

The distinction between the measure of a signed host and that of the selected irreducible factor also matters here. The bounded-term Mahler bound controls the whole polynomial. Fixed sparse inputs give a factor gap when polynomial arithmetic isolates that factor. Neither assumption follows from four primitive boundary edges, since the number of interior coefficients is unrestricted. [Bounded-term Mahler measures](https://arxiv.org/abs/1606.04376) · [Factors isolated by sparse arithmetic](../../solved-conjectures/research/lehmer-mahler-measure/a-uniform-gap-for-factors-isolated-by-sparse-polynomial-arithmetic.md)

## The original prime-field word

Fix $0<\delta\le33/100$, take $n=\lfloor\log_2p\rfloor$, and consider $x$ of order greater than $(\log p)^2$ with $|S_n(x)|\le p^\delta$. On a density-one set of primes it has a nontorsion algebraic lift $\alpha$ with exactly the same labeled word partition. This lift is reciprocal. Indeed the finite atom bound gives $I(H(\alpha))\le(\delta+o(1))\log2$, whereas $I(\log\theta)>(33/100)\log2$ for the plastic number $\theta$. At any such prime every signed two-row relation of span less than $n$ at $x$ is a relation at $\alpha$ provided its collected coefficients are signed, since it is an equality of two binary words. Nonvanishing at $x$ of signed rows in the window guarantees their nonvanishing at the lift. Hence the bound on the residue order applies directly to these original returns. In particular no return with a singleton outside a progression of length $m+1$ can have residue order exceeding $O(\log^4(3m)/(\log\log(3m))^3)$. More generally an overlapping representation is covered whenever its nonzero-row and signed-word hypotheses hold. [Simultaneous exact lifting](the-entire-small-support-spectrum-in-one-prime-cycle-at-full-width.md#consequence-for-ordinary-geometric-progressions) · [Reciprocity at this cutoff](a-cyclotomic-resultant-test-for-the-number-of-components-sharing-one-binary-partition.md#one-resultant-in-the-small-exponent-range)

More explicitly, on a density-one set of primes every high-order $x$ satisfying the two-row hypotheses in that word obeys

```math
                    |S_n(x)|>p^{1/(9m)}.
```

Take the density-one set at cutoff $33/100$. The conclusion holds immediately above the cutoff. For a slow input, the norm argument gives $H(\alpha)\ge(\log2)/(8m)$. The finite atom bound then gives $|S_n(x)|\ge e^{nI(H(\alpha))}$. Its positive series and concavity of $t\mapsto1-2^{-t/4}$ give

```math
 I(H(\alpha))\ge\frac{1-2^{-1/(4m)}}2
       \ge\frac{1-2^{-1/4}}{2m}>\frac{\log2}{9m}.
```

The strict constant absorbs the floor in $n$ uniformly for all $m\ge1$. [Finite-word atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

One can test returns extending beyond the measured word. Fix $0<\kappa<1/3$ and $m_{\max}(Y)=o(\log Y)$ on dyads $Y<p\le2Y$. Both the support bound and the residue-order bound hold simultaneously at all the slow inputs for $m\le m_{\max}(Y)$, $1\le g\le p^\kappa$, $|a|\le p^\kappa$, signed rows, nonzero row values at the mark and $D\ne0$. Indeed the slow labels have degree $O(\log Y)$, bounded measure, and number $Y^{o(1)}$ on the dyad. For each possible label, pair of exponents and signed rows, a native value of the return which is nonzero has integer absolute norm with logarithm at most

```math
 \deg(\alpha)\log(2m+2)+(gm+|a|)H(\alpha)=Y^{\kappa+o(1)}.
```

Here translating the Laurent support multiplies by a unit. There are $Y^{2\kappa+o(1)}$ tests, so removing the dyadic primes dividing these norms costs at most $Y^{3\kappa+o(1)}=o(Y/\log Y)$. All remaining modular zero values lift to native zero values. Above the slow cutoff the support bound again holds directly. [Dyadic norm sieve for polynomial relations](a-lower-bound-for-one-binary-support-satisfying-boyds-seven-term-relation.md#transfer-to-the-original-prime-field-word)

For the coprime several-row template of bidegree $(m,s)$, the same finite-word proof gives $|S_n(x)|>p^{1/(9ms)}$. In either support bound one may also use Dobrowolski to obtain the exponent $\gg(\log\log(3ms)/\log(3ms))^3$, using $s=1$ for the two-row bound. Indeed the input measure is bounded below by this quantity up to an absolute constant, and $I(h)/h$ stays bounded away from zero for positive $h$ in a bounded interval containing those lower bounds. For each fixed $s$, the extension to $g,|a|\le p^\kappa$ costs the same dyadic prime count, since there are at most $3^{(s+1)(m+1)}=Y^{o(1)}$ templates and their sections have exponent span at most $gm+s|a|$.

There is always a reflected return of the stated shape inside the same measured word. Pigeonhole gives two equal binary readings in the first $\lfloor\delta\log_2p\rfloor+1$ positions. After an initial monomial shift their difference is $f$ of degree $d\le\lfloor\delta\log_2p\rfloor$, and exact lifting gives $f(\alpha)=0$. Its reflected return has width $2d+2\le n$ for all sufficiently large $p$. Reduction gives a genuine signed return at $x$, and the primitive parallelogram above represents it term for term. The unbounded primitive area is the part of this construction on which an argument for a general gap would still need information.

