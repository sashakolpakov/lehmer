# Four-site phase tests at polynomially distant powers

Fix $\epsilon>0$. For each odd prime $X\le p<2X$ take $n=\lceil\log_2p\rceil$ and the ordinary binary sumset $S_n(x)$ of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$. Call $x$ eligible if its multiplicative order is at least $(\log_2p)(\log_2\log_2\log_2p)$. For a list $L$ of four distinct exponent sites, write $D(L)$ for the supremum, over four circular intervals, of the absolute difference between their joint probability at $(hx^i/p)_{i\in L}$ and the product of their lengths. Here $h$ is uniform on the full field. Also write

```math
 J(L)=\frac1{p-1}\sum_{h\ne0}\prod_{i\in L}\log|1+e^{2\pi i h x^i/p}|,
 \qquad B(L)=\max(D(L),|J(L)|).
```

Simultaneous translation of the sites preserves both quantities. Let $R(a,b)=(0,a,b,a+b)$.

- Fix $A>1$. There is $\eta=\eta(A,\epsilon)>0$ such that, outside $O_{A,\epsilon}(X^\epsilon)$ primes, every eligible $x$ with $|S_n(x)|\le X^\eta$ satisfies

  ```math
   \min\big(B(R(a,b)), B(R(a,c))\big)\ll X^{-\eta}\log^4 X
  ```

  whenever $1\le b<c\le X^\eta$, $c\le Ab$ and $1\le a\le X^\eta$ differs from both $b$ and $c$. The projective disjointness below allows any common argument in the projective line, independently of its representation by a power.

- Fix $\delta>0$. There is $\eta=\eta(\delta,\epsilon)>0$ such that, outside $O_{\delta,\epsilon}(X^\epsilon)$ primes, every eligible $x$ with $|S_n(x)|\le X^\eta$ has **at most one four-site shape of diameter at most $X^\eta$ with $B(L)>\delta$**. Shapes are sorted and identified under translation. Any such shape is centrally symmetric. This conclusion permits any ratio of side lengths and two tests with no side in common.

Both statements concern growth at the original width $n$. The existence of an eligible mark with a persistent positive defect on even one such shape and subexponential growth remains open.

## The word-pair count at an integral host

Write $`n_*=\lceil\log_2(2X)\rceil`$. A host is a nonzero primitive integer polynomial $F$ with its lowest exponent shifted to zero. A factor marks $x$ if its reduction vanishes at $x$. Suppose every factor $P$ in a designated list of distinct primitive irreducible factors of $F$ has at least $2\lceil K\rceil$ distinct binary word values at a complex root at each applicable width. Then the number of dyadic primes with $|S_n(x)|\le K$ at a mark of some listed factor is

```math
 \ll (1+K)\frac{(\deg F)\log(2n_*)+n_*\log M(F)}{\log X}.             \tag{1}
```

Here $M$ is Mahler measure. For each width and each listed factor choose $2\lceil K\rceil$ words distinct at its complex root. At least $\lceil K\rceil$ unordered pairs coincide at the modular mark because there are at most $\lfloor K\rfloor$ residue classes. Each such nonzero difference $W$ gives a nonzero integer resultant divisible by $p$. Its logarithm in absolute value is bounded by $`(\deg P)\log n_*+n_*\log M(P)`$, from $`|W(z)|\le n_*\max(1,|z|)^{n_*-1}`$. Sum over the pairs, divide by $\lceil K\rceil\log X$, and sum the degrees and log measures of the distinct factors. There are at most two widths. This proves (1), also when the factor lists are chosen separately for the two widths. [Word-pair sieve](ordinary-subset-sums-when-every-three-power-phases-are-uniform.md#a-count-of-short-integer-relations-among-three-powers)

For an eligible mark the following factors have at least $X^{c_0}$ distinct word values, with $c_0>0$ depending only on the indicated Mahler gap. At a nonunit root distinct binary words always have distinct values, since a trimmed difference has both end coefficients equal to signs. A cyclotomic factor $\Phi_q$ marking $x$ has degree $\varphi(q)\ge\varphi(\mathrm{ord}_p x)\gg n$, by divisibility of orders and the classical totient bound. The powers with exponents below this degree are rationally independent. For every nontorsion unit whose log Mahler measure is bounded below by a fixed positive number, the Breuillard–Varjú support bound gives exponential growth of ordinary native binary words. Submultiplicativity gives its lower bound at every finite width. For hosts of at most three terms the required gap is absolute, independently of the coefficients. For a reciprocal nontorsion unit root of a trinomial, evaluating at the root and its inverse forces one power plus its inverse to be a rational algebraic integer. This gives a real quadratic power and its nontorsion relative norm supplies a uniform gap. Nonreciprocal units have Smyth's gap. [Native support and the trinomial argument](ordinary-subset-sums-when-every-three-power-phases-are-uniform.md#a-count-of-short-integer-relations-among-three-powers)

## Disjoint inverse projective images at comparable exponents

Use parameters $K\ge1$, $T,Z\ge2$, $2Z^2<X$. Write $\mathcal M_Z$ for the integral $2\times2$ matrices of nonzero determinant with product of the absolute values of their nonzero entries at most $Z$. Each reduces to a projectivity at every dyadic prime, since its determinant has magnitude at most $2Z^2$. For fixed $A>1$ there is $c_A>0$ such that, provided $2\lceil K\rceil\le X^{c_A}$, all but

```math
 \ll_A (1+K)T^2 Z^2\log^6(2Z)
           \frac{T\log(2n_*)+n_*\log(2Z)}{\log X}                      \tag{2}
```

dyadic primes have the following property. At every eligible mark with $|S_n(x)|\le K$, for every $1\le b<c\le T$ with $c\le Ab$, the two sets

```math
     \{M^{-1}(x^b): M\in\mathcal M_Z\},\qquad
     \{N^{-1}(x^c): N\in\mathcal M_Z\}
```

are disjoint in $\mathbf P^1(\mathbb F_p)$. This includes the point at infinity.

Indeed intersection gives a projectivity $`C=N\,\mathrm{adj}(M)`$ taking $x^b$ to $x^c$. Its entries have absolute value at most $2Z^2$. The polynomial

```math
       G(U)= C_{21}U^{b+c}+C_{22}U^c-C_{11}U^b-C_{12}
```

vanishes at $x$. Its four possible exponents are distinct, so it is nonzero. Its content is prime to $p$ since $C$ is invertible modulo $p$. After dividing out the content and any initial monomial its degree is at most $2T$ and its measure at most $8Z^2$. If it has four terms, its lower end gap is $b\ge(b+c)/(1+A)$. The coefficient-independent end-gap inequality gives a uniform positive log Mahler gap at every nontorsion unit root. Explicitly, if its log measure $H\le1/12$, then $C_4H^2\ge (1-6H)b/(b+c)\ge1/(2(1+A))$. With fewer terms use the preceding trinomial bound. Thus (1) applies uniformly. There are $O(T^2)$ exponent pairs, and $O(Z\log^3(2Z))$ matrices because the number of four positive integers of product at most $Z$ has this bound by summing three reciprocals. Supports and signs give only an absolute factor. Counting ordered matrix pairs proves (2). [End-gap inequality with explicit constants](../../solved-conjectures/research/lehmer-mahler-measure/coefficient-independent-end-gaps-for-factors-of-sparse-polynomials.md)

A short dual relation means a nonzero integer relation on the marked powers with product of the absolute nonzero coefficients at most $Z$. Remove also the primes admitting a short relation on at most three sites of diameter at most $2T$. The count of these primes is absorbed by (2), using the three-site sieve at $2T$. For the rectangle with sides $a,b$, any remaining short relation has all four coefficients nonzero and takes the form

```math
       u+vs+(w+ts)y=0,\qquad s=x^a,\quad y=x^b .
```

If $ut=vw$ in the integers, multiplication by $w$ factors the left side as $(w+ts)(u+wy)$. This forces a two-site return of product height at most $Z$ on the side $a$ or $b$, since the nonzero coefficients are individually prime to $p$. Otherwise the matrix with rows $(-v,-u)$ and $(t,w)$ belongs to $\mathcal M_Z$ and sends $s$ to $y$. A short relation on the rectangle with sides $a,c$ would give a second matrix with the same argument. Thus at least one rectangle has no short relation. [Three-site exceptional count](ordinary-subset-sums-when-every-three-power-phases-are-uniform.md#a-count-of-short-integer-relations-among-three-powers)

For $r=4$, absence of a short relation bounds both $D$ and $|J|$ by $O(\log^4(2p)/Z+1/p)$. For clarity, the discrete Fourier coefficients of a grid interval and of $f_p(h)=\log|1+e^{2\pi i h/p}|$ are both $O(1/\max(1,|k|))$ at centered frequency $k$. The former follows by a geometric sum and the latter by summing the two alternating alias tails of the cosine series. On the full field the zero mode is the product of the grid marginals, within $O(1/p)$ of the product of lengths for the intervals. For the logarithms it equals $(\log(2)/p)^4$. Uniform fourth moments of $f_p$ and $f_p(0)=\log2$ give an $O(1/p)$ change when conditioning on $h\ne0$. [Discrete log coefficients and norm bounds](which-four-logarithmic-fourier-correlations-can-persist-at-a-slow-prime.md#truncating-the-logarithms-uniformly)

Group the nonzero dual frequencies by support, signs and intervals $U_i\le|k_i|<2U_i$ of dyadic lengths $U_i$. In an occupied box $V=\prod_i U_i>Z/16$. Subdivide it into integral dyadic boxes with product of side widths equal to $V$ if $V\le Z$, and otherwise the highest power of two at most $Z$. Two distinct dual frequencies in one subbox have a nonzero difference of product height at most $Z$. This proves that the box has $O(1+V/Z)$ dual frequencies, each contributing $O(1/V)$. Summing $O(\log^4(2p))$ boxes gives the claim. With $K=T=Z=X^\eta$, (2) is $X^{6\eta+o(1)}$. Take $\eta<\min(c_A/2,\epsilon/7,1/4)$. [Fourier packing argument](ordinary-subset-sums-when-every-three-power-phases-are-uniform.md#from-relations-to-the-interval-discrepancy)

## Fixed coefficient bounds at arbitrary exponents

Fix an integer $Y\ge2$ and take $X>4Y^2$. Normalize each integer relation by translation of the occupied exponents, division by the coefficient gcd and a positive leading coefficient. Consider relations of diameter at most $2T$ and maximum absolute coefficient at most $Y$. At a slow eligible mark there are three stages of prime exclusions.

First remove the primes with a relation on at most three sites. Use the three-site sieve with product bound $Y^3$ (taking $X>Y^3$). Next remove primes with a normalized four-term host that is nonreciprocal up to sign, meaning that reversing the coefficient sequence of the polynomial does not yield it or its negative. For fixed $Y$ every such host has a uniform log Mahler gap at a reciprocal nontorsion unit root $\alpha$. Indeed the primitive-width theorem bounds the degree of $\alpha^g$ in terms of $Y$, with $g$ the gcd of the occupied exponents. The norm of $\alpha$ down to $\mathbb Q(\alpha^g)$ is a nontorsion unit of bounded degree, since its $`g`$th power is a positive integral power of $\alpha^g$. Grouping conjugates shows its Mahler measure is at most $M(\alpha)$, and bounded-degree nontorsion units have a uniform positive gap. The word-pair count likewise covers nonreciprocal units, nonunits and cyclotomic factors as above. There are $O_Y(T^3)$ four-site hosts after translation. Thus for some $c_Y>0$ and $2\lceil K\rceil\le X^{c_Y}$ the two exclusions together cost

```math
 \ll_Y (1+K)T^3\frac{T\log(2n_*)+n_*}{\log X}.                       \tag{3}
```

At the remaining primes every normalized four-term relation must have exponents $0,a,b,a+b$, $1\le a<b$, with coefficient list $(u,v,\sigma v,\sigma u)$ for $`\sigma\in\{-1,1\}`$. [Single-host primitive-width theorem](../../solved-conjectures/research/lehmer-mahler-measure/a-degree-bound-in-the-coefficient-height-for-reciprocal-factors-of-quadrinomials.md) · [Degree-to-measure deduction](which-four-logarithmic-fourier-correlations-can-persist-at-a-slow-prime.md#bounded-harmonics-at-a-common-algebraic-unit)

Finally consider two distinct normalized reciprocal or antireciprocal hosts $F_1,F_2$ of this shape and coefficient cap $Y$. Every common nontorsion unit factor has a uniform positive log Mahler gap depending only on $Y$. For a reciprocal root this follows from the two-graph theorem. If $|u|=|v|$ in either row, the host is a product of binomials all of whose roots are torsion. Otherwise each row is a nondegenerate linear fractional graph. The theorem bounds the joint width divided by the common gcd of the four side lengths in terms of $Y$. The same relative norm argument yields the gap. The normalized sections are nonassociate because their lowest exponents and leading signs and contents have already been fixed. This also applies to two different coefficient rows on identical sites. [Two distinct rational-graph witnesses](../../solved-conjectures/research/lehmer-mahler-measure/two-distinct-rational-graph-witnesses-bound-the-primitive-exponents.md#four-term-witnesses-and-their-measures)

For each $F_1$ designate all its irreducible factors dividing some second allowed host. Count their slow primes by (1) once for this $F_1$, using the common-factor gap. There are $O_Y(T^2)$ choices of $F_1$. At any uncounted prime where $F_1(x)=F_2(x)=0$, take any irreducible factor $P$ of $F_1$ marking $x$. It does not divide $F_2$. Therefore $p$ divides the nonzero resultant of $P$ and $F_2$, and

```math
 \log|\mathrm{Res}(P,F_2)|
      \le (\deg P)\log(4Y)+(\deg F_2)\log M(P).
```

Summing over the distinct such factors of $F_1$ costs $O_Y(T)$ per ordered host pair, since $M(F_1)\le4Y$. The number of pairs is $O_Y(T^4)$, or $O_Y(T^3)$ for two rectangles with a prescribed equality between one side of each. Altogether, for pairs of reciprocal or antireciprocal hosts the count is

```math
 \ll_Y\frac{(1+K)T^2[T\log(2n_*)+n_*]+T^5}{\log X},                  \tag{4}
```

with $T^4$ replacing $T^5$ in the shared-side case. For tests restricted from the outset to rectangle supports, (3) also has $T^2$ replacing its prefactor $T^3$, by the same count of possible supports. Thus at $K=T=X^\eta$ the simultaneous exclusions for arbitrary four-site lists cost $X^{5\eta+o(1)}$. For two rectangles sharing a side they cost $X^{4\eta+o(1)}$. After the unrestricted exclusions there is **at most one normalized primitive row** supporting any short relation of coefficient cap $Y$ on at most four sites, and that row, if present, is reciprocal or antireciprocal with all four entries nonzero. Arbitrarily many translates and scalar multiples of this row can still occur.

To pass to a fixed defect $\delta$, a fixed $Y=Y(\delta)$ suffices for both observables. For $J$, truncate each cosine series at $Y$. The $L^2$ error is $O(Y^{-1/2})$ and the $L^6$ norms of the exact and truncated functions are uniformly bounded. Telescoping with Hölder and using the $O(1/p)$ change of conditioning bounds the total error by $O(Y^{-1/2}+1/p)$. If the absolute moment exceeds $\delta$, the truncated product must then have a nonconstant dual frequency because its individual factors have zero constant coefficient. [Uniform log truncation and orthogonality](which-four-logarithmic-fourier-correlations-can-persist-at-a-slow-prime.md#truncating-the-logarithms-uniformly)

For $D$, convolve each circular interval indicator with the ordinary Fejér kernel of degree $Y$. The result lies in $[0,1]$, has the same integral, and has frequencies at most $Y$. At a uniform grid coordinate the mean absolute change is $O(\log(2Y)/Y+1/p)$, uniformly in the interval. Indeed translation by $t\in[-1/2,1/2]$ changes the indicator on two arcs of total length at most $2|t|$, up to endpoints costing $O(1/p)$ on the grid. The Fejér kernel is bounded by $O(\min(Y,1/(Yt^2)))$ and has integral one. Telescoping the four factors gives the same order of error for their joint probability. If there is no dual frequency with entries bounded by $Y$, the smoothed product mean is exactly the product of the four lengths by orthogonality, for $p>2Y$. Thus $B(L)>\delta$ forces a nonzero relation of the required bounded height. After (3) and (4) such a relation must use all four sites and determine the single normalized shape. Taking $\eta<\min(c_Y/2,\epsilon/6,1/4)$ proves the fixed-defect assertion.

## Relation to earlier projective results

The two-graph theorem supplies the native common-factor input in (4). It assumes that both graphs are evaluated at powers of a common algebraic number. The earlier progression incidence bound allows arbitrary matrices over the prime field and controls the number of matches of a fixed matrix on a short progression. The plane-curve test includes a single fractional linear return at an individual prime, with dependence on its span and coefficient height and an exception for certain reciprocal graphs. None of these statements gives the set disjointness in (2) for an arbitrary shared projective point, polynomial-size exponents and growing integral coefficients. In (2) direct elimination of that point leaves a four-term relation with a large fractional end gap, and the dyadic sieve counts the exceptional primes for all the matrices at once. [Two-graph theorem](../../solved-conjectures/research/lehmer-mahler-measure/two-distinct-rational-graph-witnesses-bound-the-primitive-exponents.md) · [Projective images of a short geometric progression](../../solved-conjectures/research/lehmer-mahler-measure/how-projective-images-separate-a-short-geometric-progression.md) · [Plane-curve and fractional linear tests](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-when-two-powers-hit-a-plane-curve.md#polynomial-and-fractional-linear-returns)

For unrestricted side ratios, the native gap used in (3) and (4) depends on $Y$. These estimates prove the fixed-$`\delta`$ assertion. A polynomially shrinking precision for arbitrary pairs of shapes would require additional control.
