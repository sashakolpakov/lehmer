# The shortest bilinear relation between two slow prime multipliers

Let $n=\lceil\log_2p\rceil$ at an odd prime. Let $A(x)$ be the sums of subsets of the first $n$ powers of $x$, starting at one. Call $x$ slow here if its order is at least $n$ and $|A(x)|\le p^{3/8}$. On a set of primes of relative density one the following hold simultaneously.

* Distinct slow multipliers have circular distance greater than $L=p^{1-1/\sqrt{\ln\ln p}}$.
* For any two slow multipliers with $`y\notin\{x,-x,x^{-1},-x^{-1}\}`$, all sums $a+bx+cy+exy$ with integer digits $0\le a,b,c,e\le\lfloor L^{1/4}\rfloor$ are distinct. The least maximum absolute coefficient of a nonzero integer relation on $1,x,y,xy$ is between $L^{1/4}$ and $\lceil p^{1/4}\rceil$. Thus its exponent is exactly $1/4+o(1)$ uniformly over these pairs.
* At any slow $x$, the least maximum absolute coefficient of a nonzero relation on $1,x,x^2$ is between $L^{1/3}$ and $\lceil p^{1/3}\rceil$. These three columns also span the four columns from the preceding test in each of the four excluded cases, after multiplying by $x$ if $y=\pm x^{-1}$.

In particular two individually slow binary lists give a box occupying $p^{1-o(1)}$ residues using just four specified columns at all pairs in the second conclusion. No doubling assumption or digit-cap observation is needed on these primes. The result bounds joint relations and still permits individual slow multipliers. [Earlier affine spacing at small support exponents](../../research/lehmer-mahler-measure/additive-sidon-and-affine-spacing-for-small-binary-support-multipliers.md) · [Mixed binary grids at large source degrees](../2026-12-11/when-two-slow-multipliers-have-nearly-all-residues-as-mixed-binary-sums.md)

## A finite arithmetic calculation for unrelated units

Suppose $\alpha,\beta$ are nontorsion algebraic units and both Mahler measures are at most $13/10$. **If $\beta=R(\alpha)$ for a rational Möbius map, then the map itself is one of $X,-X,1/X,-1/X$.** The two units can have different minimal polynomials. The following argument cuts the computation off at degree 22.

Write $R=(aX+b)/(cX+e)$ in primitive integer coordinates $v=(a,b,c,e)$, with $ae-bc\ne0$. The two units generate the same field of degree $d$. Put $S=h(\alpha)+h(\beta)$ for their absolute logarithmic heights. For $d\ge3$ one has

~~~math
      \|v\|_1\le C_d e^{3S},\qquad
      C_d=\frac{16\sqrt2}{3}\frac d{\sqrt{(d-1)(d-2)}} .               \tag{1}
~~~

Form the $d$ rows $(1,x_i,y_i,x_i y_i)$ of all conjugate pairs. Any three are independent, since another bidegree-$`(1,1)`$ equation on their three distinct inputs would give a polynomial of degree at most two after substituting $R$. Vanishing there would make that equation proportional to the graph equation. For a triple $I$, its four signed maximal minors form an algebraic integer multiple $t_I$ of the primitive graph vector, up to rearranging signs and entries of $v$. Integrality of $t_I$ follows by Bézout on the coprime entries. The nonzero product of all $t_I^2$ is a rational integer because Galois permutes triples and can only change the signs of the multipliers.

Divide row $i$ by $m_i=\max(1,|x_i|)\max(1,|y_i|)$. Its norm is at most two. The sum of the squares of all three-row volumes of this normalized rank-three matrix equals the product of the three nonzero eigenvalues of its Gram matrix, by Cauchy–Binet. The trace is at most $4d$, giving the upper bound $(4d/3)^3$ for that sum. The geometric mean of the volumes is at least $`\|v\|_2e^{-3S}`$ by the product of the $t_I$ and $\prod_i m_i=e^{dS}$. Comparing with the quadratic mean and using $`\|v\|_1\le2\|v\|_2`$ proves (1).

For a prime $l$ and $d>2l$, a map outside the four displayed above must satisfy $l\le C_d\exp((l+3)S)$. Indeed $F(X,Y)=(cX+e)Y-(aX+b)$ has $F(\alpha^l,\beta^l)\equiv0\bmod l$ in the ring of integers. If the value is nonzero its absolute norm is at least $l^d$, while the normalized log norm is at most $`\ln\|v\|_1+lS`$. If it vanishes, the numerator of $R(X^l)-R(X)^l$ vanishes at $\alpha$ and has degree at most $2l$. It vanishes identically. A finite nonzero zero or pole of $R$ would give $l$ distinct such zeros or poles on the left in the identity $R(X^l)=R(X)^l$, against one on the right. Thus $R=uX^{\pm1}$ and the rational unit $u$ equals $\pm1$. [Frobenius argument for a rational projective relation](../2026-12-13/a-numerical-height-gap-for-projectively-related-conjugates.md#interpolating-a-rational-graph-at-three-conjugates)

Here $S\le 2\ln(13/10)/d$. At $l=11$ and $d\ge24$ one has $C_d(13/10)^{28/d}\le C_{24}(13/10)^{28/24}<11$. In the remaining degrees Smyth's bound gives reciprocity, hence even degree. The complete published census at this threshold starts at degree eight. Inequality (1) gives $`\|v\|_1\le C_8(13/10)^{6/8}<12`$. Include both signs and all power substitutions of every primitive row through degree 22 that still fit through that degree. The resulting list of 304 polynomials covers both possible minimal polynomials. Including any reducible substitutions costs nothing. [Census theorem](https://doi.org/10.1080/10586458.2008.10128872) · [Pinned table of primitive polynomials](https://github.com/mossinghoff/Mahler-Measure-Database/blob/598fbc5ba96de6094a67e9a928a6f48f4055e02c/AllSmallMeasures_200.txt) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

There are 5,140 primitive projective matrices of coefficient one-norm at most 11 up to overall sign, after removing the four standard maps. For an input polynomial $P$ let $P_h(u,w)=w^dP(u/w)$ denote its homogenization. The transformed polynomial $P_h(eX-b,a-cX)$ would have to be proportional to another list member of degree $d$. Its constant and leading coefficients would therefore have to agree. After that test, its values at two and three, divided by its constant coefficient, never agree simultaneously with the corresponding two integer values of any candidate. This exhausts the finite list. [Exact integer verifier](verify_small_unit_mobius_pairs.py)

## Applying the finite calculation at primes

For an algebraic unit of measure at least $13/10$, its native binary support at width $n$ is at least $B^n$ with a fixed $B>2^{3/8}$. Indeed the two-group Gaussian bound gives its square at least $[\Theta(1/2)/\Theta((13/10)^4/2)]^n$, where $\Theta(t)=\sum_{k\in\mathbb Z}e^{-tk^2}$. By Poisson summation this ratio exceeds $(13/10)^2(599/601)$. Use $2\pi^2/(13/10)^4>13/2$ and $e^{13/2}>600$ to bound the transformed denominator by $1+2/599$. The fourth power of the lower bound exceeds eight. [Finite Gaussian support bound](../2026-12-12/optimizing-the-gaussian-bound-for-a-failure-of-digit-reversal.md#the-temperature-and-the-original-fair-word)

On a set of primes of density one, every slow mark has a nontorsion unit label of degree $d\le n$ with native binary count at width $\lfloor\log_2 p\rfloor$ at most $2p^{3/8}$. For orders above $(\log_2p)^2$ this is the fixed-exponent inverse at $\delta=3/8<1/2$. The bounded-measure list in each dyadic interval, including all conjugates, has size $\exp(O(\ln X/\ln\ln X))$. The Gaussian bound just proved forces every assigned measure below $13/10$ when $p$ is sufficiently large, since the native lower bound has strictly larger exponential base. [Dyadic catalogue size and preliminary lift](../2026-12-11/a-subexponential-count-of-bounded-mahler-polynomials-and-slow-prime-field-multipliers.md#apply-the-count-to-a-single-cyclic-group)

For clarity, the smaller orders do not contribute on a density-one set. On a dyad $X<p\le2X$ put $u=\log_2 X$. Ford's shifted-prime divisor bound excludes divisors of $p-1$ between $u/2$ and $4u\log_2(2u)$ on all but $o(X/\ln X)$ primes, since the logarithm of the ratio of the endpoints is $o(\ln u)$. Between this upper endpoint and $(\log_2p)^2$, any order $r$ has $\varphi(r)>n$ by $r/\varphi(r)\le1+\log_2 r$. The native binary count at an $`r`$th root of unity has collision probability $2^{-n}$. The comparison with that probability at the modular root, with any fixed exponent strictly between $3/8$ and $1/2$, then gives $|A(x)|>p^{3/8}$ simultaneously on another density-one set. [Shifted-prime divisor estimate in this logarithmic range](../2026-12-09/counting-almost-unchanged-binary-collisions-without-an-order-cutoff.md) · [Collision probability comparison, equation (2)](../2026-12-11/a-square-root-bound-for-ordinary-binary-subset-sums-below-square-root-order.md#comparing-a-single-reading-with-a-complex-root-of-unity)

Now sieve over a dyad. For each pair of roots $\alpha,\beta$ in the low-measure catalogue and each integer form $F$ in the families below, discard the prime divisors of its nonzero norm whenever $F(\alpha,\beta)\ne0$. The field degree is at most $n^2$. For bidegree $(1,1)$ or univariate degree two and coefficient magnitudes at most $2X$, each log absolute norm is $O(n^3)$ from the bounds on the conjugate moduli. Fixing one prime of a common splitting field above a remaining prime lets one choose simultaneous lifts of any marked residues.

Use all four-coefficient bilinear forms with coefficient magnitudes at most $L(2X)^{1/4}$, all integer quadratics through $L(2X)^{1/3}$ and all translations $Y-X-k$ with $|k|\le L(2X)$. Altogether these are $O(L(2X))$ forms. Even after the pairs of catalogue roots are counted, the sieved primes number $o(X/\ln X)$. Consequently all the indicated modular equalities lift at once. A nonzero bilinear equality at the lifted pair either gives a Möbius graph, or factors into univariate linear factors and would require a rational coordinate. The second case is impossible, and the first has been classified. A nonzero quadratic cannot vanish at a coordinate of degree at least eight. For a nonzero translation, the graph is outside the four standard maps even if the particular residue pair could also lie on a standard graph. These observations prove all lower bounds. For the upper bounds take digit cubes of side length $1+\lceil p^{1/k}\rceil$ in $k=3,4$ coordinates and subtract two different words with the same residue.

For a direct consequence at **one** original multiplier, fix an integer $j\ge2$. On a density-one set of primes, every eligible $x$ satisfying any nonzero congruence

~~~math
          a+bx+cx^j+ex^{j+1}=0\pmod p,\qquad
          \max(|a|,|b|,|c|,|e|)\le L^{1/4}
~~~

has $|A(x)|>p^{3/(8j)}$. Indeed the same divisor estimate gives $`\mathop{\mathrm{ord}}_p(x)>jn`$ eventually and hence $`\mathop{\mathrm{ord}}_p(x^j)\ge n`$. It also precludes $x^j=\pm x^{\pm1}$ since this would force $`\mathop{\mathrm{ord}}_p(x)\le2(j+1)`$. If $|A(x)|\le p^{3/(8j)}$, the binary list for $x^j$ fits inside the first $jn$ powers of $x$. Breaking the positions into $j$ consecutive length-$`n`$ blocks gives $|A(x^j)|\le |A(x)|^j\le p^{3/8}$. The four-column conclusion rules out the observed relation. The comparison involves the ordinary binary support of $x$ itself.

## An every-prime version with a digit-cap measurement

At every sufficiently large prime let $x,y$ have order at least $n$, and suppose the cap $Q=\lceil\exp(\sqrt n\ln n)\rceil$ misses a residue for each multiplier. This means $Q A(x)$ and $Q A(y)$ are both proper subsets of the prime field. The single-prime inverse supplies a unit source for each, with exact native binary partitions, measure below two and degree at most $D=2\ln p/(\sqrt n\ln n)$. A bilinear relation of coefficient one-norm at most $\exp((\ln n)^2/4)$ lifts to any simultaneous pair over the observed residues. Indeed its nonzero norm would have log absolute value at most $D^2(\ln n)^2/4+2D\ln2\le n(\ln2)^2+o(n)<\ln p$. [Degree bound and exact lifting at a missing residue](a-finite-degree-cutoff-from-one-plane-relation-between-conjugates.md#a-positive-binary-growth-test-at-every-prime)

Thus whenever a rational projective map outside the four standard maps of this coefficient size relates the two observed multipliers, **at least one original binary support is larger than $2^{3n/8}$**. Their sources need not be conjugate. A fixed nontorsion unit of measure below two passes this missing-residue test at all sufficiently large scalar reductions, by the cap bound $(1+2nQ)^d M^{n-1}<p$.

There is also a one-multiplier version at **every** sufficiently large prime. Assume only the missing-residue measurement at $x$ and a nonzero congruence $a+bx+cx^j+ex^{j+1}=0\bmod p$, where

~~~math
      2\le j\le n/4,\qquad
      \ln(|a|+|b|+|c|+|e|)\le\sqrt n\ln n/3 .
~~~

Then $|A(x)|>2^{3n/(8j)}$. For the native lift $\alpha$ the log norm of the same expression, if nonzero, is bounded above by $D\sqrt n\ln n/3+(j+1)\ln2<\ln p$. The polynomial thus vanishes at $\alpha$. Both $\alpha$ and $\alpha^j$ are nontorsion units. A reducible bilinear form would force one of them to be rational, which is impossible. A standard graph would make $\alpha$ torsion. Our calculation gives $\max(M(\alpha),M(\alpha^j))>13/10$. If the larger measure is the first, the Gaussian estimate gives native support $>2^{3n/8}$ at $\alpha$. Otherwise, apply the same estimate at $\alpha^j$ and split the width-$`jn`$ list at $\alpha$ into $j$ blocks as above. Exact equality of the native and modular binary partitions at $x$ gives the asserted bound.

The arguments permit an isolated slow multiplier for which the stated sparse congruences are absent.
