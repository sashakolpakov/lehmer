# A finite degree cutoff from one plane relation between conjugates

Fix an integer $B\ge1$ and set

~~~math
       K=(B+1)^2,\qquad T=(B+1)^K,\qquad D_B=16KT.
~~~

Let $\alpha,\beta$ be conjugates of a nontorsion algebraic unit of degree $d$ and Mahler measure at most two. Suppose $d>D_B$. If any nonzero rational polynomial of degree at most $B$ in each variable vanishes at $(\alpha,\beta)$, then either $\beta/\alpha$ or $\beta\alpha$ is a root of unity of order $m$ satisfying $\varphi(m)\le B$. The coefficients can be arbitrarily large. On the reciprocal list with no root-of-unity quotient between distinct conjugates, this leaves just $\beta=\alpha$ or $\beta=1/\alpha$. For every other pair all $(B+1)^2$ monomials $\alpha^i\beta^j$, $0\le i,j\le B$, are rationally linearly independent. In particular this holds for $B=\lfloor\sqrt{\log d/\log\log d}\rfloor$ at every sufficiently large degree, since $\log D_B=(1/2+o(1))\log d$ for that choice.

Thus, for each fixed $B$, the degree generating series counting normalized polynomials of measure at most two with a relation of this size at a distinct noninverse pair is a polynomial of degree at most $D_B$. Its coefficients are computable by enumerating $|P_i|\le2\binom di$, computing conjugate pairs and testing the rational rank of the monomials. The test also applies to every subfamily selected by an exact determinant-ratio comparison. The finite cutoff for the larger class only requires one curve. Earlier explicit results cover projective maps between conjugates and two coprime plane equations between powers. [Projective interpolation and Frobenius](../2026-12-13/a-numerical-height-gap-for-projectively-related-conjugates.md) · [Intersection bound for two equations](../2026-12-14/an-effective-degree-cutoff-for-two-plane-relations.md)

## A nearly linear cutoff from the height of a point on a curve

The proved cutoff improves to $O(B\log^{13}(2B)/(\log\log(16+B))^{11})$ as $B\to\infty$. More importantly, a positive margin holds with the curve degree increasing with the source degree. Write

~~~math
      L(t)=\frac{(\log t)^{13}}{(\log\log t)^{11}}\quad(t\ge16),
      \qquad J(u)=uL(\max(16,u)).
~~~

If the pair belongs to a rationally irreducible plane curve in the torus of total degree $u$ which is not a union of torsion translates of subtori, Pontreau's Theorem 2 gives $h(1:\alpha:\beta)\ge1.2\times10^{-16}/J(u)$. The point is nontorsion since its first coordinate is a nontorsion unit. At every place the maximum of one and the two moduli is at most the product of the two individual maxima with one. Thus $h(1:\alpha:\beta)\le2H/d$, where $H=\log M(\alpha)$. For any fixed $A>0$ we obtain

~~~math
      H\ge \frac{6\times10^{-17}d}{J(u)},\qquad
      J(u)\le A d\quad\Longrightarrow\quad H\ge 6\times10^{-17}/A .
~~~

For a normalized reciprocal source and a distinct noninverse pair, a torsion translate cannot contain the pair. Such a translate would give $\alpha^r\beta^s$ torsion for coprime integers $r,s$, forcing $|r|=|s|=1$ by the equal positive heights. The normalization excludes both possibilities. For arbitrary sources the torsion order bound in the next sections applies. An irreducible factor of an equation of bidegree $(B,B)$ has total degree at most $2B$. The function $L$ is increasing on $[16,\infty)$ by differentiation. Therefore one may replace $D_B$ in every fixed-bidegree conclusion by the smaller of $D_B$ and $\lfloor(\log2)J(2B)/(6\times10^{-17})\rfloor$. For any sequence of normalized sources with $H\to0$, even the minimum total degree $u$ of a rational relation over all distinct noninverse pairs must satisfy $J(u)/d\to\infty$. [Pontreau, Theorem 2](https://www.impan.pl/shop/en/publication/transaction/download/product/82160#page=2)

## A forced second equation

Take a primitive rationally irreducible integral factor $F$ vanishing at the pair. Write $(a,b)$ for its bidegree and $k=(a+1)(b+1)$. A factor depending on just one variable would give $d\le B$, so $a,b\ge1$. Let $h=\log M(\alpha)/d$. The field of the pair has at least $d$ distinct embeddings. Their images are distinct pairs. Two coprime rational equations of bidegrees $(a,b)$ and $(u,v)$ have at most $av+bu$ common torus points over the complex numbers by intersection on the product of two projective lines. A common geometric component would supply a common rational factor by taking its Galois orbit.

Evaluate the $k$ monomials in the rectangle at all conjugate pairs. The complex kernel is defined over the rationals because its defining set of rows is Galois stable. For example, its unique reduced row-echelon basis is fixed under Galois. As $d>2ab$, the intersection bound makes the kernel one-dimensional, spanned by the coefficient vector of $F$. Select $k-1$ independent rows. Their signed maximal minors are a nonzero algebraic integer multiple of that primitive vector. Bézout's identity on its integer coefficients gives integrality of the multiplier.

At any complex embedding a row for a pair $(u,v)$ has Euclidean norm at most $\sqrt{k}\max(1,|u|)^a\max(1,|v|)^b$. The Euclidean norm of the vector of minors is at most the product of the row norms. Take the geometric mean over all embeddings of a common normal field. The norm of the integral multiplier has absolute value at least one. Passing to coefficient one-norm costs at most $\sqrt{k}$, so

~~~math
            \|F\|_1\le k^{k/2}\exp((k-1)(a+b)h).
~~~

Choose a prime $2T<q<4T$ by Bertrand's postulate. The value $F(\alpha^q,\beta^q)$ belongs to $q\mathcal O_{\mathbb Q(\alpha,\beta)}$ by reduction modulo $q$. If it were nonzero, its norm and the coefficient bound would give

~~~math
           \log(q/T)\le(q+k-1)(a+b)h
              <\frac{10BT\log 2}{D_B}<\log 2.
~~~

Here $k^{k/2}\le K^{K/2}=T$ and $h\le(\log 2)/d$. This contradicts $q>2T$. Consequently the pair and all its conjugates lie on both $F(X,Y)=0$ and $F(X^q,Y^q)=0$. As $d>2abq$, the intersection bound gives $F\mid F(X^q,Y^q)$ over the rationals.

## The invariant curve

Coordinatewise raising to the $`q`$th power sends the geometric components of $F=0$ in the torus to geometric components. It permutes them because the Galois action is transitive and the power map commutes with that action. Some power $s=q^j>1$ therefore preserves the component containing the pair. On its smooth projective normalization the resulting self-map has degree $s$. Indeed the nonconstant coordinate function $X$ pulls back to $X^s$, whose degree is $s\deg X$. A vertical or horizontal component would force $F$ to depend on a single coordinate.

The rational function $(dY/Y)/(dX/X)$ is invariant, since both differentials pull back to $s$ times themselves. It must be constant, as composition with this self-map multiplies the degree of any nonconstant rational function by $s$. Taking residues at a zero or pole of $X$ shows that the constant is rational, say $u/v$ in lowest terms with $v>0$. Hence $Y^v/X^u$ has zero differential and is constant on the component. Its constant value $\zeta$ satisfies $\zeta^s=\zeta$. At the original pair, equality of the positive heights of $\alpha$ and $\beta$ now gives $v=|u|=1$. Thus the component is $Y/X=\zeta$ or $YX=\zeta$.

All its Galois conjugate components lie on $F$. For $m$ the order of $\zeta$, these give $\varphi(m)$ different linear factors in $Y$ over $\mathbb C(X)$, so $\varphi(m)\le b\le B$. Also $m\le2B^2$, since $\varphi(m)^2/m=\prod_{r^e\Vert m}r^{e-2}(r-1)^2\ge1/2$. For a normalized reciprocal source, $1/\alpha$ is a conjugate, so the quotient condition gives the asserted equality in either case.

## A positive binary growth test at every prime

Let $n=\lceil\log_2 p\rceil$ at an odd prime. Write $A(x)$ for the subset sums of the first $n$ powers starting at one, and $Q A(x)$ for the corresponding set with digits from zero through $Q$. Prescribe

~~~math
        Q=\lceil\exp(\sqrt n\log n)\rceil,\qquad
        w=\tfrac12\sqrt n\log n,\qquad D=\lfloor(\log p)/w\rfloor .
~~~

Suppose $x$ has order at least $n$ and a single residue is missing from $Q A(x)$. Among monic integer polynomials of degree at most $D$ and coefficient one-norm at most $2^{D+1}$ vanishing at $x$ modulo $p$, take one of least degree and call it $P$. For all sufficiently large primes this polynomial exists, is unique, and is the minimal polynomial of a nontorsion unit of measure less than two.

For each fixed $B$, suppose some other root $y$ of $P$ in the same prime field satisfies a nonzero integer polynomial relation $F(x,y)=0\bmod p$ with bidegree at most $(B,B)$ and $`\log\|F\|_1\le (\log n)^2/4`$. If the multiplicative orders of **both** $y/x$ and $yx$ exceed $2B^2$, then $\deg P\le D_B$. In particular there is an effectively computable $c_B>0$ such that **every** such mark has $|A(x)|\ge e^{c_B n}$ for all sufficiently large primes. For normalized reciprocal $P$ one may replace the two order conditions by $y\ne x,x^{-1}$.

Indeed the single-width inverse produces a monic nontorsion unit factor $P_0$ of degree $d\le D$, marked at $x$, with $H=\log M(P_0)<(\log p)/n<\log 2$ and

~~~math
               \log p> nH+(w-2H)d.
~~~

To apply the inverse, its required noncovering cap is $O(e^w\sqrt{\log(2n)})<Q$. A marked cyclotomic factor would have degree at least $n/(1+\log_2 n)>D$ eventually. Every signed word of width $n$ and coefficient height one vanishing at $x$ then vanishes at the corresponding native root $\alpha$. Its nonzero norm would have logarithm at most $d\log n+(n-1)H<\log p$. All native binary equalities also reduce. [Covering inverse, equation (3)](how-doubling-the-width-changes-one-prescribed-digit-alphabet.md#two-estimates-for-a-digit-cap) · [Single-residue recovery](recovering-a-growing-degree-from-a-single-missing-residue.md)

The polynomial $P_0$ qualifies for the search by $`\|P_0\|_1\le2^d e^H`$. Any polynomial $G$ in that search with $G(\alpha)\ne0$ has log absolute norm at most $d(D+1)\log2+DH=o(\log p)$. This proves uniqueness at least degree. Fix one prime of a splitting field over $p$ and a conjugate $\beta$ reducing to $y$ there. If $F(\alpha,\beta)\ne0$, its absolute norm in the pair field has logarithm at most

~~~math
       d^2\log\|F\|_1+2BdH
        \le n(\log 2)^2+o(n)<\log p .
~~~

The degree of the pair field is at most $d^2$, and each coordinate has absolute height $H/d$. The modular relation forces divisibility of that norm by $p$, so $F(\alpha,\beta)=0$. In the large-degree case the torsion order bound proved above contradicts the prescribed residue orders. For normalized $P$, either native equality would likewise force the corresponding residue equality.

The finite list of unit polynomials with $d\le D_B$ and $1<M(P)<2$ now suffices for the binary lower bound. For each polynomial in the list choose a conjugate of modulus greater than one and an integer $k$ for which its $`k`$th power has modulus greater than two. The positions $0,k,2k,\ldots$ below $n$ have distinct binary sums by the triangle inequality at the last differing digit. Take the minimum of $(\log 2)/k$ over the list and use the exact lifting of the binary partition. Each fixed unit with measure below two passes the missing-residue condition at all sufficiently large residue roots, since its native cap-$`Q`$ support has size at most $(1+2nQ)^d e^{(n-1)H}<p$. The further hypothesis requiring a short plane relation at a second suitable root is the restriction on this finite check. Establishing a positive binary exponent outside that class remains open. [Native support bound](how-doubling-the-width-changes-one-prescribed-digit-alphabet.md#two-estimates-for-a-digit-cap)

The same prime test gives an explicit positive exponent when the degrees of the tested curves increase. With the same coefficient bound, let $u$ be the total degree of $F$ and suppose $J(u)\le A d$. Use a distinct noninverse residue root for normalized $P$, or require both multiplicative orders to exceed $2u^2$ in general. Now $u=O_A(d)$, so the term $2udH$ in the norm estimate is still $o(n)$, uniformly. The relation lifts, and taking the irreducible factor at the pair can only decrease $J$. The possible torsion factors are excluded by the prescribed roots or orders. Thus $H\ge 6\times10^{-17}/A$. The all-width native binary bound and exact partition lifting give, at every sufficiently large eligible prime satisfying these tests,

~~~math
             |A(x)|\ge\exp\!\left(\frac n2
                     \left(1-e^{-1.2\times10^{-16}/A}\right)\right).
~~~

The curve in this last assertion may have degree of order $d(\log\log d)^{11}/(\log d)^{13}$. The field inequality only inspects one equation between two roots at the observed prime. The existence of such an equation at a qualifying pair for arbitrary small-measure sources remains open. [All-width native binary estimate](an-explicit-all-prime-bound-for-ordinary-binary-words.md)
