# An effective degree cutoff for two plane relations

Let $F,G$ be nonzero rational Laurent polynomials in two variables, with no common factor other than a Laurent unit. Clear their initial monomials and write their bidegrees as $(w,b)$ and $(W,B)$. These are the spans of their exponents in $X$ and $Y$. Suppose $\alpha$ is a nontorsion algebraic number and, for some integers $(u,v)\ne(0,0)$,

```math
 F(\alpha^u,\alpha^v)=G(\alpha^u,\alpha^v)=0.
```

Put $h=\gcd(|u|,|v|)$. Then

```math
 [\mathbb Q(\alpha^h):\mathbb Q]\le D=wB+Wb. \tag{1}
```

For primitive $(u,v)$ this is a cutoff on the degree of $\alpha$. It is also an ordinary degree cutoff for **every** slope if no two distinct conjugates of $\alpha$ have a root-of-unity quotient, as required on the [normalized determinant list](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md). There is no bound on the exponents $u,v$, on the number of terms within the given bidegrees, or on the coefficient magnitudes.

In particular let $F$ be coprime to $F(X^{-1},Y^{-1})$ in the Laurent ring. At a reciprocal algebraic number, the first relation automatically gives the inverse relation by conjugation. Thus a single such plane polynomial of bidegree $(w,b)$ gives the cutoff $2wb$. When two relations are available, (1) also applies when *each* is invariant under inversion. The fixed-block midpoint cutoff is another instance of eliminating a variable from a polynomial and its reversal. [Three-block elimination](a-finite-degree-cutoff-for-three-block-relations-with-odd-coefficient-sums.md)

## Counting the intersection with an integer degree bound

After clearing monomials, neither polynomial is divisible by $X$ or $Y$. If one is constant, the torus intersection is empty. If $b=B=0$, the two univariate polynomials have no common root. Otherwise the Sylvester resultant in $Y$ is a nonzero polynomial in $X$, up to a nonzero rational factor. Indeed a shared factor over $\mathbb Q(X)$ of positive $Y$-degree would give a common polynomial factor by Gauss's lemma. Each determinant term uses $B$ coefficients of $F$ and $b$ coefficients of $G$. Its degree in $X$ is at most $Bw+bW$. A $Y$-degree zero input works as well, giving a power of that input as the resultant.

Here is why the degree counts points even when some have the same first coordinate. For fixed nonzero $X=s$, the two specializations cannot both vanish identically, since the minimal polynomial of the algebraic number $s$ would divide both inputs. Every common first coordinate is algebraic by the nonzero resultant. If there are $k$ distinct common nonzero second coordinates, their evaluation functionals on polynomials of degree less than $b+B$ are independent by interpolation, since $k\le\max(b,B)$. They all kill the image of the specialized Sylvester map $(A,C)\mapsto AF+CG$, with $\deg_Y A<B$ and $\deg_Y C<b$. Hence the matrix has corank at least $k$ at $s$. Constant row operations over the algebraic closure give $k$ rows divisible by $X-s$, so the resultant vanishes to order at least $k$ there. This also works if a leading coefficient vanishes on specialization. Summing over $s$ bounds the number of distinct torus points by $D$. Zeros of the resultant arising only from a degree drop or a boundary coordinate can decrease the actual count.

Bézout's identity for $u,v$ gives $\mathbb Q(\alpha^u,\alpha^v)=\mathbb Q(\alpha^h)$. Every conjugate of this pair lies in the same finite intersection, proving (1). In the normalized class, distinct conjugates have distinct $`h`$th powers. Without that condition, (1) bounds the degree after taking the power $h$.

For primitive slopes there is an additional bound on the **sum of degrees of distinct reciprocal factors**, for a fixed pair $F,G$. A nontorsion torus point $(s,t)=(\alpha^u,\alpha^v)$ determines its primitive slope up to simultaneous sign, since the lattice of relations $s^i t^j=1$ is exactly $ui+vj=0$. Given that slope, Bézout's identity recovers $\alpha$; changing the sign recovers its inverse. Both belong to the same reciprocal irreducible polynomial. The Galois orbits of torus points accounting for different reciprocal factors are therefore disjoint, and each has size equal to the factor degree. The sum is at most $D$.

## A rank generating function that detects the cutoff

Fix a rectangle $[0,w]\times[0,b]$ of exponents. Put $Z=(\alpha^u,\alpha^v)$ as above and suppose $\alpha$ is on the normalized list; write $d=[\mathbb Q(\alpha):\mathbb Q]$. For $0\le i\le w$ and $0\le j\le b$ let $r_{ij}$ be the rational dimension of the span of $\alpha^{mu+nv}$ for $0\le m\le i$ and $0\le n\le j$. These ranks are computable by linear algebra in the number field. Define

```math
 \mathcal R(X,Y)=\sum_{i=0}^w\sum_{j=0}^b r_{ij}X^iY^j.
```

If $d>2wb$, either every rectangle has full rank, or there is one irreducible polynomial $H$ over $\mathbb Q$ of bidegree $(s,t)\ne(0,0)$ accounting for every dependence in the full rectangle. Indeed, factor any nonzero vanishing polynomial in the rectangle and retain an irreducible factor vanishing at $Z$. Its bidegree also lies in the rectangle, since degrees in each variable add under multiplication. It cannot be a monomial. Two nonassociate irreducibles vanishing at $Z$ would give $d\le 2wb$ by (1). Every polynomial in the rectangle vanishing at $Z$ is consequently divisible by the same $H$, and every multiple of $H$ fitting the rectangle does vanish. When $\alpha$ is reciprocal, the inversion of $H$, shifted back to its rectangle by a monomial, is another irreducible relation of the same bidegree. It must agree with $H$ up to a constant.

Write $c_+=\max(0,c)$. Multiplication by $H$ is injective, and the allowable multipliers in the $(i,j)$ rectangle have dimension $\max(0,i-s+1)\max(0,j-t+1)$. Rank-nullity gives

```math
 r_{ij}=(i+1)(j+1)-(i-s+1)_+(j-t+1)_+ .
```

With no relation the subtracted term is zero everywhere. Equivalently, reducing in $\mathbb Q[X,Y]/(X^{w+1},Y^{b+1})$, one has

```math
 (1-X)^2(1-Y)^2\mathcal R(X,Y)=1
 \quad\text{or}\quad 1-X^sY^t .
```

Indeed the infinite series for $(i+1)(j+1)$ is $(1-X)^{-2}(1-Y)^{-2}$, and shifting by $(s,t)$ gives the subtracted term coefficient by coefficient. The indicated quotient discards only coefficients outside the measured rectangle. A numerator of neither form proves the effective cutoff $d\le2wb$ from the rank table alone.

For example let $\alpha$ be a root of the degree-ten Lehmer polynomial and take $u=1,v=2$, $w=3,b=1$. With one row in the second coordinate ($j=0$) the ranks are $1,2,3,4$. At $j=1$ they are $2,4,5,6$, since the exponents are the union of the integer intervals $[0,i]$ and $[2,2+i]$, all below ten. The numerator in the truncated ring is $1-X^2Y$, corresponding to $H(X,Y)=Y-X^2$.

The cutoff can be attained with a different numerator. Take any normalized reciprocal $\alpha$ of degree $2w$, set $u=1$, $v=w$ and use $b=1$. For $i<w$ the exponent intervals $[0,i]$ and $[w,w+i]$ are disjoint and lie below $2w$, giving full rank in these rectangles. At $(w,1)$ the span contains the complete basis of powers from $0$ through $2w-1$ and hence has dimension $2w$. The rank loss there is two, with no earlier loss. The truncated numerator is $1-2X^wY$ at exactly $d=2wb$. In particular the same degree-ten unit gives this example at $w=5$.

## The series in the degree

For a fixed rational threshold $T>1$, count one bit $b_d$ when an admissible source of degree $d$ belongs to the specified class and has $M(P)<T$. The ordinary series $\sum_d b_d z^d$ is a polynomial of degree at most $D$. Its coefficients for a fixed pair are computable. The coefficient bound $|[X^i]P|\le T\binom di$ gives a finite source enumeration at every $d\le D$. The finite torus intersection is computed by elimination. For each candidate root $\alpha$ and each point $(s,t)$, the possible exponents satisfy $`|u|\,h_{\rm abs}(\alpha)=h_{\rm abs}(s)`$ and $`|v|\,h_{\rm abs}(\alpha)=h_{\rm abs}(t)`$, where $h_{\rm abs}$ is the absolute logarithmic Weil height. A certified positive lower bound on $h_{\rm abs}(\alpha)$ and upper bounds for the other two heights give finite search bounds. Exact algebraic comparisons finish the tests, including comparison of $M(P)$ with $T$. A coordinate equal to a root of unity can only have exponent zero here.

The determinant series uses $b_{d,j}=1$ if one of these sources satisfies $R_{jd^2}(P)<T^2$, where $R_k$ is the ratio of consecutive coefficient-shift Gram determinants. Since $R_k$ decreases to $M(P)^2$, every contributing row is eventually one and every noncontributing row is zero. The series $\sum_{d,j} b_{d,j}\binom j2 z^{dj}$ is consequently rational. Each contributing row has denominator $(1-z^d)^3$, and its initial missing terms are computed by the finite source list and exact determinant comparisons. [Definition and row formula](counting-exceptional-degrees-at-roots-of-unity.md)

### An exact answer for linear equations in the second coordinate

Consider *all* integral $F(X,Y)=A(X)+Y C(X)$ with $\max(\deg A,\deg C)\le27$ coprime to their own inversion on the torus. For this class the admissible source degrees are at most $54$, over every slope. Conversely every monic reciprocal irreducible $Q$ of degree $2k\le54$ and constant term one occurs as a section of a member of this class. Write $Q=A_0+X^k C_0$ by splitting the coefficients below and at $k$, so $\deg A_0<k$ and $\deg C_0=k$. Set

```math
 F_m(X,Y)=A_0(X)-mX^k+Y(C_0(X)+m).
```

Then $F_m(X,X^k)=Q(X)$. Choose a nonzero integer $m$ outside the finite set of values $-C_0(s)$ for roots $s$ of $Q$, and with $2m\ne-[X^k]Q$. Its two coefficients in $Y$ are coprime, so $F_m$ is irreducible even over the algebraic closure. The inversion normalized by $X^kY$ and $F_m$ both have constant coefficient one. Their coefficients at $X^kY^0$ are $[X^k]Q+m$ and $-m$, so they differ. Their exponent spans have the same endpoints, and a Laurent monomial relating them would have to be constant. Thus they have no common torus component.

At $T=6/5$, the census through degree $55$ leaves exactly degrees $10$ and $18$ for the normalized list. Both occur by this construction. The ordinary degree polynomial for the whole graph class is therefore $z^{10}+z^{18}$. The determinant series is exactly

```math
 \frac{z^{20}}{(1-z^{10})^3}+\frac{z^{36}}{(1-z^{18})^3}-z^{36}.
```

Its two rows first pass at $j=2,3$, respectively. In particular the series of first-test bits $\sum_d b_{d,1}z^d$ is zero at this threshold: every admissible source in the graph class satisfies $R_{d^2}(P)\ge36/25$. The last degree below the Mahler-measure threshold is $18$, although the integer exponents in the parametrizing sections and the integer graph coefficients range without bound. [Census and exact Gram comparisons](the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65) · [Determinant row thresholds](counting-exceptional-degrees-at-roots-of-unity.md#an-exact-answer-on-an-infinite-class)

## Two individually reciprocal equations

Let $U=X+X^{-1}$, $V=Y+Y^{-1}$ and $q(U)=U^5+U^4-5U^3-5U^2+4U+3$. Take the two inversion-invariant Laurent polynomials

```math
 F=V-U^2+2+q(U),\qquad G=V-U^2+2+2q(U).
```

Their simultaneous zeros satisfy $q(U)=0$ and $V=X^2+X^{-2}$. Therefore $X$ is one of the ten roots of Lehmer's polynomial $L=X^5q(X+X^{-1})$, and $Y=X^2$ or $X^{-2}$. These give exactly twenty torus points since $L$ is separable and has no root of unity. In particular the two equations have no common component.

If $X=\alpha^u,Y=\alpha^v$ for a nontorsion $\alpha$, then $v=\pm2u$. At primitive slopes $|u|=1$, so $L$ is the only reciprocal factor. For an imprimitive slope and a normalized source, $\alpha$ still has degree ten by (1)'s field identity and the degree of $X$. Its measure is $M(L)^{1/|u|}$. The same census excludes a reciprocal nontorsion unit of degree ten with measure strictly smaller than $M(L)$, so $|u|=1$ here too. The exact degree polynomial at $6/5$ is $z^{10}$, and the corresponding determinant series is $z^{20}/(1-z^{10})^3$. For unrestricted normalized inputs no bounded-bidegree pair with the stated coprimality is known to exist for every candidate.

```gp
{
q=y^5+y^4-5*y^3-5*y^2+4*y+3;
L=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1;
if(x^5*subst(q,y,x+1/x)!=L||!polisirreducible(L),error("trace identity"));
G0=y^2-(x^2+x^-2)*y+1;
if(G0!=(y-x^2)*(y-x^-2),error("two second coordinates"));
k=5; A0=L%x^k; C0=(L-A0)/x^k; m=2;
A=A0-m*x^k; C=C0+m;
if(poldegree(gcd(A,C))>0||A+x^k*C!=L,error("graph"));
if(A==x^k*subst(C,x,1/x),error("graph inversion"));
}
```
