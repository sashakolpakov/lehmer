# A degree tail excluded by squaring conjugates at two

Let $P$ be the monic irreducible reciprocal polynomial of a nontorsion algebraic unit of degree $d\ge8$. Suppose quotients of distinct roots have infinite order. The following test uses only integer polynomial arithmetic on $P$. Form the monic polynomial whose $d^2$ roots, with multiplicity, are $\alpha_i^2/\alpha_j$ for the roots of $P$. For each distinct monic irreducible factor $R$ over the rationals put

~~~math
 q_R=\frac{v_2(\mathop{\mathrm{content}}(R(1+2X)))}{\deg R},
 \qquad q(P)=\max_R q_R .
~~~

Here the content is the positive gcd of the integer coefficients. If the reduction of $P$ modulo two is squarefree, $q_R$ is the fraction of the conjugates of a root of $R$ which reduce to one at a fixed place over two.

**A finite cutoff applies even when the required fraction tends to zero.** At every degree in this list,

~~~math
 q(P)\ge\min\left(\frac3{20},\frac34\sqrt{\frac{\ln d}{d}}\right)
 \quad\Longrightarrow\quad M(P)>\frac65 .                                  \tag{1}
~~~

In the portion $q(P)\ge1/6$ the height bound alone cuts the search off at degree 46. Across the full class it cuts the search off at degree 55. At the lower ceiling $1177/1000$, which is still above Lehmer's number, one can replace $3/20$ in (1) by $1/7$ and conclude $M(P)>1177/1000$. The finite comparison in those degrees leaves no exceptions. In particular the generating series marking degrees in this class with $\Delta_{d^2}(P)/\Delta_{d^2-1}(P)\le36/25$ is identically zero. Here $\Delta_k$ is the Gram determinant of the first $k$ coefficient shifts of $P$. Its successive ratio is at least $M(P)^2$ by Parseval and Jensen. [Determinant comparison and normalized degree list](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

## The local inequality in every degree

Write $H=\ln M(P)$, and fix a root $\gamma=\alpha_i^2/\alpha_j$ of $R$. The absolute logarithmic height satisfies $h(\gamma)\le3H/d$, and $\gamma$ has infinite order. A torsion value would give $2h(\alpha_i)=h(\alpha_j)$, whereas both heights are $H/d>0$.

In an algebraic closure of the 2-adic field normalize $v(2)=1$. The multiplicative Gauss norm on polynomials applied to the linear factors of $R(1+2X)$ gives

~~~math
 q_R=\frac1{\deg R}\sum_{R(z)=0}\min(1,v(1-z)).
~~~

Indeed the minimum valuation of the two coefficients of $1-z+2X$ is the summand. Multiplicativity follows by scaling each polynomial to have a unit coefficient and multiplying the nonzero reductions. This counts fractional valuations at ramified places as well. When the reduction of $P$ is squarefree, its roots all lift in an unramified extension, so each summand is zero or one.

For $m\ge2$ set $V=m(m-1)/2$, $L=m(m^2-1)/6$, and $W_m=\sum_{a=1}^{m-1}(m-a)(2+v_2(a))$. Then

~~~math
         q_R W_m\ln 2\le\tfrac m2\ln m+6L H/d .                         \tag{2}
~~~

Use $F(Z)=\prod_{a=1}^{m-1}(1-Z^a)^{m-a}$. This has degree $L$. On the complex unit circle it is, in absolute value, the Vandermonde determinant on $1,Z,\ldots,Z^{m-1}$. Hadamard bounds it by $m^{m/2}$. The maximum principle and reciprocity therefore bound $|F(Z)|$ by $m^{m/2}\max(1,|Z|)^L$ everywhere. Evaluating at $\gamma^2$ gives the right side of (2) as an upper bound on the normalized log absolute norm. The norm is a nonzero integer.

At a 2-adic conjugate $z$ put $b=\min(1,v(1-z))$. Raising $z$ to an odd power preserves the lower bound $v(1-z^a)\ge b$ by factorization. For a unit $u$ with $v(1-u)\ge b$, the identity $1+u=2-(1-u)$ gives $v(1+u)\ge b$. Each squaring therefore adds at least $b$ to the valuation of the difference from one. It follows that $v(1-z^{2a})\ge(2+v_2(a))b$. Adding over the factors and the conjugates proves the lower bound in (2).

At $m=18$ one has $L=969$ and $W_m=424$. If $q_R\ge1/6$, $H\le\ln(6/5)$ and $d\ge47$, (2) contradicts the integer inequality

~~~math
                 2^{47\cdot424}5^{36\cdot969}>
                             18^{54\cdot47}6^{36\cdot969}.
~~~

For the declining threshold take $d\ge56$, $H\le\ln(6/5)<3/16$, $u=\sqrt{d\ln d}>15$, and $m=\lceil u\rceil$. The proportion of the weight $m-a$ supported on even $a$ is at least $(m-2)/(2(m-1))\ge7/15$. Hence $W_m/V\ge 2+7/15$. Also $m+1\le17u/15$, $m-1\ge14u/15$ and $\ln m\le(169/240)\ln d$. The last inequality follows from $m\le16u/15$, $\ln\ln d/\ln d\le1/e<3/8$, $\ln(16/15)<1/15$ and $\ln d>4$. Dividing (2) by $V$ bounds $q_R$ by

~~~math
 \frac{2(m+1)H/d+\ln m/(m-1)}{(2+7/15)\ln 2}
 <
 \frac{2(17/15)(3/16)+(15/14)(169/240)}{(2+7/15)(2/3)}
           \sqrt{\frac{\ln d}{d}}
 <\frac34\sqrt{\frac{\ln d}{d}} .
~~~

One may use (2) at any $m$. For fixed $H_0>0$ this gives, uniformly at $H\le H_0$,

~~~math
 q(P)\le \left(\frac{2\sqrt{H_0}}{3\ln 2}+o(1)\right)
                         \sqrt{\frac{\ln d}{d}} .
~~~

To see this choose $m\sim\sqrt{d\ln d/(4H_0)}$. In $W_m/V$ the total weight of multiples of $2^j$ tends to $2^{-j}$ for each fixed $j$, and is bounded by $2^{-j}$ since the weights decrease. Summing these contributions gives $W_m/V\to3$.

## Two auxiliary polynomials lower the fixed threshold

Write $U_m$ for the preceding Vandermonde polynomial $F$ of order $m$. Use $G(Z)=U_{20}(Z)U_{14}(Z^2)$ and $K=\max_{|z|=1}|G(z)|$. Its degree is 2240. At $\gamma^2$ the 2-adic lower weight is $W_{20}+W_{14}+14\cdot13/2=869$, since every factor in the second polynomial has an extra squaring. Its normalized log norm therefore gives

~~~math
              869q_R\ln2\le \ln K + 13440 H/d .
~~~

At $d\ge56$ the height term is at most $240H$. Let $c_i$ be the integer coefficients of $G^8$, and $S=17921\sum_i c_i^2$. Cauchy–Schwarz gives $K^{16}\le S$. The integer comparisons in the certificate below give

~~~math
              K(6/5)^{240}<2^{869(3/20)},\qquad
              K(1177/1000)^{240}<2^{869/7}.
~~~

Thus $H\le\ln(6/5)$ gives $q_R<3/20$, and $H\le\ln(1177/1000)$ gives $q_R<1/7$, for every such degree.

## The finite calculation and the remaining degrees

For $8\le d\le55$, the minimum on the right in the hypothesis of (1) is $3/20$. At the lower ceiling it is $1/7$. The published degree minima and the complete low-degree list, as extracted in the repository, give two normalized polynomials with $1<M(P)\le6/5$, up to $X\mapsto-X$. The boundary value $6/5$ itself cannot be an algebraic integer. For the two inputs the pairs in the table are the degree of each distinct factor $R$ and the power of two in the content of $R(1+2X)$, recorded as its valuation. [Mossinghoff, Rhin and Wu, Theorem 1 and Tables 1–3](https://doi.org/10.1080/10586458.2008.10128872) · [Low-degree list and exact comparisons](../2026-12-14/the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65)

| Source degree | Pairs of integers | $q(P)$ |
| --- | --- | --- |
| 10 | $(10,0),(10,0),(80,10)$ | $1/8$ |
| 18 | $(18,0),(18,0),(288,18)$ | $1/16$ |

Changing the signs of the roots replaces each ratio $z$ by $-z$. Since $(1+z)-(1-z)=2z$ and $z$ is a unit, the truncated valuations agree. The table therefore finishes (1) and its lower-ceiling version for both signs. This PARI/GP calculation constructs the quotient polynomial and verifies the table with exact integer arithmetic.

~~~gp
L=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1;
S=x^18-x^17+x^16-x^15-x^12+x^11-x^10+x^9-x^8+x^7-x^6-x^3+x^2-x+1;
pairs(P)={
  my(A=polresultant(P,y-x^2,x), C=polresultant(P,subst(A,y,x*y),x));
  my(V=factor(C)[,1]);
  vecsort(vector(#V,i,[poldegree(V[i]),valuation(content(subst(V[i],y,1+2*y)),2)]))
};
if(pairs(L)!=[[10,0],[10,0],[80,10]],error("degree ten"));
if(pairs(S)!=[[18,0],[18,0],[288,18]],error("degree eighteen"));
if(2^(47*424)*5^(36*969)<=18^(54*47)*6^(36*969),error("degree cutoff"));
u(m,z)=prod(j=1,m-1,(1-z^j)^(m-j));
g=u(20,x)*u(14,x^2);
c=Vec(g^8);
sn=#c*sum(i=1,#c,c[i]^2);
if(#c!=17921 || sn^5*6^19200>=2^10428*5^19200,error("three twentieths"));
if(sn^7*1177^26880>=2^13904*1000^26880,error("one seventh"));
~~~

At an eligible prime multiplier whose binary equalities lift to such a normalized $P$, (1) gives $|A_n|\ge\exp(11n/72)$ by the native bound $\ln |A_n|/n\ge(1-M(P)^{-2})/2$. Here $A_n$ consists of the distinct sums of subsets of the first $n$ powers. To extend the degree cutoff to every polynomial one must still control the inputs where *every* irreducible factor of the quotient polynomial has $q_R$ below the threshold. The elementary congruence $P(X^2)\equiv P(X)^2\pmod 2$ only gives $q(P)\ge1/d$. Indeed for each root $\alpha_i$ one has $v(P(\alpha_i^2))\ge1$. Summing the truncated valuations over $j$ still gives at least one, and averaging over all $d^2$ pairs gives the stated bound. [Binary lift and rate at a single prime](lifting-every-binary-collision-at-one-residue-without-increasing-the-width.md)

In particular start the unrestricted running minimum at Lehmer's number $\tau<1177/1000$. Every strict record has a normalized source at its first degree because multiplying the roots in each torsion-quotient class preserves the measure and reduces the degree if any class has size greater than one. The coefficient and reciprocity bounds then put that source on the normalized list. It follows that deleting *every* polynomial with

~~~math
                  q(P)\ge\min\left(\frac17,\frac34\sqrt{\frac{\ln d}{d}}\right)
~~~

preserves the running minimum at each degree and hence every coefficient of its record generating function. The outstanding all-scales estimate for that series can therefore be tested solely on the remaining polynomials. [Reduction to normalized sources](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md) · [Record generating function, asymptotic threshold and finite stopping rule](radial-increments-counting-only-new-record-measures.md)

## An unbounded-degree family detected by the test

For each prime $l\ge11$ take a primitive $`l`$th root $\zeta$, put $t=1+\zeta+\zeta^{-1}$, and solve $\alpha+\alpha^{-1}=t$. The traces form a real conjugacy orbit of degree $r=(l-1)/2$. They include a trace in $(-2,2)$, so $t^2-4$ cannot be a square in that totally real field. The polynomial $P$ of $\alpha$ has degree $d=2r=l-1$ and is reciprocal. Its largest trace is strictly greater than two and attained only once among the distinct traces. All traces exceed $-1$. There is consequently a unique largest-modulus root. Its torsion-quotient class is a singleton, and Galois transitivity makes all such classes singletons.

The coefficient bound in the determinant problem also holds. On the complex unit circle, $|P(X)|$ equals the absolute value of the trace polynomial for $\zeta+\zeta^{-1}$ at $u=X+X^{-1}-1\in[-3,1]$. That trace polynomial is $1+2\sum_{j=1}^r T_j(u/2)$, where $T_j$ is the Chebyshev polynomial of the first kind. Substitution $u=Z+Z^{-1}$ gives $\sum_{j=-r}^r Z^j$, verifying the identity at every primitive root. On this range $|2T_j(u/2)|\le2\cdot3^j$ by choosing $Z$ with $1\le |Z|\le(3+\sqrt5)/2<3$. Thus each coefficient of $P$ has modulus at most $3^{r+1}-2<2^{d+1}$ by the circle integral.

In residue characteristic two the $`l`$th roots of unity remain distinct. Two sums $\zeta^i+\zeta^{-i}$ with distinct indices up to sign also remain distinct, since an element and its inverse are the two roots of the associated quadratic. No trace $1+\zeta^i+\zeta^{-i}$ is zero modulo two, since that would make $\zeta^i$ a cube root of unity. The quadratics over the different reduced traces are therefore separable with disjoint roots. Thus $P$ is squarefree modulo two.

Choose the two conjugates $\beta,\beta^{-1}$ over the trace $1+\zeta^2+\zeta^{-2}$. At a fixed place over two, for every embedding $\sigma$ of the splitting field, exactly one of $\sigma\beta,\sigma\beta^{-1}$ has the same reduction as $(\sigma\alpha)^2$. Indeed their trace reduces to $(\sigma t)^2$, and their reductions are distinct. For the ratios $\alpha^2/\beta$ and $\alpha^2\beta$ the two matching fractions therefore add to one. In particular $q(P)\ge1/2$ throughout these arbitrarily large normalized degrees.
