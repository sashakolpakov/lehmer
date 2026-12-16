# Four odd coefficients and binary growth at the original prime

For a prime $p$, put $n=\lceil\log_2 p\rceil$. Let $x\in\mathbb F_p^\times$ have multiplicative order at least $n$, and let $Y_n(x)$ count the distinct sums of subsets of $1,x,\ldots,x^{n-1}$.

**An explicit sufficient condition.** Suppose $R(x)=0$ for an integer polynomial of exponent span at most $n$ and coefficient one-norm at most $2^{16}$. Suppose precisely four coefficients of $R$ are odd and three of their exponents are consecutive. At every sufficiently large prime,
~~~math
                         Y_n(x)>\exp(n/55).
~~~
The fourth odd coefficient and all the even coefficients may occur anywhere in the interval. For example, this applies to an equality $1+x+x^2+x^j=2\sum_{i\in B}x^i$ with $3\le j\le n$, $B\subseteq[0,n]$ and $|B|\le32766$. Intersection between $B$ and the four sites is allowed.

There is a more general criterion, uniform in the four exponents. For each of the three partitions of the odd positions into two unordered pairs, take the gcd of the two positive pair differences. Let $\mathcal D$ be the union of the odd divisors of these three gcds. Write $f(q)=\operatorname{ord}_q(2)$ for odd $q>1$, set $f(1)=1$, and put
~~~math
                         B(\mathcal D)=\sum_{q\in\mathcal D}q/f(q).
~~~
For fixed $A,J,B_0$, assume $R(x)=0$, the span is at most $An$, $\|R\|_1\le J$, and $B(\mathcal D)\le B_0$. Then $Y_n(x)\ge\exp(c n)$ for some $c=c(A,J,B_0)>0$ at every sufficiently large prime. This includes unbounded individual gcds when their odd prime divisors have sufficiently large order of two and the displayed sum stays bounded.

## Which residue orders four positions can see

Work over an algebraic closure of $\mathbb F_2$. Let $F=\sum_{j=1}^4 T^{a_j}$ for distinct nonnegative $a_j$ and let $F^*(T)=T^{\max a_j}F(T^{-1})$. At every nonzero common root $z$ of $F,F^*$, the four units $u_j=z^{a_j}$ have first and third elementary symmetric functions zero. For the third function use $\prod_j u_j\sum_j u_j^{-1}$. The monic polynomial with these four roots has only even powers, hence is a square in this field. Its roots can be paired into equal values. The order of $z$ is odd and divides both differences of that pairing. It therefore belongs to $\mathcal D$.

This also controls a **partial** overlap, including multiplicities. Let $P$ be a reciprocal monic irreducible nontorsion unit polynomial of degree $d$, and let $U=\deg\gcd(\bar P,F)$ with reduction taken modulo two. Reciprocity and the unit constant term give $\deg\gcd(\bar P,F^*)=U$ even if the least $a_j$ is positive. In the factorization of $\bar P$ the two gcds have an overlap of degree at least $2U-d$, since their least common multiple divides $\bar P$. Thus at least $(2U-d)_+$ of its $d$ roots, counted with multiplicity, have orders in $\mathcal D$. This argument requires no simplicity of the residual polynomial. If $P\mid R$ and $R\bmod2=F$, then $U=d$.

## A real bound for a specified fraction of residual roots

For any monic irreducible nontorsion unit polynomial $P$, suppose at least $\eta d$ of the roots modulo two, counted with multiplicities, have orders in any given finite set $\mathcal D$ of odd integers, where $0<\eta\le1$. With an absolute $c_0>0$ one has
~~~math
             \log M(P)\ge
               \frac{c_0\eta}{B(\mathcal D)\log(2B(\mathcal D)/\eta)}.       \tag{1}
~~~
In particular the preceding paragraph applies with $\eta=2U/d-1$ whenever $U>d/2$.

To prove (1), let $\delta_q d$ count the roots of order $q$, with multiplicity. Choose $q$ with $\delta_q/(q/f(q))\ge\eta/B(\mathcal D)$ and write $\delta=\delta_q$. Each irreducible residual factor of that order has degree $f(q)$. Its multiplicity is at most $\delta d/f(q)$. Let $2^a$ be the smallest power of two at least the largest of these multiplicities. At $k=2^a q$ we have
~~~math
              \deg\gcd(\bar P,T^k-1)\ge \delta d,
              \qquad k<2\delta d\,q/f(q).
~~~
Multiplication by $1-T^{kj}$ on $\mathbb F_2[T]/(\bar P)$ has nullity at least $\delta d$ for every $j\ge1$. Its lift to multiplication on $\mathbb Z[T]/(P)$ therefore has nonzero determinant divisible by $2^{\delta d}$, by Smith normal form and nontorsion.

For an integer $L\ge2$ take the product $V_L(T)=\prod_{j=1}^{L-1}(1-T^j)^{L-j}$ of degree $L(L^2-1)/6$. On the unit circle its absolute value is that of the Vandermonde determinant on $1,T,\ldots,T^{L-1}$, at most $L^{L/2}$ by Hadamard. Applying the maximum modulus principle also to the reversed polynomial gives this bound times $\max(1,|T|)^{\deg V_L}$ everywhere. The norm of $V_L(\alpha^k)$ for a root $\alpha$ of $P$ gives
~~~math
 \delta\log2\le \frac{\log L}{L-1}
                    +\frac{k(L+1)}{3d}\log M(P).
~~~
Choose $L\ll\delta^{-1}\log(2/\delta)$ with $\log L/(L-1)\le\delta\log2/2$. The bound on $k$ gives $\log M(P)\gg\delta/((q/f(q))\log(2/\delta))$. Use the choice of $q$ and $\delta\ge\eta/B(\mathcal D)$ to obtain (1). [Related pooled Vandermonde estimate](../2026-12-14/a-mahler-bound-from-many-short-primitive-orders-at-one-prime.md#a-finite-inequality)

## Applying the criterion at the given prime

If the general assertion fails there is a sequence of the stated marks with $v=\log Y_n(x)/n\to0$. The all-prime inverse theorem gives a monic irreducible nontorsion unit polynomial $P$ that vanishes at $x$ modulo $p$, with $d=o(n)$ and $H=\log M(P)=o(1)$. It is reciprocal for sufficiently large $p$ by Smyth's nonreciprocal bound. Remove the initial monomial from $R$. If $P$ did not divide it then $p$ would divide a nonzero integer resultant of size at most $J^d\exp(AnH)=\exp(o(n))<p$. Hence $P\mid R$. The four-position argument gives $\eta=1$ in (1), contradicting $H\to0$. [All-prime inverse theorem, inequality (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

For the explicit assertion, suppose $v\le1/55$. The fixed-constant inverse gives $d\le(\log p)/12$ and $H<3/160$ for $n\ge256$. The same resultant has log size bounded by $d\cdot16\log2+nH<\log p$, since $\log p\ge(n-1)\log2$. Thus $P\mid R$ and $P$ is reciprocal. Every pairing joins two of the three consecutive positions, whose difference is one or two. Every residual root of $P$ therefore has order one. In particular $\bar P=(T+1)^d$ and $\bar P\mid T^k-1$ for $k=2^{\lceil\log_2d\rceil}<2d$. The dyadic auxiliary-polynomial bound $M(P)\ge5^{d/(4k)}$ gives $H>(\log5)/8$, a contradiction. [Fixed constants of the inverse theorem](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word) · [Dyadic bound at a common period](the-graeffe-minimum-on-one-elliptic-curve.md#a-torsion-specialization-at-every-binary-precision)

The argument also combines relations without adding their coefficient costs. Suppose $R_i(x)=0$ are any finite family, each with span at most $n$ and one-norm at most $2^{16}$. Strip their initial monomials and take the gcd over $\mathbb F_2$ of their reductions and their reversals, omitting zero reductions. Suppose at least one reduction is nonzero. If the only possible nonzero root of this gcd is one, then $Y_n(x)>e^{n/55}$. Indeed a slow $x$ gives the same $P$ for every relation. The separate resultant inequalities show $P\mid R_i$ for all $i$. Its reciprocal reduction then divides the gcd. The case of a constant gcd is already contradictory, and in the remaining case the preceding dyadic bound applies. Under the general fixed budgets $An,J$, any uniform bound on $B(\mathcal D)$ for the root orders of the joint gcd gives exponential growth by (1). Whether the unrestricted prime-field growth estimate holds remains open.
