# When the sparsity of two dilations stops changing

Write $t(F)$ for the number of nonzero coefficients of a nonzero rational Laurent polynomial. Let $P\in\mathbb Z[X]$ be monic irreducible of degree $d$, with nonzero constant term and a root that is not a root of unity. For distinct positive integers $u,v$ define

~~~math
 K_P(u,v)=\min_{F/G=P(T^u)/P(T^v)}\max(t(F),t(G)),\qquad
 h(P)=\min_{U\ne0} t(U)t(PU).
~~~

Both minima allow rational coefficients and unbounded exponents. Initial monomial shifts allow ordinary polynomials in either definition.

**Theorem.** Put $g=\gcd(u,v)$ and $m=t(P)$. Then

~~~math
 \max(u/g,v/g)>2md\quad\Longrightarrow\quad K_P(u,v)=h(P).              \tag{1}
~~~

In fact for any fixed positive term budgets $k,\ell$, either all reduced stride pairs with maximum greater than $(k+\ell)d$ admit a presentation with $t(F)\le k,t(G)\le\ell$, or none do. Thus one can decide the existence of a presentation at *any* pair of unequal positive strides by checking the coprime pairs in this finite box and one pair outside it. For instance, on the coprime pairs ordered as $u>v$ the ordinary series

~~~math
 \sum_{n\ge2} z^n
   \sum_{\substack{1\le v\lt n\\(n,v)=1}}\big(h(P)-K_P(n,v)\big)
~~~

is a polynomial of degree at most $2md$. The same conclusion holds for the indicator that some summand at index $n$ is positive.

There is a uniform determinant margin even at the exceptional strides in the finite box. If $u>v$ and $F/G$ has the indicated budgets, then

~~~math
                  M(P)\ge 1+\frac{31}{100 k!(\ell+(k-1)v/u)}.           \tag{2}
~~~

When $v>u$ interchange the two budgets and strides. Thus a family with $K_P(u,v)\le K$ at any one pair per polynomial satisfies $M(P)\ge1+31/(100K!(2K-1))$. No bound on the support of $P$, the size of either stride, or the common multiplier of numerator and denominator is required.

## Separating one component of the polynomial identity

First $K_P(u,v)=K_P(u/g,v/g)$, also for unequal budgets. Substituting $T^g$ gives one direction. For the reverse, decompose both sides of $F P(T^v)=G P(T^u)$ by their exponents modulo $g$. Any nonzero residue class of the numerator has a nonzero denominator class and gives a presentation at the reduced strides after the common shift and division of all exponents by $g$.

For coprime $u,v$ make one vertex for each term in $F$ and $G$. The vertex with exponent $a$ contributes the entire translate $T^aP(T^v)$ or $T^aP(T^u)$ to the identity, with its coefficient and sign. Join vertices having a common site in these translated supports. Each connected component gives a separate identity $F_i P(T^v)=G_i P(T^u)$, and both sides are nonzero. Write $k_i=t(F_i)$ and $\ell_i=t(G_i)$. The union of the intervals spanned by its translates is a single interval of length at most $k_i vd+\ell_i ud$. Removing the width $vd$ of a numerator translate gives $`\mathop{\mathrm{span}}F_i\le(k_i-1)vd+\ell_i ud`$.

The polynomials $P(T^u)$ and $P(T^v)$ are coprime. A common root $\gamma$ would give conjugates $\gamma^u,\gamma^v$ of the same absolute logarithmic height, forcing $(u-v)h(\gamma)=0$ and hence $\gamma$ to be a root of unity. Here $h(\gamma)$ denotes absolute logarithmic height, distinct from the term count $h(P)$. Therefore $P(T^u)$ divides $F_i$. This divisor is monic of degree $ud$, has nonzero constant term, has no cyclotomic factor, and has Mahler measure $M(P)$. Clear the rational denominators and shift away the least exponent of $F_i$. Dobrowolski's sparse-factor lemma with the preceding span bound proves (2), even when $P(T^u)$ is reducible. The coefficient-shift Gram ratio of $P$ at every index is at least $M(P)^2$. [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3) · [Gram bound and finite-index estimate](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

## Lifting all support equalities to two variables

Let $s=k+\ell$. Assign $(j,0)$ to site $j$ of a $P(T^u)$ translate and $(0,j)$ to site $j$ of a $P(T^v)$ translate. Dot product with $(u,v)$ gives the exponent increment. In a component choose a spanning tree and assign vector shift zero to its first vertex. At each tree edge fix a common site and assign the next shift so its two vector positions agree. The dot product of each assigned shift is then its original scalar shift minus the initial shift.

For any common scalar site, compare its two assigned vector positions using the path between the vertices in the tree. Their difference has sup norm at most $sd$. Indeed each of the at most $s-1$ path edges costs at most $d$ in either coordinate, as does the final comparison of site increments. This difference is perpendicular to $(u,v)$. For coprime $u,v$, every nonzero integer vector perpendicular to $(u,v)$ has sup norm at least $\max(u,v)$. Above the stated threshold the difference vanishes. All cancellations in the original component therefore hold before specialization, giving Laurent polynomials $A,B$ with

~~~math
              P(Y)A(X,Y)=P(X)B(X,Y),\qquad t(A)\le k,\quad t(B)\le\ell.
~~~

Neither polynomial vanishes. Two different shifts on the same side originally had different scalar exponents. Any two vertex shifts differ by a vector of sup norm at most $(s-1)d$ by the tree path. Thus at every other coprime pair with maximum exceeding $sd$, the terms of $A$ stay distinct, as do the terms of $B$. Specializing $X=T^{u'},Y=T^{v'}$ gives the required presentation at all such pairs.

For a fixed pair, any witness can be replaced by one component and shifted so the least translate starts at zero. Its numerator and denominator exponents then lie between zero and $(kv+\ell u)d$. Enumerate supports in this interval at the prescribed budgets. The polynomial identity gives a homogeneous linear system over $\mathbb Q$ in the two sets of coefficients. A nonzero kernel gives a presentation, since the identity forces both sides nonzero. Hence the stride cutoff translates to a genuinely finite search with exact integer minors.

## The optimal cost on the entire tail

Over the Laurent polynomial ring $\mathbb Q[X^{\pm1},Y^{\pm1}]$ the relatively prime elements $P(X)$ and $P(Y)$ give $A=P(X)J$, $B=P(Y)J$ for a nonzero $J$. Let $r,c$ be the numbers of distinct $Y$ and $X$ exponents of $J$. For a nonzero $Y$-row $J_b(X)$ we have $t(J_b)\le c$, and the definition of $h(P)$ gives $t(PJ_b)\ge h(P)/c$. Sum over the rows to get $t(A)\ge r h(P)/c$. Applying the same argument down the columns gives $t(B)\ge c h(P)/r$. Consequently $t(A)t(B)\ge h(P)^2$.

In the other direction choose any $U$ attaining $h(P)$. The numerator $(PU)(T^u)U(T^v)$ and denominator $U(T^u)(PU)(T^v)$ represent the quotient with at most $h(P)$ terms on either side, for every pair of strides. Also $h(P)\le m$ by $U=1$. A presentation attaining $K_P(u,v)$ thus has at most $2m$ vertices. Above the threshold in (1) it admits the bivariate lift, giving $K_P(u,v)\ge h(P)$ and proving equality. The integer $h(P)$ itself can be computed by testing the support budgets with product at most $m$ using the finite localized single-polynomial test. [Two-support determinantal membership test](a-degree-uniform-gap-for-dense-polynomial-quotients-of-two-sparse-polynomials.md#a-finite-determinantal-membership-test)

For example, for a fixed $K$, thresholds below $(1+31/(100K!(2K-1)))^2$ have no Gram-ratio exceptions in the family $\min_{u\ne v}K_P(u,v)\le K$. The finite stride cutoff (1) computes this minimum on each input. A degree-independent bound for it on every sufficiently small-measure input has not been established.

## Two exact values of the limiting cost

The proof of (1) already works for $\max(u/g,v/g)>2d h(P)$. On the degree-ten Lehmer polynomial the cost is exactly nine, so all reduced stride pairs with maximum above 180 have $K_P(u,v)=9$. Its support is $`S=\{0,1,3,4,5,6,7,9,10\}`$. No nonzero multiple of this polynomial can be a binomial since any positive integer power of an algebraic unit lying in $\mathbb Q$ is $\pm1$. Thus a multiplier with at least three terms costs at least nine. A two-term multiplier with exponent gap $a>0$ leaves every position in $S\mathbin{\triangle}(S+a)$ uncancelled. For $a=1,\ldots,10$ the sizes are respectively $6,8,6,8,10,10,14,16,14,16$, and for $a>10$ the size is 18. A monomial multiplier attains nine.

For a family of unbounded degree take $P_d=T^d-3\sum_{i=1}^{d-1}T^i+1$, at every even $d\ge8$. These are irreducible reciprocal nontorsion unit polynomials. Here $h(P_d)=8$, so all reduced pairs with maximum above $16d$ have cost eight despite the $d+1$ coefficients of $P_d$. The multiplier $T-1$ gives four terms, attaining eight. Again three or more multiplier terms cost at least nine, and a monomial costs $d+1$. A binomial of gap $a\ge2$ gives at least four noncancelling end positions. At gap one cancellation in the constant interior block forces the multiplier to be proportional to $T-1$ if the product is to have at most three terms, and that multiplier gives four. [Irreducibility and unit-circle roots of the dense family](a-degree-uniform-gap-for-dense-polynomial-quotients-of-two-sparse-polynomials.md#a-dense-family-on-the-determinant-list)
