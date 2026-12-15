# A degree-uniform gap for dense polynomial quotients of two sparse polynomials

Let $P\in\mathbb Z[T]$ be monic of degree $d\ge1$, with $P(0)\ne0$ and no cyclotomic factor. Suppose there are nonzero integer polynomials $F,G$ with $F=PG$, where $F$ has at most $k$ terms and $G$ at most $\ell$ terms. The exponents and coefficient sizes in both witnesses are unrestricted. Then

~~~math
                        M(P)\ge1+\frac{31}{100\ell k!}.                 \tag{1}
~~~

There is always a witness of the same term bounds with $\deg G\le(\ell-1)d$ and $\deg F\le\ell d$. Membership in this class is decidable by finitely many integer determinants for each input $P$. The constants depend only on the two term bounds. The quotient can have all $d+1$ coefficients nonzero, even on the reciprocal irreducible list.

## Localizing the products

Write $S=\mathop{\rm supp}P$ and $A=\mathop{\rm supp}G$. Join two sites $a,b\in A$ whenever $(a+S)\cap(b+S)$ is nonempty. For each connected component $A_i$, let $G_i$ be the terms of $G$ on $A_i$, shifted to have nonzero constant term, and put $F_i=PG_i$. Before shifting, the products from different components have disjoint supports. Thus if $k_i$ is the number of surviving terms in $F_i$ and $\ell_i=|A_i|$, then $\sum_i k_i$ is the number of terms of $F$ and $\sum_i\ell_i$ the number of terms of $G$. Since $P(0)\ne0$ and $d\ge1$, each $F_i$ has at least two terms.

An edge has length at most $d$. A path from the least to the greatest site of $A_i$ has at most $\ell_i-1$ edges, so its width $w_i$ satisfies $w_i\le(\ell_i-1)d$. Each pair $F_i,G_i$ is a witness by itself and $\deg F_i=d+w_i$. Splitting only at successive gaps greater than $d$ also works. The translate graph can split further when $P$ has missing coefficients.

Dobrowolski's sparse-factor lemma says that a monic factor $P$ as above of an integral $j$-term polynomial $W$ satisfies $M(P)\ge1+0.31d/(j!\deg W)$. Applied to each $F_i$ it gives

~~~math
     M(P)-1\ge\frac{31}{100}
       \max_i\frac{1}{(1+w_i/d)k_i!}
       \ge\frac{31}{100\min_i(\ell_i k_i!)}.                            \tag{2}
~~~

This proves (1). It also gives a margin whenever even one component has bounded width relative to $d$ and bounded output term count. [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3)

There is a bound using just the total counts and the number $h$ of components. Write $k=ha+r$ with $0\le r<h$. From (2), $\ell_i(M(P)-1)\ge31/(100 k_i!)$. The sequence $1/j!$ is decreasing and discretely convex for $j\ge2$. Balancing the $k_i$ at fixed total minimizes the sum of their reciprocal factorials, and increasing their total to the allowed $k$ can only decrease that sum. Hence

~~~math
       M(P)-1\ge\frac{31}{100\ell}
          \left(\frac{h-r}{a!}+\frac{r}{(a+1)!}\right).                \tag{3}
~~~

For a monic unit $P$ on the reciprocal list, every component has $k_i\ge3$. In fact a binomial relation would make a positive power of a root of $P$ rational. A rational algebraic unit equals $1$ or $-1$, contradicting the exclusion of cyclotomic factors.

## A finite determinantal membership test

Take all nonempty candidate supports $`A'\subset\{0,\ldots,(\ell-1)d\}`$ of size at most $\ell$ containing zero. For each one form $U=A'+S$ and take all $B'\subset U$ of size at most $k$. With $p_j$ the coefficient of $T^j$ in $P$, extended by zero, form the matrix

~~~math
       C_{t,a}=p_{t-a},\qquad t\in U\setminus B',\quad a\in A'.
~~~

Accept if any pair has $\det(C^{\mathsf T}C)=0$. Indeed the determinant vanishes precisely when a nonzero rational vector on $A'$ gives a product supported on $B'$. Clear its denominators to obtain integral $G,F$ of the required term counts. The product is nonzero because $\mathbb Z[T]$ is a domain. Conversely the shifted witness from any component above occurs on this list. Overestimates of the actual support do no harm. An empty row set gives the zero Gram matrix. For fixed $k,\ell$ the number of candidate support pairs is polynomial in $d$.

One can further restrict $A'$ to sites reached from $0$ by at most $\ell-1$ steps in $S-S$. This follows from the same paths within a component. The test examines integer matrices of finite size even when the original sparse witnesses are allowed arbitrarily large coefficients.

## An empty exception series

Write $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$ for the coefficient-shift Gram ratio. At every degree the ratio satisfies $R(P)\ge M(P)^2$. Fix $k,\ell$ and any rational $1<s\le(1+31/(100\ell k!))^2$. In the degree series whose coefficient at $z^d$ counts admissible determinant inputs passing the membership test and satisfying $R(P)<s$, every coefficient is zero. For the condition $R(P)\le s$ the same assertion holds when $s$ is strictly below the displayed endpoint. This eliminates the whole degree tail in this class. The original determinant list places no bound on the term counts of a numerator and a cofactor representing each input. [Gram ratio bound](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md) · [More general sparse arithmetic with bounded input coefficients](../../research/lehmer-mahler-measure/a-uniform-gap-for-factors-isolated-by-sparse-polynomial-arithmetic.md)

## An effective tail for the full weighted sum on this class

Let $N_d$ count the distinct admissible degree-$`d`$ polynomials in this class, including those above the threshold. The coefficient bound on the admissible list gives $`\|P\|_\infty\le H_d=2^{d+1}`$. In every successful rank test one can choose a nonzero integer kernel vector of maximum entry at most $r!H_d^r$, where $r<\ell$ is the rank. Take $r$ independent rows and $r$ independent columns of those rows, adjoin any remaining column, and use the signed maximal minors. The chosen rows span the row space, and one of these minors is nonzero. For rank zero a coordinate vector suffices. Thus the compressed numerator has coefficient magnitudes at most $\ell!H_d^\ell$, with no bound assumed on the initial witnesses.

A polynomial of degree at most $\ell d$ has at most $\ell$ distinct monic irreducible factors of degree $d$. Encoding each of the at most $k$ numerator terms by its position and nonzero coefficient, with an extra empty slot option, gives

~~~math
 N_d\le\ell\left(1+2(\ell d+1)\ell!2^{\ell(d+1)}\right)^k
       \le \exp(a d+b),
 \qquad
 a=k(\ell+1)\log2,\quad
 b=\log\ell+k\log(1+2(\ell+1)\ell!2^\ell).
~~~

The last inequality uses $\ell d+1\le(\ell+1)2^d$. Let $c_d$ be the sum of $R(P)^{-d^2}$ over all these inputs. Take any $1<q<r_0=(1+31/(100\ell k!))^2$ and set $\beta=\log(r_0/q)$. For $D\ge\max(1,2a/\beta)$, the omitted part of the generating function beyond degree $D-1$ satisfies

~~~math
       \sum_{d\ge D} c_d q^{d^2}
        \le \frac{\exp(b-\beta D^2/2)}{1-\exp(-\beta D/2)} .
~~~

Indeed each degree contributes at most $\exp(b+ad-\beta d^2)$. Summing the geometric majorant from $d^2\ge D^2+D(d-D)$ proves the formula. This supplies an explicit remainder at arguments strictly greater than one, on the same weighted determinant series used in the [full-list cutoff criterion](a-finite-degree-cutoff-from-one-arc-of-the-determinant-series.md). The constant $q$ here depends on the two term bounds.

## A dense family on the determinant list

For every even $d\ge2$ put

~~~math
 P_d(T)=T^d-3\sum_{j=1}^{d-1}T^j+1,\qquad
 (T-1)P_d(T)=T^{d+1}-4T^d+4T-1 .
~~~

The numerator and denominator have four and two terms respectively, and $P_d$ has $d+1$ terms. Here $P_d(1)=2-3(d-1)<0$, so there is a positive real root greater than one. Reciprocity gives its inverse. On $T=e^{i\theta}$, division of the numerator by $2i e^{i(d+1)\theta/2}$ gives

~~~math
                   \sin((d+1)\theta/2)-4\sin((d-1)\theta/2).
~~~

At the $d-1$ points $\theta_j=(2j+1)\pi/(d-1)$ for $0\le j\le d-2$, the signs alternate. The $d-2$ intermediate intervals give distinct unit-circle roots, exhausting all the other roots of $P_d$.

If a root $\zeta$ were cyclotomic, the numerator gives $|1-\zeta^{d-1}|\le1/2$, also at every conjugate. The norm would have absolute value less than one unless $\zeta^{d-1}=1$. The equation then gives $\zeta^{d+1}=1$. Since $d$ is even, their exponents are coprime, forcing $\zeta=1$, which is excluded. A proper factorization of the monic $P_d$ would have a nonconstant factor with all roots in the closed unit disk, since there is a unique exterior root. Such a factor is cyclotomic by Kronecker's theorem and its nonzero constant term, so $P_d$ is irreducible. If two distinct roots had a root-of-unity quotient, an automorphism of the splitting field taking the first to the exterior root would give a second root of the same exterior modulus. Thus $P_d$ also satisfies the root-quotient condition at every even degree.
