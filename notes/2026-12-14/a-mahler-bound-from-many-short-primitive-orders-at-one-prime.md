# A Mahler bound from many short primitive orders at one prime

Let $P$ be a monic nontorsion irreducible unit polynomial of degree $d$, and let $H=\ln M(P)$. For a prime $\ell$ and $q$ coprime to $\ell$, set

```math
 b_q=v_\ell\!\left(|\mathop{\mathrm{Res}}(P,\Phi_q)|\right),
 \qquad r_q=\deg\gcd(\overline P,\overline{\Phi_q}),
 \qquad S(U)=(\ln\ell)\sum_{q\le U,\ (q,\ell)=1}\frac{b_q}{q}.
```

The integers $r_q$ count disjoint sets of distinct residue roots of exact order $q$. They satisfy $b_q\ge r_q$, by the nullity modulo $\ell$ of multiplication by $\Phi_q$ in $\mathbb Z[X]/P$ and Smith normal form.

Suppose $d\to\infty$, $U=o(\sqrt{d\ln d})$, and $\liminf S(U)/\sqrt{d\ln d}\ge c>0$. Then

```math
                          \liminf H\ \ge\ 3c^2/2.                 \tag{1}
```

In particular the following criterion needs **only polynomial gcds**. Suppose primes can be selected with $\ln\ell\ge C\sqrt{\ln d}$ and

```math
        \sum_{q\le A\sqrt d,\ (q,\ell)=1}r_q\ \ge\ \eta d
```

for fixed $A,C,\eta>0$. Then (1) holds with $c=\eta C/A$. The union is over primitive orders and a root appears at most once. At a fixed small prime the exact resultant valuations can supply the missing weight. Both versions apply to marked signed-collision factors. For every $0<h<3c^2/2$, all sufficiently large degrees in the tested class retain at least $2a/(5\lceil\ln(3)/h\rceil)$ of an original list of width $a$. [Marked-factor extraction](../2026-12-13/a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers)

## A finite inequality

For $J\ge2$, let $N_J(q)=\sum_{q\mid m,\ 1\le m<J}(J-m)$ and $D_J=J(J^2-1)/6$. The consecutive-exponent Vandermonde gives

```math
       D_JH\ \ge\ (\ln\ell)\sum_{q\le U,\ (q,\ell)=1}b_qN_J(q)
                         -\frac{dJ}2\ln J.                         \tag{2}
```

Indeed $\prod_{m=1}^{J-1}(1-X^m)^{J-m}$ has degree $D_J$ and supremum at most $J^{J/2}$ on the circle, by the Vandermonde determinant and Hadamard's inequality. At $z$ its absolute value is at most $J^{J/2}\max(1,|z|)^{D_J}$ by the maximum modulus principle applied inside and outside. Take the integer resultant with $P$. Each $m$ contributes $b_q$ to its valuation for every $q\mid m$ in the sum, by the cyclotomic factorization of $X^m-1$. [The underlying pooled Vandermonde estimate](../../research/lehmer-mahler-measure/a-mahler-lower-bound-from-pooled-signed-residue-orders.md#a-finite-inequality-including-higher-residue-powers)

Partition $0,\ldots,J-1$ by its residue modulo $q$. The number of equal-residue pairs is at least $(J^2/q-J)/2$ by Cauchy–Schwarz, even if $q>J$. Thus the arithmetic term in (2) is at least $J(J-U)S(U)/2$. Put $J=\lceil K\sqrt{d\ln d}\rceil$ for fixed $K>0$. Dividing by $D_J$ gives $\liminf H\ge3c/K-3/(2K^2)$. Taking $K=1/c$ proves (1). The gcd-only corollary follows from $S(A\sqrt d)\ge \eta\sqrt d\ln\ell/A$.

A finite version gives an explicit uniform fraction including small degrees. Write $Z=\sqrt{d\ln(2d)}$, take $d\ge2$, and suppose $U\le A Z$ and $S(U)\ge cZ$. Choose any integer $K\ge\max(2,2A)$ satisfying $Kc/4\ge1+\ln(K+1)/\ln2$. Such an integer exists because the left side grows linearly. Put $J=\lceil KZ\rceil$. Then $J-U\ge J/2$, $d\ln J\le Z^2(1+\ln(K+1)/\ln2)\le JS(U)/4$, and (2) gives

```math
             H\ge\frac{3((J-U)S(U)-d\ln J)}{J^2-1}
               \ge\frac{3c}{4(K+1)} .
```

Here $Z\le2d$, $Z\ge1$ and $J\le(K+1)Z$ justify the elementary scale bounds. This version applies, for example, to the gcd-only hypothesis with $\ln\ell\ge C\sqrt{\ln(2d)}$, $U\le A\sqrt d$ and $c=\eta C/A$.

At a fixed $\ell$, first-level ranks alone satisfy $\sum_q r_q/q\le2\sqrt d$: below $\sqrt d$ use $r_q\le\varphi(q)\le q$ and above it use $\sum r_q\le d$. This explains the scale of the extra depth needed by (1).

## A signed Salem factor

Take the signed polynomial

```math
 P=X^{12}-X^{11}-X^{10}-X^9-X^8+X^7+X^6+X^5-X^4-X^3-X^2-X+1 .
```

At $\ell=3$ the resultants for $q=1,8,28$ are $-3,81,613089$ in the convention $`\mathop{\mathrm{Res}}(P,\Phi_q)`$. Their valuations are $1,4,6$. Every $1\le L\le24$ gives $\deg\gcd(\overline P,X^L-1)\le6$. In (2) at $J=60$ these three orders contribute $2770\ln3$ and $D_J=35990$. The integers satisfy

```math
        3^{2770}23^{35990}>60^{360}24^{35990},
        \qquad 24^{26}>3\cdot23^{26}.
```

This certifies $M(P)>24/23$ and retention of at least $a/65$ at a marked occurrence. Here $P$ itself gives a signed collision, and the finite computations below also show it is irreducible and Salem. There are infinitely many eligible finite-field occurrences. Indeed completely split primes of its splitting field have positive density by Chebotarev. Among primes in $[x,2x]$, a reduction of order at most $\lceil\log_2(2x)\rceil$ divides one of the nonzero cyclic resultants $R_m$ through that index. The sum of their logarithms is $O_P((\ln x)^2)$ by $\ln R_m\le d\ln2+mH$. Thus at most $O_P(\ln x)$ primes in this interval have such a reduction. For large split primes outside this set, the allowed width tends to infinity and contains the twelve-degree relation. Indeed if a signed polynomial $G$ of degree less than the original width $a=O(\ln\ln p)$ vanishes at the selected residue, then $p$ divides $`\mathop{\mathrm{Res}}(P,G)`$. Its absolute value is at most $a^d e^{aH}<p$ for large $p$, by taking the product over the roots of $P$. It must vanish, so $P$ divides every original signed relation. [Original transfer and the resultant bound for short relations](../2026-12-13/a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers)

```gp
p=x^12-x^11-x^10-x^9-x^8+x^7+x^6+x^5-x^4-x^3-x^2-x+1;
f=x^6-x^5-7*x^4+4*x^3+12*x^2-x-1;
if(!polisirreducible(p) || p!=x^6*subst(f,x,x+1/x),error("lift"));
if(polsturm(f,[-2,2])!=5 || subst(f,x,2)>=0,error("signature"));
qv=[1,8,28]; b=[1,4,6]; j=60;
rv=vector(3,i,polresultant(p,polcyclo(qv[i])));
if(rv!=[-3,81,613089] || apply(t->valuation(t,3),rv)!=b,error("orders"));
if(vecmax(vector(24,n,poldegree(gcd(p*Mod(1,3),x^n-1))))!=6,error("rank"));
N(q)=sum(k=1,(j-1)\q,j-k*q);
if(sum(i=1,3,b[i]*N(qv[i]))!=2770,error("pair count"));
if(3^2770*23^35990<=60^360*24^35990 || 24^26<=3*23^26,error("bound"));
```

## Diffuse profiles of increasing degree

Here is an arithmetic realization at one fixed prime in which every single period of length $O(d)$ misses almost all residue roots. For an integer $Q\ge3$ let $\mathcal Q$ be the odd integers in $[Q,2Q]$. Let $C=\prod_{q\in\mathcal Q}\Phi_q=X^m B(X+X^{-1})$; this defines a monic integral $B$ of degree $m$. Its roots are distinct and all in $(-2,2)$. For each fixed $u>0$, put $T=\lceil u\sqrt{\ln Q}\rceil$ and $d=2m+2$. There are degree-$`d`$ Salem polynomials for which

```math
 b_q=T\varphi(q) \quad(q\in\mathcal Q,\ \ell=2),
 \qquad \sup_{1\le L\le Bd}\frac{\deg\gcd(\overline P,X^L-1)}d
                         \longrightarrow0\quad(0\lt B<\infty).        \tag{3}
```

To construct them, take an even integer $a$ with $a\equiv0\pmod3$ and write

```math
   f_a(Y)=(Y-a)B(Y)+2^T(1+2E(Y)),\qquad
   P_a(X)=X^{m+1}f_a(X+X^{-1}),\qquad \deg E\le m .
```

Choose $E$ once for this $Q$ so that $P_a$ reduces to an irreducible reciprocal polynomial of degree $2m+2$ over $\mathbb F_3$. Such polynomials exist. An element of multiplicative order $3^{m+1}+1$ in $\mathbb F_{3^{2m+2}}$ lies in no proper subfield, because its order exceeds the multiplicative group size in every such field. Its inverse is its $`3^{m+1}`$st power. Its monic minimal polynomial therefore has the desired reciprocal form, so it is $X^{m+1}g(X+X^{-1})$ for a monic $g$ of degree $m+1$. The coefficient $2^{T+1}$ of $E$ is invertible modulo three, permitting $f_a\equiv g$. Hence $P_a$ is irreducible over $\mathbb Q$. [Finite-field reciprocal polynomials](https://radon.mat.univie.ac.at/~slc/s/s21meyn.pdf)

As $a\to+\infty$ along this progression, $f_a/(-a)$ tends to $B$ on compact intervals. Sign changes across disjoint small neighborhoods of the $m$ roots of $B$ yield $m$ distinct roots in $(-2,2)$. The last root grows like $a$ by the coefficient of $Y^m$. Thus $P_a$ is Salem for sufficiently large $a$. At every primitive $`q`$th root $\zeta$ with $q\in\mathcal Q$, $B(\zeta+\zeta^{-1})=0$ and $1+2E(\zeta+\zeta^{-1})$ is a unit at two. Each of the $\varphi(q)$ factors in the resultant therefore has normalized valuation $T$. Modulo two, $P_a=(X-1)^2\overline C$, and the primitive factors of $\overline C$ are squarefree and disjoint. Consequently the numerator in (3) is at most $2+2Q\tau(L)$. For each $\epsilon>0$ the divisor bound $\tau(L)\ll_\epsilon L^\epsilon$ follows by bounding $k+1\le p^{\epsilon k}$ for all large primes and absorbing a finite product of constants for the other primes. This bound is uniform over the displayed range of $L$.

For the evaluation of (1), the identity $\varphi(q)/q=\sum_{j\mid q}\mu(j)/j$ gives

```math
  \sum_{q\le x,\ q\text{ odd}}\frac{\varphi(q)}q
  =\frac{x}{2}\sum_{j\text{ odd}}\frac{\mu(j)}{j^2}+O(\ln(2x))
  =\frac{4}{\pi^2}x+O(\ln(2x)).
```

Partial summation gives $d\sim6Q^2/\pi^2$. Thus $U=2Q=o(\sqrt{d\ln d})$, and the orders in (3) give $c=2u\ln2/(\pi\sqrt3)$ in (1). **Every** nontorsion polynomial of this degree with these lower bounds on the resultant valuations satisfies

```math
                    \liminf H\ \ge\ \frac{2u^2\ln^2 2}{\pi^2}.
```

The particular large-$`a`$ realizations have an expanding root greater than two. They demonstrate the dispersion of the arithmetic data. Such a root cannot satisfy a signed polynomial relation, since its highest nonzero power dominates the sum of the smaller powers. The signed example above verifies the selection implication on an actual collision. Establishing the requisite weight for every marked factor of increasing degree remains open.
