# A finite degree cutoff when capped subset sums miss one residue

Let $p$ be prime, $n=\lceil\log_2p\rceil$ and $x\in\mathbb F_p^\times$ have multiplicative order at least $n$. Let $A$ be the set of binary subset sums of $1,x,\ldots,x^{n-1}$, including the empty sum. The sumset $bA$ consists of sums of $b$ independently chosen elements of $A$. Equivalently, it is the support of

~~~math
       \prod_{i=0}^{n-1}(1+T^{x^i}+\cdots+T^{b x^i})
                    \pmod {T^p-1}
~~~

in the basis $1,T,\ldots,T^{p-1}$ over the integers. Let $\tau=1.176280818\ldots$ be the real root greater than one of $X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$.

For **every sufficiently large prime** and every such $x$,

~~~math
        |A|<\tau^n \quad\Longrightarrow\quad
                   \lfloor p^{1/59}\rfloor A=\mathbb F_p.                \tag{1}
~~~

In particular the problem of proving $|A|\ge\tau^n$ is closed on the entire class where even one of these coefficients vanishes. More generally a missing coefficient at $b=\lfloor p^\eta\rfloor$, for any fixed $0<\eta<1$, cuts the search for an algebraic source of a small binary set down to degrees $d\le\lfloor1/\eta\rfloor$. This cutoff comes from a missing residue in the finite group. Smallness of the binary set alone still allows unbounded degrees.

## Two relations at the same prime

Fix $1<c<2$ and suppose $|A|<c^n$. At width $f_0+1$ with $f_0=\lfloor n\log_2c\rfloor$, there are more than $c^n$ binary words. A collision gives a nonzero signed polynomial $F$ of degree $f\le f_0$ vanishing at $x$. Remove its initial monomial and choose its leading sign so $F$ is monic with constant coefficient $\pm1$.

Write $g_0=\lfloor1/\eta\rfloor$ and $J=\lfloor b/(4n)\rfloor$. For all sufficiently large $p$, $(J+1)^{g_0+1}>p$ since $\eta(g_0+1)>1$. Two words on these $g_0+1$ sites with digits in $[0,J]$ give a nonzero integer polynomial $G$ of degree $g\le g_0$ and coefficient magnitudes at most $J$, also vanishing at $x$. Set $Q=\gcd(F,G)$ over the rationals, made monic. It has integer coefficients.

If $Q(x)\ne0$ in the field, put $v=f+g-\deg Q$. The shifts of $F$ with offsets $0,\ldots,g-\deg Q-1$ and the shifts of $G$ with offsets $0,\ldots,f-\deg Q-1$ form a real basis of the multiples of $Q$ of degree less than $v$. Indeed after division by $Q$ the two cofactors are coprime, so no linear dependence of these bounded degrees is possible, and the dimensions agree. Here $v>\deg Q$, since $F=Q$ would contradict $Q(x)\ne0$. Also $v\le f_0+g_0\le n$ eventually. For any target $y$, choose an integer $a$ with $aQ(x)=y$, expand $aQ$ in the basis and subtract the shifts with their coordinates rounded to integers. The remainder is an integer polynomial of degree less than $n$ with value $y$ and coefficients of magnitude at most $n\max(1,J)/2$. Translating this signed digit box to nonnegative digits preserves surjectivity and fits inside the given cap $b$. Thus a missing residue forces $Q(x)=0$. [Shift-basis rounding for two relations](../2026-12-09/which-multipliers-can-miss-a-residue-with-polynomially-large-digits.md#rounding-two-shifted-returns)

Some monic irreducible factor $P$ of $Q$ vanishes at $x$. Its degree $d$ is at most $g_0$, and its constant term is $\pm1$. Every complex root of the signed monic $F$ has modulus less than two, by comparison of its leading term with the sum of the lower powers. Thus $P$ has coefficients bounded in magnitude, for example by $3^{g_0}$. This is one finite list independent of $p$. Its cyclotomic entries have bounded orders at all their residue roots and are excluded eventually by $`\mathop{\mathrm{ord}}_p(x)\ge n`$.

## How a fixed source fills the cyclic group

For a root $\alpha$ of a fixed remaining $P$ put $H=\log M(P)>0$. At every prime with $P(x)=0$, let $b_n$ be the least cap covering the entire group. Uniformly in the choice of $x$ as $p$ increases,

~~~math
    b_n \le C_P\left(1+
                  p^{(1-H/\log 2)/d}\right).                         \tag{2}
~~~

In the integral power basis of $\mathbb Z[\alpha]$, write $Z_k$ for the image at $\alpha$ of the real coefficient cube $[-1,1]^k$. For $k=n-d+1\ge d$, its volume is at least $c_P e^{kH}$ by the first and last blocks of $d$ columns. The argument with minors appears below. The kernel of evaluation at $x$ is an ideal of index $p$. Minkowski gives a nonzero element $w$ of that kernel in $RZ_k$ with $R=C'_P(p/e^{kH})^{1/d}$. The $d$ elements $w,\alpha w,\ldots,\alpha^{d-1}w$ form a real basis and still belong to the kernel. Each has a real representative of width $n$ and height at most $R$.

For any target reduce the basis coordinates of an integer representative modulo one by subtracting nearest integers. The remainder belongs to $\mathbb Z[\alpha]$, keeps the target, and has a real representative of height at most $dR/2$ at width $n$. Subtract that real representative from an integer representative of width $n$. Their difference lies in the kernel of the real coefficient map to the power basis, so is a real polynomial multiple of $P$. Rounding its cofactor gives an integer word for the remainder of height at most $`(dR+\|P\|_1)/2`$. Translating the whole box gives (2). This argument uses the ideal property even when the selected root is repeated modulo $p$.

Consequently a member of the finite list can cause a missing coefficient at arbitrarily large primes only if

~~~math
                    H\le (1-\eta d)\log 2.                           \tag{3}
~~~

In particular $H<\log 2$. Then binary equalities lift exactly for all sufficiently large $p$ at this fixed source. A nonzero difference of native endpoints has nonzero integer norm of magnitude at most $n^d e^{(n-1)H}<p$ and cannot vanish at $x$. This identifies the modular count with the native count at the same width.

For $\eta=1/59$, (3) leaves $d\le58$. Every unit of stable degree at most 55 has at least $\tau^n$ native binary sums at every width. Otherwise its stable degree is $d$ itself, since the degree of a power divides $d$. A small-measure polynomial in the remaining degrees is reciprocal by Smyth and has even degree. More precisely, a nonreciprocal input has $M$ at least the plastic number, already exceeding the bound in (3) for $d\ge56$. It remains to consider stable $d=56,58$. In these degrees $H>0.03645$, whereas $(1-56/59)\log 2<0.036$. This proves (1), since the whole source list is finite. [Native bound at stable degree 55](which-degrees-can-change-the-tail-of-the-minimum-subset-sum-series.md) · [Powered-discriminant bounds at 56 and 58](../2026-12-14/a-confluent-determinant-bound-for-the-logarithmic-degree-weight.md#the-bounds-in-degrees-at-least-56) · [Smyth's nonreciprocal theorem](https://doi.org/10.1112/blms/3.2.169)

The same proof gives a second explicit tradeoff. If $|A|<e^{n/2002}$, then $\lfloor p^{1/(10^{19}+1)}\rfloor A=\mathbb F_p$ at every sufficiently large prime. In fact (3) gives $d\le10^{19}$, where $H>1/2000$. The native binary rate is at least $(1-e^{-2H})/2>1/2002$, using $e^{1/1000}>1+1/1000$. More generally any sequence with $\log |A|=o(n)$ has $\log b_n=o(\log p)$. Apply the finite list above for each fixed $\eta$; every one of its nontorsion sources has a strictly positive native binary rate. This last conclusion permits $b_n$ to grow. [Degree bound and native binary estimate](a-degree-bound-of-ten-to-the-nineteenth-from-powered-discriminants.md)

## A degree cutoff that grows with the prime

Write $g=(\log|A|)/n$, $I(h)=(1-e^{-2h})/2$ and $`b_n=\min\{b:bA=\mathbb F_p\}`$. For every integer $m\ge2$ one has the following simultaneous implication.

~~~math
 \log p>m(m+1)\log(8n),\qquad
 g\lt I\!\left(\frac{2}{\log^3(3m)}\right)
 \quad\Longrightarrow\quad b_n\le\lfloor p^{1/m}\rfloor .             \tag{4}
~~~

To retain explicit constants, set $T=p^{1/m}$, so $T>(8n)^{m+1}$, $n>4m$ and $n>2m^2$. The signed collision above has degree at most $ng/\log2<3n/4$ since $g<I(2/\log^3(3m))<1/2$. For $J=\lfloor\lfloor T\rfloor/(4n)\rfloor$ we have $J+1>T/(4n)$, so $(J+1)^{m+1}>p$. The second relation has degree at most $m$ and the two shift lists fit within width $n$. The same rounding argument shows that a missing residue supplies a monic irreducible unit factor $P$ of degree $d\le m$ vanishing at $x$. If it were cyclotomic of order $q$, we would have $q\le2\varphi(q)^2\le2m^2<n$, contrary to the order of $x$. Here $q\le2\varphi(q)^2$ follows from the prime-power formula for Euler's totient.

There is a uniform version of (2). Put $k=n-d+1$, $t=k-d$ and let $C$ be the matrix of multiplication by $\alpha$ in the integral power basis. If $r$ roots of $P$ are exterior to the unit circle, the spectral radius of the $`r`$th exterior power of $C^t$ is $e^{tH}$. Its entries are the $r$ by $r$ minors of $C^t$. The maximum absolute row sum bounds the spectral radius, so some such minor has absolute value at least $e^{tH}/\binom dr$. Complete its columns to $d$ columns by taking the coordinate vectors for the complementary rows. They occur among the first $d$ columns of $Z_k$, while the columns of $C^t$ are the last $d$ columns. The two blocks are disjoint because $n>4m$. Their selected parallelepiped gives $\mathrm{vol}(Z_k)\ge 2^d e^{tH}/\binom dr\ge e^{tH}$.

The evaluation ideal has index $p$, so Minkowski applies with $R=3(pe^{-tH})^{1/d}$. The rounding argument for (2), followed by an integer translation, gives $`b_n\le dR+\|P\|_1+2`$. All roots of $P$ have modulus less than two, hence $`\|P\|_1\le3^d`$ and $e^{2H}\le4^d$. In particular, if $\log p-nH\le d\log n$, then

~~~math
 b_n\le3dn\,4^d+3^d+2<(8n)^{m+1}-1\lt T-1.
~~~

Consequently a missing residue forces $n^d e^{nH}<p$. All binary equalities lift at full width by the norm argument above. Voutier's Corollary 2 gives $H>2/\log^3(3d)\ge2/\log^3(3m)$, since a nontorsion unit has degree at least two. The native estimate $g\ge I(H)$ now contradicts the second hypothesis of (4). [Voutier's effective lower bound](https://arxiv.org/pdf/1211.3110#page=4) · [Native binary estimate](an-all-prime-binary-subset-bound-through-four-septillion-positions.md#transferring-the-entire-binary-partition)

In particular, for every $n\ge256$,

~~~math
 \frac{\log b_n}{\log p}\le
 \max\!\left(8e^{-g^{-1/3}},\ 4\sqrt{\frac{\log(8n)}{\log p}}\right).
                                                                         \tag{5}
~~~

When $g\le1/8$, take $m$ to be the floor of the smaller of $e^{g^{-1/3}}/3$ and $\sqrt{\log p/(4\log(8n))}$. Both are at least two, using $\log p>(n-1)\log2$ in this range. The choice satisfies the first hypothesis of (4) and $2/\log^3(3m)\ge2g$. Since $I(2g)\ge2g/(1+4g)>g$, (4) gives $\log b_n/\log p\le1/m$. Taking the floor costs at most a factor of two, yielding (5). For $g>1/8$ the first term on the right exceeds one and $b_n\le p-1$ because $0,1\in A$. Thus the error term in (5) is of order $\sqrt{\log n/n}$, uniformly in the multiplier and the prime.
