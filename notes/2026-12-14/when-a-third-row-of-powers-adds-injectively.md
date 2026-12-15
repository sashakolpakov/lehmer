# When a third row of powers adds injectively

Let $b\ge3$, $k\ge1$, and fix an offset $0<s<b$. At a multiplier $x$, put $S=S_k(x^b)$, the ordinary binary sums on $1,x^b,\ldots,x^{(k-1)b}$, and $A=S+x^s S$. Call $`j\in\{1,\ldots,b-1\}\setminus\{s\}`$ bad if addition from $A\times x^jS$ is not injective. Put $\Lambda=\ln(2k)\ln^3(2kb)$. The number $N$ of bad offsets satisfies

```math
 N\le 200b^{3/4}\Lambda^{1/4},
 \qquad
 N\le 4000\sqrt{b\Lambda}\quad\text{if }b\text{ is prime}. \tag{1}
```

This holds at every nontorsion algebraic unit and at every $x\in\mathbb F_p^\times$ with $`\mathop{\mathrm{ord}}_p(x)>2(bk)^2`$ and $\ln p>2bk\ln(3k)$. In particular it holds at the original width $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$ for $bk\le a$, $`\mathop{\mathrm{ord}}_p(x)\ge\lceil\log_2p\rceil`$ and all sufficiently large $p$.

If $|A|=|S|^2$ and $\Lambda=o(b)$, then $b-o(b)$ choices of the third row give exactly $|S|^3$ values. All three rows fit inside the original $bk$ positions. One always has $|S_{bk}(x)|\ge |A||S|$ as soon as the bound in (1) is smaller than $b-2$. This is a statement about an arbitrary fixed first pair. Its proof controls a genuine three-row relation, including relations for which both coefficients on that pair are nonzero.

## The short rational functions

First let $x=\alpha$ be a nontorsion algebraic unit. We may assume $N\ge4$; smaller $N$ satisfies (1) directly. Let $g$ be the gcd of $b,s$ and all the bad offsets. Set $B=b/g$, $\gamma=\alpha^g$, $q=s/g$, $\beta=\gamma^B$, $z=\gamma^q$ and $K=\mathbb Q(\beta)$. Let $I$ be the set of bad offsets divided by $g$, so $|I|=N$. Each collision expresses

```math
 \gamma^i=f_i(\beta,z),\qquad
 f_i(Y,Z)=\frac{A_i(Y)+Z C_i(Y)}{Q_i(Y)},\qquad i\in I.
```

The three polynomials in each expression are differences of binary row words, with signs absorbed in the notation. They have degree less than $k$ and coefficient length at most $k$. The last-row difference $Q_i(\beta)$ is nonzero: if it vanished, both elements of the colliding input pair would be identical. The numerator also has nonzero evaluation. Add $i=0$ with $f_0=1$. A single collision after clearing denominators gives a nonzero signed polynomial of degree less than $Bk$ at $\gamma$. Indeed its three possible residue classes modulo $B$ are $0,q,i$, all distinct, and the $i$-row is nonzero. In particular $[\mathbb Q(\gamma):\mathbb Q]\le Bk$.

Let $e=[\mathbb Q(\gamma):K]$. All powers with index in $I$ lie in the two-dimensional or smaller $K$-span of $1,z$. Any $e$ consecutive powers of $\gamma$ form a $K$-basis. Partition $[0,B)$ into consecutive intervals of at most $e$ sites to get $N\le2\lceil B/e\rceil$ and hence $e\le4B/N$. At prime $b$ one has $g=1$ and $e\le2$. Indeed the conjugates of $\gamma$ over $K$ are $e$ distinct numbers $\gamma\zeta_b^l$. For any three distinct residue exponents, the matrix of their evaluations at any three such conjugates is a prime Fourier minor times nonzero column scalars. Every square minor of the prime Fourier matrix is nonzero. If $e\ge3$, this contradicts the dependence at $0,q,i$. The extension need not have degree one on field-theoretic grounds alone: for the golden ratio $t$, $t\zeta_3$ generates a quadratic extension of the real field $\mathbb Q(t^3)$. [Prime Fourier minors, Tao, Lemma 1.3](https://arxiv.org/abs/math/0308286)

## An equation over the rational function field

Compare two length-$`h`$ multisets from $`I\cup\{0\}`$ with index sums congruent modulo $B$. Their index sums differ by $lB$ with $|l|<h$. At $(Y,Z)=(\beta,z)$, the corresponding products of the $f_i$ therefore differ by the multiplicative factor $\beta^l$. Clearing their denominators and any negative power of $Y$ gives a polynomial $R$ vanishing at that point. Every such comparison satisfies

```math
 \deg_Y R\le2kh,\qquad \deg_Z R\le h,\qquad
 \ln\|R\|_1\le 2h\ln(2k)\quad(R\ne0). \tag{2}
```

The two terms before subtraction each have coefficient length at most $(2k)^h k^h$, and clearing $Y^l$ adds at most $h$ to their $Y$-degrees.

Put $h_0=\lceil 2B/N\rceil$. At least one comparison of length $h_0$ gives a nonzero polynomial $R_0$. Otherwise take the order of vanishing at $Y=0$ in $\mathbb Q(Z)(Y)$ and set $`t_i=i-B\mathop{\mathrm{ord}}_0(f_i)`$. These integers are distinct, since $t_i\equiv i\pmod B$. Every length-$`h_0`$ sum of the $t_i$ would be determined by the residue modulo $B$ of its index sum. But the $h_0$-fold sumset of $N+1$ distinct integers has at least $1+h_0N>B$ values, by iterating $|U+V|\ge|U|+|V|-1$ on the integers.

Take a primitive irreducible integral factor $H$ of $R_0$ vanishing at $(\beta,z)$. If $H$ involves only $Y$, it already gives $\ln M(\beta)\le2h_0\ln(2k)$. Otherwise view the fraction field of $\mathbb Q[Y,Z]/(H)$ as a finite extension of $\mathbb Q(Y)$ of degree $\deg_Z H\le h_0$. Extend the order at $Y=0$ to this field, normalizing the extension valuation $v$ to have value group $\mathbb Z$. Then $1\le e_0=v(Y)\le h_0$ by the ramification degree bound. Every $f_i$ is a nonzero element of the field: its numerator and denominator both have nonzero evaluation at the same point of $H=0$, so $H$ divides neither.

This time the integers $t_i=e_0 i-Bv(f_i)$ have at least $(N+1)/\gcd(B,e_0)$ distinct values. If $N<2h_0$, already $N<\sqrt{6B}$ since $h_0\le3B/N$. Otherwise there are at least $1+N/(2h_0)$ distinct values. Put $h_1=\lceil4B h_0/N\rceil\le3h_0^2$. If all comparisons of length $h_1$ vanished in the function field, each sum of $h_1$ of the $t_i$ would again be determined by its index sum modulo $B$. The number of those integer sums exceeds $B$. Hence some comparison $R_1$ of length $h_1$ is not divisible by $H$. At prime $b$, since $g=1$, $N\ge4$ and $h_0<b$, the gcd is one. In that case take $h_1=h_0$ directly, even if $N<2h_0$.

## Elimination and the logarithmic loss

The resultant $`E(Y)=\mathop{\mathrm{Res}}_Z(H,R_1)`$ is nonzero and vanishes at $\beta$, because the specialized polynomials have the finite common root $z$. Its degree is at most $4kh_0h_1$. For a nonzero integer polynomial $U$ write $m(U)$ for the logarithmic Mahler measure, using the unit-torus integral also in two variables. Since $m$ is additive on products and nonnegative on integral polynomials, (2) gives $m(H)\le m(R_0)\le2h_0\ln(2k)$.

For univariate polynomials $P,Q$ of degrees $D,d$, the product formula for their resultant and $|u-v|\le2\max(1,|u|)\max(1,|v|)$ give

```math
 |\mathop{\mathrm{Res}}(P,Q)|\le 2^{Dd} M(P)^d M(Q)^D.
```

Apply this on almost every $|Y|=1$ in the $Z$ variable and integrate its logarithm. The specialized degrees can drop at only finitely many values. Additivity, (2) and the bound on $m(H)$ give

```math
 \ln M(\beta)\le m(E)\le h_0h_1\ln2+h_1m(H)+h_0m(R_1)
                  \le5h_0h_1\ln(2k). \tag{3}
```

The vertical factor case also satisfies (3), with $h_1=h_0$ if $b$ is prime and $h_1=3h_0^2$ otherwise.

For a nontorsion algebraic unit of degree $d\ge2$, Voutier's bound gives $\ln M>10^{-5}/\ln^3(2d)$. For $d\ge3$ this follows from $(\ln\ln d/\ln d)^3/4$ and $\ln\ln3>1/16$; a nontorsion quadratic unit has measure at least the golden ratio. Since $\ln M(\beta)=(B/e)\ln M(\gamma)$ and $d_\gamma\le Bk$, (3) gives $B\le 5\cdot10^5 e h_0h_1\Lambda$. In general use $e\le2h_0$, $h_1\le3h_0^2$ and $h_0\le3B/N$. This yields $N^4\le 243\cdot10^6 B^3\Lambda$ and the first bound of (1), including the earlier case $N<\sqrt{6B}$. At prime $b$ use $e\le2$, $h_1=h_0$ to get $N^2\le9\cdot10^6 b\Lambda$. [Voutier's effective lower bound](https://doi.org/10.4064/aa-74-1-81-95)

## Passing to the prime and checking a small example

If any bad offset exists at a finite-field mark, its three disjoint rows give a nonzero signed return of degree less than $bk$ with coefficient length at most $3k$. Remove its initial monomial and choose a monic irreducible factor $P$ vanishing at $x$ modulo $p$. Its roots are units. If $P$ were cyclotomic of index $m$, then $`\mathop{\mathrm{ord}}_p(x)\mid m`$ while $m\le2\varphi(m)^2\le2(bk)^2$. Thus a root $\alpha$ of $P$ is nontorsion. Parseval and Jensen give $M(P)\le\sqrt{3k}$. For every polynomial $V$ comparing up to three rows, if $V(x)=0$ and $V(\alpha)\ne0$, the latter has nonzero norm divisible by $p$ and of absolute value at most $(3k)^{bk}(\sqrt{3k})^{bk}<p$. Conversely each algebraic equality reduces at $x$. This transfers all row and joint endpoint partitions to the same unit, proving (1) at the stated primes.

As a finite check take $p=311$, $x=253$, $b=7$, $k=2$ and $s=1$. Each individual row has four readings, and the first pair gives sixteen. For $j=2,3,4,5,6$ the numbers of three-row readings are $49,64,64,64,56$, respectively. This illustrates both alternatives at small size; the inequalities in (1) become informative asymptotically.

```python
p, x, b = 311, 253, 7

def readings(rows):
    values = {0}
    for row in rows:
        for exponent in (row, row + b):
            step = pow(x, exponent, p)
            values |= {(v + step) % p for v in values}
    return len(values)

assert readings([0]) == 4 and readings([0, 1]) == 16
assert [readings([0, 1, j]) for j in range(2, 7)] == [49, 64, 64, 64, 56]
```
