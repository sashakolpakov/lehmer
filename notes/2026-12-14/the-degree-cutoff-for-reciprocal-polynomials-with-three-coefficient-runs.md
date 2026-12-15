# An exact minimum from the degree tail of reciprocal quadrinomials

Among all integral reciprocal quadrinomials of Mahler measure greater than one, the exact minimum is

```math
M(X^7-2X^5-2X^2+1)=1.5560301913\ldots.
```

Here a quadrinomial has four nonzero terms, and reciprocity allows either sign under reversal. An explicit uniform asymptotic reduces the proof to 11,268 integer comparisons. Equality holds only for the displayed polynomial and its reflection, up to overall sign, monomial factors and power substitution. Dobrowolski identified the same minimum from numerical evidence in his 2006 paper. [Dobrowolski, final remarks](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=30)

For the determinant problem this removes an entire coefficient class in every degree. If a monic reciprocal, irreducible, noncyclotomic polynomial $P$ has at most two changes between consecutive coefficients, then

```math
\deg P\ge8 \quad\Longrightarrow\quad M(P)>25/16,
\qquad R_{d^2}(P)>(25/16)^2.
```

Indeed its coefficients, read from the constant term through the leading coefficient, consist of two equal outer runs of ones and a single central run of $1+A$. The one-run case is cyclotomic. Writing $r$ for the outer run length and $m$ for the sum of one outer run and the central run, its coefficient generating polynomial is

```math
P(X)=\frac{1+A X^r-A X^m-X^{m+r}}{1-X}.
```

If $g=\gcd(r,m)>1$, then $(1-X^g)/(1-X)$ is a nonconstant cyclotomic product dividing $P$, contrary to irreducibility and positive logarithmic measure. The catalogue below shows that the only three-run irreducible with measure in $(1,25/16]$ is $X^6+X^5-X^4-X^3-X^2+X+1$. The Gram inequality $R_k(P)\ge M(P)^2$ transfers the cutoff to every shift index. The degree tail for unrestricted admissible coefficient lists remains open. [Determinant definitions and bounds](what-is-finite-in-the-determinant-gap.md)

## Every admissible polynomial with a four-term cyclotomic multiple

Let $P$ be any monic irreducible reciprocal noncyclotomic integer polynomial of degree at least eight such that no two distinct roots have root-of-unity quotient. If some product $C$ of cyclotomic polynomials makes $CP$ have at most four terms, then $M(P)>25/16$. In particular the same determinant margin holds even when the coefficients of $P$ have arbitrarily many runs.

Indeed $M(CP)=M(P)$, and $CP$ is reciprocal up to sign. A unit binomial is cyclotomic. A reciprocal trinomial of endpoint magnitude one has the form $1+A X^g+X^{2g}$ up to sign. Its measure is one for $|A|\le2$ and at least $(3+\sqrt5)/2$ otherwise. Anti-reciprocity forces the central coefficient to vanish. In the four-term case the catalogue at $25/16$ leaves the noncyclotomic part $S(X^g)$ or $S(-X^g)$, where $S(X)=X^6-X^5-X^4+X^3-X^2-X+1$ and $g\ge1$. Here $F_0=(1+X)S$. The exact check proves $S$ irreducible and $M(S)>1$, so none of the roots of either substitution are roots of unity. Since $C$ contains every cyclotomic factor and $P$ is the only other factor, $P$ equals this whole substituted sextic up to sign. For $g=1$ it has degree six. For $g>1$ any two distinct $`g`$th roots of one preimage target have root-of-unity quotient. Both cases exclude an admissible $P$ of degree at least eight.

### The degree generating function before and after excluding torsion quotients

In fact both $S(X^g)$ and $S(-X^g)$ are irreducible for every $g\ge1$. Thus the series counting distinct monic irreducible reciprocal polynomials $P$ with $1<M(P)\le25/16$ and a cyclotomic multiple having at most four terms is exactly

~~~math
              \frac{2z^6}{1-z^6}.
~~~

Imposing the condition on quotients of distinct roots changes the series to $2z^6$. The two signs give distinct polynomials because the coefficient of $X^g$ distinguishes them. Conversely, multiplying either substitution by $1\pm X^g$ with the matching sign produces the required four-term polynomial.

To verify irreducibility for all substitutions, let $\lambda$ be the positive exterior root of $S$. The identity $S(X)=X^3 h(X+X^{-1})$ with $h(y)=y^3-y^2-4y+3$ puts its three trace roots in $(-2,-1)$, $(0,1)$ and $(2,3)$ by the endpoint signs. Hence $S$ has precisely one exterior root, the real number $\lambda=M(S)<25/16$. Write $K=\mathbb Q(\lambda)\subset\mathbb R$. If $\lambda$ or $-\lambda$ were a $`p`$th power in $K$ for a prime $p$, then $\gamma=\lambda^{1/p}>1$ would belong to $K$, since the proposed root is real. It would generate $K$, would be an algebraic unit, and four of its six conjugates would have modulus one. Complex conjugation inverts a nonreal unit-circle conjugate, so its minimal polynomial is reciprocal. Its real conjugates are therefore $\gamma,\gamma^{-1}$. From $\gamma<5/4$ we would obtain

~~~math
  1\le |N_{K/\mathbb Q}(1-\gamma)|
     \le 16(\gamma+\gamma^{-1}-2)<16/20<1 .
~~~

Also $S\bmod 2=(X^7-1)/(X-1)$ is squarefree. Its discriminant is odd, so 2 is unramified in $K$. At a prime above 2 the normalized valuation of $-4b^4$ is $2+4v(b)$, whereas $\pm\lambda$ are units. Capelli's binomial criterion now gives irreducibility of $X^g-\lambda$ and $X^g+\lambda$ over $K$. A root of either generates a field containing $K$, of degree $6g$ over $\mathbb Q$. This proves both substitution assertions. Finally the unique exterior root of $S$ precludes torsion quotients between conjugates by sending one member of any proposed pair to that exterior root. Reflection preserves the quotients. [Capelli's composition and binomial criteria](https://arxiv.org/pdf/0904.3057#page=27)

## Uniform asymptotic in the two exponents

Remove monomials before taking the reciprocal. If the absolute leading coefficient is at least two then the measure is already at least two. All remaining integral reciprocal quadrinomials have the form, up to sign and power substitution,

```math
F(X)=1+A X^r+\sigma A X^m+\sigma X^{m+r},
\qquad 0\lt r\lt m,\quad (r,m)=1,\quad \sigma\in\{-1,1\}.
```

Removing the common divisor of the two inner exponents preserves the measure by invariance of circle integration. For $|A|=1$ the polynomial factors as $(1+A X^r)(1+\sigma A X^m)$. For $|A|\ge2$ one has the quantitative estimate

```math
\big|\log M(F)-\log|A|\big|\le
                 28\,|A|^{1/3}m^{-4/3}.                     \tag{1}
```

Put $c=1/A$ and $B(z)=-\sigma(z+\sigma c)/(1+\sigma cz)$. On the unit circle $|B|=1$. With $z=X^m$ the polynomial becomes $(A+\sigma z)(X^r-B(z))$. The circle mean of the logarithm of the first factor is $\log|A|$. At fixed $z$ on the unit circle the $m$ lifts of $X$ give all roots of $U^m=z^r$ as values of $X^r$, since $(r,m)=1$. Multiplying the second factor over these lifts gives

```math
\log M(F)-\log|A|=
\frac1m\int_0^{2\pi}\log|B(e^{it})^m-e^{irt}|\,\frac{dt}{2\pi}.
```

Choose a continuous argument $b(t)$ of $B(e^{it})$ on $[0,2\pi]$, and put $\phi(t)=b(t)-(r/m)t$. For every positive integer $h$,

```math
\left|\int_0^{2\pi}e^{ihm\phi(t)}\,\frac{dt}{2\pi}\right|
                   \le 7(mh|c|)^{-1/3}.                       \tag{2}
```

In fact $b'(t)=(1-c^2)/(1+2\sigma c\cos t+c^2)$, so

```math
|\phi''(t)|=\frac{2|c|(1-c^2)|\sin t|}
                  {(1+2\sigma c\cos t+c^2)^2}
             \ge \frac8{27}|c\sin t|.
```

Let $\eta=(mh|c|)^{-1/3}$. When $\eta\ge1$ the integral bound is immediate. Otherwise discard the neighborhoods of $0$ and $\pi$ of angular radius $\eta$, with the first understood modulo $2\pi$. Their total length is $4\eta$. On each of the two remaining intervals the phase $f=hm\phi$ has second derivative of constant sign and magnitude at least $\lambda=(16/(27\pi))mh|c|\eta$, by $\sin\eta\ge2\eta/\pi$. On such an interval $|\int e^{if}|\le8/\sqrt\lambda$. To see this, the part with $|f'|\le\sqrt\lambda$ has length at most $2/\sqrt\lambda$. On each remaining interval integration by parts gives a bound $3/\sqrt\lambda$, since $f'$ is monotone. Together the discarded and retained intervals give (2) because $(4+16\sqrt{27\pi/16})/(2\pi)<7$.

For $0<u<1$ expand $\log|1-u e^{im\phi}|=-\sum_{h\ge1}u^h\cos(hm\phi)/h$. Formula (2) bounds the absolute sum of its integrated coefficients by $7(m|c|)^{-1/3}\sum_{h\ge1}h^{-4/3}\le28(m|c|)^{-1/3}$. On letting $u$ increase to one, the integrals converge to the one above. Indeed $|1-u w|^2=(1-u)^2+u|1-w|^2$ for $|w|=1$. For $u\ge1/2$ this gives an integrable lower bound for the logarithm, since $B(z)^m-z^r$ is a nonzero rational function without poles on the circle, and the upper bound is $\log2$. The rational function is nonzero since $B(0)\ne0$ and $r>0$. This proves (1).

## The finite catalogue

Take $T=25/16$. Each inner coefficient satisfies $|A|\le3M(F)$ by the four-term coefficient bound of Akhtari and Vaaler. Thus $M(F)\le T$ leaves only $2\le|A|\le4$ after the cyclotomic factorizations above. If $m\ge56$, the right side of (1) is at most $1/(2\sqrt[3]{14})<7/32<\log(32/25)$. Hence $M(F)>T$ at every such exponent. Only the coprime pairs $1\le r<m\le55$, six coefficients and two signs remain. [Akhtari and Vaaler, Theorem 1.1](https://arxiv.org/abs/1810.12413)

The following are all the entries with $M(F)\le T$ in that list. Write $F_0=X^7-2X^5-2X^2+1$.

| $m$ | $r$ | $\sigma$ | $A$ | Polynomial |
|---:|---:|---:|---:|:---|
| 2 | 1 | $-1$ | $-3$ | $(1-X)^3$ |
| 2 | 1 | $-1$ | $-2$ | $(1-X)(X^2-X+1)$ |
| 2 | 1 | $1$ | $2$ | $(1+X)(X^2+X+1)$ |
| 2 | 1 | $1$ | $3$ | $(1+X)^3$ |
| 3 | 1 | $-1$ | $-2$ | $(1-X)^3(1+X)$ |
| 3 | 1 | $-1$ | $2$ | $(1-X)(1+X)^3$ |
| 5 | 2 | $-1$ | $-2$ | $F_0(-X)$ |
| 5 | 2 | $1$ | $-2$ | $F_0(X)$ |

The comparison uses integer Graeffe transforms. After $j$ steps the resulting polynomial $G$ has $M(G)=M(F)^{2^j}$ and the original degree $D$. With $H(G)$ the largest absolute coefficient and $L(G)$ their sum, one has $2^{-D}H(G)\le M(G)\le L(G)$. The lower bound follows from the elementary symmetric functions of the roots, and the upper bound follows from the circle integral. Comparing these two integer bounds with $T^{2^j}$ after clearing denominators strictly decides all 11,268 inputs in at most nine steps. The same test gives $M(F_0)>3/2$. The two remaining polynomials have the same measure by reflection, which proves the claimed minimum. [Reproduce the full catalogue in PARI/GP](verify_reciprocal_quadrinomial_minimum.gp)

## A finite cutoff for every five-term cyclotomic multiple at six fifths

Keep the same admissibility conditions on $P$ and allow five terms in $CP$. If $M(P)\le6/5$ then $\deg P\le4094$. Above this cutoff the determinant margin is $R_{d^2}(P)>36/25$. The weaker margin $R_{d^2}(P)>129/128$ holds throughout the class, including all remaining degrees $d\ge8$. The exact catalogue at $6/5$ in the finite range has yet to be computed.

The case of at most four terms has already been excluded in degrees at least eight. With exactly five terms the product has positive reciprocity since its central coefficient is nonzero. After normalizing the endpoint coefficients to one it has the form

```math
X^u\left(X^u+X^{-u}+A(X^v+X^{-v})+B\right),
\qquad 0\lt v\lt u,\qquad A,B\in\mathbb Z\setminus\{0\}.
```

If $g=\gcd(u,v)>1$, the host is a polynomial in $X^g$. The full inverse image of each nontorsion root of the normalized polynomial then consists of nontorsion roots of the host. They all belong to $P$ since $C$ is cyclotomic, and distinct members have root-of-unity quotient. Hence $g=1$. The sparse coefficient inequality applied at threshold $6/5$ gives $|A|\le4$ and $|B|\le7$. [Akhtari and Vaaler, Theorem 1.1](https://arxiv.org/abs/1810.12413)

Set $H(U,V)=V+V^{-1}+A(U+U^{-1})+B$. Jensen in $V$ writes its logarithmic Mahler measure as the circle average of $`\mathop{\mathrm{arcosh}}(\max(1,|A\cos t+B/2|))`$. On the semicircle where $A\cos t$ has the sign of $B$, the absolute value is at least $|\cos t|+1/2$. The contribution from the part where $|\cos t|\ge1/2$ therefore gives at least

```math
\frac1\pi\int_0^{\pi/3}\mathop{\mathrm{arcosh}}(1/2+\cos t)\,dt
                        >\frac{\log2}{3}.
```

For the last strict inequality, integrate the chords of the concave integrand through $0,\pi/6,\pi/4,\pi/3$. The exponentials of its first three values exceed $13/5,9/4,15/8$ respectively, and $(39/8)^2(9/4)^3>2^8$. This extends the signed-coefficient lower bound uniformly to every nonzero integral pair $A,B$. [Integral and chord calculation](../2026-12-12/when-a-reciprocal-pentanomial-factorization-is-equivalent-to-a-missing-residue.md#two-bounds-on-the-measure-of-the-entire-pentanomial)

Here is a degree estimate for the specialization $F(X)=H(X^v,X^u)$, uniform in both coefficients. Normalize $H$ and $F$ by their common maximum coefficient magnitude $L=\max(1,|A|,|B|)$. For $t>0$ write $V(t)$ for the probability that $|F|/L\le t$ on the circle, and $U(t)$ for the corresponding probability on the two-dimensional torus for $H$. Both quantities being sampled are bounded by five. Conditional on $X^u=z$, the $u$ values of $X^v$ form an equally spaced grid by coprimality. For fixed $z$ the inequality $|2\mathop{\rm Re} z+2A\cos s+B|\le Lt$ is a union of at most two circular arcs in $s$. On each arc the fraction of grid points differs from its normalized length by at most $1/u$. Averaging over $z$ gives $V(t)-U(t)\le2/u$. [Comparison by sampling the circle fibers](../../research/lehmer-mahler-measure/a-uniform-gap-for-widening-reciprocal-blocks.md)

The one-variable sublevel estimate gives $V(t)\le30t^{1/4}$, independently of $u,v,A,B$. This follows from Theorem 4.6 below with dimension one, five terms and its parameter tending to zero. Write $m=\log M$. Integrating the distribution functions, then splitting at $t=(15u)^{-4}$, gives

~~~math
 m(H)-m(F)
 =\int_0^5\frac{V(t)-U(t)}{t}\,dt
 \le\int_0^5\min(2/u,30t^{1/4})\,\frac{dt}{t}
 =\frac{2}{u}\big(4+\log5+4\log(15u)\big).
~~~

The right side decreases with $u$. At $u=2048$ it is less than $3/64$, since $\log5<2$ and $\log(15\cdot2048)<15\log2<10.5$. The margin above $\log(6/5)$ in the torus estimate exceeds $3/64$ because $\tfrac13\log(125/108)\ge34/699>3/64$. Hence $M(P)\le6/5$ forces $u\le2047$ and $\deg P\le2u\le4094$. The same inequality gives a computable cutoff at every fixed threshold below $2^{1/3}$. [Brunault, Guilloux, Mehrabdollahei and Pengo, Theorem 4.6](https://www.numdam.org/articles/10.5802/aif.3611/)

For the uniform margin throughout this class, Voutier gives $m(P)>\tfrac14(\log\log d/\log d)^3$. On $8\le d\le4096$ the ratio exceeds $1/4$. Indeed $y\mapsto (\log y)/y$ attains its minimum on a compact positive interval at an endpoint, and $d^{1/4}<\log d$ at both $d=8$ and $d=4096$. Thus $m(P)>1/256$ throughout the finite range, and $R_{d^2}(P)\ge M(P)^2>129/128$. [Voutier's effective lower bound](https://arxiv.org/abs/1211.3110)

For the unrestricted problem, let $k(P)$ be the minimum number of nonzero terms among all cyclotomic multiples of $P$, allowing the empty product. A sequence with $M(P)\to1$ must have $k(P)\to\infty$. Indeed Dobrowolski's Theorem 1 bounds the measure of any noncyclotomic integral polynomial with at most $k$ terms away from one by a positive constant depending only on $k$. Apply it to a multiple attaining the minimum. The four-term catalogue and five-term bound above give explicit information near $6/5$ for the first classes. A uniform margin as $k(P)$ grows remains open. [Dobrowolski, Theorem 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=2)
