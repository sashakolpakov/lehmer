# The residues of the subset-sum period on a fixed real interval

Let $Y_m$ count subset sums of $1,x,\ldots,x^{m-1}$ in $\mathbb F_p$, where $x\ne0$. Write $n=\lceil\log_2p\rceil$, $g=\log(Y_n)/n$, $Q=\log p$, and $a=\delta Q$ with $0<\delta<1$. The inversion period of the capped divisor series has smaller residues than its two terms taken separately. On a fixed interval the leading cancellation can be evaluated with an absolute error independent of the last pole. It leads to a linear iterated-log bound at every high-order multiplier.

## A harmonic sum for a compact interval

Put $c_m=(a-\log Y_m)_+$, $q=e^{2\pi i z}$, and define

~~~math
 L(z)=\sum_{m\ge1}(a-c_m)\frac{q^m}{1-q^m},\qquad
 \Psi(z)=L(z)-z^{-1}L(-1/z).
~~~

The deficits $c_m$ are nonincreasing and vanish once $Y_m\ge p^\delta$. Each reduced positive rational $u/v$ has

~~~math
 2\pi i\,\operatorname{Res}_{z=u/v}\Psi
     =r_v-\frac uv r_u
     =\frac1v\sum_{j\ge1}\frac{c_{vj}-c_{uj}}j,
 \qquad r_v=\sum_{v\mid m}\frac{c_m}{m}.                               \tag{1}
~~~

Use zero residue at a regular point. The divisor Eisenstein period continues holomorphically here, and (1) comes from its finite rational correction. [Period continuation and residues](the-eisenstein-period-and-the-pole-mass-of-ordinary-cyclic-subset-sums.md#the-eisenstein-component-and-the-rational-correction) · [Bettin and Conrey, Theorem 1](https://arxiv.org/pdf/1111.0931#page=6)

Fix $1<b<c<\infty$ and put $I=(b,c]$. Define $\mathcal E_I$ to be the sum of $|2\pi\operatorname{Res}_{u/v}\Psi|^2$ over reduced fractions $u/v\in I$ with $v>n$. Let $\kappa_I=(6/\pi^2)\int_b^c(\log t)^2\,dt$. Then

~~~math
   \mathcal E_I=\kappa_I\sum_{v>n}\frac{c_v^2}{v}
                         +O_I(c_{n+1}^2).                                \tag{2}
~~~

This identity up to bounded error holds for every nonnegative, nonincreasing, finitely supported sequence of deficits. In particular its error does not grow when saturation takes many multiples of $n$.

**Proof.** Express $c_m=\sum_{M\ge m} d_M$ with $d_M=c_M-c_{M+1}\ge0$. An initial segment through $M$ contributes, before the factor $1/v$ in (1),

~~~math
 K_M(u,v)=H_{\lfloor M/v\rfloor}-H_{\lfloor M/u\rfloor},
 \qquad H_j=\sum_{k=1}^j1/k,\quad H_0=0.
~~~

This is zero for $M<v$. If $M\ge v$, it equals $\log(u/v)+O_I(v/M)$ since $H_{\lfloor y\rfloor}=\log y+\gamma+O(1/y)$ for $y\ge1/c$. For two segments $M,N$, put $T=\min(M,N)$. If $T>n$, replacing $K_M K_N$ by $\log^2(u/v)$ in the sum over $n<v\le T$ costs $O_I(1)$ after weighting by $v^{-2}$, since there are $O_I(v)$ numerators and the product error is $O_I(v/T)$. If $T\le n$, the inner product is zero.

For each $v$, Möbius inversion and a Riemann sum with bounded variation give

~~~math
 \sum_{bv<u\le cv,\ (u,v)=1}\log^2(u/v)
       =\varphi(v)\int_b^c\log^2 t\,dt +O_I(\tau(v)),
~~~

where $\tau(v)$ counts divisors. The errors are summable with weights $v^{-2}$. Also $\sum_{v\le z}(\varphi(v)/v^2-(6/\pi^2)/v)=O(1)$ by summing $\varphi(v)/v=\sum_{k\mid v}\mu(k)/k$. Thus the inner product of two segments is $\kappa_I\sum_{n<v\le T}1/v+O_I(1)$ when $T>n$. Multiply by $d_M d_N$ and sum. Only $M,N>n$ incur error and their total weight is $c_{n+1}^2$. This proves (2).

## What a slow multiplier would force

On every sequence with $g\to0$,

~~~math
   \frac{\mathcal E_I}{a^2}\ge\kappa_I\log(1/g)-O_{I,\delta}(1).           \tag{3}
~~~

Indeed $\log Y_m\le (m+n)g$ by cutting into consecutive blocks. For $A=a-ng>0$, $T=A/g$ this gives $c_m\ge A(1-m/T)_+$. Summing its square divided by $m$ above $n$ gives $A^2(\log(T/n)+O(1))$ when $T\ge2n$. Here $A/a=1-O_\delta(g)$ and $\log(T/n)=\log(1/g)+O_\delta(1)$. Formula (2) proves (3). Conversely a uniform bound $g\ge g_0>0$ gives $c_{n+1}=0$ at a sufficiently small fixed $\delta$ and then $\mathcal E_I=0$. Thus, on any family of marks, $\mathcal E_I=O(a^2)$ for some fixed cap exponent is equivalent to uniform exponential growth.

At **every** multiplier with $\operatorname{ord}_p(x)>\sqrt p$, for each fixed $0<\delta<1$,

~~~math
     \mathcal E_I/a^2\le (3\kappa_I+o(1))\log\log\log p.                  \tag{4}
~~~

The disjoint-block bound reaches $p^\delta$ by width $w\ll_\delta QD[\log(2D)]^{\delta/2}$, where $D=(\log Q/\log\log Q)^3$. Hence $\sum_{v>n}c_v^2/v\le a^2(\log^+(w/n)+O(1))$. Substitution in (2) gives (4). A bounded right side at one fixed $I,\delta$ on a density-one set of primes would imply a positive uniform Mahler gap by the high-order scalar-reduction argument. The remaining arithmetic input is the uniform bound on these period residues. [All-prime width](how-many-disjoint-binary-blocks-match-a-larger-digit-alphabet.md) · [Sufficiency on high-order marks](the-eisenstein-period-and-the-pole-mass-of-ordinary-cyclic-subset-sums.md#the-pole-mass-from-large-denominators)

At low orders a divergence of precisely this size occurs. Take $n$ primorial, $2^{n-1}<p<2^n$, $p\equiv1\pmod{2n}$, and every $x$ of order $n$ on the retained primes of the primorial support theorem. Put $\beta=e^{-\gamma}/\log2$ and $L=(\delta/\beta-1/2)_+$. Then

~~~math
     \frac{\mathcal E_I}{Q^2\log\log n}\longrightarrow
                    \frac{\kappa_I\beta^2 L^3}{3}.
~~~

In fact $c_{\lfloor n\exp(u\log\log n)\rfloor}/Q$ tends for each $u>0$ to $\beta(L-u)_+$ uniformly over the retained marks, is bounded by $\delta$, and vanishes for $u>L+1$ eventually. The monotone sum in (2) differs from its logarithmic integral by $O(a^2)$; substitution and dominated convergence prove the claim. These primes have relative proportion tending to one within the stated progressions and intervals. [Primorial support profile](the-pole-energy-above-the-binary-width-at-primorial-orders.md#the-residue-at-a-moving-order)
