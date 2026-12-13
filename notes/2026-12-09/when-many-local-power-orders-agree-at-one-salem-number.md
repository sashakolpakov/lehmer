# When many local power orders agree at one Salem number

There is an absolute $c>0$ with the following property. For every sufficiently large $X$ and all integers $L,M\ge 2$ with $LM^2\le c\ln X$, there is a Salem number $\alpha$ of degree $X-O(1)\le d\le 2X+O(1)$ for which
$$
 \mathbf Z_\ell[\alpha^m]=\mathbf Z_\ell[\alpha]
 \qquad(\ell\le L\ \text{prime},\ 1\le m\le M).                         \tag{1}
$$
In fact $\mathbf Z_\ell[\alpha]$ has squarefree reduction at each of these primes. All positive powers of $\alpha$ generate its number field. The construction gives $\alpha\to\vartheta$ as $X\to\infty$, where $\vartheta$ is the real root of $T^3-T-1$. Thus a single source has (1) for all characteristics and strides up to $c_1(\ln d)^{1/3}$. For fixed $L$ the strides can reach $c_L\sqrt{\ln d}$.

## A joint bound for failures of local generation

Let $\gamma$ be an algebraic unit with minimal polynomial $S$ of degree $d$, logarithmic Mahler measure $H$, and $\mathbf Q(\gamma^m)=\mathbf Q(\gamma)$. In $A_\ell=\mathbf F_\ell[T]/\bar S$ put $x=T\bmod\bar S$ and $r_\ell(m)=\dim_{\mathbf F_\ell}\mathbf F_\ell[x^m]$. Then
$$
 \sum_\ell\left(\frac d{r_\ell(m)}-1\right)\ln\ell
 \le \ln d-\frac{\ln|\operatorname{disc}S|}{d}+2m(1-1/d)H.             \tag{2}
$$
To see this, lift the monic minimal polynomial of $x^m$ to a monic integral polynomial $B$ of degree $r=r_\ell(m)$. Then $B(\gamma^m)\in\ell\mathbf Z[\gamma]$. The $d$ expressions $(\gamma^m)^{i\bmod r}B(\gamma^m)^{\lfloor i/r\rfloor}$, $0\le i<d$, form a triangular monic basis of $\mathbf Z[\gamma^m]$. Their determinant gives
$$
 2v_\ell([\mathbf Z[\gamma]:\mathbf Z[\gamma^m]])
 \ge 2\sum_{i=0}^{d-1}\lfloor i/r\rfloor\ge d(d/r-1).
$$
The last difference equals $s(1-s/r)$ for $s=d\bmod r$. Sum over $\ell$ and apply the power-basis discriminant identity and Remak's upper bound to the conjugates of $\gamma^m$. [Power-order discriminant estimate, (1)](../../solved-conjectures/research/lehmer-mahler-measure/ramified-residue-multiplicities-in-prime-power-order-indices.md)

In particular, the $m$ spaces $x^j\mathbf F_\ell[x^m]$, $0\le j<m$, form a direct sum spanning $A_\ell$ precisely when $d=mr_\ell(m)$. They always span and each has dimension $r_\ell(m)$ because $x$ is a unit. Equivalently $\bar S(T)$ is a polynomial in $T^m$: the minimal relation on $x^m$ gives an annihilator of $x$ of degree $mr_\ell(m)$, and conversely a monic relation in $T^m$ bounds $r_\ell(m)$ by $d/m$. Nested exact decompositions at a single prime give an exact decomposition at their product stride, by expanding the direct sums. If the product stride is $b$ and $2H<\ln\ell$, (2) gives $b(\ln\ell-2H)\le \ln d-d^{-1}\ln|\operatorname{disc}S|+\ln\ell$. The construction below makes $r_\ell(m)=d$ at every tested pair.

## A fixed cyclotomic divisor

Write $P=T^3-T-1$, $P^*=1-T^2-T^3$ and $F_D=T^DP-P^*$. Direct multiplication gives
$$
 F_3=T^6-T^4+T^2-1=(T^2-1)(T^4+1),\qquad F_3\mid T^8-1 .
$$
Consequently $F_3\mid F_D$ in $\mathbf Z[T]$ whenever $D\ge3$ and $8\mid D-3$, since $F_D-F_3=T^3P(T)(T^{D-3}-1)$. The referenced Salem construction proves that for all sufficiently large $D$, $F_D$ has exactly one exterior root $\alpha_D$, lying in $(1,\vartheta)$ and tending to $\vartheta$. Its monic minimal polynomial $S_D$ has degree $d_D=D+O(1)$ and every other irreducible factor is cyclotomic. In particular $S_D$ divides $F_D/F_3$ in $\mathbf Z[T]$. Uniqueness of the exterior root also gives $\mathbf Q(\alpha_D^m)=\mathbf Q(\alpha_D)$ for every $m\ge1$. [The Salem factor, the bound on all cyclotomic factors, and the power fields](the-entropy-lost-where-two-binary-blocks-overlap-in-a-salem-relation.md#the-salem-factor-and-its-degree)

Choose $D\equiv3\bmod C$, where
$$
 C=8\prod_{\substack{\ell\le L\\\ell\ \mathrm{prime}}}
       \left(\ell^{\lceil\log_\ell 7\rceil}
                  \prod_{j=1}^{6M}(\ell^j-1)\right).
$$
For every $\ell\le L$, each nonzero element of any field $\mathbf F_{\ell^j}$ with $j\le6M$ has multiplicative order dividing $C$. At each geometric root of $\bar F_3$, the polynomial $T^{D-3}-1$ has multiplicity at least $\ell^{\lceil\log_\ell7\rceil}$: its prime-to-$\ell$ exponent is a multiple of the prime-to-$\ell$ part of $8$, and Frobenius supplies the stated multiplicity. This exceeds $\deg F_3=6$. Hence $\bar F_D$ and $\bar F_3$ have exactly the same multiplicity at each such root, and $\overline{F_D/F_3}$ has no root in common with $\bar F_3$.

## Excluding repeated roots and coincidences under powering

Fix $\ell\le L$ and work over $\overline{\mathbf F}_\ell$. The polynomials $P,P^*$ have no common zero in any characteristic: $P+P^*=-T(T+1)$ and $P(0)=P(-1)=-1$. Every root $a$ of $F_D$ is nonzero and satisfies $a^D=P^*(a)/P(a)$. At a repeated root, differentiating $F_D$ and using $D\equiv3\bmod\ell$ gives
$$
 [(3P+TP')P^*-TP(P^*)'](a)=0.
$$
This polynomial has degree at most six and is nonzero. Its constant term is $-3$ away from characteristic three. In characteristic three divide by $P^2$ and use $P^*/P=-1+T+O(T^2)$ at zero: the result is $-T(P^*/P)'$, with nonzero linear term. Thus $a$ belongs to a field of degree at most six over $\mathbf F_\ell$. The congruence for $D$ gives $a^D=a^3$. It follows that $a$ is a root of $\bar F_3$, whose entire multiplicity has already been removed. This proves that $\overline{F_D/F_3}$ is squarefree.

Suppose two distinct roots of this quotient acquire the same $m$th power, $m\le M$. Write them as $a,\zeta a$ with $\zeta^m=1$, $\zeta\ne1$. The degree of $\zeta$ over $\mathbf F_\ell$ is at most $m$, hence $\zeta^D=\zeta^3$. Eliminating $a^D$ from the two relations for $F_D$ gives
$$
 P^*(\zeta a)P(a)-\zeta^3P^*(a)P(\zeta a)=0.
$$
As a polynomial in $a$ this has degree at most six. If $\zeta^3\ne1$, its constant term is nonzero. If $\zeta^3=1$, divide by $P(a)P(\zeta a)$ near zero and use the same expansion of $P^*/P$: the linear coefficient is $\zeta-1\ne0$. It follows that $a$ lies in an extension of $\mathbf F_\ell(\zeta)$ of degree at most six. Hence $a$ belongs to a field of degree at most $6M$ over $\mathbf F_\ell$. Again $a^D=a^3$, so $a$ is a root of $\bar F_3$, contrary to the coprimality of the quotient.

The geometric roots of $\bar S_D$ are therefore simple and have distinct $m$th powers for all the tested $m$. After extending scalars to $\overline{\mathbf F}_\ell$, interpolation at these $d_D$ distinct values generates the whole residue algebra. Thus $r_\ell(m)=d_D$. The power-basis determinant is a unit at $\ell$, yielding (1) and equality of the corresponding orders modulo every $\ell^a$.

Finally, $\ln C\ll M^2\sum_{\ell\le L,\ \ell\ {\rm prime}}\ln\ell\ll LM^2$ by Chebyshev's estimate and $\ell^{\lceil\log_\ell7\rceil}\le7\ell$. For $c$ small enough the modulus is at most $X$, so the progression contains a $D\in[X,2X]$. This proves the asserted ranges. At a degree-one reduction of any fixed constructed source, natural-width binary support is at most $\exp(n\ln\alpha_D+O_D(\ln(2n)))$ by counting the conjugate-coordinate box. A positive proportion of each sufficiently large prime dyad admits such a reduction with order greater than $\sqrt p$. The archived fixed-source prime estimate applies since $\ln\alpha_D<\ln\vartheta<1/2$. Its prime threshold can depend on $D$. The example shows that an entire growing collection of local power-order comparisons can contribute zero index while the source measure stays below $\sqrt2$. Its limiting logarithmic measure is the positive number $\ln\vartheta$. [Fixed-source prime order and support count](which-primes-can-detect-powers-and-radicals-of-one-small-unit.md)
