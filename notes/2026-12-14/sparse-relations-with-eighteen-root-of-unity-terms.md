# Sparse relations with eighteen root-of-unity terms

Let $x$ be a nontorsion algebraic unit and $h(x)$ its absolute logarithmic Weil height. Suppose $Q(x)=0$, where $Q$ is a nonzero Laurent polynomial that is a sum of at most eighteen monomials with roots of unity as coefficients. Exponents may repeat, and the coefficients may have arbitrary orders. If the exponents lie in an interval of length $N$, then

```math
                              N h(x)>10^{-10}.                       \tag{1}
```

For a six-term reciprocal pair of trinomials, (1) identifies exactly which rotations of a root can occur at small Mahler measure. The numerical bound uses the integrality of the sum of the phases at each exponent. Earlier results allow arbitrary coefficients in a cyclotomic field. [Cyclotomic coefficient rank bound](the-rank-of-original-powers-over-cyclotomic-coefficient-fields.md)

## A signed angular sum

First let $y$ be a nontorsion algebraic unit with $h=h(y)\le10^{-10}$, and let $b$ be its degree. Then $b>10^7$. For $b\ge3$, Voutier gives $h>(\ln\ln b/\ln b)^3/(4b)$. For $3\le b<16$, use $\ln\ln3>1/12$ and $\ln16<3$. From $16$ to $10^7$ the bound decreases, and at the upper endpoint $\ln\ln(10^7)>2.7$ and $\ln(10^7)<16.2$ give a lower bound greater than $10^{-10}$. Rational units are torsion. A nontorsion quadratic unit has a real conjugate of modulus at least the golden ratio, by its integral trace and norm $\pm1$. [Voutier, *An effective lower bound for the height of algebraic numbers*, main theorem](https://doi.org/10.4064/aa-74-1-81-95)

Write $z_i$ for the distinct conjugates of $y$, $M_i=\max(1,|z_i|)$, $u_i=z_i/|z_i|$, $w_i=z_i/M_i^2$ and $\rho=1-1/b$. The radial comparison $|z_i-z_j|\le M_iM_j|1-w_i\overline{w_j}|$ and the nonzero integral discriminant give

```math
       \sum_{i\ne j}-\ln|1-w_i\overline{w_j}|\le2b(b-1)h .
```

For $|v|\le1$, the inequality $`|1-\rho v|\ge\sqrt\rho\,|1-v|`$ bounds the cost of smoothing each off-diagonal term by $-\tfrac12\ln\rho$. Each smoothed diagonal costs at most $\ln b$. Expanding the logarithm, the sum over all ordered pairs is $\sum_{j\ge1}(\rho^j/j)|\sum_i w_i^j|^2$. Retain $j=1$ and use $-(1-1/b)\ln(1-1/b)\le1/b$. Replacing the mean of the $w_i$ by the mean of the $u_i$ costs at most $b^{-1}\sum_i|\ln|z_i||=2h$. It follows that

```math
 \left|\frac1b\sum_i u_i\right|
 \le 2h+\sqrt{\frac{2h+(1+\ln b)/b}{1-1/b}}<\frac1{700}.           \tag{2}
```

The last bound uses $b>10^7$ and the decrease of $(1+\ln b)/b$. Averaging over any larger number field gives the same value because each embedding occurs equally often. [Discriminant estimate for an angular coefficient](../../research/lehmer-mahler-measure/a-coefficient-correlation-bound-for-every-multiple-of-a-small-measure-factor.md#one-angular-coefficient-at-the-degree-of-the-actual-power)

Shift the exponents of $Q$ into $[0,N]$ and write its terms as $\xi_i T^{b_i}$, $1\le i\le k\le18$. Average over the embeddings $\sigma$ of a number field containing the coefficients and $x$. At each embedding write $\sigma x=ru$, with $r>0$ and $|u|=1$, and set $S=\sum_i\sigma(\xi_i)u^{b_i}$. Comparing with $\sigma Q(x)=0$, dividing the latter by $\max(1,r)^N$, gives

```math
       |S|\le k\min(1,N|\ln r|),\qquad
       \mathbb E|S|^2\le 2k^2Nh(x).
```

In the expansion of the mean square, the total from pairs with equal exponents is
$\sum_t\mathbb E|\sigma(\sum_{b_i=t}\xi_i)|^2\ge1$. Indeed at least one coefficient after collection is a nonzero algebraic integer, so its mean square is at least one by its norm and the arithmetic-geometric mean inequality. For $b_i\ne b_j$ the term is the mean of the phases of the conjugates of $(\xi_i/\xi_j)x^{b_i-b_j}$. This is a nontorsion unit of height at most $Nh(x)$. If $Nh(x)\le10^{-10}$, (2) gives $\mathbb E|S|^2\ge1-k(k-1)/700>1/2$, whereas $2k^2Nh(x)<1/2$. This proves (1).

## The rotations of a root of a six-term return

Let $A=1+cT^a+eT^D$, where $0<a<D$ and $`c,e\in\{-1,1\}`$. Assume $A$ is nonreciprocal up to sign, put $`A^*=T^D A(1/T)`$, and let $`W=A+\sigma T^m A^*`$ with $`\sigma\in\{-1,1\}`$ and $m>D$. Set $g=\gcd(a,D,m)$. For a nontorsion root $x$ of $W$, put $H=[\mathbb Q(x):\mathbb Q]h(x)=\ln M(x)$. If $H\le1/(2\cdot10^9)$, then

```math
 \{\zeta:\zeta\text{ is a root of unity and }W(\zeta x)=0\}
                              =\{\zeta:\zeta^g=1\}.                  \tag{3}
```

In particular, if $g=1$, all positive powers of $x$ generate $\mathbb Q(x)$. Statement (3) also tests rotations belonging to different irreducible factors of $W$.

To prove it, put $`B=eA^*=1+ceT^{D-a}+eT^D`$. Common nonzero roots of $A,B$ are torsion by their nonzero difference $c(T^a-eT^{D-a})$. Thus $x^m=-\sigma e A(x)/B(x)$. The two evaluations give the projective height bound $mh(x)\le D h(x)+\ln3$. Indeed at each finite place the two moduli are at most $\max(1,|x|)^D$, and an archimedean place costs an additional factor of three.

If $W(\zeta x)=0$, cross-multiplication gives $Q(x)=0$ with

```math
 Q(T)=A(\zeta T)B(T)-\zeta^m A(T)B(\zeta T).
```

Its two products contribute at most eighteen root-of-unity terms in $[0,2D]$. If $Q$ is identically zero, its constant coefficient gives $\zeta^m=1$. When $a\ne D-a$, the coefficients at $a,D-a$ then force $\zeta^a=\zeta^{D-a}=1$ because products of two nonconstant terms start in degree $D$. When $a=D-a$, nonreciprocity forces $e=-1$, and the coefficient at $a$ gives $2c(\zeta^a-1)=0$. These conditions are exactly $\zeta^g=1$, which conversely preserves every term of $W$. [Rational identity for two roots of one section](../../research/lehmer-mahler-measure/simple-factors-and-joint-conjugate-distribution-in-the-six-term-family.md#a-bound-on-multiplicative-relations)

If $Q$ is nonzero, (1) yields $2Dh(x)>10^{-10}$, so $m/D<1+2\cdot10^{10}\ln3<2.2\cdot10^{10}$. Write $r=1+m/D$. The bound for an individual factor of this six-term polynomial gives $H>1/(2000\sqrt{r\ln(2r)})$. Since $r<2.21\cdot10^{10}$ and $\ln(2r)<25$, this exceeds $1/(2\cdot10^9)$. This proves (3), including at the earlier cutoff $M(x)\le1+0.31/(70\cdot12!)$. [Six-term bound (4)](how-wide-a-six-term-return-must-be-for-a-small-mahler-factor.md#five-and-six-terms)

For general $g$, let $\beta=x^g$. Two conjugates of $x$ have a root-of-unity quotient precisely when their $`g`$th powers coincide, by applying (3) to either conjugate. Thus distinct conjugates of $\beta$ have distinct powers at every positive exponent, and $\mathbb Q(\beta^j)=\mathbb Q(\beta)$ for every $j\ge1$. Put $t=[\mathbb Q(x):\mathbb Q(\beta)]$ and $\eta=N_{\mathbb Q(x)/\mathbb Q(\beta)}x$. Its $t$ factors all differ from $x$ by $`g`$th roots of unity, giving $\eta^g=\beta^t$ and $h(\eta)=t h(x)$. Every positive power of $\eta$ consequently generates $\mathbb Q(\beta)$ and $\ln M(\eta)=H$. The case of a single small factor whose conjugates already have distinct powers remains open.
