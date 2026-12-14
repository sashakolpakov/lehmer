# A binary return to a reversed polynomial bounds every signing of a Salem support

Every monic signed polynomial obtained by changing any interior signs of

```math
             X^{212}+X^{211}-\sum_{j=3}^{209}X^j+X+1
```

has Mahler measure greater than $3^{1/15}$. This includes all $2^{105}$ reciprocal signings and the displayed Salem polynomial. At every width $a$, at least $a/35$ original positions have distinct subset sums under the marked-factor transfer. The estimate comes from the joint size of two integer resultants. [Irreducible binary support and exact Salem certificate](how-many-small-irreducible-polynomials-can-share-one-exceptional-binary-mask.md) · [Selection and transfer at every width](../2026-12-13/a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers)

## A finite inequality with an auxiliary polynomial of growing degree

Let $P$ be a monic irreducible nontorsion unit polynomial of degree $d$, $H=\ln M(P)$, and let $A$ be a monic integer polynomial of degree $k$ with reversal $`A^*(X)=X^k A(1/X)`$. For $m\ge1$ put $U=X^m A$, $`V=A^*`$. Reduce coefficients modulo two and set

```math
 y=\frac{\deg\gcd(\bar P,\bar U-\bar V)}{d},
 \qquad D(y)=\frac14\ln\frac{16^y+4^y}{4}.
```

If $P$ is coprime over $\mathbb Q$ to $U^4-V^4$, then

```math
   mH\ \ge\ d\big(D(y)-\ln M(A)\big)-k\ln\|P\|_\infty,             \tag{1}
```

where the norm is the supremum on the unit circle. Thus signed polynomials $P$ have a uniform positive gap whenever $m\le Cd$, $k\ln(d+1)=o(d)$, and $D(y)-\ln M(A)\ge\delta>0$ along such a family. More precisely $\liminf H\ge\delta/C$. Both the number of terms and the coefficients of $A$ may grow. The fixed-sparsity theorem already gives qualitative positivity for the fixed cubic below. Formula (1) gives a numerical improvement for that support and permits unbounded auxiliary degree and support when its error is small. [The bounded-sparsity theorem and its constants](../2026-12-13/a-uniform-fraction-from-a-sparse-polynomial-modulo-any-prime.md)

Write $r=dy$. Multiplication by $U-V$ on $\mathbb F_2[X]/\bar P$ has nullity $r$. The same holds for $U+V$, and the nullity for $U^2+V^2$ is at least $r$ since it reduces to $(U-V)^2$. Each corresponding integral determinant is divisible by $2^r$, by Smith normal form. Hence the nonzero absolute resultants $`R_-=|\mathrm{Res}(P,U^2-V^2)|`$ and $`R_+=|\mathrm{Res}(P,U^2+V^2)|`$ are at least $2^{2r}$ and $2^r$ respectively. At each root $z_i$ put $`c_i=\max(|U(z_i)|,|V(z_i)|)`$. The sum of the squares of the two absolute evaluations is at most $4c_i^4$ by the parallelogram identity. Hölder's inequality gives

```math
             R_-^{2/d}+R_+^{2/d}\le4\Big(\prod_i c_i\Big)^{4/d},
 \qquad      dD(y)\le mH+\sum_i\ln\max(|A(z_i)|,|A^*(z_i)|).
```

Taking $A=1$ recovers the corresponding cyclic resultant bound. [Two cyclic resultants](two-cyclic-resultants-bound-the-real-salem-pair.md#separating-the-two-real-roots)

For a complex number $z$, write $b(z)=z$ if $`|z|\le1`$, and $b(z)=1/\bar z$ otherwise. Directly comparing the squared distances gives

```math
 \max(|z-\beta|,|1-\bar\beta z|)
 =\max(1,|z|)\max(1,|\beta|)\,|1-\overline{b(z)}b(\beta)|.
```

Let $G(w)=\prod_i(1-\overline{b(z_i)}w)$. On the unit circle, $`|G|=|P|/M(P)`$. Multiply the last identity over every root $\beta$ of $A$, with multiplicity. Complex conjugation permutes the roots of $A$, so this product of maxima bounds the maximum of $`|A(z)|`$ and $`|A^*(z)|`$. Multiplying over $z_i$ gives

```math
 \prod_i\max(|A(z_i)|,|A^*(z_i)|)
 \ \le\ M(P)^k M(A)^d\prod_{A(\beta)=0}|G(b(\beta))|.
```

The maximum modulus principle bounds each evaluation by $`\|P\|_\infty/M(P)`$, proving (1). When $A$ has no root on the unit circle one can replace the entire error $`k\ln\|P\|_\infty`$ in (1) by

```math
      k\ln\|P\|_2-\frac12\sum_{A(\beta)=0}\ln(1-|b(\beta)|^2).   \tag{2}
```

Indeed $`\|G\|_2=\|P\|_2/M(P)`$ for normalized Haar measure, and Cauchy–Schwarz on the Taylor coefficients gives $`|G(w)|\le \|G\|_2/\sqrt{1-|w|^2}`$. Either estimate applies directly to non-signed $P$ when its indicated norm is known.

## Growing auxiliary degree for a marked factor with arbitrary coefficients

Keep the coprimality hypothesis, set $t=e^{-1/d}$, and define for a monic squarefree integer polynomial $W$ of positive degree $n$
```math
 E(W)=n\ln\frac1{1-t}+2(n-1)\ln M(W)+\frac{n(n-1)}{2d}.
```
For squarefree $A$ of degree $k\ge1$, an alternative to (1) is
```math
 (m+k)H\ \ge\ d\big(D(y)-\ln M(A)\big)
                   -\frac k2-\sqrt{E(P)E(A)}.                       \tag{3}
```
In particular if $m\le Cd$, $D(y)-\ln M(A)\ge\delta>0$ and $k=o(d/(\ln d)^2)$, then $\liminf H\ge\delta/C$ as $d\to\infty$. This applies to an individual marked irreducible factor of a signed collision even when its coefficients are arbitrarily large.

For each $j\ge1$ let $S_j(W)=\sum_{W(v)=0}b(v)^j$, counting the roots of the indicated polynomial before folding. Expanding the logarithm at $t$ gives
```math
 \sum_{j\ge1}\frac{t^j}{j}|S_j(W)|^2
 =-\sum_{u,v}\ln|1-t\overline{b(u)}b(v)|\ \le\ E(W).
```
For the diagonal terms use $`|1-t\overline{b(u)}b(u)|\ge1-t`$. For distinct roots use $`|1-tw|\ge\sqrt t\,|1-w|`$ on the closed disk and the distance identity above, which gives $`|1-\overline{b(u)}b(v)|\ge |u-v|/(\max(1,|u|)\max(1,|v|))`$. The ordered product of the unsmoothed numerators is $`|\mathrm{disc}(W)|\ge1`$, while the product of denominators is $M(W)^{2(n-1)}$. This accounts also for distinct reciprocal conjugates whose folded points coincide inside the disk. [Folded discriminant bound](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md#fold-the-roots-outside-a-variable-circle)

Apply the same smoothing to the $dk$ pairs with $P(z)=A(v)=0$. Taking the real part of the logarithmic expansion, then Cauchy–Schwarz on the two moment sequences, gives
```math
 \sum_{z,v}\ln|1-\overline{b(z)}b(v)|
 \le\frac k2-
     \Re\sum_{j\ge1}\frac{t^j}{j}\overline{S_j(P)}S_j(A)
 \le\frac k2+\sqrt{E(P)E(A)}.
```
Together with the product estimate preceding (2) this proves (3). To deduce the limit bound, it suffices to consider subsequences with bounded $H$. Since $D(y)\le D(1)$, the measure of $A$ is also bounded. Thus $E(P)=O(d\ln(2d))$ and $E(A)=O(k\ln(2d))$ in this range, giving an error $o(d)$ in (3).

For a seed with maximal irreducible factor multiplicity $b$, write $A=A_1\cdots A_b$, where $A_i$ is the product, once each, of factors occurring with multiplicity at least $i$. Each layer is monic, integral and squarefree. Splitting the cross sum over the layers replaces $\sqrt{E(P)E(A)}$ by $\sqrt{E(P)}\sum_i\sqrt{E(A_i)}$. If $bk=o(d/(\ln d)^2)$, Cauchy–Schwarz in the layer degrees gives the same limit bound. The modular gcd throughout still counts its full multiplicities.

## Every signing in the cubic case

Take $A=X^3-X-1$. More generally than the opening example, suppose the nontorsion irreducible $P$ above is signed, $d\ge212$, $m\le d$, and $\bar P\mid\bar U-\bar V$. Then $M(P)>3^{1/15}$. Since this binary polynomial has degree $m+3$, the hypotheses force $m\ge209$. The unique real root of $A$ lies at $33/25<\theta<53/40$ by evaluation and the negative discriminant. The other two roots have modulus $\theta^{-1/2}<7/8$. Thus $M(A)=\theta$ and

```math
 \prod_{A(\beta)=0}(1-|b(\beta)|^2)^{-1/2}
 \ <\ (1-(25/33)^2)^{-1/2}(1-(7/8)^2)^{-1}<7.
```

If $P$ is coprime to $U^4-V^4$, (2), $D(1)=\ln(5)/4$, and $`\|P\|_2\le\sqrt{d+1}`$ give

```math
 H\ge\frac{\ln 5}{4}-\ln(53/40)-\frac{3\ln(d+1)}{2d}-\frac{\ln7}{d}
 >(\ln3)/15.
```

The numerator before division by $m$ is positive at $d=212$. Both losses decrease with $d$, and the last comparison there is the integer test below.

For the remaining case there is a conjugate outside the circle by Kronecker's theorem. It is a zero of $`X^m A-\omega A^*`$ for $`\omega\in\{1,-1,i,-i\}`$. On the unit circle $`z^m A(z)/A^*(z)`$ has modulus one and winding number $m+2-1=m+1$ by the argument principle. Each such $\omega$ therefore has at least $m+1$ distinct preimages on the circle, as is seen by lifting its argument through one full turn. Each polynomial $`X^m A-\omega A^*`$ has degree $m+3$ and its off-circle roots pair under $z\mapsto1/\bar z$. It has at most one exterior root. On $`|z-\theta|=1/10`$ one has $`61/50<|z|<3/2`$, hence $`|A(z)|>(1/10)(61/50-7/8)^2>1/90`$, and $`|A^*(z)|<7`$. Since $(61/50)^{209}>630$, Rouché's theorem places the exterior root in this disk. Its modulus exceeds $61/50>3^{1/15}$.

In degree $212$ the binary polynomial in the opening divides $`X^{210}\bar A-\bar A^*`$ and is irreducible. Every signing with these endpoints is thus irreducible. To exclude torsion uniformly, suppose a cyclotomic polynomial $\Phi_n$ of degree $212$ had this irreducible reduction. Write $n=2^s v$ with $v$ odd. Reduction of $\Phi_n$ has repeated factors if $s\ge2$, so $s\le1$ and $\varphi(v)=212$. Every prime $p\mid v$ has $p-1\mid212$, leaving only $3,5,107$. None of these primes divides $212$, so $v$ is squarefree. The only product of their totients equal to $212$ is $2\cdot106$, forcing $v=3\cdot107$. But $2^{106}\equiv1\pmod v$. Hence every irreducible binary factor of $X^v-1$, including the reduction in question, has degree dividing $106$. This excludes the entire cyclotomic case.

For the original positions apply the linked extraction inequality at $k=15$. Since $15H>\ln3$, its bracket is at least $1/2-e^{-2}\sqrt{(\ln2)/2}>5/12$. The last comparison follows from $e^4>72\ln2$, using $e^2>36/5$ and $\ln2<7/10$. Dividing by $15$ retains at least $a/36$ positions. At a prime this conclusion uses the marked-factor transfer on the original prefix.

For the displayed support itself $m=210$, $`\|P\|_2^2=211`$ for every signing, and the product in (2) before taking its logarithm is bounded by $13/2$. Indeed the product of the three factors $(1-|b(\beta)|^2)^{-1/2}$ has square at most $1/((1-(25/33)^2)(1-25/33)^2)<169/4$. The same calculation gives $M(P)^{28}>163/20$, including the fourth-root-of-unity cases by $|z|>61/50$. The bracket in the extraction inequality at $k=14$ now exceeds $2/5$, since $(\ln2)\exp[-(163/20-1)/2]<1/50$. This proves the sharper $a/35$ for the whole support.

```python
from fractions import Fraction as F

assert F(1, 1) / ((1-F(25,33)**2)*(1-F(7,8)**2)**2) < 49
assert 53**3 - 53*40**2 - 40**3 == 77
assert 5**1590 * 40**6360 > 53**6360 * 213**45 * 7**30 * 3**424
assert 61**209 > 630 * 50**209
assert 61**15 > 3 * 50**15
assert pow(2, 106, 3*107) == 1
assert 1 / ((1 - F(25,33)**2) * (1 - F(25,33))**2) < F(169,4)
assert 4 * 5**106 * 40**424 * 20**15 > 53**424 * 211**3 * 13**2 * 163**15
assert F(61,50)**28 > F(163,20)
```

A general application requires a suitable binary return and a sufficiently small auxiliary measure. The cubic argument handles its exact fourth-root-of-unity exceptions; for an arbitrary growing $A$, formula (1) requires the stated rational coprimality check.
