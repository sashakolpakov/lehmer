# Coupling degree and entropy in the count of small binary supports

Fix $`C>0`$, put $`n=\lceil C\log p\rceil`$, and let $`N_p(C,\delta)`$ count the elements $`x\in\mathbb F_p^\times`$ of order at least $`(\log_2 p)^2`$ for which the subset sums of $`1,x,\ldots,x^{n-1}`$ take at most $`p^\delta`$ values. Write $`u=\delta/C`$. For $`0\lt\delta\lt1/2`$ and sufficiently small fixed $`u`$, on a density-one set of primes the count obeys

```math
 N_p(C,\delta)\le p^{\Gamma+o(1)},\qquad
 \Gamma=\frac{\delta^2}{8C\{\log(C/\delta)+O(1)\}} .
```

This upper bound applies to all signatures and every eligible multiplier, regardless of doubling. Its leading exponent is a quarter of the one obtained by bounding degree and Mahler measure separately. The prime limit is taken first at fixed $`C,\delta`$, followed by $`u\downarrow0`$. The finite-length packing inequality (5) retains the entire cardinality of a shorter support. For Salem labels (7) gives the absolute factor $`1/3`$, uniformly as the expanding conjugate approaches one. A logarithmic upper bound for some fixed positive exponent, which would imply Lehmer's conjecture, remains open. [Earlier counting theorem and transfer to algebraic units](counting-small-binary-supports-at-a-fixed-positive-exponent.md).

A direct finite-word Shannon entropy estimate already gives the following admissible exponent, with an explicit variational form in (3)–(4):

```math
 \Gamma_{\mathrm{entropy}}=
 \frac{\delta^2}{4C\{\log(C/\delta)+\log(\pi/e)+O(1/\log(C/\delta))\}} .
\tag{1}
```

## An entropy inequality for one algebraic unit

Let $`\alpha`$ be an algebraic unit of degree $`d`$. Let $`S_j(\alpha)`$ be the set of its binary sums and $`U_j=\sum_{i=0}^{j-1} b_i\alpha^i`$, with independent fair digits. Denote the Shannon entropy of $`U_j`$ by $`F_j`$, with natural logarithms and $`F_0=0`$. Its limiting entropy per digit is $`g=\lim_{j\to\infty}F_j/j`$. For every positive integer $`\ell`$ with $`\ell d\le n`$, set $`A_\ell=-\log(4^{-\ell}\binom{2\ell}{\ell})`$. Then

```math
\log |S_n(\alpha)|\ge F_n\ge (n-\ell d)g+d A_\ell .
\tag{2}
```

Indeed, $`F_j-F_{j-1}`$ equals the mutual information of $`b_0`$ and $`U_j`$, since conditioning on $`b_0`$ leaves a translate of $`\alpha U'_{j-1}`$, for an independent copy $`U'_{j-1}`$. Adding the next independent digit contracts mutual information. Thus these increments decrease to their Cesàro limit $`g`$, and $`F_n-F_{\ell d}\ge(n-\ell d)g`$.

On the character torus of the additive group $`\mathbb Z[\alpha]`$, the collision probability of $`U_{\ell d}`$ is the Haar integral of the product of $`\ell d`$ factors $`\cos^2(\pi\theta_i)`$, where $`\theta_i`$ is the character coordinate at $`\alpha^i`$. Partition the powers consecutively into $`\ell`$ blocks of length $`d`$. Each block is an integral basis because multiplication by $`\alpha`$ is an automorphism of $`\mathbb Z[\alpha]`$. The coordinates in one block therefore have independent uniform Haar law. Hölder with exponent $`\ell`$ on the block products bounds the integral by
$`(\int_0^1\cos^{2\ell}(\pi t)\,dt)^d=e^{-d A_\ell}`$. Shannon entropy is at least minus the logarithm of the collision probability by Jensen's inequality. This proves (2).

## Counting the possible minimal polynomials

On a dyadic interval $`X\le p\le2X`$, put $`u_X=\log(2(2X)^\delta)/n=u+O_C(1/\log X)`$. Outside $`X^{2\delta+o(1)}`$ exceptional prime–multiplier pairs, the native lifting theorem gives every eligible multiplier a nontorsion algebraic unit label $`\alpha`$, with $`d\lt n`$, minimal polynomial vanishing at $`x`$ modulo $`p`$, and $`\log|S_n(\alpha)|\le n u_X`$. Its independent-sublists estimate gives $`(d/n)\log(n/d)\le u_X`$ and $`d/n\le u_X/\log 2`$. Thus $`d/n=O(u/\log(1/u))`$ as $`X\to\infty`$ for sufficiently small fixed $`u`$. In particular $`\ell=\lfloor1/u\rfloor`$ satisfies $`\ell d\le n`$. [Native lifting and the degree bound](counting-small-binary-supports-at-a-fixed-positive-exponent.md#bounding-the-degree-and-counting-its-polynomials).

Write $`H=\log M(\alpha)`$. The finite-word maximum-atom bound implies $`g\ge I(H)`$, where $`I(0)=0`$, $`I`$ is increasing, and $`I'(0)=1`$. As $`g\le u_X`$, this first gives $`H=O(u)`$. The fair binary collision comparison then gives $`g\ge H-\frac{113}{2940}H^3-O(H^4)`$. In this second step the zero atom of the difference of two independent words gives the order-two Rényi entropy of a single word. It bounds its Shannon entropy at every length, so the same lower bound passes to $`g`$. In particular $`H\le g(1+O(u^2))`$, uniformly in the degree. [Maximum-atom estimate](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber). [Finite-word collision estimate](biased-binary-differences-and-the-largest-polynomial-residue-class.md).

Set $`A=A_\ell`$ and $`B=A-\ell u`$, positive when $`u`$ is small. Formula (2) gives $`(d/n)(A-\ell g)\le u_X-g`$. Passing to a subsequence where $`g`$ converges if needed, the upper bound for $`dH/n`$ is governed by

```math
\max_{0\le z\le u}\frac{z(u-z)}{A-\ell z}
 =\frac{u^2}{(\sqrt A+\sqrt B)^2},
 \qquad z_{\max}=\frac{u\sqrt A}{\sqrt A+\sqrt B}.
\tag{3}
```

Consequently $`dH/n\le(1+O(u^2))u^2/(\sqrt A+\sqrt B)^2+o_X(1)`$. An explicit alternative, valid without the cubic error, replaces the numerator $`z(u-z)`$ in the maximum by $`I^{-1}(z)(u-z)`$. Here $`I(s)=v\,\mathop{\mathrm{arctanh}}(v)-s`$, $`v=\sqrt{1-e^{-2s}}`$.

For each fixed measure cap strictly between one and the plastic number, Dubickas and Konyagin's Theorem (ii) bounds the number of normalized polynomials of degree $`d`$ by the cap raised to $`d(1/2+o_d(1))`$. To apply it to the product bound, divide the allowed interval of $`H`$ into intervals of fixed width $`\varepsilon`$ and use the upper endpoint of each interval as log cap. This increases $`dH/n`$ by at most $`\varepsilon`$. Bounded degrees give finitely many labels. There are $`O_C(\log X)`$ degrees and at most $`d`$ roots for each polynomial modulo $`p`$. Letting $`\varepsilon\downarrow0`$ proves the upper exponent

```math
\Gamma\le \frac C2(1+O(u^2))
 \frac{u^2}{(\sqrt A+\sqrt B)^2}.
\tag{4}
```

Since $`2\delta\lt1`$, the discarded pairs affect a density-zero set of primes. [Dubickas and Konyagin, *On the number of polynomials of bounded measure*, Theorem (ii), p. 327](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3).

Finally $`A_\ell=\tfrac12\log(\pi\ell)+O(1/\ell)`$ by Stirling. For $`\ell=\lfloor1/u\rfloor`$ this gives $`(\sqrt A+\sqrt B)^2=2\log(\pi/u)-2+O(1/\log(1/u))`$, proving (1). More generally $`\ell\sim c/u`$, for fixed $`c>0`$, gives $`2\log(\pi/u)+2\log c-2c+o(1)`$ in the denominator of (4). Its constant term is maximal at $`c=1`$.

## Packing disjoint translates of an entire shorter support

Write $`r`$ for the smaller of the numbers of conjugates of $`\alpha`$ strictly inside and strictly outside the unit circle, counting both members of a complex pair. Thus $`1\le r\le d/2`$ for a nontorsion unit. Put $`J_0=(1-e^{-2H})/2`$. For all integers $`k\ge m\ge1`$ there is an absolute constant $`C_0`$ such that

```math
 \log |S_{m+k}(\alpha)|
 \ge \log |S_m(\alpha)|+kJ_0
      -C_0r\log(2+mJ_0/r).
\tag{5}
```

This estimate keeps the full cardinality of the first block. The choice of distribution on the other digits can depend on that block.

Replace $`\alpha`$ by its inverse if necessary so that its roots inside the unit circle have total degree $`r`$. Reversing the powers preserves each support size. Its real stable companion $`A`$ satisfies $`|\det A|=a=e^{-H}`$ and $`A A^\mathsf T=I-\Delta^2vv^\mathsf T`$, with $`\Delta=\sqrt{1-a^2}`$ and $`\|v\|=1`$. Take the digit amplitude $`h=a\Delta`$. Let $`W_j`$ be the set of all stable sign sums $`\sum_{i<j} h\varepsilon_i A^iv`$ and $`Z_j`$ its convex hull. Native sign-word equalities give stable equalities because the minimal polynomial annihilates $`A`$. [Stable companion construction](binary-entropy-at-small-mahler-measure.md#stable-companion-and-entropy).

Take a random sign of mean $`\mu`$, set $`D=\varepsilon-\mu`$, and let $`G`$ be an independent standard Gaussian in $`\mathbb R^r`$. At $`y`$ the density of $`AG+hDv`$ divided by the standard Gaussian density is

```math
 a^{-1}e^{-z^2/2}\,\mathbb E\exp(zD-\Delta^2 D^2/2),
 \qquad z=h\langle y,v\rangle/a^2 .
```

Since $`D`$ is centered in an interval of length two, $`\mathbb E e^{zD}\le e^{z^2/2}`$. This follows by differentiating its log moment generating function twice: the variance in each exponentially tilted law is at most one. Also $`|D|\ge1-|\mu|`$. The ratio is therefore at most $`\exp(H-(1-|\mu|)^2J_0)`$. Iterating this bound for independent signs with prescribed means compares the smoothed sum to the standard Gaussian translated to its actual mean.

Fix $`0<\epsilon\le1/2`$ and let $`w_1,\ldots,w_N`$ be a maximal $`\sqrt r`$-separated set in $`\epsilon Z_m`$. Each $`w_j`$ is the mean of a random vector $`Y_j`$ in $`W_k`$: choose sign means in $`[-\epsilon,\epsilon]`$ for the first $`m`$ powers and zero means on the other $`k-m`$ powers. This is possible because $`Z_m`$ is the linear image of the real cube. Choose $`j`$ uniformly, then take the corresponding law of $`Y_j`$; call the resulting vector $`Y`$. The density of $`Y+A^kG`$ is at most

```math
 \exp\!\big(k(H-J_0)+2\epsilon m J_0\big)\frac{C_1^r}{N}.
```

Indeed the Gaussian translates about the $`w_j`$ sum pointwise to at most $`C_1^r`$. The shell of radii $`t\sqrt r`$ to $`(t+1)\sqrt r`$ about any point contains at most $`(2t+3)^r`$ centers by disjoint balls of radius $`\sqrt r/2`$. Summing after multiplication by $`e^{-rt^2/2}`$ gives the stated bound.

Suppose $`Y`$ lies in a given translate of $`A^k(W_m-W_m)`$. Independently, $`\|G\|\le\sqrt{2r}`$ with probability at least one half. On the joint event the smoothed sum lies in a translate of $`A^k(2Z_m+B_r(\sqrt{2r}))`$, where $`B_r(R)`$ denotes the radius-$`R`$ ball. By maximality the $`N`$ balls of radius $`\sqrt r`$ about the selected centers cover $`\epsilon Z_m`$. After scaling they cover $`2Z_m`$ by balls of radius $`2\sqrt r/\epsilon`$. Thus $`2Z_m+B_r(\sqrt{2r})`$ has volume at most $`N(C_2/\epsilon)^r`$, by the Euclidean ball volume bound. The factor $`N`$ cancels the denominator in the smoothed density bound, while $`|\det A|^k=e^{-kH}`$. Each translate of $`A^k(W_m-W_m)`$ consequently has $`Y`$-probability at most $`\exp(-kJ_0+2\epsilon mJ_0)(C_3/\epsilon)^r`$.

Choose a maximal set of centers from $`W_k`$ whose translates of $`A^kW_m`$ are disjoint. The corresponding translates of $`A^k(W_m-W_m)`$ cover $`W_k`$. Thus the number of centers is at least the reciprocal of the last probability bound. Each center gives a disjoint translate of the entire native length-$`m`$ signed support in the native length-$`m+k`$ support. At each length signed and binary supports are related by an invertible affine map. Taking $`\epsilon=\min(1/2,r/(2mJ_0))`$ proves (5).

For $`m=\ell d`$, $`\ell=\lfloor1/u\rfloor`$, the degree bound gives $`2m\le n`$ for all sufficiently small fixed $`u`$ and all sufficiently large $`X`$. The independent-sublists estimate gives $`\log|S_m|\ge d\log(1+\ell)`$. Because $`H=O(u)`$ we have $`mJ_0=O(d)`$, hence $`r\log(2+mJ_0/r)=O(d)`$ uniformly even when $`r/d`$ tends to zero. In (5) with $`k=n-m`$ this yields $`(d/n)(\log(1/u)-O(1))\le u_X-J_0`$. Since $`H=J_0(1+O(u))`$, maximizing $`z(u-z)`$ as above and applying the polynomial count proves the stronger global exponent

```math
 \Gamma\le\frac{\delta^2}{8C\{\log(C/\delta)+O(1)\}} .
\tag{6}
```

Here and in (1) the $`O(1)`$ or smaller errors in denominators describe an upper bound with absolute constants. Formula (6) gains a factor of four in the leading exponent over the separate degree and height estimates for the same multiplier set.

### An absolute packing constant at a real conjugate

Suppose a conjugate of $`\alpha`$ has absolute value $`1<\lambda\le2`$ and is real. The same argument applies to a real conjugate of its inverse. For all $`m,k\ge1`$ one has the sharper finite inequality

```math
 |S_{m+k}(\alpha)|\ge \frac{\lambda^k}{3}\,|S_m(\alpha)|.
\tag{7}
```

For a negative real conjugate, complementing all odd-position bits translates the support to $`S_j(\lambda)`$. The support $`S_j(\lambda)`$ has endpoints $`0`$ and $`D_j=(\lambda^j-1)/(\lambda-1)`$. Its consecutive gaps are at most one. Inductively $`S_{j+1}`$ is the union of $`S_j`$ with its translate by $`\lambda^j`$, and $`\lambda^j\le D_j+1`$ since $`\lambda\le2`$. Take the centers $`\lambda^m S_k(\lambda)`$ in increasing order. Start at zero and repeatedly choose the first center strictly more than $`D_m`$ above the last selected one. Chosen increments are at most $`D_m+\lambda^m`$, and the unused terminal interval has length at most $`D_m`$. The selected translates of $`S_m`$ are disjoint. Their number is at least the maximum of one and
$`\lambda^m D_k/(D_m+\lambda^m)\ge(\lambda^k-1)/\lambda`$, which is at least $`\lambda^k/3`$ after taking that maximum. This proves (7) uniformly as $`\lambda\downarrow1`$.

For Salem labels take $`\lambda=e^H`$. In the same calculation as (3), now $`A=\log(1+\ell)`$, $`B=A-\ell u`$, and the absolute loss $`\log3/n`$ vanishes even when $`H`$ varies with the degree. Choosing $`\ell=\lfloor2/u\rfloor`$ is allowed by the degree bound. The denominator $`(\sqrt A+\sqrt B)^2`$ becomes $`4\log(2/u)-4+O(1/\log(1/u))`$. Thus the Salem-label count has upper exponent

```math
 \Gamma_{\mathrm{Salem}}\le
 \frac{\delta^2}{8C\{\log(C/\delta)+\log(2/e)+O(1/\log(C/\delta))\}} .
\tag{8}
```
