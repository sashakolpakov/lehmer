# How the totient of the order controls joint readings of one binary word

Fix $`C>0`$, take a prime $`p`$, and set $`n=\lceil C\ln p\rceil`$. Choose a nonempty set $`A\subseteq\mathbb F_p^\times`$ of $`k`$ elements of the same multiplicative order $`m`$. Draw one polynomial $`F(T)=\sum_{i=0}^{n-1}\xi_iT^i`$ with independent fair binary digits. Write $`E_A`$ for minus the logarithm of the largest atom of the tuple $`(F(y))_{y\in A}`$. This bounds the logarithm of its support from below. All logarithms below are natural.

For every fixed $`\epsilon>0`$, uniformly at sufficiently large primes and orders $`m\ge n(\ln n)^\epsilon`$,

```math
 E_A\gg_{C,\epsilon}\min\left\{n,\frac{k n^2}{\varphi(m)}\right\}.       \tag{1}
```

At $`m\ge n^2`$ the constant depends only on $`C`$. For one prescribed element $`x`$, if equality at $`x`$ of two binary words implies equality at every $`y\in A`$, then $`E_{\{x\}}\ge E_A`$. In particular $`k\ge\varphi(m)/n`$ such readings suffice for $`\exp(c_C n)`$ distinct ordinary subset sums at $`x`$ in the quadratic order range. For orders comparable to $`n^2`$ and with $`m/\varphi(m)`$ large, this threshold can be smaller than $`n`$ by that factor. The estimate supplies no general lower bound on how many readings a prescribed element determines.

A more local form, useful even when $`m/n`$ grows slowly, is obtained with $`f=m/n\ge 2`$ and $`z=\max(2,f^{1/20})`$. Set $`V_m(z)=\prod_{\ell\mid m,\ \ell\le z}(1-1/\ell)`$, the product over primes. Then

```math
 E_A\gg_C\min\left\{n,\frac{k n}{f V_m(z)}\right\}.                    \tag{2}
```

For a single element, when every prime through $`f^{1/20}`$ divides $`m`$, (2) gives $`E_{\{x\}}\gg_C n\ln(2f)/f`$. The earlier bound under the weaker divisibility condition through $`(\ln f)/3`$ was $`n\ln\ln f/f`$. At $`m\ge n^2`$, (1) for $`k=1`$ is weaker than the available general single-element bound from Dobrowolski. Its gain at that cutoff comes from the simultaneous readings. [Earlier order bounds](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md) · [General single-element bound](../../solved-conjectures/research/lehmer-mahler-measure/three-fixed-block-constructions-for-every-prime-cycle.md#an-unconditional-product-at-logarithmic-width)

## A polynomial with small coefficients vanishing at all primitive roots

For $`m\ge2`$ and real $`z\ge2`$, there is a monic integer polynomial $`G`$ divisible by $`\Phi_m`$, with all roots roots of unity, satisfying the absolute bounds

```math
 \deg G\ll m V_m(z),\qquad \ln\|G\|_1\ll z^8\ln(2z).                  \tag{3}
```

Here $`\|G\|_1`$ is the sum of the absolute values of its coefficients. Partition the prime divisors of $`m`$ through $`z`$ into blocks $`B_j=(z^{2^{-j-1}},z^{2^{-j}}]`$ for $`j\ge0`$. Allow every squarefree product $`d`$ of these primes taking at most $`2j+2`$ from the $`j`$th block. Include $`1`$. Every allowed product satisfies $`d\le z^8`$ because $`\sum_{j\ge0}(2j+2)2^{-j}=8`$. Put

```math
 G(T)=\prod_{d\ {\rm allowed}}(T^{m/d}-1)^{\mu(d)} .
```

To see that this quotient is an integer polynomial, take $`h\mid m`$ and let $`a_j`$ be the number of primes in block $`j`$ dividing $`m/h`$. The exponent of $`\Phi_h`$ is the product over the blocks of $`\sum_{i=0}^{2j+2}(-1)^i\binom{a_j}{i}`$. A factor equals one when $`a_j=0`$, and otherwise equals $`\binom{a_j-1}{2j+2}\ge0`$. At $`h=m`$ the exponent is one.

Dividing the degree by $`m`$ gives the product of the even inclusion-exclusion truncations with prime weights $`1/\ell`$. In block $`j`$ the exact product is $`v_j=\prod_{\ell\in B_j,\ \ell\mid m}(1-1/\ell)`$. Mertens' estimate gives $`\sum_{\ell\in B_j}1/\ell\le B`$ for an absolute $`B`$, since the endpoints are $`\sqrt y,y`$. In particular $`v_j\ge e^{-2B}`$. By the two adjacent Bonferroni inequalities the truncation lies between $`v_j`$ and $`v_j+B^{2j+3}/(2j+3)!`$. The product of these upper bounds is at most an absolute constant times $`\prod_jv_j=V_m(z)`$, because the relative errors are summable. [Mertens' estimates](https://zteitler.github.io/analytic-number-theory-notes/sec-mertens.html)

For the coefficient bound put $`b=\prod_{\ell\mid m,\ \ell\le z}\ell`$. Replacing $`m`$ by $`b`$ in the construction gives a polynomial $`H`$ with $`G(T)=H(T^{m/b})`$ and $`\deg H\ll b`$. On the circle of radius $`e^{-1/b}`$, each factor $`T^{b/d}-1`$ has absolute value between $`1-e^{-1/d}\ge1/(2d)`$ and $`2`$. There are at most $`z^8`$ allowed integers $`d`$. By Cauchy's coefficient estimate,

```math
 \|G\|_1=\|H\|_1
 \le (\deg H+1)e^{\deg H/b}(2z^8)^{z^8}.
```

Since $`\ln(2b)\ll z\ln(2z)`$, this proves (3). As a concrete example take $`m=105`$ and $`z=7`$. The construction gives $`G=(T-1)\Phi_{105}`$ of degree $`49`$.

In particular for every fixed $`\eta>0`$ one can achieve

```math
 \deg G\ll_\eta \varphi(m),\qquad
 \ln\|G\|_1\ll_\eta (\ln(2m))^\eta.                                    \tag{4}
```

Choose $`z=\max(2,(\ln(2m))^{\min(\eta,1)/10})`$. The reciprocal sum of primes between $`z`$ and $`\ln(2m)`$ is bounded in terms of $`\eta`$ by Mertens' theorem. There are at most $`\ln m/\ln\ln(2m)`$ prime divisors of $`m`$ beyond $`\ln(2m)`$. Their reciprocal sum is bounded as well. Thus $`m V_m(z)\ll_\eta\varphi(m)`$, and (3) gives (4).

## How the number of readings enters the determinant

Write $`E=E_A`$ and $`L=\ln p`$. It suffices to consider $`E/n`$ smaller than a constant depending on $`C`$. For every $`y\in A`$, its scalar peak exponent is at most $`E`$. Use the scalar lifting proof with the *same* upper bound $`\delta=E/L`$ and logarithmic slope cutoff $`w=(\ln2)/(8\delta)`$ for all $`y`$. Its plateau argument excludes zero projected rank by comparing the scalar exponent at a width between $`n`$ and $`2n`$ with $`3E`$. The requisite upper bound at that width is at most twice the scalar exponent at width $`n`$, hence at most $`2E`$. The bounds hold uniformly as $`\delta`$ tends to zero. This gives for each $`y`$ a monic irreducible unit polynomial $`P_y`$ vanishing at $`y`$ modulo $`p`$. The scalar low subspace at its plateau consists of multiples of $`P_y`$. A cyclotomic label would have conductor divisible by $`m`$, since its reduction has order $`m`$. The finite cyclotomic prefix estimate then gives scalar native peak exponent $`\gg n`$ for $`m\ge 2n`$, whereas the lift bounds it by $`2E`$. Thus all selected labels are nontorsion. [Observed-atom lifting and torsion estimate](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

Put $`D=\mathop{\mathrm{lcm}}_{y\in A}P_y`$. The joint integral congruence lattice at width $`n`$ embeds by padding with zeros in each scalar plateau lattice. Its low subspace at cutoff $`w`$ maps into each scalar low subspace. Indeed projecting an image off the latter would otherwise give a positive-rank sublattice of determinant greater than $`e^{wj}`$ in rank $`j`$, while the corresponding quotient of the low lattice has determinant at most $`e^{wj}`$ and projection is a contraction. All joint low vectors therefore represent multiples of $`D`$.

The joint projection has rank at most $`n`$. The Gaussian lattice count bounds the number of projected words in each joint modular fiber by $`\exp(nK(1+w)e^{-2w})`$, with $`K`$ absolute and independent of $`k`$. Each projected value fixes the residue modulo $`D`$. For small $`E/n`$ the exponent is at most $`E`$, since $`w\asymp_C n/E`$. Splitting the largest joint fiber by its remainders therefore gives a native peak of probability at least $`e^{-2E}`$. The first $`\min(n,\deg D)`$ powers are independent modulo $`D`$. Also, for every monic unit polynomial the native peak is at most $`e^{-n I(\ln M(D))}`$, where $`I`$ is increasing and $`I(h)/h\to1`$ as $`h\downarrow0`$. This bound includes reducible polynomials. Consequently

```math
 \deg D\ll E,\qquad \ln M(D)\ll E/n .                                  \tag{5}
```

[Joint lattice projection](../../solved-conjectures/research/lehmer-mahler-measure/simultaneous-lifting-of-binary-subset-sums-on-every-mask.md#one-projection-for-the-whole-tuple) · [Native peak estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Multiplication by $`G`$ on $`\mathbb Z[T]/(D)`$ has nonzero integral determinant, since $`D`$ and $`G`$ have disjoint complex roots. Modulo $`p`$, evaluation of the quotient at the distinct elements of $`A`$ maps onto $`\mathbb F_p^k`$ by polynomial interpolation. The image of multiplication by $`G`$ maps to zero there. Hence at least $`k`$ Smith invariant factors are divisible by $`p`$. Taking the product over the complex roots of $`D`$ and applying (5) proves

```math
 k\ln p\ \le\ \ln|\mathop{\mathrm{Res}}(D,G)|
 \ \le\ (\deg D)\ln\|G\|_1+(\deg G)\ln M(D)
 \ \ll\ E\big(\ln\|G\|_1+(\deg G)/n\big).                              \tag{6}
```

For (2) take $`G`$ from (3) at the indicated $`z`$. Mertens' bound $`V_m(z)\gg1/\ln(2z)`$ gives $`z^8\ln(2z)\ll fV_m(z)`$ for all $`f\ge2`$. For (1) use (4) with $`\eta=\min(1,\epsilon)/3`$. If $`m\le n^2`$, then $`\varphi(m)/n\gg (\ln n)^\epsilon/\ln\ln(3n)`$ dominates $`(\ln(2m))^\eta`$. If $`m>n^2`$, use $`\varphi(m)/n\gg\sqrt m/\ln\ln(3m)`$. These comparisons in (6) give the assertions.

At the quadratic cutoff one can also use $`G=\Phi_m`$ directly. The product formula over squarefree divisors and Cauchy's bound on the circle of radius $`e^{-1/m}`$ give $`\ln\|\Phi_m\|_1\ll 2^{\omega(m)}\ln(2m)=m^{o(1)}`$, where $`\omega(m)`$ counts distinct prime divisors. This is absorbed by $`\varphi(m)/n`$ for $`m\ge n^2`$. The block construction in (3) allows the same argument much closer to logarithmic order.
