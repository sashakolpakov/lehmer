# Binary occupancy in one positive measure interval would imply a Mahler gap

A degree-uniform lower bound on the occupied fraction at width $`2d`$ for units in a single prescribed positive interval of logarithmic Mahler measures would imply Lehmer’s conjecture. Equation (5) gives the gap explicitly. The proof uses the integer congruence between the two powered minimal polynomials and counts actual order points in the binary zonotopes.

Let $`\alpha`$ be a nontorsion algebraic unit of degree $`d`$ such that every positive power generates $`\mathbb Q(\alpha)`$. Write $`P_j`$ for the monic minimal polynomial of $`\alpha^j`$ and $`H=\ln M(\alpha)`$. Thus $`\ln M(P_j)=jH`$. In the power basis of $`O_j=\mathbb Z[\alpha^j]`$ let $`S_j`$ be the binary subset sums of the first $`2d`$ powers starting at exponent zero. Put $`K_j=|O_j\cap\mathrm{conv}(S_j)|`$ and $`L_j=d^{-1}\ln(K_j/|S_j|)`$. Each source uses its own order and power basis.

For a prime $`p`$ and integers $`s,a\ge1`$ take $`i=ap^{s-1}`$ and $`j=ap^s`$. Then
```math
 K_iK_j\ \ge\ |\mathrm{Res}(P_i,P_j)|\ \ge\ p^{sd},
 \qquad L_i+L_j\ge s\ln p-4\ln 2.                                  \tag{1}
```
For small $`H`$ choose a prime $`p\asymp H^{-1/2}`$ by Bertrand's postulate. Both $`\alpha`$ and $`\alpha^p`$ have logarithmic measure tending to zero with $`H`$, and at least one has occupied fraction at most $`(4/\sqrt p)^d`$ at width $`2d`$.

## The integral joint remainder map

The polynomial $`P_{ap^s}`$ agrees with $`P_{ap^{s-1}}`$ coefficientwise modulo $`p^s`$. Each coefficient of $`P_{ap^s}`$ is, up to sign, the trace of the $`p^s`$th power of an integer matrix $`B`$, the corresponding exterior power of the companion matrix raised to $`a`$. The power-degree hypothesis identifies the characteristic and minimal polynomials. In the trace expansion of $`B^{p^s}`$ an orbit of closed index words under rotation with least period $`p^b`$ contributes $`p^b w^{p^{s-b}}`$ for its primitive integer weight $`w`$. Orbits with $`b=s`$ contribute zero modulo $`p^s`$. Each shorter orbit occurs at the preceding level, and $`w^{p^v}\equiv w^{p^{v-1}}\pmod{p^v}`$ for every integer $`w`$ and $`v\ge1`$. This proves the congruence for every prime. [Prime-power coefficient congruence](../research/lehmer-mahler-measure/primitive-units-in-salem-boyd-families.md#a-bound-on-each-prime-power-in-the-index).

Let $`A(P)`$ send the coefficients of polynomials of degree below $`2d`$ to the $`d`$ coefficients of their remainder modulo the monic degree-$`d`$ polynomial $`P`$. Stack $`A(P_i)`$ above $`A(P_j)`$ to form a square integer matrix $`J`$. Its two row blocks agree modulo $`p^s`$ by monic division, so $`p^{sd}\mid\det J`$. Its determinant has absolute value $`|\mathrm{Res}(P_i,P_j)|`$. Indeed the domain has a unimodular basis consisting of the first $`d`$ monomials and their products by $`P_i`$. In this basis the diagonal blocks are the identity and multiplication by $`P_i`$ modulo $`P_j`$, and the upper right block vanishes. The latter diagonal block has determinant $`\prod_{P_j(z)=0}P_i(z)`$. The irreducibles are distinct since their logarithmic measures are $`iH`$ and $`jH`$.

The parallelotope $`J[0,1]^{2d}`$ lies in the product of the two binary zonotopes. Its half-open version has one lattice point from each coset of $`J\mathbb Z^{2d}`$ in $`\mathbb Z^{2d}`$. This proves the bound on $`K_iK_j`$. Each binary support has at most $`2^{2d}`$ points, giving (1).

There is also a finite convolution determinant certificate. Write $`T(P)`$ for the $`2d`$ by $`d`$ matrix of coefficient columns of the first $`d`$ monomial multiples of $`P`$, and $`D(P)=\det(T(P)^*T(P))`$. The square matrix formed by adjoining $`T(P_i)`$ to $`T(P_j)`$ is a Sylvester matrix. Orthogonal projection of the second block onto the complement of the first gives
```math
 D(P_i)D(P_j)\ge |\mathrm{Res}(P_i,P_j)|^2\ge p^{2sd}.              \tag{2}
```
For a single source $`K_j\ge\sqrt{D(P_j)/\binom{2d}{d}}`$. The maximal minors of $`T(P_j)`$ agree in absolute value with the complementary maximal minors of $`A(P_j)`$. Their spaces are orthogonal complements, and the complementary power-basis and monic triangular minors both have determinant one. Cauchy–Binet bounds the largest full power minor from below, and its integer parallelotope lies in the zonotope. In particular $`D(P_i)\le e^{Cd}`$ forces $`D(P_j)\ge(p^{2s}e^{-C})^d`$ for every indicated successor. [Individual power-minor estimate](../research/lehmer-mahler-measure/neutral-conjugate-separation-and-finite-salem-volume.md#lattice-points-and-the-measure).

## Two fixed positive height intervals suffice

Fix $`h,\eta>0`$. Suppose the width-$`2d`$ losses are at most $`C\ge0`$ for every power-stable nontorsion unit whose logarithmic measure belongs to
```math
 [h,h+\eta/2]\ \cup\ [2h,2h+\eta].
```
Then every nontorsion algebraic unit satisfies
```math
 \ln M(\alpha)\ge \frac{\eta}{32}e^{-2C}.                          \tag{3}
```
First consider a power-stable source with $`H\le\eta/2`$. Choose $`s\ge1`$ so that $`\eta/2\lt 2^sH\le\eta`$ and take $`a=\lceil 2h/(2^sH)\rceil`$. The two measures fall in the stated intervals. By (1), $`s\ln2\le2C+4\ln2`$, proving (3). For $`H>\eta/2`$ the bound is immediate.

For a general unit choose $`m`$ divisible by the orders of all root-of-unity ratios between its conjugates and put $`K_0=\mathbb Q(\alpha^m)`$. Every positive power of $`\alpha^m`$ generates $`K_0`$, since two conjugate powers at any multiple of $`m`$ coincide precisely when their original conjugates differ by a root of unity. If $`e=[\mathbb Q(\alpha):K_0]`$ then $`\nu=N_{\mathbb Q(\alpha)/K_0}(\alpha)=\zeta\alpha^e`$ with $`\zeta^m=1`$. Each $`\nu^k`$ lies in $`K_0`$ and its $`m`$th power generates $`K_0`$. The absolute logarithmic Weil height of $`\nu`$ is $`e`$ times that of $`\alpha`$ and its degree is $`[K_0:\mathbb Q]`$. Thus $`\ln M(\nu)=\ln M(\alpha)`$ and applying (3) to $`\nu`$ proves it in general. Primitive irreducible polynomials of nonzero constant term having a nonunit leading or constant coefficient already have Mahler measure at least two. This gives the implication for Lehmer's conjecture. [Normalization to the stable power field](../research/lehmer-mahler-measure/sparse-multiples-and-primitive-unit-lines.md#the-primitive-unit-in-the-field-generated-by-stable-powers).

The hypothesis restricted to Salem numbers gives (3) for Salem numbers. Their positive powers are Salem and preserve degree. If two distinct conjugates had the same power, an automorphism carrying one to the unique expanding conjugate would give a second conjugate of the same modulus. In particular an occupied fraction at least $`e^{-Cd}`$ at width $`2d`$ for every Salem number of measure at most $`2^{1/3}`$ suffices. One can take $`h=\eta=(\ln2)/9`$ in (3).

If $`H\to0`$ along a power-stable sequence, fix any $`h>0`$ and choose $`2^s`$ between $`1/(2H\ln(1/H))`$ and $`1/(H\ln(1/H))`$. With the same choice of $`a`$, the two measures tend to $`h`$ and $`2h`$. At least one occupied fraction is at most $`\exp[-(1/2-o(1))d\ln(1/H)]`$ by (1). The individual power carrying that loss can vary along the sequence. A uniform lower bound for the occupied fractions in these two height intervals remains open.

## One interval at the earlier power

For $`k\ge1`$ let $`D_k(P)`$ denote the Gram determinant of the first $`k`$ coefficient shifts of $`P`$, so $`D_d(P)=D(P)`$. Write $`A_{d+k}(P)`$ for the power-coordinate matrix of width $`d+k`$. The same complementary-minor argument gives $`D_k(P)=\det(A_{d+k}(P)A_{d+k}(P)^*)`$. In fact the number of order points in this zonotope is at least $`\sqrt{D_k(P)}`$. The lattice zonotope Ehrhart formula includes the absolute determinants of all full-rank column bases as summands, and their sum bounds the square root of their squared sum. [D’Adderio and Moci, Theorem 3.1](https://arxiv.org/pdf/1102.0135).

Fix $`i=a2^{s-1}`$. The even columns of $`A_{4d}(P_i)`$ form $`U A_{2d}(P_{2i})`$, where $`U`$ is the matrix of the order inclusion $`O_{2i}\subset O_i`$ in their power bases. Its determinant is a nonzero integer since both orders span the same field. Cauchy–Binet over the even columns, followed by the full Gram identity, gives $`D_d(P_{2i})\le D_{3d}(P_i)`$. The $`3d`$ shifts of $`P_i`$ split into three consecutive blocks of $`d`$, all with Gram determinant $`D_d(P_i)`$. Successively projecting off the preceding blocks gives $`D_{3d}(P_i)\le D_d(P_i)^3`$. Equation (2) therefore yields an estimate for the earlier power itself.
```math
 D_d(P_i)\ge 2^{sd/2},\qquad
 L_i\ge \tfrac14s\ln2-2\ln2.                                     \tag{4}
```

Consequently the following single-interval hypothesis suffices. If $`h,\eta>0`$ and every power-stable nontorsion unit with logarithmic measure in $`[h,h+\eta]`$ has occupied fraction at least $`e^{-Cd}`$ at its width $`2d`$, then every nontorsion algebraic unit satisfies
```math
 \ln M(\alpha)\ge \frac{\eta}{256}e^{-4C}.                         \tag{5}
```
For a power-stable source with $`H\le\eta`$ choose $`s\ge1`$ so that $`\eta\lt2^sH\le2\eta`$, and take $`a=\lceil 2h/(2^sH)\rceil`$. The earlier measure $`a2^{s-1}H`$ lies in the prescribed interval. Equation (4) bounds $`2^s`$ by $`256e^{4C}`$, giving (5). The case $`H>\eta`$ is immediate. The norm argument above transfers (5) to every unit, and restricting throughout to Salem numbers gives the Salem version. On a hypothetical sequence with $`H\to0`$, the choice $`2^s\asymp1/(H\ln(1/H))`$ instead gives an earlier measure tending to any prescribed $`h>0`$ and an occupied fraction at most $`\exp[-(1/4-o(1))d\ln(1/H)]`$.

The same earlier power also gives a bound at every width $`d+k`$ with $`1\le k\le d`$. Put $`D_0=1`$. The ratio $`D_j/D_{j-1}`$ is the squared distance of the newest shift from the span of the preceding shifts. Translating an optimal approximation by one site shows that these ratios decrease. Hence $`D_k(P_i)\ge D_d(P_i)^{k/d}`$. The per-degree logarithmic loss at width $`d+k`$ is at least $`(k/(4d))s\ln2-(1+k/d)\ln2`$. In particular, the single-interval implication holds at any fixed width $`d+\lceil\epsilon d\rceil`$ with $`0\lt\epsilon\le1`$. A uniform occupied-fraction lower bound in such an interval remains open.

