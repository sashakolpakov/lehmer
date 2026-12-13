# Binary growth at dilated powers on a reciprocal rational curve

Put $`n=\lfloor\log_2p\rfloor`$. Write $`S_n(x)`$ for the ordinary binary subset sums at $`1,x,\ldots,x^{n-1}`$, and put $`K_2(x)=1/\Pr(U(x)=V(x))`$ for independent uniform binary words of length $`n`$. Then $`|S_n(x)|\ge K_2(x)`$.

There is a set of primes of relative density one on which, for every fixed $`\epsilon>0`$, all $`x\in\mathbb F_p^\times`$ of order greater than $`2n^2`$ satisfying

```math
   x^{mk}(x^k+2)=\pm(2x^k+1),\qquad
   m,k\ge1,\qquad k(m+1)\le p^{1/2-\epsilon},                            \tag{1}
```

obey $`K_2(x)\ge p^{1/2-o(1)}`$. The error is uniform in the root and both exponents for each fixed $`\epsilon`$. In particular, both exponents can grow. This treats the disk-preserving fractional linear function that the plane-curve argument left open, when one exponent divides the other. Interchanging its two powers gives the same result for the inverse function. [Earlier plane-curve test](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-when-two-powers-hit-a-plane-curve.md#polynomial-and-fractional-linear-returns)

## A uniform algebraic bound across every dilation

Here is a version that also handles nonmonic polynomials. Let $`A\in\mathbb Z[T]`$ be fixed of degree $`s\ge1`$, with nonzero constant term. Suppose that it has exactly one zero outside the unit circle, counted with multiplicity, no zero on the circle, and is coprime to $`A^*(T)=T^s A(1/T)`$. For $`m\ge1`$ set $`G_m(T)=T^m A(T)\pm A^*(T)`$. There exists $`c_A>0`$ such that, for every $`k,m\ge1`$, every nontorsion algebraic unit $`\alpha`$ with $`G_m(\alpha^k)=0`$ satisfies

```math
                    \ln M(\alpha)\ge c_A.                               \tag{2}
```

For $`0\le u\lt1`$, Rouché's theorem on $`|T|=1`$ shows that $`T^m A(T)\pm uA^*(T)`$ has exactly one exterior root. At $`u=1`$ there is at most one, with multiplicity. If an irreducible unit factor has a nontorsion root, Kronecker's theorem gives a conjugate of modulus greater than one, necessarily the unique exterior root $`z`$, which is real. Since $`G_m`$ is reciprocal up to sign, $`1/z`$ is its only root strictly inside the circle. The unit norm forces $`1/z`$ to be a conjugate of $`z`$. All its other conjugates have modulus one. Use the embedding sending $`\alpha^k`$ to $`z`$ and write $`\lambda=|z|>1`$, $`L=\mathbb Q(z)`$, $`d=[L:\mathbb Q]`$. For fixed $`A`$, the available $`\lambda`$ are uniformly bounded above and away from one. The upper bound follows from $`\lambda\le M(G_m)\le2\|A\|_1`$. For the lower bound, $`T^{-m}G_m(T)`$ tends locally uniformly to $`A(T)`$ on $`|T|>1`$, so for large $`m`$ the exterior root approaches the unique exterior zero of $`A`$. The remaining finite set gives the same conclusion.

Coprimality gives $`A(z)\ne0`$. Since $`z`$ is integral, its nonzero norm gives, with $`W=\|A\|_1`$,
```math
       1\le |N_{L/\mathbb Q} A(z)|
         \le W^d\lambda^{s-m},\qquad
       \lambda^{(m+s)/d}\le W\lambda^{2s/d}.                            \tag{3}
```
In this inequality the real exterior factor is bounded by substituting $`z^m A(z)=\mp A^*(z)`$, and the other $`d-1`$ factors are each at most $`W`$.

Extend the chosen real embedding of $`L`$ to an embedding of $`K=\mathbb Q(\alpha)`$ into $`\mathbb C`$, and put $`e=[K:L]`$. The relative norm of $`\alpha`$ belongs to $`L`$, hence has a real value in the chosen embedding. After multiplying it by a sign, denote its positive value by $`w`$. Then $`w^k=\lambda^e`$ and $`w>1`$. Put $`h=k/\gcd(k,e)`$, $`v=e/\gcd(k,e)`$. We have $`w^h=\lambda^v`$. Bézout's identity gives a positive element $`\beta\in L`$ with $`\beta^h=\lambda`$. Indeed one may take $`\beta=w^u\lambda^t`$ with $`uv+th=1`$.

The prime powers in $`h`$ are uniformly bounded. For completeness, let $`\ell^a\Vert h`$ and set $`\gamma=\lambda^{1/\ell}`$. For the two field generators $`\lambda,\gamma`$ their monic minimal polynomials agree coefficient by coefficient modulo $`\ell^a`$. To see this, take the integral matrix of multiplication by $`\beta^{h/\ell^a}`$ on $`\mathcal O_L`$ and its exterior powers. For an integral matrix $`T`$, the congruence $`\mathrm{tr}(T^{\ell^a})\equiv\mathrm{tr}(T^{\ell^{a-1}})\bmod\ell^a`$ follows by grouping closed index words by cyclic orbit length. The traces on the exterior powers are the signed coefficients of the two characteristic polynomials. Both elements generate $`L`$ because a power of $`\gamma`$ is $`\lambda`$. Hence the characteristic polynomials are the minimal polynomials. [Trace congruence and prime-power bound (PU1)](../../solved-conjectures/research/lehmer-mahler-measure/primitive-units-in-salem-boyd-families.md#a-bound-on-each-prime-power-in-the-index)

Write $`\widetilde G_m(T)=G_m(\mathrm{sign}(z)T)`$. It vanishes at $`\lambda`$. Its reduction is divisible by the common monic polynomial modulo $`\ell^a`$, so $`\widetilde G_m(\gamma)\in\ell^a\mathcal O_L`$. The value is nonzero because $`1\lt\gamma\lt\lambda`$ and $`\lambda`$ is the unique exterior root of $`\widetilde G_m`$. Comparing norms (the product of the expanding conjugate moduli of $`\gamma`$ is $`\lambda^{1/\ell}`$) gives
```math
                 \ell^a\le 2W\lambda^{(m+s)/(d\ell)}\ll_A 1
```
by (3). Therefore $`h`$ divides a fixed least common multiple. Finally $`d h_{\rm Weil}(w)=(e/k)\ln\lambda`$, and $`\ln M(\alpha)=(e/k)\ln\lambda`$ by $`\alpha^k=z`$. Since $`e/k\ge1/h`$ and $`\lambda`$ stays away from one, this proves (2). In particular it applies to any fixed rational disk automorphism $`\pm(aT+b)/(bT+a)`$ with $`ab\ne0`$ and $`|a|>|b|`$, by choosing $`A(T)=bT+a`$.

## The square-root exponent for the map in (1)

For (1) we can take $`M(\alpha)\ge\varphi=(1+\sqrt5)/2`$ in (2). Changing $`T`$ to $`-T`$ turns the degree-one seed into $`T-2`$ and interchanges the allowed signs as necessary. If $`d=2`$, the element $`w>1`$ is a real quadratic unit with other conjugate of modulus $`1/w`$, hence $`w\ge\varphi`$ by its integral trace. Its degree is two since a positive rational unit is one. Here $`M(\alpha)=w`$. If $`d>2`$, $`\lambda`$ is a Salem number on one of the two linear branches $`T^m(T-2)\pm(1-2T)`$. The verified primitive-period classification gives primitivity at every Salem index of the linear seed. Its three exceptional square roots concern other seeds. Thus the $`\beta`$ above forces $`h=1`$, and $`M(\alpha)\ge\lambda`$. On the positive branch $`\lambda>2`$. The negative branch increases starting with the first Salem index $`m=4`$, where the polynomial at $`\varphi`$ has value $`\varphi-2\lt0`$. Hence this branch also has $`\lambda>\varphi`$. [Linear-branch classification, finite computation and comparison of exterior roots](../../solved-conjectures/research/lehmer-mahler-measure/primitive-units-in-salem-boyd-families.md#the-sharp-minimum-over-the-twelve-families-of-fields)

For a native unit polynomial of measure $`M`$ the binary collision probability is at most its largest atom, which is at most $`e^{-nI(\ln M)}`$, where
```math
    I(\ln M)=\sum_{j\ge1}\frac{(1-M^{-2})^j}{2j(2j-1)} .
```
This is increasing in $`M`$. We have $`1-\varphi^{-2}=\varphi^{-1}>8/13`$. The first three terms at $`8/13`$ sum to $`3812/10985>0.347>(\ln2)/2`$. Consequently every native nontorsion unit factor in (1) has collision exponent strictly above $`1/2`$ at the width $`n`$. [Finite native atom estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Use a dyad $`X\lt p\le2X`$ and $`L_0=\ln X`$. For fixed $`0\lt\delta\lt1/2`$, apart from $`O_\delta(X^{2\delta}\ln\ln X)`$ pairs, each $`K_2(x)\le p^\delta`$ has a marked monic irreducible algebraic unit polynomial $`P`$ of degree below $`n`$, with native collision probability at least $`(2X)^{-\delta}/2`$. Its measure is bounded in terms of $`\delta`$ and the number of possible labels in the dyad is $`\exp(O_\delta(L_0/\ln L_0))`$. The order hypothesis excludes a cyclotomic label because $`\varphi(t)\ge\sqrt{t/2}`$ and the order of its marked root divides the native root order. [Collision lifting and the bounded-measure catalogue](when-a-rational-power-of-an-original-multiplier-forces-a-square-root-of-distinct-sums.md#removing-supports-below-the-square-root-exponent)

For the seed in (1) no such $`P`$ divides any $`G_m(T^k)`$ once $`X`$ is large, by the preceding native exponent. For either sign and $`k(m+1)\le R`$, each nonzero resultant satisfies
```math
    \ln|\mathrm{Res}(P,G_m(T^k))|
        \le (\deg P)\ln(2W)+ k(m+1)\ln M(P).
```
Every prime contributing a hit of (1) at this label divides that integer. There are $`O(R\ln(2R))`$ pairs $`(k,m)`$ under the cutoff and the sum of their degrees is $`O(R^2\ln(2R))`$. Summing over the list with $`R=(2X)^{1/2-\epsilon}`$ discards $`X^{1-2\epsilon+o(1)}+X^{2\delta+o(1)}`$ primes for $`0\lt\epsilon\lt1/2`$. The cases $`\epsilon\ge1/2`$ are vacuous. Taking $`\epsilon`$ down to zero and $`\delta`$ up to $`1/2`$ by successive dyads yields the assertion.

For any other fixed seed as in (2), this argument gives $`K_2(x)\ge p^{\delta_A}`$ on the same horizon $`k(m+s)\le p^{1/2-\epsilon}`$, where one may take any $`0\lt\delta_A\lt\min(1/2,I(c_A)/\ln2)`$. At every prime, a separate pointwise consequence for (1) and these other seeds is
```math
 -\ln \max_y\Pr(U(x)=y)\gg_A n\min(1,n/[k(m+s)]).
```
Indeed the every-prime inverse for a sufficiently large atom yields a marked unit $`P`$ with $`d\ll E/\ln(2+n/E)`$ and $`H=\ln M(P)\ll E/n`$, where $`E`$ is the negative logarithm of that atom. The order bound makes the label nontorsion. For small $`E/n`$, (2) makes $`\mathrm{Res}(P,G_m(T^k))`$ nonzero. It is divisible by $`p`$ and its logarithm is at most $`d\ln(2W)+k(m+s)H`$, giving the claimed estimate. [Every-prime lift with observed atom](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

These results address divisible exponents on fixed reciprocal graphs. Nondivisible exponents on the same graphs and high-order multipliers without such a relation still fall outside this argument.
