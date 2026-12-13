# How many native endpoints survive several prime readings

Let $`\alpha`$ be an algebraic unit of degree $`2\le d\le n`$ with $`H=\ln M(\alpha)\le H_0`$. Let $`S_n(\alpha)`$ be the binary subset sums of its first $`n`$ powers. At finitely many distinct rational primes $`p`$, choose monic divisors $`D_p`$ of the reduction of the minimal polynomial $`P`$. Read a word modulo every $`(p,D_p)`$ and put $`Q=\sum_p(\deg D_p)\ln p`$. The list of scalar values at several distinct reducing roots of one prime is included by using their product of linear factors. Write $`J`$ for the largest number of distinct native endpoints giving any one tuple of readings.

With a sufficiently large constant $`C=C(H_0)`$, put

```math
   B=(n-1)H+\frac d2\ln(n^2/d)+C d\ln\ln(3n).
```

One has a bound for the entire list of possible native endpoints above each observed tuple, including when the norm test permits false equalities,

```math
         \ln J\le d\ln\!\big(1+e^{(B-Q)/d}\big)
                 \le (B-Q)_++d\ln2.                                     \tag{1}
```

When $`Q>B`$ every list has size one. In the first bound the outer factor $`d`$ can be replaced for an individual fiber by the real affine dimension of its native endpoints. If just the sites in a prescribed mask of size $`k`$ are active, replace $`n^2`$ by $`nk`$ throughout the definition of $`B`$. These statements hold for arbitrary fixed bits on the other sites, and one may also restrict the active words to an arbitrary subfamily.

## Packing the fibers

In $`E=\mathbb Q(\alpha)\otimes_{\mathbb Q}\mathbb R`$ take the image $`Z`$ of the coefficient cube $`[-1,1]^n`$ under evaluation at $`\alpha`$. With a mask, use only the active sites and their real span. This is a symmetric convex body defining the norm $`\|\cdot\|_Z`$ on its span. The angular evaluation inequality in the signed-resultant estimate applies to **real** coefficient vectors as well. Its row Gram bound uses the squared Euclidean norm $`A`$ of the coefficient vector and its discriminant step uses only the fixed $`P`$. Thus every $`z\in Z`$ satisfies

```math
 \left|\prod_\sigma z_\sigma\right|
       \le\exp\!\left((n-1)H+\tfrac d2\ln(nk/d)
                                   +C d\ln\ln(3n)\right).
```

Indeed $`A\le k`$ and $`z_\sigma=\sum_{j<n}a_j(\sigma\alpha)^j`$. Count both members of each complex pair. Homogeneity gives $`|N(z)|\le e^B\|z\|_Z^d`$ for every $`z`$ in the span. [Angular evaluation estimate, including its squared coefficient norm](full-binary-partition-lifting-at-twice-the-resultant-degree-threshold.md#evaluation-on-the-occupied-arcs)

If two distinct native endpoints with the same readings differ by $`w`$, it belongs to the kernel of the surjective ring map

```math
       \mathbb Z[\alpha]\longrightarrow
                    \prod_p\mathbb F_p[T]/(D_p).
```

Surjectivity follows from $`D_p\mid P\bmod p`$ and coefficientwise Chinese remaindering. The principal ideal $`w\,\mathbb Z[\alpha]`$ lies in this kernel. Its index is $`|N(w)|`$, so the integer $`e^Q`$ divides $`|N(w)|`$. The distance between the endpoints in $`Z`$-norm is consequently at least $`\lambda=e^{(Q-B)/d}`$. They all lie in a translate of $`Z/2`$. Disjoint norm balls of radius $`\lambda/2`$ about them fit in a translate of $`(1+\lambda)Z/2`$. The ratio of volumes gives (1) with the outer factor equal to the dimension of the active span.

For the affine dimension refinement, restrict the metric to the direction space $`U`$ of the fiber, of dimension $`r`$. The difference body of its convex hull $`D`$ lies in $`Z\cap U`$. The open balls of radius $`\lambda/2`$ in this space are still disjoint, and their union lies in $`D+(\lambda/2)(Z\cap U)`$. The difference body of this last set lies in $`(1+\lambda)(Z\cap U)`$. Brunn–Minkowski applied to a body and its negative bounds the body's volume by $`2^{-r}`$ times its difference-body volume. This proves the refined first bound, including the singleton convention. Injectivity for $`Q>B`$ follows directly since every difference already belongs to $`Z`$.

## Growth at the scalar root beyond the injectivity range

Let a law on the input words induce the law $`\mu`$ on the native endpoints and $`\nu`$ on the readings. Every Rényi entropy of nonnegative order, including support, Shannon and peak entropy, drops by at most $`\ln J`$. For order greater than one this follows by bounding the power of each fiber sum by $`J^{s-1}`$ times its sum of $`s`$th powers. For orders between zero and one concavity reverses the inequality before dividing by $`1-s`$. The Shannon case follows by conditioning. In particular write $`K`$ for the number of distinct tuples and $`Y=|S_n(\alpha)|`$. Then $`K\ge Y/J`$ and

```math
        K\ge \exp\big[n I(H)-(B-Q)_+-d\ln2\big],\quad
        I(H)=u\,\mathop{\rm arctanh}(u)-H,\quad
        u=\sqrt{1-e^{-2H}} .                                            \tag{2}
```

Here the native fair peak bound $`e^{-n I(H)}`$ applies in all degrees and signatures. The same exponent in (2) bounds the negative log of the largest observed atom from below. One can use $`H-O(H^3)`$ in place of $`I(H)`$ for support or collision entropy when $`H`$ is small, via the seven-site collision estimate. [Native peak estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Fair collision estimate](../../solved-conjectures/research/lehmer-mahler-measure/biased-binary-differences-and-the-largest-polynomial-residue-class.md#a-sharp-coefficientwise-moment-bound-for-one-fair-layer)

For one scalar root let $`Q=\ln p`$, $`n=\lceil C_0 Q\rceil`$, and $`d\le\kappa Q/\ln Q`$, with $`C_0,\kappa,H_0`$ fixed. Then uniformly over the reducing primes and the field,

```math
 \frac{\ln J}{Q}\le (C_0H+\kappa/2-1)_++o(1),\qquad
 \frac{\ln K}{Q}\ge
 \min\big(C_0 I(H),\,1-\kappa/2-C_0(H-I(H))\big)-o(1).                 \tag{3}
```

Use that $`d\ln(n^2/d)`$ increases up to the indicated degree ceiling, and $`d\ln\ln(3n)=o(Q)`$. Formula (3) keeps an exponential amount of support even in cases where $`C_0H+\kappa/2>1`$, provided the right side stays positive. For several primes the single charge $`Q`$ in (1) accounts for all of their readings at once. These bounds concern a specified algebraic source. They leave open a lower exponent uniform over the possible small measures.

## Counting primes that can hide a prescribed fraction of the native growth

Fix a dyad $`X<p\le2X`$ and one width $`n=\lceil C_0\ln X\rceil`$. For a single source $`P`$ consider **all** marked roots in this entire dyad. Among any $`t`$ distinct marks, with repeated underlying primes allowed at distinct roots, the product of their support sizes satisfies

```math
       \prod_{i=1}^t |S_n(x_i)|\ge Y\exp\big[-d\ln(1+e^{(B-t\ln X)/d})\big].                      \tag{4}
```

The left side bounds the number of joint tuples. The appended readings define a product of distinct linear factors at each prime, so $`Q\ge t\ln X`$ in (1). At $`t\ln X\ge B`$ every joint tuple determines at most one native point, since the primes are strictly above $`X`$. Thus **at most $`t-1`$ marked roots in the whole dyad have support strictly below $`Y^{1/t}`$**. Shannon subadditivity gives the same conclusion with the input law fixed before choosing primes and with $`(1/t)`$ times the native Shannon entropy as threshold.

For a fixed bounded height ceiling $`H_0`$ the candidate catalogue of all monic irreducible polynomials of degree up to $`n`$ and logarithmic measure at most $`H_0`$ has size $`\exp(o(n))`$. Hence if $`d\le\kappa\ln X/\ln\ln X`$ and $`C_0H_0+\kappa/2<t`$, there are only $`X^{o(1)}`$ primes in the dyad with even one such source whose scalar support falls strictly below that source's $`t`$th root of native support. There is no assumed bound on how many residue roots appear. For $`t=2`$ this controls the square-root threshold up to $`\kappa<4-2C_0H_0`$. If $`H\to0`$, the cutoff approaches four. At the critical boundary $`B=t\ln X+o(\ln X)`$ the possible loss in (4) is $`o(\ln X)`$ when $`d=o(\ln X)`$. For the varying width $`\lceil C_0\ln p\rceil`$, group the marks by their $`O_{C_0}(1)`$ widths and apply the same bound to each group. [Uniform bounded-measure catalogue](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

There is a deterministic improvement when the minimal polynomial has symmetries. At a reciprocal source, a root $`x`$ of order greater than four comes paired with $`x^{-1}`$, of exactly the same support size by reversing the digits. If $`P`$ is even as well, then $`x,-x,x^{-1},-x^{-1}`$ are four distinct roots at odd primes. Negating a multiplier preserves the support size because complementing the odd-indexed bits translates the set. It also preserves the entropy of the fair-word law. Thus at most $`\lfloor(t-1)/2\rfloor`$ distinct primes can violate the $`Y^{1/t}`$ support threshold at a high-order root of one reciprocal source. For an even reciprocal source the limit is $`\lfloor(t-1)/4\rfloor`$. In particular the square-root bound for reciprocal units is deterministic at $`t=2`$, and the fourth-root bound is deterministic for even reciprocal units whenever $`C_0H_0+\kappa/2<4`$. The latter allows $`\kappa`$ arbitrarily close to eight as the height ceiling decreases.

For an exact finite check take $`\alpha^2=\alpha+1`$ and $`n=16`$. The 4,180 distinct native endpoints give 11 readings at $`x=4\bmod 11`$, with a maximum fiber of 380. Adding $`x=5\bmod19`$ gives 209 readings and a maximum fiber of 21. Adding also $`x=8\bmod11`$ gives 2,299 readings and a maximum fiber of three. These counts follow by iterating $`S\leftarrow S\cup(S+(a,b))`$ on integer pairs for the basis $`1,\alpha`$, replacing each power pair by $`(b,a+b)`$ and finally reading $`c+dx`$ for each endpoint pair $`(c,d)`$.
