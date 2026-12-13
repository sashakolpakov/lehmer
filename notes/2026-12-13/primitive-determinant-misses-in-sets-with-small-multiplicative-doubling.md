# Primitive determinant misses in sets with small multiplicative doubling

Put $`Q=\ln p`$, $`k=n/Q`$, and $`G(v)=(\ln v)^{3/2}/\sqrt{\ln\ln v}`$ for $`v\ge e^2`$. Write $`A_n(x)`$ for the ordinary binary sums of $`1,x,\ldots,x^{n-1}`$. Let $`E_n(p,M)`$ consist of the residues of exact order $`M>\sqrt p`$ for which no two nonzero $`a,b\in A_n(x)`$ give $`aA_n(x)-bA_n(x)=\mathbb F_p`$. Every generator missing $`1/2`$ from the determinant belongs to this set.

Fix $`J\ge1`$, $`\varepsilon>0`$, and a positive integer $`I_0`$. In **every prescribed Frobenius conjugacy class of a fixed finite Galois extension of the rationals**, a positive lower proportion of the primes in each sufficiently large dyad have the following property. Simultaneously for $`k_0\le k\le Q`$, for every $`1\le i\le I_0`$ dividing $`p-1`$, and every subset $`S\subseteq E_n(p,(p-1)/i)`$,

```math
             |SS|\le J|S|
         \quad\Longrightarrow\quad |S|\le\varepsilon\,Q/G(k).            \tag{1}
```

Here $`k_0`$ is an absolute constant and $`SS=\{xy:x,y\in S\}`$ is computed in the prime field. In particular (1) applies to primitive generators at index one. The prime subfamily may depend on all the fixed parameters. The proof gives (1) more generally at every high order $`M\mid p-1`$ divisible by an auxiliary squarefree number fixed before the dyad. There is no assumption of GRH. The total number of primitive misses with unrestricted multiplicative doubling remains open. [Degree and measure of the determinant labels](the-degree-cost-of-missing-a-determinant-on-several-prime-directions.md) · [Earlier bounded-rank exact-order bound](../../solved-conjectures/research/lehmer-mahler-measure/bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md)

There is a conclusion for the entire exceptional set with no hypothesis on its doubling. Given $`\eta,\rho>0`$, choose the positive-proportion subfamily below in terms of these parameters. Simultaneously for every $`A\subseteq E_n(p,(p-1)/i)`$ at the indicated widths and indices,

```math
   |A|\ge\rho Q/G(k)\quad\Longrightarrow\quad
   |\{(a,b,c,d)\in A^4:ab=cd\}|\le\eta |A|^3,
   \qquad |AA|\ge |A|/\eta .                                           \tag{1a}
```

In particular take $`A=E_n(p,p-1)`$. To prove (1a), it suffices to consider $`0<\eta\le1`$. Energy greater than $`\eta|A|^3`$ gives, by Balog–Szemerédi–Gowers, a subset $`S`$ of size at least $`|A|/C_\eta`$ with doubling at most $`C_\eta`$ for a finite constant depending only on $`\eta`$. Apply (1) with $`J=C_\eta`$ and $`\varepsilon=\rho/(2C_\eta)`$. The product-set conclusion follows by Cauchy–Schwarz. [Polynomial Balog–Szemerédi–Gowers, Theorem 1.6](https://arxiv.org/pdf/math/0701585#page=2)

## A finite auxiliary extension inside any Frobenius class

Let $`\mathcal U`$ be any fixed finite conjugacy-stable set of algebraic units. Enlarge the prescribed Galois field to a finite Galois field $`F`$ containing these units. Choose $`\sigma\in\mathop{\mathrm{Gal}}(F/\mathbb Q)`$ restricting to a member of the prescribed class, and let $`e`$ be its order. Let $`b`$ be a squarefree product of odd primes unramified in $`F`$, greater than $`I_0`$, and coprime to $`[F:\mathbb Q]`$. There is a positive-density Frobenius class of rational primes in the prescribed class for which, simultaneously at all places of $`F`$ above $`p`$,

```math
    v_\ell(p-1)=1\quad(\ell\mid b),\qquad
    \gcd\big(\mathop{\mathrm{ord}}(\bar u),b\big)=1\quad(u\in\mathcal U).   \tag{2}
```

The residues in (2) may lie in $`\mathbb F_{p^e}`$. The conclusion applies in particular to all scalar readings. First $`F\cap\mathbb Q(\mu_{b^2})=\mathbb Q`$: this intersection is unramified at every finite rational prime, so its discriminant and Minkowski's bound give degree one. Set $`F_1=F(\mu_b,\{u^{1/b}:u\in\mathcal U\})`$ and $`F_2=F(\mu_{b^2})`$. Both are Galois over $`\mathbb Q`$, using conjugacy stability for $`F_1`$. They intersect in $`F(\mu_b)`$. Indeed $`N=\mathop{\mathrm{Gal}}(F_1/F(\mu_b))`$ acts by multiplying chosen roots by $`b`$th roots of unity. It is abelian of exponent dividing $`b`$. A lift over $`F`$ of the cyclotomic automorphism raising $`\mu_b`$ to the second power conjugates every $`g\in N`$ to $`g^2`$. Hence the commutator subgroup of $`\mathop{\mathrm{Gal}}(F_1/F)`$ contains $`N`$. Its intersection field with the abelian extension $`F_2/F`$ is therefore contained in $`F(\mu_b)`$, which both fields contain.

On $`F(\mu_b)`$ take $`\sigma`$ on $`F`$ and the identity on $`\mu_b`$. Lift to $`\tau\in\mathop{\mathrm{Gal}}(F_1/\mathbb Q)`$. Since $`\tau^e\in N`$ and $`(e,b)=1`$, raise $`\tau`$ to a positive exponent congruent to one modulo $`e`$ and zero modulo $`b`$. The new lift has order exactly $`e`$. On $`F_2`$ take $`\sigma`$ on $`F`$ and power $`1+b`$ on $`\mu_{b^2}`$. The restrictions agree on the intersection, so they extend to one automorphism of $`F_1F_2`$. Chebotarev gives positive prime density for its conjugacy class. Apart from finitely many ramified primes, the Frobenius has order $`e`$ on $`F_1`$. Thus at every place the $`b`$th roots of the seeds reduce into $`\mathbb F_{p^e}`$. The congruence $`p\equiv1+b\pmod{b^2}`$ gives $`v_\ell(p^e-1)=1`$ at every $`\ell\mid b`$, since $`(e,b)=1`$. A $`b`$th power in this field has order coprime to $`b`$. This proves (2).

## Sieving primitive power preimages of every bounded least power field

Fix a constant $`h_0>0`$. For an algebraic unit $`\beta`$ let $`\Delta(\beta)=\min_{j\ge1}[\mathbb Q(\beta^j):\mathbb Q]`$. Fix $`D_0`$. Every $`\beta`$ with $`0<\ln M(\beta)\le h_0`$, $`\Delta(\beta)\le D_0`$, and $`[\mathbb Q(\beta):\mathbb Q]\le D`$ satisfies

```math
             \beta^a\in\mathcal U,\qquad 1\le a\le D/\Delta(\beta),     \tag{3}
```

for one finite conjugacy-stable set $`\mathcal U`$ depending on $`D_0,h_0`$ alone. To see this take the least power field as in the bounded-rank proof and let $`a`$ be the degree over it. The relative norm $`\eta`$ is a unit of degree $`\Delta(\beta)`$ and log measure $`\ln M(\beta)`$, so Northcott gives finitely many possible $`\eta`$. Moreover $`\beta^a/\eta`$ is a root of unity in the cyclotomic intersection of the auxiliary field used in (4) of that proof. The degree of this intersection is $`O_{h_0}((\ln(2D_0))^4)`$, independently of $`D`$ and of the unit. Only finitely many roots of unity have that bounded degree. Taking all the resulting products gives (3). [Relative norms and the uniform bound on the possible torsion](../../solved-conjectures/research/lehmer-mahler-measure/bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md#passing-to-a-power-stable-field)

Use (2) for this entire finite set. Fix an order $`M\mid p-1`$ divisible by $`b`$. If a seed reads as a scalar $`z`$ of order $`s`$, it has no order-$`M`$ preimages unless $`s\mid M`$. In that case set $`i=M/s`$. To have $`y^a=z`$ with $`\mathop{\mathrm{ord}}(y)=M`$ requires $`a=ij`$ and $`(j,s)=1`$. For each admissible $`a`$ the number of such $`y`$ is exactly $`\varphi(M)/\varphi(s)`$, since reduction of units modulo $`M`$ onto units modulo $`s`$ is surjective. Hence the number from this seed using any $`a\le D`$ is at most

```math
    \frac{D}{i}\frac{\varphi(M)}{\varphi(s)}
      =D\prod_{\ell\mid M,\ \ell\nmid s}\left(1-\frac1\ell\right)
      \le D\prod_{\ell\mid b}\left(1-\frac1\ell\right).                 \tag{4}
```

Here products indexed by $`\ell`$ run over primes. Read all units at a single place, so there are at most $`|\mathcal U|`$ scalar seeds. By divergence of the reciprocal prime sum, choosing the finite product $`b`$ sufficiently large makes (4), summed over $`\mathcal U`$, less than any prescribed positive multiple of $`D`$. The primes in $`b`$ can still avoid the fixed excluded primes. This simultaneous bound on **all** small least power degrees needs no restriction on the number of independent units in that part of the set.

## From small multiplicative doubling to the prime-field bound

Fix a positive error $`\delta`$ for now. On the density-one set supplying the determinant estimate, choose one candidate unit above each marked scalar at a common place, with $`D=CQ/G(k)`$ and $`\ln M(\beta)\le h_0`$ for an absolute $`h_0`$. By removing a further zero-density set, all equalities of products of two such lifts are faithful for all the widths. Indeed, on each dyad the larger catalogue of units through degree $`2\ln(2X)`$ and measure at most two, including conjugates, has cardinality $`X^{o(1)}`$. For every four entries the norm of a nonzero difference of pair products in the compositum has logarithm at most a power of $`\ln X`$, by its polynomial degree and the height triangle inequality. The union of the dyadic prime divisors of all these norms has size $`X^{o(1)}`$. [Pair product transfer and the torsion coordinate](../2026-12-09/how-many-distinct-least-power-fields-can-occur-at-one-order.md#a-simultaneous-subgroup-bound)

If $`S`$ is nonempty and $`|SS|\le J|S|`$, its lift set has the same size and the same product set cardinality. The multiplicative group it generates is free abelian modulo a finite cyclic group of roots of unity. Lift that one torsion coordinate to consecutive integers. This increases the sumset size by at most a factor two, since each residue sum has at most two integer representatives among sums of representatives. Freiman's dimension lemma gives $`|A+A|\ge(r+1)|A|-r(r+1)/2`$ for affine dimension $`r`$ of the resulting finite set $`A`$. Since $`r+1\le |A|`$, the native multiplicative rank is at most $`r+1\le4J`$.

The uniform large least-degree bound at rank at most $`\lceil4J\rceil`$ counts at most $`O_{J,h_0}(D(\ln(2D_0))^{C_J}/D_0)`$ eligible elements of this one exact order with $`\Delta(\beta)>D_0`$, at this same place. Choose $`D_0`$ so large that this is at most $`\delta D`$. Apply (4) to the other lifts after choosing $`b`$ to give at most another $`\delta D`$. This proves $`|S|\le2\delta D`$ at every order divisible by $`b`$. Since every prime factor of $`b`$ exceeds $`I_0`$, and $`b\mid p-1`$, this includes all orders $`(p-1)/i`$ in (1). Taking $`2\delta C\le\varepsilon`$ proves the result. The density-zero exclusions preserve the positive dyadic proportion in the chosen Frobenius class. [Exact-order estimate with a least-degree cutoff, formula (2)](../../solved-conjectures/research/lehmer-mahler-measure/bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md)
