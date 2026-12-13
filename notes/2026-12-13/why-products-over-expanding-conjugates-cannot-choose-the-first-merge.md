# Why products over expanding conjugates cannot choose the first merge

For a nontorsion algebraic unit $\alpha$, put $H=\ln M(\alpha)$. At any one expanding conjugate a primitive signed relation has two terms whose moduli differ by a factor at most two. This supplies a recursive counting argument. Multiplying over the expanding conjugates makes multiplication by $\alpha$ scale the product by $e^H$. There are reciprocal units with $H$ bounded below for which the closest pair of terms in a primitive five-term relation has product ratio tending to infinity. The exponents have difference gcd one. A second family exhibits the same failure at every prescribed arity and has a uniform exponential upper bound for its primitive counts. [Single-conjugate counting argument](../2026-12-11/counting-primitive-signed-power-relations-by-arity-at-an-expanding-conjugate.md)

## Reciprocal units at five terms

Let $m\ge 50$, $a=2m+1$, $b=m$, and set
```math
   F_m(T)=T^{2a}-T^{a+b}-T^a-T^{a-b}+1.
```
Some root $\alpha_m$ on the unit circle is nontorsion. Indeed on that circle $T^{-a}F_m(T)=2\cos(a\theta)-2\cos(b\theta)-1$ is negative at zero and positive at $2\pi/a$. We show that every root of unity among the roots of $F_m$ has order at most $96$, so a root in this open arc suffices.

Write the exponent labels as $um+v$ for the five points $(u,v)=(0,0),(1,1),(2,1),(3,1),(4,2)$. If the five signed terms sum to zero at a root of unity $\zeta$ of order $q$, partition them into minimal vanishing blocks. For a single block, Mann's theorem gives $q\mid30(e-e')$ for each exponent difference. Those differences have gcd one, so $q\mid30$. Otherwise the block sizes are two and three. Mann gives $q\mid6(e-e')$ within both blocks. The planar differences within those blocks jointly span the plane. Indeed the only collinear triples are the three middle points and the first, center and last points, and in each case the difference of the remaining pair is not parallel to the triple. For two independent within-block vectors $(u,v),(u',v')$, the gcd of $um+v,u'm+v'$ divides $|uv'-u'v|\le16$. This gives $q\le96$. [Mann's theorem on roots of unity](https://doi.org/10.1112/S0025579300005210)

Complex conjugation sends the resulting unit $\alpha_m$ to its inverse, so its minimal polynomial is reciprocal. There is no signed relation on four or fewer distinct powers of a reciprocal nontorsion unit, so the five-term relation is primitive. Every root $z$ of the host outside the circle satisfies $|z|^{a-b}\le4$ by isolating the leading term. Reciprocity gives the same bound for inverse moduli on the inside. On the other hand the uniform five-term factor gap gives
```math
  |\ln|z||\le \frac{\ln4}{m+1},\qquad
  H_m=\ln M(\alpha_m)\ge\ln(1+31/840000).
```
In particular the number of expanding conjugates tends at least linearly to infinity. The five-term factor theorem also gives a uniform positive lower bound for binary growth via the native dissociation estimate. [Four-term exclusion](when-collisions-between-two-binary-blocks-determine-the-shift.md) · [Five-term factor gap](../../solved-conjectures/research/lehmer-mahler-measure/a-uniform-gap-for-factors-of-signed-five-term-polynomials.md) · [Dissociation at positive Mahler measure](../../solved-conjectures/research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md)

For nonnegative weights $c_\sigma$ on embeddings put $Q(u)=\prod_\sigma|\sigma(u)|^{c_\sigma}$ and $h=\sum_\sigma c_\sigma\ln|\sigma(\alpha_m)|$. On a signed power at position $e$ one has $Q(\pm\alpha_m^e)=e^{eh}$. The consecutive gaps in this relation are $m+1,m,m,m+1$. Thus the smallest unordered ratio of larger to smaller product is $e^{m|h|}$. Taking unit weights on the expanding conjugates gives $e^{mH_m}$. Any weighted product which guarantees an initial pair within a fixed factor $D$ on all these primitive relations must have $|h|\le(\ln D)/m$. The same test applies to any positive magnitude on terms with constant multiplicative scaling under shifts and equal magnitude at the two signs. A full radical substitution cannot remove the gaps: if the minimal polynomial is $P_0(T^j)$ then the powers in distinct residue classes modulo $j$ are independent over $\mathbb Q(\alpha_m^j)$, so primitivity would force all exponent differences to be multiples of $j$.

## At every arity, including a family with uniformly bounded counts

Now let $\beta_m>1$ be the positive real root of $D_m(T)=T^{2m+1}-T^m-1$. With $`D_m^*(T)=T^{2m+1}D_m(1/T)`$, one has $`D_m+D_m^*=-T^m(T+1)`$, and $D_m(-1)\ne0$. All irreducible factors are nonreciprocal. Smyth's theorem gives $\ln M(\beta_m)\ge\ln\theta_0>0$, where $\theta_0$ is the real root of $T^3-T-1$. For $|z|\ge1$ the root equation gives $|z|^{m+1}\le2$, and for $|z|\le1$ it gives $1\le2|z|^m$. Hence these units also have unboundedly many expanding conjugates. [Smyth's lower bound](https://doi.org/10.1112/blms/3.2.169)

Put $A=m+1$, $B=2m+1$. Iterating $1=\beta_m^{-A}+\beta_m^{-B}$ gives, for every $r\ge1$,
```math
           1=\beta_m^{-rB}+\sum_{j=0}^{r-1}\beta_m^{-jB-A}.
```
All terms on the right are positive, so subtracting them from the left gives a primitive relation of weight $r+2$. Read the absolute exponents in increasing order. Their gaps are $A$, then $r-1$ copies of $B$, then $B-A=m$. Thus the exponent gaps again have minimum $m$ and gcd one. The same product-ratio bound holds for every arity. Nevertheless every $D_m$ has squared coefficient norm three, so the uniform exponential count theorem for nonreciprocal factors applies with a single constant to all these units. The obstruction concerns the choice of an initial pair by these products. It leaves open a count using arguments of the conjugates or algebraic constraints among the possible shifts. [Uniform count for nonreciprocal factors of bounded coefficient norm](../2026-12-11/counting-primitive-returns-at-nonreciprocal-factors-of-any-bounded-norm-polynomial.md)
