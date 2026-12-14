# How many slow sources can share their reductions at small primes?

Let $f_1,\ldots,f_N$ be distinct monic irreducible integer polynomials, with degrees $d_i\ge1$, total degree $D$, and $H_i=\ln M(f_i)$. For a prime $p$ let $L_p$ be the degree of the least common multiple of their reductions in $\mathbb F_p[T]$, retaining multiplicities. For any finite set of auxiliary primes $\mathcal P$,

```math
 \sum_{p\in\mathcal P}(\ln p)\left(\frac{D}{L_p}-1\right)
 \le \ln D-\frac1D\sum_i\ln|\mathop{\mathrm{disc}}(f_i)|
               +2(1-1/D)\sum_i H_i.                                      \tag{1}
```

The left side measures common factors across all the primes simultaneously. In characteristic two, $\min(t,L_2)$ is exactly the entropy in bits of the joint remainders of a uniformly random binary word of width $t$. The map from $\mathbb F_2^t$ is linear and its kernel consists of the multiples of the least common multiple of degree below $t$.

### Counting the shared factors

For two polynomials $f_i,f_j$, the $p$-adic valuation of their resultant is at least the degree of the gcd of their reductions. Indeed multiplication by $f_j$ on $\mathbb Z[T]/(f_i)$ has determinant the resultant. The nullity after reducing its matrix modulo $p$ is the gcd degree, as seen by dividing $\bar f_i$ by that gcd in the kernel condition. Each zero diagonal entry modulo $p$ in Smith normal form costs a factor $p$.

For every irreducible $h$ over $\mathbb F_p$ and every positive multiplicity level $a$, let $n_{h,a}$ count those $i$ with $h^a\mid\bar f_i$. Sum over occupied levels, weighting each by $\deg h$. Their total weight is $L_p$ and the weighted sum of the $n_{h,a}$ is $D$. Cauchy–Schwarz gives

```math
 2\sum_{i\lt j}\deg\gcd(\bar f_i,\bar f_j)
     =\sum_{h,a}(\deg h)n_{h,a}(n_{h,a}-1)\ \ge\ D^2/L_p-D.
```

The discriminant of the product is the product of the individual discriminants and all pairwise squared resultants. At a root $z$ its Vandermonde row has norm at most $\sqrt D\max(1,|z|)^{D-1}$. Hadamard bounds the absolute discriminant of the product by $D^D\exp(2(D-1)\sum_iH_i)$. Combining the integer divisibilities, taking logs, and dividing by $D$ proves (1). [Earlier two-polynomial congruence bound](../../research/lehmer-mahler-measure/when-two-geometric-walks-have-the-same-dyadic-relation-code.md#when-the-code-recovers-the-polynomial)

### One common polynomial modulo an integer

Suppose every $d_i=d$, $H_i\le H$, and all the polynomials are congruent to the same polynomial modulo an integer $Q\ge2$. Writing $f_j=f_i+Q R$ shows $`Q^d\mid\mathop{\mathrm{Res}}(f_i,f_j)`$, including prime power moduli. Put $`\Delta_i=d\ln d-\ln|\mathop{\mathrm{disc}}(f_i)|`$. The preceding determinant proof gives

```math
 (N-1)\ln Q\ \le\ \ln N+\frac1N\sum_i\frac{\Delta_i}{d}+2NH.           \tag{2}
```

At $2H<\ln Q$ this bounds $N$ uniformly in the degree whenever the mean $\Delta_i/d$ stays bounded. Without that condition $\Delta_i/d\le\ln d$ still gives $N=O_{H,Q}(\ln(2d))$. If $Q\ge d^c$ for fixed $c>0$ and $H$ is fixed, the bound is $O_{H,c}(1)$ as $d\to\infty$. Different factors at different auxiliary primes are also allowed in (1). For example if $L_p\le C_p d$, use the left side $\sum_p(\ln p)(N/C_p-1)$ instead in (2).

For the count of spacing-one sources, write $b(f)$ for the limiting fraction of positions that can be retained under the nonempty weighted cap. At $b(f)<s<17/40$ the native dissociation estimate implies $H_i\le20s\ln(10)/(17-40s)$. In particular $s=1/20$ permits $H=(\ln10)/15$, so $2H<\ln2$. An unbounded family at that threshold in one fixed mod-two residue for its degree would force the mean discriminant deficit in (2) to grow at least linearly in $N$, up to the logarithmic term. [Explicit weighted cutoff](which-coefficient-patterns-force-a-positive-fraction-of-powers.md#a-computable-lower-bound-from-the-number-of-terms) · [Intrinsic spacing and its prime mean](counting-weighted-failures-with-return-spacing-one.md)

### Genuine spacing-one sources with disjoint reductions

Consider the polynomial of Boyd and Mossinghoff

```math
 F(X,Y)=(1+X)(1+XY^2)+(1+X+X^2)Y,\qquad m=\ln M(F).
```

At every $s>m/\ln(3/2)$, there are infinitely many nontorsion units of intrinsic spacing one and $b(f)<s$ whose minimal polynomials are pairwise coprime modulo every prime in a prescribed finite set. The published numerical value $M(F)=1.255433866\ldots$ gives $m/\ln(3/2)=0.56103772\ldots$. The existing rational certificate gives $M(F)<1.256$. The short integral estimate below gives $1<M(F)<1.27$ without quadrature. [Boyd and Mossinghoff, *Small Limit Points of Mahler's Measure*](https://doi.org/10.1080/10586458.2005.10128936) · [The curve and its specializations](../../research/lehmer-mahler-measure/expanding-places-and-factor-degrees-at-boyds-small-limit-point.md) · [Exact rational quadrature](../../research/lehmer-mahler-measure/verify_boyd_curve_measure.py)

For $n\ge3$ set $F_n(T)=F(T,-T^n)$. Its seven distinct terms are positive at $0,1,2n+1,2n+2$ and negative at $n,n+1,n+2$. The Boyd–Lawton theorem gives $\ln M(F_n)\to m$ since replacing the second torus coordinate by its negative preserves Haar measure and the shortest integer relation on $(1,n)$ has maximum norm $n$. Thus for large $n$ there is a nontorsion factor $g_n$, and every such factor satisfies $\ln M(g_n)\le\ln M(F_n)<s\ln(3/2)$. The factors are unit polynomials since $F_n$ is monic with constant one. For a fixed root $z$ of $g_n$, its width-$`t`$ binary support has size at most $O_z(t^{O_z(1)}M(g_n)^t)$ by packing the sums in the lattice of conjugate embeddings. Summation of the weights of all nonempty subsets on a valid mask of size $B$ requires at least $(3/2)^B-1$ endpoints, giving $b(g_n)\le\ln M(g_n)/\ln(3/2)<s$. [Boyd–Lawton theorem](https://dms.umontreal.ca/~mlalin/Boyd-Lawton-gen-fv.pdf#page=1) · [Native endpoint packing](how-powers-and-squarefree-twists-amplify-the-count-of-weighted-failures.md#a-different-failing-polynomial-for-every-pair-of-indices)

Every nontorsion factor has spacing one. Indeed the seven-term signed return decomposes into indecomposable zero subsets. If a prime $\ell$ divided the intrinsic spacing, the terms in each residue class modulo $\ell$ would sum to zero separately. A nonempty class needs at least three terms at a nontorsion root. For $\ell\ge3$ the consecutive exponents $n,n+1,n+2$ already occupy three classes, requiring at least nine terms. For $\ell=2$, if $n$ is even the odd class sum is $T(1-T^n+T^{2n})$. If $n$ is odd the even class sum is $1-T^{n+1}+T^{2(n+1)}$. Both have only roots of unity among nonzero roots. The existence of the signed return rules out spacing zero. [Definition and decomposition into residue classes](counting-weighted-failures-with-return-spacing-one.md#how-many-polynomials-can-give-the-same-spacing-one-source)

Fix a finite list of earlier polynomials and a finite set of primes. Take $n$ divisible by the multiplicative orders of all roots of the earlier reductions at those primes. Every such root $u$ is nonzero. Then $F_n(u)=F(u,-1)=(1+u)^2-(1+u+u^2)=u$, so every factor avoids every earlier root. Induction proves the asserted coprimality.

Even the auxiliary set can grow with the later degree in each pair. Prescribe any nondecreasing $\omega(t)\to\infty$. For a previous family with degrees at most $E$, take $n$ to be the lcm of the primes $p\le Y$ and all $p^j-1$ for $1\le j\le E$, $p\le Y$. Chebyshev's bound $\sum_{p\le Y}\ln p=O(Y)$ gives $\ln(2n+2)\le C_E Y$. The degree $d$ of any chosen nontorsion factor of $F_n$ tends to infinity as $n\to\infty$. Indeed bounded degree and bounded measure permit only finitely many polynomials, and at a fixed nontorsion root $u$ the quadratic $F(u,Y)$ has at most two roots, whereas the values $-u^n$ are all distinct. Choose $Y$ large enough that $\omega(Y)\ge\max(C_E,1)$ and $d$ exceeds all earlier degrees. Since $d\le2n+2$, we have $\ln d/\omega(\ln d)\le Y$ for large $d$, considering separately $\ln d\le Y$ and $\ln d>Y$. Thus the later polynomial is coprime to every earlier polynomial at **all primes** through $\ln d/\omega(\ln d)$.

### An elementary ceiling for the measure of the curve

Put $u=2\cos(\theta/2)$ and $X=e^{i\theta}$. Away from $X=-1$, writing $Z=e^{i\theta/2}Y$ gives $F(X,Y)=(1+X)(Z^2+(u-1/u)Z+1)$. Jensen's formula for this quadratic gives the log measure at $X$ as $`\ln|u|+\mathop{\mathrm{arcosh}}(\max(1,|u-1/u|/2))`$. The first term has mean zero. The second exceeds $v\ge0$ exactly when $0<|u|<1/(\sqrt{1+c^2}+c)$, apart from endpoints, with $c=\cosh v$. Integrating the lengths of these angular intervals gives

```math
 m=\frac2\pi\int_0^\infty \arcsin\!\left(\frac1{2(\sqrt{1+c^2}+c)}\right)dv.
```

For $a=\sqrt2-1$ and $c\ge1$, one has $\sqrt{1+c^2}-c\ge a/c$. The argument of the arcsine is at most $a/2$, and on this interval $\arcsin z\le z/\sqrt{1-a^2/4}$. The substitution $w=\sinh v$ now yields

```math
 0\lt m\le\frac{1}{\pi\sqrt{1-a^2/4}}\int_0^\infty\frac{dw}{2w^2+2+a}
       =\frac1{\sqrt{10+6\sqrt2}}<\frac7{30}<\frac{54}{227}\le\ln(1.27).
```

At arbitrarily small $s$ the torsion case shows why the infinite-order assumption matters. A primitive $`\ell`$th root for an odd prime $\ell$ has spacing one, witnessed by the indecomposable relation $1+T+\cdots+T^{\ell-1}$. Its support grows polynomially at fixed $\ell$, hence $b=0$. Distinct prime indices outside the auxiliary prime set give pairwise coprime reductions and $L_p=D$. The nontorsion construction above proves this equality at every $s>m/\ln(3/2)$. An oscillation estimate for the same specializations extends it to $s=m/\ln(3/2)$, with the same growing prime range. Counting the spacing-one classes at all sufficiently small fixed thresholds remains open. [Coprime reductions at the strict endpoint](oscillation-at-the-seven-term-mahler-limit.md#a-below-limit-index-avoiding-prescribed-modular-roots)
