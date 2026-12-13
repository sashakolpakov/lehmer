# An Abel series for pairs of power preimages of slow binary multipliers

For a nonzero field element $`x`$, let $`K_m(x)`$ be the number of sums of subsets of $`1,x,\ldots,x^{m-1}`$. Fix $`0<u<\ln2`$ and $`0<w<1`$. Write $`T(x)`$ for the least positive $`m`$ with $`K_m(x)<e^{um}`$, taking $`T=\infty`$ if the set is empty. In the prime field let $`f_{p,k}(x)`$ count solutions of $`y^k=x`$. Take the arithmetic mean over primes $`X<p\le2X`$. For any fixed $`0<\eta<1/2`$ define

```math
 a_k=\lim_{X\to\infty}\mathbb E_p
 \sum_{\substack{x\in\mathbb F_p^\times,\ {\rm ord}(x)>p^{1/3}\\ T(x)\le\eta\ln p/u}}
                    w^{T(x)} f_{p,k}(x)^2,
 \qquad F(z)=\sum_{k\ge1}a_kz^k .                                           \tag{1}
```

The limit exists and is independent of $`\eta`$. For $`w<e^{-u}`$ one may also count all widths. For each primitive $`q`$-th root $`\xi`$, the limit

```math
 R(q)=\lim_{v\downarrow0}\frac{v}{\ln(1/v)}F(\xi e^{-v})                   \tag{2}
```

exists and depends only on $`q`$. Let $`\mathcal P_u`$ contain one monic irreducible polynomial per conjugacy class of algebraic units of infinite multiplicative order with finite $`T`$. Use $`T_P`$ for that width and $`W=\sum_{P\in\mathcal P_u}w^{T_P}`$. Then $`W\le qR(q)\ll_{u,w}1`$ for every $`q`$. One such polynomial gives a logarithmic singularity divided by $`v`$ at every rational angle, even though each normalized summand in (2) tends to zero individually. The unit circle is then a natural boundary. If the set is empty, $`F`$ vanishes identically.

## Recovering the algebraic sources from finite fields

At fixed width $`m`$, a strict deficit forces two distinct words to agree. Factor their signed polynomial difference after removing a monomial. Both end coefficients are units, so all factors can be taken monic with constant coefficient $`\pm1`$. There are finitely many possible factors through width $`m`$. Away from finitely many primes, distinct factors have disjoint roots, and every word equality through width $`m`$ at a reduced root agrees with the equality at the algebraic root. This follows by excluding the prime divisors of the finitely many nonzero resultants. Cyclotomic roots have bounded order. For a fixed infinite-order algebraic unit $`\alpha`$, the logarithms of the absolute norms of $`\alpha^j-1`$ are $`O_\alpha(j+1)`$. Among primes in the dyad, $`O_\alpha(X^{2/3}/\ln X)`$ can give any reduced conjugate order at most $`(2X)^{1/3}`$.

At fixed $`m,k`$, away from the finite discriminant exceptions the triples $`(x,y_1,y_2)`$ with $`y_1^k=y_2^k=x`$ above a given polynomial reduce as a finite Galois set. Chebotarev and the orbit-counting lemma identify their mean with the number $`a_{P,k}`$ of orbits of the absolute Galois group of $`K=\mathbb Q(\alpha)`$ on ordered pairs of $`k`$-th roots of one chosen root $`\alpha`$ of $`P`$. Indeed the full group acts transitively on the conjugate bases. Thus the mean contribution of width $`m`$ is $`\sum_{T_P=m}w^m a_{P,k}`$.

For the cutoff in (1), on each dyad take $`m\le\eta\ln(2X)/u`$ and $`M=e^{um}`$. The averaged resultant and the norm bound for pairs of distinct native values give a factor $`P`$ of degree less than $`m`$ with $`K_m(\alpha)\le2M`$ at each deficient mark, apart from $`O_u(M^2(\ln(2X))^3)`$ pairs $`(p,x)`$ for that $`m`$. Those estimates use only $`m=O_u(\ln X)`$ and $`2^{-m}=o(1/M)`$ for growing $`m`$. The fair signed-word collision bound gives $`K_m(\alpha)\ge[2/\vartheta(M(P)^2\ln2)]^m`$, where $`M(P)`$ is the ordinary Mahler measure and $`\vartheta(t)=\sum_{j\in\mathbb Z}e^{-tj^2}`$. As $`\vartheta(t)\to1`$, this bounds $`M(P)`$ by a constant depending only on $`u`$. The bounded-measure polynomial count bounds the number of marks covered this way, per prime and width, by $`m\exp(O_u(m/\ln(2m)))`$. Summing all exceptions over the widths costs $`X^{2\eta-1+o(1)}`$ in the mean. The remaining width tail tends to zero uniformly after multiplying by $`w^m k^2`$. This proves (1) and $`a_k=\sum_P w^{T_P}a_{P,k}`$. The same measure cap and count apply to the native catalogue at width $`m`$. [Resultant and norm bounds (3)–(4)](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md) · [Signed-word bound](../../solved-conjectures/research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md) · [Bounded-measure polynomial count](counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

## The full-width finite-field statistic has a sharp cutoff

For a fair pair of words, each deficient base contributes at least $`e^{-um}-2^{-m}`$ to the probability of a collision between distinct words. A nonzero difference has at most $`m-1`$ roots in any prime field. Summing the probabilities bounds the number of deficient bases by $`O_u(m e^{um})`$ pointwise. This gives a summable majorant for the full-width statistic at every $`w<e^{-u}`$.

Every base qualifies by $`m_p=\lfloor\ln p/u\rfloor+1`$ since $`K_{m_p}\le p`$. At most $`O(p^{2/3})`$ bases have order at most $`p^{1/3}`$, by summing the order bounds. For $`w>e^{-u}`$ the full-width coefficient at $`k=1`$ is consequently $`\gg_w p^{1+\ln(w)/u}`$. At $`w=e^{-u}`$ there is an additional contribution that escapes every fixed window. Indeed $`\sum_x f_{p,k}(x)^2=(p-1)\gcd(k,p-1)`$. Removing the low-order bases and all widths up to a fixed $`B`$ costs $`O_{B,k,u}(1+p^{2/3})`$ in this unweighted sum. Each remaining base has weight at least $`e^{-um_p}\ge e^{-u}/p`$. The dyadic prime mean of $`\gcd(k,p-1)`$ tends to $`\tau(k)`$ by expanding the gcd into a totient sum and applying the prime number theorem in the finitely many fixed progressions. First average, then send $`B`$ to infinity. The unrestricted liminf is at least $`a_k+e^{-u}\tau(k)`$. This term is present even when $`\mathcal P_u`$ is empty.

## The orbit count for a single source

Choose compatible radicals of $`\alpha`$ and compatible roots of unity. The image $`J_P`$ of the absolute Galois group of $`K`$ acts on their labels through $`G=\widehat{\mathbb Z}\rtimes\widehat{\mathbb Z}^{\times}`$. Write $`d=\deg P`$ and $`H=\ln M(P)`$. The image on roots of unity has index at most $`d`$. Over $`K(\mu_\infty)`$ the degree $`b`$ of a $`k`$-th radical $`\gamma`$ divides $`k`$ and $`\gamma^b\in K(\mu_\infty)`$, since the radical extension acts by translations. This infinite-order number has height $`bH/(kd)`$ and degree at most $`d`$ over $`\mathbb Q^{\rm ab}`$. The relative height lower bound gives $`k/b\ll H(\ln(2d))^4`$. The translation subgroup thus has uniformly bounded index at every finite level, which also bounds its index in the inverse limit. The compact image is open, and its index satisfies $`I_P=[G:J_P]\ll_u d(\ln(2d))^4`$. Its coset action factors through a single finite modulus depending on $`P`$. [Relative height estimate with corrected constant, Theorem 1.2](https://arxiv.org/pdf/2612.08848#page=2)

On ordered pairs in $`\mathbb Z/k`$, the full affine group has one orbit for every exact additive order $`t\mid k`$ of the difference. The stabilizer of $`(0,k/t)`$ requires translation zero modulo $`k`$ and unit part one modulo $`t`$. The number of $`J_P`$-orbits inside that orbit is the stabilizer-fixed dimension in the coset representation $`V=\mathbb C[J_P\backslash G]`$, by double cosets. First split $`V`$ by exact conductor $`r`$ of translation characters, grouping together all characters of that conductor. Units preserve each such space, on which the finite abelian unit action splits by multiplicative character. Let $`b_P(r,s)`$ be the dimension of the part with exact multiplicative conductor $`s`$ in that space. These are nonnegative integers of sum $`I_P`$, and $`b_P(1,1)=1`$ by transitivity. Translations by multiples of $`k`$ select $`r\mid k`$. Units congruent to one modulo $`t`$ select $`s\mid t`$. Summing in $`t`$ gives the exact formula

```math
 a_{P,k}=\sum_{r\mid k,\ s\mid k}b_P(r,s)\tau(k/s),
 \qquad \tau(k)\le a_{P,k}\le I_P\tau(k).                                 \tag{3}
```

Every occurring $`r`$ satisfies $`\varphi(r)\le I_P`$ because units permute all primitive additive characters of conductor $`r`$ transitively. In particular $`r\le2I_P^2`$ by the product formula for $`\varphi`$. Since $`d<T_P`$ and the number of sources of width $`m`$ is subexponential in $`m`$, the sum $`\sum_P w^{T_P}I_P^j`$ is finite for every fixed $`j`$. Formula (3) gives absolute convergence of $`F`$ inside the disk.

## Rational directions in the disk

In a term of (3) put $`k=sn`$, $`h=r/\gcd(r,s)`$, $`q'=q/\gcd(q,s)`$, and $`D={\rm lcm}(h,q')`$. Its series is $`\sum_{h\mid n}\tau(n)z^{sn}`$. Its contribution per dimension to (2) is the nonnegative real number

```math
 B_q(r,s)=\frac1{sD}\sum_{i\bmod D}
   \frac{\gcd(i,h)}{h}\,{\bf1}_{q'\mid {\rm lcm}(i,h)}.                  \tag{4}
```

To see this, write $`n=ij`$. For fixed $`i`$, the mean over a period in $`j`$ of $`{\bf1}_{h\mid ij}\xi^{sij}`$ equals $`\gcd(i,h)/h`$ if $`q'\mid{\rm lcm}(i,h)`$, and zero otherwise. Call this periodic function of $`i`$ $`b(i)`$. The hyperbola decomposition through $`ij\le N`$ has two equal halves $`i\le\sqrt N`$ and a square of size $`O(N)`$ to subtract. Each half is $`N\sum_{i\le\sqrt N}b(i)/i+O_D(\sqrt N)`$. Its harmonic sum equals $`(sB_q)\ln N/2+O_D(1)`$. Hence the partial sums are $`sB_q N\ln N+O_D(N)`$. Exponential partial summation at scale $`sv`$ proves (4). In particular $`B_q(1,1)=1/q`$. To sum (4) over the sources at fixed $`q`$, dominate the absolute values before taking the limit using (3) and $`\sum_{k\ge1}\tau(k)e^{-vk}=O(v^{-1}\ln(1/v))`$. The latter follows from the same hyperbola calculation at $`q=1`$. Rational-angle expansions for unrestricted Lambert series are classical. [Dorigoni and Kleinschmidt](https://arxiv.org/abs/2001.11035)

There is a uniform bound in $`q`$. Put $`Q=\prod_{\ell:\,v_\ell(q')>v_\ell(h)}\ell^{v_\ell(q')}`$. The indicator in (4) requires precisely $`Q\mid i`$. Expanding the gcd into a totient sum gives

```math
 B_q(r,s)=\frac1{sh}\sum_{a\mid h}\frac{\varphi(a)}{{\rm lcm}(a,Q)},
 \qquad qB_q(r,s)\le\tau(h).                                                 \tag{5}
```

For the inequality use $`q/s\le q'`$, $`q'/Q\mid h`$, and $`\gcd(a,Q)\le h/(q'/Q)`$ since the primes of $`Q`$ are coprime to $`q'/Q`$ and $`a\mid h`$. Each scaled summand is at most one. Thus $`W\le qR(q)\le\sum_P w^{T_P}\sum_{r,s}b_P(r,s)\tau(r/\gcd(r,s))<\infty`$. Positivity and the natural boundary follow. Growth $`\sim R(q)\ln(1/v)/v`$ is incompatible with a removable singularity or a pole of any integer order.

Two denominator limits can be read off from the same finite-field counts. When $`\gcd(q,rs)=1`$, equation (5) gives $`qB_q=B_1`$. Along $`q=n!`$, eventually $`s\mid q`$, $`Q=q/s`$ and $`h\mid Q`$, so $`qB_q=1`$. The summable bound in (5) gives

```math
 \lim_{\substack{q\to\infty\\q\ {\rm prime}}}qR(q)=R(1),
 \qquad \lim_{n\to\infty}n!R(n!)=\sum_P w^{T_P} I_P.                       \tag{6}
```

These limits are equal precisely when every source has full affine image. Indeed $`B_1\le1`$, with equality only for $`r=s=1`$, and this trivial summand has dimension one for each source.

## How small the signal can be

The finite ratios $`m^{-1}\ln K_m(\alpha)`$ have infimum equal to their limit by concatenation. The growth rate lies between $`(1/8)\min(\ln 2,H)`$ and $`H`$. The lower bound follows by retaining a fraction at least $`(1/2)\min(1,H/(2\ln4))`$ of the positions on which every binary sum is distinct. The upper bound follows by counting sums in the conjugate embedding with a fixed lattice fundamental domain. Nonunit primitive minimal polynomials other than the factor $`X`$ have Mahler measure at least two, from the leading or constant coefficient. Consequently Lehmer's conjecture is equivalent to the existence of $`u>0`$ for which (2) vanishes at one prescribed rational angle. This is a test on the finite fields themselves via (1). [Dissociated positions, inequality (2)](../../solved-conjectures/research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md) · [Binary support growth and the conjugate embedding bound](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md)

Unconditionally, for fixed $`w<1`$, all these signals satisfy, for sufficiently small $`u>0`$ and absolute $`c>0`$,

```math
 0\le\sup_{q\ge1}qR(q)\ll_w
 \exp\!\left[-c_w\exp\!\left(cu^{-1/3}\ln(1/u)\right)\right].              \tag{7}
```

Indeed a contributing source satisfies $`H\le 8u`$ in this range. Dobrowolski's estimate gives $`\ln d/\ln\ln d\gg u^{-1/3}`$ in large degree. Northcott's theorem excludes bounded degrees for small $`u`$, and inversion gives $`\ln d\gg u^{-1/3}\ln(1/u)`$. Every contributing width exceeds this degree. Sum the uniform bound following (5) using a *single* fixed Mahler cap, the associated subexponential width census, and the polynomial index bound. The tail from width $`m_0`$ is $`O_w(\exp(-c_w m_0))`$. At the concrete rate $`u=(\ln2)/4`$, the degree-ten Lehmer polynomial has $`T_P\le8192`$ by the conjugate-box estimate, so $`qR(q)\ge w^{8192}`$ at every rational angle. A proof of vanishing at some positive rate is still needed. [Dobrowolski bound, Theorem 1.1](https://arxiv.org/pdf/2612.08848#page=1) · [Degree-ten width certificate](the-limiting-sizes-of-all-slow-multiplicative-classes-in-a-prime-field.md)

## Comparing the two opposite real directions

For a prime $`\ell`$, equation (4) has a simpler form. If $`\ell\mid rs`$, every exponent in the corresponding series is a multiple of $`\ell`$, and $`B_\ell(r,s)=B_1(r,s)`$. If $`\ell\nmid rs`$, equation (5) gives $`\ell B_\ell(r,s)=B_1(r,s)`$. In particular

```math
   2R(2)-R(1)=\sum_P w^{T_P}\sum_{2\mid rs} b_P(r,s)B_1(r,s)
    \ \ge\ \frac34\sum_{P:\ \alpha\in\mathbb Q(\alpha)^{\times2}} w^{T_P}.     \tag{8}
```

For the inequality, the full affine group modulo two has a parity character on its translations. Its multiplicity in the coset representation is $`b_P(2,1)`$. A transitive coset representation contains this one-dimensional character once if it is trivial on $`J_P`$, and zero times otherwise. It is trivial there exactly when both square roots of $`\alpha`$ are defined over $`\mathbb Q(\alpha)`$. The contribution of this character is $`B_1(2,1)=3/4`$ by (4).

The sum on the right of (8) is precisely the weighted prime mean of the quadratic character on the bases at their first deficient width for $`w<e^{-u}`$. For the cutoff in (1) the same identity holds for all $`w<1`$ by the uniform width-tail bound. The squared-order cutoff in the quadratic test gives the same fixed-width means by the norm argument. Thus **equality $`2R(2)=R(1)`$ alone at a rate $`u>0`$** would give $`\ln M(\alpha)\ge u/2`$ for every nontorsion algebraic unit. This conclusion allows a positive common value. It follows by repeatedly squaring an arbitrary putative unit below the threshold until the first equal-field step, as in the quadratic test. [Quadratic excess and the squaring argument](quadratic-residues-among-slow-binary-multipliers.md)
