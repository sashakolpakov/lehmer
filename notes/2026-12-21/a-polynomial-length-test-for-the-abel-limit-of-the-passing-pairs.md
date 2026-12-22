# A polynomial length test for the Abel limit of the passing pairs

The previous [two-multiplier test](detecting-the-gap-by-two-passing-multipliers-at-one-prime.md) uses a word of length $D^{A\lceil\sqrt D\rceil}$ and primes of bit length $D^{2A\lceil\sqrt D\rceil}$. Here both the bit length and the full word length are the **same polynomial in the degree**. The number of words is still exponential in the bit length.

## The two ranks and one count

Fix integers $B\ge128$ and $b\ge300$ and put $\rho=(\ln2)/b$. For example take $B=128$ and $b=300$. At each even $D\ge2$ put

```math
          m=D^B,\qquad u=\left\lfloor\frac{m}{4\lceil\log_2 m\rceil}\right\rfloor,\qquad
          \Pi=\prod_{1\le q\le 2D^2}(X^q-1)^D,\qquad l=\deg\Pi .
```

Thus $l=O(D^5)$. At an $m$-bit prime $p$ take $x$ of order at least $m$. In the space $`\mathbb Q[X]_{<s}`$ of polynomials of degree below $s$, let $`L_s`$ be the span of differences of binary words giving equal sums at $x$. From these rows alone define

```math
   U_s=\left\{A\in\mathbb Q[X]_{\lt s}:
                 \Pi A\in\sum_{i=0}^l X^i L_s\right\},
          \qquad r_s=s-\dim U_s .                                    \tag{1}
```

Let $W$ count the distinct subset sums on $1,x,\ldots,x^{m-1}$. Retain $x$ when

```math
                    \boxed{W^b\le2^m,\qquad r_u=r_m=D.}              \tag{2}
```

All input rows come from the single full binary partition, by zero padding for the prefix. The ranks use two ordinary systems of rational linear equations. The polynomial $\Pi$ is fixed before the prime and multiplier are chosen.

**Theorem.** At every sufficiently large $D$ and every $m$-bit prime, the retained inputs are precisely the scalar roots of the monic minimal polynomials of degree $D$ nontorsion units $\alpha$ satisfying

```math
                H(\alpha)=\ln M(\alpha)<\rho,\qquad
                S_m(\alpha)\le \rho m,                               \tag{3}
```

where $`S_m`$ is the log number of distinct binary sums in the number field. The partitions agree at every length through $m$. The polynomial is unique.

Consequently at $D=j!$, let $`E_j`$ be the integers $a\ge2$ with $k=2^a\le D$ for which some common prime admits two retained multipliers $x,y$ satisfying

```math
                            y^{2D}=x^{2Dk}.
```

Put $`t_j=|E_j|`$ and let $`s_j`$ indicate that some exponent occurs for the first time at $j$. The [Abel limit and single-arc criterion](a-single-arc-for-the-generating-function-of-passing-pairs.md) hold for these new coefficients, including

```math
       \boxed{\displaystyle
            \lim_j t_j=\lim_{z\uparrow1}(1-z)\sum_{j\ge2}t_j z^j
                =\#\{a\in\mathbb Z:a\ge2,\ 2^a h<\rho\},}            \tag{4}
```

where $h$ is the infimum of the positive log measures of algebraic units. If $`2^a h<\rho`$, the mean number of such pairs over $m$-bit primes grows at least as a positive constant times $`\tau(D_{\rm odd})`$ for fixed $a$, with $\tau$ the divisor count and $`D_{\rm odd}`$ the odd part. A bound for $`t_j`$ along an infinite subsequence would suffice for the gap, and remains open.

## Why the prefix and full test suffice

Every relation of width $u$ vanishing at the multiplier also vanishes at a common nontorsion unit $\alpha$ reducing to $x$. Here are the details. Since $`L_s\subseteq U_s`$, nonzero $`U_u`$ implies nonzero $`L_u`$ by (1) and injectivity of multiplication by $\Pi$. Take the rational span of all shifts by $0,\ldots,u-1$ of the signed relations at width $u$. Independent generating rows have lengths at most $\sqrt u$ in dimension at most $2u$, so the lattice they generate has covolume at most $`u^u<p`$. Here $u\ln u\le m(\ln 2)/4$. The index in its integral saturation is therefore below $p$, and every vector of the saturation vanishes at $x$. By the [polynomial Bézout argument](a-single-binary-partition-and-the-number-of-roots-off-the-unit-circle.md#why-the-relations-lift-at-this-prime), the monic gcd of the signed rows belongs to this saturation. Its leading and constant coefficients are units, since leading and initial zeros can be trimmed. An irreducible factor reducing to zero at $x$ gives $\alpha$ with minimal polynomial $P$. The factor has degree below $u$ and cannot be cyclotomic. Indeed a cyclotomic order would be at least $m$ and its totient at least $`m/(1+\log_2 m)>u`$ for large $m$.

Every member of $`U_u`$ is divisible by $P$ since $P$ is coprime to $\Pi$. Thus $d=\deg P\le D$. To pass to the full width use

```math
                  U_s+XU_s\subseteq U_{s+1}.
```

This follows by shifting the defining representation in (1). Once $`U_s`$ is nonzero, shifting a polynomial of largest degree increases the dimension by at least one, so $`r_{s+1}\le r_s`$. The endpoint ranks in (2) are equal, hence equality holds throughout and $`U_{s+1}=U_s+XU_s`$ for every intermediate step. Thus $P$ divides all of $`U_m`$, in particular $`L_m`$. Conversely any native equality reduces to one at $x$. The [small-count converse and volume bound](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) give $`H(\alpha)\le S_m(\alpha)/m\le\rho`$. Equality with $\rho$ is impossible because $M(\alpha)$ is an algebraic unit and its $`b`$th power cannot equal two.

By the [polynomial width statement (5)](the-finitely-many-cyclotomic-factors-of-a-late-rank-defect.md#polynomial-widths), for $s=u,m$ there is a cyclotomic product $`C_s`$ of degree at most $D$ such that $`L_s`$ contains every fitting multiple of $`PC_s`$. Indeed $`H(\alpha)<\rho\le(\ln2)/300<1/400`$ and $s\ge u\ge D^{127}\ge d^{126}$ eventually, so the explicit degree conclusion after (5) there gives $`\deg C_s\le d`$ for all sufficiently large $d$. Any bounded initial degrees satisfy full rank eventually by the earlier rank theorem. Each $`C_s`$ divides $\Pi$, since its factors have order at most $2D^2$ and multiplicity at most $D$. For every $A$ of degree below $s$ divisible by $P$, the polynomial $\Pi A$ is a fitting multiple of $`PC_s`$ at width $s+l$. All such multiples are spanned by the first $l+1$ shifts of the fitting multiples at width $s$. Therefore $`U_s`$ consists exactly of the fitting multiples of $P$, forcing $d=D$ and uniqueness.

Conversely every reduction of (3) has the same partition through $m$, since the log absolute norm of a nonzero signed reading is at most $`D\ln(2m)+mH(\alpha)<\ln p`$. The same argument on $\alpha^i-1$ for $`1\le i<m`$ gives the order condition. The preceding calculation with $`C_s`$ gives both ranks, proving (2).

## Prime counts with only one growing radical

At the polynomial bit length, working over one fixed field instead of adjoining radicals of every conjugate keeps the field degree small. We give the uniformity details.

Fix a nontorsion unit $\lambda$, write $K=\mathbb Q(\lambda)$, $d=[K:\mathbb Q]$, and let $K'$ be its normal closure. For $d\mid D$ choose $\alpha^{D/d}=\lambda$ and use

```math
                       F=K'(\mu_{2D},\alpha).
```

This is Galois over $K$ and over $K'$, since the conjugates of $\alpha$ over $K$ are among its rotations. The tower $\mathbb Q\subseteq K'\subseteq F$ makes $F$ almost normal. Its degree $N$ and absolute discriminant $\Delta$ satisfy

```math
                   N\ll_\lambda D^2,\qquad
                \ln(\Delta N^N)\ll_\lambda D^2\ln(2D).               \tag{5}
```

In fact adjoining a root of $X^e-u$ for a unit $u$ and $e\mid2D$ adds at most $\ln(2D)$ to the log root discriminant. The derivative of the relative minimal polynomial at this root divides $e$ times a unit by the monic factorization. The discriminant tower formula gives the bound, first for a primitive $`2D`$th root and then for $\alpha$.

Apply [Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/1803.02823#page=2) to $F/K$ at $2^{m-1}$ and $2^m$. By (5) both relative errors are $`O_{\lambda,N_0}(D^{-N_0})`$ for each $`N_0`$. A possible real zero $\beta$ also gives an error of this size if $1-\beta\ge1/(16\ln\Delta)$. Otherwise [Stark's descent for almost normal fields, Zykin, Theorem 6](https://arxiv.org/pdf/math/0411099#page=4) gives a quadratic subfield with the same zero. Only primes dividing $2D$ or the fixed discriminant of $K'$ can ramify in $F$. Thus the quadratic discriminant has absolute value $`O_\lambda(D)`$, since odd primes enter it at most once. The [quadratic case of (1.4)](https://arxiv.org/pdf/1803.02823#page=1) gives $`1-\beta\gg_\lambda D^{-1/2}`$, or the defining zero-free cutoff already suffices. So the exceptional logarithmic integral is negligible as well.

Consequently for each nonnegative class function bounded by a fixed power of $D$, summing on degree-one prime ideals of $K$ in this dyad and dividing by the number of **rational primes** in the dyad gives the group mean up to $`O_{\lambda,N_0}(D^{-N_0})`$. This follows by subtracting endpoints, summing the relative bounds over conjugacy classes, and using the same theorem summed over both classes of the fixed extension $\mathbb Q(i)/\mathbb Q$ for the rational denominator. This gives relative error $O(\exp(-c\sqrt m))$ in that denominator. The implied constant in the group-mean estimate may also depend on the fixed polynomial growth bound for the class function. Ideals of larger residue degree cost at most $`O_\lambda(2^{m/2})`$ terms. For large $D$ there is a bijection between these degree-one prime ideals over $p$ and the distinct scalar roots of the minimal polynomial of $\lambda$ modulo $p$, by exclusion of the fixed polynomial discriminant.

## The pairs and the angular integral

The [upper cutoff from the common norm](detecting-the-gap-by-two-passing-multipliers-at-one-prime.md#the-upper-cutoff-is-uniform-in-the-exponent) still applies since $D^3=o(m)$. In particular $`kH(\alpha)<\rho`$ for every pair, uniformly through $k=D$.

Fix dyadic $k\ge4$ with $`kh<\rho`$. Use the [two-unit construction](detecting-the-gap-by-two-passing-multipliers-at-one-prime.md#two-units-giving-full-radical-degrees) with $\lambda$ of degree $d$ and log measure below $\rho/k$. Set $\delta=[K(i):K]$, $n=D/(\delta d)$ at $D=j!$, and let $\omega$ generate the group of roots of unity of power-of-two order in $K(i)$, of order $w$. In $F$ take

```math
        \alpha^{\delta n}=\lambda,\qquad
        \zeta^n=\omega,\qquad \gamma=\zeta\alpha^k .
```

Indeed $nw\mid 2D$. The two coordinates have degree $D$ and log measures $H(\lambda),kH(\lambda)$ respectively. By the fixed positive slack, norm packing $`S_m\le mH+D\ln(8m)`$ gives (3) at each coordinate for all sufficiently large $j$. The possible orders of $\zeta$ include $`2^{v_2(n)}w a`$ for every odd divisor $a$ of $n$, by the [order calculation](detecting-the-gap-by-two-passing-multipliers-at-one-prime.md#a-simultaneous-pair-at-degree-d). Choosing one pair for each of these orders gives disjoint orbits even under $`\mathop{\mathrm{Gal}}(F/K)`$.

On the union of these orbits the fixed point count has group mean $`\tau(n_{\rm odd})`$ by Burnside's lemma. The coordinates of any fixed pair reduce to scalars at the corresponding degree-one prime ideal. Distinct coordinates reduce distinctly within each coordinate list by the polynomial discriminant bound $`D^D e^{2(D-1)\rho}<p`$. Nor can the same reduced pair occur at two different ideals over the same rational prime, since $x^{D/d}$ recovers the reduction of $\lambda$ and hence the ideal. The preceding prime estimate now gives a mean of at least

```math
                \tau(n_{\rm odd})-o(1)
                    \ge\frac{\tau(D_{\rm odd})}{\tau(d_{\rm odd})}-o(1)
```

for the ordered pairs in (2). In particular every fixed qualifying exponent occurs at every sufficiently large $j$.

This proves (4) by the same eventual inclusion and Abel summation as for the earlier test. Also $`kH(\alpha)<\rho`$ and the [degree estimate](the-second-term-in-the-fourth-root-bound.md) again give at most $`3\log_2 j+O(1)`$ first appearances through $j$. Thus the proof of the [single-arc criterion](a-single-arc-for-the-generating-function-of-passing-pairs.md#an-integral-on-one-arc) applies unchanged. For this polynomial version a positive gap is equivalent to boundedness on an infinite sequence of $N$ of

```math
        \int_I\left|\sum_{j=2}^N s_j e^{ij\theta}\right|\,d\theta
```

on some nonempty open arc $I$. We still only have the unconditional $`O_I(\sqrt{\ln(2N)})`$ estimate for this integral.
