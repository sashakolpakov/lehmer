# Eight random permutations recover every subset at a fixed measure

Let $p$ be prime, $n=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n\rfloor$, and let $x\in\mathbb F_p^\times$ have order at least $n$. Each reading chooses a permutation $\pi$ of the $a$ exponents and returns $\sum_{i<a}w_i x^{\pi(i)}$ for the binary input $w$. Suppose the list has a collision and its lift $\alpha$ has $H=\ln M(\alpha)\ge(\ln 2)/5$. **Eight independent uniform permutations distinguish every binary input with probability tending to one, uniformly as $a\to\infty$.** The expected number of surviving nonzero ternary differences tends to zero. If the list has no collision, every single reading already distinguishes its inputs. [Exact lift and permutation model](random-permutations-that-recover-every-subset-of-a-prime-power-list.md)

## The two Fourier frequencies of a difference

Write the proportions of minus signs, zeros and plus signs as $(m,z,b)$ and their entropy as $h$. For the corresponding independent digits let $\phi(y)=m e^{-2\pi i y}+z+b e^{2\pi i y}$. Set $u=\sin^2(\pi y)$ and $v=4u(1-u)=\sin^2(2\pi y)$. Then

```math
 |\phi(y)|^2=Q(u)=1-4z(1-z)u-4mbv.
```

For $0<q<1$ put $S(q)=\sum_{j\in\mathbb Z}q^{j^2}$ and $K_q(y)=\sum_j q^{j^2}e^{2\pi i jy}/S(q)$. Suppose that, uniformly for all real $y$, one of the following holds for the given type and $q$.

```math
 |\phi(y)|^4\le K_q(y),\qquad
 |\phi(y)|^4\le K_q(2y),\qquad
 |\phi(y)|^8\le K_q(y)K_q(2y).
```

In all three cases the probability $P$ that a uniform permutation of the type gives a zero sum satisfies

```math
 P\le(a+1)^3e^{-aJ},\qquad
 J=\tfrac14\ln\!\frac{S(q)}{S(q^{e^{8H}})} .
```

Indeed, conditioning independent digits on their counts costs at most $(a+1)^3$, and signed zero sums lift exactly. Apply the stride argument with $r=4$ to the integral of the characteristic function over the native character torus. The four groups in Hölder's inequality raise each site's modulus to its fourth power. Within a group the reflected-polynomial estimate bounds the integral of the product of the $K_q(y_i)$ by $`[S(q^{e^{8H}})/S(q)]^{\#\mathrm{sites}}`$. Doubling every character preserves Haar measure and gives the same bound for the doubled phases. Cauchy–Schwarz gives that bound for the geometric mean. Multiplying the fourth roots of the four estimates yields the claim. [Stride, independent residue classes and Gaussian estimate](random-permutations-that-recover-every-subset-of-a-prime-power-list.md#a-bound-using-all-conjugates)

## A finite polynomial certificate on the whole simplex

The product formula for the theta function gives

```math
 K_q(y)=\prod_{j\ge1,\ j\ {\rm odd}}(1-c_j u),
 \qquad c_j=\frac{4q^j}{(1+q^j)^2}.
```

Keep $j=1,3,5$ and bound the remaining product from below by $1-4q^7 u/(1-q^2)$. This gives a polynomial $L_q(u)$ of degree four below $K_q(y)$. All four factors are nonnegative on $[0,1]$ for the rational values of $q$ used below. [Jacobi's product for the third theta function](https://dlmf.nist.gov/20.5.E3)

The checker bisects the three edges of a probability triangle to obtain four smaller triangles. On each triangle the minima of $z(1-z)$ and $mb$ occur at vertices by concavity and log-concavity, respectively. Substitution of those minima in $Q$ gives a common nonnegative upper bound $`Q_*(u)`$. The entropy is at most $\ln3$ and at most the largest cross-entropy against the centroid at one of the three vertices, since this cross-entropy is affine in the type.

For each Fourier triangle the checker finds a rational $q$ such that $8J-h\ge\ln(10001/10000)$ throughout the triangle. It uses $e^{8H}\ge2^{8/5}>97/32$ and rational upper and lower sums for $S$. It proves one of

```math
 L_q(u)\ge Q_*(u)^2,\qquad
 L_q(v)\ge Q_*(u)^2,\qquad
 L_q(u)L_q(v)\ge Q_*(u)^4
```

on the entire closed unit interval. After division of the difference by $u$, nonnegative Bernstein coefficients on dyadic subintervals certify the inequalities. The 544 leaf triangles comprise 182 for the first frequency, 202 for the doubled frequency, 124 for their geometric mean and 36 near a constant type. The finest simplex denominator is 2048. The entropy bound gives $T P^8\le (a+1)^{24}(10000/10001)^a$ on every Fourier triangle, where $T$ is the number of words of the type. There are at most $(a+1)^3$ types. [Exact certificate using Python's standard library](verify_eight_random_permutations.py)

## The neighborhoods of the three constant types

Let $s=a(1-\max(m,z,b))$ and $\theta=s/a$. On the 36 remaining triangles $\theta\le1/40$. Apply the sparse count of the permutation estimate on the native torus. At any width $L$ the native powers admit a dissociated mask of size at least $17L/360$ under the stated measure assumption. Its $L+a-1$ clipped translates cover every observed site with multiplicity equal to its size. The moment estimate therefore holds with density at least $(17/360)L/(L+a-1)$. Let $L\to\infty$ at fixed observed width to use $\rho=17/360$. Only the original width enters the transfer of signed zero sums back to the prime. [Dissociation at every native width](decoding-a-binary-power-cube-from-its-real-relation-space.md) · [Coefficient estimate near a constant type](random-permutations-that-recover-every-subset-of-a-prime-power-list.md#types-close-to-constant)

For $s>0$, use $T\le(2e/\theta)^s$ in the sparse count. Up to the factor $8^8(s+1)^{16}$, the resulting bound on $TP^8$ is $F(\theta)^s$ with

```math
 F(\theta)=\frac{2e}{\theta}
     \big[e(1+360/17)e^{-2(39/40)}\theta\big]^4 .
```

This increases to $F(1/40)=80(377/680)^4e^{-14/5}<0.47$. There are at most $3(s+1)$ types per value of $s$. Each fixed $s$ contributes $o(1)$, and the geometric tail dominates the polynomial factors. Both nonzero constant types have zero survival probability. Adding the estimates proves the theorem.

For this first-moment argument the balanced type has entropy $\ln3$, while Poisson summation gives $J\le H$ at every $q$ and stride. At $H=(\ln2)/5$, seven times that ceiling is less than $\ln3$. An improvement to seven by this counting argument would therefore require more information about the actual zero-sum probabilities or the set of differences that need to be counted.
