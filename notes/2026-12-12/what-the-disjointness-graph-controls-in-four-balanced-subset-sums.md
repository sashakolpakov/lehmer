# What the disjointness graph controls in four balanced subset sums

Fix any prime $p$, any set of allowed nonzero multipliers $\mathcal X\subseteq\mathbb F_p^\times$, and a width $m\in32\mathbb N$. For four uniformly sampled labeled disjoint $m/16$-subsets $A,B,C,D$ of the $m$ sites, let $R(x)$ be the probability of $A(x)=B(x)$ and $C(x)=D(x)$, where $A(x)=\sum_{i\in A}x^i$. Write $Q(p)$ for the probability that these equalities hold at some $x\in\mathcal X$. Let $q(x)$ be the probability of just the first equality for a uniform disjoint pair of that size. Independently define $C(x)$ as the probability of equality of the sums of two ordinary independent fair subsets of all $m$ sites, and put $M_p=\max_{x\in\mathcal X}C(x)$, taken to be zero for an empty set of multipliers.

There are absolute constants $c,C>0$ such that at this **individual prime**,

```math
 c (M_p-Ce^{-cm})_+^2
          \ \le\ Q(p)\ \le\ C m^2 M_p^{1/6}.                                  \tag{1}
```

Here the positive part of a real number $z$ is $\max(z,0)$. In particular, along any sequence of primes and nonempty sets of allowed multipliers, $Q(p)=\exp[-o(m)]$ if and only if $M_p=\exp[-o(m)]$. The arithmetic needed for the upper bound is that a nonzero polynomial of degree below $m$ has at most $m-1$ roots in a field. Exponentially small prime averages follow if, outside an exponentially small fraction of the primes, every allowed ordinary cube collision has a uniform exponential bound. Conversely the lower bound implies this exceptional-prime criterion from an exponentially small prime average, with different constants. [Definition and number-theoretic equivalence of the balanced test](two-signings-on-exactly-one-quarter-of-the-positions-at-one-prime.md)

The disjointness graph also gives a direct estimate at the original pair density,

```math
 R(x)\le C m^{1/8}q(x)^{7/4},\qquad
 Q(p)\le C m^{3/8}\left(\sum_{x\in\mathcal X}q(x)^2\right)^{3/4}.             \tag{2}
```

The exponent $7/4$ is the largest possible universal power in the underlying estimate for arbitrary families on this layer. Its sharpness for the particular family of equal-sum splits is open.

## Comparing with the ordinary cube at each prime

Choose a uniform partition of the sites into pools $L,R$ of size $n=m/2$. Within each pool independently sample a uniform disjoint pair of size $h=m/16=n/8$. After the partition is forgotten the four labeled sets have precisely the required uniform law, by permutation invariance. In the next bounds the partition can be prescribed arbitrarily. Write $C_U(x)$ for an ordinary fair collision restricted to a pool $U$, and $q_U(x)$ for its balanced pair match. Convolving with the other pool cannot increase the squared two-norm of the endpoint distribution, while independent matches in both pools suffice for a full match. Consequently

```math
 C(x)\le\min(C_L(x),C_R(x)),\qquad C_L(x)C_R(x)\le C(x).
```

For the upper estimate couple two fair words in a pool by flipping each bit independently with probability $1/4$. Their correlation parameter is $1/2$. Conditional on exactly $h$ plus differences and $h$ minus differences, their signed difference has the required disjoint-pair law. The conditioning event has probability at least $c/n$ by Stirling's bounds on the trinomial law of the site counts $1/8,1/8,3/4$. For each endpoint fiber of mass $a_z$, the two-function Boolean hypercontractive inequality bounds the probability both fall in that fiber by $a_z^{4/3}$. Summing and using Hölder gives $\sum_z a_z^{4/3}\le(\sum_z a_z^2)^{1/3}$. Thus $q_U(x)\le Cn C_U(x)^{1/3}$. [Bonami–Beckner two-function inequality](https://www.mdpi.com/1099-4300/26/11/966)

At each $x$ this gives $q_L(x)q_R(x)\le Cn^2 M_p^{1/3}$. Furthermore $\sum_{x\in\mathcal X}q_U(x)\le m-1$ by root counting for each realized disjoint pair, since its signed polynomial is nonzero. Hence

```math
 \sum_{x\in\mathcal X}q_L(x)q_R(x)
 \le Cn M_p^{1/6}
      \left(\sum_x q_L(x)\sum_x q_R(x)\right)^{1/2}
 \le C m^2 M_p^{1/6}.
```

This bounds the existence probability uniformly in the two pools.

For the lower estimate, on each pool augment the endpoint of a fair word by its Hamming weight. Its ordinary collision probability is at least $C_U(x)/(n+1)$ by Cauchy–Schwarz on the possible weights inside each fiber. For any map of the $n$-cube, the collision probability between a fair input and its perturbation at exactly $k=n/4$ randomly chosen positions is at least the ordinary collision probability minus $Ce^{-cn}$ when $k$ is even. To see this, the eigenvalue of the distance-$`k`$ averaging operator on degree $s$ is $\lambda_s=\mathbb E(-1)^{|J\cap S|}$, where $J$ is a uniform $k$-set and $|S|=s$. The recurrence

```math
 (n-s)\lambda_{s+1}=(n-2k)\lambda_s-s\lambda_{s-1}
```

follows by evaluating the sign of a new coordinate outside $S$, and summing the signs over the $n$ coordinates. From $\lambda_1=1/2$, induction gives $\lambda_{s+1}/\lambda_s\ge1/4$ for $s\le n/15$. Evenness gives $\lambda_{n-s}=\lambda_s$. In the middle, make $\min(s,n-s)$ disjoint two-site pairs crossing between $S$ and its complement. One occupied position in any pair makes the parity sign average zero conditional on the pairs' occupation counts. Before conditioning independent Bernoulli-$`1/4`$ sites on weight $k$, a pair has zero or two occupied sites with probability $5/8$. Thus $|\lambda_s|\le C\sqrt n(5/8)^{\min(s,n-s)}$. Every eigenvalue is at least $-Ce^{-cn}$. Apply this to each fiber indicator retaining its constant Fourier component, and sum their squared two-norms, which total one. This proves the asserted comparison.

At distance $k=2h$, equality of the augmented endpoints forces exactly $h$ changes of each sign. That balance event has probability $\beta=\binom{2h}{h}/2^{2h}$. We obtain, uniformly in the choice of sites,

```math
 q_U(x)\ge \beta^{-1}\big(C(x)/(n+1)-Ce^{-cn}\big)_+ .
```

Use both pools at a maximizing $x$ and $\beta^{-2}\ge cn$ to obtain the lower comparison with a factor of order $1/m$.

For the stronger lower bound in (1), condition the two ordinary words on a matching endpoint. The weight difference has variance at most $n$ and its point mass is largest at zero. In fact conditioning further on the common endpoint gives a difference of identically distributed independent weights. Cauchy–Schwarz gives the assertion about its largest atom. Its conditional moment generating function is at most $\cosh(t)^n$ by opposite Bernoulli tilts and then Cauchy–Schwarz, as detailed in the linked calculation. Chebyshev gives a zero atom at least $c/\sqrt n$, so the augmented collision is at least $c C_U(x)/\sqrt n$. The factor $\beta^{-1}$ cancels the square root and the exponentially small error absorbs polynomial factors. Applying the strengthened bound in both pools proves (1). [Fixed-distance comparison with the weight correction](a-fixed-distance-cube-bound-for-balanced-subset-sums-at-each-prime.md)

The same argument gives an erasure estimate at one fixed slow mark. For each fixed $\epsilon>0$ take any pool $U$ of at least $(1/4+\epsilon)m$ sites and keep the original pair size $h=m/16$. Then $k=2h$ is even, and $k/|U|$ stays in a compact subinterval of $(0,1/2)$. In the eigenvalue recurrence replace $1/2$ by $a=1-2k/|U|>0$. A ratio at least $a/2$ persists as long as $s/|U|\le a^2/4$, by substituting into the recurrence. On the remaining levels the crossing-pair bound uses $1-2(k/|U|)(1-k/|U|)$ in place of $5/8$. The resulting error is at most $C_\epsilon e^{-c_\epsilon m}$. Thus if $C(x)=e^{-o(m)}$, a fraction at least $e^{-o(m)}$ of the original-size balanced pairs in **every** such pool agree. In particular a set hitting every balanced equal-sum support must contain at least $(3/4-o(1))m$ sites along such a sequence. The estimate applies to nonconsecutive pools and to deletions chosen after seeing the multiplier.

## The two-label entropy inequality for disjoint supports

Put $\theta=1/8$ and give a pair of indicator bits $(X,Y)$ respective outcomes $(1,0),(0,1),(0,0)$ with probabilities $\pi=(\theta,\theta,1-2\theta)$. Write $\mu$ for their common Bernoulli marginal. Write $D(P\Vert Q)$ for relative entropy. For $a,b\ge0$ with $a+b\le1$, put $D_3=D((a,b,1-a-b)\Vert\pi)$ and $d(a)=D(\mathrm{Bern}(a)\Vert\mu)$. We claim

```math
                D_3\ge(1-\theta)\,[d(a)+d(b)].                                \tag{3}
```

For completeness let $F$ be the left side minus the right. It vanishes at $(\theta,\theta)$. Along the diagonal its second derivative is $2/[a(1-2a)]-2(1-\theta)/[a(1-a)]>0$, and its derivative vanishes at $a=\theta$. There is no other critical point in the interior. Indeed set $g(u)=(u/\theta)^\theta((1-u)/(1-\theta))^{1-\theta}$. The two partial derivatives are $\log((1-2\theta)g(a)/(1-a-b))$ and its analogue at $b$. An off-diagonal critical point with $a<b$ would require $g(a)=g(b)=(1-a-b)/(1-2\theta)$. Setting $y=(1-a)/(1-b)>1$, the first equality gives $b=y^7a$, $a=1/(1+y+\cdots+y^7)$. Substitution in the second equality would give

```math
 \left(\frac{y+\cdots+y^6}{6}\right)^{1/7}
       =\left(\frac{y+\cdots+y^7}{7}\right)^{1/8}.
```

In fact the left side is strictly smaller. With $z=(\log y)/2$, the logarithm of the corresponding expression with $j$ summands is $z+G(j)/(j+1)$, where $G(j)=\log(\sinh(jz)/(j\sinh z))$. It is strictly increasing for $j>1$, since $G(1)=0$, $G'(1)=z\coth z-1>0$ and $G''(j)=j^{-2}-z^2/\sinh^2(jz)>0$. On a coordinate edge away from the vertices, moving the zero coordinate into the triangle has negative infinite one-sided derivative. On the open edge $a+b=1$ decreasing $a$ reduces $F$. The diagonal argument also excludes $(0,0)$ as a minimum. At the two remaining vertices $F=\theta\log8-(1-\theta)\log(8/7)>0$. Compactness now proves (3).

For independent copies of the labeled site, (3) gives for any joint alternative law $P$ on the allowed outcomes

```math
 D(P\Vert\pi^m)\ge(1-\theta)\big(D(P_X\Vert\mu^m)+D(P_Y\Vert\mu^m)\big).
```

Apply the chain rule site by site. Conditioning the marginal laws on both coordinate histories gives at least the divergences obtained with their own histories only, by convexity. The variational formula for log integrals then gives, for nonnegative functions $f,g$ and $p_0=1/(1-\theta)=8/7$,

```math
           \mathbb E_{\pi^m} f(X)g(Y)
                       \le \|f\|_{L^{p_0}(\mu^m)}\|g\|_{L^{p_0}(\mu^m)}.     \tag{4}
```

For instance one applies the relative entropy bound to the law tilted by $fg$, then bounds the two remaining terms by the variational formulas for $f^{p_0}$ and $g^{p_0}$. Zero values follow by approximation.

Take $f(S)=0$ off the $m/8$ layer, and on that layer let $f(S)$ be the fraction of balanced splits of $S$ giving the required equality at $x$. On the event $|X|=|Y|=m/8$ the supports are a uniform disjoint pair of that size. The marginal layer probability is $O(m^{-1/2})$, and the joint-layer probability is at least $c/m$ by Stirling. Since $0\le f\le1$, (4) gives the first inequality of (2). For the second, use $\sum_x q(x)\le m-1$ and $\sum_x q(x)^{7/4}\le(\sum_x q(x))^{1/4}(\sum_x q(x)^2)^{3/4}$.

The exponent $7/4$ cannot be increased for general layer families, even when the functions on the two supports are the same. Split the positions equally into two halves. Fix a small positive rational $t$ and require the empirical occupancy in the first half of a support to differ from $\theta$ by at least $t$. Along multiples realizing the specified counts, the marginal probability has exponent

```math
 h(\theta)-\tfrac12[h(\theta+t)+h(\theta-t)]
                =\frac{t^2}{2\theta(1-\theta)}+O(t^4),
```

where $h$ is binary entropy in nats. This follows by the hypergeometric formula or Stirling, with the largest tail summand at its boundary. For the joint disjoint event prescribe first-half proportions $(\theta+t,\theta-t,1-2\theta)$ for the two supports and the complement, and interchange the two support proportions on the other half. Its exponent by the multinomial formula is

```math
  (\theta+t)\log(1+t/\theta)+(\theta-t)\log(1-t/\theta)
                      =t^2/\theta+O(t^4).
```

The ratio tends to $2(1-\theta)=7/4$ as $t$ decreases to zero. This example prevents a stronger universal power in (2) up to polynomial factors. An improvement at the subset-sum fibers would have to use the labels provided by the powers.

The restricted sumset theorem of Dias da Silva and Hamidoune gives at least $\min(p,k(m-k)+1)$ values of the sums of $k$ different elements of an $m$-element set in the prime field. Eligible geometric powers are distinct, so it applies here, but the conclusion bounds the size of the support and allows unequal multiplicities. The Frankl–Rödl forbidden-intersection theorem in its uniform-layer form requires the forbidden intersection to stay a linear distance from both endpoints of its possible range. The disjointness constraint is at the boundary of that range. Its existing application to balanced sums embeds an interior intersection in a larger family of collisions. Equations (1) and (2) work directly on the prescribed prime and exact layers. [Restricted sumset theorem](https://doi.org/10.1112/blms/26.2.140) · [Keevash and Long, Theorem 1.1](https://www.ams.org/tran/2017-369-02/S0002-9947-2016-07015-4/S0002-9947-2016-07015-4.pdf#page=1) · [Earlier forbidden-intersection comparison](../../solved-conjectures/research/lehmer-mahler-measure/a-power-law-for-the-fixed-balanced-cube-collision.md)

Distinctness by itself permits large matching probabilities. Take the $m$ coefficients $1,\ldots,m$ in a prime field of characteristic exceeding $m(m+1)$. The ordinary subset sums then take at most $1+m(m+1)/2$ values, so their collision probability is at least the reciprocal. The fixed-list two-pool lower bound just proved supplies inverse-polynomial balanced four-set matching probability. Thus the geometric progression property is an essential extra input if the disjointness bound is to give exponential decay.

Conversely even a geometric list can admit a single matching pair that has no disjoint second witness. At $m=32$, take the $32$-bit prime $p=2147483659=2^{31}+2^4-2^2-1$ and $x=2$. The only unordered equality between sums of two distinct powers is between positions $`\{31,4\}`$ and $`\{2,0\}`$. Indeed the integer two-term sums are distinct, their maximum difference is less than $2p$, and an absolute difference $p$ requires the larger pair to contain position $31$. Parity places position zero in the smaller pair, since the larger pair $`\{31,0\}`$ would be too small. Removing these positions leaves the equation $2^a-2^b=12$ whose unique solution is $(a,b)=(4,2)$. Thus $q=2/(6\binom{32}{4})$ and $R=0$. Trial division through $\lfloor\sqrt p\rfloor$ verifies primality. Repeated squaring gives $2^j\ne1\bmod p$ throughout $1\le j\le102$, covering the required order threshold $32^{4/3}$. A converse estimate based on $q(x)$ for all finite widths must account for this possibility.
