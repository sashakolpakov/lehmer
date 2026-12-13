# How many alternative words a single integral factor of the first collision explains

Fix **any** two distinct binary words $U_0,U_1$ of width $m$, and draw a uniform prime $p$ in $[2^{m-1},2^m)$. At each eligible multiplier $x$ where this pair agrees, let $\mathcal F_x$ be the set of all binary words with their common endpoint. Eligibility means $`\mathop{\mathrm{ord}}_p(x)>m^{4/3}`$. Normalize the nonzero signed polynomial $U_1-U_0$ to a monic polynomial $D$ by removing its initial monomial and leading sign. Its constant term is a unit.

For any distinct monic irreducible factor $Q\mid D$ with $Q(x)=0\bmod p$, let $\mathcal F_Q$ be the set of binary words $U$ with $Q\mid U-U_0$ over the integers. Then $\mathcal F_Q\subseteq\mathcal F_x$. No auxiliary random word is needed to choose $Q$. In fact, with probability $1-O(m^2 2^{-m})$ over the prime, each eligible root of $D$ belongs to **exactly one distinct** such $Q$, simultaneously at every root. These factors are nontorsion for large $m$.

Uniformly over the two fixed words,

```math
 \mathbb E_p\sum_{x\ \rm eligible}
    \ \sum_{\substack{Q\mid D\ \rm distinct\ irreducible\\Q(x)=0}}
         |\mathcal F_x\setminus\mathcal F_Q|
       \ll m\log m .
```

Only roots of $D$ enter the inner sum. In particular the largest fiber containing the two sampled words exceeds the largest visible native fiber by at most $O(m\log m)$ in expectation. Use zero for the number of alternatives beyond $U_0,U_1$ when no mark is present. Equivalently, for every $L,T>0$, except with probability $O(m^2 2^{-m}+m\log(m)/T)$ every fiber of size at least $L$ differs from its unique native fiber by at most $T$ words. The bound counts the actual alternative subsets lost on passing to the native equality. [Definition of the largest alternative fiber](three-ordinary-subset-sums-at-one-random-prime.md#counting-alternative-subsets-after-matching-two)

## Charging each falsely retained word to a nonzero resultant

Fix $Q\mid D$ and a word $U$ for which $V=U-U_0$ is nonzero modulo $Q$ over the integers. For each prime, every distinct simultaneous scalar root of $Q,V$ contributes one factor of $p$ to their integer resultant. Indeed the cokernel of multiplication by $V$ in the reduced power basis of $Q$ surjects onto one copy of $\mathbb F_p$ per distinct root. Therefore the total log weight contributed by all such roots at all primes is at most

```math
 \log|\mathop{\mathrm{Res}}(Q,V)|
      \le (\deg Q)\log m+(m-1)\log M(Q).
```

For a fixed alternative $U$, sum over just the eligible distinct irreducibles for which this resultant is nonzero. Their total degree is at most $m-1$. Their total log measure is at most $\log M(D)\le\frac12\log m$, by Jensen's inequality and Parseval. Thus this word costs at most $\tfrac32m\log m$ in log weight. Sum over at most $2^m$ words. There are $\asymp 2^m/m$ primes in the interval and each marked root costs $\gg m$ in weight. Dividing gives the asserted expectation. More generally, at a dyad $[P,2P)$ the bound is $O(2^m m\log m/P)$ when $P$ tends to infinity.

For distinct irreducibles $Q,R\mid D$, the fixed nonzero $`\mathop{\mathrm{Res}}(Q,R)`$ vanishes at every prime where they share a scalar root. The pairwise complex root product gives

```math
 \log|\mathop{\mathrm{Res}}(Q,R)|
 \le (\deg Q)(\deg R)\log2+
          (\deg R)\log M(Q)+(\deg Q)\log M(R).
```

Summing over unordered pairs costs $O(m^2)$. The same prime averaging bounds the probability of any ambiguity by $O(m^2/P)$. For an eligible scalar root the unique factor cannot be cyclotomic since $`\varphi(\mathop{\mathrm{ord}}_p(x))>m`$ for large $m$, while no cyclotomic factor of degree below $m$ has index divisible by $p$. Markov's inequality gives the simultaneous probability bounds.

## A uniform signed resultant estimate near degree $m/\log m$

Fix $c>0$ and $H_0>0$. If $Q$ is monic irreducible with unit constant term, degree $cm/\log m\le d\le m$ and log measure $H\le H_0$, then every signed polynomial $V$ of width $m$ satisfies

```math
 \log |\mathop{\mathrm{Res}}(Q,V)|
 \le (m-1)H+\tfrac12d\log m+O_{c,H_0}(d\log\log m).
```

Use $\log0=-\infty$. The argument requires no lower bound on the root discriminant. Let $z_i$ be the distinct complex roots, $r_i=|z_i|$, and $v_i=z_i/\max(1,r_i)^2$. The identity $|1-a\overline b|^2-|a-b|^2=(1-|a|^2)(1-|b|^2)$, applied when both points are in the closed disk, gives

```math
 \frac{|z_i-z_j|}{\max(1,r_i)\max(1,r_j)}
                 \le |1-v_i\overline v_j|.
```

If exactly one point is exterior, equality holds by direct substitution. For two exterior points reflect them both, reducing to the disk inequality. The absolute discriminant is at least one, so the product of the right sides over $i<j$ is at least $e^{-(d-1)H}$.

Put $\rho=1-1/m$. The elementary inequality $|1-\rho u|\ge\sqrt\rho|1-u|$ holds for $|u|\le1$. Expand the logarithm of the regularized product to obtain

```math
 \sum_{n\ge1}\frac{\rho^n}n\left|\sum_i v_i^n\right|^2
 =-\sum_{i,j}\log|1-\rho v_i\overline v_j|
 \le d\log m+2(d-1)H+O(d^2/m).
```

The diagonal contributes at most $d\log m$ since $1-\rho=1/m$. Write $P_r(t)=(1-r^2)/|1-re^{it}|^2$ for the Poisson kernel and $\theta_i=\arg(v_i)$. Its Fourier expansion at $r=\rho^2|v_iv_j|$, summed over all ordered pairs, gives

```math
 \sum_{i,j}P_{\rho^2|v_i v_j|}(\theta_i-\theta_j)
 =d^2+2\sum_{n\ge1}\rho^{2n}\left|\sum_i v_i^n\right|^2
 \ll_{H_0}m d\log m,
```

since $n\rho^n\ll m$ and $d\le m$. Divide the circle into equal angular bins of length between $1/(2m)$ and $1/m$. Discard roots with $|\log r_i|>(\log m)^2/m$. There are at most $2Hm/(\log m)^2$ of them, by the sum of the absolute logarithms of root moduli. For a remaining pair in the same bin, $1-\rho^2|v_iv_j|$ is between $1/m$ and $C(\log m)^2/m$; hence its Poisson kernel in the last display is at least $c_1m/(\log m)^2$. The sum of squared bin populations after this first deletion is $O_{H_0}(d(\log m)^3)$. Drop all bins with populations exceeding $(\log m)^5$. These two deletions together cost $O_{c,H_0}(d/\log m)$ roots. Call the other roots good.

Let $f$ be either $V$ or its degree-$`m-1`$ reversal, with zero padding as needed. The dilated polynomial $f((1+1/m)z)$ has squared circle mean at most $e^2m$ by Parseval. Subharmonicity of its squared modulus bounds $|f(v_i)|^2$ by the Poisson average of that boundary function evaluated at $u_i=v_i/(1+1/m)$. The sum of the kernels for all good roots is pointwise $O(m(\log m)^6)$. Indeed $1-|u_i|\gg1/m$ ensures each kernel is $O(m)$. At angular distance $t$, $0<|t|\le\pi$, it is also $O(1/|t|)$, by maximizing $(1-r^2)/|1-re^{it}|^2$ over $0\le r<1$. There are at most $(\log m)^5$ points per bin, and the reciprocal bin distances sum harmonically. Thus, using $V$ at the inner points and its reversal at the exterior points,

```math
 \sum_{i\ \mathrm{good}}
  \frac{|V(z_i)|^2}{\max(1,r_i)^{2(m-1)}}\ll m^2(\log m)^6 .
```

Here the normalized absolute value at an exterior root is the absolute value of the reversal at its reflection, because $V$ has real coefficients. At each discarded root the normalized absolute value is at most $m$. The arithmetic–geometric mean inequality over the $d-O_{c,H_0}(d/\log m)$ good roots now bounds the logarithm of the product of normalized values by $d\log m-(d/2)\log d+O_{c,H_0}(d\log\log m)$. Since $\log d\ge\log m-O_c(\log\log m)$ in this degree range, restoring the radial factor gives the result.

The leading coefficient $1/2$ is sharp for this general resultant statement, which includes cyclotomic $Q$. Take an odd prime $q$, $Q=\Phi_q$, $B=\lceil\log q\rceil$, $m=Bq$, and the signed polynomial

```math
 V(T)=\left(\sum_{a=1}^{q-1}\left(\frac aq\right)T^a\right)
                 \left(\sum_{j=0}^{B-1}T^{jq}\right).
```

Each nontrivial $`q`$th root of unity gives absolute value $B\sqrt q$: the first factor is a quadratic Gauss sum and the second is $B$. For clarity, all nontrivial Fourier coefficients of the quadratic character modulo $q$ have the same modulus by multiplicative translation, its trivial coefficient vanishes, and Parseval makes their common squared modulus $q$. Thus $`\log|\mathop{\mathrm{Res}}(Q,V)|=(q-1)(\log m+\log B)/2`$ with $d=q-1\asymp m/\log m$.

## When the entire partition transfers

Fix $0<\epsilon<\log2$ and let

```math
 0\le s_m\le(\log2-\epsilon)
                   \frac{m\log\log m}{\log m},\qquad L=2^m e^{-s_m}.
```

Except with probability $O(m^2 2^{-m}+m\log(m)/L)=\exp[-(\log2-o(1))m]$ or smaller, every eligible root $x$ of the first difference with $|\mathcal F_x|\ge L$ comes from a uniquely determined monic nontorsion irreducible $Q\mid D$, and the width-$`m`$ labeled binary partitions at $Q$ and $x$ are exactly identical. This includes all other fibers at the selected mark.

To prove it apply the previous bound with $T=L/2$. At a root satisfying these conditions its native fiber has density at least $e^{-s_m}/2$. For any monic degree-$`d`$ unit polynomial $Q$, a single-word maximum atom is at most $2^{-d}$ when $m\ge d$, since the first $d$ bits have distinct remainders. There is also a bound $(C/\sqrt{m/d})^d$ when $m/d\ge2$. For completeness, consider additive characters on the power-basis lattice modulo a large integer, or equivalently its Haar dual torus. In each $d$-bit block the absolute transform of the binary word is a product of $d$ absolute cosines. Consecutive blocks permute the torus by the dual action of the invertible power matrix. Hölder over the full blocks bounds each atom by $(\int_0^1 |\cos(\pi u)|^{\lfloor m/d\rfloor}du)^d\le(C/\sqrt{m/d})^d$. A final partial block has transform at most one. These bounds require no estimate on the coefficients of $Q$.

Put $s'=s_m+\log2$. The first bound gives $d\le s'/\log2$, and the second gives $d[\log(m/d)-O(1)]\le2s'$. Since $s'=o(m)$, they imply

```math
 d\le (2+o(1))\frac{s'}{\log(m/s')},
       \qquad d\log m\le(2\log2-2\epsilon+o(1))m .
```

For the last inequality use the upper bound on $s_m$ and $\log(m/s')\ge(1-o(1))\log\log m$. The other maximum-atom bound $e^{-mI(\log M(Q))}$ gives $I(\log M(Q))\le s'/m=o(1)$, hence $\log M(Q)=o(1)$ uniformly. If $d\le (\log2)m/(2\log m)$ the crude signed resultant estimate gives a log bound of $(\tfrac12\log2+o(1))m$. Otherwise the preceding regularized estimate gives at most $(\log2-\epsilon+o(1))m$ because $d\log\log m=o(m)$. Both are below $\log p$ for all large $m$. No nonzero resultant between $Q$ and any signed difference of width $m$ can be divisible by $p$. Every signed equality at $x$ is therefore native at $Q$, and the reverse direction is immediate. [Gaussian atom estimate](three-ordinary-subset-sums-at-one-random-prime.md#three-estimates-for-the-probability)

More generally these arguments give $d\le(2+o(1))s'/\log(m/s')$ and $I(\log M(Q))\le s'/m$ whenever $s_m=o(m)$ and the native fiber has the stated density, even outside the range in which full transfer follows. The frequency with which the first signed difference has a visible native factor carrying such a large fiber remains to be bounded.
