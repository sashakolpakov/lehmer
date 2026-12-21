# A geometric number of blocks at one prime

## The Abel minimum and the individual widths

For an odd prime $p$ of bit length $n\ge9$ and $x$ of order at least $n$ modulo $p$, read independent fair bits as the sum of the first $j$ powers of $x$ selected by the bits. Write $P_j$ for its distribution. Choose any one of

~~~math
 H_j=\ln|\mathop{\mathrm{supp}}P_j|,\qquad
 H_j=-\sum_y P_j(y)\ln P_j(y),\qquad
 H_j=-\ln\sum_y P_j(y)^2 .
~~~

We use $H_0=0$ and natural logarithms. Use the same statistic at a nontorsion algebraic unit $\beta$ and put

~~~math
       h(\beta)=\lim_{j\to\infty} H_j(\beta)/j,\qquad
       h_*=\inf_\beta h(\beta).
~~~

These constants are defined separately for the three choices. Splitting the word proves subadditivity in all cases. For collisions, equality in both blocks implies equality of the two sums. Hence each limit exists and equals the infimum over widths. Also $H_j$ is nondecreasing by convolution with independent bits.

Set $J=\lfloor n/(4\ln n)\rfloor$, $a=H_J/J$ and choose a real $t>0$. Take $K$ geometric on the nonnegative integers with mean $M=tn/J$, so $\Pr(K=k)=(1-z)z^k$ with $z=M/(1+M)$. Define

~~~math
 D_{p,x}(t)=1-\frac{(1-z)\sum_{k\ge0} z^k H_{kJ}}{tn a}.
~~~

The denominator is the mean cost of retaining the $K$ separate block sums. We compare it with the cost after adding them. Truncating beyond $k=L$ has error at most $z^{L+1}(1+(L+1)/M)$ by subadditivity.

**Theorem.** With value zero on the right for $`h_*=0`$,

~~~math
 \boxed{\displaystyle
    \lim_{n\to\infty}\ \min_{p,x} D_{p,x}(t)
                   =\exp\!\left(-\frac{\ln2}{t h_*}\right).}          \tag{1}
~~~

The minimum uses all eligible pairs at that bit length. The right side is a lower bound at **every** sufficiently large bit length. The same limit holds with the order restricted to $>p^{0.49}$. In fact for each tolerance a positive proportion of primes in every sufficiently large dyad have an eligible multiplier within that tolerance of (1).

**Tauberian assertion.** If a sequence attains (1) at just one fixed $t>0$, then $`a\to h_*`$ and for each fixed $C>0$,

~~~math
  \boxed{\displaystyle
    \max_{0\le j\le Cn}
          \frac{|H_j-\min(ja,\ln p)|}{na}\longrightarrow 0.}          \tag{2}
~~~

If $`h_*>0`$ the maximum may be taken over all $j\ge0$. Even if $`h_*=0`$, the normalization in (2) retains the vanishing rate $a$. Conversely $`a\to h_*`$ and (2) for each $C$ imply attainment at all fixed $t$. Convergence of the curves is uniform for $0<t\le T$ for each fixed $T$, and for all $t>0$ if $`h_*>0`$.

For the ordinary support statistic, the remaining problem is to bound the left side of (1) strictly above zero at one value of $t$. The [binary growth comparison, Theorem 1 and Corollary 2](https://arxiv.org/pdf/1810.13363#page=1) identifies positivity of $`h_*`$ with the uniform Mahler gap. The [comparison of binary statistics (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives the same positivity criterion for the other choices. We do not establish this lower bound.

## Exact finite inequalities

We have $`a\ge h_*`$ at every sufficiently large input. Indeed the [short partition transfer](../2026-12-17/recovering-the-least-binary-growth-rate-from-angular-means-in-prime-cycles.md#bounds-at-the-observed-prime) identifies the labeled partition at width $J$ with that of a nontorsion unit. The determinant test there uses $J^{J-1}<p$ and $`\varphi(\mathop{\mathrm{ord}}_p x)>J`$. The latter follows from $\varphi(r)\ge r/(1+\log_2 r)$.

Put $b=\ln p$, $v=b/(Ja)$ and $G_k=\min(kJa,b)-H_{kJ}\ge0$. Write $v=l+\theta$ with $l$ integral and $0\le\theta<1$. Summing the geometric tail gives the identity

~~~math
    D_{p,x}(t)=
    (1-\theta)z^l+\theta z^{l+1}
          +\frac{\mathbb E G_K}{tn a}
         \ \ge\ z^v\ \ge\ \exp\!\left(-\frac{\ln2}{t a}\right).       \tag{3}
~~~

Here $\mathbb E(K-l)_+=Mz^l$, and $\ln(1+1/M)\le1/M$. This proves the pointwise lower bound and forces $`a\to h_*`$ at attainment. The interpolated term then tends to the right side of (1), including zero when $a\to0$, since $M\ln(1+1/M)\to1$ and $b/n\to\ln2$.

To prove (2) let $g_k=G_k/(na)$. Both terms of $G_k$ increase in steps between zero and $Ja$, so $|g_{k+1}-g_k|\le J/n$. On $0\le k\le (C+1)n/J$ each geometric weight is at least a fixed multiple of $J/n$. A peak of height $u\le1$ persists at half height for $\lfloor un/(2J)\rfloor+1$ successive sites. For larger peaks use $g_k\le C$ through $Cn/J$ and an interval of length $n/(2J)$. Thus

~~~math
     \max_{0\le k\le Cn/J} g_k
           \ll_{C,t}\sqrt{\mathbb E g_K}.
~~~

Between two grid points monotonicity costs at most $Ja$. Once $ja\ge b$ the difference $b-H_j$ is nonincreasing, so in the positive case one fixed $C$ suffices. Conversely the contribution to $\mathbb E g_K$ of $K>Cn/J$ is uniformly small as $C\to\infty$ by $g_K\le KJ/n$. This proves the converse by (3).

For uniformity in $t$ take an independent copy $K'$ of $K$. There is an exact differential identity

~~~math
              tD_{p,x}'(t)=
       \frac{\mathbb E[H_{KJ}+H_{K'J}-H_{(K+K')J}]}{MJa}\ge0.         \tag{4}
~~~

Indeed $M\partial_M\mathbb E H_{KJ}=\mathbb E H_{(K+K')J}-\mathbb E H_{KJ}$ by differentiating the geometric weights. Monotonicity, the bounds zero and one and continuity of the limiting curve give the claimed uniform convergence by a finite grid, using the endpoint limits where appropriate.

## Choosing reductions that attain the bound

Fix $\beta$ of degree $d$ and positive log Mahler measure $H$. Let $\mathcal P_n$ be the degree-one prime ideals of $\mathbb Q(\beta)$ of norm an $n$-bit prime. By the [prime ideal asymptotic](https://arxiv.org/pdf/1803.02823#page=1) applied to the trivial extension, $|\mathcal P_n|\asymp_\beta 2^n/n$. Indeed higher residue degrees contribute only $O_\beta(2^{n/2})$. Ideals at which the order is at most $p^{0.49}$ divide the product of $\beta^j-1$ for $1\le j\le 2^{0.49n}$. Its log absolute norm is $O_\beta(2^{0.98n})$ since each factor costs at most $d\ln2+jH$. The excluded proportion tends to zero. Each prime underlies at most $d$ ideals.

Choose an ideal uniformly in $\mathcal P_n$ and reduce $\beta$ to $x$. At width $J$ the labeled partition agrees with the original one at every ideal eventually, since each nonzero word difference has absolute norm at most $J^d e^{JH}<p$. Thus $a\to h(\beta)>0$. Positivity at any fixed unit follows also by choosing a conjugate of modulus above one and a fixed stride making its modulus exceed two. The sums at these spaced sites are distinct by the largest differing exponent. Conditioning on all other bits bounds each atom by the reciprocal of the number of spaced words.

At each fixed $y>0$ and $j=\lfloor yn\rfloor$ we claim convergence in probability

~~~math
                   \frac{H_j(x)}n\longrightarrow
                                  \min(yh(\beta),\ln2).              \tag{5}
~~~

Indeed each difference between two **distinct** algebraic readings has log absolute norm at most $d\ln j+jH=O_{\beta,y}(n)$. Thus it vanishes at only $O_{\beta,y}(1)$ ideals in $\mathcal P_n$. The chance of a new identification is at most $\epsilon_n=O_{\beta,y}(n2^{-n})$ for any such pair. The upper bound in (5) holds deterministically by reduction and the prime ceiling.

For collision entropy the expected reduced collision probability is at most $e^{-H_j(\beta)}+\epsilon_n$. For log support, take the uniform law on the distinct algebraic readings before reducing. Its expected collision probability after reduction has the same upper bound with $H_j(\beta)$ now the log support. Its reduced support is the desired set. In either case apply Markov's inequality at a factor $n$ and use that log support dominates collision entropy.

For Shannon entropy let $I_j$ be minus the log probability of the realized algebraic reading. Then

~~~math
         \mathbb E|I_j-jh(\beta)|=o(j).
~~~

For clarity, split into independent blocks of fixed length $k$, followed by a remainder. The realized information is at most the sum of the block informations, since any tuple of their individual values gives one output. Each information lies between zero and $k\ln2$. Thus the expected positive excess over $jh(\beta)$ is at most $j(H_k(\beta)/k-h(\beta))+O(\sqrt{jk}+k)$ by the variance bound. The negative part is no larger, by the mean. First let $j$ grow and then $k$.

Conditional on the realized reading, its expected reduced mass is at most $e^{-I_j}+\epsilon_n$. Jensen's inequality gives

~~~math
        \mathbb E_{\mathcal P_n} H_j(x)
           \ge \mathbb E[-\ln(e^{-I_j}+\epsilon_n)]
           \ge \mathbb E\min(I_j,n\ln2)-O_{\beta,y}(\ln n).
~~~

The mean absolute deviation estimate and deterministic upper bound give (5).

A finite grid and monotonicity make (5) uniform in $0\le j\le Cn$ in probability for every fixed $C$. Thus the contribution of $G_K/(na)$ on this range tends to zero in probability, and the geometric tail bound handles the remainder. By (3) the deficit tends in probability to $\exp(-(\ln2)/(t h(\beta)))$. The same reductions work for all three statistics simultaneously, with their individual rates. Taking a fixed unit with rate sufficiently close to the desired infimum proves the upper bound in (1) and the positive proportion assertion. This argument does not need uniformity of the prime ideal theorem in the field.
