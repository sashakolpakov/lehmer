# Weighted Fourier flattening at every shorter width in a prime cycle

Let $`n=\lceil\log_2p\rceil`$. Choose any integer $`m\le n`$ and multiplier $`x`$ of order at least $`m`$ in $`\mathbb F_p^\times`$. Write $`S`$ for the distinct subset sums on the first $`m`$ powers, $`Y=|S|`$, and $`g=(\ln Y)/m`$. Put $`V(g)=g^{-1/3}\ln(1/g)`$ and $`c_*=(9/4)^{1/3}/3`$. Along all sequences with $`m\to\infty`$ and $`g\to0`$, all-prime hereditary additive expansion holds with this **local** rate and order cutoff. It gives a weighted fourth-moment inequality for every choice of endpoint probabilities. In particular it bounds the probability that two independent fair words agree after a second block is appended.

## The hereditary estimate at moving widths

Fix an integer $`b_0\ge1`$. For $`E\subseteq b_0S-b_0S`$ with at least two elements set $`\eta=\min(1,\ln |E|/\ln Y)`$. Let $`Q`$ be its doubling ratio $`|E+E|/|E|`$ or its inverse normalized additive energy $`|E|^3/\mathcal E(E)`$, where $`\mathcal E(E)`$ counts ordered solutions of $`e_1+e_2=e_3+e_4`$ in $`E`$. For every fixed $`0<\theta<c_*`$, at all sufficiently late terms of every such sequence, simultaneously for all $`E`$,

~~~math
                       1+\ln Q\ge \eta\exp(\theta V(g)).                 \tag{1}
~~~

Here the prime may be arbitrarily large relative to the local width. We verify the transfer in detail since applying the full-width bound to $`E`$ as a subset of a longer word can lose a factor $`m/n`$. [Full-width theorem and the degree-preserving stride](additive-doubling-of-large-subsets-at-every-prime-by-a-degree-preserving-stride.md)

Put $`v=\ln(1/g)`$ and let $`g_n`$ be the rate for the first $`n`$ powers of the same multiplier. Splitting into $`\lceil n/m\rceil`$ blocks gives $`g_n\le2g`$. At the full width use the all-order inverse theorem for the largest fair atom, which allows a cyclotomic source at this stage. The exponent of this atom is at most $`ng_n`$. It supplies a marked monic unit polynomial with a root $`\alpha`$, degree $`d`$, and log Mahler measure $`H`$ satisfying $`H\ll g`$ and $`d/n\ll g/v`$. The constants are absolute, since the width used for this inverse theorem is still $`n`$. [All-order marked lift, equation (3)](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

If $`g\ln m/v\le c_0`$ for a sufficiently small absolute constant $`c_0>0`$, this unit gives an exact model of the local word. Indeed for each fixed $`b,C\ge1`$ a nonzero resultant with any integer row $`W`$ of coefficient cap $`b`$ and degree at most $`Cm`$ has logarithmic absolute value at most $`d\ln(b(Cm+1))+CmH<\ln p`$. Marking makes the resultant divisible by $`p`$ whenever $`W(x)=0`$, so such a row vanishes at $`\alpha`$, and conversely by reduction. A nontrivial binary equality exists because $`g\to0`$, giving $`d<m`$. If $`\alpha`$ were cyclotomic of order $`r`$ then $`\mathop{\mathrm{ord}}_p(x)\mid r`$, hence its first $`m`$ powers are distinct complex roots of unity. Their subset sums have log size at least $`m/5`$, contradicting the lifted count. The native fair collision estimate at width $`m`$ now sharpens the bound to $`H\le(1+o(1))g`$. [Entropy of distinct roots of unity](../2026-12-11/an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md) · [Fair collision estimate, equation (3)](../2026-12-12/the-mahler-exponent-of-the-zero-sector-for-adjacent-swaps.md#a-fair-collision-on-independently-retained-sites)

In the remaining range $`\ln m>c_0v/g`$. Suppose first that $`Q`$ is the doubling ratio and that (1) fails at arbitrarily late terms. Then $`Z=1+\ln((1+\ln Q)/\eta)=O(1+V(g))`$ satisfies $`gvZ^2=o(1)`$. The progression and stride argument of the full-width proof applies with $`m`$ replacing its word width throughout. Specifically $`1/g=m^{o(1)}`$, $`\exp(O(Z))=m^{o(1)}`$, and $`\ln |E|\ge\eta mg=m^{1-o(1)}`$. Sanders' proper progression in $`2E-2E`$ has a side yielding a short polynomial relation of degree below $`k=m^{o(1)}`$ at every stride $`s\le m/k`$. Its log coefficient norm $`B`$ satisfies $`kB=O(mg\ln(2k))=o(m)`$. The interval of primes at scale $`m/(16k\max(1,H))`$ contains a stride preserving the degree of the marked factor obtained at stride one. This uses only $`gvZ^2=o(1)`$ and the bound of $`\log_2 k`$ on exceptional prime strides. The resultant at the chosen stride, if nonzero, has log size at most $`o(m)+m/16<\ln p`$. This yields $`H=o(1)`$. Then the factor is a unit and it lifts all fixed-cap rows of width $`O(m)`$ because $`k\ln m=o(m)`$. Its root cannot have finite order: $`\varphi(r)<k`$ would imply $`r\le2k^2<m`$, incompatible with the prescribed order at the prime. As in the first range the collision estimate gives $`H\le(1+o(1))g`$. The only prime-size comparisons used in this argument are $`\ln p\ge(m-1)\ln2`$ and $`Y^{O_{b_0}(1)}<p`$, both valid at the local width. [Construction, including the uniform coefficient bound](additive-doubling-of-large-subsets-at-every-prime-by-a-degree-preserving-stride.md#recovering-the-pair-sum-equalities-at-the-original-prime)

In either range the weak polynomial Freiman–Ruzsa theorem and packing at the conjugates, applied at width $`m`$, yield $`(1+\ln Q)/\eta\gg_{b_0}\min(d,mg/\ln(2m))`$. Louboutin's degree bound gives $`\ln d\ge(c_*-o(1))V(g)`$ for the lifted nontorsion unit; $`d\le m`$ gives the same lower bound on $`\ln(mg/\ln(2m))`$. This proves (1) for doubling. For the energy version it suffices first to know $`\ln m\ge(c_*-o(1))V(g)`$ independently of $`E`$. The exact lift in the first range gives this, and in the second range it follows already from $`\ln m>c_0v/g`$. If the claimed energy bound fails, then $`1+\ln Q=o(\eta mg)`$, and the quantitative Balog–Szemerédi–Gowers theorem gives a subset of log size at least $`(1-o(1))\eta mg`$ and doubling at most $`(2Q)^{O(1)}`$. Apply the doubling bound with any fixed $`\theta'`$ strictly between $`\theta`$ and $`c_*`$. [Packing, degree bound and energy transfer](additive-doubling-of-large-subsets-at-every-prime-by-a-degree-preserving-stride.md#from-a-faithful-model-to-the-doubling-bound)

## From subsets to arbitrary endpoint weights

Write $`\widehat\mu(\xi)=\sum_z\mu(z)e^{2\pi i\xi z/p}`$ for a probability measure on $`S`$, and write $`R(\mu)=\sum_z\mu(z)^2`$. The $`L^q`$ norms of its Fourier transform below use uniform probability on the $`p`$ frequencies. Set

~~~math
                         a=\frac{\exp(\theta V(g))}{\ln Y}.
~~~

Here $`a\to0`$ since $`\ln m\ge(c_*-o(1))V(g)`$. At all sufficiently late terms, with an absolute constant $`C`$,

~~~math
 \|\widehat\mu\|_4^4=R(\mu*\mu)\le C R(\mu)^{1+a}.                    \tag{2}
~~~

Indeed (1) gives $`\mathcal E(A)\le e|A|^{3-a}`$ for every nonempty $`A\subseteq S`$, including a singleton directly. Orthogonality gives $`\|\widehat{\mathbf1_A}\|_4^4=\mathcal E(A)`$. Put $`t_0=R(\mu)`$ and $`\beta=(3-a)/4`$, with $`5/8\le\beta\le3/4`$ eventually. Writing $`\mu`$ as the integral of the indicators of its sets $`A_t=\{z:\mu(z)>t\}`$ and applying Minkowski's inequality gives

~~~math
 \|\widehat\mu\|_4\le e^{1/4}\int_0^\infty
       \min(t^{-1},t_0t^{-2})^\beta\,dt
 = e^{1/4}t_0^{1-\beta}\left(\frac1{1-\beta}+\frac1{2\beta-1}\right).
~~~

The two bounds on $`|A_t|`$ are the first and second moment bounds for $`\mu`$. Splitting at $`t=t_0`$ gives the integral, whose constants are uniform in $`a`$. Taking fourth powers proves (2). For any other probability law $`\nu`$ in the group, Cauchy–Schwarz gives $`R(\mu*\nu)\le R(\mu*\mu)^{1/2}R(\nu*\nu)^{1/2}`$. If $`\nu`$ is any nonzero scalar multiple in distribution of another endpoint law on $`S`$, both factors obey (2).

In particular the frequencies with $`|\widehat\mu|\ge t>0`$ carry a fraction at most $`Ct^{-2}R(\mu)^a`$ of its squared Fourier mass, since $`\|\widehat\mu\|_2^2=R(\mu)`$. This controls the spectrum with its Plancherel weights even for large differences between individual endpoint probabilities.

## Fair consecutive blocks and near-maximal phases

Let $`\mu_m`$ be the actual fair-bit law on $`S`$, write $`R_m=R(\mu_m)`$, and let $`h_\infty=-\ln\max_z\mu_m(z)`$. For every integer $`j\ge1`$,

~~~math
                 \ln Y\le j h_\infty+m\ln(1+2^{-j}).
~~~

Uniform digits in $`[0,2^j-1]`$ split into $`j`$ independent fair binary planes. Choosing the modal residue in each plane gives an atom at least $`e^{-j h_\infty}`$. The fiber of that atom has at least $`2^{jm}e^{-j h_\infty}`$ digit vectors. Translate this fiber by one binary representative for each of the $`Y`$ endpoints. They land in distinct residues and fit in $`[0,2^j]^m`$, proving the bound. Taking $`j=\lceil\log_2(2/g)\rceil`$ gives $`-\ln R_m\ge h_\infty\gg\ln Y/\ln(2/g)`$.

Since $`\mu_{2m}`$ is the convolution of $`\mu_m`$ and its dilation by $`x^m`$, for every fixed $`\theta'<c_*`$ with $`\theta'>0`$, (2) gives, eventually,

~~~math
           -\ln(R_{2m}/R_m)\ge \exp(\theta' V(g)).
~~~

Apply (2) with a strictly larger $`\theta<c_*`$. The same calculation applies to any two disjoint blocks of the same width placed at arbitrary offsets. When both fit in the original word all positions in this estimate belong to the original binary experiment.

There is also a direct angular count. Let $`N_{m+1}`$ count the frequencies for which the sum of the $`m+1`$ phases at $`1,x,\dots,x^m`$ has modulus at least $`m`$. At each counted frequency take the unit direction $`u`$ of the sum, write its phases $`z_i`$, and set $`\delta_i=1-\Re(z_i\overline u)`$. Then $`\sum\delta_i\le1`$, and

~~~math
 \tfrac12|z_i+z_{i+1}|\ge 1-\tfrac12(\delta_i+\delta_{i+1})
                         \ge 2^{-(\delta_i+\delta_{i+1})}.
~~~

Multiplication over $`0\le i<m`$ gives $`|\widehat\mu_m((x-1)\xi)|\ge 1/4`$. Since $`x\ne1`$, multiplication by $`x-1`$ permutes the frequencies. Hence

~~~math
       N_{m+1}/p\le 256\|\widehat\mu_m\|_4^4
       \le 256 C R_m^{1+a}
       \le R_m\exp(-\exp(\theta' V(g)))
~~~

eventually for each fixed $`0<\theta'<c_*`$. In particular this applies at $`m+1=\lfloor\log_2\lceil\log_2p\rceil\rfloor`$, the width of the near-maximal exponential-sum question. The extra decay in the angular count is measured relative to the actual return probability. A uniform bound exponential in $`m`$ for the count, or a uniformly positive rate $`g`$ for the original word, remains open. [Near-maximal exponential-sum formulation](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md)

## An unconditional angular estimate

Uniformly over all the allowed primes, widths and orders as $`m\to\infty`$,

~~~math
 \liminf\frac{-\ln(N_{m+1}/p)}
                   {m(\ln\ln m/\ln m)^3}\ge\frac94 ,
 \qquad
 \liminf\frac{-\ln R_m}
                   {m(\ln\ln m/\ln m)^3}\ge\frac94 .
~~~

To prove the second assertion, consider any sequence where the normalized left side for $`R_m`$ is bounded. Then $`g\to0`$ by the modal-fiber bound. In the range $`g\ln m/v>c_0`$, that same bound gives $`-\ln R_m\gg mg/v\gg m/\ln m`$, which has ratio tending to infinity. In the other range use the faithful model at this width. Its nontorsion unit has $`H\ll g\to0`$, so its degree tends to infinity. The local binary collision has $`-\ln R_m\ge mH(1-Ce^{-c/H})`$ by the native fair estimate. Louboutin's lower bound with $`d\le m`$ and eventual monotonicity of $`\ln\ln d/\ln d`$ proves the claimed constant. The near-maximal count always satisfies $`N_{m+1}/p\le16R_m`$, by its inclusion in the Fourier set at threshold $`1/4`$ and Plancherel, which proves the first assertion. [Louboutin's asymptotic constant as recorded by Voutier](https://arxiv.org/pdf/1211.3110#page=2)
