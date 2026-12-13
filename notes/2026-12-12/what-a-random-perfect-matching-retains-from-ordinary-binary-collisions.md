# What a random perfect matching retains from ordinary binary collisions

Take $`n=2m`$ sites and any endpoint map $`Z`$ on the fair binary cube. Choose a uniform perfect matching $`M`$ of the sites. Within every matched pair choose exactly one site, with independent fair orientations. Let $`C_M`$ be the conditional probability that two independent resulting words have equal endpoints. Let $`E=-\log\Pr(Z(U)=Z(V))`$ for independent unrestricted fair words $`U,V`$. Put $`e=E/n`$. All logarithms are natural. At every width,

```math
 -\log\mathbb E_M C_M\ \ge\ nJ(e)-O(\log(2+n)),\qquad
 J(e)=\min_{0\le r\le1}\left\{\tfrac12\log(1+r^2)+e\frac{1-r}{1+r}\right\}.
```

The constants are absolute. $`J(e)>0`$ for $`e>0`$ and $`J(e)=e-2e^2+O(e^3)`$ at zero. With probability at least $`1-e^{-t}`$ a single matching has at least $`\exp(nJ(e)-O(\log(2+n))-t)`$ distinct possible endpoints, by Markov and Cauchy–Schwarz. For any ordinary subset-sum map on an abelian group one also has $`-\log\mathbb E_M C_M\le E+O(1)`$. Consequently if $`\log n=o(E)`$ and $`E=o(n)`$, the mean collision probability has exponent $`(1+o(1))E`$. This applies to every high-order prime multiplier in the slow regime at logarithmic width, without a degree or relation hypothesis. It preserves a positive rate whenever one is known for the original collisions. [All-prime lower bound for the original binary entropy](../../solved-conjectures/research/lehmer-mahler-measure/three-fixed-block-constructions-for-every-prime-cycle.md#an-unconditional-product-at-logarithmic-width)

## The matching law as a mixture of cube noise

Write $`N=\binom{2m}{m}`$ and let $`A,B`$ denote two independent orientations conditional on the same uniform matching. Marginally $`A`$ is a uniformly chosen $`m`$-subset. Given $`A`$, the number $`j=|A\setminus B|`$ has distribution $`2^{-m}\binom mj`$, and conditional on $`j`$, the $`\binom mj^2`$ possible sets $`B`$ are equally likely by symmetry. The point probability of the ordered pair is therefore $`1/(N2^m\binom mj)`$.

For $`-1\le r\le1`$ take a uniform cube word and flip each bit independently with probability $`\theta=(1-r)/2`$ to form a second word. Write $`Q_r(F)`$ for the probability both words belong to $`F`$. For a family $`F`$ of middle-layer words put $`q_M(F)=\Pr(A\in F\mid M)`$. The substitution $`v=\theta^2/(\theta^2+(1-\theta)^2)`$ in the beta integral $`1/\binom mj=(m+1)\int_0^1 v^j(1-v)^{m-j}\,dv`$ gives the exact identity

```math
 \mathbb E_M q_M(F)^2=
 \frac{(m+1)4^m}{N}\int_{-1}^1
 \frac{1-r^2}{(1+r^2)^{m+2}}\,Q_r(F)\,dr.
```

Indeed each ordered pair of middle words at Hamming distance $`2j`$ appears in $`Q_r(F)`$ with mass $`4^{-m}\theta^{2j}(1-\theta)^{2m-2j}`$, and $`|dv/dr|=(1-r^2)/(1+r^2)^2`$.

For any cube family of full-cube density $`d`$, Bonami–Beckner gives $`Q_r(F)\le d^{2/(1+|r|)}`$. For a negative correlation apply Cauchy–Schwarz to the positive-correlation operator with one of the two families complemented at every bit. For the endpoint fibers use their unrestricted densities $`p_z`$ as upper bounds on the densities of their middle slices. Interpolation of powers by Hölder yields

```math
 \sum_z p_z^{2/(1+|r|)}\le
       \left(\sum_zp_z^2\right)^{(1-|r|)/(1+|r|)}.
```

Summing the mixture over fibers and using $`(m+1)4^m/N=O((m+1)^{3/2})`$ proves the bound for $`J`$. Differentiation shows that for sufficiently small positive $`e`$ the interior minimizer satisfies $`r(1+r)^2/(1+r^2)=2e`$. The left side is increasing on $`[0,1]`$ and has derivative one at zero. Thus $`r=2e+O(e^2)`$, giving the stated expansion. For subset sums, Jensen gives $`\mathbb E_M C_M`$ at least the collision probability of the uniform middle layer. For any list in an abelian group the latter is at least $`c e^{-E}`$ by the balanced-sign comparison. [Bonami–Beckner inequality](https://www.cs.cmu.edu/~odonnell/boolean-analysis/lecture16.pdf) · [Uniform-layer collision comparison](../2026-12-11/the-collision-cost-at-the-transition-between-central-and-off-center-subset-sums.md)

## Which individual fibers a matching can hit

If $`F`$ has relative middle-layer density $`\delta>0`$, its full-cube density is $`d=N4^{-m}\delta`$. In the mixture bound use

```math
 d^{2/(1+|r|)}\le d^2\exp(2|r|\log(1/d)),\qquad
 \log(1+r^2)\ge(\log2)r^2.
```

Completing the square in the resulting Gaussian integral and using $`N4^{-m}\asymp(m+1)^{-1/2}`$ yields

```math
 \mathbb E_M q_M(F)^2\le C\delta^2
     \exp\!\left(C\frac{(\log(1/\delta)+\log(2+n))^2}{n}\right).
```

Since $`\mathbb E_M q_M(F)=\delta`$, the reciprocal of the last factor, up to an absolute constant, is a lower bound for the probability that the matching hits $`F`$. In particular, if $`J_0`$ occupied residues each have middle-layer density at least $`e^{-v}`$, some matching retains at least $`cJ_0\exp(-C(v+\log(2+n))^2/n)`$ of those particular residues.

There is also a Shannon bound. Write $`H_{\rm mid}`$ for the middle-layer endpoint entropy, let $`K`$ be its support size and let $`H_M`$ be the conditional endpoint entropy at a fixed matching. At a fiber of density $`\delta`$, Jensen in the probability measure $`q_M/\delta`$ bounds the contribution to $`H_{\rm mid}-\mathbb E H_M`$ by $`\delta\log(\mathbb E q_M^2/\delta^2)`$. For a sampled middle endpoint the information $`I=-\log\delta`$ satisfies $`\Pr(I>\log K+t)\le e^{-t}`$ because at most $`K`$ atoms contribute. Integrating the upper tail and applying the last moment bound gives

```math
 0\le H_{\rm mid}-\mathbb E_M H_M
       \le C\!\left(1+\frac{(\log K+\log(2+n))^2}{n}\right).
```

For ordinary subset sums the original fair Shannon entropy differs from $`H_{\rm mid}`$ by $`O(\sqrt n\log(2+n))`$. Couple the fair word to a uniform middle word by uniformly removing excess selected sites or inserting missing sites. The latter word is uniform by permutation symmetry. Conditional on the number changed, recording the set of changes and their common sign determines the endpoint difference. Its entropy is at most $`O(\log(2+n))+\mathbb E|\mathrm{Bin}(n,1/2)-n/2|\log(2+n)`$, which bounds the absolute difference of the endpoint entropies. The support and collision comparisons distinguish genuinely infrequent fibers from typical ones.

## A quadratic loss can occur

For an example on general additive sites, take $`k`$ independent basis vectors and $`n-k`$ zeros. Then $`E=k\log2`$. If $`j`$ matching edges have both sites among the $`k`$ independent sites, the output is uniform on $`2^{k-j}`$ points. Since $`\mathbb E j=\binom k2/(n-1)`$, Jensen gives

```math
 E+\log\mathbb E_M C_M=\log\mathbb E_M2^j
            \ge(\log2)\binom k2/(n-1).
```

At $`\sqrt{n\log n}\ll k\ll n`$ this loss has order at least $`E^2/n`$. Thus arbitrary additive lists cannot admit a uniform $`o(E^2/n)`$ replacement in the slow regime. There are also high-order geometric progressions on which **every** matching loses a positive exponential factor in the number of occupied residues. [The prime-field construction](why-every-perfect-matching-can-lose-ordinary-prime-subset-sums.md)

## The sharp quadratic coefficient for a single fiber

The mixture also gives the more precise upper estimate for a family of middle-layer density $`\delta=e^{-v}`$,

```math
 \log\frac{\mathbb E_Mq_M(F)^2}{\delta^2}
 \le \max_{0\le r\le1}\left\{-\tfrac n2\log(1+r^2)
       +\frac{2r}{1+r}(v+\log(4^m/N))\right\}+O(\log(2+n)).
```

At $`v/n\to0`$ with $`v^2/n\gg\log n`$ in the sense that their ratio tends to infinity, this is at most $`(2+o(1))v^2/n`$. The maximizer has $`r=2(v+O(\log n))/n+O((v+\log n)^2/n^2)`$, by the same derivative calculation as for $`J`$.

For sharpness, divide the $`2m`$ sites into two sets of size $`m`$. Let $`F`$ consist of middle words selecting $`m/2+t`$ sites in the first set, with $`m`$ even. This is a single fiber of the additive count of selected sites in the first group, restricted to the middle layer. Fix $`0<u<1/4`$ and take $`t=\lfloor um\rfloor`$. If the matching has $`j`$ cross-group edges, then

```math
 \Pr(J=j)=\frac{2^j(m!)^3}{(2m)!\,j!\,((m-j)/2)!^2},\qquad
 q_M(F)=2^{-j}\binom{j}{j/2+t}
```

for $`m-j`$ even, with out-of-range binomial coefficients zero. For the first formula, choose and match the two $`j`$-site cross-group sets, then match the remaining sites within each group. In the second formula, pairs entirely in the first group contribute exactly $`(m-j)/2`$ sites.

Write $`I(a)=\log2+a\log a+(1-a)\log(1-a)`$. For $`s=1,2`$, Stirling estimates and summation over at most $`m+1`$ values give

```math
 F_s(u):=\lim_{m\to\infty}-m^{-1}\log\mathbb E q_M(F)^s
       =\min_{2u\le a\le1}\{I(a)+s a I(1/2+u/a)\}.
```

For $`u\downarrow0`$ the minimizers approach $`1/2`$, since the first term has a unique minimum there, the second is nonnegative, and their sum at $`1/2`$ tends to zero. In a fixed neighborhood of $`a=1/2`$ the objective has a unique smooth local minimizer for small $`u`$, by strict convexity there and the implicit function theorem. Write $`a=1/2+b`$. The derivatives of $`I(1/2+b)=2b^2+O(b^4)`$ and $`a I(1/2+u/a)=2u^2/a+4u^4/(3a^3)+O(u^6)`$ give $`b=2s u^2+O(u^4)`$. Substitution gives

```math
 F_s(u)=4s u^2+(32s/3-8s^2)u^4+O(u^6).
```

Here $`\delta=\mathbb E q_M(F)`$. The rate of $`\log(\mathbb E q_M(F)^2/\delta^2)`$ per $`m`$ is $`2F_1-F_2=16u^4+O(u^6)`$, and $`\log(1/\delta)/m\to F_1=4u^2+O(u^4)`$. Thus its ratio to $`(\log(1/\delta))^2/n`$ tends to two in the iterated limit, first $`m\to\infty`$ and then $`u\downarrow0`$. This establishes sharpness for the individual-fiber second moment.
