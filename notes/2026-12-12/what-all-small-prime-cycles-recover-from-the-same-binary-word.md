# What all small prime cycles recover from the same binary word

Consider the ordinary subset sums $U(x)=\sum_{j<m}u_jx^j$ in the additive group $C_p$, with independent fair binary digits $u_j$. At the primes in a single interval $P\le p<2P$ of scale $P=C\sqrt{m\log m}$, the full list of observations over the nonzero multipliers determines every digit for all sufficiently large $m$ and a sufficiently large absolute $C$. Thus the joint probability of a triple coincidence is exactly $4^{-m}$, although any individual observation takes only $O(\sqrt{m\log m})$ values. There is a separate bound on how much of this recovery survives if every allowed multiplier must be a root of the same integral polynomial.

## Exact integer residue counts at small primes

For a finite set $\mathcal P$ of odd primes put

```math
 D(\mathcal P)=\sum_{k:\,k\mid p-1\text{ for some }p\in\mathcal P}\varphi(k).
```

Assume $\lceil m/(p-1)\rceil<p$ for all primes used. When two words give identical readings at every nonzero multiplier at $p$, their difference $W$ vanishes at all the roots of $T^{p-1}-1$ over $\mathbb F_p$. Its remainder modulo that polynomial over the integers has coefficients equal to the signed counts in the residue classes of indices modulo $p-1$. Each count has absolute value at most $\lceil m/(p-1)\rceil$. The coefficients vanish modulo $p$ and hence vanish as integers. Conversely vanishing of all these integer counts gives equality at every multiplier. This identifies the exact joint partition on the original masks with their remainder partition modulo the monic integer polynomial

```math
 L_{\mathcal P}=\mathop{\rm lcm}_{p\in\mathcal P}(T^{p-1}-1)
               =\prod_{k:\,k\mid p-1\text{ for some }p\in\mathcal P}\Phi_k(T).
```

The degree of this polynomial is $D(\mathcal P)$. When this degree is at least $m$ the map on words is injective. For any degree the largest joint atom is at most $2^{-\min(m,D(\mathcal P))}$, by conditioning on all digits outside the first $\min(m,D(\mathcal P))$ sites. Thus each finite list of small primes gives an immediately computable lower bound on the degree of the information it recovers. The exact reconstruction criterion permits any subset of the original primes whose retained degree still exceeds or equals $m$.

On the full interval $P\le p<2P$ the distinct factors $\Phi_{p-1}$ alone give $D(\mathcal P)\gg P^2/\log P$. Here is an elementary deduction of the positive-proportion estimate needed for this assertion. For $n=p-1$ put $V(n)=\sum_{\ell\mid n,\ \ell\text{ prime}}1/\ell$. Average over $p$ in the interval. For $\ell\le\sqrt{2P}$ the Brun–Titchmarsh inequality gives at most $O(P/((\ell-1)\log P))$ eligible $p$. Their total contribution to the average is bounded since $\sum_{\ell}1/(\ell(\ell-1))$ converges and the interval contains $\asymp P/\log P$ primes. The larger divisors of each $n$ have total reciprocal $O(\log P/\sqrt P)$. Hence a positive proportion of the primes have $V(p-1)\le C_0$. The inequality $\log(1-1/\ell)\ge-2/\ell$ yields $\varphi(p-1)\gg P$ for each such prime. This proves the degree bound and the small-prime assertion. The classical averaged primitive-root density gives a stronger asymptotic. [Classical average over shifted primes](https://www.numdam.org/article/MSMF_1971__25__169_0.pdf#page=3)

At width $100$ the five primes $17,19,23,29,31$ suffice. The union of divisors of their predecessor integers is

```math
 \{1,2,3,4,5,6,7,8,9,10,11,14,15,16,18,22,28,30\}.
```

The totients sum to exactly $100$. At each prime there are at most seven sites in any one index class. All $2^{100}$ words therefore have distinct joint observations, with triple coincidence probability $4^{-100}$.

## Restriction to the roots of one polynomial

Let $F$ be any monic irreducible nontorsion unit polynomial of degree $d$ and set $H=\log M(F)$. At each prime retain only the multipliers satisfying $F(x)=0$ modulo $p$. Include every such multiplier, with no splitting requirement. Write $K$ for the number of joint endpoints of one binary word. For any finite set $\mathcal P$,

```math
 \log K\le \sum_{p\in\mathcal P}
     \log |\mathop{\mathrm{Res}}(F,T^{p-1}-1)|
 \le |\mathcal P|d\log2+H\sum_{p\in\mathcal P}(p-1).
```

Indeed put $O=\mathbb Z[T]/F$. All retained marks at a fixed prime together factor through the additive quotient $O/(T^{p-1}-1)O$. Its finite order is the absolute determinant of multiplication by $T^{p-1}-1$, since $F$ has no torsion root. On every complex root $z$ the corresponding factor satisfies $|z^{p-1}-1|\le2\max(1,|z|)^{p-1}$. Taking the product proves the estimate. This treats correlations among all roots at each prime automatically.

Consequently, in the very interval which recovers every digit without the compatibility requirement,

```math
 \log K\ll_C d\sqrt{m/\log m}+Hm.
```

Along $H\to0$ with $d^2=o(m\log m)$ the compatible marks have only $e^{o(m)}$ possible joint values. In particular the probability of a triple coincidence there is at least $K^{-2}=e^{-o(m)}$, by convexity. The full interval supplies an exponential count of distinct words; how many can be distinguished using only the compatible roots is the constraint relevant to Lehmer. Using just one mark per prime in this interval always has log support $O(P)=o(m)$ even before any compatibility restriction, since the target size is at most the product of the primes.

## A multiplicative estimate for successive prime observations

There is also a sufficient condition using a prescribed list of marks $(p_i,x_i)$ in any order. Distribute disjoint pairs of digit sites $(a,b)$ among stages $i$. At stage $i$ require $x_j^a=x_j^b$ for every earlier $j<i$. Write $\delta_{i,e}=x_i^a-x_i^b$ in $C_{p_i}$ for its pair increments. If the increments at each stage have distinct binary subset sums in that stage's prime cycle and the total number of pairs is $R$, then every joint atom is at most $(3/4)^R$ and the probability of a triple coincidence is at most $(3/4)^{2R}$. These bounds concern the same word at every prime.

Reveal the unordered bits in all pairs, and reveal the remaining sites. Each mixed pair has a still fair independent orientation; changing it adds its increment at the current prime and changes no earlier reading. Conditional on the already exposed information, at each stage the required endpoint therefore determines at most one assignment of the orientations of its mixed pairs after the earlier orientations have been specified. Subsequent choices do not affect this stage. With $s_i$ mixed pairs at stage $i$, the probability of a prescribed joint target is at most $\prod_i2^{-s_i}$. The mixed indicators before exposure are independent with mean $1/2$, giving the asserted factor $3/4$ per pair. Squaring the maximum-atom bound bounds the triple probability.

Without the hypothesis of distinct subset sums, a computable upper bound on each joint atom is instead the product over the stages of

```math
 {1\over p_i}\sum_{t\bmod p_i}
   \prod_e {1+|\cos(\pi t\delta_{i,e}/p_i)|\over2}.
```

Conditioned on the mixed pairs, Fourier inversion bounds every atom of their orientation sum by the average of the products of the indicated absolute cosines over those pairs. Averaging the independent mixed indicators yields the displayed formula. For $r$ pairwise distinct stage increments, the nonzero-frequency summands are at most $\exp[-c(r-1)^3/p_i^2]$ with an absolute $c>0$. Indeed dilation by nonzero $t$ preserves distinctness, so the sum of squared distances of $t\delta_{i,e}/p_i$ to the nearest integer is at least $c(r-1)^3/p_i^2$, attained in order of magnitude by the residues nearest zero. Also $`(1+|\cos(\pi z)|)/2\le\exp(-\|z\|^2)`$. Thus enough distinct switches make the conditional cost at the new prime nearly $1/p_i$. Pair allocations of positive linear size with stagewise distinct subset sums would suffice for a uniform exponential estimate for a given compatible packet. No such allocation for every nontorsion source is established here.
