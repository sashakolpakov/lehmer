# One sparse set of positions retains the full prime-cycle entropy floor

Let $n=\lceil\log_2 p\rceil$ for an odd prime $p$ and let $x\in\mathbb F_p^\times$. Write $J_x(U)$ for the probability that two independent fair binary sums on the same labeled set of positions $U\subseteq[0,n)$ agree at $x$. All logs below are natural. Use either of the following normalizations.

- Put $F(n)=(\ln n/\ln\ln n)^3$, $f=F(n)$ and take any $0<A<\mathcal D$, where $\mathcal D$ is the lower limit of $F(d)\ln M(\alpha)$ over nontorsion algebraic units of degree $d\to\infty$. In particular every $A<9/4$ with $A>0$ works.
- If the minimum $L(n)$ of $\ln M(\alpha)$ over nontorsion units of degree at most $n$ tends to zero, take $f=1/L(n)$ and $A=1$.

Fix $0<\epsilon<A$. There are absolute constants $C,C_1,c>0$. Call a mark eligible if its multiplicative order exceeds $C A n/f$. Put $K_{A,\epsilon}=C_1A(1+\ln(A/\epsilon))$ and $c_{A,\epsilon}=c\epsilon/K_{A,\epsilon}$. A uniform set $U$ of $m\ge K_{A,\epsilon}n/f$ positions satisfies

```math
    -\ln J_x(U)\ge (A-\epsilon)n/f
```

**at every eligible mark of every prime of width $n$**, outside one exceptional event of probability at most $\exp(-c_{A,\epsilon}m)$ for all sufficiently large $n$. The lower bound uses the original width $n$ even if $m/n$ tends to zero. It also bounds the fair Shannon entropy and the logarithm of the ordinary support on $U$. The deterministic ceiling $-\ln J_x(U)\le m\ln2$ shows why order $n/f$ positions is necessary. The order threshold has the correct scale at $m=O(n/f)$. For order $t$, group the retained positions by their residue modulo $t$. A class containing $m_i$ sites contributes at most $1+m_i$ values. The total log support is at most $t\ln(1+m/t)$ by concavity, which is $o(n/f)$ when $m=O(n/f)$ and $t=o(n/f)$. The optimal constants at fixed accuracy remain open. [Original-width sharp coefficients](the-sharp-common-rate-of-prescribed-binary-rows-at-every-prime.md#the-upper-bound-along-reducing-primes)

## Separating the marks by dissociated rank

Let $b_x$ be the greatest number of original sites on which every binary sum is distinct. Both normalizations have $f\to\infty$ and $f=O(F(n))$. Put $v_0=\lceil4A n/(f\ln2)\rceil$ and $B=\lceil C_2v_0\rceil$, with $C_2$ a sufficiently large absolute constant. First take a Bernoulli mask $V$ retaining each position with probability $q=K/f$, where $K\ge 12A/\ln2$ is fixed while $n$ tends to infinity. With failure probability $\exp(-\Omega(A n/f))$ its size exceeds $v_0$. From such a $V$ draw a uniform $v_0$-element subset. Its marginal conditional on $|V|\ge v_0$ is uniform. With probability at least $1-e^{-c v_0}$ this subset has at least $v_0/2$ dissociated sites at every mark in every field with $b_x\ge B$. Indeed equation (1) of the simultaneous sparse-mask theorem with $k=\lfloor v_0/8\rfloor$ has this error for large fixed $C_2$, since $v_0/\ln n\to\infty$. Conditioning on the bits outside a dissociated set of size $l$ bounds every endpoint probability by $2^{-l}$. This proves the required collision bound at all these marks. [Simultaneous sparse-mask theorem](../2026-12-11/one-sparse-random-set-retains-nearly-every-binary-digit-at-all-high-order-marks.md)

For $b_x<B$, take $C$ in the order condition sufficiently large that the order exceeds $K_0 b_x$, where $K_0$ is the absolute constant in the order-sensitive small-rank inverse theorem. It supplies a marked monic irreducible nontorsion unit polynomial $P$ of degree at most $2B$ for all sufficiently large $n$. Across all the relevant primes the complex labels can be taken from a list of size $\exp(O(1+B^2/n))=\exp(o(n/f))$. Indeed their degrees are $O(B)$ and log Mahler measures are $O(B/n)$, and the polynomial count in the inverse theorem uses just these two bounds. The estimate on the number of native values in a mask fiber in the proof of that theorem holds for every mask $U$ at once. Each modular fiber contains at most $\exp(C_3|U|(1+w)e^{-2w})$ native values, where $w\asymp n/b_x$. The exponent is $o(n/f)$ uniformly since $n/b_x\gg_A f$. Cauchy–Schwarz on the masses of the native values in each modular fiber gives

```math
                  J_x(U)\le \exp(o(n/f)) J_P(U).
```

Here $J_P$ uses a complex root of $P$, and the factor in this inequality is independent of $U$. [Small-rank inverse and the ambiguity on masks](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#a-lattice-cutoff-from-the-measured-rank)

## Averaging the native return with a common reference measure

Write $H=\ln M(P)$ and $h=A/f$. All listed sources that can arise as above have $H\ge h$ eventually. In the first normalization this follows from $d\le n$, eventual monotonicity of $F$, the strict margin $A<\mathcal D$, and the positive minimum at bounded degree. In the second it is the definition of $L(n)$.

The native Bernoulli-mask estimate can use the same reference value $h$ at all $H\ge h$. To see this, let $s=\pi^2/(4qk)$, $k=\lceil1/(2h)\rceil$ and $\Theta(s)=\sum_{j\in\mathbb Z}e^{-s j^2}$. For every positive integer $k$, the character grouping and the triangular Gaussian estimate give

```math
       \mathbb E_V J_P(V)\le
       \left[\frac{\Theta(s e^{2kH})}{\Theta(s)}\right]^{n/k}
       \le \left[\frac{\Theta(s e^{2kh})}{\Theta(s)}\right]^{n/k}.
```

The last inequality uses monotonicity of $\Theta$. Poisson summation expresses the negative logarithm of the last bound, divided by $n$, as $h+k^{-1}[\ln\Theta(4qk)-\ln\Theta(4qk e^{-2kh})]$. Since $2kh\to1$ and $qk\asymp K/A$, this is at least $h[1-Ce^{-cK/A}]$ for $K/A\ge1$, with absolute constants. This reference-value step covers even a source whose own log measure exceeds $q$. [Native mask estimate and arbitrary integer grouping parameter](the-mahler-exponent-of-the-zero-sector-for-adjacent-swaps.md#a-fair-collision-on-independently-retained-sites)

Choose $K=C_4 A(1+\ln(A/\epsilon))$ with a sufficiently large absolute $C_4$ so that $K\ge12A/\ln2$ and the last error costs at most $\epsilon/(4f)$. Markov's inequality puts $J_P(V)$ below $\exp[-(A-\epsilon/2)n/f]$ with failure probability at most $\exp[-\epsilon n/(4f)]$. Sum over the common list and apply the uniform fiber estimate. Together with the large-rank case this gives the claimed bound at every mark, with failure probability $\exp(-c_5\epsilon n/f)$ for one Bernoulli mask. The sum over native polynomials already covers all primes of the same bit width.

To pass to $m\ge4Kn/f$ take $s_0=\lfloor m/(2qn)\rfloor$ independent Bernoulli masks of the preceding law. The union has independent site indicators and mean size at most $m/2$, so its size exceeds $m$ with probability at most $e^{-cm}$. When it fits, extend it uniformly to an $m$-set. In the complementary event take a fresh uniform $m$-set. Permutation invariance gives the uniform $m$-set law. Adding independent fair sites decreases collision probability by the contraction of convolution on $\ell^2$. Failure therefore requires either an oversize union or failure in every independent sample. Its probability is at most $e^{-cm}+\exp[-c_5\epsilon s_0 n/f]\le\exp[-c_{A,\epsilon}m]$ after reducing the constant.

## Smaller orders when more sites are retained

At any mark of order $t=o(n)$, write $v_i$ for the number of sites of $U$ congruent to $i$ modulo $t$. Consider either the log support or the negative log collision probability. For the former put $g_i=\ln(1+v_i)$ and for the latter put $g_i=-\ln[4^{-v_i}\binom{2v_i}{v_i}]$. If $G_x(U)$ is the corresponding statistic, then on **every** mask

```math
   \frac{\varphi(t)}{t}\sum_{i=0}^{t-1}g_i-o(t)
       \ \le\ G_x(U)\ \le\ \sum_{i=0}^{t-1}g_i.                       \tag{1}
```

The upper bound groups all bits from the same residue class. For collisions, equality of all the class counts in two words is sufficient. To prove the lower bound note $b_x\le t$, since two repeated powers already collide. The small-rank lattice construction before its torsion exclusion works at every order. Every modular relation with coefficient norm below $e^w$ vanishes at the marked complex factor, with $w\asymp n/b_x$. The relation $T^t-1$ has norm $\sqrt2$ and fits inside the window, so this factor must be $\Phi_t$. Indeed it is cyclotomic of conductor dividing $t$, and its reduced root has order $t$. The earlier mask-fiber bound has logarithm $O(n(1+w)e^{-2w})=o(t)$ since $n/t\to\infty$. It transfers both statistics with this additive loss. In characteristic zero any $\varphi(t)$ consecutive residue classes are independent over the rationals, since their powers form a scaled basis for $\mathbb Q(\zeta_t)$. Keep the interval of this length with the largest sum of $g_i$. For collisions, condition on both words outside these classes. The difference of the two binomial counts in each retained class has its largest atom at zero, equal to $e^{-g_i}$. Averaging the interval sum over starting positions proves (1). [Short relations and modular fiber counts before the torsion exclusion](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#the-order-cutoff-in-terms-of-the-rank)

The theorem for a uniform $m$-set therefore also holds, in the **same** event up to an extra $e^{-cm}$ failure probability, at all orders satisfying

```math
              t\le m/100,\qquad \varphi(t)\ln(1+m/t)\ge16A n/f .
```

It suffices to consider the additional orders $t\le C A n/f$, for which the uniform error in (1) is $o(n/f)$. With probability $1-e^{-\Omega(m)}$, simultaneously for every $t\le m/100$, at least half the classes contain $m/(8t)$ or more sampled sites. Otherwise fix $\lceil t/2\rceil$ deficient classes. They contain at least $0.49n$ of the original sites but fewer than $m/8$ of the sample, with hypergeometric lower-tail probability at most $e^{-m/5}$. Summing over at most $2^t$ choices and then over $t$ preserves the exponential bound because $m\gg\ln n$. The central binomial estimate $4^{-v}\binom{2v}{v}\le (1+v)^{-1/2}$ gives $\sum_i g_i\ge(t/4)\ln(1+m/(8t))$ for collisions. For $m/t\ge100$ this logarithm exceeds $\tfrac13\ln(1+m/t)$, which gives the claimed coefficient with room for the projection error.

For prime orders $t\sim\xi n/(f\ln f)$ at any fixed $\xi>0$, the full ordinary word satisfies

```math
   \frac{f}{n}\ln |S_n(x)|\to\xi,\qquad
   \frac{f}{n}[-\ln J_x([0,n))]\to\xi/2,\qquad
   \frac{f}{n}H(S_n)\to\xi/2 .                                      \tag{2}
```

Here $\varphi(t)/t\to1$, every class count is $n/t+O(1)$ and $\ln(n/t)\sim\ln f$. For collisions use $-\ln[4^{-v}\binom{2v}{v}]=\tfrac12\ln(1+v)+O(1)$ in (1). The entropy upper bound is the sum of the binomial entropies, each at most $\tfrac12\ln(1+v)+O(1)$ by adding independent uniform noise on a unit interval and bounding differential entropy by that of the Gaussian with the same variance. Collision entropy gives the matching lower bound. Such examples occur at every sufficiently large width. Choose a prime $t$ asymptotic to the given target by the prime number theorem. The Siegel–Walfisz estimate gives primes $p\equiv1\pmod t$ in $(2^{n-1},2^n)$ because $t\le n$. An element of order $t$ then exists in the cyclic multiplicative group. [The same progression estimate for the logarithmic-width prime dyad](a-triangular-product-of-ordinary-subset-counts-at-the-same-prime.md)

## Revealing all bits outside one part

Consider a uniformly random partition of the original positions into $s=o(f)$ prescribed parts of equal size up to rounding. With probability tending to one, every part by itself supplies at least $(A-o(1))n/f$ collision entropy at every eligible mark and prime of this width. Each part has a uniform marginal. For fixed $\epsilon$ the union bound costs at most $s\exp(-c_{A,\epsilon}\lfloor n/s\rfloor)$, and then one may let $\epsilon$ decrease by diagonalization. The same holds for a prescribed partition size profile with minimum size $\gg n/f$. Given all the fair bits outside a part, the unknown endpoint is a translate of its fair sum on that part.

In particular let $A_*=\mathcal D<\infty$ in the first normalization or $A_*=1$ in the second. At all marks of order exceeding $C A_* n/f$ with full word entropy $H(S_n)\le(A_*+o(1))n/f$, revealing the bits on the complement of **any one** part gives

```math
        I(S_n;(B_i)_{i\notin U})=H(S_n)-H(S_n\mid (B_i)_{i\notin U})=o(n/f).
```

Here the partition has already been fixed and is known. The entropy assumption holds along the established reducing-prime sequences where even the full log support is $(A_*+o(1))n/f$. Those sequences also give an upper bound on what any choice of retained sites can ensure at the worst mark. On them a deterministic contiguous mask of $\lfloor\theta n\rfloor$ sites, for fixed $0<\theta<1$, has log support at most $(\theta A_*+o(1))n/f$ by the same native embedding-box count with $d\ln(2+4n)=o(n/f)$. Thus the location of retained sites matters even at fixed density. [Sharp reducing sequences in both normalizations](the-sharp-common-rate-of-prescribed-binary-rows-at-every-prime.md#the-upper-bound-along-reducing-primes)

The exponential failure bound also permits deletions chosen after seeing the sample. For fixed $A,\epsilon$ choose $0<\delta<1/2$ so small that the binary entropy $h_2(\delta)<c_{A,\epsilon}(1-\delta)/2$. If $(1-\delta)m\ge K_{A,\epsilon}n/f$, expose the uniform $m$-set as an ordered sample. Each sublist of $m-\lfloor\delta m\rfloor$ specified labels has a uniform underlying set. Summing the failure bound over at most $\exp[mh_2(\delta)]$ choices shows that, outside probability $e^{-\Omega_{A,\epsilon}(m)}$, every deletion of at most $\lfloor\delta m\rfloor$ retained sites preserves the stated coefficient at every eligible mark.
