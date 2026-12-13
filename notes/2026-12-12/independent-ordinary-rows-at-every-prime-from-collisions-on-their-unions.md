# Independent ordinary rows at every prime from collisions on their unions

Put $n=\lceil\log_2p\rceil$, $Q=\ln p$, $a=\ln2$ and $F(n)=(\ln n/\ln\ln n)^3$ for large $n$. Consider **every** multiplier $x\in\mathbb F_p^\times$ with $\mathop{\mathrm{ord}}_p(x)>2n^2$. Give row $j$ exactly $jn$ consecutive powers, placing the rows end to end starting at exponent zero. The first $r$ rows occupy $W=nr(r+1)/2$ sites.

Let $\mathcal D$ be the lower limit of $F(d)\ln M(\alpha)$ over nontorsion algebraic units with degree $d\to\infty$. Set $f=F(n)$ and fix $0<A<\mathcal D$. Whenever $r^2=o(f/\ln\ln f)$, one can choose an alphabet of ordinary binary words in **each** row, simultaneously, with

```math
 \ln |B_j|\ge (c_r A-o(1))\,jn/f,\qquad c_r=\frac{r+1}{2r},\qquad 1\le j\le r,                    \tag{1}
```

such that every tuple from $B_1\times\cdots\times B_r$ gives a different residue from its one concatenated ordinary word. The error is uniform over the eligible multipliers at every sufficiently large prime. With probability tending to one, independently sampled lists in all the rows contain jointly injective alphabets of the indicated sizes. The coefficient is one for a single row, three quarters for two, and tends to one half as the number of rows grows. Louboutin gives $\mathcal D\ge9/4$, so any fixed $A<9/4$ works unconditionally. [Degree bound and the all-prime estimate for individual intervals](the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md)

There is also a normalization by the actual degree minimum. Let $L(n)$ be the minimum log Mahler measure over nontorsion algebraic units of degree at most $n$. If $L(n)\to0$, take $f=1/L(n)$ and $A=1$ in (1). Both formulations allow the larger range

```math
      \limsup_{p\to\infty}\frac{W\ln\ln f}{nf}\le\frac{a^2}{6A}.         \tag{2}
```

In particular rows totaling a positive constant times $nf/\ln\ln f$ can be used. Their individual choices are independent in the sense of unique recovery of **all** tuples, even when the reducing prime and multiplier are chosen adversely. An upper bound on the worst-multiplier coefficient is given below.

## Collision probabilities on every union of rows

For a set of sites $M$ let $J_x(M)$ be the probability that two independent fair binary words supported on $M$ have the same endpoint. Under (2) we show, simultaneously for **every** $M\subseteq[0,W)$ with $|M|\ge n$, that

```math
                    -\ln J_x(M)\ge(A-o(1))|M|/f .                      \tag{3}
```

In both formulations $f\to\infty$ and $f=O(F(n))$ by Dobrowolski's bound, so $n/f\to\infty$. Put $w=\tfrac12\ln\ln f+\tfrac12\ln(12\pi e)$, $b=\lfloor Q/w\rfloor$, $T=W+b+2$. Then $T/W\to1$. Use the stable filtration at slope cutoff $w$ of the index-$`p`$ lattice $L_t$ of integer words of length $t$ vanishing at $x$. Write $V_t$ for its low space and $k_t$ for the codimension. Every positive-rank $i$ sublattice of the projection $\Gamma_t$ of $L_t$ perpendicular to $V_t$ has determinant greater than $e^{wi}$. In particular $k_t\le b$. At our widths $t\ge W\ge n>b$, the spaces $V_t$ are nonzero. Padding and shifting imply the codimensions are nonincreasing. [Filtration and equal consecutive codimensions](the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#a-long-prefix-at-one-prime)

If $k_T>0$, there are equal positive codimensions at $t,t+1$ for some $W\le t<T$. The integer words in $V_t$ are polynomial multiples of a primitive nonzero polynomial of degree at most $b$ vanishing at $x$. For any given mask take the signed difference $U$ of its two words, with zeros on all other sites through width $t$, and put $J_0=\Pr(\Pi U=0)$ for the orthogonal projection $\Pi$ off $V_t$. A modular return has $\Pi U\in\Gamma_t$. The tilted atom estimate bounds each $\Pr(\Pi U=z)$ by $J_0 e^{-\lVert z\rVert^2/2}$. This estimate allows each site to be fully present or absent. Its quadratic bound holds since the sum of squared inner products with the projected basis vectors on the mask is at most the squared norm of the test vector. Summing over $\Gamma_t$ using the weakly stable Gaussian estimate gives

```math
       J_x(M)\le J_0(1-e^{-e^{2w}/(4\pi e)})^{-k_t}.
```

Here $e^{2w}=12\pi e\ln f$, so the multiplier is $(1-f^{-3})^{-k_t}$ and its logarithm is $O((Q/w)f^{-3})=o(n/f)$. This bound compares each projected atom to the zero atom of the **same mask**. [Projected atom inequality for independent masked differences](../../solved-conjectures/research/lehmer-mahler-measure/when-a-modular-binary-collision-is-already-an-algebraic-collision.md#bounding-each-projected-atom-relative-to-the-zero-atom)

If no nonzero signed word of width $t$ lies in $V_t$, then $J_0=2^{-|M|}$. Otherwise the primitive polynomial divides a signed word. Any irreducible factor marked at $x$ is a monic unit polynomial up to sign, by trimming the word and omitting monomial factors. It is nontorsion because its degree is at most $b<n$, whereas a marked cyclotomic factor has degree at least $\varphi(\mathop{\mathrm{ord}}_p x)>n$. Write $H$ for its log Mahler measure. Every word with zero projection vanishes at a complex root of this factor. The native maximal-atom bound on an arbitrary mask is $e^{-I(H)|M|}$, where $I$ increases and $I(H)/H\to1$ at zero. At each vacant site the contracting companion acts without a digit. Its Gaussian density costs at most $e^H$, while an occupied site costs at most $e^{H-I(H)}$. The determinant factor over the full window cancels the $e^H$ factors at all sites. The resulting native bound also bounds the collision probability, hence $J_0$. Uniformly in the first formulation $I(H)\ge(A-o(1))/f$ by the definition of $\mathcal D$, eventual monotonicity of $F$ and the bounded-degree gap. In the second use $H\ge L(n)$. Thus (3) holds in this case. [Native atom bound with arbitrary vacant positions](../../solved-conjectures/research/lehmer-mahler-measure/independent-alphabets-in-consecutive-binary-blocks.md#a-uniform-factor-in-every-block-at-high-degree)

## When the filtration contains the whole lattice

Suppose $k_T=0$. The scaled dual $`e^w L_T^*`$ is weakly stable and (2) gives $T=O(nf)$. Take a power of two $D=2^k$ comparable to $C e^w\ln f$ with an adequately large absolute $C$. Use independent integer discrete Gaussians of width $\sigma=e^w\sqrt{4e\ln f}$ centered at $(D-1)/2$. Poisson summation and the weakly stable Gaussian bound give maximum modular atom $p^{-1}\exp(o(Q))$. Truncating each coordinate to $0,\ldots,D-1$ keeps probability $\exp(-o(Q))$: with this choice of $C$ the individual failure probabilities are $O(f^{-2})$. Thus the truncated modular endpoint has Shannon entropy at least $Q-o(Q)$. [Truncated Gaussian digits and their binary planes](truncated-gaussian-digits-and-fair-subset-sums-in-a-prime-cycle.md)

The truncated digits are still independent across the $T$ positions. Reflection about $(D-1)/2$ preserves each digit law and complements all its bits, so each individual bit plane consists of independent fair bits. The endpoint is the sum of the weighted plane endpoints. Joint entropy is at most the sum of marginal entropies, and each plane endpoint has entropy $h_T$ by dilation in the odd prime field. Therefore

```math
               h_T\ge (1-o(1))Q/k
                   =(1-o(1))\frac{2aQ}{3\ln\ln f},
        \qquad k=\frac{w+\ln\ln f}{a}+O(1).
```

For a mask of span at most $W$, negative log collision probability is at least $|M|h_T/[2(T+W-1)]$. To see this, intersect with $[0,T)$ each translate $s+M$ for $1-W\le s<T$. They cover every site exactly $|M|$ times. Shannon entropy of independent site sums is increasing and submodular, since the information gain of an extra bit decreases under independent convolution. Summing its marginal gains over the cover gives $H(M)\ge |M|h_T/(T+W-1)$. The fair binary information-content inequality gives $H(M)\le2[-\ln J_x(M)]$. Hence

```math
           -\ln J_x(M)\ge (1-o(1))\frac{aQ|M|}{6W\ln\ln f}.
```

Since $Q/n\to a$, (2) implies (3). This argument covers a mask consisting of several rows at arbitrary separations in the full physical interval. [Translate cover and fair collision entropy](../2026-12-09/fair-collision-growth-on-every-mask-in-the-multiplicative-order-band.md) · [Information-content inequality at parameter minus one](../2026-12-09/concentration-and-decoding-for-two-geometrically-shifted-binary-words.md#concentration-on-a-binary-fiber)

## Deleting a label in the largest changed row

Choose $\delta_n\ge0$ tending to zero so that (3) holds uniformly with coefficient $A-\delta_n$. Take $v_n\to0$ with $v_n n/f\to\infty$, for instance $v_n=\sqrt{f/n}$. In row $j$ independently sample $2K_j$ labeled fair binary words of length $jn$, with replacement, where

```math
        R_j=c_r(A-\delta_n-v_n)jn/f,\qquad K_j=\lfloor e^{R_j}\rfloor .
```

All rows use independent samples. A collision witness specifies a nonempty set $I$ of changed rows and an ordered pair of different labels in each changed row. Its event is equality of the two sums on these rows. This description counts every possible conflict regardless of the choices of common labels in other rows, since those contributions cancel. Each such event has probability $J_x(M)$ for the union $M$ of the rows in $I$, including the possibility that two sampled words happen to be identical.

Charge a witness to $m=\max I$, and put $S=\sum_{j\in I}j$. Then $S\le m(m+1)/2\le m(r+1)/2$. Consequently

```math
       c_r(2S-m)\le c_r\left(2-\frac{2}{r+1}\right)S=S .
```

Equality holds for $`I=\{1,\ldots,r\}`$, which gives the coefficient $c_r$ for this first-moment estimate with proportional row rates. In particular $2\sum_{j\in I}R_j-R_m\le(A-\delta_n-v_n)Sn/f$.

Let $Z_m$ count the realized witnesses charged to row $m$. For each $I$ there are at most $4^{|I|}\exp(2\sum_{j\in I} R_j)$ possible witnesses. By (3) each has probability at most $\exp[-(A-\delta_n)Sn/f]$. For large $n$ we have $K_m\ge e^{R_m}/2$ uniformly. Applying the preceding inequality after dividing by $K_m$ gives

```math
       \mathbb E\sum_{m=1}^r\frac{Z_m}{K_m}
       \le 2\left[\prod_{j=1}^r(1+4e^{-v_n jn/f})-1\right]=o(1).
```

The log of the product is at most $4e^{-v_n n/f}/(1-e^{-v_n n/f})$, also when $r$ grows. By Markov's inequality the sum of the nonnegative normalized counts is less than one with probability tending to one. On this event delete one of the two labels in row $m$ for each realized witness charged there. The set of labels deleted in row $m$ has size at most $Z_m<K_m$, so we can retain $K_m$ of its original $2K_m$ labels. Any conflict between retained tuples would have furnished a witness whose two labels in its largest changed row both survived, contradicting the deletions. This proves simultaneous injectivity and (1). Generating candidate words, deleting conflicting labels and verifying the resulting alphabets need only the prime field. [Largest-changed-row deletion for native ordinary blocks](../../solved-conjectures/research/lehmer-mahler-measure/independent-alphabets-in-consecutive-binary-blocks.md#a-uniform-factor-in-every-block-at-high-degree)

The half-rate bound also has a version that retains every sampled label. In each row sample $\lfloor\exp[(A-\delta_n-v_n)jn/(2f)]\rfloor$ labels. The same witness union bound before any deletion is at most $\prod_{j\le r}(1+e^{-v_n jn/f})-1=o(1)$. This gives rate $A/2-o(1)$ with high probability for the original sampled lists themselves.

For comparison, let $C_r(p,x)$ be the maximum over injective row alphabets of $\min_{j\le r}\ln |B_j|/(jn)$. For a fixed $r\ge1$,

```math
 c_r\mathcal D\ \le\ \liminf_{p\to\infty}F(n)\min_{\mathop{\mathrm{ord}}_p x>2n^2} C_r(p,x)
 \ \le\mathcal D .
```

For a varying schedule $r^2=o(F(n)/\ln\ln F(n))$, (1) gives the same lower bound with $c_r$ replaced by $\liminf_{p\to\infty}c_r$, which is always at least $1/2$. For the upper bound the first alphabet is contained in the ordinary width-$`n`$ support, whose minimum has lower asymptotic coefficient $\mathcal D$. If $\mathcal D=+\infty$, the middle expression is infinite by (1) for every fixed $A$. A native packing argument with a restriction to one Voronoi cell per row gives the exact coefficient $\mathcal D$ for each fixed $r$ and for every schedule $r=o(\ln F(n)/\ln\ln F(n))$. For $f=1/L(n)\to\infty$, the same argument gives exact normalized coefficient one for $r=o(\ln f/\ln\ln f)$. The collision argument above also applies on longer schedules satisfying (2). [Sharp common rate for the prescribed rows](the-sharp-common-rate-of-prescribed-binary-rows-at-every-prime.md) · [Sharp scalar lower asymptotic coefficient](the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#choosing-reductions-at-the-degree-scale)
