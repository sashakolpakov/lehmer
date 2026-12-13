# The sharp common rate of prescribed binary rows at every prime

Let $p$ run over odd primes, $n=\lceil\log_2p\rceil$, and $Q=\ln p$. At a multiplier $x\in\mathbb F_p^\times$ of order greater than $2n^2$, place rows of $n,2n,\ldots,rn$ ordinary binary positions consecutively from exponent zero. Their total width is $W=nr(r+1)/2$. Each row alphabet $B_j$ is a set of ordinary words of length $jn$. Call the alphabets jointly decodable if all tuples of these words give different residues when concatenated and evaluated at $x$. Put

```math
 C_r(p,x)=\max_{B_1,\ldots,B_r\ {\rm jointly\ decodable}}
                \min_{1\le j\le r}\frac{\ln |B_j|}{jn}.
```

Write $F(v)=(\ln v/\ln\ln v)^3$ for large $v$. Over nontorsion algebraic units $\alpha$ of degree $d$, let $\mathcal D=\liminf_{d\to\infty} F(d)\ln M(\alpha)$ and $L(n)=\min_{d\le n}\ln M(\alpha)$. Consider either of the following parameters.

- Take $f=F(n)$ and fix any $0<A<\mathcal D$. The estimate $\mathcal D\ge9/4$ permits every $0<A<9/4$ unconditionally.
- If $L(n)\to0$, take $f=1/L(n)$ and $A=1$. This includes arbitrarily slow decrease of the degree minimum.

For either choice and every positive integer schedule $r=r(p)=o(\ln f/\ln\ln f)$, every sufficiently large prime and every eligible mark admit jointly decodable alphabets with

```math
                  \ln |B_j|\ge (A-o(1))jn/f\qquad(1\le j\le r).       \tag{1}
```

The error is uniform over the marks and rows of each schedule. The exact limiting worst common rate is

```math
 \liminf_{p\to\infty} f\min_{\mathop{\mathrm{ord}}_p x>2n^2} C_{r(p)}(p,x)
 =
 \begin{cases}
 \mathcal D & f=F(n),
 \\ 1 & f=1/L(n),\quad L(n)\to0.
 \end{cases}                                                        \tag{2}
```

The first equality includes $\mathcal D=+\infty$. The result applies to every fixed number of rows. A separate collision argument retains at least half the leading coefficient over longer growing schedules. [Longer schedules and largest-changed-row deletion](independent-ordinary-rows-at-every-prime-from-collisions-on-their-unions.md) · [Louboutin's lower bound](../../solved-conjectures/research/lehmer-mahler-measure/effective-degree-and-the-number-of-small-supports-for-growing-digit-alphabets.md#the-effective-degree-in-the-lower-bound)

## Collision bounds for the unions of rows

In both normalizations $f\to\infty$, $f=O(F(n))$ by Dobrowolski, and $n/f\to\infty$. Set

```math
 w=\ln r+\tfrac12\ln(512\pi e\ln f),\qquad b=\lfloor Q/w\rfloor,
 \qquad T=W+b+2 .
```

Here $w=O(\ln\ln f)$, $w\to\infty$, $T\sim W$ and $T=O(nf)$. In the evaluation lattice $L_t\subseteq\mathbb Z^t$ of words vanishing at $x$, take the stable filtration at slope cutoff $w$. Its low space $V_t$ has codimension $k_t\le b$ and its orthogonal quotient $\Gamma_t$ has each positive-rank $i$ subdeterminant greater than $e^{wi}$. Padding and shifting the low spaces show $k_t$ is nonincreasing for $t\ge W$. These properties give two cases. [Filtration and comparison at a pair of equal codimensions](independent-ordinary-rows-at-every-prime-from-collisions-on-their-unions.md#collision-probabilities-on-every-union-of-rows)

If $k_T=0$, the dual lattice $`e^w L_T^*`$ is weakly stable. The truncated Gaussian digit estimate gives the Shannon entropy $h_T$ of the fair width-$`T`$ word at least $(Q-o(Q))/j_0$ with $j_0=O(w+\ln\ln f)=O(\ln\ln f)$. For every mask $U\subseteq[0,W)$ the translate-cover and fair collision inequalities give

```math
 -\ln J_x(U)\ge\frac{|U|h_T}{2(T+W-1)}
              \gg \frac{|U|}{r^2\ln\ln f},
```

where $J_x(U)$ counts equality of two independent fair words on $U$ as a probability. Since $r^2\ln\ln f=o(f)$, this exceeds $2A|U|/f$ for all nonempty masks eventually. [Truncated Gaussian digit estimate](truncated-gaussian-digits-and-fair-subset-sums-in-a-prime-cycle.md) · [Translate-cover proof](independent-ordinary-rows-at-every-prime-from-collisions-on-their-unions.md#when-the-filtration-contains-the-whole-lattice)

Otherwise $k_t=k_{t+1}>0$ at some $W\le t<T$. Write $V=V_t$, $k=k_t$, $\Pi$ for orthogonal projection off $V$, and $\Gamma=\Pi L_t$. All integer words in $V$ are multiples of a primitive polynomial $P$ of degree at most $b$ vanishing at $x$. For the signed difference $E$ of two fair words on $U$, pad with zeros through width $t$. The projected atom bound gives

```math
 J_x(U)\le\Pr(\Pi E=0)
       \left(1-\exp[-e^{2w}/(4\pi e)]\right)^{-k}
       =\Pr(\Pi E=0)\exp(o(n/f)).
```

The error is uniform in the masks since $k\le Q/w$. If $V$ contains no nonzero signed word, the displayed zero-atom probability is $2^{-|U|}$. Otherwise fix an irreducible factor of $P$ with root $x$ modulo $p$. It divides a signed word, so after discarding any initial monomial it is a unit polynomial up to sign. Its degree $d\le b<n$ and $`\varphi(\mathop{\mathrm{ord}}_p x)>n`$ exclude cyclotomic factors. Let $\alpha$ be a complex root and $H=\ln M(\alpha)$. Zero projection implies equality of the two native endpoints at $\alpha$. For this marked unit the arbitrary-mask native maximum-atom estimate is $e^{-|U| I(H)}$, where $I$ is increasing, positive on $H>0$, and $I(H)/H\to1$ at zero. This also bounds its collision probability. Uniformly over all such factors $H\ge(A-o(1))/f$, by the two degree bounds in the statement and the bounded-degree gap. [Projected atom estimate](../../solved-conjectures/research/lehmer-mahler-measure/when-a-modular-binary-collision-is-already-an-algebraic-collision.md#bounding-each-projected-atom-relative-to-the-zero-atom) · [Native estimate on arbitrary masks](../../solved-conjectures/research/lehmer-mahler-measure/independent-alphabets-in-consecutive-binary-blocks.md#a-uniform-factor-in-every-block-at-high-degree)

There is a second bound for high degree. Split the $W$ positions into $m=\lceil W/d\rceil$ intervals of length at most $d$. On the character torus of $\mathbb Z[\alpha]$ the powers from any one such interval have independent Haar phases, by linear independence over $\mathbb Q$. Hölder with exponent $m$ on the intervals gives native collision probability at most $b_m^{|U|/m}$, where $b_m=4^{-m}\binom{2m}{m}$. The quantity $-\ln b_m/m$ decreases in $m$ by monotonicity of integral norms, and $-\ln b_m=\frac12\ln(\pi m)+O(1/m)$. If

```math
                         d\ge C_A W/(f\ln f),\qquad C_A=8A+4,
```

then $m\le1+f\ln f/C_A$ and the per-site exponent is at least $(C_A/2-o(1))/f$. [Finite-basis collision estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-finite-horizon-for-independent-binary-blocks-in-a-repeating-basis.md#a-collision-estimate-with-a-finite-number-of-independent-bases)

In particular if $I(H)\ge2A/f$ or the high-degree condition holds, every nonempty union $U$ of rows has $-\ln J_x(U)\ge(2A-o(1))|U|/f$, since $|U|\ge n$. The same estimate holds in the zero-codimension and signed-word-free cases above. It proves (1) in each of these cases. Indeed, if the uniform coefficient loss is $u_n\to0$, choose $v_n=u_n+\sqrt{f/n}$, taking $u_n\ge0$. Independently sample $\lfloor e^{(A-v_n)jn/f}\rfloor$ labeled words in each row. A collision needs only two distinct labels in each of a nonempty set of changed rows. Summing their probabilities over these choices costs at most $\prod_{j\ge1}(1+e^{-(2v_n-u_n)jn/f})-1=o(1)$, including repeated words. Some sample therefore works simultaneously.

## Keeping the selected native words distinct modulo the prime

It remains to consider a marked factor with $I(H)<2A/f$ and $d<C_A W/(f\ln f)$. Then $H\asymp_A1/f$ and $nH\to\infty$. Put $D=d/(nH)$ and $\ell=\ln(1/H)$. The row schedule gives

```math
     D=O_A(r^2/\ln f)=o\big(\ell/(\ln\ell)^2\big).                    \tag{3}
```

We will use the native row packing at this degree. To impose the modular constraint first, start in each row with the native available words in that construction. These words obey two Euclidean norm bounds, one after normalizing the expanding embeddings by their covariance and one for the centered word in all embeddings. Together they have fair probability at least $1/2$ in each row, by the two second-moment bounds. [Native availability and separation in later rows](independent-choices-at-the-original-prime-cycle-width.md#keeping-the-influence-of-earlier-choices-small)

Let $X=\Pi(B-\mathbb E B)$ for the padded binary vector $B$ of one row sampled from the ordinary fair law. In the span of $\Gamma$ round $X$ to a nearest point of $\Gamma/(4r)$, resolving ties in any fixed way. If the label is $v$ then $`\langle X,v\rangle\ge\|v\|^2/2`$ by comparison with zero. For any $s\ge0$ the fair bits give $`\mathbb E e^{s\langle X,v\rangle}\le e^{s^2\|v\|^2/8}`$ by the bound on the hyperbolic cosine, since the sum of squared coordinates of $v$ on the mask is at most $`\|v\|^2`$. Taking $s=2$ and conditioning on native availability gives label probabilities $`q_v\le2e^{-\|v\|^2/2}`$. The full-rank lattice $e^{-w}\Gamma$ in its span is weakly stable. The Gaussian mass bound yields

```math
 \sum_v\sqrt{q_v}\le\sqrt2\sum_{v\in\Gamma/(4r)}e^{-\|v\|^2/4}
 \le\sqrt2\left(1-\exp[-e^{2w}/(128\pi e r^2)]\right)^{-k}
 =\sqrt2(1-f^{-4})^{-k}.
```

Here the Gaussian parameter squared on $e^{-w}\Gamma$ is $64\pi r^2e^{-2w}$. Since $1=\sum_v q_v\le\sqrt{\max_v q_v}\sum_v\sqrt{q_v}$, a single cell contains native available words of *unconditional* fair mass at least $\frac14(1-f^{-4})^{2k}$. In every row retain only these words, with the cell chosen separately for each row. The log mass loss per row is at most $\zeta=\ln4-2k\ln(1-f^{-4})=o(n/f)$. [Letwin, Reis and Rothvoss, equation (4.6)](https://arxiv.org/pdf/2610.29238#page=19)

Write $K$ for the closed Voronoi cell at zero of $\Gamma$. Every chosen row lies after centering and projection in a translate of $K/(4r)$. Differences in that row lie in $K/(2r)$ since $K$ is convex and centrally symmetric. The projected difference of any two concatenations belongs to $K/2$, which contains no nonzero point of $\Gamma$. Thus a modular collision, whose projection belongs to $\Gamma$, forces zero projection and hence a native collision at $\alpha$. This deterministic implication holds for every tuple of the retained words.

## Packing after the cell restriction

We give the estimates showing that the log mass loss $\zeta=o(nH)$ leaves the native rate in every row intact. Fix $0<\kappa<1/4$ and let $J$ be the largest nonnegative integer with $nJ(J+1)/2\le\kappa d\ell/H$. Split the positions through row $\min(J,r)$ into intervals of length at most $d$. Their number is at most $1+\kappa\ell/H$. The finite-basis bound above therefore gives a per-site collision exponent at least $(2+c_\kappa)H$ for some $c_\kappa>0$ for all large $n$. In each of these rows sample $\lceil e^{jnH}\rceil$ labels independently from the fair law conditioned on the retained set. For a prescribed pair of different labels in each changed row the conditioning increases the probability bound by at most $e^{2\zeta}$ per changed row. Summing over label pairs and sets of rows gives an upper bound $\prod_{j\ge1}(1+4e^{2\zeta-c_\kappa jnH})-1=o(1)$ for any conflict. Fix a successful choice. This step is empty when $J=0$. [Early rows and the finite-basis argument](independent-choices-at-the-original-prime-cycle-width.md#filling-the-first-rows-at-the-full-rate)

For the remaining rows let $d_+$ be the real dimension of the expanding embeddings, with complex conjugates counted separately. The native Gaussian small-ball estimate and the greedy separation in row $j$ give

```math
       \ln |B_j|\ge jn I(H)-\tfrac{d_+}2\ln(16e\max(1,j-1))-\zeta.
```

Indeed the earlier prefix stays within radius $2\sqrt{d_+(j-1)}$ after normalization, for every tuple of native available words. A discarded ellipsoid in the new row has fair probability at most $e^{-jn I(H)}(16e(j-1))^{d_+/2}$ when $j\ge2$. The row starts with fair mass at least $e^{-\zeta}$. At $j=1$ remove identical native endpoints, each of mass at most $e^{-n I(H)}$. Separation at the highest changed row gives native injectivity of all tuples, including those with the initial sampled rows. [Gaussian small-ball estimate and the prefix radius](independent-choices-at-the-original-prime-cycle-width.md#keeping-the-influence-of-earlier-choices-small)

For $j>J$, monotonicity of $\ln(2+j)/j$ and $1+J\asymp1+\sqrt{D\ell}$ bound the relative dimension loss by a constant times

```math
                  D\frac{\ln(2+\sqrt{D\ell})}{1+\sqrt{D\ell}}.
```

If $D\ell<1$ this is $O(1/\ell)$. Otherwise it is $O(\sqrt{D/\ell}\ln(2+\sqrt{D\ell}))=o(1)$ by (3). Also $I(H)=(1+o(1))H$. All rows thus have rate at least $(1-o(1))H$, giving (1) by the marked degree bound and the cell restriction. The argument works even when $L(n)\ln n$ grows.

## The upper bound along reducing primes

Joint decodability implies $|B_1|\le Y_n(x)$, the ordinary width-$`n`$ support size, for every choice of the other rows. If $\mathcal D<\infty$, the known scalar upper bound gives a sequence of eligible reductions at which $F(n)\ln Y_n(x)/n\to\mathcal D$. This proves the upper bound in (2) for every schedule on that same sequence. If $\mathcal D=+\infty$, the lower bound (1) for every fixed $A$ proves the stated infinite limit inferior. [Degree-scale reductions and the scalar upper bound](the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#choosing-reductions-at-the-degree-scale)

When $L(n)\to0$, the degree-minimum calibration supplies a sequence of eligible marked primes where $\ln Y_n(x)/(nL(n))\to1$. In that construction a unit of degree $d\le D_0$ and height $L(D_0)=(1+o(1))L(n)$ reduces at the chosen bit widths, and its degree error $d\ln(2+4n)=o(nL(n))$. Applying the first-row inequality on those primes gives the upper bound $1$ for the limit inferior. The matching lower bound holds at every sufficiently large prime by (1). [Calibrated reductions for a degree minimum decreasing at any speed](when-one-extra-bit-determines-the-later-prime-cycle-growth.md#if-the-mahler-minimum-tends-to-zero-at-any-speed)
