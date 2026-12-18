# The cusp profile of the original first-drop product

For a monic minimal polynomial $P$ of a nontorsion algebraic unit, let $P^{[j]}$ have the $`j`$th powers of its roots with multiplicity. Write $`G_j=\min_P2^{\deg P}\|P^{[j]}\|_1`$, using the sum of absolute coefficients. The degree-ten benchmark has Mahler measure $\tau$. On the original linear sequence of widths put

```math
 S=\{m\ge1:G_{4096m}/1024\text{ is odd}\},\qquad S_0=\{m\ge1:31\nmid m\},
 \qquad U(q)=q^{-30}\prod_{m\in S}(1-q^m)^{24}.
```

The quotient defining $S$ is integral. The benchmark product $U_0$ uses $S_0$ and equals $\Delta(z)/\Delta(31z)$ for $q=e^{2\pi iz}$. One always has $S\subseteq S_0$. If a unit of smaller measure exists, there is a first missing index $M=\min(S_0\setminus S)$ and $S$ is finite. Otherwise $U=U_0$. [Arithmetic comparison and level-31 identity](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md)

**Theorem.** Suppose $M$ exists. Let $d$ be the degree of any polynomial attaining $G_{4096M}$. Put

```math
 L_d=\log(2d),\qquad
 \epsilon=\left(\frac{L_d}{d}\right)^{1/3}+\left(\frac{L_d^2}{M}\right)^{1/3}.
```

Uniformly at every real $t>0$, with $u=Mt$, the actual product satisfies

```math
 \left|\frac{t}{24}\log\frac{U(e^{-t})}{U_0(e^{-t})}
     -\frac{30}{31}\mathop{\mathrm{Li}}_2(e^{-u})\right|
 \ll (\epsilon+M^{-1})\,u\log\frac{1}{1-e^{-u}}.                     \tag{1}
```

The implied constant is absolute. Only $O(M\epsilon)$ eligible indices survive at or beyond $M$. A late possible first omission forces $d$ to grow, so the error tends uniformly to zero as a function of $u$. The proof uses the conjugates of the winner at the first omission. Knowledge of just the prefix and the cutoff $17M/6$ allows a positive proportion of the intervening indices to survive.

## Mean square of powers of the conjugates on an arbitrary interval

Write $H=\log M(P)$ for a candidate of degree $d\ge2$ with $H\le\log 2$. For each conjugate $\alpha_i$, put $w_i=\min(|\alpha_i|,|\alpha_i|^{-1})\alpha_i/|\alpha_i|$ and $s_j=d^{-1}\sum_i w_i^j$ for $j>0$, with $s_0=1$ and $s_{-j}=\overline{s_j}$. For any positive integer $Q$ and any interval $I$ of $W\ge1$ consecutive positive integers,

```math
 \frac1W\sum_{m\in I}|s_{Qm}|^2\ll\frac1W+\frac{Q L_d}{d}.            \tag{2}
```

We use the discriminant estimate $\sum_{j\ge1}e^{-j/d}|s_j|^2/j\ll L_d/d$. It follows by smoothing the logarithm of the nonzero integral discriminant on the closed unit disk. In particular $\sum_{h=1}^{2B}|s_{Qh}|^2\ll BQ L_d/d$ whenever $2BQ\le d$. [Discriminant estimate and circle smoothing](../2026-12-16/the-fifth-hecke-digit-in-the-transition-of-the-actual-square-width-scores.md#a-uniform-finite-estimate-on-square-windows)

To move the bound to any interval, average the Poisson probability measures on the circle based at the $w_i$, using a point mass when $|w_i|=1$. The resulting measure has positive-index moments $s_j$. For independent samples $Z,Z'$ from this measure, $(Z\overline{Z'})^Q$ has moments $a_h=|s_{Qh}|^2$, nonnegative for all integer $h$. The Fejér kernel with coefficients $c_h=(1-|h|/(2B))_+$ is nonnegative. For every integer $j$ this gives

```math
 0\le\sum_h c_h a_{j+h}\le\sum_h c_h a_h .
```

Indeed the shifted sum is the integral of the kernel times the character of index $j$, whose modulus is one. On a block of at most $B$ sites starting at $j$, the shifted weights are at least $1/2$. Such a block costs $O(1+BQ L_d/d)$ if $2BQ\le d$. If $Q>d/4$, (2) follows from $|s_j|\le1$. Otherwise partition $I$ into blocks of size $B=\min(W,\lfloor d/(2Q)\rfloor)$ with a possible shorter final block. There are at most $2W/B$ blocks and $1/B\ll1/W+Q/d$, proving (2).

For a fixed integer stride $A\ge1$ define $`E_k=\log\|P^{[k]}\|_1-kH\ge0`$. The same circle smoothing and the coefficient Cauchy–Schwarz inequality give, for $0<r<1$,

```math
 \frac{E_{Am}}d\le\frac{\log(d+1)}{2d}+\log\frac{2}{1+r}
                    +\sum_{k\ge1}\frac{r^k}{k}|s_{Akm}|.
```

Apply the triangle inequality for the root mean square on $I$ and use (2) with $Q=Ak$. Set $1-r=(L_d/d)^{1/3}$. Since $\sum r^k/k=-\log(1-r)$ and $\sum r^k/\sqrt k\ll(1-r)^{-1/2}$, we get

```math
 \left(\frac1W\sum_{m\in I}(E_{Am}/d)^2\right)^{1/2}
 \ll_A (L_d/d)^{1/3}+L_d/\sqrt W .                                   \tag{3}
```

Both strides used below, $4096$ and $1$, are fixed.

## The surviving indices past the first omission

Choose a winner $P$ at $4096M$ and put $g=\log\tau-H$. The arithmetic comparison gives $d\ge56$, $4096Mg>(d-20)\log2$, and every survivor lies below $17M/6$. These follow by bounding any degree-$`e`$ score between $2^e e^{jH}$ and $4^e e^{jH}$ and using the known low-degree comparison. Since $0<g<\log\tau$, we have $M\gg d$. At a survivor $m=M+j$, the score of $P$ is at least the benchmark score at that width. Therefore

```math
 E_{4096m}/d\ \ge\ \left[(1-20/d)j/M-10/d\right]\log 2 .
```

First discard the $O(1+M\epsilon)$ indices with $0\le j<\epsilon M$. For each subsequent band $zM\le j<2zM$, with $z=2^k\epsilon\le2$ and $k\ge0$, a survivor has $E_{4096m}/d\gg z$ when $d$ is sufficiently large. Use (3) on the full band, including sites outside $S$. Squaring (3) and dividing by $z^2$ bounds the count in that band divided by $M$ by

```math
 O\!\left(\frac{(L_d/d)^{2/3}}{z}+\frac{L_d^2}{Mz^2}\right).
```

The two geometric sums are $O(\epsilon)$ by the definition of $\epsilon$. The cutoff handles bounded $d$ or $\epsilon\ge1$. This proves the bound on the number of survivors.

Bounded $d$ also bounds $M$. There are only finitely many monic integer unit polynomials of bounded degree with $M(P)<\tau$, by the coefficient bounds. For $M\ge4$ one of $M-1,M-2$ is eligible and survives. At this earlier index $m\ge M/2$, comparison with $P$ gives $4096m g\le(2d-10)\log2$. In bounded degree the positive $g$ comes from a finite set. Thus $\epsilon$ tends to zero for a late possible omission. These are uniform bounds conditional on the existence of the single $M$ for this fixed benchmark. [Degree and cutoff at an omitted width](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

## The product and its Fricke derivative

Put $K(v)=-\log(1-e^{-v})$. The quantity $(t/24)\log(U/U_0)$ in (1) equals $t\sum_{m\in S_0\setminus S}K(mt)$. For $c=1,31$, monotone sum and integral comparison on the mesh $ct$ gives

```math
 t\sum_{j\ge1\,:\,cj\ge M}K(cjt)=c^{-1}\int_u^\infty K(v)\,dv+O(tK(u)),
 \qquad \int_u^\infty K(v)\,dv=\mathop{\mathrm{Li}}_2(e^{-u}).
```

The integral follows by expanding $K$ in exponentials. Subtract the multiples of 31 and remove the survivors past $M$, at cost $O(tM\epsilon K(u))$. This proves (1). Its error is uniform since $uK(u)$ is bounded on $(0,\infty)$.

For an integer $b\ge2$, put $t_b=2\pi/\sqrt{31b}$ and define

```math
 D_b(S)=\sum_{m\in S}m\left(\frac1{e^{mt_b}-1}
                  -\frac b{e^{bmt_b}-1}\right),\qquad \beta_b=5(b-1)/4 .
```

Eta inversion at the Fricke fixed point gives $D_b(S_0)=\beta_b$. For the full eligible prefix $m<M$, the normalized derivative equals $F(Mt_b)+O(b^{-1/2})$, where

```math
 F(u)=\frac6{\pi^2}\int_0^u\frac{v}{e^v-1}\,dv
     =\frac6{\pi^2}\mathop{\mathrm{Li}}_2(1-e^{-u}).
```

Let $`u_*`$ be the unique solution of $`F(u_*)=1/2`$, and let $`b_*`$ be the first dilation with $D_b(S)<\beta_b/2$. The prefix bounds give $`b_*\asymp M^2`$. At $`b_*`$ and $`b_*-1`$, when $M$ is large, each extra survivor changes the normalized derivative by at most $1/(t_b\beta_b)=O(1/M)$. At these two consecutive dilations the actual derivative brackets half the benchmark. Since $`F'(u_*)>0`$, the prefix estimate and the survivor bound imply

```math
 b_*=\frac{4\pi^2 M^2}{31u_*^2}\bigl(1+O(\epsilon+M^{-1})\bigr).
```

This gives one leading constant for the actual arithmetic scores. The previous support estimate allowed a factor $(17/6)^2$ between the leading bounds. [Fricke identity, Riemann-sum error, and support bounds](fricke-fixed-points-at-the-scale-of-the-first-missing-score.md#the-limiting-profile-of-a-full-prefix) · [Dedekind eta transformation](https://dlmf.nist.gov/23.18.E5)

## The version for a positive uniform gap

Fix $0<s\le\log2$ and use $`S_s=\{m\text{ odd}:G_m\ge e^{sm}\}`$. Write $h=\inf_P\log M(P)$. If $s\le h$, every odd index survives and $q^{-1}\prod_{m\in S_s}(1-q^m)^{24}=\Delta(z)/\Delta(2z)$. If $s>h$, a first omitted odd index $M$ exists since a fixed polynomial with $H<s$ eventually beats the threshold. For any winner $P$ at that omission, $M(s-H)>d\log2$, hence $M>d$. At a surviving $m=M+j$ its score forces $E_m/d>(j/M)\log2$. Since $E_m\le d\log2$, every survivor is below $2M$. Estimate (3) now applies with $A=1$. The same band argument gives $O(M\epsilon)$ survivors at or beyond $M$, with absolute constants uniform in $s$. Formula (1) holds for this product and its level-two benchmark with $30/31$ replaced by $1/2$. The same half-height formula holds with $31$ replaced by $2$, using $t_b=2\pi/\sqrt{2b}$ and $\beta_b=(b-1)/24$.

If $h=0$, then as $s\downarrow0$ the first omissions have $d\to\infty$. Their winners have $0<H<s$, which bounded degree and the finite coefficient box preclude. Thus under a vanishing gap the level-two products must exhibit the stated profile with error tending to zero. An independent estimate forcing persistence for one fixed $s>0$ would prove a positive gap. For example it suffices that $D_b(S_s)/\sqrt b$ be unbounded, since the full derivative is $(b-1)/24$ and every finite set gives $O_{S_s}(\sqrt b)$. Establishing that estimate for the unrestricted scores remains open.

The positive-gap test can also be stated directly for the product $U_s(q)=q^{-1}\prod_{m\in S_s}(1-q^m)^{24}$. If $s\le h$, the level-two eta quotient gives $-t\log U_s(e^{-t})\to 2\pi^2$, by eta inversion or by integrating $24K$ with density $1/2$. If $s>h$, its finite product gives $-\log U_s(e^{-t})=24|S_s|\log(1/t)+O_s(1)$. Thus even an unbounded limsup of $-\log U_s(e^{-t})/\log(1/t)$ for one fixed positive $s$ would suffice. The constants in the finite-product expansion may grow as $s$ varies.
