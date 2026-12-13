# How often an ordinary collision splits at an intermediate prefix

Let $\rho_j$ be the probability that two independent fair binary words agree on evaluation at a nonzero multiplier $x$ on the first $j$ powers. Write $E_j=-\ln\rho_j$, $\rho_0=1$, and
```math
        c_{i,n}=\frac{\rho_i\rho_{n-i}}{\rho_n},
        \qquad D_{i,n}=-\ln c_{i,n}.
```
Given a collision of length $n$, $c_{i,n}$ is exactly the probability that both contiguous blocks already agree separately after cutting at $i$. Independence of the blocks before conditioning and the invertibility of $x$ give this formula.

For $x\in\mathbb F_p^\times$, $n=\lfloor\log_2p\rfloor$ and $`\mathop{\mathrm{ord}}_p(x)\ge2n`$, there is an absolute $C$ such that
```math
             \sum_{i=1}^{n-1} c_{i,n}\le C(E_n+1).                   \tag{1}
```
Thus at all but $\epsilon n$ cuts the logarithmic loss $D_{i,n}$ is at least $\ln(1/(E_n/n+1/n))+\ln\epsilon-O(1)$. The statement includes balanced cuts by restricting the sum to any fixed central fraction of the word. Small ordinary support implies small $E_n$ by Cauchy–Schwarz. In particular, weak support growth forces most actual contiguous cuts to have a vanishing probability of agreement on both sides of the cut.

At some high-order marks this probability is exponentially small at every balanced cut simultaneously. The construction below gives its full limiting logarithmic profile from one short ordinary word. It can be realized at arbitrarily small ordinary support exponents if Lehmer's conjecture fails.

## Counting the visits of a conditioned difference walk

Read a word in ascending powers and let $f_j$ be the probability of the first positive zero prefix occurring at time $j$. After a zero prefix, the suffix starts afresh since multiplication by the power at the cut is invertible. Hence zero times form a renewal process and $\rho_j$ is its renewal sequence.

Uniformly for $j\le2n$, distinctness of the powers gives $\rho_j\le1/p+C_0(1+j)^{-3/2}$. The last visit up to $2n$ gives $1=\sum_{j=0}^{2n}\rho_j(1-F_{2n-j})$ where $F_l=\sum_{t\le l}f_t$. The part $j>n$ is $O(n^{-1/2}+n/p)$ and the remaining part is at most $C_1(1-F_n)$. Thus $F_n\le1-\delta$ for large $p$, with absolute $\delta>0$. [Power-character estimate and last-exit argument](../../solved-conjectures/research/lehmer-mahler-measure/when-two-binary-affine-walks-first-meet-again.md)

On a collision at $n$ let $K$ count the positive zero times, including $n$. Having at least $k$ of these requires the first $k$ interarrival times all to be at most $n$, so
```math
 \Pr(K\ge k\mid\text{collision at }n)\le
                    \min(1,e^{E_n}F_n^k),\qquad
 \mathbb E(K\mid\text{collision at }n)=1+\sum_{i=1}^{n-1}c_{i,n}.
```
Summing the geometric tail proves (1). If the first $L\le n$ powers have all binary sums distinct, then $f_1=1/2$ and $f_j=0$ for $2\le j\le L$. The same return bound gives $F_n\le1/2+O(L^{-1/2}+n/p)$. Consequently the coefficient of $E_n$ in (1) can be taken to be $1/\ln2+o(1)$ as $L\to\infty$, with an additive $O(1)$.

## A direct lower bound from intermediate frequency sets

Put $`A_j(b)=\{h:\sum_{s<j}\sin^2(\pi h x^s/p)\le b\}`$ and $\gamma_i(b)=|A_i(b)+x^{-i}A_{n-i}(b)|/p$. For each cut choose any $b_i>0$ and write $\gamma_i=\gamma_i(b_i)$. The conditional variance and tail bounds for the two signed blocks give
```math
 \ln |S_n(x)|+1\gg
 \sum_{i=1}^{n-1}
 \max\left(0,(1-\pi^2b_i)\gamma_i,
          \ {\bf1}_{p\gamma_i\ge4}(1-4e^{-\gamma_i^2/(64b_i)})\right).  \tag{1a}
```
Indeed each summand is at most $c_{i,n}$ and $E_n\le\ln |S_n(x)|$. Thus a positive fraction of cuts with $p\gamma_i\ge4$ and $\gamma_i\ge 8\sqrt{b_i\ln 8}$ proves exponential growth of ordinary sums with an absolute rate times that fraction. Conversely, outside at most $O(E_n+1)$ cuts one has $c_{i,n}<1/2$. At every remaining cut, simultaneously for **all** $b>0$,
```math
                         \gamma_i(b)\le 8\sqrt{b\ln 8}+3/p .
```
These conditions use the original two contiguous pieces of the same word and contain no degree parameter. In the example following (2), even a positive ordinary growth rate coexists with exponentially small $\gamma_i(b)$ for every balanced cut exhibited there and every fixed $0<b<1/\pi^2$, by the first term of (1a) applied before summation. [Conditional variance and tail bounds](how-much-spacing-makes-ordinary-binary-block-collisions-independent.md)

The dependence also persists at many cuts jointly. Choose $1\le r\le (n-1)/2$ uniform unordered cuts of the word, and let $\ell_0,\ldots,\ell_r$ be the successive positive lengths. Independently sample a collision conditioned to occur at the endpoint. Then
```math
 \mathbb E_{\rm cuts}\frac{\prod_{j=0}^r\rho_{\ell_j}}{\rho_n}
      =\frac{\mathbb E[\binom{K-1}r\mid\text{collision}]}{\binom{n-1}r}
      \le\left(\frac{C(E_n+r)}n\right)^r .                          \tag{1b}
```
For the equality, all the cuts must occur among the $K-1$ positive interior zero times. For the bound, the geometric tail above gives $(\mathbb E[K^r\mid\text{collision}])^{1/r}\le C(E_n+r)$ by comparison with $C(E_n+1)$ plus an exponential variable of absolute mean. Bound the binomial ratio by the $`r`$th moment divided by $(n-r)^r$. Thus, with probability at least $1-\epsilon$ over the cuts, the sum of the block collision entropies exceeds $E_n$ by at least $r\ln(n/(C(E_n+r)))+\ln\epsilon$.

## Realizing a whole profile on the natural prime width

Fix a nontorsion algebraic unit $\beta$ and a width $m$ with a nontrivial ordinary collision. Let $E_j(\beta)$ be the native negative log return. Form the piecewise linear interpolant $d(s)$ on $[0,m]$ of
```math
       d(j)=E_j(\beta)+E_{m-j}(\beta)-E_m(\beta)
                       \qquad(0\le j\le m).
```
There is a set of primes of positive lower relative density, with $`\mathop{\mathrm{ord}}_p(x)>p^{1/3}`$, on which
```math
 \sup_{0\le t\le1}
 \left|\frac{D_{\lfloor tn\rfloor,n}(x)}n-\frac{d(tm)}m\right|\to0,
 \qquad \frac{E_n(x)}n\to\frac{E_m(\beta)}m.                        \tag{2}
```
The limiting support exponent is $m^{-1}\ln |S_m(\beta)|$ on the same set. Every interior $d(s)$ is positive. Indeed take a nontrivial signed relation of smallest occupied width. Every nonempty strict prefix between its first and last nonzero terms has nonzero sum, by minimality. A translate of the relation fits inside the $m$ sites and crosses any prescribed interior cut. Giving the two words these signed differences and choosing equal bits elsewhere supplies a collision with nonzero partial sum. The definition gives strict positivity at each interior integer, hence in the open interval by interpolation.

For the proof choose prime radical degrees $\ell\sim n/m$ just below $n/m$, as in the finite-block realization. At a full-degree radical $\alpha^\ell=\beta$, different lanes modulo $\ell$ have linearly independent values over $\mathbb Q(\beta)$. In the native model with exactly $m\ell$ sites the prefix of length $j\ell+s$, $0\le s<\ell$, cuts $s$ lanes after $j+1$ sites and $\ell-s$ lanes after $j$. Logarithmic losses add over the lanes. The remaining $o(n)$ positions at the actual width perturb each of the three logarithmic probabilities by $o(n)$ uniformly in the cut, because one extra digit changes $E_i$ by at most $\ln2$.

Use the two radical labels and reducing primes of the weighted norm sieve for the finite-block realization. Include the fair difference test at each of the $n+1$ prefix widths for each label when discarding exceptional primes. The log norm of every nonzero difference is $O_{\beta,m}(n\ln(2n))$, so this polynomial number of tests gives simultaneous additive errors $O_{\beta,m}(n^C2^{-n})$ for a fixed $C$, outside a set of relative density tending to zero in each dyad. Every native prefix return is at least the full native return $\exp[-nE_m(\beta)/m+o(n)]$. The nontrivial collision gives $E_m(\beta)/m<\ln2$, so all these errors are relatively $o(1)$. The same choice of the reducing mark gives the claimed multiplicative order and support exponent by the finite-block realization. [Radical selection, order and weighted sieve](which-finite-block-collision-rates-occur-in-high-order-prime-fields.md)

For the real root of $T^3-T-1$ take $m=4$. The first three sites are independent, and $\rho_4=20/256$. Therefore (2) gives
```math
        D_{\lfloor tn\rfloor,n}/n\longrightarrow \tfrac14\ln(5/4)
                        \qquad (1/4\le t\le3/4)
```
uniformly in that interval. More generally, if units of logarithmic Mahler measure $H$ approach zero, at each fixed such unit the embedding box for ordinary words gives $\limsup_m m^{-1}\ln |S_m|\le H$. Choosing a sufficiently large fixed $m$ gives arbitrarily small limiting support exponents in (2). At each chosen exponent all balanced cuts still have loss bounded below by a positive multiple of $n$, with that multiple depending on the source and $m$. Thus weak growth by itself cannot guarantee a sublinear loss at even one balanced cut.

## What is possible at one fixed native unit

Let $y$ have degree $d$, logarithmic Mahler measure $H>0$, and native collision exponent $v=\lim_n E_n/n$. Then the prefactor
```math
                   q=\lim_{n\to\infty} e^{vn}\rho_n                 \tag{3}
```
exists. If $y$ has no conjugate of modulus one, then $q>0$. If $q>0$, the conditional split probability $c_{i,n}$ tends to $q$ whenever both block lengths tend to infinity. For every fixed unit, including $q=0$,
```math
                \lim_{n\to\infty}\frac1n\sum_{i=1}^{n-1}c_{i,n}=q.  \tag{4}
```

Indeed, put $U_j=e^{vj}\rho_j$ and $a_j=e^{vj}f_j$. Since $v=\inf_n E_n/n$, $U_j\le1$. For $0<z<1$ the renewal identity gives $\sum_{j\ge0} U_j z^j=(1-\sum_{j\ge1}a_j z^j)^{-1}$, so $\sum a_j\le1$. If this last sum is less than one, then $\sum U_j<\infty$. Otherwise the interarrival law has span one since $a_1=e^v/2>0$. The arithmetic renewal theorem gives (3) with $q=(\sum j a_j)^{-1}$, interpreted as zero for infinite mean. When $y$ has no neutral conjugate, the ordinary spacing estimate gives $E_n-nv=O_y(1)$, so this limit is positive. [Arithmetic renewal theorem](https://doi.org/10.1017/S1446788700022795) · [Finite-width spacing bound](how-much-spacing-makes-ordinary-binary-block-collisions-independent.md)

For $q>0$ the individual split formula and (3) give (4). When $q=0$, (4) follows by a one-sided exponential estimate. For any fixed $\epsilon>0$, choose $s>0$ small enough that $s+\epsilon\ln(\sum_j a_j e^{-sj})<0$. Such $s$ exists for a defective law, and for an infinite mean law one has $(1-\sum_j a_j e^{-sj})/s\to\infty$. The tilted probability of at least $\lceil\epsilon n\rceil$ renewals by $n$ is at most $\exp(sn)(\sum_j a_j e^{-sj})^{\lceil\epsilon n\rceil}$. Divide by $U_n=\exp[-o(n)]$ to condition on a collision at $n$. Since $K\le n$, the resulting exponential tail proves (4).

For a full-degree radical $\alpha^r=y$, the lane decomposition gives $v(\alpha)=v(y)$ and $q(\alpha)=q(y)^r$, by taking lengths divisible by $r$ in (3). If $y$ is hyperbolic and admits a nontrivial binary collision, then $0<q(y)<1$. Indeed $q(y)>0$ as above and its proper tilted renewal law has positive mass at a length greater than one, so its mean exceeds one. Thus even at one fixed positive limiting collision exponent, positive split probabilities can decay exponentially in the degree among hyperbolic units.

## How small the prefactor must be near zero measure

Take the native consecutive-block slope $J=H-C_0H^3$ for a sufficiently large absolute $C_0$ and small positive $H$. Then
```math
       q\ll \frac{v-J}{d\ln(1/H)}
                   +\exp[-c d\ln(1/H)]
          \ll \frac{H^3}{d\ln(1/H)}+\exp[-c d\ln(1/H)].             \tag{5}
```
The constants here are absolute. If $q=0$ the estimate is immediate; otherwise the tilted renewal law is proper with finite mean $1/q$. For every integer $L\ge1$ its first renewal at or beyond $L$ has expected location at least $L$. Wald's identity applies because the number of interarrivals required is at most $L$. Thus
```math
                   qL\le\sum_{j=0}^{L-1} U_j .                     \tag{6}
```

Put $m=\lceil d/H\rceil$ and $B=d\ln(1/H)$. For $j\ge d$, write $k=\lfloor j/d\rfloor$. Each full block of $d$ powers is a lattice basis. Hölder's inequality applied on the character torus to the $k$ blocks gives $\rho_j\le[4^{-k}\binom{2k}{k}]^d$ after dropping remaining sites. This gives $E_m\ge B/2-O(d)$. For $j<d$, $U_j=(e^v/2)^j$. For $d\le j\le d/(4H)$, use $U_j\le e^{d/4}2^{-d}$. For $d/(4H)<j\le m$, the same block moment gives $U_j\le\exp[-B/2+O(d)]$. Here $v\le H$ follows from the ordinary support box. Dobrowolski's bound implies $\ln(1/H)=o(d)$ along any sequence with $H\to0$, so $\sum_{j<m} U_j=O(1)$ with an absolute constant for sufficiently small $H$. [Block moment calculation](../../solved-conjectures/research/lehmer-mahler-measure/how-much-collision-entropy-a-longer-binary-word-gains-over-its-prefix.md)

The native consecutive-block estimate gives $E_j-E_m\ge (j-m)J-O(d)$ for $j\ge m$. In particular $v\ge J$, and
```math
             U_j\le\exp[-B/2+O(d)+j(v-J)]\qquad(j\ge m).
```
If $v>J$ take $L=\lfloor B/(8(v-J))\rfloor$ in (6). Then $L\ge m$ for sufficiently small $H$, since $v-J\le C_0H^3$. The terms $m\le j<L$ are each at most $e^{-B/4}$. If $v=J$, let $L\to\infty$ instead. This proves (5). [Native adjacent-block slope](../../solved-conjectures/research/lehmer-mahler-measure/how-much-an-added-block-reduces-collision-at-a-slow-prime-multiplier.md)
