# The mass of short superlevel intervals at the original prime width

Let $n=\lceil\log_2p\rceil$, $B=\lceil e^{n^{3/4}}\rceil$ and $S_n(x)$ be the ordinary subset sums of $1,x,\ldots,x^{n-1}$ modulo an odd prime $p$. Assume $\operatorname{ord}_p(x)\ge n$ and $p^{1/4}\le |B S_n(x)|\le p^{1/3}$. Write $f(z)$ for the probability that a random subset of $x,\ldots,x^n$ sums to $z$. Decompose each positive superlevel set of $2^nf$ at integer height into its maximal intervals on the prime cycle. Give each interval of $l$ sites probability $l/2^n$, counting all heights. Write $L$ for its length and $v=\mathbb E(1/L)$. The next original fair bit adds $e=H(f*(\delta_0+\delta_1)/2)-H(f)$ nats, where $H$ on probability laws denotes Shannon entropy.

There are absolute constants $c,C>0$ such that for every sufficiently large prime and every such pair with $v<c$, at every integer $1\le K\le c/v$,

```math
 \left|\Pr(L\le K)-\frac{\pi}{6}(Kv)^3\right|
                \le C\big(K^2v^3+(Kv)^5\big).                          \tag{1}
```

In particular at any sufficiently large **fixed** $K$, $\Pr(L\le K)\asymp K^3v^3$ for small $v$. For every sequence $K\to\infty$ with $Kv\to0$, the ratio to $(Kv)^3$ tends to $\pi/6$. Taking $K=\lceil v^{-1/2}\rceil$ gives $\Pr(L\le K)/v^{3/2}\to\pi/6$. Any fixed deviation from this last limit implies a positive lower bound on the one-bit gain, hence on $n^{-1}\ln |S_n(x)|$, among the pairs having that deviation. The latter follows since the Shannon increments decrease with width.

The distribution obeys a local estimate on just two consecutive integer lengths. For any fixed $R>0$, uniformly for $1\le K\le R/v$ as $v\to0$,

```math
 \Pr(L\in\{K,K+1\})=
      \pi K^2 v^3 e^{-\pi(Kv)^2/4}+O_R((K+1)v^3).                     \tag{7}
```

In particular there is an absolute integer $K_0$ such that a **missing pair of lengths** anywhere in $K_0\le K\le1/v$ forces an absolute positive lower bound on the gain of the next original bit. For small $v$ every such pair carries mass at least a constant times $K^2v^3$. The cyclic profiles, the missing-pair test and $v$ are all calculated from the original integer counts.

There is also a bound on the one-step boundary itself. Let $h$ be the logarithmic Mahler measure of the algebraic unit supplied by the macroscopic sumset. Uniformly as $h\to0$,

```math
             v=\frac{2}{\sqrt\pi}\sqrt h+O(h^{3/2}),
                \qquad e=h+O(h^2).                                     \tag{2}
```

Thus $e=(\pi/4)v^2+O(v^4)$. In particular the unconditional lower estimate $h\ge(144-o(1))(\ln\ln n/\ln n)^3$ gives $v\ge(24/\sqrt\pi-o(1))(\ln\ln n/\ln n)^{3/2}$ at every pair in the window. Both (1) and (2) continue to hold on restricting to $p^{1/2+\eta(p)}<\operatorname{ord}_p(x)\le(p-1)/2$ for any prescribed $\eta(p)\ge0$ tending to zero. Establishing an absolute positive lower bound on $v$ across that window remains open. [Macroscopic sumset, source and one-bit criterion](one-more-ordinary-bit-at-a-macroscopic-digit-sumset.md)

## Counting long intervals is stable under perturbing the gradient

For a nonnegative summable profile $a$ on an integer line put $T_k a(j)=\min_{0\le i<k}a(j+i)$ and $\mathrm{Var}(a)=\sum_j|a(j+1)-a(j)|$. Write $D_k(a)$ for the number of superlevel intervals with at least $k$ sites, integrated over all real positive heights. The superlevel intervals of $T_k a$ arise by shortening each surviving interval by $k-1$ sites. Consequently $2D_k(a)=\mathrm{Var}(T_k a)$. For any two such profiles, at **every** $k\ge1$,

```math
           |D_k(a)-D_k(c)|\le\tfrac12\mathrm{Var}(a-c).                \tag{3}
```

To prove (3), take alternating troughs and peaks of $T_k a$ attaining or approximating its variation on a finite interval, starting and ending at a low value. Remove consecutive ties and use tails approaching zero for the two exterior troughs. At each peak choose a site attaining the minimum of $c$ in that peak's $k$-site window. At each trough choose a site attaining the minimum of $a$ in that trough's window. These sites are in increasing order. A trough to the left of an adjacent strictly higher peak has its minimizing site strictly to the left of the peak window: its value is below every $a$ in the peak window and its window ends no later than the peak's. The analogous statement holds on the right. At peaks $T_k a-T_k c$ is at most $a-c$ at the selected site, and at troughs it is at least $a-c$ there. The alternating sum of all increments of $T_k a$ is therefore at most $\mathrm{Var}(T_k c)+\mathrm{Var}(a-c)$. Take the supremum over finite collections and interchange $a,c$. This proves (3), also after summing over disjoint parallel lines.

For the sampled interval law this gives the useful exact identity

```math
            \Pr(L\le K)=\sum_{k=1}^K D_k(f)-K D_{K+1}(f),
                              \qquad v=D_1(f).                          \tag{4}
```

Indeed an interval of length $l$ contributes $l$ to the right side at its level if $l\le K$ and zero otherwise. The integrated heights of $f$ absorb the denominator $2^n$.

## A gradient estimate on the lifted integer lines

Write $b=\sqrt{1-e^{-2h}}$ and consider $b$ small. By the macroscopic lifting theorem the marked source has degree $d=O(n^{1/4})$ and the full labeled partitions agree through width $2n$, even at cap $B$. In particular the occupied tail vertices and their unit edges agree with those in $\mathbb Z[\alpha]$. Indeed $y,y+1$ from two native tail words reduce to neighboring sites exactly when their difference equals one, using the bit at exponent zero. Lifting edges consecutively preserves every run, for every level and length. We may therefore work on the distinct native lines parallel to $1$. Put $\epsilon=d\ln(8(n+1))/(n+1)$. Louboutin's degree bound gives $\epsilon=o(b^A)$ uniformly for every fixed $A>0$ along $b\to0$. Also $v\to0$ forces $h\to0$, since the macroscopic theorem gives $(1-e^{-2h})/2\le e\le(\ln2)v$. [Window and lifting](one-more-ordinary-bit-at-a-macroscopic-digit-sumset.md#a-source-at-every-selected-prime)

The finite-width first-sign comparison supplies an affine coordinate $u_i$ on each such line, of mesh $2b$, indexed by its sites $i$. For the Gaussian line probability $q_i$ proportional to $e^{-u_i^2/2}$, its edge bias is $(q_{i-1}-q_i)/(q_{i-1}+q_i)=\tanh \ell_i$, where $\ell_i=b(u_i-b)$. Let $w$ be the actual total tail mass on that line and set $g_i=wq_i$. With $m_i=(f_{i-1}-f_i)/(f_{i-1}+f_i)$, interpreted as zero if the denominator vanishes, put

```math
       r_i=(f_{i-1}+f_i)(m_i-\tanh\ell_i).
```

All sums below include every occupied line. Under the full endpoint law of masses $(f_{i-1}+f_i)/2$, the stable predictor $\ell_i$ is a Rademacher sum whose coefficient squares sum to at most $b^2$. The finite comparison gives $\mathbb E(m_i-\ell_i)^2\ll b^6+\epsilon$. Hence $\sum_i(1+|u_i|)^2|r_i|\ll b^3$ by Cauchy–Schwarz, the fixed moment bounds for $\ell_i/b$, and $|\ell-\tanh\ell|\le |\ell|^3$. [Finite predictor estimate, (2)](../2026-12-15/how-often-the-two-first-bit-counts-can-be-exactly-equal.md#a-finite-width-comparison-at-an-algebraic-unit) · [Gaussian line coordinate and bias](../2026-12-15/how-far-to-translate-cyclic-subset-sums-to-lose-half-their-mass.md#the-tail-on-each-integer-line)

Here are details for the estimate in the norm required by (3). Write $a_i=f_i/q_i$ on a line, so $\sum q_i a_i=w$. Direct subtraction gives $|r_i|=2q_{i-1}q_i|a_i-a_{i-1}|/(q_{i-1}+q_i)$. Choose a mode $o$ of $q$. On the right of this mode,

```math
      \sum_{i\ge j}(1+|u_i|)q_i\ll b^{-1}(1+|u_j|)q_j
                   \qquad(j>o).
```

Indeed $u_j\ge0$ and $q_{j+t}/q_j\le e^{-2b^2t^2}$. Reflection gives the corresponding left tail. Telescoping from the mode, $q_j\le q_{j-1}$ on rightward edges, yields $\sum q_i(1+|u_i|)|a_i-a_o|\ll b^{-1}\sum_i(1+|u_i|)|r_i|$. The same bounds and $|w-a_o|\le\sum_i q_i|a_i-a_o|$ allow replacing $a_o$ on the left by $w$, since $\sum q_i(1+|u_i|)\ll1$ uniformly in the mesh offset. Thus

```math
  \sum_i(1+|u_i|)|f_i-g_i|\ll b^2,
              \qquad \sum_i |(f_{i-1}-g_{i-1})-(f_i-g_i)|\ll b^3 .    \tag{5}
```

For the second inequality, the signed difference on the left equals $r_i+\tanh(\ell_i)((f_{i-1}-g_{i-1})+(f_i-g_i))$. Use $|\tanh(\ell_i)|\ll b(1+|u_i|)$ and sum. Equations (3) and (5) give the uniform estimate $|D_k(f)-D_k(g)|\ll b^3$ with no dependence on the length threshold. Earlier work obtains a Rayleigh law for unweighted path counts at a fixed rescaled length after the native width limit. The uniform estimate here controls their differences even at shrinking rescaled lengths in the joint prime-width limit. [Prior segment and path-count limits](../2026-12-13/the-weighted-count-of-consecutive-primitive-matches.md#applying-the-estimate-on-each-native-integer-line)

## Evaluating the Gaussian interval counts

Write $A=\sqrt{2/\pi}$. A line Gaussian is unimodal, so $D_k(q)$ is the height of the highest level having an interval of at least $k$ sites. Its optimal $k$ sites are centered as close to the origin as possible. The farthest of their coordinates has magnitude in $[b(k-1),bk]$. The normalizing sum is $(\sqrt{2\pi}/(2b))(1+O(b^2))$, uniformly in the offset, by midpoint quadrature of $e^{-u^2/2}$, whose second derivative is integrable. As the line weights sum to one, for $bk\le2$ the mean value theorem, (3) and (5) imply

```math
           D_k(f)=A b e^{-(bk)^2/2}+O(b^3(k+1)).                       \tag{6}
```

At $k=1$ this reads $v=Ab+O(b^3)$. The one-bit estimates $b^2/2\le e\le h+O(\epsilon)$ give (2). If $h$ stays bounded away from zero, $v$ stays bounded away from zero as well, giving the claimed unconditional bound by the small-$h$ estimate and Louboutin's bound at all remaining marks.

For $bK\le1$, insert (6) into (4) and expand the exponential to second order. The constant terms cancel exactly. The quadratic terms contribute

```math
        \frac{A b^3}{2}\left(K(K+1)^2-\sum_{k=1}^K k^2\right)
           =\frac A3 b^3K^3+O(b^3K^2).
```

The remainder, including the summed errors in (6), is $O(b^3K^2+b^5K^5)$. Substituting $v=Ab+O(b^3)$ gives (1), since $1/(3A^2)=\pi/6$. This derivation uses only genuine level-set intervals at the original prime width.

For the two-length estimate denote by $r_k$ the largest absolute coordinate of the best centered $k$ sites on one Gaussian line. The set of possible midpoints is the same for $k$ and $k+2$. The optimal distance to the origin of a midpoint is therefore identical, and $r_{k+2}=r_k+2b$. For $bk$ in a fixed bounded range, Taylor's formula and $r_k=bk+O(b)$ give

```math
   e^{-r_k^2/2}-e^{-r_{k+2}^2/2}
          =2b^2k e^{-(bk)^2/2}+O_R(b^2).
```

Multiplying by the reciprocal normalizer $Ab(1+O(b^2))$, mixing the lines, and applying (3) and (5) at both indices gives

```math
    D_k(f)-D_{k+2}(f)=2A b^3 k e^{-(bk)^2/2}+O_R(b^3).
```

To pass to the probability of the two lengths, multiply each contributing interval by its length, which is either $k$ or $k+1$. Thus the leading term becomes $2A b^3k^2 e^{-(bk)^2/2}$ with error $O_R((k+1)b^3)$. Substituting $b=v/A+O(v^3)$ and $A^2=2/\pi$ proves (7). For $kv\le1$ its leading term is at least $\pi e^{-\pi/4}k^2v^3$. This dominates the error for all $k\ge K_0$ with an absolute $K_0$. Hence a missing pair in that range makes $v$ bounded below, and $e\ge v^2/2$ gives the asserted structural case.

For completeness, the whole rescaled length law tends to the radial distribution of three independent standard normal variables as $v\to0$:

```math
                 \Pr(bL>s)\longrightarrow 2\Phi(-s)+2s\phi(s)
                         \qquad(s\ge0),
```

where $\Phi,\phi$ are the standard normal distribution and density. In fact on each fixed range $bk\le R$, (6) holds with an $R$-dependent constant by the same calculation. Apply (4) at $K=\lfloor s/b\rfloor$; its Gaussian terms converge to an integral minus its upper-end rectangles, giving the stated limit. The convergence holds for every positive moment. To see uniform integrability, the native scalar coordinate $u_i$ is a centered Rademacher sum with variance proxy at most one for the tail law. A translate by $t$ sites changes this coordinate by $2bt$. Splitting at the midpoint and using the two subgaussian tails bounds $\sum_i\min(f_i,f_{i+t})\le 2e^{-b^2t^2/2}$. The integrated mass of all length-$t+1$ segments is $\mathbb E(1-t/L)_+$ and is bounded by this same overlap. Hence $\Pr(L\ge2t)\le 4e^{-b^2t^2/2}$, which gives the uniform integrability for each fixed moment.
