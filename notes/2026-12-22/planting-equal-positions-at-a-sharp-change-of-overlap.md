# Planting equal positions at a sharp change of overlap

Draw ordinary weights independently and uniformly, with replacement, from a list of $n$ elements of a finite abelian group. Give each weight an independent fair bit. Allow any independent background noise with its own revealed labels. In particular take $m$ signed pairs of powers in the [fixed count experiment](following-the-half-bit-transition-while-replacing-ordinary-weights.md#the-moving-test), each with just one fair bit. Keep the background law the same at both sample sizes.

For a noise sum of law $\mu$ at fixed labels, write

~~~math
   f(\mu)=\frac1n\sum_{i=0}^{n-1}\sum_z
                       \min(\mu(z),\mu(z+y_i)),
~~~

where the original list is $`(y_i)`$. Put $F(k,m)=\mathbb E f(\mu)$ after $k$ ordinary bits and the background, with $m$ just indexing the background law in the general case. Define the two errors and the expected number of equal pairs of ordinary positions by

~~~math
    \varepsilon= F(k,m)+1-F(k+h,m),\qquad
    \lambda=\binom{k}{2}/n .
~~~

The equalities counted here are of the sampled indices. Other coincidences between weights are allowed.

## Bounds

There are absolute constants $c,C>0$ such that for every $k,h\ge1$

~~~math
 \boxed{\displaystyle
         \varepsilon\ \ge\ c\left(1+\frac{Cnh}{k^2}\right)^{-Ch}
                       \ \ge\ c\exp(-C^2nh^2/k^2).}                 \tag{1}
~~~

There is a sharper bound in the range of growing $\lambda$. Along any sequence with $k=o(n)$, $\lambda\to\infty$ and $h/\sqrt\lambda\to u$ for a fixed $u\ge0$,

~~~math
 \boxed{\displaystyle
   \liminf \varepsilon\ \ge\ \frac{c}{1+u}e^{-u^2/2}.}                \tag{2}
~~~

The right side has the order of the standard normal upper tail at $u$. We do not claim a matching construction. All background laws, lists and groups can vary along the sequence.

In particular an overlap tending to zero followed by overlap tending to one requires $h\sqrt n/k\to\infty$. The [transition under failure of uniform growth](following-the-half-bit-transition-while-replacing-ordinary-weights.md#an-inequality-involving-just-two-deterministic-lists-of-counts) with $k\asymp m=o(n)$ can still fit between this scale and $\sqrt m$. The argument does not close that gap.

## Replacing two positions by a repeated one

Use bits for entropy. For a fixed list of noise weights and labels, let $J$ be the mean entropy increment from adding one fresh ordinary bit at a known uniform position. With $`h_2`$ the binary entropy function, we have

~~~math
          1-h_2(f(\mu)/2)\le J\le 1-f(\mu).                         \tag{3}
~~~

Indeed the increment is the information about the new bit. Its posterior smaller probability has mean $f(\mu)/2$ by counting the two alternatives. Apply Jensen and the chord bound for $`h_2`$. The overlap can only increase under convolution by an independent law.

Use a base list of $k\ge2$ ordinary positions and append $h+2$ more ordinary positions. Write $`H_-,H_+`$ for the entropies of the two sums at these fixed labels including the same background. Define

~~~math
              D=H_+-H_-,\qquad 0\le D\le h+2 .
~~~

A superscript $\star$ on any statistic will mean that position two is changed to a copy of position one. The two bits are still independent. We have $`|D^{\star}-D|\le2`$ since replacing one weight changes each entropy by at most one bit.

Allow any law of the other positions, independent of the first two uniform draws. Remove the first two slots and write $`f_-,f_+`$ for the overlaps of the remaining lists at the smaller and larger sizes. Write $`\widetilde f_-`$ for the overlap on adding back slot one to the smaller list. For any nonnegative bounded weight $W$ depending only on the other labels,

~~~math
 \begin{aligned}
   \mathbb E[W(D^{\star}-D)]
       \ge \tfrac12\mathbb E W
           -\mathbb E W\big[h_2(f_-/2)+h_2(\widetilde f_-/2)
                                    +2(1-f_+)\big].
 \end{aligned}                                                       \tag{4}
~~~

In fact the smaller list gains at least $`2-h_2(f_-/2)-\mathbb E[h_2(\widetilde f_-/2)\mid\text{other labels}]`$ bits in conditional mean from the two independent positions by (3). With the two positions equal the gain is at most $3/2$ bits, the entropy of the sum of two fair bits. On the larger list the two independent positions give at most $`2(1-f_+)`$ bits in conditional mean, and the repeated pair gives a nonnegative gain. Subtract to obtain (4). Using $h+2$ at first ensures exactly $k+h$ ordinary slots remain on the larger list.

## The cost of planting many disjoint pairs

Among $b$ ordinary slots choose a uniform matching of size $r\le b/2$. Give each matched pair a shared uniform index, using independent uniform indices for distinct pairs and for all other slots. The likelihood ratio $`L_r`$ of this law of positions against independent uniform positions is the matching average of $n^r$ times the indicator that all the indicated equalities hold. With $`(a)_s=a(a-1)\cdots(a-s+1)`$,

~~~math
 \begin{aligned}
     \mathbb E L_r^2
        &=\sum_{s=0}^r\binom rs
              \frac{2^s(r)_s}{(b)_{2s}}
                 \prod_{j=0}^{s-1}(n-1+2j)
        \\ &\le \left(1+\frac{2e^2r(n+2r)}{b^2}\right)^r .
 \end{aligned} \tag{5}
~~~

Indeed superpose two independent matchings, retaining a common edge twice as a cycle of length two. Each path imposes its number of edges in independent equalities, and each cycle saves one. Thus the second moment is the mean of $`n^{\#\text{cycles}}`$. Expand by choosing any subcollection of the cycles and weighting each chosen cycle by $n-1$. Fix the first matching. If $s$ of its edges belong to the chosen cycles, the second matching must contain a perfect matching on their $2s$ ends. Each specified perfect matching is contained with probability $`2^s(r)_s/(b)_{2s}`$ by counting ordered disjoint edges. The sum of the weights of the possible perfect matchings is the product displayed. On inserting the next first edge into a diagram of $j$ edges, either pair its ends with each other for a new cycle, or splice them along one of the $j$ second edges in either orientation, preserving the cycle count. The bound follows from $`(b)_{2s}\ge(b/e)^{2s}`$ by the geometric mean bound from $b!\ge(b/e)^b$.

Apply this construction among the first $k$ slots of $D$. Write $`\mathbb E_r`$ for the resulting average. To pass from $r$ to $r+1$ plants, use two uniform unmatched slots as the first two in (4). By permutation symmetry, after removing these slots and adding the remaining ordinary positions, the larger residual overlap has the average for $r$ uniform plants among $k+h$ slots. Indeed random permutation of all those slots does not change the sum law. At the smaller size both overlaps in (4) are bounded by that on restoring both slots independently. Hence if $k\le n$ and $`r<R\le k/2`$, Cauchy and (5) give

~~~math
 \mathbb E_r f_-,\quad \mathbb E_r\widetilde f_-,
       \quad \mathbb E_r(1-f_+)
        \ \le\ \left(\varepsilon(1+4e^2nR/k^2)^R\right)^{1/2}
~~~

with the two unmatched slots chosen as above. The background has the same law and costs nothing in this change of measure.

Set $R=4(h+2)$. If $R\le k/2$ and the displayed bound were smaller than a sufficiently small absolute constant, Jensen in (4) at $W=1$ would give $`\mathbb E_{r+1} D-\mathbb E_r D>1/4`$ for all $`r<R`$. Summation contradicts $D\le h+2$. This proves (1) in this case since $R\le12h$. For all $k$ one has $F(k,m)\ge (1-(1-1/n)^k)/2$, since even one occurrence of the tested position gives at least half overlap. This suffices for $k>n$, and also for $k\le n$ when $R>k/2$, since then $h>k/24$ and the last lower bound is $\gg k/n$. This completes the finite estimate.

## A weighted identity using one equal pair

To recover (2), return to independent positions throughout. Let $T$ count equal pairs among the first $k$ slots and put $X=(T-\lambda)/\sqrt\lambda$. For any integrable statistic $Y$ symmetric in the first $k$ slots, conditioning one pair to agree gives the exact identity

~~~math
        \mathbb E[XY]=\sqrt\lambda\,\mathbb E[Y^{\star}-Y].                 \tag{6}
~~~

Indeed each one of the $\binom k2$ indicators in $T$ has probability $1/n$ and gives the same conditional mean. In the coupling above,

~~~math
          \mathbb E|T^{\star}-T-1|\le (1+2(k-2))/n=o(1).                  \tag{7}
~~~

The pair itself gives one new equality unless already equal. The other changes involve just slot two and a slot beyond the first two.

For completeness, (6) proves $X\Rightarrow Z$ for $Z$ a standard normal variable. The variance of $X$ is at most one by pairwise independence of the pair indicators. For any bounded twice continuously differentiable $f$ with bounded derivatives, (7) allows $X^{\star}$ in (6) with $Y=f(X)$ to be replaced by $X+1/\sqrt\lambda$ at cost $o(1)$ on the right. Taylor expansion gives $\mathbb E[Xf(X)]=\mathbb E f'(X)+o(1)$. Tightness and uniform integrability of $X$ follow from the variance bound and centering. Every subsequential limit therefore has characteristic function satisfying $\varphi'(v)=-v\varphi(v)$, by taking $f(x)=e^{ivx}$, proving the assertion.

Take a fixed nonnegative smooth function $f$ of compact support. Use (6) for $Y=f(X)D/\sqrt\lambda$. Since $D/\sqrt\lambda$ is bounded along the sequence and $`|D^{\star}-D|\le 2`$, the same expansion gives

~~~math
   \mathbb E\left[(Xf(X)-f'(X))\frac D{\sqrt\lambda}\right]
         =\mathbb E[f(X)(D^{\star}-D)]+o(1).                              \tag{8}
~~~

Indeed split the right side before expansion into the change of $f$ multiplied by $D^{\star}$ and the change of $D$ multiplied by $f(X)$. In the resulting derivative term replacing $D^{\star}$ by $D$ costs $O(1/\sqrt\lambda)$.

In the right side of (8), omit from $T$ all pairs incident to slot one or two, keeping the same centering and scale to get $X'$. Then $`\mathbb E|X-X'|\le 2k/(n\sqrt\lambda)=o(1)`$. Thus we can use $W=f(X')$ in (4). Each of $`f_-,\widetilde f_-,1-f_+`$ has mean at most $\varepsilon$ under the original law by monotonicity and the respective counts. Since $`h_2(v/2)^2\ll v`$ on $[0,1]$, Cauchy in (4) bounds the right side of (8) below by

~~~math
           \tfrac12\mathbb E f(X')
                   -C\sqrt{\varepsilon\,\mathbb E f(X')^2}+o(1).
~~~

Take a subsequence realizing $`\varepsilon_*=\liminf\varepsilon`$. We have $0\le D/\sqrt\lambda\le u+o(1)$. Passing to the limit gives

~~~math
     \tfrac12\mathbb E f(Z)
            \le u\,\mathbb E[(Zf(Z)-f'(Z))_+]
                             +C\sqrt{\varepsilon_*\,\mathbb E f(Z)^2}.
                                                                         \tag{9}
~~~

For $R\ge1$ take $f(x)=e^{x^2/2}g(x)$ with $g$ smooth and even, equal to one on $[-R,R]$, decreasing weakly to zero on $[R,R+\delta]$ and zero beyond that and its reflection. Then

~~~math
  \mathbb E f(Z)\ge 2R/\sqrt{2\pi},\qquad
  \mathbb E[(Zf(Z)-f'(Z))_+]=
       \frac1{\sqrt{2\pi}}\int(-g'(x))_+\,dx=\frac1{\sqrt{2\pi}}.
~~~

As $\delta\downarrow0$, $\mathbb E f(Z)^2$ tends to
$`(2\pi)^{-1/2}\int_{-R}^R e^{x^2/2}\,dx\ll e^{R^2/2}/R`$, by $R^2-x^2\ge R(R-x)$ on $[0,R]$. Consequently (9) gives
$`\varepsilon_*\gg R(R-u)^2e^{-R^2/2}`$ whenever $R>u$. Choose $R=u+1/(1+u)$ to obtain (2).
