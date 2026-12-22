# The peak split deficit with a single logarithm

Take the first $n$ terms of an orbit of a nonzero element under an automorphism of a finite abelian group. In particular these may be the ordinary powers of any nonzero multiplier in a prime cycle. Use natural logarithms. On the sites $I$ write $N(I)$ for the largest number of subsets giving one common sum, and put

~~~math
  B_t(I)=\min_{M\subseteq\Lambda_I}
     \big(\ln\det M+t(|I|-\mathop{\mathrm{rank}}M)\big),
  \quad u=\ln\sqrt2,\quad B=B_u([0,n)),\quad b=B/n,\quad L=\ln(1/b).
~~~

Here $`\Lambda_I`$ is the lattice of integer relations, the minimum is over sublattices, and determinants are covolumes in the real spans with $\det0=1$. We have $u\le B$ by looking at a singleton. For $2\le m\le n/2$ and uniform disjoint $m$-sets $U,W$ put

~~~math
     \Gamma=m\ln2-\mathbb E\ln\frac{N(U\cup W)}{N(U)N(W)},
                        \qquad \delta=\Gamma/m.
~~~

For sufficiently small $b$, and $2\le m\le 2B$, we have

~~~math
    \boxed{\displaystyle
       \left|1-\frac{m\ln2}{B}\right|
          +\frac{kL}{B}
             \ll \sqrt{\delta L}+\delta^{1/5},}                      \tag{1}
~~~

where $k$ is the codimension of the largest-rank minimizer on the full list at $4b$. In particular for any fixed $`0<\eta<1`$,

~~~math
        \boxed{\quad m\ln2\le(1-\eta)B
                    \quad\Longrightarrow\quad
                       \Gamma\gg_\eta m/L .\quad}                   \tag{2}
~~~

The [previous estimate (9)](the-active-codimension-during-thinning-of-ordinary-powers.md#application-to-a-single-peak-split) involved an exponential in $-L$ at any fixed ratio in $(0,1)$. The new bound uses the rank of real projections of a largest fiber on a random subset of a **larger** mask. Two independent masks control the sum of the squared diagonal entries of the projection. This matters even when the projection has most of its mass close to the ends.

For the first $n$ powers of a multiplier of order at least $n$ in an $n$-bit prime field, (2) implies $`\Gamma\gg_\eta m/\ln\ln n`$ throughout the indicated range for large $n$. Indeed $B/n\gg (\ln n)^{-3}$ by the [all-prime growth bound used here](an-entropy-bound-for-one-peak-split-of-consecutive-powers.md#using-consecutive-powers) and the [binary lattice comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). This consequence retains the small-$`b`$ hypothesis. Equation (1) still allows arbitrarily small relative loss at $m\ln2\sim B$ and $k=o(B/L)$.

## Inactivity and the square of one diagonal entry

Take the largest-rank minimizer at $t$ and write $\pi$ for projection off its span. A site is active if some vector of this minimizing lattice is nonzero there. Write $`p_i=\pi_{ii}`$, $k^-$ for the number of inactive sites, $k^+$ for the sum of $`p_i`$ on the active sites. On inactive sites $`p_i=1`$, so the total codimension is $k^++k^-$. On active sites $`p_i\le1-e^{-2t}`$, and by the [active-coordinate estimate (4)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs),

~~~math
                     k^+\ll B/\ln(1/t)
~~~

for $`0<t\le t_0`$ with $`t_0`$ a sufficiently small absolute constant. Indeed $`B_t(I)\le B`$ by monotonicity. Each $`p_i`$ decreases weakly on adding sites while keeping $i$, by [nesting of the minimizing spans](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans).

Let $`J_q`$ retain sites independently with probability $q$. At a specified site $i$ use a forced mask $`J_q\cup\{i\}`$ and put $`d_i(t)=B_t(J_q\cup\{i\})-B_t(J_q\setminus\{i\})`$. The following bound is uniform up to and including both endpoints,

~~~math
             \mathbb E\min(p_i,2t)\le 2\mathbb E d_i(t)
                                            \le 4b/q .               \tag{3}
~~~

On an inactive site the marginal cost is $t$. On an active site intersect the minimizing lattice with the kernel of that coordinate. The rank-one orthogonal quotient has length at least $`(1-p_i)^{-1/2}`$ because the coordinate takes integer values. Comparing with this intersection on the smaller set gives $`d_i(t)\ge-\tfrac12\ln(1-p_i)`$. This proves the first inequality.

For the second, the marginal decreases weakly with the other sites by [submodularity](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-first-change-of-slope-at-the-original-multiplier). Keep just the longer side of $i$, of length $l\ge(n-1)/2$. The expected endpoint marginal with this length of noise is no larger than at any shorter length, by the same submodularity and translation invariance. The sum of those endpoint marginals through length $l$, multiplied by $q$, telescopes to the mean cost on a mask in an interval of length $l+1$. It is at most $B$, giving (3).

Use $`K^\pm(q,t)=\mathbb E k^\pm(J_q,t)`$. For $`0<t\le t_0`$ and $qt/b$ larger than an absolute constant we obtain

~~~math
 \begin{aligned}
       K^-(q,t)&\ll nq\exp(-cqt/b),\qquad

       \\ \mathbb E\sum_{i\text{ active in }J_q}p_i^2
        &\ll \frac bq\left(\frac{B}{\ln(1/t)}
                               +nqt\exp(-cqt/b)\right).
 \end{aligned} \tag{4}
~~~

For the first line force $i$ in $a=\lfloor qt/(8b)\rfloor$ independent masks of rate $q/a$. Their union can be coupled inside the forced mask of rate $q$. Inactivity in the larger mask requires inactivity in every smaller one. Each probability is at most $2ba/(qt)\le1/4$ by (3). Multiply by $q$ and sum over $i$.

For the second line use just two independent forced masks of rate $q/2$ inside the forced mask of rate $q$. On activity in the larger mask its $`p_i^2`$ is bounded by the product of the two smaller values of $`\min(p_i,2t)`$. The mean of one factor is $O(b/q)$ by (3). Summing the means of the other factors over $i$ and multiplying by $q$ gives $2(K^+(q/2,t)+2tK^-(q/2,t))$. The active-coordinate bound and the first line of (4) prove the second, adjusting $c$.

## Testing the projection on the two smaller masks

For a large parameter $\lambda$ use

~~~math
       \lambda b/t_0\le q\le1,\qquad t=\lambda b/q,
                         \qquad w=\ln(1/t).
~~~

In this range we claim

~~~math
      \boxed{\quad K^+(q,t/2)
          \ll B\left(\sqrt{\frac{\delta+e^{-c\lambda}}{w}}
                                +e^{-c\lambda}\right).\quad}         \tag{5}
~~~

Use the minimizer on $`J=J_q`$ at $t/2$. Work first on the event $\mathcal G$ that $`qn/2\le |J|\le2qn`$. On this event sample a uniform $2m$-set $V$ within $J$, possible since $`qn\ge\lambda B/t_0`$ and $m\le2B$. Conditional on $\mathcal G$ the marginal law of $V$ is uniform on all $n$ sites. Write $a=2m/(qn)$, so $`2m/|J|`$ is comparable to $a$.

Let $A$ be $\pi$ restricted to the columns in $V$, and $`A_+`$ the same matrix with columns at inactive sites set to zero. Put $`Q=A_+^{\mathsf T}A_+`$, $`r=\mathop{\mathrm{rank}}Q`$ and $`K=\mathbb E[1_{\mathcal G}k^+]`$. Write $`\mathbb E_*`$ for expectation with the indicator $`1_{\mathcal G}`$ included. From the [projection argument (6), (7), (11)](the-real-linear-constraints-on-a-largest-binary-fiber.md#the-rank-term-at-the-original-small-threshold) we have

~~~math
                    \mathbb E_* r
              \ll \Gamma + a K + a K^-(q,t/2) .                    \tag{6}
~~~

Indeed for fixed $J,V$ that argument gives $`\mathop{\mathrm{rank}}A\ll D(V)+\mathop{\mathrm{tr}}(A^{\mathsf T}A)`$, where $D(V)$ is the mean entropy deficiency of a uniform largest class on projecting to a random half of $V$. Extension by zero maps all its bit differences into the relations on $J$. The proof therefore applies with $J$ as ambient list, even with its projection chosen after seeing $J$. The deficiency depends only on $V$ and has mean at most $\Gamma$. Also $`r\le\mathop{\mathrm{rank}}A`$ and the conditional mean trace is $`(2m/|J|)(k^++k^-)`$.

Conditional on $J$, the mean trace of $Q$ is $`(2m/|J|)k^+`$. Since the inactive axes are fixed by $\pi$, the sum of the squares of its entries on the active coordinates equals $k^+$. Using the pair inclusion probability at most $`(2m/|J|)^2`$ gives

~~~math
      \mathbb E_*\mathop{\mathrm{tr}}Q\asymp aK,\qquad
      \mathbb E_*\mathop{\mathrm{tr}}(Q^2)
          \ll a^2 K+a\,\mathbb E\sum_{i\text{ active in }J}p_i^2 .
                                                                         \tag{7}
~~~

First use $`p_i\le t`$ on active sites. Cauchy gives $`(aK)^2\ll\mathbb E_* r\cdot a(a+t)K`$. Hence $`aK\ll (a+t)\mathbb E_*r`$, so the middle term in (6) is absorbed for sufficiently small $`t_0`$ since $a\le4t/\lambda$. By (4),

~~~math
                 \mathbb E_*r\ll m(\delta+e^{-c\lambda}).
~~~

Now use the sharper second line of (4) in (7), together with $K\ll B/w$, $a\le4b/q$ and $nqt=\lambda B$. This gives

~~~math
   \mathbb E_*\mathop{\mathrm{tr}}(Q^2)
              \ll a\frac bq B\left(\frac1w+e^{-c\lambda}\right).
~~~

Applying Cauchy again and using $m b/(a q)=B/2$ proves (5) for $K$. The contribution to $K^+$ on $\mathcal G^c$ is at most $O(qn e^{-c qn})$ by binomial concentration and Cauchy. This is $O(B e^{-c'\lambda})$ because $`qn\ge\lambda B/t_0`$ and $B\ge u$. Constants in exponential errors may decrease from line to line.

## Integrating down to a sparse mask

Set $z=-\ln q$ and $`Z=\ln(t_0/(\lambda b))\ge0`$. Along $0\le z\le Z$ consider $`G(z)=\mathbb E B_t(J_q)`$ with $t=\lambda b/q$. The threshold increases, which can only increase the objective. Differentiating the mask probabilities at fixed threshold gives, almost everywhere,

~~~math
          -G'(z)\le \mathbb E\sum_{i\in J_q}
                     \big(B_t(J_q)-B_t(J_q\setminus\{i\})\big)
                  \ll K^+(q,t/2)+tK^-(q,t/2).
~~~

The last step uses the [deletion bound (5)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs). At sites active at $t/2$ the marginal at $t$ is at most $`-\tfrac12\ln(1-p_i)`$ using the diagonal at $t/2$, and elsewhere it is at most $t$. All functions being integrated are piecewise smooth and $G$ is continuous.

At $z=0$, concavity in $t$ and $\lambda\ge4$ give $B-G(0)\le uk$. By the [full-list rank bound (10)](the-real-linear-constraints-on-a-largest-binary-fiber.md#the-rank-term-at-the-original-small-threshold) we have $k\ll(m+B)\delta\ll B\delta$. Equations (4) and (5), integrated using $dw=-dz$ and $w\le L$, now give

~~~math
 B-\mathbb E B_u(J_{q_*})
       \ll B\left(\delta+\sqrt{L(\delta+e^{-c\lambda})}
                                +L e^{-c\lambda}\right),
      \qquad q_*=\lambda b/t_0 .                                    \tag{8}
~~~

Here $`u\ge t_0`$. The square root of $L$ arises by integrating $w^{-1/2}$.

## Comparing with the same entropy at size $m$

Write $`h_j`$ for the mean entropy of a fair sum on a uniform $j$-set given its sites. Assume $\delta\le1/L$, since otherwise (1) follows from $m\le2B$ and $kL\ll B$ by [full activity (7)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#integrating-the-deletion-estimate). We use

~~~math
    h_j\le h_m+C m\delta^{1/5}+ Cj\delta^{1/4}\quad(0\le j\le n),
                \qquad h_n-h_{n-1}\ll\delta^{1/4}.                    \tag{9}
~~~

These follow from the [replacement estimate (7) and decreasing increments](an-entropy-bound-for-one-peak-split-of-consecutive-powers.md#repeating-the-comparison). In detail, $(1+\Gamma)/m\ll\delta$ by the [four-word bound](the-real-linear-constraints-on-a-largest-binary-fiber.md#two-coordinates-at-a-time). The first increase $`h_{2m}-h_m`$ is $O(m\delta^{1/5})$ as in the [proof of (11)](the-active-codimension-during-thinning-of-ordinary-powers.md#application-to-a-single-peak-split). After a fixed multiple of $m$ the increments are $O(\delta^{1/4})$ by the cited iteration. The initial fixed multiple costs at most a constant times the first increase by concavity, and $n/m\ge1/(2b)$ is sufficiently large.

First let $\delta\ge b^{30}$. Choose $`\lambda=C_1\ln(2/\delta)`$ and an integer $`a=\lceil C_2\ln(2/\delta)\rceil`$ with sufficiently large absolute constants. Both are $O(L)$, so $`a q_*\le1`$ at small $b$. Take $e^{-c\lambda}\le\delta^2$ in (8). The [coloring estimate (8)](the-active-codimension-during-thinning-of-ordinary-powers.md#obtaining-the-peak-bound) and (9) yield

~~~math
 \begin{aligned}
      (1-C e^{-c'a})\mathbb E B_u(J_{q_*})
          &\le \mathbb E h_{|J_{a q_*}|}

          \\ &\le h_m+C m\delta^{1/5}+ C a q_* n\delta^{1/4}
           \le h_m+O(B\delta^{1/5}).
 \end{aligned}
~~~

Indeed the entropy dominates the negative log peak, and retaining one of $a$ random colors on the denser mask gives the required sparse mask. Take $e^{-c'a}\le\delta$. This proves

~~~math
                    B-h_m\ll B\big(\sqrt{L\delta}+\delta^{1/5}\big).
                                                                         \tag{10}
~~~

If $`\delta<b^{30}`$ take the same $`a=\lceil C_2\ln(2/\delta)\rceil`$ and use instead the sum of $a$ independent copies of the full binary sum. Its entropy is at least $(1-C e^{-c'a})B$ by the [full-copy Fourier bound used for (13)](the-active-codimension-during-thinning-of-ordinary-powers.md#the-rank-term-at-the-remaining-scale). Each extra copy costs at most $`n(h_n-h_{n-1})`$ by comparing the added bits one by one with their information in the presence of all other sites of the first copy. Hence (9) gives the upper bound $`h_m+O(m\delta^{1/5}+an\delta^{1/4})`$. Since $a\delta^{1/20}/b$ is bounded in this case, (10) follows again.

Finally the [projection entropy estimate in (12)](the-active-codimension-during-thinning-of-ordinary-powers.md#the-rank-term-at-the-remaining-scale) and the definition of the split give

~~~math
      h_m\le B-\tfrac k2(L-O(1)),\qquad
                     0\le m\ln2-h_m\le\Gamma.
~~~

Combining these inequalities with (10) proves (1), and (2) follows immediately.
