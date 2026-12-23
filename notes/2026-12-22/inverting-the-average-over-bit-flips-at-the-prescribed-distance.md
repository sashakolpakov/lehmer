# Inverting the average over bit flips at the prescribed distance

## A Tauberian statement for ordinary words

Let $`n=\lceil\log_2p\rceil`$ and take $x$ of order at least $n$ modulo the prime $p$. For $`X\in\{0,1\}^n`$ write $`[X]=\sum_{i\lt n}X_i x^i\bmod p`$. For each $0\le j\le n$ define the fraction

~~~math
         d_j(X,y)=\frac{\#\{Y:[Y]=y,\ d_H(X,Y)=j\}}{\binom nj},
           \qquad d_j=\mathbb E_X d_j(X,[X])
~~~

with $`d_H`$ ordinary Hamming distance and $X$ uniform. Write $`d_j^{\rm bal}(X)`$ for the fraction with target $[X]$ and the additional constraint that $Y$ has the same number of ones as $X$, keeping the same denominator. Use the binomial average and its negative logarithm

~~~math
     F(s)=\sum_{j=0}^n\binom nj s^j(1-s)^{n-j}d_j,\qquad
                       A_k=-\ln F(k/n).
~~~

Thus the smoothing is a positive evaluation of a generating polynomial. The issue is recovering the coefficient at **exactly the prescribed index**. Positivity gives an upper bound, but cannot alone give the reverse inequality even at an even index.

**Theorem.** Let $k\to\infty$, $k=o(n)$, $k$ even. If $`A_k=o(k)`$, then $`A_k\to\infty`$ and

~~~math
   \boxed{\begin{aligned}
      -\ln\max_{X,y} d_k(X,y)&\sim -\ln d_k\sim A_k,
      \\ -\ln d_k^{\rm bal}(X)&=(1+o(1))A_k
                           \quad\text{in probability}.
   \end{aligned}}                                                   \tag{1}
~~~

At any fixed positive relative tolerance the exceptional probability in the second line is at most $`\exp(-c A_k)`$ for a positive $c$ depending on the tolerance. For each fixed $\lambda>0$, $`-\ln F(\lambda k/n)\sim A_k`$. Conversely, if even one center and target have $`d_k(X,y)\ge\exp(-o(k))`$, the hypothesis $`A_k=o(k)`$ follows.

In [terms of distinct sums](#the-range-of-the-inversion-in-terms-of-distinct-sums), the hypothesis is exactly that the largest set of positions with distinct subset sums has size $o(k)$.

Here is an unconditional estimate that includes the case of linear cost. Write $u=-\ln F(1/2)$ for the full collision cost, $g=u/n$ and $L=\ln(1/g)$. Keep $k\to\infty$ and $k=o(n)$. Along any sequence with $g\to0$ and $kL/u\to\infty$,

~~~math
 \boxed{\displaystyle
   \min\left\{A_k,-\ln\max_{X,y}d_k(X,y)\right\}
             \ \ge\ (1-o(1))\,u\,\frac{\ln(kL/u)}{L}.}              \tag{2}
~~~

In particular at $k\asymp u$ this gives at least $(1-o(1))u\ln L/L$ at **every** prime and multiplier in the stated domain. When $\ln(n/k)=o(L)$, (1) holds with $u$ in place of $`A_k`$. The [more precise formula on long lifts](exact-hamming-distances-inside-every-large-set-of-equal-words.md#the-profile-in-each-large-family) gives the whole curve at $k\asymp u$ on those inputs. Here the word and multiplier are arbitrary.

## The typical cost of a random set of sites

Use the [lattice cost](encoding-low-cost-row-masks-at-every-prime.md#the-lattice-comparison) on the $n$ sites and put $v=\ln\sqrt2$. For an independent mask $`I_r`$ of retention $r$, write

~~~math
       G(r)=\mathbb E C_v(I_r),\qquad B=G(1),\quad b=B/n.
~~~

Let $c(I)$ be the probability of equal readings of two independent fair words on $I$, and let $m(I)$ denote the largest probability of one reading. Independently resampling a bit with probability $2s$ flips it with probability $s$. Hence

~~~math
             F(s)=\mathbb E c(I_{2s})\quad(0\le s\le1/2).             \tag{3}
~~~

We first prove the following estimates, with $r=k/n$, $G=G(r)$,

~~~math
 \begin{aligned}
       A_k&\asymp G,\qquad \ln(k+1)=o(G),
    \\ G=o(k)\quad&\Longrightarrow\quad
       G(\lambda r)\sim G,\qquad
       -\ln\mathbb E m(I_{\lambda r})\sim
       -\ln\mathbb E c(I_{\lambda r})\sim G
 \end{aligned} \tag{4}
~~~

for every fixed $\lambda>0$. The estimates hold uniformly for $\lambda$ in any compact subinterval of $(0,\infty)$.

First $G(r)$ is increasing and concave by submodularity, so $G(\lambda r)\asymp G$. Also $B\gg n(\ln n)^{-3}$ by the [growth estimate](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime) and [binary comparison (1)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md). If $b$ stays bounded below then $G\ge rB\gg k$. If $b\to0$ put $`L_b=\ln(1/b)`$. The [thinning estimates (1)–(2) and the range below them](the-active-codimension-during-thinning-of-ordinary-powers.md#sampling-down-to-the-scale-of-the-rate) give

~~~math
 \begin{aligned}
   G&\gg k &&(k\le B/L_b),
   &G&\gg B/L_b &&(k\ge B/L_b),
   \\ G&\ge(1-o(1))B\,\ln(kL_b/B)/L_b
                           &&(kL_b/B\to\infty).
 \end{aligned}                                                       \tag{5}
~~~

This proves $\ln(k+1)=o(G)$.

For any $`0<t\le v`$ and $`I=I_{\lambda r}`$ the cost $`C_t(I)`$ changes by at most $t$ on changing one inclusion. In the martingale revealing the independent choices successively, each difference is a centered Bernoulli variable of parameter $\lambda r$ times a predictable number of modulus at most $t$. Consequently for $`|\xi|\le1`$,

~~~math
 \ln\mathbb E\exp(\xi(C_t(I)-\mathbb E C_t(I)))
                        \le C\lambda k\,\xi^2t^2.                   \tag{6}
~~~

Indeed condition at each step and use $e^z\le1+z+2z^2$ for $`|z|\le1`$.

By the binary comparison, $`C_v(I)/48\le-\ln m(I)\le-\ln c(I)\le 2 C_v(I)`$. Jensen gives $-\ln\mathbb E c(I)\le 2G(\lambda r)$. If $G\gg k$, use (6) at $v$ and a sufficiently small negative $\xi$ of modulus at most $1/48$. This gives $-\ln\mathbb E m(I)\gg k$, proving the required comparison in that case.

## Why a fixed change in sample size costs little

Assume now $G=o(k)$. Put $t=(G/k)^{3/4}$. For every $s$ between two fixed positive multiples of $r$ let $`I=I_s`$. We claim that the mean codimension of the minimizing lattice at $t$ on $I$ is $o(G)$.

On the active sites its mean codimension is $O(G/\ln(1/t))$ by [the active-coordinate bound (5)](encoding-low-cost-row-masks-at-every-prime.md#the-lattice-comparison), since $`\mathbb E C_t(I)\le G(s)\ll G`$. For any specified site force it into an independent mask of rate $s/a$ with integer $a\ge1$. Its expected marginal cost at $t$ is at most

~~~math
                     \frac{2aG(s/a)}{ns}\ll \frac{aG}{k}.
~~~

Indeed keep only the longer side of the site, increasing its marginal by submodularity. This endpoint marginal is no larger in expectation than that at any shorter length by translation. Their sum multiplied by $s/a$ telescopes to the mean cost at $t$ on that interval, at most $G(s/a)$. This is the [forced-site argument (3)–(4)](the-peak-split-deficit-with-a-single-logarithm.md#inactivity-and-the-square-of-one-diagonal-entry) with the **sampled** cost in place of the full cost.

Inactivity costs $t$ at that site. Choose $a=\lfloor ckt/G\rfloor$ with $c>0$ sufficiently small. The probability of inactivity is at most $1/2$. The union of $a$ such independent masks couples inside the forced mask of rate $s$. By nesting, inactivity in the latter requires inactivity in all of them. Thus the expected number of inactive sites in $`I_s`$ is at most

~~~math
                 ns\,2^{-a}\ll k\exp(-c'(k/G)^{1/4})=o(G).
~~~

This proves the codimension claim. Using the minimizing lattice at $t$ as candidate at $v$ shows

~~~math
                     \mathbb E C_t(I_s)=G(s)+o(G).                  \tag{7}
~~~

Differentiate the finite product probabilities. Then $s G'(s)$ is the expected sum over present sites of their individual deletion costs at $v$. For a site active at $t$, this loss is at most $`-\frac12\ln(1-p_i)`$ by [the deletion inequality (7)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#one-deletion-and-its-cost), since $2t\le v$. Here $`p_i`$ is the diagonal of the complementary projection at $t$, at most $2t$. These contributions sum to at most a constant times the active codimension. Each inactive site costs at most $v$. Thus $sG'(s)=o(G)$ uniformly on the stated range, proving $G(\lambda r)=G+o(G)$ by integration.

For the lower bound on negative log peak use $`-\ln m(I)\ge(1-o(1))C_t(I)`$ by [the low-threshold Fourier estimate (4)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#a-low-threshold-for-arbitrary-lists). Taking expectations of the exponentials via (6) and (7) gives

~~~math
                     -\ln\mathbb E m(I)\ge G-o(G)
~~~

since $kt^2=o(G)$. Conversely $`-\ln c(I)\le C_t(I)+(\ln2)\mathop{\mathrm{codim}} M_t(I)`$ by [the collision comparison](../2026-12-20/a-sharp-lattice-upper-bound-for-ordinary-binary-collision-entropy.md#any-list-in-an-abelian-group). Take means and use Jensen. This proves (4), including the comparison for $`A_k`$ by (3). The two regimes exhaust the possibilities by passing to subsequences.

## Returning to one coefficient

Resample the bits of an arbitrary center on $`I_{2r}`$. Its probability of reaching any target $y$ is at most $`\mathbb E m(I_{2r})`$. The event of exactly $k$ actual changes has probability $`\Pr(\mathop{\mathrm{Bin}}(n,r)=k)\gg k^{-1/2}`$ by Stirling, and conditional on it the changed set is uniform. Therefore

~~~math
       \max_{X,y}d_k(X,y)\ll\sqrt k\,\mathbb E m(I_{2r}).             \tag{8}
~~~

This proves the upper bound on fractions in (1), as well as the converse since $G\gg k$ implies an exponentially small upper bound.

For the lower bound assume $G=o(k)$ and choose a fresh mask $`I=I_{256r}`$. With probability tending to one this mask satisfies

~~~math
    128k\le |I|\le512k,\qquad
     C_t(I)\le G+o(G),\qquad \mathop{\mathrm{codim}}M_t(I)=o(G).
~~~

Use binomial concentration, (6)–(7) and Markov on the codimension. Fix such a mask. On its bits color each word by both its reading and its number of ones. Except for a fraction at most $e^{-aG+o(G)}$ the colors of uniform words have density at least $e^{-(1+2a)G}$, for every fixed $a>0$.

Indeed apply the [projected ball count](the-sharp-threshold-at-half-the-rows.md#exponentially-few-words-in-small-fibers) to $`M_t(I)`$ with squared radius $aG$. This count uses only log determinant at most $G+o(G)$ and codimension $o(G)$. Outside the ball the probability is at most $e^{-aG+o(G)}$. Inside it the number of colors is at most $`(|I|+1)e^{G+o(G)}=e^{G+o(G)}`$, by (4).

Let $T$ flip a uniform $k$-subset in this mask. Since $k$ is even, [the Krawtchouk bound](../2026-12-16/packing-balanced-collisions-of-one-prescribed-sparse-arity.md#the-negative-spectrum-at-sparse-even-distances) gives

~~~math
              \lambda_{\min}(T)\ge
                -\left(2e^{9/8}\sqrt{k/|I|}\right)^k
                \ge-e^{-c_0 k}
~~~

for an absolute $`c_0>0`$. For a color class $U$ of density at least $e^{-(1+2a)G}$, let $\beta$ be the density in the whole mask cube of its points at which $`T\mathbf1_U\lt e^{-(1+3a)G}`$. Applying the quadratic form to the indicator of those points gives

~~~math
              \beta^2-\beta e^{-c_0 k}\le\beta e^{-(1+3a)G}.
~~~

The relative fraction in $U$ is at most $e^{-aG+o(G)}$. Summing over the colors shows that at all but an exponentially small fraction of centers the mask admits a fraction at least $e^{-(1+3a)G}$ of successful flips preserving the reading and weight.

Now average over the masks. The probability over $X$ that bad centers occur on more than a quarter of all masks satisfying the three displayed bounds, under their conditional law, is at most $e^{-aG+o(G)}$ by Markov. For every other $X$ at least half of the **unconditional** mask probability gives the lower bound for large $k$. Choosing first the mask and then a uniform $k$-set in it gives a uniform $k$-set by symmetry, with a fresh uniform $k$-set used if the mask has fewer than $k$ sites. Therefore

~~~math
                 d_k^{\rm bal}(X)\ge\tfrac12 e^{-(1+3a)G}
~~~

at all those centers. Taking $a$ sufficiently small proves (1).

## The range of the inversion in terms of distinct sums

Let $R$ be the largest number of sites on which all subset sums are distinct. We have

~~~math
   \boxed{\displaystyle
       c\min(k,R)\le A_k\le
          \min\{2k,\ R(1+\ln(1+2k/R))\}.}                          \tag{9}
~~~

In particular the hypothesis of (1) is **equivalent** to $R=o(k)$. The conclusion about a subexponential loss at a single distance therefore characterizes the same regime without any averaging.

To prove the upper bound, on any set of $m$ sites the [shattering bound](../2026-12-20/a-sharp-transition-for-the-largest-fourier-coefficient-on-the-prime-cycle.md#the-upper-estimate-under-uniform-growth) bounds the number of readings by $`\sum_{i\le R}\binom mi\le(e(1+m/R))^R`$. Indeed the family of lexicographically first representatives cannot shatter a set supporting an equality of distinct sums. The bound on the binomial sum follows by weighting each term by $(R/(R+m))^i$. Use (3), negative log collision at most log support, and Jensen twice. The alternative $2k$ uses just the bound $2^m$ on support.

For the lower bound, [the arbitrary-center estimate (4)](exact-hamming-distances-inside-every-large-set-of-equal-words.md#the-upper-bound-for-arbitrary-centers) and $\binom nj\ge(n/j)^j$ give

~~~math
                 \max_{X,y}d_j(X,y)\le(C_0 j/R)^{j/2}.
~~~

For $`k\le c_1 R`$ with small absolute $`c_1>0`$ this is exponentially small in $k$ throughout $k/2\le j\le2k$. The binomial weight outside this range is also exponentially small by Chernoff. For larger $k$ use monotonicity of $`A_k`$ through $n/2$ by (3) and contraction under convolution, comparing with $`\lfloor c_1 R\rfloor`$. Here $R\to\infty$ by the full support lower bound and the shattering inequality. This proves (9).

By (8) and $m(I)^2\le c(I)$ we also have

~~~math
              -\ln\max_{X,y}d_k(X,y)
                        \ge A_k/2-O(\ln(k+1)).
~~~

Thus for $k\asymp u$ the [dissociated set lower bound (1)](a-short-prefix-at-large-thresholds-and-the-size-of-a-dissociated-set.md) can further improve (2). For example, if $g\to0$ and $g\le(\ln n)^{-a}$ at fixed $a>0$, both quantities on its left are

~~~math
                    \gg_a \frac{u}{\sqrt{L\ln(2+L)}} .
~~~

Indeed log support lies between $u$ and $O(u)$ by the binary comparison. The proposed constant-fraction bound at $k\asymp u$ is equivalent by (4) and (9) to $R\gg u$.

## The estimate at the full collision scale

As $g\to0$, the binary comparison gives $b\to0$ and $B\sim u$ by the [full interval comparison](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md). Equivalently, at threshold $\sqrt b$ the full interval has codimension $`O(B/L_b)`$, so $`C_{\sqrt b}(n)=B+o(B)`$ and the same two bounds as after (7) give $u=B+o(B)$.

When $G=o(k)$, equations (4), (5) and (8) prove (2), since $`L_b=L+o(1)`$ and $\ln(kL/u)\to\infty$. When $G\gg k$, both quantities on the left of (2) are $\gg k$, whereas its right side divided by $k$ tends to zero as $\ln(kL/u)/(kL/u)$. This proves (2). If $\ln(n/k)=o(L)$, then $k/u\to\infty$, so $G\le B=o(k)$ and (5) gives $G\sim u$.

In particular for $k\asymp u$, a sequence of single centers and targets with $`d_k(X,y)\ge e^{-o(u)}`$ would force $G=o(u)$. It would also force almost every center to have this many returns on the logarithmic scale while preserving weight. The unresolved improvement at this scale is to prove $G\gg u$ for eligible powers when $k\asymp u$. Even this would still be short of proving $u\gg n$.
