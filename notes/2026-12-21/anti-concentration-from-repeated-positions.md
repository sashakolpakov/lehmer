# Anti-concentration from repeated positions

Use $n$ positions with values $v_1,\ldots,v_n$ in an abelian group. Draw positions independently and uniformly with replacement, and attach an independent fair bit to every draw. Write $D_s$ for the first $s$ positions, $Y_s$ for the sum of the selected values and $B_i$ for the bits. Use entropy in bits and put

~~~math
 \begin{aligned}
       F(s)&=\mathsf H(Y_s\mid D_s),\qquad g_s=F(s+1)-F(s),
       \\ P_s&=\mathsf I(B_{s+1};B_{s+2}\mid Y_{s+2},D_{s+2})
                                  =g_s-g_{s+1}.
 \end{aligned}
~~~

The last equality follows by conditioning on each of the last two bits, using exchangeability. Equivalently $g_s$ is the information about one extra fair bit $T$ in $Y_s+T v_i$, given $D_s$ and its independent uniform position $i$. In particular $P_s\ge0$ and

~~~math
                  \sum_{j=s}^{s+2t-1}P_j=g_s-g_{s+2t}.               \tag{1}
~~~

For nonzero values in a prime field the $P_s$ form a probability distribution by the [truncation identities (9)](a-sharp-half-bit-bound-for-the-ratio-of-two-collision-counts.md#what-a-pair-of-bits-would-have-to-do).

## Bounds for powers modulo a prime

Let $p$ be an odd $n$-bit prime and take the powers $1,x,\ldots,x^{n-1}$ with $x$ of order at least $n$. The estimates are uniform over $n\ge k/2$ and all these inputs as $k\to\infty$. Set

~~~math
              M_k(w)=\sum_{|s+1-k|\le w}P_s .
~~~

**Theorem.** For every fixed $0\lt a\lt(\ln2)/4$,

~~~math
   \boxed{\displaystyle
     M_k\left(\exp\left(a\frac{\ln k}{\ln\ln k}\right)\right)
                              \longrightarrow0 .}                     \tag{2}
~~~

For every fixed $a\ge0$, a quantitative bound on shorter windows is

~~~math
  M_k\big(\exp(a\sqrt{\ln k})\big)
       \le\exp\left[-\left(\frac{\sqrt{a^2+4\ln2}-a}{2}-o(1)\right)
                                    \sqrt{\ln k}\right].              \tag{3}
~~~

In particular $P_{k-1}\le\exp(-(\sqrt{\ln2}-o(1))\sqrt{\ln k})$. In (2) the window can exceed every fixed power of $\ln k$. Its width is still $k^{o(1)}$. The [criterion (10)](a-sharp-half-bit-bound-for-the-ratio-of-two-collision-counts.md#what-a-pair-of-bits-would-have-to-do) asks for a fixed saving on windows of width proportional to $k$.

The main comparison holds for arbitrary values. We add two draws at each of several positions already drawn $r$ times. After a known shift, the added bits replace a binomial variable by a slightly wider one with the same center. Forgetting **which** positions received the new pairs gives a mixture close to the old noise. At the same time the histogram after the additions is close to the histogram of genuine independent draws.

## Comparing two sample sizes

Write $L=\ln s$. Suppose $s\to\infty$, $n\ge s/3$, $1\le r=O(L)$ and $1\le t=s^{o(1)}$ are integers. For a histogram $H$ of the draws let $N_j(H)$ count positions of occupancy $j$ and put

~~~math
        \mu_j(u)=\mathbb E N_j(H_u)
              =n\binom uj n^{-j}(1-1/n)^{u-j}
~~~

for $H_u$ the histogram of $u$ independent uniform draws. Assume for a fixed $\gamma>0$ that

~~~math
             \min\{\mu_r(s),\mu_r(s+2t),\mu_{r+2}(s+2t)\}
                                                       \ge s^\gamma. \tag{4}
~~~

We will show, for some $c>0$ depending only on $\gamma$, that

~~~math
          0\le g_s-g_{s+2t}\ll s^{-c}+(r+1)t2^{-r}.                   \tag{5}
~~~

### The law of the new histogram

Start with $H_s$. If there are at least $t$ positions of occupancy exactly $r$, choose $t$ of them uniformly without replacement and increase each count by two. Call this a successful selection. On failure make any deterministic additions totaling $2t$. Denote the new histogram by $H'$.

At $u=s$ or $s+2t$, for $j=r,r+2$ the relative variance of $N_j$ is at most

~~~math
                  \frac1{\mu_j(u)}+O(j/n).
~~~

Indeed the probability that two specified distinct positions both have occupancy $j$, divided by the square of the one-position probability, is

~~~math
     \frac{(u-j)_j}{(u)_j}
       \frac{(1-2/n)^{u-2j}}{(1-1/n)^{2u-2j}}
          \le (1-1/n)^{-2j}=1+O(j/n)
~~~

with falling factorials. By (4) and Chebyshev's inequality, all three counts in (4) are within relative error $s^{-c_0}$ of their means except with probability $O(s^{-c_0})$ in their respective experiments, for some $c_0>0$ depending only on $\gamma$.

On histograms $H$ of size $u=s+2t$, the successful part of the law of $H'$ has density relative to $H_u$ given by

~~~math
  R(H)=\frac{n^{2t}((r+1)(r+2))^t}{(u)_{2t}}
       \frac{\binom{N_{r+2}(H)}t}{\binom{N_r(H)+t}t}.                 \tag{6}
~~~

In fact every choice of $t$ positions now of occupancy $r+2$ gives one preimage by decreasing their counts by two. The probability of choosing precisely these positions at the preimage is the inverse denominator in (6). The first factor is the ratio of the two multinomial probabilities.

On the typical histograms at $u$, the binomial ratio in (6) equals

~~~math
       \left(\frac{\mu_{r+2}(u)}{\mu_r(u)}\right)^t
                  \exp\big(O(t s^{-c_0}+t^2 s^{-\gamma})\big).
~~~

Here $\mu_{r+2}(u)/\mu_r(u)=(u-r)_2/((r+1)(r+2)(n-1)^2)$. Consequently $\ln R(H)$ is bounded in absolute value by

~~~math
         O\left(t s^{-c_0}+t^2s^{-\gamma}
                  +t(r+t)/s+t/n\right)=O(s^{-c_1})
~~~

for some $c_1>0$. Thus the overlap of the two histogram laws is at least $1-O(s^{-c_2})$ for some $c_2>0$, by integrating $\min(1,R)$ on the typical set. In particular the total variation distance is $O(s^{-c_2})$.

### Mixing the added pairs

For fixed $H_s$ and added locations, the sum with independent fair bits on the new list has the law prescribed by $H'$. The conditional information about $T$ depends only on the histogram and the target position, since the order of the other positions is irrelevant. Averaging this information differs from $g_{s+2t}$ by $O(s^{-c_2})$ by the previous comparison, since the information is between zero and one.

Subtract one copy of the value at each chosen position from the new sum, a translation known given the two lists. Now forget the chosen positions while retaining $H_s$ and the target position. This can only decrease the information about $T$, since the selection is independent of $T$. It remains to compare this mixture to the original observation.

Fix a typical old histogram and write $m=N_r(H_s)\ge s^\gamma/2$. The original coefficients on these $m$ positions are independent $`\mathop{\mathrm{Bin}}(r,1/2)`$ variables. The new coefficient at a chosen position has law $`\mathop{\mathrm{Bin}}(r+2,1/2)-1`$. Its mass outside the original range $[0,r]$ is $2^{-r-1}$. In that range its likelihood ratio to the old law is

~~~math
              l(j)=\frac{(r+1)(r+2)}{4(j+1)(r+1-j)}
                       \le r+2 .
~~~

Let $Z$ be the density on the original support of the mixture of the new coefficient vectors, relative to the old vector law. Under the old law,

~~~math
       \mathbb E Z=(1-2^{-r-1})^t,\qquad
       \mathbb E Z^2\le\mathbb E_{A,B}(r+2)^{|A\cap B|}
                   \le \exp((r+2)t^2/m),
~~~

where $A,B$ are independent uniform $t$-subsets of the $m$ positions. For the second moment, the expectation of $l$ is at most one and that of $l^2$ is at most $r+2$. To see the last bound, fix $A$, expand the product over $i\in A$ of $1+(r+1)1_{i\in B}$, and bound the inclusion probability of any $j$ specified positions by $(t/m)^j$.

It follows that $`\mathop{\mathrm{Var}}(Z)\le O((r+2)t^2/m+t2^{-r})`$. To keep the linear dependence on the mass outside the support, apply the same calculation after normalizing the new law at each chosen position on $[0,r]$. Then the likelihood ratio has expectation one, is at most $2(r+2)$, and the mixture has variance $O((r+2)t^2/m)$. The choice of positions remains uniform after this normalization. Cauchy–Schwarz and the discarded mass show that the total variation distance is at most

~~~math
                      O\big(t\sqrt{(r+2)/m}\big)+t2^{-r-1}.            \tag{7}
~~~

The unchanged coefficients can be included independently. Taking the sum, adding the target and observing the target position cannot increase this bound on the distance between joint laws including $T$.

Two joint laws of a bit and any observation, at total variation distance $z$, have conditional entropies of the bit differing by at most $z+h_2(z)$, where $h_2$ is binary entropy. Indeed decompose each law into the common part of weight $1-z$ and the residual part. Revealing which part was used changes conditional entropy by between zero and $h_2(z)$. On the residual part the two entropies differ by at most one. The two target bits here are both fair. Apply this bound to (7), use $m\ge s^\gamma/2$ and charge atypical old histograms at most one bit. For $t2^{-r}$ bounded below by a positive constant the trivial bound suffices. Otherwise the entropy cost from that term is $O((r+1)t2^{-r})$. This proves (5).

## Choosing the occupancy

Return to powers modulo $p$. For a given window in (2) or (3), put $w_0=\lceil w\rceil$, $s=k-1-w_0$ and $t=w_0+1$. Then $s\sim k$, $t=s^{o(1)}$ and $M_k(w)\le g_s-g_{s+2t}$ by (1).

For large $n/s$ we use a separate estimate. Write $m_x$ for the largest size of a set of positions with distinct binary sums. For any fixed prefix of $l$ draws, the [entropy loss estimate (5)](the-zeros-of-a-polynomial-counting-exact-subset-sums-at-the-square.md#counting-sets-by-the-loss-of-entropy-at-each-new-position) bounds the average conditional entropy of a new bit given its position and the new sum by $2l/m_x$. Repetitions in the prefix are allowed since its sum has entropy at most $l$. Thus the [prime bound on the number of sites](distinct-sums-after-deletions-up-to-the-logarithm-of-the-difference-alphabet.md#a-bound-at-every-prime) gives

~~~math
        g_s-g_{s+2t}\le1-g_{s+2t}
                  \ll\frac{s}{n}\left(\frac{\ln n}{\ln\ln n}\right)^3. \tag{8}
~~~

For fixed $s$ the right side decreases at large $n$.

For the remaining widths we verify (4). For $j=r,r+2$, $u=s,s+2t$ and $r=O(\ln s)$, the formula for the mean and $\binom uj\ge(u/j)^j$ give

~~~math
             \ln\mu_j(u)\ge\ln s-j\big(\ln(n/s)+\ln j\big)-O(1).       \tag{9}
~~~

Indeed $n\ge s/3$ and $(1-1/n)^u$ is bounded below.

For (2), if $n/s\ge(\ln s)^3$ then (8) tends to zero. Otherwise choose a constant $c$ with $a/\ln2\lt c\lt1/4$ and let $r=\lfloor c L/\ln L\rfloor$, $L=\ln s$. Equation (9) gives $\ln\mu_j(u)\ge(1-4c-o(1))L$. Thus (4) holds with a positive fixed $\gamma$. Since $\ln t=(a+o(1))L/\ln L$, the second term in (5) also tends to zero.

For (3) choose any fixed $b>0$ satisfying $b(a+b)\lt\ln2$. If $n/s\ge\exp(b\sqrt L)$, (8) is at most $\exp(-(b-o(1))\sqrt L)$. Otherwise choose a fixed $c$ with

~~~math
                \frac{a+b}{\ln2}\lt c\lt\frac1b
~~~

and take $r=\lfloor c\sqrt L\rfloor$. Now (9) gives $\ln\mu_j(u)\ge(1-bc-o(1))L$, and $\ln t=(a+o(1))\sqrt L$. Thus (5) gives the claimed bound with $b$ in place of the positive root of $b(a+b)=\ln2$. Letting $b$ increase to that root proves (3).

The restriction in this comparison comes from two conflicting requirements. There must be many positions of occupancy $r+2$, and the loss $t2^{-r-1}$ from the two new extreme coefficients must be small. The first requirement bounds $r$ by order $\ln k/\ln\ln k$ near the sparse transition, so this proof does not reach a fixed fraction of $k$.
