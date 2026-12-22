# Tilting towards an observed position in the prediction test

A change from almost no information to almost perfect prediction requires the number of extra comparisons to dominate the fluctuations in the number of repeated positions. We prove this by merging singleton positions in a random list. A second argument allows any positions with sufficiently ambiguous translations to play the role of the repeated positions.

## A lower bound on the number of new comparisons

Use the [one-bit prediction experiment](predicting-one-bit-after-a-few-more-pair-comparisons.md#the-finite-question) with $m\ge16$, $m\le k\le 2m$, and allow any integer $1\le h\le m/4$ extra disjoint comparisons. In fact the list of $n$ weights can be arbitrary in a finite abelian group. All draws are independent and uniform on the list. Put

~~~math
       \delta=\tfrac12-e_0+e_1,\qquad
       u=k+1-2h.
~~~

There are $u$ untouched bits, including the target. With absolute constants,

~~~math
       \boxed{\displaystyle
          \delta\ge c\exp\left[-C\min\left\{h,\frac{h^2n}{k^2}\right\}\right].}       \tag{1}
~~~

In particular $\delta\to0$ implies $h\sqrt n/k\to\infty$. If in addition $h=o(k^2/n)$, we obtain the constant in the following necessary bound,

~~~math
       \boxed{\displaystyle
             h\ge (1-o(1))\frac{k}{\sqrt n}\sqrt{\ln(1/\delta)}.}                  \tag{2}
~~~

At the failure inputs of the [moving half-bit argument](following-the-half-bit-transition-while-replacing-ordinary-weights.md#bounding-the-maximum-under-failure) one may take $k\asymp m\asymp nH$ and $nH^3\to\infty$, with $H$ the log Mahler measure tending to zero. Then $h=O(\sqrt m)$ satisfies $h=o(k^2/n)$. The possible width $o(\sqrt m)$ of a near-maximal change must still be at least of order $\sqrt{mH\ln(1/\delta)}$. This leaves the fixed positive margin at $h=\lfloor\sqrt m\rfloor$ open.

## An entropy difference on a fixed list

All entropies are in bits. Condition on the drawn positions and the outcomes of the initial $m$ comparisons, before observing the sum. Let $`C_0`$ be the entropy of the total under this conditioning and $`C_1`$ its entropy with the extra $h$ outcomes given, averaged over those outcomes. Then

~~~math
                    0\le C_0-C_1\le h.
~~~

For each untouched slot $s$, let $`I_j(s)`$ be the information on its bit from the total under observation $j$, using the same conditioning and averaging convention. It equals the difference of the corresponding entropies with and without that slot, since the bit is independent of all comparison outcomes. Write

~~~math
           b_s=I_0(s)+1-I_1(s),\qquad
           \Delta=1-2e_0+h_2(e_1)
                       \le 2\delta+h_2(\delta),
~~~

where $`h_2`$ is binary entropy. We have $`0\le b_s\le1`$ by data processing, and $`\mathbb E b_s\le\Delta`$ by exchangeability, since binary entropy is at least twice the smaller mass and is concave. Also

~~~math
              \delta\ge e_1\ge \tfrac14(1-e^{-(u-1)/n}).                            \tag{3}
~~~

Indeed an identical untouched weight makes the two bits interchangeable, giving error at least $1/4$ even with the other bits known.

If the position in $s$ is changed to a copy of the position of a different untouched slot, the new $`I_1(s)`$ is at most $1/2$ by interchangeability, also when the weight has order two or is zero. The new $`I_0(s)`$ is nonnegative. Subtracting the common entropies with $s$ omitted proves

~~~math
          (C_0-C_1)_{\rm new}-(C_0-C_1)_{\rm old}\ \ge\ \tfrac12-b_s.               \tag{4}
~~~

Thus a near-maximal change in the prediction error forces a cost close to half a bit for each such identification.

## The probability that a set of differences escapes all comparisons

Here we first prove the $h$ part of (1). By exchangeability we may choose the extra comparisons by a uniform matching of size $h$ on the $k$ slots other than the target and the initial pairs. Sample two independent words given the positions, initial comparisons and total. Their target bits disagree with probability at least $`e_0`$, since $2p(1-p)\ge\min(p,1-p)$. If they disagree and give the same answers to all the extra comparisons, at least one word is predicted incorrectly. Both words have the correct marginal law.

For any disagreement set on the $k$ slots, the answers coincide if no edge crosses its boundary. With $K$ remaining slots, $t$ of them in the set, the chance of success on the next edge is

~~~math
     \frac{t(t-1)+(K-t)(K-t-1)}{K(K-1)}
               \ge \tfrac12\left(1-\frac1{K-1}\right).
~~~

Since $h\le k/4$, multiplication gives $`2e_1\ge e_0\,2^{-h}\exp(-O(h/k))`$. Thus $\delta\gg 2^{-h}$.

There is a stronger restriction on the arithmetic of a near-maximal change in groups with injective doubling. Compress the initial pairs to single bits on signed weights. On the event of disagreement at the target, let $T$ be the number of the other $k$ slots in the **primitive block of the target**. To define this block use the [independent orientations of a uniform zero signing](../2026-12-13/primitive-switches-preserve-the-binary-fiber-marginals.md#a-uniform-signing-is-a-mixture-of-independent-flips) on the disagreement of the two compressed words. Given its support and all common bits the signed difference is uniform among zero signings there. Indeed the two sums have fixed total, and doubling is injective. Sample the partition in the cited mixture, so that conditional on it the primitive blocks have independent fair orientations. A primitive block is a signed zero sum with no nonempty proper zero subsum.

Replace the second word by the first on all the other disagreement blocks. This preserves its marginal law by reversing independent fair orientations, and preserves target disagreement. If there is no target disagreement, simply keep both words. With $`P_{k,h}(t)`$ the probability a uniform matching has no edge across the boundary of a fixed $t$-set, the same prediction argument now gives, for $`e_0>0`$,

~~~math
           e_0\,\mathbb E[P_{k,h}(T)\mid\text{target disagreement}]
                     \le 2e_1 .
~~~

For $h=O(\sqrt k)$ and $\delta\to0$, this forces, with conditional probability tending to one for every fixed $\epsilon>0$,

~~~math
       h\left[-\ln\left((T/k)^2+(1-T/k)^2\right)\right]
                         \ge (1-\epsilon)\ln(1/\delta).
~~~

In fact the remaining fraction in the set changes from $T/k$ by $O(j/k)$ after $j$ edges. Since $v^2+(1-v)^2\ge1/2$, the log of the next success probability differs from $\ln((T/k)^2+(1-T/k)^2)$ by $O((j+1)/k)$ uniformly over successful histories. The total log error is $O(h^2/k)=O(1)$. The stated conclusion follows by Markov's inequality. In particular $\min(T,k-T)\gg (k/h)\ln(1/\delta)$ with high conditional probability. The support requirement concerns a single indecomposable signed relation on the compressed list.

## Merging two singletons

We prove (1) on sequences with $\delta\to0$, $k\to\infty$ and $h=o(k)$. This suffices for absolute constants. Otherwise a countersequence to (1) would have

~~~math
          \frac{\ln(1/\delta)}{1+\min(h,h^2n/k^2)}\longrightarrow\infty .
~~~

Then $\delta\to0$, hence $k/n\to0$ by (3). Since $\delta\gg 2^{-h}$, this forces $h\to\infty$ and $hn/k^2\to0$, which imply the stated restrictions.

Among the $u$ untouched slots expose the slots and positions of every occupancy class of size at least three. Write $U$ for the number of remaining slots and $q$ for the number of positions still available. The expected fraction of exposed slots is $O((u/n)^2)$ by a union bound over two other slots. Fix an exposure with $U=(1-o(1))u$, $q=(1-o(1))n$, and

~~~math
            \mathbb E\left[\frac1u\sum_s b_s\ \middle|\ \text{exposure}\right]
                                \le 2\Delta .
~~~

Such a choice exists by Markov's inequality. Only the untouched slots were involved in the exposure.

On the remaining slots let $D$ count the positions occurring twice. Each other occupied position occurs once. The conditional probabilities $`p_d=\Pr(D=d)`$ satisfy

~~~math
 p_d\ \propto\ \frac{U!}{2^d d!(U-2d)!}(q)_{U-d},\qquad
 \frac{p_{d+1}}{p_d}=\frac{A(d)}{d+1},\qquad
 A(d)=\frac{(U-2d)(U-2d-1)}{2(q-U+d+1)} ,                           \tag{5}
~~~

with falling factorials and $0\le d\le\lfloor U/2\rfloor$, the ratio used only below the endpoint. Indeed choose the partition into singles and doubles and assign distinct positions to its classes.

Given $D=d$, identify a uniformly chosen singleton with a uniformly chosen different singleton. The resulting law is exactly the law at $d+1$. It is invariant under permutations of the remaining slots and of the available positions, which act transitively on lists with the new counts. The untouched slots are independent of the other positions and initial comparisons. Thus if $`g_d`$ is the conditional mean of $`C_0-C_1`$ and $`b_d^*`$ the conditional mean of $`b_s`$ at a uniform singleton, then (4) gives

~~~math
            g_{d+1}-g_d\ge\tfrac12-b_d^* .
~~~

In particular for each integer interval $I$ of transition indices in $[0,U/4]$,

~~~math
            \sum_{d\in I} b_d^*\ge |I|/2-h,\qquad
            \sum_{d\in I}p_d b_d^*\le 6\Delta .                     \tag{6}
~~~

The second bound uses the chosen exposure and $(U-2d)/u\ge1/3$.

## The cost of moving away from the mode

Put $\lambda=U^2/(2q)\sim k^2/(2n)$. Let $a$ be a mode in (5) where $A(a)\le a+1$, and $A(a-1)\ge a$ if $a>0$. Since $A$ decreases we have $a\le 2\lambda=o(U)$ for large inputs. We use

~~~math
 \begin{aligned}
       p_a&\gg (1+\lambda)^{-1/2},
       \\ p_{a+j}&\ge p_a\exp[-Cj\ln(1+j/\lambda)]
                     \qquad (1\le j,\ a+j\le U/4).
 \end{aligned} \tag{7}
~~~

For the first estimate, the ratios to the right of $a$ are at most the corresponding Poisson ratios with mean $a+1$. The ratios going left are at most the corresponding leftward ratios for mean $a$ when $a>0$. The Poisson probabilities at $a$ in both comparisons are $\gg(1+a)^{-1/2}$ by Stirling, so summing the ratios relative to $`p_a`$ proves the bound. For the second estimate, on $[0,U/4]$ we have $A(d)\asymp\lambda$ and $`|A'(d)|\ll\lambda/U`$. Thus

~~~math
         \frac{a+i+1}{A(a+i)}\le 1+C(i+1)/\lambda
                  \qquad(i\ge0,\ a+i\le U/4)
~~~

by the mode inequalities, also for $a=0$. Taking products gives (7).

Apply (6) to $J=4h+\lceil\sqrt\lambda\rceil$ successive indices starting at $a$. They lie below $U/4$ eventually. The minimum probability in (7) gives

~~~math
      \Delta\gg\frac{J}{\sqrt{1+\lambda}}
                       \exp[-C J\ln(1+J/\lambda)].
~~~

The prefactor is bounded below. For $h\le\sqrt\lambda$ the exponent is bounded, and otherwise its absolute value is $O(h\ln(1+h/\lambda))$. Since $\Delta\ll\sqrt\delta$ and $h\ln(1+h/\lambda)\le h^2/\lambda$, combining with $\delta\gg 2^{-h}$ proves (1).

To obtain (2), suppose $h=o(k^2/n)$ and $\delta\to0$. Then $\lambda\to\infty$, $h=o(\lambda)$ and $h/\sqrt\lambda\to\infty$ by (1). We have $a\sim\lambda$ by (5) and the mode inequalities. Uniformly for $`|j|\le 2h`$,

~~~math
        \ln(p_a/p_{a+j})\le (1+o(1))\,\frac{|j|(|j|+1)}{2\lambda}.
~~~

Indeed for the $i$-th rightward step, $i\ge1$, the numerator of the inverse probability ratio exceeds its denominator by $a+i-A(a+i-1)\le i(1+O(\lambda/U))$. For the $i$-th leftward step the corresponding difference is $A(a-i)-(a-i+1)\le i(1+O(\lambda/U))$. All these denominators are $(1+o(1))\lambda$.

Use (6) from $a-J$ to $a+J-1$ with $J=\lceil(1+\epsilon)h\rceil$, for fixed $`0<\epsilon<1/2`$. The unweighted sum is at least $\epsilon h$, so

~~~math
            \Delta\gg \frac{\epsilon h}{\sqrt\lambda}
                 \exp\left[-(1+o(1))\frac{(1+\epsilon)^2 h^2}{2\lambda}\right].
~~~

Now $\ln(1/\Delta)\ge (1-o(1))\ln(1/\delta)$ since $`\Delta\le 2\delta+h_2(\delta)`$. Letting $\epsilon$ decrease to zero gives (2).

## More general anchors

The same entropy difference can test any collection of directions with a loss of information on a smaller list. Reserve $`1\le r<u`$ of the untouched slots. Write $\mathcal F$ for all other positions and the initial $m$ comparison outcomes. Omit the reserved slots and test a fresh fair bit in each direction $`y_i`$, with the total and all the comparisons observed. Let $`w_i^*`$ be its conditional entropy at fixed $\mathcal F$, averaging over the extra comparison outcomes as well as the total. Choose any $\mathcal F$-measurable $`0\le w_i\le w_i^*`$. Put

~~~math
        \bar w=\frac1n\sum_i w_i,\quad
        v^2=\frac1n\sum_i w_i^2,\quad
        V=\mathbb E v,\quad Z=\mathbb E(\bar w/v)^2 ,
~~~

using zero for the ratio when $v=0$. For every $R>0$ such that $R\bar w/v\le\sqrt r$ almost surely,

~~~math
       \boxed{\displaystyle V\le \frac{h}{R\sqrt r}
                        +e^{R^2/2}\sqrt{Z\Delta}.}                   \tag{8}
~~~

Indeed, conditional on $\mathcal F$ change the sampling law in each of the $r$ slots independently to

~~~math
        \nu_t(i)=\frac1n\left(1+\frac{t(w_i-\bar w)}{\sqrt r\,v}\right)
                    \quad (0\le t\le R)
~~~

when $v>0$, leaving it uniform otherwise. The hypothesis ensures nonnegativity. This changes no bit laws or comparison outcomes. The conditional likelihood ratio of the other $r-1$ reserved positions with respect to their original law has second moment at most $(1+t^2/r)^{r-1}\le e^{t^2}$.

Differentiate the mean of $`C_0-C_1`$ under this change. By symmetry it suffices to differentiate in one reserved slot $s$ and multiply by $r$. Write $`b_s(i)`$ for $`b_s`$ when this position is set to $i$, keeping the other positions fixed. Removing $s$ contributes a constant in $i$ and $`I_0(s)-I_1(s)=b_s(i)-1`$. Thus the derivative is

~~~math
        \sqrt r\,\mathbb E_t\left[
                \frac1{nv}\sum_i (w_i-\bar w)b_s(i)\right] .
~~~

By adding independent noise from the other reserved slots, $`1-I_1(s)\ge w_i^*`$ when the test direction is $`y_i`$. Thus the uncentered product contributes at least $\mathbb E v=V$ inside the brackets. For the subtracted part use Cauchy–Schwarz under the original law, with the likelihood ratio multiplied by $\bar w/v$ in one factor. The second moment of $`n^{-1}\sum_i b_s(i)`$ is at most $\Delta$ since it lies in $[0,1]$ and its original mean is at most $\Delta$. The subtracted part is at most $e^{t^2/2}\sqrt{Z\Delta}$. Integrating and using the range $[0,h]$ proves (8).

For example suppose with probability $\eta>0$ at least $l\ge1$ positions have $`w_i^*\ge z>0`$. Put $\pi=l/n$, select exactly $l$ of these positions on that event, take $`w_i=z`$ there and set all other weights to zero. Then

~~~math
        h\ge R\sqrt{r\pi}\left(z\eta-e^{R^2/2}\sqrt{\eta\Delta}\right)
                  \qquad (0\lt R\le\sqrt{r/\pi}).                      \tag{9}
~~~

One way to certify this event uses signed representations on the smaller list of untouched weights and the $m$ signed pairs given by the initial comparisons. A representation is a sum of selected weights with signs $\pm1$. If $`y_i`$ has $D$ such representations on pairwise disjoint nonempty supports of size at most $L$, one may use

~~~math
           z=\max\left\{\tfrac12\big(1-(1-2^{1-L})^D\big),
                              1-\sqrt{\frac{2^L}{D+1}}\right\}.     \tag{10}
~~~

On each support choose two opposite bit patterns whose sums differ by $`y_i`$. Reveal whether the sampled pattern belongs to this pair, and reveal the pattern itself if it does not. The number $K$ of retained pairs stochastically dominates a binomial of parameters $D,2^{1-L}$. Conditional on this disclosure there remain $K$ independent fair bits contributing $`y_i`$ each up to translation. The conditional entropy of the test bit is at least the overlap of the noise with its translate by $`y_i`$, by the binary entropy inequality. By convolution and reduction this overlap is at least that of a binomial of parameters $K,1/2$ on the integers with its unit translate. This is one minus its largest atom by unimodality. Removing the disclosure can only increase conditional entropy.

For $K\ge1$ the largest atom is at most $1/2$, giving the first estimate. For all $K\ge0$ it is at most $\sqrt{2/(K+1)}$, by the elementary bound $\binom{2j}{j}4^{-j}\le1/\sqrt{j+1}$ from successive ratios and convolution for the odd case. The binomial comparison gives $\mathbb E[1/(K+1)]\le 2^{L-1}/(D+1)$ by integrating its generating function from zero to one. Cauchy–Schwarz gives the second estimate.

These estimates require no independence between the different directions $`y_i`$. The disjoint supports in (10) are only required for the representations of one direction at a time. An obstruction at the full square-root scale would need additional control of the available directions or of the size of the prediction errors.
