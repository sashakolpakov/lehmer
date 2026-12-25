# The cube root of the number of four-signing relations

## A test without reciprocal weights

For every list $I$ of $m$ positions from $[0,n)$, count the balanced signings for which the signed powers of $x$ sum to zero modulo the $n$-bit prime $p$. Write $`N_I`$ for the count and $`E_I`$ for the number of ordered quadruples of these signings whose product is $+1$ at every slot. Assume $x$ has order at least $n$. Use all $n^m$ ordered lists with replacement, with $m$ even. Put

~~~math
             R_m=\frac{\sum_I \sqrt[3]{E_I}}{\sum_I N_I},
                   \qquad S=\ln\left|\sum_{i\lt n}\{0,x^i\}\right|.
~~~

Always $`R_m\le1`$ since three signings determine the fourth.

**Theorem.** The following alternative holds.

* Under uniform exponential growth, $`R_m^{3/m}\to1`$ for every sequence with $m\to\infty$ and $m=o(n)$.
* Under failure of uniform exponential growth, take retained minimizing inputs and $m=2\lfloor3S/2\rfloor$. Then $m\to\infty$, $m=o(n)$ and

~~~math
                         \boxed{R_m^{3/m}\longrightarrow 3/4.}       \tag{1}
~~~

Thus to prove uniform growth it suffices to bound this root away from $3/4$ on the high side at sparse lengths. For example, any fixed lower bound strictly between $3/4$ and one for all sufficiently large $m$ with sufficiently small $m/n$ would work. The test contains no chosen set of residues, threshold on individual lists or reference to $S$.

The first assertion follows from [the finite pairing bound (2)](a-test-using-four-signings-of-the-same-list.md#a-single-probability-in-the-prime-cycle) since $`R_m\ge P_m`$ there. We prove (1) as part of an exact moment formula.

## A maximum over four numbers

Use the [retained bands and minimizing lift](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) under failure. Suppose $m/S\to t\ge2$ with $t$ fixed. For $`0<\theta\le1/3`$, define

~~~math
     R_{m,\theta}=\frac{\sum_{I:N_I>0} N_I^{1-3\theta} E_I^\theta}
                           {\sum_I N_I},
                  \qquad b_j=(j/4)^\theta,\quad j=1,2,3,4 .
~~~

This is the $\theta$-moment of $`E_I/N_I^3`$ for lists drawn proportionally to $`N_I`$. In particular $`R_{m,1/3}=R_m`$. Then

~~~math
 \boxed{\displaystyle
    \lim\frac{\ln R_{m,\theta}}{S}
        =\max_{\substack{x_j\ge0\\ \sum_j x_j=1}}
           \left\{t\ln\left(\sum_{j=1}^4 x_j b_j\right)
                      -\theta\sum_{j=1}^4 x_j(j-3)\right\}.}          \tag{2}
~~~

At most two adjacent $`x_j`$ need be positive. In particular $`x_3=1`$ maximizes when

~~~math
        \frac{\theta}{1-(2/3)^\theta}
                 \le t\le \frac{\theta}{(4/3)^\theta-1}.              \tag{3}
~~~

In this interval the limit in (2) is $t\theta\ln(3/4)$. At $\theta=1/3$, $t=3$ is strictly inside (3), proving (1). The interval follows by testing the two adjacent one-sided derivatives, using strict concavity of $j^\theta$. These derivatives suffice by concavity of the objective.

### The upper bound

Give $I$ probability proportional to $`N_I^{1-3\theta}E_I^\theta`$ on $`N_I>0`$. Given $I$, take a uniform returning balanced signing and independently a uniform quadruple counted by $`E_I`$. Write $X,W$ respectively for these signed words, each including the positions. The log numerator in (2) is exactly

~~~math
             (1-3\theta)\mathsf H(X)+\theta\mathsf H(W)
                            +2\theta\mathsf H(I).                     \tag{4}
~~~

Indeed subtracting $\mathsf H(I)$ leaves the expected log of the weight. We have $\mathsf H(I)\ge m\ln n-O(S)$. For the lower bound on the log numerator use $`E_I\ge N_I^2`$ and $`N_I\le2^m`$, so it is at least $`\ln\sum_I N_I-\theta m\ln2`$. Here $`\ln\sum_I N_I=m\ln(2n)-S+o(S)`$ by the [return exponent](what-a-partial-word-reveals-about-a-return.md#reading-a-list-of-actual-powers) and the central binomial coefficient. The log of any one weight is $O(m)$, as required.

Apply the [short block proof of (3)](the-threshold-for-intersections-of-zero-subrelation-sums.md#what-a-short-block-costs) to the joint word with all five signs. Use a common prefix $A$ and active tuple sets. In estimating each projected word in (4), record the full prefix at extra cost $o(S)$ and use the projected conditional letter entropy. The subtracted block entropy bound still uses the **full** letters with the projected value function. Indeed the projected suffix and full prefix determine the block sum for $X$ or $W$, and the same Poisson comparison uses the full block divergence. For $I$ use just subadditivity. The proof needs only the lower entropy bound $m\ln n-O(S)$ to choose the block. Here we keep the actual conditional position law $\nu$ in the entropy estimates.

At each site $i$ let $`j_i`$ count the occupied antipodal pairs among the four possible lines for an active quadruple. Put $`j_i=0`$ at inactive sites. Representatives of the lines are $(1,a,b,ab)$ for $a,b=\pm1$. They are orthogonal. The charge for $W$ at the site is therefore $`sj_i`$, and for $X$ it is $s$ at an active site. Given the position, the active sign choices for $X$ and $W$ number at most $2$ and $`2j_i`$ respectively. Consequently (4) is bounded by the expectation over $A$ of

~~~math
 m\left(\mathsf H(\nu)+\sum_{i:j_i>0}\nu_i\ln(2 b_{j_i})\right)
              -s\sum_{i:j_i>0}(1+\theta(j_i-3))+o(S).               \tag{5}
~~~

The ignored letters have total mass $o(1)$, costing $o(1)$ in conditional sign entropy. For the position term give inactive sites weight one, so the log term in (5) there is zero. Their total probability is $o(1)$ even if their number is large. One may replace their weights by a sufficiently slowly vanishing positive number at cost $o(1)$ in the parentheses. The entropy bound by the log sum of weights gives $`\ln(2n)+\ln(\sum_j x_j b_j+o(1))`$ there, with $`x_j`$ the fraction of sites of type $j>0$.

Subtract the log denominator of (2) and maximize, provisionally allowing $`\sum_j x_j\le1`$. The resulting objective is

~~~math
             1+t\ln D-\sum_j x_j(1+\theta(j-3)),\qquad
                       D=\sum_j x_j b_j .
~~~

The maximum stays away from $D=0$. Increasing $`x_4`$ when the total is below one strictly improves the objective since $t/D>1+\theta$. This proves the upper bound in (2).

### Allocating the positions

At a maximizer the active indices $j$ maximize $`t b_j/D-\theta j`$. By strict concavity they are consecutive with at most two present. Index one cannot occur. Otherwise $`D\le b_2`$ and the score of two exceeds that of one since $2(1-2^{-\theta})>\theta$ on $`0<\theta\le1/3`$. Put

~~~math
                   y_j=x_j b_j/D,\qquad t_j=t b_j/D
~~~

for the active indices. Comparing each with its predecessor gives

~~~math
        t_j\ge \frac{\theta}{1-((j-1)/j)^\theta}
                         \ge\frac1{\ln(j/(j-1))}.                    \tag{6}
~~~

Reserve disjoint consecutive intervals of lengths $`n_j=x_j n+O(1)`$ partitioning $[0,n)$. Allocate even numbers $`m_j=y_j m+O(1)`$ with sum $m$. With $H=\ln M(\alpha)\sim S/n$ at the fitted unit put $`S_j=n_j H`$. We have $`m_j/S_j\to t_j`$ and $`d\ln(6n)=o(S_j)`$ for its degree $d$. The estimates for these intervals will be at the unit, with the standard exact transfer back to the prime by the norm bound.

### Combining the intervals

On each active interval independently take $`m_j`$ positions with probability proportional to their count $N^{(j)}$ of returning balanced signings. Write $`I_j`$ for the positions and $E^{(j)}$ for their quadruple count. We claim

~~~math
 \begin{aligned}
          \mathsf H(I_j)&=m_j\ln n_j-o(S),
       \\ \mathbb E\ln N^{(j)}&=m_j\ln2-S_j+o(S),
       \\ \mathbb E\ln E^{(j)}&\ge m_j\ln(2j)-jS_j-o(S).
 \end{aligned}                                                       \tag{7}
~~~

The first two are [the signing and position estimates (10)](a-test-using-four-signings-of-the-same-list.md#the-four-possible-ranks) on this interval. Their proofs use only $`t_j>1/\ln2`$, given by strictness of the second inequality in (6), and the unit estimates at this length. Indeed translating an interval multiplies every reading by a nonzero scalar, and the [short block argument](the-threshold-for-intersections-of-zero-subrelation-sums.md#what-a-short-block-costs) requires only the degree and log measure conditions already verified. The last bound for $j=2,4$ follows from $E^{(j)}\ge (N^{(j)})^2$ and $`E^{(j)}\ge (N^{(j)})^4/2^{m_j}`$ respectively.

For $j=3$ the [weighted pair inequality (11)](a-test-using-four-signings-of-the-same-list.md#a-weighted-count-of-pairs) gives the last line since $`1/t_j\le\ln(3/2)`$. To check the sampling input on the shorter interval, for independent uniform positions there the [deterministic-set estimate (6)](ordinary-support-on-a-predicted-set-and-entropy-on-the-returned-positions.md#lower-bounds-inside-any-deterministic-set) applies with density $`x_j`$, sample size $`m_j`$ and price $`x_j S/m_j\to1/t_j`$. It gives the exponential upper tail above $`m_j\ln6-S_j+\epsilon S`$ at each fixed $\epsilon>0$ for the log of the quantity $F$ there. This bound in expectation transfers by the first line of (7) and $`\ln F\le m_j\ln6`$. Thus (11) gives $`\mathbb E\ln E^{(j)}\ge m_j\ln6-3S_j-o(S)`$.

Interleave the interval words uniformly, keeping their internal orders. The interleaving is determined by the positions and has entropy $m\mathsf H(y)+o(S)$, where $`\mathsf H(y)=-\sum_j y_j\ln y_j`$. Write $I$ for the full list in this construction. With $`D(y\Vert x)=\sum_j y_j\ln(y_j/x_j)`$,

~~~math
 \begin{aligned}
      \mathsf H(I)&=m\ln n-mD(y\Vert x)+o(S),
      \\ \mathbb E\ln N_I&\ge m\ln2-S-o(S),
      \\ \mathbb E\ln E_I&\ge \sum_j (m_j\ln(2j)-jS_j)-o(S).
 \end{aligned}                                                       \tag{8}
~~~

The last two follow by concatenating valid assignments from the separate intervals. The log numerator of $`R_{m,\theta}`$ is at least the entropy of this position law plus its average log weight, by nonnegative divergence. Both coefficients $1-3\theta,\theta$ are nonnegative. After subtracting the denominator the lower bound, divided by $S$, tends to

~~~math
        -tD(y\Vert x)+t\sum_j y_j\ln b_j-\theta\sum_j x_j(j-3)
                     =t\ln D-\theta\sum_j x_j(j-3).
~~~

This proves (2). In particular a calculation omitting the three-line configurations from the upper bound would give a false answer at $t=3$.
