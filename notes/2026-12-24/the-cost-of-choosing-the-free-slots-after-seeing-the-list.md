# The cost of choosing the free slots after seeing the list

## A sharp exponent for a choice made on each list

For an odd prime $p$ of bit length $n$ and a multiplier $x$ of order at least $n$, take an ordered list $I$ of $m$ positions in $[0,n)$, with repetitions allowed and $m$ even. A signing returns on a set of slots $B$ if

~~~math
           \sum_{h\in B}\sigma_h=0,\qquad
           \sum_{h\in B}\sigma_h x^{I_h}=0\bmod p .
~~~

Let $`A_I`$ consist of the signings returning on the full list, $`N_I=|A_I|`$, $`M=\sum_I N_I`$ and $`\mu(I)=N_I/M`$. Equivalently, draw a uniform returning signed list and forget the signs.

Fix $0\lt\lambda\le1$ and an integer $q\ge2$. After seeing $I$ choose a returning signing $\sigma$, at most $\lambda m$ free slots and a prescribed color in $[q]$ on every other slot. Count the extensions to all slots for which $\sigma$ returns separately on each color. Empty colors are allowed. Write $`P_{q,\lambda}(I)`$ for the maximum over all the choices. When $q=2$ this is exactly

~~~math
 P_{2,\lambda}(I)=\max_{|B|\le\lambda m,\ \sigma\in A_I}
         \#\{\tau\in A_I:\tau_h=\sigma_h\ \text{for all }h\notin B\}.
~~~

Indeed, two returning signings determine a coloring by agreement and disagreement. Half the sum and half the difference give separate returns since $p$ is odd. Conversely, reversing the second color gives a returning signing. Even if some colors outside $B$ were prescribed to be the second color, all resulting signings agree outside $B$, so the maximum is unchanged.

Suppose uniform exponential growth fails. Take [minimizers on the retained bands](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands), and even $m$ with

~~~math
 S=\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|\to\infty,\qquad
 s=S/n\to0,\qquad S/m\to a\in[1,\infty).
~~~

Here $a$ is fixed and finite. Put $L=\ln2$, $J(t)=t-1-\ln t$ for $t>0$ and $`b_q=\ln q-1+1/q`$. For every fixed $0\lt b\lt\ln q$ we have

~~~math
 \boxed{\displaystyle
 \lim -\frac1{\lambda m}\ln\mu\{P_{q,\lambda}\ge e^{\lambda bm}\}
  = I_q(b)=
  \begin{cases}
    b & b\le b_q,
    \\ J\big((\ln q-b)/(q-1)\big)& b\ge b_q .
  \end{cases}}                                                    \tag{1}
~~~

In particular the rate per free slot is independent of the fraction of slots allowed. The same exponent holds if the fixed slots must all have color one. The upper bound makes no restriction on how the slots, prescribed colors or signing are chosen. The lower bound uses just two intervals of positions.

## The entropy paid by a rare event

We give the details because a union bound over sets of free slots can lose the whole exponent. Let $E$ be the event in (1) and $`D_m=-m^{-1}\ln\mu(E)`$. For the upper bound on probability it suffices to treat subsequences with $`D_m`$ bounded. By the [return exponent](what-a-partial-word-reveals-about-a-return.md#reading-a-list-of-actual-powers),

~~~math
             \ln M=m(\ln(2n)-1-\ln a)+o(m).                         \tag{2}
~~~

Condition a uniform returning signed list $U=(I,\tau)$ on $E$. Its entropy is $`\ln M-mD_m`$. Given $I$, independently of $\tau$, choose a maximizing witness uniformly among ties. Record the chosen signing $\sigma$ and a mark on each slot, either free or its fixed color. Take $k$ independent uniform extensions of this same witness. Write $W$ for the full word, with the positions, both signs, marks and all $k$ colors per slot. It is exchangeable and

~~~math
      \mathsf H(W)\ge \mathsf H(U)+k\lambda bm .                     \tag{3}
~~~

Fix $k$ before taking limits. Apply the [short block entropy bound (3)](the-threshold-for-intersections-of-zero-subrelation-sums.md#what-a-short-block-costs) in its [common prefix form (7)](high-girth-contractions-for-all-returning-signings.md#charging-the-rank-under-a-common-list-law) to $U$ and $W$. Indeed $\mathsf H(I)\ge\mathsf H(U)-mL\ge m\ln n-O(m)$, and all letters beyond the position have a fixed finite alphabet. The two value functions on the letters are

~~~math
         \tau,\qquad
         f=(\sigma,\sigma e_{c_1},\ldots,\sigma e_{c_k}),
~~~

where $`e_j`$ is the $`j`$th unit vector of length $q$. Both totals against the powers vanish. The marks require no zero equation.

More explicitly, after the common prefix of $o(m)$ letters let $`\nu_i`$ be the next position probability. Declare a full pattern at $i$ active when its conditional joint probability with $i$ is at least $\eta/n$, for the threshold $\eta\to0$ of that bound. Let $T$ be the sites with at least one active pattern, and $`r_i`$ the rational rank of the active $f$ vectors at $i$. With $`h_i`$ the conditional entropy of the rest of the letter given position $i$, the bounds are

~~~math
 \begin{aligned}
  \mathsf H(U)/m &\le \mathbb E\mathsf H(\nu)+L
                            -(a/n)\mathbb E|T|+o(1),
  \\ \mathsf H(W)/m &\le \mathbb E\big[\mathsf H(\nu)+\sum_i\nu_i h_i\big]
                            -(a/n)\mathbb E\sum_{i\in T}r_i+o(1).
 \end{aligned}                                                      \tag{4}
~~~

Here and below the expectation includes the prefix. The first rank is one throughout $T$. The divergence comparison in the short block bound is made for the full letters, so the projections in (4) use the same active patterns.

At $i\in T$ put $`t_i=a/(n\nu_i)`$. From (2) and the first part of (4),

~~~math
        D_m\ge \mathbb E\sum_{i\in T}\nu_i J(t_i)-o(1).              \tag{5}
~~~

In fact before dropping $T^c$ the expression is $`\ln n-\mathsf H(\nu)+a|T|/n-1-\ln a`$. If $\epsilon=\nu(T^c)$, the omitted contribution is at least $\epsilon\ln\epsilon-\epsilon(1+\ln a)$ by the log sum inequality. It tends to zero uniformly, since the total probability of all inactive letters is $o(1)$ for fixed $k$.

## Charging the choice of colors

At an active site let $`w_i`$ be the conditional probability given $i$ that the pattern is active and the slot is free. Thus $`\mathbb E\sum_{i\in T}\nu_i w_i\le\lambda`$ by exchangeability. Project the span of the active $f$ vectors first onto $\sigma$ and then successively onto the first $j$ copies together with $\sigma$. Write $`d_{ij}`$ for the increase in dimension at step $j$. Then

~~~math
                r_i=1+\sum_{j=1}^k d_{ij},\qquad 0\le d_{ij}\le q-1.
~~~

The sum of the entries of each new vector equals $\sigma$. Once the previous vectors and $\sigma$ are fixed, the possible new vectors lie in a translate of a space of dimension $`d_{ij}`$, the kernel of the projection back to the preceding stage. Since $`\sigma e_1,\ldots,\sigma e_q`$ are affinely independent, there are at most $`1+d_{ij}`$ choices. On fixed slots there is only one choice given the mark.

Consequently, for a constant $`C_q`$ independent of $k$,

~~~math
 \mathbb E\sum_i\nu_i h_i
    \le C_q+\mathbb E\sum_{i\in T}\nu_i w_i
                       \sum_{j=1}^k\ln(1+d_{ij})+o(1).
~~~

The two signs, mark and activity flag have bounded entropy. The inactive patterns cost $o(1)$ for fixed $k$. Use (3), (4), $\mathsf H(\nu)\le\ln n$ and the lower bound on $\mathsf H(U)$ to get

~~~math
 \begin{aligned}
  \lambda b
   &\le \mathbb E\sum_{i\in T}\nu_i
        \frac1k\sum_{j=1}^k\big(w_i\ln(1+d_{ij})-d_{ij}t_i\big)
                   +O(1/k)+o(1)
   \\ &\le \mathbb E\sum_{i\in T}\nu_i w_i g_q(t_i)+O(1/k)+o(1),
  \\ g_q(t)&=\max_{1\le j\le q}\big(\ln j-(j-1)t\big).
 \end{aligned}                                                       \tag{6}
~~~

The constant in $O(1/k)$ can depend on $a,q$ and the bound on $`D_m`$. The choice of slots was recorded only once. This is why its entropy disappears on dividing by $k$.

For any real $\theta\ge1$ and $t>0$,

~~~math
     J(t)\ge\theta g_q(t)-B_q(\theta),\qquad
     B_q(\theta)=\theta\ln q-\ln(1+\theta(q-1))\ge0 .                \tag{7}
~~~

Indeed the supremum over $t$ of $\theta(\ln j-(j-1)t)-J(t)$ occurs at $t=1/(1+\theta(j-1))$, giving $`B_j(\theta)`$, which increases weakly in $j$. As $J\ge0$ we may first multiply $`J(t_i)`$ in (5) by $`w_i`$, then use (6) and (7). Let $m$ tend to infinity and then $k$ tend to infinity. This gives

~~~math
            \liminf D_m\ge\lambda\sup_{\theta\ge1}
                                     \{\theta b-B_q(\theta)\}.
~~~

The maximizer is one for $`b\le b_q`$. Above $`b_q`$ it solves $1/(1+\theta(q-1))=(\ln q-b)/(q-1)$. This proves the probability upper bound in (1).

## Two intervals attain the rate

For fixed $0\lt u\le\lambda$ and $0\lt z\le 1/q$, take an even number $u m+O(1)$ of slots in an interval of length $(uz/a)n+O(1)$. Round the slot count down. Put the remaining slots in a disjoint interval of length $((1-u)/a)n+O(1)$, omitting it if $u=1$. Their total length fits because $uz+1-u\le1\le a$. Require separate balanced returns in the two intervals and allow all interleavings of the slots.

The probability of this prescription on a uniform returning signed list is

~~~math
                          \exp(-uJ(z)m+o(m)).                        \tag{8}
~~~

Indeed the [interval return formula (3)–(4)](what-a-partial-word-reveals-about-a-return.md#words-at-successive-widths) charges $uzm+o(m)$ and $(1-u)m+o(m)$ in the two intervals. Relative to $(2n)^m$, summing the interleavings and accounting for the position fractions contributes $m(u\ln z-\ln a)+o(m)$ to the log count before those charges. Divide by (2). The separate return condition refers to the sampled signing, so no disjointness of projected events on unsigned lists is needed.

On the first interval the law on lists is proportional to the local number $N$ of returning signings. For the count $`Z_{[q]}`$ summed over local signings and extensions, the [typical partition formula (1)](weighted-partitions-of-a-return-and-cubes-of-signings.md#counting-colors-at-fixed-positions) gives, in probability,

~~~math
              \frac{\ln(Z_{[q]}/N)}{um}\longrightarrow
                                \ln q-(q-1)z .                       \tag{9}
~~~

Indeed $z\le1/q\lt L$, and $\ln(j/(j-1))>1/q$ for $2\le j\le q$. Thus all $q$ colors maximize the formula, while $N$ uses one. The same proof applies to this interval since the [interval signing estimates](the-cube-root-of-the-number-of-four-signing-relations.md#combining-the-intervals) use the local length in place of $n$, the same $s$ and local price tending to $z$. Its length is a fixed positive fraction of $n$, so the degree error is still negligible. Translating the interval just multiplies the reading by a unit.

Some signing attains at least this average number of extensions. Use that signing on the first interval, the sampled signing on the second and color one throughout the second. We get the probability lower bound (8) whenever $u(\ln q-(q-1)z)>\lambda b$.

* For $`b\le b_q`$ take $`u=\lambda b/b_q`$ and let $z$ approach $1/q$ from below. Then $uJ(1/q)=\lambda b$.
* For $`b>b_q`$ take $u=\lambda$ and let $z$ approach $(\ln q-b)/(q-1)$ from below.

This completes (1).

## Two different sets of free slots

There is a penalty for asking for two choices on the same list. Take two sets of $\lfloor\lambda m\rfloor$ slots, with symmetric difference of size at least $2vm$, where $0\lt v\le\min(\lambda,1-\lambda)$. Allow rounding the distance down to the nearest even integer. Require each set to admit at least $e^{\lambda bm}$ extensions, possibly with different signings and prescribed colors. Denote the event by $`E_2`$.

For every $\theta\ge1$ we get

~~~math
 \liminf -m^{-1}\ln\mu(E_2)
 \ \ge\ \theta\lambda b-(\lambda-v) B_q(\theta)
                          -2v B_q^+(\theta/2),                       \tag{10}
~~~

where $`B_q^+(h)=B_q(h)`$ for $h\ge1$ and zero for $0\le h\le1$. For $h\le1$ the bound $`h g_q(t)\le J(t)`$ follows from (7) at one.

Indeed record both witnesses in $W$ and draw $k$ extensions independently for each. The common prefix can be used for (5) and both copies of (6). For each copy project onto the positions, its chosen signing, its marks and its extensions. This projection has entropy at least $\mathsf H(I)+k\lambda bm$, with $\mathsf H(I)\ge m\ln n-O(m)$. The entropy estimate uses the active patterns of the full letter projected onto the corresponding value function, exactly as in (4). Average the two versions of (6). On an active letter with $j$ free marks the coefficient of $`g_q(t_i)`$ is $j/2$. Thus the excess of $\theta$ times this contribution over $`J(t_i)`$ is at most $`B_q^+(j\theta/2)`$. The mass of two free marks is $\lambda-v'+o(1)$ and that of one free mark is $2v'+o(1)$, with $v'\ge v-o(1)$ the expected half distance divided by $m$. Convexity of $`B_q^+`$, which is the supremum of $`h g_q(t)-J(t)`$ over $t>0$, gives $`B_q(\theta)\ge2B_q^+(\theta/2)`$. This proves (10).

For $`b>b_q`$ the choice of $\theta$ optimizing (1) is strictly above one. Strict convexity above one gives a strictly larger cost than for a single set. Thus at this threshold, conditional on one successful choice, all successful sets of the prescribed size are within any fixed positive fraction of $m$ of each other, with exponentially high probability.

There is a simple case of equality. Take $q=2$, $\lambda=1/2$, $v=1/4$ and $b=L-5/12$. At $\theta=2$ the right side of (10) is

~~~math
                       \frac14\big(J(1/3)+2J(1/2)\big)=\frac14\big(\ln 12-5/3\big).                   \tag{11}
~~~

Split the slots into four nearly equal even classes for membership in both sets, only the first, only the second and neither. Give them respective prices $1/3-\epsilon,1/2-\epsilon,1/2-\epsilon,1$. A class with fraction $u$ and price $z$ is assigned a disjoint interval of fraction $uz/a$ of the positions. Require a separate return in each. The calculation in (8) adds the costs $uJ(z)$, tending to (11) as $\epsilon\downarrow0$. On a class of price $`z<L`$ the number of returning signings is at least $\exp(um(L-z-o(1)))$ in probability under its signed law. This follows even by dividing the local total by the number of unsigned lists, since the mass below this average times $e^{-\xi m}$ is at most $e^{-\xi m}$ for each fixed $\xi>0$. Vary the signs on the two classes in each set and freeze the other two. Each count has log at least $m(b+\epsilon-o(1))/2$. To handle integer rounding one can take the common class slightly smaller than a quarter, the two exclusive classes equally larger, and the remaining class smaller. Use even sizes rounding down the total in each set, enlarge the sets by at most two slots, and let the change in proportions go to zero before $\epsilon$. This attains (11) even with a common initial signing.

## The exact cost for a family with many triple products

For $`F\subseteq A_I`$ nonempty, put $`\rho(F)=\Pr_{b,c,d\in F}(bcd\in F)`$ with independent uniform draws and coordinatewise products. Let $`\mathcal B_{\beta,\delta}`$ denote existence of $F$ with $`|F|\ge e^{\beta m}`$ and $\rho(F)\ge e^{-\delta m}$. Fix an integer $l\ge1$, set $R=2^l$ and take

~~~math
              \beta=\lambda(L-1/R),\qquad \delta=\lambda/R .
~~~

Then the exponent is exact, even if the probability condition is replaced by $`|FF|\le e^{\delta m}|F|`$.

~~~math
 \boxed{\displaystyle
      \lim -m^{-1}\ln\mu(\mathcal B_{\beta,\delta})
                      =\lambda(\ln R-1+1/R).}                        \tag{12}
~~~

By the [cube inequality](weighted-partitions-of-a-return-and-cubes-of-signings.md#a-condition-allowing-exponentially-rare-lists), the number of ordered affine $l$-cubes in $F$ is at least $`|F|^{l+1}\rho(F)^{R-l-1}`$. For $l=1$ this just counts ordered pairs. Average over the base **in $F$**. Some base admits at least

~~~math
             |F|^l\rho(F)^{R-l-1}
                  \ge \exp(m\lambda(\ln R-1+1/R))
~~~

choices of directions. By the [Walsh transform of the corners](weighted-partitions-of-a-return-and-cubes-of-signings.md#affine-cubes-and-the-total-over-lists), each such choice gives a distinct coloring of that signing with $R$ separately returning colors. Apply (1) with the full budget of slots, $q=R$ and $`b=\lambda b_R`$. This use of the maximum avoids any loss from lists having many signings outside $F$.

For the reverse bound apply (1) with $q=2$, free fraction $\lambda$ and $b=L-1/R$. The resulting family agrees outside the free slots, so $`|FF|\le2^{\lambda m}\le e^{\delta m}|F|`$. By Cauchy–Schwarz this also gives $\rho(F)\ge e^{-\delta m}$. The exponent in (1) is exactly $\lambda J(1/R)$.

More generally for $\beta,\delta>0$ and $\lambda=(\beta+\delta)/L\le1$, put $z=\delta/\lambda$. When $z\le1/2$ the same arguments bound the lower and upper limits of the cost by

~~~math
 \lambda \sup_{l\ge1}\big\{lL-(2^l-1)z\big\}
 \ \le\ \liminf -m^{-1}\ln\mu(\mathcal B_{\beta,\delta})
 \ \le\ \limsup -m^{-1}\ln\mu(\mathcal B_{\beta,\delta})
 \ \le\ \lambda J(z).
~~~

For the first bound use $`I_q(b)\ge b`$ for positive thresholds, ignoring nonpositive ones. The difference between the outer bounds is $`\lambda\inf_{l\ge1}J(2^l z)`$.

## A single inequality in the prime cycle

For each eligible $p,x$ and even $m$, use the sampling law at the start of this note. Let $`E_*`$ be the following event on the unsigned list.

* There are two sets $`B_1,B_2`$ of $m/2$ slots with $`|B_1\triangle B_2|\ge 2\lfloor m/4\rfloor`$.
* For each $`B_j`$ there are at least $\exp((L-5/12)m/2)$ returning signings agreeing outside $`B_j`$. The two families may be different.

Uniform exponential growth is equivalent to the existence of $\eta>0$ and $`m_0`$ such that at every eligible input and every even $`m_0\le m\le\eta n`$,

~~~math
                      \boxed{\mu(E_*)\ge e^{-m/5}.}                \tag{13}
~~~

In fact any fixed exponent strictly between zero and $(\ln12-5/3)/4$ works. For the displayed choice, $\ln12>37/15$ follows from $\ln3>13/12+1/80$ and $\ln2>56/81$ by the series for $`2\mathop{\mathrm{arctanh}}`$. Under failure take $m$ nearest even to $S$. Then (11) contradicts (13).

Under uniform growth the [pairing theorem](a-test-using-four-signings-of-the-same-list.md#typical-lists-under-uniform-growth) applies on every sequence with $m\to\infty$ and $m/n\to0$. With probability tending to one all but at most $\gamma m$ slots of the sampled signing pair off in canceling pairs of equal or opposite powers, for any fixed $\gamma>0$. Pairs of equal powers already have opposite signs. Pairs of opposite powers have two positive or two negative signs. By balance, after freezing at most $\gamma m$ additional slots these last pairs can be grouped into fours, one pair of each sign. Freeze the original exceptions as well.

Split the pairs of equal powers approximately in half and the groups of four approximately in half, using whole groups. From each of the two resulting parts freeze at most a bounded number of further groups to stay below $m/2$ slots. Each part has at least $(1/2-\gamma)m-O(1)$ slots. They can be padded to complementary half sets. On either part the pairs of equal powers can flip freely and the pairs of opposite powers may be assigned either sign with equal numbers of the two types. With $d$ pairs of the latter kind the number of choices is $\binom d{d/2}\ge2^d/(d+1)$. Thus the log count in each part is at least $L(1/4-\gamma/2)m-O(\ln m)$, exceeding the required threshold for small fixed $\gamma$. Both families can start from the same signing. This proves the sequential claim and hence the uniform cutoffs by contradiction.

The two-set test differs from just finding one family. For one half set at the same size threshold the rate in (1) is $J(5/12)/2$, strictly below $1/5$. The single-set lower bound at that exponent therefore already holds along the minimizing sequence under failure. The required improvement for two sets, even by an arbitrarily small fixed amount over (11), remains open.
