# A square bound for matching two separated powers

A change from one power to another gives a stronger bound than an arbitrary translation. At separated exponents we can test the two ends independently. The cost of separating them is controlled by differentiating the entropy across the cuts of an interval.

## Statement

Take a nontorsion algebraic unit $\alpha$ of degree $d$ and put

~~~math
       H=\ln M(\alpha)\to0,\quad L=\ln(1/H),\quad M=nH,\quad T=M/L .
~~~

We use lengths satisfying

~~~math
                        d\ln(6n)=o(T).                             \tag{1}
~~~

This is a stronger length condition than $d\ln(6n)=o(M)$. Under failure of uniform exponential growth we can still take [arbitrarily long reductions](localization-of-the-posterior-for-ordinary-powers.md#at-the-crossings-under-failure-of-uniform-growth) satisfying (1), including orders above $p^{1/3}$.

Work at $x=\alpha$ or its reduction at any $n$-bit prime. Let $`\mu_m`$ be the sum law of $m$ independent uniform draws from $1,x,\ldots,x^{n-1}$, with replacement, and $`V_m`$ its entropy in nats. The [fraction of words matched](matching-two-lists-of-ordinary-walks-after-changing-one-power.md#a-finite-counting-question) when changing a specified extra draw is

~~~math
       B_m(i,j)=\sum_z\min\{\mu_m(z-x^i),\mu_m(z-x^j)\},
                  \qquad 0\le i,j\lt n.
~~~

For any sequences of such indices with $`d\ln(6n)=o(|i-j|H/L)`$ and any $m\sim uT$, $`0<u<\infty`$ fixed, we prove

~~~math
          \boxed{\displaystyle B_m(i,j)\le (V_m/M)^2+o(1)
                                      \le\min(1,u^2)+o(1).}         \tag{2}
~~~

In particular (2) holds in mean over independent uniform indices. At earlier times we obtain

~~~math
 \boxed{\displaystyle
     1\le m=o(T)\quad\Longrightarrow\quad
           B_m(i,j)=o(m/T),\qquad
           \frac1{n^2}\sum_{0\le a,b\lt n}B_m(a,b)=o(m/T).}             \tag{3}
~~~

The first conclusion requires the separation above. The second averages over **all** pairs. The [previous bound (2)](amplifying-matching-and-guessing-a-hidden-position.md#bounds) is $(1+o(1))m/T$ at every nonzero displacement. The extra factor tending to zero here needs no assumption that the Abel value attains its smallest possible leading constant.

All Poisson experiments in the proof take place at the unit. The original fixed-count matching fractions and entropies agree on reduction. The absolute norm of a nonzero difference of shifted readings is at most $e^M(2m+2)^d\lt p$ eventually, so reduction preserves and reflects every equality in the two lists.

## A likelihood bound on one block

For $t>0$ use independent Poisson counts of mean $t$ and let $P$ denote the law of their reading on a block of $w$ consecutive exponents. Assume $wH\to\infty$ and $t=O(H/L)$. Put $`h_w(t)=\mathsf H(P)`$. For every fixed $`0<c<1`$ and every $v\ne0$,

~~~math
      \Pr_{Z\sim P}\{P(Z-v)\ge cP(Z)\}\le h_w(t)/(wH)+o(1).           \tag{4}
~~~

Here is the direct Poisson version of the [likelihood bound](the-likelihood-ratio-of-a-shift-and-rare-positions-in-a-matched-list.md#the-likelihood-ratio-bound). Scale the block to start at zero. Repeat it independently on $q$ consecutive blocks for any fixed $q\ge2$. The entropy is at most $`qh_w(t)`$. For every $`0\le k<(q-1)w`$ the enlarged law contains an independent window with law scaled by $\alpha^k$. The likelihood ratio at shift $\alpha^k v$ therefore dominates the conditional expectation of the window ratio given the sum, by expansion of the convolution. If the left side of (4) is $a$, the enlarged ratio is at least $c\epsilon$ with probability at least $a-\epsilon$, by conditioning the event on the sum.

For fixed $`p_0>0`$ small take $`\lfloor(q-1)wH/h(p_0)\rfloor`$ independent Bernoulli bits of mean $`p_0`$, where $h$ denotes binary entropy in nats. Use directions $-\alpha^k v$ chosen so the bits alone give at least $(q-1)wH-o(wH)$ nats. Such a list exists by the [fixed alphabet theorem](entropy-from-any-fixed-number-of-choices-at-a-random-power.md#the-sampling-theorem). As in [the conditional test (6)](charging-a-matched-translation-to-the-loss-on-adding-two-walks.md#a-stronger-inequality-for-repeated-walks), each bit given the enlarged reading with the bit added has conditional entropy at least

~~~math
       (a-\epsilon)p_0\ln(1+(1-p_0)c\epsilon/p_0).
~~~

Earlier bits only make the estimate stronger. The sum of these conditional entropy lower bounds cannot exceed $`q h_w(t)+o(wH)`$ by comparing the enlarged entropy after the bits to that of the bits' reading alone. Take limits first along the sequence, then $`p_0\downarrow0`$, $\epsilon\downarrow0$ and $q\to\infty$. This proves (4) uniformly, including for negative shifts.

## Separating two sites

Choose $`w\le |i-j|`$ with $w=o(n)$ and $d\ln(6n)=o(wH/L)$. Such a choice is possible by (1) and the assumed separation. For a fixed $u$ as in (2), put independent Poisson digits of mean $t$ on a length $N=w\lceil 2n/w\rceil$ interval starting at zero. We will choose $t$ slightly above $m/n$. Write $Z$ for the sum, $`P_N`$ for its law, $`Z_b`$ for the reading in block $b$ of width $w$, and $`P_b`$ for that block law. For site $a$ of block $b$ put

~~~math
       R_a=\frac{P_N(Z-\alpha^a)}{P_N(Z)},\qquad
       R_a^0=\frac{P_b(Z_b-\alpha^a)}{P_b(Z_b)} .
~~~

Both have mean one since inserting one digit at a site stays within the support. In particular $`R_a=\mathbb E[R_a^0\mid Z]`$.

The cost of retaining all block readings instead of just the sum is $`G(t)=(N/w)h_w(t)-h_N(t)`$. We have for $`0<t\le1`$

~~~math
   0\le G(t)\ll (N/w)d\ln(6n),\qquad
       \sum_{a\lt N}\big(\mathbb E|R_a^0-R_a|\big)^2\le 2G'(t).         \tag{5}
~~~

The first bound is the [cut estimate](charging-a-matched-translation-to-the-loss-on-adding-two-walks.md#returning-to-fixed-counts). Condition on the total count at cost $O(\ln(6n))$, then use the bound for each cut and Jensen.

For the derivative, the entropy of any interval reading $Y$ of law $`P_I`$ satisfies

~~~math
    \frac{d}{dt}\mathsf H(Y)
       =\sum_{a\in I}D_{\rm KL}(\tau_{\alpha^a}P_I\Vert P_I).
~~~

Indeed the derivative of the law is the sum of its one-digit translates minus the same number of copies of itself, by differentiating the Poisson probabilities. Multiply by $`-\ln P_I`$ and sum. These differentiations hold at every fixed finite interval and positive $t$. On compact subintervals of $t>0$ the negative log probability of a reading at count vector $B$ is bounded by that of $B$, at most $`C_I(1+\sum B_a^2)`$ there. The absolute derivative of a vector probability is at most $`C_I(1+\sum B_a)`$ times its probability. Polynomial moments summed against the probabilities at the largest parameter, with a fixed factor to dominate the other parameters, justify termwise differentiation.

Thus the contribution to $G'(t)$ at site $a$ is the difference of relative entropies before and after passing from the block tuple to its sum, under an extra digit at $a$. It equals the divergence of the tuple law with density $`R_a^0`$ against the tuple law with density $`R_a`$, both relative to the original tuple law, by conditional expectation. Pinsker's inequality gives (5).

Take $\epsilon\downarrow0$ sufficiently slowly that $\epsilon\sqrt m\to\infty$ and $d\ln(6n)=o(\epsilon wH/L)$. Average (5) over $[(1+\epsilon)m/n,(1+2\epsilon)m/n]$ and use Cauchy–Schwarz. There is a $t$ there with

~~~math
         \frac1N\sum_{a\lt N}\mathbb E|R_a^0-R_a|
                     \ll\sqrt{\frac{d\ln(6n)}{\epsilon w m/n}}=o(1).
                                                                         \tag{6}
~~~

At this $t$ also

~~~math
                         h_w(t)/(wH)\le V_m/M+o(1).                 \tag{7}
~~~

Indeed (5) gives $`h_w(t)/(wH)\le h_N(t)/(NH)+o(1)`$. Split the full interval into two length-$`n`$ intervals and a remainder shorter than $w$. The remainder costs $O(wH)$ by comparison per digit with a geometric variable of mean $t$, whose entropy is $O(t\ln(e/t))=O(H)$. Each full interval costs at most $V(nt)+O(\ln(6n))$ by conditioning on its count and concavity of the linearly interpolated $V$. Its increments are the information about the first draw, nonincreasing with added noise. Thus $`V(nt)\le(1+2\epsilon)V_m`$, proving (7).

## The product of two probabilities

Choose $s\in[0,n)$ so both errors in (6) at $a=i+s$ and $b=j+s$ are $o(1)$. This is possible by averaging over $s$ since $N/n$ is bounded. At the full sum the overlap between the two laws after individually adding $\alpha^a$ and $\alpha^b$ equals $`\mathbb E\min(R_a,R_b)`$. It is at least $`(1-o(1))B_m(i,j)`$. Indeed condition on the Poisson total in $[s,s+n)$. It reaches $m$ with probability $1-o(1)$ by the choice of $\epsilon$. On this event separate the first $m$ draws. The other independent noise can only increase overlap, and averaging over counts does so too by concavity.

Now $`R=R_a^0`$ and $`S'=R_b^0`$ are independent because $`|a-b|\ge w`$. For every fixed $`0<c<1`$,

~~~math
 \begin{aligned}
        \mathbb E\min(R,S')
          &\le c+\Pr(S'>c)\,\mathbb E[R\,\mathbf1_{\{R\le1/c\}}]
                       +\Pr(R>1/c)\,\mathbb E S'
          \\ &\le 2c+(h_w(t)/(wH)+o(1))^2 .
 \end{aligned} \tag{8}
~~~

The first line splits according to a small $S'$ or a large $R$. In the second, use Markov's inequality and (4) for $S'$. The truncated expectation of $R$ is **also** bounded by (4), using the opposite displacement. In fact changing the summation variable from $z$ to $z-\alpha^a$ gives

~~~math
     \mathbb E[R\,\mathbf1_{\{R\le1/c\}}]
                 = \Pr\{P_{b(a)}(Z_{b(a)}+\alpha^a)
                                \ge cP_{b(a)}(Z_{b(a)})\},
~~~

where $b(a)$ denotes the block of $a$. Replacing the two local ratios by the full ones in the minimum costs $o(1)$ by (6). Apply (7) and let $c\downarrow0$ to obtain (2). For its last inequality count multisets, giving $`V_m\le m\ln(e(n+m)/m)`$, and use the [embedding bound (3)](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget).

## Small counts and the rank of a guess

Suppose $m=o(T)$ and, along a subsequence with separated indices, $`B_m(i,j)\ge a m/T`$ for some fixed $a>0$. Fix a small $u>0$ and take $r=\lfloor uT/m\rfloor$. Use the [amplification inequality (3)](amplifying-matching-and-guessing-a-hidden-position.md#amplifying-a-small-overlap) with overlap parameter $a m/T$. This gives

~~~math
           B_{rm}(i,j)\ge au e^{-2au}-o(1),
              \qquad B_{rm}(i,j)\le u^2+o(1)
~~~

by (2), a contradiction for sufficiently small fixed $u$. This proves the first part of (3).

For the two assertions in mean choose $`w_0=o(n)`$ with $`d\ln(6n)=o(w_0 H/L)`$. The estimates hold uniformly for $`|i-j|\ge w_0`$ by the sequence formulation. The fraction of pairs closer than this tends to zero. For (3) use the bound $(1+o(1))m/T$ at all nonzero shifts from the statement. Equal indices have probability $1/n=o(m/T)$, since $T/n=H/L\to0$. This proves both mean assertions.

In particular observe the sum of $m+1$ draws. Rank the indices by decreasing posterior probability for the first draw, and let $`R_*`$ be the rank of the true index. The [rank identity (6)](amplifying-matching-and-guessing-a-hidden-position.md#guessing-the-first-draw) and (3) give

~~~math
     \mathbb E R_*=\tfrac12+\frac1{2n}\sum_{i,j}B_m(i,j)=o(nm/T),
      \qquad V_{m+1}-V_m-\ln(T/m)\longrightarrow+\infty
                            \quad(1\le m=o(T)).                      \tag{9}
~~~

At the two-list length $`m=\lceil(\log_2|\Sigma|)^2/n\rceil`$ one has $m\sim nH^2/(\ln2)^2$ by the [long reduction estimates](matching-two-lists-of-ordinary-walks-after-changing-one-power.md#the-overlap-estimate) and $nH^2\to\infty$ by the degree bound. Thus the first-index information exceeds $L-\ln L$ by a diverging amount on **every** sequence satisfying (1), with no endpoint hypothesis.

There is another consequence on the scale $m\sim uT$. If $`V_m=o(M)`$, (2) and the same rank identity force $`V_{m+1}-V_m\to\infty`$. This still permits an increment of size $o(L)$.

## A smaller target for the positive bound

The following equivalence is entirely in the prime cycle. At an $n$-bit prime let $x$ have order at least $n$. Let $`S=\log_2|\Sigma|`$ for the set of binary sums on all $n$ powers. Consider

~~~math
 \boxed{\displaystyle
     \max_{|i-j|\ge n/3} B_m(i,j)
                     \ \ge\ c\,\frac{m}{S}\ln\frac{en}{S}
         \quad\text{for some }1\le m\le\lceil S^2/n\rceil .}       \tag{10}
~~~

**Uniform exponential growth is equivalent to (10)** with one absolute $c>0$ for every sufficiently large input. The pair and length may be chosen separately at each input. One may also require $m=\lceil S^2/n\rceil$, or replace the maximum by the mean over all pairs. It suffices to test orders above $p^{1/3}$.

Indeed under uniform growth $S\gg n$. The [first occurrence swap (2)](matching-two-lists-of-ordinary-walks-after-changing-one-power.md#a-finite-counting-question) gives a constant times $m/n$ for every distinct pair and every $1\le m\le n$, which suffices. Conversely under failure select the long reductions satisfying (1). Then $S\sim M/\ln2$, $\ln(en/S)\sim L$, and the upper limit on $m$ is $o(T)$. All pairs in the maximum satisfy the separation condition. Equation (3) contradicts (10) even if we choose the best length and the best separated pair on each input. The averaged variant uses the second conclusion of (3).

At $m=\lceil S^2/n\rceil$ the target has order $(S/n)\ln(en/S)$, which tends to zero when $S/n$ does. The swap alone gives order $(S/n)^2$. Closing this quantitative gap by constructing more matches is open.
