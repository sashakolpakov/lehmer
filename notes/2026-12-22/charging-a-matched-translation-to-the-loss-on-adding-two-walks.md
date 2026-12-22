# Charging a matched translation to the loss on adding two walks

The entropy of a single walk gives an [upper bound on matching at every shift](matching-at-every-nonzero-translation-of-the-ordinary-walk.md#the-uniform-bound). We can replace that entropy by the loss when adding **two** walks. In particular near additivity rules out even one frequently matched translation, including when the walks already have entropy comparable to the full binary count.

## The bound on a long interval

Use the powers of a nontorsion algebraic unit $\alpha$ of degree $d$, with

~~~math
      H=\ln M(\alpha)\to0,\qquad M=nH,\qquad L=\ln(1/H),
      \qquad d\ln(6n)=o(M).
~~~

Write $`\mu_m`$ for the law of the sum of $m$ independent uniform powers among the first $n$ powers. Put $`V_m=\mathsf H(\mu_m)`$ in nats and

~~~math
       B_m(y)=\sum_z\min(\mu_m(z),\mu_m(z-y)),
                    \qquad b_m=\sup_{y\ne0} B_m(y).
~~~

Repetitions are allowed and the indices are hidden. Equivalently $`B_m(y)`$ is the maximum matching fraction for a change of sum by $y$.

For any $m,l=O(M)$ and any $y\ne0$ we have uniformly

~~~math
 \boxed{\displaystyle
        M B_m(y) B_l(y)\le V_m+V_l-V_{m+l}+o(M).
       }                                                             \tag{1}
~~~

The same holds at **any** reduction at an $n$-bit prime. In particular

~~~math
               b_m^2\le (2V_m-V_{2m})/M+o(1).                      \tag{2}
~~~

We may also replace $`V_{m+l}`$ in (1) by the entropy of the difference of the two independent walks. The loss on the right measures the uncertainty about how the reading splits between the two walks.

## A conditional entropy inequality

Let $U,W$ be independent discrete variables of finite entropy in an abelian group. Write $`\mathcal O_a(U)`$ for the overlap of its law with its translate by $a$. Given $T=U+W$, the mean overlap in the conditional law of $U$ satisfies

~~~math
  \begin{aligned}
   \mathbb E_t\mathcal O_a(U\mid T=t)
    &=\sum_{u,w}\min\big(P(u)Q(w),P(u-a)Q(w+a)\big)
    \\ &\ge\mathcal O_a(U)\mathcal O_a(W),
  \end{aligned}                                                       \tag{3}
~~~

where $P,Q$ are the two mass functions. The normalizer cancels on averaging. Use the product of the two minima as a lower bound and the symmetry between $a$ and $-a$.

For any deterministic list $`a_1,\ldots,a_k`$, take independent fair bits $`\xi_i`$, independent of the walks, and put $`D=\sum_i \xi_i a_i`$. Then

~~~math
   \boxed{\displaystyle
   \mathsf H(U)+\mathsf H(W)-\mathsf H(U+W)
        \ge (\ln2)\sum_{i=1}^k\mathcal O_{a_i}(U)\mathcal O_{a_i}(W)
                    -(k\ln2-\mathsf H(D)).}                         \tag{4}
~~~

Indeed the left side equals $\mathsf H(U\mid T)$. Add the bits one at a time to this conditional noise. Each costs at most $\ln2$ times one minus the mean conditional overlap at that direction, since the common part of the two translated laws reveals nothing about the bit. Earlier independent bits only increase overlap. Finally $\mathsf H(U+D\mid T)\ge\mathsf H(D)$ by conditioning on $U$ too. This proves (4). Taking $-W$ proves the difference version. The list is chosen before seeing the walks.

In particular (4) holds with no last error term on a list with distinct binary sums. On the prime cycle the following finite estimate needs no unit hypothesis. Write $U,W$ for independent readings with independent Poisson counts per site of means $t/n,u/n$ respectively, both on $[0,qn)$, $q\ge2$ an integer. For $0\le i\le(q-1)n$, the [window inequality (5)](matching-at-every-nonzero-translation-of-the-ordinary-walk.md#placing-many-translated-windows-in-a-single-sum) gives

~~~math
    \mathcal O_{x^iy}(U)\ge P_t(m) B_m(y),\qquad
    \mathcal O_{x^iy}(W)\ge P_u(l) B_l(y),
       \qquad P_t(m)=\Pr(\mathrm{Pois}(t)\ge m).
~~~

Here $x$ is the multiplier and the matching fractions always use the original $n$ positions. Indeed the window starting at $i$ has an independent Poisson total. Conditional on this total its reading has the scaled walk law, and the other positions give independent noise. Thus if $r$ of these starting powers have distinct binary sums, (4) gives

~~~math
       r(\ln2)P_t(m)P_u(l) B_m(y)B_l(y)
             \le \mathsf H(U)+\mathsf H(W)-\mathsf H(U+W).            \tag{5}
~~~

## Returning to fixed counts

Work first at the unit, writing $x=\alpha$. Fix $q\ge2$ and use (4) with the Poisson experiments above at $t=m+M^{2/3}$ and $u=l+M^{2/3}$. Both tail probabilities tend to one by Chebyshev. There is a deterministic choice of

~~~math
                  k=\lfloor(q-1)M/\ln2\rfloor
~~~

starting indices in $[0,(q-1)n)$ for which $\mathsf H(D)\ge k\ln2-o(M)$ with directions $`a_i=y\alpha^{j_i}`$. Apply the [fixed alphabet theorem (1)](entropy-from-any-fixed-number-of-choices-at-a-random-power.md#the-sampling-theorem) on that interval with the two letters $0,1$ and scale $H$, then multiply the reading by $y$. This works simultaneously for every nonzero multiplier of the directions.

On one block of $n$ positions the entropy of the Poisson experiment of mean total $t$ differs from $`V_m`$ by at most

~~~math
             (M^{2/3}+\sqrt t)\ln n+O(\ln(2n))=o(M).
~~~

Conditioning on the count costs $O(\ln(2n))$ by the geometric entropy bound. Each draw changes entropy by at most $\ln n$. The displayed error uses $M\gg n/\ln^3(2n)$ by the [degree bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) and $d\le n$ eventually. The same argument applies to $u$ and $t+u$, and to two separate totals in the difference experiment.

For the full interval we have

~~~math
   \mathsf H(U)\le qV_m+o_q(M),\qquad
   \mathsf H(W)\le qV_l+o_q(M),\qquad
   \mathsf H(U+W)\ge qV_{m+l}-o_q(M).
~~~

The upper bounds use independent blocks. For the lower bound, conditioning on the total number of draws costs $`O_q(\ln(2n))`$. At each of the $q-1$ cuts the partial reading given the full sum and count has entropy $O(d\ln(2+N))$ at count $N$. Indeed divide differences of possible partial readings by the power at the cut. They are algebraic integers, bounded in absolute value by $2N$ at **every** embedding by using the negative powers at expanding embeddings and the complementary expression at the others. The [count at a cut](localization-of-the-posterior-for-ordinary-powers.md#the-cost-in-entropy-of-a-cut) gives the bound by the integer norm. Jensen and the hypothesis on $d$ make the total cost $`o_q(M)`$. These partial readings and the sum determine every block reading. The argument also works for signed differences with $N$ counting both kinds of draws.

Combining with (4) gives (1) with a factor $1-1/q$ on the left. Let $q$ increase after taking the limit. The enlarged Poisson experiment is performed only at the unit. For transfer of the final bound to a prime, every equality of the original sums or of two differences agrees before and after reduction. In fact a nonzero difference of the compared values has absolute norm at most $e^M(4m+4l+1)^d\lt p$ eventually. If a residue $y$ has positive overlap, choose one difference lifting it. All the others lifting it are identical. This proves the assertion including the supremum in (2).

## A stronger inequality for repeated walks

We keep track of the probability of seeing a translate with likelihood comparable to the current one. For a law $P$ and $Z$ of law $P$ put

~~~math
       A_y(P,c)=\Pr\{P(Z-y)\ge c P(Z)\},\qquad 0\lt c<1 .
~~~

We use the [one-sided likelihood test](the-likelihood-ratio-of-a-shift-and-rare-positions-in-a-matched-list.md#the-likelihood-ratio-bound) and give the conditional argument here. For each **fixed** $c$ and $m,l=O(M)$,

~~~math
 \begin{aligned}
          M A_y(\mu_m,c)&\le V_m+o(M),
          \\ M A_y(\mu_m,c) A_{-y}(\mu_l,c)
                      &\le V_m+V_l-V_{m+l}+o(M).
 \end{aligned} \tag{6}
~~~

Here and below $y\ne0$. The second inequality puts the two opposite signs in different independent experiments.

If $P$ is the law of a component of an independent sum, the sum likelihood ratio at a shift dominates the conditional expectation of the component ratio given the sum. Multiply by the sum probability and expand, keeping the terms from points of positive original mass. This also works for a mixture using a representation that depends on the mixture label. Consequently a component event of probability $a$ where the ratio is at least $c$ gives a sum event of probability at least $a-\epsilon$ where it is at least $c\epsilon$. Use the event where the conditional probability of the original event is at least $\epsilon$.

Apply this fact in each Poisson window from (5), conditioning on its count and taking the first $m$ draws when available. Thus at each selected translation $x^iy$ the probability of ratio at least $c\epsilon$ for $U$ is at least $`P_t(m)A_y(\mu_m,c)-\epsilon`$. For $W$ use the negative translation and $l$. In the conditional experiment given $U+W$, the ratio for $U$ is the **product** of the original ratios for $U,W$ with opposite signs. The two events are independent before conditioning. Hence the mean conditional probability that the ratio is at least $(c\epsilon)^2$ is bounded below by the product of these bounds, each truncated at zero.

To convert these probabilities to entropy, add independent bits of small fixed mean $p$ with the chosen directions. For noise of mass function $P$ and a single bit added in direction $a$, the conditional entropy of the bit given the output is at least

~~~math
               p\,A_{-a}(P,\rho)
                    \ln(1+(1-p)\rho/p).
~~~

Keep just the event that the bit equals one in the expected negative log posterior. This bound still applies if earlier independent bits have been added, by data processing. Take directions $-x^iy$ and $k=\lfloor(q-1)M/h(p)\rfloor$, where $h(p)$ is binary entropy in nats. As before the fixed alphabet theorem supplies a list with entropy at least $k h(p)-o(M)$ for the added sum. Use the same comparison as in (4), or the unconditional version for $U$ alone. For each fixed $\rho>0$ the displayed multiplier of $`A_{-a}`$ divided by $h(p)$ tends to one as $p\downarrow0$. Taking the limit along the sequence, then sending $p$ to zero, $\epsilon$ to zero and $q$ to infinity proves (6). The transfer to primes is unchanged.

Here is the amplification that uses (6). For $r$ fixed, $r$ independent copies of a walk of law $P$ satisfy

~~~math
       A_y(P^{*r},c\epsilon/r)
             \ge 1-(1-A_y(P,c))^r-\epsilon .                         \tag{7}
~~~

The ratio for the sum dominates the conditional expectation of **each** individual ratio, so it dominates that of their average. If any component passes the test, that average is at least $c/r$. Use the conditional probability argument above.

For any fixed integer $k\ge1$, take $`b=b_m`$. We obtain

~~~math
 \boxed{\displaystyle
     1-(1-b)^k-o(1)
     \ \le\ \frac{V_{km}}{M}
     \ \le\ k\left(\frac{V_m}{M}-b\right)+1-(1-b)^k+o(1).}           \tag{8}
~~~

Indeed choose $y$ maximizing the overlap. Both $`A_y(\mu_m,c)`$ and $`A_{-y}(\mu_m,c)`$ are at least $b-c$ since the overlap is the expectation of the ratio capped at one. Apply (7) to $r$ copies. The first part of (6) gives the lower bound at $r=k$. By the second part of (6),

~~~math
            (V_m+V_{rm}-V_{(r+1)m})/M
                    \ge b(1-(1-b)^r)-o(1)
                        \qquad (1\le r\lt k).
~~~

Here we first take the limit with $c,\epsilon$ fixed and then send them to zero. Summing these bounds gives the upper estimate. Both statements in (8) remain valid with any smaller nonnegative value in place of $b$, by monotonicity.

## How a short matching controls the full curve

Let $T=M/L$. Suppose along a sequence of long reductions, or at the units themselves, there are integers $j=o(T)$ with

~~~math
                      \frac{T b_j}{j}\longrightarrow a .
~~~

We take $j\ge1$. The [amplification bound (2)](amplifying-matching-and-guessing-a-hidden-position.md#bounds) gives $0\le a\le1$. Then at **every** fixed $u>0$, writing $`F_n(u)=V_{\lfloor uT\rfloor}/M`$, we have

~~~math
  \boxed{\displaystyle
       1-e^{-au}-o(1)\ \le\ F_n(u)
           \ \le\ \min\{1,(1-a)u+1-e^{-au}\}+o(1).}                \tag{9}
~~~

In particular if $a=1$ then the entire curve converges to $1-e^{-u}$. If $`F_n(u)\to u`$ at any one fixed $`0<u\le1`$, then $`b_j=o(j/T)`$ at **all** $j=o(T)$.

To prove (9), fix a large integer $k$ and put $m=\lfloor uT/k\rfloor$, $r=\lfloor m/j\rfloor$. For $a>0$ we have $`b_j\to0`$ and $`rb_j\to au/k`$. By [amplification (3)](amplifying-matching-and-guessing-a-hidden-position.md#amplifying-a-small-overlap) and monotonicity,

~~~math
     b_m\ge r b_j (1-2b_j)^{r-1}\ge (au/k)e^{-2au/k}-o(1).
~~~

Use this lower bound in (8), with $`V_m/M\le u/k+o(1)`$ by counting multisets. Rounding from $km$ to $\lfloor uT\rfloor$ costs at most $k\ln n=o(M)$. Let $k$ increase after the limit along the sequence. The upper bound by one is the [embedding count (3)](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget). These two counting bounds also cover $a=0$. This proves (9), including the last assertion by passage to subsequences since $`1-e^{-au}<au`$ for $au>0$.

## The Tauberian penalty and the matching length

Use $`K=\min\{m\ge1:V_m\le m\ln2\}`$ and the [Abel deficit](from-one-increment-of-the-unlabelled-walk-to-the-full-binary-count.md#a-single-abel-value-with-no-extra-term)

~~~math
      D=\frac1{V_K}\sum_{m=1}^K (V_m-V_{m-1})(1-e^{-m/K}) .
~~~

On the long reductions in (9) one has $K\sim M/\ln2$ and $`V_K\sim M`$ by the [unlabelled walk law](from-one-increment-of-the-unlabelled-walk-to-the-full-binary-count.md#the-abelian-direction). Thus

~~~math
  \boxed{\displaystyle
       \liminf LD\ge(\ln2)\int_0^\infty
                       [e^{-au}-(1-a)u]_+\,du .}                   \tag{10}
~~~

Indeed by summation by parts $`D=(1-z)\sum_{m=0}^{K-1}z^m(1-V_m/V_K)`$ for $z=e^{-1/K}$. Restrict to $m\le RT$ with $R$ fixed. On this range $z^m=1-o(1)$ and $LT(1-z)\to\ln2$. Apply (9) and Fatou's lemma to the step functions and then let $R$ tend to infinity.

The integral increases strictly from $1/2$ to $1$ as $a$ goes from zero to one, since the derivative of the expression inside the bracket in $a$ is $u(1-e^{-au})$. It always exceeds or equals $1/2+a^2/(6e)$ by using $e^{-au}\ge1-au+a^2u^2/(2e)$ for $0\le u\le1$. Thus attaining the smallest Abel constant rules out any positive short matching slope $a$.

In fact at that endpoint $LD\to(\ln2)/2$ we have

~~~math
            \sup_{1\le j\le cT} \frac{T b_j}{j}\longrightarrow0
                          \qquad(0\lt c\le 1/2).                       \tag{11}
~~~

For $j=o(T)$ this follows from (10). If $j/T\to v\in(0,1/2]$, use the [rigidity at the endpoint](an-exact-information-benchmark-for-the-abel-polynomial.md#what-equality-determines). Its threshold is asymptotic to $T$ since $\ln(n/K)\sim L$ and $K\ln2\sim M$. Consequently $`V_j/M\to v`$ and $`V_{2j}/M\to 2v`$, so (2) gives (11). Every subsequence is covered. More generally, if $`V_{\lfloor uT\rfloor}/M\to u`$ for some $`0<u\le1`$, concavity and multiset counting give the same linear limit up to $u$. Then (2) and (9) prove (11) for $c\le u/2$.

At the [two-list matching length](matching-two-lists-of-ordinary-walks-after-changing-one-power.md#a-finite-counting-question) $j=\lceil S^2/n\rceil$, $`S=\log_2|\Sigma|\sim M/\ln2`$, one has $j/T\sim H L/(\ln2)^2$. Here $nH^2\to\infty$ by the degree bound. In particular under the equality hypothesis of (11), $`b_j=o(HL)`$. By the [rank of the first index (6)](amplifying-matching-and-guessing-a-hidden-position.md#guessing-the-first-draw) the information in the sum of $j+1$ draws about the first draw exceeds $L-\ln L$ by an amount tending to infinity. Indeed the expected rank is at most $`1+(n-1)b_j/2=o(nHL)`$.

The new estimates relate a possible improvement of matching by exchange relations to the entire sparse entropy curve. They still allow that every short matching is weak. Establishing a uniform positive matching fraction at the two-list length remains open.
