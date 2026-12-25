# Endpoint ratios and all harmonics of a signed return

## Repeated positions in the prime cycle

Suppose uniform exponential growth fails. Work throughout the [retained bands](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) with any $n$-bit prime $p$ and multiplier $x$ of order at least $n$ minimizing the full binary count. Write

~~~math
    g_i=x^i\bmod p\quad(0\le i\lt n),\qquad
    S=\ln\left|\sum_{i=0}^{n-1}\{0,g_i\}\right|,\qquad
    s=S/n,\qquad 2r/S\longrightarrow t\in(0,1).
~~~

In particular $s\to0$, $S\to\infty$ and $r^2/n\to\infty$ by the [lower bound on the retained scales](a-residue-test-for-slow-binary-growth-throughout-dyadic-bands.md#selecting-the-bands). Draw two independent ordered lists of $r$ uniform positions each, with replacement. Condition on equality of the two sums of $`g_i`$, and call this the **return law**. The first list has plus signs, the second minus signs.

**Theorem.** Mark any fixed number of disjoint blocks of slots, of fixed sizes $`k_j\ge1`$. Slots in each block may be anywhere in either list. Put $`\epsilon_j=0`$ if the block has equally many plus and minus signs and $`\epsilon_j=1`$ otherwise. Under the return law,

~~~math
  \boxed{\displaystyle
   \Pr(\text{all positions agree within each block})
          =(1+o(1))\prod_j n^{1-k_j} t^{-k_j+\epsilon_j}.}           \tag{1}
~~~

For example two slots of the same sign agree with probability asymptotic to $1/(tn)$. Two of opposite signs agree with probability asymptotic to $1/(t^2n)$. The extra factor $1/t$ for balanced blocks persists at every fixed even size.

For a frequency $b\bmod p$ put $`\chi_b(z)=\exp(2\pi\mathrm i b z/p)`$ and

~~~math
      X(b)=n^{-1}\sum_i\chi_b(g_i),\qquad
      p_r=p^{-1}\sum_b|X(b)|^{2r},\qquad
      \nu_r(b)=\frac{|X(b)|^{2r}}{p\,p_r}.
~~~

The return probability before conditioning is $`p_r`$. At nonzero values of $X$ set $`\omega=X/|X|`$. Frequencies with $X=0$ have zero mass under $`\nu_r`$.

**Fourier form.** For $b$ drawn from $`\nu_r`$ the empirical probability measure of the phases, rotated by their mean direction, satisfies

~~~math
       \boxed{\displaystyle
       \frac1n\sum_i\delta_{\overline\omega\,\chi_b(g_i)}
                \ \longrightarrow\ t\delta_1+(1-t)m_{\mathbb T}}       \tag{2}
~~~

weakly in probability, with $`m_{\mathbb T}`$ Haar probability on the circle. In particular each fixed nonzero harmonic of these rotated phases tends to $t$.

We prove (2) by comparing endpoint probabilities at neighboring list lengths. Marking a single matching pair of opposite signs gives the reverse comparison. A saturation argument determines exactly which fraction of marked pairs contributes an ordinary ratio.

## The return probability and the common endpoint

Write $`\mu_r(z)`$ for the mass function of the sum of **one** unconditioned list and $`f_r(z)=\mu_r(z)/\sqrt{p_r}`$. Then $`p_r=\sum_z\mu_r(z)^2`$, so the common endpoint $Z$ under the return law has mass function $`f_r^2`$. Given $Z$, the lists are independent, each with its original law conditioned on that endpoint.

By the [partial word theorem](what-a-partial-word-reveals-about-a-return.md#reading-a-list-of-actual-powers), for $2l/S\to u\in(0,1)$ we have

~~~math
              \ln p_l=-\phi(u)S+o(S),\qquad \phi(u)=u(1-\ln u).
~~~

Consequently $`|X|\to t`$ in $`\nu_r`$-probability and, for each fixed integer $j$,

~~~math
                    p_{r+j}/p_r\longrightarrow t^{2j}.               \tag{3}
~~~

Indeed for a threshold $v\in(0,1)$ different from $t$, take $l$ nearest to $vS/2$. On the upper tail when $v\gt t$ or the lower tail when $v\lt t$, the probability is at most $`v^{2(r-l)}p_l/p_r`$. Its log divided by $S$ is at most $\phi(t)-\phi(v)+(t-v)\ln v+o(1)$, strictly negative by strict concavity. Taking expectations of $`|X|^{2j}`$ proves (3) for $j\ge0$. For negative $j$ start at $r+j$ and invert.

We will use the following additional estimate for each fixed nonzero integer $k$,

~~~math
                    |X(kb)|\le t+o(1)
                             \quad\text{in }\nu_r\text{-probability}. \tag{4}
~~~

Indeed multiplication by $k$ permutes the frequencies for large $p$. For $t\lt v\lt1$ the **uniform** probability of $`|X(kb)|\ge v`$ is at most $`v^{-2l}p_l=\exp(-vS+o(S))`$ with $l$ chosen as above. On $`|X|\le t+\delta`$ the density of $`\nu_r`$ relative to uniform is at most $\exp((\phi(t)+t\ln(t+\delta)+o(1))S)$. Choose $\delta$ small enough to make the coefficient less than $v$, using $\phi(t)+t\ln t=t$. The omitted mass tends to zero, proving (4).

## Predicting a single draw

Use the [prediction theorem](predicting-the-positions-of-a-return-from-a-fraction-of-its-draws.md#a-family-of-sets-in-the-original-prime-cycle) for this return law. It gives a random set $`J_*`$ of size $(t+o(1))n$ from a family of size $\exp(o(S))$, containing all but $o(S)$ of the draws in probability. Any fixed positive fraction of slots predicts $`J_*`$ up to $o(n)$ symmetric difference in probability.

For any prescribed observation of a fixed positive fraction of the slots, with a positive fraction still unused, consider the conditional law $q$ of a further specified draw of a sign with at least a fixed positive fraction of all slots still unused. Then

~~~math
              \mathbb E\sum_i |tn q_i-1_{J_*}(i)|=o(n).              \tag{5}
~~~

Here is a proof to cover observations using a whole list. Take a group of $h\asymp S$ unused slots of the specified sign, leaving a positive fraction unused. By [the partial divergence identity (2)](predicting-the-positions-of-a-return-from-a-fraction-of-its-draws.md#conditional-one-draw-laws), subtracting the divergences on the observations alone and with the group shows that the conditional entropy of the group is $h\ln(tn)+o(S)$. Revealing $`J_*`$ as well costs at most $o(S)$ entropy.

Average over the $h$ slots. Given the observations and $`J_*`$, the mean probability of a miss is $o(1)$, also averaging over the conditioning data. For a slot with conditional miss probability $\delta$, its entropy is at most

~~~math
   H_{\rm bin}(\delta)+(1-\delta)\ln|J_*|+\delta\ln n
          -(1-\delta)D(q^{\rm in}\Vert U_{J_*}),
~~~

where $q^{\rm in}$ is its conditional law inside the set and $`U_{J_*}`$ is uniform there. Use zero for the weighted divergence if $\delta=1$. The mean of the first three terms is at most $\ln(tn)+o(1)$. By subadditivity the mean weighted divergence is $o(1)$, giving mean total variation $o(1)$ from $`U_{J_*}`$ by Pinsker's inequality and the miss estimate. Replace $`J_*`$ by its predictor based on the observations at cost $o(1)$ in mean total variation. Now remove the extra conditioning on $`J_*`$ by convexity. The resulting single-slot laws are identical by exchangeability. This proves (5), using the predictor error once more.

## Marking one opposite pair

Let $P$ record the first $\lfloor r/4\rfloor$ draws of the minus list. Designate one plus slot and one minus slot outside this prefix. Let $M$ denote the event that their positions coincide. Then

~~~math
                 \Pr(M)=p_{r-1}/(n p_r)\sim 1/(t^2 n).              \tag{6}
~~~

Indeed in the original experiment equality costs a factor $1/n$ and the two contributions cancel. Under the marked law, meaning the return law conditioned further on $M$, their common position $i$ is uniform, independent of the remaining lists. Those lists have the return law at $r-1$ with endpoint $`Z'=Z-g_i`$.

The law of the prefix $P$ at sizes $r$ and $r-1$ differs by $o(1)$ in total variation. The same holds if one more specified minus draw outside the pair is included. To see this, in the size $r$ return law count the matches $T$ between all plus slots and the minus slots outside the observations. Its mean is of order $r^2/n\to\infty$. Two disjoint pairs match with probability $`p_{r-2}/(n^2p_r)\sim\Pr(M)^2`$. Two distinct pairs sharing a slot match with probability $`p_{r-1}/(n^2p_r)`$, since upon identifying the three draws one draw with the majority sign remains. There are $O(r^3)$ such pairs of pairs. Thus $T/\mathbb ET\to1$ in mean square by (3). By exchangeability, weighting by $T/\mathbb ET$ gives the marked law on the observations. The asserted comparison follows by deletion.

Put $`c_r=\sqrt{p_r/p_{r-1}}\to t`$. Define

~~~math
 V_r(z,i)=\frac{f_{r-1}(z-g_i)}{f_r(z)},\qquad
 W_r(z,i)=\frac{f_{r+1}(z+g_i)}{f_r(z)},\qquad
 J_r(z)=\{i: V_r(z,i)>1/2\} ,
~~~

using zero ratios at zero denominators. We prove that under $`Z\sim f_r^2`$ and an independent uniform position $i$,

~~~math
 \begin{aligned}
       &\mathbb E|V_r(Z,i)-1_{J_r(Z)}(i)|=o(1),
            \qquad |J_r(Z)|/n\longrightarrow t,
       \\ &W_r(Z,i)-1_{J_r(Z)}(i)\longrightarrow0
                         \qquad\text{in probability}.
 \end{aligned} \tag{7}
~~~

The size convergence is also in probability. We can use (7) at each size differing from $r$ by a fixed integer.

Let $`u_i(Z)`$ be the conditional law of the designated plus draw given $Z$, $`v_i(Z,P)`$ the law of the designated minus draw given $Z,P$, and $`w_i(P)`$ its law given $P$ alone. We have $`V_r(Z,i)=n c_r u_i(Z)`$ by deleting one specified draw. All three probability vectors satisfy (5). Indeed $u$ is obtained by observing the whole minus list, $v$ by observing the whole plus list and $P$, and $w$ by observing $P$. Define

~~~math
                    J(P)=\{i:tn w_i(P)>1/2\}.
~~~

Thus $J(P)$ and $`J_r(Z)`$ both differ from $`J_*`$ by $o(n)$ in mean symmetric difference under the unmarked return law. This proves the first line of (7). Also, under the marked law,

~~~math
             \mathbb E\big|J(P)\triangle J_{r-1}(Z')\big|=o(n).      \tag{8}
~~~

For this assertion keep the same prefix length in the smaller experiment. Its own conditional next-slot law given $P$ differs from $w(P)$ by $o(1)$ in expected total variation there, by the comparison for $P$ and one more draw. Indeed the expected distance of conditional laws is bounded by the sum of the distances of the joint laws and of the marginals of $P$. Apply (5) at $r-1$ to both the prefix and the full minus list to deduce (8).

## The mass accounted for by ordinary endpoint ratios

Given $Z,P$ before marking, the designated slots are independent with laws $u,v$. Consequently the marked law of $Z,P,i$ has density

~~~math
                n^2 c_r^2 u_i(Z)v_i(Z,P)                             \tag{9}
~~~

relative to the unmarked law of $Z,P$ with an independent uniform index $i$. The marked probability of $i\in J(P)$ tends to $t$, by deletion, independence of $i$, and (8).

Under the reference law, by (5), both $`n c_r u_i`$ and $`n c_r v_i`$ differ from $`1_{J(P)}(i)`$ by $o(1)$ in mean absolute value. On the event $i\in J(P)$ and both quantities within $`\delta_n`$ of one, with $`\delta_n\to0`$ sufficiently slowly, the reference mass tends to $t$ and (9) tends uniformly to one. This exhausts the entire limiting marked mass on $J(P)$. In particular $`V_r(Z,i)`$ tends to one there in marked probability.

On the complement, for each fixed $C\gt0$, the marked probability of $i\notin J(P)$ and $`V_r(Z,i)\le C`$ is at most

~~~math
           C\,\mathbb E_{\rm ref}\big[1_{\{i\notin J(P)\}}n c_r v_i(Z,P)\big]
                             =o(1).
~~~

Hence $`V_r(Z,i)`$ tends to infinity there in marked probability. This step is needed because convergence in mean for the two separate factors gives no such control of their product.

Under marking the reciprocal of $`V_r(Z,i)`$ equals $`W_{r-1}(Z',i)`$ exactly. By (8) and independence of $i$ from the remaining lists, its difference from $`1_{J_{r-1}(Z')}(i)`$ tends to zero in probability. This proves the second line of (7) after shifting the size by one.

## Concatenating the shifts

Use the norm $`\|h\|^2=n^{-1}\sum_{i,z}|h(z,i)|^2`$ and the isometry $`(Uh)(z,i)=h(z-g_i,i)`$. View $`f_r`$ also as a function of both variables and put

~~~math
                 h_r(z,i)=1_{J_r(z)}(i) f_r(z).
~~~

Then $`\|h_r\|^2\to t`$ and

~~~math
                            \|h_r-Uh_{r-1}\|=o(1).                    \tag{10}
~~~

Indeed under the probability with weights $`f_r(z)^2/n`$, the set where $`i\in J_r(z)`$ and $`V_r(z,i)=1+o(1)`$ has mass tending to $t$, taking a sufficiently slow tolerance in (7). On this set the shifted weights $`f_{r-1}(z-g_i)^2/n`$ have ratio $1+o(1)$ to the original weights, and $`W_{r-1}(z-g_i,i)=1+o(1)`$. Thus $`i\in J_{r-1}(z-g_i)`$ except for mass $o(1)$ by the reverse statement in (7). The inner product of the two nonnegative functions in (10) is therefore at least $t-o(1)$, which proves (10).

For every fixed positive integer $k$, iterate (10) and use $`0\le h_r\le f_r`$ to get

~~~math
       \langle f_r,U^k f_{r-k}\rangle
                  \ge\langle h_r,U^k h_{r-k}\rangle=t+o(1).           \tag{11}
~~~

Under the Fourier transform $`\widehat f(b)=\sum_z f(z)\chi_b(z)`$ we have $`\widehat f_r=X^r/\sqrt{p_r}`$. The shift by $`k g_i`$ contributes $`\chi_b(k g_i)`$. Thus, conjugating the first factor in the inner product, the left side of (11) is

~~~math
                  \mathbb E_{\nu_r}
                       \left[\sqrt{\frac{p_r}{p_{r-k}}}
                               X^{-k} X(kb)\right].
~~~

The multiplier of $X(kb)$ differs from $\overline\omega^k$ by $o(1)$ in probability by (3). It has second moment one under $`\nu_r`$ for $r\gt k$, so the replacement costs $o(1)$ in expectation. By (4), the modulus of $\overline\omega^k X(kb)$ is at most $t+o(1)$ in probability. Since the real part of its mean is at least $t-o(1)$ and the variables are bounded by one, we get

~~~math
                   \overline\omega^k X(kb)\longrightarrow t
                          \quad\text{in mean square}.                 \tag{12}
~~~

This also holds for negative $k$ by conjugation. Trigonometric approximation proves (2).

In fact both ratios in (7) have a common extension to every fixed number of steps in either direction. For each fixed nonzero integer $k$, under $`Z\sim f_r^2`$ and an independent uniform position $i$,

~~~math
       \boxed{\displaystyle
            \mathbb E\left|
                \frac{f_{r-k}(Z-k g_i)}{f_r(Z)}-1_{J_r(Z)}(i)
                  \right|\longrightarrow0 .}                         \tag{13}
~~~

Indeed the two inner products in (11) now both tend to $t$, also for negative $k$ by exchanging sizes and shifting. The nonnegative difference $`U^k(f_{r-k}-h_{r-k})`$ has inner product $o(1)$ with $`f_r`$ since $`h_r\le f_r`$. Also $`\|U^k h_{r-k}-h_r\|=o(1)`$ by (10). Integrating the absolute difference against $`f_r`$ and using Cauchy–Schwarz gives (13).

## Counting the marked blocks

For block $j$ write $`d_j`$ for its number of plus signs minus its number of minus signs. Write $a,b'$ for the total numbers of marked plus and minus slots, respectively. Then $`\sum_j d_j=a-b'`$. Without conditioning, the requested equalities cost the factor $`\prod_j n^{1-k_j}`$. After identification each block contributes a fresh uniform draw with coefficient $`d_j`$, independently across the blocks.

The return probability after identification divided by $`p_r`$ is therefore

~~~math
     \mathbb E_{\nu_r}
       \left[ X^{-a}\overline X^{-b'}
                   \prod_j X(d_j b)\right].
~~~

The inverse factors cause no difficulty. Their product has second moment $`p_{r-a-b'}/p_r=O(1)`$ by (3), for large $r$. Replacing $`|X|^{-a-b'}`$ by $t^{-a-b'}$ costs $o(1)$ in the expectation. The remaining phase factor is $`\overline\omega^{\sum_j d_j}`$. By (12), each factor $`\overline\omega^{d_j}X(d_j b)`$ tends to $t$ for $`d_j\ne0`$ and is identically one for $`d_j=0`$. Their bounded product thus has mean tending to $`t^{\sum_j\epsilon_j}`$. This gives (1).

These identities constrain both the common endpoints and the frequencies that carry the return probability. They do not by themselves rule out a vanishing full binary rate.
