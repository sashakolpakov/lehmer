# A common erasure experiment at the critical sample size

Suppose there is no absolute $c>0$ for which the first $n$ powers of every multiplier of order at least $n$ at every sufficiently large $n$-bit prime have at least $\exp(cn)$ distinct binary subset sums. We obtain a constraint on **ratios of counts in individual adjacent fibers**, including at the middle of the transition. The simplest version uses just the multipliers $1,2,3$ on top of the powers.

## A finite experiment

At an $n$-bit prime $p$ take $x$ of order greater than $p^{1/3}$. Choose $J$ uniformly from $0,\ldots,n-1$. Use independent choices at each other site. For $0\le q\le1$ do the following.

* At $`i<J`$ retain the site with probability $q$. If retained, pick a pair $(a,b)$ from a menu, then choose one of its two members with equal probability. Supply **one** weight, that member times $x^i$.
* At $i>J$ retain with probability $q/2$. If retained, pick a pair by the same rule. Supply **both** weights $ax^i,bx^i$.
* Exclude site $J$. Reveal the list, including its positions and labels. Take an independent fair bit on each weight. Let $Z$ be their sum and $r(y)$ the number of bit words giving $y$, with the list held fixed.

The **small menu** chooses $(1,2)$ or $(1,3)$ with equal probabilities. For a shift $P$ put

~~~math
       R(P)=\frac{r(Z+x^J P)}{r(Z)},\qquad
       F(q)=\mathbb E\min(1,R(1)).
~~~

Here $Z$ is sampled by a uniform word. The denominator is positive. Given the list the inner average counts the maximum fraction of words that can be paired injectively with words one unit $x^J$ further along. Consequently $F$ is nondecreasing by convolution and continuous by finite sampling. For $`0<\lambda<1`$ let $`q_\lambda`$ be the first rate with $F(q)=\lambda$ if it exists.

**Conclusion under failure.** There would be a sequence of such prime inputs with $S$ the natural log of the original binary count, $S/n\to0$ and $S\to\infty$, where for every fixed $`0<\lambda<1`$ the crossing exists eventually and

~~~math
 \boxed{\displaystyle
       q_\lambda\sim\frac{S}{n\ln2},\qquad
       (R(1),R(-1))\ \Longrightarrow\ (E,E)
           \quad\text{at }q_\lambda,\quad
              \Pr(E=1)=\lambda,\quad\Pr(E=0)=1-\lambda .}            \tag{1}
~~~

At half overlap, with probability approaching one half the two neighboring counts are both asymptotic to the observed count, and with probability approaching one half both are negligible relative to it. Intermediate ratios have vanishing probability. This concerns the joint law of the list and the sampled word.

## Extending the list of shifts

There is also **one menu for all fixed polynomial tests**. Enumerate all ordered pairs $(A,B)$ of integer polynomials with

~~~math
        A,B\ne0,\qquad A\ne\pm B ,
~~~

starting with $(1,2),(1,3)$. One may order the rest by increasing sum of degrees and absolute coefficients, breaking ties lexicographically on coefficient lists. At length $n$ give entry $i$ mass $2^{-i}$ for $1\le i\le n$, adding the remaining mass to the first. Take any prescribed integer stride $l=l(n)\ge1$ with $l=o(n)$. Evaluate both polynomials at $x^l$ modulo $p$ to obtain the pair. Even coincidences in this finite procedure simply use separate bits.

With this menu the same prime sequence and the same asymptotic for its crossing apply. For **every finite list** of fixed nonzero integer polynomials $`P_1,\ldots,P_m`$,

~~~math
 \boxed{\displaystyle
   \big(R(P_1(x^l)),\ldots,R(P_m(x^l))\big)
                        \ \Longrightarrow\ (E,\ldots,E) .}           \tag{2}
~~~

In particular the decision is common to all the tested translations. The distribution of the menu is fixed before the test polynomials are specified. The result allows $l=1$ and $l=\lfloor\sqrt n\rfloor$, for example, each with its own experiment.

For either menu even the crossing at $\lambda=1/2$ cannot tend to zero under uniform exponential growth, as shown at the end. A uniform obstruction to (1) or (2) at small $q$ would therefore suffice. The estimates here do not provide that obstruction.

## An exact comparison across the cut

Use bits for information. On the whole interval let $`G_s(u)`$ be the mean entropy of the sum at single sites of probability $u$ throughout, with the list known. Let $`G_p(w)`$ use pairs at probability $w/2$ throughout. Here the subscript $p$ denotes pairs. In the experiment leaving out $J$ use $u$ on the left and $w/2$ on the right. At each fixed list take $I(a),I(a,b),D(a,b)$ as in the [two-rectangle inequality](two-rectangles-control-the-posterior-of-a-binary-sum.md#a-finite-inequality), using noise $Z/x^J$. For a fresh independent menu pair set

~~~math
       U(u,w)=\tfrac12\mathbb E[I(a)+I(b)],\qquad
       V(u,w)=\tfrac12\mathbb E I(a,b).
~~~

Thus $0\le V\le U\le1$ and both quantities decrease weakly in each argument, by data processing on adding independent noise. Replacing the single site rule by the pair rule, from right to left, gives the exact identity

~~~math
       \frac{G_s(u)-G_p(w)}n=u U(u,w)-w V(u,w).                      \tag{3}
~~~

Indeed at the site being replaced the entropy increments over omitting that site are the indicated informations multiplied by the respective retention probabilities. Averaging over the location gives (3).

At equal rates the left side divided by $q>0$ is $\mathbb E D(a,b)/2$. In particular let $T$ be the posterior bias for an extra fair bit at $x^J$ given the resulting sum and the list. For either menu, since both special pairs have probabilities bounded below, the [finite estimate (1)](two-rectangles-control-the-posterior-of-a-binary-sum.md#a-finite-inequality) gives

~~~math
       \boxed{\displaystyle
       \mathbb E T^2(1-T^2)\ll
            \left(\frac{G_s(q)-G_p(q)}{nq}\right)^{1/2}.}            \tag{4}
~~~

This bound uses no asymptotic hypothesis or order condition.

## Two homogeneous entropies

Under failure use the [units and large reducing primes](a-two-radius-test-at-an-arbitrarily-slowly-growing-position.md#moving-the-test-towards-the-start) with respective degree $d$ and positive log Mahler measure $H\to0$. Thus $d\ln(6n)=o(nH)$ and the reduced multiplier is $x$ of order greater than $p^{1/3}$. Put $\rho=H/\ln2$. For either menu and fixed $t>0$,

~~~math
       \frac{G_s(t\rho)}{n\rho},\quad
       \frac{G_p(t\rho)}{n\rho}
                  \longrightarrow\min(t,1),\qquad S\sim nH .         \tag{5}
~~~

Here are the details. First restrict to a fixed finite initial part of the menu, sending all later choices to the first pair. At a selected site use one of the alphabets
$`\{0,A\},\{0,B\}`$ or $`\{0,A,B,A+B\}`$, with uniform digits. All these alphabets have distinct entries because the two directions are nonzero and unequal up to sign. By the [translated space estimate (3)](the-rank-of-translated-polynomial-spaces-and-entropy-of-paired-bits.md#the-sampling-theorem), for a uniform $k$-set with $k/(nH)$ tending to a positive finite limit, the mean entropy in bits is $`\min(k\log_2 b,n\rho)+o(n\rho)`$ for common alphabet size $b=2$ or $4$. Treat the choice of member of the pair as part of the color in the single experiment.

For fixed menu cutoff all coefficients are bounded in total absolute sum by $O(n)$ at width $n+O(l)$. The [embedding count](two-adjacent-powers-at-the-critical-sample-size.md#how-the-finite-experiment-recovers-the-limit) bounds the log number of readings by $(n+O(l))H+O(d\ln(6n))=nH+o(nH)$, and the same bound on the log absolute norm of a nonzero difference guarantees agreement on reduction. Every fixed nonzero test polynomial remains nonzero here, since the degrees of the $`l`$th powers tend to infinity by the residue class argument. The simple bound by alphabet size gives the other upper bound. Applying the binary lower bound at $k$ nearest $n\rho$ also gives the lower estimate for $S$.

Condition on the number selected, which divided by $n\rho$ tends in probability to $t$ or $t/2$ respectively, with bounded second moments. This proves (5) for the fixed cutoff. Changing any one menu label changes the entropy by at most two bits by conditioning on its bits. The expected effect of cutting off after $K$ entries is therefore $`O(tn\rho\,2^{-K})`$. Let $K$ increase to get (5), also along moving $t$ tending to any fixed positive constant by monotonicity.

## The transition and the ratios

In (3) put $u=\alpha\rho$, $w=\gamma\rho$. For $`0<\alpha<\gamma<1`$,

~~~math
      (\gamma-\alpha)(1-V)+\alpha(U-V)\longrightarrow0 .
~~~

Thus $V,U\to1$, also at the common rate $\alpha\rho$ by monotonicity. For $\alpha>\gamma>1$,

~~~math
            (\alpha-\gamma)U+\gamma(U-V)\longrightarrow0 .
~~~

Thus $U,V\to0$, also at the common rate $\alpha\rho$. The direction $1$ has positive fixed weight in $U$. Consequently the information for that direction tends to one below the transition and zero above. Its mean overlap tends to zero and one respectively by (1) of the [two-rectangle estimate](two-rectangles-control-the-posterior-of-a-binary-sum.md#a-finite-inequality), since (3) and (5) give vanishing mean cost at each of these equal rates. This proves existence and $`q_\lambda/\rho\to1`$.

In fact take **any** rates with $q/\rho\to1$. By (3) and (5), $\mathbb E D(a,b)\to0$ for every fixed pair having positive limiting weight, with its directions evaluated as in the menu. Consider the random array $R(P)$, indexed by integers for the small menu or by polynomials evaluated at $x^l$ for the larger menu. Each entry has mean at most one, by summing the translated masses over the support of the initial law. Thus these countably many coordinates are jointly tight, by assigning summably small tail probabilities to successive coordinates. Work in any subsequential limit and continue to denote it by $R$. We have $R(0)=1$ and finite nonnegative entries almost surely.

For every tested pair and every fixed offset $P$ the following holds almost surely in the limit, with the polynomial labels used as indices in the larger experiment,

~~~math
                R(P)R(P+a+b)=R(P+a)R(P+b).                          \tag{6}
~~~

Indeed before passing to the limit the mean absolute difference of the **square roots** of the products is at most $O(\sqrt{\mathbb E D(a,b)})$. Given the list, multiplication by the probability of the base point cancels the denominator and gives a subsum of the translated [rectangle estimate (2)](two-rectangles-control-the-posterior-of-a-binary-sum.md#a-finite-inequality). All identities hold simultaneously by countability.

By the [atom ratio estimate (3)](two-rectangles-control-the-posterior-of-a-binary-sum.md#one-word-in-a-fiber), $`R(1),R(-1)\in\{0,1\}`$ almost surely. Reflection of the translation gives the same costs by complementing both bits. Applying (6) for $(1,2)$ at offsets $-1,-2$ yields

~~~math
                 R(-1)R(2)=R(1),\qquad R(-2)R(1)=R(-1).
~~~

Thus the two decisions coincide. Since $`F(q_\lambda)=\lambda`$ involves the bounded continuous function $\min(1,R(1))$, their common value has the required law. This proves (1).

For the larger menu, every nonzero polynomial $P$ has both tests $(P,2P)$ and $(P,3P)$. Thus $`R(P)\in\{0,1\}`$ almost surely. If $P\ne 1$, then $(P,1-P)$ is valid since $2P=1$ is impossible in $\mathbb Z[U]$. Equation (6) at offset zero gives $R(1)=R(P)R(1-P)$. Conversely when $P\ne\pm1$ choose a sign $s=\pm1$ with $P\ne2s$. The valid pair $(s,P-s)$ gives $R(P)=R(s)R(P-s)$. This proves (2) by identifying every subsequential limit.

## One threshold for several prescribed levels

Give each site one independent uniform flag and keep it when that flag is at most its rate. Use the same labels and bits at every level. The convergence in (1) and (2) then holds jointly for any finite set of prescribed levels $\lambda$, with

~~~math
                  E_\lambda=1_{\{W\le\lambda\}},
               \qquad W\text{ uniform on }[0,1]                     \tag{7}
~~~

using the **same** $W$ for all the levels and all the shifts within the chosen experiment.

Indeed at the larger of two rates the noise is the earlier noise plus an independent sum, given all the masks and labels. For the ratio at $1$, writing subscripts for earlier and later rates, we have

~~~math
       \mathbb E[R_1(1)\mid Z_2,\text{ lists}]\le R_2(1).
~~~

To see this, convolve the shifted earlier mass function, restricted to base points of positive earlier mass, with the law of the added noise. Removing the restriction gives the whole shifted later mass function. Thus for $`0<\epsilon<1/2`$ the probability of $`R_1(1)>1/2`$ and $`R_2(1)<\epsilon`$ is at most $2\epsilon$. Every joint limit has ordered decisions, which together with their marginal probabilities gives (7). This is a limiting assertion. Individual ratios need not be monotone in a finite sample.

## What uniform exponential growth would imply

For a given input let $m$ be the largest number of the original $n$ sites with distinct binary sums on that sublist. We have the finite inequality, independent of the menu,

~~~math
                       F(q)\le \frac{2(2n-1)q}{m}.                  \tag{8}
~~~

Fix $J$ before forming the list. On all $2n-1$ positions starting at zero use independent copies of both mechanisms at every site, with rates $q,q/2$ respectively. The expected number of bits is $2(2n-1)q$. At each shift $j$ in an $m$-site set with distinct sums, the translated original experiment is contained in this enlarged experiment by using only the appropriate copies on the two sides. The expected overlap at $x^{J+j}$ in the enlarged experiment is therefore at least the original one at $x^J$, conditional on $J$.

At fixed enlarged list, the sum of overlaps at the $m$ shifts is at most the number of bits on that list by the [information argument for (4)](../2026-12-21/when-one-power-becomes-hard-to-detect-in-random-order.md#any-nonzero-translation). It uses just the distinctness of the $m$-bit readings after multiplication by $x^J$ and the entropy upper bound for the added noise. Average to get (8). The [shattering estimate](../2026-12-21/when-one-power-becomes-hard-to-detect-in-random-order.md#the-late-tail) gives $S\le m\ln(en/m)$, by taking the parameter $m/n$ in its binomial estimate and using $(1+m/n)^n\le e^m$. Uniform growth would therefore force $m\gg n$. Thus $F(q)\to0$ whenever $q\to0$ under that hypothesis.

## One finite obstruction that would suffice

Take just the small menu and $`q=q_{1/2}`$ when the crossing exists. For $R=R(1)$ put

~~~math
             J_*(q)=\mathbb E\min\{1,R,|1-R|\}.
~~~

Uniform exponential growth is equivalent to a fixed positive lower bound for $`q_{1/2}+J_*(q_{1/2})`$ at all sufficiently large inputs with a crossing. Indeed (8) proves one direction, and (1) with the bounded continuous test in $`J_*`$ proves the other. This test asks for a positive fraction of words with a neighboring count that is appreciable and also detectably different, if the rate at half overlap is small. The existence of the lower bound is open.
