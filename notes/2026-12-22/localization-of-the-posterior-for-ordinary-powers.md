# Localization of the posterior for ordinary powers

For a long word of ordinary powers, two independent random positions can have **asymptotically independent** tests of the neighboring counts at the very middle of the transition. In particular the [common erasure law](a-common-erasure-experiment-at-the-critical-sample-size.md) cannot extend to all ordinary samples. We give a finite estimate and a lower bound on the cost of one mixed pair of directions.

## Experiment and conclusion

Use the first $n$ powers of a nontorsion algebraic unit $\beta$ of degree $d$ and log Mahler measure $H\le1/1000$. Alternatively take the reduction $x$ of $\beta$ at an $n$-bit prime $p$, assuming

~~~math
                    d\ln(20n)+nH<(n-1)\ln 2.                        \tag{1}
~~~

Write $`y_i=\beta^i`$ or $x^i$, $`0\le i<n`$. At each position independently take either a Bernoulli number of copies of its weight with mean $q$ or a Poisson number of copies with mean $q$. Use one convention throughout, with $`0<q\le1/2`$. The Poisson convention is precisely a Poisson number of independent uniform positions, of mean $nq$. The two conventions are treated separately.

Reveal the list and take an independent fair bit on each occurrence. Let $Z$ be the sum, $\mu$ its law at this fixed list, and for any direction $a$ put

~~~math
   R(a)=\frac{\mu(Z+a)}{\mu(Z)},\qquad
   U(a)=\frac{R(a)}{1+R(a)},\qquad T(a)=\min(1,R(a)).
~~~

All tests use the **same** list and word. With an extra independent fair bit $B$ at $-a$, the posterior probability of $B=1$ given $Z-aB$, evaluated on the event $B=0$, equals $U(a)$. The bounded score $T(a)$ is a $4$-Lipschitz function of $U(a)$, and its conditional mean given the list is the overlap $`1-\|\mu-\tau_a\mu\|_{\rm TV}`$.

Let $M=nq$. For any $f:[0,1]\to[0,1]$ of Lipschitz constant at most four,

~~~math
 \boxed{\displaystyle
    \mathop{\mathrm{Var}}\left(\frac1n\sum_i f(U(y_i))\right)
       \ll \frac{d\ln(2d+2M)}{\sqrt M}
                    +\begin{cases}
                       q &\text{Bernoulli},
                       \\ 0 &\text{Poisson}.
                     \end{cases}}                                   \tag{2}
~~~

The same estimate holds **without** the $q$ term for Bernoulli sampling if each test omits its own queried position from the noise, keeping all the other bits of the same sampled word. Constants are absolute.

When $q\to0$ and $d\ln(2d+2M)=o(\sqrt M)$, the ratios at any fixed number of independent uniform positions converge to independent copies along every subsequence with a limiting one-position law. The law itself need not be specified. In particular take independent uniform positions $i,j$ and a rate with $`\mathbb E T(y_i)=\lambda`$, $`0<\lambda<1`$. Then

~~~math
               \mathbb E T(y_i)T(y_j)=\lambda^2+o(1).               \tag{3}
~~~

A common Bernoulli decision of mean $\lambda$ would give $\lambda$. On ordinary samples we also prove a strictly positive cost for inserting the mixed pair $`(y_i+y_j,-y_j)`$ at this crossing.

## The cost in entropy of a cut

All entropies here are in bits. On a consecutive interval $I$ let $`G_I(q)`$ be the mean entropy of the sum given the list. Split it at any cut into two intervals $`I_1,I_2`$, write $`N=|I|`$, and put

~~~math
        g_I(q)=G_{I_1}(q)+G_{I_2}(q)-G_I(q).
~~~

For $0\le q\le1$,

~~~math
               0\le g_I(q)\ll d\ln(2d+2Nq).                         \tag{4}
~~~

At a fixed list the difference is the entropy of the first sum given the total, since the two partial sums are independent. At the unit, for any prescribed total the possible first sums differ from a fixed one by values which can also be written as differences on the second part. If the list has $K$ occurrences, after dividing by the power at the cut, these are algebraic integers of size at most $K$ at every embedding. Indeed use the left expression in strictly negative powers where the conjugate modulus is at least one and the right expression in nonnegative powers otherwise. Thus there are at most $(C(1+K))^d$ such values, by dividing each real axis and each axis of a complex plane into intervals of length $1/3$. Two distinct values in a single cell would have a nonzero integer norm of their difference with absolute value below one. Jensen gives (4).

For reductions, on $K\le 2n$ every equality of two binary readings agrees with that at the unit. A nonzero difference at the unit has log absolute norm bounded by $`d\ln(2n)+nH<\ln p`$, so it cannot vanish on reduction. On $K>2n$ charge the trivial entropy bound $K$. This contributes $O(1)$ even in the Poisson case by the exponential tail at mean at most $n$.

## Smoothing the loss at one position

For noise $W$ on a fixed list write $`I_W(a)`$ for the information of an additional fair bit $B$ given $W-aB$, and suppress the list in the notation. In the Bernoulli case omit the queried position $i$ from the noise in this section. In the Poisson case use all occurrences. Write $`W_I^{(i)}`$ for this noise on $I$, with the same convention on every subinterval. Differentiation gives

~~~math
       G_I'(q)=\sum_{i\in I}\mathbb E I_{W_I^{(i)}}(y_i).
~~~

For Bernoulli sampling vary one inclusion probability at a time. For Poisson sampling differentiation in one mean replaces the function by its increment on adding one occurrence, by shifting the series index. The entropy is bounded by the number of occurrences, justifying these derivatives. The sign of the extra bit only translates the sum law.

Let $I(i)$ denote the half containing $i$ for the specified cut. Then

~~~math
 \begin{aligned}
   g_I'(q)&=\sum_{i\in I}\mathbb E
     \left[I_{W_{I(i)}^{(i)}}(y_i)-I_{W_I^{(i)}}(y_i)\right]\ge0,
   \\ \frac{g_I'(q)}N&\ll \frac{d\ln(2d+2Nq)}{\sqrt{Nq}}.
 \end{aligned}                                                       \tag{5}
~~~

The sign follows from data processing for each fixed list, since the rest of the interval adds independent noise. For the bound we can assume $Nq\ge1$. As a function of $q$ the derivative is a sum with nonnegative coefficients of terms

~~~math
          q^k(1-q)^{N-1-k}
           \quad\text{or}\quad e^{-Nq}q^k
~~~

respectively, by conditioning on the lists. Put $\sigma=\tfrac18\sqrt{q/N}$. For every such term its integral from $q-\sigma$ to $q+\sigma$ is at least a constant times $\sigma$ times its value at $q$. To see this, choose the right half when $k\ge (N-1)q$ in the first case or $k\ge Nq$ in the second, and the left half otherwise. On this half the ratio of the term at $q+s$ to the term at $q$ is bounded below by that same ratio at the real threshold value of $k$, by monotonicity in $k$. There the log ratio has zero first derivative at $s=0$ and absolute second derivative $O(N/q)$ on the window, since $q\le1/2$ and $\sigma\le q/8$. This proves the integral bound. Summing and applying (4) at the upper end gives (5).

## Local posteriors and variance

Let $`U_i^I`$ denote the posterior score $`U(y_i)`$ formed from $`W_I^{(i)}`$ evaluated at its sampled value. Couple the full interval and its parts by restriction of the same list and bits. Then

~~~math
          \sum_{i\in I}\mathbb E|U_i^I-U_i^{I(i)}|^2
                       \ll g_I'(q).                                 \tag{6}
~~~

Indeed introduce the same extra bit $B$ on the two lists. Given the lists, the shorter observation $`W_{I(i)}^{(i)}-y_iB`$ produces the longer one by adding independent noise. Their difference in information is the expected relative entropy of the shorter posterior against the longer posterior. Pinsker bounds the expected squared difference of the posterior probabilities by a constant times this cost. Restricting to $B=0$ costs at most a factor two and gives exactly the scores being compared.

Put $`A_I=N^{-1}\sum_{i\in I} f(U_i^I)`$ and let $`s_I`$ be its standard deviation. Split each interval with $N\ge2$ at the midpoint with either rounding. By (5)–(6), Jensen and independence of the restricted lists and words,

~~~math
     s_I\le \left(\sum_{a=1}^2 (|I_a|/N)^2 s_{I_a}^2\right)^{1/2}
            +C\left(\frac{d\ln(2d+2Nq)}{\sqrt{Nq}}\right)^{1/2}.
~~~

Inductively $`s_I`$ is bounded by an absolute constant times the expression multiplying $C$. In fact the first term under this induction uses at most the fraction
$`\left(\sum_a(|I_a|/N)^{3/2}\right)^{1/2}\le (2/3)^{1/4}<1`$
of the prospective bound. Singletons use the trivial bound. This proves (2) for the scores with our differentiation convention. For Bernoulli sampling the ordinary unmodified score differs only if its queried site was selected. By Jensen the expected squared difference of the two averages is at most $q$, proving (2) as stated.

For independent uniform positions the scores are conditionally independent samples from the empirical distribution at fixed list and bits. Thus (2) gives (3), and likewise factorization up to $o(1)$ for products of any fixed number of bounded Lipschitz tests, by rescaling and telescoping. The transformation $R\mapsto U$ is continuous and one-to-one. Since $`\mathbb E R(y_i)\le1`$ by summing translated probabilities over the original support, the ratios are tight and the factorization gives the stated joint convergence. Sampling without replacement changes these conclusions by $o(1)$.

## Adding cross edges

There is also a comparison that needs no arithmetic assumptions. Add an independent random list of other weights with independent fair bits, revealing that list as well. These could be weights involving positions on both sides of a cut. Write $`C_0`$ for the mean number of additional bits. For a uniform independent test position $i$, let $`U_i^+`$ be the new score formed with the enlarged noise on the full interval. Under the natural coupling,

~~~math
      \mathbb E |U_i^+-U(y_i)|^2
       \ll \frac{C_0}{\sqrt M}
                    +\begin{cases}
                       q &\text{Bernoulli},
                       \\ 0 &\text{Poisson}.
                     \end{cases}                                    \tag{7}
~~~

Indeed freeze the law of the added list at the parameter of interest. At a variable ordinary sampling rate $s$, the mean increase in entropy from adding this list lies between zero and $`C_0`$. Its negative derivative is a sum of the nonnegative information losses on adding the new noise at each test position, with the same conventions as in (5). Thus the integral argument gives mean loss $`O(C_0/\sqrt M)`$ and the posterior comparison (6) gives (7). For Bernoulli sampling passing from the omitted test to the full list again costs at most $O(q)$.

For instance a Poisson mixture of ordinary singleton draws and independent pairs of weights on random edges is within this comparison by thinning into independent lists. If the ordinary mean is $M$ and each added edge supplies at most two bits, $o(\sqrt M)$ edges in expectation suffice for negligible mean square changes when $M\to\infty$. This corresponds to a fraction $o(M^{-1/2})$ of the ordinary mean. We improve this scale below using the arithmetic of the original list. An $o(\sqrt M)$ change of the ordinary mean itself is harmless too. Couple the two ordinary rates by inclusion. The information loss averaged over positions is the difference of the corresponding means of the information at the two rates. For the full list, regardless of the arithmetic of its labels, this difference is bounded by the total variation distance of the two count laws, since conditioned on the count the list law is the same. For rates $q,q'$ with $q'/q\to1$ and $q\le1/2$ the distance is $`O(n|q'-q|/\sqrt M)`$ by Pinsker applied to the Bernoulli product or Poisson count. Apply the same posterior comparison as in (6).

This reasoning also permits a mutually exclusive Bernoulli choice at each position. Independently at each position choose an ordinary bit with probability $q$, a cross edge supplying at most two bits with probability $s$, or nothing. Edge labels may be sampled independently of the choices of ordinary bits, given the edge positions. If $q\to0$, $M\to\infty$ and $ns=o(\sqrt M)$, first expose the edge positions and generate a Bernoulli list of rate $q/(1-s)$ independent of the edges. Suppress its bits at edge positions to obtain the ordinary sublist of marginal rate $q$. The actual mixed list lies between this sublist and the enlarged list retaining the suppressed bits as well as the edges. Information is monotone under both additions at fixed lists. The total mean information loss between the two extremes is $o(1)$ by the change of ordinary rate followed by (7)'s information estimate. Applying (6) to this coupling proves negligible change also for the mixed list. These comparison bounds give a sufficient scale for transferring probabilities, without asserting its optimality.

## A larger range for the added edges on powers

In the arithmetic setting of (1) there is a stronger comparison that can allow many more than $\sqrt M$ added edges. Put $`D_0=d\ln(2d)`$. If

~~~math
               q\to0,\qquad D_0=o(\sqrt M),\qquad
                         C_0=o(M/D_0),
~~~

the mean square change on the left of (7) tends to zero. Thus in this range a vanishing change holds for an independent edge list with a fraction $o(1/(d\ln(2d)))$ of the ordinary mean. This assertion uses no bounds on the sizes or spans of the edge coefficients.

Let $J(q)$ be the mean information at a uniform position with the sampling convention of (5), so $`J(q)=G_{[0,n)}'(q)/n`$. Whenever $q\le1/4$, $`0<\eta\le1`$, and $1\le K\le M$, we have

~~~math
    0\le J(q)-J((1+\eta)q)
       \ll \frac{d\ln(2d+2K)}{\sqrt K}+\eta\sqrt K .                \tag{7a}
~~~

In fact partition the interval by repeated midpoint cuts to a common depth $`\lfloor\log_2(M/K)\rfloor`$. At the bottom the interval lengths are comparable to $K/q$. The length-weighted mean of the information on the restricted lists differs from the full value by at most the first term in (7a), at either rate. To see this telescope (5) over levels. At $j$ levels above the bottom the cost is
$O(d(\ln(2d+2K)+j)/\sqrt{2^j K})$, since the interval lengths are comparable to $2^jK/q$. These costs sum to the stated bound. On each bottom interval compare the distributions of the lists at the two rates by Pinsker as above. The divergence is $O(K\eta^2)$, including when a specified position is omitted. This bounds the change of each mean information by $O(\eta\sqrt K)$ and proves (7a).

Freeze the law of the independent extra list as before, and let $J^+(s)$ be the corresponding mean information at variable ordinary rate $s$. This too decreases under addition of ordinary sites. By the same entropy derivative used in (7), the integral of $J(s)-J^+(s)$ over any interval of rates is at most $`C_0/n`$. Hence

~~~math
 \begin{aligned}
 J(q)-J^+(q)
    &\le J(q)-J((1+\eta)q)
       +\frac{1}{\eta q}\int_q^{(1+\eta)q}(J(s)-J^+(s))\,ds
    \\ &\ll \frac{d\ln(2d+2K)}{\sqrt K}
                    +\eta\sqrt K+\frac{C_0}{\eta M}.
 \end{aligned} \tag{7b}
~~~

Choose $`\sqrt K=A D_0`$ for an arbitrarily large fixed $A$, and $`\eta=1/(A^2 D_0)`$. Along the indicated sequences these choices fit eventually. The first two errors together are $O((1+\ln A)/A)$ uniformly in $d$, and the last tends to zero at fixed $A$. Sending $A$ to infinity and applying (6) proves the stronger assertion. The change of ordinary rate comparison likewise holds for relative changes $`o(1/D_0)`$ by (7a). Consequently the mutually exclusive construction above works also for $`ns=o(M/D_0)`$, by the same enlargement.

There is a related restriction on the width of the transition. For two fixed levels $`0<\lambda_1<\lambda_2<1`$ of the mean overlap, at rates $`q_1<q_2`$ with $`q_1\to0`$ and $`D_0=o(\sqrt{nq_1})`$, one must have

~~~math
                 q_2-q_1\gg_{\lambda_1,\lambda_2} q_1/D_0 .
~~~

Otherwise on a subsequence the relative change is $`o(1/D_0)`$ and the two mean overlaps differ by $o(1)$, by the posterior comparison and the Lipschitz bound on the score.

## A mixed pair has positive cost

Take independent uniform $i,j$ and write $`a=y_i`$, $`b=y_j`$. For any fixed list and directions $c,e$, let $D(c,e)$ be the conditional mutual information of two extra independent fair bits given the sum of their contributions in directions $c,e$ and the noise, as in the [rectangle argument](two-rectangles-control-the-posterior-of-a-binary-sum.md#a-finite-inequality). The cost does not change when either direction changes sign, by complementing its bit. We have

~~~math
 \begin{aligned}
  \mathbb E D(a,b)&\ll M^{-1/2}+
                         q\,1_{\{\text{Bernoulli}\}},

  \\ \frac{\lambda(1-\lambda)^2}{2}
      &\le \sqrt{\mathop{\mathrm{Var}} A}
             +C\left(\sqrt{\mathbb E D(a,b)}
                       +\sqrt{\mathbb E D(a+b,-b)}\right),

  \\ A&=\frac1n\sum_i T(y_i),\qquad \lambda=\mathbb E A.
 \end{aligned}                                                       \tag{8}
~~~

The first bound is the information estimate in (7) with just one extra bit in the independently chosen direction $b$. Indeed the information lost in direction $a$ is precisely $D(a,b)$. The extra $q$ term pays for including a queried site in the Bernoulli case.

For the second, put $`L_c=\sqrt{R(c)}`$ and $`W_b=(1-(L_b+L_{-b})/2)_+`$. The [translated rectangle estimate (2)](two-rectangles-control-the-posterior-of-a-binary-sum.md#a-finite-inequality) gives

~~~math
               \mathbb E|L_{c+e}-L_cL_e|\ll\sqrt{\mathbb E D(c,e)}
~~~

for directions chosen independently of the noise bits given the list. Indeed multiplication by the probability of the base point cancels the denominator. For the particular directions above we have the pointwise inequality

~~~math
          T(a)W_b\le |L_a-L_{a+b}L_{-b}|
                                  +2|L_{a+b}-L_aL_b|.
~~~

On $`W_b>0`$ use $`T(a)\le L_a`$, $`L_{-b}\le2`$ and $`W_b\le1-L_bL_{-b}`$ by the arithmetic-geometric mean inequality. On the other hand $`\mathbb E L_b=\mathbb E L_{-b}`$ is the mean Hellinger affinity of the list law and its translate. The total variation distance is at most $\sqrt{2(1-\text{affinity})}$, by Cauchy–Schwarz applied to the difference of squares of the square roots of the probabilities. Hence $`\mathbb E W_b\ge 1-\mathbb E L_b\ge (1-\lambda)^2/2`$. Averaging over $i$ first gives $`\mathbb E T(a)W_b=\mathbb E A W_b\ge\lambda\mathbb E W_b-\sqrt{\mathop{\mathrm{Var}}A}`$. This proves (8).

It follows that whenever the right side of (2) tends to zero and $\lambda$ stays in a fixed closed subinterval of $(0,1)$, one has

~~~math
                       \mathbb E D(a+b,-b)\gg_\lambda 1.             \tag{9}
~~~

Thus even an unknown limiting ratio law has a positive obstruction to the mixed rectangle vanishing. By (7b) and the same variance comparison the second line of (8) can also be used after adding $`o(M/D_0)`$ independent edges carrying bounded numbers of bits, when $q\to0$ and $`D_0=o(\sqrt M)`$. For the first line on this enlarged list, hold the extra noise fixed in law and apply the proof of (7) with that noise already present, adding the single fresh direction $b$ last.

## At the crossings under failure of uniform growth

Suppose there is no uniform positive exponential lower bound for the number of distinct binary subset sums of the first $n$ ordinary powers at all sufficiently large $n$-bit primes with multiplier of order at least $n$. There are then inputs with order greater than $p^{1/3}$ on which (3) and (9) hold at **every fixed** overlap level $`0<\lambda<1`$ for either sampling convention. In fact take units with $H\to0$ and use [arbitrarily large reducing primes for each unit](a-two-radius-test-at-an-arbitrarily-slowly-growing-position.md#moving-the-test-towards-the-start), choosing the lengths so large that

~~~math
          d\ln(20n)=o(\sqrt{nH}),\qquad nH\to\infty .
~~~

This gives (1). If $S$ denotes the natural log of the full ordinary count, put $\rho=H/\ln2$. As in the [homogeneous entropy comparison (5)](a-common-erasure-experiment-at-the-critical-sample-size.md#two-homogeneous-entropies), we have for each fixed $t>0$

~~~math
         S\sim nH,\qquad
         \frac{G_{[0,n)}(t\rho)}{n\rho}\longrightarrow\min(t,1).
~~~

For clarity, in the [sampling theorem (3)](the-rank-of-translated-polynomial-spaces-and-entropy-of-paired-bits.md#the-sampling-theorem) take the alphabet $`\{0,1\}`$ with a single color. For the Bernoulli sample condition on the count, uniformizing the sites. Its count divided by $n\rho$ tends to $t$ in probability with bounded second moments, so the entropy bound by the count permits averaging. The same theorem at a fixed count nearest $n\rho$ bounds $S$ below. For the upper bound, at every embedding the size of a full reading is at most $`n\max(1,|\beta'|)^{n-1}`$ with $\beta'$ the conjugate there. Counting cells as in (4) gives $S\le nH+O(d\ln(6n))$. For Poisson sampling retain one copy at occupied sites, obtaining rate $1-e^{-t\rho}$ in the Bernoulli model. The additional copies change entropy by at most their expected number $O(n\rho^2)$.

For either convention $`G_{[0,n)}`$ is concave by the derivative formula and data processing on adding noise. Thus the information of a uniform independent test bit, averaged over the list and its location, tends to one at $q=t\rho$ for $`0<t<1`$, and to zero for $t>1$. Indeed use left and right secants and include the queried site in the Bernoulli case at cost at most $q$. The mean overlap $\mathbb E A$ then tends to zero and one, respectively. The first follows from the information upper bound by one minus overlap. For the second apply Pinsker to the two conditional laws of the test output versus their equally weighted mixture.

The mean overlap is continuous by the sampling laws and nondecreasing by convolution. It starts at zero. Hence for every fixed $`0<\lambda<1`$ the first crossing $`q_\lambda`$ exists eventually and satisfies

~~~math
                   q_\lambda\sim\rho\sim\frac{S}{n\ln2}.
~~~

The right side of (2) tends to zero at those rates. All the claims follow. If one or both of the queried positions are omitted in the experiment at the crossing, the change in joint test probabilities is at most $`2q_\lambda`$ by coupling. The crossing defined with omission also has the same asymptotic.

The length choice matters. At a general input the estimates leave open dependence when the entropy cost of a cut is comparable to the square root of the expected number of sampled positions, or when sufficiently many mixed directions are inserted. Consequently a vanishing cost for this rectangle in a different sampling experiment could coexist with its positive cost here. An absolute lower bound for the ordinary growth rate remains open.
