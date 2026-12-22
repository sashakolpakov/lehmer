# A jump of unit mass for two-draw predictions on random lists

The [two-position chain](a-two-position-chain-interpolates-coordinate-capture.md#the-chain-for-one-sum) measures how much a sum reveals about the counts in a random word. On the original list the comparison spans many different word lengths. On a random list we obtain a transition of known location and **unit height**. The ratio between the two lengths can be arbitrarily close to one, fixed independently of the prime.

## A finite test at two word lengths

Take an $n$-bit prime, $x$ of order at least $n$ and

~~~math
        S=\log_2\left|\left\{\sum_{i\in B}x^i:B\subseteq[0,n)\right\}\right|,
          \qquad w=\lceil S\rceil .
~~~

Sample a list $A$ of $w$ independent uniform members of $1,x,\ldots,x^{n-1}$, **with replacement**. The list is disclosed, and two entries of equal value have separate labels.

At fixed $A$, draw a uniform ordered word of length $j$ on its $w$ labels. Let $N$ be the counts of the labels and let $Z$ be the sum of the corresponding entries in the prime field. Given the sum, independently resample a word uniformly with this sum and write $N'$ for its counts. Define

~~~math
     d_j(A)=\frac1{2j}\mathbb E[\|N-N'\|_2^2\mid A]
            =\frac1j\mathbb E[\mathop{\mathrm{tr}}
                              \mathop{\mathrm{Cov}}(N\mid Z,A)\mid A].
~~~

The sequence increases weakly in $j$ and is bounded by $1-1/w$, by the [variance argument](a-two-position-chain-interpolates-coordinate-capture.md#the-chain-for-one-sum).

**Two-length test.** Uniform exponential growth is equivalent to the following open inequality for some absolute $\epsilon>0$ at all sufficiently large eligible inputs,

~~~math
       \boxed{\displaystyle
          \mathbb E_A\big[d_{\lfloor w/2\rfloor}(A)
                    -d_{\lfloor w/4\rfloor}(A)\big]\le1-\epsilon.}    \tag{1}
~~~

It suffices to test orders above $p^{1/3}$. Both lengths can be changed. Write $h(t)$ for the entropy in nats of a Poisson variable of mean $t$ and let $\tau$ be the unique positive solution of $h(\tau)=\ln2$. Any two fixed positive rates $`a<\tau<b`$ work in (1), using lengths $\lfloor bw\rfloor$ and $\lfloor aw\rfloor$. In particular $`1/4<\tau<1/2`$. Indeed the geometric entropy upper bound gives $`h(1/4)\le(5/4)\ln(5/4)+(\ln4)/4<\ln2`$, and $h(1/2)\ge(1+\ln2)/2$ by the Poisson mass function. Strict increase follows from $h'(t)=\mathbb E\ln((1+X)/t)>0$ for $X\sim\mathrm{Pois}(t)$, by Jensen and $t\mathbb E[1/(1+X)]=1-e^{-t}$.

We prove the following stronger direction. Under failure of growth there are inputs of order above $p^{1/3}$ on which for each fixed $t>0$, $t\ne\tau$,

~~~math
        \boxed{\displaystyle
             d_{\lfloor tw\rfloor}(A)
                     \longrightarrow\mathbf1_{\{t>\tau\}} .}        \tag{2}
~~~

Convergence is in probability over the list and in mean. The conclusion (2) itself holds also for uniform lists without replacement. Only the elementary converse below uses repeated labels.

## Why uniform growth prevents the jump

For a fixed list with $D$ distinct entries, $`d_1(A)=1-D/w`$. Indeed an entry of multiplicity $m$ has posterior uniform on those $m$ labels when drawn. Therefore

~~~math
       \mathbb E_A d_1=1-\frac nw\big(1-(1-1/n)^w\big).
~~~

If $S\gg n$, this stays bounded away from zero. By monotonicity no two lengths can have mean difference tending to one. This proves (1) under uniform growth.

## The entropy at a fixed rate

Use the [long reductions under failure of growth](what-one-sum-determines-at-the-matching-length.md#the-choice-of-inputs) of units of degree $d$ with $H=\ln M(\alpha)\to0$. Then $nH\sim S\ln2$ and $d\ln(6n)=o(nH)$. Write $`V_j(A)`$ for the sum entropy at fixed length on the disclosed list and $`C_j`$ for the count entropy. We show, for each fixed $t>0$,

~~~math
    \frac1w V_{\lfloor tw\rfloor}(A)\longrightarrow
                   \min\{h(t),\ln2\},
       \qquad
    \frac1w C_{\lfloor tw\rfloor}\longrightarrow h(t).               \tag{3}
~~~

First give each label an independent Poisson count of mean $t$. Cap each count at a fixed integer $K$. For the resulting law of entropy $`h_K(t)`$ the [fixed alphabet sampling theorem](entropy-from-any-fixed-number-of-choices-at-a-random-power.md#the-sampling-theorem) at $\alpha$ gives normalized entropy of the sum tending in probability to $`\min(h_K(t),\ln2)`$, for either list convention. Indeed the sampling size is $w\sim nH/\ln2$. All capped equalities transfer to the chosen reductions by the norm bound $`e^{nH}(2Kw)^d<p`$ eventually. For clarity the sampling theorem supplies the lower bound. The upper bound is the minimum of $`wh_K(t)`$ and $nH+d\ln(6(Kw+1))$. For the latter count the capped readings in embedding boxes as in the [embedding argument](one-parity-deletion-at-the-same-word-length.md#how-little-support-can-be-lost), with magnitude bounded by $`Kw\max(1,|\gamma|)^n`$ at each conjugate $\gamma$. The uncapped and capped readings determine each other given all the excesses. The difference of their entropies per label is at most $`\mathsf H((X-K)_+)=o_K(1)`$ by the geometric bound on its vanishing mean. Also $`h_K(t)\to h(t)`$. For the count vector alone the uncapped entropy per site is exactly $h(t)$.

Disclosing the Poisson total costs $`O_t(\ln w)`$ nats, and conditional on the total the counts are those of the fixed-length walk. Increasing the total by one changes either entropy by at most $\ln w$, since this adds one independent label. The expected distance from $\lfloor tw\rfloor$ is $`O_t(\sqrt w)`$, proving (3). We need no equality transfer for the uncapped Poisson law.

## The Tauberian step

Both entropy sequences in (3) have nonincreasing increments. An increment is the information the observation carries about the first draw, and adding more draws is independent noise. Bracket each increment at $j=\lfloor tw\rfloor$ by secants reaching the two neighboring rates $t\pm\delta$. Apply (3) jointly at these three rates and send $\delta$ down to zero. Thus away from $\tau$ both increments converge in probability to the derivatives of the respective limits.

At fixed $A$ put $u=\mathbb E[N\mid Z,A]$ and let $U$ be the uniform probability vector on the labels. For $D$ the relative entropy in nats we have

~~~math
 \begin{aligned}
    V_j-V_{j-1}&=\mathbb E[D(u/j\Vert U)\mid A],
    \\ C_j-C_{j-1}-(V_j-V_{j-1})
                &=\mathbb E[D(N/j\Vert u/j)\mid A].
 \end{aligned}
~~~

These are the posterior laws of the first label given the sum and given the counts, respectively. Below $\tau$ the second line tends to zero, above $\tau$ the first does. By Pinsker and Jensen this gives, in the corresponding regimes,

~~~math
 \begin{array}{ll}
    \mathbb E[\|N-u\|_1/j\mid A]\to0& (t<\tau),
    \\ \mathbb E[\|u-jU\|_1/j\mid A]\to0& (t>\tau).
 \end{array}                                                        \tag{4}
~~~

Both statements hold with squared Euclidean norm in the numerator. Indeed the sum of the conditional third absolute moments of the indicated coordinate differences is $`O_t(w)`$ uniformly in the list. Use conditional Jensen and the binomial third moment of each count. Cauchy–Schwarz between first and third moments gives the claim. The two new left sides are $`d_j`$ and $`1-1/w-d_j`$ by total variance. This proves (2), with convergence in mean by boundedness. Taking the difference at the two rates proves sufficiency in (1).

## The jump is carried by unbounded rescaled eigenvalues

Use the [chain notation](a-two-position-chain-interpolates-coordinate-capture.md#the-chain-for-one-sum) at fixed list and length. In the chain conditioned on the observed sum, let $`h_u=(j-1)\lambda_u`$ be the rescaled nonconstant eigenvalues, with weights $`\omega_u\ge0`$. Define for $K>0$

~~~math
       B_{j,K}(A)=\mathbb E\left[
             \sum_{u:h_u>K} \omega_u h_u\ \middle|\ A\right].
~~~

For $`0<a<\tau<b`$ consider the sum

~~~math
     \mathcal B_K(a,b)=
         \sum_{\lfloor aw\rfloor\lt j\le\lfloor bw\rfloor}
                       \frac{B_{j,K}(A)}{j-1}.
~~~

On the same sequences as (2), for every fixed $K$, with probability tending to one,

~~~math
          1-o(1)\ \le\ \mathcal B_K(a,b)
                   \ \le\ 1+\ln(b/a)+o(1).                         \tag{5}
~~~

In fact the signed sum over all eigenvalues telescopes to the difference of $`d_j`$ at the endpoints. The negative terms have total magnitude at most $`\sum_j 1/(j-1)`$ since $`h_u\ge-1`$ and the mean sum of weights is $`d_j\le1`$. This proves the upper bound. For the lower bound restrict first to $[a',b']\subseteq[a,b]$ with $`a'<\tau<b'`$. The signed sum there tends to one by (2), and removing eigenvalues with $`h_u\le K`$ costs at most $K\ln(b'/a')+o(1)$. Take $a',b'$ arbitrarily close to $\tau$.

Equivalently there exist shrinking intervals around $\tau$ and thresholds $K\to\infty$ as slowly as needed, for which the sum tends to one in probability. This follows by a diagonal choice in (5), first taking fixed intervals and thresholds with $K\ln(b/a)\to0$. The same holds in mean by the deterministic upper bound. Thus a bound strictly below one for this weighted tail, even for a very large **fixed** threshold and a very small **fixed** interval around $\tau$, would imply uniform exponential growth. An average over the lists suffices. The needed upper bound remains open.

## A test with no spectral computations

One can compute the same unit jump by revealing one draw. Use the prediction vectors $u$ and $`v=\mathbb E[N\mid Z,A,I_1]`$, where $`I_1`$ is the first label. Choose, in advance of the word and given $A$, a set $`D_i`$ of at most $K$ labels for each possible value $i$ of $`I_1`$. We may include $i$ itself. Write

~~~math
        T_j^{\rm out}=\mathbb E\left[
               \sum_{k\notin D_{I_1}}(v_k-u_k)^2\ \middle|\ A\right].
~~~

For any fixed $K$ and $j/w$ in a fixed compact subinterval of $(0,\infty)$ the omitted terms are $`O_K(1)`$ uniformly. Indeed conditional on $`I_1=i`$ the second moments of $`v_k`$ are bounded by those of $`N_k`$ under this conditioning. For the original predictions,

~~~math
       \mathbb E[\mathbf1_{\{I_1=i\}}u_k^2\mid A]
                   =j^{-1}\mathbb E[u_i u_k^2\mid A]\ll 1/j
~~~

by Hölder and the third moment bound used above. Sum over at most $wK$ pairs. The sets can even vary with $j$.

The [exact increment](predicting-a-second-draw-at-separated-positions.md#exact-increments) for the full sum of squares is $`j d_j-(j-1)d_{j-1}`$. Consequently on the sequences in (2),

~~~math
     \lim_{\delta\downarrow0}\liminf
       \frac1w\sum_{|j/w-\tau|<\delta}
                        \mathbb E_A T_j^{\rm out}=\tau .             \tag{6}
~~~

The inner limit inferior is along the sequence of inputs. Indeed for fixed $\delta$ the full sum divided by $w$ tends to $\tau+\delta$ by telescoping and (2), with rounding handled by monotonicity. The omitted part is $`O_K(\delta)+o(1)`$. This proves (6). One may omit the nearest $K$ labels to the revealed power in the original exponent order, breaking ties arbitrarily.

In particular **any finite uniform bound** for the expected total squared change outside these sets, for every integer length in some fixed neighborhood of $\tau w$, would prove uniform exponential growth. The pointwise upper bound is allowed to be arbitrarily large, independent of the prime.
