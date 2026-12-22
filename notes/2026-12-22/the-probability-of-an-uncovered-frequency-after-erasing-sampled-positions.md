# The probability of an uncovered frequency after erasing sampled positions

Take a random set of available powers. After seeing the whole set, erase a prescribed fraction and choose a frequency. What is the chance that the remaining powers cannot produce a multiplier aligning this frequency on a given interval?

We obtain the exact exponential rate in three sampling regimes. In particular, a sufficiently large **constant multiple** of the log number of binary sums suffices as the size of the sample. The rate is attained by retaining positions inside the interval where alignment is required.

## The experiment

Use the [setting for the count of multipliers](how-many-powers-are-needed-to-align-a-frequency-on-chosen-intervals.md#the-exact-count-of-multipliers). Thus a nontorsion unit of degree $d$ and log measure $H$ reduces to $x$ at an odd prime $p$, preserving all binary sum equalities on $[0,W)$. Assume

~~~math
  H\to0,\qquad M=WH\to\infty,\qquad d\ln(6W)=o(M).
~~~

Let $B$ be the natural log of the number of distinct binary sums of these powers, so $B\sim M$. Fix $`0<\theta<\alpha<1`$ and $\delta>0$. Take $J\subseteq[0,W)$ of size $m=\lfloor\theta W\rfloor$, a union of at most $r$ intervals with $r d\ln(6W)=o(M)$. Draw a uniform $k$-subset $V$ of $[0,W)$ and retain any $A\subseteq V$ of size $l=\lceil\alpha k\rceil$. The allowed multipliers are all nonzero

~~~math
      b=\sum_{i\in U}x^i-\sum_{i\in U'}x^i,\qquad
         U,U'\subseteq A,\quad U\cap U'=\varnothing,\quad
               |U|=|U'|\le\delta B .
~~~

Call $`\xi\in\mathbb F_p^\times`$ uncovered if **every** allowed multiplier satisfies

~~~math
                     \max_{i\in J}\|\xi b x^i/p\|>W^{-10},
~~~

using distance to the nearest integer. Write $`P_k`$ for the probability that **some** retention $A$ admits **some** uncovered frequency. The results are the same if one may also choose $J$ after seeing $V$, subject to the stated restrictions.

Use $h(u)=-u\ln u-(1-u)\ln(1-u)$ and $D(u\Vert v)=u\ln(u/v)+(1-u)\ln((1-u)/(1-v))$ with the continuous endpoint conventions where finite. For $0\le\gamma\le\theta/\alpha$ put

~~~math
 R_\gamma(\alpha,\theta)=
 \begin{cases}
    D(\alpha\Vert\theta),&\gamma=0,
    \\ \displaystyle\frac{h(\gamma)-\theta h(\alpha\gamma/\theta)
       -(1-\theta)h((1-\alpha)\gamma/(1-\theta))}{\gamma},&\gamma>0 .
 \end{cases}
~~~

**Theorem.** In each of the following cases, with $\gamma=\lim k/W$,

~~~math
             \boxed{\displaystyle
             \lim\frac1k\ln P_k=-R_\gamma(\alpha,\theta).}          \tag{1}
~~~

**Case 1.** Suppose $k/B\to C\in(0,\infty)$ and for some fixed $`0<t\le1/2`$,

~~~math
     \alpha C t(1-t)<\delta,\qquad
     c=C h(t)\ge c_*=
       \frac{\theta(1-\theta)}{\alpha-\theta}
            \ln\frac{\alpha(1-\theta)}{\theta(1-\alpha)}.           \tag{2}
~~~

Here $\gamma=0$. For $\alpha=3/4$, $\theta=1/2$ the threshold is $`c_*=\ln3`$.

**Case 2.** Suppose $B=o(k)$ and $k=o(W)$. Again $\gamma=0$.

**Case 3.** Suppose $k/W\to\gamma\in(0,\theta/\alpha]$. At equality require $l\le m$ eventually.

For any fixed $`0<\nu<1/2`$, (1) holds even if the same retention must leave **at least a fraction $\nu$ of all nonzero frequencies** uncovered. If $\gamma>\theta/\alpha$, then $`P_k=0`$ eventually by the [deterministic packing bound (3)](how-many-powers-are-needed-to-align-a-frequency-on-chosen-intervals.md#the-exact-count-of-multipliers), since $l-m$ is then a positive fraction of $W$.

## A lower bound including the endpoint

Fix $J$ in advance. Suppose $`|V\cap J|\ge l`$ and take $A$ entirely there. Let $Y$ be the set of **distinct signed sums** on $J$, with digits $0,1,-1$. Every candidate $b$ belongs to $Y$. For any fixed $b\ne0$, average $`e_p(\xi b y)=\exp(2\pi\mathrm i\xi b y/p)`$ over $y\in Y$. If $b$ aligns $\xi$ on $J$, this mean is within $2\pi m W^{-10}$ of one. By orthogonality its squared modulus averages to $`1/|Y|`$ over all $`\xi\in\mathbb F_p`$. Thus the fraction covered by $b$ is at most $`1/(|Y|(1-2\pi mW^{-10})^2)`$. The multipliers $b,-b$ cover the same frequencies, so even allowing every nonzero element of $Y$ covers at most $1/2+o(1)$ of the frequencies. Removing frequency zero preserves this bound since $\ln p\ge B\to\infty$.

It suffices to take exactly $l$ hits. In all three regimes this event is feasible eventually and has probability

~~~math
        \frac{\binom ml\binom{W-m}{k-l}}{\binom Wk}
                       =\exp(-kR_\gamma(\alpha,\theta)+o(k)).       \tag{3}
~~~

For positive $\gamma$ this follows from Stirling's formula, including $l/m\to1$. For $\gamma=0$ comparison with the binomial mass costs $O(k^2/W)=o(k)$ in the logarithm. This proves the lower bound.

If $`\alpha\gamma<\theta`$, one may even demand any fixed fraction below one. Use exactly $l$ hits in the prefix of length $\lfloor(\theta-\epsilon)W\rfloor$ instead. By the [embedding bound and alignment count](how-many-powers-are-needed-to-align-a-frequency-on-chosen-intervals.md#proof-by-packing-and-sparse-sums) the number of signed readings there is at most $\exp((\theta-\epsilon)M+o(M))$ and each nonzero one covers a fraction $\exp(-\theta M+o(M))$ of the frequencies for fixed $J$. Send $\epsilon$ down to zero in (3).

## From the entropy of a retention to coverage

Let $`H_t(A)`$ be the entropy in nats of the sum on $A$ with independent Bernoulli digits of mean $t$. In case 1 use (2). In cases 2 and 3 set $t=\lambda M/k$ for a fixed $`0<\lambda<\delta/2`$. For every fixed $u>\theta$, we claim that

~~~math
   H_t(A)>uM\quad\Longrightarrow\quad
   \text{every frequency is covered for every permitted }J           \tag{4}
~~~

eventually. Indeed there is a layer of words of weight $s=tl+o(M)$ with at least $\exp(uM-o(M))$ distinct readings. The weight has variance $O(M)$, so one may first restrict to weights within $M^{2/3}$ of the mean. The exceptional contribution to entropy after recording the weight is $o(M)$ since the full log support is $B$. The weight itself costs at most $\ln(W+1)=o(M)$.

Fix any $\xi,J$. Choose one representative for each reading in that layer. Center a translate of the set

~~~math
          \{y:\ \|y x^i/p\|\le W^{-10}/2\ \text{for all }i\in J\}
~~~

at $\xi$ times each reading. The [half-radius count (5)](how-many-powers-are-needed-to-align-a-frequency-on-chosen-intervals.md#proof-by-packing-and-sparse-sums) gives density $\exp(-\theta M+o(M))$ uniformly. Some point lies in at least $N=\exp((u-\theta)M-o(M))$ translates. Every difference of two corresponding readings gives alignment.

The following averaging step accounts for the factor $1-t$ in (2). Draw two representatives $U,U'$ independently and uniformly from this collection and write $`q_i=\Pr(i\in U)`$. Then

~~~math
         \mathbb E|U\setminus U'|=s-\sum_{i\in A}q_i^2
                 \le s-s^2/l=l t(1-t)+o(M).
~~~

This is below $\delta B$ by a fixed positive fraction of $B$ in every case. Thus a fixed positive fraction of the ordered pairs meet the size cutoff after cancelling their common sites. Fix a first representative with at least this fraction of qualifying partners. Discarding the identical partner leaves $\exp((u-\theta)M-o(M))$ or more distinct nonzero successful multipliers. This proves (4). No probability bound over choices of frequencies or intervals is needed.

## A fixed multiple of the log count

By (4) the event in (1) implies the existence of an $l$-set with $`H_t(A)\le uM`$. The [entropy estimate for adaptive subsets (1)](the-entropy-of-a-subset-chosen-after-a-sample-of-critical-size.md#the-rate-at-every-fixed-sampling-ratio) bounds the upper log rate per $k$ by

~~~math
     -\min_{0\lt z\le u}D\left(\alpha-(u-z)/c\ \middle\Vert\ z\right),
                        \qquad \theta\lt u<\alpha\min(1,c).
~~~

Indeed $`c_*>\theta/\alpha`$ since $\ln v>1-1/v$ at $v=\alpha(1-\theta)/(\theta(1-\alpha))>1$. Thus the interval for $u$ is nonempty. Let $u$ decrease to $\theta$. The minima converge by continuity away from zero and uniform divergence at zero. At $u=\theta$ the objective is convex in $z$ by joint convexity of relative entropy. Its left derivative at $\theta$ is

~~~math
       \frac1c\ln\frac{\alpha(1-\theta)}{\theta(1-\alpha)}
                       -\frac{\alpha-\theta}{\theta(1-\theta)}\le0 .
~~~

Hence the minimum occurs at $\theta$, giving (1) in case 1. In case 2 the [growing sample estimate (1)](a-sharp-entropy-bound-for-all-subsets-of-a-sparse-random-sample.md#the-sampling-theorem) gives the upper log rate $-D(\alpha\Vert u)$ directly. Again send $u$ down to $\theta$.

## Positive sampling density

Use the [small determining set (3) and (4)](a-sharp-entropy-bound-for-all-subsets-of-a-sparse-random-sample.md#a-small-subset-determines-a-set-of-possible-positions) from the growing sample argument. For any sufficiently small fixed $\epsilon>0$, on a further subsequence of every subsequence, a witnessing $A$ with $`H_t(A)\le uM`$ has a subset $T$ of size $`O_\epsilon(M)`$ determining a set $F(T)$ with

~~~math
     |F(T)|/W\le (u+\epsilon)/(1-2\epsilon)+o(1),\qquad
             |A\setminus(T\cup F(T))|\le\epsilon k.
~~~

The other parameters are fixed. Order $V$ uniformly. There are $\exp(o(k))$ choices of the slots of $T$, since $M=o(k)$. For each choice expose only the positions in those slots. Discard the choice if the size bound on $F(T)$ fails. The remaining slots are a uniform sample from the remaining population. A witness for this choice requires a fraction at least $\alpha-\epsilon-o(1)$ of these slots in a set of relative size at most $(u+\epsilon)/(1-2\epsilon)+o(1)$.

Choose $u>\theta$ close enough and $\epsilon$ small enough that the required fraction exceeds the population fraction. The hypergeometric upper tail has upper log rate per $k$ at most

~~~math
          -R_\gamma\left(\alpha-\epsilon,
                                     (u+\epsilon)/(1-2\epsilon)\right).
~~~

Indeed enlarge the set to the stated population fraction up to rounding and $o(1)$. Beyond the required threshold the consecutive masses decrease by their binomial coefficient ratios, so (3) applied at the threshold suffices. The removed slots change neither limiting sampling density nor speed. Sum over the choices of slots and send $\epsilon$ to zero and $u$ to $\theta$. Continuity includes $\alpha\gamma=\theta$. This proves (1) in case 3.

## An equivalent growth test

Take $W=n$ at an $n$-bit prime with $x$ of order at least $n$, $\alpha=3/4$, $\theta=1/2$ and $J$ the first $m$ powers. Put $`s=\lceil\log_2 Y\rceil`$ for the full number $Y$ of ordinary binary sums. For an integer $j\ge3$ set $Q=2^{4j}$ and $k=\min(n,Qs)$. Use the experiment alone, without any lifting hypotheses, replacing $\delta B$ by $s/j$. Uniform exponential growth is equivalent to the following open assertion.

> For some fixed $j$ and infinitely many $n$, every eligible input satisfies $`27^k P_k^8\ge16^k`$.

Indeed $D(3/4\Vert1/2)=\ln(27/16)/4$ for the relative entropy. Under uniform growth the [counting proof of the uncovered frequency test](how-many-powers-are-needed-to-align-a-frequency-on-chosen-intervals.md#a-range-where-an-uncovered-frequency-is-guaranteed) supplies one frequency working on the entire list for sufficiently large fixed $j$, since $s\le n$. Thus $`P_k=1`$. Under failure take the [small-unit reductions](how-many-powers-are-needed-to-align-a-frequency-on-chosen-intervals.md#why-the-covering-is-necessary-if-growth-fails) at arbitrarily large bit lengths in the proposed infinite set. Then $B=o(n)$, $k/B\to C=Q/\ln2$, and $s/j\ge\delta B$ with $\delta=1/(j\ln2)$. Condition (2) holds with $t=1/(2jQ)$ since $C h(t)\ge\ln(2jQ)/(2j\ln2)>2$. Increasing the permitted sizes can only decrease $`P_k`$, so (1) contradicts the proposed lower bound.
