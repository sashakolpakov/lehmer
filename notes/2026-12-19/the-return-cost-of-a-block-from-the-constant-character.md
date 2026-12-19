# The return cost of a block from the constant character

The constant Fourier weight in the match series controls how far the cost of a binary return can exceed a linear function of length. The slope is the **actual return cost per site** at the original width. This gives a restriction on the conjugates close to the unit circle in the [low degree lift](the-low-degree-lift-for-a-long-binomial-comparison.md). Each conjugate on the circle contributes at least a constant times the test scale $k$ to the bound on $1+\ln(pb)$.

## A finite bound at every length

Take an odd prime $p$ of bit length $n$, a nonzero residue $y$, and $N=n+1$. With the [integer counts](an-integer-test-against-one-row-of-pascals-triangle.md#standalone-question) put

~~~math
      b=\frac{\sum_a L(a)}{pL(0)},\qquad U=1+\ln(pb),\qquad
      R_t=N_t(0)/4^t,\qquad F_t=-\ln R_t,\qquad f=F_N/N .
~~~

Here $R_t$ is the probability of a return with independent signed digits of law $\pi$ giving probabilities $1/4,1/2,1/4$ to $-1,0,1$. Write $X_0=0$, $X_i=yX_{i-1}+\xi_i$ and let $\mathbb Q$ denote the law conditioned on $X_N=0$. Use $\mathsf H$ for Shannon entropy in nats.

**Theorem.** If $f$ is below a sufficiently small absolute constant, then for every integer $t\ge1$,

~~~math
   \boxed{\displaystyle
       F_t-tf\le \overline H
            :=\frac1N\sum_{i=1}^N\mathsf H_{\mathbb Q}(X_i)
            \le \ln(pb)+O(1+fU).}                                      \tag{1}
~~~

Neither an order condition nor a comparison with binomial tails is needed in (1).

### The cost of revealing the final state

Concatenate independent copies of the conditioned word, as in the [stationary return construction](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#a-stationary-process-from-finite-words). Each copy starts and ends at zero. Take a block of length $t$ ending at a uniformly chosen phase $i$ in $1,\ldots,N$. The phase specifies the position in a copy. Write $A,B$ for the states immediately before and at the end of the block and $W$ for its digits.

Conditional on the phase, the transition at each step depends on the past only through the current state. This follows by independence before conditioning on the return, and also holds across copy boundaries. By the relative entropy chain rule,

~~~math
       \mathbb E\,\mathrm{KL}(\mathcal L(W\mid i,A)\Vert\pi^{\otimes t})
                           =tf .
~~~

Indeed the mean costs of the $N$ successive transitions in one copy sum to $F_N$ by conditioning on an event of probability $R_N$. Each step of the block averages over all phases.

Revealing $B$ as well adds $\mathsf I(W;B\mid i,A)\le\overline H$. Now the block has prescribed reading $B-y^tA$, also when it crosses a boundary. Under the independent law every such atom is at most $R_t$, since the reading is a difference of two independent copies of a binary sum and Cauchy–Schwarz bounds its mass by the mass at zero. The conditional relative entropy is therefore at least $F_t$. This proves the first inequality of (1) without smallness of $f$.

### Recovering a state from the preceding zero

Take $i$ uniform in $1,\ldots,N$ in a single copy. Let $D$ count the consecutive nonzero digits ending at $i$, stopping at the previous zero or at the start. We claim

~~~math
                        \mathbb E D\ll 1+f\overline H .               \tag{2}
~~~

For $1\le l\le i$ the probability under $\mathbb Q$ that the last $l$ digits through $i$ are all nonzero is bounded by $2^{-l}R_{\rm out}/R_N$. Here $R_{\rm out}$ is the independent return probability on all other positions. In fact the outside reading has its maximum mass at zero, again by autocorrelation. Both readings can return separately, so $R_N\ge R_l R_{\rm out}$. For $l>i$ we have $D<l$. Averaging and applying the first part of (1) gives

~~~math
            \Pr(D\ge l)\le 2^{-l}e^{F_l}
                       \le \exp(\overline H-l(\ln2-f)).
~~~

For $f\le(\ln2)/4$ this is at most $2^{-l/2}$ for $l\ge4\overline H/\ln2$.

For shorter lengths let $q$ be the probability of all nonzero digits in a block of length $l$ of the concatenated process, averaging the phase. This dominates $\Pr(D\ge l)$ since the block may continue into an earlier copy. Dropping the starting state and phase in the chain rule above and testing the event gives

~~~math
       lf\ge q\ln(q2^l)+(1-q)\ln\frac{1-q}{1-2^{-l}}
                    \ge q(\ln(q2^l)-1).
~~~

If $q\ge 2^{-l/2}$ and $l\ge6$ this gives $q\ll f$. Thus for $l\ge6$ we have $\Pr(D\ge l)\ll f+2^{-l/2}$. Summing up to the previous cutoff and using the exponential tail thereafter proves (2).

For each $j$ let $\mu_j$ be the law of $X_j$ conditional on $\xi_j=0$ under $\mathbb Q$. Write $q_j=\mathbb Q(\xi_j=0)$ and put

~~~math
       V_j=\sum_{x,x'}\min(\mu_j(x),\mu_j(x')),\qquad
                pb=\frac{\sum_j q_j V_j}{\sum_j q_j}.
~~~

The identity is the [omitted state formula](recovering-the-subset-count-from-the-constant-character.md#a-direct-finite-comparison). Order the states at $j$ by decreasing $\mu_j$, breaking ties arbitrarily. The expected rank under $\mu_j$ is $(V_j+1)/2$, since the mass at rank $r$ occurs with coefficient $2r-1$ in $V_j$.

Put $j=i-D$. Let $Z$ be the rank of $X_j$ at $j$ if $j>0$ and put $Z=1$ at the start. The event $D=a$ at $i=j+a$ implies $\xi_j=0$ for $j>0$. Dropping the remaining requirements gives

~~~math
        \mathbb E(2^{-D}Z)
           \le 1+\frac1N\sum_{j=1}^N\sum_{a\ge0}2^{-a}
                                     q_j\frac{V_j+1}{2}
           \le 2+pb .
~~~

Given $i$, the triple consisting of $D$, the rank $Z$, and the final $D$ signs determines $X_i$. A positive integer of mean $a$ has entropy at most $1+\ln a$ by comparison with the geometric distribution of that mean. Hence by Jensen,

~~~math
 \begin{aligned}
      \mathsf H(Z\mid D)&\le 1+\mathbb E\ln\mathbb E(Z\mid D)
              \le 1+(\ln2)\mathbb E D+\ln\mathbb E(2^{-D}Z),
      \\ \overline H&\le \mathsf H(D)+\mathsf H(Z\mid D)+(\ln2)\mathbb E D
                  \le \ln(pb)+O(1+\mathbb E D).
 \end{aligned}
~~~

Here $pb\ge1$ and we used the geometric bound also for $D+1$. Substitute (2) and absorb the term $O(f\overline H)$ for small $f$ to prove (1).

## Conjugates close to the unit circle

Use the [long comparison hypothesis (1)](the-low-degree-lift-for-a-long-binomial-comparison.md#the-finite-hypothesis-and-the-inverse-theorem). Thus $k\to\infty$, $n\ge k^8$, $y$ has order at least $n$, and the sum of absolute errors against the binomial targets through $\lfloor p/n^{\lceil\log_2 n\rceil}\rfloor$ is $o(k)$. Let $\alpha$ be the lift in that theorem, $d$ its degree and $H=\ln M(\alpha)$. With an absolute $c>0$ define

~~~math
       W_k(\alpha)=\sum_{\gamma\sim\alpha}
           \ln^+\min\left(e^{ck},\frac1{d\,|\ln|\gamma||}\right),
        \qquad 1/0=\infty ,
~~~

where the sum runs over all conjugates, counting both members of each complex pair, and $\ln^+ x=\max(0,\ln x)$.

**Corollary.** There are absolute $c,c_1>0$ such that

~~~math
     \boxed{\displaystyle
         \tfrac12 W_k(\alpha)+c_1 d k^{1/3}\ln k
                       \le \ln(pb)+O(1+U/k).}                         \tag{3}
~~~

In particular the number of conjugates with $|\ln|\gamma||\le e^{-ck}/d$ is $O((\ln n)^2/k)$.

The inverse theorem gives $H\asymp1/k$, $d\ll U\ll(\ln n)^2$ and

~~~math
                   f\le H+d\ln(10N)/N .
~~~

We first check that $\ln n/k\to\infty$. For any length $l$ the [embedding box count](a-power-saving-test-using-only-matches-between-binary-subsets.md#choosing-the-primes-after-the-block-length) bounds the log number of binary sums at $\alpha$ by $lH+d\ln(10l)$. Take $l=\lfloor\epsilon d k^{4/3}\ln k\rfloor$ with a small fixed $\epsilon>0$. The [degree-uniform fourth root estimate (1)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) bounds this log number below by a constant times $d(l/d)^{1/4}\ln^{3/4}(l/d)$. Hence

~~~math
      c_2\epsilon^{1/4} k^{1/3}\ln k
           \le C\epsilon k^{1/3}\ln k+\ln d+O(\ln k)
~~~

for absolute $c_2,C>0$ and sufficiently large $k$. Fixing $\epsilon$ sufficiently small gives $\ln d\gg k^{1/3}\ln k$. Now $\ln n\gg\sqrt d$, as required.

Take $t=\lceil d e^{ck}\rceil$ with $c$ sufficiently small. We have $t\le N$ and $td\ln(10N)/N=o(1)$ by the preceding bounds. The inverse theorem identifies $R_t$ exactly with the return probability on $\mathbb Z[\alpha]$. This probability is at most the largest binary atom there. Apply the [radial estimate (8)](the-probability-of-completing-a-binary-tail-to-a-prescribed-residue.md#a-contribution-from-each-conjugate-near-the-circle) at this length. Since $t/d\ge e^{ck}$ and $H\asymp1/k$, it gives for absolute $c_3,c_4>0$,

~~~math
        F_t\ge tH-O(tH e^{-c_3/H})+\tfrac12 W_k(\alpha)
                                     +c_4 d k^{1/3}\ln k .
~~~

Choose $c$ so that $tH e^{-c_3/H}=o(d)$. Subtract $tf$ and use (1), absorbing $o(d)$ into the positive degree term. This proves (3).

### After a power substitution

Under the [two multiplier hypothesis](recovering-a-power-substitution-from-two-match-series.md#a-pair-of-multipliers) let $m=2^{\lceil2\log_2 k\rceil}$ and let $\beta=\alpha^m$ be the lift of $y^m$ there. Since $P_\alpha(X)=P_\beta(X^m)$, each conjugate of $\beta$ gives $m$ roots with log modulus divided by $m$ and $d=m\deg\beta$. Consequently $W_k(\alpha)=m W_k(\beta)$ using the respective degrees. If $s_\beta$ denotes the number of conjugates of $\beta$ on the unit circle, then (3) gives

~~~math
     s_\beta k^3+(\deg\beta) k^{7/3}\ln k
                    \ll 1+\ln(pb)\ll(\ln n)^2 .
~~~

Here $b$ belongs to the original multiplier $y$. The estimate still permits degrees growing with the bit length and leaves the uniform growth question open.
