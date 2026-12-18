# The sharp saving below twice the log prime in the covariance moment

Put $Q=\ln p$, $n=\lceil\log_2p\rceil$ and take $x$ of order at least $n$ modulo the prime $p$. Write $Y_j=\sum_{r<j}B_r x^r$ with indices starting at zero and independent fair bits, $X_r=2B_r-1$, $s_j=\mathsf H(Y_j)$ in nats, $i_j=s_j-s_{j-1}$ and $b_j=s_j/j$. Use $s_0=0$. Let $D_k$ be the expected squared conditional covariance of $X_0,X_k$ given $Y_{k+1}$, counting zero whenever a row or column of the conditional table has probability below $1/16$. All conclusions also hold without this exclusion. The [integer formula for each coefficient](an-exact-tauberian-test-at-one-original-prime-and-one-multiplier.md) only uses four counts per residue.

For an integer cutoff $T$ or $T=\infty$ set
~~~math
        B_T(z)=2Q-\sum_{1\le k\lt T}kD_k z^k,\qquad 0\le z\le1 .
~~~
Here the subscript on $B_T(z)$ denotes a cutoff, and $B_r$ without an argument denotes a bit. Put
~~~math
  F(t)=\left(\frac{\ln t}{\ln\ln t}\right)^3,\qquad f_n=F(n),\qquad
  \mathcal D=\liminf_{\deg\alpha\to\infty}F(\deg\alpha)\ln M(\alpha)
~~~
at large arguments, using nontorsion algebraic units. The [Dobrowolski bound with Louboutin's constant](https://arxiv.org/pdf/1211.3110#page=2) gives $\mathcal D\ge9/4$.

## The Abel limit

**Theorem.** Fix $\lambda\ge0$. Take $T=\lceil Q f_n\rceil$ or $T=\infty$. Then
~~~math
 \liminf_{p\to\infty}\min_{x:\,\mathop{\mathrm{ord}}_p(x)\ge n}
  \frac{f_n}{Q}\,B_T\left(\exp\left(-\frac{\lambda}{Q f_n^2}\right)\right)
       =\inf_{\mathcal D\le h<\infty}\left(4h+\frac{2\lambda}{h}\right).
                                                                         \tag{1}
~~~
The empty infimum is infinite. For finite $\mathcal D$ the right side is $4\mathcal D+2\lambda/\mathcal D$ up to $\lambda=2\mathcal D^2$ and $4\sqrt{2\lambda}$ thereafter. In particular, setting $\lambda=0$ gives the unconditional bound
~~~math
            \sum_{k\ge1} kD_k
                  \le\left(2-\frac{9-o(1)}{f_n}\right)\ln p .             \tag{2}
~~~
The coefficient $9$ uses only the known lower bound on $\mathcal D$. The exact coefficient is $4\mathcal D$ in the sense of (1).

**The fixed saving question.** For any prescribed $T=T(p)$ with $T/n\to\infty$, including infinity, uniform positive exponential growth of the number of distinct ordinary subset sums is equivalent to
~~~math
                    B_T(1)\ge\delta Q
~~~
for some absolute $\delta>0$ at every sufficiently large prime and every eligible multiplier. Thus a rational test may use, for instance, $T=n\lceil\ln\ln n\rceil$. The fixed saving remains open.

## The fourth order term over a whole tail

Put $U_j=\mathbb E(X_0\mid Y_j)$, $V_j=\mathbb E(X_{j-1}\mid Y_j)$ and $L_j=2i_j-\sum_{k\ge j}D_k$. The [fourth moment comparisons (1) and (2)](the-fourth-moment-deficit-and-the-covariance-window-at-a-fixed-left-end.md#two-estimates-valid-at-every-prime) give
~~~math
     i_j^2\ll L_j\ll b_j^2,\qquad
     \frac{s_n^2}n\ll B_\infty(1)=\sum_{j\ge1} L_j\ll s_n .                \tag{3}
~~~
We need the leading term as $b_j\to0$. Uniformly in the prime and multiplier,
~~~math
       L_j=\tfrac16\mathbb E(U_j^4+V_j^4)
                     +O\big(b_j^3\ln^2(1/b_j)\big).                      \tag{4}
~~~

To prove this, use the [one-table identities](the-fourth-moment-deficit-and-the-covariance-window-at-a-fixed-left-end.md#the-deficit-in-one-table). In a table at width $k+1$ write $u,v$ for the end means, $w$ for their covariance and $I$ for their mutual information. Let $A,B$ be the respective conditional mean increases in
~~~math
 f(z)=(1+z)\ln(1+z)+(1-z)\ln(1-z)-z^2
~~~
of one posterior mean on revealing the other sign. Both increases are in $[0,2I]$. For $u^2,v^2,|w|\le a$ with $a$ small, the table is kept and
~~~math
   A=2I-\frac{w^2}{1-v^2},\qquad B=2I-\frac{w^2}{1-u^2},\qquad
   2I=\frac{w^2}{(1-u^2)(1-v^2)}+O(a^2w^2).
~~~
Indeed the probabilities differ from $q_{st}=(1+su)(1+tv)/4$ by $st w/4$ for $s,t=\pm1$. Taylor expansion of the relative entropy has cubic coefficient proportional to $\sum_{s,t} st/q_{st}^2=O(|uv|)$ and remainder $O(w^4)$ since the $q_{st}$ stay bounded away from zero. Subtracting, and using $u^2v^2\le a^2$, gives
~~~math
                      2I-w^2=A+B+O(a^2 I).
~~~

Put $m=\lfloor j/2\rfloor$, $t=4\ln(1/b_j)$ and $a=512 b_m t$. Here $b_m\le3b_j$ for large $j$. The [two disjoint blocks](the-cost-of-unbalanced-first-and-last-bit-tables.md#two-disjoint-blocks) of length $m$ apply at every $k\ge j$. Failure of the three bounds on $u,v,w$ requires a conditional second moment of one of the two block predictors to exceed $a$. By the [stopping estimate (9)](the-cost-of-unbalanced-first-and-last-bit-tables.md#stopping-at-the-first-excess),
~~~math
                \sum_{k\ge j}\mathbb E[I\,\mathbf1_{\rm failure}]
                                  \ll b_m t e^{-t}.
~~~
For clarity, take any finite horizon above $j$, keep the same $m$ throughout, and stop at the first excess in reverse revealing order among all steps down to $j$. After the stop the expected information through width $m$ bounds all charges to that end. The estimate uses no upper bound on the horizon. Reverse the multiplier for the other end and take the increasing limit.

Now $\sum_{k\ge j}\mathbb E I=i_j\le b_j$, and the [telescoping identity](the-fourth-moment-deficit-and-the-covariance-window-at-a-fixed-left-end.md#telescoping-the-fourth-moments) gives $\sum_{k\ge j}\mathbb E(A+B)=\mathbb E[f(U_j)+f(V_j)]$. On the exceptional tables the error costs at most $6I$ even with exclusions. Finally $f(z)=z^4/6+O(z^6)$ throughout $[-1,1]$, and the [subgaussian estimate (5)](the-cost-of-unbalanced-first-and-last-bit-tables.md#a-subgaussian-bound-for-the-first-sign) bounds the sixth moments by $O(b_j^3)$. These estimates prove (4).

## Why the coefficient is four

Suppose the partition of binary words by $Y_j$ agrees with the partition by their values at an algebraic unit $\alpha$ of degree $d<j$. Write $H=\ln M(\alpha)$. We claim that along any such sequence with $H\to0$ and $b_j/H\to1$,
~~~math
                 \mathbb E U_j^4\sim\mathbb E V_j^4\sim12H^2,\qquad
                 L_j\sim4H^2 .                                         \tag{5}
~~~
This uses the linear information recoverable from the algebraic value.

Let $v_r$ be the column for $\alpha^r$ in its power basis, $G_j=\sum_{r<j}v_rv_r^{\mathsf T}$, and $\Pi$ the orthogonal projection onto the row space of the matrix of columns. For either end $i=0,j-1$, deleting its column gives Gram determinant $\det G_{j-1}$ since multiplication by $\alpha$ is unimodular. By the determinant lemma and the [Gram ratio inequality](a-gram-determinant-upper-bound-on-the-first-bit-loss.md#the-two-gram-matrices),
~~~math
         \rho=\Pi_{ii}=1-\det G_{j-1}/\det G_j\ge1-e^{-2H}.
~~~
The linear predictor $W=\sum_r\Pi_{ir}X_r$ is measurable from the sum and has $\mathbb E W^2=\mathbb E W X_i=\rho$. For $Z=\mathbb E(X_i\mid Y_j)$,
~~~math
   0\le\mathbb E(Z-W)^2=\mathbb E Z^2-\rho\le 2i_j-\rho\le 2b_j-\rho .
~~~
Here $\mathbb E Z^2\le2i_j$ follows from the fair-sign relative entropy. Thus $\rho\sim2H$ and the squared error is $o(H)$.

Every diagonal $\Pi_{rr}$ is at most $4b_j$. Indeed take a contiguous subword of length at least $j/2$ with $r$ as an end. Restriction to it can only increase the leverage, by the formula $`\Pi_{rr}=\sup_{v\ne0} |v_r|^2/\|v\|^2`$ on the row space. Restrictions zero at $r$ contribute nothing. The shorter partition agrees by padding, and shifting is invertible. The shorter leverage is at most twice the entropy per site there by the same prediction argument, hence at most $4b_j$. Consequently $\max_r\Pi_{ir}^2\le\rho\max_r\Pi_{rr}=O(H^2)$. Independence gives
~~~math
         \mathbb E W^4=3\rho^2-2\sum_r\Pi_{ir}^4=(12+o(1))H^2 .
~~~
The sixth moment of $W$ is $O(\rho^3)$ by the fair-sign moment bound, and that of $Z$ is $O(b_j^3)$. Cauchy–Schwarz applied to the difference of fourth powers gives $\mathbb E Z^4=\mathbb E W^4+o(H^2)$. Apply this at both ends and use (4) to obtain (5).

## Locating the mass from a small deficit

Take any sequence on which the left expression in (1) before taking limits stays bounded. Since $B_T(z)\ge B_\infty(1)$, (3) implies $s_n/n=O(f_n^{-1/2})$. The negative log of the largest probability is at most $s_n$. The [inverse estimate (4)](counting-slow-ordinary-multipliers-with-a-power-saving-at-every-prime.md#transferring-the-largest-probability) therefore gives a nontorsion unit reducing to $x$ with
~~~math
                d\ll n/\sqrt{f_n},\qquad H\ll1/\sqrt{f_n}.
~~~
In particular $d\ln n=o(Q)$. The degrees tend to infinity by finiteness at bounded degree and bounded measure. Since $d\le n$ and $F$ is eventually increasing, $\liminf f_n H\ge\mathcal D$.

Set $`t_*=Q/H`$. Then $`t_*\ll Q f_n`$. For every fixed $0<\eta<1/2$, binary partitions at $x$ and $\alpha$ agree through width $`\lfloor(1-\eta)t_*\rfloor`$. Indeed a nonzero difference at $\alpha$ of width $j$ has absolute norm at most $j^d e^{(j-1)H}<p$ in this range, while a vanishing reduction would make the norm divisible by $p$.

At all widths $j$ where the partitions agree, we have
~~~math
   H-O(H e^{-c/H})\le i_j\le b_j\le H+\frac{d\ln(2+4j)}j                 \tag{6}
~~~
for small $H$ and absolute $c>0$. For the lower bound, the native entropy increments decrease to the limiting entropy per site. Shannon entropy dominates the negative log collision probability. Apply the [fair case of the collision estimate (3)](../2026-12-15/the-degree-gain-in-ordinary-subset-counts-at-small-mahler-measure.md#bounding-collisions-uniformly-in-the-biases) and take the word length to infinity for each fixed unit. For the upper bound use the [embedding count (8)](../2026-12-12/the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#choosing-reductions-at-the-degree-scale), valid after reduction even without agreement.

On $`\eta t_*\le j\le(1-\eta)t_*`$ we now have $b_j\sim H$ uniformly, so (5) and nonnegativity give
~~~math
            B_\infty(1)\ge (4-o(1))(1-2\eta)QH .                         \tag{7}
~~~
Thus $f_n H$ is bounded. Pass to a subsequence where it tends to $h\ge\mathcal D$. This already excludes any bounded sequence if $\mathcal D=\infty$.

Write $`t_-=\lfloor(1-\eta)t_*\rfloor`$, $`t_+=\lceil(1+\eta)t_*\rceil`$. Since $`d\ln(2+4t_*)=o(Q)`$, the same norm argument transfers up to some $`t_0\sim t_*`$ with $s_{t_0}=(1-o(1))Q$ by (6). Then $i_{t_+}\le(Q-s_{t_0})/(t_+-t_0)=o(H)$, while $i_{t_-}\sim H$. By (3) the tail $\sum_{k\ge t_-}D_k$ is $(2+o(1))H$, and the tail from $t_+$ is $o(H)$. It follows that
~~~math
               \sum_{t_-\le k\lt t_+} kD_k=(2+o(1))Q .                     \tag{8}
~~~
Indeed apply the same argument in an arbitrarily small fixed subinterval around $`t_*`$ for the lower bound. The full moment is at most $2Q$.

For $z=\exp(-\lambda/(Q f_n^2))$, on this interval $`f_n(1-z^k)=(k/t_*)\lambda/h+o(1)`$ uniformly. Since $B_T(z)-B_\infty(1)$ charges at least $kD_k(1-z^k)$ at every $k$, (7) and (8) followed by $\eta\downarrow0$ give the lower bound $4h+2\lambda/h$ in (1).

## Matching reductions

Suppose $\mathcal D<\infty$. Take units of degrees $d\to\infty$ with $F(d)H\to\mathcal D$. For any fixed finite $h\ge\mathcal D$, let $a=(h/\mathcal D)^{1/3}$. Choose eligible reductions with
~~~math
                Q=d^a(\ln d)^4+O(1).
~~~
The [degree-scale prime argument](../2026-12-12/the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#choosing-reductions-at-the-degree-scale) applies unchanged with this larger logarithm. The field discriminant cost remains $O(d\ln d)$, and the number excluded by small order is polynomial in $Q$. In particular $f_n/F(d)\to a^3$, and hence $f_n H\to h$.

Put $`e=d\ln(2+4t_*)`$. Here $e=o(QH)$, including when $a=1$ because $(\ln d)^3 H\to\infty$. The norm argument gives agreement through $t_0=\lfloor(Q-2e)/H\rfloor$, and (6) gives
~~~math
                  Q-s_{t_0}\ll e+H+Qe^{-c/H}=o(QH).                    \tag{9}
~~~
On the central interval in (7), summing (5) gives equality up to $o(QH)$. For $`j<\eta t_*`$ use $b_j\le\min(\ln2,H+e/j)$ to bound $\sum L_j\ll e+\eta QH$ by (3), splitting at $j=\lceil e\rceil$. From $`(1-\eta)t_*`$ to $t_0$ use $b_j\le2H$ to bound the sum by $O(\eta QH+H^2)$. Finally $\sum_{j>t_0} L_j\le 2(Q-s_{t_0})$. Letting $\eta\downarrow0$ proves
~~~math
                      B_\infty(1)=(4+o(1))QH .                          \tag{10}
~~~

For every integer $`R\ge 2t_*`$ we also have
~~~math
     \sum_{k\ge R} kD_k\le 2(R i_R+Q-s_R)\le 6(Q-s_{t_0})=o(QH),         \tag{11}
~~~
by summing tails and using $i_R\le(Q-s_{t_0})/(R-t_0)$. Both allowed cutoffs exceed $`2t_*`$ eventually since $h\ge9/4$. Below $`2t_*`$ the weight $f_n(1-z^k)$ stays bounded and converges to $\lambda/h$ whenever $`k/t_*\to1`$. Equations (8) and (11) give $f_n(B_T(z)-B_\infty(1))/Q\to2\lambda/h$. This proves (1).

## Arbitrarily slow finite cutoffs

If ordinary growth is uniformly exponential, the [entropy and support comparison](an-exact-tauberian-test-at-one-original-prime-and-one-multiplier.md#from-entropy-to-the-number-of-distinct-sums) gives $s_n\gg n$. Then (3) gives the fixed saving for every cutoff.

Conversely, failure of exponential growth gives units with $H\to0$ by the same inverse estimate used above. For each unit take an arbitrarily large eligible reducing prime, using the [fixed-field prime argument](a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md). Since $T/n\to\infty$, we can arrange $`T\ge2t_*`$ and $e=o(QH)$ by choosing the primes sufficiently large one unit at a time. Equations (9) through (11) use only these two conditions, eligibility and $H\to0$. Thus $B_T(1)/Q=(4+o(1))H\to0$. This proves the stated equivalence.
