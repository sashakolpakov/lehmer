# Three neighbouring counts of ordinary subsets

## The inequality on a prime cycle

For an odd $n$-bit prime $p$ and a multiplier $x$ of order at least $n$, take $m=\lfloor n/2048\rfloor$. Let

~~~math
    B(v)=\#\left\{I\subseteq\{1,\ldots,m\}:
                                  \sum_{i\in I}x^i=v\bmod p\right\}.
~~~

Every subset is equally likely. Sample its sum $Y$ with probabilities $B(v)/2^m$. Here is the remaining problem with one numerical choice of width.

**Find an absolute $\epsilon>0$ such that at every sufficiently large eligible input**

~~~math
       \boxed{\displaystyle
       \Pr\{B(Y-1)B(Y+1)\le (1-\epsilon)B(Y)^2\}\ge\epsilon .}         \tag{1}
~~~

Thus the count must exceed the geometric mean of its two neighbours by a fixed relative margin on a fixed share of the words. All three counts are for the same ordinary subsets. The question is open.

**Theorem.** The bound (1) is equivalent to uniform exponential growth of the ordinary subset sums on the first $n$ powers. It suffices to prove (1) uniformly at an unbounded sequence of bit lengths. Define

~~~math
       D=2^{-m}\sum_{v\bmod p}
                     \left(B(v)-\sqrt{B(v-1)B(v+1)}\right)_+ .
~~~

Then (1) asks precisely for $D$ bounded below, up to changing the constant. Indeed the summand after division by the positive sampled count lies in $[0,1]$. If (1) holds, $D\ge\epsilon(1-\sqrt{1-\epsilon})$. If $D\ge b>0$, the deficit fraction is at least $b/2$ with probability at least $b/2$, which implies (1) with $\epsilon=b/2$.

We prove a quantitative inverse at **every prime**. Along any sequence with $n\to\infty$ and $D\to0$, some nontorsion algebraic unit $\beta$ of degree $o(n)$ reducing to $x$ satisfies

~~~math
                      \boxed{4\ln M(\beta)\le(1+o(1))D.}               \tag{2}
~~~

Conversely, for reductions of units with $H=\ln M(\beta)\to0$ and $d\ln(6n)/n=O_C(H^C)$ at every fixed $C>0$, we have $D\sim4H$. In fact the deficit fraction divided by $4H$ converges to one in every fixed finite $L^q$ norm. The choice $1/2048$ leaves room in a lattice estimate below and has no optimizing role.

## Extending a short interval

For a probability law $P$ on an additive group with a distinguished element one, let $P_j(v)=P(v-j)$. Write

~~~math
     \mathcal D(P)=\sum_v(P(v)-\sqrt{P_1(v)P_{-1}(v)})_+,\qquad
     \mathcal A(P,Q)=\sum_v\sqrt{P(v)Q(v)} .
~~~

The function $\mathcal D$ is convex by concavity of the geometric mean and translation invariant, so convolution with independent noise decreases it weakly. Also

~~~math
   1-\mathcal A(P,P_2)\le\mathcal D(P),\qquad
   1-\mathcal A(P,P_1)\le\mathcal D(P).                                \tag{3}
~~~

The first inequality follows by dropping the positive part. For the second, at positive masses put $a=P_1/P$ and $b=P_{-1}/P$. Then $(\sqrt a+\sqrt b)/2\ge(ab)^{1/4}\ge\min(1,\sqrt{ab})$. Average against $P$. In particular $D=\mathcal D(\mathcal L(Y))$ is positive, since otherwise the law is uniform, impossible for an odd prime and a power of two words.

Let $F_j$ be the entropy of a fair binary sum on the first $j$ powers, beginning at exponent zero. Then

~~~math
                 F_{m+1}-F_m\le2D,\qquad
                 F_l\le m\ln2+2lD\quad(l\ge m).                       \tag{4}
~~~

For $P=\mathcal L(Y)$ the first difference is the information about an independent fair bit added to $Y$. The posterior mean of its sign is $(P_1-P)/(P_1+P)$. The information is bounded by the expected square of this mean by the chi-squared bound against the fair bit. This square average is at most $\sum_v(\sqrt{P_1(v)}-\sqrt{P(v)})^2$ since $(\sqrt a+\sqrt b)^2\le2(a+b)$, giving the first estimate by (3). The increments decrease with length by adding independent noise to the observation of the first bit. This proves the second estimate.

## A unit that retains the comparison

Suppose $D\to0$. Set

~~~math
                 L=\lceil n/\sqrt D\rceil,\qquad T=5\ln(1/D).
~~~

Use the integer relation lattice $\Lambda_j$ for $1,x,\ldots,x^{j-1}$ and its cost

~~~math
     C_j(t)=\min_{A\subseteq\Lambda_j}
          \big(\ln\det A+t(j-\mathop{\rm rank}A)\big),
                        \qquad u=\ln\sqrt2 ,
~~~

where the determinant is covolume in the span. By [the binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) and (4),

~~~math
      C_{4L}(u)\le48F_{4L}\le
                     (48(\ln2)/2048+o(1))n<0.017n .
~~~

Thus the [precision argument (5)–(6)](one-fixed-density-and-the-square-of-the-endpoint-distance.md#raising-the-precision-at-the-same-prime) applies with $D$ replacing its small parameter. It gives a nontorsion unit $\beta$ of degree $o(n)$ reducing to $x$, such that all rows of the greatest-rank minimizing lattice at width $2L$ and threshold $T$ vanish at $\beta$. Indeed the estimate for $C_{4L}(u)$ alone bounds the codimension at $2L$ by $4C_{4L}(u)/\ln(1/D)$. Raising the threshold therefore costs at most $20C_{4L}(u)$ more through width $4L$, keeping the cost below $\ln p$. The proof of saturation, selection of the common factor and exclusion of torsion there is unchanged.

To compare translates **two apart** give each site a new digit $N_i$ equal to the sum of a fair bit and an independent Bernoulli bit of probability $D$. All digits are independent. Write $X_l,Z_l$ for the sums at $\beta,x$ on exponents $0,\ldots,l-1$, and $R_l=\mathsf H(X_l\mid Z_l)$. The [conditional projection bound (4)](an-early-endpoint-drop-forces-a-small-unit-of-controlled-degree.md#how-much-information-reduction-can-lose) gives

~~~math
             R_{2L}\ll L T e^{-2T}.
~~~

It uses just the vanishing of the minimizing lattice and independent digits of variance at most one. Explicitly the difference between the digit vector and an independent copy conditional on its residue projects off that lattice to a vector of mean squared norm at most $4L$. The projected relation lattice scaled by $e^{-T}$ has all sublattice covolumes at least one. Comparison with Gaussian weights as in the linked proof gives the bound.

Removing the first digit gives
$R_l-R_{l-1}=I(N_0;X_l\mid Z_l)$,
so at some $L<l\le2L$ this conditional information is $O(T e^{-2T})$. For $j=0,2$ denote the law of $X_l$ given $N_0=j$ by $Q_j$ and its reduction by $P_j$. Apply the same rule to both residue laws, sampling $X_l$ given $Z_l$ under the unconditioned digit experiment. Denote the resulting reconstructions by $\widetilde Q_j$. By conditional Pinsker and convexity,

~~~math
       \|Q_j-\widetilde Q_j\|_{\rm TV}
             \ll\sqrt{T e^{-2T}/D}=o(D^2) ,
~~~

since both digit probabilities are at least $D/2$ eventually. The cost of using a second bit of vanishing bias appears just in this denominator.

The law $P_0$ is obtained by adding independent noise to the original fair sum $Y$, and $P_2$ is its translate by two. By (3) and convolution monotonicity,
$1-\mathcal A(P_0,P_2)\le D$.
The same sampling rule increases affinity weakly by Cauchy–Schwarz. Since the Euclidean distance of square roots of probability vectors is at most the square root of twice their total variation distance, replacing both reconstructions by the true laws changes affinity by $o(D)$. Consequently

~~~math
                    1-\mathcal A(Q_0,Q_2)\le D+o(D).                   \tag{5}
~~~

## Why the factor is four

Use the [contracting observation](the-forced-power-distance-at-any-fixed-positive-density.md#a-bounded-linear-statistic) with $H=\ln M(\beta)$ and $\rho=1-e^{-2H}$. It is a real linear combination of embeddings with value $v_i$ on $\beta^i$, $v_0=1$ and $\sum_{i\ge0}v_i^2=1/\rho$. On $Q_0,Q_2$ its means differ by two and its common variance satisfies

~~~math
                  \sigma^2=(1/4+D(1-D))\sum_{i=1}^{l-1}v_i^2
                            \le(1/4+D)/\rho .
~~~

For the statistic $W$ centered at the midpoint of the two means, Cauchy–Schwarz yields

~~~math
 \begin{aligned}
        4 &=\left(\sum W(\sqrt{Q_2}-\sqrt{Q_0})
                                  (\sqrt{Q_2}+\sqrt{Q_0})\right)^2
           \\ &\le 2(1-\mathcal A(Q_0,Q_2))\cdot4(\sigma^2+1).
 \end{aligned}
~~~

By (5) this forces $\sigma^2\to\infty$, hence $\rho\to0$. Substituting $\rho\sim2H$ gives (2). In particular this direction uses a second moment bound alone after the comparison is lifted.

## Attainment and the remaining inequality

For the converse assume the stated degree and width hypotheses and take a reducing prime. At length $m+1$ the ordinary partitions are unchanged on reduction by the [norm estimate](the-curvature-of-ordinary-subset-counts-on-a-growing-box.md#the-reductions-and-what-is-measured-on-them). Condition (2) of the [first digit estimate](predicting-the-first-binary-digit-to-every-fixed-order.md#the-estimate) holds at this length. We show for every fixed finite $q\ge1$ that

~~~math
       \left\|\left(1-\frac{\sqrt{B(Y-1)B(Y+1)}}{B(Y)}\right)_+
                                -4H\right\|_{L^q}\ll_q H^{3/2}.        \tag{6}
~~~

Couple two full words by taking the same suffix and fixing the first sign to be negative and positive, respectively. Their readings are $Y,Y+1$. Let $U(v)$ be the conditional mean of the first sign given the full reading $v$ in the fair experiment and put $U_-=U(Y)$ and $U_+=U(Y+1)$. Each marginal reading law is the ordinary one conditioned on an event of probability one half. Hence (3) of the first digit estimate gives with the **same** suffix signs in both formulas

~~~math
             U_\pm=\pm\rho+\sum_{j=1}^m P_{0j}X_j
                                      +O_{L^q}(\rho^{3/2}).
~~~

Thus $U_+-U_-=2\rho+O_{L^q}(\rho^{3/2})$ and both predictors are $O_{L^q}(\sqrt\rho)$ by the squared sum bound $\sum_j P_{0j}^2=\rho$. Except on a set of probability $O_N(\rho^N)$ for every fixed $N$, both have magnitude at most $1/2$ by taking high moments.

On this event the exact odds are $B(v-1)/B(v)=(1+U(v))/(1-U(v))$ at both readings. Consequently the deficit fraction is $(1-e^{-w})_+$ where

~~~math
           w=\mathop{\mathrm{arctanh}} U_+-\mathop{\mathrm{arctanh}} U_-
                   =2\rho+O_{L^q}(\rho^{3/2}).
~~~

The error on the event uses the cubic Taylor remainder with the $3q$ moment estimates. The positive part function of $w$ just used is globally 1-Lipschitz. Since $1-e^{-2\rho}=4H+O(H^2)$ and the deficit is bounded by one on the exceptional set, this proves (6) and $D\sim4H$.

Finally if uniform growth fails, the [selection of reductions](the-curvature-of-ordinary-subset-counts-on-a-growing-box.md#the-reductions-and-what-is-measured-on-them) supplies such inputs at every sufficiently large width. Thus (1) would fail along every unbounded sequence of widths. If (1) fails uniformly in the sense that no positive constant works for all sufficiently large inputs, we can take a sequence with $D\to0$. Formula (2) then forces the infimum of positive log measures to be zero, equivalent to failure of uniform growth by the [fixed-density comparison](one-fixed-density-and-the-square-of-the-endpoint-distance.md#comparing-two-finite-cyclic-minima). This proves the equivalence.

## A lower bound and an Abel comparison

Write $r=\mathop{\rm ord}_p x$. The inverse (2) already yields a uniform estimate on the three counts at every sufficiently large eligible prime,

~~~math
       D\gg \max\left\{\frac{\ln p}{r},
                        \left(\frac{\ln\ln n}{\ln n}\right)^3\right\}.
~~~

Indeed on any sequence with $D\to0$ the norm of $\beta^r-1$ gives $\ln p\le d\ln2+rH$ with $d=o(n)$, and [Voutier's bound](https://arxiv.org/abs/1211.3110) applies to the same unit. Thus a sequence along which the ratio to the displayed maximum tends to zero is impossible.

Let $D_n$ be the minimum of $D$ over eligible inputs of bit length $n$ and let $s_n$ be the minimum log ordinary support divided by $n$ for the first **full** $n$ powers. If growth fails then

~~~math
   \boxed{\displaystyle
     (1-z)\sum_{j\ge j_0}\left|\ln\frac{D_{2^j}}{4s_{2^j}}\right|
                           z^j\longrightarrow0\qquad(z\uparrow1),}
~~~

and $D_{2^j}\sim 4s_{2^j}$ outside a set of $j$ of finite harmonic sum.

To check this, let $H_l$ be the least positive log measure of a unit through degree $l$ and take $a(n)=\lfloor n\exp(-(\ln\ln n)^2)\rfloor$. The minimum $H_{a(n)}$ tends to zero in this case. Its realizing units satisfy $d\ln(6n)/n=O_C(H_{a(n)}^C)$ for every fixed $C$ by the same degree bound. The [degree-one prime estimate](../2026-12-11/at-what-prime-size-a-small-mahler-measure-is-visible-in-ordinary-binary-sums.md#count-reductions-in-the-field-generated-by-the-multiplier) applies as before. Thus (2) and (6) give

~~~math
            (1-o(1))H_n\le D_n/4\le(1+o(1))H_{a(n)}.
~~~

The [minimum support comparison](one-fixed-density-and-the-square-of-the-endpoint-distance.md#comparing-two-finite-cyclic-minima) sandwiches $s_n$ between the same bounds. At $n=2^j$ use $b_j=\ln(1/H_{2^j})$ and $\ell_j=\lceil 3(\ln j)^2\rceil$, so $2^{j-\ell_j}\le a(2^j)$ eventually. The absolute log error is bounded by $b_j-b_{j-\ell_j}+o(1)$. The differences are nonnegative and sum through $J$ to $O((\ln J)^3)$ since $b_J=O(\ln J)$ and every increment occurs at most $\ell_J$ times. Hence the arithmetic averages tend to zero and partial summation gives the Abel estimate. On $2^l\le j<2^{l+1}$ the indices with difference above $1/l$ number $O(l^4)$, a set of finite harmonic sum over all blocks. This proves the pointwise claim. The bounds still allow both minima to tend to zero.
