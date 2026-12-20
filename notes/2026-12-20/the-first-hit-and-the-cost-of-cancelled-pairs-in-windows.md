# The first hit and the cost of cancelled pairs in windows

For [one pair in each window](one-pair-per-window-and-the-distribution-of-covered-positions.md#a-test-using-one-interval), two costs add. A short initial sample already covers a region whose size is controlled by the local Fourier averages. Pairs that cancel exactly then reach fresh points. The two contributions give a universal lower bound with leading constant two. Near equality determines how the coverage changes when one changes the length of the intervals drawn around the same starts.

## A bound from the time of the first hit

On the cycle of $m$ positions take $j=\lceil m/b\rceil$ independent uniform starts $Y_i$, with $B=[0,b)$ and $1\le b\le m$. In each $Y_i+B$ take independent uniform positions $L_i,R_i$. Condition on equality of the sums of $x^{L_i}$ and $x^{R_i}$ modulo a prime $p$, using the representatives in $[0,m)$ for exponents. Write $\Psi$ for the expected fraction covered by the windows after conditioning. A pair is **cancelled** if $L_i=R_i$.

Use the [exact sampling law (4)](one-pair-per-window-and-the-distribution-of-covered-positions.md#an-exact-sampling-law-and-two-lower-bounds). With uniform frequency $\xi$ let

~~~math
       C_v=\frac1b\sum_{i\in v+B}\exp(2\pi\mathrm i \xi x^i/p),
       \quad W=\frac1m\sum_v |C_v|^2,\quad
       D_j=\mathbb E_\xi W^j,\quad
       d\nu=\frac{W^j}{D_j}\,d\Pr_\xi .
~~~

Here $D_j$ is the return probability. The proof also works for any list of labels in a finitely generated abelian group, by using Haar probability on its character group. Under the return law the starts can be drawn by first sampling $\xi$ from $\nu$, then sampling independently with probabilities $|C_v|^2/(mW)$. This describes the starts alone. We use deletion to count cancellations under the actual joint law of the pairs.

Put $h=b/m$. For a uniform independent test point $y$, set

~~~math
           G_y=\frac1b\sum_{v\in y-B}|C_v|^2,\qquad X_y=hG_y/W,
           \qquad \psi(\xi)=\overline{1-(1-X_y)^j},
~~~

where the bar averages over $y$. Under $\nu$ we have $W>0$, $\bar G=W$ and $\bar X=h$. Given the frequency, $X_y$ is the chance for one window to cover $y$, and $\Psi=\mathbb E_\nu\psi$.

For every $1\le k\lt j$,

~~~math
  \boxed{\displaystyle
      \Psi\ge\mathbb E_\nu\left[
            W(1-e^{-kh/W})
           +\frac{(j-k)h}{bW}\max\{1-\psi,(1-h)^{j-1}\}\right].}      \tag{1}
~~~

Indeed the chance of a hit among the first $k$ starts given $\xi$ is
$f=\overline{1-(1-X_y)^k}$. For each $y$,

~~~math
           1-(1-X_y)^k\ge 1-e^{-khG_y/W}
                           \ge G_y(1-e^{-kh/W})
~~~

by concavity, so $f\ge W(1-e^{-kh/W})$.

For $k\le i\lt j$, count just those first hits at trial $i+1$ with a cancelled pair. Deleting this pair leaves a return of length $j-1$, and its own start is uniform independent of the residual return. The joint probability under the original returning law is therefore

~~~math
      \frac{h}{bD_j}\,\mathbb E_\xi
                     W^{j-1}\overline{(1-X_y)^i}
             =\mathbb E_\nu\frac{h}{bW}\overline{(1-X_y)^i}.
~~~

In the uniform integral set the integrand to zero when $W=0$. The average of the power is at least $1-\psi$ and at least $(1-h)^{j-1}$ by Jensen. The first-hit events are disjoint, so summing proves (1). In particular (1) remains true with $f$ in place of its lower bound.

## The leading lower bound

Write $r=b^{-1/2}$. As $b\to\infty$, uniformly in the input,

~~~math
             \boxed{\displaystyle \Psi\ge(2-o(1))r .}                  \tag{2}
~~~

More generally let $a\asymp r$ and $\lambda=1/(ba)$. If $W/a\to1$ in $\nu$-probability then

~~~math
             \boxed{\displaystyle \Psi\ge(1-o(1))(a+\lambda).}         \tag{3}
~~~

In particular if $bH^2$ tends to any fixed positive finite number, $a\sim1/(bH)$ and $W/a\to1$ in that law, then $\Psi\ge(1-o(1))(a+H)$.

It suffices to consider sequences with $\Psi=O(r)$. Since $\Psi\ge h$, we have $j\to\infty$, $jh\to1$. Choose $k=\lceil j\sqrt r\rceil$, so $k/j\to0$ and $kh\ge\sqrt r$. On a set of frequencies of probability tending to one we have $\psi\le\sqrt\Psi=o(1)$. On this set, when $W\le r^{3/4}$ the bracket in (1) is at least

~~~math
                       (1-o(1))(W+r^2/W).
~~~

When $W>r^{3/4}$ the first term alone is at least $(1-o(1))r^{3/4}$ by monotonicity in $W$. This proves (2) by the arithmetic-geometric mean inequality. It also proves (3) by restriction to $W/a=1+o(1)$ with probability tending to one. In case of equality to leading order in (2), we necessarily have $W/r\to1$ in probability. Indeed outside any fixed neighborhood of one for this ratio the bounds on the same good set gain a fixed multiple of $r$.

## What near equality forces

Assume henceforth that $b\to\infty$, $jr\to\infty$, and

~~~math
          a\asymp r,\qquad \lambda=1/(ba),\qquad
          W/a\to1\ \text{in }\nu\text{-probability},\qquad
                         \Psi=a+\lambda+o(r).
~~~

These hypotheses include equality to leading order in (2) with $a=r$, as long as $jr\to\infty$. This length condition holds for instance if $b\le m^{1/3}$.

After sampling the returning tuple, keep the starts and use intervals of a new integer length $l$ in $[1,m]$. Let $P_i(l)$ be the fraction covered by the first $i$ such intervals. Write $P_i^{=}(l)$ and $P_i^{\ne}(l)$ for the fractions covered by just the cancelled and just the noncancelled pairs respectively. For fixed $0<s\le1$ put $i=\lfloor sj\rfloor$. If $l/b\to A$ for fixed $0<A<\infty$, then

~~~math
     \boxed{\begin{aligned}
            P_i^{\ne}(l)&=a+o_{L^1}(r),\qquad
            P_i^{=}(l)=sA\lambda+o_{L^1}(r),
            \\ P_i(l)&=a+sA\lambda+o_{L^1}(r).
     \end{aligned}}                                                    \tag{4}
~~~

On the larger scale $\lambda l/b\to A$ with $0<A<\infty$,

~~~math
       \boxed{\displaystyle
          P_i^{\ne}(l)\to0,\qquad P_i(l)\to 1-e^{-sA}\quad\text{in }L^1.} \tag{5}
~~~

Here $o_{L^1}(r)$ means that the expected absolute error is $o(r)$.

### The number of cancelled pairs

The proof of (1) bounds $\Psi$ below by $\mathbb E_\nu(f+t)$ where

~~~math
          t=\frac{(j-k)h}{bW}\max\{1-\psi,(1-h)^{j-1}\}.
~~~

We have $t/\lambda\to1$ in probability and $f/a\ge1-o_{\Pr}(1)$ by the chord bound. Since both terms are nonnegative, $a\asymp\lambda\asymp r$ and $\Psi=a+\lambda+o(r)$, both ratios converge to one in $L^1(\nu)$. Indeed the expected negative parts of their differences from one tend to zero, so the same holds for the positive parts. Also $t/\lambda\gg a/W$ since $(1-h)^{j-1}\to e^{-1}$. Thus $a/W\to1$ in $L^1(\nu)$ by uniform integrability.

Let $R_i$ count cancellations in the first $i$ pairs and put $R=R_j$. Deletion gives $\mathbb E R=j\mathbb E_\nu(1/(bW))\sim j\lambda$. In fact for every real $z$,

~~~math
           \mathbb E z^R=
            \frac{\mathbb E_\xi (W-(1-z)/b)^j}{D_j}.                 \tag{6}
~~~

Expand $z^R$ by marking a subset of cancelled pairs. A prescribed subset of size $u$ contributes $(z-1)^u b^{-u}D_{j-u}/D_j$, giving (6).

Take $z=e^{-c/(j\lambda)}$ for $c=1,2$. The part with $W<1/(2b)$ has absolute contribution at most $2^{-j}$ eventually since $D_j\ge b^{-j}$ by cancelling every pair and $1-z\to0$. On the complement use $\nu$ and the factor $(1-(1-z)/(bW))^j$. This factor is bounded by one in modulus and converges in probability to $e^{-c}$, since $W/a\to1$. The two moments give vanishing variance for $e^{-R/(j\lambda)}$ and hence $R/(j\lambda)\to1$ in probability. The mean estimate then gives $L^1$ convergence. Conditional on $R$ the cancellation locations among trials are exchangeable, so $R_i$ has conditional mean $iR/j$ and variance at most $R$. Therefore

~~~math
                   R_i/(j\lambda)\to s\qquad\text{in }L^1.             \tag{7}
~~~

### Coverage by the short initial sample

Keep $k=\lceil j\sqrt r\rceil$. We show for every fixed $A>0$,

~~~math
               P_k(\lfloor A b\rfloor)=a+o_{L^1}(r).                 \tag{8}
~~~

At length $b$ the conditional mean given the frequency is $f$. For independent random intervals of length $l$ the variance of the covered fraction is bounded by $l/m$ times its mean. Indeed deletion of one trial changes the fraction by at most $l/m$, and these deletion differences sum to at most the covered fraction, since each counts points covered only once. The variance bound follows by tensorization of variance, bounding each conditional variance by the expected squared difference from the value with the trial deleted. Applied conditionally at $l=b$ this gives mean squared fluctuation at most $h\mathbb E_\nu f=O(ha)=o(r^2)$. Thus (8) holds at length $b$.

To vary the length write $F_y=1-(1-X_y)^k$ and $d=kh/W$. The expected average of the nonnegative differences

~~~math
                  F_y-G_y(1-e^{-d})
~~~

is $o(r)$, since $\mathbb E_\nu f\sim a$ and $W(1-e^{-d})/a\to1$ in probability. Restrict to frequencies with $a/2\le W\le 2a$, calling these good. The other frequencies contribute $o(r)$ to $\mathbb E_\nu f$ by the $L^1$ estimate. On the good set $d\to\infty$ uniformly. For $d\ge2$ and $0\le u\le1$,

~~~math
    1-e^{-du}-u(1-e^{-d})\ge(1-e^{-1})^2\min(u,1-u)
~~~

by concavity on either side of $1/2$ and evaluation there. Consequently, on the good set the expected average of $\min(G_y,1-G_y)$ is $o(r)$. Take $E=\lbrace y:G_y\ge1/2\rbrace$ there and $E=\varnothing$ otherwise. Then

~~~math
      \mathbb E_\nu\overline{|F_y-\mathbf1_E(y)|}=o(r),
                       \qquad \mathbb E_\nu |E|/m\sim a .             \tag{9}
~~~

Indeed the three errors on the good set are the chord differences, $W e^{-d}$ and the rounding errors. In the sampling law the first formula is exactly the expected normalized symmetric difference of the actual first $k$ intervals' union and $E$.

For $|u|\le b/3$, $|G_{y+u}-G_y|\le |u|/b$ by the moving average formula. If membership in $E$ differs, the two rounding errors sum to at least $2/3$. The triangle inequality for translations, using at most four such steps for $b$ large, gives $\mathbb E_\nu|E\triangle(E+b)|/m=o(r)$. Doubling the intervals takes the union with a translate by $b$, so the expected gain from doubling is $o(r)$ by (9).

For any fixed $0<A<1$, the points of $E$ on which $G_y<1-A/2$ have expected fraction $o(r)$ by the rounding estimate. At the others, restricting the $b$ starts covering $y$ to the last $\lfloor Ab\rfloor$ of them leaves at least $(A/2-o(1))b$ in the sum of their $|C_v|^2$. The chance of missing in $k$ trials is therefore $o(1)$ uniformly there since $d\to\infty$. Monotonicity now gives (8) for shorter intervals. For longer ones use the fact that coverage for fixed starts is concave in integer length. With at least one start, the size of the union is the sum of the cyclic gaps truncated at the interval length. Thus the gain at any fixed multiple above one is at most a constant times the gain from doubling. This proves (8).

### Separating the two contributions

Conditional on the cancellation pattern and all data of noncancelled pairs, the cancelled starts are independent uniform. Indeed the return equation then ignores their positions. Thus the conditional mean of $P_i^{=}(l)$ is $1-(1-l/m)^{R_i}$, with variance at most $l/m$ times this mean by the deletion estimate.

When $l/b\to A>0$, (7) gives $R_i l/m=sA\lambda+o_{L^1}(r)$. The same holds for the conditional mean by $1-(1-l/m)^{R_i}\le R_i l/m$, the ratio tending to one in probability when the latter is positive, and uniform integrability after division by $r$. The conditional variance bound is $o(r^2)$ on average. When $\lambda l/b\to A>0$, we have $l/m\to0$ and $R_i l/m\to sA$ in probability. Thus the conditional mean tends to $1-e^{-sA}$ in $L^1$ and the variance tends to zero.

At length $b$ the expected overlap of the two parts of the full sample is

~~~math
                \mathbb E\left[P_j^{\ne}(b)\big(1-(1-h)^R\big)\right]
                                     =o(r).
~~~

Indeed $P_j^{\ne}(b)\le P_j(b)\to0$ in probability, while the other factor divided by $r$ is uniformly integrable. Subtracting the cancelled contribution from the full mean gives $\mathbb E P_j^{\ne}(b)=a+o(r)$. Removing cancellations in the first $k$ trials costs at most $h\mathbb E R_k=o(r)$. Hence the expected gain of the noncancelled starts after trial $k$ is $o(r)$ at length $b$. The same gain at length $2b$ is at most twice this much by taking the union with the translate by $b$. It follows from (8) that

~~~math
        \mathbb E\big[P_j^{\ne}(2b)-P_j^{\ne}(b)\big]=o(r).
~~~

At every fixed multiple of $b$, (8) still gives the lower bound using the first $k$ trials since removing their cancellations costs $O(h\mathbb E R_k)=o(r)$. Monotonicity and concavity for the full noncancelled sample give the matching upper bound for $P_i^{\ne}(l)$, proving the first assertion of (4). The same overlap estimate as before gives the assertion for the full union. If $\lambda l/b\to A>0$, concavity bounds the extra noncancelled coverage beyond length $b$ by $O(1/\lambda)$ times the expected gain from doubling. This is $o(1)$, proving (5).

## Reading the cancellation pattern from the starts

Call a start isolated if every other start has cyclic distance greater than $b$ from it. Under the near-equality assumptions, declaring exactly the isolated starts cancelled makes $o(j\lambda)$ mistakes in expectation.

Indeed an isolated noncancelled start after trial $k$ contributes its whole interval to the gain of the noncancelled cover after trial $k$. All these intervals are disjoint. The expected gain at length $b$ is $o(r)$, so the expected number of such starts is $o(r)/h=o(j\lambda)$. By exchangeability the same estimate holds counting all trials since $k=o(j)$.

For a cancelled start, conditional on the pattern and the noncancelled data, the probability of being within distance $b$ of any noncancelled start is $P_j^{\ne}(2b+1)$ by translation. The probability of being that close to another cancelled start is at most $\min(1,R(2b+1)/m)$. Both quantities tend to zero in probability by (4) and (7). Weighting by the uniformly integrable $R/(j\lambda)$ proves the bound on missed cancellations.

Let $D$ denote the vector of cancellation indicators and $Y$ the vector of starts. With entropy in nats we obtain

~~~math
  \boxed{\displaystyle
    \mathsf H(D)\sim j\lambda\ln(1/\lambda),\qquad
    \mathsf H(D\mid Y)=o(j\lambda\ln(1/\lambda)).}                     \tag{10}
~~~

For the upper bounds use subadditivity and concavity of binary entropy, first for $D$ with mean fraction $\sim\lambda$ and then for the error vector with mean fraction $o(\lambda)$. Given $Y$ the error vector determines $D$. For the lower bound, exchangeability gives $\mathsf H(D)\ge\mathbb E\ln\binom jR$. On the event $R=(1+o(1))j\lambda$ of probability tending to one, $\ln\binom jR\ge R\ln(j/R)=(1+o(1))j\lambda\ln(1/\lambda)$ by (7).

The lower bound (2) still tends to zero with $b$. These arguments leave open whether the covered fraction has an absolute positive lower bound.
