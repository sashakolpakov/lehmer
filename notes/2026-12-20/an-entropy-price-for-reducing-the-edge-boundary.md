# An entropy price for reducing the edge boundary

Let $A$ be the subset sums of a list $x_1,\ldots,x_n$ in a finite abelian group $G$. For a random variable $W$ with law $\mu$ in $G$, put

~~~math
          V(W)=\frac12\sum_{i=1}^n\sum_{y\in G}|\mu(y+x_i)-\mu(y)|.
~~~

For uniform $W$ on $Y$ this is the outgoing edge count divided by $|Y|$. Given a nonempty domain $X\subseteq G$, set

~~~math
          F_j(X)=\min_{\varnothing\ne Y\subseteq X}
                                \ln\frac{|Y+jA|}{|Y|}\quad(j\ge1).
~~~

All entropies use natural logarithms.

## An exact inequality for every list

**Theorem.** Suppose $W,Z$ have any joint distribution with $W-Z\in X$ almost surely. Then

~~~math
              \boxed{\displaystyle
                     jV(W)+I(W;Z)\ge F_j(X) .}                        \tag{1}
~~~

In particular if $U$ takes values in $X$ and $Z$ is any independent noise, then

~~~math
              \boxed{\displaystyle
           H(U+Z)-H(U)\ge F_j(X)-jV(U+Z) .}                           \tag{2}
~~~

Here $I$ denotes mutual information. Only the entropy gained by the sum is charged. The noise itself can have much greater entropy.

More precisely, let $\sigma$ be any probability on $G$ and let $q(y)=\sigma(y-X)$ be the probability that a random translate of $X$ covers $y$. We claim

~~~math
               jV(W)+\mathbb E[-\ln q(W)]\ge F_j(X).                  \tag{3}
~~~

Take $\sigma$ to be the marginal law of $Z$. Conditional on $W=y$ the law of $Z$ is supported on $y-X$. Its relative entropy with respect to $\sigma$ is at least $-\ln q(y)$, by subtracting the relative entropy with respect to $\sigma$ conditioned on $y-X$. Averaging gives (1). For independent noise $H(U+Z\mid Z)=H(U)$, proving (2).

## Taking independent copies

Use $a$ copies of the group and in each copy include the original list, supported in that coordinate alone. The new set of binary sums is the Cartesian power $A^a$. For every $Y\subseteq X^a$,

~~~math
                 |Y+(jA)^a|\ge e^{aF_j(X)}|Y|.                       \tag{4}
~~~

Indeed add $jA$ in each coordinate successively. At the time it is processed the fibers in that coordinate are still subsets of $X$. Apply the minimum expansion to each nonempty fiber and sum.

Assume $c=\mathbb E[-\ln q(W)]<\infty$, as otherwise (3) holds automatically. For fixed $\eta>0$ let

~~~math
            X_a=\left\{(y_1,\ldots,y_a):
                         \prod_{l=1}^a q(y_l)\ge e^{-a(c+\eta)}\right\}.
~~~

The law of independent copies of $W$ gives $X_a$ mass $1-\epsilon_a$ with $\epsilon_a\to0$ by the law of large numbers. Its total variation summed over the directions is $aV(W)$ by the product formula for probabilities.

For any nonempty $Y\subseteq X_a$, some translate of $X^a$ covers at least $e^{-a(c+\eta)}|Y|$ of its elements. This follows by averaging over the independent translation law $\sigma^a$. Apply (4) to that part after translating it back. Hence in the product group

~~~math
                    F_j(X_a)\ge a(F_j(X)-c-\eta).                     \tag{5}
~~~

On the other hand, the [bound allowing mass outside a domain (4)](smoothing-a-boundary-test-and-allowing-exceptional-mass.md#a-bound-allowing-mass-outside-the-domain), with penalty $\lambda=2a(V(W)+1)$, gives

~~~math
   F_j(X_a)\le j\big(aV(W)+\lambda\epsilon_a\big)+O(1)
~~~

for large $a$, since the ratio of the penalized minimum to $\lambda$ is at most $1/2+\epsilon_a$. Divide by $a$, let $a$ tend to infinity and then let $\eta$ decrease to zero. This proves (3).

## An exact test with a noisy boundary edge

Fix a nonempty $Y$ with $\partial Y>0$. For each pair $(i,y)$ write $d_i(y)=1_Y(y+x_i)-1_Y(y)$. Sample uniformly from the $2\partial Y$ pairs with $d_i(y)\ne0$ and label the pair by the sign of $d_i(y)$. The two signs are equally likely. Add independent noise $Z$ to the location and disclose $(i,y+Z)$. Let $e$ be the smallest possible probability of guessing the sign incorrectly from this observation.

For $U$ uniform on $Y$ independent of $Z$, write $P=\partial Y/|Y|$. Then

~~~math
       V(U+Z)=P(1-2e),\qquad
       \boxed{\displaystyle
          H(U+Z)-H(U)\ge F_j(Y)-jP(1-2e).}                             \tag{6}
~~~

Indeed the difference of the two joint masses at each observation, with the sign included in each mass, is the convolution of $d_i$ with the noise law divided by $2\partial Y$. Summing its absolute value gives $1-2e$ since the optimal decision takes the more likely sign. The same sum is $V(U+Z)/P$. Apply (2).

## At a maximal Abel average

For the first $n$ powers of a multiplier of order at least $n$ at an $n$-bit prime $p$, take $m\to\infty$, $\ln m=o(n)$ and set $D=\ln p/\ln m$. Suppose

~~~math
        \frac1D\sum_{j\ge1}\frac jm e^{-j/m}
                       \ln\frac{|(j+1)A|}{|jA|}\to1 .
~~~

For $Y=mA$, the [Tauberian conclusion (9)](from-one-abel-average-of-whole-sets-to-every-subset-at-the-same-scale.md#equivalent-conclusions-for-individual-increments) gives $F_{\lfloor tm\rfloor}(Y)/D\to\ln(1+t)$ for every fixed $t>0$. Also $P\sim D/m$, by the [minimum edge bound](a-sharp-edge-boundary-threshold-for-the-cayley-graph-of-the-powers.md#a-threshold-using-only-the-edges-of-the-powers) and the [whole-set upper bound](directional-boundaries-and-the-lengths-of-gaps-in-ordinary-sumsets.md#finite-comparison-at-one-cap).

Take any sequence of independent noises. If the optimal error has lower limit at least $\alpha$ for $0\le\alpha<1/2$, then (6) gives

~~~math
       \boxed{\displaystyle
      \liminf\frac{H(U+Z)-H(U)}{D}
                  \ge -\ln(1-2\alpha)-2\alpha\ge 2\alpha^2 .}          \tag{7}
~~~

Indeed the lower bound for each $t$ is $\ln(1+t)-t(1-2\alpha)$, with supremum at $t=2\alpha/(1-2\alpha)$ or in the limit as $t$ decreases to zero. If the error tends to $1/2$ the entropy gain divided by $D$ tends to infinity.

In particular, **every** sequence of noises with $H(Z)=o(D)$ allows sign recovery with error tending to zero, since the entropy gain is at most $H(Z)$. The same conclusion holds for much larger noises if their entropy gain is $o(D)$. The statement follows by applying (7) on any putative subsequence of positive error.

For example, at every displacement $z$, use a uniform choice of zero or $z$. With $`E_i^\pm=\{y:d_i(y)=\pm1\}`$ this implies

~~~math
       \max_{z\in G}\sum_i
       \big(|E_i^+\cap(E_i^-+z)|+|E_i^-\cap(E_i^++z)|\big)
                                             =o(\partial Y).          \tag{8}
~~~

Each conflicting observation contributes $1/(4\partial Y)$ to the optimal error. The displacement can be chosen after the full set $Y$ is known and need not be a multiple of any prescribed length in the cyclic ordering.

## A sufficient inequality at one scale

Set $m=\lfloor n/\ln n\rfloor$. A sufficient result would be fixed constants $0<\alpha<1/2$ and $\eta>0$ such that at infinitely many bit lengths, for every eligible input with $P\ge(1-\eta)D/m$, there is an independent noise with

~~~math
              e\ge\alpha,\qquad
              H(U+Z)-H(U)\le
                        (-\ln(1-2\alpha)-2\alpha-\eta)D .
~~~

Indeed failure of [uniform exponential binary growth](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent) supplies a maximizing Abel sequence at all sufficiently large bit lengths by the [sharp Abel theorem](a-sharp-abel-average-for-repeated-ordinary-sums.md#one-value-and-a-converse-at-the-same-prime). Such a noise would contradict (7). Constructing the noise with this fixed margin remains open.
