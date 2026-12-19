# The overlap of two translated binary count tables

Here is a version of the [three-block test](matching-one-prescribed-change-across-two-empty-intervals.md) with **no erasures, matching algorithm or count labels**. Two ordinary binary count tables give one scalar. We prove a lower bound from conditional entropy and an upper bound by successive one-dimensional Gaussian estimates. The upper bound also works on every prescribed middle support with fair signs. This permits testing just the full support in the matching problem.

## A scalar in one prime cycle

Take $m=k^2$, $N=k\lceil\log_2 k\rceil^2$ and $g=k$. Use $2^{m-1}<p<2^m$ prime and $x$ of order at least $m$ with all binary sums on $[0,k)$ distinct. Write $\mu,\nu$ for the probability tables of fair binary readings $A,B$ on $[-N-g,-g)$ and $[k+g,k+g+N)$ respectively. For a probability table on the cycle set

~~~math
              F_\mu(y)=\sum_z\sqrt{\mu(z)\mu(z+y)} .
~~~

This is the Hellinger affinity with its translate, between zero and one. Let $C,C'$ be independent fair binary readings on $[0,k)$ and put

~~~math
          \mathcal A=\mathbb E\,[F_\mu(C-C') F_\nu(C-C')].
~~~

Write $h_j$ for the entropy of the fair sum on $j$ consecutive powers, in nats. Then

~~~math
       \boxed{\displaystyle
            \mathcal A\ \ge\ \exp[-2(h_{N+k+g}-h_N)] .}               \tag{1}
~~~

For the upper bound, put $w=N+k+g$. If all binary sums on $[0,w)$ are distinct then $\mathcal A=2^{-k}$. Otherwise the calculation below supplies a nontorsion unit of degree below $w$ preserving the entire binary partition, with log measure $H$. For all sufficiently large $k$,

~~~math
       \boxed{\displaystyle
              \mathcal A\le
               \left(\frac{1+e^{-\gamma/4}}2\right)^k,\qquad
                    \gamma=\min(1,e^{2H}-1).}                        \tag{2}
~~~

Indeed for **any** prescribed $I\subseteq[0,k)$ and independent fair signs, put $D_I=\sum_{i\in I}\epsilon_i x^i$. We have

~~~math
       \mathbb E F_\mu(D_I)\le e^{-\gamma |I|/4},\qquad
       \mathbb E F_\nu(D_I)\le e^{-\gamma |I|/4}.                    \tag{3}
~~~

Either estimate gives (2) by bounding the other affinity by one. In the distribution of $C-C'$ each position is present independently with probability $1/2$ and its sign is fair.

**Consequence.** The existence of a constant $\delta>0$ giving at least $e^{\delta l}$ distinct ordinary sums on the first $l=\lceil\log_2 p\rceil$ powers for all sufficiently large primes and every multiplier of order at least $l$ holds if and only if some absolute $c>0$ gives $\mathcal A\le e^{-ck}$ throughout this test for all sufficiently large $k$. If growth fails, one sequence of tested triples satisfies $\mathcal A=e^{-o(k)}$. The same criterion holds using just one of the two affinities. The diagonal $C=C'$ always contributes exactly $2^{-k}$, so one can omit it.

## The lower bound

Let $V$ be the uniform word giving $C$. Take $A,B,V$ independent and observe $T=(A+C,B+C)$. For each observed $t$ with positive probability let $\pi_t$ be the posterior distribution of $V$. Expansion of the two affinities gives the identity

~~~math
       \mathcal A
            =2^{-k}\sum_t \Pr(T=t)
                      \left(\sum_v\sqrt{\pi_t(v)}\right)^2 .
~~~

Indeed the conditional laws of $T$ for two given words are translates of the same product law. Their affinity is the product of the two affinities at the difference of their readings. Average over the two words and apply Bayes' formula.

By Jensen, $2\ln\sum_v\sqrt{\pi_t(v)}\ge\mathsf H(\pi_t)$, as seen by taking the mean of $\pi_t(v)^{-1/2}$ under $\pi_t$. A second application of Jensen gives $\mathcal A\ge e^{-\mathsf I(V;T)}$. Given $V$ the entropy of $T$ is $2h_N$. Each marginal has entropy at most $h_{N+k+g}$ by filling the missing positions with fair bits. This proves (1). With just one table the factor two in (1) can be omitted.

## A Gaussian estimate for each new signed position

We give the real vector calculation independently of powers. Let $G$ be positive definite, $v,y$ real columns of the same dimension and $s=v^{\mathsf T}G^{-1}v$. If $\epsilon$ is a fair sign, then for $c=1/4$

~~~math
  \mathbb E_\epsilon
     e^{-c(y+\epsilon v)^{\mathsf T}G^{-1}(y+\epsilon v)}
       \le e^{-\min(s,1)/4}
          e^{-c y^{\mathsf T}(G+vv^{\mathsf T})^{-1}y}.              \tag{4}
~~~

Indeed divide by the last Gaussian on the right. By the rank-one inverse formula the ratio equals

~~~math
      e^{-c(s+z^2)}\cosh(2c\sqrt{1+s}\,z),
             \qquad z=\frac{v^{\mathsf T}G^{-1}y}{\sqrt{1+s}}.
~~~

For $s\le1$, use $\cosh t\le e^{t^2/2}$ and $2c(1+s)\le1$ to get $e^{-cs}$. For $s\ge1$ write $z=u\sqrt{1+s}$. The ratio becomes

~~~math
       \frac{e^c}{2}\left(
        e^{-c(1+s)(u-1)^2}+e^{-c(1+s)(u+1)^2}\right).
~~~

This is decreasing in $s$ at each fixed $u$, so the bound at $s=1$ applies throughout.

Now suppose $X$ is a sum of fair binary digits times real columns whose outer products sum to $G_0$. For the discrete law $\lambda$ of $X$,

~~~math
            F_\lambda(y)\le \exp(-y^{\mathsf T}G^{-1}y/2)
                        \qquad(G\succeq G_0,\quad G>0).             \tag{5}
~~~

For any real linear functional $L$ the centered exponential moment is bounded by $\exp(LG_0L^{\mathsf T}/8)$ by the same hyperbolic cosine inequality. In the affinity insert opposite exponential weights at the two points and apply Cauchy–Schwarz. This gives $F_\lambda(y)\le\exp(-L(y)/2+LG L^{\mathsf T}/8)$, minimized at $L=2y^{\mathsf T}G^{-1}$. This argument needs no bound on the point probabilities of $X$.

## The prefix prediction costs

At any nontorsion algebraic unit $\alpha$ let $v_j$ denote the real column of power-basis coordinates of $\alpha^j$. Put

~~~math
       G_j=\sum_{0\le i\lt j} v_i v_i^{\mathsf T},\qquad
       s_j=\lim_{\lambda\downarrow0}
              v_j^{\mathsf T}(G_j+\lambda\,\mathrm{Id})^{-1}v_j.
~~~

Below the degree the value is infinite by linear independence. At and above the degree, $s_j$ is the minimum squared coefficient norm of a real combination of earlier powers giving $v_j$, with equality of coordinate columns. Thus $1+s_j$ is the minimum squared coefficient norm of a real monic polynomial of degree $j$ divisible by the minimal polynomial. Jensen and Parseval give

~~~math
                   s_j\ge e^{2H}-1 .
~~~

Here being a multiple follows from division with remainder in the real polynomial ring and equality of the coordinate columns. The real monic quotient has measure at least one. This is the [one-column prediction calculation](a-width-independent-collision-ratio-for-a-fixed-number-of-binary-words.md#conditional-distribution-of-a-common-endpoint).

Use (5) for the fair sum on the first $N$ powers, enlarging its matrix to $`G_{N+g}+\lambda\,\mathrm{Id}`$ and weakening the coefficient $1/2$ to $1/4$. For the random displacement at exponents $N+g+i$, $i\in I$, integrate the signs in **increasing** order of exponent. At a used site $j$, (4) pays the factor there and adds $v_jv_j^{\mathsf T}$ to the matrix. At an unused site add the same matrix for free, which increases the Gaussian. At the end the remaining displacement is zero. Letting $\lambda$ decrease to zero proves the first estimate in (3), even with exponent

~~~math
                  -\frac14\sum_{i\in I}\min(s_{N+g+i},1).            \tag{6}
~~~

We have shifted the left block so it starts at zero. For the right block read the positions backwards with unit $\alpha^{-1}$, using the reversed middle support. The log measure is the same by the product formula.

## Returning to one prime cycle

The two outer blocks need only be compared separately to the middle. Each such comparison fits in $w$ consecutive sites. If their length-$`w`$ binary partition is injective, each nonzero signed middle change is impossible on either outside block, giving the first case above.

Otherwise trim an ordinary binary collision and choose a monic irreducible integer factor $P$ reducing to zero at $x$. The extreme coefficients of the trimmed difference are signs, so the roots of $P$ are units. A cyclotomic factor would have conductor $l\ge m$, hence degree $\varphi(l)\ge l/(1+\log_2 l)>w$ for large $k$. The elementary totient estimate follows by ordering the distinct primes dividing $l$ and bounding the $i$-th factor in $l/\varphi(l)$ by $(i+1)/i$. Write $\alpha$ for a root of $P$. Jensen and Parseval on the difference give $H\le(\ln w)/2$. Every signed difference of length $w$ nonzero at $\alpha$ has nonzero integer norm of absolute value at most

~~~math
                         w^{\deg P}e^{(w-1)H}\lt p
~~~

eventually since $w\ln w=o(m)$. A difference vanishing at $x$ has norm divisible by $p$. This proves agreement of the labeled binary partitions.

For clarity, a comparison of a pair of outside endpoints with displacement $D_I$ is a signed difference using the outside sites and the disjoint middle sites. It therefore transfers exactly, as do the multiplicities of the endpoints. Translating the indices or reversing them only changes the common scale or replaces $\alpha$ and $x$ by their inverses. Thus the two native affinities used above really do give the corresponding finite-cycle affinities, for every signing. This proves (2) and (3).

If uniform growth holds, the [all-prime equivalence](a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md) gives a uniform positive lower bound on $H$ for nontorsion units. Equation (2) gives exponential decay. If it fails, the [reductions at the actual degree](matching-one-prescribed-change-across-two-empty-intervals.md#passing-to-the-fixed-lengths) have $h_N/N=o(1)$. Hence $h_{N+k+g}-h_N=o(k)$ by decreasing increments, and (1) proves the converse.

## A prescribed support without any averaging over masks

Let $I$ be fixed, $s=|I|$, and allow at most $r<s$ deletions from it. At the left block even the weak requirement $\mu(A+D)\ge\mu(A)/2$ has probability at most $\sqrt2 F_\mu(D)$ for fixed $D$, by summing over the successful values of $A$. Consequently the probability of success in the [matching test](matching-one-prescribed-change-across-two-empty-intervals.md#the-finite-test) at this support is at most

~~~math
        \boxed{\displaystyle
                \sqrt2\sum_{j=0}^r\binom sj e^{-\gamma(s-j)/4}.}      \tag{7}
~~~

For each deletion set integrate the remaining independent signs by (3), then take a union bound. In the injective length-$`w`$ case the probability is zero. The same bound holds using the right test alone.

In particular take **just $I=[0,k)$**, with a fair sign on every middle site. Uniform growth makes this probability at most $e^{-ck}$ for sufficiently small fixed $\rho>0$ and $r=\lfloor\rho k\rfloor$. Indeed the binary entropy $\mathcal H(\rho)$ tends to zero, while $\gamma$ stays bounded below. Failure forces probability tending to one by (2) of the matching test. A uniform upper bound of $0.999$ at this single support for any fixed positive $\rho<1/8$ would already prove exponential growth.

The unconditional estimate (6) can retain more than the log measure. Establishing an absolute decay exponent for the translated counts at these lengths is still open.
