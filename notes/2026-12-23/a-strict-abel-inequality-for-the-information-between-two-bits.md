# A strict Abel inequality for the information between two bits

## Three equivalent strict inequalities

Let $p$ be prime, $`N=\lceil\log_2 p\rceil`$, and $x$ have multiplicative order at least $N$ in $`\mathbb F_p`$. Write $P=\ln p$. For independent fair bits $`\epsilon_i`$ let

~~~math
     Z_n=\sum_{i=0}^{n-1}\epsilon_i x^i,\qquad A_n=\mathrm{supp}\,Z_n,
      \qquad L_n=\mathrm H(Z_n),\qquad L_0=0 .
~~~

Use Shannon entropy in nats. The information about one endpoint supplied by disclosing the other endpoint, after observing the total, is

~~~math
        c_j=I(\epsilon_0;\epsilon_j\mid Z_{j+1})\qquad (j\ge1).
~~~

Define a generating function

~~~math
                 G(z)=\frac1P\sum_{j\ge1} j c_j z^j .
~~~

**Theorem.** Uniform exponential growth, meaning $`\ln|A_N|\ge cN`$ for some absolute $c>0$ at every sufficiently large eligible input, is equivalent to each of the following assertions separately. In each assertion the constants $C>1$ and $\delta>0$ must work for every sufficiently large prime and every eligible multiplier.

1. For every integer $n\ge CN$,

~~~math
         \boxed{L_{2n}-L_n\le(1/2-\delta)P.}                          \tag{1}
~~~

2. For every $`0<t\le1/(CN)`$,

~~~math
         \boxed{G(e^{-t})-G(e^{-2t})\le1/4-\delta.}                  \tag{2}
~~~

3. For every integer $n\ge CN$,

~~~math
         \boxed{|A_{2n-N}|\le p^{1/2-\delta}|A_n+A_n|.}             \tag{3}
~~~

The constants $1/2,1/4,1/2$ with $\delta=0$ are unconditional. In (1) the gain is the information about $`Z_n`$ contained in $`Z_n+x^n Z_n'`$ for an independent copy $`Z_n'`$. Test (3) uses just ordinary sumsets. In all three tests it even suffices to impose the respective inequalities only up to $n\le N^2$ or down to $t\ge N^{-2}$.

The strict bounds remain open. The point of the converse is that failure would force all three elementary upper bounds to be sharp together, arbitrarily far beyond $N$ on the same prime cycles. For (2) this requires concentration of a probability distribution at one scale.

## The information identity and the elementary bounds

Put $`h_j=L_j-L_{j-1}`$. Conditioning on the first bit gives $`h_j=I(\epsilon_0;Z_j)`$. By independence of $`\epsilon_j`$ and the first bit, the chain rule gives

~~~math
              c_j=h_j-h_{j+1}=2L_j-L_{j-1}-L_{j+1}\ge0.              \tag{4}
~~~

Indeed the information in $`(Z_{j+1},\epsilon_j)`$ about $`\epsilon_0`$ equals the information in $`Z_j`$. The sequence $`h_j`$ decreases to zero since $`L_j\le P`$. At each fixed input $`L_j\to P`$. To see this, every nonzero Fourier coefficient of the law of $`Z_j`$ is bounded in modulus by $\cos(\pi/p)^j$, by multiplying the one-bit factors. Fourier inversion gives convergence to the uniform law. Consequently

~~~math
           L_n=\sum_{j\ge1}\min(n,j)c_j,\qquad
           \sum_{j\ge1}j c_j=P .                                     \tag{5}
~~~

In particular the defining series of $G$ converges absolutely up to the boundary. Give $J$ the probability distribution $`\Pr(J=j)=j c_j/P`$. Then

~~~math
 \begin{aligned}
    \frac{L_n}{P}&=\mathbb E\min(1,n/J),
    \\ \frac{L_{2n}-L_n}{P}
       &=\mathbb E\big[\min(1,2n/J)-\min(1,n/J)\big],
     \\ G(e^{-t})-G(e^{-2t})
       &=\tfrac14-\mathbb E(e^{-tJ}-1/2)^2 .
 \end{aligned}                                                         \tag{6}
~~~

The second integrand is at most $1/2$, with equality only at $J=2n$. The last equality is the exact squared error in (2).

For (3) use the elementary overlap estimate

~~~math
              |A_N|\,|A_{2n-N}|\le |A_n+A_n|^2\qquad(n\ge N).         \tag{7}
~~~

Put $W=x^{n-N}$ and choose one pair $`a,b\in A_n`$ for every total in $`A_{2n-N}`$ with $a+Wb$ equal to that total. Such pairs exist by assigning every position in the overlap to just one block. For every $`y\in A_N`$ return $(a+Wy,b-y)$. Its total recovers the chosen pair, then $y$. The two coordinates lie in $`A_n+A_n`$ and $`A_n-A_n`$ respectively, which have equal size by central symmetry. This proves (7). Together with $`|A_{2n-N}|\le p`$ it proves (3) with $\delta=0$.

## How positive growth would improve the bounds

Here is an elementary way to pass from cardinality to Shannon entropy. Choose the lexicographically first binary representative of each member of $`A_N`$. If on a set of $r$ coordinates this family realizes every pattern, all the sums on those coordinates are distinct. Otherwise a representative using the lexicographically larger of two colliding patterns could be improved on those coordinates alone. Conditioning on all other bits therefore gives $`L_N\ge r\ln2`$.

For the largest such $r$, the family has at most $`\sum_{j=0}^r\binom Nj`$ elements. Indeed split by the last coordinate and count the union and intersection of the two projected families. Their largest fully realized sizes are at most $r$ and $r-1$ respectively, so induction gives the bound by Pascal's identity, with an empty intersection if $r=0$. The bound is $\exp(o(N))$ when $r=o(N)$ by $\binom Nj\le(eN/j)^j$. Thus uniform growth implies $`L_N\ge c_0 P`$ for some absolute $`c_0>0`$.

By (6), with $`K=2/c_0`$, we have $`\Pr(J\le KN)\ge c_0/2`$. Choose $C>4K$. On this event the second integrand vanishes for $n\ge CN$, and $e^{-tJ}\ge e^{-1/4}$ for $t\le1/(CN)$. Both bounds are strict by fixed margins. For (3) use (7), which gives the factor $`p^{1/2}/\sqrt{|A_N|}`$.

There is a direct quantitative version for a single finite input. Write $\Delta=1/4-G(e^{-t})+G(e^{-2t})$. Then

~~~math
          \frac{L_N}P\le
             \frac{2t N}{\ln 2}+\frac{\Delta}{(2^{-1/2}-1/2)^2}.
~~~

Indeed on $tJ\le(\ln2)/2$ the squared error in (6) is at least $(2^{-1/2}-1/2)^2$. On the complementary event $N/J\le2tN/\ln2$. Thus if the right side is $a\le1$, then $`\ln|A_N|\le Na\ln(e/a)`$ by the preceding counting proof, since $`r\le L_N/\ln2\le Na`$ and weighting the binomial sum by $(r/N)^j$ bounds it by $(eN/r)^r$.

## The converse and the location of the mass

We give a direct estimate for the ordinary consecutive word. It applies to **every** reduction of a given small-measure unit in the range below. The [periodic transition theorem](abel-means-and-one-step-gains-of-periodic-subset-sums.md#a-transition-at-the-size-of-the-prime-cycle) also gives the converse by taking $l=h=m$.

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ with minimal polynomial $F$ and log Mahler measure $`0<H<1/10`$. Let $x$ be a root of $F$ modulo $p$, and put

~~~math
          U=P/H,\qquad \theta=H+\frac{d\ln(12U)}P .
~~~

We claim, for sufficiently small $\theta$, that uniformly for all integers $j\ge1$,

~~~math
       \left|\frac{L_j}{P}-\min(j/U,1)\right|\ll\theta,
       \qquad
       \mathbb E\min(1,|J/U-1|)\ll\theta.                             \tag{8}
~~~

Here $J$ is from the original prime cycle.

First use the same fair word at $\alpha$. Its entropy increases by at least $(1-e^{-2H})/2$ per bit. To see this, use independent fair signs instead, an invertible affine change of the reading. Given the reading let $b$ be the conditional mean of the first sign. The information gained about this sign is at least $\mathbb E b^2/2$ by the binary entropy formula, since the second derivative of the entropy deficit as a function of $b$ is $1/(1-b^2)$. This information equals the entropy increment as in (4).

In the real coefficient space on $j$ positions let $V$ be the subspace of polynomials divisible by $F$, and let $Q$ denote orthogonal projection onto $V$. Every inner product of the sign vector with an element of $V^\perp$ is determined by the reading. Since the signs have identity covariance, least squares gives $`\mathbb E b^2\ge 1-\|Qe_0\|^2`$, where $`e_0`$ is the first coordinate vector. In fact the projection of the first sign onto these linear observations is the inner product with $`(I-Q)e_0`$. Each polynomial $f\in V$ obeys

~~~math
                \|f\|_2\ge M(f)\ge e^H|f(0)|
~~~

by Jensen, Parseval, multiplicativity of Mahler measure and $`|F(0)|=1`$. Taking the supremum of $`|f(0)|`$ on the unit sphere of $V$ gives $`\|Qe_0\|\le e^{-H}`$, also true for $V=0$. This proves the increment bound.

For $`jH+d\ln(2j)<P`$ the full binary partition is preserved at $x$. A nonzero difference evaluated at $\alpha$ has log absolute norm at most $jH+d\ln(2j)$, and reduction to zero would make that norm divisible by $p$. In particular the lower estimate $`L_j\ge jH(1-H)`$ holds through $j=\lfloor(1-2\theta)U\rfloor$. Thereafter use monotonicity. For the upper estimate use $`L_j\le P`$ and, up to $U$, the estimate

~~~math
                      \ln |A_j+A_j|\le jH+d\ln(12j).
~~~

Indeed before reduction the ternary readings have absolute value at most $`2j\max(1,|\sigma\alpha|)^j`$ at each embedding $\sigma$. Partition the embedding box into cells of side $1/2$, using both real coordinates for one embedding of each complex pair. Two distinct algebraic integers in one cell would have difference of absolute norm less than one. Counting cells gives the stated estimate. This proves the first assertion of (8).

Take $n=\lfloor U/2\rfloor$. The second expectation in (6) is at least $1/2-O(\theta)$. For $y=J/(2n)$ the deficit of its integrand from $1/2$ is at least $`\frac14\min(1,|y-1|)`$, by checking $y\le1/2$, $`1/2<y\le1`$ and $y>1$. Replacing $2n$ by $U$ costs $O(1/U)$ in this truncated distance, proving the second assertion of (8). In particular

~~~math
          \sup_{u>0}|G(e^{-u/U})-e^{-u}|\ll\theta .                  \tag{9}
~~~

On $`|J/U-1|\le1/2`$ use $`\sup_{u>0}u e^{-u/2}<\infty`$, and bound the difference by one elsewhere. This gives the Abel estimate and the quantitative concentration statement from the same two lengths.

## Realizing the test lengths

If uniform growth fails, there are nontorsion algebraic units with $H\to0$ by the [unit criterion](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units). This is the only lifting input needed for this proof. For each unit choose a prime admitting a root, as large as needed to make $d\ln(12U)/P\le H$ and $U/N^2\le H$. Arbitrarily large such primes exist. Given any finite list of primes, evaluate $F$ at sufficiently large multiples of their product. The value has absolute value greater than one and is congruent to $\pm1$ at each listed prime. Any prime divisor is new. The root has order at least $N$ since a nonzero $\alpha^i-1$ with $`1\le i<N`$ has log absolute norm at most $`NH+d\ln2<P`$.

Along these choices $U/N\to\infty$, $U/N^2\to0$. Thus $n=\lfloor U/2\rfloor$ and $t=(\ln 2)/U$ lie in the stated finite ranges for every fixed $C$ eventually. By (8) the gain in (1) divided by $P$ is $1/2-O(H)$. By (9) the left side of (2) is $1/4-O(H)$. Finally $N/U=O(H)$, so $`\ln|A_{2n-N}|\ge L_{2n-N}\ge(1-O(H))P`$, whereas the ternary bound gives $`\ln|A_n+A_n|\le(1/2+O(H))P`$. This proves the converse for (3) as well.

In particular a proof of (2) requires an absolute lower bound on the mean square in (6) for sufficiently small $tN$. Positivity or convergence of the Abel series alone gives no such margin.
