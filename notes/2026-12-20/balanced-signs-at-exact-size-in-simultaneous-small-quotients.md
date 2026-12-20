# Balanced signs at exact size in simultaneous small quotients

In the [experiment with prescribed signs and optional moves](moving-each-prescribed-sign-by-at-most-one-at-one-exact-size.md#a-question-about-the-cyclic-group), a modular test can discard a sign word if no choice of moves passes the test. We show that any collection of additive tests with only $e^{o(k)}$ joint subset sums already admits a fraction $e^{-o(k)}$ of the inputs **with all signs stationary**. This holds at the requested even size $k$, including the spacing condition. It rules out proving an exponential saving from such tests alone.

## A statement for arbitrary labels

Let $k\to\infty$ be even, $k=o(n)$, and let the integer gap parameter $g\ge0$ satisfy $gk/n\le1-\delta$ for fixed $0<\delta<1$. Choose $K$ uniformly among the $k$-subsets of $[0,n)$ with successive differences greater than $g$, either on the line or including the wraparound gap. Draw independent fair signs $\sigma_i$ on $K$.

Fix labels $v_0,\ldots,v_{n-1}$ in any abelian group before sampling $K$. Suppose

~~~math
           \ln\#\left\{\sum_{i\in A}v_i:A\subseteq[0,n)\right\}=o(k).
~~~

Then

~~~math
     \boxed{\displaystyle
       \Pr_{K,\sigma}\left\{\sum_{i\in K}\sigma_i v_i=0,
                             \ \sum_{i\in K}\sigma_i=0\right\}
                    =e^{-o(k)}.}                                    \tag{1}
~~~

The second sum is over the integers. The conclusion concerns the joint experiment. It need not hold for every fixed $K$.

## Deleting positions by a forbidden distance

Fix $0<\eta<\delta/4$ and put $m=\lceil(1+\eta)k\rceil$. Let $L_j$ count the allowed $j$-sets for the original $g$. On any allowed $m$-set $S$, colour the vertices $A$ of its binary cube by

~~~math
                   \left(\sum_{i\in A}v_i,\ |A|\right).
~~~

There are at most $e^{o(k)}$ colours, counting the factor $m+1$ for size. Within each colour, the vertices having no vertex of that colour at Hamming distance $k$ form a family avoiding distance $k$. By the [Frankl–Rödl forbidden-distance theorem, stated as Theorem 2 by Keevash and Long](https://people.maths.ox.ac.uk/keevash/papers/franklrodl.pdf#page=2), each such family has size at most $(2-c_\eta)^m$ for some $c_\eta>0$. Indeed $k$ is even and $k/m\to1/(1+\eta)$ lies strictly between zero and one.

Consequently at least $2^{m-1}$ vertices admit a partner for all sufficiently large $k$, uniformly in $S$. Choose one partner $B$ for each such $A$. The difference of the two indicator vectors gives signs on $K=A\mathbin{\triangle}B$, with both sums in (1) zero. Deletion preserves either spacing convention.

For fixed $K,\sigma$, at most $\binom{n-k}{m-k}$ choices of $S$ contain $K$. On each such $S$ the signs fix both indicator vectors on $K$, and their common bits off $K$ have $2^{m-k}$ possibilities. Dividing the resulting lower count by $2^kL_k$ gives

~~~math
             \Pr\{\text{both sums vanish}\}
                 \ge \frac{L_m}{2L_k\binom{n-k}{m-k}} .             \tag{2}
~~~

On the line $L_j=\binom{n-g(j-1)}j$ by subtracting $g$ from each internal gap. On the circle $L_j=\frac n{n-gj}\binom{n-gj}j$ by marking one site and composing $n-gj$ into $j$ positive gaps. For $j=k,m$ we have $gj/n\le1-\delta/2$ eventually. Stirling's formula gives in either case

~~~math
          \ln L_j=j(1+\ln(n/j)+\ln(1-gj/n))+o(k).
~~~

Put $a=(m-k)/k$ and $t=gk/n$. Using $\binom{n-k}{m-k}\le(en/(m-k))^{m-k}$ in (2), the log probability divided by $k$ is at least

~~~math
  a\ln a-(1+a)\ln(1+a)
         +(1+a)\ln(1-(1+a)t)-\ln(1-t)+o(1).
~~~

The terms in $\ln(n/k)$ cancel exactly. The two gap terms together are $O_\delta(a)$ by the mean value theorem. Take the lower limit at fixed $\eta$, then let $\eta$ decrease to zero. This proves (1).

## Simultaneous tests at a prime reduction

Use the [long prime reductions](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#taking-the-final-primes) with $n=\lceil\log_2p\rceil$, $x$ the reduction of a unit $\beta$ of degree $d$, and $H=\ln M(\beta)\to0$. At the prescribed even size $k=2\lceil b/2\rceil$, where $b$ is the bit count of the binary sumset, we have

~~~math
                   k\sim nH/\ln2,\qquad d\ln(6n)=o(k).
~~~

Every signed identity at the prime using at most $k$ terms of exponents in $[0,n)$ lifts to the same identity in $R=\mathbb Z[\beta]$. Otherwise its nonzero integer norm would be divisible by $p$ and have absolute value at most $k^d e^{nH}<p$ eventually.

Thus one may test necessary congruences in finite quotients $R/I_a$. Use the tuple of images of $\beta^i$ as $v_i$. If

~~~math
                         \sum_a\ln|R/I_a|=o(k),
~~~

then (1) applies to all these tests simultaneously. More generally it suffices that the image of the joint reduction map have log size $o(k)$. With every move bit zero the stationary signs balance, the moved class is empty, and the sign reversal rule has no effect. Even choosing the rule after seeing $K$ leaves the lower bound unchanged.

For example integer moduli $m_a$ with $\sum_a\ln m_a=o(k/d)$ qualify since $R$ has additive rank $d$. For principal ideals generated by $F_a(\beta)\ne0$ with $F_a\in\mathbb Z[T]$, one may use

~~~math
       \ln|R/F_a(\beta)R|
         =\ln|\mathop{\mathrm{Norm}}(F_a(\beta))|
         \le d\ln\|F_a\|_1+(\deg F_a)H ,
~~~

by the determinant of multiplication and the bound at each conjugate. In particular every fixed finite list qualifies. The tests are fixed before the sample, although their number and moduli may vary with the input. The argument gives no lower bound for passing the original prime equation, whose group has log size of order $n$.
