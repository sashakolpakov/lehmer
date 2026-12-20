# The additive energy of the rarest successful layer

Take an odd prime $p$, put $n=\lceil\log_2p\rceil$ and take any $x$ of order at least $n$ modulo $p$. For each even $j$ from $2$ to $n$, let $\mathcal G_j$ consist of the indicator vectors of the $j$-sets $A\subseteq[0,n)\cap\mathbb Z$ for which some signs satisfy

~~~math
        \sum_{i\in A}\sigma_i=0,\qquad
        \sum_{i\in A}\sigma_i x^i=0\bmod p,\qquad \sigma_i\in\{-1,1\}.
~~~

Write $g_j=|\mathcal G_j|$. Let $l$ be the first even $j$ minimizing $(1+g_j)/(1+\binom nj)$ and put $\mathcal G=\mathcal G_l$. Form the ordinary additive energy

~~~math
      E=\#\{(a,b,c,d)\in\mathcal G^4:a+b=c+d\text{ in }\mathbb Z^n\}.
~~~

The additions in this count are coordinatewise. The only use of the prime cycle is in deciding membership in the family. There is no requirement of disjointness.

## An integer inequality

Uniform exponential growth of the ordinary binary sums is equivalent to the following assertion. There is a constant $\rho>0$ such that for all sufficiently large primes and all the indicated multipliers with $l<\rho n$,

~~~math
                        \boxed{2^l E\le 7^l g_l^2.}
~~~

In fact, if growth fails, there is a sequence with $l\to\infty$, $l=o(n)$ and

~~~math
  \boxed{\displaystyle
       \left(\frac{E}{g_l^2}\right)^{1/l}
              \longrightarrow (e\ln2)^2=3.550094\ldots .}            \tag{1}
~~~

This exceeds $7/2$, as is already seen from $e>2.718$ and $\ln2>0.693$ by the positive series for the exponential and twice the inverse hyperbolic tangent at $1/3$. Conversely uniform growth gives $l\gg n$ by the [rarest-size criterion](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#a-test-using-only-existence-of-signings), so some $\rho$ works. Only the implication **from** the integer inequality uses the new estimate.

For comparison, the elementary bound is $E\le\binom{2l}l g_l^2$. Given $a+b$, both summands are fixed on coordinates of value two and we must divide the coordinates of value one equally. The exponential base in this upper bound is four. The inequality with base $7/2$ remains open.

## The whole moment range for pair sums

Take the sequence of long reductions in the [split theorem](the-exact-cost-of-many-pairs-with-the-same-union.md#the-threshold-and-the-rate) forced by failure of uniform growth. Use $K=2l$, $H$ the log measure of the lifting unit, and $M=nH\sim K$. Write $R(z)$ for the number of ordered representations of $z$ as a sum of two vectors of $\mathcal G$. We prove for every fixed real $s\ge1$,

~~~math
 \boxed{\displaystyle
  \lim\frac1K\ln\frac{\sum_z R(z)^s}{g_l^2}
   =
   \begin{cases}
        2(s-1)\ln2-\ln s, &1\le s\le1/\ln2,
        \\ (s-2)\ln2+1+\ln\ln2, &s\ge1/\ln2 .
   \end{cases}}                                                      \tag{2}
~~~

In particular $s=2$ gives (1). The second branch is linear because the optimizing split count reaches its maximum exponential rate.

For the lower bound keep only sums with no coordinate equal to two. Then $R(z)=D(V)$ in the split theorem, with $V$ the support of $z$. By its construction (2), every $0\le u\le\ln2$ contributes a lower exponent $(s-1)u-J(u)$, where $J(u)=0$ up to $2\ln2-1$ and $J(u)=v-1-\ln v$ thereafter for $v=2\ln2-u$. Take $v=1/s$ up to $s=1/\ln2$, then $v=\ln2$. This gives the two branches.

## A moment bound uniform in the target

For a set $V$ let $T_y(V)$ count signings of its powers at the lifting unit with a prescribed sum and prescribed integer balance, together denoted by $y$. For $k/M\to1$ and $2<r<3$,

~~~math
       \ln\sum_{|V|=k} T_y(V)^r
          \le k\ln(2/H)+k\big((r-2)\ln2-\ln(r/2)\big)+o(K),         \tag{3}
~~~

uniformly over all targets, with $\ln0=-\infty$.

Here are the details of why [the real moment upper bound (5)–(10)](the-real-moments-between-one-and-three-signings.md#entropy-of-the-ordered-signings) applies. If the left side is below $k\ln(2/H)$ there is nothing to show since the extra coefficient is nonnegative for $r\ge2$. Otherwise the entropy in (5) there, after adding $\ln(k!)$ to the log moment sum, is at least $k\ln n-O(K)$ by Stirling since $k\sim nH$. This supplies the short block with the same uniform constants. The word is still ordered uniformly. Every copy has the same known total, so the block sum is still determined by the prefix and suffix in every projection in (6). The probe argument (7) uses only the conditional letter law and the entropy deficit of the block. All remaining one-letter estimates are unchanged. Thus (9) and (10) there give exactly (3) by Stirling at $k/M\to1$. This argument works for any sequence of targets, hence also for a sequence of maximizing targets.

## Counting coordinates equal to two

Write $J$ for the set of doubled coordinates, $j=|J|$, and $V$ for the set of single coordinates, $|V|=k=K-2j$. Let $D_J(V)=R(2\mathbf1_J+\mathbf1_V)$ when $V$ avoids $J$, and use zero otherwise.

When $j/K$ is bounded below by a positive constant, the total at that $j$ is at most

~~~math
                 \binom nj\binom n{K-2j}2^{sK}.
~~~

Its log is at most $(K-j)\ln(n/K)+O_s(K)$ by the elementary binomial bound, including $k=0$. This is smaller than $\ln g_l^2=K\ln(2/H)+o(K)$ by $\omega(K)$ because $K/n\to0$.

Suppose now $j=o(K)$. For each ordered pair with this sum take a successful signing on each half. Both lift to the unit. Fix the two signings on $J$ in at most $4^j$ ways. They prescribe the two remaining targets $y_1,y_2$ on the disjoint parts of $V$. Add and subtract the resulting two signed vectors, extended by zero to the other part. These are full signings of $V$ with targets $y_1+y_2$ and $y_1-y_2$. The two signings recover the ordered parts by agreement and disagreement. In particular

~~~math
             D_J(V)\le\sum_{\text{sign choices on }J}
                           T_{y_1+y_2}(V)T_{y_1-y_2}(V).
~~~

For $s>1$ put $a=\min(s,1/\ln2)$. Use $D_J(V)\le2^k$ to remove the power $s-a$, convexity on the last sum at order $a$, and Cauchy–Schwarz on the two target counts. For every fixed $J$ we obtain

~~~math
        \sum_V D_J(V)^s
             \le 2^{k(s-a)}4^{ja}\max_y\sum_{|V|=k}T_y(V)^{2a}.
~~~

As $2<2a<3$, (3) bounds the logarithm after summing over $J$ by

~~~math
      \ln\binom nj+k\ln(2/H)
               +K\big((s+a-2)\ln2-\ln a\big)+O_s(j)+o(K).
~~~

The first two terms together are at most $K\ln(2/H)+o(K)$, since

~~~math
           \binom nj (H/2)^{2j}\le(1+H^2/4)^n=e^{o(K)} .
~~~

This gives the upper bound in (2). To see uniformity over the overlaps, take a maximizing $j$ and pass to a subsequence with $j/K$ convergent, using the appropriate argument above. The factor $l+1$ costs $o(K)$ in the log. At $s=1$ the sum is exactly $g_l^2$.

Thus allowing repeated positions changes none of the leading rates of these moments. The remaining integer inequality compares two counts in a single family, without a choice of moment order, overlap size or prefix.

## From the moment sum back to its coefficients

There is a direct Tauberian consequence. Define the polynomial

~~~math
        P(w)=\sum_{a\in\mathcal G}\prod_{i=0}^{n-1} w_i^{a_i}.
~~~

The coefficients of $P^2$ are $R(z)$, and the integral of $|P|^4$ on the product of unit circles with probability Haar measure is $E$ by orthogonality. Choose an energy quadruple uniformly and let $z$ be the common sum. Its probability is $R(z)^2/E$. For every fixed $\eta>0$, on the same sequence,

~~~math
 \boxed{\displaystyle
      \Pr\left\{R(z)\le 2^K e^{-\eta K}\right\}
         \le \exp\big(-(2-1/\ln2)\eta K+o(K)\big).}                 \tag{4}
~~~

Indeed write $a=1/\ln2$. On the indicated coefficients replace $R^2$ by its upper bound $R^a(2^K e^{-\eta K})^{2-a}$. Sum and apply the linear branch of (2) at its two endpoints $a,2$. The terms involving $\ln2$ cancel. Thus the energy comes almost entirely from coefficients close to their maximum on the exponential scale, while a uniformly chosen ordered pair reaches this range with exponentially small probability for $0<\eta<\ln2-1-\ln\ln2$. For the latter claim use Markov with mean $E/g_l^2$ and (1).

In particular the integer test may restrict the energy to quadruples with $R(z)>2^K e^{-\eta K}$ for **any one** fixed $\eta>0$, keeping the same base $7/2$. For example at $\eta=1/100$ the omitted terms are exponentially negligible relative to $E$ along the sequence in (1). The test still requires a uniform bound on the retained terms.
