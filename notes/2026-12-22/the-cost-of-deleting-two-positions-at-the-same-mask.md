# The cost of deleting two positions at the same mask

Let $p$ be an $n$-bit prime and $x$ have order at least $n$. On $F=[0,n)\cap\mathbb Z$ use the weights $x^i$. Let $`Y_A`$ be the number of ordinary binary sums on $A\subseteq F$, and write $H(A)$ for the Shannon entropy in nats of a fair binary sum on that mask. Put $`B=\lceil\log_2 Y_F\rceil`$.

The [flat part of the size response](two-radii-and-the-zeros-of-the-polynomial-of-ordinary-subset-counts.md#the-real-argument-and-the-two-changes-of-curvature) forces a large interaction between pairs of positions. We give a finite test involving only rational mixed differences of four ordinary subset counts, and a version in which the interaction is conditional mutual information. The two tests use different laws on the same masks.

## A test with rational arithmetic

For $3/5\le t\le 4/5$ put $z=tB/n$. Draw a mask with probability proportional to $`z^{|A|}Y_A`$. For $i,j\in A$ distinct set

~~~math
 K_{ij}(A)=\left(
          \frac{Y_{A-i}Y_{A-j}}{Y_A Y_{A-i-j}}-1\right)_+ .
~~~

Here $A-i$ deletes $i$ and $`v_+=\max(v,0)`$. At a position $i$ use the conditional row sum

~~~math
                  d_i=\mathbb E\left[\sum_{j\in A-i}K_{ij}(A)
                                           \ \middle|\ i\in A\right].
~~~

Take the equally spaced grid of $n^2+1$ points including both endpoints of the interval for $t$. A sufficient condition for uniform exponential growth of ordinary sums is the following inequality.

There are constants $`C<\infty`$ and $\eta>0$ such that at infinitely many bit lengths, at **every** eligible input, at least an $\eta$ fraction of the grid points have at least $\eta n$ sites with $`d_i\le C`$.

This bound is open. Under failure of growth take the [selected inputs at every sufficiently large bit length](two-radii-and-the-zeros-of-the-polynomial-of-ordinary-subset-counts.md#one-sufficient-strict-inequality). Then for **each** fixed $C$ the mean fraction of sites with $`d_i\le C`$, averaged over the grid, tends to zero. We can even reveal membership flags of arbitrary positions one at a time, choosing the next position using all answers so far. With each new answer recompute $`d_i`$ at each unrevealed site, conditioning on the transcript as well as $i\in A$ and summing only over unrevealed neighbors. The following stronger bound holds on those inputs,

~~~math
    \sup_{\rm strategies}
      \mathbb E\max_{\rm steps}
        \frac1n\#\{i\text{ unrevealed}: d_i\le C\}
                                             \longrightarrow0.      \tag{1}
~~~

The expectation includes a uniform choice of grid point visible to the strategy. The maximum includes step zero and may depend on the entire transcript.

The same conclusion holds when $`Y_A`$ is replaced **in both the mask law and the mixed difference** by $\exp H(A)$. Here the ratio inside the positive part is

~~~math
   \frac{\exp H(A-i)\exp H(A-j)}{\exp H(A)\exp H(A-i-j)}
             =\exp I_{ij}(A),\qquad
        I_{ij}(A)=\mathsf I(X_i;X_j\mid S_A) ,
~~~

where $`X_i`$ are independent fair bits and $`S_A=\sum_{l\in A}X_l x^l`$. Indeed the two bits are independent before observing $`S_A`$ and conditioning on either bit just translates the sum on the remaining sites. Since $`0\le I_{ij}(A)\le\ln2`$, (1) holds also for $`d_i`$ defined using $`I_{ij}(A)`$ itself. The ratio minus one lies between $`I_{ij}`$ and $`2I_{ij}`$.

## A finite variance inequality for arbitrary mask weights

Use any strictly positive weights $W(A)$ and probabilities proportional to $`z^{|A|} W(A)`$, where $z>0$. Assume that for $i\notin A$ the insertion rate

~~~math
                      r_i(A)=z W(A+i)/W(A)
~~~

lies in $[l,u]$ with $`0<l\le u`$. Denote the size by $`N=|A|`$, write $`p_i=\Pr(i\in A)`$, and define $`K_{ij},d_i`$ as above with $W$ in place of $Y$. We claim

~~~math
             \boxed{\displaystyle
           \sum_i\frac{p_i}{1+u+d_i}\le\mathrm{Var}(N).}             \tag{2}
~~~

The same bound holds on the unrevealed positions of any transcript, using the conditional probabilities, row sums and variance. Indeed fix the revealed flags and use $W$ on the completions of the mask. The revealed part of $N$ is then constant. Queries may use independent auxiliary randomness by conditioning on the random seed.

For a deterministic list of real numbers $`a_i`$ let

~~~math
      R_a(A)=\sum_{i\in A} a_i-\sum_{i\notin A} a_i r_i(A).
~~~

For every function $f$ the change of variables between inserting and deleting a position gives

~~~math
 \mathbb E R_a(A) f(A)
       =\mathbb E\sum_{i\in A} a_i(f(A)-f(A-i)).
~~~

Thus $`\mathbb E R_a=0`$ and $`\mathrm{Cov}(R_a,N)=\sum_i p_i a_i`$. Taking $`f=R_a`$ gives a second exact identity,

~~~math
 \begin{aligned}
   \mathrm{Var}(R_a)
     &=\mathbb E\sum_{i\in A}a_i^2(1+r_i(A-i))
     \\ &\quad+\mathbb E\sum_{i,j\in A,\ i\ne j} a_i a_j
                 \left(\frac{W(A-i)W(A-j)}{W(A)W(A-i-j)}-1\right).
 \end{aligned}                                                       \tag{3}
~~~

In fact the off-diagonal term before changing variables has $i\in A$, $j\notin A$ and factor $`r_j(A-i)-r_j(A)`$. Divide by $`r_j(A)`$ upon passing from $A$ to $A+j$. This gives the displayed term with the new mask. The sum is over ordered pairs.

Take $`a_i\ge0`$. Discard negative off-diagonal contributions and apply $`2a_i a_j\le a_i^2+a_j^2`$. Symmetry yields

~~~math
     \mathrm{Var}(R_a)\le\sum_i p_i a_i^2(1+u+d_i).
~~~

Taking $`a_i=1/(1+u+d_i)`$ bounds the variance by the covariance with $N$. Cauchy–Schwarz proves (2).

Stop when there are at least $\eta n$ unrevealed sites with $`d_i\le C`$, or at exhaustion. Every remaining inclusion probability is at least $l/(1+l)$, even after conditioning on all the other flags. On success (2) bounds the conditional variance from below by $\eta n l/((1+l)(1+u+C))$. Taking expectations and using the law of total variance gives

~~~math
 \Pr\left(\max_{\rm steps}\#\{i\text{ unrevealed}:d_i\le C\}\ge\eta n\right)
    \le \frac{(1+l)(1+u+C)}{\eta n l}\,\mathrm{Var}(N).                \tag{4}
~~~

## Application to the generating function

Use the [long lifts at every bit length](sparse-sums-exclude-binary-matroids-on-every-positive-fraction-of-the-powers.md#proof-of-the-equivalence) under failure. They have $B\to\infty$ and $B=o(n)$. For $`W(A)=Y_A`$ the [real asymptotic (3)](two-radii-and-the-zeros-of-the-polynomial-of-ordinary-subset-counts.md#the-real-argument-and-the-two-changes-of-curvature) gives

~~~math
    f_n(v)=\frac1B\ln\sum_A(e^v B/n)^{|A|}W(A)
                    \longrightarrow 1+\ln 2+v,\qquad -\ln 2\lt v<0 .
~~~

Rounding $B$ up is harmless by monotonicity and continuity of the limit. The same conclusion holds for $W(A)=\exp H(A)$ by the upper bound $`H(A)\le\ln Y_A`$ and the lower bound from the single layer of size $B$. Indeed $\ln(\binom nB (B/n)^B)=B+o(B)$ by Stirling's formula, and $H(A)/B\to\ln2$ in probability on that layer by the [random subset law (1)](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#statement). The lifts preserve the equality partition of the binary cube, so they also preserve every mask entropy.

Under either law with $t=e^v$,

~~~math
            f_n'(v)=\mathbb E N/B,\qquad
            f_n''(v)=\mathrm{Var}(N)/B .
~~~

Convexity and secant bounds give $`f_n'(v)\to1`$ throughout the open interval. Subtracting the derivatives at the two grid endpoints gives

~~~math
      \int_{3/5}^{4/5}\frac{\mathrm{Var}(N)}B\frac{dt}t=o(1).
~~~

The derivative of the variance with respect to $v$ is the third centered moment of $N$, bounded in magnitude by $`n\,\mathrm{Var}(N)`$. Thus the ratio of the variance anywhere on one grid cell to either endpoint value is at most $\exp(O(1/n))$. Summing over the cells gives the same $o(1)$ bound on the grid average of $\mathrm{Var}(N)/B$.

Both laws have $l=z$ and $u=2z$ since adjoining one position increases an ordinary count by a factor between one and two and increases entropy by between zero and $\ln 2$. Thus $n l\ge 3B/5$ and $u\le8/5$. Averaging (4) gives a vanishing probability for every fixed $\eta>0$, uniformly over strategies. The maximum fraction is bounded by one, which proves (1).

## What is available without the positive entropy weight

Take any list of weights on any finite abelian group with fair independent bits. For the law $W(A)=\exp(-\beta H(A))$ with fixed $\beta>0$, (3) with $`a_i=1`$ and nonnegativity of the variance give

~~~math
 \mathbb E\sum_{i,j\in A,\ i\ne j}(1-\exp(-\beta I_{ij}(A)))
           \le(1+z)\mathbb E N .
~~~

The insertions here have rate at most $z$. By concavity on $[0,\ln2]$ this proves

~~~math
   \boxed{\displaystyle
    \mathbb E\sum_{i,j\in A,\ i\ne j} I_{ij}(A)
            \le\frac{(1+z)\ln2}{1-2^{-\beta}}\mathbb E N .}          \tag{5}
~~~

The bound holds on every transcript, summing over remaining sites only and counting only those sites in $N$. It bounds the mean of the information row sums weighted by inclusion probabilities. In the positive law, a bound of this order on a positive fraction of the grid would suffice. Indeed the inclusion probabilities are between $z/(1+z)$ and $2z/(1+2z)$, so a bounded weighted mean gives a bounded row sum on a fixed fraction of sites. The change of sign in (3) prevents deducing this bound from nonnegativity of the variance.

For the unweighted law $W(A)=1$ there is also a direct bound on the same grid. Put $q=z/(1+z)$ and let $`h(q)=\mathbb E_q H(A)`$ under independent $q$-retention. Differentiating the multilinear extension once in each of two distinct coordinates and then restricting to the diagonal gives

~~~math
            \mathbb E_q\sum_{i,j\in A,\ i\ne j} I_{ij}(A)
                                 =-q^2 h''(q).
~~~

In fact the negative mixed difference on the mask with both sites inserted is exactly $`I_{ij}`$. Also $0\le h'(q)\le n\ln2$ by the one-site entropy bound. Denoting the left side by $D(t)$ and using $`q^2\,dt/dq=t^2 B/n`$ gives

~~~math
       \int_{3/5}^{4/5} D(t)\frac{dt}{t^2}
          =\frac Bn\big(h'(q(3/5))-h'(q(4/5))\big)\le B\ln2 .
~~~

On the selected inputs the right side is $o(B)$. Indeed $h(sB/n)/B\to s\ln2$ for $`0<s<1`$ by concentration of the binomial size and the uniform random subset law above, with $H(A)\le B\ln2$. Concavity and secants then give $h'(q(t))/n\to\ln2$ at both endpoints since $nq(t)/B\to t$. In either case the grid average has the same order as the integral. The derivative of $D$ with respect to $\ln t$ is the covariance of its nonnegative summand function with $N$, bounded in absolute value by $n D$. This gives the same cell comparison as before.

Thus the unweighted masks have a vanishing mean information per retained position on the selected inputs, while (1) forces the positive entropy weight to give diverging mean information per retained position at all but a vanishing fraction of grid points. Passing an upper bound to that positive weight remains open.
