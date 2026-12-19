# The list size beyond the injective digit block in one prime cycle

We give a version of the [test with revealed low digits](a-tauberian-test-after-revealing-the-low-digits-of-the-first-half.md) in which the statistic uses only prime-cycle sums. The number of guesses we can subtract is measured at the actual multiplier. If growth fails it is eventually at least as large as in the low-digit test.

## The statistic

For each sufficiently large $j$ take $n=2^j$. Choose a prime of bit length $4n^2$ and a multiplier of order at least $4n^2$ minimizing the entropy $S$ in nats of the ordinary fair binary sum of length $2n$. Resolve ties arbitrarily. Use the following quantities at this pair.

* Put $b=S/(2n)$ and let $m$ be the largest power of two at most $\sqrt{\ln2}/(16\sqrt b)$, or one if the bound is smaller.
* Take the **largest** $k\le n/2$ for which all $(4m)^k$ sums with digits $0,\ldots,4m-1$ on the first $k$ powers are distinct.
* Let $c(a),e(a)$ be counts of the binary sums on the first and second halves, using the actual powers in those halves. For each total $z$, put the $p$ products $c(a)e(z-a)$ in decreasing order. Let $L_j$ be the least positive integer for which the sum of the first $L_j$ entries in each row, added over all rows, reaches $2^{2n-1}$.

Thus $L_j$ guesses per total suffice to recover the first sum on at least half the words. Every quantity is given by [finite integer comparisons](#computing-the-digit-scale-by-integer-comparisons).

Define the excess log list size and a positive constant by

~~~math
            E_j=\ln\max\{1,L_j/m^k\},\qquad
            g=\tfrac32\ln2 .
~~~

**Theorem.** The following are equivalent.

1. Some absolute $\delta>0$ gives at least $\exp(\delta l)$ ordinary binary sums on the first $l$ powers at every sufficiently large prime of bit length $l$ and every multiplier of order at least $l$.
2. The series $\sum_j E_j/S$ converges, with $S$ evaluated at each width.
3. The series $\sum_j z^j E_j/S$ stays bounded as $z$ increases to one.

Moreover if growth fails then

~~~math
          \boxed{\displaystyle
             \limsup_{j\to\infty}\frac{j^4 E_j}{2^{j+1}(\ln j)^2}
                           \ \ge\ \frac{27}{4(\ln2)^2}.}             \tag{1}
~~~

For instance it suffices to prove, eventually at the selected pairs,

~~~math
                  L_j\le m^k \exp\big(O(2^j/j^4)\big).              \tag{2}
~~~

There is no claim that (2) follows from growth. The equivalence uses the full series.

## A lower bound at each individual multiplier

In this part let $p,x$ be arbitrary with $x\ne0$, $A,B$ the independent ordinary fair binary readings on the consecutive halves of length $n$, $Z=A+B$, and $b=\mathsf H(Z)/(2n)$. For **every** integer $q\ge2$ and $k\le n/2$ with injective $q$-ary prefix of length $k$,

~~~math
          \mathsf H(A\mid Z)\ge k\ln q-8k(q-1)^2 b .                \tag{3}
~~~

Indeed scale by $x^{-n}$ and split the right half into its first $k$ terms and the rest. Hide a sum $C$ of uniform $q$-ary digits at those first $k$ positions by adding it to the left reading and subtracting it from the rest of the right reading. Reveal both modified readings and the omitted first $k$ terms of the right reading. Given this observation the left reading and the hidden digits determine each other by injectivity. The [coloring calculation for (3)](a-tauberian-test-after-revealing-the-low-digits-of-the-first-half.md#hiding-a-uniform-digit-in-two-readings) with $u=1$ uses only independent addition and invertible shifts to bound information about the hidden digits by $8k(q-1)^2b$. No lifting is needed here.

In particular when $b\le(\ln2)/256$, the definitions in the statistic give $8(4m-1)^2 b\le(\ln2)/2$. With $q=4m$, (3) gives, writing $T=\mathsf H(A\mid Z)$,

~~~math
             T\ge k\ln m+gk,\qquad
             T-k\ln m\ge \frac{T}{1+(\ln m)/g}.                     \tag{4}
~~~

This estimates the cost **after** allowing $m^k$ guesses. In fact one may use any $m^k$ different hints at a total, since those hints can remove at most $k\ln m$ nats.

The injective length is at least the degree $d$ in the preceding low-digit test if growth fails and $j$ is large. Indeed $d<n/2$ eventually there. Since $S\ge\ln2$ we have $m=O(\sqrt n)$. A nonzero difference at width $d$ has nonzero value at the lifted unit, with absolute norm at most $(4md)^d(2n)^{d/2}<p$ by the measure bound in the [transfer proof](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence). Thus it cannot vanish at $x$.

## From entropy to the median list

At every multiplier the log list size differs from $T$ by $O(\sqrt n)$. Indeed put $J=-\ln\Pr(A\mid Z)$ evaluated at the actual pair. It equals the sum of the two individual informations minus that of $Z$. By the [binary variance bound](../2026-12-17/shannon-scale-exponential-tails-for-a-fair-binary-sum.md), each has variance at most twice its entropy. Their centered sum with signs has variance $O(n)$ by the triangle inequality in mean square. Thus for some $t=C\sqrt n$ the event $|J-T|\le t$ has probability at least $3/4$.

There are at most $e^{T+t}$ candidates at each total with $J\le T+t$, proving the upper estimate. A successful list must cover at least $1/4$ of all the mass with $J\ge T-t$, and such candidates have conditional probability at most $e^{-T+t}$. Thus $L_j\ge e^{T-t}/4$. We conclude that

~~~math
               E_j=(T-k\ln m)_++O(\sqrt n).                          \tag{5}
~~~

## Summation

Set $a_j=S_{2^j}/2^j$ using the minimum at each width. Thus $b=a_{j+1}$. The [dyadic bounds (4)](a-tauberian-test-after-revealing-the-low-digits-of-the-first-half.md#why-the-logarithmic-loss-still-permits-an-exact-test) give

~~~math
                 a_j-a_{j+1}\le T/(2n)
                                 \le 2(a_{j+1}-a_{j+2}).
~~~

The error in (5) divided by $S$ is absolutely summable since $a_j\gg (\ln j/j)^3$. When growth holds the sequence $a_j$ stays bounded below, proving convergence. If it fails, $a_j\to0$. By (4) and (5) the series dominates, up to a positive constant factor and a summable error,

~~~math
                  \sum_j\frac{a_j/a_{j+1}-1}{1+\ln(1/a_{j+1})}.
~~~

This diverges by [the telescoping argument (5)](a-tauberian-test-after-revealing-the-low-digits-of-the-first-half.md#why-the-logarithmic-loss-still-permits-an-exact-test). Nonnegative coefficients give the Abel equivalence. For (1) use $T\le(1+(\ln m)/g)(E_j+O(\sqrt n))$ in the [tail summation proving (7)](a-tauberian-test-after-revealing-the-low-digits-of-the-first-half.md#a-sufficient-bound-on-the-unrevealed-entropy-per-position). The additional term is exponentially small in $j$ after normalization. This proves (1).

## Computing the digit scale by integer comparisons

The test for $m$ is $256m^2 b\le\ln2$, with one as the fallback. Now $2^{2n}S$ is an integer linear combination of logarithms of integers, obtained from the row totals. After clearing denominators the comparison is between two logarithms of integers. The same computation compares the entropies in selecting a multiplier. The missing inequality in (2) asks only about these finite counts over an unbounded sequence of widths.
