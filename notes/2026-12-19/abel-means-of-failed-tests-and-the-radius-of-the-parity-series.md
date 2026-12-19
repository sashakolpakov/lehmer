# Abel means of failed tests and the radius of the parity series

There are two explicit series, both read from the same prime cycle at each width. A joint sufficient condition for exponential growth allows the first series to have substantially larger Abel means if the second series has any finite radius of convergence. We give a quantitative inequality between the coefficients of the second series and a tail integral of the first.

## The two series

Use the [original run test](an-abel-test-counting-runs-of-missing-short-fibers.md#the-coefficient) with its original prefix lengths. At $n=2^j$ select a prime of bit length $4n^2$ and multiplier of order at least $4n^2$ minimizing entropy at length $2n$. Keep a fixed tie rule. For an integer $K\ge1$ let $b_j$ reset to one after a success, and double up to a cap of $j^2$ on failure, exactly as there. Put

~~~math
              F_K(z)=\sum_{j\ge16} b_j z^j .
~~~

Here $b_j$ is a run statistic. We denote the minimum entropy per bit by $a_{j+1}$.

Split the word of $2n$ independent fair bits into two halves. Write $A$ for the first sum and $Z$ for the total. Take the largest prediction bias of a nonzero parity of the first half which is determined by $A$,

~~~math
              D_j=\max_f \mathbb E\left|
                       \mathbb E[(-1)^f\mid Z]\right|,
                \qquad G(z)=\sum_{j\ge16}D_j z^j .
~~~

Use zero for an empty maximum. The [finite count formula (1)](which-binary-parities-can-the-total-predict-in-a-prime-cycle.md) computes each $D_j$ from the binary partitions. Shifting the cut to zero multiplies both readings by a nonzero constant and preserves every count.

**Theorem.** Suppose that for some fixed $K$, as $z$ tends to one from below,

~~~math
      \boxed{\displaystyle (1-z)F_K(z)
           =o\left((1-z)^{-2/3}\ln\frac1{1-z}\right).}                 \tag{1}
~~~

If $G$ has finite radius of convergence, uniform exponential growth follows. This means at least $\exp(c m)$ distinct binary sums at every sufficiently large prime of bit length $m$, for all multipliers of order at least $m$, with some absolute $c>0$.

The radius hypothesis asks only for $D_j\ge\exp(-Cj)$ on an unbounded sequence, by the root test. In terms of the word length this is inverse polynomial. We have not established that such a sequence exists or proved (1). The [original criterion](an-abel-test-counting-runs-of-missing-short-fibers.md#the-gap-in-possible-abel-growth) needs no parity hypothesis but asks for little-oh of the squared logarithm. The [other run criterion](longer-gaps-from-the-slope-of-a-short-prefix.md#an-abel-estimate-allowing-longer-runs-of-failures) changes the length used to test for a single collision.

## A tail estimate with no regularity assumption

Suppose uniform growth fails, so $a_j\downarrow0$ eventually. As in the [estimate on successful indices](an-abel-test-counting-runs-of-missing-short-fibers.md#what-one-success-controls) put

~~~math
                     \Phi(x)=3x^{1/3}(4+\ln(1/x)).
~~~

Then for every sufficiently large $J$,

~~~math
        \boxed{\displaystyle
             \Phi(a_J)\ll_K\sum_{k\ge J-1}\frac{b_k}{k^2}.}            \tag{2}
~~~

If the right side diverges take the estimate in the extended sense. Otherwise the cap can be attained only finitely often and there must be infinitely many successes. At each sufficiently late index $i$ with next success $k\ge i$, the [bound across a run (5)](an-abel-test-counting-runs-of-missing-short-fibers.md#crossing-runs-of-failures) gives

~~~math
             \Phi(a_i)-\Phi(a_{i+1})\ll_K 2^{k-i}/k^2.
~~~

Over all $i\ge J$ with this next success the powers of two sum to at most $2 b_{k-1}$, since the uncapped doublings count the consecutive failures immediately preceding $k$. Sum by $k$ and telescope to zero to obtain (2).

The passage back to a radial integral uses positivity. Set

~~~math
             I_J=\int_{e^{-1/J}}^1 (1-z)F_K(z)\,dz .
~~~

Then

~~~math
      I_J\asymp\frac1{J^2}\sum_{k\lt J} b_k
                          +\sum_{k\ge J}\frac{b_k}{k^2}.
~~~

Indeed substitute $z=e^{-t}$ and use $(1-e^{-t})e^{-t}\asymp t$ on $[0,1/J]$. The integral of $t e^{-kt}$ there is comparable to $\min(J^{-2},k^{-2})$ by rescaling. Thus $\Phi(a_J)\ll_K I_J$. This controls an individual minimum by an average near the boundary.

## From a parity coefficient to the integral

For $D_J>0$ put $Q_J=\ln(C_0/D_J)$ with a sufficiently large absolute $C_0$. The [parity theorem](which-binary-parities-can-the-total-predict-in-a-prime-cycle.md) gives $Q_J\gg 1/a_{J+1}\ge1/a_J$. Therefore

~~~math
 \boxed{\displaystyle
           \frac{1+\ln Q_J}{Q_J^{1/3}}
                    \ll_K I_J.}                                     \tag{3}
~~~

Indeed $a_J\ge c/Q_J$ and $\Phi$ is increasing. One may define the left side to be zero at zero bias. All these implications hold under failure of growth.

Under (1), integration gives $I_J=o(J^{-1/3}\ln J)$. At indices with $D_J\ge\exp(-C J)$ we have $Q_J\ll J$ and $Q_J\to\infty$ under failure. The left side of (3) is then at least a constant times $J^{-1/3}\ln J$, since the function is eventually decreasing. This contradiction proves the theorem.

More generally, for $0\le\beta<1$ and fixed real $\gamma$, if

~~~math
                    (1-z)F_K(z)
                        \ll (1-z)^{-\beta}
                              \left(\ln\frac1{1-z}\right)^\gamma
~~~

and growth fails, then for all sufficiently large $J$,

~~~math
         D_J\le C\exp\left(-c J^{3(1-\beta)}
                                     (\ln J)^{3(1-\gamma)}\right).     \tag{4}
~~~

Indeed $I_J\ll J^{\beta-1}(\ln J)^\gamma$ by integration, for example by splitting the distance to one into dyadic intervals. Equation (3) first forces $\ln Q_J\gg\ln J$ at positive coefficients. Substituting this into (3) yields (4). The constants may depend on the assumed bounds. At $\beta=0,\gamma=2$ this recovers the exponent $(J/\ln J)^3$. For any $\beta<2/3$ the series $G$ must be entire if growth fails, whatever the fixed logarithmic power.

The direction of inference matters. An Abelian estimate passes from control of coefficients to control of the series. Here positivity and the one-sided bound across runs give the Tauberian step from the radial estimate to a constraint at each individual width. The proof gives no analytic continuation of $F_K$ and assumes none.
