# An Abel average of one arbitrary binary collision at each multiplier

One can test the uniform growth problem with a mean over primes, multipliers and divisors. **No minimization is needed.** At each multiplier choose any two different binary words of the prescribed length giving the same sum. The choices may be made independently, even adversarially. A single sufficiently short modular orbit at any one pair forces a lower bound on a ratio of two adjacent derivatives of the average.

## The finite polynomial

Take $n$ large. Draw a prime $2^{n-1}<p\le2^n$ uniformly, then $x\in\mathbb F_p^\times$ uniformly among the elements of order at least $n$. There are such elements since the multiplicative group is cyclic. Fix **one** nonzero signed polynomial
~~~math
         Z(T)=\sum_{i=0}^{n-1} z_i T^i,\qquad z_i\in\{-1,0,1\},
                  \qquad Z(x)=0\bmod p
~~~
for each pair. It exists because the $2^n$ binary words give at most $p$ sums. One possible rule is to stop at the first repetition in lexicographic order. Normalize the leading sign to make $Z$ monic.

Draw uniformly from the following list for that pair.

* Include one default entry with value $2^{-j}$ at index $j$.
* Include every distinct monic divisor $D$ of $Z$ in $\mathbb Z[T]$ with $D(x)=0\bmod p$ and at least one root that is nonzero and not a root of unity. Its value at index $j$ is
~~~math
         \frac1{\Delta_j(D)},\qquad
         \Delta_j(D)=\det\big(\langle T^aD,T^bD\rangle\big)_{0\le a,b\lt j},
            \qquad \Delta_0(D)=1 ,
~~~
where the inner products are on the coefficient vectors.

The list and the probability weights are the same for every index. Write $c_j$ for the mean value, so $c_0=1$. Fix any integer $k\ge2n$, put $W=k\lceil(\ln n)^3\rceil$, and set
~~~math
     A(z)=\sum_{j=0}^W c_j z^j,\qquad
     Y=\frac{A^{(k+1)}(1)}{(k+1)A^{(k)}(1)} .
~~~
This is a rational number. The index $j$ counts shifts of the divisor. It can exceed the original word length. This differs from the [unrestricted lattice average](the-size-of-the-abel-endpoint-ratio-at-growing-degree.md), which keeps all rows inside the original word.

## A single exceptional orbit forces a large ratio

Let $S_n$ be the largest integer $L$ for which some eligible pair and some $\xi\ne0\bmod p$ satisfy
~~~math
             \delta^2=\sum_{i=0}^{L-1}\frac{[\xi x^i]_p^2}{p^2}
                       <(2n)^{-4},                                    \tag{1}
~~~
using centered residues. Take $S_n=0$ if necessary. Set $H_n$ equal to the least log Mahler measure of a nontorsion algebraic unit of degree at most $n$.

**Theorem.** For all sufficiently large $n$, uniformly over the choices of collisions and $k\ge2n$,
~~~math
 \boxed{\displaystyle
    \exp\!\left(-\frac{3n\ln2+O(\ln\ln n)}{k}\right)
        \frac1{\exp(2n\ln2/S_n)-1}
           \ \le\ Y\ \le\ \frac1{\exp(2H_n)-1}.}                       \tag{2}
~~~
For the lower bound it suffices that $S_n\ge2n$. In particular we can take just $k=2n$. Then boundedness of $Y$ on **any unbounded subsequence**, for any one rule for choosing the collisions, is equivalent to uniform exponential growth of the number of distinct subset sums at all primes and all eligible multipliers. Taking $k/n\to\infty$ removes the constant loss on the left without excluding any scales.

To see the equivalence, the [one-orbit theorem and converse](one-short-orbit-and-the-exact-exponential-threshold.md#thresholds-and-the-converse) give $`S_n/n\to\ln2/H_*`$, with $`H_*`$ the infimum over nontorsion units and the limit infinite when $`H_*=0`$. Indeed its converse constructs orbits satisfying (1) in every sufficiently late dyad for each fixed smaller measure. The direct bound there applies to all orders at least $n$. In particular $S_n>2n$ eventually, by $M(T^3-T-1)<\sqrt2$. Use (2) and the [binary growth equivalence](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md). If $k/n\to\infty$ then $Y$ tends to $`1/(\exp(2H_*)-1)`$, allowing infinity.

## Why every choice contains a witness

Assume (1) with $L\ge2n$. Form the Hankel matrices $H_a=(y_{i+j})_{i<a,\ j\le L-a}$ with indices starting at zero and $y_i=[\xi x^i]_p$. We use the [rank and volume argument (5)–(7)](one-short-orbit-and-the-exact-exponential-threshold.md#a-determinant-from-one-orbit). The radius in (1) satisfies its hypothesis by the totient bound in that proof. Write $t+1$ for the first dependent row count and $F$ for the primitive row recurrence of $H_{t+1}$. The argument gives
~~~math
 \begin{aligned}
       &t\lt n,\qquad t<\varphi(\mathrm{ord}_p x),\qquad F(x)=0\bmod p,
       \\ &h=L-2t,\qquad \sqrt{\Delta_h(F)}\le p\delta^t .
 \end{aligned}                                                        \tag{3}
~~~
Indeed $p\delta^t\ge1$ forces $t<n$. The rank stays $t$ from row count $t$ through $L-t+1$, by the two paddings and transposition. In particular the row kernel of $H_n$ is precisely the span of the $n-t$ shifts of $F$, since they belong to it and are independent.

For every column of $H_n$ the inner product with the coefficients of **any** collision $Z$ is divisible by $p$, and its absolute value is at most $`\sqrt n\,p\delta<p`$ by Cauchy–Schwarz. All such inner products vanish. Hence $F$ divides $Z$ over the rationals, and over the integers by primitivity. It is monic after changing sign, and it has a noncyclotomic factor other than $T$, since a cyclotomic factor vanishing at $x$ would have degree at least $\varphi(\mathrm{ord}_p x)$. Therefore this same $F$ is an entry in the list for every choice.

Put $q=\exp(-2n\ln2/L)$. Since $\delta<1/2\le 2^{-2n/L}$, (3) gives
~~~math
                \Delta_h(F)^{-1}\ge q^h.
~~~
The successive quotients $\Delta_{j+1}(F)/\Delta_j(F)$ are nonincreasing. They are the minimum squared norms of $F$ times real monic polynomials of degree $j$, and multiplication by $T$ preserves the norm. Consequently $\Delta_j(F)^{-1}\ge q^j$ for all $j\ge h$. There are fewer than $2^n$ primes, fewer than $2^n$ multipliers at each prime, and at most $1+2^{n-1}\le2^n$ entries per list, by factoring $Z$ with multiplicity. We obtain
~~~math
                       c_j\ge 2^{-3n}q^j\qquad(j\ge h).                \tag{4}
~~~
This survives both averaging and an arbitrary rule for selecting a collision. The factor $2^{-3n}$ would be expensive at derivative order one.

## Recovering the small contribution by adjacent derivatives

Extend the same coefficients to all $j\ge0$ for the proof. The positive sequence $c_j$ is log-convex. Each summand has nondecreasing adjacent ratios by the preceding extremal problem, and Cauchy–Schwarz preserves log-convexity under averaging. Moreover,
~~~math
       \rho_j=\frac{c_{j+1}}{c_j}\le Q=\exp(-2H_n)<1 .                  \tag{5}
~~~
Indeed the orthogonalized norms are at least $M(D)$ by Jensen and Parseval. After removing powers of $T$, the polynomial $Z$ has constant coefficient of modulus one, so each eligible divisor has a nontorsion unit root of degree below $n$. The default entry satisfies (5) for large $n$ since $H_n<\ln\sqrt2$.

Write
~~~math
           V_i=\sum_{j\ge i}\binom ji c_j,\qquad R_i=V_{i+1}/V_i .
~~~
All sums converge by (5). There is an exact monotonicity statement
~~~math
         \frac{R_i}{1+R_i}=
          \frac{\sum_{j\ge i}\binom{j+1}{i+1}c_j\rho_j}
               {\sum_{j\ge i}\binom{j+1}{i+1}c_j}
                   \quad\text{is nondecreasing in }i .                 \tag{6}
~~~
The identity is Pascal's rule. Raising $i$ by one tilts the weights by $(j-i)/(i+2)$, increasing the mean of the nondecreasing $\rho_j$ by nonnegative covariance. Thus
~~~math
                (V_k/V_0)^{1/k}\le R_k\le Q/(1-Q).                    \tag{7}
~~~

Take $L=S_n$ in (4). Among the weights $\binom jk q^j$ on $j\ge k$, at least $1-\ln2$ of the total lies at $j\ge h$. Indeed under normalization $j+1$ is the waiting time to the $`(k+1)`$st success in independent trials of success probability $1-q$. The probability of finishing by trial $h$ is at most $h(1-q)/(k+1)\le2n\ln2/(k+1)$ by Markov's inequality. Hence
~~~math
             V_k\ge (1-\ln2)\,2^{-3n}\frac1{1-q}
                                    \left(\frac q{1-q}\right)^k.      \tag{8}
~~~
The rarity of the witness now costs only a $`k`$th root by (7).

## Returning to a polynomial

We give the cutoff argument since the weights depend on $n$. By [Louboutin's lower bound as recorded by Voutier](https://arxiv.org/pdf/1211.3110#page=2),
~~~math
           H_n\gg(\ln\ln n/\ln n)^3,\qquad
           V_0\le(1-Q)^{-1}\ll(\ln n)^3 .
~~~
The degree bound extends to the minimum through degree $n$ by eventual monotonicity and bounded-degree finiteness. For $i=k,k+1$ the terms beyond $W$ in $V_i$ are bounded by
~~~math
                \binom ji c_j\le
                   \exp\big(i\ln(\mathrm e j/i)-2jH_n\big)
                         \le e^{-jH_n}\qquad(j>W)
~~~
for all large $n$. Indeed $jH_n/i\gg(\ln\ln n)^3$ at the cutoff while $\ln(\mathrm e j/i)=O(\ln\ln n)$ there, and $\ln(\mathrm e s)/s$ decreases for $s>1$. The total tail is at most $e^{-W H_n}/(1-e^{-H_n})$. The default entry gives $V_i\ge c_i\ge 2^{-n-i}$. Thus truncation changes the ratio by relative error at most $e^{-k}$ for large $n$. It can only lower the ratio, since $R_k$ is the expectation of $(j-k)/(k+1)$ under weights proportional to $\binom jk c_j$. Combining this with (7)–(8) proves (2).

For example, at $k=2n$ the lower bound is at least $(2^{-3/2}-o(1))/(\exp(2n\ln2/S_n)-1)$. For arbitrary $k\ge2n$ the right side of (2) is at most $(2/9+o(1))(\ln n/\ln\ln n)^3$. A bound by an absolute constant on any unbounded sequence would close the problem. The monotonicity in (6) alone supplies no such bound.
