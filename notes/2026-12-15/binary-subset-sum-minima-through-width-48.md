# Exact minima of ordinary binary subset sums through width 48

Let $A_n(x)$ be the set of all sums of subsets of $1,x,\ldots,x^{n-1}$. Write $b_n$ for the minimum of $|A_n(x)|$ over all nontorsion algebraic units. Let $\rho>1$ solve $X^3-X-1=0$ and let $\varphi>1$ solve $X^2-X-1=0$. Then

~~~math
 b_1=2,\qquad b_2=4,\qquad
 b_n=\begin{cases}
 |A_n(\varphi)|,&3\le n\le8,
 \\ |A_n(\rho)|,&9\le n\le48.
 \end{cases}
~~~

At every width from 3 through 48 the minimizer is unique up to conjugacy, sign and inversion. In particular, 48 is the first width where the minimum falls below $2^{n/2}$. At each fixed width the same minimum is attained over prime fields with $p>n^{n-1}$ and $`\mathop{\mathrm{ord}}_p(x)>2n^2`$, and infinitely many primes attain it. [Widths through 30](../2026-12-13/the-golden-and-plastic-minima-of-finite-binary-support.md) · [Exact transfer to prime cycles](../../research/lehmer-mahler-measure/the-smallest-geometric-subset-sum-in-a-prime-cycle.md#transferring-all-equalities-at-one-multiplier)

| Width | Minimum | Width | Minimum | Width | Minimum |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 31 | 133,214 | 37 | 736,570 | 43 | 4,022,596 |
| 32 | 177,378 | 38 | 978,050 | 44 | 5,334,564 |
| 33 | 236,034 | 39 | 1,298,334 | 45 | 7,073,480 |
| 34 | 313,920 | 40 | 1,723,070 | 46 | 9,378,106 |
| 35 | 417,315 | 41 | 2,286,230 | 47 | 12,432,332 |
| 36 | 554,528 | 42 | 3,032,843 | 48 | 16,479,802 |

## Excluding all degrees above eight

Let $d$ be the degree of $x$, and write $n=qd+t$ with $0\le t<d$. For $d\ge n$ all $2^n$ sums are distinct. For $2\le d<n$,

~~~math
 |A_n(x)|\ \ge\ (q+1)^{d-t}(q+2)^t + t(q+1)^{d-2}.                    \tag{1}
~~~

The support cardinality dominates the number of rationally independent sublists, including the empty list. To prove this, add a nonzero vector $v$ to the list. On every occupied coset modulo the line $\mathbb Qv$, translation by $v$ supplies at least one new endpoint. Induction on deletion and projection counts the independent sublists that omit $v$ or contain it, respectively. Zero vectors can be discarded.

Partition the positions into $q$ consecutive bases and an independent tail of size $t$. In dimension $D$, the images of $r$ spanning lists contain at least $(r+1)^D$ independent sublists. For the induction on $r$, choose $i$ elements of a basis in the first list and project the other lists modulo their span. Their contributions sum to $\sum_i\binom Di r^{D-i}=(r+1)^D$. Applying this after choosing a subset of the tail gives the first term of (1).

For a chosen tail singleton $w$, at least two coordinates of $w$ in the first basis are nonzero. Otherwise two distinct powers are rationally proportional, and a positive power of $x$ is a rational unit, forcing $x$ to be torsion. At most $\binom{d-2}{i-2}$ of the $i$-subsets of that basis span $w$, with out-of-range binomial coefficients interpreted as zero. Thus the number independent modulo $w$ exceeds the previous allowance $\binom{d-1}i$ by at least $\binom{d-2}{i-1}$. After these choices the other $q-1$ bases supply at least $q^{d-i-1}$ independent extensions. Summing over $1\le i\le d-1$ and over all $t$ singletons gives the second term of (1). When $q=1$, the same extension count is one.

For $31\le n\le48$, comparing (1) for each $9\le d<n$ against the displayed table excludes all these degrees. At degree nine it gives at least 14,276,736 at width 47 and 16,842,816 at width 48.

## A uniform Mahler cap for the surviving degrees

Write $M$ for the Mahler measure of the minimal polynomial. The fair binary collision bound at one convolution, followed by Poisson summation, gives

~~~math
 \frac1{|A_n(x)|}\le\sum_y\Pr(S_n=y)^2
 \le \left(\frac{\theta(M^2)}{\theta(1)}\right)^n,
 \qquad \theta(t)=\sum_{j\in\mathbb Z}e^{-tj^2}.
~~~

Here $S_n$ is the sum with independent fair binary digits. In the cited formula, take $a=1/M$ and $v=1/2$ before applying Poisson summation to numerator and denominator. [Gaussian collision bound, equation (6)](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums)

For $M\ge8/5$, monotonicity gives $\theta(M^2)\le\theta(64/25)<27/23$. Indeed $\theta(t)\le1+2/(e^t-1)$ and the first seven Taylor terms give $e^{64/25}>25/2$. Also $\theta(1)\ge1+2/e+2/e^4>81/46$, using $e<68/25$. The collision prefactor is therefore below $2/3$. Each table entry is below $(3/2)^n$, so every competing unit satisfies $M<8/5$.

## Enumerating the candidates and certifying their supports

At degrees 1 through 8, there are respectively $0,0,2,3,9,21,27,64$ admissible minimal polynomials up to sign and inversion, a total of 126. For the census, put $C=8/5$, let $\alpha_i$ run over the roots, and write $s_k=\sum_i\alpha_i^k$. For any positive integer $k$,

~~~math
 |s_{\pm k}|\le d-2+C^k+C^{-k},\qquad
 |s_k-s_{-k}|\le2(C^k-C^{-k}).
~~~

The positive and negative parts of the logarithmic moduli each have total at most $\log C$ and equal totals since the constant coefficient is a unit. Convexity bounds the sum of modulus powers by concentrating each part at a single root. For the difference, conjugate pairing permits replacing $\alpha_i^{-k}$ in the sum by $\overline{\alpha_i}^{-k}$. The contribution from each root is at most $2\sinh(k|\log|\alpha_i||)$. Superadditivity of $\sinh$ on the positive half-line gives the stated bound. Newton's identities applied from both ends enumerate the coefficients. The traces through order 16 are checked in both directions.

For each remaining polynomial let $F$ be its monic Graeffe iterate on the $`k`$th powers of the roots, with $k=1,2,4,\ldots$. Its Mahler measure is $M^k$. Every coefficient satisfies $|F_i|\le\binom di M^k$, and two further exact bounds are

~~~math
 2\max_i|F_i|-\sum_i|F_i|\ \le\ M^k\ \le
                          \ \left(\sum_i|F_i|^2\right)^{1/2}.
~~~

The left side bounds $|F|$ from below everywhere on the unit circle. The right side follows from Jensen's inequality and Parseval's identity. These comparisons with $C^k$ are rational after squaring the upper bound. They decide every remaining candidate by $k=512$. A reducible monic unit below the cap has a smaller-degree monic unit factor below the cap, so trial division by previously enumerated factors suffices. Cyclotomic factors are included in the trial divisors. For a cyclotomic polynomial of degree $d$, its order is at most $2d^2$ by $\phi(v)^2\ge v/2$. [Exact candidate census](verify_small_measure_support_candidates.cpp)

To certify a lower bound for a competitor $P$, evaluate at an integer $a$ modulo $|P(a)|$. Every binary word in $\mathbb Z[X]/P$ maps to the corresponding word in this cyclic modulus. Consequently the cardinality of the image is a lower bound for the true support. The verifier computes the reachable residues by taking the union with the translate by the next power. It compares the competitors against the exact plastic counts at all eighteen widths. For the plastic counts themselves it uses the established lexicographic automaton over $\mathbb Z[\rho]$ that counts one representative per endpoint. Conjugation preserves all word equalities, inversion reverses the word after a common scaling, and replacing $x$ by $-x$ complements the odd positions up to a translation. The strict comparisons therefore give the claimed uniqueness. [Width-by-width certificate](verify_binary_support_through_48.py) · [Plastic automaton](../2026-12-13/verify_finite_binary_support_minima.py)

From the repository root, with a C++17 compiler, Boost headers and Python 3, run

~~~sh
c++ -std=c++17 -O3 notes/2026-12-15/verify_small_measure_support_candidates.cpp -o /tmp/lehmer-candidates
python3 notes/2026-12-15/verify_binary_support_through_48.py /tmp/lehmer-candidates
~~~

For Homebrew Boost on Apple Silicon, add `-I/opt/homebrew/include` to the compiler flags.
