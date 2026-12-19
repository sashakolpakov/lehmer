# An integer test against one row of Pascal's triangle

## Standalone question

Choose an integer $k\ge2$. For $1\le j\le 2k^3$ calculate a fixed list from one row of Pascal's triangle,

~~~math
        T_k(j)=4^{-k^2}
          \sum_{\substack{0\le r\le 2k^2\\ 2(r-k^2)^2\ge jk}}
                          \binom{2k^2}{r}.
~~~

Now take an odd prime $p$ and let $n$ be its bit length. Take any nonzero residue $y$ of multiplicative order at least $n$. All additions and powers inside the counts below are modulo $p$.

For $m\ge0$ let $N_m(a)$ count ordered pairs of subsets of $`\{0,\ldots,m-1\}`$ such that the sum of $y^i$ over the first subset minus the sum over the second is $a$. Count multiplicity, so $N_0(0)=1$ and the total of $N_m$ is $4^m$. Put

~~~math
 \begin{aligned}
     F_s(x)&=N_s(y^{-1}x)N_{n-s}(-y^{n-s}x)
                                      &&(0\le s\le n),
     \\ L(a)&=\sum_{s=0}^n\sum_x \min(F_s(x),F_s(x+a)),
     \\ J(j)&=\frac{\sum_a N_j(a)L(a)}{4^j L(0)},
     \\ \mathcal D_k(p,y)&=\sum_{j=1}^{2k^3}|J(j)-T_k(j)|.
 \end{aligned}
~~~

**Prove or disprove** that for arbitrarily large $k$, for all sufficiently large primes $p$ depending on $k$, and **every** such $y$,

~~~math
                         \boxed{\mathcal D_k(p,y)> \lfloor\sqrt k\rfloor .}       \tag{1}
~~~

All the inequalities in this question can be tested using integers by clearing denominators. The target list depends only on $k$. In particular no rate is fitted to the data.

## Why the question suffices

Write $B_n(y)$ for the set of subset sums of $1,y,\ldots,y^{n-1}$ without multiplicity. Uniform exponential growth means that some $c>0$ satisfies $|B_n(y)|\ge\exp(cn)$ for every sufficiently large prime and every eligible $y$.

**Theorem.** There is the following dichotomy.

* Under uniform exponential growth, $\mathcal D_k(p,y)\gg k$ at all sufficiently large $k$ and primes, uniformly in $y$.
* If uniform exponential growth fails, then for every sufficiently large $k$ there are arbitrarily large primes with eligible $y$ for which $\mathcal D_k(p,y)\ll1$.

In the second assertion we can extend the upper endpoint $2k^3$ to **any prescribed larger finite length** before choosing the prime, with the same absolute bound. Use the same formula for $T_k(j)$, which vanishes beyond $2k^3$. The prime can be required to have bit length above the requested length. We cannot sum over all $j$ at one fixed prime, since the match fraction has a positive lower bound there from its constant Fourier mode.

Thus the threshold in (1) can be replaced by any function tending to infinity and growing more slowly than $k$. Even unboundedness of the limit inferior over primes of the minimum discrepancy over eligible multipliers, as $k$ varies, suffices. We have not proved (1).

## From the binomial row to the normal tail

Let $G(u)=2\Phi(-\sqrt u)$ for the standard normal distribution function. We show

~~~math
                    \sum_{j\ge1}|T_k(j)-G(j/k)|\ll1.                \tag{2}
~~~

Let $X=(r-k^2)/k$ when $r$ is binomial with $2k^2$ trials of probability $1/2$. Let $Y$ have density $g(x)=e^{-x^2}/\sqrt\pi$. These have variance $1/2$. The two sequences in (2) are the tail probabilities at the positive integers of $\lfloor 2k X^2\rfloor$ and $\lfloor 2k Y^2\rfloor$. For any coupling of two nonnegative integers the sum of the absolute differences of their tails is bounded above by the expected absolute difference. Indeed the sum of the differences in absolute value of the individual tail indicators equals that difference pointwise.

Round $Y$ to the nearest multiple $Y_0$ of $1/k$. This changes the integer variable by at most $1+2|Y|+1/(2k)$, of bounded expectation. The remaining comparison follows from

~~~math
       \sum_{l\in\mathbb Z}(1+(l/k)^2)
        \left|\Pr(X=l/k)-\Pr(Y_0=l/k)\right|\ll k^{-2}.                \tag{3}
~~~

Indeed a point $l/k$ contributes to at most $2k(l/k)^2$ positive tail indices, so (3) costs $O(1/k)$ in (2).

Here are details of the weighted estimate. Write $x=l/k$. For $|x|\le k^{1/4}$ we have

~~~math
       4^{-k^2}\binom{2k^2}{k^2+l}
           =\frac{g(x)}k\left(1+O((1+x^4)/k^2)\right).
~~~

The central term is $(1+O(k^{-2}))/(k\sqrt\pi)$ by Stirling's formula. For $l\ge0$ the log ratio to the central term is

~~~math
         \sum_{i=1}^l\left[\ln(1-(i-1)/k^2)-\ln(1+i/k^2)\right]
          =-l^2/k^2+O(l^2/k^4+l^4/k^6).
~~~

Indeed the linear terms sum to $-l^2/k^2$, the quadratic terms telescope, and the cubic remainders give the last error. The same holds by symmetry on the other side. For $Y_0$ integrate $g$ on the centered cell of width $1/k$. The first derivative term cancels and $|g''|\ll(1+x^2)g(x)$ on that cell in the stated range. Summing these errors with the weights in (3) costs $O(k^{-2})$. Outside the range the weighted tails are exponentially small in $\sqrt k$ by the normal tail bound and $\mathbb E e^{tX}=\cosh^{2k^2}(t/(2k))\le e^{t^2/4}$. This proves (3) and (2).

## Proof of the dichotomy

Under failure of growth apply [the summable error estimate (2)](two-terms-of-the-abel-minimum-and-a-tauberian-bound-for-individual-lengths.md#the-finite-statistic) with $h=1/k$ and $N$ the requested length. On the examples there the rate in fact satisfies $E=1/k+O(k^{-2})$ by [the unit translation estimate](two-terms-of-the-abel-minimum-and-a-tauberian-bound-for-individual-lengths.md#returning-to-the-price-at-one). To recall why, the chosen log measure is $H=h+O(h^2)$, the [unit energy in the omitted class](a-cubic-tolerance-at-two-shifts-and-the-whole-unit-translation-profile.md#a-differential-equation-on-the-frequency-circle) is $H+O(H^2)$, and (7) in the Abel estimate transfers it to every other listed direction at cost $O(H^2)$. The second differences have coefficient twelve, below the cutoff sixteen.

By differentiating, for $a\asymp1/k$ we have

~~~math
       \sum_{j\ge1}\left|\frac{d}{da}G(ja)\right|
          =\frac1{\sqrt{2\pi a}}\sum_{j\ge1}\sqrt j\,e^{-ja/2}
          \ll k^2 .
~~~

Consequently replacing $E$ by $1/k$ in all the normal terms costs $O(1)$ in total. Apply (2) and the triangle inequality to prove the bounded discrepancy assertion.

Under uniform growth the [one-bit comparison](a-power-saving-test-using-only-matches-between-binary-subsets.md#why-growth-gives-a-fixed-margin) gives $1-L(1)/L(0)\ge c_0>0$. We have $J(1)=(1+L(1)/L(0))/2$ by symmetry and $J(j)$ is [nonincreasing](the-abel-average-of-integer-matches-and-the-one-third-power.md#finite-summation-and-the-two-directions-of-comparison). Thus $J(j)\le1-c_0/2$ for every $j\ge1$. Choose a fixed $\delta>0$ so small that $G(\delta)\ge1-c_0/4$. The first $\lfloor\delta k\rfloor$ terms of the discrepancy against $G(j/k)$ already give a lower bound of order $k$. Subtracting $O(1)$ by (2) proves the result.

The natural size of the target list in this comparison is exactly $k$ up to rounding. Its sum is $\mathbb E\lfloor2k X^2\rfloor\in(k-1,k]$. Under failure of growth the bounded discrepancy therefore controls where this mass occurs as well as its total.
