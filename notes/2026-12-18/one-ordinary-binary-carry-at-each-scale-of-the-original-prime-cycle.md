# One ordinary binary carry at each scale of the original prime cycle

Fix the prime itself. Use only ordinary powers up to its bit length, with one fair bit at each position. A selection rule involving the largest previous cost of joining two blocks gives a two-sided series test. There are no extra binary places, repetitions of the random word inside a block, auxiliary primes, polynomial filters or density restrictions. The selected multiplier can change at every scale. We account for these changes in both directions.

## An experiment at one prime

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, $J=\lfloor\log_2 n\rfloor$. Use the **same** nonempty set $\mathcal X$ of nonzero multipliers at all scales through $J$. The intended choice is all $x$ whose order modulo $p$ is at least $n$. For each $x$ and $0\le i\le J$ let $Y_i(x)$ be the set of subset sums of the first $2^i$ powers, starting with one. Write
~~~math
   c_i(x)=\Pr\left(\sum_{k=0}^{2^i-1}(B_k-B'_k)x^k=0\pmod p\right),
              \qquad s_i(x)=-\ln c_i(x)
~~~
for independent fair bits. For $0\le h<J$ put
~~~math
      C_h(x)=2s_h(x)-s_{h+1}(x)
                  =\ln\frac{c_{h+1}(x)}{c_h(x)^2}.
~~~
For two words of length $2^{h+1}$ conditioned to have equal sums, $e^{-C_h}$ is the chance that their first halves have equal sums. Indeed a match of the first halves forces a match of the second halves under this condition. The two unconditioned half matches are independent and equally probable. This is the cost of requiring zero carry at the cut.

Put $M_0=0$. For $i\ge1$ take the largest earlier cost, and at every scale choose a minimizing multiplier $x_i$ using the quantities below.
~~~math
          M_i(x)=\max_{0\le h\lt i} C_h(x),\qquad
          x_i\in\arg\min_{x\in\mathcal X}
                             \left(s_i(x)+\tfrac12 M_i(x)\right).       \tag{1}
~~~
Equivalently maximize the rational number $c_i(x)^2/\max_{h<i}(c_{h+1}(x)/c_h(x)^2)$, with denominator one when $i=0$. All ties are allowed. Let $h_i$ attain the maximum for $x_i$ and define
~~~math
                  W_p=\sum_{i=1}^J
                       \frac{C_{h_i}(x_i)}{s_i(x_i)}.                 \tag{2}
~~~
The numerator of each term uses one pair of ordinary words at one selected length. Selecting the length and multiplier can require looking at all the earlier probabilities. This is a finite test, with no efficiency assertion.

**Theorem.** For the full bit length put
~~~math
     r_p=\frac1n\min_{x\in\mathcal X}
                \ln\left|\left\{\sum_{k\lt n}B_kx^k:B_k\in\{0,1\}\right\}\right|.
~~~
With absolute constants and any choices in (1),
~~~math
                   1+W_p\asymp 1+\ln\frac{\ln2}{r_p}.                 \tag{3}
~~~
Thus with the intended choice of $\mathcal X$ the outstanding estimate is precisely $\sup_p W_p<\infty$. The same assertion works with **support sizes alone**, by using $s_i(x)=\ln|Y_i(x)|$ throughout, including when selecting $x_i$. In this version $C_h$ is the logarithm of the average number of representations of a uniform element of $Y_{h+1}$ as $u+x^{2^h}v$ with $u,v\in Y_h$. The entire support version is elementary.

## Why the largest earlier cost controls switches

All we need is
~~~math
          s_0(x)=\ln2,\qquad s_i(x)\le s_{i+1}(x)\le2s_i(x).
~~~
For collisions, adding an independent block contracts the squared two-norm of the probability law by convexity. Requiring separate matches gives the opposite bound. For support sizes, fix the second block to zero or count all pairs. In either case $0\le C_i(x)\le s_i(x)$ and $M_i(x)\le s_i(x)$.

Write $F_i(x)=s_i(x)+M_i(x)/2$, $A_i=F_i(x_i)$ and $a_i=A_i/2^i$. The point of the penalty in (1) is the recursion $M_{i+1}=\max(M_i,C_i)$. For each fixed multiplier,
~~~math
       2F_i-F_{i+1}=C_i+M_i-\tfrac12\max(M_i,C_i)
                               \ge\tfrac12 M_i .                      \tag{4}
~~~
In particular $a_i$ is nonincreasing. At the preceding scale, $2F_{i-1}-F_i\le 2 M_i$. Testing the **same** $x_i$ on both sides of its own width gives
~~~math
       2A_i-A_{i+1}\ge M_i(x_i)/2,\qquad
       2A_{i-1}-A_i\le 2M_i(x_i),                                     \tag{5}
~~~
whenever the relevant indices exist. No monotonicity assumption on $C_i$ is needed.

Since $s_i(x_i)\le A_i\le3s_i(x_i)/2$, (5) gives
~~~math
   \ln(a_{i-1}/a_i)\le 2 M_i(x_i)/s_i(x_i),\qquad
   \ln(a_i/a_{i+1})\ge M_i(x_i)/(6s_i(x_i)).
~~~
Here we used $\ln y\le y-1$ in the first bound and $\ln y\ge1-1/y$ in the second. Summing and charging the final term at most one gives
~~~math
         \boxed{\displaystyle
       \tfrac12\ln(a_0/a_J)\le W_p\le1+6\ln(a_0/a_J).}                \tag{6}
~~~
This is a deterministic inequality valid for any family of such sequences. The lower and upper bounds use different neighboring drops. This is what permits switches of minimizing multiplier.

## Returning to the full width

At $m=2^J$ we have $m\le n<2m$. For support sizes, the log support of length $n$ is between the log support of length $m$ and twice that value, by inclusion and the two-block upper bound. For collisions use in addition
~~~math
                   -\ln c_J(x)\le\ln|Y_J(x)|\le96(-\ln c_J(x)).
~~~
The first bound is Cauchy–Schwarz, and the second follows from the [binary peak and support comparison (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), since the collision probability is no greater than the peak. Hence $a_J\asymp r_p$ for either choice. Both rates are positive and at most $\ln2$ since $a_0=\ln2$. This proves (3).

For the intended order range the [ordinary all-prime estimate (4)](the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#an-ordinary-prime-field-estimate-with-no-totient-condition) and the [degree bound](the-two-spectral-tails-at-a-minimum-of-binary-shift-volumes.md#comparing-consecutive-minima) give $r_p\gg(\ln J/J)^3$ for large $J$. Thus $W_p=O(\ln(2+J))$ unconditionally. An absolute bound is needed. This is the same obstruction to uniform exponential growth as in the [finite cyclic formulation](the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#returning-to-ordinary-binary-sums).

## Restricting the lengths that contribute

A variant makes it possible to discard the distant earlier cuts with an absolute error, even without the all-prime lower bound. Replace $M_i$ throughout by
~~~math
              M_i'(x)=\max_{0\le h\lt i}2^{-(i-1-h)} C_h(x)
~~~
with $M'_0=0$, and reselect the minimizing multiplier and maximizing cut. Count the discounted maximum in (2). The new recursion is $M'_{i+1}=\max(M_i'/2,C_i)$. Inequality (4) still holds with primes on the maxima, and $2F_{i-1}-F_i\le3 M'_i$ because $C_{i-1}\le M'_i$ and $M'_{i-1}\le2M'_i$. Therefore (6) holds with $1/3$ instead of $1/2$ on the left. Maximization and minimization remain rational comparisons after clearing the dyadic denominators in the exponents.

In computing the resulting sum at the selected multipliers we can now limit the maximum to
~~~math
           0\le i-1-h\le\left\lceil2\log_2(i+1)\right\rceil.
~~~
Indeed $C_h\le s_h\le s_i$ makes the omitted part after normalization at most $(i+1)^{-2}$. The supremum over primes is finite exactly when this restricted sum is uniformly bounded. Thus the contributing half lengths can be taken between $2^{i-2}/(i+1)^2$ and $2^{i-1}$. The selection rule in this assertion still uses the full discounted maximum.

The [multiple-word comparison](the-carry-of-a-polylogarithmic-number-of-ordinary-binary-words.md) connects carries to a different minimum defined by Gram volumes. Here selecting by (1) gives the one-word criterion directly. No comparison with the Gram-minimizing multiplier is asserted.
