# The change in the Abel mean between a minimum and a near minimum

At the original prime size, compare the mean log count over the first $k$ powers of a minimizing multiplier with that of a multiplier arbitrarily close to this minimum on the relative scale. In the case of vanishing rates the first mean is bounded below by a positive constant per bit. The second can go to zero. On the reciprocal side the change is from logarithmic to linear in $k$. Both conclusions hold with uniform weights and exponential weights.

## Two laws on the same exponents

Use $n=2^j$. At an odd prime $p$ of $n$ bits and $y$ of order at least $n$ define

~~~math
   S_n(y)=\ln\left|\left\{\sum_{i=0}^{n-1}b_i y^i:
                                       b_i\in\{0,1\}\right\}\right|,
   \qquad S=\min_{p,y} S_n(y),\qquad
   \rho=S/n,\qquad k=\lceil(\ln2)/\rho\rceil-1 .
~~~

Write $\mathbb E$ for either the uniform average on $1\le q\le k$ or the Abel average on all positive integer exponents with weights $(1-e^{-1/k})e^{-(q-1)/k}$. Write $r_q(y)=S_n(y^q)/n$. In the following theorem assume uniform exponential growth fails, so $k\to\infty$. We work outside an exceptional set of indices $j$ with finite sum of $1/j$.

**Theorem.** At every exact minimizing pair,

~~~math
          \mathbb E r_q(y)\gg1,\qquad
          \mathbb E\,r_q(y)^{-1}\sim (\ln k)/\ln 2 .                   \tag{1}
~~~

There is a pair with $S_n(y)=(1+o(1))S$ such that under **both** laws

~~~math
         \boxed{\displaystyle
           \mathbb E\,r_q(y)^s\ll_s\frac1{\ln k}
                                      \qquad(s>0\ \text{fixed}).}      \tag{2}
~~~

The very same pair asymptotically maximizes every fixed inverse moment over the full range $S_n(y)\le11S/10$. More precisely, with the Dickman function $\mathcal D$,

~~~math
 \boxed{\displaystyle
     \max_{p,y:\ S_n(y)\le11S/10}
           \mathbb E\left(\frac{\rho}{r_q(y)}\right)^s
       =\mathcal D\left(\frac{\ln k}{\ln j}\right)+o(1)
                     \qquad (s>0\ \text{fixed}).}                    \tag{3}
~~~

Here $\ln k/\ln j\le 3+o(1)$, so the right side is bounded below by $\mathcal D(3)-o(1)>0$. In particular the maximum of the unnormalized reciprocal mean is of order $k$.


The pair in (2) can be **any** one minimizing $S_n(y)$ subject to

~~~math
              S_n(y^q)\le3S/2\qquad
               (2\le q\le Y),\qquad
           Y=\min\{k,\lfloor j/(\ln j)^2\rfloor\}.                   \tag{4}
~~~

Only ordinary counts enter. No distinguished root or polynomial need be chosen in the finite field.

## One pair and all its powers

The first assertion in (1) follows by taking the upper half of the [sorted rates](sorted-ordinary-rates-at-the-minimum-in-the-original-prime-size.md#ordinary-subsets-in-prime-fields) at $M=k$, since every weight on these first $k$ positions is at least a constant times $1/k$. The second is the [leading coefficient estimate](the-leading-coefficient-of-the-reciprocal-rate-at-a-binary-minimum.md#the-two-finite-settings).

Let $R$ be the lcm through $Y$. By the [exact price theorem, parts 2–3](the-exact-price-of-small-ordinary-counts-at-prescribed-powers.md#two-finite-minima), the minimum subject to (4) is $(1+o(1))S$. At any such pair the integer $a$ constructed in that proof is $R$. In particular for **all divisors** $b\mid R$,

~~~math
                  S_n(y^b)\le S_n(y)=(1+o(1))S.                       \tag{5}
~~~

This includes divisors larger than $k$, by [the descent at every divisor (7)](the-exact-price-of-small-ordinary-counts-at-prescribed-powers.md#the-exponents-giving-a-smaller-count). For any $q$ put $b=\gcd(q,R)$. Reading every $(q/b)$-th site, then concatenating, gives

~~~math
              r_q(y)\le(q/b) r_b(y)\ll q/(bk) .                      \tag{6}
~~~

We have $k\ll j^3$ by the [ordinary lower bound](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) and equality with the native minimum on these bands. Thus $Y\ge k^{1/4}$ eventually.

## Positive moments

Under either law the probability that an integer $d$ divides $q$ is at most $1/d$. For the Abel weights it is $(e^{1/k}-1)/(e^{d/k}-1)$. Discard indices divisible by a prime power $p^l>Y$ with $p\le Y$. Their total probability is $O(Y^{-1/2})$. For $p\le\sqrt Y$ use the least such power, costing less than $1/Y$ per prime. For $p>\sqrt Y$ sum $1/p^2$. Since $r_q\le\ln2$ the error is acceptable.

For the remaining indices, write $q=bt$ with $b=\gcd(q,R)$. Every prime of $t$ exceeds $Y$. At $t=1$ use (5), contributing $O_s(k^{-s})$. For $t>1$ and $Y\le X\le k^2$, the number of integers $1<t\le X$ supported on primes above $Y$ is $O(X/\ln Y)$. Indeed there are at most eight prime factors with multiplicities. Specify all but the last. For a given product $a$ of these, the last prime has at most $O(X/(a\ln Y))$ choices when $X/a\ge Y$ by the elementary prime bound. The sum of $1/a$ is bounded since $\sum_{Y<p\le k^2}1/p=O(1)$ over primes by partial summation.


For any $k\le X\le k^2$ use (6) and let $b$ range over all positive integers. For retained indices with $t>1$,

~~~math
        \sum_{\substack{q\le X\ {\rm retained}\\ t>1}}r_q(y)^s
                  \ll_s \sum_{b\le X/Y}
                     \frac{X}{b\ln Y}\left(\frac{X}{bk}\right)^s
                  \ll_s \frac{X^{1+s}}{k^s\ln k}.
~~~

Take $X=k$ for the uniform law. For the Abel law sum up to $k$ and then on $2^{l-1}k<q\le2^l k$ with the final interval truncated at $k^2$, using weights $O(e^{-2^{l-1}}/k)$ on the latter intervals. The remaining probability is $e^{-k}$. This proves (2).

## Inverse moments

We use the [integer counting limit (8)](abel-and-cesaro-averages-of-all-strides-at-the-full-bit-length.md#the-two-averages-of-divisors). Under either law the probability that every prime factor of $q$ is at most $B$ equals

~~~math
               \mathcal D(\ln k/\ln B)+o(1)
~~~

for $B=Y$ or $j$, since $k\to\infty$ and the ratios are bounded. This follows for varying ratios by taking convergent subsequences. Shifting the starting integer from two to one in that result changes probabilities by $O(1/k)$. The two choices give the same answer up to $o(1)$. Indeed $\mathcal D$ is continuous, is one through argument one, and $\ln(j/(\ln j)^2)\sim\ln j$. The positivity at three also follows from the integral formula there, or the identity

~~~math
                 u\mathcal D(u)=\int_{u-1}^u\mathcal D(v)\,dv
                                   \qquad (u\ge1).
~~~

For completeness differentiate the finite inclusion-exclusion integrals after changing variables to $x_i=ut_i$ with $x_i\ge1$ and sum at most $u$. In the boundary derivative of the term with $l$ variables multiply by $u=\sum_i x_i$. Each of the $l$ contributions cancels one denominator, leaving the integral in $l-1$ variables up to $u-1$. This gives $u\mathcal D'(u)=-\mathcal D(u-1)$ between integers. Continuity and the value at one give the identity, and a first zero contradicts the integral.

For the pair in (4), all but $O(Y^{-1/2})$ in probability of the integers supported on primes through $Y$ divide $R$. By (5) the normalized inverse rate on those indices is at least $1-o(1)$. This proves the lower bound in (3).

For the upper bound take any pair with $S_n(y)\le 11S/10$ and use the unit $\beta$ and integer $a$ from the [classification of smaller powers](the-exact-price-of-small-ordinary-counts-at-prescribed-powers.md#the-exponents-giving-a-smaller-count). Put $b=\gcd(q,a)$ and $t=q/b$. By the [divisor list (2)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md),

~~~math
             H(\beta^q)\ge (1-o(1))\rho\sqrt{t/2},
                   \qquad H(\beta^q)\le t H(\beta).
~~~

The lower bound uses the height comparison (3) in the classification note, and the upper uses $H(\beta^b)=H(\beta)$. Use its same mask estimate on the first $\min(n,\lceil k'n/q\rceil)$ sites of step $q$, where $k'\ge(10/11-o(1))k$. The native binary lower bound gives

~~~math
            \frac{\rho}{r_q(y)}
                 \ll (1+q/k)\left(\frac1{\sqrt t}+\frac1k\right) .    \tag{7}
~~~

Indeed the additive error per site is $O(k^{-4})$, negligible compared with $\min(H(\beta^q),(\ln2)/68)$.


The $s$-th moment of $1+q/k$ is bounded uniformly under either law by summing in intervals of length $k$. Thus indices with $t>\sqrt k$ contribute $o(1)$ to (3). For $t\le\sqrt k$ we have $H(\beta^q)\ll k^{-1/2}$. The order of $y^q$ is then at least $n$, since for $1\le i<n$ the log norm of $(\beta^q)^i-1$ is bounded by $(\deg\beta)\ln2+nH(\beta^q)=o(n)$. Hence $\rho/r_q(y)\le1$ by minimality.

To handle prime factors above $j$, restrict further to $t\le\min(\sqrt k,j)$. By (7) this discards another $o(1)$ in the mean. Now any prime above $j$ dividing $q$ must divide $a$. Since $a\le n=2^j$, the probability of any such prime is at most

~~~math
                    \sum_{\substack{p\mid a\\p>j}}\frac1p
                      \le\frac{\ln a}{j\ln j}=o(1).
~~~

This proves the upper bound in (3).

## When the positive moment estimate is sharp

If $k\ge C j$ for a sufficiently large absolute $C$, at **every** pair with $S_n(y)\le 11S/10$ we have

~~~math
                    \mathbb E r_q(y)^s\gg_s \frac1{\ln k}.            \tag{8}
~~~

Indeed by the elementary bounds for the prime counting function there are $\gg k/\ln k$ primes between $\eta k$ and $k$ for a sufficiently small fixed $\eta>0$. At most $(\ln n)/\ln(\eta k)$ can divide $a$, so at least half remain after choosing $C$. At each remaining prime the relative degree of $\beta$ over the field of $\beta^q$ is one by the divisibility in the stride factorization and $q\nmid a$. Thus $H(\beta^q)=qH(\beta)\gg1$ and the mask estimate used in (7) gives $r_q(y)\gg1$. Each such index has weight at least a constant times $1/k$.

## A sufficient lower bound with no fixed exponent

Fix any positive $s$ and any fixed $0<\delta\le 1/10$. Define the following quantity at each $n=2^j$ using only the bit length and ordinary subset counts,

~~~math
      B_j=\min_{p,y:\ S_n(y)\le(1+\delta)S}
             \frac{\ln(2k)}{k}\sum_{q=1}^{k} r_q(y)^s .               \tag{9}
~~~

If $k=0$ set $B_j=0$. It suffices for a positive gap to prove that $B_j$ tends to infinity **as the rate tends to zero**, along any set of indices with divergent sum of $1/j$. More precisely, it suffices to find such a set on which, for each $C>0$, every sufficiently large index with $\rho$ sufficiently small in terms of $C$ gives $B_j>C$. The average need only exceed $1/\ln(2k)$ by a factor tending to infinity, however slowly.

Indeed if the gap vanishes then $\rho\to0$ and (2) bounds $B_j$ on the complement of a set with finite reciprocal sum. The same implication holds for the infinite Abel mean with the same normalization. A bound for the exact minimizing pairs alone is already given by (1). Extending it even in the weakened form (9) to the specified neighborhood remains open.
