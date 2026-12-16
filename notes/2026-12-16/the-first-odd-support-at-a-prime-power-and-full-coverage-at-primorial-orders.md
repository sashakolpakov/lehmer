# The first odd support at a prime power and full coverage at primorial orders

Let $r=2u$ run through the primorials, and take $r\ge30$. Put $X=2^{r-1}$ and consider the primes $X<p<2X$ with $p\equiv1\pmod r$. At each such prime the original binary width $n=\lceil\log_2 p\rceil$ equals $r$. Let $x$ have multiplicative order $r$ in $\mathbb F_p^\times$. Write $Y_j(x)$ for the number of distinct binary sums on $1,x,\ldots,x^{j-1}$, $W$ for the first width with $Y_W=p$, and $J_q$ for the least power of a prime $q$ at which $Y_j$ is odd.

Put $\lambda_*=e^\gamma\ln2-\tfrac12=0.734545\ldots$, where $\gamma$ is Euler's constant. For a proportion tending to one **within the stated progression and dyad**, simultaneously for every generator of order $r$,

~~~math
     W=n(\ln n)^{\lambda_*+o(1)},\qquad
     \min_{q\ {\rm prime}}J_q=n(\ln n)^{\lambda_*+o(1)}.                \tag{1}
~~~

Each individual fixed prime $q$ satisfies the same formula for $J_q$. In particular $J_3/n\to\infty$, even though every generator in this family satisfies $\ln Y_n/n\ge1/5-o(1)$. Thus a linear bound for $J_3$ at every eligible multiplier and **every prime** is false. The corresponding assertion on a density-one set of all primes remains open. These progression primes form a relative-density-zero family among all primes. [Original-width positive rate and size of the progressions](original-width-binary-subset-sums-at-primorial-orders.md)

## Exactly which earlier support sizes are odd

For every fixed $0<\lambda<\lambda_*$ the following identity holds on a relative proportion $1-o(1)$ of the progression primes, at all generators and all the indicated lengths:

~~~math
        Y_j(x)\bmod2=\mathbf1_{u\mid j},
             \qquad 1\le j\le r\lfloor(\ln r)^\lambda\rfloor .           \tag{2}
~~~

Reflection of the binary support about half the sum of all the powers shows that $Y_j$ is odd precisely when some polynomial $\sum_{i<j} e_i T^i$, with every $e_i\in\{-1,1\}$, vanishes at the multiplier. This works both in the prime field and at a primitive complex $r$th root $\zeta$.

At $\zeta$ such a return occurs exactly when $u\mid j$. Indeed, divisibility over $\mathbb Z[T]$ by $\Phi_{2u}$ gives divisibility of $1+T+\cdots+T^{j-1}$ by $\overline{\Phi}_u$ over $\mathbb F_2$, since $\Phi_{2u}(T)=\Phi_u(-T)$. The integer $u>1$ is odd, so the roots of $\overline{\Phi}_u$ have exact order $u$. Hence $u\mid j$. Conversely $-\zeta$ has order $u$, and the alternating word of length $u$ vanishes. Concatenation gives every multiple. The same alternating word and its concatenations vanish at every primitive order-$r$ multiplier modulo every indicated prime.

For the reverse implication after reduction, fold the signed word modulo $T^r-1$. If $j\le r B$ then its folded coefficients have absolute value at most $B$. At $B=\lfloor(\ln r)^\lambda\rfloor$ the primorial norm bound excludes any new zero among **all** such vectors, at every generator, outside at most

~~~math
              X^{(e^{-\gamma}/2+e^{-\gamma}\lambda)/\ln2+o(1)}
~~~

primes. The exponent is strictly below one, while the progression has $(1+o(1))X/(\varphi(r)\ln X)$ primes by Siegel–Walfisz. This proves (2). Since $u$ has both 3 and 5 as divisors, no prime power is divisible by $u$. The lower bound for all $J_q$ in (1) follows simultaneously, including when $q$ depends on $p,x$. Moreover every prime in the progression satisfies the lower bound on $W$: at $rB$ even the native support has size $\exp[(e^{-\gamma}(1/2+\lambda)+o(1))r]<p$. Reduction cannot increase its size. [Signed-coefficient norm bound](original-width-binary-subset-sums-at-primorial-orders.md#the-first-signed-coefficient-bound-allowing-a-new-relation) · [Native digit-box count](the-first-binary-and-gaussian-thresholds-at-primorial-orders.md#counting-ordinary-values-before-reduction)

## From many distinct residues to the entire field

Fix $\lambda>\lambda_*$ and take $B=\lceil(\ln r)^\lambda\rceil$. Use the set $A_B$ of distinct values at $\zeta$ of polynomials with $r$ digits from $0$ through $B$. The native asymptotic just cited gives $|A_B|\ge X^{1+\eta}$ for a constant $\eta>0$ depending on $\lambda$ and all large $r$. Its modular image at $x$ is precisely the width-$rB$ binary support, since the powers repeat every $r$ positions.

Give each element of $A_B$ equal probability, and write $c_{p,x}$ for the probability that two independent such values have equal reductions at $x$. For a pair of different algebraic values their difference $\beta$ has nonzero integer norm of absolute value at most $(rB)^d$, where $d=\varphi(r)$. At a splitting prime $p\equiv1\pmod r$ each primitive generator at which the difference vanishes accounts for a different degree-one prime ideal of $\mathbb Q(\zeta)$ above $p$. Averaging over the pair and counting its prime-ideal divisors yields

~~~math
  \sum_{\substack{X<p<2X\\p\equiv1\pmod r}}
        \sum_{\operatorname{ord}_p(x)=r} (c_{p,x}-|A_B|^{-1})
        \le \frac{d\ln(rB)}{\ln X}.                                   \tag{3}
~~~

Each summand is nonnegative. By the size of the progression, the mean over its primes of $\sum_x c_{p,x}$ is at most $d/|A_B|+O(d^2\ln(rB)/X)$. Thus outside relative proportion $o(1)$ every generator satisfies $c_{p,x}\le r^4/X$. Cauchy–Schwarz gives $Y_{rB}(x)\ge X/r^4$. In particular, $D=\ln(p/Y_{rB}(x))=O(\ln r)$.

To pass to full coverage put $m=rB$ and let $k$ be the maximal number of sites in this prefix having all binary sums distinct. Their powers form a maximal dissociated set: each other site is a signed sum of these $k$ powers, by failure of dissociation when it is adjoined. Hence $Y_m\le(2m+1)^k$ and $k\gg r/\ln r$. In particular $D=O(\ln(2+k))$. The sparse-scalar support amplification theorem then gives full coverage by width $O(m)$, with an absolute multiplicative constant for this bound on $D/\ln(2+k)$. If $D=0$, coverage has already occurred. This proves the upper bound on $W$ in (1) by sending $\lambda$ down to $\lambda_*$. The proof uses the count of *distinct* native values in (3); the fair binary word can assign different probabilities to these values. [Sparse-scalar full-coverage theorem, equation (1)](../2026-12-09/how-sparse-power-sums-amplify-the-last-part-of-binary-support-growth.md)

Once the support is full its cardinality remains the odd number $p$. Thus $J_q<q W$ for every prime $q$. Combining with (2) proves (1), the fixed-$q$ formula, and the bounds uniform in $q$

~~~math
          n(\ln n)^{\lambda_*-o(1)}
                 \le J_q < q\,n(\ln n)^{\lambda_*+o(1)} .
~~~

The first length where the observed parity differs from $\mathbf1_{u\mid j}$ also has this exponent: (2) supplies its lower bound, and one of $W,W+1$ is not divisible by $u$. All exponent statements can be made on a single family of relative proportion $1-o(1)$ by taking successively slower diagonal limits of fixed upper and lower exponents. For each fixed odd $q$, $J_q$ is also the exact least modular level of the Lambert section formed from the even-cardinality indicators. [Exact conductor of the ordinary support-parity section](the-least-modular-level-detected-by-the-parity-of-ordinary-binary-supports.md#the-exact-section-from-the-support-counts)
