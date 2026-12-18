# The least ordinary binary support at a prescribed order ratio

Let $`X=2^{n-1}`$. At a prime $`X\lt p\lt2X`$, take a multiplier $`x`$ of order $`r`$. On the first $`m`$ powers $`1,x,\ldots,x^{m-1}`$ take independent fair bits. Denote the logarithm of the number of distinct sums by $`H_0(m,x)`$ and minus the logarithm of the probability that two independent sums agree by $`H_2(m,x)`$. At $`q=1`$ take Shannon entropy. For $`1<q<2`$ use the Rényi entropy $`H_q=(1-q)^{-1}\ln\sum_a\Pr(W=a)^q`$ of the same sum $`W`$. The corresponding quantities at a primitive complex root $`\zeta_r`$ use the same ordinary binary digits.

Write $`h_q(u)`$ for the limit of $`H_q(\lfloor uQ\rfloor,\zeta_Q)/Q`$ as $`Q`$ runs through the primorials. These continuous functions satisfy $`h_q(u)\to b=e^{-\gamma}/2`$ as $`u\to\infty`$ and $`h_q(u)/u\to\ln2`$ as $`u\downarrow0`$. Here $`\gamma`$ is Euler's constant. [Existence of the native profiles and their endpoint limits](../2026-12-16/original-width-binary-subset-sums-at-primorial-orders.md#the-native-profiles)

**Theorem.** In each dyad one can remove $`O(Xe^{-(\ln n)^2})`$ primes so that for every fixed $`\lambda,v>0`$ and $`q\in\{0\}\cup[1,2]`$,

~~~math
 \lim_{n\to\infty}
 \ \min_{\substack{X\lt p\lt2X,\ p\ {\rm retained}
         \\ x\in\mathbb F_p^\times,\ \lambda n\le {\rm ord}_p(x)\le\lambda n+\sqrt n}}
 \frac{H_q(\lfloor vn\rfloor,x)}{n}
             =\min\{\ln2,\lambda h_q(v/\lambda)\}.
~~~

The same retained primes work for all fixed $`\lambda,v`$. The order realizing the upper bound can be prescribed in advance in every dyad. Every generator of this order at every retained prime in its progression attains the limiting rate. In particular $`v=\lambda=1`$ gives the sharp ordinary support exponent $`h_0(1)\ge1/5`$ on this interval of orders.

There is a transition for reaching $`p^{1-o(1)}`$ distinct sums in a fixed multiple of the binary width. If $`\lambda>2e^\gamma\ln2`$, some fixed $`v`$ suffices for every retained mark from order $`\lambda n`$ up to any prescribed cap $`R_n=e^{o(n)}`$, choosing the common exceptional set for that cap. If $`\lambda<2e^\gamma\ln2`$, for each fixed $`v`$ there are retained marks in every sufficiently large dyad with at most $`p^{\lambda b/\ln2+o(1)}`$ sums. The same transition holds for the reciprocal collision probability. At equality one can approach the full exponent arbitrarily closely by increasing $`v`$. These statements concern the exponent of the count. Full coverage of the field requires further information.

## A lower bound at every complex order

For every integer $`r\ge1`$ linearly interpolate the values

~~~math
        f_{q,r}(m/r)=H_q(m,\zeta_r)/r,\qquad m=0,1,\ldots .
~~~

When $`r\mid R`$, write $`R=ar`$ and decompose any prefix at $`\zeta_R`$ into its $`a`$ residue classes of positions modulo $`a`$. Within each class the multiplier is $`\zeta_R^a`$, which has order $`r`$. Its entropy is unchanged by replacing it with $`\zeta_r`$ by Galois conjugacy. At prefix length $`ak+l`$, where $`0\le l<a`$, there are $`l`$ independent sums of width $`k+1`$ and $`a-l`$ of width $`k`$. Adding the scaled sums coarsens their independent tuple. This gives $`f_{q,R}\le f_{q,r}`$ on the fine grid and hence everywhere by interpolation. If $`\varphi(R)/\varphi(r)=a`$, the elements $`1,\zeta_R,\ldots,\zeta_R^{a-1}`$ form a basis over $`\mathbb Q(\zeta_R^a)`$. The sum then determines the tuple and equality holds.

For fixed $`r`$ and a primorial $`Q`$ containing all its prime divisors, put $`R={\rm lcm}(r,Q)`$. This introduces no new prime factors over $`Q`$, so $`\varphi(R)/\varphi(Q)=R/Q`$. Consequently $`f_{q,Q}=f_{q,R}\le f_{q,r}`$. Passing to the primorial limit gives the finite inequality

~~~math
                   H_q(m,\zeta_r)\ \ge\ r h_q(m/r)
~~~

at every order and every prefix. Conversely $`f_{q,r}\le f_{q,Q}`$ whenever $`Q\mid r`$. Along any sequence of orders eventually divisible by every fixed prime, the interpolants therefore converge to $`h_q`$ uniformly on compact intervals. The convergence of the upper bounds is uniform there because the primorial interpolants have common Lipschitz constant $`\ln2`$.

## Reduction modulo a prime, including counts larger than the field

More generally fix integer caps $`R_n,L_n\ge2`$ with $`\ln(R_nL_n)=o(n)`$. Put

~~~math
          D_n=(\ln n)^2+2\ln R_n+2\ln(2L_n).
~~~

Outside $`O(Xe^{-(\ln n)^2})`$ primes one has, simultaneously at all orders $`r\le R_n`$, generators of that order, and prefixes $`1\le m\le L_n`$,

~~~math
 0\le \min\{\ln p,H_q(m,\zeta_r)\}-H_q(m,x)\le D_n+C_q .
~~~

Here one can take $`C_0=\ln3`$ and $`C_q=\ln2+(\ln2)/(q-1)`$ for $`1<q\le2`$.

Let $`A`$ be the set of native endpoints at width $`m`$. Choose one binary word for each element. For a pair of distinct elements, the difference of the representative polynomials gives a nonzero algebraic integer at $`\zeta_r`$ whose conjugates have modulus at most $`2m`$. Every prime where this pair merges at some mark of order $`r`$ divides its nonzero norm. This costs at most $`\varphi(r)\ln(2m)/\ln X`$ primes. Native equality itself persists at every mark by divisibility by the monic polynomial $`\Phi_r`$. [Cyclotomic norm count](../../research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md#transfer-to-prime-cycles)

Use two probability laws on $`A`$. One gives equal mass to each distinct endpoint. The other comes from the fair bits. For either law $`\nu`$, write $`C(\nu)=\sum_a\nu(a)^2`$ and let $`\nu_x`$ denote its reduction. The excess $`C(\nu_x)-C(\nu)`$ counts the probabilities of pairs of distinct endpoints that merged. Summing its maximum over the marks at each prime, with an empty maximum set to zero, costs at most $`\varphi(r)\ln(2m)/\ln X`$ in the whole dyad, since the ordered pair weights sum to at most one. Sum over both laws, widths and orders. Removing every prime where any excess exceeds $`\eta=e^{D_n}/X`$ costs at most

~~~math
          \frac{2X L_n R_n^2\ln(2L_n)}{e^{D_n}\ln X}
                 \ll Xe^{-(\ln n)^2}.
~~~

For the uniform endpoint law the reduced collision probability is at most $`e^{-H_0(m,\zeta_r)}+\eta`$. Its reciprocal is a lower bound on the number of distinct reduced endpoints by Cauchy–Schwarz. This proves the estimate for $`q=0`$ since $`p<2X`$.

For the fair law, let $`p_i`$ be the mass of native endpoint $`i`$ and $`P_i`$ the entire mass of its reduced fiber. Then $`\sum_i p_i(P_i-p_i)\le\eta`$. For $`u=q-1\in(0,1]`$, subadditivity of the $`u`$th power, followed by Jensen's inequality for the weights $`p_i`$, gives

~~~math
      \sum_i p_iP_i^u
          \le\sum_i p_i^{1+u}
              +\left(\sum_i p_i(P_i-p_i)\right)^u .
~~~

The left side is the $`q`$th power sum of the reduced law. Taking logarithms proves the stated lower bound. The upper bounds follow from reduction and the field size.

## Shannon entropy for the same primes

The fair law also satisfies $`H_1(m,x)=\min(\ln p,H_1(m,\zeta_r))+o(n)`$ uniformly over both caps, after increasing the constant in the exceptional count. Use a third native law in the same pair count. Write $`\mu`$ for the native fair law, $`I=-\ln\mu(W)`$ for the information at its random endpoint and $`H=\mathbb E I`$. The variance bound $`\mathrm{Var}(I)\le2H`$ holds for every sum of independent fair binary choices in an abelian group. [Information variance bound and proof](varentropy-and-support-size-for-sums-of-independent-binary-choices.md)

Condition on $`I\ge H-n^{-1/4}\max(H,n)`$, an event of probability $`\theta\ge1-2/\sqrt n`$ by Chebyshev's inequality. Its normalized conditional law is the third law. Its largest atom is at most $`\exp(-H+n^{-1/4}\max(H,n))/\theta`$. At every retained mark the reduced conditional collision probability is at most this quantity plus $`\eta`$. When $`H\le2n`$, the information cutoff loses at most $`2n^{3/4}`$ from $`H`$. For $`H>2n`$ the cutoff already exceeds $`\ln(2X)`$ at large $`n`$. The reduced conditional collision entropy is therefore at least $`\min(\ln p,H)-O(D_n+n^{3/4})`$ uniformly. By concavity of Shannon entropy the reduced fair law has entropy at least $`\theta`$ times that lower bound. This proves the assertion since $`\ln p=O(n)`$.

## Attaining the bound in every dyad

Take $`R_n=L_n=n^2`$ for the narrow band in the theorem. The lower bound at complex roots and the reduction estimate give the required lower limit uniformly when $`r=\lambda n+O(\sqrt n)`$ and $`m=\lfloor vn\rfloor`$. Let $`Q_n`$ be the largest primorial at most $`\sqrt n`$ and prescribe the order

~~~math
           r_n=Q_n\left\lceil\lambda n/Q_n\right\rceil .
~~~

Then $`\lambda n\le r_n\le\lambda n+\sqrt n`$ and $`Q_n\to\infty`$. The complex-order comparison gives $`H_q(m,\zeta_{r_n})/n\to\lambda h_q(v/\lambda)`$. Uniform prime distribution for moduli of size $`O_\lambda(\ln X)`$ gives asymptotically $`X/(\varphi(r_n)\ln X)`$ primes in the dyad congruent to one modulo $`r_n`$. The removed primes are a vanishing fraction even in this progression. Retained primes supplying the prescribed order therefore exist in every sufficiently large dyad. The native upper bound and field size cap give the matching upper limit. [Siegel–Walfisz theorem](https://mathworld.wolfram.com/Siegel-WalfiszTheorem.html)

For any subexponential order cap with $`R_n/n\to\infty`$, the least normalized entropy on the wider interval $`\lambda n\le r\le R_n`$ has limit

~~~math
              \min\left\{\ln2,\ \inf_{s\ge\lambda}s h_q(v/s)\right\}.
~~~

For the lower bound use the finite comparison at $`s=r/n`$. Rounding $`vn`$ changes the estimate by at most $`\ln2`$ by the common Lipschitz bound. The narrow bands for each fixed $`s\ge\lambda`$ give the reverse inequality.

If $`\lambda b>\ln2`$, choose $`U`$ with $`\lambda h_q(U)>\ln2`$. When $`s\le v/U`$, monotonicity gives $`s h_q(v/s)\ge\lambda h_q(U)`$. For $`s>v/U`$ the same expression is at least $`v\inf_{0<u\le U}h_q(u)/u`$. The infimum is positive by continuity, monotonicity and the limit $`\ln2`$ at zero, so a sufficiently large fixed $`v`$ works. One may use the choice for $`q=2`$ for the entire range of entropies in the theorem. Below the threshold use $`h_q\le b`$ on the narrow band realizing the minimum there. At equality the same two-range argument gives a lower exponent arbitrarily close to $`\ln2`$ as $`v`$ increases.

The unrestricted problem still asks for an absolute positive exponent at every prime and every order $`r\ge n`$ at the original width $`m=n`$. The reduction estimate permits exceptional primes and has a vanishing normalized error for the stated subexponential caps.
