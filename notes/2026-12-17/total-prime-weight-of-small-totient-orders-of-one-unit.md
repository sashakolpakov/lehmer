# Total prime weight of small-totient orders of one unit

Fix $`K>0`$. Let $`P`$ be the monic minimal polynomial of a nontorsion algebraic unit, of degree $`d`$ and logarithmic Mahler measure $`0<H\le\min(1,(\ln2)/(4K))`$. At every prime $`p`$ put $`n=\lceil\log_2 p\rceil`$ and retain each distinct root $`x`$ of $`P`$ in $`\mathbb F_p`$ whose order $`r`$ satisfies $`\varphi(r)\le Kn`$. Then over **all primes and all these roots**

~~~math
                  \sum_{(p,x)}\ln p\ \ll_K\ d\,[\ln(3d)]^2.                 \tag{1}
~~~

In particular there are $`O_K((\ln(3d))^2)`$ such pairs with $`\ln p\ge d`$. The result requires no short signed relation at $`x`$, and includes all $`r<n`$ as well. For the ordinary subset sums at eligible orders $`r\ge n`$, a bound $`\ln p\ll_K d`$ on each retained pair, uniform as $`H\to0`$, would suffice to prove positive exponential growth throughout $`\varphi(r)\le Kn`$. Indeed, a sequence with $`n^{-1}\ln Y_n(x)\to0`$ supplies units with $`H\to0`$ and $`d/n\to0`$. For this implication only the individual prime bound is needed. Formula (1) still allows an individual prime of log size $`d(\ln d)^2`$. [The all-prime inverse estimate for the ordinary support](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width) · [Known positive result under an additional short relation](../2026-12-16/sieving-cyclotomic-relations-at-the-original-binary-width.md)

## Bounding the possible orders

Write $`R_r=|\mathop{\mathrm{Res}}(P,\Phi_r)|`$. This positive integer is divisible by $`p`$ whenever a retained root has order $`r`$. Since $`n\le2\ln p/\ln2`$,
$`\ln p\ge c_K\varphi(r)`$ with $`c_K=(\ln2)/(2K)`$. Evaluation at the conjugates gives

~~~math
 c_K\varphi(r)\le\ln R_r
       \le H\varphi(r)+d\ln\|\Phi_r\|_1 .
~~~

There is an absolute constant $`C`$ with $`\ln\|\Phi_r\|_1\le C r^{1/4}`$. For $`r\ge2`$, evaluate the Möbius product for $`\Phi_r`$ on the circle $`|Z|=e^{-1/r}`$. Each of the $`2^{\omega(r)}`$ nontrivial factors $`1-Z^j`$ has modulus between $`1-e^{-1/r}`$ and $`2`$. Cauchy's coefficient estimate, multiplied by the number of coefficients, gives $`\ln\|\Phi_r\|_1\ll 2^{\omega(r)}\ln(2r)`$. Since $`\omega(r)!\le r`$, this is $`O(r^{1/4})`$ after increasing the absolute constant. The case $`r=1`$ follows directly. Moreover $`\varphi(r)\gg r^{3/4}`$ because $`r/\varphi(r)\le1+\log_2 r`$, by ordering the distinct prime divisors. Thus $`H\le c_K/2`$ implies $`r\ll_K d^2`$. There are only finitely many retained orders, and only finitely many primes for each, since $`R_r\ne0`$.

## Gathering all distinct orders before estimating a resultant

Let $`S`$ be the set of retained orders, $`N=\sum_{r\in S}\varphi(r)`$ and $`A=\sum_{(p,x)}\ln p`$. Choosing one retained pair per order gives $`N\le A/c_K`$. At each $`p`$ and $`r\in S`$, if $`t`$ distinct roots are retained there, evaluation on them gives a quotient of dimension $`t`$ of the cokernel of multiplication by $`P`$ on $`\mathbb F_p[X]/(\Phi_r)`$. The Smith invariants of the integral matrix therefore give $`p^t\mid R_r`$. Consequently

~~~math
                           A\le \sum_{r\in S}\ln R_r .
~~~

The one-sided subset estimate applies to any squarefree product of distinct cyclotomic polynomials. With $`T=\max(1,\max_{r\in S}\varphi(r))\ll_K d^2`$ it gives

~~~math
 \sum_{r\in S}\ln R_r\le H N+C\sqrt{dN}\ln(3d(T+1))
                    \le H N+C_K\sqrt{dN}\ln(3d).
~~~

The empty set has zero weight. Otherwise substitute $`N\le A/c_K`$ and $`H\le c_K/2`$. This gives $`A/2\le C'_K\sqrt{dA}\ln(3d)`$ and proves (1). Distinct roots above the same prime have each paid their full logarithmic weight. [One-sided estimate (4) for every subset of orders](../../research/lehmer-mahler-measure/the-median-cyclotomic-resultant-at-the-degree-of-the-input.md#a-bound-uniform-over-subsets-of-orders)

## Where the full cyclotomic norm can overestimate the prime of interest

A bound based only on small measure and $`d=o(\varphi(r))`$ cannot force the full log resultant to be $`o(\varphi(r))`$ for squarefree reciprocal polynomials. Let $`r=\prod_{\ell\le z}\ell`$ be primorial, $`u=z\exp(-\sqrt{\ln z})`$, and let $`A_z`$ be the product of $`\Phi_{r/\ell}`$ over primes $`u<\ell\le z`$. Then $`M(A_z)=1`$, and the cyclotomic resultant formula gives

~~~math
 \frac{\deg A_z}{\varphi(r)}=\sum_{u<\ell\le z}\frac1{\ell-1}
                       \sim \frac1{\sqrt{\ln z}},\qquad
 \frac{\ln|\mathop{\mathrm{Res}}(A_z,\Phi_r)|}{\varphi(r)}
       =\sum_{u<\ell\le z}\frac{\ln\ell}{\ell-1}\sim\sqrt{\ln z}.
~~~

Indeed Mertens' estimate gives $`\sum_{\ell\le v}(\ln\ell)/(\ell-1)=\ln v+O(1)`$. Also $`\ln\ell\sim\ln z`$ uniformly on this band. Every factor of the resultant above divides $`r`$. More generally, if a product of cyclotomic polynomials has degree strictly less than $`\varphi(r)`$, its resultant with $`\Phi_r`$ has no prime divisor away from $`r`$. Otherwise the cyclotomic resultant formula would require one of its conductors to equal $`r p^a`$ for a prime $`p\nmid r`$ and $`a\ge1`$, whose totient is at least $`\varphi(r)`$. The actual marked prime always satisfies $`p\equiv1\pmod r`$ and survives removal of the part supported on primes dividing $`r`$. The example concerns reducible cyclotomic inputs and supplies no counterexample to positive ordinary growth. [Cyclotomic resultant formula](https://publi.math.unideb.hu/load_doc.php?p=348&t=pap) · [Mertens' first theorem](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/)
