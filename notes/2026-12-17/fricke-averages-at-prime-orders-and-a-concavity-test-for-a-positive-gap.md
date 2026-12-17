# Fricke averages at prime orders and a concavity test for a positive gap

Fix $`\lambda>1`$. At width $`m`$ take the minimum $`G_m`$ of $`2^{\deg P}\|P^{[m]}\|_1`$ over monic minimal polynomials of nontorsion algebraic units. Here $`P^{[m]}`$ raises every root to the $`m`$th power with multiplicity, and the norm sums absolute coefficients. Use the odd indices at which the score reaches the threshold,

~~~math
 S_\lambda=\{m\ge1:m\ {\rm odd},\ G_m\ge\lambda^m\},\qquad
 V_\lambda(q)=q^{-1}\prod_{m\in S_\lambda}(1-q^m)^{24}.
~~~

For each odd prime $`r`$, set $`w=2\pi/\sqrt2`$, $`\zeta_r=\exp(2\pi i/r)`$, and take the unnormalized real sum

~~~math
 B_r=\sum_{a=1}^{r-1}\log\left|V_\lambda(\zeta_r^a e^{-w/r})\right|.
~~~

The following two alternatives are exact.

1. If every nontorsion unit has measure at least $`\lambda`$, then $`B_r=(r-1)6\log2`$ at **every** odd prime.
2. If some nontorsion unit has measure below $`\lambda`$, then $`S_\lambda`$ is finite. At all sufficiently large odd primes the numbers $`B_r`$ are the restriction of one strictly concave real function of $`r`$. In addition $`B_r=24|S_\lambda|\log r+O_{S_\lambda}(1)`$.

Consequently it suffices for a positive measure gap to prove the following sign condition at one fixed $`\lambda>1`$. At arbitrarily large odd primes $`r<s<t`$, establish

~~~math
                    \frac{B_t-B_s}{t-s}\ \ge\ \frac{B_s-B_r}{s-r}.       \tag{1}
~~~

Here the smallest prime in the triple must become arbitrarily large. There is no required curvature margin, and the threshold, averaging height and prime sums use no unknown first-omission index. Another sufficient estimate is that $`B_r/\log r`$ is unbounded above along odd primes. Neither estimate is known for the unrestricted minima at any fixed $`\lambda>1`$. [Earlier CM-orbit tests](../2026-12-16/the-first-drop-product-on-a-complex-multiplication-orbit.md)

## Proof

For each competitor of degree $`d`$ and Mahler measure $`\mu`$, its score lies between $`2^d\mu^m`$ and $`4^d\mu^m`$. The lower bound follows from Jensen's formula and the upper bound from the coefficient one-norm of each linear factor. Thus if every $`\mu\ge\lambda`$ all odd indices belong to $`S_\lambda`$. One $`\mu<\lambda`$ forces every sufficiently large index out of $`S_\lambda`$. These are statements about the actual minimum, with no degree cutoff.

For all odd indices the product is the modular unit $`V_0(e^{2\pi i z})=\Delta(z)/\Delta(2z)`$, where $`\Delta=\eta^{24}`$. Write $`f_0(v)=\log V_0(e^{-v})`$ for $`v>0`$. Modular inversion of the discriminant gives

~~~math
             f_0(v)+f_0(w^2/v)=12\log2,\qquad f_0(w)=6\log2.
~~~

For $`q=e^{-w/r}`$ multiply the $`r`$ twists including $`a=0`$. If $`r\nmid m`$ the factors for the part $`m`$ multiply to $`1-q^{mr}`$. If $`r\mid m`$ they multiply to $`(1-q^m)^r`$. Since an odd prime preserves the odd indices under multiplication, the product of the moduli of the full functions is $`V_0(q^r)^{r+1}/V_0(q^{r^2})`$. Removing the untwisted term gives exactly

~~~math
       B_r=(r+1)f_0(w)-f_0(rw)-f_0(w/r)=(r-1)6\log2 .
~~~

This calculation uses both reciprocal heights. Keeping only the leading term at either cusp loses the exact equality. [Dedekind eta transformation](https://dlmf.nist.gov/23.18.E5)

In the finite branch put $`S=S_\lambda`$ and $`f(v)=\log V_\lambda(e^{-v})`$. At primes exceeding every member of $`S`$, all part sizes are prime to $`r`$ and the full twist product has modulus $`V_\lambda(e^{-w})`$. Hence $`B_r=f(w)-f(w/r)`$. For real $`x>0`$ the same expression is

~~~math
 w(1-1/x)+24\sum_{m\in S}
       \big[\log(1-e^{-mw})-\log(1-e^{-mw/x})\big].
~~~

The leading monomial gives a strictly concave term. For $`A>0`$ put $`g(x)=-\log(1-e^{-A/x})`$ and $`v=A/x`$. Direct differentiation gives

~~~math
 g''(x)=\frac{A}{x^3(e^v-1)}
               \left(\frac{v}{1-e^{-v}}-2\right).
~~~

The bracket is negative for $`0<v\le1`$, since $`v/(1-e^{-v})`$ is increasing and $`1/(1-e^{-1})<2`$. Thus the displayed extension is strictly concave for $`x>w\max(S\cup\{1\})`$, including when $`S`$ is empty. Each retained part contributes $`24\log x+O_m(1)`$ as $`x\to\infty`$. This proves both claims of the finite branch and the sign test.

The same calculation uses level 31 for the sharp benchmark by replacing the odd-index selector with $`S=\{m:G_{64m^6}/1024\ {\rm is\ odd}\}`$, the initial monomial with $`q^{-30}`$, $`w`$ with $`2\pi/\sqrt{31}`$, and omitting the prime 31. Exact linearity then has slope $`6\log31`$. An independent source of (1) from the minimizing polynomials would settle the corresponding threshold.

## The same averages in the original coefficients

Write $`Z_k=\sum_{m\mid k,\ m\in S_\lambda}m`$. At every odd prime one has the absolutely convergent expression

~~~math
 B_r=(r-1)w/r
       +24\sum_{k\ge1}\frac{Z_k}{k}e^{-wk/r}
       -24\sum_{j\ge1}\frac{Z_{rj}}j e^{-wj}.
~~~

To obtain it expand the logarithm of each Euler factor and use $`\sum_{a=1}^{r-1}\zeta_r^{ak}=r\mathbf1_{r\mid k}-1`$. The ordinary circle integral of the log modulus, divided by $`2\pi`$ in angle measure, is just $`w/r`$ at the same radius in both cases. It discards every positive Fourier mode. The discrete average retains the multiples of $`r`$, and the displayed expression makes the concavity question a statement solely about divisor sums of the actual threshold scores.
