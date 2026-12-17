# Testing the first drop against one level-two Eisenstein series

Let $`P`$ range over minimal polynomials of nontorsion algebraic units. Write $`P^{[m]}`$ for the monic polynomial with all roots raised to the $`m`$th power with multiplicity, and $`\|\cdot\|_1`$ for the sum of absolute coefficients. The log scores and their Lambert series are

~~~math
 g_m=\min_P\ln(2^{\deg P}\|P^{[m]}\|_1),\qquad
 B(q)=\sum_{m\ge1}g_m\frac{q^m}{1+q^m}.
~~~

The reference series $`E(q)=\sum_{m\ge1}mq^m/(1+q^m)`$ has coefficient $`e_n=\sigma_1(n_{\rm odd})`$, where $`n_{\rm odd}`$ is the largest odd divisor of $`n`$. Adding $`1/24`$ gives the weight-two Eisenstein series $`(2E_2(2z)-E_2(z))/24`$ on $`\Gamma_0(2)`$, with $`q=e^{2\pi iz}`$. The operator $`U_2`$ takes the coefficient at $`2n`$ to index $`n`$, so $`U_2 E=E`$. [Weight-two Eisenstein series](https://wstein.org/books/modform/modform/eisenstein.html)

## A single average separates the outcomes

Put $`F=(I-U_2)B`$ and $`C(q)=\sum_{m\ge1}q^m/(1-q^{2m})`$. For $`r=\exp(-1/(2X))`$ define the normalized average

~~~math
 {\cal A}_X(F)=
 \frac{\displaystyle\int_0^1 F(r e^{2\pi i x})\,\overline{E(r e^{2\pi i x})}\,dx}
      {\displaystyle\int_0^1 C(r e^{2\pi i x})\,\overline{E(r e^{2\pi i x})}\,dx}.
~~~

The limit exists in the extended reals. If the degree-ten Lehmer polynomial attains the least measure, the limit belongs to $`[11\ln2,16\ln2)`$. If any nontorsion unit has smaller measure, the limit is at least $`56\ln2`$. If the infimum is unattained, the limit is $`+\infty`$. Thus a finite upper bound along an unbounded sequence would prove attainment and a positive gap. A limit inferior strictly below $`56\ln2`$ would exclude a first drop. Both upper estimates for the unrestricted scores remain open.

The same limits hold after adding any fixed holomorphic weight-two cusp form on $`\Gamma_0(N)`$ of trivial character to $`F`$, at any fixed level $`N`$. Its contribution to the numerator is $`O_{f,\epsilon}(X^{3/2+\epsilon})`$, while the denominator grows as a positive constant times $`X^2\ln X`$.

## Positivity and the exact limiting measure

Write $`C_u(q)=\sum_{m\ge1}u_m q^m/(1-q^{2m})`$ and denote its unnormalized numerator by $`S_u(X)`$. Expansion of the Lambert series gives $`F=C_u`$ for $`u_m=2g_m-g_{2m}`$. Testing a degree-$`d_m`$ winner at twice its width gives $`u_m\ge d_m\ln2`$ by multiplying its powered polynomial by its reflection. Fourier orthogonality gives the positive weighted sum

~~~math
 S_u(X)=\sum_{\substack{m,\ell\ge1\\\ell\ {\rm odd}}}
          u_m\,\sigma_1((m\ell)_{\rm odd})\,e^{-m\ell/X}.
~~~

Suppose first that $`u_m`$ is bounded and, for every $`t\ge1`$, $`u_{t(2j+1)}`$ has Cesàro mean $`\mu_t`$ over $`j\ge0`$. Write $`w(t)=\prod_{p\mid t,\ p\ {\rm odd}}(1-1/p)`$. Then

~~~math
 \lim_{X\to\infty}\frac{S_u(X)}{S_1(X)}
   =\frac{\sum_{t\ge1}w(t)\mu_t/t^2}{\sum_{t\ge1}w(t)/t^2},
 \qquad
 S_1(X)\sim
 \frac14\left(\sum_{v\ge1,\ v\ {\rm odd}}\frac1{v^2}\right)
         \left(\sum_{t\ge1}\frac{w(t)}{t^2}\right)X^2\ln X .
 \tag{1}
~~~

To prove this, expand the divisor sum and call its odd divisor $`d`$. Set $`b=\gcd(d,m)`$, $`d=be`$, $`m=bt`$. Then $`\gcd(e,t)=1`$ and $`\ell=ev`$ with $`b,e,v`$ all odd. The resulting inner sum for fixed $`t,v`$, at $`Y=X/(tv)`$, is

~~~math
 \sum_{\substack{b,e\ge1\ {\rm odd}\\\gcd(e,t)=1}}be\,u_{bt}\exp(-be/Y).
~~~

The odd integers coprime to $`t`$ have density $`w(t)/2`$ with counting error $`O_t(1)`$ by periodicity. Partial summation gives $`\sum_{e\ {\rm odd},\,\gcd(e,t)=1}e\exp(-e/z)=(w(t)/2)z^2+O_t(z)`$ for $`z\ge1`$. Summing this estimate over $`b\le Y`$ gives main term $`(w(t)/2)Y^2\sum_{b\le Y,\ b\ {\rm odd}}u_{bt}/b`$ and error $`O_{t,u}(Y^2)`$. The harmonic sum is $`(\mu_t/2)\ln Y+o(\ln Y)`$. The tail $`b>Y`$ costs $`O_u(Y^2)`$ for $`Y\ge1`$ by exponential decay.

For dominated convergence, the absolute inner sum is bounded uniformly in $`t,v`$ by $`O_u(Y^2\ln(2+Y))`$. The same split at $`b=Y`$ without the coprimality condition proves this for $`Y\ge1`$. For $`Y<1`$, use $`\sum_{b,e\ge1}be\exp(-be/Y)=O(\exp(-1/Y))`$. After normalization by $`X^2\ln X`$ the majorant is summable over $`t,v`$. This proves (1). A finitely supported sequence has all progression means zero. If $`u_m\to+\infty`$ and $`u_m\ge0`$, comparison with any constant outside a finite prefix therefore gives divergence.

If a unit attains the infimum, $`u_m`$ is bounded and differs by an exponentially decaying error from a continuous function evaluated on powers of a point in a compact torus. Each odd progression has a mean by equidistribution on its orbit closure. For the degree-ten benchmark the torus is connected and every such progression has the same mean. Its four-dimensional torus integral lies between $`11\ln2`$ and $`16\ln2`$ with a strict upper endpoint. Thus the weights in (1) preserve the exact benchmark mean. [Finite family of winners and benchmark integral](a-real-cusp-value-of-the-hecke-difference-at-the-first-drop.md#the-degree-ten-value)

If the infimum is unattained, bounded-degree finiteness and $`g_m/m\to\inf_P\ln M(P)`$ imply $`d_m\to\infty`$. If some unit beats the benchmark, testing that unit forces all sufficiently late winners to have measure below the benchmark. Such winners have $`d_m\ge56`$ by the census through degree 54 and the gap for nonreciprocal polynomials. Positivity and the finite-prefix conclusion give the two remaining assertions. [Degree comparison](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md) · [Mossinghoff, Rhin and Wu](https://www.tandfonline.com/doi/abs/10.1080/10586458.2008.10128872)

## Why a fixed cusp form disappears

By newform decomposition it suffices to take a dilation $`f(kz)`$ of a normalized weight-two newform $`f(z)=\sum a_nq^n`$ of trivial character. For $`k=1`$ consider $`D(s)=\sum a_n e_n n^{-s}`$, initially far to the right. Away from primes dividing $`2N`$ its Euler product is that of

~~~math
 \frac{L(f,s)L(f,s-1)}{\zeta(2s-2)} .
~~~

Indeed the two local parameters multiply to $`p`$, and multiplying the Hecke coefficients at $`p^j`$ by $`1+p+\cdots+p^j`$ gives the numerator $`1-p^{2-2s}`$ over the four shifted linear factors. For the dilation the series becomes $`k^{-s}\sum a_n e_{kn}n^{-s}`$. Away from $`2Nk`$ it has the same factors. At the finitely many omitted primes the local series with index shifted by $`v_p(k)`$ converge absolutely for $`\Re s>3/2`$ since $`|a_{p^j}|\le(j+1)p^{j/2}`$ and $`e_{p^{j+v_p(k)}}=O_{p,k}(p^j)`$. Removing those factors from the displayed quotient adds no pole there.

The incomplete newform $`L`$-functions are holomorphic and of polynomial growth in fixed vertical strips in this half-plane. The inverse incomplete zeta factor is bounded on $`\Re s\ge3/2+\epsilon`$. Mellin inversion of $`\exp(-n/X)`$ permits a contour shift to this line since $`\Gamma(s)`$ decays exponentially in the imaginary direction. This proves the stated $`O_{f,\epsilon}(X^{3/2+\epsilon})`$ numerator for the cusp form. The constants may depend on the form and level. [Euler factors and functional equation, Diamond and Im](https://wstein.org/msri06/stein/Diamond-Im-Modular_forms_and_modular_curves.pdf) · [Weight-two newform bounds, §4.2.1](https://magma.maths.usyd.edu.au/~watkins/papers/CN4SFU.pdf#page=22)

## A sparse coefficient test

Let $`F_0`$ denote the doubling difference for the degree-ten polynomial alone at every width. Let $`f`$ be any fixed weight-two cusp form of trivial character on $`\Gamma_0(N)`$, including zero. There are an odd prime $`p`$ and an integer $`J`$ depending only on $`N`$ for which the following holds. Put $`Q_y=\prod_{\ell\le y,\ \ell\ {\rm odd\ prime},\ \ell\ne p}\ell`$ and write $`d(n)`$ for the divisor count. A first drop implies

~~~math
 \liminf_{y\to\infty}\ \max_{0\le j\le J}
 \frac{\Re\big([q^{p^j Q_y}](F-F_0-f)\big)}{d(p^j Q_y)}
 \ \ge\ 31\ln2 .
 \tag{2}
~~~

If the infimum is unattained the left side diverges. If the benchmark is optimal, $`F-F_0`$ itself has bounded coefficients, since finitely many differing $`u_m`$ contribute bounded divisor sums. For $`f=0`$ one can take $`J=0`$ and test just the products of the odd primes, omitting no prime. Proving a limit inferior strictly below $`31\ln2`$ in this single sequence would exclude a first drop. For a general $`f`$ a fixed power-of-logarithm upper bound on the residual coefficients even just at the displayed indices would suffice.

To bound the benchmark defects $`u_m^0`$, let $`\tau=M(P_0)>1`$ be the positive expanding root. After division by $`\tau^m`$, the product of the two factors for $`\tau^m,\tau^{-m}`$ is $`-T+O(\tau^{-m})`$ in coefficient norm. Let $`S_m`$ be the product of the eight unit-circle factors. Its two end coefficients and the norm bound for each factor give $`2\le\|S_m\|_1\le2^8`$. Consequently

~~~math
 u_m^0=10\ln2+2\ln\|S_m\|_1-\ln\|S_{2m}\|_1+O(\tau^{-m})
          \le25\ln2+O(\tau^{-m}).
~~~

After a drop, $`u_m\ge56\ln2`$ at every sufficiently large width. The exponentially small errors sum to a bounded quantity over any divisor set. At each odd $`n`$ the coefficient of $`F-F_0`$ is the sum of $`u_m-u^0_m`$ over all divisors $`m`$ of $`n`$. It is at least $`31(\ln2)d(n)-O(1)`$. In the unattained case any fixed constant can replace $`31\ln2`$ with its own finite error.

To handle a cusp form, choose an odd $`p\nmid N`$ such that $`\sqrt p`$ is outside the number field generated by the Hecke coefficients of all the finitely many normalized newforms of levels dividing $`N`$ and trivial character. Such a prime exists since a number field contains only finitely many quadratic fields. For each of these newforms the normalized local parameters $`\lambda,\bar\lambda`$ at $`p`$ have modulus one, and $`\lambda\ne\pm1`$ by this choice. There is a nonzero polynomial $`W(T)=\sum_{j=0}^J w_j T^j`$ with nonnegative real coefficients vanishing at every such parameter. For one root of unity take its full geometric sum. For a parameter of infinite order choose three nonnegative powers whose triangle contains the origin, using density on the circle. Their barycentric coefficients give the polynomial for that parameter. Multiply the finitely many polynomials. In an empty cusp space take $`W=1`$. [Hecke eigenforms and their coefficient fields, Stein](https://wstein.org/books/modform/modform/newforms.html)

For a normalized newform $`h`$ the sequence $`p^{-j/2}a_{p^j}(h)`$ is a linear combination of $`\lambda^j`$ and $`\bar\lambda^j`$ by the Hecke recurrence and distinctness of the parameters. For $`p\nmid Q`$, multiplicativity gives $`a_{p^jQ}(h)=a_{p^j}(h)a_Q(h)`$. The same separation in $`j`$ holds for $`h(kz)`$ with $`k\mid N`$ since $`p\nmid k`$. Applying $`W`$ to the newform expansion therefore gives the exact cancellation

~~~math
 \sum_{j=0}^J w_j p^{-j/2}[q^{p^j Q}]f=0 .
~~~

At least one index of positive weight has nonpositive real coefficient. At that index the arithmetic divisor lower bound survives subtraction of $`f`$. Now $`d(p^jQ_y)=(j+1)d(Q_y)`$ and $`d(Q_y)\to\infty`$, proving (2). Along these indices $`\ln d(Q_y)\sim(\ln2)\ln Q_y/\ln\ln Q_y`$ by the prime number theorem. This explains the allowance for any fixed power of the logarithm. The required upper bound on the arithmetic coefficients of $`F-F_0`$ remains open. [Prime number theorem](https://dlmf.nist.gov/27.12)

In (2) one may take the infimum over the entire fixed space $`S_2(\Gamma_0(N))`$ inside the limit inferior, choosing a fresh form for each $`Q_y`$. The same weights annihilate every form, and the arithmetic lower bound is uniform in that choice. On the benchmark branch the corresponding minimax quantity tends to zero. Indeed choosing the zero form gives an upper bound $`O(1/d(Q_y))`$, and the nonpositive coefficient at one of the sampled indices gives the matching lower bound $`-O(1/d(Q_y))`$.
