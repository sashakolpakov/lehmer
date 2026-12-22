# The alphabet threshold for compression onto every other power

Fix an integer $\ell\ge2000$. Take any positive integers $L=L(n)\to\infty$ with $\ln L=o(n)$. At an $n$-bit prime $p$ take $N=\ell n$, $x$ of order at least $N$ and define

~~~math
 \begin{aligned}
      A&=\sum_{i=0}^{N-1}\{0,x^i\},\qquad
      U=\left\{\sum_{i=0}^{N-1}u_i x^i:u_i\in[-L,L]\cap\mathbb Z\right\},
      \\ D_t&=\left\{\sum_{i=0}^{t-1}\sigma_i x^{2i}:
                    \sigma_i\in\{-1,1\},\ \sum_i\sigma_i=0\right\}.
 \end{aligned}
~~~

The last constraint is over the integers. Let $`B_n`$ be the minimum of $b=2(t-1)-(N-1)$ over all such primes and multipliers, positive lengths $t$ and nonzero scalars $c$ with

~~~math
                         cU\subseteq D_t\ne\mathbb F_p .             \tag{1}
~~~

Use infinity for an empty list. The properness condition keeps coverage of the group from making (1) automatic.

## The minimum over all primes

For nontorsion algebraic units of degree $d$ and log measure $H$, set

~~~math
                  \tau=\sup_{0\lt H<(\ln2)/\ell}\frac H d ,
                   \qquad \sup\varnothing=0 .
~~~

Then

~~~math
 \boxed{\begin{aligned}
       \tau>0&\quad\Longrightarrow\quad
                    B_n=\frac{\ln L}{\tau}+O_\ell(1),
       \\ \tau=0&\quad\Longrightarrow\quad
                    B_n\gg\sqrt L\quad\text{or}\quad B_n=\infty .
 \end{aligned}}                                                       \tag{2}
~~~

In the second case $`B_n=\infty`$ whenever $2L\ge256\ln(8N)$. The first line holds at **all** large bit lengths. The output length is allowed to adjust to satisfy the sign congruences and the bounded error absorbs this adjustment. Both statements continue to hold with the additional order restriction above $p^{1/3}$.

In particular take $L=\lceil128\ln(8N)\rceil$. For one fixed $\ell$, proving that $`B_n/\ln\ln n`$ is unbounded would suffice for uniform exponential growth. The exact rate in the other direction concerns the least padding for the **whole** digit alphabet.

## A finite list at logarithmic padding

Let $q=2L$ and denote the sum of $q$ independent copies of $A$ by $qA$. This is a translate of $U$. Let $`g=\log_2(|qA|/|A|)`$. The full sign set on the even exponents is a translate of the scalar double of the bit set on those exponents. They occur among the first $N+\max(0,b)$ powers. Thus (1) gives

~~~math
             qA\ne\mathbb F_p,\qquad
             0\lt g\le\max(0,b).                                       \tag{3}
~~~

For strict positivity, $A$ contains zero and one so equality of cardinalities would imply invariance under translation by one, impossible for a proper set.

Take

~~~math
        J=\left\lfloor\frac{q}{10^4(1+\lceil g\rceil)^2}\right\rfloor,
               \qquad a=\lfloor(J+1)/2\rfloor .
~~~

When $J\ge8$, the [character bound (5)](../2026-12-20/an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#the-precise-measure-cutoff) gives a nontorsion unit $\alpha$ reducing to $x$ with

~~~math
                H<\frac{\ln p}{N}<\frac{\ln2}\ell,\qquad
                d\le\frac{g}{\log_2 a-1}.                            \tag{4}
~~~

If $\tau=0$ this forces $`J<8`$ and hence $b\gg\sqrt L$ by (3) as $L\to\infty$. The [logarithmic coverage bound](the-time-to-cover-the-prime-cycle-and-its-abel-limit.md#reduction-to-finitely-many-polynomials-at-a-positive-rate) proves the assertion of impossibility for larger $L$.

For any fixed $C$ and $b\le C\ln L$, one has $`J\gg_C L/(\ln L)^2`$ and $`d=O_C(1)`$ by (4). There are only finitely many possible polynomials. Since $\ln L=o(n)$ each of them satisfies, for all large $n$ in this range,

~~~math
                         (3t)^d e^{(2(t-1)+1)H}\lt p                    \tag{5}
~~~

by the strict cutoff in (4). The [edge lifting argument](the-sharp-padding-cost-for-an-entire-digit-alphabet.md#lifting-the-scalar-one-edge-at-a-time) now lifts (1) to a nonzero algebraic integer $`c_0`$ acting on the full input box. For each embedding $z$ of $\alpha$ the [projection bound](the-sharp-padding-cost-for-an-entire-digit-alphabet.md#counting-the-possible-scalars) gives

~~~math
                 |(c_0)_z|\ll_\alpha L^{-1}\max(1,|z|)^b.
~~~

These two steps only use (5) and comparison of supports, so impose no condition on quotients of conjugates. Taking the absolute norm, at least one, gives $`bH\ge d\ln L-O_C(1)`$ uniformly on this list (with $\ell$ fixed).

## Realizing the matching upper bound

If $\tau>0$ it is attained since scores at least $\tau/2$ have bounded degree and measure. Choose a maximizing $\alpha$. No quotient of two distinct conjugates is torsion, since [taking class products](the-prime-power-images-of-a-degree-record.md#strict-records-and-ordinary-binary-sums) would keep $H$ and strictly decrease $d$. Also $`2H<1/1000`$.

Use the [alphabet threshold (3)](the-sharp-padding-cost-for-an-entire-digit-alphabet.md#the-threshold) for this unit at stride two. Take the first multiple $t$ of its fixed period giving $`bH\ge d\ln L+C_0`$ with the constant of that theorem. Then

~~~math
                          b=\frac{\ln L}\tau+O_\ell(1).
~~~

A nonzero scalar exists. At every large bit length we can take an $n$-bit reduction of order above $p^{1/3}$ by the [fixed-source argument](the-time-to-cover-the-prime-cycle-and-its-abel-limit.md#every-fixed-source). The bound (5) holds as before. The output is proper since the embedding box bound gives at most $`(6t)^d e^{2tH}<p`$ distinct sign readings for large $n$. This bound follows by summing absolute values at each conjugate and using separation by the nonzero integer norm of a difference.

Thus $`B_n\le C\ln L`$ for a fixed $C$ depending only on $\ell$ in the positive case. Apply the preceding finite list argument to a minimizing input and use $H/d\le\tau$ to get the reverse inequality with bounded error. This proves (2). Whether $\tau$ vanishes at any fixed $\ell$ remains unresolved.
