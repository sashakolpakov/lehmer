# Geometric thinning at a single translation

Sample positions $1,\ldots,n-1$ independently at probability $q$ and call the set of retained positions $A$. Let $`\mu_A`$ be the law of the sum of a uniform subset of the retained powers $1,x,\ldots,x^{n-1}$, with the position of $1$ always absent. More generally use $`y_i=T^iy_0`$ for an automorphism of a finite abelian group and $`y_0\ne0`$. In the prime field $`y_i=x^i`$. Put

~~~math
 d_j=1-F_j=\mathbb E_A\|\mu_A-\tau_{y_j}\mu_A\|_{\rm TV},
       \qquad e=\mathsf H_2(B\mid A,B y_0+X_A),
~~~

where $`X_A`$ has law $`\mu_A`$ given $A$, $B$ is an independent fair bit, and entropy is in bits. Thus $`F_j/2`$ is the least error probability when testing a fresh bit at $j$ with the mask revealed. In particular $`F_0\le e\le h_2(F_0/2)`$ by the chord bound and concavity for binary entropy.

## One index on the original word

For every $`1\le j<n`$, set $b=n-1-j$ and $m=\min(j,2b)$. For $`0\le q<1`$ and $e\le1/8$ we have

~~~math
      \boxed{\displaystyle
        d_j\ge \frac{9(1-q)}{64}
                 \exp\left(-\frac{32m q e^2}{1-q}\right).}           \tag{1}
~~~

Only the original $n$ sites enter (1). The [block estimate](tilting-the-prefix-to-keep-a-bit-detectable.md#a-finite-estimate) used either an average over targets or a longer word for the first bit. The [single-position estimate](endpoint-entropy-and-the-largest-count-fluctuation.md#two-ways-to-tilt-the-mask) controlled the onset of the transition but allowed the variation to vanish at bounded $jq e^2$. Now if $`q,e,d_j\to0`$, then

~~~math
                         m q e^2\longrightarrow\infty.              \tag{2}
~~~

We prove (1) by changing only the sampling probabilities **to the right** of the target. Geometric decay ensures that shifting the target by one merely rescales a parameter. The total cost of all these changes can be bounded by an integral of a single endpoint quantity.

## Exchanging two bits under the geometric change

Take $`0<\rho<1`$. For $0\le l\le j$ let $`V_l(\lambda)`$ be the mean conditional entropy of the bit at zero given the mask and the sum, with noise sites $1,\ldots,b+l$ retained independently at rates

~~~math
 p_k=\begin{cases}
           q & k\le l,
           \\ q(1-\lambda\rho^{k-l}) & k>l .
      \end{cases}
~~~

This makes sense up to $\lambda=1/\rho$. We have $`0\le V_l\le e`$ since extra independent noise can only increase the conditional entropy when its sites are revealed. Also $`V_l`$ is nonincreasing in $\lambda$.

Define $`U_l(\lambda)`$ by observing the bit at zero with sites $-l,\ldots,-1$ retained at rate $q$, and $1,\ldots,b$ at rates $q(1-\lambda\rho^k)$. Use $T^{-1}$ for negative positions. For $1\le l\le j$ and $0\le\lambda\le1$,

~~~math
 \boxed{\displaystyle
    \lambda(U_l(\lambda)-U_{l-1}(\lambda))
              \le V_l(\lambda)-V_{l-1}(\lambda/\rho).}              \tag{3}
~~~

Indeed, lower the rate at position $l$ in $`V_l`$ from $q$ to $q(1-\lambda)$. The resulting decrease equals the left side of (3). To see this, fix all the other sites and put fresh fair bits $B,C$ at $0,l$. With $Y$ the total including both, the extra conditional entropy of $B$ from including $C$ equals $I(B;C\mid Y)$, since given $C$ one may subtract its value. The same quantity measures the extra conditional entropy of $C$ from including $B$. Shift by $-l$ to get the comparison defining $`U_l-U_{l-1}`$, in which the site at $-l$ is retained at probability $q$. The rate change in $`V_l`$ is $\lambda q$. This proves the claimed equality before deletion.

Now delete the rightmost site $b+l$. All the remaining rates are exactly those for $`V_{l-1}(\lambda/\rho)`$, since $(\lambda/\rho)\rho^{k-l+1}=\lambda\rho^{k-l}$. Deletion decreases entropy. This also works for $b=0$, when the deleted site is $l$ itself.

## Summing the shift errors

For $`0<T\le1`$ sum (3) and integrate from zero to $T$. At each interior index,

~~~math
 \begin{aligned}
    \int_0^T(V_l(\lambda)-V_l(\lambda/\rho))\,d\lambda
       &=(1-\rho)\int_0^T V_l(\lambda)\,d\lambda
                     -\rho\int_T^{T/\rho} V_l(\lambda)\,d\lambda
       \\ &\le (1-\rho)Te .
 \end{aligned}
~~~

Including the boundary terms yields

~~~math
   \int_0^T \lambda(U_j(\lambda)-U_0(\lambda))\,d\lambda
              \le (1+(j-1)(1-\rho))Te.                              \tag{4}
~~~

Take $\rho=\exp(-1/j)$, so the factor is at most two. As $`U_0=V_0\le e`$, some $\lambda\in[0,T]$ satisfies $`U_j(\lambda)\le e+4e/T`$. Choose $T=8e$ if $`0<e\le1/8`$. When $e=0$ use continuity in (4) to take $\lambda=0$. In either case $`U_j(\lambda)\le5/8`$.

With the target forced at $j$ on $[0,n)$, let $D$ denote the variation for its translation conditional on the other retained sites. Under the changed rates in $`U_j(\lambda)`$, shifted by $j$, the entropy chord gives $`\mathbb E_\lambda D\ge1-U_j(\lambda)\ge3/8`$. The density $L$ of this mask law relative to the unaltered law satisfies, for $`0<q<1`$,

~~~math
  \mathbb E_0 L^2
     =\prod_{k=1}^b\left(1+\frac{q\lambda^2\rho^{2k}}{1-q}\right)
     \le \exp\left(\frac{q\lambda^2}{1-q}
                      \min\{b,j/2\}\right),
~~~

since $`\sum_{k\ge1}\rho^{2k}=1/(\exp(2/j)-1)\le j/2`$. Cauchy–Schwarz gives $`\mathbb E_0 D\ge(\mathbb E_\lambda D)^2/\mathbb E_0 L^2`$ using $D^2\le D$. In the original experiment condition on omission of $j$ and add the missing noise at zero. This can only lower the conditional variation, so $`d_j\ge(1-q)\mathbb E_0D`$. This proves (1), with $q=0$ immediate.

## Consequences for a positive margin

Uniformly in all the parameters,

~~~math
   \boxed{\begin{aligned}
      q+e+d_j &\gg \left(\frac{\ln(2+m)}{1+m}\right)^{1/3},
      \\ q+F_0+d_j &\gg \left(\frac{1}{(1+m)\ln(2+m)}\right)^{1/3}.
   \end{aligned}}                                                     \tag{5}
~~~

Indeed, with $w$ the first left side sufficiently small, (1) gives $\ln(1/w)\ll m w^3$. For the second left side use $e\ll w\ln(1/w)$ instead, obtaining $1\ll m w^3\ln(1/w)$. The two claims follow by monotonicity near zero, and bounded $m$ gives a fixed margin directly. The case $q=1$ is immediate.

For $n$-bit primes and multipliers of order greater than $p^{1/3}$, a uniform positive constant on either line for $1\le j\le n/2$ would prove exponential growth of the full binary sumset by the [first-error equivalence](decoding-the-first-error-at-a-fixed-position.md#why-the-uniform-version-would-suffice). Conversely uniform growth gives that constant. Estimate (5) does not settle this as $m\to\infty$. The [conditional Brownian profile](the-critical-translation-profile-from-a-brownian-maximum.md#explicit-form-of-the-curve) has exponential decay on the scale $jq e^2$ in its iterated limits.
