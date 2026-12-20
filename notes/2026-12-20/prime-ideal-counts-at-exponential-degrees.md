# Prime ideal counts at exponential degrees

Let $X=2^n$ and let $E$ be a number field of degree $d$ and absolute discriminant $\Delta$. Write $\pi_n$ for the number of rational primes in $(X/2,X]$ and $\pi_{n,1}(E)$ for the number of prime ideals of $E$ of norm a rational prime in the same interval. This counts each prime ideal of absolute residue degree one, including those above ramified primes.

**Lemma.** Uniformly for $d\le X^{1/150}$ and $\ln\Delta\le X^{1/150}$,

~~~math
            \boxed{\displaystyle
                  \frac{\pi_{n,1}(E)}{\pi_n}=1+O(2^{-n/50}).}          \tag{1}
~~~

The implied constant is absolute. The field may change at every bit length.

The analytic input is [Cureton and Thorner, Theorem 1.1, version 2](https://hexagonmath.org/pdf/2610.00200v2#page=3). For every number field the Dedekind zeta function has no zero in $\Re s>31/32$. The numerical width of this half-plane matters in (1). We track the degree and discriminant through a smoothed contour shift.

## The logarithmic derivative on a fixed strip

Put $a=97/100$, so $a-31/32=1/800$. We claim that for $a\le\sigma\le2$ and $s=\sigma+it\ne1$,

~~~math
       \left|\frac{\zeta'_E}{\zeta_E}(s)+\frac1{s-1}\right|
                      \ll \ln\Delta+d\ln(3+|t|).                       \tag{2}
~~~

For signature $(r_1,r_2)$ use the entire completion

~~~math
     \Xi_E(s)=s(s-1)\Delta^{s/2}
       \big(\pi^{-s/2}\Gamma(s/2)\big)^{r_1}
       \big((2\pi)^{-s}\Gamma(s)\big)^{r_2}\zeta_E(s).
~~~

It has order one and is symmetric about $1/2$. Its [Hadamard product paired about the center](https://people.math.harvard.edu/~elkies/M229.09/disc.pdf#page=2) gives

~~~math
                \frac{\Xi'_E}{\Xi_E}(s)=\sum_\rho\frac1{s-\rho}
~~~

with zeros counted with multiplicity, pairing $\rho$ with $1-\rho$ and including any central zeros separately. Indeed the paired product in $s-1/2$ is even and the linear term in the exponential factor vanishes by symmetry. The real parts at $s_0=2+it$ are positive. Since $0\le\Re\rho\le31/32$,

~~~math
       \sum_\rho\frac1{1+(t-\Im\rho)^2}
           \ll \Re\frac{\Xi'_E}{\Xi_E}(s_0)
           \ll \ln\Delta+d\ln(3+|t|).
~~~

The upper bound uses Stirling's formula for the gamma derivatives and $|\zeta'_E(s_0)/\zeta_E(s_0)|\ll d$. For the latter, at each rational prime $p$, the sum of the residue degrees over $p$ is at most $d$, so the absolute logarithmic derivative at real part two is at most $d\sum_p(\ln p)/(p^2-1)$ by the Euler product.

The difference of the terms $1/(s-\rho)$ and $1/(s_0-\rho)$ is $O((1+(t-\Im\rho)^2)^{-1})$ throughout the strip by the fixed horizontal separation $1/800$. Subtract the two paired expansions. This bounds $|\Xi'_E(s)/\Xi_E(s)|$ by the same order, since the full logarithmic derivative at $s_0$ satisfies that bound. Removing the completion proves (2).

## One average on each side of a cutoff

Write

~~~math
             \psi_E(x)=\sum_{(\mathrm N\mathfrak p)^j\le x}
                                   \ln\mathrm N\mathfrak p
~~~

over prime ideals and positive integers $j$. These are the partial sums of the nonnegative Dirichlet coefficients of $-\zeta'_E/\zeta_E$ by the [Euler product](https://hexagonmath.org/pdf/2610.00200v2#page=9). Set $\delta=X^{-1/40}$. For $X/2\le x\le X$ use

~~~math
    S_\pm(x)=\frac1\delta\int_0^\delta\psi_E(xe^{\pm u})\,du,
                  \qquad S_-(x)\le\psi_E(x)\le S_+(x).
~~~

On the vertical line $\Re s=2$ we have

~~~math
    S_\pm(x)=\frac1{2\pi i}\int_{(2)}
           -\frac{\zeta'_E}{\zeta_E}(s)\,x^s
               \frac{e^{\pm\delta s}-1}{\pm\delta s^2}\,ds .
~~~

Indeed the inverse Mellin integral of $y^s/s^2$ is $\max(0,\ln y)$ by residues, including zero at $y=1$ by continuity. Taking the indicated difference gives exactly the averaged indicator. Absolute convergence allows summation before integration.

Shift to $\Re s=a$. The only pole crossed is at $s=1$, where $-\zeta'_E/\zeta_E$ has residue one. On the whole strip the kernel satisfies

~~~math
          \left|\frac{e^{\pm\delta s}-1}{\pm\delta s^2}\right|
            \ll \min\left(\frac1{1+|t|},
                           \frac1{\delta(1+|t|)^2}\right).
~~~

The second bound and (2) make the horizontal integrals tend to zero as their heights go to infinity. On the new line the pole term of (2) is bounded. Splitting the vertical integral at $|t|=1/\delta$ now gives

~~~math
 \begin{aligned}
       S_\pm(x)
         &=x\frac{e^{\pm\delta}-1}{\pm\delta}
              +O\left(X^a\left(\ln\Delta\,\ln(2/\delta)
                                  +d\ln^2(2/\delta)\right)\right)
         \\ &=x+O\left(X^{39/40}+X^{293/300}\ln^2 X\right).
 \end{aligned}
~~~

Here $a+1/150=293/300<49/50$. The two-sided bounds therefore give $\psi_E(x)=x+O(X^{49/50})$ uniformly on this interval.

## Restricting to prime norms

A term from $\mathfrak p$ above $p$ with residue degree $f$ has norm power $p^{fj}$. Every term with $fj\ge2$ has $p\le\sqrt X$. For each such $p$ there are at most $d$ prime ideals above it, and summing over all powers of one prime ideal costs at most $\ln X$. Thus removing these terms costs at most $d\sqrt X\ln X$, absorbed by the error. For the remaining weighted sum we obtain

~~~math
         \vartheta_{E,1}(x)
            =\sum_{\substack{\mathrm N\mathfrak p\le x
                              \\ \mathrm N\mathfrak p\ {\rm prime}}}
                 \ln\mathrm N\mathfrak p
            =x+O(X^{49/50})\qquad (X/2\le x\le X).
~~~

Partial summation on the interval gives

~~~math
           \pi_{n,1}(E)=\int_{X/2}^X\frac{dt}{\ln t}
                                +O(X^{49/50}/\ln X).
~~~

The same formula with $E=\mathbb Q$ applies to $\pi_n$. The integral has order $X/\ln X$, proving (1).
