# A complex disk for balanced signings near the full size

Let $\beta$ be a nontorsion algebraic unit of degree $d$ and log Mahler measure $H$. Take $H\to0$ and widths $n$ with

~~~math
                   \frac{d\ln^2(6n)}n\le e^{-4/H}.
~~~

For $K\subseteq[0,n)\cap\mathbb Z$ set

~~~math
      T(K)=\#\left\{\sigma\in\{-1,1\}^K:
             \sum_{i\in K}\sigma_i=0,\quad
             \sum_{i\in K}\sigma_i\beta^i=0\right\},\qquad
                 w(K)=2^{-|K|}T(K).
~~~

Write $\mathbb E_k$ and $\Pr_k$ for the uniform law on sets of size $k$. Every selected site must receive a sign. In particular $T(K)=0$ on odd sizes. Use $T(\varnothing)=1$.

## Uniform bounds near the full size

**Theorem.** Let $k$ be even and $q=k/n\ge0.9$. If $\delta=1-q\ge H^2$, then for all sufficiently small $H$,

~~~math
  \boxed{\begin{aligned}
     \left|\frac1n\ln\mathbb E_k w(K)^s+sH\right|
          &\le e^{-0.004/H} && (1\le s\le2),
     \\ 0\le-\frac1n\ln U_k^0
          &\le e^{-0.004/H},\qquad U_k^0=\Pr_k(T(K)>0).
  \end{aligned}}                                                       \tag{1}
~~~

In fact (1) holds down to $\delta\ge e^{-0.005/H}$. With a single extra successful trial, the bound on the cost holds all the way to $k=n$ when $n$ is even. More precisely, for **every** even $k\ge0.9n$ with $k\le n$,

~~~math
          U_k=\frac{1+\binom nk U_k^0}{1+\binom nk},
               \qquad 0\le-\frac1n\ln U_k\le e^{-0.004/H}.            \tag{2}
~~~

The probability lower bounds survive reduction at any prime where $\beta$ maps to a prime-field element. The moments are unchanged if all ordinary binary equalities lift, since the signed equation is an equality between two binary sums.

The [exact coefficient bound at intermediate densities](signing-an-exact-number-of-positions-with-an-exponential-error.md#the-individual-coefficient) uses an error depending on the smaller of the two densities. Here a complex neighborhood of the density gives an upper bound independent of the proportion omitted. A lower bound at one half then controls a short arc near the desired density. Positivity of the coefficients in the binomial expansion transfers it to the real axis.

## A uniform upper bound on a disk

On a consecutive block of length $m$ write $A_{m,j}=\mathbb E_j w(K)$. Translation of the block multiplies the power sum by a nonzero scalar and leaves the counts unchanged. Put

~~~math
       P_m(z)=\sum_{j=0}^m \binom mj z^j(1-z)^{m-j}A_{m,j},
                  \qquad D=d\ln(6n).
~~~

For real $z$ in $[0,1]$ this is the probability of a balanced zero sum under independent retention at density $z$ and independent fair signs on the retained sites.

Let $y_i$ be the turns of a Haar character of the additive lattice $\mathbb Z[\beta]$ at the powers $\beta^i$, $0\le i\lt m$. With $\phi$ independent uniform in $[0,2\pi)$ write $\theta_i=2\pi y_i+\phi$. Orthogonality gives the polynomial identity

~~~math
                  P_m(z)=\mathbb E\prod_{i\lt m}(1-z+z\cos\theta_i).
~~~

We use the following estimate for any $m$,

~~~math
 \begin{aligned}
      \mathbb E\prod_{i\lt m} e^{-\sin^2\theta_i/8}
        &\le Z_m(1/2)
         :=\mathbb E\exp\left(-\tfrac12\sum_{i\lt m}
                           \|y_i\|_{\mathbb R/\mathbb Z}^2\right)
       \\ &\le \exp\left(-mH+C m\sqrt H e^{-1/(16H)}\right).
 \end{aligned}                                                        \tag{3}
~~~

Indeed $e^{-\sin^2\theta/8}=\exp((\cos 2\theta-1)/16)$ has nonnegative absolutely summable Fourier coefficients by the exponential series. Integration keeps only frequencies summing to zero on the lattice and in the balance coordinate. Dropping the latter constraint can only increase the integral. Doubling a Haar character on a torus preserves its law, and $`1-\cos(2\pi y)\ge8\|y\|_{\mathbb R/\mathbb Z}^2`$. This proves the first inequality. For the second, use the [truncated Gaussian bound (1) and error integral (3)](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) with $c=1/2$. Every log Gram increment is at least $H$ by the [monic shift argument](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber), giving the displayed error with an absolute $C$.

Consider the closed disk $|z-5/8|\le3/8$. Here $\Re z\ge1/4$ and $|z|^2\le\Re z$, the latter by containment in the disk of diameter $[0,1]$. For $-1\le u\le1$,

~~~math
 \begin{aligned}
   |1-z+zu|^2
       &= 1-2(\Re z)(1-u)+|z|^2(1-u)^2
       \\ &\le 1-(\Re z)(1-u^2)\le e^{-(1-u^2)/4}.
 \end{aligned}
~~~

Thus (3) gives throughout this disk

~~~math
       \ln|P_m(z)|\le B_m:=-mH+C m\sqrt H e^{-1/(16H)}.               \tag{4}
~~~

## A lower bound from a short boundary arc

For $n/2\le m\le n$ and $7/8\le p\le1-\tfrac12e^{-0.005/H}$ we claim

~~~math
                        \ln P_m(p)=-mH+O(m e^{-0.015/H}).            \tag{5}
~~~

At $z=1/2$ the probability is the collision probability of the pair consisting of the sum and Hamming weight of a uniform binary word. Indeed two independent fair words differ at each site with probability one half, with fair signs on their differences. This pair takes at most $\exp(mH+O(D))$ values. Indeed, at an embedding taking $\beta$ to $\alpha$ the sum lies in an interval or disk of radius $m\max(1,|\alpha|)^m$. Cover it by cells of diameter less than one, using one embedding per complex conjugate pair. Distinct sums in the same cells would have a difference of nonzero integer norm of absolute value less than one. The number of cells, multiplied over embeddings and then by the $m+1$ possible weights, gives the bound. Cauchy–Schwarz now gives

~~~math
                         \ln P_m(1/2)\ge-mH-O(D).                    \tag{6}
~~~

Use the smaller disk of center $5/8$ and radius $R=p-5/8$. The point $1/2$ has normalized distance $1/(8R)\le1/2$ from the center. The Poisson kernel there, relative to uniform angular measure, is at least $1/3$. By the subharmonic mean inequality applied to $\ln|P_m|$, the nonnegative boundary deficit in (4) satisfies

~~~math
 \begin{aligned}
   \int_{-\pi}^{\pi}
     (B_m-\ln|P_m(5/8+Re^{it})|)\,\frac{dt}{2\pi}
       &\le 3(B_m-\ln P_m(1/2))
       \\ &\ll D+m\sqrt H e^{-1/(16H)} .
 \end{aligned}
~~~

The polynomial is nonzero by (6), so any boundary zeros give only integrable logarithmic singularities. The mean inequality here also follows by factoring the polynomial. For a root $a$ inside the unit disk in normalized coordinates $w$, replace $\ln|w-a|$ by its harmonic majorant $\ln|1-\overline a w|$ with the same boundary values. For a root on the boundary use the limit from outside.

Some point $z=5/8+Re^{it}$ with $|t|\le e^{-0.02/H}$ therefore satisfies

~~~math
         B_m-\ln|P_m(z)|
             \ll e^{0.02/H}\left(D+m\sqrt H e^{-1/(16H)}\right).
~~~

We have $|z|\le p$ and $|1-z|\le 1-p+Re^{-0.02/H}$. Since $1-p\ge\tfrac12 e^{-0.005/H}$, the binomial expansion with $A_{m,j}\ge0$ gives

~~~math
        |P_m(z)|\le
             \left(1+\frac{R e^{-0.02/H}}{1-p}\right)^m P_m(p)
                    \le \exp(O(m e^{-0.015/H}))P_m(p).
~~~

The width hypothesis gives $D/m\le 2e^{-4/H}$. Since $1/16-0.02>0.015$, these bounds and (4) prove (5).

## Correcting the size with one block

Take $q\ge0.9$ and $1-q\ge e^{-0.005/H}$. Reserve a last block and set

~~~math
     \ell=\left\lceil n e^{-0.006/H}\right\rceil,\qquad m=n-\ell,
        \qquad j_0=\text{an even integer nearest to }\ell/128,
        \qquad p=(k-j_0)/m .
~~~

Then $p-q=O(\ell/n)=o(1-q)$, and $\ell\to\infty$. Thus $p$ is in the range of (5) for small $H$. Write $b_{m,p}(j)=\binom mj p^j(1-p)^{m-j}$. We claim there is an even $j$ such that

~~~math
       |j-mp|\le\ell/1000,\qquad
       b_{m,p}(j)A_{m,j}\ge \exp(-mH-O(m e^{-0.015/H})).             \tag{7}
~~~

For the upper tail take $v=p+\ell/(1000m)$, still less than one. The ratio $b_{m,p}(j)/b_{m,v}(j)$ is decreasing in $j$ and for $j\ge mv$ is at most

~~~math
 \exp\left(-m\left[v\ln\frac vp+(1-v)\ln\frac{1-v}{1-p}\right]\right)
                      \le\exp(-2m(v-p)^2).
~~~

The inequality follows by integrating the second derivative $1/(v(1-v))\ge4$ twice. The lower tail satisfies the same bound with $v=p-\ell/(1000m)$. At either $v$, (4) bounds $P_m(v)$ above by $e^{B_m}$. Hence both tails together contribute at most $2\exp(B_m-c\ell^2/m)$ for an absolute $c>0$. Since $\ell^2/m\ge m e^{-0.012/H}$, (5) shows this is $o(P_m(p))$. A largest remaining summand proves (7), using $\ln(n+1)\le D$ and vanishing at odd sizes.

The required number $r=k-j$ on the reserved block is even and lies in $[\ell/256,\ell/80]$ for small $H$. The [sparse balanced collision bound (1)](../2026-12-16/packing-balanced-collisions-of-one-prescribed-sparse-arity.md#the-negative-spectrum-at-sparse-even-distances) works in any abelian group. Using the count of readings in the proof of (6), it gives

~~~math
       A_{\ell,r}\ge \frac{e^{-\ell H-O(D)}}{r+1}
                                         -(38r/\ell)^{r/2}>0 .
~~~

Indeed the subtracted term is at most $e^{-c'\ell}$ for some fixed $c'>0$, whereas $D=o(\ell)$. Specify one such set and one balanced signing there. Under independent retention at density $p$ and fair signs this costs

~~~math
          -\ln\left((p/2)^r(1-p)^{\ell-r}\right)
                     \ll \ell/H
~~~

by the lower bound on $1-p$. The two block events together give a balanced zero sum of size exactly $k$. Thus

~~~math
   \mathbb E_k w(K)\ge b_{n,p}(k)\mathbb E_k w(K)
              \ge \exp(-nH-O(n e^{-0.006/H}/H)).                    \tag{8}
~~~

## Second moment on the same set

Retain independently at density $q$. For two independent signings of the same random set, Fourier inversion uses two independent copies of the angles in (3), say $\theta_i,\psi_i$. The factor at each site has absolute value bounded by

~~~math
 \begin{aligned}
   |1-q+q\cos\theta_i\cos\psi_i|
      &\le \exp\left(-\frac q2(1-\cos^2\theta_i\cos^2\psi_i)\right)
       \\ &\le \exp\left(-\frac q4(\sin^2\theta_i+\sin^2\psi_i)\right).
 \end{aligned}
~~~

The first bound uses $q^2\le q$ as in (4). The second uses $1-ab\ge(2-a-b)/2$ for $a,b\in[0,1]$. Since $q\ge1/2$, (3) applies separately to both factors. Conditioning on size $k$ costs at most $n+1$ since $k$ is a binomial mode. We get

~~~math
       \mathbb E_k w(K)^2
         \le (n+1)\exp\left(-2nH+O(n\sqrt H e^{-1/(16H)})\right).
~~~

Together with (8), monotonicity of probability norms gives the moment bounds of (1). For the probability use Cauchy–Schwarz,

~~~math
                      U_k^0\ge\frac{(\mathbb E_k w(K))^2}
                                        {\mathbb E_k w(K)^2}.
~~~

All the resulting errors per site are $O(e^{-0.006/H}/H)=o(e^{-0.004/H})$, proving (1).

Finally $U_k\ge U_k^0$. In the remaining range $0\le\delta\lt e^{-0.005/H}$ the extra trial gives

~~~math
          -\frac1n\ln U_k\le \frac{\ln2}n+\delta\ln(e/\delta)
                                     =o(e^{-0.004/H}),
~~~

using the zero limit for the last term at $\delta=0$. This proves (2). It leaves open the existence of an actual balanced signing at an arbitrary even size inside this last range.
