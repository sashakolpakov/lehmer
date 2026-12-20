# Fractional Fourier moments on arbitrary sparse selections

Take an odd prime $p$, $n=\lceil\log_2p\rceil$, $x$ of order at least $n$ modulo $p$, and any prescribed $m$ positions $I$ in $[0,n)$. Use the [alphabet theorem's parameters](choosing-the-integer-alphabets-after-seeing-the-random-positions.md#the-threshold). Thus $\gamma$ is the minimum of $1/100$ and the log Mahler measures of nontorsion algebraic units of degree at most $n/20$ reducing to $x$. Take $0<\sigma\le\gamma$, $\sigma\to0$, $M=m\sigma\to\infty$. Let $J$ consist of the first $\lfloor M/\ln 2\rfloor$ positions in a uniform random ordering of $I$.

For $S\subseteq J$ choose at each $i\in S$ two distinct digits from $0,\ldots,B$ with $B$ fixed. Write $\mu_S$ for the law of the sum of independent uniform digits times $x^i$ modulo $p$. Put

~~~math
  R_S(t)=\frac1p\sum_{\xi\bmod p}|\widehat\mu_S(\xi)|^t,\qquad
  a_t=\frac1{2\pi}\int_{-\pi}^{\pi}|\cos(\theta/2)|^t\,d\theta ,
~~~

where the Fourier transform is the expectation of $e^{2\pi\mathrm i\xi y/p}$ at $y$ of law $\mu_S$.

**Theorem.** For fixed $0<t\le2$, with probability tending to one, simultaneously for every deletion and all the digit choices,

~~~math
                  \ln R_S(t)\le |S|\ln a_t+o(M).                    \tag{1}
~~~

For any fixed $0<\epsilon<1$ there is equality up to $o(M)$ for every subset of the first $\lfloor(1-\epsilon)M/\ln 2\rfloor$ positions.

In particular, Fourier inversion with $a_1=2/\pi$ gives

~~~math
  \boxed{\displaystyle
     \max_y\#\{\text{words on }S\text{ with reading }y\}
                \le (4/\pi)^{|S|}\exp(o(M)).}                       \tag{2}
~~~

At $|S|\sim M/\ln 2$ this gives min-entropy at least $(\log_2(\pi/2)-o(1))M$, about $0.6515M$. Taking the square root of the collision bound gives $0.5M$ to leading order. The matching estimate below the threshold concerns the absolute Fourier moment. It does not assert equality in (2).

## The upper bound by digit choices

For $`\mathop{\mathrm{Re}}z>0`$ and $a_z\ne0$ use the even periodic function

~~~math
      g_z(\theta)=|\cos(\theta/2)|^z/a_z
              =1+2\sum_{l\ge1}d_l(z)\cos(l\theta).
~~~

Here $a_z$ uses the same integral and is holomorphic by local domination. Integrating the derivative of $\cos(\theta/2)^{z+1}\sin((l+1/2)\theta)$ on $[-\pi,\pi]$ gives

~~~math
   d_0=1,\qquad d_{l+1}=\frac{z-2l}{z+2l+2}d_l .
~~~

On a compact set with $`\mathop{\mathrm{Re}}z\ge c>0`$ the ratios have modulus $`1-(1+\mathop{\mathrm{Re}}z)/l+O(l^{-2})`$ for large $l$. Thus $d_l=O(l^{-1-c})$ uniformly and the series converges absolutely. For real $0<t\le2$ the nonconstant coefficients have alternating signs, first positive. Evaluating at $\pi$ gives

~~~math
       2\sum_{l\ge1}|d_l(t)|=1,\qquad
       K_t(\theta)=1+2\sum_{l\ge1}|d_l(t)|\cos(l\theta)
                       =2-g_t(\theta+\pi)\ge0 .                     \tag{3}
~~~

The last inequality uses $a_t\ge1/2$.

Write $\theta_i=2\pi\xi x^i/p$ and denote the positive digit differences by $b_i\le B$. Orthogonality selects just the terms whose signed harmonics sum to zero modulo $p$. Consequently

~~~math
  \frac{R_S(t)}{a_t^{|S|}}=
     \mathbb E_\xi\prod_{i\in S}g_t(b_i\theta_i)
           \le\mathbb E_\xi\prod_{i\in S}K_t(b_i\theta_i).             \tag{4}
~~~

Truncate $K_t$ at some fixed $L$ and replace the omitted cosine terms by their summed weights $\delta_L$. This gives a nonnegative pointwise upper bound. Dividing by $1+\delta_L$ expresses it as a convex combination of $1$ and $1+\cos(l\theta)$ for $1\le l\le L$. The products on the right of (4) are therefore bounded after integration by $(1+\delta_L)^{|S|}$ times the maximum normalized binary collision integral on a subset of $J$ with differences at most $BL$. This maximum is $\exp(o(M))$ by the [alphabet theorem](choosing-the-integer-alphabets-after-seeing-the-random-positions.md#the-threshold). Indeed inserting any missing factors $1+\cos(l\theta_i)$ can only increase the integral by Fourier positivity. Sending $L$ to infinity proves (1).

## A small enlargement of the Fourier weights

We record the precise extension of the alphabet theorem used for the reverse inequality. For a fixed trigonometric polynomial

~~~math
          P(\theta)=1+\sum_{l=1}^L u_l\cos(l\theta)\ge0,\qquad
               u_l\ge0,\qquad P(0)=b>1 ,
~~~

with possibly nonintegral $b$, take $J'$ the first $k'\le M/\ln b$ positions. In probability,

~~~math
       \max_{b_i\in\{1,\ldots,B\}}
                 \mathbb E_\xi\prod_{i\in J'}P(b_i\theta_i)
                    \le\exp(o(M)).                                   \tag{5}
~~~

Here are the details of the extension, to specify the role of positivity. In the [alphabet proof](choosing-the-integer-alphabets-after-seeing-the-random-positions.md#a-probability-on-the-digit-sets), replace the digit differences by single independent integer steps of law

~~~math
       \Pr(0)=1/b,\qquad \Pr(\pm lb_i)=u_l/(2b)
                           \quad\text{for each sign}.
~~~

The normalized factor $P(b_i\theta)/b$ lies in $[0,1]$. Its Fourier coefficients are nonnegative with constant $1/b$. The insertion ratios in that proof are again in $[1/b,1]$ and disjoint return probabilities are supermultiplicative. Use the $B$ choices of $b_i$ as the fixed family of assignments. The soft maximum estimates (5) and (6) of that proof hold verbatim. In [its entropy estimate](choosing-the-integer-alphabets-after-seeing-the-random-positions.md#the-entropy-estimate-with-several-harmonics), include all harmonics through $BL$. With the ordinary step omitted at a site, the same likelihood and covariance bounds hold since the new nonconstant cosine weights sum to $1-1/b$. At a site where all the corresponding omitted means are smaller than $2\eta$, the conditional nonzero step probability given return is at most $2b\eta$, while the reference zero probability is $1/b$. This gives the same cost $\ln b-o_{\eta\downarrow0}(1)$. The grid and projection estimates use only the bound on the harmonics. Thus the long-interval upper estimate on fractional return moments holds with $D=1-b^{-r}$ for any fixed $r>0$.

For [the passage to prescribed sets](choosing-the-integer-alphabets-after-seeing-the-random-positions.md#passing-to-every-prescribed-set-at-a-prime), the translation and union proof uses only the insertion and supermultiplicativity bounds. At the common lift in the small-support case, a modular zero has at most $\exp(o(|S|))$ possible lifted values, using radius $2BL\sqrt{|S|}$ for differences. Each lifted value has mass bounded by the mass at zero because the product of the characteristic functions is nonnegative. This gives the same upper comparison of returns without any representation as a collision. In the large-support case each Fourier coefficient of $P$ is at most one in modulus by $P\ge0$ and its mean one. Hence the same bounded return count and chord bound apply.

Explicitly, for independent site selection of density $q$ and $C$ the maximum return probability over the assignments this proves

~~~math
            \ln\mathbb E_q C^r\le m\ln(1-qD)+o(mq)
                       \quad (0\lt q\le r\sigma/D).
~~~

Take $k'=\lfloor M/\ln b\rfloor$ and $q=k'/m$, allowed since $D\le r\ln b$. Conditioning on size $k'$ costs $O(\ln(2+M))$ in logarithm. The log moment of $b^{k'}C$ is at most $k'(r\ln b-D)+o(M)=O_b(r^2 M)+o(M)$ for fixed $0<r\le1$. Markov with $r$ sufficiently small proves (5) at this size. Deleting factors decreases the normalized integral by Fourier positivity, giving all smaller sizes and arbitrary subsets of this prefix as well.


## Analytic propagation from the collision moment

Fix $0<t<2$, $0<\epsilon<1$ and take $J'$ the first $\lfloor(1-\epsilon)M/\ln2\rfloor$ positions. For $S\subseteq J'$ and any digit choices let

~~~math
         Z_S(z)=\mathbb E_\xi\prod_{i\in S} g_z(b_i\theta_i).
~~~

These functions are holomorphic in a common complex neighborhood of $[t,2]$. We claim that, on some fixed smaller open neighborhood $U$ of that segment, in probability

~~~math
                \sup_{S,\,(b_i),\,z\in U}|Z_S(z)|\le\exp(o(M)).         \tag{6}
~~~

At each $s\in[t,2]$ take a small closed disk $V$ centered at $s$ and let $u_l=2\sup_{z\in V}|d_l(z)|$. These weights converge in $\ell^1$ to $2|d_l(s)|$ as the disk shrinks by the uniform decay above. We can arrange that

~~~math
       Q(\theta)=1+\sum_{l\ge1}u_l\cos(l\theta)>0,\qquad
                    Q(0)<2^{1/(1-\epsilon)} .
~~~

For $s<2$, (3) has a positive minimum. At $s=2$ first add a sufficiently small fixed positive amount to $u_2$. Indeed $1+\cos\theta+\delta\cos(2\theta)>0$ for $0<\delta<1/4$ by monotonicity in $\cos\theta$. Then take the disk small enough. This adjustment preserves coefficientwise domination and leaves the constant term equal to one.

By absolute convergence and orthogonality $|Z_S(z)|$ on this disk is at most the integrated product of $Q(b_i\theta_i)$. Truncating $Q$ and adding the omitted total to the constant term gives a pointwise upper polynomial. After division by its mean the value at zero is at most $Q(0)$. Apply (5) and then take the truncation length arbitrarily large. A finite cover of $[t,2]$ by the interiors of such disks proves (6).

At $2$ every factor is $1+\cos(b_i\theta_i)$, so $Z_S(2)\ge1$. Suppose along a sequence satisfying (6) we had $Z_S(t)\le e^{-\alpha M}$ for fixed $\alpha>0$, even with varying subsets and choices. Since $R_S(v)$ decreases on the positive real axis and $\ln a_v$ is continuous, this implies $Z_S(v)\le e^{-\alpha M/2}$ on a short fixed interval $[t,t+h]\subseteq[t,2]$. Take $h>0$ small enough that all closed disks of radius $5h$ centered on $[t,2]$ lie in $U$.

For completeness, exponentially small values on $[v,v+h]$ propagate to $[v+h,v+2h]\cap[t,2]$. Interpolate at $j\ge2$ equally spaced nodes of the first interval. At a point of the next interval the sum of the absolute interpolation weights is at most

~~~math
      \frac{(4(j-1))^{j-1}}{(j-1)!}\le (4e)^{j-1}.
~~~

The contour formula for the interpolation remainder on the circle of radius $5h$ about $v$ bounds it by $(5/3)2^{-j}\exp(o(M))$. Indeed the numerator distances to the nodes are at most $2h$ and the denominator distances at least $4h$. Taking $j$ a sufficiently small fixed positive multiple of $M$, rounded down, propagates an exponential saving. The multiple can be decreased at each of the finitely many steps. This contradicts $Z_S(2)\ge1$. The same reasoning applies to a putative sequence of exceptional outcomes on which the logarithmic supremum in (6) is $o(M)$. This proves the reverse bound in probability. The strict margin in the prefix length was needed to control a complex neighborhood.

## A count in a Fourier annulus

For example take $S\subseteq J'$ with $k=|S|\asymp M$. With $A(t)=\ln a_t$, choose $0<t<2$ and any fixed $\eta>0$. The fraction of frequencies with

~~~math
            \left|k^{-1}\ln|\widehat\mu_S(\xi)|-A'(t)\right|\le\eta
~~~

lies between $\exp(k[A(t)-tA'(t)-t\eta]+o(M))$ and $\exp(k[A(t)-tA'(t)+t\eta]+o(M))$ in probability, simultaneously over those choices. Under the probability proportional to $|\widehat\mu_S|^t$ the complement has exponentially small mass by the moment law at $t$ and $t\pm h$ for sufficiently small fixed $h>0$, using differentiability of $A$. Removing the weight gives the count. For $t=1$ the center is $\ln 2-1$, obtained by substituting $u=\sin(\theta/2)$ in the derivative integral. The limiting logarithmic fraction per position as the annulus narrows is $1-\ln\pi$.

This controls the absolute spectrum and isolated binary fibers on one sparse selection. The argument permits $M=o(m)$ and does not establish exponential growth in the original number $m$ of positions.

## Larger masks and the largest binary atom

Write $`k_*=\lfloor M/\ln2\rfloor`$ and $J_k$ for the first $k$ positions of the ordering. There is a consequence for **all** the larger prefixes. Simultaneously in $k$ and the chosen pairs of digits, in probability,

~~~math
   -\ln\max_y\mu_{J_k}(y)
       \ge -k_* \ln a_{\min(k/k_*,2)}-o(M)
                              \qquad(k_*\le k\le m).                 \tag{7}
~~~

In particular the bound improves strictly from $\log_2(\pi/2)M$ to $M$ in leading order as $`k/k_*`$ increases from one to two.

For $`k_*\le k\le 2k_*`$ choose a uniform $`k_*`$-subset $S$ inside $J_k$, retaining the assigned digits. The geometric mean of $`|\widehat\mu_S|^{k/k_*}`$ over these choices is exactly $|\widehat\mu_{J_k}|$, since each position appears with probability $`k_*/k`$. Generalized Hölder gives

~~~math
                \ln R_{J_k}(1)\le\mathbb E_{S\mid J_k}\ln R_S(k/k_*).
~~~

Unconditionally $S$ is a uniform $`k_*`$-subset of $I$. For $`k/k_*\to t\in[1,2]`$, (1) gives the upper bound $`k_*\ln a_t+o(M)`$ for the maximum log moment on this subset, using monotonicity and continuity to allow the varying exponent. For each fixed tolerance, the conditional fraction of failed subsets tends to zero in probability by Markov. On those subsets the log moment is at most zero. Thus the same upper bound holds for the conditional mean uniformly over all assignments, giving (7) by Fourier inversion. On a finite mesh in $[1,2]$ the bounds hold simultaneously. Inserting a digit cannot increase the maximum atom. Refining the mesh and retaining the bound at $`2k_*`$ for all later sizes proves (7).
