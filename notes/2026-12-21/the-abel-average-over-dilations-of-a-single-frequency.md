# The Abel average over dilations of a single frequency

## Two counts with the same exponent

Let $p$ be an $n$-bit prime, $x\ne0$ modulo $p$ and $0<s<1$ fixed. Use $`\|y\|`$ for distance to the nearest integer. For $\epsilon>0$ define the count

~~~math
 V_\epsilon=\#\{u\bmod p:\#\{0\le i\lt n:\|ux^i/p\|\le\epsilon\}\ge sn\}.
~~~

Take $T(u)=\sum_{i=0}^{n-1}\exp(2\pi\mathrm i ux^i/p)$ and, for $0<r<1$, define

~~~math
       W_r=\#\left\{u\bmod p:
          (1-r)\sum_{b\ge0}r^b\Re T(bu)\ge sn\right\}.
~~~

Suppose $\theta$ is a fixed nontorsion unit with log Mahler measure $0<H<\ln2$. Take primes tending to infinity at which $\theta$ reduces to $x$. For **any** $\epsilon\to0$ and $r\to1$ with $\ln(1/\epsilon)=o(n)$ and $\ln(1/(1-r))=o(n)$,

~~~math
   \boxed{\displaystyle
       \lim_p\frac1n\ln(p/V_\epsilon)
            =\lim_p\frac1n\ln(p/W_r)=sH .}                           \tag{1}
~~~

The same limit holds if all the visits in the first count must occur at the first $\lceil sn\rceil$ positions, meaning that every one of those positions qualifies with no condition on later positions. The other count uses a geometric series over dilations of **one** starting frequency. There is no requirement on how slowly $r$ approaches one.

## From the Abel average to visits

The kernel at a single site is

~~~math
       K_r(y)=(1-r)\Re\frac1{1-r e^{2\pi\mathrm i y}}
          =\frac{1-r}{2}
             +\frac{(1-r)^2(1+r)}
                    {2((1-r)^2+4r\sin^2(\pi y))}.
~~~

It lies in $[0,1]$ and is $O(1-r)$ outside $`\|y\|\le\sqrt{1-r}`$ as $r\to1$. Thus each frequency counted by $W_r$ makes at least $(s-o(1))n$ visits to that shrinking interval. Also $`1-K_r(y)\ll \|y\|^2/(1-r)^2`$ by the second moment of the geometric series.

For the lower bound on both counts, put $m=\lceil sn\rceil+1$. Require $`\|ux^i/p\|\le\delta=\min(\epsilon,(1-r)/n)`$ throughout the first $m$ positions. This suffices for both events. On the character torus take the [box in embedding coordinates](energy-at-a-prescribed-band-at-every-prime.md#a-translate-of-a-small-box-inside-the-band) with half-widths $\delta/(100d\max(1,|\sigma\theta|^m))$ for $d=\deg\theta$. Its Haar measure is $\exp(-mH-o(n))$, since $\ln(1/\delta)=o(n)$ and the unit is fixed. On this fixed torus the box projects injectively for large $n$. In the metric scaling each embedding by $\max(1,|\sigma\theta|^n)$ the prime grid has exponentially small covering radius by $H<\ln2$. Rounding therefore preserves the required bounds, and the rounded uniform law is uniform on the grid. This gives the claimed lower bound even on consecutive positions.

## Encoding many visits with few choices

The upper bound is for **arbitrary** visit positions. The loss from enumerating all subsets of the sites would be too large. We first give a finite observation about the powers of an algebraic number.

Choose a fixed integer $q\ge1$ divisible by the orders of all roots of unity that occur as quotients of conjugates of $\theta$. Then all positive powers of $\beta=\theta^q$ generate $\mathbb Q(\beta)$. Indeed the distinct conjugates of $\beta$ stay distinct on raising them to any positive integer power. Write $e=\deg\beta$.

For each fixed $\rho>0$, in an interval of sufficiently large length $m_0=m_0(\rho,e)$ any subset of density at least $\rho$ contains exponents whose powers of $\beta$ span this field over the rationals. To see this, for a set of that density some positive shift has intersection of density at least $\rho^2/4$ with the original set, by counting its pairs in increasing order. Iterate $e-1$ times, taking the initial length large enough for the fixed number of steps. This gives a translate of all subset sums of $e-1$ positive shifts, allowing repetitions. Each step in forming those sums replaces a rational span $U$ of powers by $U+\beta^h U$ for $h>0$. A nonzero proper subspace cannot be invariant under this multiplication, since $\beta^h$ generates the field. Hence the dimension reaches $e$.

Separate the sites into their $q$ residue classes. In each class split into blocks of length $M$, a large fixed multiple of $m_0$, leaving fewer than $M$ sites at the end. Call a block dense if it has at least $\rho M$ visits. If there are at least $(s-o(1))n$ visits in total then the dense blocks cover at least $(s-\rho-o(1))n$ sites. Inside each dense block some aligned subblock of length $m_0$ has density at least $\rho$.

Suppose the visit radius is $\epsilon_n\to0$. In one such subblock record a choice of $e$ visiting exponents providing a rational basis. Relative to its start write these powers as $\beta^{a_1},\ldots,\beta^{a_e}$. For each $0\le j<e$ there are relations

~~~math
                D\beta^j=\sum_{i=1}^e c_{ji}\beta^{a_i}
~~~

with integer coefficients and a positive common denominator $D$. For the finitely many choices of basis these integers are bounded in terms of $\theta,\rho$. After reduction and multiplication by the phase argument at the subblock start, the first $e$ phases are therefore within $O_{\theta,\rho}(\epsilon_n)$ in turns of elements of $D^{-1}\mathbb Z/\mathbb Z$. Record those choices. The monic integral recurrence for $\beta$ has constant term of modulus one. It propagates the recorded phases in both directions to the whole block with error $O_{M,\theta,\rho}(\epsilon_n)$.

Thus each block either has a single label for being sparse or one of at most $C_{\theta,\rho}M$ labels describing all its phases to this accuracy. The number of joint labels is at most

~~~math
            \exp\left(\frac nM\ln(1+C_{\theta,\rho} M)\right).
~~~

The factor multiplying $\epsilon_n$ may grow rapidly with $M$. We hold $M$ fixed until after the prime limit.

## Counting one label

Let $I$ be the union of the dense blocks for one label. Subtract one frequency with that label from all the others. On the resulting set $S$ of the same size, the phases on $I$ are within $\gamma_n=O_{M,\theta,\rho}(\epsilon_n)$ of zero. Choose an integer alphabet size $Q$ tending to infinity with $Q\le n$ and $Q\gamma_n\to0$. Let $V$ be the set of distinct sums of the powers on $I$ with digits $0,\ldots,Q-1$.

Then $\ln |V|\ge H|I|-o(n)$. In fact the [determinant and norm argument](the-largest-subset-of-a-band-with-slowly-growing-doubling.md#an-upper-bound-for-every-subset) applies to this alphabet since $(nQ)^d e^{nH}<p$ eventually. Use the [small alphabet estimate (6)](../2026-12-19/a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-error-for-smaller-alphabets) at scale $e^H$ so that $Q$ may grow arbitrarily slowly.

For completeness, restrict the unnormalized Fourier matrix to rows $S$ and columns $V$, choosing one digit representation per column. Each entry is $e^{\mathrm i z}$ with $|z|\le2\pi nQ\gamma_n$, linear in the centered phases of that row. Taylor approximation through degree $k=\lceil 4\pi\mathrm e nQ\gamma_n\rceil=o(n)$ has entrywise error at most $1/2$ by the integral remainder. The approximating matrix has rank at most $\binom{n+k}k=\exp(o(n))$, by counting monomials in the row variables. Projection onto its column space retains at least $3|S||V|/4$ in squared Frobenius norm. Since the Fourier matrix has operator norm $\sqrt p$, the retained norm squared is at most $p\exp(o(n))$. Hence

~~~math
                      |S|\le p\exp(-H|I|+o(n)).
~~~

Sum over the joint labels, take the prime limit, then let $M$ grow and $\rho$ decrease to zero. This proves (1). The argument applies also to any count requiring at least $(s-o(1))n$ visits.

## Comparing with the original band

At $s=1/4$ put $`A=\{u:n/4\le|T(u)|\le n/3\}`$. For a fixed unit of sufficiently small positive $H$, (1) gives

~~~math
        \lim_p\frac1n\ln\frac{|A|}{W_r}
                =H/4-I(1/4).
~~~

This is the same rate as the loss in passing to the [largest subset with slowly growing doubling](the-largest-subset-of-a-band-with-slowly-growing-doubling.md#what-the-maximum-measures). The Abel average and the visit condition require no maximization over sets. In the [integer comparison](a-short-prefix-and-the-mean-distance-in-a-prime-cycle.md#two-integer-counts) one can dispense with exponential sums throughout the finite statement.
