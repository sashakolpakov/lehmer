# The quadratic Fourier weight and the Abel limit on the prime cycle

Let $p$ have $n$ bits and let $x$ have order at least $n$ in $`\mathbb F_p^\times`$. For an integer $2\le q\le n$ put $b=nq$ and $`e_p(z)=\exp(2\pi i z/p)`$. Use division in the prime field in

```math
 w(k)=\prod_{i=0}^{n-1}
        \left|\frac1q\sum_{a=0}^{q-1} e_p(akx^i/b)\right|^2 ,
 \qquad P=\frac1p\sum_{k=0}^{p-1} w(k) .
```

In particular $q=2$ uses just a product of squared cosines. Define

```math
 \boxed{\displaystyle
 R(p,x,q)=\frac1p\sum_{k=0}^{p-1}
            \left(\frac{p^2-1}{12}-\frac{k(p-k)}2\right) w(k) .}       \tag{1}
```

The weight sums to zero. Although the two signs can have very large contributions, $R$ is positive.

## A finite bound for the minimum

Let $`H_D`$ be the smallest positive log Mahler measure of an algebraic unit of degree at most $D$, and $`h=\inf_D H_D`$. Write $u=(\ln2)/3$ and $`h_n'=\min(u,H_{n-1})`$. For all sufficiently large $n$, uniformly in $2\le D\le n/\ln^5 n$ and $2\le q\le n$,

```math
 \boxed{\displaystyle
 n h_n'(1-C/q^2)-O(1)
       \ \le\ \ln\min_{p,x} R(p,x,q)
       \ \le\ nH_D+O(D\ln n) .}                                     \tag{2}
```

All constants are absolute. In particular for $q=\lceil\sqrt n\rceil$ the lower bound is $`n h_n'-O(1)`$. For **every** $q=q(n)\to\infty$ in this range,

```math
             \lim_{n\to\infty}\frac1n\ln\min_{p,x} R(p,x,q)=h .          \tag{3}
```

Here $`h<u`$ by the [degree-ten example](the-sharp-scale-for-products-in-a-fixed-number-field.md#a-fixed-example). For ordinary binary digits we obtain

```math
  \frac{\min(h,(\ln2)/68)}{96}
    \le\liminf_n\frac1n\ln\min_{p,x} R(p,x,2)
    \le\limsup_n\frac1n\ln\min_{p,x} R(p,x,2)\le h .                   \tag{4}
```

Thus proving exponential growth of the signed sum (1) with $q=2$ along any unbounded set of bit lengths suffices for uniform exponential growth of the ordinary subset sums. Establishing a positive exponent remains open.

## The Abel average before the limit

For $K\ge1$ take $`0<r<1`$ with $r/(1-r)^2=K^2$ and put

```math
 F_K=\frac{1-r}{1+r}\sum_{k\in\mathbb Z} r^{|k|} w(k),
                  \qquad R_K=K^2(F_K-P).
```

The periodic series may be summed over a single period. Then $`R_K`$ increases to $R$, and uniformly for $`1\le K<\infty`$,

```math
 \begin{aligned}
 \ln\min_{p,x} R_K
     &\ge \min\{\ln K,n h_n'(1-C/q^2)\}-O(1),
 \\ \ln\min_{p,x} R_K
     &\le \min\{\ln K,n H_D\}+O(D\ln n).
 \end{aligned}                                                       \tag{5}
```

For $q\to\infty$ the graph of $`n^{-1}\ln\min R_{\exp(nt)}`$ therefore converges uniformly for $`0\le t<\infty`$ to $\min(t,h)$. The question is whether the interval of slope one has positive length.

Let $`Y=b^{-1}\sum_{i<n}U_i x^i`$ for independent uniform digits in $`\{0,\ldots,q-1\}`$. Take an independent copy $Y'$ and set $m(a)=\Pr(Y-Y'=a)$. Then $P=m(0)$ and $`w(k)=\sum_a m(a)e_p(ka)`$. Summing the geometric series gives, with $`\lambda_a=4\sin^2(\pi a/p)`$,

```math
 F_K=\sum_a\frac{m(a)}{1+K^2\lambda_a},
 \qquad R_K=\sum_{a\ne0}\frac{m(a)}{K^{-2}+\lambda_a},
 \qquad R=\sum_{a\ne0}\frac{m(a)}{\lambda_a}.                       \tag{6}
```

For the last identity, the bracket in (1) has mean zero and its image under $2f(k)-f(k+1)-f(k-1)$ is $`p\mathbf1_{k=0}-1`$. Fourier inversion gives (6). This identifies the second order term of the Abel average after subtracting its limit. Even $`R_p`$ is between $16R/17$ and $R$ since $`\lambda_a\ge16/p^2`$ off zero.

The term $k=0$ gives $`F_K\ge(1+4K^2)^{-1/2}`$. Thus for $K\le1/(8P)$ we have $`R_K\gg K`$. Using monotonicity from that point onward yields

```math
                       R_K\gg\min(K,1/P),\qquad R\gg1/P .             \tag{7}
```

Here $P\le1/8$ eventually, uniformly. Indeed the [uniform digit moment estimate](../2026-12-19/the-largest-uniform-digit-atom-and-all-its-fourier-moments.md#consequence-for-ordinary-powers-in-a-prime-cycle) at moment two gives $`-\ln P\ge(1-C/q^2)n h_n'`$. The [degree estimate (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) gives $`h_n'\gg1/\ln^3 n`$. For bounded $q$ one may instead condition on the locations of the digits in $`\{0,1\}`$ and on all remaining digits. On $m$ such locations the [binary peak bound](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives maximum mass at most $(m+1)^{-1/96}$, since the powers and zero are distinct. The binomial number of these locations tends to infinity in probability. This proves the lower bounds in (2) and (5). For (4) use the same binary peak estimate and the [one-in-sixty-eight bound (2)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime).

## A harmonic sum controls every scale at once

Write $`\|a\|_p`$ for the least absolute residue. For $a\ne0$ put $`l(a)=p/\|a\|_p`$. Let

```math
 L=\sum_{a\ne0}m(a)l(a),\qquad
 J=\sum_{a\ne0}\sqrt{m(a)}\,l(a).
```

The inequalities $`\lambda_a\ge16/l(a)^2`$ and $2uv\le u^2+v^2$ give

```math
 R_K\ll\min\{KL,J^2\},\qquad
 \left|\sum_{k\in I}w(k)-|I|P\right|\ll L                           \tag{8}
```

for every interval of consecutive integers $I$. For the first bound use $\sum m(a)l(a)^2\le J^2$. The second follows by summing each nonconstant character on $I$.

Fix a nontorsion unit $\theta$ of degree $d\le n$ and log measure $H\le1$. Put $X=2^n$. For the **unscaled** native digit sum at $\theta$, write $\nu(f)$ for the probability of difference $f$ between two independent copies. Define

```math
 Z=\sum_{f\ne0}\sqrt{\nu(f)},\qquad
 Z^2\le \#\{f:\nu(f)>0\}\le e^{nH}(1+4nq)^d.                          \tag{9}
```

The first inequality is Cauchy. For the second, divide each embedding coordinate by $`\max(1,|\sigma\theta|)^n`$. All points have maximum norm at most $nq$ and distinct points are separated by at least $e^{-nH/d}$ by the integer norm. Packing balls in real dimension $d$ gives the bound.

For each $n$-bit prime admitting a reduction of $\theta$, take the maximum over all these reductions. Then

```math
          \sum_p\max_x L\ll Xn^3,\qquad
          \sum_p\max_x J\ll Xn^3 Z.                                  \tag{10}
```

Indeed a nonzero $f$ reducing to $ba$ at such a prime, for an integer $`0<|a|\le X`$, forces $p$ to divide the absolute norm of $f-ba$. This norm is nonzero since at a contracting embedding $`|f|<nq=b`$. Its log is at most $nH+d\ln(b(1+X))=O(n^2)$. For each $a$ there are at most $O(n)$ prime divisors of the stated size. Summing $`X/|a|`$ times this bound costs $O(Xn^2)$ per $f$, already sufficient for (10). We used $\sqrt{\sum\nu(f)}\le\sum\sqrt{\nu(f)}$ when several differences reduce to the same residue. A difference reducing to zero contributes nothing. In particular this argument requires no injectivity or estimate for the number of representations of any one sum.

## Choosing the prime

Use $\theta$ attaining $`H_D`$, so $`H_D\le\ln((1+\sqrt5)/2)`$. The [uniform degree-one count](../2026-12-20/prime-ideal-counts-at-exponential-degrees.md) gives $\gg X/(nd)$ primes admitting a reduction. Indeed the absolute field discriminant has log at most $`d\ln d+2(d-1)H_D`$ by the Vandermonde determinant bound. Remove primes dividing a norm of $\theta^j-1$ for $`1\le j<n`$. This costs polynomially many primes since each log norm is at most $`d\ln 2+jH_D`$. All remaining reductions have order at least $n$.

By (10) there is a remaining prime with $L\le n^7$ and $J\le n^7 Z$ at every such reduction. Combining (8) and (9) proves the upper bounds in (2), (4) and (5), simultaneously at all scales $K$ for the chosen $q$. For the limiting assertions alone the usual prime ideal theorem in each fixed field suffices.

For a fixed unit one can also sum (10) over $2\le q\le n$ and allow one more factor of $n$ in both bounds. Apart from $O(X/n^4)$ primes, the same estimates then hold for every reduction and every alphabet. This is useful because the upper estimate in (8) retains the actual difference probabilities. The [individual estimate](fourier-mass-on-every-interval-at-one-multiplier.md) gives a version where the field can be selected after the prime.

## Keeping the binary product fixed

Set $q=2$ throughout, including the denominator $2n$. Raise the **same** function $w(k)$ to an integer power $m$ before using (1) and the Abel average. Denote the resulting quantities by $`R^{(m)},R_K^{(m)},P^{(m)}`$. For $1\le m\le\lceil(\ln n)\ln\ln n\rceil$ and the same degree range as in (2),

```math
 \boxed{\displaystyle
 \begin{aligned}
 \min\{\ln K,(1-Ce^{-cm})n h_n'\}-O(1)
       &\le \ln\min_{p,x} R_K^{(m)}
       \\ &\le \min\{\ln K,nH_D\}+O(D\ln n).
 \end{aligned}}                                                       \tag{11}
```

The case $K=\infty$ means $R^{(m)}$. Thus any $m\to\infty$ in this range recovers the full curve in (5) and the exact limit in (3). At $m=\lceil(\ln n)\ln\ln n\rceil$ the lower estimate for $\ln\min R^{(m)}$ is $`n h_n'-O(1)`$. Estimate (4) remains the conclusion at the first power.

To prove this, $w^m$ corresponds to the sum of $m$ independent binary readings. For $z$ in turns write $\delta$ for its distance to an integer and put $a=\sqrt{\pi m}$. Then

```math
 |\cos(\pi z)|^{2m}\le e^{-\pi^2 m\delta^2}
       \le g_a(z)=
       \frac{\sum_{j\in\mathbb Z} e^{-\pi a^2(j+z)^2}}
            {\sum_{j\in\mathbb Z} e^{-\pi a^2 j^2}} .
```

Indeed integrate $\tan t\ge t$ for the first inequality and pair opposite indices at the nearest representative for the second. By Poisson summation $`g_a`$ is the characteristic function of the integer Gaussian with weights proportional to $\exp(-\pi j^2/a^2)$. Average the product of these inequalities on the prime cycle. Apply the [common-width Gaussian estimate (4)](../2026-12-19/the-largest-uniform-digit-atom-and-all-its-fourier-moments.md#gaussian-probabilities-at-variable-widths) with $`t=\exp(h_n')`$, which is bounded above and below. The [relation determinant bound (4)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#an-ordinary-prime-field-estimate-with-no-totient-condition) gives lattice cost $`n h_n'`$ at this threshold. The denominator $2n$ does not change the kernel. Hence

```math
                  -\ln P^{(m)}\ge(1-Ce^{-cm})n h_n'.
```

Enlarge $C$ to include the bounded $m$ below the Gaussian threshold. Also $P^{(m)}\le P^{(1)}$ since $0\le w\le1$. Formula (7) proves the lower bound.

For the upper bound use $\theta$ attaining $`H_D`$ as before. Its contracting conjugate of smallest modulus has modulus at most $`e^{-H_D/d}`$. Even though the new digit differences can reach $m$, at this embedding every difference satisfies

```math
      |f|\le \frac{m}{1-e^{-H_D/d}}
          \ll m d\ln^3 n\ll n\,\frac{\ln\ln n}{\ln n}<2n
```

eventually, by the degree bound and $d\le n/\ln^5 n$. Thus $f-2na$ is nonzero for every integer $a\ne0$. Bounds (9) and (10) apply with digit difference bound $m$ in the packing and the **unchanged** denominator $2n$ in the norm. The digit probabilities need not be uniform there. Summing the prime exclusions over these powers still leaves a prime at which (8) gives the claimed upper bound simultaneously for all $m,K$.

For $m\to\infty$ outside this range with $m=o(n)$, the same limiting conclusions hold by using each fixed field first. Indeed its contracting bound is $`O_\theta(m)=o(n)`$. No comparison of signed sums by monotonicity in $m$ is used.
