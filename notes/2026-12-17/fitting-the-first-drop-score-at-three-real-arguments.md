# Fitting the first-drop score at three real arguments

Let $`P`$ range over minimal polynomials of nontorsion algebraic units. Raise all its roots to the $`m`$th power with multiplicity to form $`P^{[m]}`$. Set $`g_m=\min_P\ln(2^{\deg P}\|P^{[m]}\|_1)`$, where the norm sums absolute coefficients, and $`h=\inf_P\ln M(P)`$. A first drop means that some unit has Mahler measure below that of the degree-ten Lehmer polynomial, equivalently that this polynomial loses the dyadic score comparison. [Arithmetic equivalence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

For $`|q|<1`$ write $`k_m(q)=q^m/(1+q^m)`$ and form

~~~math
 B(q)=\sum_{m\ge1}g_m k_m(q),\qquad
 E_0(q)=\sum_{m\ge1}m k_m(q),\qquad J(q)=\sum_{m\ge1}k_m(q).
~~~

The function $`E_0+1/24`$ is a weight-two Eisenstein series of level two. The second term is $`J(q)=D(q)-2D(q^2)`$ for the divisor series $`D(q)=\sum_{n\ge1}d(n)q^n`$. [Weight-two formula](the-sharp-error-of-modular-approximation-for-the-ordinary-score-series.md) · [Divisor series and its period function](https://arxiv.org/abs/1111.0931)

## Exact error at three arguments

Take $`r=e^{-1/X}`$ and a fixed $`C\ge0`$. At each radius fit the two coefficients anew. Define

~~~math
 L_C(X)=\inf_{\substack{a\in\mathbb C\\0\le c\le C}}
       \max_{q\in\{r,r^2,-r\}} |B(q)-aE_0(q)-cJ(q)|.
~~~

If a unit attains $`h`$, write $`\mu`$ for the Cesàro mean of $`g_m-mh`$ over odd $`m`$. Then

~~~math
 \lim_{X\to\infty}\frac{L_C(X)}{X\ln X}
        =\frac{\max(0,\mu-C)}{3}.
 \tag{1}
~~~

If no unit attains $`h`$, the limit is $`+\infty`$ for every finite $`C`$. Thus a finite upper bound along an unbounded sequence of radii implies attainment and hence a positive measure gap. For $`C=16\ln2`$, a first drop forces the limit to be at least $`\tfrac{40}{3}\ln2`$. Persistence gives $`L_C(X)=O(X)`$, even on the entire circle after fitting the benchmark coefficients. An independent upper bound strictly below $`\tfrac{40}{3}\ln2`$ on the normalized three-point error along any unbounded sequence would prove benchmark optimality. This estimate for the actual minima remains open. [Benchmark circle bound](a-divisor-eisenstein-correction-on-the-whole-circle-for-the-ordinary-scores.md) · [Odd mean and its degree bounds](the-sharp-error-of-modular-approximation-for-the-ordinary-score-series.md#applying-the-estimate-to-the-minima)

## Proof

Suppose first that $`h`$ is attained at degree $`d`$. Then $`0\le g_m-mh\le 2d\ln2`$. The odd mean $`\mu`$ exists by the finite family of eventual minimizers and equidistribution on the closure of their odd powers. At $`r`$ and $`r^2`$ the kernels against these bounded coefficients sum to $`O_d(X)`$. At $`-r`$ the even part costs $`O_d(X)`$. The odd kernel there is $`-1/(e^{m/X}-1)`$. For $`m\le X`$ it is $`-X/m+O(1)`$, and the tail costs $`O_d(X)`$. By partial summation, the sum of $`(g_m-mh)/m`$ over odd $`m\le X`$ is $`(\mu/2)\ln X+o(\ln X)`$. Applying the same calculation to constant coefficients gives, uniformly in $`0\le c\le C`$,

~~~math
 \left(\frac{(B-hE_0-cJ)(q)}{X\ln X}\right)_{q=r,r^2,-r}
       =\left(0,0,-\frac{\mu-c}{2}\right)+o(1).
~~~

Since $`E_0(r)/X^2\to\int_0^\infty t/(e^t+1)\,dt>0`$, one has $`E_0(r^2)/E_0(r)\to 1/4`$. The exact level-two relation $`E_0(-r)=2E_0(r^2)-E_0(r)`$ gives the third coordinate. Refitting $`a`$ adds an arbitrary multiple of a vector tending to $`(1,1/4,-1/2)`$ in the normalization above. The minimizing multiple stays bounded since its first coordinate is part of the error. The limiting minimax problem at each $`c`$ is therefore

~~~math
 \inf_{t\in\mathbb C}\max\left(|t|,|t|/4,\big|(\mu-c+t)/2\big|\right)
      =|\mu-c|/3.
~~~

The triangle inequality gives the lower bound. The choice $`t=-(\mu-c)/3`$ attains it. Taking the closest $`c\in[0,C]`$ to $`\mu`$ proves (1).

If $`h`$ is unattained, the least winning degrees tend to infinity by bounded-degree finiteness, and root squaring gives $`u_m=2g_m-g_{2m}\to\infty`$. For any admissible fit $`F=B-aE_0-cJ`$ the three real arguments satisfy the exact identity

~~~math
 2F(r^2)-F(r)-F(-r)=\sum_{m\ge1}\frac{u_m-c}{\sinh(2m/X)} .
~~~

The kernel has total mass $`\tfrac12 X\ln X+O(X)`$ and every finite prefix costs $`O(X)`$. The right side divided by $`X\ln X`$ tends uniformly to infinity for $`0\le c\le C`$. The left side has modulus at most four times the three-point maximum. This proves divergence. Finally $`\mu<16\ln2`$ at the benchmark, while a smaller unit forces all sufficiently late winners to have degree at least 56, hence $`\mu\ge56\ln2`$ when the infimum is attained. These bounds give the stated first-drop threshold. [Root-squaring identity and degree comparison](the-sharp-error-of-modular-approximation-for-the-ordinary-score-series.md#the-three-values)

## A weaker estimate at two positive arguments suffices for a positive gap

Write $`A(X)=B(e^{-1/X})/E_0(e^{-1/X})`$. The modular normalization gives a direct alternative for the positive-gap question. If $`h=0`$, then

~~~math
 \limsup_{X=2^j\to\infty}
 \frac{(\ln X)^4}{(\ln\ln X)^3}
       \big(A(X/2)-A(X)\big)\ \ge\ \frac{27}{4}\ln2 .
 \tag{2}
~~~

In particular, a one-sided upper bound $`A(X/2)-A(X)=O((\ln X)^{-4})`$ in the sense $`A(X/2)-A(X)\le K/(\ln X)^4`$ at every sufficiently large dyadic $`X`$ proves a positive gap. This conclusion allows an unattained positive infimum. Establishing this one-sided estimate remains open.

Indeed $`A(X)`$ is a probability-weighted mean of $`g_m/m`$ with weights proportional to $`m/(e^{m/X}+1)`$. Hence $`A(X)\to h`$ since $`g_m/m\to h`$ and the total weight grows as $`(\pi^2/12)X^2`$. An actual minimizing polynomial has degree $`d_m=O(m)`$ by comparison with a fixed polynomial, and $`g_m/m\ge\ln M(P_m)`$. Louboutin's large-degree height bound, together with the positive separation from one in bounded degree, gives

~~~math
 \liminf_{m\to\infty}\frac{g_m}{m}
       \left(\frac{\ln m}{\ln\ln m}\right)^3\ge\frac94 .
~~~

Here $`(\ln\ln d)/\ln d`$ decreases eventually, and replacing $`d`$ by $`O(m)`$ preserves the asymptotic lower bound. The same bound holds for $`A(X)`$ with $`m`$ replaced by $`X`$. To see this retain only $`\epsilon X\le m\le X/\epsilon`$, on which the logarithmic factor is asymptotically constant for fixed $`\epsilon`$. By Riemann summation this window captures a proportion tending to one as $`\epsilon\downarrow0`$. [Louboutin's bound in Smyth's survey, §4.2](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)

If $`h=0`$, the sum of $`A(2^{j-1})-A(2^j)`$ over $`j>k`$ telescopes to $`A(2^k)`$. An eventual upper bound on these differences gives an upper bound on this sum even if some differences are negative. Integral comparison gives

~~~math
 \sum_{j>k}\frac{(\ln\ln(2^j))^3}{(\ln(2^j))^4}
 \ \sim\ \frac1{3\ln2}\left(\frac{\ln\ln(2^k)}{\ln(2^k)}\right)^3 .
~~~

A limsup in (2) strictly below the stated constant would violate the lower bound for $`A(2^k)`$.

There is an equivalent way to use the finite-radius fit at these two arguments. Define $`L_C^+(X)`$ as above with just $`r,r^2`$. For fixed $`c`$ its optimal error over $`a`$ is the absolute difference of the two normalized values of $`(B-cJ)/E_0`$ times $`E_0(r)E_0(r^2)/(E_0(r)+E_0(r^2))`$. This follows by equating the two errors with opposite signs. Uniformly for bounded $`c`$, subtracting $`cJ`$ changes each normalized value by $`O_C(1/X)`$. The prefactor is asymptotic to $`\pi^2 X^2/60`$. Thus if $`h=0`$,

~~~math
 \limsup_{X=2^j\to\infty}
 \frac{(\ln X)^4 L_C^+(X)}{X^2(\ln\ln X)^3}
       \ \ge\ \frac{9\pi^2\ln2}{80}.
~~~

In particular $`L_C^+(X)=O(X^2/(\ln X)^4)`$ on the dyadic scales would suffice. The sharper first-drop test in (1) uses the additional negative argument and controls attainment along any unbounded sequence of radii.
