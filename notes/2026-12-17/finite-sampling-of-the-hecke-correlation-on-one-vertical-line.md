# Finite sampling of the Hecke correlation on one vertical line

A finite set of values on the line of absolute convergence $`\Re s=13`$ gives a certified lower bound on the number of ordinary subset sums. The approximation error is uniform over the actual score coefficients and requires no cutoff for the first dyadic drop. One quarter-period shift removes cancellation between the two powers of the dyadic Hecke polynomial.

Write $`G_w`$ for the minimum of $`2^{\deg P}\|P^{[w]}\|_1`$ over minimal polynomials of nontorsion algebraic units, where $`P^{[w]}`$ raises each root to its $`w`$th power with multiplicity. The benchmark $`T_w`$ is this score at the degree-ten Lehmer polynomial. The first dyadic drop, if it exists, is the least $`D\in\{64,128,256,\ldots\}`$ with $`G_D<T_D`$. For $`m=2^v u`$, $`u`$ odd, put $`w(m)=64\cdot 2^v u^4`$, $`\eta_m=(G_{w(m)}/1024)\bmod2`$, and $`I=\{m:\eta_m-\eta_{2m}=1\}`$. Using the Ramanujan coefficients $`\tau(n)`$ of the modular discriminant $`\Delta`$, define

~~~math
 H(z)=\sum_{m\in I}\Delta(mz)=\sum_{n\ge1}a_n e^{2\pi inz},\qquad
 R(s)=\frac{\sum_{n\ge1}a_n\tau(n)n^{-s}}{\sum_{n\ge1}\tau(n)^2 n^{-s}}
        =\sum_{n\ge1}c_n n^{-s}\qquad(\Re s>12).
~~~

The original dyadic theorem gives $`I=\varnothing`$ without a drop. With a drop it is finite and its sole power of two is $`A=D/128=2^a`$, with $`a\ge2`$. The certified prefix ensures $`1,2\notin I`$ in either case. [Dyadic support](the-critical-period-at-the-original-dyadic-first-drop.md) · [Euler factors of the correlation](the-level-one-hecke-trace-and-a-convergent-correlation-at-the-first-drop.md#computing-the-correlations)

## A finite certificate

For positive integers $`K,N`$, take the following finite complex number and real error bound.

~~~math
 s_k=13+\frac{(2\pi k+\pi/2)i}{\ln2},\qquad
 J_{K,N}=\frac{1-i/4}{K}\sum_{k=0}^{K-1}\sum_{n=1}^N c_n n^{-s_k},
 \qquad e_{K,N}=\frac1{20K}+\frac1{10N}.
~~~

The necessary coefficients are integers recovered successively from $`c_n=a_n\tau(n)-\sum_{d\mid n,\ d<n}c_d\tau(n/d)^2`$. Thus the formula uses only the first $`N`$ Fourier coefficients of $`H`$. If the full values $`R(s_k)`$ are available, omit the truncation and the term $`1/(10N)`$. Certified evaluation errors can be added to the bound by the triangle inequality.

There exists a complex number $`J`$ with $`|J_{K,N}-J|\le e_{K,N}`$ for all $`K,N`$. Without a drop $`J=0`$. After a drop its size satisfies

~~~math
                 \frac9{952} A^{-15}\le |J|^2\le 2 A^{-15}.          \tag{1}
~~~

In particular put $`V=|J_{K,N}|+e_{K,N}`$. For every prime $`p`$ with $`n=\lceil\log_2 p\rceil`$ and every $`x\in\mathbb F_p^\times`$ of order at least $`n`$, the first $`n`$ powers have more than $`e^{n/55}`$ distinct ordinary subset sums whenever

~~~math
                       n\le2048\left(\frac{9}{952V^2}\right)^{1/15}.
                                                                    \tag{2}
~~~

Indeed in the drop case (1) bounds $`A`$ from below, and the benchmark holds at $`D/2=64A`$. The score-to-growth theorem covers $`n\le32(D/2)=2048A`$. Without a drop all dyadic widths are available.

If $`|J_{K,N}|>2e_{K,N}`$, a drop has occurred and (1) identifies its width uniquely. The interval from $`|J_{K,N}|-e_{K,N}`$ to $`|J_{K,N}|+e_{K,N}`$ then has endpoint ratio less than three. In (1) successive possible positive intervals for $`|J|`$ are separated by a ratio of at least $`2^{15/2}\sqrt{9/1904}>12`$. These are implications of finite measured data. The sampling bound itself gives neither a detected drop nor a uniform positive exponent at all widths. [Transfer from one certified benchmark width](ordinary-subset-growth-far-beyond-one-certified-score-width.md)

## Uniform approximation on the vertical line

The Euler formula expresses $`R(s)=\sum_{m\in I} b_m(s)`$, with $`b_m`$ multiplicative in $`m`$. For a prime $`q`$ write $`t_j=\tau(q^j)`$ and $`t_{-1}=0`$. For $`j\ge1`$ and $`y=q^{-s}`$ the local factor is

~~~math
                    b_{q^j}(s)=y^j\frac{t_j-q^{22}y t_{j-2}}{1+q^{11}y}.
~~~

Expand the denominator geometrically. At $`\Re s=12`$ the sum of the absolute values of the resulting terms is at most
$`3(j+1)q^{-13j/2}`$. In fact Deligne gives $`|t_j|\le(j+1)q^{11j/2}`$, the numerator correction costs an additional relative factor at most $`1/q`$ in this estimate, and $`(1+1/q)/(1-1/q)\le3`$. Multiplication over primes bounding $`b_m`$ gives $`3^{\omega(m)}d(m)m^{-13/2}\le m^{-7/2}`$, since $`3^{\omega(m)}\le m^2`$ and the number of divisors $`d(m)\le m`$. Absolute convergence and the certified initial indices therefore give

~~~math
          \sum_{n\ge1}|c_n|n^{-12}
          \le\sum_{m\ge3}m^{-7/2}
          \le\int_2^\infty x^{-7/2}\,dx=\frac1{10\sqrt2}.            \tag{3}
~~~

This estimate uses the Euler factors of the quotient. The separate Dirichlet series defining its numerator and denominator are only needed in their common half-plane of absolute convergence.

The average over $`k`$ preserves exactly the terms at powers of two in the infinite mean. Indeed, for a positive integer $`n`$ other than a power of two, write $`\|\log_2 n\|`$ for the distance to the nearest integer. The nearest power $`2^j`$ on the logarithmic scale lies between $`n/\sqrt2`$ and $`n\sqrt2`$. Since $`|n-2^j|\ge1`$, the mean-value theorem gives $`\|\log_2 n\|\ge1/(n\sqrt2\ln 2)>1/n`$. The geometric progression in $`k`$ then has average of modulus at most $`1/(2K\|\log_2 n\|)<n/(2K)`$. Here $`|\sin(\pi t)|\ge2\|t\|`$. The absolute convergence in (3) permits termwise averaging.

Let $`J`$ be the resulting infinite mean multiplied by $`1-i/4`$. Summing the finite-average error using (3) costs at most $`(5/4)/(20\sqrt2 K)<1/(20K)`$. The Dirichlet truncation at $`N`$ costs at most $`(5/4)/(10\sqrt2 N)<1/(10N)`$. This proves the claimed uniform error, including when complete values of the correlation are sampled.

## The dyadic Hecke invariant

All Dirichlet terms from $`b_m`$ have indices divisible by $`m`$, so only $`b_A`$ contributes to $`J`$ after a drop. At two put $`r=2^{11/2}`$, $`\xi_j=\tau(2^j)/r^j`$, and choose $`\phi\in(0,\pi)`$ with $`2\cos\phi=-24/r`$. The Hecke recurrence gives $`\xi_j=\sin((j+1)\phi)/\sin\phi`$. At each sample the dyadic variable $`2^{-s_k}=-i\,2^{-13}`$. Substitution in the local factor gives

~~~math
               J=(-i)^a A^{-15/2}(\xi_a+i\xi_{a-2}/4).
~~~

Write $`v=\xi_a`$ and $`w=\xi_{a-2}`$. The two sine arguments differ by $`2\phi`$, so

~~~math
   v^2+w^2-2\cos(2\phi)vw=4\cos^2\phi=9/32,
       \qquad \cos(2\phi)=-55/64.
~~~

The eigenvalues of this quadratic form are $`9/64`$ and $`119/64`$. Thus $`18/119\le v^2+w^2\le2`$. Since $`A^{15}|J|^2=v^2+w^2/16`$, (1) follows.

## One real sample and a quartic width

There is also a test with a single value on the positive real axis. For an integer $`K\ge1`$ set $`s=12+12(K+1)\ln(K+1)`$. Then

~~~math
 \begin{aligned}
  |R(s)|<\tfrac12 K^{-s}
  \quad\Longrightarrow\quad
  Y_n(x)>e^{n/55}\quad\text{at every eligible prime input with}\quad
  n\le\frac{6144 K^4}{17\cdot39^4} .
 \end{aligned}                                                        \tag{4}
~~~

Here a certified interval for the real correlation suffices. Its required absolute precision can be of order $`K^{-s}`$. For example, truncation of the Dirichlet quotient after $`K`$ terms costs less than $`K^{-s}/10`$ by (3) and the estimate below.

First, (3) separates the two possibilities without knowing the first drop. If $`c_1,\ldots,c_K`$ all vanish, then

~~~math
                 K^s |R(s)|\le\frac{1}{10\sqrt2}
                   K^{12}\left(\frac{K}{K+1}\right)^{s-12}<1/10 .
~~~

This uses $`\ln(1+1/K)\ge1/(K+1)`$. Conversely, if $`j\le K`$ is the first index with a nonzero coefficient, the analogous bound for the tail after $`j`$ is less than $`j^{-s}/10`$ because $`s-12\ge12(j+1)\ln(j+1)`$. Integrality gives $`|c_j|\ge1`$, hence $`|R(s)|>(9/10)K^{-s}`$. The hypothesis of (4) thus certifies that all coefficients through $`K`$ vanish.

It remains to relate the first nonzero coefficient to the original score width. If there is a drop, put $`U=(17D/384)^{1/4}`$, $`c_*=(18/289)^{1/4}`$, and $`y=c_*U`$. We prove that the first nonzero Dirichlet coefficient occurs before $`39U`$. Every active index has width less than $`17D/6=64U^4`$. Every odd $`u\le y`$ prime to 31 is selected at the start of its doubling ray. Indeed a loss at $`w(u)=64u^4\le3D/17`$ would propagate to $`D/2`$, which is known to attain the benchmark by the definition of $`D`$. Such a ray has a last selected index $`m=2^v u\in I`$. Its width $`64mu^3<64U^4`$ gives $`m<U^4/u^3`$. [Width bounds and propagation of losses](the-odd-ramification-and-height-of-the-original-first-drop-cm-value.md#locating-one-summand-at-each-large-odd-prime)

For $`y\ge3`$, choose $`u\le y`$ from the sequence consisting of $`3^j b`$ with $`j\ge0`$ and $`b\in\{3,5,7,9\}`$. The intervals $`3^j[3,9]`$ cover the range, and consecutive choices within each interval differ by a factor at most $`5/3`$. We can therefore take $`u\ge3y/5`$. Every divisor of $`m=2^v u`$ has nonzero Ramanujan coefficient. The Hecke recurrences give $`v_2(\tau(2^h))=3h`$ and $`v_3(\tau(3^h))=2h`$, using $`\tau(2)=-24`$ and $`\tau(3)=252`$. At five and seven only the first powers can occur, and $`\tau(5)=4830`$, $`\tau(7)=-16744`$.

Choose the smallest active divisor $`h`$ of $`m`$. The Dirichlet series $`b_h(s)`$ begins at $`h`$ with coefficient $`\tau(h)`$ by multiplicativity. Each other active term is supported on multiples of its own index, and no other active index divides $`h`$. Hence $`c_h=\tau(h)\ne0`$, and

~~~math
                  h\le m\lt U\left(\frac5{3c_*}\right)^3<39U .
~~~

For $`y<3`$, use the active power of two $`A=D/128=(3/17)U^4`$ instead. Its coefficient is $`\tau(A)\ne0`$ because $`A`$ is the only active power of two. Here $`A<(3/17)(3/c_*)^3U<39U`$. Both constants follow by taking fourth powers and substituting $`c_*^4=18/289`$. Thus vanishing through $`K`$ forces $`K<39U`$ after any drop. The previously proved growth through $`16D=(6144/17)U^4`$ gives (4). Without a drop all widths are covered. The unconditional numerical range from a separate entropy argument is already 2,600,000. Extending that range through (4) requires a certified small value of this real correlation. [Unconditional finite range](ordinary-binary-subset-growth-through-2600000-positions.md)
