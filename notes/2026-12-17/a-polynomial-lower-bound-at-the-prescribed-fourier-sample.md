# A polynomial lower bound at the prescribed Fourier sample

Let $`q\ge101`$ be prime with $`q\equiv-1\pmod3`$, put $`X=(q-1)/2`$ and $`I=\{X+1,\ldots,2X\}`$. Take the square-torus kernels with level parameter $`3q`$, the scalar $`a\equiv1\bmod3`$, $`3a\equiv2\bmod q`$, and the prescribed shear $`s_*`$ satisfying $`-27s_*=1\bmod q`$. Write $`S_s(v)=q\sum_{r\in I}v_r B_r^{a,s}`$ and $`\Pi(v)=|S_{s_*}(v)|^2/\sum_{s\ne0}|S_s(v)|^2`$. For the actual minima the array is $`v_r=\min(1,G_r/b^r)`$ for fixed $`b>1`$. [Definition and the positive-gap criterion](exact-benchmark-blocks-and-a-single-fourier-sample-for-a-positive-gap.md#one-sample-detects-an-arbitrary-positive-threshold)

**Theorem.** Every nonzero nonnegative array on $`I`$ satisfies $`\Pi(v)\ge1/(9q^3)`$. This order is attained, up to an absolute constant, by arrays supported on the first two indices. The arithmetic of the actual minima gives the additional lower bound $`\Pi(v)\gg_b4^{-D}/q`$, where $`D`$ is the largest least winning degree at a specified set of indices in the block. In particular, $`\Pi(v)\le q^{-1-\delta}`$ forces a winning degree at least $`(\delta\ln q-O_b(1))/\ln4`$ at one of those indices. At every prime $`q\ge401`$, the first three harmonics of the prescribed sample capture a fraction comparable to the effective support divided by $`q`$, with absolute constants. A fixed real linear combination gives the lower bound, and two harmonics can simultaneously miss it.

## The position of every kernel in the complex plane

Set $`\rho=e^{-2\pi}`$, $`u=r/q`$ and $`d_r=\rho`$ for $`3\nmid r`$, $`d_r=3\rho^3`$ for $`3\mid r`$. Define the angles

~~~math
 \theta_r=
 \begin{cases}
 (4\pi/3)(u-1/2)-2\pi/q & r\equiv1\pmod3,
 \\ (4\pi/3)(1-u)-2\pi/q & r\equiv-1\pmod3,
 \\ 0 & 3\mid r .
 \end{cases}
~~~

Writing $`q=6j-1`$, the left endpoint is $`3j`$, and the right endpoint $`6j-2`$. These formulas give $`0\le\theta_r\le2\pi/3`$. We will show termwise in $`r`$ that

~~~math
 \mathop{\mathrm{Im}}\big(e^{6i/q}q B_r^{a,s_*}\big)
           \ge d_r\left(\frac1q+\frac{\theta_r}{4}\right).
 \tag{1}
~~~

Use signs $`\varepsilon,\nu\in\{-1,1\}`$ with $`\varepsilon m\equiv r\bmod3`$ and $`\varepsilon k+\nu\equiv0\bmod3`$. The kernel formula assigns $`m\rho^{mk}`$ times a phase to this pair. The phase equals

~~~math
  e_q\big(-m(3k+2\varepsilon\nu)\big)\ e_3(\nu r)
       \exp\big(2\pi i(2\varepsilon k+4\nu/3)u\big),
 \qquad e_j(w)=\exp(2\pi i w/j).
~~~

Indeed $`(9s_*)^{-1}=-3\bmod q`$, $`a=2/3\bmod q`$ and $`3^{-1}=(q+1)/3\bmod q`$. Expanding $`-3(\varepsilon k+\nu a)(\varepsilon m-ar)`$ in the exponent of $`e_q`$ gives the formula. [Transformed kernel and the uniform frame bounds](recovering-every-score-coefficient-from-one-wild-orbit.md#choosing-one-scalar-for-all-coefficient-arrays)

Suppose first that $`3\nmid r`$. For each allowed $`m,k`$ there is exactly one sign pair. The first term, $`m=k=1`$, has phase $`e^{i\theta_r}`$. For the remaining terms use the endpoint $`u_0=1/2`$ if $`r\equiv1\bmod3`$, and $`u_0=1`$ if $`r\equiv-1\bmod3`$. At this endpoint the product of the last two phase factors is exactly one for every sign pair. Moreover $`|u-u_0|=3(\theta_r+2\pi/q)/(4\pi)`$. Hence the full phase angle has distance to a multiple of $`2\pi`$ at most

~~~math
     (3k+2)\left(\theta_r+2\pi(m+1)/q\right).
~~~

The additional rotation costs at most $`6/q`$. The absolute contribution to the rotated imaginary part from all $`mk\ge2`$, divided by $`\rho`$, is therefore bounded by $`0.041\theta_r+1/q`$. For explicit constants, $`m(3k+2)\le5mk`$ and the number of divisors of $`j`$ is at most $`j`$. With $`y=1/500>\rho`$, the coefficient of $`\theta_r`$ is bounded by $`5\sum_{j\ge2}j^2y^{j-1}<0.041`$. The coefficient of $`1/q`$ is bounded by $`\sum_{j\ge2}j^2(10\pi(j+1)+6)y^{j-1}<1`$, by differentiating the geometric series. Finally $`\sin z\ge z/3`$ on $`0\le z\le2\pi/3+6/101`$. The rotated leading term exceeds the possible tail loss by at least $`\rho(\theta_r/4+1/q)`$.

When $`3\mid r`$ write $`m=3m'`$. The two allowed sign pairs at each $`k`$ coprime to three give the same first phase factor and add to a real cosine after it. For $`m'=k=1`$, that real factor is $`2\cos(4\pi u/3)\le-1`$, and its phase factor is $`e_q(-3)`$. After rotation its imaginary contribution is at least $`3\rho^3\sin((6\pi-6)/q)`$. For the other pairs bound $`|\sin((6-2\pi m(3k+2\varepsilon\nu))/q)|`$ by $`(6+2\pi m(3k+2))/q`$. With $`y=\rho^3<500^{-3}`$, the remaining absolute contribution divided by $`3\rho^3`$ is at most

~~~math
       \frac2q\sum_{j\ge2} j^2(6+30\pi j)y^{j-1}<\frac{0.001}{q} .
~~~

Here $`j=m'k`$ and the factor two counts both sign pairs. The positive leading term gives (1) also on this residue class.

## Effective support and the degrees of nearby winners

Let $`w_r=d_r v_r`$. By (1), nonnegativity, and the upper frame bound $`\sum_{s\ne0}|S_s(v)|^2\le9q\sum_r w_r^2`$,

~~~math
 \Pi(v)\ge\frac{\left(\sum_{r\in I}w_r(1/q+\theta_r/4)\right)^2}
                    {9q\sum_{r\in I}w_r^2}
       \ge\frac{1}{9q^3}\frac{(\sum_r w_r)^2}{\sum_r w_r^2} .
 \tag{2}
~~~

For sharpness on unrestricted arrays, take $`r_0=(q+1)/2`$ and $`r_1=r_0+1`$. The real parts of $`qB_{r_0}^{a,s_*}`$ and $`qB_{r_1}^{a,s_*}`$ are respectively negative of magnitude comparable to $`3\rho^3`$ and positive of magnitude comparable to $`\rho`$. This follows from the leading terms, since the absolute tails are respectively $`O(\rho^6)`$ and $`O(\rho^2)`$ with bounds given by the geometric series above. Their imaginary parts have magnitude $`O(d_{r_i}/q)`$, by the same endpoint estimates since $`\theta_{r_1}=0`$. Take one positive coefficient on each of these two indices so the real parts cancel. The lower frame bound on the denominator then gives $`\Pi(v)\ll q^{-3}`$. This example uses freely chosen coefficients.

For the score array write $`E=\{j\in I:\theta_j\ge1/2\}`$. Each $`r\in I`$ has some $`j(r)\in E`$ with $`|r-j(r)|\le2`$. Indeed for $`r/q\le3/4`$ take a nearest index congruent to $`-1\bmod3`$, and on the other half take a nearest index congruent to $`1\bmod3`$, staying in $`I`$. The corresponding angle is at least $`\pi/3-(8\pi/3+2\pi)/q>1/2`$. For $`j\in E`$ write $`d(j)`$ for the least degree of any polynomial $`P`$ realizing $`G_j`$. Its log measure $`H_P`$ satisfies $`H_P\le h_0+20\ln2/j`$, by comparison with the benchmark score $`T_j\le 4^{10}e^{jh_0}`$. The standard score bounds for this same polynomial give

~~~math
 G_r\le4^{d(j)}e^{r H_P},\qquad G_j\ge2^{d(j)}e^{jH_P}.
~~~

Consequently $`v_{j(r)}\ge c_b2^{-d(j(r))}v_r`$ with $`c_b>0`$ independent of the width, even after clipping at one. Since $`d_{j(r)}=\rho\ge d_r`$ and each $`j`$ is used at most five times,

~~~math
 \Pi(v)\gg_b\frac{\left(\sum_r 2^{-d(j(r))}w_r\right)^2}
                         {q\sum_r w_r^2}
       \ge\frac{4^{-D}}q\frac{(\sum_r w_r)^2}{\sum_r w_r^2},
 \qquad D=\max_{j\in E}d(j).
~~~

This gives the claimed degree condition at a small sample. A constant lower bound for one fixed $`b>1`$ still requires control of the spread of the actual clipped minima. The sign calculation already rules out exponential decay for every nonnegative array on this prime progression.

## Three harmonics capture the full effective support at every large prime

Now allow every prime $`q\ge401`$. Put $`\eta=1`$ or $`-1`$ according to $`q\equiv\eta\bmod3`$, take the same scalar, and specify $`s_*`$ by $`27\eta s_*=1\bmod q`$. Let $`s_j=s_*/j\bmod q`$ for $`j=1,2,3`$. For every nonzero nonnegative array,

~~~math
 \frac{1}{32400q}\frac{(\sum_r w_r)^2}{\sum_r w_r^2}
       \le\max_{1\le j\le3}\frac{|S_{s_j}(v)|^2}{\sum_{s\ne0}|S_s(v)|^2}
       \le\frac{66}{q}\frac{(\sum_r w_r)^2}{\sum_r w_r^2} .
 \tag{3}
~~~

Indeed, the phase formula at $`s_*`$ gives a positive measure $`\mu`$ on the unit circle. Each admissible term of each row puts mass $`v_r m\rho^{mk}`$ at its phase $`e^{i\phi}`$. Since replacing $`s_*`$ by $`s_j`$ multiplies its phase angle by $`j`$, $`S_{s_j}(v)=\int e^{ij\phi}\,d\mu(\phi)`$. For $`3\nmid r`$ the leading atom has angle, modulo $`2\pi`$,

~~~math
 \frac{2\pi\eta}{q}-\frac{2\pi}{3}-\frac{4\pi\varepsilon\eta r}{3q},
 \qquad \varepsilon\equiv r\pmod3,\quad \varepsilon\in\{-1,1\} .
~~~

After subtracting $`2\pi\eta/q`$, this belongs to $`[0,2\pi/3]`$. For $`3\mid r`$ the two leading angles are $`6\pi\eta/q\pm4\pi\eta r/(3q)`$, and both belong to $`[2\pi/3,4\pi/3]`$ after subtracting $`6\pi\eta/q`$. These assertions follow from the leading terms $`m=1,3`$ respectively, both at $`k=1`$. Thus every leading atom has angular distance at least $`\pi/3-6\pi/q\ge1`$ from $`\omega=5\pi/3`$. Their total mass $`M`$ is between $`\sum w_r`$ and $`2\sum w_r`$. The remaining mass is less than $`0.01\sum w_r`$, since per single-sign row it is bounded by $`\rho\sum_{n\ge2} n^2\rho^{n-1}`$, and per two-sign row by $`6\rho^3\sum_{n\ge2}n^2 (\rho^3)^{n-1}`$.

Use the Fejér kernel

~~~math
 F_4(x)=1+2\sum_{j=1}^3(1-j/4)\cos(jx)=4\cos^2(x/2)\cos^2x .
~~~

It is at most four everywhere and less than $`0.90`$ for angular distance $`|x|\ge1`$. Indeed it decreases on $`[1,\pi/2]`$ and $`F_4(1)<0.90`$ by the alternating Taylor bounds for cosine. On $`[\pi/2,\pi]`$ the formula $`F_4(x)=\sin^2(2x)/(4\sin^2(x/2))`$ bounds it by $`1/2`$. Consequently $`\int F_4(\phi-\omega)\,d\mu(\phi)\le0.94 M`$. In particular the fixed combination

~~~math
 -2\sum_{j=1}^3 (1-j/4)\mathop{\mathrm{Re}}
                    \big(e^{-ij\omega}S_{s_j}(v)\big)
   =\mu(\mathbb S^1)-\int F_4(\phi-\omega)\,d\mu(\phi)
   \ge0.06\sum_r w_r .
~~~

The sum of the absolute coefficients on the left is three. Thus one of the three samples has magnitude at least $`(\sum w_r)/60`$. Conversely every sample has magnitude at most $`\mu(\mathbb S^1)\le2.01\sum w_r`$. The two frame bounds give (3).

The first two harmonics alone can simultaneously have share $`O(q^{-3})`$ in the two-index example on $`q\equiv-1\bmod3`$. At $`r_0=(q+1)/2`$, replacing $`u`$ by $`1/2`$ and dropping the first $`e_q`$ factor puts every pair of atoms at the two nontrivial cube roots of unity with equal masses. At $`r_1=r_0+1`$ it puts every atom at one. The first two moments of either of these two limiting measures agree. Choose positive row weights so the combined limit puts equal mass at the three cube roots. Each of its first two actual moments is $`O(q^{-1})`$ times this mass. Indeed each phase perturbation is bounded by $`O((m+1)(k+1)/q)`$, and its weighted series converges on each row. The lower frame bound proves the assertion. Thus the third harmonic detects a cancellation of both earlier ones, including their full Euler tails.
