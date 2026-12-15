# Testing one angular return for the exact binary growth rate

For a nontorsion algebraic unit $x$, write $g_1,\ldots,g_s$ for all its expanding conjugates, $H=\log M(x)=\sum_i\log|g_i|$, and $Y_n(x)$ for the number of distinct sums of subsets of $1,x,\ldots,x^{n-1}$. For an integer $q\ge1$ define the nonnegative real algebraic number

~~~math
 D_q=\sum_{i=1}^s(1-\Re g_i^{-q}).
~~~

**Finite test.** If $D_q\le1/200$ for some $q$, then $Y_n(x)\ge M(x)^n$ at every width and $\lim_{n\to\infty}Y_n(x)^{1/n}=M(x)$. It suffices to test integers $q$ with $M(x)^q\le200/199$. Indeed $1-e^{-qH}\le\sum_i(1-|g_i|^{-q})\le D_q$. All tests, including equality at a threshold, can be made by real algebraic arithmetic. The stopping bound is for this sufficient test on each input. Sources may have the exact rate even when none of their powers passes.

## An estimate in Hardy space

Set $w_i=g_i^{-q}$, $S=qH$ and $r=e^{-S}$. For $w_i=\rho_i\xi_i$ with $|\xi_i|=1$, use the finite Blaschke product

~~~math
 B(z)=\prod_i\frac{\rho_i-z/\xi_i}{1-\rho_i z/\xi_i}.
~~~

The product is real on the real axis, $B(0)=r$, and $|B|=1$ on the unit circle. Use normalized Haar measure there. For every real polynomial $\Phi$ with $\Phi(0)=1$, write $L(\Phi)$ for its nonconstant coefficient one-norm and $P_w$ for the Poisson kernel at $w$. Hardy's coefficient inequality applied to the derivative of $\Phi(B-1)$ gives

~~~math
 L(\Phi B/r)\le r^{-1}\left[L(\Phi)+\pi\left(
       \|\Phi'\|_2\sqrt{2(1-r)}
       +\sum_i\int |\Phi| P_{w_i}\right)\right].                       \tag{1}
~~~

Indeed for $f(z)=\sum a_j z^j$ analytic near the closed disk, the coefficient inequality for $f'$ gives $`\sum_{j\ge1}|a_j|\le\pi\|f'\|_1`$, with the right side the boundary integral norm. In the product derivative, $`\|B-1\|_2^2=2(1-r)`$ by the mean value identity. Each individual Blaschke factor has boundary derivative of magnitude $P_{w_i}$ and the others have modulus one. This proves (1) even when powered nodes coincide. [Hardy's coefficient inequality](https://mail.azjm.org/volumes/0502/0502-3.pdf#page=4)

Take $\Phi=1-7z/6+z^7/6$. Its tail is $4/3$, its derivative has boundary two-norm $7\sqrt{2}/6$, and its double zero at one gives $|\Phi(z)|\le(7/2)|1-z|^2$ on the circle by integrating the second derivative along the chord. The Poisson integral of $|1-z|^2$ is $2(1-\Re w)$. Consequently (1) is at most

~~~math
 \frac{4/3+\pi\big((7/3)\sqrt{D_q}+7D_q\big)}{1-D_q}<2
 \qquad (D_q\le1/200).
~~~

The strict inequality follows already from $\pi<22/7$ and $\sqrt{1/200}<71/1000$. The rational function $\Phi B/r$ has constant one, vanishes at the powered reciprocal nodes and is analytic on a neighborhood of the closed disk. Keep its numerator and multiply by a Taylor truncation of its inverse denominator, normalizing the denominator to have constant one. The truncations converge in coefficient one-norm, so some real polynomial retains the strict tail bound and every prescribed zero. Substituting $z^q$ gives a polynomial vanishing at all the original $1/g_i$ with the same tail. The binary rounding theorem then gives $Y_n(x)\ge c_x M(x)^n$ for large $n$. Apply this at multiples of each fixed width and use $Y_{kn}(x)\le Y_n(x)^k$. The matching upper rate follows by counting lattice points in the box of embeddings. [Rounding, concatenation and lattice count](exact-binary-growth-from-the-arguments-of-the-expanding-conjugates.md#counting-the-binary-words-at-every-width)

## A higher-order test for arbitrarily many exterior arguments

Let $\theta_i$ be the angular distance of $w_i$ from the positive real ray, in radians. For any integer $b\ge2$, the same conclusion holds if

~~~math
             b qH\le10^{-6},\qquad \sum_i(180 b\theta_i)^b\le1/100.     \tag{2}
~~~

Use $\Phi_b=1-\sum_{j=0}^{b-1}a_j z^{1+32j^2}$, the Lagrange interpolation filter with a zero of order $b$ at one. It has $L(\Phi_b)<5/4$, $|a_0|\le e^{1/16}$ and $|a_j|\le 2e^{1/16}/(32j^2)$ for $j\ge1$. Hence $`\|\Phi_b'\|_2\le3\sqrt b`$. Taylor's formula at one and $\deg\Phi_b\le33b^2$ give

~~~math
 |\Phi_b(e^{it})|\le(9/4)\min(1,(90b|t|)^b) .
~~~

Use the circular distance to zero for $|t|$. Indeed the $`b`$th derivative is bounded by $(5/4)(33b^2)^b$ on the disk and $b!\ge(b/e)^b$. [Filter coefficients and multiplicity](binary-subset-sums-on-arbitrary-conjugates-close-to-the-unit-circle.md#a-rational-interpolation-polynomial)

For $w=\rho e^{i\theta}$, $\rho\ge1/2$, integrate first over displacements $|v|\le|\theta|$ from its argument. This part of the Poisson integral costs at most $(9/4)(180b|\theta|)^b$. On the complement the circular distance of $\theta+v$ to zero is at most $2|v|$, and $P_\rho(v)\le\pi^2(1-\rho)/v^2$. Splitting at $|v|=1/(180b)$ gives

~~~math
 \int |\Phi_b|P_w\le (9/4)(180b|\theta|)^b+2600b(1-\rho).
~~~

Here $`\int_0^\infty\min(1,(av)^b)\,dv/v^2=a(1+1/(b-1))\le2a`$. Under (2), all $\rho_i\ge1/2$, $\sum(1-\rho_i)\le qH$ and $1-r\le qH$. Thus the right side of (1) is bounded by

~~~math
 e^{qH}\left[5/4+\pi\big(3\sqrt{2bqH}+9/400+2600bqH\big)\right]<2 .
~~~

The same polynomial truncation proves (2).

Let $s_c$ be the number of nonreal exterior conjugates, counting both members of each pair, and let $u$ be the number of distinct pairs of nonreal exterior arguments up to complex conjugation. Put

~~~math
 b=\lceil\log_2(100(s_c+1))\rceil,\qquad T=\lceil720\pi b\rceil .
~~~

Dirichlet's box argument on the $u$ doubled arguments gives some even $q\le2T^u$ for which every $\theta_i\le2\pi/T$, and all real exteriors have $\theta_i=0$. Thus the angular sum in (2) is at most $s_c2^{-b}\le1/100$. In particular

~~~math
                    H\le \frac{10^{-6}}{2bT^u}
 \quad\Longrightarrow\quad Y_n(x)\ge M(x)^n\quad(n\ge1).
~~~

As $H\to0$, a strict deficit in the limiting rate therefore requires $(u+1)\log\log(s_c+3)\gg \log(1/H)$. In particular $s_c\gg A/\log\log A$ with $A=\log(1/H)$ sufficiently large. The theorem allowing arbitrarily many roots on each of a fixed number of rays gives an independent bound in $u$ alone. [Exact-ray estimate](exact-binary-growth-from-the-arguments-of-the-expanding-conjugates.md)

## What a returning power implies for the algebraic conjugates

Suppose $x$ is reciprocal of degree $d$. Its $s$ expanding roots are paired with their inverses inside the disk. The nonzero integer $|N(x^q-1)|$ gives

~~~math
 1\le 2^{d-2s} e^{qH}\prod_i |1-g_i^{-q}|^2
   \le 2^{d-2s} e^{qH}\left(\frac{2D_q}{s}\right)^s.
~~~

The other $d-2s$ conjugates have modulus one. The last bound uses $|1-w|^2\le2(1-\Re w)$ and the arithmetic–geometric mean inequality. Thus when $D_q\le1/200$, the number of unit-circle conjugates is at least $(s\log(100s)-\log(200/199))/\log 2$. This excludes an angular return in whole signatures. It places no uniform lower bound on $H$ for a sequence with many unit-circle conjugates.

At a sufficiently large prime where the short binary word partition lifts to this $x$, the bound $Y_n\ge M(x)^n$ applies directly at every width covered by the lift. A common positive exponent for all eligible multipliers still requires a uniform positive lower bound as $M(x)$ varies. [Precise prime widths and transfer](a-growing-number-of-conjugates-in-the-same-binary-subset-sum.md#consequence-in-a-prime-cyclic-group)
