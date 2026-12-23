# A Gaussian local limit and phase stability on expanding powers

Take any nonempty conjugation-invariant selection of distinct conjugates of an algebraic unit with modulus greater than one. Work on their real lines and complex planes, with one plane per pair. Let $r$ be the real dimension and $H$ the sum of the log moduli in the selection, counting both members of each pair. We use the estimate when $`0<H\le h_0`$ for a sufficiently small absolute $`h_0`$. With all expanding conjugates this is the log Mahler measure.

The result also works for any real invertible matrix $A$ with all eigenvalues of modulus greater than one and a cyclic real vector $u$, taking $r$ to be the dimension and $`H=\ln|\det A|`$. In the conjugate setting $A$ acts by the selected multiplications and $u$ starts as the vector of ones. It is cyclic by the Vandermonde determinant.

## The normalization and the local limit

Write $T=A^{-1}$ and $`v_j=T^j u`$. Use the coordinates in which

~~~math
           \sum_{j\ge1}v_jv_j^{\mathsf T}=I,\qquad
           TT^{\mathsf T}=I-v_1v_1^{\mathsf T},\qquad
           \ell^2:=\|v_1\|^2=1-e^{-2H}.
~~~

Indeed the series converges by the spectral radius of $T$ and is positive definite by cyclicity. Change coordinates by the inverse positive square root of the sum. The second identity follows by shifting, and the third by determinants. Thus $T$ is a contraction and

~~~math
                 \sum_{j\ge1}\|v_j\|^4\le r\ell^2\le2rH.              \tag{1}
~~~

Fix an integer $k\ge1$. Take independent fair bits $`B_{ja}`$, independent of $G\sim N(0,I/4)$, and put

~~~math
       D_j=k^{-1/2}\sum_{a=1}^k(B_{ja}-1/2),\qquad
       Y_n=\sum_{j=1}^n v_j D_j+T^nG .
~~~

The covariance of $`Y_n`$ is exactly $I/4$ for every $n$. Let $`f_n`$ and $g$ be the densities of $`Y_n`$ and $G$. Let $`z_*`$ be the unique solution in $(\pi,2\pi)$ of

~~~math
                 e^{z_*^2/4}\cos^2(z_*/2)=1,\qquad c_*=\frac{z_*^2}8 .
~~~

The left side increases strictly on this interval. For an absolute constant $C$ and every $n\ge1$,

~~~math
       \boxed{\displaystyle
       \frac{\|f_n-g\|_2^2}{\|g\|_2^2}
        \le C\left(\frac{rH}k\right)^2+\exp\left(C nH e^{-c_* k/H}\right)-1.}         \tag{2}
~~~

For even $k$ we also have

~~~math
       \boxed{\displaystyle
       \frac{\|f_n-g\|_\infty}{\|g\|_\infty}
        \le C\frac{rH}k+\exp\left(C nH e^{-c_* k/(2H)}\right)-1.}       \tag{3}
~~~

In particular, for $rH/k\to0$ the first relative error tends to zero uniformly through $`n\le \exp(c_* k/H)`$ as $H\to0$. The smoothing term here is exactly $T^nG$. For a real Salem number $e^H$ using the expanding embedding and $k=1$ this noise has standard deviation $e^{-nH}/2$. The estimates do not take $n$ to infinity with the unit and $k$ fixed.

## A Gaussian collision recursion

Use $a=1/4$ or $a=1/4-H/k$, and for a random vector $X$ with independent copy $X'$ write

~~~math
                  C_{a,k}(X)=\mathbb E e^{-\|X-X'\|^2/(4ka)} .
~~~

In the following recursion take **unnormalized** digits $`\sqrt k D_j`$. Start at $`X_0=0`$ and put $`X_{j+1}=AX_j+u\sqrt k D_{j+1}`$. Set

~~~math
  \begin{aligned}
       C_j&= C_{a,k}(X_j),\quad
       F_j(\xi)=\prod_{i=0}^{j-1}\cos^{2k}(\langle A^i u,\xi\rangle/2),
       \\ d\gamma(\xi)&=(ka/\pi)^{r/2}e^{-ka\|\xi\|^2}d\xi,\qquad
       d\nu_j=\frac{F_j}{C_j}\,d\gamma,\qquad
       \kappa_a(z)=e^{a z^2}\cos^2(z/2).
  \end{aligned}
~~~

Fourier integration gives $`C_j=\int F_j\,d\gamma`$, as in the [Gaussian sum comparison (5)](entropy-and-gaussian-tests-for-additive-expansion.md#a-finite-gaussian-sum-on-the-expanding-embeddings-alone). Substituting $T^{\mathsf T}\xi$ in the integral for $`C_{j+1}`$ and using the rank-one identity in the normalization gives exactly

~~~math
          e^H\frac{C_{j+1}}{C_j}
              =\mathbb E_{\nu_j}\kappa_a(z)^k,\qquad z=\langle v_1,\xi\rangle .
                                                                        \tag{4}
~~~

The same substitution over $n$ steps gives the product identity

~~~math
        e^{nH} C_n
          =\mathbb E_{\gamma}\prod_{j=1}^n
                          \kappa_a(\langle v_j,\xi\rangle)^k.          \tag{5}
~~~

Here $`\| (T^{\mathsf T})^n\xi\|^2=\|\xi\|^2-\sum_{j=1}^n\langle v_j,\xi\rangle^2`$.

Under each $`\nu_j`$ the scalar $z$ has the tail estimate

~~~math
              \Pr_{\nu_j}(|z|\ge b)\le 2 e^{-ka b^2/\ell^2}.           \tag{6}
~~~

Indeed $`F_j`$ is a finite trigonometric sum with nonnegative coefficients, so integrating it against a translate of $\gamma$ gives at most $`C_j`$. Complete the square in the generating function of $z$ to get $`\mathbb E_{\nu_j}e^{wz}\le\exp(w^2\ell^2/(4ka))`$ for real $w$, and optimize at both signs.

## The threshold and the phase cost

For $`|z|<\pi`$ we have $`\kappa_{1/4}(z)\le1`$ by integrating $\tan y\ge y$ for $`0\le y<\pi/2`$. Thus $`\kappa_a(z)\le1`$ throughout $`|z|\le z_*`$. For $`|z|\ge z_*`$ we have $`\kappa_a(z)\le\exp(C_0(z^2-z_*^2))`$ with an absolute $`C_0`$, by differentiability at the threshold and the bound $e^{z^2/4}$ away from it. Integrating (6) gives

~~~math
 \begin{aligned}
 \mathbb E_{\nu_j}(\kappa_a(z)^k-1)_+
   &\le \int_0^\infty 2 C_0 k e^{C_0 k y}
                 e^{-ka(z_*^2+y)/\ell^2}\,dy
   \\ &\le C H e^{-c_* k/H}.
 \end{aligned}                                                         \tag{7}
~~~

Indeed $`a/\ell^2-C_0\gg1/H`$ and $ka/\ell^2\ge k/(8H)-1/2$ since $\ell^2\le2H$. Integrating from the point where the positive part vanishes keeps the factor $H$.

The resulting bounds on the normalized kernel are

~~~math
    \boxed{\displaystyle
      -C rH/k\ \le\ \ln(e^{nH}C_n)\ \le\ C nH e^{-c_* k/H}.}         \tag{8}
~~~

For the upper bound multiply (4) using (7). For the lower bound apply Jensen to (5). For a scalar $Z\sim N(0,b^2)$ with $b$ small we have

~~~math
       \mathbb E\ln\kappa_a(Z)\ge
                        -(1/4-a)b^2-C b^4 .
~~~

On $`|Z|\le1`$ this follows from Taylor's theorem. On $`|Z|>1`$, the integral of $`|\ln\cos^2(Z/2)|`$ against the Gaussian is $O(b^4)$, since the unweighted integral on any period is a finite constant. For example, partition $[1,\infty)$ into intervals of length $2\pi$ and sum the bounds from the Gaussian density at their left endpoints, then use symmetry. Take $`b^2=\|v_j\|^2/(2ka)`$, sum with weight $k$, and apply (1) and $`\sum_j\|v_j\|^2=r`$ to prove (8).

The lower bound on $`C_n`$ in (8) concerns a smoothed probability. Its upper bound applies also to the exact probability of equality of the two discrete readings, since that event contributes one to the kernel. There is no loss in the exponent depending on $r$ in this direction.

We obtain a stability bound as well. For $a=1/4-H/k$,

~~~math
       \boxed{\displaystyle
         \sum_{j=0}^{n-1}\mathbb E_{\nu_j}\langle v_1,\xi\rangle^2
                    \le C r/k+C n e^{-c_* k/H}.}                     \tag{9}
~~~

Indeed $\ln x\le x-1$ in (4), with (7) and the lower bound in (8), gives
$`\sum_{j<n}\mathbb E_{\nu_j}(1-\kappa_a(z)^k)_+\le CrH/k+C nH e^{-c_* k/H}`$.
On $`|z|\le z_*`$ we have $`1-\kappa_a(z)^k\ge1-e^{-H z^2}\gg H z^2`$. The omitted second moment on $`|z|>z_*`$ is $`O(e^{-c_* k/H})`$ by (6), proving (9). For **either** choice of $a$, the same argument bounds

~~~math
          \sum_{j\lt n}\mathbb E_{\nu_j}
                \left[\mathbf1_{|z|\le\pi}\min(1,k z^4)\right]
                    \le CrH/k+C nH e^{-c_* k/H}.                    \tag{10}
~~~

Here $`\kappa_{1/4}(z)\le e^{-c z^4}`$ throughout $`|z|\le\pi`$ by the strict tangent inequality away from zero and the fourth-order Taylor term at zero.

## The cross term and the supremum

Use Fourier transforms $`\widehat f(\xi)=\int e^{i\langle x,\xi\rangle}f(x)\,dx`$. Put $`L=\widehat f_n/\widehat g`$. By the normalization,

~~~math
       L(\xi)=\prod_{j=1}^n
          \left(e^{z_j^2/8}\cos(z_j/2)\right)^k,\qquad
                      z_j=\langle v_j,\xi\rangle/\sqrt k .
~~~

This is real, possibly negative when $k$ is odd. Let $\xi\sim N(0,2I)$, the probability law proportional to $`|\widehat g|^2`$. Then (5) at $a=1/4$ gives
$`\mathbb E L^2=e^{nH}C_n\le \exp(C nH e^{-c_* k/H})`$ after rescaling the Gaussian by $1/\sqrt k$. By Plancherel the left side of (2) is $\mathbb E (L-1)^2$.

We need control of the cross term even for odd $k$. We do this by bounding the **positive excess** of the squared Fourier ratio. Write $`L_j`$ for the product through $j$. Then

~~~math
       (L^2-1)_+\le
           \sum_{j=1}^n L_{j-1}^2(\kappa_{1/4}(z_j)^k-1)_+ .
~~~

Under the law of $\xi$ weighted by $`L_{j-1}^2`$ and normalized, the law of $`z_j`$ equals that of $z$ under $`\nu_{j-1}`$. Indeed set $\zeta=(T^{\mathsf T})^{j-1}\xi/\sqrt k$. The Gaussian exponential after weighting is $`e^{-k\|\zeta\|^2/4}`$ and the preceding cosine factors give $`F_{j-1}(\zeta)`$, while $`z_j=\langle v_1,\zeta\rangle`$. Hence (7) and (8) give

~~~math
          \mathbb E(L^2-1)_+
           \le \sum_{j=1}^n \mathbb E L_{j-1}^2\, C H e^{-c_* k/H}
           \le \exp(C nH e^{-c_* k/H})-1,                             \tag{11}
~~~

enlarging the constant.

On the event $`\max_j |z_j|\le1`$ the product is between zero and one, with $`1-L\le C k\sum_j z_j^4`$ by Taylor's theorem. Thus its expected squared error there is at most

~~~math
          C k^2\left(\sum_j(\mathbb E z_j^8)^{1/2}\right)^2
              \le C(rH/k)^2
~~~

by (1). The probability of the complement is at most $`\sum_j\mathbb E z_j^8\le C(rH/k^2)^2`$. There we can bound $1+L^2-2L$ by $`4+2(L^2-1)_+`$ regardless of the sign of $L$. This proves (2) by (11), absorbing the factor two in the exponential constant.

Finally take $k$ even and let $\xi\sim N(0,4I)$, the probability law proportional to $\widehat g$. Fourier inversion bounds the left side of (3) by $`\mathbb E|L-1|`$. Now $L\ge0$ and $\mathbb E L$ equals (5) with $k/2$ in place of $k$ and $a=1/4$, by rescaling $\xi$ as above. The fourth moment bound gives $`\mathbb E(1-L)_+\le CrH/k`$ on splitting at $`\max |z_j|=1`$. Use $`\mathbb E|L-1|=\mathbb E L-1+2\mathbb E(1-L)_+`$ and (8). This proves (3).

## The first correction to the Gaussian

The leading correction in (2) is explicit. With $`\partial_v`$ the directional derivative along $v$, put

~~~math
          g_1=g-\frac1{192k}\sum_{j=1}^n\partial_{v_j}^4 g .
~~~

Then

~~~math
       \boxed{\displaystyle
       \frac{\|f_n-g_1\|_2^2}{\|g\|_2^2}
        \le C\left(\frac{rH}k\right)^4+\exp\left(C nH e^{-c_* k/H}\right)-1.} \tag{12}
~~~

Again use $\xi\sim N(0,2I)$. The Fourier ratio of $`g_1`$ to $g$ is $1-P$ where $`P=(k/192)\sum_j z_j^4`$. On $`\max|z_j|\le1`$,

~~~math
                   |L-1+P|\le C\left(P^2+k\sum_j |z_j|^6\right).
~~~

Indeed $\ln\cos(z/2)=-z^2/8-z^4/192+O(z^6)$ there, and exponentiation is Lipschitz on the negative half-line. Gaussian moments and the triangle inequality give $(\mathbb E P^4)^{1/4}\le CrH/k$ and $`(\mathbb E(k\sum_j |z_j|^6)^2)^{1/2}\le CrH^2/k^2`$, using $`\sum_j\|v_j\|^6\le r\ell^4`$. The probability of the complementary event is at most $`\sum_j\mathbb E z_j^{16}\le C(rH/k^2)^4`$. On it use $`|L-1+P|^2\le C(1+P^2+(L^2-1)_+)`$, Cauchy–Schwarz on $P^2$ and (11). This proves (12).

These estimates leave open the uniform positive rate. In particular (9) would contradict a fixed positive time average of the normalized squared phase $`\langle v_1,\xi\rangle^2/H`$ for $k=1$, small $H$ and $nH/r$ sufficiently large. No such lower bound on the indicated measures has been proved.
