# The density of zeros in disks about the collision transition

Use the [transition window (1)–(2)](a-window-for-the-transition-in-growing-collision-moments.md#the-window). Thus $C(I)$ is the probability that two independent uniform binary subsets of $I$ give the same sum, $h$ is the log number of binary sums per site of the full $n$-site list, $k$ is a positive integer, and we use the entire function

~~~math
        F(w)=G(e^w-1,k)=\sum_{I\subseteq[0,n)}
                               (e^w-1)^{|I|} C(I)^k .
~~~

Put $`w_0=kh`$ and $`D=n^{-1}\ln F(w_0)`$. Let $N(R)$ count zeros with multiplicity in $`|w-w_0|\le R`$.

**Theorem.** For every $R>0$ and integer $k\ge1$,

~~~math
 \boxed{\displaystyle
      \frac{N(R)}{nR}=\frac1\pi+
                 O\left(\left(\frac D R\right)^{1/6}+2^{-2k/15}\right).}       \tag{1}
~~~

The constant is absolute. For the asymptotic take $k\to\infty$ and $D=o(R)$. The same method identifies the distribution in the plane. At scale $R$ the limiting measure after dividing by $nR$ is length on the vertical line through the center divided by $2\pi$. No angular equidistribution estimate for the zeros of a general polynomial is required.

In particular, under the hypotheses of (2) of the transition window, $D\le 1/q$ eventually. At the [retained strides](a-window-for-the-transition-in-growing-collision-moments.md#an-available-prime-at-every-retained-stride), take $k\to\infty$ with $kH\le1$, where $H$ is the log measure of the powered lift. Then $H\sim h$ and $1/q\asymp h/\ln k$. Thus

~~~math
   N(R)=\left(\frac1\pi+o(1)\right)nR
            \qquad\left(\frac{R\ln k}{h}\longrightarrow\infty\right). \tag{2}
~~~

At a large enough **fixed** multiple of $h/\ln k$ the [two-sided count (8)](a-window-for-the-transition-in-growing-collision-moments.md#zeros-throughout-the-window) still applies. Formula (2) also subtracts at radii of a fixed ratio to count zeros in the intervening annulus.

## Two disks that cover the vertical line

For any list we have $`F(w)=\mathbb E\prod_i(1-Y_i+Y_i e^w)`$ with $`0\le Y_i\le1`$ and $`\mathbb E Y_i=2^{-k}`$, by the [character representation](a-relative-error-for-growing-collision-moments-on-one-set.md#returning-to-the-generating-function). The coefficients as a polynomial in $e^w$ are nonnegative and its degree is at most $n$. Also $D\ge0$ since $`w_0\ge0`$. Write $\zeta=x+iy$, $`x_+=\max(x,0)`$ and set

~~~math
      u(\zeta)=\frac{\ln|F(w_0+R\zeta)|}{nR},\qquad
      d=D/R,\qquad V(\zeta)=d+x_+-u(\zeta).
~~~

Then $V\ge0$ by the triangle inequality and the degree bound. For every real $A>0$,

~~~math
           u(A)\ge A,\qquad u(-A)\ge -A2^{-k}.                      \tag{3}
~~~

For the first bound, $C(I)\ge e^{-nh}$ for every $I$, so $F(w)\ge e^{n(w-kh)}$ on the nonnegative real axis. For the second, $`1-Y_i+Y_i e^w\ge e^{wY_i}`$ for all real $w$. Take expectations and apply Jensen.

Take $A\ge1$ and draw two disks centered at $A$ and $-A$, both of radius $\sqrt{A^2+4}$. Each covers the corresponding half of $`|\zeta|\le2`$. In the disk centered at $A$, the part with $`x<0`$ has $`|y|\le2`$ and $`|x|\le2/A`$. Thus replacing $`x_+`$ by $x$ there costs $O(A^{-2})$ in area integral. In the other disk replacing $`x_+`$ by zero costs the same, by reflection.

The area mean of the subharmonic $u$ on each disk is at least its value at the center. The comparison functions $x$ and zero are harmonic. With (3) this gives, using planar area $dS$,

~~~math
       \int_{|\zeta|\le2} V\,dS
            \le C\left(A^2 d + A^3 2^{-k}+A^{-2}\right).
~~~

The deficits can be added because $V$ is nonnegative, including in the overlap. For $d\le1$ take $A=\min(d^{-1/4},2^{k/5})$, with the first argument infinite at zero. Then

~~~math
       \int_{|\zeta|\le2} V\,dS
                       \ll d^{1/2}+2^{-2k/5}=E .                     \tag{4}
~~~

## Passing to zeros

For any twice continuously differentiable function $\psi$ with compact support in $`|\zeta|<2`$, the distributional Laplacian gives

~~~math
 \boxed{\displaystyle
  \left|\frac1{nR}\sum_{F(w)=0}\psi\left(\frac{w-w_0}{R}\right)
      -\frac1{2\pi}\int_{\mathbb R}\psi(iy)\,dy\right|
                 \le C E\|\Delta\psi\|_\infty .}                    \tag{5}
~~~

Indeed $`\Delta x_+`$ is length measure on the imaginary axis by integration by parts, and $`\Delta\ln|f|`$ for a nonzero holomorphic function is $2\pi$ times its zero measure. The latter identity follows locally by removing the zero factors and integrating the normal derivative of $`\ln|\zeta|`$ over a small circle. Apply these identities to $V$ and use (4).

For $`0<\delta<1/2`$ sandwich the unit disk indicator between smooth radial cutoffs with transitions on $[1-\delta,1]$ and $[1,1+\delta]$ respectively. They can be formed from one fixed smooth cutoff by scaling, so their Laplacians are $O(\delta^{-2})$. Their line integrals differ from two by $O(\delta)$. Taking $\delta=E^{1/3}$ for sufficiently small $E$ proves (1). Otherwise Jensen's formula at radius $2R$ and $`u(\zeta)\le d+x_+`$ give $N(R)\ln2\le2nR$. This also handles $d>1$.

## A finite test

Under failure of uniform exponential growth, use the retained minimizing inputs with $k=\lfloor\ln(1/h)\rfloor$ and $R=h/\sqrt{\ln k}$. Equation (2) applies on every sufficiently large retained dyadic band. Thus it would suffice to exhibit a fixed positive discrepancy from $1/\pi$ in (1) on a set of dyadic indices with divergent reciprocal sum, allowing the same alternative that the original minimum rate is bounded below as in the [variance test](a-window-for-the-transition-in-growing-collision-moments.md#a-large-variance-forced-on-a-short-interval). The count proves the necessary limit on a putative sequence of small rates. Excluding that limit for the binary lists remains open.
