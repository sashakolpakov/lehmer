# Integer traces and displacement of the angles

## Two mean square bounds

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit. Write $`z_i`$ for its $d$ conjugates, $`\theta_i`$ for their arguments in turns, $`u_i=|\ln|z_i||`$ and $H=\ln M(P)$. In particular $`\sum_i u_i=2H`$. Use $e(x)=\exp(2\pi\mathrm i x)$ and normalized Lebesgue measure on the circle. As in [the angular displacement estimate](forcing-mean-square-displacement-of-the-actual-angles.md#two-bounds-in-turns), take

~~~math
 F(x)=\#\{i:\theta_i\le x\}-dx,\qquad
 D_2=\left\|F-\int_0^1 F\right\|_2,\qquad
 B_2=\left\|\ln|P(e(x))|-H\right\|_2
~~~

using representatives in $[0,1)$. The count discrepancy $`D_2`$ includes repeated angles and is independent of the cut.

**Theorem.** For all sufficiently small $H$, with absolute constants,

~~~math
  \boxed{\min(D_2,B_2)\gg
      \frac{1}{\sqrt H\,(\ln\ln(1/H))^3}.}                         \tag{1}
~~~

For a Salem number the stronger bound is

~~~math
               \boxed{\min(D_2,B_2)\gg H^{-1/2}.}                  \tag{2}
~~~

In fact (2) holds with constants depending only on $\eta>0$ whenever $`\max_i\ln|z_i|\ge\eta H`$. The argument allows several competing conjugates of maximum modulus, including nonreal ones. For $1\le p\le2$ write $`D_p,B_p`$ for the same norms with exponent $p$. Under this hypothesis we also obtain

~~~math
                    \min(D_p,B_p)\gg_\eta H^{1/p-1}
                                 \qquad(1\le p\le 2).
~~~

For example (1) gives $`H\gg D_2^{-2}(\ln\ln(10+D_2))^{-6}`$. Indeed for sufficiently small $H$ it first gives $`D_2\ge H^{-1/3}`$, and for the remaining range one can use [the displacement identity (3)](forcing-mean-square-displacement-of-the-actual-angles.md#transport-to-the-empirical-angles), which gives $`D_2\ge1/\sqrt{12}`$. This strengthens the inverse cube bound. We do not have an absolute upper bound on either discrepancy.

## The two trace sequences

Put

~~~math
 t_n=\sum_i z_i^n,\qquad
 s_n=\sum_i e^{-nu_i}e(n\theta_i),\qquad
 a_n=\sum_i e(n\theta_i).
~~~

In what follows take $`v_n=s_n`$ throughout or $`v_n=a_n`$ throughout. Set

~~~math
 y_n=v_n/n,\qquad R_n=(t_n-v_n)/n,\qquad
 Y=\left(\sum_{n\ge1}|y_n|^2\right)^{1/2}.
~~~

For $`v_n=a_n`$, integration by parts against the distributional derivative of $F$ and Parseval give $`Y^2=2\pi^2D_2^2`$. For $`v_n=s_n`$, expanding the logarithm of each linear factor on the circle gives $`Y^2=2 B_2^2`$. In fact the nonconstant part is the negative real part of $`\sum_{n\ge1}(s_n/n)e(-nx)`$. A root on the circle gives the same expansion in $L^2$ by radial approximation, since the coefficients converge in $\ell^2$ and the logarithms converge pointwise away from that root.

The arithmetic input is an integer sequence $`\lambda_n`$ defined by the formal identity

~~~math
       \prod_i(1-z_i T)=\prod_{n\ge1}(1-T^n)^{\lambda_n}.
~~~

After dividing out the earlier factors, take $`\lambda_n`$ to be the negative of the coefficient of $T^n$. This works over the integers since all factors have constant term one. Logarithmic differentiation and Möbius inversion give

~~~math
  y_n+R_n=\frac{t_n}n=\sum_{a\mid n}\frac{\lambda_{n/a}}a,\qquad
  \lambda_n=\sum_{a\mid n}\frac{\mu(a)}a(y_{n/a}+R_{n/a}).          \tag{3}
~~~

## No large jump in the error sequence

We claim for either choice of $v$ that $R$ is unbounded and that for $`0<H\le1`$,

~~~math
       |R_n|\le C\sqrt H\left(1+\left(\sum_{k\lt n}|R_k|^2
                                          \right)^{1/2}\right).   \tag{4}
~~~

Consider the normalized finite Blaschke product

~~~math
 B(T)=\prod_{|z_i|>1}\frac{1-z_iT}{1-\overline{z_i}^{-1}T}
      =1+b(T),\qquad b(T)=\sum_{j\ge1} b_j T^j .
~~~

It is analytic on a neighborhood of the closed disk, with modulus $e^H$ on the circle. Thus $`\|b\|_\infty\le 1+e^H`$ there and $`\sum_j|b_j|^2=e^{2H}-1\ll H`$. Its formal logarithm is $`-\sum_{n\ge1}\Delta_n T^n`$, where $`\Delta_n=(t_n-s_n)/n`$. The sequence $`\Delta_n`$ is unbounded since otherwise exponentiation of this series would give a zero-free function agreeing with $B$ in the open disk, which contains a zero. As

~~~math
 \rho_n=\frac{a_n-s_n}n
       =\frac1n\sum_i(1-e^{-nu_i})e(n\theta_i),\qquad
 |\rho_n|\le 2H,
~~~

both $R=\Delta$ and $R=\Delta-\rho$ are unbounded. Differentiating gives

~~~math
          \Delta_n=-b_n-\sum_{k=1}^{n-1}\frac kn\Delta_k b_{n-k}.
                                                                    \tag{5}
~~~

Cauchy–Schwarz proves (4) immediately for $R=\Delta$. For the actual angles we need to bound the contribution of $\rho$ to the sum in (5) independently of the degree.

For $u\ge0$, put $`c_j=1-\exp(-u\max(n-j,0))`$ for $j\ge0$. The differences $`c_j-c_{j+1}`$ increase up to $j=n-1$, attain $1-e^{-u}\le u$ there and vanish thereafter. Hence

~~~math
        \sum_{m=0}^{n-1}(m+1)|c_m-2c_{m+1}+c_{m+2}|\le2nu .
~~~

The polynomial $`\sum_{j=1}^{n-1}c_j b_j T^j`$ is the sum over $`0\le m<n`$ of the Fejér means $`\sum_{j=1}^m(1-j/(m+1))b_j T^j`$ multiplied by $`(m+1)(c_m-2c_{m+1}+c_{m+2})`$. This follows by telescoping twice. Each mean is bounded in modulus on the circle by $`\|b\|_\infty`$ since its kernel is $`|\sum_{r=0}^m e(rx)|^2/(m+1)`$. Taking $`u=u_i`$, $`T=e(-\theta_i)`$, multiplying by $`e(n\theta_i)/n`$ and summing yields

~~~math
     \left|\sum_{k=1}^{n-1}\frac kn\rho_k b_{n-k}\right|
                   \le 2\|b\|_\infty\sum_i u_i\ll H .
~~~

Substitute $\Delta=R+\rho$ in (5) and apply Cauchy–Schwarz to the part containing $R$. This proves (4) for $`v_n=a_n`$ as well.

## Divisor sums on a small support

Write $L=\ln(1/H)$, $K=\ln L$, and take $H$ sufficiently small. For an arbitrary finite prefix $1\le n\le N$ let $T$ denote either of the two maps

~~~math
           (Tf)_n=\sum_{a\mid n}h(a)f_{n/a},\qquad
               h(a)=1/a\quad\text{or}\quad h(a)=\mu(a)/a .
~~~

Let $`T_0`$ restrict $a$ to integers with all prime factors at most $X=L^{12}$, including $a=1$. Write $`T_1=T-T_0`$. For any set $S\subseteq[1,N]\cap\mathbb Z$ of size at most $H^{-3}$ let $`P_S`$ be coordinate projection. We use the bounds

~~~math
 \begin{aligned}
 \|T_0\|_{2\to2}+\|T_0\|_{\infty\to\infty}&\ll K,
 \\ \|T_1 P_S\|_{2\to2}+\|P_S T_1\|_{2\to2}&\ll K L^{-5}.
 \end{aligned}                                                     \tag{6}
~~~

For the first line, each dilation supported on multiples of $a$ is contractive and the sum of absolute weights is at most $`\prod_{p\le X}(1-1/p)^{-1}\ll\ln X`$. To see the product bound, use $`\sum_{p\le X}\lfloor X/p\rfloor\ln p\le\ln(\lfloor X\rfloor!)`$ to get $`\sum_{p\le X}(\ln p)/p\ll\ln X`$. Replacing $1/p$ by $p^{-1-1/\ln X}$ in the product changes its logarithm by $O(1)$ by the mean value theorem. The new product is at most $`\sum_{n\ge1}n^{-1-1/\ln X}\le 1+\ln X`$.

For the second line use the torus with one independent coordinate $`w_p`$ for each prime $p\le N$, with Haar probability. Map $f$ to

~~~math
           A_f(w)=\sum_{n\le N} f_n\prod_{p\le N}w_p^{v_p(n)} .
~~~

Here $`v_p(n)`$ is the prime exponent. Distinct monomials are orthonormal. The operator $`T_1`$ is multiplication by $`G_0(G-1)`$ followed by orthogonal projection back to this span, where

~~~math
 G_0=\prod_{p\le\min(X,N)}(1-w_p/p)^{\pm1},\qquad
 G=\prod_{X\lt p\le N}(1-w_p/p)^{\pm1}
~~~

with the same sign in both products, positive for $\mu(a)/a$. These expansions converge absolutely. The adjoint uses the conjugate multiplier. We have $`\|G_0\|_\infty\ll K`$.

Take $k=\lceil L\rceil$. Every monomial in $(G-1)^k$ has total degree at least $k$, and the absolute value of its coefficient is bounded by the corresponding coefficient of $`\prod_{X<p\le N}(1-w_p/p)^{-k}`$. At a prime with exponent $v$ this contributes at most $(k/p)^v$ since $\binom{k+v-1}{v}\le k^v$. Thus with $A=\sqrt X/(2k)>1$,

~~~math
  \|G-1\|_{2k}^{2k}\le A^{-2k}
          \prod_{X\lt p\le N}(1-A^2 k^2/p^2)^{-1}\ll A^{-2k}.
~~~

The final bound uses $`X\sum_{m>X}m^{-2}\ll1`$. Hence $`\|G-1\|_{2k}\ll L^{-5}`$. If $f$ is supported on $S$, interpolation between $L^2$ and $L^\infty$ gives

~~~math
    \|A_f\|_{2k/(k-1)}\le |S|^{1/(2k)}\|f\|_2\le e^{3/2}\|f\|_2 .
~~~

Apply Hölder to the multiplier and then to its conjugate to prove (6), using the adjoint for the output restriction.

## The first large prefix

Take $r=c/(\sqrt H K)$ for a sufficiently small fixed absolute $c>0$. By (4) there exists a first $N$ for which $`\|R_{\le N}\|_2\ge r`$. On that prefix,

~~~math
    r\le\|R\|_2\le2r,\qquad \|R\|_\infty\ll c/K                    \tag{7}
~~~

for sufficiently small $H$ depending on $c$. All sequence norms until the end of this section are on this prefix except $Y$. If $Y\ge r$ we are done. Otherwise (3) gives $`\|(t_n/n)\|_2\le3r`$.

For both maps above $`\|Tf\|_4\ll\|f\|_2`$ without a support restriction. In fact Hölder with exponents $4,2,4$ gives

~~~math
 |(Tf)_n|^4\le
  \left(\sum_{ab=n}|h(a)|^{4/3}|f_b|^2\right)
  \left(\sum_{a\ge1}|h(a)|^{4/3}\right)^2
  \left(\sum_{b\le N}|f_b|^2\right).
~~~

Sum in $n$ and use convergence of the weight sum. Since $\lambda$ is integral, its support $S$ satisfies

~~~math
        |S|\le\|\lambda\|_4^4\ll r^4\le H^{-2},\qquad
        \sqrt{|S|}\le\|\lambda\|_2 .
~~~

In particular $`|S|\le H^{-3}`$ for sufficiently small $H$. Apply the Möbius map in (3) followed by $`P_S`$. By (6), (7) and the supremum norm estimate for $`T_0R`$,

~~~math
      \|\lambda\|_2
          \le C K Y+C c\sqrt{|S|}+C K L^{-5} r .
~~~

Choose $c$ small enough to absorb the middle term into the left. Now use the other map in (3) on the supported sequence $\lambda$. By (6),

~~~math
      r\le \|R\|_2\le C K\|\lambda\|_2+Y
             \ll K^2 Y+K^2 L^{-5}r .
~~~

After absorption this gives $Y\gg r/K^2$ as required in (1). The number $N$ can be arbitrarily large in this argument. Only the support size of the integer sequence enters (6).

## When one conjugate carries a fixed fraction of the expansion

Set $`U=\max_i\ln|z_i|`$ and assume $U\ge\eta H$ for fixed $\eta>0$. Then $U\le H$ and for a Salem number $U=H$. Put

~~~math
        X=\frac{\ln(1/H)}U,\qquad
        J=\{i:\ln|z_i|\ge U/2\},\qquad
        m=|J|,\qquad T_n=\sum_{i\in J}z_i^n .
~~~

Here $1\le m\le 2/\eta$. Both error sequences $`R_n`$ satisfy

~~~math
        R_n=\frac{T_n}n+o_\eta(1)
                       \qquad(X/2\le n\le 9X/5).                    \tag{8}
~~~

Indeed the folded terms at indices in $J$ cost at most $m/n$. The remaining expanding roots contribute to $`\Delta_n`$ at most $2H e^{nU/2}$ by $2\sinh(w)\le 2we^w$ for $w\ge0$. This is at most $2H^{1/10}$. The change for actual angles is at most $2H$. Also, at every $n\le9X/5$,

~~~math
   \sum_{a\mid n,\ a\ge2}\frac{|R_{n/a}|}a
              \ll H e^{nU/2}(1+\ln n)=o_\eta(1).                    \tag{9}
~~~

This uses $`|R_k|\le 4H e^{kU}`$ for all positive $k$.

Let $N$ be the first index with $`|R_N|\ge1/2`$. We claim

~~~math
                     3X/4\lt N\le9X/5.
~~~

The lower bound follows from the last pointwise estimate. For the upper bound, take $`z_*`$ of maximum modulus and $a=\lfloor 2X/(5m)\rfloor$. The numbers $`(z_i/z_*)^a`$ for $i\in J$ are in the closed unit disk and include one. For any such $m$-tuple the maximum absolute power sum at the $m$ exponents $3m,\ldots,4m-1$ is bounded below by a positive constant depending only on $m$. Indeed if they all vanish, group the nonzero numbers by distinct value and use the square Vandermonde system on as many consecutive exponents as there are values. All multiplicities would vanish. Compactness then gives the uniform lower bound. Consequently at some $n=ja$ in $[11X/10,9X/5]$ for all sufficiently small $H$,

~~~math
          |T_n|/n\gg_\eta e^{nU}/n\gg_\eta H^{-1/10}/\ln(1/H).
~~~

This proves the claim by (8).

Take $M=\lfloor1/U\rfloor$ and $I=[N-M,N)\cap\mathbb Z$. All the terms on $I$ have $`|R_n|<1/2`$, and at least $`\gg_\eta M`$ of them have $`|R_n|\gg_\eta1`$. To prove the latter assertion, use every integer $1\le s\le M/m$. The degree-$`m`$ polynomial with roots $`z_i^s`$, $i\in J$, supplies the recurrence

~~~math
       T_N=\sum_{j=1}^m(-1)^{j+1}e_j((z_i^s)_{i\in J}) T_{N-js}
~~~

with elementary symmetric coefficients bounded by $\binom mj e^{jsU}\le \mathrm e\binom mj$. Since $`|T_N|\ge N/3`$ by (8), some $`|T_{N-js}|\gg_\eta N`$ for each $s$. Each index can arise for at most $m$ values of $s$, and (8) applies throughout the interval. This proves the asserted count.

For these indices (9) implies that the distance to an integer of the Möbius sum of the errors in (3) is $`\gg_\eta1`$. Thus the absolute Möbius sum of $y$ there is $`\gg_\eta1`$ by integrality. Summing and using the triangle inequality gives

~~~math
       M\ll_\eta\sum_{r\ge1} b_r' |y_r|,\qquad
          b_r'=\sum_{a:\,ar\in I}\frac1a .
~~~

We have $`\sum_r b_r'\le\sum_{a\le N}(M/a+1)/a\ll M+\ln N\ll_\eta M`$. Also $`b_r'\le(M+r)/(N-M)\le 3`$ when $r\le N$, and it vanishes otherwise. For $1\le p\le2$ and $p'$ the conjugate exponent, Hölder gives

~~~math
                  \|y\|_{p'}\gg_\eta M^{1-1/p}.
~~~

By the Fourier identities above and Hausdorff–Young, $`\|y\|_{p'}`$ is bounded by $`2\pi D_p`$ for $`v_n=a_n`$ and by $`2B_p`$ for $`v_n=s_n`$. Since $`M\asymp_\eta 1/H`$, this proves the claimed bounds, including (2).
