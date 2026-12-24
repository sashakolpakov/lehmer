# A sharp transition for the weighted middle power

## A test using only the slope in a fixed range of correlations

Let $p>2^{n-1}$ be an odd prime, $n\ge2$, with $x$ of order at least $n$ modulo $p$. At a uniform $`y\in\mathbb F_p`$ write $`\theta_v=2\pi yv/p`$, $`X_v=\cos\theta_v`$. Use either of the two weights

~~~math
     W_t(\theta)=\frac{1-t^2}{1-2t\cos\theta+t^2},
         \qquad\text{or}\qquad
     W_t(\theta)=e^{2t\cos\theta}.
~~~

Write $`Q_{I,t}(v)`$ for the mean of $`X_v`$ in density proportional to $`\prod_{j\in I}W_t(\theta_{x^j})`$. Set

~~~math
      h=\lfloor n/2\rfloor,\qquad I_*=[0,n)\setminus\{h\},
                        \qquad q(t)=Q_{I_*,t}(x^h).
~~~

For the first weight this is precisely the [ratio of geometric digit counts](one-central-target-for-geometric-digits-in-a-prime-cycle.md#fourier-comparison). We use the second weight to express the derivative entirely in terms of the original powers.

**Theorem.** Fix either kernel, any $`0<a<b<1`$ and $C\ge1$. Suppose uniform exponential growth of the ordinary binary sums fails. Then for **every** $M>0$ and $\eta>0$, a positive fraction of the primes at **every sufficiently large bit length** $n$ have a square multiplier with

~~~math
     C\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2
~~~

and some $`0<t<\min(\eta,1/8)`$ satisfying

~~~math
              \boxed{\displaystyle
                  a\le q(t)\le b,\qquad t q'(t)>M .}                  \tag{1}
~~~

The fraction can depend on all the fixed parameters. One can even require the entire crossing from $a$ to $b$ to take place within an arbitrarily short interval in $\ln t$, with all nonzero target means arbitrarily small just before that interval.

Consequently a bound on $t q'(t)$ in **one fixed nontrivial interval** of values of $q$, for all sufficiently small $t$, would suffice for uniform growth. It suffices to have the bound for all the displayed multipliers on a density-one set of primes along arbitrarily large bit lengths. For the exponential kernel the quantity to bound is simply

~~~math
             2t\sum_{j\in I_*}
                      \mathop{\mathrm{Cov}}_{I_*,t}(X_{x^h},X_{x^j}).     \tag{2}
~~~

All summands are nonnegative. Even allowing the omission of any $O(1/t)$ summands changes (2) by only $O(1)$, so the same criterion works. We do not establish that bound.

## Finite estimates with no rank parameter

Write

~~~math
  F_m(t)=\ln\mathbb E_y\prod_{0\le j\lt m} W_t(\theta_{x^j}),\qquad
  S_m=\ln\left|\sum_{0\le j\lt m}\{0,x^j\}\right|,\qquad
  \ell(t)=\ln W_t(0).
~~~

For any $`0<T\le1/8`$ we obtain

~~~math
 \boxed{\begin{aligned}
   \sup_{I\subseteq[0,n),\ v\ne0} Q_{I,t}(v)
     &\le \frac{F_{2n}(T)}{2n(T-t)}+
                 \frac{2T}{1-T^2}
                         &&(0\lt t\lt T),
             \\ 1-q(t)
     &\le \frac{F_h(T)+S_h-h\ell(T)}{h(t-T)}
                         &&(T\lt t\le1/8).
 \end{aligned}}                                                       \tag{3}
~~~

For the exponential kernel the second term on the first line is zero. For either weight the upper line also gives a bound starting at $t=0$. Taking $`T=\ell^{-1}(S_h/h)`$ when this lies in the indicated range makes the numerator on the second line simply $`F_h(T)`$.

To prove the first bound, write

~~~math
           \ln W_t(\theta)=k(t)+\sum_{l\ge1} c_l(t)\cos(l\theta).
~~~

For the Poisson kernel $k(t)=\ln(1-t^2)$ and $`c_l(t)=2t^l/l`$. For the exponential kernel $k=0$, $`c_1(t)=2t`$, and the other coefficients are zero. All cosine means are nonnegative and increasing under additional positive couplings by the [two-copy comparison](one-central-target-for-geometric-digits-in-a-prime-cycle.md#fourier-comparison). Also $`F_m(t)\ge0`$ by Fourier expansion of the original factors, whose constant coefficients are at least one.

Translate the sites by each $j\in[0,n)$ and the target by multiplication by $x^j$. Complete each list to $[0,2n)$. Thus $`U=\sum_{j<n}X_{v x^j}`$ has mean at least $`n Q_{I,t}(v)`$ under the double list at $t$. Write $`V_m(t)=\sum_{j<m}\sum_{l\ge1}c_l(t)X_{l x^j}`$ and write $`V'_n(T)`$ for the corresponding sum with all labels multiplied by $v$. Jensen gives

~~~math
  2n(T-t)Q_{I,t}(v)\le
       2n k(t)+\ln\mathbb E_y e^{V_{2n}(t)+2(T-t)U}-F_{2n}(t).
~~~

Set $\gamma=t/T$. In the exponential integral the coefficients are dominated by those of $`\gamma V_{2n}(T)+(1-\gamma)V'_n(T)`$ since $`c_l(t)\le\gamma c_l(T)`$. Fourier positivity and Hölder bound the log integral by

~~~math
       \gamma\ln\mathbb E_y e^{V_{2n}(T)}
             +(1-\gamma)\ln\mathbb E_y e^{V'_n(T)}
                       \le F_{2n}(T)-2n k(T).
~~~

The last inequality uses $v\ne0$ and completion of the shorter list. Now $k(t)-k(T)\le 2T(T-t)/(1-T^2)$, giving the first line of (3).

For the other direction set $`D_m(t)=m\ell(t)-F_m(t)`$. We have

~~~math
      0\le D_m(t)\le S_m \qquad(0\le t\le1/8).                       \tag{4}
~~~

Indeed each factor divided by its value at zero is at least $(1+\cos\theta)/2$. For the exponential use $e^{-z}\ge1-z$. For the Poisson kernel use $(1+z)^{-1}\ge1-z$ at $z=2t(1-\cos\theta)/(1-t)^2$, since $2t/(1-t)^2\le1/2$. The product of these lower bounds integrates to a binary collision probability, at least $`e^{-S_m}`$.

Differentiating the defect gives

~~~math
       D_m'(u)=\sum_{j\lt m}\sum_{l\ge1} c_l'(u)
                              (1-Q_{[0,m),u}(l x^j)).
~~~

Since $`c_1'=2`$ and all other derivatives are nonnegative, monotonicity gives

~~~math
    2(t-T)\sum_{j\lt m}(1-Q_{[0,m),t}(x^j))
                            \le D_m(t)-D_m(T)\le S_m-D_m(T).
~~~

For $m=h$ choose a site with at most the average defect. Translate it to $h$ and complete the interval. Removing the factor at $h$ then increases a nonnegative expectation by at most $`W_t(0)/W_t(\pi)\le2`$. This proves (3). The argument also works at every site $i$ with any $m\le\min(i+1,n-i)$ in place of $h$ on the second line. Deleting $k$ further sites costs a factor at most $\exp(O(kt))$.

## The sharp law on a long reduction

Let $\alpha$ be a nontorsion algebraic unit reducing to $x$, of degree $D$ and log Mahler measure $H$. Use

~~~math
      P_\alpha(v)=\lim_{m\to\infty}\frac1m\ln\mathbb E_\chi
                     \exp\left(v\sum_{j\lt m}\Re\chi(\alpha^j)\right),
      \qquad E=H+\frac{P_\alpha(H)}H+\frac{D\ln(6n)}{nH},
~~~

with Haar measure on characters of the additive group $\mathbb Z[\alpha]$. Assume $E$ is sufficiently small. By [the full limiting pressure theorem (1)](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement), $`P_\alpha(H)=o(H)`$ as $H\to0$. Thus $E\to0$ whenever $H\to0$ and $D\ln(6n)=o(nH)$.

At $T=H/2$ we have

~~~math
          F_m(T)\ll mHE,\qquad
          S_m=mH+O(mHE)\qquad (h\le m\le2n).                          \tag{5}
~~~

Indeed all signed returns through width $2n$ agree at $x$ and $\alpha$. A nonzero signed value at $\alpha$ has log absolute norm at most $`2nH+D\ln(2n)<\ln p`$, whereas a modular return requires divisibility by $p$. Uniformly on the circle,

~~~math
         \ln W_T(\theta)=\ln(1+2T\cos\theta)+O(T^2).
~~~

The integral of the product of the linear factors counts signed returns at either label with weight $T$ per occupied site. At the unit, bound these factors by the exponential at coupling $2T=H$. Its log integral is at most $`mP_\alpha(H)`$ by superadditivity, giving the first assertion of (5). For the lower bound on $`S_m`$ use (4) and $\ell(T)\ge H$. For the upper bound, at each embedding $\sigma$ the binary values have absolute value at most $`m\max(1,|\sigma\alpha|)^m`$. The difference of two distinct algebraic integers has modulus at least one at some embedding, by the absolute norm. Packing radius-$`1/2`$ balls in the maximum embedding norm gives at most $e^{mH}(1+2m)^D$ values. This proves (5).

In particular for $`0<t\le1/8`$ we get

~~~math
 \boxed{\begin{aligned}
  \sup_{I\subseteq[0,n),\ v\ne0}Q_{I,t}(v)
            &\ll E/(1-2t/H) &&(2t\lt H),
                 \\ 1-q(t)&\ll E/(2t/H-1) &&(2t>H).
 \end{aligned}}                                                       \tag{6}
~~~

The upper bounds are uniform, including in a shrinking neighborhood of the transition. For instance, if $E\to0$ then for **every fixed** $c>0$, $c\ne1$, writing $`s=S_n/n`$,

~~~math
                   q(cs/2)\longrightarrow\mathbf1_{c>1}.
~~~

For $`c<1`$ the convergence to zero holds uniformly on all sublists and at all nonzero targets. For $c>1$ convergence to one holds at every middle power a fixed positive fraction of the length from both ends, even after omitting it and any $O(1/H)$ further sites. To see this use (5) at a shorter fixed fraction of $n$, with constants adjusted, and the deletion bound after (4). The same statements hold on the [retained dyadic near-minima](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate), where $H\sim s$ and $D\ln n=o(ns)$.

## Width, derivative and the prime quantifiers

For each fixed $`0<a<b<1`$ let $`t_a,t_b`$ be the levels at which $q$ equals $a,b$. When $E$ is small enough they are uniquely defined in $(0,1/8)$ by (6), monotonicity and analyticity. Both satisfy

~~~math
                t_a,t_b=H/2+O_{a,b}(HE)=s/2+O_{a,b}(sE).
~~~

Differentiation gives

~~~math
          q'(t)=\sum_{j\in I_*}\sum_{l\ge1} c_l'(t)
                              \mathop{\mathrm{Cov}}_{I_*,t}(X_{x^h},X_{l x^j}).
~~~

The covariances are nonnegative by the same comparison and at most one by Cauchy–Schwarz. Hence $q'(t)\le2(n-1)/(1-t)$, also valid for the exponential kernel. In particular

~~~math
         \frac{7(b-a)}{16(n-1)}\le t_b-t_a\ll_{a,b} HE,qquad
         \sup_{t_a\le t\le t_b} t q'(t)\gg_{a,b} 1/E .               \tag{7}
~~~

The last bound follows by integrating $tq'(t)$ in $d\ln t$. More generally for every fixed $w>1$ the integral of $(t q'(t))^w$ over this interval in $d\ln t$ is $`\gg_{a,b,w} E^{1-w}`$ by Hölder.

To obtain (1) under failure of uniform growth, first choose a fixed nontorsion unit with $H$ as small as desired by the [common lift at a small binary rate](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients). Take $H$ so small that $`C^2 H<1/8`$, $`H<\eta/2`$ and the first two terms of $E$ suffice for the desired bounds in (6) and (7) with room to spare. The [prime ideal count in each bit interval](one-short-nonzero-sum-of-forward-and-reverse-powers.md#keeping-the-prescribed-orders-in-every-bit-interval) gives, for this **fixed** unit, a positive fraction of the $n$-bit primes at every sufficiently large $n$ with a reduction $x$ that is a square of order greater than $C\sqrt p$. Briefly, use degree-one prime ideals of $\mathbb Q(\sqrt\alpha)$ in $(2^{n-1},2^n)$. There are $(1/2+o(1))2^n/\ln(2^n)$ such ideals. The log norm of $`\prod_{j\le C\sqrt{2^n}}(\alpha^j-1)`$ in this field is at most $(C^2H+o(1))2^n$. Thus a positive fraction of these ideals survive the order exclusion, and at most the fixed field degree lie over any rational prime. For all large $n$ the last term of $E$ is small enough as well. This proves the assertion, including arbitrarily small nonzero target means below the crossing by taking $t=(1-\sqrt E)H/2$ in (6).

Conversely, under uniform growth there exists $\eta>0$ so small that $`q(t)<a`$ for all $`t<\eta`$ at all sufficiently large eligible inputs. For the Poisson kernel this follows from [the rank-scale bound (2)](one-central-target-for-geometric-digits-in-a-prime-cycle.md#a-finite-ratio-that-locates-the-rank). The exponential kernel's cosine coefficients in the log density are dominated by those of the Poisson kernel. Thus for either test (1) is equivalent to failure when required at all $M,\eta$ with the prime quantifiers stated above.

## Zeros near the transition at every intermediate scale

The same jump determines the positions of complex zeros in the limit. For either kernel use the actual normalizing integral

~~~math
         \mathcal Z_I(t)=\mathbb E_y\prod_{j\in I}W_t(\theta_{x^j}),
                  \qquad I=[0,n)\ \text{or}\ I=I_* .
~~~

In the Poisson case these are the zeros of the finite digit count at zero in $`|t|<1`$, since the conversion factor $`(1-t^p)^{-|I|}`$ has no zeros or poles there.

Under the hypotheses of (5), take $E\to0$ and any radii $r$ with

~~~math
                    HE=o(r),\qquad 0\lt r\le H/8,\qquad T=H/2 .
~~~

Then on $`|z|<3/2`$ the following limits hold in local $L^1$ and against compactly supported continuous functions respectively.

~~~math
 \boxed{\begin{aligned}
      \frac{\ln|\mathcal Z_I(T+r z)|}{nr}
                      &\longrightarrow 2(\Re z)_+,
      \\ \frac1{nr}\sum_{\mathcal Z_I(t)=0}\delta_{(t-T)/r}
                      &\longrightarrow \frac1\pi\,dy
                                          \quad (z=\mathrm i y).
 \end{aligned}}                                                       \tag{8}
~~~

Here $`\delta_w`$ denotes a point mass and zeros are counted with multiplicity. In particular the disk of radius $r$ about $T$ contains $(2/\pi+o(1))nr$ zeros. The annulus of radii $r/2$ and $r$ contains $(1/\pi+o(1))nr$, all but $o(nr)$ within any fixed positive multiple of $r$ from the vertical line through $T$. The center can be moved to $s/2$ or to any fixed level $`t_a`$ by (7).

To prove this, set $`f(z)=\mathcal Z_I(T+r z)`$, $`u(z)=\ln|f(z)|/(nr)`$ and $e=HE/r$. On $`|z|\le3`$ we have

~~~math
               u(z)\le2(\Re z)_++O(e),\qquad
               u(x)=2x_++O(e)\quad(x\text{ real}).                   \tag{9}
~~~

In fact $H/8\le\Re(T+r z)$ and $`|T+r z|\le7H/8`$. For real $t$ in this range $`F_n(t)`$ is nondecreasing by its power series before taking the logarithm. Above $T$, the derivative is at most $2n/(1-t)$ by the cosine expansion. Hence (5) gives the desired upper bound. The lower bound follows from $`F_n(t)\ge\max(0,n\ell(t)-S_n)`$ by (4) and $\ell(t)\ge2t$. Deleting the one site changes the real log integral by at most $O(H)$, absorbed since $nHE\ge D\ln(6n)$. For complex $t$ in the indicated disk, $`|W_t(\theta)|\le W_{\Re t}(\theta)\exp(O(H^2))`$ uniformly by the first-order Taylor expansion. The cost $O(nH^2)$ is again absorbed. This proves (9).

Here are details justifying the convergence at the zeros. On each open half disk, the nonnegative superharmonic function $`2(\Re z)_++C e-u(z)`$ is $O(e)$ at the real point $1$ or $-1$ in that half. Its integral is $O(e)$ on every fixed compact subset of that half disk, with the constant allowed to depend on the compact set. Indeed start with the mean inequality on a small disk at the real point. One can propagate this estimate along a finite chain of disks inside the half disk. For equal small radii and consecutive centers at most one radius apart, some point of the first disk has value at most its average. The disk of triple radius around that point covers the second, so the mean inequality gives the next integral bound. Take radii small enough for those larger disks to fit, using compact paths and a finite cover.

To control a strip around the imaginary axis we have $`\|u\|_{L^2(|z|<3/2)}=O(1)`$. Indeed $u(0)\ge0$ and (9) bounds $u$ from above. Jensen on a larger circle gives $O(nr)$ zeros through radius $5/2$. Choose $`2<R<5/2`$ avoiding boundary zeros and divide $f$ by the factors

~~~math
                    \frac{R(z-w)}{R^2-\overline w z}
                       \qquad(|w|\lt R,\ f(w)=0).
~~~

Each has modulus one on $`|z|=R`$ and at most one at the center. The normalized log modulus of the quotient is harmonic, bounded above by a constant and nonnegative at zero, so is bounded in absolute value on $`|z|\le3/2`$ by Harnack's inequality applied to its difference from an upper bound. Each removed log modulus has bounded $L^2$ norm there, uniformly in $R,w$, by local square integrability of $`\ln|z|`$ and the denominator bound. Summing proves the claim. The contribution of a strip therefore tends uniformly to zero with its width by Cauchy–Schwarz.

This proves the first limit in (8). Applying the distributional Laplacian divided by $2\pi$ counts the zeros on the left and gives the stated line measure on the right. Local boundedness of the masses extends the convergence to continuous compactly supported tests. Circle boundaries have limiting measure zero, giving the counts.

For example, any fixed saving below $2/\pi$ in the normalized disk count at the single radius $r=s/10$ and center $s/2$ would suffice if it held for every sufficiently small $s$ on a density-one set of primes as in (1). Indeed the fixed-field construction there gives inputs with $E\to0$ by choosing successively smaller measures and then sufficiently large bit lengths. The radius and center satisfy (8) and (5), contradicting such a saving.
