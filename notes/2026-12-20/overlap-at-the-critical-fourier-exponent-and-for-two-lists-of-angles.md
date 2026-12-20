# Overlap at the critical Fourier exponent and for two lists of angles

## A continuous range of improvements

Let $\beta$ be a nontorsion algebraic unit with sufficiently small log Mahler measure $H$, and set $T=\ln(e/H)$. For $1\le\nu\le2$ put

~~~math
       D=T^{-2/(\nu+1)},\qquad
       K=\begin{cases}
              \ln(eT),&\nu=1,
              \\ T^{(\nu-1)/(\nu+1)},&1<\nu\le2.
          \end{cases}
~~~

Suppose there are conjugates, allowing repetitions, with nonnegative weights $w_b$ of sum one, of the form

~~~math
        z_b=\exp(2\pi\mathrm i\theta_b-(g/q)(1-d_b)),\qquad
        g\asymp H,\quad |d_b|\ll D ,
~~~

where $q\ge1$ is an integer and $d_b$ can be complex. Assume each interval of length $1/q$ has weight $O(1/q)$ in turns and

~~~math
       \sup_{l\in\mathbb Z}\sum_{j=l}^{l+q-1}
                \left|\sum_b w_b e^{2\pi\mathrm i j\theta_b}\right|^\nu
                 \ll1 .                                               \tag{1}
~~~

One may use the inverse unit instead. No growth condition on $q$ is needed. All constants below may depend on $\nu$ and the indicated fixed bounds.

**Theorem.** Choose any $m$ distinct nonnegative exponents. For two independent lists of $h$ such exponents sampled uniformly with replacement, let $L$ count distinct exponents in both lists. Condition on equality of the two sums of the corresponding powers. For $1\le h\le m$, put $y=h/(mH^2)$. Then for $0<\rho\le1$,

~~~math
       \boxed{\displaystyle
       \Pr(L\le(1-\rho)h\mid\text{equal sums})
            \le \left[C\max(y^{1/3},yK^2)^\rho\right]^h.}            \tag{2}
~~~

Thus the probability of disjointness is exponentially small through $h=c mH^2/K^2$. This also holds at every prime reduction where these equalities lift. At $\nu=2$ the power of $T$ in the denominator is the general $2/3$. Every fixed $\nu<2$ improves this power. The [stronger estimate below exponent one](a-lower-bound-for-overlap-from-three-sums-of-conjugate-angles.md#a-condition-on-the-angles) removes the loss under its hypotheses.

In particular take **two** lists of $q$ angles each separated internally by at least $c_0/q$. If every pair sum has a conjugate as above with error $O(1/T)$, take the convolution of the two uniform measures. The interval condition is preserved, and (1) holds with $\nu=1$ by Cauchy–Schwarz and [the block square sum (5)](a-lower-bound-for-overlap-from-three-sums-of-conjugate-angles.md#three-lists-supply-the-weights) on each list. This gives exponential suppression up to

~~~math
                          h=c\,mH^2/\ln^2(eT).
~~~

The same proof applies when the pair sums use lists of comparable size. The exponent-one case also includes a single list of angles whenever its weighted Fourier coefficients have bounded absolute sum on every block of $q$ consecutive integers.

## Bounding all translates of one projection

Use [the translated functionals and radial seminorm](a-lower-bound-for-overlap-from-three-sums-of-conjugate-angles.md#measuring-labels-with-all-translates). In detail let $\mathcal C$ be the compact closure of $(e^{2\pi\mathrm i r\theta_b})_b$ for integer $r$, and write

~~~math
    U_\psi(\xi)=\sum_b w_b\psi_b\,\xi(z_b),\qquad
    R(\xi)=\max_{\psi\in\mathcal C}|U_\psi(\xi)|,\qquad
    u_j=gj/q .
~~~

Here $\xi(z_b)$ is the corresponding embedding of $\xi\in\mathbb Z[\beta]$. In particular $R(1)=1$. By invariance of the closure under a translate,

~~~math
    R(\beta^j)=r(u_j),\qquad
    r(u)=e^{-u}\max_{\psi\in\mathcal C}\left|
                           \sum_b w_b\psi_b e^{u d_b}\right|.
~~~

For $0\le u\le10\ln T$, $r(u)\asymp e^{-u}$ and the negative log of $r$ increases with slopes between $1/2$ and $2$. Indeed the maximum after removing $e^{-u}$ differs from one by $O(D\ln T)$, using the all-ones tuple, and is Lipschitz with constant $O(D)$ on the interval. In general $r(u)\le e^{-(1-O(D))u}$ for $u\ge0$.

For every fixed $\psi$, write $U_\psi(\beta^j)=e^{-u_j}B_j+L_j$, taking $B_j=\sum_b w_b\psi_b e^{2\pi\mathrm i j\theta_b}$ for $u_j\le10\ln T$ and zero beyond. Uniformly in $\psi$,

~~~math
       \sup_l\sum_{j=l}^{l+q-1}|B_j|^\nu\ll1,\qquad
                H\sum_{j\ge0}|L_j|^2\ll D^2 .                         \tag{3}
~~~

The first estimate follows by passage to limits of translates in (1). For the second use the [block estimate (7)](a-lower-bound-for-overlap-from-three-sums-of-conjugate-angles.md#measuring-labels-with-all-translates) with error bound $O(D)$. Specifically the Euclidean norm of the perturbation on block $kq\le j<(k+1)q$ is $O((k+1)gD e^{-kg/2})$ by expanding $e^{u_j d_b}-1$ and applying the block square sum to each term. Beyond the cutoff the unperturbed term itself has squared sum $O(T^{-20}/H)$ by (1). This proves (3).

## Balancing the two losses

Let $\mathcal P(t)$ be the log integral per site in the infinite consecutive interval limit, using the density proportional to $\exp(t\sum_{j\in I}\cos y_{\beta^j})$ on Haar characters and angles in radians. Put $p(\lambda)=\mathcal P(\lambda H)/H$ and $`M=p'_+(\lambda)`$. For any finite set $I$ of positive positions let $Q(\xi)$ be the tilted mean of $\cos y_\xi$ at $t=\lambda H$. The [character bound and boundary inequality](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#controlling-every-regular-character) give

~~~math
     0\le Q(\xi)\le M\le1\quad(\xi\ne0),\qquad
          p(\lambda)\le\lambda\sup_I Q(1)+H\lambda^2/2 .
~~~

Use

~~~math
     \sigma=(1+\nu)/2,\qquad
     f(y)=\min(1,(D/y)^\sigma),\qquad f(0)=1 .
~~~

We claim that for $0<\lambda\le c/K$,

~~~math
         Q(1)\ll\lambda K(D^\sigma M+H).                              \tag{4}
~~~

Fix $I$ and set $W$ equal to the maximum of $M$, $HD^{-\sigma}$ and $\sup_{\xi\ne0} Q(\xi)/f(R(\xi))$. At $y=R(\xi)>0$ choose a maximizing $\psi$ and the rotated real part $\ell$ of $U_\psi$ with $\ell(\xi)=y$. Write $v_j=\ell(\beta^j)$ and $r_j=r(u_j)$. The [capped translation inequality (6)](finite-translations-and-log-free-overlap-on-a-nearly-complete-grid.md#the-capped-inequality) gives

~~~math
   Q(\xi)\ll\lambda H\sum_{j\in I}\min(1,v_j^2/y^2)
       \left[Q(\beta^j)+Q(\xi+\beta^j)+Q(\xi-\beta^j)\right].           \tag{5}
~~~

In particular $W$ is finite since $\sigma<2$. For $y>D$, a zero neighbor occurs at most once by nontorsion. It costs $O(\lambda H)$ and requires $y\le1$, so is covered by $O(\lambda W f(y))$. Split the cap using (3). The error part for all nonzero terms costs at most $O(\lambda M D^2/y^2)=O(\lambda W f(y))$.

It remains to use $\min(1,e^{-2u_j}|B_j|^2/y^2)$ up to $10\ln T$. On each block $kq\le j<(k+1)q$, put $z=e^{-kg}$ so $r_j\asymp z$. The sum of these caps on the block is at most

~~~math
                    C\min((z/y)^2,(z/y)^\nu)
~~~

by (3). If $r_j<y/2$ or $r_j>2y$, the bracket on nonzero labels is $O(W f(r_j))$ by the reverse triangle inequality. Also $f(r_j)\ll f(y)(y/z)^\sigma$. Summing the block bounds and retaining only those blocks intersecting the respective ranges gives

~~~math
     H\sum_{z\ll y}(z/y)^{2-\sigma}\ll1,\qquad
     H\sum_{z\gg y}(z/y)^{\nu-\sigma}\ll K .                           \tag{6}
~~~

Indeed the first is a convergent geometric sum after normalization. For the second, $\nu=1$ gives $O(\ln(e/D))$ because $y>D$ and $z\le1$. For $\nu>1$ the bound is $O(D^{-(\nu-\sigma)})=O(K)$.

At comparable radii, $y/2\le r_j\le2y$, we have $y\le2$ and the caps have sum $O(1)$ per block. For $0<v\le1/2$ their sum over $|r_j-y|\le vy$, multiplied by $H$, is $O(v+H)$ since the interval in $u_j$ has length $O(v)$ and each block has length $g\asymp H$. The full comparable range has normalized cost $O(1)$. Thus the original label at $\beta^j$ and neighbors with $|r_j-y|>y/2$ cost $O(\lambda W f(y))$. For the rest integrate the superlevel sets of $f(|r_j-y|)$ as in [the radial estimate](a-lower-bound-for-overlap-from-three-sums-of-conjugate-angles.md#sites-at-comparable-radius). The normalized cost after removing $\lambda W$ is at most

~~~math
  C\left(f(y)+H+\frac Dy\int_{f(y)}^1 v^{-1/\sigma}\,dv\right)
                    \ll K f(y).
~~~

Indeed $H\ll D^\sigma=T^{-1}$, and the last term relative to $f(y)$ is $O(\ln(e/D))$ for $\sigma=1$ and $O(D^{-(\sigma-1)})$ for $\sigma>1$. The equality $\sigma-1=\nu-\sigma$ balances this loss with (6).

Hence $Q(\xi)/f(y)\ll\lambda K W$ for $y>D$. On $y\le D$ use $M$. By decreasing $c$, $W=\max(M,HD^{-\sigma})$, and the bound at $y=1$ gives (4).

## From pressure to individual counts

In view of $D^\sigma=1/T$, (4) implies for a fixed $C\ge1$ that

~~~math
 p(\lambda)\le C\lambda^2 K p'_+(\lambda)/T+C\lambda^2 K H .
~~~

Take $u=c/K$ with $c$ sufficiently small. On $[u/2,u]$ let $a(\lambda)=p(\lambda)-2CKHu^2$. Then $a\le CK\lambda^2 a'/T$ almost everywhere. Multiplying by the integrating factor $\exp(T/(CK\lambda))$ and using $p(u)\le u$ gives

~~~math
             p(u/2)\le 2CKHu^2+u e^{-T/(CKu)}\ll Hu .
~~~

Convexity gives $M\ll H$ for $\lambda\le u/4$. At $\xi=1$ there are no zero neighbors in (5), since $I$ contains only positive exponents. Also $H\sum_{j\ge0}v_j^2\ll1$ by (3). Hence $Q(1)\ll\lambda M$ and $p(\lambda)\ll H\lambda^2$ up to $u/4$. Apply convexity and (5) again to get $M\ll H\lambda$ and $Q(1)\ll H\lambda^2$ up to $u/8$.

For a finite set $I$ of $m$ distinct nonnegative exponents, let $F_I(t)$ be the Haar integral of the exponential used to define the tilt. Add the sites from right to left, shifting the new site to zero by multiplication by a unit. At each insertion the log increment for $t=\lambda H$ is at most

~~~math
 tQ(1)+t^2(1+Q(2))/4+O(t^3)\le t^2/4+O(t^3/H).
~~~

Here we used the exponential series, $\ln z\le z-1$ and $Q(2)\le M$. Consequently

~~~math
       \ln F_I(t)\le m(t^2/4+C t^3/H),\qquad 0\lt t\le c' H/K.           \tag{7}
~~~

For inverse units use the set $\max I-I$.

Apply the [marked product estimate](finite-translations-and-log-free-overlap-on-a-nearly-complete-grid.md#equal-lists) with (7) at $2t$. If $A_h$ counts the ordered pairs of lists giving equal sums, then for $0<b\le1$,

~~~math
 \frac{t^{2h} A_h}{(h!)^2}\mathbb E_{\rm return} b^L
       \le\exp(bmt^2+Cmt^3/H),\qquad A_h\ge(mh/(2e))^h.
~~~

Take $t=aH\min(y^{1/3},1/K)$ with a small fixed $a>0$ and $b=h/(mt^2)=a^{-2}\max(y^{1/3},yK^2)$. If $b>1$, (2) is trivial after enlarging the constant. Otherwise the exponential is $e^{O(h)}$. Using $h!\le h^h$ gives $\mathbb E_{\rm return} b^L\le(C b)^h$. Markov's inequality at $b^{(1-\rho)h}$ proves (2).

## Transfer to prime cycles without lifting individual returns

Let $p$ be an $n$-bit prime, $x$ have order at least $n$ and some nonempty selection of the first $n$ powers have log binary support per position at most $(\ln 2)/68$. Take the [common lifting unit](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#transferring-the-signed-series) from this hypothesis. Suppose this unit satisfies the angular assumptions of this note or of the [three-list estimate](a-lower-bound-for-overlap-from-three-sums-of-conjugate-angles.md#the-weighted-statement), using $K=1$ in the latter case. Then (2) holds for equality **modulo the prime** on any $m$ chosen positions among the first $n$, including when the individual equalities have no known lift.

Indeed let $Z_I^\beta(t/2)$ be the signed return polynomial at the unit, each nonzero digit having weight $t/2$. Normalize each factor of $F_I(2t)$ by its constant Fourier coefficient $I_0(2t)=1+t^2+O(t^4)$. The first Fourier coefficients of the normalized factor are at least $t/2$ for small $t$ and all remaining coefficients are nonnegative. Thus (7) gives

~~~math
  \ln Z_I^\beta(t/2)\le\ln F_I(2t)-m\ln I_0(2t)\ll mt^3/H
                          \qquad (0\lt t\le c'' H/K).
~~~

The [signed comparison (3)](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#transferring-the-signed-series) with parameter $t/(1+t)$ adds at most $O(mt^3)$ in passing to the prime. The [quadratic coefficient argument](../2026-12-19/gaussian-deviations-on-arbitrary-masks-of-powers.md#the-coefficient-of-the-quadratic-term) now gives (7) at the prime after reducing the constant. It uses the signed estimate up to $2t$ and invariance of the frequency distribution under doubling. Apply the same marked product calculation there.

## A weaker hypothesis on the Fourier coefficients

It suffices in (1) to have a decomposition $c_j=\sum_b w_b e^{2\pi\mathrm i j\theta_b}=b_j+e_j$ with

~~~math
  \sup_j |e_j|\ll D/T,\qquad
  \#\{l\le j\lt l+q: |b_j|>v\}\ll v^{-\nu}
         \quad(l\in\mathbb Z,\ v>0).                                  \tag{8}
~~~

At $\nu=2$ the interval mass assumption alone suffices, by the [block square sum](a-lower-bound-for-overlap-from-three-sums-of-conjugate-angles.md#three-lists-supply-the-weights). For $\nu<2$ integrate the counting bound to see that on each block

~~~math
   \sum_j\min(1,u^2|b_j|^2)
      \ll\min(u^2,u^\nu)\qquad (u>0).
~~~

In fact the entries are bounded, giving bounded square sum, and the integral of $u^\nu v^{-\nu/2}$ over $0<v<1$ gives the other estimate. The error sequence has bounded square sum per block by subtraction. These bounds persist on taking a pointwise limit of simultaneous translates of both sequences. Thus in (3) we can use $B_j+E_j$ in place of $B_j$, with the cap sum bound for $B_j$ and $|E_j|\ll D/T$. The bound on $L_j$ is unchanged.

For $y>D$ leave unshifted the sites where $e^{-u_j}|E_j|$ is the largest of the three contributions $e^{-u_j}|B_j|,e^{-u_j}|E_j|,|L_j|$. On this set $|v_j|\le B$ for some $B\ll D/T$, and $H\sum_j v_j^2\ll1$ as before. Apply the [partial translation estimate (1)](translating-only-some-sites-in-the-sparse-pressure.md#a-translation-and-a-tail-bound-at-any-character) with $s=8T/D$. It gives (5) restricted to the shifted sites with additional error

~~~math
  \ll\exp\left(-4Ty/D+C\lambda s^2 p'_+(\lambda\cosh(sB))\right).
~~~

Here $sB$ is bounded, so $\cosh(sv_j)-1\ll s^2v_j^2$. For $\lambda\le c/K$, convexity and the [general pressure estimate (1)](../2026-12-19/a-weighted-projection-and-the-inverse-cube-in-the-sparse-pressure.md#the-uniform-bound) imply

~~~math
      p'_+(\lambda\cosh(sB))\ll K e^{-c_1K^3}+H/K\ll T^{-10}
~~~

by bounding the derivative at a fixed multiple of $1/K$ with a secant, for $T$ sufficiently large. This uses $K=\ln(eT)$ or a fixed positive power of $T$. Since $s\le8T^2$, the new error is $O(e^{-2T}f(y))$. The shifted sites have $|v_j|\le3\max(e^{-u_j}|B_j|,|L_j|)$, so all the earlier block estimates apply.

In the proof of (4) the additional error after division by $f$ is absorbed in $W\ge HT$ when taking the supremum. At $y=1$ retain $O(e^{-2T})$ as an additive term in (4). The pressure argument on $[u/2,u]$ still works since $\lambda e^{-2T}\ll KH\lambda^2$ there. From $M\ll H$ onward the proof uses the full translation (5), so (7) and (2) follow unchanged.

The remaining issue for the overlap estimate is to obtain a fixed $K$ with no assumptions on the conjugates. Even that would yield a range proportional to $mH^2$. The [uniform disjointness criterion](how-rare-are-disjoint-lists-in-an-equal-sum.md#a-test-on-the-entire-sparse-range) needs a range proportional to $m$ with an absolute constant.
