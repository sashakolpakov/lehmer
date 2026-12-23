# A supporting line at every ordinary minimum

## One slope for all lengths and alphabets

For $n^3$-bit primes $p$ and multipliers $x$ of order at least $n^3$, minimize the log number of ordinary binary subset sums of $1,x,\ldots,x^{n-1}$ modulo $p$. Write $nr(n)$ for the minimum and fix **any** winning input. Put

~~~math
 S_j(a)=\ln\#\left\{\sum_{i=0}^{j-1}v_i x^i\bmod p:
                      v_i\in\{0,\ldots,a\}\right\},
 \quad S_j=S_j(1),\quad s=r(n),\quad \ell=\ln(1/s).
~~~

Thus $`S_0(a)=0`$. The prime and multiplier stay fixed as $j,a$ vary. The same statements hold at every minimizing nontorsion algebraic unit, using equality in its number field.

**Theorem.** There are absolute $\delta>0$ and $`s_0>0`$ such that for all sufficiently large $n$ with $`s\le s_0`$, there is a slope $`b_n\ge0`$ satisfying, simultaneously for all integers $j\ge0$ and $a\ge1$,

~~~math
 \boxed{\displaystyle
     S_j(a)\le S_n+(j-n)b_n+
               O\!\left(R_n\left(1+\frac{\ln a}{\ell}\right)\right),
    \qquad R_n=s^\delta X,\qquad
    0\lt X\ll 2S_n-S_{2n}\le 2n(s-r(2n)).}                         \tag{1}
~~~

Here $X$ is the native excess defined below. In particular the error does not grow with the distance from the minimizing length. We have $`b_n\le s+O(R_n/n)`$ and, for even $n$,

~~~math
       2r(2n)-s-O(R_n/n)\le b_n
                           \le 2s-r(n/2)+O(R_n/n).                  \tag{2}
~~~

For all integers $0\le j\lt n\lt t$ the chord inequality reads

~~~math
 \boxed{\displaystyle
          \frac{(t-n)S_j+(n-j)S_t}{t-j}\le S_n+O(R_n).}            \tag{3}
~~~

This also holds with $`S_j,S_t`$ replaced by the respective **minima** at their own lengths wherever the transfer to units applies. In particular, for all $0\le j\le n$,

~~~math
              S_j-js\le (1-j/n)(2S_n-S_{2n})+O(R_n).               \tag{4}
~~~

The coefficient applies to every fraction $j/n$, without any condition on divisibility.

## A single polynomial and its quotient volume

By the [transfer to units](the-relative-drops-carried-by-two-ordinary-readings.md#finding-a-short-interval-with-little-decrease) and the [partition lift](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units), $nr(n)$ is also the minimum over nontorsion algebraic units. For a prime input take a winning unit with minimal polynomial $P$ vanishing at $x$ modulo $p$. Evaluation modulo $p$ is a quotient map on the additive readings at **all** lengths and alphabets. Binary equality tests agree through $2n$. Indeed a marked irreducible factor of a first collision has degree below $n$ and log Mahler measure at most $(\ln n)/2$. A nonzero difference at the unit through $2n$ has nonzero integer norm at most $(2n)^n n^n\lt p$, so cannot vanish modulo $p$. It suffices to work at the unit and then take the quotient.

Let $\Lambda$ be the integer kernel at that unit in width $n$. Let $M\subseteq\Lambda$ be the greatest-rank lattice minimizing

~~~math
             \ln\det M+(n-\mathop{\mathrm{rank}}M)\ln\sqrt 2
~~~

with Euclidean covolumes in the spans. Write $`G_0`$ for its monic polynomial gcd, and put $`X=S_n-n\ln M(G_0)`$ with $`M(G_0)`$ denoting Mahler measure. The inequalities on $X$ in (1) follow from the [two-block estimate](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) and minimality at $2n$.

Use the polynomial $G$ of degree $D$ in the [proof of the summable doubling bound (4)](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial). It is monic with unit constant term and $P\mid G$. We need

~~~math
     D\ell\ll s^\rho X,\qquad
     L:=\{v\in\mathbb Z^n:G\mid v(T)\}\subseteq M                 \tag{5}
~~~

for some absolute $\rho>0$. In that proof $G$ comes from consecutive widths $i,i+1$ with equal codimension. The minimizing lattice at $i$ contains all fitting shifts of $G$, so all their translates into width $n$ belong to $M$ by nesting. These generate $L$. The proof bounds $D\ell$ itself. It uses $D\ell\ll Y\ll X$ there and treats $Y\le s^{1/40}X$ directly, then proves the power saving for $D\ell$ in both remaining cases. In particular $D=o(n)$ as $s\to0$.

Work in the additive group

~~~math
     \mathcal V=(\mathbb R[T]/(G))/J,\qquad
      J=\ker\big(\mathbb Z[T]/(G)\to\mathbb Z[T]/(P)\big).
~~~

Use Lebesgue measure in the $D$ coefficient coordinates on a fundamental domain of $J$. Multiplication by $T$ preserves this measure by the unit constant terms. Let $`U_j`$ be the image in $\mathcal V$ of the sums of $1,T,\ldots,T^{j-1}$ with real coefficients in $[0,1]$. For $j\ge D$ put $`W_j=\ln\mathop{\mathrm{vol}} U_j`$. Then $`W_D=0`$ since distinct points in the initial half-open unit cell remain distinct modulo $J\subseteq\mathbb Z^D$. Also $`W_j`$ is nondecreasing. We claim

~~~math
      S_j(a)\le W_j+D\ln(a+1)\quad(j\ge D),\qquad
      W_n\le S_n+O(s^{1/48}X).                                     \tag{6}
~~~

For the first bound, translate the initial unit cell by one representative per digit reading. These cells are disjoint modulo $J$ and lie in the image of the coefficient box $[0,a+1]^j$. This image has volume at most $`(a+1)^D\mathop{\mathrm{vol}} U_j`$ since multiplication by $a+1$ has local Jacobian $(a+1)^D$.

For the second bound write $`E_L,E_M`$ for orthogonal projections off the spans of $L,M$, and $C=[0,1]^n$. For a lattice $B$ let $`V_B`$ denote volume after reduction modulo $B$. In these orthogonal coordinates,

~~~math
        e^{W_n}=\det L\ V_{E_L\Lambda}(E_L C).
~~~

Indeed monic reduction modulo $G$ identifies $`E_L\mathbb Z^n`$ with $\mathbb Z^D$, and $`E_L\Lambda`$ with $J$ since $n\ge D$ and $P\mid G$. The former lattice has covolume $1/\det L$ by saturation, giving the Jacobian.

Projection from the space for $L$ to the space for $M$ maps $`E_L\Lambda`$ onto $`E_M\Lambda`$. Its fiber lattice is $`E_L M`$, since $M$ is saturated by optimality and the original kernel is saturated. This lattice has full rank in the orthogonal complement of $`\mathop{\mathrm{span}} L`$ inside $`\mathop{\mathrm{span}} M`$ and covolume $\det M/\det L$. Thus each fiber of the reduced body has volume **at most** $\det M/\det L$. Fubini on the quotient follows by lifting a basis of $`E_M\Lambda`$ and then reducing in the fiber. Consequently

~~~math
     e^{W_n}\le \det M\ V_{E_M\Lambda}(E_M C).
~~~

Taking logs and using the [common cube formula (1)](one-volume-formula-for-all-images-of-an-ordinary-binary-word.md#a-single-projected-cube) proves (6).

## Overlapping intervals in the same quotient

For integers $m,h$ with $h\ge1$ and $m-h\ge D$,

~~~math
                   W_{m-h}+W_{m+h}\le 2W_m+2D\ln2 .                 \tag{7}
~~~

Indeed put $`A=U_m`$, $`B=T^h U_m`$ and $`C'=T^h U_{m-h}\subseteq A\cap B`$. For every $`z\in U_{m+h}`$ one can split its coefficients into $z=u+v$ with $u\in A$ and $v\in B$. In the product $(A+A)\times(B-B)$ the fiber of addition over $z$ contains $(u+w,v-w)$ for every $w\in C'$. Integrating first in the first coordinate at fixed sum, then in the sum, gives

~~~math
      \mathop{\mathrm{vol}} U_{m+h}\ \mathop{\mathrm{vol}} U_{m-h}
          \le \mathop{\mathrm{vol}}(A+A)\ \mathop{\mathrm{vol}}(B-B)
          \le 2^{2D}(\mathop{\mathrm{vol}} U_m)^2 .
~~~

The upper estimate uses convexity and central symmetry before passing to the quotient, and the local Jacobian of doubling. This proves (7).

On every integer interval $[j,t]$ with $j\ge D$, the chord between the values of $W$ lies at most $2D\ln2$ above $W$ throughout. Indeed subtract $W$ from the affine chord and take its maximum $`M_{\max}`$ on the integer interval. If positive, the maximizing point is interior. It is the midpoint between the nearer endpoint and another integer point of the interval. Thus (7) gives $`M_{\max}\le M_{\max}/2+D\ln2`$.

Now set

~~~math
               b_n=\sup_{t>n}
                 \frac{W_t-W_n-2D\ln2}{t-n}.                       \tag{8}
~~~

It is nonnegative by monotonicity and unbounded available lengths. For every $D\le j\lt n$, the chord estimate at $n$ gives

~~~math
              b_n\le \frac{W_n-W_j+2D\ln2}{n-j}.
~~~

In particular it is finite by $j=D$. Together with (8) we have $`W_j\le W_n+(j-n)b_n+2D\ln2`$ on the full range $j\ge D$. At $j=D$ this gives $`b_n\le s+O((s^{1/48}X+D)/n)`$ by (6). Hence $`S_n+(j-n)b_n\ge-O(s^{1/48}X+D)`$ even for $0\le j\lt D$, where $`S_j(a)\le D\ln(a+1)`$.

Using (5) and (6) proves (1) with $\delta=\min(\rho,1/48)$, decreasing $`s_0`$ if necessary. Taking $j=n/2,2n$ in (1) proves (2) since $`S_j\ge jr(j)`$ at those lengths. Averaging (1) at two endpoints with barycenter $n$ proves (3), including the variant with the minima by working at the unit. Taking $t=2n$ gives (4).

## The coefficient in the Abel mean

At $n=2^i$ put $`s_i=r(n)`$ and use the [normalized Abel mean](an-abel-mean-that-detects-the-number-of-neutral-roots.md#the-series-of-averages-at-consecutive-minima)

~~~math
       Z_i=\frac1{n S_n}\sum_{j=1}^n(1-1/n)^{j-1}(S_j-js_i).
~~~

Since the weighted sum of $1-j/n$ divided by $n$ is exactly $(1-1/n)^n$, (4) gives

~~~math
    Z_i\le (1-1/n)^n\frac{2S_n-S_{2n}}{S_n}
                  +O(R_n/S_n)
        \le 2(1-1/n)^n\left(1-\frac{s_{i+1}}{s_i}\right)
                  +O(R_n/S_n).                                     \tag{9}
~~~

For any $0\le\eta\lt\delta$ and sufficiently large $I$,

~~~math
       \sum_{i\ge I:\ s_i\le s_0}
             \frac{R_{2^i}}{2^i s_i^{1+\eta}}\ll_\eta s_I^{\delta-\eta}.
~~~

Indeed (1) bounds each summand by a constant times the integral of $v^{\delta-\eta-1}$ from $`s_{i+1}`$ to $`s_i`$. These intervals have disjoint interiors by concatenation at a minimizing unit. The error is thus summable even for alphabets growing up to $\exp(\ell s^{-\eta})$ in (1). The leading term in (9) still involves the relative drops, whose summability is open.
