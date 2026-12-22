# A power comparison of ordinary and collision counts

## The two estimates

Let $`Z=\sum_{i=0}^{n-1}\epsilon_i x^i`$ with independent fair binary digits. Take either a nontorsion algebraic unit $x$, or a multiplier of order at least $n$ in $`\mathbb F_p^\times`$ with $`n=\lceil\log_2 p\rceil`$. For an independent copy $Z'$ put

~~~math
 S=\ln|\mathrm{supp}\,Z|,\qquad u=-\ln\Pr(Z=Z'),\qquad
 t=u/n,\qquad \ell=\ln(1/t),\qquad \lambda=\sqrt t .
~~~

For unit inputs put $\alpha=x$. At a prime take any nontorsion unit $\alpha$ from the [exact lift (2)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md), available for all sufficiently small $t$ as checked below. Write $H$ for logarithmic Mahler measure and put

~~~math
 H_{\parallel}(\alpha)=
  \min\{H(\beta):\beta\in\mathbb Q(\alpha),
            \ \beta^a=\alpha^b\text{ for some integers }a,b\ge1\}.
~~~

These $\beta$ are nontorsion units. The minimum exists by finiteness at bounded degree and bounded measure.

For each width $w\le n$ let $`\Lambda_w`$ consist of the integer coefficient vectors of polynomials of degree below $w$ vanishing at $x$ in the given reading. At threshold $v$ write

~~~math
 B_v(w)=\min_{M\subseteq\Lambda_w}
            \left(\ln\det M+v(w-\mathrm{rank}\,M)\right).
~~~

Use covolume in the span and $\det 0=1$. Let $`M_v(w)`$ be the greatest-rank minimizing lattice, with codimension $`k_v(w)`$ in $\mathbb R^w$.

**Theorem.** There is an absolute $c>0$ such that for sufficiently small $t$, if

~~~math
                   H_{\parallel}(\alpha)\ge\exp(-t^{-c}),              \tag{1}
~~~

then at every integer width in the indicated range,

~~~math
       \boxed{\displaystyle k_\lambda(w)\ll t^c u/\ell
                          \qquad(n t^{1/4}\le w\le n).}                \tag{2}
~~~

At the original width the log counts satisfy

~~~math
        \boxed{\displaystyle 0\le S-u\ll t^c u .}                    \tag{3}
~~~

All constants are absolute. Both conclusions hold unconditionally when $n$ is sufficiently large and $`t\le(\ln\ln n)^{-C_0}`$ for a sufficiently large absolute $`C_0`$. The restriction (1) concerns units in the field of the marked root even when the minimizing lattice has many extra factors.

## Splitting the marked polynomial

Put $`v_0=\ln\sqrt2`$. The collision probability is at most the largest atom and at least the reciprocal of the support size. Thus $u\le S$ and the [binary lattice comparison (1)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) gives

~~~math
                         B_{v_0}(n)\le48u .                           \tag{4}
~~~

Also $u\ge\ln2$ by conditioning on all but the first bit, so $n\to\infty$ as $t\to0$. Hence the exact lift applies at a prime. For all $w\le n$ and $`0\le v\le v_0`$ the minimizing lattices are identical for $x$ and $\alpha$. In particular they are saturated in $\mathbb Z^w$, since the kernel at $\alpha$ is saturated and saturation within it can only improve a nonsaturated lattice.

Write $d=[\mathbb Q(\alpha):\mathbb Q]$. At width $n$ the kernel at $\alpha$ has codimension $\min(d,n)$, so (4) gives $`d\le 48u/v_0`$ for small $t$. Factor the minimal polynomial as $P(T^r)$ with $r$ maximal, allowing $r=1$. Then $P$ is irreducible with exponent gcd one and is the minimal polynomial of $\gamma=\alpha^r$. We have

~~~math
                      H_{\parallel}(\gamma)\ge H_{\parallel}(\alpha)
~~~

by field inclusion and the defining power relation.

At every width $w$ the kernel for $\alpha$ splits by positions modulo $r$ into the orthogonal direct sum of the kernels for $\gamma$ at the corresponding lengths. Indeed $1,\alpha,\ldots,\alpha^{r-1}$ are independent over $\mathbb Q(\gamma)$ by the degree ratio. The costs and chosen codimensions add. To see this for two summands, intersect a trial lattice with the first and project it onto the second. The ranks add and the product of the two determinants is at most the original determinant, by contraction on the orthogonal quotient. Conversely the direct sum of minimizing trials attains the sum of the costs. Equality forces both component trials to minimize, so taking greatest ranks proves the codimension assertion as well.

Let $`\widetilde B_v,\widetilde k_v`$ denote the cost and codimension at $\gamma$. Put $U=u/r$ and $N=n/r$ so that $U/N=t$. The cost is nondecreasing in width by intersecting with the hyperplane omitting the last site, since any lost rank has quotient length at least one. A new site costs at most $v$ by padding. Therefore

~~~math
  \widetilde B_{v_0}(\lfloor N\rfloor)\le48U,\qquad
  \widetilde B_{v_0}(\lceil N\rceil)\le48U+v_0\le96U,                  \tag{5}
~~~

where $`r\le d\le48u/v_0`$. In particular $N t^{1/4}=U t^{-3/4}\to\infty$. Every summand of a width in (2) has length $W$ with $N t^{1/4}/2\le W\le\lceil N\rceil$.

## A determinant comparison at a repeated codimension

Fix any such $W$. At every integer $j$ between $W/2$ and $W$, (5) yields

~~~math
       \widetilde B_\lambda(j)\le96U,\qquad
       \widetilde k_\lambda(j)\le96U/\lambda\ll Wt^{1/4}=o(W).
~~~

The minimizers are nonzero. By [nesting under both shifts](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) their codimensions decrease weakly. There must be $W/2\le j\lt W$ with equal codimensions $D$ at $j,j+1$, since otherwise the total decrease would exceed the initial codimension. At these two widths the minimizers are the fitting shifts of the same primitive integer polynomial $G$ of degree $D$ with both endpoints nonzero, by the consecutive-width argument in the same reference. In particular $P\mid G$.

For any polynomial $F$ in use let $`d_F=\deg F`$, $`H_F=\ln M(F)`$, and let $`f_F(s)`$ be the log covolume of its first $s$ coefficient shifts. Write $`E_F(s)=f_F(s)-sH_F`$. This is nonnegative, nondecreasing and concave starting from zero. Indeed the successive orthogonal distances are nonincreasing by shift isometry, and each is at least $`e^{H_F}`$ by Jensen's inequality on the product of $F$ with the monic polynomial remaining after orthogonalization.

Put $\tau=U/j$, so $t/2\le\tau\le4t^{3/4}$ and $\ln(1/\tau)\asymp\ell$. Then

~~~math
   (j-D)H_G\le f_G(j-D)\le96U,\qquad H_G\ll\tau .
~~~

Since $`e^{H_G}\lt2`$ bounds both nonzero integer endpoint coefficients in absolute value, $G$ is monic with unit constant up to sign. Normalize it to be monic. The [disjoint block bound (6)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) gives

~~~math
       \tfrac D2\ln\lfloor j/D\rfloor\le f_G(j-D).
~~~

As $j/D\gg t^{-1/4}$, this proves $D\ll U/\ell$. By concavity,

~~~math
     0\le E_G(j)-E_G(j-D)\le\frac{D}{j-D}E_G(j-D)\ll D\tau,
                      \qquad E_G(j)\ll U .                           \tag{6}
~~~

For every monic $P\mid F\mid G$, the shifts of $F$ are an admissible trial at width $j$. Thus

~~~math
 \begin{aligned}
   f_F(j-d_F)+\lambda d_F&\ge f_G(j-D)+\lambda D,
   \\ E_F(j)&\ge E_F(j-d_F)
       \\ &\ge E_G(j-D)+(j-D)(H_G-H_F)+(D-d_F)(\lambda-H_F)
       \\ &\ge E_G(j-D),
 \end{aligned}                                                       \tag{7}
~~~

since $`H_F\le H_G=O(t^{3/4})`$ and $\lambda=\sqrt t$. In fact $`E_F(j-D)\ge E_G(j-D)`$ exactly. By concavity $`E_F(j-D)\ge E_F(j-d_F)(j-D)/(j-d_F)`$, and in (7) we have $`\lambda-H_F\ge E_G(j-D)/(j-D)`$ for small $t$, so the term proportional to $`D-d_F`$ absorbs the loss.

Use the [capped maximum](forward-decay-with-unequal-widths.md#widths-and-sorting) $`\mathcal L_F(j)`$ with cap $`j+d_F`$ and the linear term removed. The inequalities $`E_F(j)\le\mathcal L_F(j)\le E_F(j)+d_F/2`$, (6) and (7) give

~~~math
               \mathcal L_F(j)\ge\mathcal L_G(j)-O(D)                 \tag{8}
~~~

simultaneously for every such divisor.

Now apply the [power saving in the degree of a collision polynomial](a-power-saving-in-the-degree-of-a-collision-polynomial.md) at shift count $j$, rate $\tau$ and size $j\tau=U$. All size and divisor conditions were verified with absolute constants above. Let $\delta>0$ be its absolute exponent and choose $0\lt c\lt\min(1/8,3\delta/4)$. By (1) and $`H_G\lt1`$,

~~~math
          \ln(H_G/H_{\parallel}(\gamma))\le t^{-c}\le\tau^{-\delta}
~~~

for sufficiently small $t$. We obtain

~~~math
       \widetilde k_\lambda(W)\le D
           \ll \frac{\tau^\delta U}{\ln(1/\tau)}
           \ll \frac{t^c U}{\ell} .
~~~

Adding over the $r$ summands proves (2).

## Comparing the two counts at the original reading

Return to the kernel at $x$ and set $`M=M_{v_0}(n)`$, $`h=k_{v_0}(n)`$. By (2) and nesting, $`h\le k_\lambda(n)\ll t^c u/\ell`$. We claim

~~~math
       S\le\ln\det M+h\ln2+\tfrac12\ln\binom nh
                            \le\ln\det M+O(t^c u).                    \tag{9}
~~~

For the first inequality let $A$ be orthogonal projection off the span of $M$ in orthonormal coordinates. The lattice $L=A\mathbb Z^n$ has determinant $1/\det M$ by saturation and basis completion. Equal projections imply equal readings. Put $K=A[0,1]^n$ and choose $h$ linearly independent columns of $A$. They span a sublattice $`L_0`$ of finite index in $L$, with a half-open fundamental cell inside $K$. For each coset of $`L_0`$ in $L$, translates of this cell by the coset points in $K$ are disjoint and contained in $2K$. Summing over cosets gives

~~~math
          |\mathrm{supp}\,Z|\le |L\cap K|
                     \le 2^h \mathrm{vol}(K)\det M .
~~~

The volume is the sum of the absolute maximal minors of $A$ by the zonotope volume formula. Their squares sum to one by Cauchy–Binet. This proves the first inequality of (9). For the second, $y\ln(en/y)$ increases up to $n$, and at $y=Ct^c u/\ell$ its logarithmic factor is $O(\ell)$.

For the reverse estimate, (2) gives consecutive widths $m,m+1$ in $[nt^{1/4},2nt^{1/4}]$ with $`k_\lambda(m)=k_\lambda(m+1)=k\ll t^c u/\ell`$. Indeed throughout the interval the codimensions are nonincreasing and $o(nt^{1/4})$. As above the minimizers consist of all fitting shifts of one polynomial $Q$ of degree $k$. Its log measure is at most $48u/(m-k)\ll t^{3/4}$ by (4), so it is monic with unit constant after normalization. Let $`T_i`$ denote its shift lattice at width $i$. By nesting all translates of $`T_m`$ belong to $M$, so $`T_n\subseteq M`$.

Project orthogonally off $`T_n`$ by $\Pi$, and put

~~~math
      J=\Pi\Lambda_n,\qquad
      A_Q=\ln\det T_n+\tfrac k2\ln\pi-\ln\Theta_J,\qquad
      \Theta_J=\sum_{z\in J}e^{-\|z\|^2}.
~~~

Use the [early recurrence estimate (5)](../2026-12-20/retaining-all-congruences-in-the-gaussian-approximation-to-binary-collisions.md#an-upper-bound-from-an-early-recurrence) with $q=\lfloor t^{-1/8}\rfloor$. Its dual lattice hypothesis follows by testing the kernels of orthogonal quotients of $`T_m`$ at threshold $\lambda$, and padding $`T_m`$ gives $`\ln(\det T_{m+1}/\det T_m)\le\lambda`$. Here $qm/n\le2t^{1/8}$, so for an absolute $b>0$,

~~~math
         A_Q-u\ll k(\lambda+qm/n)+m e^{-bq}+n e^{-b/\lambda}
                     \ll t^c u/\ell .                                \tag{10}
~~~

In the last estimate use $n=u/t$ and exponential decay in $t^{-1/8}$.

Finally the [projected lattice estimate (5) and its consequence](../2026-12-21/the-collision-bound-with-a-single-logarithm.md#passing-to-the-final-polynomial) give $`A_Q\ge\ln\det M-O(k)`$. For clarity, $\Gamma=\Pi M$ is primitive in $J$ with $`\det\Gamma=\det M/\det T_n`$, since the integral kernel of $\Pi$ is $`T_n`$. Write $J'$ for the projection of $J$ off $\Gamma$. Summing over cosets and applying Poisson summation as in that estimate gives

~~~math
   \Theta_J\le
        \frac{\pi^{(k-h)/2}}{\det\Gamma}\,
             \Theta_{J'}\sum_{\xi\in\Gamma^\vee}e^{-\pi^2\|\xi\|^2}.
~~~

The last two factors have log $O(k)$ by optimality of $M$ at the fixed threshold $`v_0`$ and the cited Gaussian bound. This argument only uses $`T_n\subseteq M`$ and saturation of $`T_n`$, so it applies with the present choice of $m$. Combining with (10) and (9) proves (3). In fact we have the more precise one-sided estimate $`B_{v_0}(n)\le u+O(t^c u/\ell)`$.

## An unconditional range

Each candidate in $`H_{\parallel}(\alpha)`$ has degree at most $d\le n$. The [degree bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md), together with bounded-degree finiteness, gives $`H_{\parallel}(\alpha)\gg(\ln\ln n/\ln n)^3`$ for large $n$. Hence $`\ln(1/H_{\parallel}(\alpha))=O(\ln\ln n)`$ whenever $t$ is small, since $`H_{\parallel}(\alpha)\le H(\alpha)\le48t`$ by (4) and the [lattice lower bound (9)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#all-masked-strides-from-one-unit). For $`C_0c>1`$ and $`t\le(\ln\ln n)^{-C_0}`$ this proves (1). Outside this range the argument still requires the stated bound on $`H_{\parallel}(\alpha)`$.
