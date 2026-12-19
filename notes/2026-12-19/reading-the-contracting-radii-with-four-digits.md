# Reading the contracting radii with four digits

For the binary set $B$ at an $n$-bit prime, compare $B+a\cdot B$ with $B+a y^k\cdot B$. Here $y$ is the multiplier defining $B$, the dot denotes scalar multiplication and $a$ is a positive integer. We show that the increase in log count measures the amount by which the contracting roots exceed a prescribed logarithmic radius. The first crossing for the scalar dilates alone fixes the scale.

One application uses the same scalar in every test. If the increases vanish after normalization at certain short shifts, the signed return generating function has the full sparse pressure law. Conversely a failure of that law forces a positive increase in this four-digit count on a short shift.

## The mixed count

Take the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform growth. Here $n=2^j$ and $y$ is the selected multiplier at the original prime $p$. Put

~~~math
 B=\left\{\sum_{i=0}^{n-1} b_i y^i:b_i\in\{0,1\}\right\},
 \qquad S=\ln|B|,\quad Q=2S-\ln|B+y^n\cdot B|,
 \quad\rho=S/n,\quad T=\ln(1/\rho).
~~~

Write $\beta$ for the lifting unit of degree $d$, $P$ for its minimal polynomial, $H=\ln M(P)$ and $r_z=|\ln|z||$ for its conjugates. Use the bounds [in (1) of the radial estimate](a-radial-cut-for-all-singular-values-of-a-long-shift.md#the-estimate) as well as

~~~math
       nH=S-Q+O(Q/T),\qquad
       Q\gg S/(j(\ln j)^2),\quad Q\ll d\ln n=o(S),\quad
                             \rho\gg(\ln j/j)^3.                      \tag{1}
~~~

For the first identity use the [power saving (3)](a-power-saving-for-ordinary-binary-words-on-rotated-polynomials.md#binary-support-and-the-volume-of-the-projection) at widths $n,2n$ for $P$. Its proof at $2n$ takes exactly the same suffix with a longer prefix. The log of projected cube volume is

~~~math
  U_n+O(d(1+\ln(1+Q/d))),\qquad
    U_n=\tfrac12\sum_z\ln^+\frac{\min(n,1/r_z)}d ,
~~~

at both widths by [the radial formula (23)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width), using $1/0=\infty$. This error is $O(Q/T)$ by the degree bound and monotonicity in $d$. The shift excess changes by $O(Q/T)$ by the [width estimate (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error). Thus the log counts differ by $nH+O(Q/T)$ as asserted. The other bounds come from the selection and the [degree estimate for the new unit](all-short-strides-at-one-near-minimum-in-the-original-prime.md#removing-the-collisions).

**Theorem 1.** Take coprime positive integers $a\ge b$ with $d\ln(2a)\le n/4$. Put $t=\ln(a/b)$ and take $1\le k\le n$ with $dt/k\le\sqrt\rho$. Define

~~~math
      L=d\ln a+\sum_{|z|<1}(kr_z-t)_+,\qquad
                  E=\frac QT\ln(2+dtT/Q).
~~~

Then uniformly,

~~~math
 \boxed{\begin{aligned}
  \ln |b\cdot B+a y^k\cdot B|&=S+\min(S,L)+O(E),
  \\ \ln |(b\cdot(B-B))\cap(a y^k\cdot(B-B))|
                          &=(S-L)_++O(E).
 \end{aligned}}                                                       \tag{2}
~~~

The log of the largest number of pairs in $B^2$ giving a common output also equals $(S-L)_++O(E)$. The quantity $L$ has the equivalent form

~~~math
     L=\sum_{z}\ln\max(b,a|z|^k)=d\ln b+\sum_z(t+k\ln|z|)_+ .
~~~

The first form follows by factoring out $a|z|^k$ and using the unit norm.

### The upper bound on common representations

Work in $\mathcal O=\mathbb Z[\beta]$. All comparisons of the indicated outputs and signed inputs lift exactly. The log of any nonzero norm of a difference is at most $d\ln(8an)+2nH<\ln p$. A common signed value gives a pair in $\mathcal O$ with $b u=a\beta^k v$. Coprimality and the unit condition give

~~~math
                 u=a\beta^k w,\qquad v=bw,\qquad w\in\mathcal O.
~~~

Use on $\mathcal O$ the [Lewis norms](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) at widths $n\le l\le n+d$ and form the norm

~~~math
                   |w|_l^2=b^2\|w\|_l^2+a^2\|\beta^k w\|_l^2 .
~~~

All solutions have $`|w|_n\le\sqrt{2d}`$. Minus log covolume at $n+d$ in the original metric is at most $S+O(d+QT\rho^{2/5})$ by [the balanced lattice bound (5)](counting-solutions-by-the-successive-minima-of-the-integer-equations.md#ball-counts-in-a-space-of-dimension-d) with empty family, using $K=\ln|B-B|=S+O(d+QT\rho^{2/5})$. The new metric increases log covolume by at least $L$. Indeed factor out $b$ in each dimension. The graph volume of multiplication by $(a/b)\beta^k$ dominates the product of the eigenvalue moduli exceeding one by the exterior power bound. Identity and multiplication by $\beta$ still contract to the next width. Thus the [same rank growth and lattice ball argument (6)–(7)](counting-solutions-by-the-successive-minima-of-the-integer-equations.md#ball-counts-in-a-space-of-dimension-d) bounds the log count by $(S-L)_++O(d+QT\rho^{2/5})$. Subtract a fixed pair to bound every fiber. This gives the lower bound on the image by counting the input pairs.

### The volume for the two windows

Let $V_0$ be the matrix of the first $n$ powers in the power basis of $\mathcal O$ and $A$ multiplication by $\beta$ in this basis. Consider the matrix

~~~math
                         W=[\,bV_0,\ aA^k V_0\,] .
~~~

All distinct integer outputs have disjoint translates of the half-open power-basis unit cell inside $W[0,2]^{2n}$ because the first $d$ columns are $b$ times the identity. Its log volume is

~~~math
             d\ln2+\tfrac12\ln\det(WW^\top)+\ln\mathop{\mathrm{vol}} Z_W ,
~~~

where $Z_W$ is the orthogonal projection of the unit cube to the row space of $W$. On changing the rows to the complex embedding basis the same Vandermonde factor occurs for $W$ and $V_0$. By the [radial cut estimate (2)](a-radial-cut-for-all-singular-values-of-a-long-shift.md#the-estimate),

~~~math
   \tfrac12\ln\frac{\det(WW^\top)}{\det(V_0V_0^\top)}
                    =d\ln b+F_k(t)\le L+O(E).
~~~

We verify that the projection does not cost a second radial term,

~~~math
            \ln\mathop{\mathrm{vol}} Z_W
                       \le U_n+O(d(1+\ln(1+Q/d))).                    \tag{3}
~~~

Use the numbers $T_i$ of the [recurrence subspace bound (14)–(15)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#effective-lengths-of-recurrence-subspaces) for the original $n$ columns. For a threshold $R$ the roots with $T_i\le R$ give a nested real subspace of the row space of $W$ of dimension the number of these roots. Indeed each selected complex row concatenates a multiple of the original row with another multiple of that same row. The selection respects conjugation, and the first window gives independence. Each of the two windows of a vector $v$ in this subspace satisfies the original one-norm bound. Thus

~~~math
                   \|v\|_1\ll\sqrt{2dR}\,\|v\|_2 .
~~~

As in [the successive projection proof](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#volume-by-successive-orthogonal-projections), group by $h=\lceil\log_2 T_i\rceil$ with sizes $b_h$. The projection of the centered cube to each orthogonal increment is contained in a ball of radius $C\sqrt{d2^h}$, by the last estimate on its support function. Adding log volumes costs at most

~~~math
               O(d)+\tfrac12\sum_i\ln T_i
                         +\tfrac12\sum_{h:b_h>0} b_h\ln(d/b_h).
~~~

The same bounds on both sums give (3). In detail the first sum is at most $2U_n+O(d(1+\ln(1+Q/d)))$ by (14) there. Also $U_n=O(Q)$ by (1) and the single-window volume formula. The distribution $b_h/d$ has mean $O(1+Q/d)$ and hence entropy $O(1+\ln(1+Q/d))$ by comparison with a geometric distribution of that mean.

Finally $\tfrac12\ln\det(V_0V_0^\top)+U_n=S+O(Q/T)$ by the same single-window formula and complementary minors. This proves the image upper bound, including the trivial cap $2S$. A largest fiber and its signed differences give both remaining lower bounds of (2).

## A finite test of where the log measure lies

Use one integer scalar determined entirely by the binary sums. Set

~~~math
  m=\min\{1\le l\le n:\ln|B+2^l\cdot B|\ge3S/2\},
               \qquad a=2^{\lfloor m/2\rfloor}.
~~~

For a real parameter $1\le R\le (T/\rho)^{1/3}$ put

~~~math
        k_R=\left\lfloor\frac{n}{4R}\right\rfloor,\qquad
        D(R)=\frac{\ln |B+a y^{k_R}\cdot B|-\ln|B+a\cdot B|}
                         {k_R\rho}.
~~~

**Theorem 2.** Uniformly in this range,

~~~math
  \boxed{\displaystyle
     D(R)=\frac1H\sum_{|z|<1}(r_z-RH/d)_+
                               +O\left(\frac{R\ln j}{jT}\right).}     \tag{4}
~~~

In particular the error throughout is $O(T^{-2/3})$ by (1). To prove (4), use the [first crossing estimate (11)](counting-solutions-by-the-successive-minima-of-the-integer-equations.md#the-abel-mean-and-a-sharp-cutoff-using-only-four-digits). With $t=\ln a$ it gives

~~~math
           dt=S/4+O(Q/T),\qquad
                 \ln|B+a\cdot B|=S+dt+O(Q/T).
~~~

Thus $dt/k_R\ll R\rho=o(\sqrt\rho)$ and $dt+k_RH\le(1/2+o(1))S$. Apply (2) with $b=1$. The error is $O(Q(\ln j)/T)$ by (1). The change in the sum of positive parts on replacing $t$ by $k_R RH/d$ is at most $|dt-k_R RH|\ll Q+RH=O(Q)$. Also $H/\rho=1+O(Q/S)$. This proves (4) since $T\ll\ln j$.

In particular the function of $R$ in this finite test is within the stated uniform error of a decreasing convex function taking values in $[0,1]$. The function measures a tail of the **mass**, since

~~~math
 \frac1{2H}\sum_{\substack{|z|<1\\r_z>2RH/d}}r_z
       \ \le\ \frac1H\sum_{|z|<1}(r_z-RH/d)_+
       \ \le\ \frac1H\sum_{\substack{|z|<1\\r_z>RH/d}}r_z .            \tag{5}
~~~

It tends to one if the contracting mass is carried by $o(d/R)$ roots up to $o(H)$, including the case of one contracting root. Indeed $R/d\to0$ by (1) and the lower bound for $S$. For any subset of $s$ contracting roots, its fraction of the mass is at most $D(R)+Rs/d+O(T^{-2/3})$.

## A consequence for the signed return series

For $1\le w\le n$ put

~~~math
       Z_w(x)=\sum_{\substack{b\in\{-1,0,1\}^w
                                \\ \sum b_i y^i=0\bmod p}}
                                   x^{|\{i:b_i\ne0\}|}.
~~~

Consider the single parameter

~~~math
                      R_*=(T/\rho)^{1/3}/\ln T .
~~~

**Theorem 3.** Locally uniformly for $\lambda\ge0$,

~~~math
 \boxed{\displaystyle
   (\lambda-1)_+-o(1)
    \ \le\ \frac{\ln Z_n(\lambda\rho/2)}{n\rho}
    \ \le\ \sup_{1\le w\le n}\frac{\ln Z_w(\lambda\rho/2)}{w\rho}
    \ \le\ (\lambda-1+D(R_*))_++o(1).}                                \tag{6}
~~~

In particular $`D(R_*)=o(1)`$ gives the full limiting law at width $n$. If, for example, some width has $\ln Z_w(\rho/2)\ge\delta w\rho$ with fixed $\delta>0$, the increase from the single shift $`k_{R_*}`$ is at least $`(\delta-o(1))k_{R_*}\rho`$.

### The fourth moment at the selected unit

We first check that the [fourth moment bound (1)](../2026-12-18/the-fourth-moment-from-products-of-conjugates.md) applies here. That note assumes that no quotient of two distinct conjugates is torsion. The assumption is used only in bounding the number of ordered equal products $z_1z_2=z_3z_4$.

Group the roots by equality modulo torsion, and let $h$ be the common class size, which exists by Galois transitivity. By the [period argument following (5)](all-short-strides-at-one-near-minimum-in-the-original-prime.md#when-every-power-preserves-the-degree), every such torsion quotient has order dividing the number of roots of unity in the original field, which is $O(j^6)$. Indeed the selected unit is a power of the original unit times a root of unity in that field. The divisibility argument there applies even when the period exceeds the range on which degrees are known to be preserved. This gives $h\ll j^6$. Also $\ln d\asymp j$ by (1).

The distinct classes form a single orbit in the free abelian group generated by the conjugates modulo torsion. The [transitive orbit bound (3)](../2026-12-18/the-products-of-conjugates-and-a-square-root-rank-bound-for-every-mask.md#additive-energy-of-a-transitive-integral-orbit) bounds the number of equal products before quotienting by

~~~math
       C h^4(d/h)^3\exp(-c\sqrt{\ln(d/h)})
                    \ll d^3\exp(-c'\sqrt{\ln d}).
~~~

This is exactly the input needed there. For the orthogonal projection $\Pi$ onto the real span in $\ell^2(\mathbb N_0)$ of the real and imaginary parts of $(z^i)_{i\ge0}$ for $|z|<1$, let $v=\Pi e_0/(1-e^{-2H})$. Taking cutoff $`2R_*`$ in that bound and using (5) gives

~~~math
     H\sum_{i\ge1}v_i^4
        \ll (\ln T)^{-3}+\big(D(R_*)_++T^{-2/3}\big)^3 .              \tag{7}
~~~

### Keeping the mass below a second cutoff

To retain the linear dependence in (6), put $`B_0=R_*\sqrt{\ln T}`$. Then $HB_0^3/\ln(2B_0)\to0$. The fraction $\sigma$ of the contracting mass above $B_0H/d$ satisfies

~~~math
     (1-1/\sqrt{\ln T})\sigma
                \le \frac1H\sum_{|z|<1}(r_z-R_*H/d)_+
                = D(R_*)+O(T^{-2/3}).
~~~

In particular $`\sigma\le D(R_*)+o(1)`$. On any subsequence with $\sigma\to\sigma_0$, the [pressure bound for the retained mass](../2026-12-18/the-fourth-moment-from-products-of-conjugates.md#a-pressure-bound-for-the-mass-below-the-cutoff) gives

~~~math
               \limsup P_\beta(\lambda H)/H\le(\lambda-1+\sigma_0)_+ .
~~~

Here $P_\beta(u)$ is the limiting log integral per site of the exponential of $u$ times the sum of the character cosines on powers of $\beta$, using Haar probability on the character group of $\mathbb Z[\beta]$. The bound is locally uniform by the common Lipschitz constant one. The [finite-width comparison](../2026-12-18/the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md) gives $\ln Z_w(u/2)\le wP_\beta(u)$ for $0\le u\le1$, since the norm bound used for (2) identifies all these signed returns with those at $\beta$. Now $H\sim\rho$ and every subsequence has a further subsequence with converging $\sigma$. This proves the upper bound.

Finally take two independent binary sums of width $n$ with independent bits of bias $q$ satisfying $q(1-q)=\lambda\rho/(2+2\lambda\rho)$. Their collision probability is $Z_n(\lambda\rho/2)/(1+\lambda\rho)^n$ and is at least $e^{-S}$. The zero word gives $Z_n\ge1$. These prove the lower bound.

The estimate does not control $`D(R_*)`$ from above by a constant less than one. In particular (6) still allows the full contracting mass to lie on a single root.
