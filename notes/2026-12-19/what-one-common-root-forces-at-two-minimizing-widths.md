# What one common root forces at two minimizing widths

At two consecutive minimizing widths, one common nontorsion root forces the joint count on the shorter word to be almost as small as the individual minimum. The error is small compared with the two-block loss even when that loss is a vanishing fraction of the minimum. The proof also bounds the resultant of the unmatched factors.

## Statement

For a nontorsion algebraic unit $\gamma$ let $L_v(\gamma)$ be the natural log of the number of binary readings of length $v$ at $\gamma$, and let $L_v[R]$ be the analogous log number of remainders modulo a monic integral polynomial $R$. Use the [ordinary minimizing experiment](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) at $m=2^{j-1}$ and $n=2m$, with any minimizing lifts $\alpha,\beta$ respectively. Write

~~~math
   S_{j-1}=L_m(\alpha),\quad S_j=L_n(\beta),\quad s_j=S_j/n,\quad
   b_j=1-\frac{L_{2n}(\beta)}{2S_j},\qquad Z=b_j S_j.
~~~

Use the same $m$ input bits in the two readings and let $J_j$ be the log number of distinct pairs. This is exactly the finite joint count at the selected primes.

For each reading use the polynomial constructed below, $A$ at $(\alpha,m)$ and $B$ at $(\beta,n)$. Set $C=\gcd(A,B)$ and $`R=\mathop{\mathrm{lcm}}(A,B)`$, monic. Put $h_T=\ln M(T)$.

**Theorem.** As $s_j\to0$, whenever $C$ has a nontorsion root,

~~~math
   \boxed{\begin{aligned}
       S_{j-1}\le J_j&\le L_m[R]\le S_{j-1}+o(Z),
       \\ S_j&\le L_n[C]\le S_j+o(Z),
       \\ (n-m)h_{B/C}+\ln|\mathop{\mathrm{Res}}(A/C,B/C)|&=o(Z).
   \end{aligned}}                                                       \tag{1}
~~~

In particular the newer multiplier exceeds the previous minimum at the shorter width by at most $o(Z)$. The same holds for every nontorsion root of the union. A nontorsion root of the intersection works at **both** widths to this accuracy. There is no smallness assumption on $b_j$. The polynomials below use a threshold determined by a codimension, which may differ from the threshold in the [supporting line theorem](crossing-at-an-ordinary-minimum.md).

## The radial term in the support count

For a monic integral polynomial $T$ of degree $d>0$ with unit constant term write $E_T(w)$ for the log volume of the first $w$ coefficient shifts minus $wh_T$. Put

~~~math
   U_T(w)=\frac12\sum_{T(z)=0}\ln^+
              \left(\frac{\min(w,1/|\ln|z||)}d\right),\qquad
   \Phi_w(T)=wh_T+E_T(w)+U_T(w).
~~~

Use multiplicity, set $1/0=\infty$ and give the constant polynomial one zero cost. The [projected cube estimates (5) and (23)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) give for $d<w$ and $h_T\le1$,

~~~math
        L_w[T]\le\Phi_w(T)+O\big(d(1+\ln(1+E_T(w)/d))\big).           \tag{2}
~~~

Indeed the projected relation lattice modulo $T$ is zero after removing all fitting multiples. The log determinant of those multiples is $(w-d)h_T+E_T(w-d)$ and $E_T$ increases. The upper cube estimate only uses the real recurrence space of $T$.

At a single unit $\gamma$ and width $v$ write $S=L_v(\gamma)$ and $s=S/v$. Assume $s\to0$. In the relation lattice $\Lambda_v$ take the greatest-rank minimizer $M_v(u)$ of log covolume plus $u$ times codimension at $u=\ln\sqrt2$. Write $D$ for its codimension and $F_v$ for its full monic gcd. At the new threshold

~~~math
                       t=\tfrac12\ln(v/D)
~~~

take the first $w\ge v$ with equal codimensions at $w,w+1$. Then $v\le w\le v+D$ and $M_w(t)$ consists of all fitting integer multiples of a monic polynomial $G$ with unit constant term vanishing at $\gamma$, as in [the nearby width construction (3)](crossing-at-an-ordinary-minimum.md#choosing-a-nearby-width). The proof there works for every $t\ge u$. This $G$ is the polynomial used in (1).

Write $F=F_w$ for the full gcd at $u$ in width $w$, and put $f=\deg F$, $g=\deg G$. Then $G\mid F\mid F_v$ and $g\le f\le D$ by padding and shifting the minimizing rows. Put $Y=S-vh_G$. We prove

~~~math
  \boxed{\begin{aligned}
       S&=\Phi_v(G)+o(Y),
       \\ D&\ll Y/\ln(1/s),\qquad
         0\lt Y\le(1+o(1))(2S-L_{2v}(\gamma)).
  \end{aligned}}                                                       \tag{3}
~~~

By the [codimension and excess estimates (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept),

~~~math
       D\ln(1/s)\ll S-vh_{F_v}\le Y,\qquad
       L_w(\gamma)=S+O(D),\qquad
       0\lt L_w(\gamma)-wh_F\le Y+O(D).
~~~

Use the same projections as in [the proof of saturation (4)–(5)](crossing-at-an-ordinary-minimum.md#saturation-of-the-extra-directions). In particular let $\Pi$ project off the fitting multiples of $F$ at width $w$, set $J=\Pi\Lambda_w$ and let $K$ be the projection of the fitting multiples of $G$. Write $D_w^T=(w-\deg T)h_T+E_T(w-\deg T)$. Then $\ln\det K=D_w^G-D_w^F$. Here the Gaussian width $e^t(\ln(1/s))^{1/4}$ gives

~~~math
       \ln\max_y \#\big((y+J)\cap\Pi[-1/2,1/2]^w\big)
                  \le (f-g)t-\ln\det K+o(Y).
~~~

Indeed the log price for the ball is $O(w e^{-2t}/\sqrt{\ln(1/s)})=O(D)$, and the Gaussian estimates for the stable lattices and the extra scale factors cost $O(f(1+\ln\ln(1/s)))=o(Y)$. The same projected volume formula now gives

~~~math
                     S\ge D_w^G+U_F(w)-(f-g)t-o(Y).                    \tag{4}
~~~

The distinction from the estimate with error $o(S)$ lies in how much volume is lost on removing $F/G$. For the roots of $G$ replacing the denominator $g$ by $f$ costs at most $(g/2)\ln(f/g)=O(f)$. Each remaining root contributes at least

~~~math
                   t-\tfrac12\ln(1+w|\ln|z||)
~~~

because $w/f\ge v/D$. The sum of $|\ln|z||$ over those roots equals $2h_{F/G}$ and $w h_{F/G}\le wY/v$ since $F\mid F_v$. By concavity the total deducted term for $a=f-g>0$ is at most

~~~math
                  \tfrac a2\ln(1+2w h_{F/G}/a)=o(Y).
~~~

Thus $U_F(w)\ge U_G(w)+(f-g)t-o(Y)$ also when $a=0$. Equation (4) gives $E_G(w-g)\le Y+o(Y)$.

For any two widths comparable to $v$, the variation of $E_G$ is $o(Y)$ by the [additive width estimate (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error). Indeed $g=o(Y)$ and $v/g\to\infty$. The variation of $U_G$ is $O(g)$ directly. Since $|w-g-v|h_G=O(D)$, (4) proves the lower bound in (3). The upper bound follows from (2) and $L_v(\gamma)\le L_v[G]$. Applying (2) at $2v$ gives $L_{2v}(\gamma)\le S+vh_G+o(Y)$, proving the remaining assertion of (3).

## Comparing the two widths

Apply (3) to the two minimizing choices. Both their values of $Y$ are $O(Z)$ since $b_{j-1}\le\ln(s_{j-1}/s_j)\le(2+o(1))b_j$ by [the overlapping words estimate (11)](the-joint-count-at-two-consecutive-minima.md#how-much-of-a-divergent-abel-sum-must-come-from-the-large-joint-counts). Thus $d_A+d_B=o(Z)$ for their degrees, and $E_A(n)+E_B(n)=O(Z)$.

The [shift volume inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) gives

~~~math
       D_n^C+D_n^R+\ln|\mathop{\mathrm{Res}}(A/C,B/C)|
                                      \le D_n^A+D_n^B .
~~~

The resultant is a nonzero integer. Since $h_A+h_B=h_C+h_R$ and all degrees are $o(Z)$, we get $E_C(n-d_C)+E_R(n-d_R)=O(Z)$. As above we may evaluate all four excesses at any width between $m$ and $n$ at cost $o(Z)$. Moreover

~~~math
                 U_C(n)+U_R(n)=U_A(n)+U_B(n)+o(Z).
~~~

Indeed use the common denominator $d_A+d_B$ in all four sums. They then agree exactly by root multiplicity, and changing any denominator costs $O(d_A+d_B)$. The width change to $m$ again costs $o(Z)$.

Consequently

~~~math
 \begin{aligned}
   \Phi_m(R)+\Phi_n(C)
    &+(n-m)h_{B/C}+\ln|\mathop{\mathrm{Res}}(A/C,B/C)|
    \\ &\le \Phi_m(A)+\Phi_n(B)+o(Z)
     =S_{j-1}+S_j+o(Z).
 \end{aligned}
~~~

Both $R,C$ have a nontorsion root by hypothesis. Hence $L_m[R]\ge S_{j-1}$ and $L_n[C]\ge S_j$ by minimality. By (2) the log counts are at most their respective costs plus $o(Z)$. Since the two extra terms are nonnegative, each must be $o(Z)$ and the two counts attain their respective minima up to the same error. A remainder modulo $R$ determines both original readings, completing (1).

In particular a positive proportion of the loss in either the extra earlier log count or the unmatched log resultant rules out a common nontorsion root. The estimate leaves open the size of the losses when the minimizing polynomials are disjoint.

## Moving the earlier width back

In fact (1) holds with $i$ in place of $j-1$ at every earlier width $m=2^i$ satisfying

~~~math
                    1\le j-i=o(\ln(1/s_j)).
~~~

Here $J_j$ uses these two chosen widths on the shorter word. The error is still on the scale $Z=b_j S_j$. To check this put $a=n/m$ and denote the two quantities in (3) by $Y_i,Y_j$. Since $s_i\le a s_j$, the earlier rate tends to zero and $\ln(1/s_i)\sim\ln(1/s_j)$.

Using $A$ as a trial at $n$ and $B$ as a trial at $m$ yields

~~~math
 \begin{aligned}
    S_j&\le a S_i-\big(a-1-o(1)\big)Y_i,
    \\ S_i&\le S_j/a+(1-1/a)Y_j+o(Y_j).
 \end{aligned}
~~~

Indeed $d_A\ll Y_i/\ln(1/s_i)$, $d_B\ll Y_j/\ln(1/s_j)$ by (3). For both polynomials $\ln(m/d_T)\ge(1-o(1))\ln(1/s_j)$ where $T=A,B$, since their degrees are $O(S_j)$ and $\ln a=o(\ln(1/s_j))$. The change of $E_A$ is $O(d_A+(E_A(m)+d_A)(1+\ln a)/\ln(m/d_A))=o(Y_i)$. The change of $U_A$ is $O(d_A\ln a)=o(Y_i)$. For $B$ use monotonicity in the shorter direction. The resulting estimates follow from (2)–(3) and minimality.

Eliminating $S_i$ gives $Y_i\le(1+o(1))Y_j$ because $a\ge2$. Hence both excesses are $O(Z)$. For $R,C$ the degree bounds and the estimate for $E_T(n-d_T)$ in the preceding proof now give the same $o(Z)$ variation by the same width comparison. This proves the extension.
