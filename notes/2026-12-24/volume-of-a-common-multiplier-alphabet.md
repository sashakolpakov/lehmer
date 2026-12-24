# Volume of a common multiplier alphabet

## The additional loss from independent choices

Use the [simultaneous multiplier count (17)](one-scalar-for-every-length-with-nearly-linear-padding.md#counting-the-common-multipliers-at-the-original-prime). Here $p$ is an odd prime, $`n=\lceil\log_2 p\rceil`$, $n/2\le m\le n$, $w=n-m$, $2\le r\le n/4$ and $L\ge1$ is an integer. For each of the $r$ progressions of output sites modulo $r$, a single center must work for **all** the letters in the multiplier set $\mathcal C$. At each input position independently one may use any signed integer combination of these letters of coefficient one-norm at most $L$. Let $`D^*`$ be the largest possible $`|\mathcal C|`$, excluding zero from $\mathcal C$.

Suppose $x$ is a reduction of a nontorsion algebraic unit $\alpha$ of degree $d$, with $H=\ln M(\alpha)$ and

~~~math
   \beta=\alpha^r,\qquad [\mathbb Q(\beta):\mathbb Q]=d,\qquad
   rH\le1,\qquad (4n)^d e^{nH}\lt p,\qquad m\ge d .
~~~

Write $O=\mathbb Z[\alpha]$, $O'=\mathbb Z[\beta]$, $I=[O:O']$ and $`\Delta=|\mathop{\mathrm{disc}} O|^{1/2}`$, so that $`\Delta I=|\mathop{\mathrm{disc}} O'|^{1/2}`$. Take all embeddings $\sigma$ and write $`a_\sigma=\sigma\alpha`$. Split them into the following groups, omitting empty groups.

* The neutral group consists of all $`|a_\sigma|=1`$ and has parameter $\tau=0$.
* Separate the contracting and expanding embeddings. On each side group them by
  $`\tau\le\gamma_\sigma<2\tau`$ with $`\gamma_\sigma=|\ln|a_\sigma||`$ and $\tau=2^j/d$, $j\in\mathbb Z$.

Write $`b_J=|J|`$ for the real dimension of each group $J$, counting both members of a complex pair. For a **fixed** source, stride and $L$, as $w\to\infty$ we have

~~~math
 \boxed{\displaystyle
    \ln(1+D^*)\le
         wH-d\ln(rL)-\ln(\Delta I^2)
                  -\frac12\sum_J b_J\ln b_J+O(d).}                   \tag{1}
~~~

The implied constant is absolute. In particular the neutral group of dimension $`d_0>0`$ costs at least $`(d_0/2)\ln d_0-O(d_0)`$ in log volume. The independent choices in the definition matter here. Testing a single letter at a time does not give the required support function inequality.

The sum in (1) admits the estimate

~~~math
    \sum_J b_J\ln b_J
       \ge d\ln d-d\ln\left(1+
                    \frac{\ln(d^{d/2}e^{(d-1)H}/\Delta)}d\right)-O(d)
       \ge d\ln d-O(d\ln\ln(3d)).                                   \tag{2}
~~~

In particular the error in replacing the sum by $d\ln d$ is $O(d)$ if $\Delta\ge d^{d/2}e^{-C d}$ for an absolute $C$, or if there are only boundedly many nonempty groups. We give a finite bound which also records spacings of the conjugates within each group.

## A finite determinant bound

Put $t=\lfloor n/r\rfloor$, $u=rt-m$ and set

~~~math
    z_\sigma=
       \begin{cases}
           a_\sigma^{-1},& |a_\sigma|>1,
           \\ a_\sigma,& |a_\sigma|\le1.
       \end{cases}
~~~

On the group $J$ with parameter $\tau$, write $\lambda=\tau+1/m$ and define

~~~math
       v_k=(z_\sigma^{rk})_{\sigma\in J},\qquad
       G_J=r\lambda\sum_{k=0}^{t-1} e^{r\tau k} v_k v_k^* .
~~~

Use the Euclidean metric on the real form of the embedding coordinates, with complex conjugate entries paired and norm squared $`\sum_\sigma |y_\sigma|^2`$. The displayed Hermitian matrices are the complexifications of real operators on these spaces. In particular their determinants are the real determinants.

For an absolute constant $`C_0`$ put

~~~math
           \eta=C_0 r L\sqrt d\,(\Delta I)^{2/d}e^{-uH/d}.
~~~

Uniformly under the hypotheses above,

~~~math
 \boxed{\begin{aligned}
       \ln(1+D^*)\le {}&
         uH-d\ln(rL)-\ln(\Delta I^2)-\frac12\sum_J b_J\ln b_J
         \\ &+\frac12\sum_J\ln\det(G_J+\eta^2\mathrm{Id})+O(d).
 \end{aligned}}                                                       \tag{3}
~~~

Each diagonal entry of $`G_J`$ is at most an absolute constant. Indeed $r\lambda\le 1+r/m\le 3/2$ and the geometric sum of $e^{-r\tau k}$ up to $t$ is $O(1/(r\lambda))$ by using the length bound for $\tau\le1/m$. Thus (3) gives (1) whenever $\eta\le1$, even with varying parameters.

For a fixed source with $w\to\infty$, $\eta\to0$. The neutral matrix tends to the identity by distinctness of the powers $`a_\sigma^r`$ and $rt/m\to1$ when $w=o(n)$. For arbitrary $m\ge n/2$ the neutral matrix is $(rt/m)\mathrm{Id}+o(1)$. On any other group write $`\xi_\sigma=e^{r\tau/2} z_\sigma^r`$. Its limiting determinant is

~~~math
      \prod_{\sigma\in J}\frac{r\tau}{1-|\xi_\sigma|^2}
      \prod_{\substack{\sigma,\nu\in J\\\sigma<\nu}}
           \left|\frac{\xi_\sigma-\xi_\nu}
                         {1-\xi_\sigma\bar\xi_\nu}\right|^2 .        \tag{4}
~~~

Indeed the limiting entries are $`r\tau/(1-\xi_\sigma\bar\xi_\nu)`$, so this is the Cauchy determinant formula, using any fixed ordering. The first product is between $`c^{b_J}`$ and $`C^{b_J}`$ since $r\tau\le1$ and $`\gamma_\sigma\in[\tau,2\tau)`$. The second can give a further loss in (1) for close pairs in the same group.

## Lifting the independent choices

Use the shortest progression, of residue $r-1$, and divide its entire containment by $x^{r-1}$. For each array of coefficients choose one binary output on $1,\beta,\ldots,\beta^{t-1}$ lifting its value. Denote the lift by $Y(e)$. For $c\in\mathcal C$ let $`q_{c,i}`$ be the difference from $Y(0)$ for the single entry $+1$ at $(c,i)$.

On every permitted edge adding this entry the output difference equals $`q_{c,i}`$, and $`q_{c,i+1}=\alpha q_{c,i}`$. Indeed these identities hold modulo the prime, and each discrepancy is a polynomial of degree at most $n$ and coefficient one-norm at most $4n$. A nonzero discrepancy has absolute norm less than $p$, a contradiction. The integer arrays are connected by these edges in either direction by moving first to zero. Thus with $`q_c=q_{c,0}`$ the lifted identity is

~~~math
              Y(e)=Y(0)+\sum_{i\lt m}\sum_{c\in\mathcal C}
                                    e_{c,i} q_c\alpha^i .
~~~

The $`q_c`$ are distinct, nonzero, and belong to the conductor $`\mathfrak f=\{q:qO\subseteq O'\}`$ since $m\ge d$. Let $`P_\alpha,P_\beta`$ be the minimal polynomials. The [trace-dual computation (3)](the-conductor-and-the-density-of-binary-table-lags.md#the-conductor-and-the-two-norm-bounds) gives

~~~math
     \mathfrak f=\frac{P_\beta'(\beta)}{P_\alpha'(\alpha)}O,\qquad
     [O:\mathfrak f]=I^2,\qquad
     \mathfrak f^{\vee,\mathrm{Tr}}=\frac1{P_\beta'(\beta)}O .
~~~

The Euclidean dual differs from this trace dual by coordinatewise conjugation.

Scale every expanding coordinate of the letters by $`a_\sigma^{-u}`$, leaving all others unchanged. Let $K$ be the convex hull of zero and the scaled letters with both signs. The scaled conductor lattice $\Gamma$ has covolume $e^{-uH}\Delta I^2$, since the embedding covolume of $O$ in our metric is $\Delta$. Each nonzero vector in the Euclidean dual of $\Gamma$ has product of coordinate moduli at least $e^{uH}/(\Delta I)^2$ by the trace formula and the integer norm. Hence its length is at least

~~~math
                       \sqrt d\,e^{uH/d}(\Delta I)^{-2/d}.
~~~

It follows that $\Gamma$ has a fundamental cell of radius at most $\rho=\eta/(rL)$. Here is a short justification of the transference estimate used in this step. If the shortest dual length is $a$, put $s=3\sqrt d/a$. The nonzero dual Gaussian sum with weights $`e^{-\pi s^2|v|^2}`$ is less than $1/2$ by dividing into shells $`ja\le |v|<(j+1)a`$ for $j\ge1$, each with at most $(2j+3)^d$ points by packing. Fourier expansion of the periodized Gaussian gives

~~~math
 \frac12\frac{s^d}{\det\Gamma}
  \le\sum_{v\in\Gamma} e^{-\pi |y-v|^2/s^2}
  \le\frac32\frac{s^d}{\det\Gamma}
~~~

at every $y$, and likewise with $\sqrt2 s$. Comparing the lower estimate at $s$ with the upper estimate at $\sqrt2s$ times $`e^{-\pi\mathop{\mathrm{dist}}(y,\Gamma)^2/(2s^2)}`$ gives covering radius $O(d/a)$. Take a nearest-point cell.

Let $`K_J`$ be the projection of $K$ to $J$ and let $`B_J`$ be its ambient unit ball. Adding cells at the distinct scaled letters and zero now gives

~~~math
       (1+|\mathcal C|) e^{-uH}\Delta I^2
                    \le\prod_J\mathop{\mathrm{vol}}_{b_J}(K_J+\rho B_J).
                                                                         \tag{5}
~~~

## Bounding one projected volume

Fix $J$, put $`b=b_J`$, and write $`h_C(y)=\sup_{c\in C}\langle y,c\rangle`$. On the contracting or neutral group let $`D_i`$ be diagonal multiplication by $`a_\sigma^i`$. On the expanding group multiply the output by $\beta^{-(t-1)}$ and reverse the input order. In the already scaled letter coordinates this gives $`D_i`$ with entries $`a_\sigma^{r-1-i}`$ since $m-1-r(t-1)+u=r-1$. In either case taking widths in the lifted identity gives

~~~math
             2L\sum_{i=0}^{m-1}h_{K_J}(D_i^*y)
                             \le\sum_{k=0}^{t-1}|\langle y,v_k\rangle| .
                                                                         \tag{6}
~~~

The maximum over the letters is taken separately at each $i$. At each position the convex hull of the allowed contributions is $`L D_i K_J`$, and the common center cancels in the width. Uniformly in our parameters,

~~~math
    \sum_{i\lt m}\|D_i\|_{\mathrm{op}}\ll1/\lambda,\qquad
    \sum_{i\lt m}|\det D_i|^{1/b}\gg1/\lambda .
~~~

Indeed the upper and lower bounds for individual terms are $`e\,e^{-\tau i}`$ and $e^{-2\tau i}$ respectively, using $rH\le1$ at the expanding end.

Put $`T=(G_J+\eta^2\mathrm{Id})^{-1/2}`$ and test (6) at $y=Tg$ for a standard real Gaussian $g$ in dimension $b$. The expectation on the right is at most

~~~math
        \sum_{k\lt t}\|Tv_k\|
            \le\left(\sum_{k\lt t}e^{-r\tau k}\right)^{1/2}
                 \left(\frac{\mathop{\mathrm{tr}}(T G_J T)}{r\lambda}
                        \right)^{1/2}
            \ll \frac{\sqrt b}{r\lambda}.
~~~

Replacing $`K_J`$ by $`C=K_J+\rho B_J`$ on the left increases its expectation by at most $`2L\rho\sqrt b\,\|T\|_{\mathrm{op}}\sum_{i<m}\|D_i\|_{\mathrm{op}}\ll\sqrt b/(r\lambda)`$, since $`\|T\|_{\mathrm{op}}\le1/\eta`$.

For any convex body $V$ in dimension $b$, the Gaussian mean support is at least $`c b\,\mathop{\mathrm{vol}}_b(V)^{1/b}`$. Indeed averaging rotations by Minkowski addition gives a ball of radius the spherical mean support, with volume at least the original volume by Brunn–Minkowski. Use $`\mathop{\mathrm{vol}}_b(B_J)^{1/b}\asymp1/\sqrt b`$ and $`\mathbb E\|g\|\asymp\sqrt b`$. Apply this to $`T D_i C`$ at each position. The determinant sum above gives

~~~math
        \frac{L b}{\lambda}
             (\det T)^{1/b}\mathop{\mathrm{vol}}_b(C)^{1/b}
                 \ll\frac{\sqrt b}{r\lambda}.
~~~

Thus

~~~math
      \mathop{\mathrm{vol}}_b(C)
       \le\left(\frac{C_1}{rL\sqrt b}\right)^b
                     \det(G_J+\eta^2\mathrm{Id})^{1/2}.
~~~

Substitution into (5) proves (3).

## A refinement near binary capacity

Under the hypotheses of the [directional estimate (3)](neutral-width-at-the-binary-capacity.md#a-bound-for-all-directions), assume also the hypotheses of (3) here and take a nonempty maximizing family. Use its lifted letters $`q_c`$ before the expanding rescaling. Put

~~~math
  \begin{aligned}
     U&=\left\{\sum_c e_c q_c:e_c\in\mathbb Z,\ \sum_c|e_c|\le L\right\},
     \qquad E_*=t\ln2-\frac{m}{w}\ln|U| ,
     \\ E_r&=t\ln2-\ln|A_{\lfloor m/r\rfloor}(\beta)|,\qquad
     E=\min\left\{\frac{E_*}{(1-1/w)^2},\frac{E_r}{(1-1/r)^2}\right\}.
  \end{aligned}
~~~

Here $`A_j(\beta)`$ is the set of binary sums of the first $j$ powers. One can replace each $`G_J`$ in (3) by $`\kappa_J G_J`$ where

~~~math
           \kappa_J=\min(1,2 E r\lambda).
~~~

Indeed that estimate gives an alternative upper bound on the left side of (6),

~~~math
       \sqrt{2 E}
                       \left(\sum_{k\lt t}|\langle y,v_k\rangle|^2\right)^{1/2}.
~~~

On the expanding group apply the functional after the same multiplication by $\beta^{-(t-1)}$. When $`\kappa_J<1`$ use this alternative with $`T=(\kappa_J G_J+\eta^2\mathrm{Id})^{-1/2}`$. The expected upper bound is at most

~~~math
        \frac{\sqrt{\mathop{\mathrm{tr}}(T\kappa_J G_J T)}}{r\lambda}
                                     \le \frac{\sqrt b}{r\lambda}.
~~~

The cell error is unchanged. In particular, the neutral determinant contribution in (3) is at most $`(d_0/2)\ln(C\kappa_J+\eta^2)`$ by the diagonal bound.

## The number of effective groups

Set $D=d^{d/2}e^{(d-1)H}/\Delta\ge1$. If $H$ is sufficiently small, the minimal polynomial of $\alpha$ is reciprocal by the [Blaschke argument](an-explicit-degree-cutoff-for-a-binary-table-at-a-fixed-unit.md#conjugate-estimates-and-reciprocal-pairs). Without this smallness we can apply the same estimate below to the union of the polynomial and its reciprocal when they are distinct. We detail both cases.

For a reciprocal polynomial, pair each root $a$ inside the disk with $1/\bar a$ outside. In the Vandermonde replace the outside row by the difference of the two rows whenever $`d\gamma_a<1`$. Since $`|a-1/\bar a|\le3\gamma_a`$ for $`\gamma_a\le1/2`$, this costs at most $`3d\gamma_a`$ times the original Hadamard row bound, by factoring each power difference. The pairs are disjoint. Therefore

~~~math
       \sum_{\gamma_\sigma>0}\ln^+\frac1{d\gamma_\sigma}
                          \le 2\ln D+O(d).
~~~

If the reciprocal polynomial is distinct, take the combined list of $2d$ roots, which are all distinct by irreducibility. Its Vandermonde modulus is at least $\Delta^2$ since the resultant has nonzero integer modulus. Its Hadamard bound before the row differences is $(2d)^d e^{(2d-1)2H}$. The same row differences with $2d$ in place of $d$ give the displayed estimate since the two lists have identical multisets of radial logarithms and $H\le1$.

Also $`\sum_{\gamma_\sigma>0}\ln^+(d\gamma_\sigma)\le 2dH`$ since $\alpha$ is a unit. Thus for the distribution with masses $`b_J/d`$, the mean absolute dyadic index is $O(1+(\ln D)/d)$, assigning index zero to the neutral group. This distribution has entropy at most $\ln(1+(\ln D)/d)+O(1)$. Indeed compare it by relative entropy with the distribution proportional to $`\exp(-|j|/(1+(\ln D)/d))`$ over the two signs and all dyadic indices, together with a unit weight for the neutral group. Multiplying the entropy inequality by $d$ proves (2).
