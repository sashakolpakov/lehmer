# A lower bound from the even-position subgroup

At almost all dyadic scales in the vanishing-rate regime, the loss from deleting odd sites at an actual minimum bounds the index of the even-position subgroup up to a summable error in the weighted test. There is a second cost. Every pair of nearly opposite conjugates contributes, including all pairs in a cluster. We give the finite volume inequality first, then transfer it to the minimizing multipliers in the [Abel series for deleting residue classes](an-abel-series-for-deleting-residue-classes-in-the-original-word.md).

## The two terms

Let $z$ be an algebraic unit of degree $d$, with conjugates $`z_1,\ldots,z_d`$ and monic minimal polynomial $P$. Let $k\ge2$ be an integer for which $z^k$ still has degree $d$, with minimal polynomial $`P_k`$. Put $m=\lceil n/k\rceil\ge d$ and write $`Z_P(n)`$ for the volume of the sum of the segments $[0,z^i]$, $`0\le i<n`$, in the real space of the order, normalized by its power basis. Use the power basis of $z^k$ for $`Z_{P_k}(m)`$.

Define

~~~math
 I_k=\ln[\mathbb Z[z]:\mathbb Z[z^k]],\qquad
 B_k(r)=\sum_{a\lt b}\ \sum_{\substack{\zeta^k=1\\\zeta\ne1}}
       \ln^+\frac{\max(r_a,r_b)}{|z_a-\zeta z_b|},
 \qquad \ln^+ t=\max(0,\ln t).
~~~

Here $`r_a\ge0`$, with zero numerator contributing zero. For $k=2$ the only denominator is $`|z_a+z_b|`$. For all these choices,

~~~math
 \boxed{\displaystyle
 \ln Z_P(n)-\ln Z_{P_k}(m)
  \ge I_k+B_k(r)-\tfrac12 d\ln(2e)-n^2\sum_{a=1}^d r_a^2 .}           \tag{1}
~~~

In particular one can use $`r_a=1/n`$ for all $a$ at cost $O(d)$. The entire log index is retained. It equals half the log ratio of the absolute discriminants of $`P_k`$ and $P$. There is no separation condition on the roots.

If $\ell=\lfloor n/k\rfloor\ge d$, all $k$ residue classes give the stronger estimate

~~~math
 \boxed{\displaystyle
 \ln Z_P(n)-\ln Z_{P_k}(\ell)
  \ge I_k+d\ln k+B_k(r)-\tfrac12 d\ln(2e)-n^2\sum_a r_a^2 .}        \tag{1a}
~~~

The width on the left changes by at most one. When $k\mid n$ this adds $d\ln k$ at the same width.

The [earlier ordinary binary estimate (1)](../2026-12-21/the-index-of-a-powered-order-in-ordinary-binary-sums.md) gives a truncated index and a dimension term without a volume approximation. The [full index estimate (4)](../2026-12-19/mixed-four-digit-counts-and-the-index-of-a-power-order.md#what-happens-at-the-first-crossing) at selected inputs uses Brunn–Minkowski. The additional term in (1) comes from varying the roots of the full word while keeping the same subset of minors.

## Perturbing the full word

For any complex list $`w=(w_1,\ldots,w_d)`$ let $`R(T)=\prod_a(T-w_a)`$. Form the $d\times n$ matrix $V(w)$ of the first $n$ power columns modulo $R$ in the remainder basis. Put

~~~math
  Z(w)=\sum_{|J|=d}|\det V(w)_J| .
~~~

These minors are polynomials in $w$ by monic division. In particular $Z(w)\ge1$ by the first $d$ columns. For the original list $`z_\bullet`$ this is $`Z_P(n)`$ by the zonotope volume formula. For a complex perturbation only the sum of absolute minors is used.

Choose positive numbers $`l_i`$ for $`0\le i<n`$ using the [Lewis metric](../2026-12-19/lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) for the original columns $`v_i`$. Thus

~~~math
 G=\sum_i v_iv_i^{\mathsf T}/l_i,\qquad
 l_i^2=v_i^{\mathsf T}G^{-1}v_i,\qquad \sum_i l_i=d.
~~~

For completeness, the positive square roots on the right define a contraction of factor $1/2$ in sup distance on logarithms, by matrix order, and the sum identity follows by taking a trace. We have $`\sqrt{\det G}\le Z_P(n)`$. Indeed, writing $`u_i=G^{-1/2}v_i`$, Cauchy–Binet gives $`1=\sum_J|\det u_J|^2/\prod_{i\in J} l_i`$, and Hadamard bounds $`|\det u_J|`$ by the denominator.

Freeze the weights $`a_i=l_i+d/n`$ and put

~~~math
 W(w)^2=\sum_{|J|=d}\frac{|\det V(w)_J|^2}{\prod_{i\in J}a_i}.
~~~

Then $`W(z_\bullet)\le\sqrt{\det G}`$ and Cauchy–Schwarz gives $Z(w)\le(2e)^{d/2}W(w)$ since $`\sum_{|J|=d}\prod_{i\in J}a_i\le (2d)^d/d!`$.

The complementary minors of the coefficient matrix of the $n-d$ fitting shifts of $R$ agree in absolute value with the corresponding minors of $V(w)$. Indeed these shift columns form a basis of the kernel. Appending them to the first $d$ coordinate vectors gives determinant one by monicity, and the first $d$ rows of the inverse are $V(w)$. Thus $W(w)$ is the Hermitian volume of the fitting shifts in the coefficient norm $`(\sum_i a_i|c_i|^2)^{1/2}`$, divided by $`\sqrt{\prod_i a_i}`$.

Replace just one original root $b$ by $b+\eta$, where $\eta$ is uniform on a circle of radius $r$ centered at zero. Other roots may already have been changed. On the fitting subspace the map carrying old shifts to new ones is $`1-\eta D_b`$, with $`D_b f=f/(T-b)`$. This division has an extension to the whole coefficient space with all matrix entries of modulus at most one. For $`|b|\le1`$ use backward division from the highest coefficient. For $`|b|>1`$ expand $1/(T-b)$ at zero and truncate to the first $n-1$ coefficients. Thus in the fixed weighted norm

~~~math
          \|D_b\|_{\rm HS}^2
             \le\sum_{i,j}a_i/a_j\le2n^2 .
~~~

If $`e_l`$ form an orthonormal basis of the old fitting subspace, the change in log volume is at most

~~~math
   \tfrac12\sum_l(\|(1-\eta D_b)e_l\|^2-1)
~~~

by Hadamard and $\ln t\le t-1$. Its expectation is at most $n^2r^2$. Moving all roots independently, each once, proves

~~~math
        \mathbb E\ln Z(w)\le
          \ln Z_P(n)+\tfrac12d\ln(2e)+n^2\sum_a r_a^2 .              \tag{2}
~~~

One can reduce the cost of perturbing roots away from the circle. In (1) and (2) we may replace $`n^2\sum_a r_a^2`$ by

~~~math
 n\sum_a r_a^2\min\{n,(1-e^{-2|\ln|z_a||})^{-1}\},
~~~

taking the inverse to be infinite on the unit circle. In fact the squared Euclidean norm of every row of $`D_b`$ is bounded by the corresponding minimum by the same divisions and a geometric sum. Use $`\max_j a_j^{-1}\le n/d`$ and $`\sum_i a_i=2d`$ in the Hilbert–Schmidt bound.

## Restricting to one residue

Keep just the minors on columns with indices divisible by $k$. Their sum of absolute values is

~~~math
 Z(w_1^k,\ldots,w_d^k;m)
       \prod_{a\lt b}\ \prod_{\substack{\zeta^k=1\\\zeta\ne1}}
                         |w_a-\zeta w_b| ,                            \tag{3}
~~~

where the first factor uses the same remainder construction at width $m$. This follows by passing to evaluation coordinates in the two Vandermonde matrices and taking the determinant ratio. The identity extends by continuity to all lists. At the original list the product is $`e^{I_k}`$ by the integral change of power basis.

The expected log of the first factor is at least $`\ln Z_{P_k}(m)`$ by the submean inequality in each variable. Indeed log of the sum of the absolute values of holomorphic functions is subharmonic where the functions have no common zero, by taking a norming linear combination at the center. The first minor is one. For a linear factor the expected log is at least

~~~math
             \ln\max(|z_a-\zeta z_b|,r_a,r_b).
~~~

One can average first in either variable by the circle formula for the logarithm, then apply the submean inequality in the other. The logarithmic singularities are integrable, and at the original list all these factors are nonzero. Comparing (3) with the sum of all minors and using (2) gives (1).

## Keeping all residue classes

Suppose $\ell\ge d$. For $`0\le h<k`$ let $`J_h`$ be the indices congruent to $h$ modulo $k$, and write $`m_h=|J_h|\in\{\ell,m\}`$. Let $`Z_h,W_h`$ be the two minor sums $Z(w),W(w)$ restricted to columns in $`J_h`$, with the same square root in the definition of $`W_h`$. Put $`A_h=\sum_{i\in J_h}a_i`$. We claim

~~~math
       W(w)^{2/d}\ge \sum_h W_h^{2/d}
        \ge \frac d e\sum_h\frac{Z_h^{2/d}}{A_h}
        \ge \frac{k^2}{2e}\left(\prod_h Z_h\right)^{2/(kd)} .        \tag{3a}
~~~

Indeed, writing $`v_i(w)`$ for the perturbed columns, put

~~~math
        M_h=\sum_{i\in J_h}v_i(w)v_i(w)^*/a_i .
~~~

By Cauchy–Binet, $`W_h^2=\det M_h`$ and $`W(w)^2=\det(\sum_h M_h)`$. For a positive definite Hermitian matrix $B$,

~~~math
       (\det B)^{1/d}=\inf_{C>0,\ \det C=1}\frac1d\mathop{\mathrm{tr}}(CB).
~~~

Apply the arithmetic-geometric mean inequality to the eigenvalues of $B^{1/2}CB^{1/2}$, with equality for $C=(\det B)^{1/d}B^{-1}$. The infimum formula gives the first inequality of (3a), extended to singular matrices by continuity. The second follows from Cauchy–Schwarz as $`Z_h^2\le W_h^2 A_h^d/d!`$. For the last use $`\sum_h A_h=2d`$, Cauchy–Schwarz and the arithmetic-geometric mean inequality.

Each $`Z_h`$ equals (3) with width $`m_h`$, multiplied by $`\prod_a|w_a|^h`$ from the shift of the evaluation columns. The extra factor has nonnegative expected log since $`\sum_a\ln|z_a|=0`$ and the circle average of $`\ln|w_a|`$ is at least $`\ln|z_a|`$. Therefore

~~~math
    \mathbb E\ln Z_h\ge\ln Z_{P_k}(m_h)+I_k+B_k(r).
~~~

Before the comparison of $Z$ with $W$, the perturbation proof of (2) gives $`\mathbb E\ln W(w)\le\ln Z_P(n)+n^2\sum_a r_a^2`$. Combine this with (3a) to obtain (1a), even with $`\ln Z_{P_k}(\ell)`$ replaced by $`k^{-1}\sum_h\ln Z_{P_k}(m_h)`$. The reduced perturbation cost following (2) applies here as well.

## At the original minimizing multipliers

Use $n=2^j$, $`S_j`$, $`s_j=S_j/n`$ and $`L_j(k)`$ as in the [original word](an-abel-series-for-deleting-residue-classes-in-the-original-word.md). Suppose uniform exponential growth fails. Write $`H_j`$ for the least positive log measure of a unit of degree at most $2^j$, $`b_j=\lceil7\log_2 j\rceil`$. Fix a sufficiently small absolute $\epsilon>0$. Use the indices

~~~math
                 s_j\le(1+\epsilon)H_{j+b_j}.                        \tag{4}
~~~

Only $O(\ln^2(2+T))$ indices through $T$ are omitted. Indeed by [comparison (5)](an-abel-series-for-deleting-residue-classes-in-the-original-word.md#pointwise-bound-in-the-original-prime) and $`H_i\gg i^{-3}`$, each late omission requires a decrease of at least a fixed positive constant in $`\ln H_i`$ between $`j-b_j`$ and $`j+b_j`$. Each individual decrease is counted $O(\ln(2+T))$ times, and the total decrease is $O(\ln(2+T))$.

At every sufficiently large index in (4) and every minimizing pair take the [full-width lift](../2026-12-19/lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement) $z$ with parameter $`\lfloor(\ln2)/(2s_j)\rfloor`$. Use its degree $d$, minimal polynomial $P$, log measure $H$ and $`X=S_j-nH`$. Fix $K\ge2$ as in the stride range of the original word. For every allowed stride in the [uniform estimate (3)](an-abel-series-for-deleting-residue-classes-in-the-original-word.md#uniformity-in-the-stride-and-the-width), including $k=2$, one has

~~~math
 \boxed{\displaystyle
 S_j L_j(k)\ge I_k+d\ln k+
  \sup_{r_a\ge0}\left(B_k(r)-n^2\sum_a r_a^2\right)
             -O\left(X\frac{s_j^{1/3}}{\ln(1/s_j)}\right).}          \tag{5}
~~~

The same bound holds with the reduced perturbation cost following (2). The supremum is nonnegative. We may also use $`B_k(1/n,\ldots,1/n)`$ instead, absorbing $d$ in the error.

Here is the verification of the volume estimate needed at these widths. By the [pointwise lift and degree argument](an-abel-series-for-deleting-residue-classes-in-the-original-word.md#pointwise-bound-in-the-original-prime), (4) implies that $P$ accounts for the entire log measure of the minimizing gcd, $`0<H_j\le H\le s_j`$ and every indicated power preserves degree. Also

~~~math
 X>0,\quad d\ll Xs_j^{1/3}/\ln(1/s_j),\qquad
 S_n(P)=S_j+o(X s_j)
~~~

by the full-width lift, writing $`S_v(P)`$ for the native log count at width $v$. Indeed the error is $O(f U e^{-2U})$ where the gcd degree $`f\ll X/\ln(1/s_j)`$ and $`U\gg \ln(1/s_j)/s_j`$. Since $`k\ll1/s_j`$ eventually and $`X\le ns_j`$, we have $kd=o(n)$ uniformly. Hence $\ell=\lfloor n/k\rfloor\ge d$.

Use [the first determinant width (14)](../2026-12-21/the-binary-support-at-the-width-of-the-determinant-excess.md#the-first-width-defined-by-the-determinant). Its degree cutoff $`D_0\ll d(1+\ln d)`$ is at most $`2^{j+b_j}`$ for large $j$, so the required $`H\le2h_{D_0}`$ follows from (4). With the absolute constant $\theta>0$ there, the first width $M$ with shift excess $`E_P(M)\le\theta M H`$ satisfies

~~~math
  S_M(P)=(1+\theta+O(H^{1/3}))M H,\qquad
  |S_v(P)-\ln Z_P(v)|\ll M H^{4/3}/\ln(1/H)\quad(v\ge M).
~~~

For all $l\le n$ the [preservation inequality (2)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support) gives

~~~math
       S_l(P)\le lH+S_n(P)-nH+d\ln64\le lH+2X
~~~

eventually. If $M>n$, split at multiples of $n$, including a possible final shorter word. Then $`S_M(P)\le MH+4MX/n\le (1+4\epsilon)MH`$ by (4), impossible for $`\epsilon<\theta/10`$ and large $j$. Now $M\le n$ gives $MH\ll X$ by the same preservation estimate. Consequently

~~~math
           |S_j-\ln Z_P(n)|\ll Xs_j^{1/3}/\ln(1/s_j).
~~~

The modular stride count is at most the native one. At width $\ell$ the latter is at most $`2^d Z_{P_k}(\ell)`$ before logarithms, by adding disjoint unit cells on the first $d$ basis columns, all contained in the doubled zonotope. The extra site when $m=\ell+1$ costs at most $\ln2$ in log count. Subtract and use (1a) to obtain (5), absorbing $O(d)$ in the error.

## A restriction on close pairs

Let $`A_j`$ be the maximum of $`I_k+d\ln k+\sup_r(B_k(r)-n^2\sum r_a^2)`$ over the preceding minimizing pairs, lifts and strides at indices in (4), and set it to zero elsewhere and at initial indices. Then

~~~math
        \sum_{j\le T}\frac{A_j}{j S_j s_j^{1/3}}
                            \ll 1+\ln\ln(3+T).                       \tag{6}
~~~

Indeed the contribution of the error in (5) to this sum is finite. Since $`X/S_j\le(s_j-H_j)/s_j`$, (5) of the original word bounds it by a constant times

~~~math
    \sum_{j\text{ large}}
       \frac{\ln H_{j-b_j}-\ln H_j+j^{-3}}{j\ln(1/s_j)} .
~~~

This converges, since on $`2^a\le j<2^{a+1}`$ even dropping $`\ln(1/s_j)`$ in the denominator the sum is $O((1+a)^2 2^{-a})$ by the same telescoping as for (4). The other term is the [weighted estimate (6)](an-abel-series-for-deleting-residue-classes-in-the-original-word.md#a-lower-target-after-weighting-by-the-observed-rate).

For example, at such an index in (4), if $N$ unordered conjugate pairs satisfy $`|z_a+z_b|\le u/n`$ for some $u>0$, common radii $`r_a=\sqrt{N/(2d)}/n`$ give, when $N>0$,

~~~math
         A_j\ge I_2+d\ln2+N\left(\ln^+\frac{\sqrt{N/(2d)}}u-\tfrac12\right).
~~~

Thus large clusters are charged beyond the scale $1/n$ as well. A lower bound $`A_j\gg S_j s_j^{1/3}`$ on indices of positive upper logarithmic density would contradict (6). The estimates do not force that much index or clustering.
