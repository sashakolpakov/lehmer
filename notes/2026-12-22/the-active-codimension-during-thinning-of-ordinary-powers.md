# The active codimension during thinning of ordinary powers

Let $F=[0,n)\cap\mathbb Z$, $n\ge2$. Take $`y_i=T^iy_0`$ under an automorphism $T$ of a finite abelian group. In particular we allow the first $n$ ordinary powers of any nonzero multiplier modulo a prime. Write $S$ for the log size of the full binary support and $A(I)$ for the negative log largest atom on the sites $I$ with independent fair bits. For the lattice $`\Lambda_I`$ of integer relations on $I$ set

~~~math
     B_t(I)=\min_{M\subseteq\Lambda_I}
       \big(\ln\det M+t(|I|-\mathop{\mathrm{rank}}M)\big),\qquad
     u=\ln\sqrt2,\quad B=B_u(F),\quad b=B/n.
~~~

Covolumes are in the real spans, with $\det0=1$. We have $S\le2B\le96S$ by the [binary lattice comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md).

## Sampling down to the scale of the rate

Suppose $`0<b\to0`$ and retain each site independently with probability $q$, obtaining $I$. For every fixed $`0\le\alpha<1`$,

~~~math
  \boxed{\quad q\ge b^\alpha\quad\Longrightarrow\quad
     \min\{\mathbb E B_u(I),\mathbb E A(I)\}
                       \ge(1-\alpha-o(1))B.\quad}                    \tag{1}
~~~

More precisely let $L=\ln(1/b)$. Uniformly for $q L/b\to\infty$ the lower bound is

~~~math
                   (1-o(1))\frac{\ln(qL/b)}{L}B .              \tag{2}
~~~

At $q\asymp b$ this gives $(1-o(1))B\ln L/L$, sharp for general orbits. For $q\le c b/L$ with any fixed $c>0$ both means are $`\gg_c n q`$. For the prime problem with order at least $n$ it remains open here whether a constant fraction of $B$ is always retained at $q\asymp b$.

The [previous estimate](retaining-the-rank-cost-after-thinning-to-a-power-of-the-rate.md) applied for $`\alpha<1/(2\ln2)`$. The improvement comes from tracking the change in the codimension **on the active coordinates only** at each deletion. A small reduction in the speed of the moving threshold retains the extra $\ln L$ term at the scale $q\asymp b$.

## A deletion inequality with the active codimension

For this part take an arbitrary finite list, and a subset $J$ of sites. At threshold $t>0$ let $M$ be the largest-rank minimizer on $J$. Let $E$ be the set of active sites, those used by some vector in $M$, and write

~~~math
      k=|J|-\mathop{\mathrm{rank}}M,\qquad
      k^+=|E|-\mathop{\mathrm{rank}}M,\qquad k^-=|J|-|E|.
~~~

These depend on $t,J$. Use the [minimizer comparisons and active coordinate estimate (4)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs). In particular the minimizer after a deletion, padded by zero, lies in $M$. Every orthogonal quotient of $M$ of rank $j$ has determinant at most $e^{jt}$. If $P$ is projection off the real span of $M$ in $\mathbb R^J$ and $`p_i=P_{ii}`$, then for $`0<t<\ln2`$

~~~math
       p_i\le1-e^{-2t}\le2t\quad(i\in E),\qquad
       \sum_{i\in E}p_i=k^+\le
                   \frac{2\ln\det M}{\ln(1/(1-e^{-2t}))}.              \tag{3}
~~~

For any set function $g$, denote by $`\Delta_i g`$ its value after deleting $i$ minus its current value. Let $`d_i=-\Delta_i B_t\in[0,t]`$. If $i$ is inactive, $`d_i=t`$, $`\Delta_i k=-1`$ and $`\Delta_i k^+=0`$.

If $i$ is active let $N$ be the new minimizer, $j$ the rank drop, and $R$ the set of previously active sites that are no longer active, **including $i$**. Write $`r=|R|`$. Then

~~~math
        j\ge1,\qquad \Delta_i k=j-1,\qquad \Delta_i k^+=j-r.
~~~

For sufficiently small $t$, uniformly in the list and in the active site,

~~~math
 \boxed{\quad
       d_i\le t(j-r)+(1/2+Ct)p_i+C t^{3/2}(j-1).
       \quad}                                                        \tag{4}
~~~

To prove this, write $L=M/N$ for the orthogonal quotient. Since $N$ is primitive in the smaller relation lattice, it is primitive in $M$ as well. Thus
$`\ln\det L=d_i+(j-1)t\le jt`$.
The projections of $`e_a`$, $a\in R$, onto the span of $M$ vanish on $N$ and pair integrally with $M$. They therefore belong to $`L^*`$, with Gram matrix $`I_r-P_{RR}`$. Its trace is at least $(1-2t)r$ and its eigenvalues are at most one, so

~~~math
                             j\ge(1-2t)r.                            \tag{5}
~~~

If $`r<j`$, use $`d_i\le t`$. If $r>j$, (5) implies $r-j\le4tj$ and $j\ge1/(4t)$ for small $t$, so $`d_i+t(r-j)\ll t^2(j-1)`$. If $r=j>1/\sqrt t$, again $`d_i\le t\ll t^{3/2}(j-1)`$.

It remains that $r=j\le1/\sqrt t$. Now $`\mathop{\mathrm{tr}}P_{RR}\le2jt\le2\sqrt t`$, so the $j$ covectors are independent. Their covolume is at most one, and their index in $`L^*`$ is at most $`\det L\le e^{jt}<2`$. They are therefore a basis. For $j=1$ this gives $`d_i=-\tfrac12\ln(1-p_i)\le(1/2+Ct)p_i`$. Otherwise,

~~~math
 \begin{aligned}
    d_i+(j-1)t
       &=-\tfrac12\ln\det(I_j-P_{RR})
       \\ &\le \tfrac12\sum_{a\in R}p_a+O(j^2t^2)
        \le \tfrac12 p_i+(j-1)t+O(t^{3/2}(j-1)).
 \end{aligned}
~~~

Here the quadratic error is bounded by a constant times the square of the trace. This proves (4).

## Integrating along changing thresholds

Denote by $`I_z`$ the mask retaining sites independently at probability $e^{-z}$. Put $v=\ln t$, and use

~~~math
   G(z,v)=\mathbb E B_t(I_z),\qquad
   K=\mathbb E k,\qquad K^\pm=\mathbb E k^\pm
~~~

at this mask and threshold. Derivatives in $z$ are the expected sums of the deletion changes over the mask. In $v$, $`G_v=t K`$ outside finitely many thresholds on each compact interval, since the cost is a minimum of finitely many affine functions of $t$. Also $0\le t K\le G$. By (4) with the inactive sites counted separately,

~~~math
    -G_z\le t K^-+ t\partial_z K^+
                   +(1/2+Ct)K^+ + C t^{3/2}(\partial_z K+K^-).
~~~

Indeed $`\partial_z K+K^-`$ is the expected sum of $j-1$ over active sites. Define

~~~math
          R=t K^++C t^{3/2}K,\qquad w=-v=\ln(1/t),
          \qquad a(w)=1-1/w ,
~~~

using the same constant as in the last term. By (3), for all sufficiently large $w$,

~~~math
 \begin{aligned}
      0\le R&\ll \sqrt t\, G,
      \\ \partial_z(G+R)+a(w)\partial_v G
          &\ge -\left(\frac1w+\frac{C'}{w^2}\right)G.
 \end{aligned} \tag{6}
~~~

Indeed the term $(1/2+Ct)K^+$ costs at most $(1/w+O(1/w^2))(G-t K)$ by (3) and $\ln(1/(1-e^{-2t}))=w-\ln2+O(t)$. The difference between $t K^-$ and $a(w)t K$ costs at most $t K/w$, while $`t^{3/2}K^-\le\sqrt t\,G`$. The coefficient one of $1/w$ uses the coefficient $1/2$ in (4). The saving of $t K/w$ in the first estimate allows a speed below one.

Choose a fixed nonnegative continuously differentiable probability density $\psi$ supported in $[0,1]$. Take $Z\ge0$ and a solution on $[0,Z]$ of

~~~math
             W(0)=w_0,\qquad W'(z)=-a(W(z)),\qquad W(Z)=w_1,
~~~

with $`w_1`$ sufficiently large. Set

~~~math
       F_*(z)=\int\psi(v+W(z))(G+R)(z,v)\,dv.
~~~

Differentiate, integrating by parts on $G$ only. This gives the integral of $`\partial_z(G+R)+a(W)\partial_v G`$ against the moving density, minus $`a(W)\int\psi'(v+W)R(z,v)\,dv`$. No derivative of $R$ with respect to the threshold is required. On the integration interval $G(z,v)$ is between $G(z,-W)$ and $eG(z,-W)$ by monotonicity and concavity in $t$. Therefore the absolute value of the extra term is $`O(e^{-W/2})F_*(z)`$. Also $W-1\le w\le W$, so $a(W)\ge a(w)$ and $1/w=1/W+O(1/W^2)$. Since $`\partial_v G\ge0`$, (6) gives

~~~math
   F_*'(z)\ge -\left(\frac1{W}+\frac{C''}{W^2}\right)F_*(z).
~~~

Now $`dz=-W\,dW/(W-1)`$. The integral of $1/W$ is $`\ln((w_0-1)/(w_1-1))`$ and that of $1/W^2$ is $`O(1/w_1)`$. We have $`F_*(0)\ge B_{e^{-w_0}}(F)`$ and $`F_*(Z)\le(1+O(e^{-w_1/2}))\mathbb E B_u(I_Z)`$, taking $`w_1`$ large enough that $`e^{1-w_1}\le u`$. Thus for some absolute constants $`C_0,C_1`$,

~~~math
 \boxed{\begin{aligned}
   \mathbb E B_u(I_Z)&\ge
    e^{-C_1/w_1}\frac{w_1-1}{w_0-1} B_{e^{-w_0}}(F),
   \\ q=e^{-Z}&=e^{w_1-w_0}\frac{w_1-1}{w_0-1},\qquad w_0\ge w_1\ge C_0 .
       \end{aligned}}                                               \tag{7}
~~~

This holds on arbitrary lists.

## Obtaining the peak bound

On an orbit the [full activity argument (7)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#integrating-the-deletion-estimate) gives $`B_{4b}(F)\ge(1-O(1/\ln(1/b)))B`$. Choose $`e^{-w_0}=4b`$, so $`w_0=L-\ln4`$. At $q L/b\to\infty$, the equation for $`w_1`$ in (7) gives

~~~math
                    w_1+\ln(w_1-1)=\ln(qL/b)+O(1).
~~~

In particular $`w_1\sim\ln(qL/b)\to\infty`$, proving (2) for $`B_u`$. For $q\ge c b/L$ with $c>0$ fixed one always has a bound $`\gg_c B/L`$. Indeed choose $`e^{-w_0}=c'b`$ with $`0<c'\le4`$ sufficiently small in terms of $c$ to ensure $`w_1\ge C_0`$, and use $`B_{c'b}(F)\ge(c'/4)B_{4b}(F)`$ by concavity.

For any list and all sufficiently large integers $a$, let $J$ be formed by retaining each element of $I$ independently with probability $1/a$. We have conditionally on $I$

~~~math
                      A(I)\ge (1-Ce^{-c_1 a})
                                       \mathbb E[B_u(J)\mid I] .     \tag{8}
~~~

Indeed use $`\Phi_J(\chi)=\prod_{i\in J}(|1+\chi(y_i)|/2)`$. Color the sites of $I$ uniformly and independently with $a$ colors. For any such partition $`J_1,\ldots,J_a`$ Fourier inversion and Hölder give
$`A(I)\ge a^{-1}\sum_l -\ln\int\Phi_{J_l}^a`$ with uniform character measure. For $s=\sqrt a/2$, the Gaussian characteristic function in turns dominates $`|\cos(\pi v)|^a`$ by $`|\cos(\pi v)|\le e^{-\pi^2\|v\|^2/2}`$ and the Gaussian lower bound $`e^{-2\pi^2s^2\|v\|^2}`$, where $`\|v\|`$ is distance to the nearest integer. Thus the integral is at most $`g_s^{\otimes |J_l|}(\Lambda_{J_l})`$, with the normalized discrete Gaussian of parameter $s$. The [Gaussian estimate (5)](the-frequency-band-at-a-nearly-sharp-collision-split.md#from-this-band-to-rank-and-support) at $\tau=e^4$ bounds the negative log probability below by $`(1-Ce^{-c_1 a}) B_u(J_l)`$. Averaging proves (8).

Now $J$ itself has retention $q/a$. For (2) choose $a\to\infty$ with $\ln a=o(\ln(qL/b))$. At $q\ge c b/L$ use a sufficiently large fixed $a$. The same two applications of (7) prove the corresponding peak bounds.

Finally if $`0<q\le c b/L`$ take $h=\lceil c b/(qL)\rceil$ and form a mask at probability $hq$, which is at most $2c b/L$. Partition the mask uniformly and independently into $h$ colors, each of marginal retention $q$. The cost $`B_u`$ on a disjoint union is subadditive by taking direct sums. The same holds for $A$ by keeping separate largest fibers. Thus each mean at $q$ is at least $1/h$ times the corresponding mean at $hq$, giving $`\gg_c nq`$. At $q=0$ this is trivial.

## A limit of the result for general orbits

Take an orbit cycling through the $d$ standard generators of $(\mathbb Z/P\mathbb Z)^d$ exactly $R$ times, $P>R$. Here $n=dR$, $S=d\ln(R+1)$, and $B\sim (d/2)\ln R$ as $R\to\infty$ by the [full peak asymptotic (2)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md) and the middle binomial coefficient estimate. At $q\asymp b$ each generator occurs $O(\ln R)$ times in expectation. Its sampled negative log peak is at most $\tfrac12\ln(1+\text{number of occurrences})+O(1)$, so the total mean is at most $(d/2)\ln\ln R+O(d)$ by Jensen, matching the leading term of (2). At $q=b^\alpha$ for fixed $`\alpha<1`$ the same argument gives an upper bound $(1-\alpha+o(1))B$, matching (1). This example has short order and does not meet the original prime hypotheses.

## Application to a single peak split

Let $N(U)$ count the largest class of words on $U$ with equal sum, and let $U,W$ be uniform disjoint $m$-sets, $2m\le n$. Use the mean deficit

~~~math
     \Gamma=m\ln2-\mathbb E\ln
                    \frac{N(U\cup W)}{N(U)N(W)},\qquad
     X=\frac{m\ln2}{B}L .
~~~

For every fixed $`0<\eta<1`$, when $b$ is sufficiently small in terms of $\eta$,

~~~math
       m\ln2\le(1-\eta)B
          \quad\Longrightarrow\quad
       \frac{1+\Gamma}{m}\gg_\eta e^{-(3+\eta)X}.                  \tag{9}
~~~

At the first $n$ powers of any multiplier of order at least $n$ in an $n$-bit prime field, the numerator can be replaced by $\Gamma$. In particular there are absolute $c,c'>0$ such that for all sufficiently large such inputs, with $s=S/n$,

~~~math
               \boxed{\displaystyle
     m\le c\frac{S}{\ln(2/s)}\quad\Longrightarrow\quad
                                   \Gamma\ge c'm .}                 \tag{10}
~~~

This still leaves the case $m\ln2\sim B$ open.

To prove (9) write $\varepsilon=(1+\Gamma)/m$ and $`h_j`$ for the mean Shannon entropy of the fair sum on a uniform $j$-set. For every $`0<\theta<1/3`$ we use

~~~math
           h_j\le m\ln2+C_\theta m\varepsilon^{1/5}
                              +C_\theta j\varepsilon^\theta .      \tag{11}
~~~

Here the coefficient on $m$ matters. The [replacement estimate (7) and iteration for (8)](an-entropy-bound-for-one-peak-split-of-consecutive-powers.md#repeating-the-comparison) give $`h_{2m}-h_m\ll m\varepsilon^{1/5}`$ on taking $t=\lceil\varepsilon^{-1/4}\rceil$ in the first step. Also every increment after $`O_\theta(m)`$ sites is $`O_\theta(\varepsilon^\theta)`$. In the stated range $m/n=O(b)$, so all the required steps fit. Since the increments are nonincreasing, the entire increase from $m$ to any fixed multiple of $m$ is at most a constant times the increase from $m$ to $2m$. This proves (11), using $`h_m\le m\ln2`$. As usual we can take $\varepsilon$ sufficiently small in terms of the fixed parameters, since otherwise (9) already holds.

Choose $`\theta<1/3`$ sufficiently close to $1/3$ that $`(1+\eta/4)/\theta<3+\eta`$. With $C$ a large constant depending only on $\eta$, use retention

~~~math
              q=(b/L)\exp(C+(1+\eta/4)X).
~~~

This is below one for sufficiently small $b$, since $X\le(1-\eta)L$. Equation (2) gives

~~~math
      \frac{B}{L}(1-\eta/16)(C+(1+\eta/4)X)
         \le \mathbb E A(I)\le \mathbb E h_{|I|}
         \le m\ln2+C_\theta m\varepsilon^{1/5}
                         +C_\theta nq\varepsilon^\theta .
~~~

In the first step use the uniform estimate at $qL/b\ge e^C$ with $C$ sufficiently large. In the second, the set is uniform given its size. Divide by $B/L$. For sufficiently small $\varepsilon$ the first two terms on the right together cost at most $(1+\eta/8)X$. This leaves $`\varepsilon^\theta\gg_\eta \exp(-(1+\eta/4)X)`$, proving (9).

In the prime setting $b\gg(\ln n)^{-3}$ by the [all-prime lower bound used in the peak comparison](an-entropy-bound-for-one-peak-split-of-consecutive-powers.md#using-consecutive-powers) and $S\le2B$. To remove the one, first suppose $X\ge1$. Then $m\gg nb/L$ and $e^{-(3+\eta)X}\ge b^4$, so $1/m=o(e^{-(3+\eta)X})$. For $`X<1`$ the right side is bounded below by a fixed positive constant. For bounded $m$ each nonzero ternary relation on a random ordered sample of $2m$ positions holds with probability at most $1/(n-2m+1)$ by exposing all but one of its nonzero positions. Hence $\Gamma=m\ln2-o(1)$ in this last case. This proves the claimed replacement.

Finally $S\le2B\le96 S$ implies the hypothesis of (10) gives $m\ln2\le B/2$ and $X\ll1$ on choosing $c$ sufficiently small. For $b$ bounded away from zero use the [earlier bound (2)](an-entropy-bound-for-one-peak-split-of-consecutive-powers.md#a-bound-for-the-full-log-count) and $s\ge b/48$. This proves (10).

## The rank term at the remaining scale

Let $k$ be the codimension on $F$ at threshold $4b$. For small $b$ and $m\le 2 B$ we have the complementary bound

~~~math
       \boxed{\displaystyle
           \Gamma\ge m\ln2-B+\tfrac k2(L-O(1)).}                  \tag{12}
~~~

Indeed $N(U\cup W)\le2^m N(W)$ pointwise, so $`\Gamma\ge\mathbb E\ln N(U)\ge m\ln2-h_m`$. Let $M$ be the minimizer at $4b$ and project orthogonally off its span by $P$. All sites are active as above, so $`\|P e_i\|^2\le 8b`$ for every $i$ by (3). The mean covariance trace of the projected fair bit vector on a uniform $m$-set is $mk/(4n)$. The projected lattice $P\mathbb Z^n$ has covering radius at most $\sqrt{2bk}$ by nearest-plane rounding on $k$ independent projected coordinate vectors. Add independent uniform noise on its Voronoi cell. As in the [projection entropy estimate (8)](the-frequency-band-at-a-nearly-sharp-collision-split.md#from-this-band-to-rank-and-support), the cell volume and possible readings at each projection together cost $\ln\det M$. The Gaussian entropy bound with Jensen on the traces gives

~~~math
        h_m\le\ln\det M+
                \tfrac k2\ln\big(2\pi e(m/(4n)+2b)\big)
                    \le B-\tfrac k2(L-O(1)).
~~~

When $k=0$ only the lattice index is needed. Thus even at $m\ln2\sim B$, a split with $\Gamma=o(m)$ requires $k=o(B/L)$.

There is a lower estimate even when the two terms in (12) cancel. For every fixed $`0<\eta<1`$, all sufficiently small $b$ depending on $\eta$, $1\le m\le2B$ and $k\ge1$, we have

~~~math
 \boxed{\displaystyle
      \frac{1+\Gamma}{m}\gg_\eta
          \min\left\{
            \left(\frac{kL}{B}\right)^{4+\eta},
            \left(\frac{kL}{n\ln(2+B/(kL))}\right)^{3+\eta}
                  \right\}.}                                        \tag{13}
~~~

In fact the argument for (11) starts at $`h_m`$ itself. Taking $\theta=1/(3+\eta)$ and using $1/(4+\eta)$ in the first step in place of $1/5$, we get

~~~math
    h_n\le h_m+O_\eta(m\varepsilon^{1/(4+\eta)}
                              + n\varepsilon^{1/(3+\eta)}),
    \qquad h_n-h_{n-1}\ll_\eta \varepsilon^{1/(3+\eta)} .
~~~

Consider the sum of $a$ independent full binary sums. After the first copy the entropy gain of adding any bit at site $i$ is bounded by the gain from that bit with just the other $n-1$ sites of a single copy present, by data processing. Summing over the sites, each extra copy thus costs at most $`n(h_n-h_{n-1})`$. On the other hand its total entropy is at least $`(1-Ce^{-c_1a})B`$ for large integers $a$, by the Fourier integral estimate in the proof of (8) using $`\Phi_F^a`$ directly. Combining the estimates with the upper bound for $`h_m`$ gives

~~~math
       k L\ll_\eta m\varepsilon^{1/(4+\eta)}
               +an\varepsilon^{1/(3+\eta)}+Be^{-c_1a}.
~~~

For small $b$, (3) gives $kL\ll B$, so $\varepsilon$ bounded below is harmless. Take $a$ a sufficiently large constant multiple of $\ln(2+B/(kL))$ rounded up, absorbing the last term. Since $m\le2B$, this proves (13). The additive one in this statement can dominate the estimate for very small ranks. Neither (12) nor (13) gives the missing uniform margin.
