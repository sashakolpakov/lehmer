# A determinant bound for signed representations at every start

A common signed value at all starts supplies a whole matrix of representatives for multiplication by one algebraic integer. We bound the count from above by the covolume of a lattice of multiplication operators. A second estimate only uses the discriminant and the measure. These give a necessary condition for a divergent Abel series in terms of two determinants at the chosen unit.

## A bound at any unit

Fix a nontorsion algebraic unit $\alpha$, let $P$ be its minimal polynomial, $d=\deg P$, $h=\ln M(P)$, and $`\Delta=|\mathop{\mathrm{disc}} P|`$. Use the order $O=\mathbb Z[\alpha]$. For $m\ge n\ge d$ consider the elements of $O$ with signed representations on **every** interval

~~~math
                          [i,i+n),\qquad 0\le i\lt m .
~~~

A signed representation has digits in $`\{-1,0,1\}`$. We can require $r\ge1$ representations with pairwise disjoint supports at each start. Supports may be reused at different starts. Allow the zero value by convention. Let $C$ be the resulting set.

Use the $d$ by $w$ integral matrix $V_w$ of the first $w$ powers in the power basis. Set $G_w=V_wV_w^{\mathsf T}$. With $M_c$ the matrix of multiplication by $c$, form the quadratic form

~~~math
        \mathcal H_{w,m}(c)=
              \mathop{\mathrm{tr}}(G_w^{-1}M_c G_m M_c^{\mathsf T}).
~~~

Let $J_{w,m}$ be the square root of the determinant of this form in the integral power basis. It is positive since multiplication is faithful. Set

~~~math
 \begin{aligned}
    B_1 &=\frac d2\ln\frac{nm}{dr^2}-\ln J_{n+d,m},
    \\ B_2 &=d\ln\frac{n}{r\sqrt d}-\frac12\ln\Delta-(m-n)h .
 \end{aligned}
~~~

**Theorem 1.** For $h\le1$ the count satisfies

~~~math
        \boxed{\displaystyle
          \ln|C|\le\min\{(B_1)_+,(B_2)_+\}+O(d).}                     \tag{1}
~~~

For every ideal $\mathfrak a$ of $O$ of log index $L$, the same upper bound holds on any coset with each $B_i$ replaced by $B_i-L$. The first bound needs no upper bound on $h$. If there is even one nonzero value, then without any hypothesis on $h$,

~~~math
                (m-n)h\le d\ln\frac{\sqrt2 n}{r\sqrt d}.             \tag{2}
~~~

In particular the ability to select disjoint supports is charged in the bounds even if the selection varies arbitrarily with the represented value.

## A rank estimate for varying norms

Write $U$ for multiplication by $\alpha$. Let $`\|\cdot\|_i`$ for $0\le i\le d$ be inner product norms on the realification of $O$. Suppose the identity and $U$ are contractions from $i$ to $i+1$ for every $i<d$. Write $D$ for minus the log covolume of $O$ in the final norm. In any ideal coset of log index $L$, the number of elements in the initial ball of radius $R>0$ has log, if nonempty, at most

~~~math
             \left(D+d\ln(R/\sqrt d)-L\right)_++O(d).                 \tag{3}
~~~

To prove this, rescale all the norms by $\sqrt d/R$. Over the sublattices of the ideal at each stage maximize minus log covolume, using the zero lattice with value zero and breaking ties by greatest rank. The [contraction argument](lifting-masks-at-the-actual-log-support.md#growth-of-the-ranks) puts both images of each optimizer in the next one. Indeed a nonzero projected image would have covolume at most one as a contraction of an orthogonal quotient, and strictly greater than one by maximality at the next stage. A plateau at an intermediate rank would give a nonzero proper rational invariant subspace, impossible since $P$ is irreducible. Hence a nonzero initial optimizer forces the final optimizer to be the whole ideal, and the maximum is nondecreasing. This bounds the initial maximum by the positive part in (3). Subtract one point of the coset and use the [Gaussian bound (4)](guessing-the-block-readings-from-their-total.md#a-gaussian-bound-controlled-by-a-single-threshold) at threshold zero and small fixed width on the rescaled ball of radius $2\sqrt d$. This proves (3), including the zero ideal directly.

## A matrix of representatives

Multiply the set by $\alpha^{1-m}$, preserving ideal indices and permuting cosets. An element $c$ of this normalized set has the property that every $c\alpha^i$ for $0\le i<m$ can be written by signed digits at width $n$. In each column independently average $r$ disjoint representations. The resulting $n$ by $m$ matrix $B$ satisfies

~~~math
        M_c V_m=V_n B,\qquad
                  \|B\|_{\rm F}^2\le nm/r^2 ,
~~~

where $`\|\cdot\|_{\rm F}`$ is the Frobenius norm. Each entry has absolute value at most $1/r$. Therefore

~~~math
       \mathcal H_{n,m}(c)=\|G_n^{-1/2}V_n B\|_{\rm F}^2\le nm/r^2
~~~

since $G_n^{-1/2}V_n$ has orthonormal rows. Use the norms from $\mathcal H_{n+i,m}$ in (3). The squared norm is a sum of squared column lengths of $M_c V_m$ in the output metric $G_{n+i}^{-1}$. This output metric contracts under identity and shift since $G_{w+1}$ dominates both $G_w$ and $U G_w U^{\mathsf T}$, and $M_{\alpha c}=U M_c$. The negative log covolume of the order in the final norm is $-\ln J_{n+d,m}$. This gives the first bound in (1).

For the second, restrict to $n$ consecutive columns beginning at $j$ for $j=0,m-n$. The matrix representing those readings in the order is $M_{\alpha^j c}V_n$. By the preceding argument,

~~~math
       \|G_n^{-1/2} M_{\alpha^j c} G_n^{1/2}\|_{\rm F}^2\le n^2/r^2 .
~~~

The sum of squared absolute eigenvalues is at most the squared Frobenius norm by unitary triangularization. The eigenvalues are the images of $\alpha^j c$ under all embeddings. Adding the two bounds gives

~~~math
         \sum_\sigma |\sigma c|^2
                     \max(1,|\sigma\alpha|^{2(m-n)})\le 2n^2/r^2 .   \tag{4}
~~~

The nonzero norm and the arithmetic-geometric mean inequality give (2). Now use as the initial squared norm the left side of (4), and at step $i$ multiply each summand by $\max(1,|\sigma\alpha|)^{-2i}$. The contractions hold termwise. In the unweighted embedding norm the order has covolume $\sqrt\Delta$ by the Vandermonde matrix, with conjugate embeddings counted separately. Thus the final log covolume is $\tfrac12\ln\Delta+(m-n-d)h$. Apply (3) with $R=\sqrt2 n/r$ to obtain the second assertion, absorbing $dh$ when $h\le1$.

## Which determinant deficits must carry the Abel sum

At every sufficiently large width $w$ take the [ordinary minimizing experiment](a-single-common-signed-value-at-every-start-of-one-word.md#the-count-at-one-width) with $p$ of bit length $w^2$ and $`\mathop{\mathrm{ord}}_p(x)\ge w^2`$. Let $S(w)$ be the minimum log binary count, $s(w)=S(w)/w$, $T(w)=\ln(1/s(w))$. Write $s_j=s(2^j)$ and $T_j=T(2^j)$. Work under failure of uniform growth, so $s_j\to0$ and $s(w)\to0$ by concatenation. Choose any ordinary lift of each winner and use its $d,\Delta,J$ above. Put

~~~math
   B(w)=\left[\frac d2\ln\frac{w(w+1)}d
                -\ln\max\{\sqrt\Delta,J_{w+d,w+1}\}\right]_+ .
~~~

Let $M(w)$ be the log number of signed values common to all starts from zero to $w$ at the winning prime. Then

~~~math
        M(w)\le B(w)+O(d),\qquad
                        \sum_w\frac{d}{wS(w)}<\infty .                 \tag{5}
~~~

For the first inequality the [signed lift through width twice the word](a-single-common-signed-value-at-every-start-of-one-word.md#intercepts-at-one-multiplier) preserves all simultaneous agreements exactly. Apply (1) with $n=w$, $m=w+1$ and $r=1$, using $h\le s(w)$.

For the second inequality, let $Q(w)$ be twice $S(w)$ minus the doubled log count at that winner. The [degree bound (6)](long-blocks-and-all-prime-strides-outside-sparse-drop-windows.md#every-factor-is-charged-to-the-short-excess) and [two-block bound (3)](common-signed-returns-after-splitting-every-group-of-sites.md#notation-and-the-two-widths) give

~~~math
     d\ll Q(w)\frac{s(w)^{1/3}}{T(w)},\qquad
            Q(w)\le 2w\big(s(w)-s(2w)\big).
~~~

The degree bound uses just the full gcd at the selected word, its restriction to width $\lceil X/s(w)\rceil$ for the excess $X$ there, and the nontorsion factor at the lift. It does not need $w$ to be dyadic. Consequently

~~~math
       \frac{d}{S(w)}
                 \ll s(w)^{1/3}-s(2w)^{1/3}.
~~~

Dividing by $w$ and summing is bounded by cancellation. In detail set $a(w)=s(w)^{1/3}$. We have $|s(w+1)-s(w)|=O(1/w)$ by adding a bit, hence $|a(w+1)-a(w)|=O(w^{-1/3})$. Thus $a(2w)/w$ equals $a(2w)/(2w)+a(2w+1)/(2w+1)$ up to a summable error. The uncanceled terms at the upper end have negative sign. This proves (5).

In fact we can remove all widths with $B(w)$ below a threshold diverging per degree. Fix $0<\rho<1/3$. Then

~~~math
   \boxed{\displaystyle
        \sum_{\substack{w<2^{N+1}\\ B(w)>d\,s(w)^{-\rho}}}
                   \frac{B(w)}{w S(w)}
            \ \ge\ T_{N+1}
                -O_\rho\left(1+\sqrt{T_{N+1}\ln(2+T_{N+1})}\right).}  \tag{6}
~~~

Indeed $`d\,s(w)^{-\rho}/S(w)\ll_\rho s(w)^{1/3-\rho}-s(2w)^{1/3-\rho}`$ by the same calculation. Thus the discarded contribution is summable. Apply (5) and the [one-word Abel estimate (2)](a-single-common-signed-value-at-every-start-of-one-word.md#the-count-at-one-width) using its corrected count $Z(w)\le M(w)$. This proves (6) with any fixed sufficiently late starting width. In particular the divergent part must occur where **both** determinants in $B(w)$ are small enough. The requisite upper estimate on this remaining set of widths is open.
