# Growth between two fixed counts at the original ratio

The [two-target test](the-ratio-count-at-a-decrease-of-the-selection-score.md#two-counts-with-the-same-scalar-at-every-index) raises both counts at some indices to get an asymptotic formula. Here we keep the two original counts everywhere. For a fixed gain in the log count, the extra width is between one third and one times the predicted width, up to a vanishing relative error. The upper bound uses reduction of the **signed solutions themselves** modulo a suitable ideal.

## The finite test

Use the [degree-priced selection](a-binary-count-at-the-first-doubling-of-the-relation-length.md#finite-test). At $n=2^j$ take a prime $p$ of $n^2$ bits and $x$ of order at least $n^2$ modulo $p$. Let $A_b(x)$ be the set of subset sums of the first $b$ powers starting at one, and $D_b(x)=A_b(x)-A_b(x)$. Let $d(x)$ be the least positive degree $k<n$ of an integral polynomial vanishing at $x$ with coefficient one-norm at most $2^{k+1}$. Use $n$ if none exists. Choose any minimizer of

~~~math
       |A_n(x)|(2n)^{2d(x)},\qquad
       d=d_j=d(x),\quad t_j=2\ln(2n),\quad
       f_j=\frac{\ln |A_n(x)|+t_j d}{n},\quad Y=d\ln n .
~~~

Fix a rational $0<\eta\le 1/8$. For $s=\eta,2\eta$ let $r_j(s)$ be the first width $1\le b\le d j^9$ for which

~~~math
            |D_b(x)\cap nD_b(x)|\ge n^{s d}.
~~~

Use $d j^9$ if none exists. Set $B_j=r_j(2\eta)-r_j(\eta)$.

**Theorem 1.** Suppose $f_j\to0$. Both crossings occur. Write $H$ for the log Mahler measure of the [selected lift](a-binary-count-at-the-first-doubling-of-the-relation-length.md#why-the-length-in-the-test-is-exact) at $j$. At every sufficiently large index,

~~~math
      \boxed{\displaystyle
       \frac{\eta}{1+1/(1/2+\eta)}-o(1)
           \ \le\ \frac{H B_j}{Y}\ \le\ \eta+o(1).}                 \tag{1}
~~~

In particular the lower bound is at least $\eta/3-o(1)$. Outside the [earlier exceptional set](the-ratio-count-at-a-decrease-of-the-selection-score.md#an-exponential-number-of-values-at-the-original-ratio) the middle term is $\eta+o(1)$ by the two individual crossing formulas.

Without any assumption on $f_j$, retain a sufficiently late index and then the first later index where $d_j$ has at least doubled since the last retention. Continue this rule, calling the resulting set $K$. The following are equivalent.

1. For some $c>0$ at every sufficiently large prime $p$ of bit length $m$, every $x$ of order at least $m$ has $|A_m(x)|\ge e^{cm}$.
2. We have $\sum_{j\in K} B_j/2^j<\infty$.
3. We have $\sum_j B_j/2^j<\infty$ from any sufficiently late start.

Indeed under failure, $f_j\to0$ and $\sum_{j\in K} t_jd_j/(2^j f_j)$ diverges by the [first doubling theorem](a-binary-count-at-the-first-doubling-of-the-relation-length.md#finite-test). Use (1) and $H\le f_j$ eventually. With a positive limiting rate both targets eventually coincide with those of the [previous test (11)–(13)](the-ratio-count-at-a-decrease-of-the-selection-score.md#two-counts-with-the-same-scalar-at-every-index) since the future score ratio there tends to one. That proof gives convergence even over all indices. The uniform bound for the sums is open.

## The range where a second copy of the minimal polynomial is impossible

From here assume $f_j\to0$ and take $\alpha$ to be the selected lift of degree $d$. Let $P$ be its minimal polynomial, $O=\mathbb Z[\alpha]$, $A_b=A_b(\alpha)$, $D_b=A_b-A_b$ and write

~~~math
    L_b=\ln|A_b|,\quad J_b=\ln|A_b+nA_b|,\quad
    C_b=\{z\in D_b:nz\in D_b\},\quad k_b=\ln |C_b|.
~~~

Multiplication by $n$ identifies this set with the intersection at the ratio $n$. The [transfer and volume bounds](the-ratio-count-at-a-decrease-of-the-selection-score.md#proof) give $H\to0$, $H\gg j^{-3}$, and exact transfer of these signed counts throughout the range below. By the [crossing estimate (6)](the-ratio-count-at-a-decrease-of-the-selection-score.md#an-exponential-number-of-values-at-the-original-ratio), both crossings occur with

~~~math
       \frac12+\eta-o(1)\le \frac{bH}{Y}\le\frac74+o(1).
~~~

Use all widths in the slightly larger interval

~~~math
             (1/2+\eta/2)Y/H\le b\le 2Y/H .                           \tag{2}
~~~

These widths are $O(d j^4)$, so $\ln(b/d)=O(\ln j)$ and $b/d\to\infty$. The [power basis volume bound](a-binary-count-at-the-first-doubling-of-the-relation-length.md#why-the-length-in-the-test-is-exact) gives

~~~math
          L_b\le bH+\tfrac d2\ln b+
                  O\big(d(1+\ln(b/d))\big)
             \le bH+(1/2+o(1))Y\lt 2bH .                              \tag{3}
~~~

Thus $L_b/b\to0$. Take the [full gcd](all-ideals-at-a-single-slow-binary-word.md#two-lattice-costs-in-one-metric) at threshold $\ln\sqrt2$ and width $b$. This is the monic polynomial $F$ obtained from a greatest-rank minimizer of $`(b-\mathop{\mathrm{rank}}M)\ln\sqrt2+\ln\det M`$ over sublattices of the integer relations at this word, by taking the primitive gcd of its rows with positive leading coefficient. Write $f=\deg F$, $H_F=\ln M(F)$. We have

~~~math
       P\mid F,\qquad
       H_F\le L_b/b\lt 2H,\qquad
       f\ll\frac{L_b}{\ln(b/L_b)}=o(Y).
~~~

It follows that $F=P F_0$ with $\beta=F_0(\alpha)\ne0$. No restriction on repeated factors of $F_0$ is needed.

The [linear equations theorem (1), (3)](linear-equations-on-several-binary-words.md#application-to-arbitrary-slow-binary-words) on two copies of $A_b$, using the map $(u,v)\mapsto v-nu$, gives

~~~math
                       k_b=2L_b-J_b+o(Y) .                            \tag{4}
~~~

Here $-A_b$ is a translate of $A_b$, so the image has log count $J_b$. The signed kernel consists of pairs $(z,nz)$ with $z\in C_b$. The error is uniform since $2L_b-L_{2b}\le L_b=O(Y)$ and $\ln(b/L_b)\to\infty$.

## How fast the count can grow

For $b,b+t$ in (2), $t\ge0$, we have

~~~math
          k_{b+t}-k_b\le t(2H_F-H)+o(Y)
                 \le tH\left(1+\frac{Y}{bH}\right)+o(Y).             \tag{5}
~~~

Indeed the [single-unit upper estimate (2)](ordinary-decreases-persist-at-every-later-width.md#two-estimates-at-a-single-unit) gives $L_{b+t}\le L_b+tH_F+o(Y)$ since $t/b$ is bounded and $0\le L_b-bH_F=O(Y)$. For the image we have

~~~math
                       J_{b+t}\ge J_b+tH-d\ln64 .
~~~

This is [preservation of the earlier support (2)](an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support) with the alphabet $`\{-1,1\}+n\{-1,1\}`$. In that proof $T$ multiplies by the inverse outside conjugates in real coordinates of dimension $r\le d$, and $Z$ is the zonotope of infinite expansions using inputs in $[-1,1]$. With two independent expansions the new attractor contains $Z'/32$ and lies in $Z'=(1+n)Z$. For every point of this attractor take a prefix of length $t$ and append all the length-$`b`$ expansions. This gives $\exp(J_b)$ distinct readings in the translate by that point of $T^t(2Z')$, since reversing positions and changing signs to bits preserves the count. Integrating as in the cited proof gives the asserted bound using $|\det T|=e^{-H}$. The factor $1+n$ cancels between the two volumes. Now use (3) and (4) to obtain (5).

In particular the jump of $k_b$ in a single step is $o(Y)$ at either crossing. Hence

~~~math
                    k_{r_j(s)}=sY+o(Y),\qquad s=\eta,2\eta .         \tag{6}
~~~

Using (5) between the crossings and $Hr_j(\eta)/Y\ge 1/2+\eta-o(1)$ proves the lower bound of (1).

## Reduction of the signed solutions

For any nonzero ideal $\mathfrak a\subseteq O$, put

~~~math
              m(\mathfrak a)=\ln|\beta(O/\mathfrak a)|.
~~~

At any width in (2) we claim the lower bound

~~~math
           \boxed{\displaystyle
             \ln|C_b\bmod\mathfrak a|
                     \ge\min(k_b,m(\mathfrak a))-o(Y).}              \tag{7}
~~~

Use $R=\mathbb Z[T]/(F)$, evaluation $\rho:R\to O$ at $\alpha$, and the [Lewis metrics](all-ideals-at-a-single-slow-binary-word.md#two-lattice-costs-in-one-metric) at widths $b$ through $b+f$. In the power basis the squared norm has matrix $B_w^{-1}$ with

~~~math
       B_w=\sum_{i=0}^{w-1} v_i v_i^{\mathsf T}/\omega_i,\qquad
       \omega_i^2=v_i^{\mathsf T}B_w^{-1}v_i,\qquad\omega_i>0,
~~~

where $v_i$ is the column for $T^i$ and the weights depend on $w$. Use the orthogonal sum metric on $R^2$. For a sublattice $M$ write

~~~math
        \Psi_w(M)=\max_{K\subseteq M}(-\ln\det_w K),
~~~

including the zero lattice with value zero. The identity and multiplication by $T$ contract from one width to the next. The change $\Psi_{b+f}(M)-\Psi_b(M)$ lies between zero and $o(Y)$ uniformly in $M$. Indeed by singular values it is at most the change in minus log covolume of $R^2$, which is $o(Y)$ by (4) of the cited proof applied to the two copies.

Set

~~~math
 \begin{aligned}
     I&=(\ker\rho)^2,
     \\ J&=\{(u,v)\in R^2:\rho(v)=n\rho(u)\},
     \\ J_{\mathfrak a}&=\{(u,v)\in J:\rho(u)\in\mathfrak a\}.
 \end{aligned}
~~~

The [nested equations formula (4)](linear-equations-on-several-binary-words.md#nested-equations) applied to the graph condition with and without the added congruence, and the signed kernel formula there, give

~~~math
 \begin{aligned}
       \ln|C_b\bmod\mathfrak a|
            &=\Psi_b(J)-\Psi_b(J_{\mathfrak a})+o(Y),
       \\ k_b&=\Psi_b(J)-\Psi_b(I)+o(Y).
 \end{aligned}                                                       \tag{8}
~~~

For $J_{\mathfrak a}$ let $K_w$ be a greatest-rank maximizer. Then $K_w+TK_w\subseteq K_{w+1}$ by the [two contractions argument](all-ideals-at-a-single-slow-binary-word.md#the-contribution-of-an-invariant-subspace). It applies unchanged in the direct sum since $J_{\mathfrak a}$ is stable under $T$. Indeed a nonzero projected image off the next maximizing span would have covolume at most one as a contraction of a quotient of $K_w$, and strictly greater than one by maximality at $w+1$ with the rank rule.

If $K_b\subseteq I$ we have $\Psi_b(J_{\mathfrak a})\le\Psi_b(I)$, as desired. Otherwise choose $(u,v)\in K_b$ with $z=\rho(u)\ne0$. The lattice $K_{b+f}$ contains

~~~math
                 T^a F_0(T)(u,v),\qquad 0\le a\lt d ,
~~~

because all the multipliers have degree below $f$. Over $\mathbb Q$ use the decomposition modulo $P$ and modulo $F_0$, omitting the second component if $F_0=1$. These vectors vanish on the second component. On the first they are $(\alpha^a\beta z,n\alpha^a\beta z)$ and span the entire rational graph because $\beta z\ne0$. In particular

~~~math
            K^*=J\cap\mathop{\mathrm{span}}_{\mathbb Q}K_{b+f}
~~~

contains $(F_0(T)w,nF_0(T)w)$ for every $w\in R$. Reduction via the first coordinate under $\rho$ therefore has image modulo $\mathfrak a$ of log size at least $m(\mathfrak a)$ on $`K^*`$, and is zero on $K_{b+f}$. The two lattices have equal rank. Hence

~~~math
    \Psi_b(J_{\mathfrak a})\le \Psi_{b+f}(J_{\mathfrak a})
            \le\Psi_{b+f}(J)-m(\mathfrak a)
            \le\Psi_b(J)-m(\mathfrak a)+o(Y).
~~~

Together the two cases in (8) prove (7). Using the $f$ consecutive powers directly avoids any extra width to stabilize an arbitrary subspace of $R^2$.

## A lower bound for growth throughout the interval

For the same widths as in (5) we have

~~~math
        \boxed{\displaystyle
          k_{b+t}\ge k_b+\min(k_b,tH)-o(Y).}                         \tag{9}
~~~

It suffices to treat $t\ge4f$, since otherwise $tH=o(Y)$ and the counts are nondecreasing. By the [shift estimate (7)](many-products-from-multipliers-in-the-signed-intersection.md#choosing-a-shift-at-all-places) applied to $c=\alpha^t$, some $0\le i<4f$ gives $a=\alpha^t+\alpha^i\ne0$ with

~~~math
       \ln |O/aO|\ge tH-O(f),\qquad
                   \ln |O/(a,\beta)|\le O(f).
~~~

Here the nonvanishing of $\beta$ and the choice $F_0=F/P$ agree with the hypotheses of that estimate, since $P$ occurs just once. Thus $m(aO)\ge tH-O(f)$. In $C_b+aC_b$ take one representative for the first summand in each class modulo $aO$ and let the second summand run freely. All pairs give distinct values by reduction followed by cancellation. By (7),

~~~math
             \ln|C_b+aC_b|\ge k_b+\min(k_b,tH)-o(Y).
~~~

For $w=b+t$ write $3D_w=D_w+D_w+D_w$. Every such sum and its multiple by $n$ lie in $3D_w$, since both shifts are at most $t$. We need

~~~math
         \ln|\{z\in 3D_w:nz\in 3D_w\}|\le k_w+o(Y).                   \tag{10}
~~~

To verify this, form the data $F,f,R,I,J,\Psi$ of (8) anew at $w$. Each distinct pair $(z,nz)$ in (10) has a lift in $J$ of norm at most $3\sqrt{2f}$, since each word has coefficient magnitudes at most three in the Lewis metric construction. Adding to the lifts all elements of $I$ of norm at most $\sqrt{2f}$ gives disjoint sets inside the ball of radius $4\sqrt{2f}$ in $J$. By the [lattice ball bound (2)](linear-equations-on-several-binary-words.md#counting-in-balls) the log count is at most $\Psi_w(J)-\Psi_w(I)+O(f)=k_w+o(Y)$ as claimed. This proves (9).

Starting at $b=r_j(\eta)$, fix any $0<\epsilon<\eta/4$ and take two successive increments of length

~~~math
                t=\left\lceil\frac{(\eta+\epsilon)Y}{2H}\right\rceil .
~~~

All widths stay in (2), since $bH/Y\le 3/2+\eta+o(1)$ by the first crossing estimate. Also $tH<\eta Y\le k_b$ eventually, so each application of (9) gains at least $tH-o(Y)$. The final log count exceeds $2\eta Y$. Therefore $B_j\le2t$. Letting $\epsilon$ decrease to zero proves the upper bound of (1).

More generally, for any fixed $\delta>0$, if $k_b\ge\delta Y$ and both widths are in (2), subdivide the interval into a bounded number of steps each with measure cost at most $\delta Y$. Applying (9) throughout gives

~~~math
                    k_{b+t}\ge k_b+tH-o_\delta(Y).
~~~

This propagation concerns the same signed ratio at one selected multiplier. It gives no upper bound independent of the endpoint for the series of normalized crossing differences.
