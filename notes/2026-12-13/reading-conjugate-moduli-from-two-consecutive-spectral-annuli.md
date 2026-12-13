# Reading conjugate moduli from two consecutive spectral annuli

Fix a nontorsion algebraic unit $\alpha$ with minimal polynomial $P$, degree $d$ and Mahler measure $M$. At a prime $p$ take any scalar root $x$ of $P$ and put $n=\lceil\log_2p\rceil$. In the $`j`$th window read the eigenvalue

```math
    \Phi_j(h)=\frac1n\sum_{i=jn}^{(j+1)n-1}\exp(2\pi i h x^i/p),
                     \qquad j=0,\ldots,k-1 .
```

Fix $k\ge1$. Write $E$ for the frequencies $h$ such that $|\Phi_j(h)|\ge1-r_j$ in every window. Allow arbitrary $r_j>0$ with $r=\max_j r_j\to0$. For each conjugate $\lambda$ of $\alpha$ put

```math
     R_\lambda=\min_{0\le j\lt k}
       \frac{\sqrt{r_j}}{\max_{jn\le i<(j+1)n}|\lambda|^i}.
```

At **every** sufficiently large reducing prime and every root there,

```math
 \ln |E|=\left[\ln p+\sum_{\lambda}\ln R_\lambda\right]_+
       +O_{P,k}\big(\ln(2n)+nr\ln(e/r)\big).                            \tag{1}
```

Here $[v]_+=\max(v,0)$ and complex conjugates are counted separately. The implied constant depends on the fixed polynomial. In particular, when every $\ln(1/r_j)=o(\ln p)$, the count is

```math
                          |E|=p^{(1-k\log_2 M)_++o(1)}.                  \tag{2}
```

The formula covers unequal radii and tolerances exponentially small in the number of sites. Its upper bound uses integer carries of a recurrence on the original powers. The lower bound counts characters of the same prime field in a box whose side lengths depend on the conjugates. [Carry separation for fixed units](../2026-12-09/shannon-time-mixing-at-reductions-of-a-fixed-algebraic-integer.md#counting-equal-carry-patterns-across-primes) · [Trace-dual lattice at a scalar reduction](../2026-12-12/how-narrow-a-prescribed-fourier-annulus-can-be-at-a-fixed-unit.md)

## Lower count from the reduction ideal

The proof first keeps the polynomial fixed. A degree-uniform estimate below applies when the polynomial varies.

Let $O=\mathbb Z[\alpha]$, let $I$ be the kernel of $O\to\mathbb F_p$ sending $\alpha$ to $x$, and use the trace dual $`J^\vee=\{w\in\mathbb Q(\alpha):\mathrm{Tr}(wJ)\subseteq\mathbb Z\}`$ for any full lattice $J$. Then $[O:I]=[I^\vee:O^\vee]=p$. The classes of $w\in I^\vee$ modulo $O^\vee$ give precisely the additive characters of $O/I$ by $a\mapsto\exp(2\pi i\mathrm{Tr}(wa))$. Thus one class corresponds to each $h$ in the question.

Use the centered box $|\sigma w|\le c_d R_{\sigma\alpha}$ at each embedding, treating a complex coordinate as a disk. For $i$ in window $j$, its points satisfy $|\mathrm{Tr}(w\alpha^i)|\le d c_d\sqrt{r_j}$. Choose $c_d$ small enough that $1-\cos(2\pi\mathrm{Tr}(w\alpha^i))\le r_j$. Every lattice point of the box yields a counted character. Also $R_\lambda\le\sqrt{r_0}$ because the first window contains the zeroth power. The box diameter tends to zero, so distinct points in it have distinct classes modulo the fixed lattice $O^\vee$.

The covolume of $I^\vee$ is that of $O^\vee$ divided by $p$. A translate of the half-sized box contains at least its volume divided by this covolume in lattice points, by averaging over a fundamental region. Subtract any one of those points to put the differences in the original box. Its number of lattice points is therefore at least a positive constant depending on $P$ times $p\prod_\lambda R_\lambda$ whenever the latter bound exceeds one after adjusting the constant. The zero character always counts. This proves the lower side of (1) up to a fixed additive constant in the logarithm.

## Upper count from the integer carries

For each surviving $h$ let $v_i$ be the centered representative of $(x-1)h x^i\bmod p$ divided by $p$, for $0\le i<N=kn$. We may assume $x\ne1$ as $P(1)\ne0$. On the first $n-1$ differences in each window,

```math
                 \sum_{i=jn}^{(j+1)n-2} v_i^2\le nr_j/2 .               \tag{3}
```

Indeed the sum of squared distances of the window's unit complex phases to their mean is $n(1-|\Phi_j(h)|^2)$. The sum of squared consecutive chord lengths is at most four times this quantity, and each squared chord is at least $16v_i^2$. Charge at most $1/4$ for the last difference in each block, including the final recorded site. Write $P(T)=\sum_{a=0}^d P_a T^a$ and form the carries $c_i=\sum_a P_a v_{i+a}$ for all fitting shifts. These are integers because $P(x)=0\bmod p$. Each is bounded by $`\|P\|_1/2`$, and by the convolution norm bound at most $O_{P,k}(1+nr)$ of them are nonzero. Choosing their locations and their bounded integer values gives at most

```math
            \exp\big(O_{P,k}(\ln(2n)+nr\ln(e/r))\big)                  \tag{4}
```

carry strings. This also covers $nr<1$, when only boundedly many locations are used.

Fix one string and a reference tape with that string. Every difference tape $b_i$ from the reference satisfies the homogeneous recurrence $P$. It has the form $b_i=\mathrm{Tr}(w\alpha^i)$ for a unique $w\in\mathbb Q(\alpha)$. Indeed its first $d$ rational entries specify a functional in the power basis, hence a trace functional by nondegeneracy, and the recurrence propagates it. Reducing that functional modulo one in the power basis gives evaluation at $x$ times $(x-1)(h-h_{\rm ref})/p$. Hence $w\in I^\vee$. Distinct $h$ give distinct $w$. For any nonzero $z\in I^\vee$ we have $zI\subseteq O^\vee$ since $I$ is an $O$-ideal. Comparing covolumes gives

```math
         |N(z)|\ge \frac{\mathop{\rm covol}(O^\vee)}{p\,\mathop{\rm covol}(O)}.
```

In any $d$ consecutive difference positions internal to the $`j`$th window, (3) bounds all the $b_i$ by $O(\sqrt{nr_j})$. Invert the fixed Vandermonde matrix $`(\lambda^t)_{0\le t<d,\,\lambda}`$, first on the initial $d$ internal positions and then on the final $d$. At a start $i_0$ this bounds every $|(\sigma w)\lambda^{i_0}|$ by $O_P(\sqrt{nr_j})$. The two starts differ from the two window endpoints by at most $d+1$ respectively. Maximizing $|\lambda|^i$ between those endpoints costs only a fixed additional factor. Thus the whole class lies in $|\sigma w|\le C_P\sqrt n R_\lambda$ in every embedding.

Scale each archimedean coordinate by $R_\lambda^{-1}$. Points in the class now lie in a ball of radius $O_P(\sqrt n)$, and every two have Euclidean separation at least $c_P(p\prod R_\lambda)^{-1/d}$ by the preceding norm bound on their difference. Packing disjoint balls bounds the class size by $O_P(n^{d/2})(1+p\prod R_\lambda)$. Multiply by (4). This proves (1), with no restriction on ramification needed in the lattice argument.

## What the two windows detect

Write $a_\lambda=\log_2|\lambda|$, $h_0=\log_2 M$, and $t_j=\ln(1/r_j)/(2\ln p)$. Taking logarithms of the box sides gives

```math
   \frac{\ln |E|}{\ln p}=
   \left[1-\sum_\lambda\max_{0\le j\lt k}
        \big(t_j+j a_\lambda+\max(a_\lambda,0)\big)\right]_++o(1).        \tag{5}
```

For two windows let the first radius satisfy $t_0\to t\ge0$ and let the second shrink with $t_1\to0$. The cost subtracted from one in (5) is then

```math
   2h_0+(d-r_+)t+\sum_{a_\lambda>0}(t-a_\lambda)_++o(1),                \tag{6}
```

where $r_+$ is the number of expanding conjugates. While this cost is below one, the slopes of the limiting logarithmic count change precisely at the positive $\log_2|\lambda|$, with jump sizes equal to multiplicities. Interchanging the two windows gives the corresponding negative exponents in absolute value, since $\sum_\lambda a_\lambda=0$. For $h_0<1/2$, every breakpoint below $(1-2h_0)/d$ is visible. Formula (6) is limited by the zero character once its cost reaches one.

For Lehmer's degree-ten Salem number $h_0=0.23423252\ldots$. With any subexponentially shrinking radii in all the windows, the successive logarithmic counts divided by $\ln p$ tend to $0.76576748\ldots$, $0.53153496\ldots$, $0.29730243\ldots$, $0.06306991\ldots$ and zero at one through five disjoint windows. At five windows (2) asserts a subpower count. At radius $1/n$ the error bound in (1) makes it at most polynomial in $n$. The constants used to control the carries and invert the Vandermonde matrix still depend on the unit, so this calculation leaves the degree-independent Mahler gap open. [Lehmer's polynomial and its conjugates](../2026-12-11/a-square-root-bound-for-ordinary-binary-subset-sums-below-square-root-order.md#why-the-same-exponent-cannot-hold-at-unrestricted-orders)

## Comparison with the ordinary binary sums at the same prime

Suppose $M<2$ and use one subexponentially shrinking radius. Write $Y_n(x)$ for the number of ordinary binary subset sums at $x$ and $D_p=\ln p-\ln |E|$. At every large reducing prime,

```math
                   0.44 D_p-o(\ln p)\le \ln Y_n(x)\le D_p+o(\ln p).
```

Indeed a nonzero native difference between two binary words has absolute integer norm at most $n^d M^{n-1}<p$ for large $p$. Thus all distinct native endpoints remain distinct at every reducing root. A conjugate box contains at most $O_P(n^d M^n)$ native endpoints by counting cells of the fixed order lattice. The native support growth theorem gives limiting lower logarithmic rate at least $0.44\ln M$ per site, and (2) gives $D_p=n\ln M+o(n)$. [Breuillard and Varjú, Theorem 1](https://arxiv.org/pdf/1810.13363#page=2)

For a Salem number $1<\alpha<2$, the sharper identity is $\ln Y_n(x)=D_p+o(\ln p)$. In the real embedding the subset sums range from zero to $(\alpha^n-1)/(\alpha-1)$ with gaps at most one. This follows by induction on $n$: the old list and its translate by $\alpha^{n-1}$ have internal gaps at most one, and $\alpha^{n-1}-(\alpha^{n-1}-1)/(\alpha-1)\le1$. These endpoints already give $Y_n(x)\gg_\alpha \alpha^n$, and $M=\alpha$. The same argument and (2) identify $k\ln Y_n(x)$ with $\ln p-\ln|E|+o(\ln p)$ whenever $k\log_2\alpha<1$. Varying the source with $p$ would require estimates uniform in its degree and in the separation between its conjugates.

## A bounded-factor count when every carry vanishes

For a fixed source, let $J_j$ denote the $`j`$th window and define

```math
  U_\lambda=\min_j\left(\frac{nr_j}
                {\sum_{i\in J_j}|\lambda|^{2i}}\right)^{1/2},
  \qquad V=p\prod_\lambda U_\lambda .
```

For all sufficiently large reducing primes, $|E|\ge c_P(1+V)$ and every individual carry string accounts for at most $C_P(1+V)$ frequencies. In particular, if $`\|P\|_1^2\sqrt{nr/2}<1/2`$, then

```math
                c_P(1+V)\le |E|\le C_P(1+V).
```

There is a constant $\epsilon_P>0$ such that under the same carry condition, $V<\epsilon_P$ implies $`E=\{0\}`$. These bounds hold for unequal radii, including at the transition where $V$ is of constant size.

For the lower bound, take the centered conjugate box $|\sigma w|\le c_d U_{\sigma\alpha}$. In window $j$, the Euclidean norm of the vector of traces $\mathrm{Tr}(w\alpha^i)$ is at most $d c_d\sqrt{nr_j}$ by the triangle inequality. Thus its mean cosine deficit is at most $2\pi^2 d^2 c_d^2 r_j$, and every $I^\vee$ point in the box gives a surviving frequency for sufficiently small $c_d$.

Distinct points of this box give distinct frequencies, even when some sides grow. Indeed, a nonzero $z\in O^\vee$ satisfies $zO\subseteq O^\vee$ and hence $|N(z)|\ge \mathop{\rm covol}(O^\vee)/\mathop{\rm covol}(O)>0$. From the first window,

```math
      \prod_\lambda U_\lambda\le(nr_0)^{d/2} M^{-(n-1)}=o(1).
```

Here $M>1$ because the unit is nontorsion. A difference in the doubled box has absolute norm at most $(2c_d)^d\prod_\lambda U_\lambda$, eventually smaller than the lower bound for a nonzero element of $O^\vee$. Thus the box injects modulo $O^\vee$. Applying the half-box averaging argument in the lower count gives $|E|\gg_P V$. Zero always survives.

For the upper bound use a difference tape $b_i=\mathrm{Tr}(w\alpha^i)$ from a reference in the same carry string. Equation (3) gives $\sum_{i=jn}^{(j+1)n-2} b_i^2\le2nr_j$. Invert the fixed Vandermonde matrix on each $d$-tuple starting at $s=jn,\dots,(j+1)n-d-1$. For each embedding this gives

```math
     |(\sigma w)\lambda^s|^2\le C_P\sum_{t=0}^{d-1} b_{s+t}^2,
                     \qquad \lambda=\sigma\alpha.
```

In the sum over $s$ each internal position appears at most $d$ times. The omitted last $d$ terms in the geometric sum $\sum_{i\in J_j}|\lambda|^{2i}$ cost only a fixed factor for $n>d$. It follows that $|\sigma w|\le C'_P U_\lambda$ for every embedding. Two points scaled by these sides have separation at least $c'_P V^{-1/d}$ in the maximum of the embedding absolute values, since their nonzero difference $z\in I^\vee$ satisfies $|N(z)|\ge c''_P/p$. Packing in real dimension $d$ gives the claimed class size $O_P(1+V)$.

Finally put $s_0=\sqrt{nr/2}$. Every internal derivative satisfies $|v_i|\le s_0$ by (3). Each last derivative of a window, including the final recorded derivative, is congruent modulo one to the monic recurrence expression $-\sum_{a=0}^{d-1}P_a v_{i-d+a}$ involving the preceding $d$ internal derivatives. Its absolute value before reduction is at most $`(\|P\|_1-1)s_0<1/2`$ under the stated condition. It is therefore the centered derivative itself. Every carry now has absolute value at most $`\|P\|_1^2s_0<1/2`$ and is an integer, so the only carry string is zero. Use the zero tape as reference. A nonzero surviving frequency would give a nonzero $w\in I^\vee$ with

```math
             c''_P/p\le |N(w)|\le (C'_P)^d\prod_\lambda U_\lambda .
```

This proves literal extinction for $V<c''_P/(C'_P)^d$. For $|\lambda|=1$ the side $U_\lambda$ equals $R_\lambda$. For $|\lambda|\ne1$ a geometric-series comparison gives $U_\lambda\asymp_P\sqrt n R_\lambda$. Thus each off-circle conjugate contributes an additional $\tfrac12\ln n$ to the logarithmic box volume, before the zero frequency sets the floor.

## A uniform estimate as the degree increases

Fix $B\ge1$, $k\ge1$, $\beta>0$ and $0<\varepsilon<\min(1,\beta)$. The logarithmic error in (1) is $o(n)$ **uniformly** over monic irreducible nontorsion units of measure $M\le B$, their reducing primes and roots, and positive radii satisfying

```math
       d\le (\min(1,\beta)-\varepsilon)\log_4 n,\qquad r\le n^{-\beta}.    \tag{7}
```

In particular at equal radii $r_j=n^{-\beta}$ formula (2) holds uniformly in this range. The dependence on the discriminant can be eliminated at the required accuracy by using the derivative $P'(\alpha)$ in the coordinates.

For the lower count take $c_d=1/(10d)$. Two points in the lower box with equal character have integral trace differences in the first $d$ positions, each of absolute value below one since these positions lie in the first window. All these traces vanish, so their difference is zero. In real embedding coordinates with one complex disk per conjugate pair, the covolume of $O^\vee$ is $2^{-r_2}/\sqrt{|\mathrm{disc}(P)|}\le1$, where $r_2$ is the number of conjugate pairs. The half-box volume consequently loses at most $O(d\ln(2d))$ in the log lower bound. In the upper count write $\gamma=P'(\alpha)w$. The codifferent of $O$ is $O^\vee=P'(\alpha)^{-1}O$. Indeed Lagrange interpolation gives $\mathrm{Tr}(\alpha^i/P'(\alpha))=0$ through $i=d-2$ and one at $d-1$. Higher traces are integers by the monic recurrence. Thus the pairing of the two proposed bases has an integer anti-triangular matrix with anti-diagonal ones, up to the unrestricted entries beyond that anti-diagonal. Its determinant is a unit. Since $wI\subset O^\vee$, we obtain $\gamma I\subset O$, giving $|N(\gamma)|\ge 1/p$ whenever $\gamma\ne0$.

Inverting the Vandermonde matrix on an interior block now costs only the coefficients of $P(T)/(T-\lambda)$ for each coordinate of $\gamma$; the denominator $P'(\lambda)$ has cancelled. Their sum of absolute values is at most $2^{d-1}B$ by the root product. The at most $d+1$ lost endpoint powers in the upper estimate cost at most $B^{d+1}$ since $B^{-1}\le|\lambda|\le B$. Thus the scaled coordinates $|\sigma\gamma|/R_\lambda$ are bounded by $\sqrt n\exp(O_B(d+1))$. Packing in the maximum of the real and complex moduli now bounds the size of each carry class by

```math
      \exp\big(O_B(d^2+d\ln(2n))\big)\,(1+p\prod_\lambda R_\lambda).
```

Here the norm bound gives separation at least $(p\prod R_\lambda)^{-1/d}$ in that maximum norm. Finally $`\|P\|_1\le 2^d B`$, so the number of nonzero carries is at most $O_{B,k}(4^d(1+nr))$, and each carry has $\exp(O_B(d+1))$ possible integer values. Under (7) there are $O_{B,k}(n^{1-\varepsilon})$ nonzero entries. Encoding their positions and values costs $O_{B,k}(n^{1-\varepsilon}(d+\ln n))=o(n)$ in the logarithm. All the other errors are $o(n)$ as well. Since $|P(1)|\le 2^dB<p$ and $P(1)\ne0$, every reducing root has $x\ne1$. At equal polynomial radii the costs $d\ln(1/r_j)$ are $o(n)$, leaving just $kn\ln M+o(n)$ in the sum of the negative logarithms of the box sides. This proves the assertion.

The uniform range in (7) can be enlarged to
```math
                d\le c_{B,\beta}\left(\frac{\ln n}{\ln\ln n}\right)^2,
                    \qquad r\le n^{-\beta},                               \tag{9}
```
for a sufficiently small positive constant. Only the number of nonzero carries needs a better estimate. Fold the roots into the disk, writing $z_i=\lambda_i$ if $|\lambda_i|\le1$ and $z_i=1/\overline{\lambda_i}$ otherwise. Set $b_l=\sum_i z_i^l$ and $t=e^{-1/d}$. The discriminant product estimate for these folded roots gives $\sum_{l\ge1}t^l|b_l|^2/l\ll_B d\ln(2d)$. For $|z|=1$, expansion of the logarithm and Cauchy–Schwarz bound $\ln|\prod_i(1-tz_i z)|$ above by the square root of this estimate times $\big(\sum_{l\ge1}t^l/l\big)^{1/2}$, hence by $O_B(\sqrt d\ln(2d))$. Since $|1-tw|^2\ge t|1-w|^2$ in the closed unit disk, removing the smoothing increases the bound by at most $1/2$. Folding changes the boundary modulus by the overall factor $M$. Bounding each coefficient by the boundary supremum gives
```math
                       \ln\|P\|_1\ll_B\sqrt d\ln(2d).
```
Thus in (9) one can arrange $`\|P\|_1^2\le n^{\min(1,\beta)/2}`$. The number of nonzero carries is at most $`O_k(\|P\|_1^2(1+nr))=O_k(n^{1-\min(1,\beta)/2})`$. Encoding their locations and values still costs $o(n)$, as does the coordinate packing. The lower box argument is unchanged. Both the uniform formula and its binary consequence below therefore apply in (9). [Folded discriminant energy estimate, at radius one](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md#fold-the-roots-outside-a-variable-circle)

There is a direct binary consequence at every such prime when $M\le2$. If the equal-radius count satisfies $|E|\le p^\sigma$ for fixed $0\le\sigma<1$, then

```math
                     Y_n(x)\ge p^{0.44(1-\sigma)/k-o(1)}.                \tag{8}
```

Indeed (2) gives $k\log_2 M\ge1-\sigma-o(1)$. Use the first $l=n-\lceil 3(d+1)\log_2(2n)\rceil$ positions. Every nonzero native difference has norm at most $l^d 2^{l-1}<p$, so its value remains nonzero at every reduction. The native rate theorem and submultiplicativity give $Y_l(\alpha)\ge M^{0.44l}$, and $l/n\to1$ uniformly. This proves (8) for a degree range increasing with the prime, without a prime-density deletion.

One can also impose a hypothesis stated wholly in the finite group. Fix an integer $W\ge2$. Suppose $x$ has the published bad-prime lower order, admits a nonzero signed relation of width at most $(\min(1,\beta)-\varepsilon)\log_4 n$ and with at most $W$ nonzero coefficients, and $|E|\le p^\sigma$ at the equal radii. Then $Y_n(x)\ge p^{c}$ at every sufficiently large prime for some $c=c(W,k,\sigma)>0$. To prove this, only consider $Y_n(x)\le p^{\delta_0}$, where $\delta_0>0$ may be taken as small as needed. The every-prime measured-rank lift gives a marked nontorsion unit $P$ with degree at most $3\delta_0 n$ and $H=\ln M(P)\le C\delta_0$. Choose $C\delta_0<\ln2$ and $3\delta_0\ln W<\ln2/2$. For the signed relation $F$ of width $m$ the log norm of a nonzero $F(\alpha)$ is at most $d\ln W+(m-1)H<\ln p$. Since $F(x)=0$, it follows that $P\mid F$. Its degree now satisfies (7), so (8) applies to the original positions. This result still requires both a short signed relation and the frequency-count hypothesis. [Every-prime source selected by the binary rank](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#the-order-cutoff-in-terms-of-the-rank)

The same finite-group implication holds with the signed relation width bounded by the right side of (9), taking $B=2$. Its norm estimate still has $mH=o(n)$, and a factor of that word has degree within the enlarged uniform range.
