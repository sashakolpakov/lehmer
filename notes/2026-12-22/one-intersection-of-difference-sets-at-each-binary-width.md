# One intersection of difference sets at each binary width

## A finite test with a window of shifts

At $n=2^j$ take any [minimizing prime and multiplier](a-summable-comparison-on-a-single-prime-cycle.md#two-integer-minima-and-a-doubled-word). Explicitly, use primes of bit length $10n^2$ and multipliers $x$ of order at least $10n^2$. Let $`\Lambda_m`$ be the integer relations among $1,x,\ldots,x^{m-1}$ modulo $p$. Set

~~~math
 v=\tfrac12\ln2,\qquad C_m=\min_{M\subseteq\Lambda_m}
    \{\ln\det M+v(m-\mathrm{rank}\,M)\}.
~~~

Use covolume in the span and determinant one in rank zero. Choose a pair minimizing $`C_n`$ and keep it throughout this experiment. The selection compares integers $`e^{2C_n}`$ and is finite by the linked proof. Write $`t=b_j=C_n/n`$ and $`a_j=1-C_{2n}/(2nt)`$.

Form ordinary subset sums in the additive group of the prime field. Define

~~~math
  A_m=\sum_{i=0}^{m-1}\{0,x^i\},\qquad S_m=\ln|A_m|,\qquad
  B=(A_n-A_n)\cap x^n(A_n-A_n),\qquad L=\ln|B|.
~~~

For integers $s\ge0$, $r\ge1$ consider

~~~math
    I_s=\bigcap_{i=0}^s x^i B,\qquad
    U_s=\bigcup_{i=0}^s x^i B,\qquad rU_s=U_s+\cdots+U_s
                     \quad(r\text{ summands}).
~~~

**Theorem.** The following conditions are equivalent.

1. At every sufficiently large prime $p$, for $`m=\lceil\log_2p\rceil`$ and every $x$ of order at least $m$, one has $`|A_m|\ge e^{cm}`$ with an absolute $c>0$.
2. The series $`\sum_j L/S_n`$ converges.
3. The Abel sums $`\sum_j z^j L/S_n`$ are bounded for $`0<z<1`$.

There is an absolute $\rho>0$ for which one can replace $L$ in both tests by **either** $`\ln|I_s|`$ **or** $`\ln|rU_s|`$, where

~~~math
       s=\min(\lfloor n/4\rfloor,\lfloor L t^{\rho-1}\rfloor),
                \qquad r=\lfloor\exp(t^{-\rho})\rfloor .              \tag{1}
~~~

In fact for some absolute $\eta>0$ and all $`0\le\eta'<\eta`$ one has unconditionally

~~~math
 \boxed{\displaystyle
   \sum_j\frac{\ln(|rU_s|/|I_s|)+|L-(2S_n-S_{2n})|}
                    {t^{\eta'} S_n}<\infty .}                          \tag{2}
~~~

All series start sufficiently late. There is no cutoff on which rates are included. The conclusions hold for every choice of ties. Proving boundedness in condition 3 is open.

If condition 1 fails, $t\to0$. In that case $L\to\infty$, $s/L\to\infty$ and, for all sufficiently large $j$,

~~~math
 \begin{gathered}
   (1-O(t^\eta))\,2nt\,a_j\le L\ll nt\,a_j,\qquad
        L=2S_n-S_{2n}+O(t^\eta L),
   \\ \boxed{\displaystyle
             \ln|rU_s|-\ln|I_s|\ll t^\eta L .}                         \tag{3}
 \end{gathered}
~~~

Thus any fixed proportional gain in log size from the inner set to the outer sum along arbitrarily late indices would rule out a vanishing rate. The inner set consists of points whose first $s+1$ backward iterates all belong to $B$. The outer sum allows each summand to use its own iterate. This extends the [single intersection comparison (17)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#a-single-intersection-for-ordinary-blocks) to a growing window at the determinant-selected inputs.

## A bound that works at positive limiting rate

The [identification of the minima (3)–(4)](a-summable-comparison-on-a-single-prime-cycle.md#identifying-the-minima) gives $`b_j`$ nonincreasing, positive limit exactly in condition 1, and $`0\le a_j\le1-b_{j+1}/b_j`$. Also $`C_m`$ is nondecreasing and concave in $m$, with $`C_0=0`$. Indeed the [submodularity argument on coordinate sets](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#all-masked-strides-from-one-unit) applied to two overlapping translates by one gives concavity. In particular $`C_m\ge mt`$ at $m\le n$.

We show that for an absolute fixed $K$ and the polynomial $G$ defined below,

~~~math
   h=\ln M(G),\quad D=\deg G,\quad Y=n(t-h),\qquad
    D\ll Y,\qquad Y\ll n(b_j-b_{j+K}).                               \tag{4}
~~~

Here $M(G)$ denotes Mahler measure. By the [degree ten trial](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence) and shift volume convergence we have $`t<0.17<v/2`$ eventually.

Use greatest-rank minimizers in the prime kernel, and write $k(i)$ for their codimensions. For $n/2\le i\le n$ they are saturated by the index bound $`\det M<p`$, and $`1\le k(i)\le nt/v<n/2`$. Thus the minimizers are nonzero and $k(i)$ is nonincreasing by [nesting and consecutive shifts](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Take the last $`w<n`$ there with $k(w)=k(w+1)=D$. It exists and $n-w\le D$ since $k(n)\ge1$. At $w$ we have all fitting multiples of a primitive integer polynomial $G$ of degree $D$, with nonzero endpoints. Its log measure is at most $v$ by Jensen and comparison with the empty lattice. Thus it is monic up to sign and has unit constant coefficient. Normalize the sign. It vanishes at $x$, so the [order argument in the lift](a-summable-comparison-on-a-single-prime-cycle.md#identifying-the-minima) gives a nontorsion root.

Write $`f_G(u)`$ for log covolume of the first $u$ shifts and $`E_G(u)=f_G(u)-uh`$. Then

~~~math
  E_G(w-D)\le nt-vD-(w-D)h\le Y-(v-2h)D .
~~~

In fact $h\le(nt-vD)/(n-2D)\le t$ since $`2t<v`$. Hence $v-2h\ge v-0.34>0$ and $D\ll Y$. Also $w-D\ge n(1-0.34/v)$. By concavity of $`E_G`$ starting from zero, $`E_G(n)\ll Y`$.

For fixed integer $K\ge1$ we have $`E_G(2^K n)\ll(1+K)Y`$ with constant independent of $K$. First enlarge $n$ by a sufficiently large absolute factor so the [width comparison (7)–(8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) applies, paying a constant by concavity. From this width the ratio of logarithms is $O(1+K)$, and $D\ll Y$. Monotonicity covers smaller targets. The fitting shifts of $G$ at a nontorsion root now give

~~~math
       b_{j+K}\le h+O\big((1+K)2^{-K}Y/n\big).
~~~

Fix $K$ with the error at most $Y/(2n)$. This proves (4).

For fixed integer $b\ge1$ we have

~~~math
     \ln |b A_n|\le nh+O_b(Y),\qquad \ln|63 A_{2n}|\ge C_{2n}.         \tag{5}
~~~

For the upper bound pack unit cells at the integer remainders modulo $G$ in the zonotope dilated by $b+1$, using the [recurrence estimate (7)–(9)](../2026-12-19/the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space) or the [Poisson density estimate (1)](the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width). The lower bound is the [bounded second moment construction (3)](a-lower-bound-for-the-doubling-loss-with-63-digits.md#a-large-fiber-at-the-double-length), which applies to every input. Likewise $`6S_n\ge\ln|63 A_n|\ge nt`$ by writing the digits in six bits, and (5) gives $`S_n\asymp nt`$.

## Two elementary inclusions

For all $0\le s\le n/4$ we have

~~~math
  2S_{n-s}-S_{2n}\le\ln|I_s|\le L\le\ln|rU_s|
       \le 2\ln |(2r+b)A_{n+s}|-\ln|b A_{2n}| \qquad(b\ge1).         \tag{6}
~~~

Indeed $`x^s A_{n-s}\subseteq x^i A_n`$ for $0\le i\le s$. For $`P=x^s A_{n-s}`$ the sum $P+x^nP$ lies in $`A_{2n}`$. In any fiber of the addition map from $P^2$ subtract a fixed pair in the fiber. The first coordinate of the difference belongs to $`I_s`$ and determines the pair. Take the largest fiber.

For the last inequality each $`y\in rU_s`$ belongs to $`r(A_{n+s}-A_{n+s})`$ and so does $-x^{-n}y$. Add the pair $(y,-x^{-n}y)$ to one fixed pair from $`(bA_n)^2`$ for each value of the shifted sum in $`bA_{2n}`$. The result determines the shifted sum, hence the fixed pair and $y$. In each coordinate the set of possible results lies in a translate of $`(2r+b)A_{n+s}`$ by symmetry of a binary cube about its center.

At $s=0,r=1,b=63$, (5)–(6) give

~~~math
            L\le 2nh-C_{2n}+O(Y)\le 2nt\,a_j+O(Y).                   \tag{7}
~~~

If $`b_j`$ has positive limit, (4) and telescoping give $`\sum_j (L+Y)/(nt)<\infty`$. Then (1) gives bounded $r$ and $s=O(L)$, so (6) at $b=63$ and $`|(2r+63) A_{n+s}|\le |(2r+63) A_n|(2r+64)^s`$ give $`\sum_j\ln|rU_s|/(nt)<\infty`$. Also $`0\le2S_n-S_{2n}\le L`$ by (6) and concatenation. This proves (2) and all boundedness claims in this case.

## The size at small rates

Suppose now $`b_j\to0`$. Use $\ell=\ln(1/t)$. The [degree and drop estimates (5)–(7)](a-summable-comparison-on-a-single-prime-cycle.md#the-same-polynomial-at-three-widths) give, for some absolute $\delta>0$,

~~~math
        D\ell\ll t^\delta Y,\qquad f_G(n)\le nt,\qquad Y\ll nt\,a_j .
                                                                         \tag{8}
~~~

They apply to the polynomial extracted in the prime kernel, as detailed in [the two nested polynomials (4)–(5)](which-factors-can-change-the-doubling-loss.md#the-two-nested-polynomials). In particular $Y\to\infty$. For any width $m\ge D$, let $`V_m`$ be the volume of the orthogonal projection of $[-1/2,1/2]^m$ off the fitting shifts of $G$, taken modulo the projection of $`\Lambda_m`$. Use volume on a fundamental domain. By the [support lower bound (2)](a-support-lower-bound-at-the-minimum.md#the-projected-volume-and-a-summable-error) and [cell packing (5)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept), for some absolute $\gamma>0$,

~~~math
 \begin{aligned}
       S_n&\ge nt+\ln V_n-O(t^\gamma Y),
       \\ \ln|b A_m|&\le f_G(m-D)+\ln V_m+D\ln(b+1) \qquad(b\ge1).
 \end{aligned}                                                        \tag{9}
~~~

The second line uses the dilation by $b+1$ on the quotient. In particular $`\ln|63 A_n|-S_n\ll t^\gamma Y`$ after decreasing $\gamma$ if necessary. At twice the width $`S_{2n}\le\ln|63 A_{2n}|`$. The [large fiber estimate (2)](a-lower-bound-for-the-doubling-loss-with-63-digits.md#a-large-fiber-at-the-double-length) now yields

~~~math
     L\ge 2S_n-S_{2n}\ge 2nt\,a_j-O(t^\gamma Y+D),                    \tag{10}
~~~

since $k(2n)\le k(n)\le D$ by nesting. Thus $`Y\ll L\asymp nt\,a_j`$ by (7)–(8). Taking $s=0,r=1,b=1$ in (6) and using (9) gives $`0\le L-(2S_n-S_{2n})\ll t^\gamma Y`$.

## Earlier widths with the same projection

We need the following quantitative estimate at $3n/4\le m\le n$, with $u=n-m$,

~~~math
         k(m)\ell\ll t^{\delta_1}Y+ut                                 \tag{11}
~~~

for an absolute $`\delta_1>0`$. If $m\ge w$, (8) suffices. Otherwise take the last $`w'<m`$ with equal codimensions $d$ at $w',w'+1$ in $[m/2,m]$, and call the associated polynomial $F$. This pair exists since throughout that interval the codimensions are at most $nt/v=o(n)$ and nonincreasing. We have $k(m)\le d$, $m-w'\le d$ and $G\mid F$ by nesting into width $w$. Normalize $F$ as before. Thus $`H_F=\ln M(F)\ge h`$. Concavity and $`f_F(w'-d)\le nt-vd`$ give

~~~math
      H_F\ll t,\quad f_F(n)\le nt-vd+O(t(u+d)),
      \qquad E_F(n)\le Y'+O(tu),\qquad Y'=n(t-H_F)\le Y .
~~~

Also $`d\ell\ll E_F(n)`$ by using $\lfloor t^{-1/2}\rfloor$ disjoint blocks of $d$ powers as [in the proof at a minimizing polynomial](a-summable-degree-cost-at-the-minimum-shift-determinant.md#at-a-minimizing-polynomial), since $d\ll nt$.

Here are details on the allowed error in applying the [degree comparison](a-summable-degree-cost-at-the-minimum-shift-determinant.md#a-comparison-allowing-errors). If $d\ell\ll tu$ there is nothing to prove. More precisely, argue along any putative sequence on which $`d\ell/(t^{\delta_1}Y+tu)\to\infty`$, with $`\delta_1\le0.01`$ to be fixed below. Then $tu=o(d\ell)$, $Y'\gg d\ell$ and $d\ell\ge t^{0.01}Y'$. Every monic unit polynomial $P$ of degree at most $d$ with a nontorsion root satisfies $`E_P(n)\ge n(t-H_P)-vd`$ by a global trial. The errors in the two comparisons are therefore $O(d+tu)=o(d\ell)$.

The [injectivity proof](injectivity-at-power-sized-primes-for-global-minima.md#the-powered-layers) still applies to $F$ with size $Y'$. In the layer sum the error per layer is $o(Y')$. In the case $Y'=o(nt)$ the centered polynomial still contradicts the lower bound $nt/2-o(Y')$. In the positive limiting fraction case the final comparison reads $d\ell\ll d+tu+t^{1/8}Y'=o(d\ell)$. These are all the uses of the initial errors in that proof. In the subsequent global forward cut take initial relative error $O((d+tu)/Y')$. The [degree comparison (3) and the residual degree bound](a-summable-degree-cost-at-the-minimum-shift-determinant.md#a-comparison-allowing-errors) then give

~~~math
              d\ell\ll d+tu+(t^\kappa+t^{0.03})Y'
~~~

with the same absolute $\kappa>0$ as there. Taking $`\delta_1=\min(\delta,0.01,\kappa)`$ contradicts the choice of sequence. This proves (11).

The proof of the [support lower bound](a-support-lower-bound-at-the-minimum.md#a-recurrence-before-the-suffix) now gives, uniformly in this range,

~~~math
               S_m\ge C_m+\ln V_m-O(t^{\gamma_1}Y+ut)               \tag{12}
~~~

for an absolute $`\gamma_1>0`$. We specify the changes because $G$ need not describe the minimizing lattice at $m$.

* Keep the early minimization among multiples of $G$, the two auxiliary lengths $\lceil Yt^{-1/4}\rceil,\lceil Yt^{-1/2}\rceil$, and the parameters $t,\ell,Y$. Both lengths are $o(m)$. The shift trial for $G$ there still costs $O(Y)$ since $`E_G(n)\le Y`$. The resulting early recurrence $Q$ is divisible by $G$ and has degree $`d_Q\ll Y/\ell`$.
* Every fitting shift of $Q$ at $m$ belongs to the greatest-rank minimizer at $m$. Indeed intersect the translated early minimizing lattice with the final one and use their sum in the larger kernel. The intersection is an admissible early trial. The covolume inequality for intersection and sum and the larger final penalty force the inclusion. All shifts are obtained by translating the early block.
* In the [entropy comparison (12)–(13)](a-support-lower-bound-at-the-minimum.md#entropy-before-reduction-to-the-reading) the determinant of the final lattice now has logarithm $`C_m-vk(m)`$. The error there is $O(t^{1/128}Y+k(m)\ell)$. The addition of the projected volume uses just $G\mid Q$, with error $`O(D\ell+D\ln(d_Q/D))\ll t^{\delta/2}Y`$ by (8). Apply (11), decreasing $`\gamma_1`$ if needed.

## The whole window

Uniformly for $3n/4\le i\le j'\le5n/4$ the [relative volume comparison (22)–(23)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) gives

~~~math
             \ln V_{j'}-\ln V_i
               \le C D(1+\ln(1+Y/D))\le C' t^{\delta/2}Y .                \tag{13}
~~~

Indeed $`E_G(2n)\le2Y`$ by concavity. The radial term there increases by at most $(D/2)\ln(j'/i)$, and the ordinary volume ratio bounds the quotient volume ratio up to $4^D$. The packing proof of that comparison applies to the modular kernel since padding sends earlier relations to later ones. The last inequality follows from $D\ln(1+Y/D)\ll\sqrt{DY}$.

For $0\le s\le n/4$, combine (9), (12), (13) and $`C_{n-s}\ge nt-st`$. In the forward direction use $`f_G(n+s-D)\le nt+st`$ by concavity from zero. For some absolute $`\gamma_2>0`$ we obtain

~~~math
 \begin{aligned}
       S_n-S_{n-s}&\le st+O(t^{\gamma_2}Y),
       \\ \ln |(2r+1)A_{n+s}|-S_n
          &\le st+D\ln(2r+2)+O(t^{\gamma_2}Y).
 \end{aligned}                                                        \tag{14}
~~~

In particular even before choosing the parameters of the window we have

~~~math
  \boxed{\displaystyle
     \ln\frac{|rU_s|}{|I_s|}
           \le 4st+2D\ln(2r+2)+O(t^{\gamma_2}Y)}                     \tag{15}
~~~

by (6) with $b=1$. Choose $`0<\rho<\min(\gamma_2,\delta/2,1/2)`$ in (1). Then $st\le t^\rho L$, $D\ln(2r+2)\ll t^{\delta-\rho}Y$, and $Lt^{\rho-1}=O(nt^\rho)=o(n)$. Since $L\gg Y\to\infty$, we have $s/L\to\infty$. This proves (3) after taking $\eta\le\min(\rho,\gamma,\delta-\rho)$.

Finally in this regime the summands of (2) are $`O(t^{\eta-\eta'}a_j)`$. Decrease $\eta$ below one. These terms are summable by integrating $u^{\eta-\eta'-1}$ over $`[b_{j+1},b_j]`$. Since $`S_n\asymp nt`$ and $`\sum_j a_j`$ diverges when $`b_j\to0`$, (3) proves divergence of all three intersection series in that case. Nonnegativity and monotone convergence give the Abel statements.
