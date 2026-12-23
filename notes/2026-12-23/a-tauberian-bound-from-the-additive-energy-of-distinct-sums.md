# A Tauberian bound from the additive energy of distinct sums

The probability that three independent readings give a fourth reading in the support can be used to penalize high degree. This gives an ordinary limit for a sequence of finite maxima. Its generating function is smooth up to the unit circle. We determine both logarithmic envelopes of its coefficients in terms of the least log measures through each degree, and give a sufficient estimate at powers of two for a positive gap.

## One finite statistic

At an $n$-bit prime $p$, take $x$ of order at least $n$, and form

~~~math
     A=\sum_{j=0}^{n-1}\{0,x^j\},\qquad S=\ln |A|,\qquad
     E(A)=\Pr(a+b-c\in A)
           =\frac{\#\{(a,b,c,d)\in A^4:a+b=c+d\}}{|A|^3}.
~~~

Here $a,b,c$ are independent and uniform on the **distinct sums**. Put $\tau=10^{-5}$ and for each integer $k\ge0$ define

~~~math
    M_{n,k}=\max\left(\{e^{-\tau k}\}
       \cup\{ E(A)|A|^{-k/n}:p,x\ \text{as above}\}\right).
~~~

The floor clips all rates above $\tau$. The limit $`M_k=\lim_{n\to\infty}M_{n,k}`$ exists and equals its Abel average in $n$. Write $`F_k=-\ln M_k`$ and

~~~math
      h(D)=\min\left(\{\tau\}\cup
        \{\ln M(\theta):\theta\text{ a nontorsion algebraic unit},
                                      \ \deg\theta\le D\}\right).
~~~

Here $M(\theta)$ is Mahler measure. For an absolute $C$ and all sufficiently large $k$,

~~~math
 \boxed{\displaystyle
       h(Ck)\le \frac{F_k}{k}\le
          h\left(\frac{k}{(\ln k)^4}\right)
                              +\frac1{(\ln k)^4}.}       \tag{1}
~~~

More precisely, for $L(t)=(\ln\ln t/\ln t)^3$,

~~~math
 \boxed{\displaystyle
    \liminf_{k\to\infty}\frac{F_k}{kL(k)}
       =\liminf_{D\to\infty}\frac{h(D)}{L(D)},\qquad
    \limsup_{k\to\infty}\frac{F_k}{kL(k)}
       =\limsup_{D\to\infty}\frac{h(D)}{L(D)}.}                       \tag{2}
~~~

This holds also on restricting $k$ to powers of two. No regularity of the sequence of minimizing degrees is assumed. In particular

~~~math
         M_k\le\exp\big(-(9/4-o(1)) k L(k)\big),                     \tag{3}
~~~

by the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution). Indeed along subsequences with $h(D)\to0$ the minimizing degree tends to infinity, and $L$ is eventually decreasing. On other subsequences bounded away from zero the quotient tends to infinity.

## Positive energy forces a finite list

Suppose $S\le\tau n$ and $E(A)\ge\delta>0$ at arbitrarily large widths. By [Reiher and Schoen, Theorem 1.2](https://arxiv.org/pdf/2308.10245#page=2) there exists $B\subseteq A$ with

~~~math
          |B|\ge(3/4)\sqrt\delta\,|A|,\qquad
                          |B-B|\ll\delta^{-4}|B|.
~~~

Then $`|B+B|\ll\delta^{-8}|B|`$ by the [minimizing-subset argument](../2026-12-18/the-products-of-conjugates-and-a-square-root-rank-bound-for-every-mask.md#additive-energy-of-a-transitive-integral-orbit). The [degree estimate from flipping positions](a-finite-list-from-small-doubling-on-a-fraction-of-the-subset-sums.md#a-degree-bound-for-a-small-part-of-one-row) shows that for all sufficiently large such inputs the binary partition lifts to a nontorsion algebraic unit $\theta$ with

~~~math
         d=\deg\theta\ll\ln(2/\delta),\qquad
         H=\ln M(\theta)\le S/n\le\tau .
~~~

The entire energy lifts as well, since a nonzero difference of two double sums has absolute norm at most $`(2n)^d e^{nH}<p`$ for large $n$. Only finitely many minimal polynomials occur for fixed $\delta$, by the coefficient bound $e^\tau 2^d$.

## The limiting probability at one unit

Fix such a unit with $H\le\tau$. Write $`A'_n`$ for its binary readings. In the real embedding space of dimension $d$, use the normalized coordinates $`U_n`$ of the [volume limit](a-volume-limit-for-binary-sums-with-neutral-conjugates.md#the-counting-theorem). Set

~~~math
        \Omega=E_-\times K\times E_+ ,
~~~

with the contracting endpoint set, neutral body and reversed expanding endpoint set of that theorem. Omit $K$ in the [hyperbolic case](../2026-12-20/thickness-and-full-density-for-hyperbolic-units.md#statements). Then

~~~math
   E(A'_n)\longrightarrow
       e_\theta=\frac{1}{|\Omega|^3}
             \int_{\mathbb R^d}(1_\Omega*1_\Omega)^2\,dv.             \tag{4}
~~~

Here all volumes use ordinary Lebesgue measure. To justify the additive equality in the limit, take half-open fundamental parallelepipeds of $`U_n\mathbb Z[\theta]`$ of volume $`v_n`$ with diameter tending to zero. Multiply the power basis by $\theta^{\lfloor n/2\rfloor}$ before applying $`U_n`$. The union of cells based at $`U_n A'_n`$ converges to $\Omega$ in volume of symmetric difference. In the hyperbolic case this follows from the cited count and containment of the centers in the compact product. In particular $`v_n|A'_n|\to|\Omega|>0`$.

For a direct proof take a continuous compactly supported $0\le f\le1$ approximating $`1_\Omega`$ in $L^1$, supported in a fixed bounded neighborhood. On the lattice the $`v_n`$-weighted sum of absolute differences of $f$ and the indicator of $`U_n A'_n`$ is at most $`\|f-1_\Omega\|_1+o(1)`$ by the cell convergence. In the triple sum at $a,b,c,a+b-c$ with weight $`v_n^3`$, replacing any one factor costs at most a constant times this error. Indeed any three of the four lattice coordinates determine the fourth, and each remaining bounded support has bounded weighted count. For the continuous product convergence of the Riemann sums is immediate. The same replacement estimate works for integrals. Letting the approximation error decrease to zero proves (4).

With $b$ neutral conjugates, we have the dimension bounds

~~~math
 \boxed{\displaystyle
       c_1 d\le w_\theta:=-\ln e_\theta
         \le d\ln 2+(d-b)\ln\frac1{1-8(3H)^{1/3}}\lt d,\qquad
              c_1=\ln(3\sqrt3/4).}                                     \tag{5}
~~~

For the first inequality apply [Beckner's sharp convolution inequality](https://doi.org/10.1073/pnas.72.2.638) with exponents $4/3,4/3,2$. Squaring gives $`e_\theta\le (4/(3\sqrt3))^d`$. For the other direction Cauchy–Schwarz gives $`e_\theta\ge|\Omega|/|\Omega+\Omega|`$. The neutral body is convex. Each endpoint set contains a translate of $1-8(3H)^{1/3}$ times its convex hull, as proved next. Thus the volume ratio is bounded below by $2^{-d}(1-8(3H)^{1/3})^{d-b}$. Here $(3H)^{1/3}\le1/32$ and $`\ln(8/3)<1`$.

### Rounding close to the full endpoint body

We give the parameter choice for [triangular rounding](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#one-rounding-step). Write $a=(3H)^{1/3}$ and let $`A_0`$ be any finite lower triangular matrix with ones on its diagonal and squared norm at most $a^3$ below each diagonal entry. Put

~~~math
    P_i=2a\left(a^{-3} A_0 A_0^{\mathsf T}
                       +\sum_{j>i}e_j e_j^{\mathsf T}\right).
~~~

Use the same Dirichlet matrix bound on open convex sets as in the linked proof. The initial set $`A_0(-4/a,4/a)^N`$ admits $`P_N`$ by the product cosine test, since $(\pi a/8)^2\le a^2/2$. At each step $`q=e_i^{\mathsf T}P_i^{-1}e_i\le a^2`$ by writing $`e_i=A_0 e_i-\sum_{j>i}(A_0)_{ji}e_j`$ in the displayed columns. The squared coefficient cost is at most $(a^3+a^3)/(2a)$.

On $[-3,3]$ take the even profile equal to one through radius $3-a$, then linear to zero, normalized to give $g$ with $\int g^2=1$. Thus
$\int(g')^2\le1/(2a)$ by the length of the plateau,
$`\int|s|g^2\ge(3-a)/2`$ and $\int s^2g^2\le3$. For the last bound the even decreasing density is a mixture of uniforms on centered subintervals of $[-3,3]$. The [translated-fiber estimate](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#a-lift-and-the-energy-gained-by-translation) therefore gives the horizontal energy bound with $`P_i+2a e_i e_i^{\mathsf T}=P_{i-1}`$. The [height estimate](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#height-retained-by-rearrangement) gives mean absolute height at least
$(3-a)/2-3\sqrt q>3/2-4a$.

The [section selection](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#selecting-the-section) at $3/2-4a$ now gives a symmetric convex set admitting $`P_{i-1}`$. Its clipped intervals have length greater than $3-8a$, which stays above two after translation by at most $1-8a$ along $`e_i`$ and clipping again. Such intervals contain $1$ or $-1$. Hence the reserved interval at this step is $`[-(1-8a),1-8a]e_i`$. Applying the steps backwards rounds every input in that coordinate range to signs with inverse error bounded by $4/a$ in maximum norm.

For either endpoint contraction $T$, the [power-series construction](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#from-a-finite-matrix-to-an-infinite-expansion) has squared column tail $`|\det T|^{-2}-1=e^{2H}-1\le a^3`$. Its diagonal subsequence argument needs only a finite inverse error bound independent of length. This proves the claimed inclusion after translating signs to bits. Indeed the infinite sum of segments is the convex hull of the sign series by finite truncation and compactness.

## Ordinary convergence before the Abel average

The finite maxima satisfy

~~~math
         \boxed{\displaystyle
       -\ln\lim_{n\to\infty} M_{n,k}
          =\min\left(\{\tau k\}\cup
                    \{kH+w_\theta:0\lt H\le\tau\}\right).}           \tag{6}
~~~

The units in the minimum are nontorsion. At fixed $k$ the only ones needed have $`d\le\tau k/c_1`$ by (5). Each has an [eligible reduction](../2026-12-21/recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction) at every sufficiently large bit length, even with order in $(\sqrt p,(p-1)/2]$. The norm bound above preserves its energy and support. Use (4) and $`n^{-1}\ln|A'_n|\to H`$ to obtain the lower bound on the limit inferior of $`M_{n,k}`$. For the upper limit, a maximizer beating the floor has $`S<\tau n`$ and $E(A)\ge e^{-\tau k}$. The finite list result allows passage to a constant minimal polynomial along a further subsequence. This gives the other bound by (4). When the floor wins there is nothing to prove.

Thus the same limit holds in the smaller order interval, and in either window

~~~math
              M_k=\lim_{v\uparrow1}(1-v)
                          \sum_{n\ge2}M_{n,k}v^{n-2}.
~~~

This Abelian implication follows by splitting off a fixed initial segment. The stronger input in (6) is the convergence along all widths.

## Recovering the degree dependence

In (6) take $`C>\tau/c_1`$ to get the lower bound of (1). For the upper bound use a unit minimizing through degree $\lfloor k/(\ln k)^4\rfloor$ if this beats the clip. Its contribution $`w_\theta/k`$ is at most $1/(\ln k)^4$ by (5). This proves (1).

To see (2), take $k=2^j$ or all integers. Along either sequence the arguments $Ck$ and $k/(\ln k)^4$ eventually increase to infinity with successive ratios bounded. Each has $L$-value asymptotic to $L(k)$. Between any two consecutive arguments the monotonicity of $h$ traps its value between the two endpoint values, while $L$ varies by a factor $1+o(1)$. Thus the two bounds in (1), divided by $L(k)$, have the same lower and upper limits respectively as $h(D)/L(D)$. This proves both equalities.

## A dyadic criterion for the positive gap

Put $`\mathcal M(z)=\sum_{k\ge0}M_k z^k`$. By (3) all of its derivatives converge absolutely on the closed unit disk. The function $`F_k`$ is concave as the minimum of affine functions of $k$. From (1) and monotonicity of the first differences,

~~~math
   \ln\mathop{\mathrm{rad}}(\mathcal M)
      =\lim_{k\to\infty}\frac{F_k}k
      =\lim_{k\to\infty}(F_{k+1}-F_k)
      =\inf_D h(D)=:h_* .                                            \tag{7}
~~~

Here $`\mathop{\mathrm{rad}}`$ denotes radius of convergence. By the [fixed-unit criterion](counting-zeros-of-a-polynomial-of-two-row-ratios.md#a-zero-count-with-an-integer-limit), uniform exponential growth in the prime cycles is equivalent to $`h_*>0`$.

One can test this on a **single logarithmic difference** of the coefficients at consecutive dyadic scales. Define

~~~math
        D_k=2F_k-F_{2k}=\ln(M_{2k}/M_k^2)\ge0.
~~~

Then

~~~math
  \boxed{\displaystyle
      h_*=0\quad\Longrightarrow\quad
      \limsup_{\substack{k\to\infty\\ k=2^j}}
       \frac{(\ln k)^4}{k(\ln\ln k)^3}\,D_k\ \ge\ \frac{27}{2}\ln2 .} \tag{8}
~~~

Indeed, telescoping gives the exact nonnegative tail identity

~~~math
            \frac{F_{2^j}}{2^j}-h_*
                =\sum_{i\ge j}\frac{D_{2^i}}{2^{i+1}} .
~~~

If the limsup were below the stated constant, bound it eventually by a strictly smaller $a$. The right side is then at most

~~~math
      \frac a2\sum_{i\ge j}\frac{(\ln(i\ln2))^3}{(i\ln2)^4}
                 \sim\frac{a}{6\ln2}\,L(2^j)
~~~

for positive $a$, by integral comparison. This contradicts (3) when $`h_*=0`$. In particular a bound $`D_k=O(k/(\ln k)^4)`$ along the powers of two would suffice.

The same calculation tests the energy alone at an optimizer. If a unit attains (6) at $2k$, use it also as a candidate at $k$ to get $`D_k\le w_\theta`$. If the floor attains the minimum at $2k$, then $`D_k=0`$. Thus under failure the log inverse energy of **every** optimizing choice must reach the scale in (8) infinitely often. Moreover $H\to0$ for these minimizers under failure by (7). Thus (5) and (8) imply, for any choice of minimizing degrees $`d_{2k}`$ in (6),

~~~math
           \limsup_{\substack{k\to\infty\\ k=2^j}}
            \frac{(\ln k)^4}{k(\ln\ln k)^3}\,d_{2k}\ \ge\ 27/2
                       \qquad(h_*=0).
~~~

The upper estimate needed to exclude this remains open.

## Testing the energy at a single finite width

The necessary large values occur in **every sufficiently wide prime window** under failure, using only a finite range of indices at a time. Put $`F_{n,k}=-\ln M_{n,k}`$ and $`D_{n,k}=2F_{n,k}-F_{n,2k}`$. Fix any $`a<(27/2)\ln2`$ and any $K\ge4$. If uniform growth fails, then at every sufficiently large $n$ there is a power of two with

~~~math
  K\le k,\quad 2k\le n/(\ln n)^8,\qquad
  D_{n,k}> a\,\frac{k(\ln\ln k)^3}{(\ln k)^4}.                         \tag{9}
~~~

Indeed take a fixed dyadic $k\ge K$ giving the strict inequality in (8) with threshold $a$, then use ordinary convergence at $k,2k$. The upper cutoff in (9) could be replaced by any function tending to infinity.

In this particular range there is also a uniform conclusion about **every** maximizing input at $2k$ in (9), for fixed $a>0$. It must beat the floor and satisfy

~~~math
    D_{n,k}\le-\ln E(A)\le 2\tau k,\qquad
    d\ll 1-\ln E(A),\qquad
    -\ln E(A)\ll d\ln(2d).
~~~

The first two inequalities on energy follow by testing the same input at $k$ and by the floor at $2k$. The degree estimate follows from the same small-doubling subset argument, since its two log losses are $O(1+k)$ within the range (2) of the [degree theorem](a-finite-list-from-small-doubling-on-a-fraction-of-the-subset-sums.md#a-degree-bound-for-a-small-part-of-one-row). The norm bound transfers the entire energy even at this growing degree since $d\ln(2n)=o(n)$. For the last inequality use $`E(A)\ge |A|/|A+A|`$. The [uniform binary count (1)](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums) bounds the log numerator below by $nH+b\ln n-O(d\ln(2d))$. Its upper bound holds for the denominator with the same error order, since geometric summation and norm packing just double each radius, costing $O(d)$ in the logarithm. No uniform convergence rate for (4) is needed.

Consequently it suffices at infinitely many widths to bound the log inverse energy of **one** maximizer at each $2k$ in the indicated range by the right side of (9), taking cost zero when the floor wins. The remaining question is an upper bound on those costs. Smoothness of $\mathcal M$ at one alone does not supply it.

## Derivatives at one and polynomial recurrences

Define the positive Taylor coefficients at the boundary by left derivatives,

~~~math
        A_j=\frac{\mathcal M^{(j)}(1)}{j!}
              =\sum_{k\ge j}\binom{k}{j}M_k,\qquad
        b_j=\ln(1+A_j/A_{j+1}).
~~~

These are defined whether or not there is a convergent Taylor expansion there. We have

~~~math
 \boxed{\begin{aligned}
       &b_j\downarrow h_* ,
       \\ &h(C j(\ln j)^5)-o((\ln j)^{-4})\le b_j\le F_j/j
                       \qquad(j\text{ large})
 \end{aligned}}                                                       \tag{10}
~~~

for an absolute $C$. Thus (2) holds with $`b_j`$ in place of $`F_j/j`$ as well. In particular

~~~math
             \frac{A_{j+1}}{A_j}
                \le(4/9+o(1))\left(\frac{\ln j}{\ln\ln j}\right)^3.   \tag{11}
~~~

To prove this, use the probability weights on $k\ge j$ proportional to $`\binom{k+1}{j+1}M_k`$. By Pascal's identity their total before normalization is $`A_j+A_{j+1}`$. The weighted mean of $`M_{k+1}/M_k`$ is exactly $`e^{-b_j}`$. The ratios being averaged increase by concavity of $F$. Passing to $j+1$ reweights by the increasing factor $(k-j)/(j+2)$, so the mean increases by nonnegative covariance. Also each ratio is at least $`\exp(-F_j/j)`$ for $j>0$, by $`F_0=0`$ and concavity. This proves the upper bound and, by (7), the limit.

For the reverse bound, an optimizer at $k+1$ has slope at least $`h(C_0(k+1))`$ by (5) and (6), including the floor. Testing that same line at $k$ gives

~~~math
                  F_{k+1}-F_k\ge h(C_0(k+1)).
~~~

In the weighted mean we may discard $k>j(\ln j)^5$ at a cost $o((\ln j)^{-4})$. Indeed (3) bounds $`M_k`$ by $\exp(-c k/(\ln k)^3)$. Above that cutoff $(j+1)\ln(k+1)\le c k/(2(\ln k)^3)$ for large $j$, by monotonicity of $k/(\ln k)^4$ there. The unnormalized tail is at most a constant times $\exp(-c' j(\ln j)^2)$ by extracting half the exponent and summing the rest. The normalizer is at least $`M_j\ge e^{-\tau j}`$. On the remaining range use monotonicity of $h$ and enlarge $C$. Taking negative logarithms costs a bounded factor since the mean is at least $e^{-\tau}$. This proves (10). The same argument with bounded successive ratios used after (6) gives the two envelopes. The degree lower bound and $e^u-1\ge u$ give (11).

**Consequence.** If uniform growth fails, for every fixed list of complex polynomials $`P_0,\ldots,P_r`$, not all zero, let $s$ be the largest index among those of maximum polynomial degree. Then

~~~math
       \boxed{\displaystyle
           \sum_{i=0}^r P_i(j)A_{j+i}
                           \ \sim\ P_s(j) A_{j+s}.}                  \tag{12}
~~~

Indeed in that case $`A_{j+1}/A_j\to\infty`$ by (10), while the same ratios are $j^{o(1)}$ by (11). For terms of lower polynomial degree the extra factor $O(1/j)$ wins against any fixed product of successive ratios. For terms of equal degree the smaller index gives a vanishing ratio.

Thus even cancellation to little-o of the largest term along an unbounded subsequence for one such list would prove the gap. In particular a nonzero polynomial-coefficient linear differential equation for $\mathcal M$ would suffice. Differentiating and passing to the boundary gives the corresponding formal equation on $`\sum_j A_j t^j`$ at $t=z-1$. The coefficient relations for large indices are nontrivial polynomial recurrences. Indeed each term $t^a(d/dt)^b$ gives shift $b-a$ with a polynomial of degree $b$ in the coefficient index, so the top degree at any occupied shift survives. Reindex to make all shifts nonnegative.

The same obstruction holds for a local linear differential equation with **analytic coefficients at one**, even with an analytic right side. To see this under failure, put $`T(t)=\sum_j A_j t^j`$ formally. For a nonzero analytic germ $`g(t)=g_v t^v+\cdots`$ and any fixed $b\ge0$,

~~~math
        [t^j]g(t)T^{(b)}(t)\sim g_v j^b A_{j+b-v}.
~~~

Indeed the coefficients of $T^{(b)}$ have successive ratios tending to infinity, and the coefficients of $g$ are at most exponential. Beyond a fixed starting index the inverse ratios of the derivative coefficients can be bounded by any fixed small geometric factor. This dominates the convolution tail, whose individual normalized terms after the first tend to zero. The finitely many initial derivative coefficients contribute at most exponentially, also negligible. In a finite linear combination the largest derivative order now dominates by (11), even allowing the fixed shifts from vanishing coefficients. Its coefficients grow faster than every exponential, inconsistent with an analytic right side. The [nonlinear extension](analytic-differential-equations-at-the-abel-boundary.md) rules out analytic relations among any finite list of derivatives under failure, even at several powers of the argument. Existence of a relation giving the cancellation required by (12) remains open.

## A recurrence on the original coefficients

There is also an obstruction directly on $`M_k`$, without taking derivatives or summing an infinite tail. Let $`P_i`$ be as above, let $`D=\max_i\deg P_i`$, and set

~~~math
        Q(z)=\sum_{i=0}^r ([X^D]P_i(X))z^i,\qquad
        t=\mathop{\mathrm{ord}}_{z=1}Q,\qquad
        u_k=F_{k+1}-F_k .
~~~

In the absence of a gap the number of indices $1\le k\le N$ at which

~~~math
       \left|\sum_{i=0}^r P_i(k)M_{k+i}\right|
             <\tfrac12 k^D M_k |Q(e^{-u_k})|                         \tag{13}
~~~

is at most

~~~math
           O_P\left(
           \begin{cases}
              1 & t=0,
              \\ 1+\ln\ln N & t=1,
              \\ L(N)^{1-t} & t\ge2
           \end{cases}\right)
                    \qquad(N\to\infty).                               \tag{14}
~~~

The same bound counts exact zeros, since $`u_k`$ decreases to zero through positive values under failure and $Q$ is nonzero. To prove it use

~~~math
        \frac{\sum_i P_i(k)M_{k+i}}{k^D M_k}
                 = Q(e^{-u_k})+O_P(1/k+u_k-u_{k+r}).
~~~

Indeed the exponent for $`M_{k+i}/M_k`$ differs from $`-iu_k`$ by at most $`r(u_k-u_{k+r})`$. Since $`u_k\ge h(C_0(k+1))\gg L(k)`$, we have $`1/k=o(u_k^t)`$, and $`|Q(e^{-u_k})|\asymp_P u_k^t`$ eventually. Thus each sufficiently late occurrence of (13) forces

~~~math
        1\ll_P (u_k-u_{k+r})u_k^{-t}
                           \le\int_{u_{k+r}}^{u_k} v^{-t}\,dv.
~~~

The intervals of integration have overlap at most $r$ away from their endpoints. Integrating from $`u_{N+r}\gg L(N)`$ to $\tau$ proves (14), with the constant-polynomial case $r=0$ immediate. In particular any fixed such recurrence valid on a set of indices growing faster than the bound in (14) would settle the gap.
