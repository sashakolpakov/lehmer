# How much a small increase in collision entropy leaves unseen

Take the first $n$ terms $`y_i`$ of an automorphism orbit of a nonzero element of a finite abelian group. For independent fair bits on $I$ write $`X_I`$ for their weighted sum and $`I_0(I)=\Pr(X_I=X'_I)`$ with an independent copy. Write

~~~math
  A_j=\mathbb E_{|I|=j}(-\ln I_0(I)),\qquad
  v=\frac{A_{2h}-A_h}{h}
~~~

for uniform samples. For comparison with the whole list, let $`B_t(I)`$ be the minimum of $`\ln\det M+t(|I|-\mathop{\mathrm{rank}}M)`$ over sublattices of the integer relations on $I$. Determinants are covolumes, with $\det 0=1$. Put

~~~math
  u=\ln\sqrt2,\qquad B=B_u([0,n)),\quad b=B/n,\qquad \ell=\ln(1/b).
~~~

Let $k$ be the codimension of the largest-rank minimizer at $4b$ on the full list. For sufficiently small $b$, uniformly for $2\le h\le 5B$,

~~~math
 \boxed{\begin{aligned}
        k&\ll Bv,
        \\ c k\ell\ \le\ B-A_h
            &\ll B v\big(\ell+\ln^2(2/v)\big).
 \end{aligned}}                                                      \tag{1}
~~~

Use the continuous convention at zero. In particular $`A_h\le(1-\eta)B`$ forces $`v\gg_\eta 1/\ell`$ at fixed $`0<\eta<1`$. Indeed the right side divided by $B$ tends to zero if $v\ell\to0$. The result measures the increase after size $h$, without any hypothesis on the multiplicities already present there.

For the original subset count this gives a [bound on its excess over the sampled entropy](#consequence-for-the-original-subset-count). There are two steps. Conditioning on agreement of **two** words makes a rank test available with cost $hv$ alone. Then using two masks of unequal densities repeatedly bounds the expected active codimension by $O(Bv)$ plus an exponentially small error, uniformly through the deletion argument.

## Agreement of two words

Take a uniform $2h$-set $V$. At fixed $V$, take two independent fair bit words $X,Y$ conditioned on having the same sum. Here $X,Y$ denote the words. At any $h$-set $U\subset V$ the probability of a prescribed pair of restrictions is at most

~~~math
              2^{-2h}\frac{I_0(V\setminus U)}{I_0(V)}.
~~~

Indeed the difference of two independent sums on the complement has its greatest probability at zero by Cauchy–Schwarz. Thus the deficiency from $2h\ln2$ of the entropy on $U$ is at most the log ratio. Its mean over uniform $V,U$ is at most $hv$.

Recode the two words as a single vector $Z$ of $4h$ signs by $s\mapsto2s-1$. A uniform sample of $h$ signs uses at most $h$ sites. Complete these sites to a uniform $h$-set by random filling. Entropy deficiency relative to independent fair signs cannot increase under restriction, so the mean deficiency $D(V)$ on a uniform quarter of the signs satisfies

~~~math
                        \mathbb E_V D(V)\le hv.                       \tag{2}
~~~

Work inside any ambient set $J\supseteq V$. At any nonnegative threshold take a minimizing lattice on $J$ and let $\pi$ project orthogonally off its span. Write $`\iota_V`$ for extension to $J$, $`P=\pi\iota_V`$ and $`r=\mathop{\mathrm{rank}}P`$. Then

~~~math
                   r\ll D(V)+\mathop{\mathrm{tr}}(P^{\mathsf T}P).      \tag{3}
~~~

Here are the changes to the [rank argument (2), (7), (11)](the-real-linear-constraints-on-a-largest-binary-fiber.md#quadratic-tests-on-random-halves). Use $F=(P,-P)/2$ on the signs. It has rank $r$, norm at most one and squared Frobenius norm half that of $P$. The probability of seeing two specified signs in the quarter is $h(h-1)/(4h(4h-1))\ge1/28$. Thus the same quadratic test applies with changed absolute constants. Explicitly, for a positive contraction $Q$ of trace $s$, the exponential moment bound (3) there and this pair probability $a$ give

~~~math
 t a\big(\mathbb E Z^{\mathsf T}Q Z-s\big)\le D(V)+16t^2s
                              \qquad(|t|\le1/8).
~~~

Take fixed positive $t$ for $Q=F^{\mathsf T}F$. For the projection onto the row space of $F$ condition first on $FZ$, increasing the mean deficiency by at most $\mathsf H(FZ)$. The projected signs are then constant, with squared norm at most that of the conditional mean of all signs. Pinsker on the individual signs and observation probability $1/4$ bound this last norm squared in mean by $8(D(V)+\mathsf H(FZ))$. Taking fixed negative $t$ sufficiently close to zero gives

~~~math
      \mathbb E\|FZ\|^2\ll D(V)+\mathop{\mathrm{tr}}(P^{\mathsf T}P),
      \qquad r\ll D(V)+\mathsf H(FZ).
~~~

Now $FZ=P(X-Y)$ lies in the projected relation lattice intersected with the image of $P$. Every sublattice has covolume at least one by minimality. As in the [entropy estimate before (11)](the-real-linear-constraints-on-a-largest-binary-fiber.md#the-rank-term-at-the-original-small-threshold), comparison with weights $`\exp(-C\|z\|^2)`$ gives $`\mathsf H(FZ)\ll C\mathbb E\|FZ\|^2+r e^{-c C}`$. Fix $C$ sufficiently large to absorb the last term. This proves (3).

On the full list at $4b$, use the [trace comparison after (11)](the-real-linear-constraints-on-a-largest-binary-fiber.md#the-rank-term-at-the-original-small-threshold) with $`a_0=2h/n`$. It gives $`a_0 k/(8b+a_0)\le\mathbb E r\ll hv+a_0 k`$. Absorb the last term using $`a_0\le10b`$. This proves the first line of (1). Also the [projected entropy bound (12)](the-active-codimension-during-thinning-of-ordinary-powers.md#the-rank-term-at-the-remaining-scale) gives $`A_h\le B-\tfrac k2(\ell-O(1))`$, since collision entropy is at most Shannon entropy. In its covariance estimate $h/(4n)+2b$ is still $O(b)$ for $h\le5B$.

## Repeating the estimate at unequal densities

Retain sites independently with probability $q$ to make $`J_q`$. At threshold $t/2$ let $K(q)$ be the mean sum of the projection diagonals $`p_i`$ on active sites of $`J_q`$ and let $K^-(q)$ be the mean number of inactive sites. Active means some vector of the largest-rank minimizer uses the coordinate. Fix $`0<t\le t_0`$ with $`t_0`$ sufficiently small, and suppose $\lambda=qt/b$ is larger than a sufficiently large absolute constant. We claim

~~~math
                   \boxed{K(q)\ll B(v+e^{-c\lambda}).}              \tag{4}
~~~

Unlike the [first use of the two masks](the-peak-split-deficit-with-a-single-logarithm.md#inactivity-and-the-square-of-one-diagonal-entry), the next step keeps the active codimension on a slightly smaller mask on the right. Throughout this step $t$ stays fixed.

Write $q/2\le s\le q$ and $`0<\alpha\le1/2`$. Set $s'=(1-\alpha)s$ and require $s'\ge q/2$. Use forced masks of rates $\alpha s$ and $s'$ at site $i$, independently, with union coupled inside the forced rate-$`s`$ mask. On activity in the larger mask the square $`p_i^2`$ is at most the product of the two smaller values of $`\min(p_i,t)`$ by nesting and the active bound $`p_i\le t`$. On the first mask the mean of this minimum is $O(b/(\alpha s))$ by the [endpoint estimate (3)](the-peak-split-deficit-with-a-single-logarithm.md#inactivity-and-the-square-of-one-diagonal-entry). On the second its means summed over $i$ equal $(K(s')+tK^-(s'))/s'$. At all rates in this interval the [inactivity bound (4)](the-peak-split-deficit-with-a-single-logarithm.md#inactivity-and-the-square-of-one-diagonal-entry) gives $K^-(s)\ll ns e^{-c\lambda}$. Multiplying by $s$ and summing gives

~~~math
         \mathbb E\sum_{i\ {\rm active\ in}\ J_s}p_i^2
             \ll \frac{b}{\alpha s}\big(K(s')+B e^{-c\lambda}\big). \tag{5}
~~~

Here and below the positive absolute exponent can decrease to absorb factors of $\lambda$.

On $`\mathcal G=\{ns/2\le |J_s|\le 2ns\}`$ take a uniform $2h$-set $V$ inside $`J_s`$. It is uniform on the original list conditional on $\mathcal G$. Put $a=2h/(ns)$ and use $`\mathbb E_*`$ for expectation with the event indicator included. Let $`K_*`$ be the contribution from $\mathcal G$ to $K(s)$. Set to zero the columns of $P$ on inactive coordinates and take $Q$ to be the Gram matrix of the resulting columns. By (2)–(3) and the [trace calculation (6)–(7)](the-peak-split-deficit-with-a-single-logarithm.md#testing-the-projection-on-the-two-smaller-masks),

~~~math
 \begin{aligned}
      \mathbb E_*\mathop{\mathrm{rank}}Q
          &\ll hv+aK_*+aK^-(s),
      \\ \mathbb E_*\mathop{\mathrm{tr}} Q&\asymp aK_*,
      \\ \mathbb E_*\mathop{\mathrm{tr}}(Q^2)
          &\ll a^2 K_*+a\,\mathbb E\sum_{i\ {\rm active\ in}\ J_s}p_i^2 .
 \end{aligned}                                                       \tag{6}
~~~

In the last line we may first use the active bound $`p_i\le t`$, retaining the event indicator, to get $`O(a(a+t)K_*)`$. Thus Cauchy gives $`aK_*\ll(a+t)\mathbb E_*\mathop{\mathrm{rank}} Q`$. Since $a\le20t/\lambda$, absorption in the first line gives $`\mathbb E_*\mathop{\mathrm{rank}}Q\ll h(v+e^{-c\lambda})`$.

Put $x=v+e^{-c\lambda}$, decreasing $c$ enough for all the bounds. Use Cauchy again with (5)–(6) and $hb/(as)=B/2$. The result is

~~~math
     K_*^2\ll h x K_*+(Bx/\alpha)(K(s')+Bx).
~~~

The omitted contribution $`K(s)-K_*`$ is $O(ns e^{-c'ns})=O(B e^{-c\lambda})$ by binomial concentration, since $`ns\ge\lambda B/(2t_0)`$ and $B\ge u$. Using $h\le5B$ to absorb the linear term, we obtain

~~~math
       R(s)^2\le (C/\alpha)R(s'),\qquad R(s)=1+K(s)/(Bx).
~~~

Start at $`s_0=q`$ and set $`s_{j+1}=(1-1/(j+2)^2)s_j`$. The infinite product of these factors is $1/2$, so every estimate applies. Taking logs and iterating,

~~~math
 \ln R(q)\le\sum_{j=0}^{l-1}2^{-j-1}\ln(C(j+2)^2)
                            +2^{-l}\ln R(s_l).
~~~

For each fixed input $`R(s_l)\le1+n/(Bx)`$, so the last term tends to zero. The sum converges absolutely, proving (4).

## Integrating and comparing with collision entropy

For small $v$ take any sufficiently small $g>v$. If $v$ is bounded below the upper bound in (1) is immediate. Use $\lambda=C\ln(2/g)$ and $`q_*=\min(1,\lambda b/t_0)`$. When $`q_*<1`$, let $q$ run from one down to $`q_*`$ with $t=\lambda b/q$. The [deletion integral leading to (8)](the-peak-split-deficit-with-a-single-logarithm.md#integrating-down-to-a-sparse-mask) bounds the loss per unit of $-\ln q$ in $`\mathbb E B_t(J_q)`$ above by $O(K(q)+tK^-(q))$. Indeed the increasing threshold can only help, and the sum of deletion marginals at $t$ is bounded by this expression using the diagonals at $t/2$. By (4) and the inactivity bound the cost is $O(Bg)$ for sufficiently large absolute $C$. At the start $`B-B_{\lambda b}([0,n))\le uk\ll Bv`$ by concavity, since $\lambda\ge4$. At the end $`u\ge t_0`$. Thus, also trivially when $`q_*=1`$,

~~~math
                     B-\mathbb E B_u(J_{q_*})\ll Bg\ell .            \tag{7}
~~~

For a uniform $h$-set $U$ write $`A=-\ln I_0(U)`$ and

~~~math
     d_U=\mathbb E_{W\mid U}\ln\frac{I_0(U)I_0(W)}{I_0(U\cup W)^2}
~~~

for a uniform disjoint $h$-set $W$. At each fixed $U$ we claim there is a probability $\nu$ on characters, with density relative to uniform measure bounded by $`e^{A+C d_U}`$, satisfying

~~~math
       \mathbb E_\nu\sum_{i=1}^n f_i\ll nd_U/h,\qquad
                  f_i(\chi)=|1-\chi(y_i)|^2/4.                       \tag{8}
~~~

For $`d_U\ge1/100`$ use the uniform law on the [frequency band in the proof of (12)](the-frequency-band-at-a-nearly-sharp-collision-split.md#the-abel-deficit-enters-linearly), of relative size at least $`e^{-A-2d_U}/4`$. For smaller $`d_U`$ put $`P_U=\prod_{i\in U}(1-f_i)`$, let $\mu$ have density $`P_U/I_0(U)`$, and write $r$ for the mean of $`f_i`$ outside $U$. The same proof gives

~~~math
       \mathbb E_\mu(1-e^{-hr})\le d_U,\qquad
       \mathbb E_\mu(1-P_U)\le1+e^{d_U}-2e^{-d_U}\le4d_U .
~~~

Condition $\mu$ on $hr\le1$ and $`P_U\ge1/2`$. The discarded mass is at most $`10d_U`$, so the new density is at most $`e^{A+O(d_U)}`$. On the retained event $hr\le2(1-e^{-hr})$ and $`\sum_{i\in U}f_i\le-\ln P_U\le2(1-P_U)`$. These give (8), including $`d_U=0`$.

For an independent mask $`J=J_{q_*}`$ put $`T=\mathbb E_\nu\sum_{i\in J} f_i`$. The [Gaussian comparison (5)–(7)](the-frequency-band-at-a-nearly-sharp-collision-split.md#from-this-band-to-rank-and-support) now gives

~~~math
          B_u(J)\le A+O(d_U+T\ln(2+h/T)).
~~~

Indeed in (6) there, comparison with $\nu$ and Jensen give an upper bound $`A+C d_U+\pi^2 s^2 T/2`$ on the negative log Gaussian return probability at width $s$. In (5) there take $\tau=e^4$. Choose $s^2=C'\ln(2+h/T)$ for large enough $C'$ that the relative error in front of log covolume is at most $\min(1/2,T/h)$. Division costs $O(T)$ on $A\le h\ln2$, and the coefficient $\ln\tau-1$ on codimension dominates $u$. For $T=0$ send the width to infinity. This bound needs no inclusion of $U$ in $J$.

The mean of $`d_U`$ is $2hv$ and the mean of $T$ is $`O(nq_* v)=O(Bg\ln(2/g))`$. By concavity and $h\le5B$ the averaged error is $O(Bg\ln^2(2/g))$. Combining this with (7) and letting $g$ decrease to $v$ proves the asserted bound on $`B-A_h`$.

## Consequence for the original subset count

Write $S$ for the natural log of the number of distinct binary sums on the whole list. Then

~~~math
 \boxed{\displaystyle
       0\le S-A_h\ll S v\big(\ln(n/S)+\ln^2(2/v)\big).}              \tag{9}
~~~

In fact the [projected cube estimate (10)](the-frequency-band-at-a-nearly-sharp-collision-split.md#from-this-band-to-rank-and-support) on the minimizer at $4b$ gives
$S\le B+k\ln2+\tfrac12\ln\binom nk$. Since $k\ll Bv$, the excess is at most $O(Bv(\ell+\ln(2/v)))$. Use (1), $`A_h\le S`$ and the [comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) $S\le2B\le96S$. This proves (9), including $v=0$ by continuity.

For the mean negative log peak $`P_j`$ the same upper bound on $`S-P_h`$ holds with $`v=(P_{4h}-P_h)/h`$. Indeed $`P_h\le A_h\le A_{2h}\le P_{4h}`$ by Cauchy–Schwarz, giving the collision result with increase at most this $v$ and an extra cost $`A_h-P_h\le hv`$. For this substitution one can restrict to sufficiently small $v$ by triviality.

At any fixed $`0<\eta<1`$, (9) gives the direct two-sample implication

~~~math
    h\ln2\le(1-\eta)S\quad\Longrightarrow\quad
          A_{2h}-A_h\gg_\eta\frac{h}{\ln(n/S)}.                     \tag{10}
~~~

Indeed $`h\le 2B/\ln2<5B`$ and $`A_h\le h\ln2`$, and we still assume $h\ge2$ and sufficiently small $b$. When $`A_h`$ is already close to $S$, the estimate leaves open a very small further increase. A uniform positive margin at the change in rate remains open.

## Location from one split

For $Q=N,M$ let $`\delta_Q`$ be the [split deficit divided by the half-size](two-conditional-draws-from-one-peak-fiber.md), here $h$. Keep the assumptions $2\le h\le5B$ and sufficiently small $b$. Then

~~~math
 \begin{aligned}
  \left|1-\frac{h\ln2}{S}\right|
     &\ll \delta_M \ln(n/S)+\delta_M\ln^2(2/\delta_M),
  \\ \left|1-\frac{h\ln2}{S}\right|
     &\ll \delta_N \ln(n/S)+\sqrt{\delta_N}\ln^{5/2}(2/\delta_N).
 \end{aligned}                                                       \tag{11}
~~~

In particular **either** split has a deficit $`\gg_\eta h/\ln(n/S)`$ if $h\ln2\le(1-\eta)S$. In the second line it matters that the coefficient of $\ln(n/S)$ is still $`\delta_N`$.

Indeed $`h\delta_M=h\ln2-A_h+A_{2h}-A_h`$, a sum of two nonnegative terms. So $`v\le\delta_M`$ and (9) gives the first line. For the second we can assume $`\delta=\delta_N`$ sufficiently small. The [two-draw comparison (5)](two-conditional-draws-from-one-peak-fiber.md#canceling-the-intermediate-state) gives $`v\le\delta_M\ll\sqrt{\delta\ln(2/\delta)}`$. Use this comparison only for the frequency estimate.

Specifically, on the projection side take one word in a largest fiber on the uniform $2h$-set $V$. Its mean deficiency on a uniform half is at most $h\delta$ by the [completion bound (6)](the-real-linear-constraints-on-a-largest-binary-fiber.md#a-rank-bound-without-exact-labels). The same rank bound (3) for this single word is exactly the [bound used for (11) there](the-real-linear-constraints-on-a-largest-binary-fiber.md#the-rank-term-at-the-original-small-threshold). Thus $k\ll B\delta$, and (4)–(7) apply with $\delta$ replacing $v$, since the only word input was the average deficiency in (6). Choose $g=2\delta$ there. The resulting bound is

~~~math
      B-\mathbb E B_u(J_{q_*})\ll B\delta\ell,\qquad
      nq_*\ll B\ln(2/\delta).
~~~

In (8) use the actual collision increment $v$. Now $\mathbb E T\ll B v\ln(2/\delta)\ll B\sqrt\delta\ln^{3/2}(2/\delta)$. Thus the averaged Gaussian comparison gives
$`\mathbb E B_u(J_{q_*})-A_h\ll B\sqrt\delta\ln^{5/2}(2/\delta)`$.
For the support use the same projected cube bound as in (9) with $k\ll B\delta$. Finally $`0\le h\ln2-A_h\le h\delta`$ by comparison with the peak at size $h$. These inequalities give the second line of (11).
