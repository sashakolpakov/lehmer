# A signed Abel test on one word length per switch

## One ratio with no positive part

Take the [dyadic minima](a-summable-comparison-on-a-single-prime-cycle.md#two-integer-minima-and-a-doubled-word). At $n=2^j$ minimize

~~~math
   \frac{\ln\det M+(n-\mathop{\mathrm{rank}} M)\ln\sqrt2}{n}
~~~

over primes of bit length $10n^2$, multipliers of order at least $10n^2$, and sublattices $M$ of integer relations on the first $n$ powers. Use covolume in the span. Write $`t_j`$ for the minimum. Select any minimizing pair. At the last consecutive equal codimensions in $[n/2,n]$ for this pair use the defining polynomial $`G_j`$ of the greatest-rank optimizer, as in [the two readings](comparing-the-two-directions-of-a-change-of-minimizer.md#a-test-on-the-same-binary-words). Ignore a finite initial segment. All choices are finite.

Compare $`F=G_j`$ and $`G=G_{j+1}`$ at the **single** word length

~~~math
                   m=\lceil n/t_j\rceil .
~~~

Form the set $J$ of pairs of remainders of the same binary word polynomial modulo $F,G$. Write $D(B)$ for the log ratio of the largest fiber sizes of a set of pairs $B$,

~~~math
     D(B)=\ln\frac{\max_b\#\{a:(a,b)\in B\}}
                       {\max_a\#\{b:(a,b)\in B\}} .
~~~

Use $63J=J+\cdots+J$ with 63 summands. Equivalently add six copies scaled by $1,2,4,8,16,32$. Define

~~~math
          c_j=\frac{D(63J)}n,\qquad A(r)=\sum_j c_j r^j.
~~~

**Theorem.** Exactly one of the following holds.

* There is a uniform positive exponential rate for the number of ordinary subset sums of the first $`\lceil\log_2p\rceil`$ powers at every sufficiently large prime $p$ and every multiplier of order at least that bit length. Then $`\sum_j |c_j|<\infty`$.
* That rate fails. Then

~~~math
            \sum_{j\le J_0}c_j\longrightarrow+\infty,
         \qquad A(r)\longrightarrow+\infty\quad(r\uparrow1).          \tag{1}
~~~

In the second case (1) holds even with $D(J)$ in place of $D(63J)$, or any choice of either reading at each index. Thus an upper bound on **any** sequence of Abel values approaching one suffices, even for the binary readings alone. No absolute values or positive parts are needed in that test. The coefficients vanish when the polynomial does not change. We do not prove the upper bound.

## A summable error from the common word

Put $`t=t_j`$, $`h_j=\ln M(G_j)`$, $`Y_j=2^j(t_j-h_j)`$ and $`Y=Y_j+Y_{j+1}`$. Here $`M(G_j)`$ denotes Mahler measure. The [bounds on the two kernels (3)–(5)](comparing-the-two-directions-of-a-change-of-minimizer.md#the-two-marginal-kernels-and-their-intersection) give

~~~math
  0\lt h_j\lt t_j<0.17,\qquad
  1\ll Y,\quad Y/n\ll t_j-t_{j+K_0},\quad Y=o(n)
~~~

for fixed $`K_0`$ increased by one to include the next index. For $P=F,G$ and $`L=\mathop{\mathrm{lcm}}(F,G)`$ write $`d_P=\deg P`$, $`H_P=\ln M(P)`$ and $`E_P(w)`$ for the excess of log volume of the first $w$ shifts above $`wH_P`$. For all three polynomials,

~~~math
   H_P\le 2t<\ln\sqrt2,\qquad
             d_P+E_P(n)\ll Y,\qquad d_P+E_P(m)\ll Y .                \tag{2}
~~~

For the last bound apply [logarithmic width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error). Its logarithm ratio is bounded since $`d_P\ll nt`$ and $`d_P=o(n)`$.

Let $`A_P`$ denote the binary support modulo $P$ at width $m$. For $b=63,126$ we have

~~~math
                 \ln|bA_P|=mH_P+O(Y).                                \tag{3}
~~~

Indeed the upper bound is [the recurrence volume estimate (1)](the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width). The [lower bound (3) for 63 copies](a-lower-bound-for-the-doubling-loss-with-63-digits.md#a-large-fiber-at-the-double-length) gives the minimum lattice cost in the kernel. It is at least $`mH_P`$ by the integral echelon basis and Jensen argument in [the proof for positive limiting rate](comparing-the-two-directions-of-a-change-of-minimizer.md#summing-only-over-changes).

When $`t_j\to0`$, (3) also holds for $b=1,2$. In detail, use the [joint alphabet bound (6)–(10)](comparing-the-two-directions-of-a-change-of-minimizer.md#a-bound-for-enlarging-the-joint-alphabet) at our larger width. The early optimization on the interval starting at $\lceil Y t^{-1/4}\rceil$ and the suffix length $q=\lceil Y t^{-1/2}\rceil$ are unchanged. They only use (2) at smaller widths. We still have $q=o(n)$, and nesting gives the same codimension upper bound at every width at least $n$. The prefix rounding estimate (9) there applies to every prefix length before this suffix, with its constants independent of that length. The entropy bound (10) uses only the suffix. The final projected volume comparison (7) then bounds $`\ln(|126 A_P|/|A_P|)`$ by $O(Y/\ln(1/t))$, which implies (3).

All these pair counts can be taken in two coordinates of the same prime cycle as in [the common evaluation](comparing-the-two-directions-of-a-change-of-minimizer.md#the-two-marginal-kernels-and-their-intersection). Indeed $`t_j\gg(\ln j/j)^3`$ by the [degree bound at the minima](which-factors-can-change-the-doubling-loss.md#omitting-the-exceptional-indices), so $m=o(n^2)$. Also $`\max(d_F,d_G)=o(nt)`$ by the degree saving at zero limit and $Y=o(n)$ at positive limit. The coefficient bound for the remainders of words through digit 126 is $`\exp(O(\ln m+m(1+d_P)))=\exp(o(n^2))`$. Avoid the zeros of fewer than $2\cdot127^{2m}$ nonzero difference polynomials of degree $O(n)$ in choosing the common evaluation point modulo the $10n^2$-bit prime. The resulting two lists of weights satisfy their respective recurrences. They need not be geometric progressions.

For any set of pairs $B$ with coordinate sets $`A_1,A_2`$, translating a largest fiber by one point over each element of the fixed coordinate set gives [inequality (12)](comparing-the-two-directions-of-a-change-of-minimizer.md#change-of-the-conditional-counts),

~~~math
   |D(B)-(\ln|A_1|-\ln|A_2|)|\le\ln(|B+B|/|B|).
~~~

The pair determines and is determined by the remainder modulo $L$. Using (3) for all three polynomials gives $`D(63J)=m(h_j-h_{j+1})+O(Y)`$ and the same estimate for $D(J)$ at zero limit. Hence

~~~math
     c_j=\frac{h_j-h_{j+1}}{t_j}+e_j,\qquad
                 \sum_j|e_j|\ll\sum_j (Y+1)/2^j<\infty.               \tag{4}
~~~

This explains the choice of word length. The error in the log counts can be of the order of the full shift excess. Division by $n$ and the fixed future drop already make this summable.

## The signed Tauberian step

Write $`r_j=h_j/t_j`$ and $`\Delta_j=1-t_{j+1}/t_j`$. By [the identification of the minima](a-summable-comparison-on-a-single-prime-cycle.md#identifying-the-minima), $`t_j`$ is nonincreasing and tends to zero exactly when the uniform rate fails. The exact identity

~~~math
             c_j=r_j-r_{j+1}+\Delta_j r_{j+1}+e_j                    \tag{5}
~~~

expresses the signed coefficient as a bounded telescoping difference, a nonnegative term and an absolutely summable error. Since $`0<r_j<1`$, the partial sums differ from those of $`\Delta_j r_{j+1}`$ by $O(1)$. The same uniform bound holds after Abel weighting by summation by parts.

At positive limit the series in (4) is absolutely convergent because $`|h_j-h_{j+1}|\le t_j-t_{j+1}+Y/n`$. Suppose $`t_j\to0`$. Then $`\sum_j\Delta_j=\infty`$ by the product formula for the successive ratios. Also the [drop estimate (7)](a-summable-comparison-on-a-single-prime-cycle.md#the-same-polynomial-at-three-widths) gives

~~~math
                 1-r_j=Y_j/(nt_j)\le C\Delta_j
~~~

for fixed $C\ge1$. Call a drop small when $`\Delta_j\le1/(2C)`$. There are infinitely many small drops because $`t_j`$ has the polynomial lower bound used above. If all sufficiently late drops are small, then eventually $`r_{j+1}\ge1/2`$, proving divergence of $`\sum_j\Delta_j r_{j+1}`$. Otherwise infinitely many large drops are immediately followed by a small one. Each such transition contributes at least $1/(4C)$ to this nonnegative sum.

This proves (1) by (5) and monotone convergence for the nonnegative series. In particular a failure of the desired bound cannot be hidden by cancellations between changes in the two directions.
