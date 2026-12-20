# A Hankel determinant test and exact recovery from the two ends

## A sufficient condition for a uniform endpoint deficit

Take the [long-time return counts](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#numerical-rigidity-at-every-prime) at an $n$-bit prime $p$ and $x$ of order at least $n$. Write $m=\lfloor n/2\rfloor$, $k=\lfloor\sqrt m\rfloor$, $s=4^k$, $j=ms$. Let $M_h$ be the probability that the sums agree for two independent lists of $h$ powers from $1$ through $x^{m-1}$, sampled uniformly with replacement. Suppose

~~~math
                    M_j\ge2^{-m/2}.
~~~

At sufficiently large inputs the cited result recovers the degree $d\le3k/4$ of a nontorsion algebraic unit reducing to $x$. Write $P$ for its minimal polynomial and $H=\ln M(P)<\ln2$. Put

~~~math
       E_0=4s(1-M_{j+1}^{(0)}/M_j)
~~~

where the last index in the first list is fixed to zero in the numerator. We give a positive bound for $E_0$ using **one real solution** of the recurrence of $P$. The polynomial itself can be recovered exactly from a small part of the projection measured by the counts, as proved below.

Take $N=3d-1$ and any real solution $z_0,\ldots,z_{N-1}$ of $P(L)z=0$ on all fitting windows, with $L$ here denoting the forward shift. Suppose

~~~math
       I=\left|\det(z_{u+v})_{0\le u,v\lt d}\right|>0.
~~~

Every nonzero rational solution qualifies. Define $Z(T)=\sum_{i<N}z_iT^i$. For any real $\theta$, let $a_1\ge\cdots\ge a_N$ be the sorted absolute values of $Z$ at the $N$ equally spaced points $e^{\mathrm i(\theta+2\pi l/N)}$. Put

~~~math
         B(z)=1+\frac1d\ln\left(
                  \frac{\min_\theta\prod_{i=1}^d a_i}{I}\right).
~~~

**Theorem.** With absolute constants, simultaneously for every such solution,

~~~math
   \boxed{\begin{aligned}
       E_0&\gg B(z)^{-3},
       \\ 1\le B(z)&\le 1+\frac12\ln3+\ln\frac{\|z\|_2}{I^{1/d}},
       \\ B(z)&\le 1+3\int_0^{2\pi}
                  \ln^+\frac{|Z(e^{\mathrm i\theta})|}{I^{1/d}}\,
                             \frac{d\theta}{2\pi}.
   \end{aligned}}                                                       \tag{1}
~~~

Here $\ln^+0=0$. Thus a uniform positive deficit follows if one has $`I\ge e^{-Cd}\|z\|_2^d`$ for a fixed $C$. A bounded positive logarithmic integral in (1) suffices even with arbitrarily large Euclidean norm after normalization by $I^{1/d}$. The integral may also be replaced by one rotated grid with counting probability. For growing $d$, any solution with $B(z)=o(\ln d/\ln\ln d)$ gives an improvement by a diverging factor over the [degree bound (14)](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#a-positive-saving-with-degree-dependence). In fact for the integer $A$ at the last crossing in that note,

~~~math
                    m-2dA\gg m B(z)^{-3}.                              \tag{2}
~~~

These criteria apply to a solution chosen after seeing the polynomial. We do not know that a solution with bounded $B(z)$ exists uniformly.

## One rectangular determinant

Write $v_i$ for the column of $X^i\bmod P$ in the power basis, and put $V=(v_0,\ldots,v_{2d-1})$. Let $F=(z_{u+v})_{0\le u,v<d}$. The rectangular Hankel matrix satisfies

~~~math
             R=(z_{u+v})_{0\le u\lt d,\ 0\le v<2d}=F V .
~~~

Indeed every row solves the same monic recurrence and agrees with the indicated row of $FV$ in the first $d$ positions. For the rational assertion, a nonzero rational solution defines a nonzero functional $\lambda$ on $\mathbb Q[X]/(P)$ by its first $d$ entries. Then $F$ is the matrix of the pairing $\lambda(fg)$ on the field. For any nonzero $f$, multiplication by $f$ is onto, proving nonsingularity.

Let $D_P(l)$ be the log volume of the first $l$ coefficient shifts of $P$. The [complementary volume identity (7)](the-volume-gained-by-appending-a-short-block-of-powers.md#bounding-both-parameters-by-one-gram-increment) gives

~~~math
                 \sqrt{\det(RR^{\mathsf T})}=I\,e^{D_P(d)}.           \tag{3}
~~~

For each angle $\theta$ apply diagonal unitary matrices to $R$ to multiply its $(u,v)$ entry by $e^{\mathrm i\theta(u+v)}$. The result is a submatrix of the $N$ by $N$ matrix with entries $z_{[u+v]_N}e^{\mathrm i\theta [u+v]_N}$, since all sums in the rectangle lie in $[0,N)$. Reversing one index modulo $N$ gives a circulant matrix with singular values $a_i$ by the unitary finite Fourier transform. Restriction of rows and columns contracts the operator norm on the $`d`$th exterior power. Hence the product of the largest $d$ singular values is at least (3), giving

~~~math
                  d(B(z)-1)\ge D_P(d)\ge0.                             \tag{4}
~~~

By Parseval $`\sum_i a_i^2=N\|z\|_2^2`$. The arithmetic-geometric mean bound applied to the largest $d$ squares proves the second line of (1). For the third line, bound the sum of the first $d$ logarithms after dividing by $I^{1/d}$ by the sum of all $N$ positive parts. One can do this at any rotation and also average in $\theta$.

For small $H$ we use the [angular estimate (1)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md#two-comparisons-for-the-energy), which implies

~~~math
                      D_P(d)\gg dH^{-1/3}.
~~~

For precision, the excess $D_P(l)-lH$ at $l=\lceil d H^{-9}\rceil$ is $\gg dH^{-1/3}\ln(1/H)$. The [comparison of widths (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) reduces this width to a sufficiently large constant times $d$ at cost $O(\ln(1/H))$, with additive $O(d)$ at the shorter width. Subadditivity of $D_P$ then gives the display, as in the [integer minor estimate (5)](recovering-binary-blocks-from-a-rational-representation-of-a-shift.md#a-test-by-integer-minors). Together with (4) this gives $H\gg B(z)^{-3}$, also immediate away from zero. The [endpoint bound (11)](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#fixing-just-one-entry-in-the-next-list) and its degree estimate give $E_0\gg H$ since $d\le\sqrt m$ and $H\gg(\ln\ln(4d)/\ln(4d))^3$. The same estimate absorbs the logarithmic error in $m-2dA\ge(2mH-\ln m)/\ln2$. This proves (1)–(2).

## Gaining a logarithm from a longer solution

Let $w\ge d$ and take one solution through $N=2d+w-1$ sites. Define $B_N$ exactly as $B(z)$ with this $N$, and $T=1+w/d$. At the same prime and with the same absolute constants convention, we have

~~~math
 \boxed{\displaystyle
   \min\left(E_0,\frac{m-2dA}{m}\right)
          \gg\left(\frac{\ln(2\min(T,B_N))}{B_N}\right)^3 .}          \tag{4a}
~~~

The denominator $B_N$ can be replaced by

~~~math
         U_N=1+\tfrac12\ln(N/d)+\ln(\|z\|_2/I^{1/d})
~~~

with the corresponding replacement in the numerator, or the whole expression may be evaluated with $1+(N/d)\int\ln^+(|Z|/I^{1/d})$ using normalized angular measure. In particular if $T\ge U_N^\delta$ for fixed $\delta>0$, the saving is at least of order $(\ln(2U_N)/U_N)^3$ with a constant depending only on $\delta$.

Indeed use $d+w$ columns in the rectangle in (3). The same factorization and circulant bound give

~~~math
                 d(B_N-1)\ge D_P(w)=wH+E_P(w).
~~~

The Parseval and log integral upper bounds for $B_N$ carry over with $N/d$ in place of $3$. For small $H>0$ the [angular lower bound](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md#two-comparisons-for-the-energy) gives $`E_P(w_*)\gg dH^{-1/3}\ln(1/H)`$ at $`w_*=\lceil dH^{-9}\rceil`$. For $`w\ge w_*`$ use monotonicity. For $`C d\le w<w_*`$ with a sufficiently large absolute $C$, use the [comparison of widths (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) as above, paying at most an absolute constant times $`\ln(w_*/d)/\ln(w/d)`$ and an additive $O(d)$ at the smaller width. For $d\le w<Cd$ use $D_P(w)\ge D_P(d)$. This proves

~~~math
           B_N\gg H^{-1/3}\min(\ln T,\ln(1/H)).
~~~

The same bound works for any upper estimate $U\ge B_N$. If $U\ge H^{-1}$ then $\ln(2U)/U\ll H^{1/3}$ directly. Otherwise $\ln(1/H)\ge\ln U$, and the displayed bound gives $\ln(2\min(T,U))/U\ll H^{1/3}$ as well. This is immediate for $H$ bounded away from zero since $U\ge1$. The inequalities $E_0\gg H$ and $m-2dA\gg mH$ from the preceding argument give (4a).

## Recovering the recurrence from the projected counts

We give a finite procedure requiring only $m$, $M_j$, $M_{j+1}$ and the counts below. No prime, multiplier or candidate lift is needed as additional data once the hypotheses hold.

For $0\le u,v<m$ let $M_{j+1}^{(u,v)}$ be the probability of return with both last indices fixed, at $u$ in the first list and $v$ in the second. Use

~~~math
              L_{uv}=4s\big(1-M_{j+1}^{(u,v)}/M_j\big).
~~~

Here $L$ denotes the matrix of these numbers. We need only pairs within the first $d+2$ sites and pairs within the last $d+2$ sites. Here $d$ is obtained by rounding $2j(1-M_{j+1}/M_j)$.

Consider every monic integer polynomial $Q$ of degree $d+1$ with $Q(1)=0$ and $`\|Q\|_1\le2^{d+2}`$ in coefficient norm. Write $a$ and $b$ for its coefficient vector padded to width $m$ at the start and at the end, respectively, with coefficients in increasing degree in both cases.

**Recovery rule.** Exactly one candidate passes the following two rational inequalities for sufficiently large inputs,

~~~math
               -\tfrac12a^{\mathsf T}La<\frac1{16m},\qquad
               -\tfrac12b^{\mathsf T}Lb<\frac1{16m}.                    \tag{5}
~~~

That candidate is $(X-1)P$. The two ends in the rule handle contracting and expanding roots separately. The same rule works with each ratio $M_{j+1}^{(u,v)}/M_j$ rounded to $4k$ binary places after the point, once the degree has been obtained.

To prove this let $\Pi$ be the real orthogonal projection onto the space of solutions of $(L_{\rm shift}-1)P(L_{\rm shift})y=0$ on the $m$ sites. We first claim the entrywise estimate

~~~math
              L_{uv}=\|\Pi(e_u-e_v)\|_2^2+O(m^3/s).                    \tag{6}
~~~

Use the [common-angle integral (7)](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#the-derivative-and-the-leading-term-of-the-same-integral) with the insertion $\cos(y_u-y_v)$ in the moment of order $2j$. Its integral is $\beta_j M_{j+1}^{(u,v)}$, since the angle difference is independent of the common rotation and the remaining power averages to $\beta_j$ times the $`2j`$th power of the modulus of the mean phase. The insertion is invariant under adding $\pi$ to every phase. In the computation of $L_{uv}$ the new factor $4s(1-\cos(y_u-y_v))$ is at most $8s$. The discarded nonzero slices and the zero-slice tail cost $O(e^{-c m})$ relative to the leading Gaussian integral even after this multiplication. Indeed the nonzero slices have $`s/\|T\|_{\rm op}^2\gg 2^{k/2}`$ for the shift matrix $T$ there, and the zero slice is truncated at $`s\|y\|^2=m`$.

On the retained ball put $`w=\sqrt s\,y`$ and $`u_0=\|w\|^2`$. The factor is $2(w_u-w_v)^2+O(u_0^2/s)$, while the density is $e^{-u_0}(1+O(u_0^2/s))$. Its normalized Gaussian covariance on the solution space is $\Pi/2$, so (6) follows with the indicated polynomial error, using $u_0\le m$. In particular for any real vector $t$ of coordinate sum zero,

~~~math
        -\tfrac12 t^{\mathsf T}Lt
             =\|\Pi t\|_2^2+O(m^3\|t\|_1^2/s).                         \tag{7}
~~~

For the candidates the error is $O(m^3 4^{d-k})=o(1/m)$ since $d\le3k/4$. Rounding the ratios as above changes each matrix entry by at most $4s 2^{-4k}=4/s$, which preserves (6) and (7). The true polynomial $(X-1)P$ is a candidate since $`\|P\|_1\le2^d e^H`$ by multiplying the linear factors. Both placements are in the kernel of $\Pi$, proving (5) for it.

For any other candidate, $P\nmid Q$ by $Q(1)=0$ and $P(1)\ne0$. Put $`R=\max(\|\Pi a\|_2,\|\Pi b\|_2)`$. For every root $\beta$ of $P$ the vector of the first $m$ powers of $\beta$ belongs to the complexified solution space. Test against this vector using $a$ for $|\beta|\le1$ and $b$ for $|\beta|>1$. The latter reading contains the extra factor $\beta^{m-d-2}$. Cauchy–Schwarz therefore gives

~~~math
             |Q(\beta)|\le \sqrt m R\max(1,|\beta|)^{d+1}.
~~~

The product over the roots is a nonzero absolute integer resultant, so

~~~math
            R^2\ge \frac1m e^{-2(d+1)H/d}>\frac1{8m},
~~~

using $H<\ln2$ and $d\ge2$. This contradicts (5) by (7), proving uniqueness.

## An unbounded-degree family

Let $P_0=X^4-X^3-1$ and take $P=P_0(X^r)$ with $r$ a power of two. The quartic has exactly two real roots, $\rho\in(4/3,\sqrt2)$ and $-\tau$ with $\tau\in(4/5,1)$, by its derivative and the values at these endpoints. The conjugate pair has modulus less than one since $\rho\tau>1$. Modulo two the quartic has no linear factor and is not divisible by $X^2+X+1$, so it is irreducible. Each successive square root doubles the degree because the current root has norm $-1$ and cannot be a square. Hence $P$ remains irreducible and $H=\ln\rho<(\ln2)/2$ is fixed.

Use the solution with $z_0=1$, $z_i=0$ for $1\le i<d$. Since the recurrence separates residue classes modulo $r$, its only possible nonzero entries in $3d-1$ positions are on the multiples of $r$. There are at most twelve such positions, with bounded values independent of $r$, and $I$ is a nonzero integer. Thus the second line of (1) gives a uniform positive deficit from this test along the family. For each degree the [fixed-unit construction](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#the-exact-limiting-target) realizes the hypotheses at arbitrarily large primes.
