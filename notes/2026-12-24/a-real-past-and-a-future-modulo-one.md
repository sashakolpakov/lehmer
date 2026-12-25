# A real past and a future modulo one

## A one-sided estimate for every real recurrence

Let $`P=\sum_{k=0}^d p_k T^k`$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$. Put $H=\ln M(P)$ and take any sequence with

~~~math
                    H\to0,\qquad d\ln(6n)=o(nH).
~~~

On $[-n,n)$ take a real sequence $y$ satisfying

~~~math
               \sum_{k=0}^d p_k y_{i-k}=0
                     \qquad(-n+d\le i\lt n).                            \tag{1}
~~~

Write $`\|u\|`$ for distance to the nearest integer and put

~~~math
          D_n(y)=\sum_{i=-n}^{-1}y_i^2+\sum_{i=0}^{n-1}\|y_i\|^2 .
~~~

Thus the values on the right can be arbitrarily large. Only their distances to integers are charged.

**Theorem.** For every fixed $`0<\delta<1`$,

~~~math
  \boxed{\displaystyle
       \sup_{y\ne0\ \mathrm{satisfying}\ (1)}
       \frac{\max_{0\le i\le(1-\delta)n}\min(1,|y_i|^2)}
            {D_n(y)}=o(H).}                                         \tag{2}
~~~

In particular a solution starting at $`y_0=1`$ satisfies $`H D_n(y)\to\infty`$, although the least possible cost of its past alone is $(1+o(1))/(2H)$. A single rational linear system gives such a least-cost past and its continuation.

This strengthens the [interior phase estimate (3)](../2026-12-19/every-interior-position-has-vanishing-relative-phase-energy.md) at the central site. The numerator now detects a nonzero **integer** value there. The key extra input is a count of quadruples of returning signings. The bound also applies when some conjugates have modulus one.

## Dividing the phase by two

Suppose $`H D_n(y)\le C`$ for a fixed constant $C$. Choose $`q_i=0`$ for $`i<0`$ and a nearest integer to $`y_i`$ otherwise, and write $`b_i=q_i-y_i`$. Then $`\sum b_i^2=D_n(y)`$. On the full interval $`e(y_i/4)`$ is the value of a single additive character at $\alpha^{-i}$, where $e(t)=\exp(2\pi\mathrm i t)$. Indeed any $d$ consecutive powers are an integral basis of $\mathbb Z[\alpha]$ and (1) extends the prescribed values in both directions. The [quarter-period check (7)](quarter-period-checks-on-a-returning-list.md#translating-a-quarter-period-check) gives

~~~math
            H\#\{0\le i<\lfloor n/2\rfloor:q_i\text{ odd}\}
                              \le \pi^2 C/8+o(1).
~~~

The check requires only the character identity and the energy bound. In particular it imposes no restriction on the later values of $q$.

At each nonnegative index,

~~~math
                \|y_i/2\|^2\le b_i^2/4+\tfrac14\mathbf1_{q_i\text{ odd}} .
~~~

The negative part of the cost decreases by a factor four. Consequently, with $n'=\lfloor n/2\rfloor$,

~~~math
                   H D_{n'}(y/2)\le
                       (1/4+\pi^2/32)C+o(1).                         \tag{3}
~~~

The width condition persists under every fixed number of halvings. Thus $`H D_{\lfloor n/2^k\rfloor}(y/2^k)`$ is bounded for each fixed integer $k\ge0$. Apply the [interior phase estimate](../2026-12-19/every-interior-position-has-vanishing-relative-phase-energy.md) on this shorter symmetric interval, using the character with values $`e(y_i/2^k)`$. Its total squared phase distance is bounded by this mixed cost. Equivalently one may reverse the positions and multiply their powers by a common unit to have increasing nonnegative exponents. We get

~~~math
                        \|y_0/2^k\|\longrightarrow0
                              \qquad\text{for every fixed }k.         \tag{4}
~~~

The estimate applies with any fixed positive fraction of $nH$ as the limit on the size of the signed relations, since the phase is a character on all of them.

## The cost of the past

Write $`P^*(T)=T^dP(1/T)/p_0`$ for the monic reciprocal. It has the same $H$ because $\alpha$ is a unit. Write $`v_j`$ for the column of coefficients of $T^j$ modulo $`P^*`$ in the basis $1,T,\ldots,T^{d-1}$ for $j\ge0$. Put

~~~math
        G_n=\sum_{j=0}^{n-1}v_j v_j^{\mathsf T},\qquad
        r_n=v_n^{\mathsf T}G_n^{-1}v_n
                  =\frac{\det G_{n+1}}{\det G_n}-1 .
~~~

The real solutions are precisely $`y_{-n+j}=v_j^{\mathsf T}u`$ with $u\in\mathbb R^d$, as is seen from the first $d$ values and the recurrence. Hence

~~~math
                     |y_0|^2\le r_n\sum_{i=-n}^{-1}y_i^2 .            \tag{5}
~~~

Equality with $`y_0=1`$ holds for $`u=G_n^{-1}v_n/r_n`$.

By the [Gram determinant comparison (3)](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices) with $K=n+1-d$,

~~~math
   H\le\tfrac12\ln(1+r_n)
     \le\frac{nH+(d/2)\ln(n+1)}{n+1-d}=H+o(H).
~~~

Indeed the complementary minors identity gives $`\det G_{n+1}=\Delta_K(P^*)`$ and $`\det G_n=\Delta_{K-1}(P^*)`$. The upper bound there only uses the nonzero integral discriminant, and the lower bound uses Jensen's inequality. Thus $`r_n\sim2H`$.

Given $`H D_n(y)\le C`$, (5) now gives a **fixed** bound on $`|y_0|`$. Choose $k$ large enough in (4) that $`|y_0|/2^k<1/2`$ eventually. This proves $`y_0\to0`$ as a real number. It is enough to use one fixed $k$ depending on $C$.

## Propagating the estimate

Still suppose $`H D_n(y)\le C`$. If real convergence failed somewhere through $(1-\delta)n$, fix $`0<\epsilon<1/2`$ and take the first nonnegative $j$ in that range with $`|y_j|\ge\epsilon`$ along a subsequence. Up to $j-1$ all nonnegative terms have $`\|y_i\|=|y_i|`$. Center a symmetric interval of half-width $\lfloor\delta n/2\rfloor$ at $j$. Its mixed cost is at most $`D_n(y)`$ and its width satisfies the same degree bound. The conclusion for the center contradicts the choice of $j$.

To obtain (2), let $u$ be the maximum in its numerator before squaring and suppose $`u^2\ge c H D_n(y)>0`$ for fixed $c>0$. Multiply $y$ by $\lceil1/u\rceil$. This gives a term of modulus at least one in the indicated range. Since $`\|h v\|\le h\|v\|`$ for integers $h\ge1$, the new mixed cost times $H$ is at most $4/c$. This contradicts the preceding paragraph. The denominator cannot vanish for a nonzero solution since $d$ consecutive zero values force every value to vanish.

## Recovering an integer quotient before seeing its end

Let $b$ be any real vector on $[-n,n)$ with $`H\sum b_i^2\le C`$, and suppose

~~~math
               \sum_{k=0}^d p_k b_{i-k}=F_i\in\mathbb Z
                                   \qquad(-n+d\le i\lt n),
~~~

where $`F_i=0`$ at negative indices. Put $`F(T)=\sum_{i=0}^{n-1} F_i T^i`$. Write $`q_i`$ for the integral Taylor coefficients of $F/P$ extended by zero before zero. Then $y=q-b$ satisfies (1) and $`D_n(y)\le\sum b_i^2`$. Consequently

~~~math
             \max_{0\le i\le(1-\delta)n}|b_i-q_i|\to0 .             \tag{6}
~~~

Thus rounding $b$ reads the exact integer quotient to this point, even when the input polynomial continues through the last position. If $F$ ends by $(1-2\delta)n$ with $`0<\delta<1/2`$, this also gives $P\mid F$. Otherwise the integral series has no run of $d$ consecutive zeros after $\deg F$, by the homogeneous recurrence there. It forces $`\gg_\delta n/d`$ terms with $`|b_i|\ge1/2`$ before $(1-\delta)n$, contradicting $nH/d\to\infty$.

## An integer quadratic form with a free tail

Use the same columns and let $U$ have the $n$ columns $`v_n,\ldots,v_{2n-1}`$. Put

~~~math
                   B=I_n+U^{\mathsf T}G_n^{-1}U .
~~~

Fix $`0<\delta<1`$ and let $J$ consist of the first $\lfloor (1-\delta)n\rfloor$ coordinates. For every fixed $C>0$, uniformly over integer columns $`z_J`$ with $`\sum_{i\in J}z_i^2\le C/H`$,

~~~math
  \boxed{\displaystyle
    \min_{z_{J^c}\in\mathbb Z^{J^c}} z^{\mathsf T}B^{-1}z
                      =(1+o(1))\sum_{i\in J} z_i^2 .}                \tag{7}
~~~

There is no bound on the integers on the omitted final part of the word. In particular these coordinates cannot substantially reduce the cost of any signed word with $O(1/H)$ occupied positions in $J$.

Indeed for every $z$,

~~~math
   z^{\mathsf T}B^{-1}z
    =\min_{u\in\mathbb R^d}
             \left(u^{\mathsf T}G_n u+
                   \sum_{i=0}^{n-1}(v_{n+i}^{\mathsf T}u-z_i)^2\right).
~~~

Complete the square, or use the minimum squared norm of a preimage of $z$ under $`(u',h)\mapsto U^{\mathsf T}G_n^{-1/2}u'+h`$. Its matrix times its transpose is $B$. The upper bound in (7) follows with $u=0$ and zero tail. Choose a minimizing integer tail, which exists by positive definiteness. For the resulting optimal $u$ the mixed cost is at most $C/H$, so $`\max_{i\in J}|v_{n+i}^{\mathsf T}u|=o(1)`$ by (2). Since nonzero $`z_i`$ have modulus at least one, their squared errors alone give the lower bound in (7).

## A test with rational numbers only

Take the columns above with $n=d^2$ and set

~~~math
           t_i=\frac{v_{n+i}^{\mathsf T}G_n^{-1}v_n}{r_n}
                     \qquad(0\le i\lt n).
~~~

For a sequence with $H\to0$ the degree growth requirement at this width follows from the [degree bound](../2026-12-18/one-short-orbit-and-the-exact-exponential-threshold.md#a-comparison-at-every-bit-length). Alternatively any larger widths with the stated growth requirement work. The least-cost past gives

~~~math
                 \boxed{\displaystyle
                      r_n\sum_{i=1}^{n-1}\|t_i\|^2\to\infty .}       \tag{8}
~~~

Indeed its past costs $`1/r_n`$, its central value is one, and (2) requires the whole cost times $H$ to diverge.

A more flexible test uses the following rational number, where $`e_0`$ is the first coordinate vector,

~~~math
      L(P)=r_n\min_{\substack{z\in\mathbb Z^n\\ z_0\ne0}}
                    z^{\mathsf T}(B-e_0 e_0^{\mathsf T})^{-1}z .
~~~

The matrix is positive definite. In the preimage formula above set $`h_0=0`$, leaving all other components free. Its matrix times its transpose is now $`B-e_0e_0^{\mathsf T}`$, and the first component can attain any real number since $`v_n\ne0`$. Thus

~~~math
      L(P)=r_n\min_{\substack{y\ \mathrm{satisfying}\ (1)
                               \\ y_0\in\mathbb Z\setminus\{0\}}} D_n(y)
                  \longrightarrow\infty\qquad(H\to0).                \tag{9}
~~~

The limit uses (2) and $`r_n\sim2H`$. The minimum is a finite calculation. Testing $`e_0`$ gives an upper bound $T$ on the unscaled quadratic form. By Cauchy–Schwarz any improving integer vector has $`z_i^2\le T(B-e_0e_0^{\mathsf T})_{ii}`$ at every coordinate.

It would therefore suffice to bound $L(P)$ by an absolute constant for all sufficiently large degrees with $`r_n`$ sufficiently small. Even a bounded subsequence on every sequence with $`r_n\to0`$ would work. No such upper bound is established here. The least-cost past by itself fixes the vector in (8). The minimum in (9) allows both a different past and any nonzero integer at the first future position.
