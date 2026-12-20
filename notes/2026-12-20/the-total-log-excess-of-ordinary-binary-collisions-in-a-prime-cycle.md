# The total log excess of ordinary binary collisions in a prime cycle

There is a version of the [endpoint moment question](where-the-mass-of-the-abel-series-lies-for-an-irreducible-recurrence.md#a-bound-at-the-endpoint-and-the-exact-limiting-extremum) using only the ordinary subset counts. We prove an upper bound for the whole infinite sum with exponentially small relative loss in the reciprocal of the available log measure bound. The sum is over word lengths. No polynomial or Gaussian approximation is used to define its terms.

## The estimate

Let $p$ be an odd $n$-bit prime, $b=\ln p$, and let $x$ have order at least $n^2$ modulo $p$. Denote the probability of agreement between two independent uniform subsets of the first $j$ powers of $x$ by $C_j$. Put

~~~math
     K_j=-\ln C_j,\qquad R_j=\ln(pC_j)=b-K_j,\qquad
                  \mathcal R(p,x)=\sum_{j\ge1}R_j.
~~~

All $R_j$ are nonnegative by Cauchy–Schwarz. Let $h>0$ be any lower bound on the logarithmic Mahler measures of nontorsion algebraic units of degree at most $\lfloor b\rfloor$. We may decrease $h$ freely.

**Theorem.** For sufficiently large $n$ and sufficiently small $h$ with absolute cutoffs,

~~~math
            \boxed{\displaystyle
          \mathcal R(p,x)\le\frac{b^2}{2h}\left(1+C e^{-c/h}\right).}     \tag{1}
~~~

Here and below $C,c$ are positive absolute constants which can change. This bound holds for each individual prime. In the proof the main term is the area under the line $(b-hj)_+$. A shortfall in the length of the interval before a lattice minimum reaches $b$ pays for the error from the start of the word and the tail after this interval.

The corresponding **open finite inequality** uses any function $f(n)\to\infty$, for instance $f(n)=\ln\ln n$. Ask for an absolute $A$ such that, for all sufficiently large $n$ and all the above inputs,

~~~math
          \boxed{\displaystyle
          \prod_{j=1}^{\lfloor n f(n)\rfloor} p C_j\le e^{A n^2}.}        \tag{2}
~~~

One may use $2^{A n^2}$ instead and take $A$ integral to make this a rational comparison. A positive gap implies (2) by (1). Conversely, fix a nontorsion algebraic unit of degree $d$ and log measure $0<H<\ln2$. For every sufficiently large bit length, the [degree-one prime estimate](../2026-12-11/at-what-prime-size-a-small-mahler-measure-is-visible-in-ordinary-binary-sums.md#count-reductions-in-the-field-generated-by-the-multiplier) gives an $n$-bit prime and a reduction of the unit of order at least $n^2$. Indeed discarding primes dividing any of the nonzero norms of $\beta^k-1$ through $n^2$ removes at most $O_\beta(n^4)$ primes by the bound $2^d e^{kH}$.

At this reduction the [embedding bound](two-limiting-profiles-for-the-forced-first-power.md#information-at-the-first-position) gives $K_j\le jH+d\ln(8(1+j))$. Sum through $\lfloor b/H\rfloor$, eventually within (2). The resulting lower bound for the log of the product is

~~~math
                      \frac{b^2}{2H}-O_\beta(b\ln b).                  \tag{3}
~~~

Thus (2) would bound $1/H$ uniformly. By the [comparison of the minima](one-fixed-density-and-the-square-of-the-endpoint-distance.md#comparing-two-finite-cyclic-minima) this is equivalent to uniform exponential growth of ordinary subset sums at the original width for **all** orders at least $n$. It suffices to prove (2) on an unbounded set of bit lengths.

## The first time the lattice minimum reaches the prime

Write $\Lambda_j\subset\mathbb Z^j$ for the integer relations at $x$. For $u>0$ use the greatest-rank minimizer $M_u(j)$ in

~~~math
     B_u(j)=\min_{M\subseteq\Lambda_j}
                    \big(\ln\det M+(j-\mathrm{rank}\,M)u\big).
~~~

Use covolumes in spans and set $B_u(0)=0$. Write $B(j)=B_1(j)$, so $B(j)\le b$ by using the entire kernel, which has determinant $p$. The sequence $B$ is increasing in the weak sense and concave by [deletion and submodularity](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-first-change-of-slope-at-the-original-multiplier) on two consecutive, overlapping intervals. In particular its increments are at most one.

Let $T$ be the first width with $B(T)=b$. This exists. At each width with $B(j)<b$ the minimizer is proper, of codimension at most $b$, and saturated in $\mathbb Z^j$ since the index in its saturation divides $p$ and is at most its determinant. For $j>b$ it is nonzero. From the first nonzero minimizer onward the codimension is nonincreasing, since the two translates at the next width are contained in its minimizer and together gain at least one dimension. At an unchanged codimension $d$ from width $m$ to $m+1$ before $T$, the [consecutive shift argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) gives the full lattice at $m$ of the $m-d$ shifts of a primitive integer polynomial $P$ of degree $d$ with both ends nonzero and $P(x)=0\bmod p$.

Write $H=\ln M(P)$. We have $H\ge h$. Indeed either one of its end coefficients has absolute value at least two, giving $H\ge\ln2$, or all its factors have unit ends up to sign. A cyclotomic factor reducing to zero at $x$ would have conductor $r$ divisible by the order of $x$, but $r\le2\varphi(r)^2\le2b^2<n^2$. Thus some nontorsion unit factor contributes at least $h$. The log volume $F(k)$ of the first $k$ shifts satisfies $F(k+1)-F(k)\ge H$ by Jensen and Parseval on orthogonalizing the last shift. Consequently $B(m)\ge (m-d)h+d$. If $T$ did not exist there would be ties at arbitrarily large widths, a contradiction.

## A tail bound with a cost proportional to the log of the prime

At $T$ the full kernel is minimizing. Consequently every rank-$`l`$ sublattice of its dual has determinant at least $e^{-l}$ by comparing the full kernel with the kernel of the corresponding orthogonal quotient. The dual has determinant $e^{-b}$ and contains the integer basis vectors.

Let $z$ be uniform modulo $p$, and set $W(z)=\prod_{i<T}\cos^2(\pi z x^i/p)$. By Fourier inversion, monotonicity of $R_j$, and Hölder applied to consecutive blocks, for every integer $k\ge1$,

~~~math
              p C_{kT}\le p\,\mathbb E W(z)^k .
~~~

The right hand side is bounded by the ratio

~~~math
       \frac{\sum_{y\in\Lambda_T^*}e^{-\pi^2 k\|y\|^2}}
            {\left(\sum_{v\in\mathbb Z}e^{-\pi^2 k v^2}\right)^T}.
~~~

Indeed for a centered turn $y$ the sum over all integral translates of $e^{-\pi^2 k y^2}$, divided by its value at zero, dominates $e^{-\pi^2 k y^2}\ge\cos^{2k}(\pi y)$ by pairing opposite translates. Sum over the $p$ cosets of $\mathbb Z^T$ in the dual. The [relative Gaussian bound (7)](../2026-12-19/relative-entropy-loss-for-truncating-every-digit-in-an-additive-reading.md#a-relative-bound-on-the-dual-gaussian) applied with $u=e$ bounds the log ratio by $Cb e^{-ck}$ once $k$ exceeds an absolute constant. For smaller $k$ use $R_{kT}\le b$. Thus

~~~math
          R_j\le Cb e^{-cj/T},\qquad
                       \mathcal R(p,x)\le C_0 b T.                    \tag{4}
~~~

Write $w=b/h$. If $T\le\epsilon w$ with $\epsilon>0$ a sufficiently small fixed absolute constant, (4) already gives (1). Henceforth $T>\epsilon w$.

## What a late crossing forces at earlier widths

Take the last tie $m,m+1$ among nonzero proper minimizers before $T$, with codimension $d$. Such a tie exists since $T>\epsilon w$, the codimension is at most $b$, and $h$ is sufficiently small. After this tie each further step to $T$ strictly decreases codimension, so $T\le m+d+1$. With $P,F$ as above put

~~~math
                   \Delta=b-hT,\qquad \delta=\Delta/b.
~~~

We have $\Delta\ge d-h(2d+1)\ge d/2$ by $B(m)\le b$. Thus $T\le w$. For $d\le j\le m$ use the fitting shifts of $P$ and subtract the missing increments of $F$, each at least $h$, to obtain

~~~math
               B(j)\le F(j-d)+d\le B(m)-(m-j)h.
~~~

For $j<d$ use $B(j)\le j$ and for $j>m$ use $B(j)\le b$. These inequalities and concavity give

~~~math
      \boxed{\displaystyle
         b\min(j/T,1)\le B(j)\le h j+3\Delta\quad(j\ge0).}             \tag{5}
~~~

In particular

~~~math
                  \sum_{j\ge1}(b-B(j))
                        \le\frac{bT}2
                        =\frac{bw}2-\frac{\Delta w}2 .                \tag{6}
~~~

The required comparison can therefore spend a small constant times $\Delta w$, even if $\Delta$ is much smaller than $b$.

## Starting a real recurrence at cost proportional to the shortfall

Fix a large absolute $A$ to be chosen, set $\lambda=Ah$ and $L=\ln(1/h)$. First choose $A$, then require $h$ sufficiently small in terms of $A$. Let $l$ be the first width with a nonzero minimizer at threshold $\lambda$. By (5), $(l-1)(\lambda-h)\le3\Delta$, so $l\ll\Delta/(Ah)$. With $A$ large we have $3l<T$, since $T>\epsilon w$.

The [early recurrence argument](../2026-12-19/one-early-relation-and-the-entire-determinant-increase-at-all-later-widths.md#how-early-a-polynomial-suffices) applies here even if $3l>n$. Indeed throughout these widths $B_\lambda(j)\le B(j)<b$, which gives saturation and positive codimension. Translates of the initial lattice activate all sites by $2l$. The [active determinant bound (4)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs) bounds the codimension there by $4\lambda l$. Hence some consecutive widths $M,M+1$ between $2l$ and $3l$ have the same codimension $D$. The corresponding minimizers consist of the fitting shifts $T_M(Q),T_{M+1}(Q)$ of a single monic polynomial $Q$ of degree $D$ with unit ends. Its log measure is at most $\lambda$ by orthogonalization and comparison with the zero lattice. The active determinant bound at $M$ gives

~~~math
       M\ll\frac{\Delta}{Ah},\qquad
       \ln\det T_M(Q)\le M\lambda\ll\Delta,\qquad
       D\ll\frac{\Delta}{L}.                                          \tag{7}
~~~

Here the constants can be taken independent of $A$ since $\ln(1/\lambda)\ge L/2$ eventually.

## A comparison across and beyond the crossing

For $j\ge M$ let $V_j$ be the space of real recurrence sequences for $Q$ at width $j$. Define

~~~math
       h_j=\ln p-\ln\sum_{y\in V_j\cap\Lambda_j^*}e^{-\pi^2\|y\|^2}.
~~~

The two estimates we need are

~~~math
        B(j)-h_j\le C D e^{-cj/w},                                   \tag{8}
~~~

~~~math
        h_j-K_j\le C\left[D(\lambda+qM/j)
                       +\Delta e^{-cq}+j e^{-c/\lambda}\right]
                           \quad(q\ge C,\ qM/j\le1/4).                \tag{9}
~~~

For $j<T$ in (8) it suffices to prove $B(j)\le h_j+O(D)$. Write $\Gamma$ for the orthogonal projection of $\Lambda_j$ onto $V_j$. By [Poisson summation (1)](retaining-all-congruences-in-the-gaussian-approximation-to-binary-collisions.md#the-gaussian-quantity),

~~~math
        h_j=\ln\det T_j(Q)+D\ln\sqrt\pi
                              -\ln\sum_{\gamma\in\Gamma}e^{-\|\gamma\|^2}.
~~~

Choose a sublattice $U$ of $\Gamma$ of smallest determinant, allowing the zero lattice. This is possible by discreteness of the lattices of exterior powers. It is primitive. Both the orthogonal quotient $\Gamma/U$ and the dual of $U$ in its span are weakly stable, meaning every sublattice has determinant at least one. For the quotient lift its sublattices and compare with $U$. For the dual use that every orthogonal quotient of $U$ has determinant at most one by comparing with its kernel. Thus

~~~math
             \ln\sum_{\gamma\in\Gamma}e^{-\|\gamma\|^2}
                                  \le-\ln\det U+O(D).
~~~

Indeed each fiber over the quotient contributes at most the centered sum on $U$ times the Gaussian at its projection. Use Poisson summation on $U$ and the [weakly stable estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) on both resulting sums. The preimage of $U$ in $\Lambda_j$ has determinant $\det T_j(Q)\det U$ by saturation of the shift lattice. Its codimension is at most $D$. This proves the required bound.

For $j\ge T$ use the dual sum directly. On each of the $\lfloor j/T\rfloor$ disjoint full blocks of length $T$, restriction of $`V_j\cap\Lambda_j^*`$ takes values in $`\Lambda_T^*`$. Dilation by a power of $x$ permutes the frequencies. Each restriction is injective on $V_j$ since $T\ge D$ and the recurrence has unit ends. Therefore the Gram matrix of a basis of any rank-$`r`$ sublattice on each block has determinant at least $e^{-2r}$ by the dual bound at $T$. Concavity of log determinant on the average of these matrices gives determinant at least $e^{-2r}\lfloor j/T\rfloor^r$ for their sum. Extra positions can only increase it. Thus the restricted dual lattice becomes weakly stable on multiplying by $e/\sqrt{\lfloor j/T\rfloor}$. The same Gaussian bound now gives (8) since $T\le w$.

For (9) use the [displacement comparison (5)](retaining-all-congruences-in-the-gaussian-approximation-to-binary-collisions.md#an-upper-bound-from-an-early-recurrence) with a refinement of its initial block estimate. There the initial weights equal $c_0 q$ for an absolute $c_0>0$. Keep the full one-dimensional Gaussian normalizers after Poisson summation. In the [initial integral (8)](retaining-all-congruences-in-the-gaussian-approximation-to-binary-collisions.md#extending-the-initial-gaussian-integral) the factor multiplying the reciprocal Gram volume and $\pi^{-D/2}$ is bounded by

~~~math
       \frac{\sum_{\xi\in T_M(Q)^*} e^{-\pi^2 c_0 q\|\xi\|^2}}
            {\left(\sum_{v\in\mathbb Z} e^{-\pi^2 c_0 q v^2}\right)^M}.
~~~

The dual is spanned by projections of integer coordinate vectors, since the monic shifts are primitive. Minimality of $T_M(Q)$ at $\lambda$ gives determinant at least $e^{-\lambda r}$ for each rank-$`r`$ sublattice of this dual. Apply the same relative Gaussian estimate as in (4), taking $u=2$ and $q$ above a large absolute constant. The log ratio is at most $Ce^{-cq}\ln\det T_M(Q)$, using just $M-D$ denominator factors. By (7) this is $O(\Delta e^{-cq})$. The rest of the displacement argument is unchanged. This proves (9) with a cost proportional to $\Delta$ in place of $M$ in the exponential term.

## Summing the errors

We show that

~~~math
        \sum_{j\ge1}(B(j)-K_j)_+
                    \le \tfrac12\Delta w+C b w e^{-c/h}.               \tag{10}
~~~

Take $\eta>0$ a sufficiently small fixed absolute constant. In (9) choose

~~~math
                q(j)=q_0+C_1\ln(1+j/w)
~~~

with fixed $C_1$ so large that $e^{-cq(j)}\le e^{-cq_0}(1+j/w)^{-2}$. Take $q_0$ sufficiently large in terms of $\eta$. Set $j_0=\lceil 8 q_0 M\rceil$. With $A$ sufficiently large after these choices, $j_0\le\eta\delta w$ by (7) and $\delta w=\Delta/h\ge 1/(2h)$. Also $q(j)M/j\le1/4$ for $j\ge j_0$ by $\ln(1+j/w)\le j/w$ and (7). The initial cost for $j<j_0$ is at most $b j_0\le\eta\Delta w$.

For the other end, put

~~~math
              Y=C_2\min(1+\ln(1/\delta),1/h)
~~~

with $C_2$ sufficiently large depending on $\eta$. Since $T\le w$, (4) bounds the sum over $j>Yw$ by $C b w e^{-cY}\le\eta\Delta w+C b w e^{-c'/h}$.

On $j_0\le j\le Yw$ sum (8) and (9). The term with $D e^{-cj/w}$ costs $O(\Delta w/L)$. The term with $\Delta e^{-cq(j)}$ costs at most $\eta\Delta w$ by the choice of $q_0$, including the absolute constants. Also

~~~math
 \begin{aligned}
   D\lambda Yw &\ll_{A,C_2} \Delta w/L,
   \\ \sum_{j\le Yw} j e^{-c/\lambda}
                 &\ll_{A,C_2} b w e^{-c'/h}.
 \end{aligned}
~~~

For the last estimate use $Y\le C_2/h$, $w=b/h$, and absorb the polynomial in $1/h$ in the exponential. For the remaining term,

~~~math
       \sum_{j_0\le j\le Yw}\frac{q(j)M}{j}
          \ll M(1+\ln(1+Y))(1+\ln(Yw/M))\ll w .
~~~

Indeed $M/w\ll\delta/A$ and $Y\le C_2(1+\ln(1/\delta))$, so after division by $w$ the product is bounded, using that $z(1+\ln(Y/z))$ increases up to $Y$. Constants here depend only on the fixed choices. Multiplication by $D$ gives $O(\Delta w/L)$. This proves (10) on first fixing $\eta$ small and then taking $h$ sufficiently small. Combining (6) and (10) proves (1).

The finite comparison (2) still requires an absolute bound independent of $h$. The proof controls the difference between the integrated binary excess and the lattice estimate, but allows the first width $T$ to be arbitrarily large compared with $b$.
