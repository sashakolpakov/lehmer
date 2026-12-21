# Joint binary collisions at many strides

Take the **same two random subsets** at every stride and require agreement at all the multipliers simultaneously. The integrated log excess of the joint collision probability has a harmonic main term. The error below controls the whole sequence in absolute sum, so the calculation also applies to its Abel transform throughout the closed unit disk.

## The harmonic case

Let $P$ be the minimal polynomial of a nontorsion algebraic unit $\beta$ of degree $d$. Put $H=\ln M(P)>0$. Let $p$ be an odd $n$-bit prime, $b=\ln p$ and $P(x)=0\bmod p$. Use the [early mass](the-abel-transform-of-ordinary-binary-collisions-at-the-same-prime.md#two-series)

~~~math
       \zeta=\frac1{\ln\Theta_d}\sum_{k=1}^n k
                \ln\frac{\Theta_{d+k-1}\Theta_{d+k+1}}{\Theta_{d+k}^2}.
~~~

Here $\Theta_j$ sums $\exp(-\pi^2\sum_{i\lt j}y_i^2)$ over real sequences satisfying the recurrence $P$ with initial vector in $\mathbb Z^d+\mathbb Z(1,x,\ldots,x^{d-1})/p$. All positions start at zero.

For a nonempty finite set $J$ of positive integer strides let $r=|J|$. Take two independent sequences of independent fair bits $X_i,X'_i$. Define

~~~math
  C_J(j)=\Pr\left(\sum_{i\lt j}(X_i-X'_i)x^{mi}=0\bmod p
                                      \text{ for every }m\in J\right),
  \qquad R_J(j)=\ln(p^r C_J(j)).
~~~

**Harmonic estimate.** Suppose the $`m`$th powers of the conjugates of $\beta$ stay distinct for each $1\le m\le M$, as happens if no quotient of distinct conjugates is a root of unity. For $`J=\{1,\ldots,M\}`$, when $d/n$, $M\zeta$ and $M^2H\ln(eM)$ are sufficiently small with absolute cutoffs,

~~~math
  \boxed{\displaystyle
       \frac{2H}{b^2}\sum_{j\ge1}R_J(j)
          =\sum_{m=1}^M\frac1m+O\left(M\zeta+e^{-c/(M^2 H)}\right).}
                                                                         \tag{1}
~~~

For any nonempty $`J\subseteq\{M,\ldots,2M\}`$, assuming the same distinctness for $m\in J$ and the same smallness conditions, the normalized main term is $\sum_{m\in J}1/m$ with error $O(\zeta+M^{-1}e^{-c/(M^2H)})$. One can take the strides [retaining angular energy](positive-density-of-strides-retaining-angular-energy.md#the-transfer-at-one-prime) in this interval. Here and below $c,C$ denote positive absolute constants which can change.

This establishes a constraint on any proposed family with small $H$ and small early mass. The normalized joint excess grows like $\ln M$ if $M$ grows under the hypotheses of (1). A uniform upper bound for the single-stride excess divided by $b^2$ remains open.

## Arbitrary conjugates

Use the minimal polynomial $P_m$ of $\beta^m$. Put

~~~math
   e_m=[\mathbb Q(\beta):\mathbb Q(\beta^m)],\qquad
   d_m=d/e_m,\qquad s_m=m/e_m,\qquad
   a=\min_{m\in J}s_m,\quad S=\sum_{m\in J}s_m,\quad
   U=S/a,\qquad w=b/(aH).
~~~

The degree of $P_m$ is $d_m$. Its log measure is $s_mH$ because each embedding of the smaller field has $e_m$ extensions, and $P_m(x^m)=0\bmod p$ by reduction. Also $e_m\le m$, so $s_m\ge1$. The $P_m$ are pairwise coprime because they are irreducible and their log measures divided by degrees are $mH/d$, distinct as $m$ varies.

**Theorem.** Suppose $d/n$, $r\zeta$ and $SH\ln(eU)$ are sufficiently small. Then

~~~math
 \boxed{\displaystyle
    \sum_{j\ge1}\left|R_J(j)-\sum_{m\in J}(b-js_mH)_+\right|
             \ll b w\left(r\zeta+e^{-c/(SH)}\right).}                 \tag{2}
~~~

When the powers of conjugates stay distinct, $e_m=1$ and $s_m=m$. To obtain (1) and the interval estimate, use $\sum_{j\ge1}(b-js_mH)_+=b^2/(2s_mH)+O(b)$ and $1/w\ll\zeta$ from (3) below.

## The determinant at every stride

For a monic integer polynomial $A$ of degree $d_A$ put $H_A=\ln M(A)$ and write $T_j(A)$ for the lattice spanned by its first $j-d_A$ coefficient shifts in width $j\ge d_A$. Write $F_j(A)=\ln\det T_j(A)$ and $E_A(k)=F_{k+d_A}(A)-kH_A$. Use covolumes in spans and determinant one in rank zero. The excesses are nonnegative and nondecreasing by Jensen and Parseval on the Gram–Schmidt residuals.

For now assume only that $H$, $d/n$ and $\zeta$ are sufficiently small and that every $s_mH\le1/4$. Put $N=\lceil w\rceil$. We have uniformly in $m\in J$

~~~math
                        d+E_{P_m}(N)\ll b\zeta.                       \tag{3}
~~~

To see this, for $j\ge d_m$ the [Gram identity](where-the-mass-of-the-abel-series-lies-for-an-irreducible-recurrence.md#opposite-bounds-from-shifted-lattices) gives

~~~math
                           F_{mj}(P)\ge e_m F_j(P_m).                  \tag{4}
~~~

Indeed $F_{mj}(P)$ is half the log determinant of the sum of outer products of the first $mj$ power columns of $\beta$ in the power basis. Retain the $e_m$ classes of exponents $l+mi$ with $0\le l\lt e_m$ and $0\le i\lt j$. The $d$ elements $\beta^l(\beta^m)^i$ with $l\lt e_m$, $i\lt d_m$ are a rational basis by the tower of fields, and their columns in the original basis are integral. Their absolute determinant is at least one. Before applying this change of basis the retained sum of outer products is block diagonal with $e_m$ copies of the matrix for $F_j(P_m)$. Restoring the omitted columns can only increase its determinant. This proves (4).

By the [width estimates (4)–(5)](the-abel-transform-of-ordinary-binary-collisions-at-the-same-prime.md#the-determinant-near-the-bit-length), $d+E_P(n)\ll b\zeta$ and $\ln(n/d)\ge\tfrac14\ln(1/H)$. Since $m\le e_m/(4H)$ and $N\le\lceil b/H\rceil$, the same comparison gives

~~~math
           E_P(m(N+d_m))\ll b\zeta
                       \left(1+\frac{\ln e_m}{\ln(n/d)}\right).
~~~

Apply (4) with $j=N+d_m$ and subtract $Ns_mH$. The remaining linear term is $(m d_m-d)H/e_m\le d_m s_m H\le d/4$. The excess term is $E_P(m(N+d_m)-d)/e_m$, bounded by the preceding display divided by $e_m$ by monotonicity. This proves (3).

In particular the $x^m$ are pairwise distinct under these weaker assumptions. If two agreed, their two coprime polynomials would have a nonzero resultant divisible by $p$. The [resultant bound (6)](the-abel-transform-of-ordinary-binary-collisions-at-the-same-prime.md#a-resultant-prevents-a-change-of-factor-at-a-late-width) with $k=N$ would give log absolute resultant $O(d+b\zeta)\lt b$ by (3).

## A lower bound for arbitrarily many strides

Still assuming only that $H$, $d/n$, $\zeta$ are sufficiently small and $s_mH\le1/4$ for each $m\in J$, we have

~~~math
            R_J(j)\ge\sum_{m\in J}\big(b(1-C\zeta)-j s_mH\big)_+
                                             \qquad(j\ge1).           \tag{5}
~~~

Let $K_J(j)=-\ln C_J(j)$. For $j\le w$ the Shannon entropy of the single reading at $x^m$ is at most $j s_mH+C b\zeta$. When $j\lt d_m$ this follows from $j\ln2$ and (3). Otherwise form the $d_m$-dimensional integer vector of the subset sum at $\beta^m$ in its power basis. The modular reading is a function of this vector. If $G$ is the sum of the outer products of the first $j$ power columns, the covariance of the vector is $G/4$. Add independent uniform noise on the centered unit cube. The differential entropy now equals the discrete entropy since the translated cubes have disjoint interiors and volume one. The new covariance is at most $G/3$ because $G$ includes the identity from the first $d_m$ columns. The Gaussian maximum entropy bound gives at most

~~~math
          \tfrac12\ln\det G+\tfrac{d_m}2\ln(2\pi e/3)
                         = F_j(P_m)+O(d_m)\le j s_m H+C b\zeta
~~~

by the Gram identity and (3). Each reading also has entropy at most $b$. Collision entropy is at most Shannon entropy by Jensen, and Shannon entropy is subadditive over the coordinates even for the shared subset. Subtracting the resulting upper bound for $K_J(j)$ from $rb$ proves (5). For $j>w$ the right side vanishes and Cauchy–Schwarz suffices. In particular

~~~math
      \sum_{j\ge1}\left(\sum_{m\in J}(b-js_mH)_+-R_J(j)\right)_+
                \ll b\zeta\sum_{m\in J}\frac b{s_mH}\le b w r\zeta .
                                                                         \tag{6}
~~~

## An initial recurrence for the joint reading

Return to the hypotheses of (2). Write $\Lambda_j\subseteq\mathbb Z^j$ for all relations at the $r$ multipliers simultaneously. The evaluation map onto $\mathbb F_p^J$ is surjective for $j\ge r$ by Vandermonde, so $\det\Lambda_j=p^r$ there. For $u>0$ let

~~~math
       B_u(j)=\min_{L\subseteq\Lambda_j}
                  \big(\ln\det L+(j-\mathrm{rank}\,L)u\big)
~~~

and take the minimizer of greatest rank. We use the [isometric inclusion and consecutive width argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Both embeddings by padding with a zero preserve relations because all the multipliers are invertible. The argument therefore holds here. The minimizing lattice is primitive in the kernel, its translates are contained in the minimizers at all larger widths and thresholds, and after it is nonzero its codimension is nonincreasing at fixed threshold. At an unchanged codimension $D$ from width $j$ to $j+1$ the two spans are generated by the fitting shifts of a single primitive polynomial of degree $D$ with nonzero ends. The objective is nondecreasing in $j$ by intersection with the hyperplane of zero last coordinate.

Put

~~~math
         W=r\zeta,\qquad \lambda=A SH,\qquad
                        l=\left\lceil\frac{W b}{SH}\right\rceil
~~~

for a sufficiently large absolute constant $A$. By (3), $W b\gg rd\ge r$, so $l\asymp W b/(SH)$, $rd/l\ll SH$ and $l/w\ll W/U$. For $l\le j\le 2l+1$ we have $j\le w$ by smallness of $W$. By the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) and (5), for $\lambda\le\ln\sqrt2$,

~~~math
         B_\lambda(j)\le48K_J(j)\le 48jSH+C W b
                       \le C_0 W b<\min(b,\lambda j/4).
~~~

Choose $C_0$ independently of $A$ using $\lambda\le\ln\sqrt2$, then choose $A$ large and the smallness cutoffs accordingly. Throughout this interval the minimizers are nonzero, of positive codimension at most $j/4$, and saturated in $\mathbb Z^j$. Indeed the index in their saturation is a power of $p$ by primitivity in $\Lambda_j$, and is bounded by their determinant, which is less than $p$.

Thus there is a tie in codimension at widths $v,v+1$ with $l\le v\le2l$. The minimizing lattices equal $T_v(Q),T_{v+1}(Q)$ for a primitive polynomial $Q$ vanishing at all the multipliers. With $D=\deg Q$,

~~~math
          F_v(Q)\ll W b,\qquad D\ll W b,\qquad H_Q\le\lambda .         \tag{7}
~~~

The orthogonalized shifts have lengths at least the Mahler measure of $Q$ even before monicity is known, by Jensen and Parseval since the multipliers of $Q$ in the residuals are monic. Comparison with the zero lattice gives $H_Q\le\lambda$, so $Q$ has unit ends and we take it monic. For the degree bound, $D\le v/4$ and the first and last $D$ columns in a power-basis remainder matrix give two disjoint unimodular bases since the constant term is a unit. Thus $F_v(Q)\ge D\ln2/2$ by the [Gram identity](where-the-mass-of-the-abel-series-lies-for-an-irreducible-recurrence.md#opposite-bounds-from-shifted-lattices) and concavity of log determinant on the average of the two Gram matrices.

## Paying for each congruence at all later widths

Write $B(j)=B_1(j)$. We prove

~~~math
              B(j)\ge \sum_{m\in J}\min(b,js_mH)
                                         \qquad (j\ge2v).             \tag{8}
~~~

At all widths $h\ge v$ the minimizer contains $T_h(Q)$ by inclusion, so its codimension is at most $D$. Consider a tie in positive codimension $e$ from $h$ to $h+1$ with $h\ge v$. Write $G$ for the primitive polynomial of the span at this tie. Since $G$ divides $Q$, it is monic up to sign and has unit constant term. We take it monic. Write $`I=\{m\in J:G(x^m)=0\bmod p\}`$, $s=|I|$. The minimizing lattice is exactly $T_h(G)\cap\Lambda_h$ by primitivity in the kernel and monic division. Its index in $T_h(G)$ is $p^{r-s}$, since multiplying the shifts by the evaluations of $G$ leaves precisely $r-s$ nonzero rows of a Vandermonde matrix, and $h-e\ge v-D\ge r$. In particular

~~~math
              B(h)=F_h(G)+(r-s)b+e\le rb .                          \tag{9}
~~~

We claim $P_m\mid G$ for every $m\in I$. Otherwise the nonzero integer resultant of $P_m,G$ is divisible by $p$. Put $k=\min(N,h-e)$ and $Z_A=E_A(k)+d_A/2$. Then $k$ exceeds any required fixed multiple of $d,e$ by (3), (7) and $v\ge l$, decreasing the cutoffs if needed. We have $Z_{P_m}\ll b\zeta$ by (3), $Z_G\le 2rb$ by (9) and monotonicity, and $H_G\le\lambda$. The [resultant bound (6)](the-abel-transform-of-ordinary-binary-collisions-at-the-same-prime.md#a-resultant-prevents-a-change-of-factor-at-a-late-width) gives

~~~math
   b\le e s_mH+d H_G+2\sqrt{Z_{P_m}Z_G}
                   +(e Z_{P_m}+d Z_G)/k
             \ll b\big(SH+\sqrt{W}\big).
~~~

Indeed $e\ll W b$, $d\ll b\zeta$ and $k\gg W b/(SH)$. This contradicts the smallness assumptions. Hence $H_G\ge H\sum_{m\in I}s_m$ because the $P_m$ are pairwise coprime. Substitution in (9) yields

~~~math
            B(h)\ge\sum_{m\in J}\min(b,hs_mH)+e(1-SH).
~~~

For any $j\ge2v$ with $B(j)\lt rb$, there must be such a tie between $v$ and $j$, since $D\lt v$ and codimension can only decrease. Take the last one with $h+1\le j$. Then $j-h\le e$ because codimension at $j$ remains positive. The sum of minima increases by at most $(j-h)SH$, covered by the spare $e(1-SH)$. Monotonicity of $B$ proves (8). When $B(j)=rb$ the inequality holds directly. In particular $B(N)=rb$.

## Passing from the lattice to actual collisions

We record the details of applying the [Gaussian comparison across the crossing](the-total-log-excess-of-ordinary-binary-collisions-in-a-prime-cycle.md#a-comparison-across-and-beyond-the-crossing) to the joint reading. Let $V_j$ be the orthogonal complement of the span of $T_j(Q)$ for $j\ge v$ and put

~~~math
        h_j=rb-\ln\sum_{y\in V_j\cap\Lambda_j^*} e^{-\pi^2\|y\|^2}.
~~~

The three estimates needed are

~~~math
 \begin{aligned}
              R_J(j)&\ll rb e^{-cj/w} &&(j\ge 1),
           \\ B(j)-h_j&\le C D e^{-cj/w} &&(j\ge v),
           \\ h_j-K_J(j)&\le C\big(D(\lambda+qv/j)+W b e^{-cq}
                                    +j e^{-c/\lambda}\big)
                         &&(q\ge C,\ qv/j\le1/4).
 \end{aligned}                                                        \tag{10}
~~~

For the first, $B(N)=rb$ says that the whole kernel minimizes at threshold one. Thus every rank-$`i`$ sublattice of its dual has determinant at least $e^{-i}$ by comparison with the kernel of the corresponding orthogonal quotient. For a frequency $z\in\mathbb F_p^J$ put

~~~math
         f(z)=\prod_{i\lt N}\cos^2\left(\frac\pi p
                                      \sum_{m\in J}z_m x^{mi}\right).
~~~

Hölder on $k$ consecutive blocks gives $p^r C_J(kN)\le\sum_z f(z)^k$, since shifting a block permutes the frequencies by coordinatewise multiplication. The [relative Gaussian argument (4)](the-total-log-excess-of-ordinary-binary-collisions-in-a-prime-cycle.md#a-tail-bound-with-a-cost-proportional-to-the-log-of-the-prime) applies with the $p^r$ cosets of the integers in the dual, whose log inverse determinant is $rb$. It gives $R_J(kN)\ll rb e^{-ck}$. Monotonicity by Fourier inversion and $N\asymp w$ give the first line.

For the second line, when $j\lt N$ project $\Lambda_j$ onto $V_j$ to obtain $\Gamma$. By [Poisson summation (1)](retaining-all-congruences-in-the-gaussian-approximation-to-binary-collisions.md#the-gaussian-quantity),

~~~math
          h_j=F_j(Q)+D\ln\sqrt\pi-
                         \ln\sum_{\gamma\in\Gamma}e^{-\|\gamma\|^2}.
~~~

Choose a minimum determinant sublattice $L\subseteq\Gamma$, allowing the zero lattice. Its orthogonal quotient in $\Gamma$ and its dual in its span have all sublattice determinants at least one by minimality. Bounding each fiber by the centered Gaussian, applying Poisson summation on $L$ and the [weakly stable bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) gives log Gaussian sum at most $-\ln\det L+O(D)$. The preimage of $L$ in $\Lambda_j$ has log determinant $F_j(Q)+\ln\det L$ and codimension at most $D$. This gives $B(j)\le h_j+O(D)$. For $j\ge N$, restriction to each full block of length $N$ maps $`V_j\cap\Lambda_j^*`$ into $`\Lambda_N^*`$ and is injective on $V_j$ by the unit ends of $Q$. For a basis of any rank-$`i`$ sublattice its restricted Gram determinants are therefore at least $e^{-2i}$. Concavity of log determinant on their average gives determinant at least $e^{-2i}\lfloor j/N\rfloor^i$ for their sum. The same weakly stable bound after rescaling proves the second line.

For the third line, the [displacement estimate (5)](retaining-all-congruences-in-the-gaussian-approximation-to-binary-collisions.md#an-upper-bound-from-an-early-recurrence) applies to the powers of the single invertible element $`(x^m)_{m\in J}`$ in the product ring. The initial hypotheses hold by minimality of $T_v(Q),T_{v+1}(Q)$ at $\lambda$. The proof uses only the power-basis remainder matrix of $Q$ and the projection of the actual kernel, so all $r$ congruences are retained. As in the [refinement of (9)](the-total-log-excess-of-ordinary-binary-collisions-in-a-prime-cycle.md#a-comparison-across-and-beyond-the-crossing), keeping the one-dimensional normalizers in the initial block replaces $v e^{-cq}$ by $F_v(Q)e^{-cq}$. Indeed $`T_v(Q)^*`$ is spanned by projections of unit vectors by saturation, and every rank-$`i`$ sublattice has determinant at least $e^{-\lambda i}$ by minimality. The [relative Gaussian bound (7)](../2026-12-19/relative-entropy-loss-for-truncating-every-digit-in-an-additive-reading.md#a-relative-bound-on-the-dual-gaussian) therefore applies with parameter two. Now use (7).

## Summing the upper errors

For $j\ge2v$, (8) gives

~~~math
           R_J(j)-\sum_{m\in J}(b-js_mH)_+
                        \le B(j)-h_j+h_j-K_J(j).
~~~

Choose $q(j)=q_0+C_1\ln(1+j/w)$ with sufficiently large absolute constants so $e^{-cq(j)}\ll(1+j/w)^{-2}$. Take $j_0=\lceil 8q_0v\rceil$. Since $v/w\ll W/U$ and $W$ is small, $q(j)v/j\le1/4$ for $j\ge j_0$. Earlier widths cost at most $rb j_0\ll W b w$ since $r\le U$. Set

~~~math
          Y=C_2\min\big(1+\ln(r/W),1/\lambda\big)
~~~

for a large absolute $C_2$. The first line of (10) bounds the cost after $Yw$ by $O(rb w e^{-cY})$, which is $O(b w(W+e^{-c'/\lambda}))$ by the choice of $C_2$ and smallness of $\lambda\ln(eU)$.

Between $j_0$ and $Yw$ the second line of (10), the $W b e^{-cq}$ term and the $D\lambda$ term cost $O(W b w)$ by (7) and $Y\ll1/\lambda$. Also

~~~math
   \sum_{j_0\le j\le Yw} q(j)v/j
       \ll v(1+\ln(1+Y))(1+\ln(Yw/v))\ll w .
~~~

Indeed $v/w\asymp W/U$ and $Y\ll1+\ln(U/W)$, so the logarithms are absorbed by $U/W$. Finally

~~~math
     \sum_{j\le Yw} j e^{-c/\lambda}
        \ll b w\,\frac{U}{\lambda^3} e^{-c/\lambda}
        \ll b w e^{-c'/\lambda}
~~~

since $w/b=AU/\lambda$ and $\lambda\ln(eU)$ is sufficiently small. This proves the upper error in (2). Combining with (6) completes the proof.
