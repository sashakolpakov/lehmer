# The entropy of the intermediate sum in a binary collision

## A finite test for one polynomial

Let $P$ be a monic irreducible integer polynomial of degree $d$ with constant coefficient $\pm1$ whose roots are not roots of unity. Take independent uniform binary polynomials $F,G$ of length $m$, including the constant position. Write

~~~math
   B_a(m)=-\ln\Pr(P^a\mid F-G),\qquad
   \Delta_k(m)=B_k(m)-kB_1(m),\qquad
   L_k(P)=\sup_{m\ge1}\frac{\Delta_k(m)}m .
~~~

Here $a\ge1$ and $k\ge2$ are integers. By [the repetition formula (2) and finite transfer (4)](the-radius-of-the-series-of-minimum-collision-ratios.md), the logarithm of the radius in that test is the supremum of $L_k(P)$ over these polynomials. The sign needed at one fixed $k$ is $L_k(P)\le0$ for every $P$.

For a monic integer polynomial $Q$ of degree $D\ge1$ and constant coefficient $\pm1$, let $h_Q=\ln M(Q)$ and let $f_Q(j)$ be the log Euclidean volume of the coefficient vectors of $Q,TQ,\ldots,T^{j-1}Q$. Put

~~~math
   E_Q(j)=f_Q(j)-jh_Q,\qquad
   U_Q(j)=E_Q(j)+cD,\qquad c=\tfrac12\ln(13\pi e/6).
~~~

Take $f_Q(0)=0$. The increments of $f_Q$ are at least $h_Q$ by Jensen and Parseval on each monic multiple arising in Gram–Schmidt. Thus $E_Q$ is nonnegative and nondecreasing.

**Theorem.** At every integer width $M\ge1$ put $L_{k,M}=\max_{1\le j\le M}\Delta_k(j)/j$. Then

~~~math
  \boxed{\displaystyle
    L_{k,M}\le L_k(P)\le
       \max\left\{L_{k,M},
            \frac{\Delta_k(M)+kU_P(M)}{M}\right\}.}                  \tag{1}
~~~

In particular it suffices to check $\Delta_k(j)\le0$ through $M$ and $\Delta_k(M)\le-kU_P(M)$ at that one endpoint. The error in approximating the supremum by $L_{k,M}$ is at most $kU_P(M)/M$. It involves just the ordinary determinant, even for large $k$.

For $H=\ln M(P)$ one has

~~~math
     U_P(M)\le cd+(d-1)H+
        \tfrac12\left(d\ln(M+d)-\ln|\mathop{\mathrm{disc}}P|\right).     \tag{2}
~~~

This is [the Vandermonde bound](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md) on the first $M+d$ power vectors. For fixed $P$ with $u$ roots on the unit circle the sharper bound is $U_P(M)\le(u/2)\ln M+O_P(1)$, proved below.

## Conditioning the two words

We first work with any additive reading of a binary word, given by a sum of prescribed group elements over the occupied sites. Let $\mathcal C$ be the event that two independent uniform words $F,G$ have the same reading. Regard the words as real column vectors. Then

~~~math
   \mathop{\mathrm{Cov}}(F-G\mid\mathcal C)
      \preceq \mathop{\mathrm{Cov}}(F+G\mid\mathcal C)\preceq I .         \tag{3}
~~~

Condition further on their common reading $y$. The two words are now independent and identically distributed, with mean $\mu_y$. The difference and the sum have identical conditional covariances at each $y$. Their conditional means are zero and $2\mu_y$, so the law of total covariance gives the first inequality. For the second, condition instead on the entire coordinate difference $F-G$, which determines $\mathcal C$. The coordinates of $F+G-\mathbf 1$ are then independent. A position with nonzero difference gives zero, and each remaining position gives a fair sign. The covariance is diagonal with entries at most one and the mean is zero.

## A bound at any cut

Write $B_Q(j)=-\ln\Pr(Q\mid F-G)$ at length $j$. For all $m,n\ge1$,

~~~math
  \boxed{\displaystyle
     0\le B_Q(m)+B_Q(n)-B_Q(m+n)
                \le U_Q(\min(m,n)).}                                \tag{4}
~~~

The lower inequality follows by requiring collisions separately. For the upper bound assume $m\le n$. The collision probability cannot increase on adding independent positions, by convexity of the squared $\ell^2$ norm under averages of translates. Thus if $m\lt D$ the middle term is at most $m\ln 2\lt cD$.

For $n\ge m\ge D$, work in $\mathbb Z[T]/(Q)$ in the power basis. Multiplication by $T$ is unimodular, so take the two blocks on $[-m,0)$ and $[0,n)$. Let $v_i$ be the integer coordinate vector of $T^i$. On the full collision $\mathcal C$ the intermediate sum is

~~~math
   Z=\sum_{-m\le i\lt 0}(F_i-G_i)v_i
     =-\sum_{0\le i\lt n}(F_i-G_i)v_i.
~~~

Unconditionally, on each block the probability of any prescribed difference reading is at most the probability of zero by Cauchy–Schwarz applied to the reading law and a translate. Independence of the blocks gives

~~~math
   \Pr(Z=z\mid\mathcal C)\le
         \exp\big(B_Q(m+n)-B_Q(m)-B_Q(n)\big).
~~~

Therefore the middle term in (4) is bounded above by the Shannon entropy of $Z$ under the collision law.

Put $W_-=\sum_{-m\le i\lt 0}v_iv_i^{\mathsf T}$, $W_+=\sum_{0\le i\lt n}v_iv_i^{\mathsf T}$ and $A=W_-^{-1}+W_+^{-1}$. Both frames contain a basis. For any vector $w$ write $w=w_-+w_+$ and represent $w^{\mathsf T}Z$ using the negative block for $w_-$ and the positive block for $w_+$. By (3) its conditional variance is at most

~~~math
     w_-^{\mathsf T}W_-w_-+w_+^{\mathsf T}W_+w_+ .
~~~

Choosing $w_\pm=W_\pm^{-1}A^{-1}w$ gives $`\mathop{\mathrm{Cov}}(Z\mid\mathcal C)\preceq A^{-1}`$. Add an independent uniform vector in the centered unit cube. The resulting differential entropy equals the discrete entropy since distinct integer translates have disjoint interiors. The Gaussian entropy bound with the same covariance, obtained by nonnegativity of relative entropy to that Gaussian, now gives

~~~math
    \mathsf H(Z\mid\mathcal C)
     \le \tfrac D2\ln(2\pi e)-\tfrac12\ln\det A
                  +\tfrac12\ln\det(I+A/12).                          \tag{5}
~~~

Here $\mathsf H(Z\mid\mathcal C)$ denotes entropy under the law conditioned on the event.

As in [the common ellipsoid calculation](a-determinant-bound-for-disjoint-signed-representations-across-a-cut.md#counting-in-the-common-ellipsoid), the log determinant of a frame of $l\ge D$ consecutive power vectors is $2f_Q(l-D)$. Indeed for a frame starting at zero its integer kernel has as basis the fitting shifts of $Q$. The complementary minors agree up to sign by orthogonality, with proportionality of modulus one since the power basis and the complementary triangular minor of the shifts both have determinant one. Apply Cauchy–Binet and then unimodularity for other starting positions. This covers repeated factors as well. Consequently

~~~math
   -\tfrac12\ln\det A
      =f_Q(m-D)+f_Q(n-D)-f_Q(m+n-D),
~~~

using $\det A=\det(W_-+W_+)/(\det W_-\det W_+)$. Since $W_+\succeq I$,

~~~math
   I+A/12\preceq(13/12)(I+W_-^{-1}),\qquad
   \tfrac12\ln\det(I+W_-^{-1})=f_Q(m)-f_Q(m-D).
~~~

The last equality adds exactly the basis at $0,\ldots,D-1$ to the negative frame. Inserting both estimates into (5) yields

~~~math
      \mathsf H(Z\mid\mathcal C)\le
        cD+f_Q(m)+f_Q(n-D)-f_Q(m+n-D)
           \le cD+f_Q(m)-mh_Q.                                      \tag{6}
~~~

This proves (4). Counting all possible signed representations at the cut would introduce a volume loss depending on $m/D$. The conditional covariance is what permits the absolute cost $cD$ in (6).

## One endpoint controls all later lengths

The lower bound in (4) for $Q=P^k$ and the upper bound for $Q=P$ imply

~~~math
    \Delta_k(m+n)\le\Delta_k(m)+\Delta_k(n)+kU_P(\min(m,n)).
~~~

Write any $j>M$ as $j=qM+s$ with $0\le s\lt M$ and put $\Delta_k(0)=0$. Repeatedly split off one block of length $M$. There are at most $q$ cuts, each costing at most $kU_P(M)$, so

~~~math
    \Delta_k(j)\le q\big(\Delta_k(M)+kU_P(M)\big)+\Delta_k(s).
~~~

Division by $j$ proves (1), including the case $s=0$.

For each $a$ the limit $b_a=\lim_{m\to\infty}B_a(m)/m$ exists by subadditivity. Applying (4) to arbitrarily many equal blocks of size $m$ gives the explicit approximation

~~~math
    0\le B_a(m)-mb_a\le U_{P^a}(m).                                  \tag{7}
~~~

For fixed $P,a$ one has

~~~math
              U_{P^a}(m)\le \tfrac12 a^2 u\ln m+O_{P,a}(1).           \tag{8}
~~~

Indeed take the consecutive frame of length $l=m+ad$. Its power vectors as rows admit a fixed invertible column change to the columns $`(j^s\alpha^j)_{0\le j\lt l}`$, one for each root $\alpha$ of $P$ and $0\le s\lt a$. These functionals apply $`(T\,d/dT)^s`$ to a remainder and evaluate at $\alpha$. They are well defined modulo $P^a$, and their joint kernel on remainders is zero by root multiplicities and $\alpha\ne0$. For expanding roots replace $j^s$ by $(j-l+1)^s$ by a triangular change of determinant one. The column norms at an expanding root are now $O_{P,a}(|\alpha|^{l-1})$ by geometric decay from the last position. Contracting roots give bounded norms, and each neutral column has norm at most $l^{s+1/2}$. Hadamard gives (8) after subtracting $maH$, since $\sum_{s=0}^{a-1}(s+1/2)=a^2/2$.

In particular if $b_k\lt kb_1$, the endpoint condition in (1) holds for every sufficiently large $M$ at that $P$. In this case a finite search decides whether any width violates the inequality. The estimate does not establish the endpoint condition when the two rates agree.

## How large a defect can persist at long lengths

There is an absolute bound, uniform in $P$, on the limiting positive part as $k\to\infty$,

~~~math
          (b_k-kb_1)_+\ll
           \sqrt{k}\exp\left(-\frac{\pi^2 k}{8\ln 2}\right).          \tag{9}
~~~

In fact $b_k\le\min(\ln 2,kH)$. Identical words give the first bound. For the second, at length $m\ge kd$ the reading in the power basis modulo $P^k$ has covariance $W/4$ where $W$ is the frame starting at zero, $W\succeq I$. Adding the uniform unit cube as in (5) bounds Shannon entropy, hence also collision entropy, by $f_{P^k}(m-kd)+(kd/2)\ln(2\pi e/3)$. Apply (8) and take the limit.

By [the truncated Gaussian bounds (2)–(3)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs), $B_1(m)\ge m\Phi_{\pi^2}(H)$ at every length. This function increases and $0\le h-\Phi_{\pi^2}(h)\ll\sqrt h\exp(-\pi^2/(8h))$ as $h\downarrow0$. Set $t=(\ln2)/k$. If $H\ge t$ use $b_k-kb_1\le k(t-\Phi_{\pi^2}(t))$. If $H\lt t$ use $b_k-kb_1\le k(H-\Phi_{\pi^2}(H))$ and monotonicity of the error majorant. This proves (9).

For $H\ge t$ the same reasoning already gives a restriction at **every** finite width. The first $\min(m,d)$ positions are rank increases, so the same Gaussian bound there has charge $\Phi_{\pi^2}(\infty)>0$. Consequently

~~~math
   \Delta_k(m)\le
      km\big(t-\Phi_{\pi^2}(t)\big)
         - k\min(m,d)\big(\Phi_{\pi^2}(\infty)-\Phi_{\pi^2}(t)\big).
~~~

For all sufficiently large $k$, a violation in this range therefore requires $m/d\gg\sqrt k\exp(\pi^2 k/(8\ln2))$.

For arbitrary $H$ at finite widths (7) adds at most $U_{P^k}(m)/m$ to the upper bound (9) for $\Delta_k(m)/m$. The localization (1) instead uses just $kU_P(M)/M$ to control the supremum from finite observations. Neither estimate bounds the transition width uniformly over degrees or settles the sign for all polynomials.
