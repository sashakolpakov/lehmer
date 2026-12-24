# Ideal lattices and the first split at the smallest measures

One exterior norm controls the full spread of the Harder–Narasimhan slopes of an irreducible lattice action. Applied to multiplication by a unit, this gives a common bound on the number of distinct algebraic readings in each residue class of every ideal. We combine it with a diagonal ellipsoid for the signed readings to locate the first split at a lifted root.

## The count and the first split

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, with minimal polynomial $P$, conjugates $`z_i`$ and $0\lt H=\ln M(P)\le 1/100$. Write $O=\mathbb Z[\alpha]$ and use natural logarithms. For $m\ge d$ put

~~~math
 \begin{aligned}
   A_m&=\left\{\sum_{j=0}^{m-1}\epsilon_j\alpha^j:
                          \epsilon_j\in\{0,1\}\right\},\qquad S_m=\ln|A_m|,
   \\ b_i&=\min\{m,1/|\ln|z_i||\},\qquad
           R_m=\sum_i\ln(1+b_i/d),\qquad
           T_m=mH+R_m+\tfrac12 d\ln d ,
   \\ D&=\ln|\mathop{\mathrm{disc}} P|,\qquad
           E_d=d\ln(2+\ln d).
 \end{aligned}
~~~

Use $`b_i=m`$ on the unit circle. For an ideal $I$ of finite index $Q=[O:I]$ write $`S_m(I)=\ln|A_m\bmod I|`$. All implied constants are absolute.

**Theorem.** For all such $m,I$, every nonzero $`\beta\in A_m-A_m`$ satisfies the first bound below, and every coset satisfies the second.

~~~math
 \boxed{\begin{aligned}
   \ln|\mathop{\mathrm{Norm}}(\beta)|&\le T_m+O(E_d),
   \\ \ln\max_{v\in O}|A_m\cap(v+I)|
      &\le (T_m-D/2-\ln Q)_{+}+O(E_d).
 \end{aligned}}                                                       \tag{1}
~~~

Here $`u_+=\max(0,u)`$. Hadamard on the Vandermonde rows gives $`D\le d\ln d+2(d-1)H\le2T_m`$. Taking $I=O$ therefore gives $`S_m\le T_m-D/2+O(E_d)`$. If $`\ln Q\gt T_m+C E_d`$ with $C$ sufficiently large, reduction is injective on $`A_m`$ since $Q$ divides the absolute norm of each nonzero member of $I$.

Consider any sequence with $d\to\infty$ and

~~~math
       H\sim \frac94\left(\frac{\ln\ln d}{\ln d}\right)^3,\qquad
       c_*=\frac1{2\cdot12^{1/3}},\qquad
       m_0=\left\lceil\frac{c_*}3 d H^{-4/3}\ln(1/H)\right\rceil .
~~~

This is a conditional regime. No existence of such a sequence is assumed in (1). Along any such sequence $D=o(d\ln d)$ and **simultaneously for every ideal and every $`m\ge m_0`$**,

~~~math
          \boxed{\displaystyle
                 S_m(I)=\min\{\ln Q,T_m\}+o(d\ln d).}                 \tag{2}
~~~

Let $p$ be a prime along this sequence with $\liminf (\ln p)/(d\ln d)\gt2/3$. For every root $x$ of $P$ modulo $p$ write $`y_a`$ for the compatible roots modulo $p^a$ lifting $x$. These exist uniquely for large $d$ since $p$ then exceeds the absolute discriminant. For $a\ge1$ let $`\tau_a`$ be the first word length admitting two binary polynomials with equal values at $`y_a`$ modulo $p^a$ and different values at $`y_{a+1}`$ modulo $p^{a+1}$. Then uniformly in $a$ and $x$,

~~~math
           \boxed{\displaystyle
              \tau_a H+R_{\tau_a}+\tfrac12 d\ln d
                              =a\ln p+o(d\ln d).}                    \tag{3}
~~~

In particular (3) at $a=1$ refines the [first split at the particular lift](prescribing-values-and-derivatives-at-the-first-lift.md#a-single-word-that-separates-at-every-lift) in this regime. The two words may depend on the lift. The conclusion concerns the first collision that separates, with no requirement that either word be empty.

## An exterior norm bound on all slope gaps

Let $L$ be a full lattice in a real Euclidean space $V$ of dimension $d$. Rational subspaces refer to $L$. Let $A$ be an invertible linear map with $AL\subseteq L$. Define

~~~math
      h(A)=\max_{0\le k\le d}\ln\|\bigwedge^k A\|
              =\sum_{j=1}^d \ln^+\sigma_j(A)
~~~

using the Euclidean exterior norms and singular values. A lattice of log slope $s$ has log covolume equal to $s$ times its rank. It is semistable if every sublattice of rank $r$ has log covolume at least $rs$.

Use the Harder–Narasimhan filtration $`0=V_0\subset V_1\subset\cdots\subset V_q=V`$ with **increasing** log slopes $`s_i`$. Thus for $`W_i=V_i\ominus V_{i-1}`$ the lattice $`L_i=\pi_{W_i}(L\cap V_i)`$ is semistable of slope $`s_i`$, where $\pi$ denotes orthogonal projection. To construct the filtration, take a minimum-slope nonzero sublattice of largest possible rank, then continue in the orthogonal quotient. The minimum exists by discreteness of the exterior lattices and the selected sublattice is saturated. Lifting a sublattice of the quotient multiplies its determinant by the selected determinant when one includes the whole selected sublattice. Thus every nonzero sublattice of the quotient has strictly larger slope. This construction works for every Euclidean metric.

Put $`T_i'=AV_i`$ and $`g_i=\dim(V_i+T_i')-\dim V_i`$. Then

~~~math
           \boxed{\displaystyle
              h(A)\ge\sum_{i=1}^{q-1}g_i(s_{i+1}-s_i).}              \tag{4}
~~~

Consequently $`s_q-s_1\le h(A)`$ if $A$ is irreducible over the rationals, since $`g_i\ge1`$ on every proper nonzero member of the flag. The coefficient one is sharp. On the lattice with basis $(1,0),(0,t)$ for $t\gt1$ let $A$ send its first vector to its second and its second to the negative of its first. Its characteristic polynomial is $X^2+1$, and both the slope spread and $h(A)$ equal $\ln t$.

### A single minor for all the gaps

For each $i$ define

~~~math
 \begin{aligned}
   D_i&=V_i\cap A^{-1}(V_i+T_{i-1}'),\qquad E_i=V_i\ominus D_i,
   \\ Z_i&=\pi_{W_i}(T_{i-1}'\cap V_i),\qquad
      k_i=\dim E_i,\quad l_i=\dim Z_i .
 \end{aligned}
~~~

Since $`V_{i-1}\subseteq D_i`$, both $`E_i`$ and $`Z_i`$ lie in $`W_i`$. Moving from $`V_{i-1}+T_{i-1}'`$ to $`V_i+T_{i-1}'`$ adds $`\dim W_i-l_i`$ dimensions. Moving next to $`V_i+T_i'`$ adds $`k_i`$. Hence $`k_i-l_i=g_i-g_{i-1}`$ and

~~~math
             K=\sum_i k_i=\sum_i l_i,\qquad
             E=\bigoplus_i E_i,\qquad Z=\bigoplus_i Z_i .
~~~

The lattice $`\pi_{E_i}(L\cap V_i)`$ is an orthogonal quotient of $`L_i`$, since $`D_i`$ is rational. Its determinant is at most $`e^{s_i k_i}`$ by semistability applied to the kernel in $`L_i`$. Lift a basis to vectors of $`L\cap V_i`$ and write $`\widehat E_i`$ for their span. Put $`U_i=\sum_{h\le i} A\widehat E_h`$, with $`U_0=0`$. By induction,

~~~math
                         U_i+V_i=T_i'+V_i .                           \tag{5}
~~~

Indeed $`V_i=D_i+\widehat E_i`$ and $`AD_i\subseteq V_i+T_{i-1}'`$. Thus $`Z_j=\pi_{W_j}(U_{j-1}\cap V_j)`$ by (5) at $j-1$. This is contained in $`\pi_{W_j}(U_q\cap V_j)`$. The dimensions of the latter projections sum to $`\dim U_q=K`$, since the lifted bases together are independent by their leading components in the layers $`W_i`$. All these inclusions are therefore equalities.

The lattice $L'$ generated by the images under $A$ of the integral lifts lies in $L$ and spans $`U_q`$. Its graded lattices $`\pi_{W_j}(L'\cap V_j)`$ span $`Z_j`$ by rationality. They lie in $`L_j`$ and have determinants at least $`e^{s_j l_j}`$. In a basis adapted to these intersections the projection to $Z$ is block triangular. It follows that

~~~math
                         \det(\pi_Z L')\ge e^{\sum_j s_j l_j}.
~~~

To compare with $h(A)$ we may replace each integral lift by its orthogonal projection to $`E_i`$ **without changing the projected determinant**. In fact $`\pi_Z V_i=\bigoplus_{j\le i} Z_j`$ is contained in $`\pi_Z U_{i-1}`$. To see this, realize each leading $`Z_j`$ component from $`U_{j-1}\cap V_j`$ and subtract the lower components inductively. Now (5) gives

~~~math
                 \pi_Z AD_i\subseteq\pi_Z(V_i+T_{i-1}')
                                  =\pi_Z U_{i-1}.
~~~

The replacement therefore adds only combinations of earlier columns, a triangular change of determinant one. After replacement the input determinant is at most $`e^{\sum_i s_i k_i}`$, and the volume expansion of $`\pi_Z A`$ on $E$ is at most $`\|\bigwedge^K A\|`$. Taking logarithms gives $`h(A)\ge\sum_i s_i(l_i-k_i)`$, proving (4) by summation by parts.

## Counting in any diagonal metric

For an irreducible $A$ as above, any translate of $L$ and any $t\gt0$ satisfy

~~~math
 \#\{v\in b+L:\|v\|\le t\sqrt d\}
      \le \exp(O(d)+d h(A)/4)\max\{1,t^d/\det L\}.                   \tag{6}
~~~

Indeed majorize the indicator by $`e^{d/2}\exp(-\|v\|^2/(2t^2))`$. Poisson summation shows that the Gaussian sum is maximal at the centered translate. Summing over quotient fibers bounds it by the product of the Gaussian sums on $`L_i`$ at width $t$. The normalized block $`e^{-s_i}L_i`$ is unimodular and all its sublattices have determinant at least one. At width one its Gaussian sum is $`\exp(O(\dim W_i))`$ by the [weakly stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice). For width $u\le1$ use monotonicity, and for $u\ge1$ Poisson summation bounds the ratio to the sum at width one by $`u^{\dim W_i}`$. Apply this with $`u=t e^{-s_i}`$.

Write $\bar s=d^{-1}\ln\det L$. The extra log cost above $`d(\ln t-\bar s)_+`$ is at most $`\sum_i(\dim W_i)(\bar s-s_i)_+`$. By the chord bound for the convex function $`(\bar s-x)_+`$ on $`[s_1,s_q]`$, this is at most

~~~math
             d\frac{(s_q-\bar s)(\bar s-s_1)}{s_q-s_1}
                  \le \frac d4(s_q-s_1)
~~~

when $q\gt1$, and zero otherwise. This proves (6).

Return to $O$ and list all embeddings $`\sigma_i`$ with $`\sigma_i(\alpha)=z_i`$. For positive radii $`q_i`$ equal on conjugate pairs use the metric

~~~math
                \|\beta\|_q^2=\sum_i|\sigma_i(\beta)|^2/q_i^2 .
~~~

The real embedding space has conjugate coordinates paired, so each complex pair contributes twice its squared modulus before scaling. The Vandermonde determinant in these coordinates gives $`\det I=Q e^{D/2}/\prod_i q_i`$. Multiplication by $\alpha$ preserves $I$, acts irreducibly over the rationals, and has singular values $`|z_i|`$, so $h(A)=H$. Formula (6) in this metric applies to **any** choice of the radii.

## A diagonal ellipsoid for all signed words

We construct radii independent of the word with

~~~math
      \sup_{\beta\in A_m-A_m}\|\beta\|_q\ll1,\qquad
      \sum_i\ln(q_i/\sqrt d)\le T_m+O(E_d).                          \tag{7}
~~~

For a polynomial $F$ on $m$ sites with coefficients in $`\{-1,0,1\}`$ use either $G=F$ at $`|z_i|\le1`$ or $G(X)=X^{m-1}F(1/X)$ at $`|z_i|\gt1`$. With $`\xi_i=z_i/\max(1,|z_i|)^2`$,

~~~math
            |F(z_i)|\le \max(1,|z_i|)^m |G(\xi_i)|.
~~~

Here the coefficients are real. Group the indices separately on these two sides. On each side take one group $`b_i=m`$ with $B=m$. For $`b_i\lt m`$ make groups $`B\le b_i\lt2B`$ for dyadic $B=2^k$, $k\ge0$. Within a group partition the angles into $\lceil 2\pi B\rceil$ equal arcs. For each occupied cell $c$ write $`n_c`$ for its occupancy and $`B_c=B`$.

For each group separately we have

~~~math
               \sum_{c}\max_{i\in c}|G(\xi_i)|^2\ll B^2.             \tag{8}
~~~

For a noncapped group use the outer circle of radius $r=e^{-1/(4B)}$. The mean of $`|G|^2`$ there is $O(B)$ by Parseval, and $`1-|\xi_i|/r\asymp1/B`$. For a capped group use $r=e^{1/m}$, with mean $O(m)$ and $`1-|\xi_i|/r\asymp1/m`$. In both cases subharmonicity bounds each selected maximum by the Poisson integral on this circle. For a fixed boundary angle the sum of the kernels for one node per occupied cell is $O(B)$, since a cell $j$ steps away around the circle contributes $O(B/(1+j^2))$ using the shorter distance. Integrating gives (8).

The occupancy estimate needed for the product is

~~~math
                \sum_c n_c^2\min(1,B_c/d)^2\ll d\ln(2d).             \tag{9}
~~~

For $i\ne j$ the distance inequality

~~~math
   |z_i-z_j|\le \max(1,|z_i|)\max(1,|z_j|)|1-\bar\xi_i\xi_j|
~~~

follows by folding into the disk, using $`|z-w|\le|1-\bar z w|`$ there. Hence the sum of $`\ln|1-\bar\xi_i\xi_j|`$ over **ordered** distinct pairs is at least $D-2(d-1)H$. For $\rho=e^{-1/d}$ the sum of $`\ln|1-\rho\bar\xi_i\xi_j|`$ over all ordered pairs is nonpositive, by expansion as $`-\sum_{k\ge1}\rho^k|\sum_i\xi_i^k|^2/k`$. The diagonal entries are at least $\ln(1-\rho)$. Thus the total change on distinct pairs is at most $d\ln d-D+O(d)$.

On each such pair, with $`w=\bar\xi_i\xi_j`$, the identity

~~~math
             |1-\rho w|^2=\rho|1-w|^2+(1-\rho)(1-\rho|w|^2)
~~~

gives a log change at least $-1/(2d)$. For two points in the same cell we have $`|1-w|\ll1/B_c`$, so the change is at least $`-1/(2d)+c_0\min(1,B_c/d)^2`$ for an absolute $`c_0\gt0`$. Summing and adding the $d$ diagonal terms proves (9).

Use weight $`\lambda_c=1`$ on the capped groups and $`\lambda_c=(1+k)^{-2}`$ on dyadic groups of index $k$. Initially set

~~~math
             q_i=\max(1,|z_i|)^m B_c\sqrt{n_c/\lambda_c}
                              \qquad(i\in c).
~~~

The first part of (7) follows from (8) and the summable group weights. For the product put $`\mu_c=\min(1,B_c/d)`$. Then

~~~math
 \begin{aligned}
      \sum_i\ln(q_i/\sqrt d)
      &=mH+\tfrac12 d\ln d+\sum_c n_c\ln^+(B_c/d)
        \\ &\quad+\tfrac12\sum_c n_c\ln(n_c\mu_c^2)
                   +\tfrac12\sum_c n_c\ln(1/\lambda_c).
 \end{aligned}
~~~

The first cell sum is at most $`R_m`$. The second is $`O(E_d)`$ from above by Jensen and (9). For the last, the [disjoint pair bound (4)](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-cost-of-close-pairs) gives $`\sum_{b_i\lt m}\ln b_i\ll d\ln(2d)`$. Thus the sum of the dyadic indices over the nodes is $O(d\ln(2d))$, and Jensen bounds the last sum by $`O(E_d)`$ as well. Finally replace the radii of conjugate pairs by their geometric mean. This preserves the product and can only decrease the squared norm on real readings. This proves (7).

The arithmetic-geometric mean inequality on the $d$ squared normalized coordinates of a signed reading yields the norm bound in (1). For the second bound translate a nonempty coset intersection by one of its members and apply (6) to $I$ at $t=C/\sqrt d$ using (7). This proves (1).

## The location of the transition

In the regime of (2) we have $`c_*d H^{-1/3}\ln(1/H)\sim\tfrac12 d\ln d`$. The [radial lower bound (12)](../2026-12-21/the-radial-contribution-and-the-largest-folded-minor.md#preserving-an-earlier-excess-above-the-full-radial-term) therefore gives $`S_m\ge T_m-o(d\ln d)`$ at every $`m\ge m_0`$. Comparison with (1) for $I=O$ gives $D=o(d\ln d)$ and $`S_m=T_m+o(d\ln d)`$. Dividing $`|A_m|`$ by the maximum coset count in (1) gives the lower bound of (2). The upper bound is immediate from $`S_m(I)\le\min(\ln Q,S_m)`$.

For (3) take $`I_a`$ the kernel of evaluation at $`y_a`$ modulo $p^a$, of index $p^a$ since constants suffice. These ideals are nested. A split exists at width $m$ exactly when $`S_m(I_{a+1})\gt S_m(I_a)`$. The function $`T_m`$ increases without bound and its increments are at most $H+d/m$, by the definition of $`R_m`$. Also $`m_0 H\sim d\ln d/6`$ and $`R_{m_0}\le d\ln(1+m_0/d)=o(d\ln d)`$, whence $`T_{m_0}\sim(2/3)d\ln d`$.

Consequently (1) gives injectivity on distinct algebraic readings through $`m_0`$, including the shorter words by padding. It gives $`T_{\tau_a}\ge a\ln p-O(E_d)`$ whenever a split first occurs. For the other direction take $`\epsilon_d\downarrow0`$ slowly enough that the uniform error in (2) is at most $`\epsilon_d d\ln d/2`$. Choose the first $`m\ge m_0`$ with $`T_m\ge a\ln p+\epsilon_d d\ln d`$. The overshoot is bounded by the increment estimate. Since $`\ln p\gt\epsilon_d d\ln d`$ for large $d$, (2) yields $`S_m(I_{a+1})\gt a\ln p\ge S_m(I_a)`$. This proves existence and (3) at every depth. The argument gives no uniform lower bound on $H$.
