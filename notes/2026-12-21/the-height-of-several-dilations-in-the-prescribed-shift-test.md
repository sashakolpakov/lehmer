# The height of several dilations in the prescribed shift test

## The gain for the actual visits

Use the [test with a shift determined by the size of the set](one-shift-determined-by-the-size-of-the-set.md#a-single-sum-of-two-sets). Write $Z=W$ for the actual modular visits or $Z=A$ for the compatible subset. Put

~~~math
 S=\ln|Z|,\qquad r(Z)=\lceil S/\ln2\rceil,\qquad
 \gamma(Z)=\frac1S\ln\frac{|Z+x^{r(Z)} Z|}{|Z|}.
~~~

Let $G$ be the selected polynomial of degree $D$ at width $n$, $P$ its irreducible factor vanishing at the selected multiplier $x$ modulo the prime, and $\alpha$ a root of $P$. Write

~~~math
 d=\deg P,\qquad H=\ln M(P),\qquad t=t_n,\quad
 h=\ln M(G),\quad Y=n(t-h),\quad \Lambda=\ln(n/D).
~~~

Here $t_n$ is the minimum log volume per fitting shift. We prove a relative lower bound as $t\to0$ at the widths with $G=PC$, where $C$ is any cyclotomic product including the empty product, with repetitions allowed. At these widths $h=H$.

**Theorem.** Uniformly for either choice of $Z$ and every $0\le r\le n$ at these widths,

~~~math
 \boxed{\displaystyle
     \ln\frac{|Z+x^r Z|}{|Z|}\ge(1-o(1))\min(S,rH).
 }                                                                    \tag{1}
~~~

In particular

~~~math
       \gamma(Z)\ge (1-o(1))H/\ln2,\qquad
                       \gamma(Z)\gg H+d/S.                            \tag{2}
~~~

This removes the additive $1/\Lambda$ loss on the lower side of [the earlier estimate (9)](one-shift-determined-by-the-size-of-the-set.md#when-there-is-a-single-noncyclotomic-factor). The relative estimate applies even if $rH$ tends to zero. There is no assumption on how the representatives for $W$ at the different visits were chosen.

The [reciprocal symmetry argument](reciprocal-symmetry-for-two-lifts-at-any-separation.md#the-logarithmic-shift) also proves (1) for the compatible subset with any number of noncyclotomic factors. We allow ratios for which multiplication and reciprocal reflection are unrelated. In particular at the widths of the theorem, two prescribed scalar dilations give the bound

~~~math
 \boxed{\displaystyle
   \ln\frac{|(c-1)\cdot Z+c x^r\cdot Z|}{|Z|}
       \ge (1-o(1))\min\{S,rH+d\ln(c-1)\}
                  \qquad (2\le c\le e^{n/4},\ c\in\mathbb Z).
 }                                                                    \tag{3}
~~~

The dots denote scalar multiplication of individual elements. For example the left side is bounded above by the gain from the sum of $2c-1$ copies of $\bigcup_{i=0}^r x^i Z$. This gives the arithmetic and shift contributions together even for the original visits.

The main ingredient is a finite intersection estimate at the single irreducible factor. It applies to **all** sufficiently large widths, including those where several noncyclotomic factors occur. It charges all denominator conditions at once and uses the excess of the shift volume of $P$ in place of a bound from a surrounding Euclidean ball.

## The common denominators

Put $K=\mathbb Q(\alpha)$, $\mathcal O=\mathbb Z[\alpha]$. For any finite list $u_0=1,u_1,\ldots,u_k\in K$, let $b$ be the least positive integer clearing the coefficients of

~~~math
   F(T_0,\ldots,T_k)=\prod_{\sigma:K\to\mathbb C}
                      \left(\sum_{j=0}^k T_j\sigma(u_j)\right)
                             \in\mathbb Q[T_0,\ldots,T_k].
~~~

For $`0\in J\subseteq\{0,\ldots,k\}`$ put

~~~math
    L_J=\ln b+\sum_\sigma\ln\max_{j\in J}|\sigma(u_j)|.
~~~

For the pair $(1,u)$ and both indices write $L(u)$ for this number. Two useful facts are

~~~math
 \begin{aligned}
    [\mathcal O:I]&\ge b,\qquad
       I=\{z\in\mathcal O:u_j z\in\mathcal O\ \text{for all }j\},
     \\ L(u^m)&=m L(u)\qquad (m\ge1).
 \end{aligned}                                                       \tag{4}
~~~

Indeed $I$ has finite index by clearing denominators of the finitely many $u_j$. In the power basis let $B$ be a basis matrix of $I$, and $M_j$ the multiplication matrices. Each $M_j B$ is integral, so $F\det B=\det(\sum T_j M_j B)$ is integral. This proof works directly in the order.

For the second identity the archimedean assertion is immediate. Write $f_u(T)=\prod_\sigma(1-T\sigma(u))$. With $b$ the denominator for this pair, $b f_u$ is a primitive integral polynomial by minimality of $b$ and the constant term $b$. For the $`m`$th roots of unity $\zeta$,

~~~math
                \prod_{\zeta^m=1} b f_u(\zeta T)
                          =b^m f_{u^m}(T^m).
~~~

The left side has algebraic integer coefficients and the right side rational ones. The product is primitive over the integers, since after reducing in the cyclotomic integers at any prime ideal over a rational prime, each factor remains nonzero as a polynomial. The denominator for $u^m$ is thus $b^m$, proving (4).

## An intersection estimate at the irreducible factor

Let $f_P(w)$ be the log volume of the shifts of $P$ fitting in width $w$. In the notation of the [cyclotomic deletion estimate](the-cost-of-the-cyclotomic-part-at-an-irreducible-minimum.md#deleting-the-cyclotomic-factors) put

~~~math
                         E_P=f_P(n+d)-nH .
~~~

The [exact lift at the chosen prime](covering-the-orbit-body-by-rounding-one-relation.md#complete-residue-systems-inside-the-actual-set) identifies $W$ with $\widetilde W\subset\mathcal O$. Write $\Delta=\widetilde W-\widetilde W$. For every list as above,

~~~math
 \boxed{\displaystyle
  \ln\#\{z\in I:u_jz\in\Delta\ \ (j\in J)\}
        \le (E_P-L_J)_++O\left(d\ln(2|J|D/d)\right).
 }                                                                    \tag{5}
~~~

The constant is absolute. The number of additional integrality conditions outside $J$ does not enter the error.

For $w\ge n$ give $K\otimes_{\mathbb Q}\mathbb R$ the Euclidean quotient norm $`\|\cdot\|_w`$ of the width-$`w`$ power basis map from $\mathbb R^w$. In this metric $\mathcal O$ has covolume $e^{-f_P(w)}$ by completion of a basis of the integral kernel. For $z\in\Delta$,

~~~math
                   \|z\|_n,\ \|\alpha^n z\|_n\le40000\sqrt D .
~~~

In fact take the differences of the representatives at the two endpoint visits. Their readings lift to the claimed elements by the [small norm test (2)](expansion-of-consecutive-trajectories-by-a-dilation-and-a-shift.md#lifting-exactly-the-sums-being-tested), and projection off the fitting multiples of $P$ only decreases the projection norm for $G$.

Consider $I$ in the varying metric

~~~math
 |z|_w^2=\sum_{j\in J}
                 \big(\|u_j z\|_w^2+\|\alpha^n u_jz\|_w^2\big).
~~~

Let $N_w$ have greatest rank among minimum determinant sublattices of $I$, allowing the zero lattice of determinant one. As in the [two-time lattice argument](a-lower-bound-for-sums-of-shifted-full-orbits.md#a-minimizing-sublattice-becomes-an-ideal), both $1$ and multiplication by $\alpha$ take $N_w$ into $N_{w+1}$. Indeed $I$ is preserved by $\alpha$ and both maps contract on increasing $w$, by padding each representative on the appropriate side. Every orthogonal quotient of $N_w$ by a primitive sublattice has determinant at most one, while every positive rank sublattice in the projection of $I$ off $N_{w+1}$ has determinant strictly greater than one, by lifting. Thus the images lie in the next minimizing span and saturation gives the inclusions.

At some $n\le w\le n+d$ the two consecutive ranks agree. Their common rational span is invariant under $\alpha$, hence is zero or $K$ by irreducibility. Consequently $N_w$ is zero or $I$. The minimum determinant at $n$ is at least the one at $w$ by contraction.

At this width, going from the single norm to $|\cdot|_w$ multiplies volume by at least

~~~math
                     e^{nH}\prod_{\sigma}\max_{j\in J}|\sigma(u_j)|.
~~~

To see this, put the maps of multiplication by $u_j$ and $\alpha^n u_j$ in a common upper triangular form in a complex orthonormal basis for the single norm. Such a basis comes from orthogonalizing a common eigenbasis in order. The diagonal lists are the embeddings in the same order. Stack these matrices vertically. In orthogonalizing column $i$, row $i$ in each block is unaffected by subtracting the earlier columns. The residual length is at least the largest modulus of the entries on those rows, namely $\max(1,|\sigma_i(\alpha)|^n)\max_{j\in J}|\sigma_i(u_j)|$. Their product gives the assertion, since the real volume multiplier is the square root of the same Gram determinant.

Now (4), $f_P(w)\le f_P(n+d)$ by Jensen and the volume bound give

~~~math
                -\ln\det N_n\le (E_P-L_J)_+ .
~~~

Finally the number of lattice points in a ball of radius $\sqrt d$ centered at zero in a rank-$`d`$ Euclidean lattice is at most $\exp(O(d))$ divided by the minimum sublattice determinant. This is the [Gaussian estimate in the proof of (6)](covering-the-orbit-body-by-rounding-one-relation.md#the-ranks-seen-by-different-digit-ranges), using the dual of a least determinant sublattice and the projection off it. Our points have $|z|_n\le40000\sqrt{2|J|D}$. Rescale lengths by $a=\sqrt d/(40000\sqrt{2|J|D})$. Each sublattice determinant in the new metric is at least $a^d$ times its original value. This proves (5).

For instance, let $u_j=F_j(\alpha)/F_0(\alpha)$ for integral polynomials of degree at most $n$ and coefficient one-norm at most $e^{n/4}$, with $F_0(\alpha)\ne0$. Then (5) bounds the log count of $y$ for which $F_j(x)y\in W-W$ for every $j$. Indeed lift $F_0(x)y$ to $z\in\Delta$. It determines $y$ since $F_0(x)\ne0$. The relations with the other lifted differences hold over $K$ by the same small norm test on the two cross-products. It is enough to include in $J$ the index zero and one maximizing index per embedding, while retaining all integrality conditions in $I$.

## Iterating a single ratio before reduction

For $u\in K^\times$, fix $\widetilde Z$ equal to the lift of $Z$ and write

~~~math
        g(u)=\ln|\widetilde Z+u\widetilde Z|-S,\qquad
        R=(E_P-S)_++C_0d\ln(4D/d)
~~~

with $C_0$ an absolute constant sufficiently large for (5). For each integer $m\ge1$ subtract a fixed representation in a fiber of addition with multiplier $u^m$. One entry difference $z$ determines the pair and $z,u^m z\in\Delta$. By (4) and (5) the log size of the fiber is at most $(E_P-mL(u))_++C_0d\ln(4D/d)$. Using the triangle inequality for differences along the symmetric sets $\widetilde Z,u\widetilde Z,\ldots,u^m\widetilde Z$ gives $g(u^m)\le m g(u)$. Thus

~~~math
                 m g(u)\ge \min(S,mL(u))-R .
~~~

For $0<L(u)\le S$ take $m=\lfloor S/L(u)\rfloor$, and for $L(u)>S$ take $m=1$. In either case

~~~math
           g(u)\ge (1-2R/S)\min(S,L(u)).                              \tag{6}
~~~

The zero height case follows by inclusion. The iteration in (6) is entirely in $K$. For $u=F_1(\alpha)/F_0(\alpha)$ as above, $F_1(\alpha)\ne0$, its left side equals $\ln|F_0(x) Z+F_1(x) Z|-S$ by the small norm test. Only this one sum needs to lift.

If $G=PC$ and $t\to0$, the [comparison (1) after removing the cyclotomic part](the-cost-of-the-cyclotomic-part-at-an-irreducible-minimum.md#deleting-the-cyclotomic-factors) gives $E_P=Y+O(D+\sigma\ln(1/\sigma)Y)$, with $\sigma=h+(t-h)/\Lambda$. By the [orbit count and degree estimate](a-convex-body-for-every-shift-at-every-width.md#a-subset-in-the-same-prime-cycle) we have $D=o(Y)$ and $S\ge\ln|A|\ge Y-O(D+Y/\Lambda)$. Thus $R=o(S)$ uniformly. For $u=\alpha^r$, $L(u)=rH$ because $\alpha$ is a unit. This proves (1), and [the addition bound (3)](one-shift-determined-by-the-size-of-the-set.md#a-lower-bound-from-addition-alone) supplies the $d/S$ term in (2).

For $u=c\alpha^r/(c-1)$ the denominator $b$ equals $(c-1)^d$. Indeed this clears the coefficients by integrality, and the norm of $\alpha^r$ is a unit, so the coefficient of the $`d`$th power of the second variable requires that entire denominator. Hence $L(u)\ge d\ln(c-1)+rH$, proving (3).

Whenever several short polynomial ratios all reduce to the same $x^r$, the small norm test forces every one of their values in $K$ to equal $\alpha^r$. Then $I=\mathcal O$ and $b=1$ for that list. Distinct written denominators in these particular coincidences give no extra index. The estimate (2) still allows the lower exponent to tend to zero with $H$ and $d/S$.

## The additional contribution of a determinant at two times

There is a finite refinement of (6) for the ordinary shift, including at widths with several noncyclotomic factors. Put $w=n+d$ and let $V$ be the matrix of columns $1,\alpha,\ldots,\alpha^{w-1}$ in power basis coordinates, $Q=VV^{\mathsf T}$ and $U$ the matrix of multiplication by $\alpha$. Define

~~~math
   B(N)=\tfrac12\ln\det\big(Q+U^N Q(U^N)^{\mathsf T}\big)
                       -f_P(w)-NH \qquad(N\ge0).
~~~

Then $B(N)\ge0$. For any $1\le r\le n$ and integer $m\ge1$, write $g_r=\ln(|Z+x^r Z|/|Z|)$. We have

~~~math
 \boxed{\displaystyle
 m g_r\ge S-\big(E_P-mrH-B(n+mr)\big)_+
                     -O\big(d\ln(4D/d)\big).
 }                                                                    \tag{7}
~~~

Thus a large value of this extra determinant contribution at even one of the indicated powers strengthens the lower bound. No upper bound on $m$ is required.

To see this, in the fiber estimate for $u=\alpha^r$ retain only the constraints on $z$ and $\alpha^{n+mr}z$. With $N=n+mr$ use the lattice $\mathcal O$ with the pair norm of $z,\alpha^N z$ and the same consecutive rank argument as in (5). If its minimum determinant at $n$ is below one, then at the equal ranks the minimizing lattice is the whole order. This remains true at $w=n+d$ by nesting, so the original minimum is at least the full determinant at $w$.

In power basis coordinates the single norm squared has matrix $Q^{-1}$ by least norm lifting. The squared determinant of the whole order in the pair norm is therefore

~~~math
 \det\big(Q^{-1}+(U^N)^{\mathsf T}Q^{-1}U^N\big)
           =\frac{\det\big(Q+U^N Q(U^N)^{\mathsf T}\big)}{(\det Q)^2}.
~~~

This follows by factoring $Q^{-1}$ and using $\det(I+AB)=\det(I+BA)$. Since $\det Q=e^{2f_P(w)}$, the log determinant is $-E_P+mrH+B(N)$. The triangular volume estimate for the two maps $1,\alpha^N$ gives $B(N)\ge0$. Apply the same ball count and triangle inequality as before to obtain (7).

If $mr\le d$, the two column intervals in this determinant together cover all powers through $w+N-1$. Thus $B(N)\ge E_P(n+N)-E_P(n)$, with $E_P(v)=f_P(v+d)-vH$. At larger spacings the intervening columns are missing, and (7) uses the determinant with precisely those two blocks.

There is a second gain in (7). We may replace $B(n+mr)$ by $\max(B(n+mr),B(n))$. Indeed retain all four maps $1,\alpha^n,\alpha^{mr},\alpha^{n+mr}$, use the pair metric for $1,\alpha^n$ first, then apply the triangular estimate to $1,\alpha^{mr}$ **in that pair metric**. At $w=n+d$ the first change multiplies volume by $e^{nH+B(n)}$, and the second by at least $e^{mrH}$. The same rank argument at these four maps proves the assertion.

In fact the same two steps work for the entire list in (5). The first uses the pair $1,\alpha^n$ and the second uses all $u_j$ with $j\in J$, giving the additional factor $\prod_\sigma\max_{j\in J}|\sigma(u_j)|$. Apply nesting in the metric of the full list, so that in the nonzero case the whole lattice $I$ minimizes at $w=n+d$. Consequently **both (5) and (6) hold with $E_P$ reduced to $E_P-B(n)$**, which is at most $2f_P(n+d)-f_P(2n+d)$. No smallness of $t$ is needed for this refinement.

## Using every intermediate visit

At the same $w=n+d$, let $p_i\ge0$ satisfy $\sum_{i=0}^n p_i=2$ and set

~~~math
 B_*=\max_{(p_i)}
 \left\{\frac12\ln\det\left(\sum_{i=0}^n p_i
                        (U^i)^{\mathsf T}Q^{-1}U^i\right)
                         +f_P(w)-nH\right\}.
~~~

The maximum exists by compactness and positive definiteness. Taking $p_0=p_n=1$ gives $`B_*\ge B(n)`$. In (5) and (6) we can use $`E_P-B_*`$, still with the same error. Indeed use the maximizing weights fixed throughout the consecutive rank argument. At each running width $v$ replace the norm on $I$ by

~~~math
               \left(\sum_{j\in J}\sum_{i=0}^n
                             p_i\|\alpha^i u_jz\|_v^2\right)^{1/2}.
~~~

The two contraction maps still apply. Every point being counted has the same radius bound as before by lifting the representatives at every time. At width $w$ the first change of volume in the preceding argument now supplies the factor $`e^{nH+B_*}`$.

For a finite consequence, (5) with just the identity gives $`S\le(E_P-B_*)_++O(d\ln(2D/d))`$. Whenever $G=PC$ and $t\to0$, this forces $`B_*=o(S)`$, since $E_P=S+o(S)$ by the cyclotomic comparison, the lower bound for $A$ and the [upper bound (5) on actual visits](one-shift-determined-by-the-size-of-the-set.md#a-bound-for-the-original-visits). Thus near-minimal inputs must satisfy the determinant bound simultaneously for **every** distribution of the weights on their visits.
