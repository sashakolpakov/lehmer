# A uniform cover by one binary progression in every ideal quotient

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, let $O=\mathbb Z[\alpha]$, and put $H=\ln M(\alpha)$. Take a positive integer stride $q\ge1$ with

~~~math
          \mathbb Q(\alpha^q)=\mathbb Q(\alpha),\qquad qH\le10^{-10}.
~~~

All constants below are absolute. We allow the native reading in $O$ or reduction modulo **any** nonzero ideal $I$ in $O$. Put $D=[O:I]$ in the latter case and $D=\infty$ in the former. For $m\ge1$ let $A$ be all subset sums on the first $qm$ powers of $\alpha$. Let $B$ use just $k$ of the $m$ positions

~~~math
                   j,\ j+q,\ \ldots,\ j+(m-1)q,\qquad 0\le j\lt q,
                   \qquad |2k/m-1|\le1/64 .
~~~

For each conjugate $\beta$ of $\alpha$ put $r_\beta=|\ln|\beta||$. Define

~~~math
             V_{q,m}=e^{qmH}\prod_\beta \min\{m,1/(qr_\beta)\}
~~~

using $1/0=\infty$. Nonreal roots are counted separately.

**Theorem 1.** At every width, simultaneously for all the indicated strides, offsets and counts,

~~~math
     \boxed{\displaystyle
       |B|\ge (Cd)^{-d}\min\{D,V_{q,m}\},
        \qquad |A+B|\le (Cdq)^d |B| .}                                \tag{1}
~~~

In particular there is a set $T\subseteq A$ of size at most $(Cdq)^d$ such that

~~~math
                        A\subseteq T+B-B .                            \tag{2}
~~~

The representatives $T$ can be chosen before reduction and then used in every quotient. With the discriminant estimate [(11)](#a-smaller-number-of-translates-using-the-discriminant), the bound on their number improves to $(Cq\sqrt{d\ln(2d)})^d$. When $D\le V_{q,m}$ the whole quotient can be covered by $(Cd)^d$ translates of $B-B$ with representatives in the quotient.

For a degree-preserving stride of order $1/H$ this compares the full set with any single progression up to a log loss $O(d\ln(d/H))$, regardless of width or root separation. For example at any prime reduction, if $V_{q,m}\ge p$, the differences on the progression alone, with equal counts on both sides, cover the field after at most $(Cd)^d$ translations. This is a uniform estimate with a loss in degree. The [exact covering theorem](every-compatible-order-point-and-ideal-class-at-a-fixed-binary-cardinality.md) instead gives full coverage with source-dependent constants under a unit-circle hypothesis.

The arithmetic gain behind (1) keeps the full contribution of each neutral and nearly neutral root **in addition** to the exponential term and an earlier support bound.

## Preserving volume and earlier counts together

In this section write $\gamma$ for any nontorsion unit of degree $d$ with $h=\ln M(\gamma)\le10^{-10}$. Work in its order before reduction. Write $Y_N$ and $Y_{N,k}$ for the support sizes with arbitrary count and with count $k$, respectively. Define

~~~math
      R_N=\sum_{\xi}\ln^+\!\left(\frac{\min(N,1/r_\xi)}d\right),
      \qquad r_\xi=|\ln|\xi|| ,
~~~

where $\xi$ runs through the conjugates of $\gamma$ and $\ln^+x=\max(0,\ln x)$.

**Theorem 2.** For $|2k/N-1|\le1/64$,

~~~math
                \ln Y_{N,k}\ge Nh+R_N-Cd .                           \tag{3}
~~~

For every integer $d\le l\le10^{-10}N$ one can add to the right side, after an absolute increase in $C$,

~~~math
                \ln Y_l-10^9 l h-d\ln(l/d)-\ln(l+1).                 \tag{4}
~~~

Thus the [fourth-root bound](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) gives, as $N/d$ tends to infinity and $h$ tends to zero,

~~~math
   \ln Y_{N,k}\ge Nh+R_N+
        c d\min\!\left\{(N/d)^{1/4}\ln^{3/4}(N/d),
                                   h^{-1/3}\ln(1/h)\right\}.          \tag{5}
~~~

Indeed use $l=\lfloor\epsilon\min(N,d h^{-4/3}\ln(1/h))\rfloor$ with a sufficiently small fixed $\epsilon$. At $W=l/d$ the earlier support has log size at least $c_0 d W^{1/4}\ln^{3/4}W$. The linear cost relative to $d W^{1/4}\ln^{3/4}W$ is $10^9 h(W/\ln W)^{3/4}=O(10^9\epsilon^{3/4})$ by monotonicity for $W>e$. The other losses are $o(d W^{1/4}\ln^{3/4}W)$. This proves (5). For units with a conjugate on the circle the term $R_N$ continues to grow with $N$ after the minimum has reached its second branch.

The proof compares full-dimensional volumes at two widths. A short vector in the real span of the relation lattice puts the entire rounding error inside the shorter body. If one has to wait for this vector, the earlier binary support pays for that delay.

## Volume growth by a triangular change of coordinates

For an invertible real matrix $S$ of size $d$ with eigenvalues $\lambda_i$, any convex body $K$ and any integer $a\ge1$,

~~~math
       \mathop{\mathrm{vol}}\!\left(\sum_{j=0}^{a-1}S^j K\right)
          \ge\mathop{\mathrm{vol}}(K)
                       \prod_{i=1}^d\sum_{j=0}^{a-1}|\lambda_i|^j.     \tag{6}
~~~

Here the sum on the left is a Minkowski sum. We give the argument because a comparison with a box inside $K$ could cost an extra factor exponential in $d\ln d$.

Use orthogonal coordinates putting $S$ in upper block triangular real Schur form with diagonal blocks of size one or two. First replace the fibers of $K$ along the first block by centered balls of the same volume, leaving empty fibers empty. Denote the result by $K'$. It is a convex body by the Brunn–Minkowski inequality on sections, of the same volume by integration. For a nonempty zero-volume fiber use the singleton at zero. Let $S'$ be obtained by replacing this diagonal block $J$ by $rI$ for its common eigenvalue modulus $r$ and setting the other entries in this block row to zero.

Performing the same fiber replacement on the body on the left in (6) produces a body containing $\sum_{j<a}(S')^j K'$. In fact fix the complementary coordinates of one input to each summand. These determine the complementary output. The fiber there contains a translate of the sum of the images of the chosen input fibers by $J^j$. Since $|\det J|=r^{\dim J}$, Brunn–Minkowski gives a ball radius after replacement at least the sum of their radii weighted by $r^j$. This also works with singleton replacements by inclusion of a translate when a fiber has zero volume.

Repeat with the next block, since the earlier blocks are now uncoupled. At the end we have a diagonal positive matrix $S_0$ and a body $K_0$ of the original volume. Choosing the same point in each summand shows that the final Minkowski sum contains $(\sum_{j<a} S_0^j)K_0$. This proves (6).

Represent multiplication by $\gamma$ by $S$ in the real extension of the power basis, write $b$ for the element one, and put $Z_L=\sum_{i=0}^{L-1}[-1,1]S^i b$. Let $t\ge d$, $N\ge1000t$, $L=N-200t-1$, $B_0=201t$ and $a=\lfloor L/B_0\rfloor$. Since $Z_L$ contains $a$ consecutive copies of $Z_{B_0}$ transformed by $S^{j B_0}$, (6) gives

~~~math
       \ln\frac{\mathop{\mathrm{vol}} Z_L}{\mathop{\mathrm{vol}} Z_{B_0}}
          \ge Nh-603t h+R_N-d\ln(t/d)-C d .                         \tag{7}
~~~

Indeed factor out the largest terms in each geometric sum. Their product is $e^{(a-1)B_0 h}$ with $(a-1)B_0\ge N-603t$. What remains at $\xi$ is at least a constant times $\max(1,\min(N,1/r_\xi)/t)$ by summing the first terms of $\sum_{j<a} e^{-j B_0 r_\xi}$, since $a\gg N/t$. Replacing $t$ by $d$ in those logarithms costs at most $d\ln(t/d)$.

## Locating a usable real relation

Use the integer kernel of the list $(\gamma^i,1)$, $0\le i<t$, in $O_\gamma\times\mathbb Z$ with $O_\gamma=\mathbb Z[\gamma]$. At threshold $\lambda=1/200$ take a greatest-rank minimizer of

~~~math
              (t-\mathop{\mathrm{rank}} M)\lambda+\ln\det M
~~~

over sublattices $M$ of this kernel, with Euclidean covolume and $\det0=1$. Let $t_0$ be the first width with nonzero minimizer, allowing infinity. At every width $u<t_0$ the [ordinary binary atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives

~~~math
                   \ln Y_u\ge u\lambda/48-\ln(u+1).                  \tag{8}
~~~

Indeed the joint count has support at most $(u+1)Y_u$, and the threshold in that comparison is larger.

At every $t\ge t_0$ the minimizing lattice is nonzero and uses its first coordinate. Here are details of the [variational inclusion](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Each rank-$`j`$ orthogonal quotient of a minimizer by a primitive sublattice has covolume at most $e^{j\lambda}$ by comparison with that sublattice. Every rank-$`j`$ nonzero sublattice of the kernel projected off a greatest-rank minimizer has covolume strictly above $e^{j\lambda}$ by lifting and maximal rank. Thus isometric embeddings into the kernel take minimizing lattices into this greatest-rank minimizer, since otherwise projection would contract a quotient in violation of those bounds. The minimizer is primitive inside the kernel by the covolume term. Apply inclusion to padding by zeros, then to shifting left if the first coordinate is unused, which would contradict the least occupied coordinate.

Write $p$ for the orthogonal projection of $e_0$ to this minimizing span. The kernel of pairing with $e_0$ gives a rank-one quotient of covolume at least $`1/\|p\|`$, since its values are integers. Thus $`\|p\|\ge e^{-\lambda}`$. The real vector $`u=p/\|p\|^2`$ has

~~~math
    u_0=1,\qquad \|u-e_0\|^2\le e^{2\lambda}-1<1/48,\qquad
          \sum_{i\lt t}u_i S^i b=0,\qquad \sum_{i\lt t}u_i=0 .              \tag{9}
~~~

The vector equality holds in the real power basis since $u$ is in the real span of integral relations. Also $t_0>d$ by independence.

## Retaining the early count and all later volume growth

Take $t_0\le t\le N/1000$. Put $M=N-200t$, $w=2k/N-1$. Consider the real inputs of length $M$

~~~math
        v_i=w+(z_i-z_{i-1})/128,\qquad |z_i|\le1,\quad
                          z_{-1}=z_{M-1}=0 .
~~~

They are in $[-1/32,1/32]$ and have sum $Mw$. Their images $\sum v_i S^i b$ form the translate of $(I-S) Z_{M-1}/128$. Its volume is at least $`128^{-d}\mathop{\mathrm{vol}} Z_{M-1}`$ since $|\det(I-S)|$ is a nonzero integer.

Make a lower triangular matrix of size $M$ by putting a copy of $u$ from (9) starting at each column $i<M-t$ and using identity columns at all later sites. The [triangular rounding theorem](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem) gives signs whose differences from the inputs are the matrix times a vector with entries bounded by $50$. Only its last $t$ columns contribute to the reading or the count. Thus the signed reading differs from the input reading by an element of $50S^{M-t} Z_t$, and the sign sum differs from $Mw$ by at most $50t$.

If $j$ signs are positive then $2(k-j)$ differs from $200t(1+w)$ by at most $50t$. Consequently $t\le k-j\le199t$. On the first $t$ reserved sites append a family with one fixed count giving at least $Y_t/(t+1)$ distinct sign readings, and on the remaining $199t$ sites use a common completion to $k$ positive signs. All these readings lie within $51S^{M-t}Z_{201t}$ of the input. The total number of possible readings with this count is $Y_{N,k}$ because signs and bits differ by a common invertible affine change over the real power basis.

Integrate the number of such distinct readings near each input image, as in [the earlier support comparison](an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support). This is a finite sum of indicators and each reading contributes at most $`51^d\mathop{\mathrm{vol}} Z_{201t}`$ since $|\det S|=1$. By (7),

~~~math
       \ln Y_{N,k}\ge Nh+R_N+\ln Y_t-\ln(t+1)
                         -603th-d\ln(t/d)-C d .                      \tag{10}
~~~

If $t_0>N/1000$, use $u=\lfloor N/1000\rfloor$ in (8) when positive. Among its $u+1$ counts choose one carrying at least $Y_u/(u+1)$ values and complete each with the same choice of further sites to reach $k$. This gives $\ln Y_{N,k}\ge 10^{-8}N-C$. It proves (3) and (4) since $h\le10^{-10}$, $\ln Y_l\le10^{-10}N\ln2$ and $R_N\le d\ln^+(N/d)\le10^{-9}N+Cd$.

Otherwise take $t=t_0$ in (10) for (3), or $t=\max(t_0,l)$ for (4). If $t=t_0$, (8) at $t-1$ implies

~~~math
      \ln Y_t-\ln(t+1)-603th-d\ln(t/d)
                     \ge 10^{-5}t-Cd
~~~

by $\ln x\le\epsilon x+C_\epsilon$ with fixed small $\epsilon$. This proves (3) and also covers (4) if $t>10^6l$, since $\ln Y_l\le l\ln2$. In the remaining case $l\le t\le10^6l$ use $Y_t\ge Y_l$, $603t\le10^9l$, and the other two losses in (10) differ from those at $l$ by $O(d)$. This proves Theorem 2.

## Simultaneous transfer to order quotients

Take $\gamma=\alpha^q$ in Theorem 2. The field hypothesis gives degree $d$ and log measure $qH$. Multiplication by the unit $\alpha^j$ is invertible in every quotient, so to lower bound $|B|$ we may drop this factor. The native estimate (3) gives at least $(Cd)^{-d}V_{q,m}$ values because

~~~math
                R_m\ge\sum_\beta\ln\min(m,1/(qr_\beta))-d\ln d .
~~~

Every value at the embedding with conjugate $\beta$ has modulus at most

~~~math
          \sum_{i\lt m} |\beta|^{qi}
          \le 2\max(1,|\beta|)^{qm}\min(m,1/(qr_\beta)).
~~~

This follows by summing backwards for expanding places and using $qr_\beta\le qH$ at all places by the unit norm. The product of the radii is $2^d V_{q,m}$, counting complex places twice. Any nonzero difference in $I$ has absolute norm at least $D$ since its principal ideal is contained in $I$. After dividing coordinates by their radii the points of any one residue class therefore have separation at least $(D/(2^d V_{q,m}))^{1/d}$ in the maximum of the real or complex moduli. Packing bounds the class size by $C^d\max(1,V_{q,m}/D)$, proving the first part of (1).

Packing using that nonzero differences have absolute norm at least one bounds the native size of $A+B$ by $C^d V_{1,qm}$ since the digits have magnitude at most two. Here $V_{1,qm}=q^d V_{q,m}$ exactly. After reduction we can also use the upper bound $D$. This proves the second part of (1).

For (2) choose a maximal family of disjoint translates $t+B$ with $t\in A$ in the order itself. The second inequality of (1) bounds the family size. Every translate $a+B$ meets a selected one, so $a\in t+B-B$ for some selected $t$. This containment persists under all reductions. If $D\le V_{q,m}$, apply the same argument inside the finite quotient allowing all elements as translates, and use $D/|B|\le(Cd)^d$.

## A consequence for overlapping progressions

For any family of the above progressions in the same word of length $N$, including different strides $q$ dividing $N$, let $B_q$ denote one allowed layer on a chosen progression at stride $q$. For each digit selection in a sum or difference of $r$ such sets the resulting ordinary word has coefficients of magnitude at most $r$. Thus for every one of the permitted strides $q$,

~~~math
       |\,\pm B_{q_1}\pm\cdots\pm B_{q_r}\,|
                  \le(Crdq)^d |B_q|.
~~~

This follows by the last packing bound with the radii enlarged by $r$, and is uniform in repetitions and overlaps. In particular there is only a logarithmic cost in $r$ in the log size, even when many strides contribute. The remaining loss in degree and the lack of an absolute lower bound on $H$ leave uniform exponential growth open.

## A smaller number of translates using the discriminant

Write $P$ for the minimal polynomial of $\alpha$ and

~~~math
             \rho=H+\tfrac12\ln d-\tfrac1{2d}\ln|\mathop{\mathrm{disc}}P|.
~~~

This is nonnegative by Hadamard's inequality on the Vandermonde determinant. The set of native representatives in (2) can be taken of size at most

~~~math
       \boxed{\displaystyle
             (Cq)^d e^{d\rho}(1+\rho)^{d/2}
                   \le (C' q\sqrt{d\ln(2d)})^d .}                     \tag{11}
~~~

In fact the native ratio $|A+B|/|B|$ satisfies this bound. We show this by grouping the rows in the Vandermonde matrix by their effective lengths.

Put $N=qm$. If $N<d$ the crude bound $3^N$ suffices. Otherwise group the roots $\beta$ by whether they are inside, outside or on the circle, and by the integer $j$ with

~~~math
                    2^j d\le L_\beta<2^{j+1}d,\qquad
                    L_\beta=\min(N,1/r_\beta).
~~~

Let $k_g$ be the size of a nonempty group $g$. We will use

~~~math
      \sum_g k_g\ln(d/k_g)\le d\ln(1+\rho)+C d .                       \tag{12}
~~~

Here are details of the discriminant estimate behind (12). Form the squarefree union of the roots of $P$ and its reciprocal, using the monic polynomial $F$ of degree $b$ with these roots. Either $F=P$ or $F$ is the product of the two monic polynomials, since they are irreducible. Thus $b=d$ or $2d$, the log measure of $F$ is at most $2H$, and

~~~math
                     |\mathop{\mathrm{disc}}F|\ge
                              |\mathop{\mathrm{disc}}P|^{b/d}
~~~

by the nonzero integral resultant and equality of the absolute discriminants of reciprocal unit polynomials.

In the Vandermonde determinant on the roots of $F$, for each exterior root $z$ with $b\ln|z|<1$ subtract from its row the row of $1/\bar z$. These pairs are disjoint. The new norm is at most

~~~math
             \sqrt b\, |z|^{b-1}\, b |z-1/\bar z|
                 \le 3\sqrt b\, |z|^{b-1}\, b\ln |z|,
~~~

by the difference of powers and $|\ln|z||\le H$. Hadamard's inequality using the unchanged geometric rows elsewhere gives

~~~math
       \sum_{\beta:\ r_\beta>0}\ln^+\frac1{d r_\beta}
                             \le C d(1+\rho).
~~~

Indeed the sum over the changed exterior roots with $b$ in place of $d$ is bounded by $`\tfrac b2\ln b+2bH-\tfrac12\ln|\mathop{\mathrm{disc}}F|+b\ln3`$. Each pair accounts for at most two original roots and replacing $b$ by $d$ costs at most $d\ln2$.

Consequently the average of $|j|$ on the off-circle roots, with total mass divided by $d$, is $O(1+\rho)$. For the negative indices use $\sum_\beta\ln^+(d/L_\beta)\le d\sum_\beta r_\beta=2dH$. To prove (12), compare the distribution $k_g/d$ with probability weights proportional to $\exp(-|j|/(1+\rho))$ on each of the two off-circle copies of $\mathbb Z$ and weight one on the single neutral group. The normalizing sum is $O(1+\rho)$. Nonnegativity of relative entropy, or Jensen's inequality for the logarithm, proves (12).

Let $V=(\beta^i)_{\beta,0\le i<N}$ denote the evaluation matrix in all embeddings. Its first $d$ columns have determinant of modulus $`|\mathop{\mathrm{disc}}P|^{1/2}`$. The number of possible order values in $A+B$ is at most

~~~math
                  \frac{3^d}{|\mathop{\mathrm{disc}}P|^{1/2}}
                           \sum_{|J|=d}|\det V_J|.
~~~

Indeed add the half-open fundamental cube in the power basis at each distinct value. Their disjoint union fits inside the zonotope of coefficient side length three, since the first $d$ sites include that basis. Apply the [zonotope volume formula](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube) to its real power-basis matrix. The change to all complex embedding rows multiplies each maximal minor by the same determinant.

For $i=0,\ldots,N-1$ put

~~~math
             p_i=\sum_\beta L_\beta^{-1}\exp(-a_{\beta i}/(2L_\beta)),
             \qquad
             a_{\beta i}=
             \begin{cases}
                    N-1-i,&|\beta|>1,
                    \\ i,&|\beta|\le1 .
             \end{cases}
~~~

These positive weights have sum at most $3d$ by geometric summation. For $\beta$ in group $g$ one has

~~~math
                p_i\ge\frac{k_g}{2L_\beta}
                            \exp(-a_{\beta i}/L_\beta).
~~~

Thus

~~~math
           \sum_{i\lt N}\frac{|\beta|^{2i}}{p_i}
             \le \frac{C L_\beta^2}{k_g}\max(1,|\beta|)^{2N}.
~~~

For $L_\beta=N$ this is immediate. Otherwise, after factoring out the largest power, the remaining series is bounded by a constant times $L_\beta$.

Apply Cauchy–Schwarz to the sum of absolute minors with weights $\prod_{i\in J}p_i$. The sum of the weights is at most $(3d)^d/d!\le(3e)^d$. By Cauchy–Binet the sum of squared minors divided by the weights is the Gram determinant of $`V\mathop{\mathrm{diag}}(p_i^{-1/2})`$. Use the row norm bounds and Hadamard to obtain

~~~math
    \begin{aligned}
         |A+B|&\le
            \frac{C^d V_{1,N}}{|\mathop{\mathrm{disc}}P|^{1/2}}
                           \prod_g k_g^{-k_g/2}
             \\ &\le (C/d)^d V_{1,N}\,e^{d\rho}(1+\rho)^{d/2}
    \end{aligned}
~~~

by (12). Compare with (1) in the order, using $V_{1,N}=q^d V_{q,m}$, to get (11). For $r$ overlapping progressions the same argument replaces $Cq$ in (11) by $Crq$ for the native support ratio. The translate cover from this ratio again persists after all reductions.

## Keeping the radial term at every eligible prime

There is also an all-prime form of (5) that requires no specified lift. Put $n=\lceil\log_2p\rceil$ at an odd prime, and let $x$ have order at least $n$. Use the [modular lift and fiber estimates (4)–(5)](an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#an-additive-gain-at-every-eligible-prime) at any sufficiently small absolute or varying $\sigma>0$. Either $\ln Y_{n,k}(x)\ge n\sigma/384$ on every layer $|2k/n-1|\le1/64$, or there is a nontorsion unit $\gamma$ reducing to $x$ of degree $d$ and log measure $h<\sigma$ with

~~~math
     \ln Y_{n,k}(x)\ge nh+R_n+
           c d\min\{(n/d)^{1/4}\ln^{3/4}(n/d),
                                      h^{-1/3}\ln(1/h)\}
~~~

on all these layers. Here $R_n$ uses the full list of conjugates of that same lift.

Indeed in the second branch let $b$ denote the codimension in the linked estimate and put $t=n/(16b)$. We have $d\le b\le2\sigma n$. Write $F$ for the minimum in the last display. Equation (5) above and the fiber bound give

~~~math
           \ln Y_{n,k}(x)\ge nh+R_n+c_0 d F-b e^{-t}.
~~~

The other lower bound there gives $\ln Y_{n,k}(x)\ge nh+c_1 b\ln(1/\sigma)+c_1 d F$. If $b\le td$ the loss in the first inequality is at most $dt e^{-t}$ and is absorbed by half the last positive term since $t\ge1/(32\sigma)$. If $b>td$ then

~~~math
            R_n/b\le \frac{\ln(16t b/d)}{b/d}
                           \le\frac{\ln(16t^2)}t
~~~

by monotonicity. This time the second inequality pays for all of $R_n$.
