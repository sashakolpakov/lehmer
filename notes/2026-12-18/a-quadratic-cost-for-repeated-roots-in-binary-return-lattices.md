# A quadratic cost for repeated roots in binary return lattices

Let $P$ be a monic irreducible integer polynomial of degree $d$ with $P(0)\ne0$. Put $H=\ln M(P)$. For integers $n,t\ge1$ consider
~~~math
    \Lambda_{n,t}=\{Z\in\mathbb Z[X]_{\lt n}:P^t\mid Z\},
    \qquad
    \lambda_{n,t}=\min_{0\ne L\subseteq\Lambda_{n,t}}
                    \frac{\ln\det L}{\mathop{\mathrm{rank}}L},
~~~
where the determinant is Euclidean covolume and the minimum over no lattices is infinity. Let $Y_t$ be the number of remainders of binary polynomials of width $n$ modulo $P^t$, and $A_t$ the negative natural logarithm of the largest probability of a remainder under fair independent bits.

**Theorem.** With absolute constants,
~~~math
   \boxed{\displaystyle
       \lambda_{n,t}\gg tH+\frac{dt^2}{n},\qquad
       A_t\gg\min\left\{n,\ ntH+dt^2\ln\left(2+\frac n{dt^2}\right)\right\}.}
                                                                         \tag{1}
~~~
Write $s_t=(\ln Y_t)/(n\ln2)$. In particular
~~~math
   \begin{aligned}
      1-s_t&\ll \exp\left(-c\exp\left(tH+c\,dt^2/n\right)\right),
      \\ \sum_{t\ge1}(1-s_t)&\ll\min\{H^{-1},\sqrt{n/d}\},
   \end{aligned}                                                        \tag{2}
~~~
with $H^{-1}=+\infty$ if $H=0$. These estimates also apply to the binary probabilities and Hasse readings at a slow prime-field multiplier whenever the [simultaneous recovery theorem](simultaneous-recovery-of-all-binary-collision-multiplicities-at-slow-multipliers.md) supplies $P$. The sum in (2) is the individual endpoint derivative in the [Abel test](when-the-abel-limit-commutes-with-growing-prime-size.md).

The quadratic term survives extra factors and arbitrary multiplicities in the auxiliary polynomials. The main point is a lower bound for a sum of squared minors in two parity classes. A single minor can lose the entire power of two when many opposite roots occur.

## The parity inequality

For any nonconstant primitive integer polynomial $F$ of degree $D$ with $F(0)\ne0$, let $V(F,w)$ be the log covolume of its first $w-D$ coefficient shifts, for $w\ge D$. Put $V(1,w)=0$. Fix positive leading signs. Group the roots by their squares $\beta$. Write $m_\beta\ge n_\beta$ for the multiplicities at the two square roots, including zero for a missing root. Let $B_1,B_2$ be the primitive integer polynomials with roots $\beta$ of multiplicities $m_\beta,n_\beta$, of degrees $D_1,D_2$ respectively. Such polynomials exist by Galois invariance. Thus $D_1+D_2=D$. For $W\ge D_1$,
~~~math
   \boxed{\displaystyle
    V(F,2W)\ge V(B_1,W)+V(B_2,W)
         +(\ln2)\sum_\beta\binom{m_\beta-n_\beta}{2}.}                   \tag{3}
~~~

To prove this, let $G=B_2$, $g=\deg G$ and factor
~~~math
      F(X)=G(X^2)A(X),\qquad
      L=\deg A,\qquad c=\mathop{\mathrm{lc}}(A).
~~~
Here $`\mathop{\mathrm{lc}}`$ denotes the leading coefficient. The distinct roots $\alpha_i$ of $A$ have multiplicities $l_i=m_{\alpha_i^2}-n_{\alpha_i^2}>0$, and their squares are distinct. Write $B(X^2)=(-1)^L A(X)A(-X)$. By Gauss's lemma the displayed polynomials are primitive integral and $B_1=GB$. In particular $`\mathop{\mathrm{lc}}(B)=c^2`$.

For a polynomial $C$ of degree $h$ and leading coefficient $a>0$ let $R(C,w)$ have columns the remainders of $1,X,\ldots,X^{w-1}$ modulo $C$, in the power basis. Its kernel is spanned by the $w-h$ shifts of $C$ over the rationals. Complementary minors, normalized using the first $h$ columns of $R$ and the triangular minor on the other columns of the shifts, give
~~~math
          e^{2V(C,w)}=a^{2(w-h)}\sum_{|I|=h}\det R(C,w)_I^2.          \tag{4}
~~~
Use the empty determinant one in dimension zero.

Select $D_1$ even and $D_2$ odd columns of $R(F,2W)$, according to subsets $I_1,I_2$ of $`\{0,\ldots,W-1\}`$ in their respective classes. In absolute value this minor is
~~~math
       |\det R(B_1,W)_{I_1}\det R(B_2,W)_{I_2}|\cdot |K|,              \tag{5}
~~~
where $K$ is the determinant of the remainders of $1,X^2,\ldots,X^{2L-2}$ modulo $A$ in its power basis.

Indeed substitution $Y=X^2$ embeds $\mathbb Q[Y]/(GB)$ as the even image in $\mathbb Q[X]/(F)$. Divisibility of $U(X^2)$ by $F$ requires precisely the larger multiplicity at each pair. The quotient by this image is represented by $X V(X^2)$ with $V$ taken modulo $G$. Reduction modulo $G(X^2)$ shows that the kernel on odd polynomials requires $G\mid V$, and equality follows by dimension. In the even image take the basis given by the first $g$ powers of $Y$ and $G(Y)$ times the first $L$ powers. Append $X$ times the first $g$ powers of $Y$. In the target use the first $2g$ powers of $X$ followed by $G(X^2)$ times the first $L$ powers of $X$. The two changes from power bases each contribute $`\mathop{\mathrm{lc}}(G)^L`$. On the last block, reduction after removing $G(X^2)$ is exactly reduction modulo $A$. This proves (5) by block triangularity.

Evaluation at the roots of $A$ with Taylor coefficients through order $l_i-1$ yields
~~~math
       |K|=\left|\prod_i(2\alpha_i)^{\binom{l_i}{2}}
                  \prod_{i\lt j}(\alpha_i+\alpha_j)^{l_i l_j}\right|.
~~~
Indeed the usual confluent Vandermonde on the powers has determinant $\prod_{i<j}(\alpha_j-\alpha_i)^{l_i l_j}$, as follows by using in place of the powers successive monic products of the preceding linear factors, ordered in root blocks. Substitution squares the nodes and multiplies Taylor row $k$ by $(2\alpha_i)^k$ up to lower rows. Divide the two determinants.

In (4) the ratio of the leading coefficient factors before squaring for (5) is
~~~math
   \frac{\mathop{\mathrm{lc}}(F)^{2W-D}}
        {\mathop{\mathrm{lc}}(B_1)^{W-D_1}\mathop{\mathrm{lc}}(B_2)^{W-D_2}}
        =c^L .
~~~
After removing $2^{\sum_i\binom{l_i}{2}}$ the product $c^L|K|$ is still a positive integer. In fact the remaining root product before absolute values is rational by Galois invariance. At any finite valuation $v$ normalized on the rationals put $u_i=\max(0,-v(\alpha_i))$. Then $v(c)=\sum_i l_i u_i$ by multiplicativity of the coefficient maximum norm over a nonarchimedean field. This multiplicativity follows by scaling each polynomial to maximum norm one and multiplying the nonzero reductions. Each sum $\alpha_i+\alpha_j$ costs at most $u_i+u_j$ in negative valuation. The total cost is at most
~~~math
          \sum_i\left(\binom{l_i}{2}+l_i(L-l_i)\right)u_i
                 \le L v(c).
~~~
No factor is zero. Summing (5) squared over the two independent sets of columns and applying (4) proves (3).

## Iteration with several marked roots

**Lemma.** Let $F$ be any nonconstant primitive integer polynomial with nonzero constant coefficient, of degree $D$, and $w\ge2D$. Write $r_\alpha$ for the multiplicities of its distinct roots $\alpha$. Then
~~~math
     \boxed{\displaystyle
           V(F,w)\gg \ln(w/D)\sum_{\alpha}r_\alpha^2.} \tag{6}
~~~
One can mark all roots at once, even with arbitrary coincidences under repeated squaring.

First $V(F,w)\gg D\ln(w/D)$. To see this, put $q=\lfloor w/D\rfloor$ and shorten to $qD$ columns. Adding shifts cannot decrease volume since each has a nonzero integer in a new coordinate. The remainder matrix there consists of blocks $I,C^D,\ldots,C^{(q-1)D}$ for multiplication $C$ by $X$ modulo $F$. For $`a=\mathop{\mathrm{lc}}(F)>0`$ one has $|\det C|=|F(0)|/a$. The determinant inequality $\det(U+V)^{1/D}\ge\det(U)^{1/D}+\det(V)^{1/D}$ for positive definite matrices follows by conjugating to $U=I$ and using the arithmetic-geometric mean inequality on products of each size of eigenvalues. Thus (4) and arithmetic-geometric mean give
~~~math
     e^{2V(F,qD)/D}\ge a^{2(q-1)}\sum_{j=0}^{q-1}|\det C|^{2j}
           \ge q\,|a F(0)|^{q-1}\ge q.
~~~

Suppose first that all root multiplicities are even. Shorten $w$ to $w_0$, the largest power of two at most $w$. At a node with width $v$ and positive degree $h$, assign the number
~~~math
                           L=\max(0,\ln(v/(2h))).
~~~
When $L>0$, pass to both children in (3) with width $v/2$, omitting a child of degree zero. This is allowed since $v/2>h$. The child degrees $h_1\ge h_2$ sum to $h$, and the multiset of all positive multiplicities is conserved across the two children. The tree ends at $L=0$. All the local gains in (3) sum to at most $V(F,w)$ by telescoping, since every final log covolume is nonnegative.

Give a node weight $L$ times the sum of its squared multiplicities. Write
~~~math
       a=\ln(2h_1/h),\qquad b=\ln(h/(2h_2)).
~~~
Here $0\le a\le\ln2$ and $b-a\ge a^2$ when the second child exists. Indeed put $\delta=(h_1-h_2)/h$. Then $a=\ln(1+\delta)\le\delta$ and $b-a=-\ln(1-\delta^2)\ge\delta^2$. The first child has number $(L-a)_+$ and the second has $L+b$.

A pair $m\ge n$ at opposite roots contributes to the loss of weight at most
~~~math
 \begin{aligned}
     (m^2+n^2)L-m^2(L-a)_+-n^2(L+b)
       &\le a(m^2-n^2)-(b-a)n^2
       \\ &\le (1+a)(m-n)^2
       \le 8\binom{m-n}{2}.
 \end{aligned}                                                    \tag{7}
~~~
For the second inequality use $2an(m-n)-a^2n^2\le(m-n)^2$. For the last one use that $m-n$ is even. When $h_2=0$, all the terms with $n$ vanish and the same conclusion holds. Thus (3) pays for a fixed fraction of every loss in (7), and the leaf weights are zero. Summing bounds the initial weight by $O(V(F,w))$.

For $w\ge8D$ one has $\ln(w_0/(2D))\gg\ln(w/D)$, proving (6) for even multiplicities in this range. For $2D\le w<8D$ apply the proved case at width $8D$. Splitting its $7D$ shifts into at most seven blocks of at most $w-D$ shifts and projecting successive blocks off the earlier ones gives $V(F,8D)\le7V(F,w)$.

For arbitrary multiplicities apply this result to $F^2$ at width $2w$ to obtain
~~~math
             V(F^2,2w)\gg4\ln(w/D)\sum_\alpha r_\alpha^2 .
~~~
The [finite Toeplitz power inequality (4)](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-finite-toeplitz-inequality-for-a-power-of-one-polynomial) and splitting the $2(w-D)$ shifts of $F$ into two blocks give
~~~math
            V(F^2,2w)\le4(V(F,2w-D)+D/2)\le8V(F,w)+2D.
~~~
The initial disjoint block bound absorbs the $2D$ term. This completes the proof of (6).

In particular if $P^t\mid F$ and $w\ge2D$, we have
~~~math
                     V(F,w)\gg dt^2\ln(w/D).                           \tag{8}
~~~

## Passing to arbitrary sublattices

The bound $\lambda_{n,t}\ge tH$ follows by applying Gram–Schmidt to a basis in increasing highest positions using integral row operations. Each residual retains divisibility by $P^t$ over the reals and a nonzero integer leading coefficient. Jensen and Parseval bound its norm below by its Mahler measure, at least $e^{tH}$.

For a fixed $u\ge0$, at each width $w$ choose a greatest-rank minimizer $M_w$ of
~~~math
             (w-\mathop{\mathrm{rank}}M)u+\ln\det M,\qquad
                          M\subseteq\Lambda_{w,t}.
~~~
The [two padding maps and equal successive codimensions](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) apply verbatim. Multiplication by $X$ preserves divisibility, as does division on rows with zero constant term. Thus once a minimizer is nonzero it uses both ends, and the codimensions decrease weakly with width. At two consecutive equal codimensions $D$ the shorter minimizer consists of the $w-D$ shifts of a primitive $F$ of degree $D$, with $F(0)\ne0$ and $P^t\mid F$. Indeed the kernel is saturated in $\mathbb Z^w$ by Gauss's lemma, and the minimizer is saturated in the kernel by minimality.

If $\lambda_{n,t}$ is finite, take $u=\lambda_{n,t}$. By discreteness of the squared covolumes the minimum slope is attained, so the tie rule gives a nonzero minimizer at width $n$. Its codimension is less than $n$. Somewhere with $2n\le w<3n$ there are equal consecutive codimensions $D<n$. Comparison with the zero lattice gives
~~~math
                  (w-D)u\ge V(F,w)\gg dt^2
~~~
by (8), proving the slope estimate.

For the atom bound take $u=\ln\sqrt2$. At all widths $\lceil n/2\rceil\le w\le n$ the [binary atom comparison (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives
~~~math
              (w-\mathop{\mathrm{rank}}M_w)u+\ln\det M_w\le48 A_t,
~~~
since adding independent bits cannot increase the largest atom. We can assume $A_t$ is less than a sufficiently small constant times $n$, else (1) holds immediately. All codimensions are then below $n/8$ and all minimizers nonzero. At an equal successive pair in this range, $D\ll A_t$, and (8) and Jensen yield
~~~math
           A_t\gg ntH+dt^2\ln(n/A_t).
~~~
Writing $R=n/(dt^2)$, this implies $A_t\gg dt^2$. For $R$ large either $A_t\ge n/\sqrt R$, which suffices, or $\ln(n/A_t)\ge(\ln R)/2$. This proves (1).

In fact (1) and (2) hold for any monic integer $P$ of positive degree and nonzero constant term, with $d$ replaced throughout by the sum of squares of its root multiplicities. Indeed this is the exact contribution of the roots of $P$ to the right side of (6) when the multiplicities are multiplied by $t$, and higher multiplicities in $F$ only increase the bound.

## The endpoint derivative

For two independent binary words the probability of any given signed difference $Z$ with entries in $`\{-1,0,1\}`$ is $`2^{-n}2^{-\|Z\|^2}`$. Therefore
~~~math
             Y_t^{-1}\le\Pr(\text{equal readings})
                \le 2^{-n}\sum_{Z\in\Lambda_{n,t}}2^{-\|Z\|^2}.
~~~
For nonzero kernel the lattice $e^{-\lambda_{n,t}}\Lambda_{n,t}$ has every sublattice of determinant at least one. The [weakly stable Gaussian bound (2)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) consequently gives
~~~math
         1-s_t\ll\exp(-c_0\exp(2\lambda_{n,t})).
~~~
For the zero kernel the deficit vanishes. Since $\lambda_{n,t}\ge tH$ and $\lambda_{n,t}\gg dt^2/n$, we obtain (2) by comparison with the integrals on the positive half-line after scaling by $H$ or $\sqrt{d/n}$.

Under simultaneous recovery the prime-field partitions agree at every depth, so their normalized support deficits and endpoint derivative satisfy (2) with this same $P$. In particular if the individual derivative is at least $B>0$, the recovered degree satisfies $d\ll n/B^2$ as well as $H\ll1/B$. The two bounds still allow unbounded derivatives when both $d/n$ and $H$ tend to zero. A uniform derivative budget in the Abel test remains open.
