# The rank of every moving window for shifted residue classes

We can shift the inputs in the [ordinary rank test](an-ordinary-rank-test-on-the-residue-classes-of-a-word.md) independently over a range approaching the full log size of the prime field. The inputs can also have different lengths. Extend each interval of exponents on the right by the two-block loss divided by the linear rate. At each time compute the rank of the columns whose extended intervals contain that time. Integrating the rank gives the log count of the image. Integrating the nullity gives the log count of the signed kernel, including when ordinary blocks are separated by gaps.

## Finite statement

Use the notation of [the rank test](an-ordinary-rank-test-on-the-residue-classes-of-a-word.md#a-test-on-ordinary-subset-sums). At width $n=2^j$ the prime $p$ has bit length $n$ and the multiplier $y$ has order at least $n$. Let $S$ be the natural log count of binary sums on $1,y,\ldots,y^{n-1}$ and $Q$ be twice $S$ minus the log count at width $2n$. Put

~~~math
  \rho=S/n,\quad T=\ln(1/\rho),\quad h=(S-Q)/n,\qquad
                  N=\lfloor n(\ln p-3S)/S\rfloor .
~~~

We work with $0\lt Q\lt S$, $T$ large, and use the primes

~~~math
         \mathcal P=\{q\text{ prime}:
                   \exp(\sqrt{\ln T})\lt q\le T/(\ln T)^2\}.
~~~

Use any integer polynomial matrix $G(X)$ with $q$ columns and one through $q$ rows. Each entry has degree at most $\ell=\lfloor n/j^6\rfloor$ and coefficient one-norm at most $\exp(\rho^{-1/4})$. For each column $i=0,\ldots,q-1$ choose two integers

~~~math
                        0\le a_i\le N,\qquad n/4\le n_i\le n.
~~~

Use the inputs and output over $\mathbb F_p$

~~~math
      x_i=\sum_{\substack{0\le k\lt n_i\\ k\equiv i\bmod q}} b_k y^k,
             \qquad z_i=y^{a_i}x_i,\qquad G(y)z .
~~~

Write $L$ for the log count of outputs on binary words, $F$ for the log of the largest number of distinct binary input columns $x$ giving one output, and $K$ for the log count of distinct signed input columns $x$ giving zero, using digits $-1,0,1$.

For real $t$ put

~~~math
      I(t)=\{i: h a_i\le t\lt h(a_i+n_i)+Q\},\qquad
             r(t)=\mathop{\mathrm{rank}}_{\mathbb Q(X)}G_{I(t)}(X).
~~~

The subscript retains just the indicated columns. Define

~~~math
          L_0=\int_{\mathbb R}r(t)\,dt,\qquad
          K_0=\int_{\mathbb R}(|I(t)|-r(t))\,dt .
~~~

Both are rational linear combinations of $S,Q$ computed by sorting at most $2q$ endpoints. At each prime $q$ take the maximum

~~~math
       E_q=\max_{G,(a_i),(n_i)}\max\{|L-L_0|,|F-K_0|,|K-K_0|\}.
~~~

**Theorem.** If uniform exponential growth fails, on the sequence of near-minima in the rank test,

~~~math
                \boxed{\displaystyle
                  \sum_{q\in\mathcal P}\frac{E_q}{q}
                                  \le (1+o(1))Q.}                     \tag{1}
~~~

Hence there is one $q$ working for all the matrices, shifts and lengths at once with errors $O(Q/\ln\ln T)$. Taking all lengths $n$ and all shifts zero recovers the ordinary test. In particular when all lengths are $n$, the two nonzero columns in the single equation $x_i-y^a x_j=0$ give

~~~math
                  K=(S-ah)_++O(Q/\ln\ln T)                            \tag{2}
~~~

when only these two inputs are used. To keep the definition of $K$ on all $q$ inputs add unit rows setting the unused inputs to zero. At $a=n+g$ the main term is $(Q-gh)_+$. This count imposes the two different residue classes on the two signed words throughout the transition.

## Native comparisons

Let $\beta$ be the unit lifting $y$ at the near-minimum, of degree $d$, with monic minimal polynomial $P$ and log measure $H$. Work in $O=\mathbb Z[\beta]$, with fraction field $k_0$. Write $\epsilon=Q\ln T/T$. We use the [estimates in the rank test](an-ordinary-rank-test-on-the-residue-classes-of-a-word.md#paying-for-all-the-prime-losses-together), in particular

~~~math
       Q\ll S/j,\quad Q\gg S/(j(\ln j)^2),\quad
       d\ll Q\rho^{1/3}/T,\quad d\ln n=o(S),\quad
                   T=O(\ln j),\quad H\sim\rho .
~~~

Let $D_q$ be $S$ minus the log binary count on positions divisible by $q$ in $[0,n)$. Uniformly in $q,i,n_i$,

~~~math
 \begin{aligned}
       nH &= S-Q+O(\epsilon),
       \\ \ln|\{x_i \text{ on binary words}\}|
                     &= n_iH+Q-D_q+O(\epsilon).
 \end{aligned} \tag{3}
~~~

Here are details on uniformity in the length. Denote the log volume of the first $w$ coefficient shifts of $P$ minus $wH$ by $E_P(w)$. Put

~~~math
        U_w=\tfrac12\sum_{P(z)=0}
                 \ln^+\frac{\min(w,1/|\ln|z||)}{d},
~~~

using $1/0=\infty$. As in [the two half intervals](an-ordinary-rank-test-on-the-residue-classes-of-a-word.md#independent-additions-in-the-original-binary-set), [Proposition 3 of the projection formula](the-cost-of-every-cyclic-fourier-projection-of-a-binary-word.md#counts-for-unions-of-rotations) applies at any width $n/4\le w\le 2n$. A possible extra nontorsion factor at a shorter width is excluded by concatenating at most four words to reach $n$. Every ratio of these widths is bounded, so restoring shift excesses to $n$ costs $O(uQ/T)$ for $u$ modes and the radial change is $O(ud)$. The norm test holds up to $2n$. Thus the ordinary log count is $wH+E_P(n)+U_n+O(\epsilon)$, giving $Q=E_P(n)+U_n+O(\epsilon)$ and the first formula in (3). Apply the [full-mode difference (4)](an-ordinary-rank-test-on-the-residue-classes-of-a-word.md#paying-for-all-the-prime-losses-together) at $w=n_i$. The two determinant terms restored to width $n$ agree with those at the original width with error $O(\epsilon)$ after division by the number of modes. Lengths of the classes differ by at most one bit, proving the second formula.

Two size bounds for polynomials will be used below. We may take an absolute constant $C_0$ sufficiently large and put

~~~math
       b=\lceil C_0 q^2\ell\rceil,\qquad
       R=\exp\big(C_0 q^2(\ln(2q)+\rho^{-1/4})\big).
~~~

Then $bH+d\ln R=O(\epsilon)$ by the displayed bounds on $d,Q$. Every coefficient formed as a sum of a bounded number of products of at most two minors of matrices of size at most $q$ whose entries are minors of $G$ has degree at most $b$ and coefficient one-norm at most $R$. This follows by expanding determinants twice. The same bounds, with $C_0$ enlarged, allow a sum of $2q$ such products. The rank of every column submatrix of $G$ is unchanged at $\beta$ by $q\ell\lt d$ as in [the minor comparison](an-ordinary-rank-test-on-the-residue-classes-of-a-word.md#why-every-matrix-can-use-the-same-estimate).

Also every equality of the original outputs lifts to $\beta$, including signed outputs. Take differences. Their degree is at most $N+n+\ell$ and their coefficient one-norm at most $2qn\exp(\rho^{-1/4})$ per row. A nonzero evaluation has absolute norm with log at most

~~~math
       (N+n+\ell)H+d\ln(2qn\exp(\rho^{-1/4}))
                        \le \ln p-2S+o(S)\lt\ln p ,
~~~

using $H\le S/n$ from (3). This excludes vanishing upon reduction. Individual input values also lift unambiguously. All choices and all comparisons of supports can now be made at $\beta$.

## A bound across any gap

For an integer $W\ge n/4$ let $Z_W$ be the native values of polynomials of degree below $W$ with integral coefficients bounded in absolute value by $R$. Uniformly for $n/4\le W\le 4qn$ and **every** integer $a\ge0$,

~~~math
 \begin{aligned}
           \ln|Z_W| &\le WH+Q+O(\epsilon),
           \\ \ln|Z_W\cap\beta^a Z_W| &\le ((W-a)H+Q)_++O(\epsilon).
 \end{aligned}                                                        \tag{4}
~~~

For the first bound, the [projected cell estimate](an-ordinary-rank-test-on-the-residue-classes-of-a-word.md#why-every-matrix-can-use-the-same-estimate) applies at width $W$. By the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error), $E_P(W)\le E_P(n)+O(Q(1+\ln(4q))/T+d)$ since $\ln(n/d)\ge (1-o(1))T$. Also $U_W\le U_n+O(d\ln(4q))$. The other errors from the projected volume and digit enlargement are $O(d(1+H+\ln(1+O(Q)/d)+\ln R))=O(\epsilon)$. This uses monotonicity of $x\ln(1+C Q/x)$ and the degree bound. Together with (3) this gives the first bound.

For clarity the second bound applies even for $a>W$. Use the [Lewis norm](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) on the real extension of the power basis, at each width $w$ from $W$ to $W+d$. Write $D_w$ for minus the log covolume of $O$ in this norm. It is at most the log volume of the power-basis image of the unit cube there. The same volume comparison just used gives

~~~math
                         D_{W+d}\le WH+Q+O(\epsilon).
~~~

Use the new norm on $O$

~~~math
               |v|_w^2=R^{-2}(\|v\|_w^2+\|\beta^{-a}v\|_w^2).
~~~

Every element in the intersection has $|v|_W\le\sqrt{2d}$ by least squares. In the new metric the full lattice has minus log covolume at most $D_w+d\ln R-aH$ by the [exterior power computation (2)](reducing-the-common-signed-sums-at-the-size-of-the-excess.md#upper-bound-from-the-two-extreme-blocks). Indeed the volume expansion of the graph over the first coordinate dominates the product of the absolute eigenvalues of multiplication by $\beta^{-a}$ which exceed one. This product is $\exp(aH)$.

For each $w$ maximize minus log covolume among sublattices of $O$ in the new metric, allowing the zero lattice and taking greatest rank in a tie. As in [the two contractions argument](lifting-masks-at-the-actual-log-support.md#growth-of-the-ranks), the next maximizer contains both the current one and its multiple by $\beta$. The contractions hold also in this norm because multiplication commutes with $\beta^{-a}$. A nonzero proper rational span cannot be invariant since $P$ is irreducible. Thus if the first maximizer is nonzero, by the last width the full lattice maximizes. The maximal value at the first width is at most $(D_{W+d}+d\ln R-aH)_+$. The [lattice Gaussian estimate (4)](guessing-the-block-readings-from-their-total.md#a-gaussian-bound-controlled-by-a-single-threshold) at threshold zero and sufficiently small fixed Gaussian width bounds the log count in the indicated ball by this maximum plus $O(d)$. This proves (4) without appealing to an estimate on words of length $W+a$.

## Two orders on a basis

Put $e_i=a_i+n_i$. For the rest of the proof use $H$ in place of $h$ in the intervals. Denote the two corresponding integrals by $L_H,K_H$. Take

~~~math
                     V=\ker_{k_0}G(\beta)\subseteq k_0^q.
~~~

Order coordinates once by increasing $e_i$ and once by decreasing $a_i$, breaking ties by index. We use a basis of $V$ with distinct first positions in **each** of these two orders. For each basis vector $v$ put

~~~math
        E(v)=\min_{i\in\mathop{\mathrm{supp}}v}e_i,\qquad
        A(v)=\max_{i\in\mathop{\mathrm{supp}}v}a_i,\qquad
        c(v)=H(E(v)-A(v))+Q .
~~~

For any nonzero combination of the basis vectors, the first position in either order is the earliest first position among the participating vectors, with no cancellation. Consequently the subspace of $V$ supported among the columns active at time $t$ is spanned by the vectors whose supports lie there. Each such vector is active on the intersection of its intervals. Integrating gives

~~~math
           K_H=\sum_{v}(c(v))_+,\qquad
           L_H+K_H=\sum_i(n_i H+Q).                                    \tag{5}
~~~

The identical argument works for $h$ instead of $H$ since the two orderings are unchanged. In the positive parts only $|E(v)-A(v)|\le n$ can matter. Indeed $E(v)-A(v)\le n$ by considering any one coordinate in the support, and both positive parts vanish when $A(v)-E(v)>n$. Thus (3) implies

~~~math
                      |K_H-K_0|+|L_H-L_0|=O(q\epsilon)                 \tag{6}
~~~

even though individual starting times can greatly exceed $n$.

Here are details ensuring the required basis exists with small coefficients. Over any field, take a basis in echelon form for the first order and process it from **latest** first position to earliest. In the second order eliminate a repeated leading position by subtracting a multiple of a previously processed vector. This strictly advances the leading position in the second order, preserving the first-order pivot. The procedure terminates with the asserted basis.

For the kernel of a matrix one can then replace each vector by a circuit vector whose entries are signed minors of the matrix or zero. Restrict to the support of the vector. Its column at the first pivot is a combination of the other columns there. Express it using a linearly independent subset and clear the denominator by an invertible minor, including the empty minor when the column is zero. The new vector has the same first pivot. It has the same second pivot as well. Indeed, in its expansion in the old basis the original vector must occur, by distinct first pivots, so the earliest second-order position cannot move later. It cannot move earlier by support containment. Perform this replacement for each vector. The resulting basis retains both pivot sets. Apply this argument to $G(\beta)$, using minors evaluated at $\beta$.

## Upper bound for the signed kernel

For any signed input giving zero, expand its shifted column in the basis just constructed,

~~~math
                           z=\sum_v \gamma_v v .
~~~

For each $v$ there are two expressions for the **same** nonzero scalar multiple $\delta_v\gamma_v$,

~~~math
        \delta_v\gamma_v
          =\sum_{e_i\le E(v)} f_i(\beta) z_i
          =\sum_{a_i\ge A(v)} g_i(\beta) z_i .                         \tag{7}
~~~

In fact restricting the coordinate equations to the first pivots gives a triangular system, using only earlier pivots to get a given coefficient. Do this in the two orders and multiply by the product of the two determinants. The polynomial coefficients on the right are products of minors of the basis matrix. They have degrees at most $b$ and their combined coefficient one-norm on either side is at most $R$, by our choice of constants.

If $A(v)-E(v)>n$, the parameter vanishes exactly. Otherwise a nonzero $\delta_v\gamma_v\in O$ would have absolute norm with log at most

~~~math
               (E(v)+b-A(v))H+d\ln(nR)\lt0 .
~~~

Use the first expression at embeddings where $|\beta|\ge1$ and the second at the others. The latter contributes $-A(v)H$ by the unit condition. The error is $o(S)$, while $nH\sim S$.

Now divide the indices in increasing order of $a_i$ at each successive gap greater than $2n$. Every possible nonzero parameter belongs to a vector supported within one piece. Indeed a vector crossing such a gap has $A(v)-E(v)>n$. Therefore the restriction of $z$ to any one piece, setting all other entries to zero, is still in $V$ with precisely the original coefficients on the vectors supported there. Apply (7) to this restricted vector.

In that piece write $a_-$ and $a_+$ for the smallest and largest starts. We have $a_+-a_-\le 2(q-1)n$. Put

~~~math
      W=a_+-a_-+n+b,\qquad
                 a=W+A(v)-E(v)-b\ge0 .
~~~

The left expression in (7) is supported in $[E(v)+b-W,E(v)+b)$ and the right in $[A(v),A(v)+W)$. Both use integer coefficients bounded in absolute value by $R$. After a common shift their common value belongs to $Z_W\cap\beta^a Z_W$. We have $W\le4qn$. By (4) the log number of possible $\gamma_v$ is at most

~~~math
            ((E(v)+b-A(v))H+Q)_++O(\epsilon)
                           =(c(v))_++O(\epsilon).
~~~

This step keeps the positive part even when the two supporting intervals are disjoint. The tuple of parameters determines $z$ and hence $x$. Multiplying the bounds and using (5) proves

~~~math
                            K\le K_H+O(q\epsilon).                    \tag{8}
~~~

## Upper bound for the image

Let $V_+$ be spanned by the basis vectors with $c(v)>0$. Use the ordinary bilinear coordinate pairing over $k_0$. Take a basis of $V_+^\perp$ with distinct first pivots in the two **reversed** orders. It can be chosen separately on the pieces above, since $V_+$ is a direct sum over the pieces. Use the circuit construction on the matrix with rows the chosen vectors of $V_+$, so its new basis entries have the degree and coefficient bounds $b,R$.

For either order the first pivots of $V_+$ and the first pivots of $V_+^\perp$ in the reverse order are complementary. A common pivot would give a pair of vectors with exactly one common nonzero coordinate, contradicting orthogonality. The dimensions add to $q$. Thus for the new rows $u$,

~~~math
 \begin{aligned}
 \sum_u \max_{i\in\mathop{\mathrm{supp}}u}e_i
        &=\sum_i e_i-\sum_{v:\ c(v)>0} E(v),
 \\ \sum_u \min_{i\in\mathop{\mathrm{supp}}u}a_i
        &=\sum_i a_i-\sum_{v:\ c(v)>0} A(v).
 \end{aligned}                                                        \tag{9}
~~~

The values $u\cdot z$ determine $G(\beta)z$ since $V_+\subseteq V$. A row $u$ has its reading in a translate in exponent of $Z_W$ for

~~~math
           W=\max_{i\in\mathop{\mathrm{supp}}u} e_i
                     -\min_{i\in\mathop{\mathrm{supp}}u} a_i+b .
~~~

The width is in $[n/4,4qn]$ by the construction on the pieces. Use the first bound of (4) for each row, observing that $bH=O(\epsilon)$. Summing and applying (9) gives

~~~math
     L\le \sum_i(n_iH+Q)-\sum_{v:\ c(v)>0} c(v)+O(q\epsilon)
                                  =L_H+O(q\epsilon).                   \tag{10}
~~~

## Combining the two counts

The binary input coordinates are independent choices on disjoint position sets. By (3) their joint log count is $\sum_i(n_iH+Q)-qD_q+O(q\epsilon)$. A largest binary fiber has log cardinality at least this minus $L$. Subtract a fixed member of the fiber to get distinct signed inputs in the kernel. Thus

~~~math
               L_H+K_H-qD_q-L-O(q\epsilon)\le F\le K .
~~~

Using (6), (8) and (10) gives $E_q\le qD_q+O(q\epsilon)$. Now $\sum_{q\in\mathcal P}D_q\le(1+o(1))Q$ by [the prime loss estimate (3)](an-ordinary-rank-test-on-the-residue-classes-of-a-word.md#simultaneous-lists-of-strides). The total of the remaining errors after division by $q$ is $O(T\epsilon/(\ln T)^2)=o(Q)$. This proves (1). The simultaneous prime follows from the reciprocal sum in the rank test.

In particular a discrepancy of a fixed positive multiple of $Q$ for one choice at each prime in the test would rule out the near-minima. The calculation predicts both sides of the gap transition. It leaves the exclusion of those near-minima open.
