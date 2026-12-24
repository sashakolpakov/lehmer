# Locating the common Fourier matching near the diagonal

## The location and the number of matrices

Use the [retained near-minima and signed progression matrices](common-large-fourier-entries-of-the-signed-progression-matrices.md#a-matching-on-every-translated-grid). Here $n$ is the binary length, $s$ the log count divided by $n$, $d$ the degree of the lifted unit $\alpha$, and $`R_\nu`$ a signed matrix of endpoint differences for nonzero directions and progressions of length $`k_\nu+1`$ through all $n$ shifts. Write

~~~math
 f_\nu(X,Y)=\sum_{a,i=0}^{n-1}(R_\nu)_{ai} X^aY^i,\qquad
 M=rn,\quad N=r(n-1)+1,\quad \zeta=e^{2\pi\mathrm i/M}.
~~~

At the leading rate $s\sim (9/4)(\ln\ln n/\ln n)^3$, take any fixed integer $r\ge2$ and $`k_\nu=n^{1/2+o(1)}`$. On every translated grid $X=u\zeta^a$, $Y=v\zeta^b$, with $`|u|=|v|=1`$, there is a matching of size $(1-o(1))d$ satisfying **both**

~~~math
 \boxed{\displaystyle
           |1-XY|\le n^{-1+o(1)},\qquad
           \min_{1\le\nu\le r}|f_\nu(X,Y)|\ge n^{3/2-o(1)}.}       \tag{1}
~~~

A matching uses distinct row indices and distinct column indices. All the matrices use the same pairs. This holds for every choice of the endpoint words.

More generally the proof works at arbitrary slow retained rates, for any integer $r\ge2$ allowed to grow, provided

~~~math
  r\ln(rn/d)+\sum_{\nu=1}^r
          \big(\tfrac12\ln n-\ln k_\nu\big)_+=o(\ln n).              \tag{2}
~~~

The [degree comparison at the leading rate](../2026-12-23/the-first-injective-shift-of-ordinary-subset-sum-differences.md#the-native-count-fixes-the-logarithmic-size) gives $\ln d\sim\ln n$ there. Thus even for a uniform lower bound $`k_\nu\ge n^{1/2-o(1)}`$ the allowed number of matrices can tend to infinity sufficiently slowly.

There is a common distribution of the matching across angles. Fix $`0<\eta<\min(1/4,\epsilon)`$ and partition the circle into $\lceil M/n^\eta\rceil$ equal half-open arcs $I$ with arbitrary origin. Use rows with $X\in I$ and columns with $Y^{-1}\in I$ in the same block. Let $`q_I`$ be the largest matching in that block with all $`|f_\nu|\ge n^{3/2-\epsilon}`$. We give explicit weights $`p_I\ge0`$ depending only on $\alpha,n,r$, the row grid and the arcs, with

~~~math
               \sum_I p_I=d,\qquad \sum_I(p_I-q_I)_+=o(d).          \tag{3}
~~~

Since the number of arcs is $o(d)$ by (2), one can take $`\min(q_I,\lfloor p_I\rfloor)`$ pairs per block. This gives (1) by letting the fixed tolerances decrease sufficiently slowly.

## The projection and its singular values

Pad the matrix $`U_N`$ of the first $N$ power columns in the integral basis of $\mathbb Z[\alpha]$ to width $M$ by zeros. Put

~~~math
 W=(U_NU_N^*)^{-1/2},\quad C=W U_N,\quad
 L_{X,a}=M^{-1/2} X^a,\quad V_{i,Y}=M^{-1/2}Y^i
                       \quad(0\le a,i\lt M).
~~~

The rows of $C$ are orthonormal, and $L,V$ are unitary. Let $R$ be the coefficient matrix of $`\prod_\nu f_\nu`$, padded by zeros to size $M$. Use

~~~math
 B=LRV,\qquad P=LC^*CL^*,\qquad H=PB,\qquad
 p_I=\sum_{X\in I}P_{X,X},\qquad A=n^{3r/2-1}.
~~~

Thus $`B_{X,Y}=M^{-1}\prod_\nu f_\nu(X,Y)`$ and $P$ is a rank-$`d`$ orthogonal projection.

We claim that for every fixed $\delta>0$, at least $d-o(d)$ singular values of $H$ are at least $A n^{-\delta}$. Indeed the nonzero singular values are those of $CR$. The [Gram determinant argument](common-large-fourier-entries-of-the-signed-progression-matrices.md#a-finite-inequality-from-the-product) with $l=\lfloor d/s\rfloor=o(n)$ gives

~~~math
   \prod_{j=1}^d \sigma_j(H)\ge
      \left(e^{-O(1)}\binom{l+r-1}{r-1}\prod_\nu k_\nu\right)^d
                  \ge A^d\exp(-o(d\ln n)).
~~~

Here $N-2l\ge n$ eventually and the [increment bound](common-large-fourier-entries-of-the-signed-progression-matrices.md#applying-the-inequality) is $O(s)$ at all lengths from $n$ onwards, so the constant in the first inequality is absolute. Use $\binom{l+r-1}{r-1}\ge(l/r)^{r-1}$ and (2) for the second. For each $1\le h\le d$ the product of the top $h$ singular values is at most

~~~math
       \left(\frac{M^{2-2/r} n^2}{h}\right)^{rh/2}
                          \le A^h\exp(o(d\ln n)).
~~~

The first bound follows by projection and the [power sum bound for the product matrix](common-large-fourier-entries-of-the-signed-progression-matrices.md#applying-the-inequality). The logarithmic cost over $A^h$ is at most $rh\ln r+(rh/2)\ln(n/h)=o(d\ln n)$ by (2) and $h\ln(d/h)=O(d)$. Comparing the two products proves the claim.

## Exact shift identities

For a grid matrix $J$ with row labels $X$ and column labels $Y$ define its displacement by

~~~math
           (\mathcal D J)_{X,Y}=(X-Y^{-1})J_{X,Y}.
~~~

For $P$ use $X-X'$ instead, with $X'$ the column label on the row grid. Then

~~~math
                \mathop{\mathrm{rank}}\mathcal D P\le 6,\qquad
                \mathop{\mathrm{rank}}\mathcal D^r H\le 7r+1 .           \tag{4}
~~~

Let $`S=L^*\mathop{\mathrm{diag}}(X)L`$, $`T=V\mathop{\mathrm{diag}}(Y^{-1})V^*`$. Both act as the forward shift on coordinate vectors, with wrap factors $u^M$ and $v^{-M}$ respectively. Write $`D=W M_\alpha W^{-1}`$ with $`M_\alpha`$ multiplication by $\alpha$. For $S'=S,T$,

~~~math
           \mathop{\mathrm{rank}}(CS'-DC)\le2,\qquad
           \mathop{\mathrm{rank}}(S'C^*-C^*D)\le4.
~~~

The first difference can have nonzero columns only at $N-1,M-1$. For the second, $`DD^*-1`$ has rank at most two since shifting the $N$ columns replaces the first power by the next unused one in the Gram matrix. Thus $`D-(D^*)^{-1}`$ has rank at most two. Take the adjoint of the first relation and multiply by $S'$ on the left and $`(D^*)^{-1}`$ on the right. The bound for $P$ follows by writing $`SC^*C-C^*CS`$ as the sum of the two errors.

By the [lifted product identity](common-large-fourier-entries-of-the-signed-progression-matrices.md#a-finite-inequality-from-the-product),

~~~math
  H=L J E V,\qquad J=C^* W M_{\prod_\nu k_\nu z_\nu} W^{-1} C,
  \qquad E=\mathop{\mathrm{diag}}(a_i),\qquad
  a_i=[t^i](1+t+\cdots+t^{n-1})^r .
~~~

The $`z_\nu`$ are the lifted first differences. Multiplication operators commute, so $`\mathop{\mathrm{rank}}(SJ-JT)\le6`$. For any matrix $F$,

~~~math
      SJF-JFT=(SJ-JT)F+J(TF-FT).
~~~

Iterating, the $`r`$th displacement in coefficient coordinates is a sum of $r$ terms involving $SJ-JT$ after further displacements, and a term $`J(\mathop{\mathrm{ad}}_T)^r E`$, where $`\mathop{\mathrm{ad}}_T F=TF-FT`$. We detail the rank accounting below.

All the error columns belong to $`\sum_{b=0}^{r-1} S^b\mathop{\mathrm{im}}(SJ-JT)`$, of dimension at most $6r$. Indeed each subsequent displacement multiplies by $S$ on the left or by $T$ on the right. Also $`(\mathop{\mathrm{ad}}_T)^r E`$ is $T^r$ times a diagonal of circular differences of order $r$, up to the sign convention for differences. The wrap phases cancel under conjugation. At most $r+1$ differences are nonzero, since multiplying the generating polynomial by $(1-t)^r$ gives $(1-t^n)^r$ modulo $t^M-1$. This proves (4).

## Removing entries outside the angular blocks

Let $\Pi$ keep just entries in the same block, using row labels on both sides for $P$. This operation contracts the operator, Frobenius and nuclear norms, denoted by $`\|\cdot\|_{\rm op},\|\cdot\|_F,\|\cdot\|_*`$. Indeed average multiplication on the two sides by the same independent signs on the arcs. The nuclear norm is the sum of singular values.

For $G=P,H$, the matrix $G-\Pi G$ is a matrix of rank at most $n^{1-\eta+o(1)}$ plus an error of Frobenius norm at most $n^{-100r}$. To verify this, take one row arc $I$. Split it into $O(\ln M)$ subarcs by dyadic distance to its endpoints, keeping rows within angular distance $1/M$ of either endpoint separately. There are only $O(1)$ such rows. By subdividing each remaining piece a bounded number of times, its midpoint $z$ on the unit circle satisfies

~~~math
        |X-z|\le |z-w|/2,\qquad |z-w|\gg 1/M
~~~

for all rows $X$ in the piece and all column points $w$ outside $I$. Here $w=X'$ for $P$ and $w=Y^{-1}$ for $H$. This follows from the comparison between chord and angular distance.

Write $b=1$ or $r$ as in (4). On this rectangle recover $G$ from $\mathcal D^bG$ by entrywise multiplication by

~~~math
     (X-w)^{-b}=(z-w)^{-b}
       \sum_{j\ge0}(-1)^j\binom{b+j-1}{j}
                         \left(\frac{X-z}{z-w}\right)^j .
~~~

Each term multiplies rows and columns by separate scalars. The absolute tail after $h$ terms is at most $`(C_0 M)^b(2/3)^h`$ for an absolute $`C_0`$, by summing the binomial series at $3/4$. Since $`\|\mathcal D^bG\|_F\le 2^b\|G\|_F`$, $`\|P\|_F=\sqrt d`$ and $`\|H\|_F\le\|B\|_F\le n^{2r-1}`$ by Parseval, $`h=\lceil C_1 r\ln n\rceil`$ terms suffice for the stated error with $`C_1`$ large. The rectangles are disjoint. Adding ranks over all pieces costs $O((M/n^\eta) r^2\ln^2 n)=n^{1-\eta+o(1)}$ by (2).

## Recovering the matching in each block

Set $\gamma=\eta/(16r)$. Zero out every column of $B$ containing a point where any $`|f_\nu|>n^{3/2+\gamma}`$. Call the result $B'$ and put $H'=PB'$. Parseval bounds the number of removed columns by $r M^2 n^{-1-2\gamma}=o(d)$, since (2) gives $\ln(n/d)+\ln r=o((\ln n)/r)$. The remaining factors and Parseval on one matrix give

~~~math
             \|H'\|_F\le\|B'\|_F
                 \le n\,n^{(r-1)(3/2+\gamma)}
                 \le A\sqrt n\, n^{\eta/16}.
~~~

Removing columns commutes with $\Pi$, so the estimate on $H-\Pi H$ applies to $H'-\Pi H'$ as well. We have

~~~math
 \begin{aligned}
   \|H'-\Pi(P)\Pi(B')\|_*
    &\le \|H'-\Pi H'\|_*+
                  \|\Pi((P-\Pi P)B')\|_*
    \\ &\le A n^{1-\eta/2+\eta/16+o(1)} .
 \end{aligned}
~~~

Indeed the low rank portions have nuclear norm at most the square root of their rank times their Frobenius norm. For the second one use $`\|P-\Pi P\|_{\rm op}\le2`$ before multiplying by $B'$. The approximation errors even after multiplication are negligible by the preceding bounds.

Inside $\Pi(B')$ keep just the entries where every $`|f_\nu|\ge n^{3/2-\epsilon}`$, obtaining a matrix $`B_0`$. Each discarded entry has modulus at most $A n^{-\epsilon+\eta/16}$. There are $O(M n^\eta)$ positions in the blocks. Their Frobenius bound times $\sqrt M$ gives a nuclear norm of at most $A n^{1+\eta/2-\epsilon+\eta/16+o(1)}$. Consequently

~~~math
             H=\Pi(P)B_0+J_0+J_1,\qquad
      \mathop{\mathrm{rank}}J_0=o(d),\qquad
      \|J_1\|_*\le A n^{1-\eta/3},                                  \tag{5}
~~~

where $`J_0=H-H'`$.

Let $Q$ be the orthogonal projection onto the range of $`\Pi(P)B_0`$. It is block diagonal. Its rank in each block $I$ is at most $`q_I`$, because a nonzero minor of $`B_0`$ supplies a matching. On the span of the left singular vectors of $H$ with singular value at least $A n^{-\eta/8}$, choose the right inverse $Z$ given by the singular value decomposition. Extend it by zero elsewhere. Its norm is at most $A^{-1}n^{\eta/8}$. Intersect this span with $`\ker(J_0 Z)`$, and write $`P_1`$ for the projection onto the intersection. Then $`P_1\le P`$ has rank $d-o(d)$ by the singular value estimate and (5). Since $`HZP_1=P_1`$,

~~~math
          \|(1-Q)P_1\|_*
              \le \|J_1\|_*\|Z\|_{\rm op}=o(d).
~~~

Thus $`\mathop{\mathrm{tr}}((1-Q)P)=o(d)`$. The contribution of each diagonal block to this trace is nonnegative and at least $`p_I-q_I`$, since the compression of $P$ lies between zero and the identity. This proves (3).

The result identifies where simultaneous large entries must occur if the rate and the progression lengths satisfy (2). It does not bound the [largest signed budget](long-progressions-in-many-directions-in-the-original-binary-sums.md#a-lower-bound-for-the-binary-count-from-one-containment) absolutely or exclude a sequence of slow minima.
