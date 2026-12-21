# Rigidity for the two sumsets at one prime

Use the [two ordinary sumsets](two-ordinary-sumsets-at-the-same-multiplier-and-a-fixed-stride.md#a-finite-additive-inequality). Fix a sufficiently large integer $Q$. Write $n=Qm$, take a prime $p$ of bit length $2n$ and $x$ of order greater than $\sqrt p$. Let $A$ consist of the binary sums on the powers of $x$ in positions $0,\ldots,n-1$, and $B$ of those on positions $0,Q,\ldots,(m-1)Q$. The notation $r\cdot A$ means the sum of $r$ copies. Put $K=2^{\lfloor\sqrt m\rfloor}$. All estimates are uniform at the given prime as $m\to\infty$ for fixed $Q$.

## The partition when the digit set has few sums

Suppose

~~~math
                            |K\cdot A|\le(5Q)^m .                    \tag{1}
~~~

Then the **entire partition** of the digit words $[0,K]^n\cap\mathbb Z^n$ by their values at $x$ coincides with their partition at one nontorsion algebraic unit $\alpha$ of degree $`d=O_Q(\sqrt m)`$. Its monic minimal polynomial $P$ is exactly the monic gcd over $\mathbb Q$ of all nonzero differences of words agreeing at $x$. In particular $P(x)=0\bmod p$.

Write $H=\ln M(P)$ and use the power basis in $\mathcal O=\mathbb Z[\alpha]$. In $\mathcal O\otimes\mathbb R$ take the zonotope $`Z=\sum_{i<n}[0,\alpha^i]`$, with volume normalized by $\mathcal O$. Then

~~~math
   |K\cdot A|=(1+o(1))K^d\mathop{\mathrm{vol}}Z,\qquad
   (n-d)H\le\ln\mathop{\mathrm{vol}}Z\le nH+d\ln n.                     \tag{2}
~~~

Suppose in addition that

~~~math
                         |Q\cdot B|\ge(0.999(Q+1))^m .                \tag{3}
~~~

Then $\beta=\alpha^Q$ still has degree $d$. For $I=[\mathbb Z[\alpha]:\mathbb Z[\beta]]$ and $k=\lfloor m/d\rfloor$ we have

~~~math
   \boxed{\displaystyle
          \frac{|K\cdot A|}{|Q\cdot B|}
           \ge (1-o(1))\, I K^d
                        \left(1+\frac{1}{Qk}\right)^{-d}.}            \tag{4}
~~~

Thus the factor multiplying $I K^d$ stays bounded below, and tends to one if $d=o(\sqrt m)$. In particular

~~~math
 \begin{aligned}
   \ln I+d\ln K
      &\le m\ln\frac{5Q}{0.999(Q+1)}+O_Q(1),
   \\ \ln(0.999(Q+1))-o(1)
      &\le QH\le \ln(5Q)-\frac d m\ln K+o(1).
 \end{aligned} \tag{5}
~~~

A degree at least a fixed multiple of $\sqrt m$ therefore gives a fixed exponential gain over inclusion. For example (1) and (3) cannot hold for $d\ge 2.33\sqrt m$ at large $m$. The gain in (4) alone can be subexponential when $d=o(\sqrt m)$.

## A bound for every fiber of the digit box

Put $`S=\ln|K\cdot A|`$ and $\lambda=\ln(K/n^3)$. At each width $v\le n$ let $`\Lambda_v`$ be the integer lattice of relations at $x$ modulo $p$. Choose a greatest-rank minimizer $`M_v\subseteq\Lambda_v`$ of

~~~math
              \ln\det M+\lambda(v-\mathop{\mathrm{rank}}M)
~~~

with covolume in the span. Put $`D_v=v-\mathop{\mathrm{rank}}M_v`$. We claim that

~~~math
            S\ge\ln\det M_v +D_v\ln K-O((D_v+1)\ln n).               \tag{6}
~~~

Write $`D=D_v`$, $r=v-D$, and let $\Pi$ project orthogonally off the span of $`M_v`$. The [variational comparisons](the-full-fitting-lattice-at-twice-the-minimum.md#widths-with-equal-codimension) give minimum distance at least $e^\lambda$ in $`\Pi\Lambda_v`$ and at least $e^{-\lambda}$ in the dual of $`M_v`$ in its span. Indeed adjoining a lifted projected vector proves the first bound. Testing the kernel of a primitive dual vector gives the second, since the quotient has length the reciprocal of that vector's length. Also $`M_v`$ is saturated in $`\Lambda_v`$.

In a single residue, the projections of the words of length $v$ are in one coset of $`\Pi\Lambda_v`$, in a ball of radius $K\sqrt n$. Packing in dimension $D$ bounds their number by $(1+2K\sqrt n e^{-\lambda})^D$. For a fixed projection the words in the residue lie in a single translate of $`M_v`$. By the [Euclidean covering estimate](a-single-prime-error-for-band-persistence-and-the-return-index.md#coupling-with-a-bounded-total-error) its covering radius in the span is at most $\rho=Cn e^\lambda=CK/n^2$. Add the Voronoi cell to each word. The resulting disjoint interiors have volume $`\det M_v`$ each and fit inside a section of $[-\rho,K+\rho]^v$ by an affine $r$-plane.

That section has volume at most $\binom vD^{1/2}(K+2\rho)^r$. Indeed the matrix of any orthonormal frame of the plane has an $r$-row minor of magnitude at least $\binom vr^{-1/2}$ by Cauchy–Binet. Project onto those coordinates. These estimates include dimension zero, with the volume of a point taken as one. Dividing $(K+1)^v$ by the resulting upper bound for a residue and using inclusion into the full word proves (6).

## One polynomial for every digit equality

By (1) and (6), $`D_v=O_Q(\sqrt m)`$ and $`\ln\det M_v\le S+O_Q(\sqrt m\ln n)<\ln p`$ at every width. Each minimizer is therefore saturated also in $\mathbb Z^v$. Its ambient saturation index divides $p$ by saturation in the kernel, and is at most its covolume.

For clarity, the [equal codimension argument](a-lower-bound-for-the-loss-at-every-stride-in-a-prime-cycle.md#a-lift-allowing-very-few-different-readings-per-residue) applies to these same kernels. Padding either way places $`M_v`$ in $`M_{v+1}`$. From the first nonzero rank the codimension decreases weakly, since a shift adds at least one rank. On two consecutive widths of equal codimension the upper minimizer consists of all fitting shifts of one primitive integral polynomial of that degree with both extreme coefficients nonzero. This uses the invertibility of $x$ for shifting backwards, and the ambient saturation just verified.

Take the last such tie between $\lceil n/2\rceil$ and $n$, which exists since the ranks are nonzero there and $`D_v=O_Q(\sqrt m)`$. Write $w$ for its upper width and $`D=D_w`$. Then $n-w\le D$ by the subsequent strict drops, and $D\ge1$ since the kernel has covolume $p$. Let $F$ be the resulting polynomial. Successive orthogonalization of its shifts gives

~~~math
        (w-D)\ln M(F)\le\ln\det M_w .
~~~

Indeed each residual is $F$ times a real monic polynomial, so apply Jensen and Parseval. Hence $`\ln M(F)\le\ln(5Q)/Q+o(1)<\ln2`$. Both end coefficients are units. Choose an irreducible monic factor $P$ vanishing at $x$. It cannot be cyclotomic since $\varphi(r)^2\ge r/2$ implies that a cyclotomic factor of degree at most $n$ has order at most $2n^2$, whereas $x$ has order greater than $\sqrt p$. Thus $P$ has the asserted nontorsion unit root $\alpha$.

Since $d\le D$, $H\le\ln M(F)$, $H=O(1)$ and $n-w\le D$, (6) now gives

~~~math
                  nH+d\ln K\le S+O_Q(\sqrt m\ln n).                  \tag{7}
~~~

For a difference $f$ of two allowed words with $f(\alpha)\ne0$, the log absolute norm of $f(\alpha)$ is at most $nH+d\ln(Kn)$ by the triangle inequality at each conjugate. By (7) this is below $\ln p$. A vanishing reading at $x$ would make the nonzero integer norm divisible by $p$, since the evaluation map on $\mathbb Z[\alpha]$ reduces $\alpha$ to $x$. Conversely every equality at $\alpha$ holds at $x$. This proves exact agreement of the partitions.

## Filling the real box up to a thin boundary

We record the needed coefficient bound

~~~math
                         \ln\|P\|_1\ll\sqrt d\ln(2d).                 \tag{8}
~~~

Here $`\|P\|_1`$ is the sum of the absolute coefficients, and $H\le1$. Fold the conjugates $`\alpha_i`$ to points $`z_i`$ of the closed disk by reflecting exterior points to $`1/\overline{\alpha_i}`$. Put $r=e^{-1/d}$. Expanding the logarithm gives

~~~math
  \sum_{l\ge1}\frac{r^{2l}}l\left|\sum_i z_i^l\right|^2
                  =-\sum_{i,j}\ln|1-r^2 z_i\bar z_j|
                  \ll d\ln(2d).
~~~

The diagonal costs $O(d\ln(2d))$. For the other pairs use

~~~math
       |1-r^2z_i\bar z_j|\ge r^2|1-z_i\bar z_j|
           \ge r^2 \frac{|\alpha_i-\alpha_j|}
                         {\max(1,|\alpha_i|)\max(1,|\alpha_j|)} .
~~~

The second inequality is equality after removing $r^2$ in the mixed inside and outside case. When both points are inside or both outside it follows from $`|1-z_i\bar z_j|\ge|z_i-z_j|`$. The product of the ordered off-diagonal distances is the absolute discriminant, at least one, so the off-diagonal cost is at most $2(d-1)(1+H)$.

On the unit circle write $`|P(z)|=e^H\prod_i |1-z_i\bar z|`$. By the first inequality above and Cauchy–Schwarz,

~~~math
      \ln|P(z)|\le H+2+
               \left(\sum_{l\ge1}\frac{r^{2l}}l\left|\sum_i z_i^l\right|^2\right)^{1/2}
               \left(\sum_{l\ge1}\frac{r^{2l}}l\right)^{1/2}.
~~~

Each coefficient is bounded by the supremum, proving (8). Thus $`a=\lceil\|P\|_1\rceil=K^{o(1)}`$. In particular $P$ itself is a difference of two allowed words, which proves the gcd assertion.

More generally allow an integer upper digit $`K_i\le K`$ at each position and write $`W=\sum_{i<n}[0,K_i\alpha^i]`$. If $`b=\min_i K_i`$ satisfies $d a/b=o(1)$, the number of outputs is

~~~math
                             (1+o(1))\mathop{\mathrm{vol}}W .             \tag{9}
~~~

To see this, take an integer lattice point with real digits in $`[a,K_i-a]`$. It has an integer preimage since the first $d$ powers are a lattice basis. The difference of the two preimages is a real linear combination of the fitting shifts of $P$ by polynomial division. Round those multipliers to the nearest integers and add the resulting combination to the integer preimage. At each position the rounding error is bounded by $`\|P\|_1/2`$ since each coefficient of $P$ enters at most once. Hence this lattice point is represented with allowed integer digits.

The translates of the centered unit cell in the first $d$ directions around the outputs cover the image of the smaller real box with digits in $`[a+1,K_i-a-1]`$. Indeed rounding the first $d$ real coordinates of a point in the power basis to the nearest lattice point changes just those digits by at most $1/2$. Conversely the cells are contained in the image with digits in $`[-1,K_i+1]`$. Centering and comparing by dilation bounds the ratio to $`\mathop{\mathrm{vol}}W`$ between $(1-(2a+2)/b)^d$ and $(1+2/b)^d$. Exact lifting transfers the count at these digits to $x$. This proves (9), in particular the first part of (2).

The volume of $Z$ is the sum of the absolute maximal minors of the power columns. Their Euclidean norm equals the volume of the fitting shifts of $P$ by [complementary minors](the-radial-contribution-and-the-largest-folded-minor.md#retaining-the-radial-factors), so it is at least $e^{(n-d)H}$. For the other direction evaluate a minor at all conjugates. This multiplies its absolute determinant by the square root of the absolute discriminant, at least one. Apply Hadamard to the full conjugate matrix. The row at $`\alpha_i`$ has norm at most $`\sqrt n\max(1,|\alpha_i|)^n`$, so Cauchy–Binet bounds the Euclidean norm of the minors by $n^{d/2}e^{nH}$. Cauchy–Schwarz costs another factor of at most $\binom nd^{1/2}\le n^{d/2}$ for the sum. This proves (2).

## Counting the lattice points of the stride zonotope

Assume (3). Put $e=[\mathbb Q(\beta):\mathbb Q]$. Then $\ln M(\beta)=QHe/d$. The elementary embedding count used in [the two sumsets estimate (4)](two-ordinary-sumsets-at-the-same-multiplier-and-a-fixed-stride.md#matching-the-measure-to-the-number-of-copies) gives

~~~math
              \ln|Q\cdot B|\le mQHe/d+e\ln(8Qm).
~~~

Since (7) gives $QH\le\ln(5Q)+o(1)$, a degree drop would imply $e/d\le1/2$ and contradict (3) for large $Q$. Thus $e=d$. Together with (2) this proves the measure bounds of (5).

We need a lattice point estimate. For a full rank list $`u_1,\ldots,u_m`$ of vectors in a lattice of rank $d$, put $`Z'=\sum_{i=1}^m[0,u_i]`$. Suppose the list contains $k$ disjoint bases of its rational span. With volume normalized by the lattice, for every positive integer $Q$,

~~~math
              \#(Q Z'\cap\Lambda)
                      \le (Q+1/k)^d\mathop{\mathrm{vol}}Z'.              \tag{10}
~~~

Here $\Lambda$ denotes the lattice. For each independent sublist $J$ let $g(J)$ be the index of its integer span in the lattice on its real span, with $g(\varnothing)=1$. The lattice count equals

~~~math
                           \sum_{J\ {\rm independent}}Q^{|J|}g(J).
~~~

Indeed, delete a nonzero last vector $`u=g u_0`$ with $`u_0`$ primitive and project along $`u_0`$ to the quotient lattice. In each fiber over a lattice point of the projected zonotope the interval of intersection grows by $Qg$ lattice steps on adding $[0,Qu]$, contributing exactly $Qg$ further points. This also holds for a point interval or an interval originally missing the lattice. The recurrence agrees with the displayed sum since the indices of independent lists containing $u$ are $g$ times the projected indices of the remaining vectors, by extending $`u_0`$ to a lattice basis. Induction on the list, discarding zero vectors, proves the formula even for lower rank lists.

An independent sublist of size $i$ extends to at least $k^{d-i}$ full bases. With current rank $j$ there are at least $k(d-j)$ choices outside the current span from the disjoint bases. Divide the product of these bounds by $(d-i)!$ to forget the order. Every full determinant containing $J$ is divisible by $g(J)$, as seen in a basis adapted to its saturated span. Counting nested pairs now gives

~~~math
      k^{d-i}\sum_{|J|=i}g(J)
           \le\binom di\sum_{|J|=d}g(J)
           =\binom di\mathop{\mathrm{vol}}Z',
~~~

where only independent sublists occur. Summing with the digit weights proves (10).

## Combining the rows

Take $`Z'=\sum_{j<m}[0,\beta^j]`$ in the common field, with lattice $\mathbb Z[\beta]$. It contains the required $k$ disjoint power bases since multiplication by $\beta$ is unimodular in this order. By (10),

~~~math
              |Q\cdot B|\le (Q+1/k)^d
                   \mathop{\mathrm{vol}}_{\mathcal O}(Z')/I .
~~~

On the other hand $`Z=\sum_{i<Q}\alpha^i Z'`$ by partition into rows. Multiplication by $\alpha$ is unimodular in $\mathcal O$, so Brunn–Minkowski gives $`\mathop{\mathrm{vol}}_{\mathcal O} Z\ge Q^d\mathop{\mathrm{vol}}_{\mathcal O} Z'`$. This and (2) prove (4). Finally $`d\ln(1+1/(Qk))=O_Q(d^2/m)=O_Q(1)`$, giving the index and degree bound in (5).

The index itself satisfies $\ln I\le (d/2)\ln d+(d-1)QH$ by evaluating the power basis of $\beta$ at all conjugates, applying Hadamard and dividing by the square root of the discriminant of $P$ in absolute value. Thus for $d=o(\sqrt m)$ the proven factor in (4) is $\exp(o(m))$. The uniform exponential gain required in the two-set inequality remains open.
