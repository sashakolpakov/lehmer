# One field for linear relations between many dilates of the power sums

## The finite statement

Let $p$ be an $n$-bit prime and let $x$ have order at least $n$ modulo $p$. Put

~~~math
  A=\sum_{i=0}^{n-1}\{0,x^i\},\quad S=\ln|A|,\quad s=S/n,\quad
  \ell=\ln(1/s),\quad Z=2S-\ln\left|\sum_{i=0}^{2n-1}\{0,x^i\}\right|.
~~~

Take $s$ sufficiently small. For a tuple $`\lambda=(\lambda_1,\ldots,\lambda_r)`$ of nonzero elements of $`\mathbb F_p`$ put

~~~math
                    L(\lambda)=\ln|\lambda_1 A+\cdots+\lambda_r A| .
~~~

**Theorem.** There is one nontorsion algebraic unit $\alpha$ with a reduction to $x$ at a fixed place of $K=\mathbb Q(\alpha)$ over $p$, such that

~~~math
   d=[K:\mathbb Q]\ll s^{1/3} Z/\ell,\qquad H_K(\alpha)\le s.
~~~

Here $`H_K`$ is absolute logarithmic height multiplied by $d$. Fix an absolute sufficiently small $c>0$. Simultaneously for **all** $r$ with $rs\le c$ and all $\lambda$, there is a $K$-linear subspace $E\subseteq K^r$ of dimension $t\ge1$ containing $\lambda$ on reduction, with

~~~math
 \boxed{\begin{aligned}
            L(\lambda)&\ge tS-O(rZ/\ell),
            \\ L(\lambda)&\ge tS+H_K(E)-O(rZ/\ell).
 \end{aligned}}                                                       \tag{1}
~~~

The second estimate pays for the joint projective height of **all** maximal minors of a basis of $E$. All implied constants are absolute.

More precisely, choose any $t$ coordinates forming a basis on $E$, meaning that projection onto them is an isomorphism. Call this index set $I$. The equations of $E$ in these coordinates are

~~~math
        X_j=\sum_{i\in I} b_{ji}X_i,\qquad j\notin I.
~~~

For every nonzero entry, $`b_{ji}`$ is a unit at the chosen place and

~~~math
      \boxed{H_K(b_{ji})\le L(\lambda)-tS+O(rZ/\ell)\le 2rS.}         \tag{2}
~~~

The same equations hold at $\lambda$ after reduction. Thus a deficit $rS-L(\lambda)>C rZ/\ell$ supplies a nonzero relation with one coefficient one, all nonzero coefficients local units, and the same height bound. More generally the number of independent relations is at least $(rS-L(\lambda)-C rZ/\ell)/S$. The pivot coordinates and all the equations can depend on the tuple. The field and reduction are chosen before seeing the tuple.

This extends the [two-dilate estimate](simultaneous-height-bounds-for-modular-dilates-at-the-original-bit-length.md#the-comparison-in-a-number-field). The [tree inequality](#a-bound-from-any-spanning-tree) below converts the joint height into separate contributions from successive gaps in an arbitrary list of powers.

## The recurrence attached to a tuple

Use the [ordinary optimizer and notation](the-weighted-cost-of-two-modular-readings.md#an-arbitrary-multiplier-and-an-arbitrary-dilate) at width $n$ and price $u=\ln\sqrt2$. Thus $M$ is the greatest-rank minimizer of log covolume plus $u$ times codimension in the integer relation kernel at $x$, $k$ its codimension and $G$ the monic gcd of its rows. We use

~~~math
    G(x)=0\pmod p,\quad G(0)=\pm1,\quad
    \deg G\le k,\qquad k\ell\ll X=S-n\ln M(G)\ll Z\le S,
~~~

where $M(G)$ is Mahler measure. Write $`V_B`$ for the space of recurrence sequences of a monic divisor $B$ of $G$ in the specified width, or equivalently the annihilator of the fitting multiples of $B$. For a rational space $U$ let $h(U)$ be the log sum of absolute values of the maximal minors of a lattice basis of its integer points.

Call a divisor marked if it vanishes at $x$ modulo $p$. Use the [common marked factor from (8)–(9)](simultaneous-height-bounds-for-modular-dilates-at-the-original-bit-length.md#a-single-factor-chosen-before-testing-the-dilates). Fix one marked irreducible $P$ dividing **every** marked $B\mid G$ with

~~~math
                      h(V_B)+k\ln3<\tfrac12\ln p                     \tag{3}
~~~

at width $n$. This includes $G$. Take $\alpha=T\bmod P$ and a place as there. The degree and height bounds follow from [the marked degree estimate (1)](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients).

At width $v$ let $`R_v`$ be the greatest-rank optimizer for the [weighted cost (2)](a-submodular-formula-for-all-alphabets.md#a-weighted-determinant) plus $u$ times codimension on the following kernel, and write $C(v)$ for its minimum.

~~~math
     \Lambda_v=\{(f_1,\ldots,f_r): f_i\in\mathbb Z[T],\quad
              \deg f_i\lt v,\quad \sum_i\lambda_i f_i(x)=0\bmod p\}.
~~~

Take $C(0)=0$. The scalar and pair argument gives, uniformly in $r$,

~~~math
      C(n)=L(\lambda)+O(rZ/\ell),\qquad M^{\oplus r}\subseteq R_n.    \tag{4}
~~~

Here are the details for the dependence on $r$. Interleave the $r$ channels as a single list modulo $G(T^r)$. Its ordinary optimizer is $M^{\oplus r}$ by the [direct sum proof](the-weighted-cost-of-two-modular-readings.md#applying-the-formula-for-all-images), iterating the intersection and projection argument. The gcd is $G(T^r)$ and the log support, excess over the width times log measure, and codimension are all multiplied by $r$. The rate is unchanged from the scalar remainder calculation modulo $G$. In particular the excess is $O(rX)$ by the scalar argument there. The tuple kernel contains the ordinary optimizer and so does its weighted optimizer, by the same submodularity and monotone correction. Apply the [common metric formula (1)](one-metric-for-all-alphabets-and-all-images.md#a-minimum-of-affine-functions) with the interleaved list, then the [weighted comparison (4)](a-submodular-formula-for-all-alphabets.md#a-weighted-determinant). The error is $O(rk+rs^{1/48}X)=O(rZ/\ell)$, proving (4).

The [weighted submodularity (5)](a-submodular-formula-for-all-alphabets.md#exact-submodularity-and-shift-inclusion) gives concavity of $C$. In width $v+1$ take both translates of $`R_v`$. Their intersection fits in the middle $v-1$ sites of every channel, their sum fits in $v+1$, and the costs of padded zero columns cancel. Thus $C(v+1)+C(v-1)\le2C(v)$. The same inclusion argument as in the pair proof puts all translates of shorter optimizers in the longer one. In particular for $n\le v\le n+rk+1$,

~~~math
        C(v)\le(v/n)C(n)\le L(\lambda)+O(rZ/\ell),                   \tag{5}
~~~

since $C(n)\ll rS$, $rs\le c$ and $k\ll Z/\ell$. This saves a factor compared with padding at constant cost per site.

On this range each optimizer is saturated in the full integer lattice. Saturation within its kernel follows from optimality. Any remaining index would be $p$ and force cost at least $\ln p$, contrary to (5). The codimension at $n$ is at most $rk$. It is nonincreasing thereafter since translates of the active last coordinate of $M$ give an independent last entry in each channel. Both endpoints are active by the scalar shift argument. Choose $m\in[n,n+rk]$ with equal codimensions at $m,m+1$.

Set $`W=R_m^\perp`$ over the rationals. The two restrictions of $`R_{m+1}^\perp`$ to $m$ consecutive positions are isomorphisms onto $W$, by the endpoint condition and equal dimensions. As in the [invariant space argument](the-two-projections-of-a-pair-recurrence.md#the-invariant-spaces), sliding these windows gives bi-infinite sequences and every shift of the scalar optimizer kills each component. Thus the shifts of the gcd $G$ do too, by Bézout over the rationals. Consequently

~~~math
          W\subseteq V_G^r,\qquad TW=W,\qquad
          h(W)\le L(\lambda)+O(rZ/\ell),\qquad \dim W\le rk.          \tag{6}
~~~

Here $T$ acts by simultaneous forward shift. The height bound follows by complementary minors for saturated lattices, (5) and the weighted comparison. Moreover the reduction of $W$ contains

~~~math
              (\lambda_i v_x)_{i=1}^r,\qquad
                    v_x=(1,x,\ldots,x^{m-1})^{\mathsf T}.             \tag{7}
~~~

Indeed this vector annihilates $`R_m`$ modulo $p$, and the two saturated perpendicular lattices retain their complementary ranks there.

## Choosing the subspace and reducing the equations

Define

~~~math
       E=\{b\in K^r:(b_i v_\alpha)_{i=1}^r\in W\otimes K\},
       \qquad v_\alpha=(1,\alpha,\ldots,\alpha^{m-1})^{\mathsf T}.
~~~

We first record two facts. A shift-invariant subspace of $`V_G`$ is $`V_B`$ for a divisor $B$ of $G$, by the cyclic companion description. In a projection of $W$ onto a subset of channels, the $\alpha$-eigenspace can be larger than the projection of the original eigenspace because of Jordan blocks. We will only use inclusion, except where injectivity on the whole $P$-primary part is proved.

For any $B$ divisible by $P$, at width $m$ we have

~~~math
                             h(V_B)\ge S-k\ln2 .                      \tag{8}
~~~

This is the [unit cell estimate](simultaneous-height-bounds-for-modular-dilates-at-the-original-bit-length.md#the-comparison-in-a-number-field) on the remainder zonotope. The binary remainders distinguish at least $e^S$ modular outputs, and doubling the zonotope accommodates a translated unit cell per remainder. For all divisors the height at $n$ is at most the height at $m$ by restriction.

The projection of $W$ onto even one channel is $`V_B`$ with $`h(V_B)\le h(W)`$ by the [projection bound (2)](heights-under-iteration-of-a-linear-relation.md#heights-of-images-and-kernels). Equation (7) makes $B$ marked, so (3) gives $P\mid B$. To see that $E$ itself is nonzero, decompose $W$ into primary parts for $T$ over $\mathbb Q$. Projection commutes with $T$, so the $P$-primary part of $W$ must be nonzero. Every nonzero such part has an $\alpha$-eigenvector over $K$ by irreducibility, and these eigenvectors have the displayed form. Thus $`t=\dim_K E\ge1`$.

Choose pivot coordinates $I$ as in the statement. Projecting onto one pivot gives a space containing $`V_P`$ by Galois conjugation, since it contains $`v_\alpha`$ after scalar extension. Its kernel still has full projection of the eigenvectors on the remaining pivots. Applying (8) and the projection bound $t$ times gives $h(W)\ge t(S-k\ln2)$, which proves the first part of (1).

For $i\in I,\ j\notin I$ kill all pivot coordinates except $i$, then project to $(i,j)$. Denote the resulting relation by $`U_{ij}`$. The same argument charges $S-k\ln2$ per killed pivot, so

~~~math
                    h(U_{ij})\le h(W)-(t-1)(S-k\ln2).
~~~

On the $P$-primary part projection to all pivots is injective. Indeed a nonzero invariant kernel there would have an $\alpha$-eigenvector in the kernel, contradicting the choice of pivots. After killing the other pivots the $P$-primary projection to $i$ is therefore still injective. This prevents extra eigendirections after projecting to $(i,j)$. In particular when $`b_{ji}\ne0`$, the relation contains the graph of multiplication by $`b_{ji}`$ on $`V_P`$ and neither pure coordinate space contains $`V_P`$. The graph follows by taking Galois conjugates of $`(v_\alpha,b_{ji}v_\alpha)`$.

Use the [height bound for a pair relation (1)](heights-under-iteration-of-a-linear-relation.md#the-expansion-and-the-middle-space) with both recurrence polynomials dividing $G$. Their least common multiple contains $P$. Together with (8) it gives

~~~math
              H_K(b_{ji})\le h(U_{ij})-S+5k\ln2 ,
~~~

proving (2). In particular $`H_K(b_{ji})<\ln p`$, so a nonzero entry can have neither positive nor negative valuation at a place over $p$, by the finite part of the height applied to it and its inverse.

It remains to show that the equations actually survive reduction at the chosen $x$. Each normalized eigenvector on a pivot is integral at this place, so reduces into the reduction of $W$ by saturated linear equations. Subtract their multiples by the pivot entries of $\lambda$ from (7). The result vanishes on all pivots. Reduction commutes here with taking the kernel of projection onto the pivots. Indeed, take an integral lattice basis of $W$ starting with a basis of this kernel. Some nonzero maximal minor of $W$ factors, up to sign, as a nonzero maximal minor of the kernel times a maximal minor of the remaining images on the pivot coordinates, by choosing the two sets of coordinates separately. Its magnitude is at most $`e^{h(W)}<p`$. Thus the image rank cannot drop modulo $p$. This argument also covers a zero kernel.

The projection of the kernel onto channel $j$ is some $`V_C`$ of height at most $h(W)$, again by projection, now also using the bound on the height of the kernel. It cannot contain $`V_P`$ by injectivity on the $P$-primary part. By (3) it cannot be marked. Its reduction cannot contain $`v_x`$, since applying the recurrence would give $C(x)=0$. Hence the subtracted vector vanishes on $j$ as well. This holds on every nonpivot coordinate, proving the reduction assertion. In fact the reduced entries of the pivot equations all lie in $`\mathbb F_p`$. Each normalized pivot eigenvector of the form $`(c_j v_x)_j`$ is unique with its pivot entries by this same kernel argument. Taking $`p`$th powers of its entries gives another solution with the same pivot entries, so fixes it.

## The joint height of the subspace

Normalize a basis matrix $V$ of $E$ with $r$ rows and $t$ columns by $`V_I=1_t`$, the identity. Write $`v_J=\det V_J`$ for its maximal minors. We use the height

~~~math
 H_K(E)=\sum_{\sigma:K\hookrightarrow\mathbb C}\ln\max_J|\sigma v_J|
      +\sum_{\ell\ {\rm prime}}\ \sum_{\sigma:K\hookrightarrow\overline{\mathbb Q}_\ell}
                              \ln\max_J|\sigma v_J|_\ell,              \tag{9}
~~~

with $`|\ell|_\ell=1/\ell`$. This is independent of the basis by the product formula. The joint estimate will follow by using a path matrix in independent edge variables on the output of one linear relation, before iteration. This keeps all the maximal minors in a single determinant.

Use a finite list of independent variables $\mathbf y$ and $\mathcal L=\mathbb Q(\mathbf y)$. For a subspace over $\mathcal L$ extend $h$ by taking the log sum of absolute Plücker coordinates, integrated on the unit circles of the variables with product probability measure. Use polynomial coordinates over $\mathbb Z$ with their common factors removed, including integer content. This agrees with $h$ on rational spaces. It is nonnegative since the integral dominates the logarithmic Mahler measure of any one nonzero coordinate. These integrals are finite by iterated Jensen for polynomials. In particular a nonzero integral polynomial has nonnegative logarithmic Mahler measure by successively keeping leading coefficients.

The kernel and image bounds used above extend to this height as follows,

~~~math
  h(U\cap\ker D)+h(DU)\le
       \begin{cases}
         h(U)&\text{for a coordinate projection},
         \\ h(U)+\dim(U)\ln(1+C)&\text{for a polynomial matrix }D
       \end{cases}                                                    \tag{10}
~~~

in the second case assuming integer coefficients and column absolute sums bounded by $C$ on the torus. Indeed in a coordinate projection the minors taking exactly the image rank from the projected coordinates give the products of the kernel and image Plücker coordinates up to a common scalar and signs. This scalar is an integral polynomial, since the list of products is primitive in the unique factorization domain $\mathbb Z[\mathbf y]$. Its integrated log is nonnegative. For the second case pass to the graph $(1,D)U$ by Cauchy–Binet, bounding the absolute minor sum of each set of columns by the product of their absolute column sums. Removing a common polynomial factor cannot raise the integrated height. Then project the graph. Direct sums in disjoint coordinates have additive height.

Every invariant space in $`V_G^t`$ over $\mathcal L$ containing $`V_P^t`$ has height at least $t(S-k\ln2)$. Project one coordinate at a time as for (8). Each invariant scalar projection is $`V_B`$ with $P\mid B\mid G$, and $B$ is rational since irreducibles over $\mathbb Q$ stay irreducible over the purely transcendental extension.

## A linear number of edges suffices

For the output matrix $Y$ we need every maximal minor and want to pay $O(rk)$ in total. A [superconcentrator](https://doi.org/10.1137/0206022) supplies a directed acyclic graph with $r$ inputs, $r$ outputs and $O(r)$ edges. Any two subsets of the inputs and outputs of equal size can be joined by vertex-disjoint directed paths, without prescribing the pairing.

Here is an elementary construction for completeness. At size $r>1$ put $l=\lceil r/2\rceil$. First place direct edges meeting every pair of input and output subsets both of size at least $r/4$. Taking 32 independent uniform choices of outputs per input suffices with positive probability, by the union bound $`4^r e^{-2r}<1`$. Next connect the inputs to $l$ internal inputs so that every set of at most $r/4$ inputs can be matched into the internal ones. Ten uniform choices per input suffice. Indeed the probability of a Hall obstruction is at most

~~~math
       \sum_{1\le j\le r/4}\binom rj\binom lj(j/l)^{10j}
            \le \sum_{j\ge1}(2\mathrm e^2/2^8)^j<1 .
~~~

Use the reverse construction on the output side. Greedily take direct edges between the requested subsets until both remaining sizes are below $r/4$. Match the remaining sites into the interior and use a recursive graph of size $l$ there. Size one needs a single edge, so the edge count is $O(r)$.

Assign one variable from $\mathbf y$ to each edge. Use the first $t$ outputs. Let $`Y_{ij}`$ be the sum of products of edge variables on paths from input $j$ to output $i$. For each size-$`t`$ column set $J$, the determinant of $`Y_J`$ is a nonempty sum of distinct squarefree monomials with signs. In the determinant expansion, intersecting path families cancel by swapping the tails of two paths at the first intersection in a fixed topological ordering, choosing the pair by input labels. Vertex-disjoint families survive. Their edge sets determine the family and its input set. Thus different $J$ have disjoint supports. In particular

~~~math
                    \det(YV)=\sum_{|J|=t}\det(Y_J)v_J
~~~

is affine in each variable separately and has coefficients precisely the minors $`v_J`$ up to signs, with possible repeats and zeros.

Compute $Yw$ from the $r$ channels of $w\in W$ in topological order. Append one channel per noninput vertex as the sum of the incoming channels times their edge variables. Every channel stays in $`V_G`$, so **each nonzero maximal minor uses at most $k$ positions from any one channel**. Otherwise more than $k$ columns would be taken from a block of rank at most $k$. In the Cauchy–Binet argument for (10), if a predecessor has $a$ edges into the new channel, each of its columns costs a factor at most $1+a$ on the torus. Only nonzero input minors need be counted, so this predecessor costs at most $k\ln(1+a)\le ka$ in height. Summing over all vertices costs $O(rk)$. Projecting down to the pivot inputs and the selected outputs costs nothing. This is the reason the joint estimate in (1) has no extra $\ln r$ factor.

## Iterating the generic output

Over $\mathcal L$ form the relation

~~~math
         U=\{(\pi_I w,Yw): w\in W\otimes\mathcal L\}
                      \ \subseteq\ V_G^t\oplus V_G^t .
~~~

The matrix acts on channels, and $`\pi_I`$ is projection onto the pivots. Thus

~~~math
        h(U)\le h(W)+O(rk),\qquad \dim U\le rk.
~~~

Write $U^{(a)}$ for $a$ iterations, retaining only the two ends of a composable chain. On $`V_P^t`$ the relation contains the graph of the operator with matrix $YV$ on the $\alpha$-eigenspace and with conjugate matrices on all other eigenspaces. Denote this rational-function operator by $B$. Indeed $`V_P`$ in initial values is a cyclic module of polynomial $P$ and an element of $K$ acts by a polynomial in the shift. Both projections on the primary part of $U$ are injective. This follows as before from injectivity on the eigenspace since $\det(YV)$ is nonzero by the pivot minor. In particular

~~~math
     U^{(a)}\cap (V_P^t\oplus V_P^t)
                =\mathcal D_a:=\{(v,B^a v):v\in V_P^t\}.             \tag{11}
~~~

For if both endpoints lie in $`V_P^t`$, project the entire chain onto the $P$-primary component by a polynomial in $T$ and use forward uniqueness there. Conversely the indicated chains exist by composing the graphs.

Apply (10) to subtraction of the middle channels on $U^{(a)}\oplus U$, then project its kernel onto the ends. The subtraction matrix has column sums in absolute value at most one. Its image is invariant and contains $`V_P^t`$, so it has height at least $t(S-k\ln2)$. Also $\dim U^{(a)}\le2tk$. Hence

~~~math
         h(U^{(a+1)})\le h(U^{(a)})+h(U)-tS+O(rk).
~~~

One more subtraction and projection for the intersection in (11) gives

~~~math
    h(\mathcal D_a)
       \le a\big(h(W)-tS+O(rk)\big)+tS+2t h(V_P)+O(rk).       \tag{12}
~~~

The final terms are independent of $a$.

## Recovering all maximal minors at once

We prove $`h(\mathcal D_a)\ge aH_K(E)`$. Project onto the first $d$ initial values in each channel on both sides. In primitive polynomial Plücker coordinates of $`\mathcal D_a`$ write $`D_0(\mathbf y)`$ for the minor of all input initial values. It is nonzero. On the initial values let $`B_0`$ be the matrix of $B$. The minors in the projected coordinates are the corresponding minors of the stacked matrix with blocks $`1_{dt}`$ and $`B_0^a`$, multiplied by $`D_0`$. Consequently

~~~math
                    D_0(\mathbf y)\det(T1_{dt}-B_0^a)\in\mathbb Z[\mathbf y,T]
~~~

by expansion in principal minors. In particular its constant term in $T$ is, up to sign,

~~~math
                  D_0(\mathbf y)\left(\prod_\sigma\det(Y\sigma V)\right)^a. \tag{13}
~~~

The product is over all embeddings of $K$, using that multiplication by an element on initial values diagonalizes over the embeddings. It is a rational polynomial.

At a prime $\ell$, take the maximum absolute value of coefficients for the $\ell$-adic norm of a polynomial. This norm is multiplicative, by scaling and reducing modulo the maximal ideal. The norm of $\det(Y\sigma V)$ is exactly $`\max_J|\sigma v_J|_\ell`$ by the disjoint path monomials above. From (13),

~~~math
        -\ln\|D_0\|_\ell\ge
                a\sum_{\sigma:K\hookrightarrow\overline{\mathbb Q}_\ell}
                                      \ln\max_J|\sigma v_J|_\ell .
~~~

Summing on $\ell$, the left side is the log of the ordinary integer content of $`D_0`$. Thus the integral of $`\ln|D_0|`$ is at least $a$ times the finite part of (9).

On the complex torus the absolute sum of Plücker coordinates dominates the Euclidean norm on the projected coordinates. By Cauchy–Binet this latter norm is

~~~math
 |D_0|\sqrt{\det(1+(B_0^a)^*B_0^a)}
        \ \ge\ |D_0|\prod_{\sigma:K\hookrightarrow\mathbb C}
                        \max(1,|\det(Y\sigma V)|)^a .
~~~

Indeed the square root dominates the product of any number of the largest singular values, which bounds the corresponding product of absolute eigenvalues by exterior powers. Keep all eigenvalues in each embedding with determinant of modulus above one. Finally $\det(Y\sigma V)$ is affine in each variable separately. Its integrated log absolute value is at least the log modulus of any nonzero coefficient, by applying the one-variable Jensen formula successively and keeping either coefficient at each step. This yields the infinite part of (9) after integration. Together these prove the claimed lower bound.

Divide (12) by $a$ and let $a$ increase with the entire tuple fixed. Using (6) gives the joint inequality in (1).

## A bound from any spanning tree

Let $`\gamma_1,\ldots,\gamma_r\in K^\times`$ be units at our chosen place reducing to $`\lambda_1,\ldots,\lambda_r`$. Write $`H_K(\gamma)`$ for the projective height of the tuple as in (9) for a line. Suppose $`H_K(\gamma)\le c\ln p`$, decreasing the absolute constant $c$ in the tuple condition if necessary. Then for any spanning tree $\mathcal T$ on the $r$ labels,

~~~math
 \boxed{\displaystyle
   L(\lambda)\ge S+H_K(\gamma)
       -\sum_{ij\in\mathcal T}\big(H_K(\gamma_i/\gamma_j)-S\big)_+
       -O(rZ/\ell).}                                                  \tag{14}
~~~

Thus when the edges of height at most $S$ connect the entire list, the full projective height contributes to growth up to the stated error.

First $\gamma$ belongs to $E$. Indeed evaluate a pivot equation at $\gamma$ and divide by $`\gamma_1`$. If the result is nonzero its height is at most

~~~math
                      H_K(E)+H_K(\gamma)+d\ln(t+1)<\ln p .
~~~

Each equation coefficient up to sign is a maximal minor in the normalization with pivot minor one. The inequality follows by the triangle inequality at all embeddings, using $d\le k\ll Z/\ell$, (1) and $rs\le c$. A nonzero value vanishing at the chosen place would have height at least $\ln p$. This proves the membership assertion.

The equations $`\gamma_j X_i-\gamma_i X_j=0`$ on the tree cut out just the line through $\gamma$. Choose $t-1$ of them independent on $E$. Each successive hyperplane section increases the height by at most $`H_K(\gamma_i/\gamma_j)+d\ln2`$. Indeed contract a Plücker vector with the defining linear form. The result represents the intersection, as one sees in a basis starting with the kernel of the form. Every new coordinate has at most two terms. At each place the supremum norm therefore costs at most the maximum absolute value of the two coefficients, times two at the infinite places. It follows that

~~~math
             H_K(\gamma)\le H_K(E)+
              \sum_{ij\text{ chosen}} H_K(\gamma_i/\gamma_j)
                                     +(t-1)d\ln2 .
~~~

Combining with (1) proves (14).

For example take a unit $\beta$ at the chosen place with reduction $y$ and integers $`0=a_1\le\cdots\le a_r`$. Under $rs\le c$ and $`a_r H_K(\beta)\le c\ln p`$ the path in order gives

~~~math
  \boxed{\displaystyle
       \ln\left|\sum_{i=1}^r y^{a_i} A\right|
        \ge S+\sum_{i=1}^{r-1}
              \min\{S,(a_{i+1}-a_i)H_K(\beta)\}
                                  -O(rZ/\ell).}                       \tag{15}
~~~

Here the projective height is $`a_r H_K(\beta)`$ by taking the largest power or the constant at each place. In particular $\beta=\alpha$ gives separated blocks of ordinary powers at the original prime. The cost grows with the number of blocks and is uniform in their individual separations.

For a different example take pairwise coprime positive integers $`m_2,\ldots,m_r`$ prime to $p$, with $`d\sum_{i=2}^r\ln m_i\le c\ln p`$. Join $1$ to each $`1/m_i`$ by an edge. The finite places contribute separately to the projective height, giving

~~~math
           \ln\left| A+\sum_{i=2}^r m_i^{-1} A\right|
              \ge S+\sum_{i=2}^r\min(S,d\ln m_i)-O(rZ/\ell).
~~~

These are distinct-output estimates for arbitrary lists satisfying the stated height budgets. They leave the single-set lower bound $S\gg n$ open.
