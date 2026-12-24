# The number of rich hyperplanes on binary powers up to saturation

## The count and the exceptional geometry

Take $`A=\sum_{i=0}^{n-1}\{0,y^i\}`$ in a prime field, $`M=|A|`$ and $S=\ln M$. Count directions in $r$ dimensions,

~~~math
  \mathcal D_r=\{[c_1:\cdots:c_r]\in\mathbb P^{r-1}(\mathbb F_p):\prod_i c_i\ne0\},
   \qquad
   U(c)=\max_z \#\{v\in A^r:c\cdot v=z\}.
~~~

The inputs are independent **distinct readings** in each copy. Thus a vector of readings is counted just once, irrespective of its binary multiplicities.

Suppose that a nontorsion unit $\beta$ of degree $d$ and log Mahler measure $H\le1/100$ reduces to $y$ at $p$. Put $D=d\ln(4n)$. Assume

~~~math
 n\to\infty,\qquad 2\le r\le n,\qquad
 r D=o(nH),\qquad rS\le\ln p-S,\qquad S=nH+O(D) .
                                                               \tag{1}
~~~

For every fixed $\eta>0$ and all $2\le t\le M^{1-\eta}$,

~~~math
 \boxed{\displaystyle
 \ln\#\{c\in\mathcal D_r:U(c)\ge t\}
       =(r-2)\ln p+r\ln(M/t)+O(r^2D).}                               \tag{2}
~~~

The upper bound holds for all $t\ge2$ with error $O(rD)$. Among directions with $U(c)\ge t$, the number for which **all** differences of pairs in common fibers, over all fibers together, span at least two dimensions over $`\mathbb F_p`$ has log at most

~~~math
               (r-2)\ln p+r\ln(M/t)-(\ln p-rS)+O(rD).               \tag{3}
~~~

Use $\ln 0=-\infty$. In particular for $t=2$ the fraction of these exceptional directions among all directions with a collision is at most $\exp(-(\ln p-rS)+O(rD))$. The typical colliding direction has every nonsingleton fiber on a line parallel to the same one-dimensional space.

Here are two settings for (1).

* At a fixed unit with $H\le1/100$ and $`H<(\ln2)/(r+1)`$ take **every** sufficiently large $n$-bit prime admitting a root and any such root $y$. The norm bound on differences gives exact transfer. The [uniform count](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums) gives $S=nH+O(D)$ with an absolute constant since $d\le n$ eventually.
* Under failure of uniform growth, use **every** [retained stride](the-number-of-small-binary-sumsets-below-the-growth-scale.md#lists-covered-by-the-formula) $y=x^q$ at the original minimizing prime in each sufficiently large retained band. Here $S=nh$, $H\sim h$, and all dimensions $2\le r\le\lfloor(\ln p)/S\rfloor-1$ work simultaneously. In fact $D\ll ns^{13/12}$, $`H\gg\sqrt s\,e^{-T/4}`$ and $T=o(\ln(1/s))$ in the linked notation, so $D=o(nH^2)$. The error in (2) is $o(r S)$, even at the largest allowed dimension. The conclusion for $t=2$ uses the sharper lower estimate proved below.

For two dimensions the exponent of $M/t$ in (2) agrees with the [direction bound for rich lines](../2026-12-23/multiplicative-energy-and-rich-lines-at-every-prime.md#the-maximum-on-each-direction). We keep all coefficients free at a **single multiplier**. The [conjugate projection problem](../2026-12-19/the-product-of-input-length-and-the-number-of-free-scalars-at-conjugate-multipliers.md#the-finite-tests) changes multipliers from one copy to the next.

## Short independent differences

Let $K=\mathbb Q(\beta)$ and $O=\mathbb Z[\beta]$. Identify $A$ with the lifted binary sums. Indeed at any embedding $\sigma$, write $`R_\sigma=\max(1,|\sigma\beta|)`$ and bound a difference by $`nR_\sigma^n`$. Its absolute norm is at most $`n^d e^{nH}<p`$, so if it vanishes at $y$ then it vanishes at $\beta$. Use all embeddings counting a complex pair twice, and put

~~~math
      \|v\|=\max_{i,\sigma}
                 \frac{|\sigma v_i|}{nR_\sigma^n},
                \qquad Y=n^d e^{nH}.
~~~

The absolute norm of a nonzero algebraic integer is at least one. Thus distinct entries are separated in the one-coordinate norm by $Y^{-1/d}$. In a ball of radius $\lambda$ with $\lambda^d Y\ge1$, packing disjoint balls of half this separation in the real embedding space of dimension $d$ gives at most $3^d\lambda^d Y$ entries. In particular $M\le3^dY$.

For each $c$ take the lattice

~~~math
  \Gamma_c=\{v\in O^r:\textstyle\sum_i c_i v_i(y)=0\}.
~~~

Here $`v_i(y)`$ denotes reduction by the homomorphism $\beta\mapsto y$. For $j=1,\ldots,r$ let $`\lambda_j`$ be the first radius containing $j$ vectors of $`\Gamma_c`$ independent over $K$. Let $k$ count the $`\lambda_j\le1`$. In general the number of points of $`\Gamma_c`$ in the unit ball is at most

~~~math
                   \prod_{j=1}^k (4/\lambda_j)^d.                     \tag{4}
~~~

Indeed partition these points by reduction modulo $`2^a\Gamma_c`$ for $a=0,1,\ldots$. From a fixed class at level $a$, the differences divided by $2^a$ lie in the lattice at radius $2^{1-a}$ and in the $K$-span at radius one. Their rational span thus has dimension at most $d$ times the number of $`\lambda_j\le\min(1,2^{1-a})`$. A subgroup of this rank has at most two to the rank possible residues modulo twice the lattice. Multiply the successive bounds until every class is a singleton. Each $`\lambda_j\le1`$ contributes at most $`2+\log_2(1/\lambda_j)`$ levels.

Subtracting a base point in a largest fiber gives $U(c)$ such lattice points. When $U(c)\ge t\ge2$ we have $k\ge1$ and $`\prod_{j\le k}\lambda_j^d\le 4^{dk}/t`$. Choose independent vectors attaining the successive radii. A nonzero minor of size $k$ has absolute norm at most

~~~math
                      (k!)^d Y^k\prod_{j\le k}\lambda_j^d
                             \le \exp(k S+O(kD))\lt p .
~~~

The final strict inequality uses (1), including the gap of $S$ at the top dimension. Thus the vectors stay independent on reduction and $k\le r-1$. Moreover if the differences in common fibers span at least two dimensions on reduction then $k\ge2$, since vanishing of every two-row minor is preserved.

Round each $`\lambda_j`$ up to a power of two. Since $`\lambda_j\ge Y^{-1/d}`$ there are $O(n)$ possible rounded values for each. By the packing bound, the log number of possible ordered vector lists at rank $k$ is at most

~~~math
              rk S-r\ln t+O(rkD).
~~~

Each such list admits at most $2p^{r-1-k}$ projective coefficients. Summing the resulting bounds costs a bounded factor relative to the first one because $p/M^r\ge M$ and $rD=o(S)$. Starting with $k=1$ gives the upper estimate in (2), and starting with $k=2$ proves (3).

## Many directions forced by the binary words

Let $`A_l`$ be the lifted length-$`l`$ prefix for $0\le l\le n$. Its size obeys

~~~math
                  \ln |A_l|=lH+O(D).
~~~

The upper bound is packing as above. The lower follows by subtracting the upper bound on the complementary length from $S$.

When $lH/D\to\infty$, the nonzero-entry vectors of $`A_l^r`$ give at least

~~~math
                         \exp(rlH-O(rD))                              \tag{5}
~~~

different projective points on reduction. First count $K$-lines. In each such line meeting the vectors, take the shortest nonzero vector of $O^r$ in the norm above with $l$ replacing $n$ in the exponent of $`R_\sigma`$, keeping the factor $n$. Call the length $\lambda\le1$. The embedded line lies in a real space of dimension $d$, and its lattice has separation $\lambda$. Thus a line with $m$ points in our list satisfies $m\le(3/\lambda)^d$. Its shortest vector consequently has $\lambda^d\le3^d/m$. Packing in the ambient product shows that the number of lines with at least $m$ points is at most $\exp(rlH+O(rD))m^{-r}$. The number of input vectors is at least $\exp(rlH-O(rD))$. Summing over dyadic multiplicities, those on lines with more than $\exp(CD)$ points account for less than half when $C$ is sufficiently large, since $r\ge2$. This proves (5) over $K$. Different lines stay different modulo $p$ by the same two-row minor bound as before, and no nonzero entry vanishes.

For each such projective point represented by $u$, at least $(1-o(1))p^{r-2}$ members of $`\mathcal D_r`$ annihilate $u$. Indeed its orthogonal hyperplane is contained in no coordinate hyperplane, so the coordinate exclusions cost a fraction $O(r/p)$. Any two distinct such hyperplanes have at most $2p^{r-3}$ common points, with none for $r=2$. Since $`|A_l|^r\le M^r=o(p)`$, the union therefore has size at least

~~~math
                  p^{r-2}\exp(rlH-O(rD)).                             \tag{6}
~~~

For $l=n$ every coefficient in this union already has $U(c)\ge2$, by using zero and $u$. This gives the claimed sharper lower estimate at two.

For general $t$ take

~~~math
              l=\left\lfloor\frac{nH-\ln t-C_1 rD}{H}\right\rfloor
~~~

with $`C_1`$ a sufficiently large absolute constant. The upper bound on $t$ ensures that $lH/D\to\infty$. Fix $u$ as above and $c$ annihilating it. Form the vectors

~~~math
                     v+u b,\qquad v\in A^r,\quad b\in A_{n-l}.
~~~

Each entry is a length-$`n`$ integral reading with coefficients bounded by $n+1$. Its embedding sizes are at most $`2n^2R_\sigma^n`$, so packing gives at most $\exp(S+O(D))$ possibilities per coordinate. Hence some resulting vector has at least

~~~math
               |A_{n-l}|\exp(-O(rD))
                    \ge \exp((n-l)H-O(rD))\ge t
~~~

input pairs. Since $u\ne0$, fixing the result and $v$ determines $b$. Therefore these pairs give distinct $v$ even on reduction, all with the same $c\cdot v$. Substituting $l$ in (6) proves the lower bound in (2).

## The distribution of the number of independent differences

Let $c$ now be uniform on $`\mathcal D_r`$ and write

~~~math
         J(c)=\dim_{\mathbb F_p}\mathop{\mathrm{span}}
                       \{v\in(A-A)^r:c\cdot v=0\}.
~~~

For every fixed $`0<\delta<1`$ uniformly in integers $1\le k\le (1-\delta)r$,

~~~math
  \boxed{\displaystyle
          \ln\Pr\{J(c)=k\}= k\ln(M^r/p)+O_\delta(rkD).}                \tag{7}
~~~

The same formula holds for $J(c)\ge k$. The errors are $o(kS)$ by (1).

The upper bound simply counts independent ordered lists of $k$ differences and uses $`|A-A|\le\exp(S+O(D))`$. For a lower bound we need many distinct spaces. Lift the vectors of $A^r$ to $O^r$. At least half of the $M^{rk}$ ordered lists of $k$ such vectors are independent over $K$ and span no coordinate vector. Indeed, starting with any one of the $r$ coordinate vectors, the next row lies in the previous proper span with probability at most $1/M$ by solving for one coordinate. Use a union bound over these starts and steps. Every rank used here survives reduction because the nonzero minors through size $r$ have absolute norms bounded by $`(r!)^d Y^r<p`$.

For a resulting $k$-space $W$ over $K$, use the successive minima proof of (4) on $W\cap O^r$ and write $`m(W)=|W\cap A^r|`$. The estimate gives $`\prod_{i\le k}\lambda_i^d\le4^{dk}/m(W)`$. The same count of short ordered vector lists as in the proof of (2) therefore gives

~~~math
          \#\{W:m(W)\ge t\}\le \exp(rkS+O(rkD))t^{-r} .
~~~

Each such space supplies at most $m(W)^k$ lists. Summing over dyadic multiplicities and using $r-k\ge\delta r$, the lists on spaces with $`m(W)\ge \exp(C_\delta k D)`$ account for less than a quarter of all lists when $`C_\delta`$ is sufficiently large. This leaves at least $`\exp(rkS-O_\delta(k^2D))`$ spaces. Distinct ones give distinct reduced spans, by testing the rank of a basis together with one further row.

For each reduced space $W'$ so obtained, choose a uniformly random nonzero functional killing it. Since $W'$ contains no coordinate vector, the chance of a zero coefficient is at most $r/p$. The chance of killing any vector of $(A-A)^r$ outside $W'$ is at most $`|A-A|^r/p=o(1)`$, using (1). The chosen rows already belong to $(A-A)^r$ because $0\in A$. Thus a fraction $1-o(1)$ of these functionals have all coefficients nonzero and their killed differences span precisely $W'$. These events are disjoint for different spaces and each gives at least $(1-o(1))p^{r-1-k}$ projective directions. Dividing by $(p-1)^{r-1}$ proves (7).

## A test with two independent differences

For a purely finite version take the [same dyadic test and small-rate alternative](the-number-of-small-binary-sumsets-below-the-growth-scale.md#a-sufficient-inequality-entirely-in-the-prime-cycle). In the small-rate case choose one minimizing input and one retained stride, and let

~~~math
                 r=\lfloor(\ln p)/S\rfloor-1\ge3.
~~~

Choose a direction uniformly among the members of $`\mathcal D_r`$ with a collision on $A^r$. Observe whether there exist two linearly independent vectors $v,w\in(A-A)^r$ both annihilated by that direction. A sufficient positive estimate for uniform growth is that for some fixed $\epsilon>0$ the conditional probability is at least

~~~math
                          e^{\epsilon S} M^r/p .
~~~

Indeed under failure, (7) gives $e^{o(S)}M^r/p$ at every retained choice. Thus the estimate on a set of dyadic indices with divergent reciprocal sum, allowing the same alternative when the minimum is bounded below, would give a contradiction. The count uses only the finite binary sums and linear dependence over the prime field. Establishing the excess of independent pairs of differences is open.
