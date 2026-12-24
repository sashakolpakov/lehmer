# Finite entropy rounding from the Gram determinants of a word

## The finite estimate

Let $`Q`$ be any monic integral polynomial of degree $`D\ge1`$ and constant term $`\pm1`$. Repeated roots are allowed. Work in $`O_Q=\mathbb Z[X]/(Q)`$ and identify real remainders by the power basis. Write $`T_Q(i)`$ for the lattice of integral multiples of $`Q`$ fitting in $`i`$ coefficient positions and $`F_Q(i)`$ for its log covolume in its span. Write

~~~math
 r_t(z;Q)=\#\left\{b\in\{0,1\}^t:
                   \sum_{i\lt t} b_i X^i=z\text{ in }O_Q\right\}.
~~~

Here and below all constants are absolute. Suppose $`0<h<h_0`$ for a sufficiently small absolute $`h_0`$, $`L=\ln(1/h)`$, $`j>D`$, and

~~~math
 \begin{aligned}
    \ln\det U&\ge-2h k
       &&\text{for every rank-}k\text{ sublattice }U\subseteq T_Q(j)^\vee,
    \\ F_Q(j+1)-F_Q(j)&\le 2h .
 \end{aligned}                                                         \tag{1}
~~~

The dual is taken in the span. The second condition is equivalently a squared neighbor leverage at most $`e^{4h}-1`$.

**Theorem.** If $`t\ge Cj`$ and $`z\in O_Q`$ has a real presentation

~~~math
             2z=\sum_{i\lt t}(1+v_i)X^i,\qquad \|v\|_\infty\le1/100,
~~~

then, writing $`B=\|v\|_2`$ and $`W=t h^2 L^3+jL`$,

~~~math
 \boxed{\displaystyle
   \ln r_t(z;Q)\ge t\ln2-F_Q(t)-\tfrac12 B^2
        -C\left(W+\sqrt W\,B+\sum_{i\lt t}v_i^4\right).}                   \tag{2}
~~~

In particular if $`t\ge C j/h^2`$ and $`F_Q(t)\le th+C_0t h^2 L^3`$, we have

~~~math
 \ln r_t(z;Q)\ge t(\ln2-h)-\tfrac12 B^2-
   C_1\left(t h^2 L^3+\sqrt t\,h L^{3/2}B+\sum_{i\lt t}v_i^4\right),         \tag{3}
~~~

where $`C_1`$ depends only on $`C_0`$. These simultaneous bounds require no separation of the roots of $`Q`$, no lower bound on their distances from the circle, and no limit at a fixed source. The hypothesis on $`F_Q(t)`$ in (3) is separate from (1).

We use the [stationary walk construction](high-entropy-rounding-by-a-stationary-walk.md#two-densities-with-small-translation-costs). Finite orthogonalization gives a rectangular matrix of relations whose columns have slightly different lengths. The determinant pays for the exact sum of their logarithms. The proof below supplies the translation estimates, the entropy comparison and an exact terminal correction in this setting.

## Orthogonalizing the extra sites

Choose $`m=\lceil C_* j\rceil`$ with $`C_*`$ a sufficiently large absolute constant and $`t\ge2m`$. Reserve the first $`m`$ sites. Put $`n=t-m`$. Order the other sites from exponent $`t-1`$ down to $`m`$, followed by the reserved sites. Work in these permuted coefficient coordinates. Let $`J:\mathbb R^n\to\mathbb R^t`$ insert zeros on the reserved sites.

For each of the first $`n`$ positions in this order, use the least Euclidean norm vector on the later positions representing the same real remainder as that position. Write it as column $`R_i`$ of a $`t`$ by $`n`$ matrix $`R`$, padding by zeros. Set

~~~math
       \lambda_i=\|R_i\|^2,\qquad
       B_0=J-R,\qquad M=J^\top R .
~~~

Each $`\lambda_i`$ is positive since the remainder of a power of the unit $`X`$ is nonzero. The matrix $`M`$ is strictly lower triangular. Every column of $`B_0`$ is a real relation and is perpendicular to all relations on its later sites by minimality. Therefore

~~~math
  B_0^\top B_0=\mathrm{diag}(1+\lambda_i),\qquad
  \tfrac12\ln(1+\lambda_i)
     =F_Q(t-i+1)-F_Q(t-i)\le 2h                                       \tag{4}
~~~

using indices $`1,\ldots,n`$. Indeed integral relations project onto $`\mathbb Z`$ on the new site by monicity, and their primitive orthogonal increment has exactly the column length just computed. Squared minimum norm on the earlier exponents is also the usual Gram inverse quadratic form. The upper bound persists by shifting each trial one position to the right as the available prefix length increases.

Write $`C_d=\mathrm{diag}(\sqrt{1+\lambda_i})`$ and $`T=J^\top B_0 C_d^{-1}`$. Then $`T`$ is a lower triangular contraction with diagonal $`a_i=(1+\lambda_i)^{-1/2}`$, and $`M=I-T C_d`$. Each row of $`M`$ has squared norm at most $`e^{4h}(1-a_i^2)\ll h`$ because the off-diagonal part of the corresponding row of $`T`$ has squared norm at most $`1-a_i^2`$. Also $`\|M\|\le1+e^{2h}\le3`$ in operator norm. For the reserved part $`R_{\rm res}`$ of $`R`$, put $`b_i=\|(R_{\rm res})_i\|^2`$ for its squared column norms. We have

~~~math
        0\le b_i\ll h,\qquad \sum_i b_i\le e^{4h}D.                    \tag{5}
~~~

Indeed all these columns are orthogonal to the relations supported entirely on the reserved sites, leaving only $`D`$ dimensions, and $`R_{\rm res}`$ is the reserved part of $`-B_0`$.

## A matrix Poisson integral

The cost of translation in each direction must be substantially smaller than its squared norm, except for the reserved-row term in (5). Since $`0<a_i<1`$ the spectrum of $`T`$ lies in the open disk. With normalized arc length on the unit circle set

~~~math
      P(z)=(I-zT)^{-1}+(I-\bar z T^*)^{-1}-I .
~~~

This is positive semidefinite, as multiplying on the left by $`I-\bar z T^*`$ and on the right by $`I-zT`$ gives $`I-T^*T`$. Its integral is $`I`$ and $`\int \bar z P(z)=T`$ by the power series. The diagonal entries are $`(1-a_i^2)/|1-za_i|^2`$ by triangularity. With $`\ell=h L`$ put

~~~math
       D_0=\int |1-z|P(z),\qquad
       D_*=\mathrm{diag}(D_0+\ell I_n,\ell I_m).
~~~

These matrices are real symmetric, by reflection. Each diagonal of $`D_0`$ is at most $`C\ell`$. Indeed the scalar integral is $`O((1-a_i)\ln(\mathrm e/(1-a_i)))`$ by comparison with the integral of $`(1-a_i)x/((1-a_i)^2+x^2)`$ on $`[0,\pi]`$. Cauchy–Schwarz applied to $`I-T=\int(1-\bar z)P(z)`$ gives

~~~math
       |x^\top(I-T)e_i|^2\le (x^\top D_0 x)(D_0)_{ii}.
~~~

Since $`M=(I-T)C_d+(I-C_d)`$ and $`\|I-C_d\|\ll h`$, this proves

~~~math
     \max_j (D_*)_{jj}\ll\ell,\qquad
     R_i^\top D_*^{-1}R_i\ll \ell+b_i/\ell.                            \tag{6}
~~~

## The walk and its entropy

Take a fixed absolute multiple of $`\ell`$ in place of the diagonal bound $`\ell`$ in the [two density construction](high-entropy-rounding-by-a-stationary-walk.md#two-densities-with-small-translation-costs), use $`D_*`$ for the matrix there and use its cutoff $`T_0=\sqrt{20L}`$. The densities $`f,p`$ there have the same support bounds $`\|z'\|_\infty\le\delta/2`$ and $`\|Ry\|_\infty\le\delta`$, respectively, with $`\delta=1/1000`$. By (6), the derivative bound (4) there gives

~~~math
  Q_f(R_i)+Q_p(e_i)\ll h^2+ L\ell(\ell+b_i/\ell)+h^{10}
                    \ll h^2 L^3+L b_i=:\epsilon_i^2 .
~~~

In fact both Gaussian precision terms cost $`O(h^2+L\ell R_i^\top D_*^{-1}R_i)`$ and the sums of squared cutoff arguments on the tested directions are bounded since $`\|R_i\|^2\ll h`$. In particular

~~~math
           \max_i\epsilon_i=o_{h\to0}(1),\qquad
           \sum_i\epsilon_i^2\ll W .
~~~

Apply the [stationary walk and label construction](high-entropy-rounding-by-a-stationary-walk.md#a-stationary-walk-with-a-pointwise-drift-bound) with the first $`n`$ offsets, written $`v'`$ in our ordering. The conditions on $`M`$ for coupling are strict lower triangularity and the support controls just obtained. For clarity the changes to the [sign coupling](high-entropy-rounding-by-a-stationary-walk.md#coupling-a-sign-to-each-step) are as follows.

* The reversible walk has absolute drift at most $`1/8`$ at every state. At step $`i`$ its mean squared drift and squared deficit of moving probability are $`O(\epsilon_i^2)`$ under stationarity.
* The reserved correction interval at step $`i`$ has length at least $`3-O(\epsilon_i)`$ in $`[-3,3]`$ by translation at that coordinate. On good histories use a correction of size $`O(\epsilon_i)`$. On the other histories choose the sign and correction deterministically as there. These histories have probability $`O(\epsilon_i^2)`$ by conditional Jensen.

Consequently on the first $`n`$ sites we obtain random signs $`S`$ and vectors $`u,e,w`$ such that

~~~math
 \begin{gathered}
   S-v'=(I-M)u,\qquad \|Ru\|_\infty\le2\delta,\qquad
   u=e+w,
   \\ e_i=S_i-d_i,\qquad d_i=\mathbb E[S_i\mid S_1,\ldots,S_{i-1}],
   \qquad \mathbb E\|w\|^2\ll W .
 \end{gathered}
~~~

Here each $`w_i`$ is predictable, including at the histories using the second choice. No infinite extension of the finite matrix is required.

The vector $`d`$ is the first part of $`-R e+B_0 w+Jv'`$. The mixed terms between $`Re`$ and both other summands vanish in expectation. For $`Jv'`$ this follows by centering. For $`B_0 w`$ use

~~~math
 \mathbb E\langle R e,B_0 w\rangle
    =\mathbb E\langle e,(I-M)w\rangle
          -\mathbb E\langle e,B_0^\top B_0 w\rangle=0
~~~

by predictability and (4). Thus

~~~math
 \begin{aligned}
 \mathbb E\|d\|^2
   &\le \sum_i\lambda_i+B^2+O(W+\sqrt W\,B),
 \\ \tfrac12\sum_i\lambda_i
   &\le F_Q(t)-F_Q(m)+O(t h^2).
 \end{aligned}
~~~

The first line uses orthogonality of martingale differences with variances at most one. The second follows by Taylor expansion in (4). The [fourth moment comparison](high-entropy-rounding-by-a-stationary-walk.md#entropy-of-the-signs) gives

~~~math
        \sum_i\mathbb E d_i^4\ll n h^2+\sum_i v_i^4+W
~~~

since the rows of $`M`$ have squared norm $`O(h)`$ and $`\mathbb E\|(I-M)w\|^2\ll W`$. Applying the entropy chain rule gives at least

~~~math
      n\ln2-F_Q(t)+F_Q(m)-\tfrac12 B^2
                 -O\left(W+\sqrt W\,B+\sum_i v_i^4\right)
~~~

in log support of the signs.

## Exact completion on the reserved sites

The real relation $`B_0 u`$ changes the exterior sign coefficients to those signs and changes the reserved ones by $`-R_{\rm res}u`$. Their new absolute values are at most $`0.01+2\delta`$, so the reserved real bit coefficients are within $`0.006`$ of the constant $`1/2`$. After subtracting the actual exterior bits the reserved reading is still in $`O_Q`$. On $`m`$ consecutive positions the [oblique cube bound (3)](../2026-12-23/an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#a-covering-estimate) applies by (1), (4), $`2h\le10^{-5}`$ and the sufficiently large absolute choice of $`C_*`$. Thus an integral preimage, which exists by the power basis, may be changed by an integral relation to lie within $`1.47+0.006<1.5`$ of the half vector. This gives bits for every sign list counted above. Dropping $`F_Q(m)\ge0`$ and absorbing $`m\ln2=O(j)`$ proves (2).

## Choosing a multiple at a finite width

Let $`P`$ be any monic integral polynomial of degree $`d`$ with unit constant term and put $`h=\ln M(P)>0`$. For a polynomial $`G`$ of degree $`d_G`$ write $`H_G=\ln M(G)`$ and let $`F_G(i)`$ always use **coefficient width** $`i`$. For the number of shifts use the excess

~~~math
      E_G(v)=F_G(v+d_G)-v H_G,\qquad Y=d+E_P(t).
~~~

The excess is nonnegative and nondecreasing by Jensen and Parseval on each orthogonalized monic shift. It is subadditive by projecting the second list of shifts off the first. If $`t\ge d`$, and $`k`$ is the greatest multiplicity of a root of $`P`$, then

~~~math
                   Y\ll k d\ln(2t)                                    \tag{7}
~~~

for $`h\le1`$. Indeed use the remainder rows in length $`N=t+d`$ given by the derivative of order $`l`$ at a root $`\alpha`$, divided by $`l!`$, for $`0\le l`$ less than its multiplicity. On the first $`d`$ columns the confluent Vandermonde determinant is a product of differences of distinct roots raised to products of their multiplicities, up to sign. Its square is a nonzero rational algebraic integer by Galois invariance, hence has absolute value at least one. The full row volume divided by that determinant in absolute value equals $`\exp F_P(N)`$ by the [complementary minor identity](../2026-12-21/a-shorter-width-for-comparison-with-the-full-zonotope.md#determinants-and-a-multiple-near-the-required-length) in the power basis. A row has norm at most $`N^{l+1/2}\max(1,|\alpha|)^N`$. Hadamard gives (7). The bound $`Y\ll d\ln(2t)`$ in particular holds for every squarefree $`P`$, without irreducibility.

Fix any $`2h\le\lambda\le1/10`$ and integer $`u`$ with $`C Y/\lambda\le u`$ and $`2u\le t`$. Then at some $`j\in[u,2u)`$ there is a monic multiple $`Q=P A`$ with unit constant term, degree $`D<j`$, satisfying (1) with $`2h`$ there replaced by $`\lambda`$. It satisfies

~~~math
 \boxed{\begin{aligned}
  E_Q(j-D)+(j-D)H_A+(\lambda-h)(D-d)&\le E_P(j-d)\le Y,
  \\ D&\le d+2Y/\lambda,\qquad
  F_Q(i)\le ih+O((1+i/u)Y)\quad(D\le i\le t).
 \end{aligned}}                                                        \tag{8}
~~~

For equal penalties the multiples selected at later widths divide those selected earlier, with arbitrary choices of qualifying widths in this construction.

To see this, at width $`i`$ minimize $`\ln\det M+\lambda(i-\mathrm{rank}\,M)`$ over sublattices of $`T_P(i)`$, taking greatest rank at ties. At $`u`$, testing the full lattice bounds the codimension by $`d+(uh+Y)/\lambda<u`$ for sufficiently large $`C`$. The [nesting and consecutive-width argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) applies since padding and shifting preserve divisibility and $`P(0)=\pm1`$. Once the minimizing lattice is nonzero its codimension cannot increase. Thus at some $`j,j+1`$ in the stated range the two minimizers have equal codimension. They are the lattices of fitting shifts of the same primitive multiple $`Q`$ with nonzero ends, since the integer kernel is saturated. Comparing at $`j`$ with the whole lattice gives the first line of (8), initially allowing a leading coefficient greater than one in the Mahler measure. It gives $`D\le d+2Y/\lambda\le j/2`$, hence $`H_Q\le h+2Y/u<\ln2`$. This makes both end coefficients units. The second line follows by subadditivity and monotonicity of $`E_Q`$. Every orthogonal quotient of the minimizing lattice at $`j`$ has determinant at most $`e^\lambda`$ per rank by comparison with its kernel, giving the dual bound. Padding the minimizer from $`j`$ and comparing at $`j+1`$ gives the increment bound. Finally, padding embeds each earlier minimizer in a later one at the same penalty, giving the asserted divisibility.

For example, if $`Y\le c t h^4`$ with sufficiently small absolute $`c`$, choose $`\lambda=2h`$ and $`u=\lceil C Y/h^2\rceil`$. The selected $`Q`$ then satisfies all hypotheses of (3) by (8). Thus every central real presentation **integral modulo this $`Q`$** has the asserted multiplicity. Reducing the reading from $`Q`$ to $`P`$ or to any scalar root of $`P`$ in a prime field only adds possible representations. This conclusion does not assert that every prescribed point integral modulo $`P`$ admits such a presentation modulo $`Q`$. The choice $`t\ge C k d\ln(2d)/h^5`$ suffices for this example by (7), since $`k\le d`$, $`\ln(1/h)\ll1/h`$ and $`t/\ln(2t)`$ increases at these lengths.
