# The entropy of a return across a gap

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ with minimal polynomial $P$. Write

~~~math
 H=\ln M(P),\qquad
 R=\frac{d\ln d-\ln|\mathop{\mathrm{disc}}P|}{2d}+H .
~~~

Here $R\ge0$ by Hadamard's inequality on the Vandermonde matrix. For a set $I$ of positions and $0\lt z\le1/2$ put

~~~math
 Z_I(z)=\sum_{\substack{v\in\{-1,0,1\}^I\\\sum_{i\in I}v_i\alpha^i=0}}
                          z^{|\mathop{\mathrm{supp}}v|}.
~~~

Keep both signs and the zero word. Write $Z_j$ for the partition on the first $j$ positions. Given disjoint intervals $J_1,\ldots,J_b$ of integer positions in increasing order with union $I$, the log ratio

~~~math
                C_I(z)=\ln Z_I(z)-\sum_{\ell=1}^b\ln Z_{J_\ell}(z)
~~~

is the negative log probability that every block separately returns, under the probability on returning words proportional to $`z^{|\mathop{\mathrm{supp}}v|}`$. We bound this cost by encoding the partial sums at the gaps. The bound treats all returning words together, including words with many decompositions into primitive returns.

## A bound independent of the number of blocks to the right

Use $c=1/(4\pi\mathrm e)$ and define an increasing function

~~~math
 \Psi(u)=
 \begin{cases}
 \dfrac{u}{2c}\ln(\mathrm e c/u)-\ln(1-u/(\mathrm e c)),
                                      &0\lt u\le c,
 \\ \dfrac12+\dfrac12\ln(u/c)-\ln(1-e^{-1}), &u\ge c .
 \end{cases}
~~~

In particular $\Psi(u)\ll u\ln(\mathrm e/u)$ near zero and $\Psi(u)=\frac12\ln u+O(1)$ for $u\ge1$.

**Theorem.** Assume all block lengths are between $d$ and $W$ and each gap contains $0\le g_\ell\le W$ omitted sites. Then

~~~math
 \boxed{\displaystyle
      0\le C_I(z)\le d\sum_{\ell=1}^{b-1}
         \Psi\left(\frac{16 zW}{d}
                              \exp(2R-2g_\ell H/d)\right).}             \tag{1}
~~~

The [earlier discriminant estimate (6)](splitting-the-active-bits-in-an-overlap-of-two-binary-returns.md#a-carry-bound-retaining-the-discriminant) counts possible carries of two adjacent fair words. Here each term retains the gap and the digit parameter, even when the remaining suffix is much longer than $W$. The proof gives a matrix version that can be smaller.

In the basis $1,\alpha,\ldots,\alpha^{d-1}$ write $B$ for multiplication by $\alpha$, $e$ for the vector of one and

~~~math
        A_j=(e,Be,\ldots,B^{j-1}e),\qquad G_j=A_j A_j^{\mathsf T}.
~~~

At the gap after a block of length $j$ followed by $g$ omitted sites, let $r$ be the length from the start of the next block through the last retained site, **including** all intervening gaps. Put $D=B^{j+g}$ and

~~~math
 \begin{aligned}
 K^{-1}&=D^{\mathsf T} G_j^{-1}D+G_r^{-1},
 \\ \widetilde K^{-1}&=D^{\mathsf T}G_{j+d-1}^{-1}D+G_{r+d-1}^{-1}.
 \end{aligned}                                                         \tag{2}
~~~

The exponent in $D$ stays fixed. Define $\widetilde K_\ell$ this way at each gap. Then

~~~math
 \boxed{\displaystyle
 C_I(z)\le d\sum_{\ell=1}^{b-1}
                 \Psi\left(2z(\det\widetilde K_\ell)^{1/d}\right).}       \tag{3}
~~~

For $J=j+d-1$ and $S=r+d-1$, the determinant in (3) is exactly
$\det G_J\det G_S/\det(G_J+D G_S D^{\mathsf T})$ by factoring the inverse in (2). All three Gram matrices here have integral entries.

## Covariance after imposing the return

For the signed tape $v$ under the return law,

~~~math
                         \mathbb E vv^{\mathsf T}\preceq 2z\,\mathrm{Id}.
                                                                         \tag{4}
~~~

This holds for any finite list of steps in an abelian group. Write $f(\theta)=1+h\cos\theta$ with $h=2z$. For $h\lt1$, integrate $\prod_i f(\theta_i+t u_i)$ over Haar probability on the dual of the generated group, using the angles at the steps. For a fixed real vector $u$ the integral divided by its value at zero is the characteristic function of $u\cdot v$. On taking minus its second derivative at zero, the square of the first logarithmic derivative comes with a minus sign and may be dropped. For each diagonal term use

~~~math
         -f(\theta)(\ln f)''(\theta)
                 =\frac{h(\cos\theta+h)}{1+h\cos\theta}\le h .
~~~

The remaining integral with this site deleted is the zero partition on the smaller list, bounded by the initial partition by extension by zero. This proves (4) by testing all $u$. At $h=1$ use continuity of the finite return law. The mean is zero by sign symmetry.

## Conditional carries

Write $s_\ell$ for the first position of block $\ell$ and let $Y_\ell$ be the vector of the carry into it,

~~~math
             \alpha^{-s_\ell}\sum_{i\in I,\ i\lt s_\ell}v_i\alpha^i .
~~~

Since $\alpha$ is a unit, $Y_\ell\in\mathbb Z^d$. We have $Y_1=0$. The vector of carries $Y_2,\ldots,Y_b$ specifies every block sum by taking successive differences and using the final return. A fixed vector of carries thus has probability at most $\prod_\ell Z_{J_\ell}/Z_I$. Indeed on each block the partition at any target is at most the partition at zero by nonnegativity of its Fourier factors. The all-zero vector realizes equality. Shannon entropy dominates the negative log peak, so the chain rule gives

~~~math
 C_I(z)\le \mathsf H(Y_2,\ldots,Y_b)
            \le \sum_{\ell=1}^{b-1}\mathsf H(Y_{\ell+1}\mid Y_\ell).     \tag{5}
~~~

Fix one gap with the notation of (2). Let $v_L$ be the digits of block $\ell$ and $v_R$ the remaining suffix digits with zeros in the omitted places. In the power basis

~~~math
               D Y_{\ell+1}=Y_\ell+A_jv_L,\qquad
               Y_{\ell+1}=-A_r v_R .
~~~

Subtract conditional expectations given $Y_\ell$. Denote the centered next carry by $y$ and the centered digits by $v'_L,v'_R$. Then

~~~math
           v'=\begin{pmatrix}v'_L\\v'_R\end{pmatrix}
               =F y+\text{a vector in }\ker A_j\oplus\ker A_r,
       \qquad
       F=\begin{pmatrix}
                A_j^{\mathsf T}G_j^{-1}D
                \\ -A_r^{\mathsf T}G_r^{-1}
          \end{pmatrix},\qquad
                   F^{\mathsf T}F=K^{-1}.
~~~

The two terms in the decomposition of the stacked digit vector are orthogonal and $y=KF^{\mathsf T}v'$. The second moment of $v'$ **averaged over** $Y_\ell$ is bounded by $`2z\,\mathrm{Id}`$ by (4) and total covariance. We obtain

~~~math
          \mathbb E yy^{\mathsf T}\preceq 2z K,\qquad
          \mathbb E\, y^{\mathsf T}K^{-1}y\le 2zd .                     \tag{6}
~~~

No pointwise covariance bound on individual conditional fibers is needed.

## Shifting a lattice of least covolume per rank

Give $\mathbb Z^d$ the Euclidean norm $`\|u\|_K=(u^{\mathsf T}K^{-1}u)^{1/2}`$. Every rank-$`k`$ sublattice $L$ satisfies

~~~math
             \boxed{\displaystyle
                  \det_K L\ge(\det\widetilde K)^{-k/(2d)}.}              \tag{7}
~~~

First, for every $0\le i\le d-1$,

~~~math
                         \|B^iu\|_{\widetilde K}\le \|u\|_K.
~~~

Indeed the square on the right is the least sum of squared norms of real coefficient vectors solving $A_j a=D u$ and $A_r b=-u$. Shift **both** coefficient lists $i$ positions to the right, padding each with $i$ zeros before and $d-1-i$ zeros after. Their readings are $B^iD u=D B^iu$ and $-B^iu$. These are feasible vectors for the enlarged norm with unchanged total cost. Even for $g\lt d-1$ the two enlarged lists are separate real minimizations. They need not occur as disjoint intervals in an actual tape.

Take a nonzero sublattice $L_0$ minimizing $`\lambda=(\det_K L_0)^{1/\mathop{\mathrm{rank}}L_0}`$. A minimum exists by discreteness of the exterior power lattices at each rank. Every rank-$`k`$ orthogonal quotient of $L_0$ by a primitive sublattice has determinant at most $\lambda^k$ by division by the covolume of the kernel.

In the enlarged metric form the sum of the lattices $B^iL_0$ in order, starting with zero. When adding one of them, project off the previous span. If the projected image has rank $k$, its determinant is at most $\lambda^k$. Indeed the map from $L_0$ is a contraction, so it factors through an orthogonal quotient of $L_0$ by its kernel with no increase of volume. The kernel is primitive and spans the real kernel since the preceding span and the matrices are rational in the power basis. The determinant of the new sum is at most the old determinant times this projected determinant, since the intersection with the old span may have acquired more lattice points.

The final sum has full rank. For any nonzero $u\in L_0$ the vectors $u,Bu,\ldots,B^{d-1}u$ correspond to a field basis multiplied by a nonzero element. The sum lies in $\mathbb Z^d$ and thus has enlarged covolume at least $(\det\widetilde K)^{-1/2}$. The successive upper bounds give at most $\lambda^d$, proving (7).

## Entropy on the rescaled lattice

Write $\sigma=(\det\widetilde K)^{-1/(2d)}$. In the $K$ norm divided by $\sigma$ the whole lattice is weakly stable by (7), meaning all its sublattices have covolume at least one. For a weakly stable lattice $\Lambda$ in dimension $d$, put $`\Theta_\Lambda(s)=\sum_{v\in\Lambda}\exp(-\|v\|^2/(2s^2))`$. We use

~~~math
             \ln\Theta_\Lambda(s)\le -d\ln(1-e^{-c/s^2}),
                         \qquad c=1/(4\pi\mathrm e).
~~~

This is [Letwin, Reis and Rothvoss, Corollary 4.4, equation (4.6)](https://arxiv.org/pdf/2610.29238#page=19) with parameter $\sqrt{2\pi}s$, in the [normalization of the binary peak estimate](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice). Poisson summation bounds the Gaussian sum on any translate by the centered sum and makes $\Theta_\Lambda(s)/s^d$ nonincreasing.

For each value of $Y_\ell$ center the next carry by its conditional mean. Compare its law on the translated rescaled lattice to weights proportional to the Gaussian at scale $s$. By nonnegativity of relative entropy and (6), averaging the resulting inequalities gives

~~~math
        \mathsf H(Y_{\ell+1}\mid Y_\ell)
           \le \frac{du}{2s^2}+\ln\Theta_\Lambda(s),
        \qquad u=2z/\sigma^2=2z(\det\widetilde K)^{1/d}.
~~~

For $u\le c$ take $s^2=c/\ln(\mathrm e c/u)$ and apply the displayed Gaussian bound. For $u\ge c$ take $s^2=u$ and compare the Gaussian sum to its value at $\sqrt c$ by the monotonicity just stated. The two bounds are exactly $d\Psi(u)$. Summing in (5) proves (3).

## Keeping the discriminant and the gap

Let $E$ be the matrix of all embeddings of the power basis. In particular $`|\det E|^2=|\mathop{\mathrm{disc}}P|`$. By (2) we have $\widetilde K\preceq G_S$ and $\widetilde K\preceq D^{-1}G_JD^{-\mathsf T}$. At the row corresponding to a conjugate of modulus $t$, the diagonal entry of $`E\widetilde K E^*`$ is at most

~~~math
        \min\left\{\sum_{i=0}^{S-1}t^{2i},
                        \quad t^{-2(j+g)}\sum_{i=0}^{J-1}t^{2i}\right\}.
                                                                         \tag{8}
~~~

For $t\ge1$ the second entry gives at most $2W t^{-2(g-d+2)}$ since $J=j+d-1\le2W$. For $t\lt1$ and $t^{2(j+g)}\ge1/4$, it gives at most $8W$. In the other case the first entry is at most

~~~math
       \frac1{1-t^2}\le 1+\frac{j+g}{\ln4}\le 3W .
~~~

Hadamard and the product of the exterior moduli now give

~~~math
  (\det\widetilde K)^{1/d}
   \le\frac{8W e^{-2(g-d+2)H/d}}{|\mathop{\mathrm{disc}}P|^{1/d}}
   \le\frac{8W}{d}\exp(2R-2gH/d).
~~~

This proves (1). The use of a suffix of length $r$ in (2) has cost no factor growing with $r$ in this bound. In particular, if $zW e^{2R-2gH/d}/d$ tends to zero then the conditional entropy at that gap is $o(d)$.

## A lower bound for the signed partition

For $j\lt d$ we have $Z_j(z)=1$ by linear independence. For any $j\ge d$, taking zero gaps in (1) gives

~~~math
  \boxed{\displaystyle
      \ln Z_j(z)\ge j(\ln(1+2z)-H)
                          -d\Psi\left(\frac{16zj}{d}e^{2R}\right).}       \tag{9}
~~~

Indeed, concatenate $b$ blocks of length $j$. The theorem gives
$\ln Z_{bj}(z)\le b\ln Z_j(z)+(b-1)d\Psi(16zj e^{2R}/d)$.
For $k=bj$, the normalized partition $Z_k(z)/(1+2z)^k$ is a collision probability of independent binary sums with bit bias $q$ satisfying $q(1-q)=z/(1+2z)$. By Cauchy–Schwarz this is at least the reciprocal of their support size. The ordinary support has log size at most $kH+d\ln(Ck)$ for an absolute constant $C$. To see this, cover the embedding space by boxes of side $1/3$ in real coordinates, using two coordinates for each complex pair. No two distinct sums can share a box since their difference would have absolute norm below one. At modulus $t$ each coordinate has magnitude at most $k\max(1,t)^k$. Counting boxes gives the claimed bound. Divide by $b$ and let $b\to\infty$ with the unit and $j$ fixed.

## At the two prefix lengths in the prime cycle

Use the notation and hypotheses of [the primitive return theorem](primitive-returns-beyond-an-exponential-weight-cutoff.md). In particular $n=\lceil\log_2p\rceil$, $a$ is the normalized log support of the original word, $\tau=\epsilon/8$, $z=(1+\tau)a/2$ and $a\to0$ for fixed $\epsilon$. The prefix lengths $W,N$ satisfy

~~~math
   \ln Z_W^x(z)\le\tau aW/8,\qquad
   \ln Z_N^x(z)\ge7\tau aN/8,\qquad
   \ln Z_j^x(z)\lt7\tau aj/8\quad(1\le j\lt N).
~~~

Here the superscript $x$ means evaluation in the prime field. Choose the same unit $\alpha$ as in that theorem, so $4a/5\le H\le(1+o(1))a$ and $aW/d\gg_\epsilon(a\ln(1/a))^{-1/3}\to\infty$.

**A necessary determinant bound.** Use the [block construction](primitive-returns-beyond-an-exponential-weight-cutoff.md#keeping-almost-all-sites-and-requiring-a-large-gap) on the first $N$ positions, with $b=\lceil N/W\rceil$, lengths in $[W/3,W]$ and omitted length $g=\lfloor\tau W/8\rfloor$ after each block. Let $I$ be their union. Form (2) at the $b-1$ internal gaps. At least one satisfies

~~~math
 \boxed{\displaystyle
 \frac{\ln\det\widetilde K_\ell}{2d}
      \ge \frac12\ln\frac1{2z}
          +\left(\frac12-\frac{\tau}{4}-o(1)\right)\tau\frac{aW}{d}.}   \tag{10}
~~~

To see this, the [single unit comparison (5)](finding-the-period-of-a-slow-word-from-its-residue-classes.md#passing-from-every-mask-to-one-unit) bounds the number of native endpoints in any one modular class on a mask $A$ by $\exp(o(a)|A|)$. Reduction preserves native equalities. Apply Cauchy–Schwarz within each class of the biased binary sums, giving

~~~math
                 Z_A(z)\le Z_A^x(z)\le e^{o(a)|A|}Z_A(z) .
~~~

In particular the modular log ratio is at most $C_I(z)+o(aN)$. By [the estimates (6) and (7)](primitive-returns-beyond-an-exponential-weight-cutoff.md#truncating-the-total-weight-before-decomposing-a-return) that ratio is at least
$`(7/8-(1+\tau)/4-1/8)\tau aN=(1/2-\tau/4)\tau aN`$.
Since $b-1\le N/W$, (3) forces one value of $\Psi$ at least $(1/2-\tau/4-o(1))\tau aW/d$. This tends to infinity, so the second formula for $\Psi$ applies and the constant is absorbed in the error term. This proves (10). The same argument with (1) yields

~~~math
          R\ge \left(\frac12-\frac{\tau}{4}+\frac{H}{8a}-o(1)\right)
                       \tau\frac{aW}{d} .                               \tag{11}
~~~

Here $\ln(16zW/d)=o(aW/d)$ and the rounding of $g$ costs at most $H/d$. The actual determinant in (10) retains information about the two power lists that was discarded by Hadamard in (11).

**An upper cutoff in terms of the discriminant.** Put

~~~math
          B_*=\frac{\ln(1+2z)-H-7\tau a/8}{a}\ge \tau/8-o(1).
~~~

Then

~~~math
         \boxed{\displaystyle
             B_*\frac{Na}{d}\le R+\frac12\ln(1+R)+O_\epsilon(1).}       \tag{12}
~~~

Indeed at $j=N-1\ge W\ge d$, use $Z_j^x\ge Z_j$ and (9). Writing $y=ja/d\to\infty$ gives
$`B_* y\le\Psi(8(1+\tau)y e^{2R})\le R+\frac12\ln y+O(1)`$.
First $y\ll_\epsilon 1+R$ by absorbing the logarithm, and substitution proves (12). Together with the [loss at the best power, (9)](primitive-returns-beyond-an-exponential-weight-cutoff.md#the-least-loss-at-any-power-bounds-the-upper-cutoff), this gives the upper weight cutoff
$`U=(1+\epsilon)Na\ll_\epsilon\min\{\Delta,d(1+R)\}`$
with $\Delta$ as in that note.

There is also a restriction directly on the degree. Since the discriminant is a nonzero integer, $R\le\frac12\ln d+H$. Equations (11) and (12) require
$d\ln d\gg_\epsilon Na$ and $R\gg_\epsilon Na/d\to\infty$.
The upper estimate here controls the combined weight of returns through their actual partial sums. A single word may have many decompositions, so it gives no corresponding upper bound on the sum over all possible primitive parts. It remains open to exclude (10) at the regular minimizing pairs or otherwise prove uniform exponential growth.
