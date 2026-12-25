# The number of distinct ordinary sums in every binary affine subspace

## A loss in one class forces exponential growth

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, and $x\in\mathbb F_p^\times$ of order at least $n$. For $`D=\{0,\ldots,n-1\}`$ put

~~~math
   f(b)=\sum_{i\in D} b_i x^i\bmod p,\qquad
   A=f(\{0,1\}^D),\qquad S=\ln |A|,\qquad s=S/n,\qquad L=\ln(1/s).
~~~

Use the formula for $f$ on integer vectors as well. For a nonempty affine subspace $V\subseteq\mathbb F_2^D$ take bit representatives in $`\{0,1\}^D`$ and put $S_V=\ln|f(V)|$. Write $`k=\mathop{\mathrm{codim}}V`$.

**Theorem.** For $s$ sufficiently small, simultaneously for all such $V$,

~~~math
 \boxed{\displaystyle
      0\le S-S_V\le C S\left(\frac{k}{n}+\frac1L\right).}              \tag{1}
~~~

The constant is absolute. In fact put

~~~math
          T=2S-\ln|A+x^n A|,\qquad
             \mathcal E=T/L+n\exp(-c_2/\sqrt s)
~~~

for a sufficiently small absolute $c_2>0$. Here $T$ is the loss in log count on adding two consecutive blocks. We prove the stronger bound $S-S_V\ll ks+\mathcal E$, which implies (1) since $0\le T\le S$. Consequently for absolute $c,C_1>0$ and every $0<\epsilon<1$,

~~~math
   \boxed{\displaystyle
   k\le c\epsilon n,\quad |f(V)|\le |A|^{1-\epsilon}
      \quad\Longrightarrow\quad
                    |A|\ge \exp\big(n e^{-C_1/\epsilon}\big).}         \tag{2}
~~~

Indeed (1) would give $L\le 2C/\epsilon$ on taking $c$ small enough, and the remaining rates are covered by enlarging $C_1$. A single answer class suffices in (2), even a single nonempty leaf of an adaptive parity decision tree. The rank along that path is what counts.

**A test at one rank.** In fact it suffices to lose a fixed amount per equation at one specific rank, even when the total requested loss is a vanishing fraction of $S$. Use the observable integer

~~~math
         k_*=\min\left\{n,\left\lceil\frac{T+S^2/n}{\sqrt L}\right\rceil\right\}.
~~~

At small rates, uniformly for $`k_*\le k\le n`$,

~~~math
       \frac{S-S_V}{k}\ll\frac1{\sqrt L}.
~~~

Indeed $n\exp(-c_2/\sqrt s)\le ns^2/L$ eventually, and the cap at $n$ is inactive for small $s$. Divide the stronger bound by $k$. Thus for any $0<\epsilon<1$, finding even one class at rank $`k_*`$ with $`|f(V)|\le e^{-\epsilon k_*}|A|`$ implies $s\ge e^{-C_2/\epsilon^2}$ for an absolute $C_2$. Along any putative sequence with $s\to0$ we have $`k_*=o(S)`$ since $T\le S$ and $S\ge\ln(n+1)$ by the distinct singletons and the empty sum.

For example, choose any $k$ positions and prescribe each of their bits as an arbitrary affine function over $\mathbb F_2$ of the other bits. When $s\to0$ and $k=o(n)$, the resulting sums have log count $(1-o(1))S$ uniformly in the positions and functions. This includes deleting arbitrary sites by setting their bits to zero. In fact the same relative conclusion for $k=o(n)$ holds at all rates. On a subsequence with $s$ bounded away from zero, deleting $k$ pivot sites loses at most $k\ln 2$ and filling them as prescribed loses at most that much again, since at most $2^k$ different corrections occur.

The [parity information estimates](how-much-of-an-ordinary-sum-any-binary-linear-map-can-predict.md#a-bound-on-information-and-on-lists-of-guesses) bound average information and the fraction of small classes. The [pointwise signing estimate](../2026-12-22/the-cost-of-a-full-signing-after-arbitrary-parity-tests.md#a-bound-in-every-affine-subspace) controls a single atom using the collision entropy of fair bits. Here the reference quantity is the **log number of distinct sums**, including sums of arbitrarily small probability. We first prove a bound for arbitrary deletions, then encode a representative of each surviving sum using random bits that meet the parity constraints.

## Two estimates for the full list

For $I\subseteq D$ let $S(I)$ be the log count on the sites of $I$ alone. Extend coefficient vectors by zero when passing to a larger set. Write $\Lambda_I$ for the lattice of integer vectors on $I$ evaluating to zero under $f$. Write $\det R$ for Euclidean covolume in the span, with $\det 0=1$. Put

~~~math
 \begin{aligned}
    B_t(I)&=\min_{R\subseteq\Lambda_I}
             \big(\ln\det R+t(|I|-\mathop{\mathrm{rank}}R)\big),
                   \qquad u=\ln\sqrt2,
    \\ a&=-\ln\Pr(f(B)=f(B')),
 \end{aligned}
~~~

using sublattices of every rank and independent fair words $B,B'$. For small $s$ we will use

~~~math
 \begin{aligned}
     B_u(D)&\le a+O(\mathcal E),\qquad S/96\le a\le S,
     \\ B_u(D)-B_{u/2}(D)&\ll \mathcal E.
 \end{aligned}                                                       \tag{3}
~~~

The comparison of $a$ with $S$ is the [binary determinant bound (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group). In particular $B_u(D)\asymp S$. For the first inequality take the monic gcd $F$ of the rows of a greatest-rank optimizer at price $u$ on $D$. Use the [collision approximation (1) and early recurrence (3)](../2026-12-21/the-collision-bound-with-a-single-logarithm.md#ordinary-collision-cost-at-the-short-length) with $t=a/n\asymp s$. Put $D_F=\deg F$ and let $X$ be the log volume of its first $n-D_F$ shifts less $(n-D_F)\ln M(F)$, where $M(F)$ denotes Mahler measure. The [two-block comparison (5)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) on the very same optimizer gives $X\ll T$, since the excess is nondecreasing in the number of shifts. Thus $D_F\le d\ll X/L\ll T/L$ for the early recurrence degree $d$ of the collision estimate. The fitting shifts of $F$ lie in the relation lattice and have log volume at most $a+O(\mathcal E)$ by that estimate. Use them as a trial.

For the last inequality of (3), the $n-d$ fitting shifts of the early recurrence belong to the optimizer at $u/2$. Indeed its first interval of shifts is minimizing at price $\sqrt t<u/2$ and the inclusion follows by nesting under enlarging the width and increasing the price, as in [the construction at (3)](../2026-12-21/the-collision-bound-with-a-single-logarithm.md#keeping-the-projected-relations). Thus the optimizer at $u/2$ has codimension at most $d$, and testing it at $u$ proves the bound.

For $\lambda>0$ write

~~~math
   P_\lambda(I)=-\ln\mathbb E_{z\in\mathbb F_p}
            \exp\left(-\lambda\sum_{i\in I}
                 (1-\cos(2\pi z x^i/p))\right).
~~~

For $\lambda=3/16$ or $\lambda=(1-e^{-1/8})/4$,

~~~math
                  P_\lambda(D)\ge a-O_\lambda(\mathcal E).                  \tag{4}
~~~

In fact $e^{-\lambda t}\le 1-(1-e^{-2\lambda})t/2$ on $[0,2]$. Taking the product and averaging bounds the expectation above by the collision probability of bits of bias $(1-\sqrt{1-\beta})/2$ at $\beta=1-e^{-2\lambda}$. Apply the [biased collision inequality (3)](../2026-12-22/two-collision-bounds-for-the-central-coefficient.md#the-bounds) with the same early degree $O(T/L)$ as above. Choose the constant $c_2$ small enough for the exponential errors of both fixed biases and of (3).

## Removing sites at a linear cost

Suppose $W\subseteq D$, $h=n-|W|$, and write $\Delta=hS/n+\mathcal E$. We prove

~~~math
                         S(W)\ge S-O(\Delta).                         \tag{5}
~~~

For a nonnegative, increasing, translation invariant submodular cost $Q$ vanishing on the empty set,

~~~math
                    Q(W)\ge (1-2h/n)Q(D).                             \tag{6}
~~~

For clarity, build the interval starting at a uniform position, adding sites by distance from it and resolving ties to the left. The successive costs $c_j$ depend only on the length reached and are nonincreasing by submodularity. Each missing site has probability at most $2j/n$ of occurring in the first $j$ steps, so its expected charge is at most $2Q(D)/n$ by summation by parts. Keeping only the other sites can only increase their marginal costs. This is the [interval deletion argument (4)](../2026-12-22/the-cost-of-a-full-signing-after-arbitrary-parity-tests.md#deleting-sites-without-paying-their-full-number), which also gives (6) for $P_\lambda$.

For $B_t$ submodularity follows by padding two optimizers with zeros, applying the lattice determinant inequality and testing their intersection and sum on the intersection and union of the masks. Monotonicity follows by intersecting with a coordinate hyperplane, since a lost rank gives a quotient of length at least one by integrality. Translation preserves relations up to shifting because $x$ is a unit. Take a minimizing $M$ at price $u$ on $W$ and let $`r=|W|-\mathop{\mathrm{rank}}M`$. By (3) and (6),

~~~math
 \begin{aligned}
       (u/2)r &\le B_u(W)-B_{u/2}(W)\ll\Delta,
       \\ \ln\det M&\le B_u(D)\le a+O(\mathcal E).
 \end{aligned}                                                       \tag{7}
~~~

Also $M$ is saturated in $\mathbb Z^W$. It is saturated within $\Lambda_W$ by minimality. If its full saturation contained a vector outside $\Lambda_W$, the extra index would be $p$, contradicting $\ln\det M<\ln p$ by (7) and small $s$.

### A submodular upper bound for support

For a basis matrix of a rank-$`j`$ lattice $R\subseteq\mathbb Z^I$ use

~~~math
 \begin{aligned}
      Z(R)&=\sum_{|J|=j}|\det R_J|,
      \\ \mathcal H_I(R)&=\tfrac12\inf_{0\lt w_i\le1}
            \left(\ln\det(R\,\mathop{\mathrm{diag}}(w_i)R^{\mathsf T})
                        +\sum_{i\in I}(w_i-\ln w_i)\right),
      \\ C(I)&=\min_{R\subseteq\Lambda_I}
                  \big(\mathcal H_I(R)+c_0(|I|-j)\big).
 \end{aligned}
~~~

Use the empty minor one and a sufficiently large absolute $c_0$. The [weighted determinant formula (4)](../2026-12-23/a-submodular-formula-for-all-alphabets.md#a-weighted-determinant) gives $\mathcal H_I(R)=\ln Z(R)+O(|I|-j)$. Also

~~~math
                     S(I)\le \ln Z(R)+(|I|-j)\ln 2\le C_R,
~~~

where $C_R$ denotes the trial cost in $C(I)$. Indeed in the [projected cube count](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube), the projected cube volume times $\det R$ equals $Z(R)$ by complementary minors. The remaining factor is at most $2^{|I|-j}$. Thus $S(I)\le C(I)$.

The cost $C$ is translation invariant and submodular by [exact submodularity (5)](../2026-12-23/a-submodular-formula-for-all-alphabets.md#exact-submodularity-and-shift-inclusion) and the same padding argument, each padded coordinate costing $c_0+1/2$. It is increasing as well. When a deleted coordinate is active, extend a basis of the intersection with its hyperplane by one final vector. Its weighted orthogonal length is at least $\sqrt{w_i}$, so the extra contribution in $\mathcal H$ is at least $w_i/2$ before taking infima, with no change of codimension. Inactive coordinates just cost the padding charge. Consequently (6) gives

~~~math
                       C(W)\ge S-2hS/n,                              \tag{8}
~~~

using nonnegativity when $2h>n$.

### The projected cube on the surviving sites

Let $E$ be orthogonal projection off the span of $M$, in $r$ orthonormal coordinates, and let $\Gamma=E\Lambda_W$. This is a full lattice since $M$ has rational span and $\Lambda_W$ contains $p\mathbb Z^W$. Write $V_\Gamma$ for volume of the image modulo $\Gamma$, measured with ordinary Lebesgue volume on a fundamental domain. For $K=E[-1/4,1/4]^W$ we claim

~~~math
                     \ln V_\Gamma(K)
                         \ge C(W)-\ln\det M-O(r).                     \tag{9}
~~~

Here we use only the geometric part of the [common metric argument](../2026-12-23/one-metric-for-all-alphabets-and-all-images.md#the-lattice-minimum-in-this-metric). In detail, take its invertible Lewis normalization $T_0$ of $2K$, with $`C_*=T_0(2K)`$. By (4) there, choose a sublattice $J\subseteq T_0\Gamma$ such that

~~~math
                 \ln V_\Gamma(2K)
                       =-\ln|\det T_0|+\ln\det J+O(r).
~~~

Let $R$ be the inverse image of $J$ in $\Lambda_W$ under $T_0E$. It contains $M$, which by saturation is the entire kernel. The [complementary volume identity (7)](../2026-12-23/one-metric-for-all-alphabets-and-all-images.md#pulling-the-metric-back-to-integer-rows) gives

~~~math
                 Z(R)=\frac{\det M}{|\det T_0|}\det J\,
                                  \mathop{\mathrm{vol}}(\pi C_*),
~~~

where $\pi$ projects off the span of $J$. The last log volume is $O(r)$ by the projection bounds (3) there. These identities use only the projected cube, the kernel and the inclusion in the larger lattice, and apply to the arbitrary mask $W$. As the codimension of $R$ is at most $r$, its trial bounds $C(W)$ by $\ln Z(R)+O(r)$. Finally $V_\Gamma(2K)\le 2^r V_\Gamma(K)$ by doubling a set of representatives. This proves (9), with volume one in dimension zero.

Choose $Z$ uniformly on the image of $K$ modulo $\Gamma$. Given $Z$, take a vector $b\in[1/4,3/4]^W$ with $E(b-\mathbf1/2)=Z\bmod\Gamma$. One may choose measurably by selecting the first available lattice translate in a fixed enumeration and then a minimum norm preimage in the box. Draw independent bits of means $b_i$ and call their vector $U$ and sum $Y=f(U)$. We have

~~~math
              \mathsf H(Y\mid Z)\ge a-O(\Delta).                     \tag{10}
~~~

In fact every conditional atom is bounded by Fourier inversion. At frequency $z$ each factor has modulus

~~~math
        \sqrt{1-4b_i(1-b_i)\sin^2(\pi z x^i/p)}
          \le\exp\left(-\tfrac3{16}(1-\cos(2\pi z x^i/p))\right).
~~~

Thus the negative log peak is at least $P_{3/16}(W)$ and (4), (6) give (10).

The output $Y$ determines $EU$ modulo $\Gamma$. Consequently the center $Z$ is predicted by $E(U-\mathbf1/2)$ modulo $\Gamma$ with squared error at most $`\|E(U-b)\|^2`$, of expectation at most $r/4$. This gives $\mathrm h(Z\mid Y)\le O(r)$ for differential entropy in the stated volume convention. Indeed use the periodized standard Gaussian centered at the prediction as a comparison density. Its value at $Z$ is at least $`(2\pi)^{-r/2}\exp(-\|E(U-b)\|^2/2)`$, so the cross entropy is $O(r)$. Therefore

~~~math
 \begin{aligned}
   S(W)&\ge \mathsf H(Y)
         =\mathsf H(Y\mid Z)+\mathrm h(Z)-\mathrm h(Z\mid Y)
       \\ &\ge a+C(W)-\ln\det M-O(\Delta)
        \ge S-O(\Delta)
 \end{aligned}
~~~

by (7)–(10). This proves (5).

## Enforcing all parity equations

Write $`V=\{b:Gb=l\}`$ over $\mathbb F_2$, using $G$ for the check matrix. For $I\subseteq D$ let $r(I)$ denote its column rank there. Choose $J\subseteq D$ maximizing $|J|-4r(J)$. Comparing with $D$ and with each subset of $J$ gives

~~~math
     |D\setminus J|\le4(k-r(J)),\qquad
         |J\setminus I|\ge4(r(J)-r(I))\quad(I\subseteq J).          \tag{11}
~~~

Fix the outside bits according to any solution.

### Reserving positions for the equations

We can find $R\subseteq J$ of size exactly $4r(J)$ and rank $r(J)$ satisfying the second inequality of (11) with $R$ in place of $J$. Indeed take an inclusion-minimal subset with this rank and inequality. Every site $i$ in it belongs to a tight set $B\subseteq R$ for

~~~math
                   |B|\ge4(r(R)-r(R\setminus B)).
~~~

Deleting $i$ preserves rank by the singleton inequality. If deletion spoils the inequality, adding $i$ back to a violating deleted set gives equality by integrality. The right side is supermodular in $B$, so unions of tight sets are tight. Taking their union proves the size assertion, including the empty case.

Let $W=J\setminus R$. We lost at most $4k$ sites from $D$. Any word on $W$ can be completed on $R$ because the columns on $R$ span those on $J$. For a uniform completion, every one or two bits of $R$ are uniform and independent of the word on $W$. Indeed removing them leaves full rank by (11). Also for **every** subset $I\subseteq W$ the matrix on $I\cup R$ satisfies the rank inequality in (11), since any rank loss there is at most the loss on its restriction to $R$.

### Randomizing a representative

Let $U$ be uniform on one representative per sum on $W$, extended by zeros, so $\mathsf H(U)=S(W)$. Construct a word $B$ in $V$ as follows. On each site in $W$ independently copy $U_i$ with probability $1/2$, otherwise draw a fresh fair bit. Keep the outside bits already fixed and complete uniformly on $R$. Put $Y=f(B)$. We will prove

~~~math
              \mathsf H(Y\mid U)\ge a-O(\mathcal E+kS/n).                  \tag{12}
~~~

Given $U$ and the set $I$ of fresh sites, the remaining random bits on $I\cup R$ are uniform subject to their parity equations. This holds because every choice on $I$ has the same number of completions. By the [Walsh bound (6) and Fourier inversion](../2026-12-22/the-cost-of-a-full-signing-after-arbitrary-parity-tests.md#fourier-inversion-on-the-affine-space), at a frequency $z$ the absolute characteristic function is at most

~~~math
    \prod_{i\in I\cup R}
        (|\cos\theta_i|^4+|\sin\theta_i|^4)^{1/4}
         \le\prod_{i\in I}\exp(-(1-\cos(4\theta_i))/16),
         \qquad \theta_i=\pi z x^i/p .
~~~

For clarity, expand the affine constraints into characters of their binary row space. A coordinate contributes $|\cos\theta_i|$ or $|\sin\theta_i|$ according to the character bit. The rank inequality just proved permits the fourth-power bound on the sum of these products, uniformly in the right side. The last step uses $\cos^4\theta+\sin^4\theta=1-(1-\cos(4\theta))/4$.

Average the upper bound over the independent choice of $I$ **before** taking the negative logarithm. Since $(1+e^{-t/16})/2\le e^{-\lambda t}$ on $[0,2]$ for $\lambda=(1-e^{-1/8})/4$, and $2z$ is uniform when $z$ is uniform, every atom given $U$ has mass at most $\exp(-P_\lambda(W))$. Now (4) and (6) give (12).

Finally set $Q=U-2B$ over the integers. Conditional on $U$ its mean is constant in $U$. Indeed on $W$ the expected bit of $B$ is $1/4+U_i/2$ and on $R$ it is $1/2$. Its conditional covariance is bounded by the identity. The fresh choices on $W$ are independent conditional on $U$, while the completion bits are pairwise independent and each is independent of the whole chosen word on $W$. Thus $`\mathop{\mathrm{Cov}}(Q)\preceq I_n`$ unconditionally.

As in the [noisy representative estimate (5)](../2026-12-23/random-masks-of-distinct-sums-and-affine-covers-by-progressions.md#a-noisy-representative-on-the-retained-sites), this gives

~~~math
                   \mathsf H(f(Q))\le a+O(\mathcal E).                       \tag{13}
~~~

Indeed project off the optimizer at $u$ on $D$. Its codimension is $O(\mathcal E)$ by (7) with $h=0$, and its log determinant is at most $a+O(\mathcal E)$. The projected integer lattice has reciprocal determinant by saturation. Add uniform noise on one Voronoi cell, of covering radius at most half the square root of the codimension by rounding in any independent set of projected coordinate vectors. The Gaussian entropy bound gives the claimed log determinant plus $O(\mathcal E)$ for the entropy of the projected vector, which determines $f(Q)$.

Given $Y$ and $f(Q)$ one recovers $f(U)=2Y+f(Q)$ and hence $U$. Combining (5), (12) and (13),

~~~math
 \begin{aligned}
       S_V&\ge\mathsf H(Y)=S(W)+\mathsf H(Y\mid U)-\mathsf H(U\mid Y)
          \\ &\ge S(W)+\mathsf H(Y\mid U)-\mathsf H(f(Q))
           \ge S-O(\mathcal E+kS/n).
 \end{aligned}
~~~

This proves the stronger bound and hence (1).

## A peak bound up to half the positions

We also give an absolute estimate with explicit dependence on the number of checks, with **no small-rate hypothesis**. Set

~~~math
              \psi_n=\frac94\left(\frac{\ln\ln n}{\ln n}\right)^3.
~~~

For $B$ uniform on $V$, whenever $m=n-2k>0$ and $m\psi_n\to\infty$,

~~~math
   \boxed{\displaystyle
       S_V\ge -\ln\max_y\Pr(f(B)=y)
                   \ge (1-o(1))m\psi_n .}                           \tag{14}
~~~

One can even use just a subset of $N$ of the $n$ positions and $k$ checks on that subset, with $m=N-2k$. The prime, order condition and $\psi_n$ still refer to the original $n$. The result includes every individual transcript with enough remaining positions. For instance at $k=\lfloor n/3\rfloor$ on the whole word we get at least $(3/4-o(1))n(\ln\ln n/\ln n)^3$ nats.

### A finite inequality from two choices of pivot columns

Let $P$ consist of $k$ pivot columns in the check matrix. Upon deleting them, choose pivot columns $Q$ for the remaining matrix. Write $W$ for the positions left after both deletions. We have $|W|\ge N-2k$, and (14) holds with $m=|W|$. Define

~~~math
       J(I)=\mathbb E_{z\in\mathbb F_p}
                        \prod_{i\in I}|\cos(\pi z x^i/p)|.
~~~

For every integer $r\ge1$ and every $y$,

~~~math
        \Pr(f(B)=y)^{r+1}\le\mathbb E J(I)^r,                       \tag{15}
~~~

where $I$ retains the positions of $W$ independently with probability $1/4$.

First draw the bits on $P$ from their marginal on $V$. Given them, take $r+1$ independent uniform completions $B_0,\ldots,B_r$. Jensen bounds the left side of (15) by the probability that all give $y$, hence by the probability of equality of all the readings. For $1\le j\le r$ let $D_j=B_j\oplus B_0$ be the binary difference. Given $B_0$ these are independent uniform on the homogeneous solution space with zeros on $P$, whose law is independent of $B_0$. Their entries on $W$ are all independent fair bits because $Q$ solves the remaining constraints. Moreover $B_0$ has independent fair bits everywhere off $P$ since $P$ was a pivot set for the original matrix.

Fix the differences. The ordinary integer difference at site $i$ between words $j$ and zero is $(1-2B_{0,i})D_{j,i}$. Fourier inversion for the $r$ simultaneous equalities, taking absolute values and discarding factors on $Q$, gives an upper bound

~~~math
     \mathbb E_{\xi\in\mathbb F_p^r}
           \prod_{i\in W}
          \left|\cos\left(2\pi x^i\sum_j D_{j,i}\xi_j/p\right)\right|.
~~~

Average over the differences on $W$. For one factor, Cauchy–Schwarz and the double angle formula give at most

~~~math
     \sqrt{\frac{1+z_i}2}\ \le\ \frac34+\frac{z_i}4,\qquad
                     z_i=\prod_j|\cos(2\pi x^i\xi_j/p)|.
~~~

In fact the cosine of twice the phase averages to the real part of a product of $r$ two-point characteristic functions of modulus product $z_i$. Expand the resulting product over $i$ by retaining each factor $z_i$ with probability $1/4$. The averages over $\xi_j$ now separate, and multiplication by two permutes $\mathbb F_p$. This proves (15).

### Taking moments on a random subset

Use the [largest fiber theorem (1)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass) on the pool $W$ of size $m$. As in the [prime cycle specialization](adding-random-subset-sums-to-exponentially-many-starting-sets.md#a-formulation-with-only-prime-cycle-parameters), take $\sigma$ to be the smaller of $\psi_n$ and the local measure cutoff in that theorem. The degree bound there gives $\sigma\sim\psi_n$ uniformly. Put $M=m\sigma$.

Fix $r$ and $\lambda>r/(1-2^{-r})$. For a uniform subset $U$ of size $\lfloor\lambda M\rfloor$ let $`p_*(U)`$ be the peak probability of the fair binary sum there. For the binary alphabet the cited inequality gives

~~~math
   \ln\mathbb E p_*(U)^r
       \le M\max_{0\le z\le1}
          \{\lambda\ln(1+(2^r-1)z)-rz-r\lambda\ln2\}+o(M)
         =-rM+o(M).
~~~

The expression is concave with positive derivative at one. With probability $1-e^{-\Omega(m)}$, the set $I$ in (15) contains at least $2\lfloor\lambda M\rfloor$ sites since $\sigma\to0$. On this event draw two disjoint subsets $U_1,U_2$ of the indicated size uniformly from $I$. Each marginal, conditional only on this event, is uniform in $W$. Cauchy–Schwarz in the frequency gives

~~~math
               J(I)\le\sqrt{p_*(U_1)p_*(U_2)},
~~~

because the second Fourier moment on each subset is its collision probability, bounded by its peak. A second Cauchy–Schwarz in the choice of sets therefore bounds the right side of (15) by $\exp(-rM+o(M))$. The exceptional probability is negligible even on this scale. First let $M\to\infty$ and then $r\to\infty$ to obtain (14).

The estimates retain the original multiplier in every reading. We have no general construction of an affine class giving a fixed loss per equation at rank $`k_*`$ or satisfying the loss hypothesis in (2). The absolute positive lower bound for $s$ remains open.
