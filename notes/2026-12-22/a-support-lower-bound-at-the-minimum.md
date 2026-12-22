# A support lower bound at the minimum

## The projected volume and a summable error

Use the [minimum at one prime cycle](a-summable-comparison-on-a-single-prime-cycle.md#two-integer-minima-and-a-doubled-word) at $n=2^j$, or a nontorsion algebraic unit minimizing the same cost over all such units. Write $x$ for the multiplier, $`S_n`$ for the log number of distinct sums of subsets of $1,x,\ldots,x^{n-1}$ and $`\Lambda_i`$ for the integer kernel at width $i$. Put

~~~math
  B_a(i)=\min_{L\subseteq\Lambda_i}
        \big(\ln\det L+a(i-\mathrm{rank}\, L)\big),\qquad
      v=\ln\sqrt2,\qquad nt=B_v(n),\qquad \ell=\ln(1/t).
~~~

Use Euclidean covolumes in the spans and $\det 0=1$. Take $G$ as in [the comparison at three widths](a-summable-comparison-on-a-single-prime-cycle.md#the-same-polynomial-at-three-widths), with $D=\deg G$, $h=\ln M(G)$ and $Y=n(t-h)$. Here $M(G)$ is Mahler measure. For small $t$, $G$ is monic integral with unit constant coefficient, vanishes at $x$ and satisfies

~~~math
  0\lt h\lt t,\qquad D\ell\ll t^\delta Y,\qquad f_G(n)\le nt           \tag{1}
~~~

for some absolute $\delta>0$, where $`f_G(s)`$ is the log covolume of the first $s$ shifts of $G$. The greatest-rank minimizer $M$ at $`B_v(n)`$ has codimension $k\le D$ by nesting at a native unit and by the native trial in the prime case.

Write $P^G$ for orthogonal projection off the fitting shifts of $G$ in orthonormal coordinates at width $n$. Set $`J^G=P^G\Lambda_n`$ and use Euclidean quotient volume

~~~math
    V_n^G=\mathrm{vol}\left(P^G[-1/2,1/2]^n\bmod J^G\right).
~~~

The projected group is a lattice by rationality. Volume is taken on a fundamental domain, as in the [projected cube estimate (5)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept).

**Theorem.** There is an absolute $\eta>0$ such that for sufficiently small $t$,

~~~math
          \boxed{S_n\ge nt+\max(0,\ln V_n^G)-O(t^\eta Y).}             \tag{2}
~~~

The matching upper bound $`S_n\le nt+\ln V_n^G+D\ln2`$ follows from the projected cube estimate and (1). Hence in the small-rate case $`t=b_j\to0`$, at any choices of minimizing multipliers and for $0\le\eta'\lt\eta$,

~~~math
         \sum_j b_j^{-\eta'}\frac{|S_n-nb_j-\ln V_n^G|}{nb_j}
                         \lt\infty .                                  \tag{3}
~~~

Indeed the [drop estimate (7)](a-summable-comparison-on-a-single-prime-cycle.md#the-same-polynomial-at-three-widths) gives $`Y/(nt)\ll 1-b_{j+1}/b_j`$ also at a native minimizer by testing the same shifts at $2n$. Decrease $\eta$ below one and integrate $s^{\eta-\eta'-1}$ over the disjoint intervals $`[b_{j+1},b_j]`$.

The proof uses a distribution of signs adapted to a projection at an earlier width. Its entropy gives a lower bound for support. The theorem makes no assertion about the collision entropy of independent fair bits.

## A recurrence before the suffix

Define

~~~math
     \lambda=t^{1/8},\qquad L=\lceil Yt^{-1/4}\rceil,\qquad
     m=\lceil Yt^{-1/2}\rceil,\qquad q=\lfloor t^{-1/8}\rfloor .
~~~

By (1), $Y\gg\ell$ and $Y\le nt$, so $L\gg D$, $L=o(m)$ and $m=o(n)$. For the early minimization restrict the kernel to integer multiples of $G$. At each width $i\in[L,2L]$ the shifts of $G$ give cost at threshold $\lambda$ at most $ih+Y+\lambda D\ll Y$. Indeed the excess $`f_G(s)-sh`$ increases with $s$ by Jensen on successive orthogonal residuals, each a product of $G$ and a monic polynomial. The codimensions of the greatest-rank minimizers are therefore $O(Y/\lambda)=o(L)$. These minimizers are saturated since the restricted kernel is saturated. They are nonzero, so their codimensions decrease weakly by [nesting under both shifts](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans).

Choose $L\le w\lt2L$ with equal codimensions $d$ at $w,w+1$. This exists since the total decrease is $o(L)$. The consecutive-width argument at the same link identifies both minimizing lattices with the fitting shifts of one primitive polynomial $Q$ of degree $d$ with nonzero endpoints. We have $G\mid Q$. Its log measure is at most $O(Y/(w-d))=O(t^{1/4})$ by Jensen, so normalize it to be monic with unit constant term. By the [disjoint block estimate (6)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width),

~~~math
          \tfrac d2\ln\lfloor w/d\rfloor\ll Y,\qquad
          D\le d\ll Y/\ell ,                                          \tag{4}
~~~

using $d/w=O(t^{1/8})$ in the second step. We do not assume the power saving of (1) for this earlier degree.

Write $`T_i`$ for the fitting shifts of $Q$ in $i$ sites as an integer lattice, $`F_i=\ln\det T_i`$, and $`P_i`$ for orthogonal projection off $`T_i`$ in orthonormal coordinates, a matrix of size $d$ by $i$. Nesting the early minimizer into the full kernel at $n$ by every shift gives $`T_n\subseteq M`$. At $w$ every rank-$`r`$ orthogonal quotient of $`T_w`$ has determinant at most $e^{\lambda r}$ by testing the kernel of that quotient. Also $`F_{w+1}-F_w\le\lambda`$ by padding. We have

~~~math
       \sum_{a=1}^i\|P_i e_a\|^2=d,\qquad
       \max_a\|P_i e_a\|^2\le 2\lambda\quad(i\ge2w).                   \tag{5}
~~~

Indeed $`P_i P_i^{\mathsf T}=I_d`$. Each site occurs as an endpoint of a translated $w$-block. The coordinate quotient of the translated $`T_w`$ has length at most $e^\lambda$, and has a nonzero integer in that coordinate. Thus the length of the projection of the coordinate vector onto the translated span is at least $e^{-\lambda}$.

## The entropy of biased signs on the suffix

Let $\kappa=t^{1/64}$. Take independent signs $`\epsilon_a`$ on $m$ sites with means $`\mu_a`$ satisfying $`|\mu_a|\le\kappa`$. Denote discrete entropy in nats by $\mathsf H$. We claim uniformly

~~~math
       \mathsf H(P_m\epsilon)
         \ge F_m-d\ln2+\tfrac d2\ln(2\pi e)-O(t^{1/32}Y).            \tag{6}
~~~

The factor $2^d$ in the denominator of the exponential count comes from the spacing of signs. We need the exact Gaussian constant here because an error of order $d$ might exceed the error in (2).

Let $V$ be the matrix of integer columns $`v_a`$ of the remainders of the successive monomials modulo $Q$ in the power basis. Its row space is that of $`P_m`$. For any consecutive $i\ge d$ columns their row Gram determinant equals $`e^{2F_i}`$. Indeed the first $d$ columns give the standard basis, the kernel is $`T_i`$ by monic division, and translation acts by a unimodular matrix. This is the [complementary volume identity](../2026-12-20/retaining-all-congruences-in-the-gaussian-approximation-to-binary-collisions.md#the-probability-at-a-prescribed-displacement).

Fix a possible value $y$ of $`P_m\epsilon`$. Put $`z=P_m^{\mathsf T}(y-P_m\mu)`$, so on this event $`\langle z,\epsilon-\mu\rangle=\|z\|^2`$. Tilt each sign by $`e^{z_a\epsilon_a}`$. For a single sign of mean $b$ the new mean is $`\widetilde b=\tanh(\mathrm{arctanh}\,b+z_a)`$. Write

~~~math
      \psi_b(s)=s^2/2+bs-\ln(\cosh s+b\sinh s).
~~~

This is nonnegative since the second derivative of the log moment generating function is at most one. The event at $y$ prescribes exactly the value of $V(\epsilon+\mathbf1)/2$. Fourier inversion on $\mathbb T^d$ for that value under the tilted law, followed by absolute values, bounds its original probability by

~~~math
    e^{-\|z\|^2/2}
        \int_{\mathbb T^d}\prod_a
            e^{-\psi_{\mu_a}(z_a)}
            \sqrt{\cos^2 u_a+\widetilde\mu_a^2\sin^2 u_a}\,d\theta ,
       \qquad u_a=\pi\|v_a^{\mathsf T}\theta\|_{\mathbb R/\mathbb Z}.
~~~

There are weights $`c_0\le b_a\le1`$ with $`1-b_a\ll\kappa^2+z_a^2`$ for which the factor in the product is at most $`e^{-b_a u_a^2/2}`$, with absolute $`c_0>0`$. To verify this, for $0\le u\le\pi/2$ use

~~~math
      \cos^2 u+\widetilde b^2\sin^2 u
         \le e^{-u^2}+\widetilde b^2 u^2
         \le \exp\big(-(1-e^{\pi^2/4}\widetilde b^2)u^2\big).
~~~

For $`|s|\le1/16`$ and $`|b|\le1/16`$, $`|\widetilde b|\le |b|+|s|`$ at tilt $s$, and the coefficient in parentheses is at least $1/2$. For $`|s|\ge1/16`$, $`\psi_b(s)`$ has an absolute positive lower bound because it is convex, $`\psi_b(0)=\psi_b'(0)=0`$, and $`\psi_b''(s)=\tanh^2(\mathrm{arctanh}\,b+s)`$ vanishes at only one point. Use compactness at $s=\pm1/16$ and $`|b|\le1/16`$. Thus one can take a fixed small positive weight in this second case.

### The weighted Gaussian integral

We give the normalization in the [extension of the initial integral](../2026-12-20/retaining-all-congruences-in-the-gaussian-approximation-to-binary-collisions.md#extending-the-initial-gaussian-integral) for these single signs. Put $\beta=2qw/m=O(t^{1/8})$. For each consecutive interval $I$ of $w$ suffix sites use weights $`a_i=c_0q`$ on $I$ and $`a_i=(1-\beta)b_i`$ otherwise. The average weight at a site is at most $`b_i`$, since inclusion has probability at most $2w/m$. Hölder bounds the integral with weights $`b_i`$ by the geometric mean of those with weights $`a_i`$.

Start with $I$ and adjoin neighbors one at a time. Denote by $`A_j`$ the sum of $`a_i v_i v_i^{\mathsf T}`$ over the first $j$ included sites, and by $`Z_j`$ the integral of the product of $`e^{-a_i u_i^2/2}`$ there. Then

~~~math
       Z_w\le (2/\pi)^{d/2}(\det A_w)^{-1/2}
                                        \exp(O(w e^{-c q})).
~~~

Indeed each initial factor is bounded above by the characteristic function in turns of an integer Gaussian with masses proportional to $e^{-l^2/(2s^2)}$ at $`s^2=c_0 q/4`$. This follows by Poisson summation and pairing opposite translates around a nearest integer. The integral of the product of those characteristic functions is the probability that the Gaussian word lies in $`T_w`$. By Poisson summation there and the lower bound $\sqrt{2\pi}s$ for the one-dimensional normalizer, this probability is at most

~~~math
       (\sqrt{2\pi}s)^{-d}e^{-F_w}
            \sum_{\xi\in T_w^\vee}e^{-2\pi^2s^2\|\xi\|^2}.
~~~

Dual lattices are taken in their spans. Every sublattice of $`e^\lambda T_w^\vee`$ has determinant at least one by the orthogonal quotient bound. Hence the [weakly stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) bounds the log sum by $O(w e^{-cq})$. Use $`\det A_w=(c_0q)^d e^{2F_w}`$.

At an added site $i$ put $`r=\tfrac12\ln(\det A_{j+1}/\det A_j)`$. We have

~~~math
      e^{2r}-1=a_i v_i^{\mathsf T}A_j^{-1}v_i\ll e^{2\lambda}-1 .
~~~

Compare with the nearest $w$ old sites, whose weights are at least $`c_0/2`$. Their unweighted Gram gives the same rank-one update with $r$ replaced by $`F_{w+1}-F_w\le\lambda`$. The [truncated Gaussian estimate (1) and (3)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) gives

~~~math
         -\ln(Z_{j+1}/Z_j)\ge r-O(e^{-c/\lambda}).
~~~

Indeed, writing $`a=\pi^2 a_i/2`$, the ratio is at most the ratio of the integrals of $e^{-s u^2}$ on $[-1/2,1/2]$ at parameters $s=a/(e^{2r}-1)+a$ and $s=a/(e^{2r}-1)$ respectively. For the weighted version move along the new phase at velocity $`A_j^{-1}v_i/(v_i^{\mathsf T}A_j^{-1}v_i)`$. After cancelling the quadratic form in the phase, the fiber integral of the old factors is even and convex as in the cited proof. The untruncated ratio is $e^{-r}$ and both parameters are $\gg1/\lambda$.

By Cauchy–Binet the ratio $`\det A_m/e^{2F_m}`$ is the mean of $`\prod_{i\in J}a_i`$ over $d$-sets sampled proportionally to squared minors of $V$. The inclusion probabilities are $`\|P_m e_i\|^2`$, by differentiating the determinant in one weight at unit weights. Jensen and (5) give

~~~math
       \ln\det A_m\ge 2F_m-
             O\big((\beta+\kappa^2)d+\lambda\|z\|^2\big) .
~~~

Here $`c_0q\ge1`$ and $`-\ln b_i\ll1-b_i`$. Telescoping the integral bounds and using $w e^{-cq}+m e^{-c/\lambda}\ll t^{1/32}Y$ proves

~~~math
  -\ln\Pr(P_m\epsilon=y)\ge
       F_m+\tfrac d2\ln(\pi/2)+(\tfrac12-O(\lambda))\|z\|^2
                                                -O(t^{1/32}Y).
~~~

The mean of $`\|z\|^2`$ is $`\sum_i(1-\mu_i^2)\|P_m e_i\|^2\ge(1-\kappa^2)d`$. This proves (6).

## Rounding a prescribed center

Split inputs into a prefix and a suffix of length $m$ and write

~~~math
               P_n=(P_0,\ R P_m),\qquad
                  \|R\|\le1,\qquad \ln|\det R|=F_m-F_n .             \tag{7}
~~~

Here $`P_0`$ denotes the prefix block. The suffix block annihilates $`T_m`$, so it factors as indicated and $R$ is a contraction. The last $d$ coordinate vectors complete the fitting shifts to a unimodular basis at both lengths by the unit constant term. Comparing their projected volumes gives the determinant formula.

For any $`b=(b_0,b_1)\in[-1/32,1/32]^n`$ there are prefix signs $a$ with

~~~math
                 \|R^{-1}P_0(b_0-a)\|\le51\sqrt d .                   \tag{8}
~~~

To see this project the first coordinate vector onto the span of $`T_w`$ and divide by its first coordinate. The resulting column starts with one and has squared norm below it at most $e^{2\lambda}-1\le3\lambda$ by the endpoint bound in (5). Translate to start at each prefix site, padding by zeros. The resulting matrix has prefix block $C$ lower triangular with diagonal one, and suffix block $B$. Its columns are killed by $`P_n`$, so $`P_0 C=-R P_m B`$. Use the [matrix rounding theorem (2)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem) on the input $`(b_0,0)`$ for the matrix

~~~math
                     \begin{pmatrix} C&0\\ P_mB&I_d\end{pmatrix}.
~~~

Each column has squared norm below its diagonal at most $3\lambda\le67/3200$. Thus $`b_0-a=Cz`$ with $`\|P_m Bz\|_\infty\le51`$, by the bound of $50$ on inverse error and the last $d$ signs. This proves (8). Choose the first admissible signs in a fixed order for measurability.

## Two scales of random means

Put $`\sigma_0=t^{-1/128}`$ and $\sigma=t^{-1/64}$. For $(i,s)=(n,\sigma)$ or $`(m,\sigma_0)`$ take a normal vector of covariance $`s^2 I_d`$ and mean zero conditioned on

~~~math
                         \|P_i^{\mathsf T}X\|_\infty\le\kappa/4 .
~~~

Call its law $`L_{i,s}`$. These laws are centered. Writing $\mathsf h$ for differential entropy in nats, they satisfy

~~~math
     \mathbb E\|X\|^2\le ds^2,\qquad
     \mathsf h(X)\ge \tfrac d2\ln(2\pi e s^2)-O(td)
                      \qquad(X\sim L_{i,s}).                          \tag{9}
~~~

For the probability bound use the Gaussian strip inequality. In detail, the conditional probability of an intersection of centered strips given the next linear form is an even log-concave function of the prescribed value by Gaussian conditioning and the Prékopa theorem on log-concave marginals. Hence it decreases with absolute value and conditioning on the next strip can only increase the probability. Induction gives the product lower bound. Put $`p_a=\|P_i e_a\|^2`$. By (5) the negative log probability of all strips is at most

~~~math
        O\left(\sum_{a:p_a>0}e^{-\kappa^2/(32s^2 p_a)}\right)
             \ll \frac{d}{2\lambda}
                       e^{-\kappa^2/(64s^2\lambda)}\ll t^2d .
~~~

Indeed $`p_a\le2\lambda`$, $`\sum p_a=d`$, and $e^{-A/p}/p$ increases for $0\lt p\lt A$. Here $\kappa^2/(\sigma^2\lambda)=t^{-1/16}$. This uses the sum of the squared projections to keep the bound independent of the number of strips.

Conditioning reduces the radial second moment since at fixed direction it cuts the radius from above. For the reverse bound write $\rho$ for the probability of the strips. By Jensen applied to $`e^{-t\|X\|^2/s^2}`$ under the conditioned law,

~~~math
      \mathbb E\|X\|^2/s^2
        \ge t^{-1}\big((d/2)\ln(1+2t)+\ln\rho\big)\ge d-O(td).
~~~

Inserting this in the entropy of the truncated Gaussian proves (9).

Fix an arbitrary $u\in[-\kappa/4,\kappa/4]^n$. Draw independent $`X\sim L_{n,\sigma}`$ and $`W\sim L_{m,\sigma_0}`$. Take $`b=u+P_n^{\mathsf T}X`$ in (8), which is allowed for sufficiently small $t$. After choosing the prefix signs $a$ as there, draw the suffix signs $\epsilon$ conditionally independently with means

~~~math
                  \mu=b_1+P_m^{\mathsf T}W .
~~~

These means are bounded by $\kappa$ in absolute value. Write $`Z=P_n(a,\epsilon)`$ and $`Z_x`$ for the reading of these signs at $x$. With $`e=R^{-1}P_0(b_0-a)`$ and $`\xi=P_m(\epsilon-\mu)`$, we have

~~~math
      Z-P_n u-X=R(W+\xi-e),\qquad
           \|e\|\le51\sqrt d,\qquad
      \mathbb E(\xi\mid X,W)=0,\qquad
      \mathbb E(\|\xi\|^2\mid X,W)\le d .                            \tag{10}
~~~

In particular $e$ depends only on $X$ at fixed $u$. Hence

~~~math
 \begin{aligned}
   \mathbb E\|R^{-1}(Z-P_nu-X)\|^2&\le d(\sigma_0^2+51^2+1),
   \\ \mathbb E\|Z-P_nu\|^2&\le d\sigma^2(1+O(t^{1/128})).
 \end{aligned}                                                       \tag{11}
~~~

The second estimate follows by the triangle inequality in mean square and $`\|R\|\le1`$.

### Entropy before reduction to the reading

Conditionally on $X,W$ the value of $Z$ specifies $`P_m\epsilon`$ and conversely, since $R$ is invertible. Thus (6) gives a lower bound for $\mathsf H(Z\mid X,W)$. Use $\mathsf I$ for mutual information. From $Z,X$ one can estimate $W$ by $`P_m(\epsilon-b_1)`$ with mean squared error at most $d$. The Gaussian maximum entropy bound applied to the error gives

~~~math
   \mathsf I(W;Z\mid X)\ge \mathsf h(W)-\tfrac d2\ln(2\pi e).
~~~

Likewise, the first line of (11) bounds the entropy of $X$ given $Z$ by that of its error from $`Z-P_nu`$. Thus

~~~math
   \mathsf I(X;Z)\ge\mathsf h(X)-\ln|\det R|
                       -\tfrac d2\ln(2\pi e\sigma_0^2)-O(d/\sigma_0^2).
~~~

All conditional differential entropies here are for vectors with densities, since the conditioning on sign readings is discrete and the original laws have densities. Adding the conditional discrete entropy and the two mutual informations, (6), (7) and (9) yield

~~~math
             \mathsf H(Z)\ge F_n-d\ln2+
                     \tfrac d2\ln(2\pi e\sigma^2)-O(t^{1/128}Y).
                                                                         \tag{12}
~~~

The constants in (6) and the entropy of the smaller Gaussian have both cancelled.

### The cost of extra relations

Let $`J=P_n\Lambda_n`$, $`\Gamma=P_n M`$, and $J'$ be the orthogonal projection of $J$ off $\Gamma$. Since $`\ker(P_n|_{\mathbb Z^n})=T_n\subseteq M`$, the lattice $\Gamma$ is primitive in $J$ and

~~~math
     \mathrm{rank}\,\Gamma=d-k,\qquad
         \ln\det\Gamma=\ln\det M-F_n,\qquad
         \mathrm{rank}\,J'\le k.
~~~

Indeed $M$ is primitive in $`\Lambda_n`$ by optimality. The [variational lattice bounds](../2026-12-21/the-collision-bound-with-a-single-logarithm.md#passing-to-the-final-polynomial) make $e^{-v}J'$ and $e^v\Gamma^\vee$ weakly stable. The first assertion follows by lifting any projected sublattice to a trial containing $M$. For the second, each orthogonal quotient of $\Gamma$ is one of $M$, of determinant at most $e^v$ per rank by testing its kernel.

For each given $`Z_x`$, the possible values of $Z$ lie in a translate of $2J$. In fact the difference of two signs is twice a difference of bits and multiplication by two is injective in both readings. Comparing the conditional distribution with Gaussian masses of parameter $\sigma$ centered at $`P_nu`$ on this translate gives

~~~math
       \mathsf H(Z\mid Z_x)
          \le\frac{\mathbb E\|Z-P_nu\|^2}{2\sigma^2}+\ln\Theta_{2J}(\sigma),
       \qquad \Theta_L(s)=\sum_{z\in L}e^{-\|z\|^2/(2s^2)} .
~~~

This follows by nonnegativity of relative entropy and maximality of the centered lattice sum by Poisson summation. Summing over cosets of $2\Gamma$ and using Poisson summation in its span,

~~~math
     \Theta_{2J}(\sigma)
         \le \Theta_{2J'}(\sigma)
             \frac{(2\pi\sigma^2)^{(d-k)/2}}{2^{d-k}\det\Gamma}
                   \Theta_{\Gamma^\vee}(1/(\pi\sigma)).
~~~

The same weakly stable estimate used in the suffix bounds the logs of the first and last factors by $O(k\ln\sigma)$ and $O(d e^{-c\sigma^2})$, respectively. Combining with (11) and (12), and using $\ln\det M=nt-vk$, gives

~~~math
        \mathsf H(Z_x)\ge\mathsf H(Z)-\mathsf H(Z\mid Z_x)
                      \ge nt-O(t^{1/128}Y+k\ell).                    \tag{13}
~~~

This holds uniformly at every prescribed center $u$. At $u=0$ it already gives the estimate without the volume term, because the sign support has size $`e^{S_n}`$ by the affine map from bits.

## Adding the input volume

Let $N=\lceil2/\kappa\rceil$. Draw $U$ uniformly on $P^G[-1/(2N),1/(2N)]^n$ modulo $J^G$. Its entropy in quotient volume satisfies

~~~math
                  \mathsf h(U)\ge\ln V_n^G-D\ln N,
~~~

since multiplication by $N$ maps that set onto the full projected cube modulo $J^G$ and has local Jacobian $N^D$. Choose a measurable lift $u$ in the small cube for each $U$. For example, choose representatives on a half-open fundamental domain, enumerate lattice translates, then select the first feasible vertex of the polytope of cube preimages. Run the preceding construction conditionally at this $u$. Thus (13) holds for $`\mathsf H(Z_x\mid U)`$.

Since $G\mid Q$, $`P^G=A P_n`$ for a contraction $A$ with orthonormal rows. The reduction of $AZ$ modulo $J^G$ is determined by $`Z_x`$. Consequently the conditional entropy of $U$ given $`Z_x`$ is bounded by the differential entropy of the Euclidean error $`A(Z-P_nu)`$. Indeed subtract the known projected reading and use that reduction modulo a lattice cannot increase differential entropy, by partition into translates of a fundamental domain. The error has a density, since on a fundamental domain its values are translations of $-U$ on pieces for fixed signs and chosen lifts. The pieces need only finitely many lattice shifts since the input and sign sets are bounded.

The second line of (11) now gives

~~~math
         \mathsf h(U\mid Z_x)\le
                    \tfrac D2\ln\left(C\sigma^2 d/D\right)
~~~

by Gaussian maximum entropy. Adding the resulting lower bound for $`\mathsf I(U;Z_x)`$ to (13) yields

~~~math
     S_n\ge nt+\ln V_n^G-
        O\left(t^{1/128}Y+D\ell+D\ln(d/D)\right).
~~~

Finally $D\ln(d/D)\ll\sqrt{Dd}\ll t^{\delta/2}Y$ by (1) and (4). Together with the zero-center estimate this proves (2), for instance with $\eta=\min(1/128,\delta/2)$.
