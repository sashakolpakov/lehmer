# All earlier entropies and the full common measure in one binary reading

For a single multiplier $y$ take the first $n$ powers beginning with one. Use either a nontorsion algebraic unit, or a nonzero residue of order at least $n$ at an odd prime $p$ of bit length $n$. In the prime case all readings are modulo $p$.

Write $S_j$ for the logarithm of the number of distinct binary readings in width $j$. For independent bits of biases in $[1/4,3/4]$, write $h_j$ for the Shannon entropy of the reading and $A_j$ for minus the logarithm of its largest atom. Use nats. When comparing widths $m\le n$ use the biases of the **last** $m$ sites for $h_m,A_m$, moving those sites to start at exponent zero. At equal biases this is just the ordinary width-$`m`$ distribution. Set $S_0=h_0=A_0=0$.

Use $s=S_n/n$ sufficiently small and $\sigma=10^6s$. In the integer kernel $\Lambda$ of evaluation in width $n$ take the greatest-rank minimizing sublattice $M$ for

~~~math
              (n-\mathop{\mathrm{rank}}M)\sigma+\ln\det M .
~~~

Here $\det$ on a lattice is Euclidean covolume in its span, with $\det0=1$. Put $`D=n-\mathop{\mathrm{rank}}M`$. Let $F$ be the primitive polynomial of positive leading coefficient generating the rational gcd of all rows of $M$, and put $H=\ln M(F)$ for its log Mahler measure. In particular $H$ counts **all** factors with their multiplicities. We have $0<H<\sigma$ and $\deg F\le D\le2\sigma n$.

**Theorem 1.** For every $0\le m\le n$ simultaneously put

~~~math
     L_m=\frac D2\ln^+\left(\frac1{\sigma(1+m/D)}\right),\qquad
             e_m=C(n-m)\sigma e^{-c/\sigma}.
~~~

Then with absolute constants,

~~~math
  \boxed{\begin{aligned}
      S_n &\ge h_m+(n-m)H+L_m-CD,
      \\ h_n &\ge h_m+(n-m)H+L_m-CD-e_m,
      \\ A_n &\ge A_m+(n-m)H+L_m-CD-e_m
                          -\frac D2\ln(1+A_m/D).
  \end{aligned}}                                                       \tag{1}
~~~

In the first line one may even use the entropy of any law on the last $m$ binary digits with covariance at most the identity, without independence. This line retains an earlier entropy with coefficient one and has **no error proportional to the width**. In particular

~~~math
      S_n\ge nH+\max_{0\le m\le n}\{h_m-mH+L_m\}-CD .
~~~

A joint consequence for one ordinary reading is given [below](#the-gain-from-many-prime-strides). The estimates do not imply a uniform positive lower bound for $H$.

The construction replaces only the last $m$ columns of a triangular matrix. A complementary minor estimate keeps the whole measure contribution outside these columns. The resulting covariance controls both the rounding error of the first $n-m$ signs and the random fluctuation of the last $m$ signs, without a loss involving $\ln n$.

## Projection and the common divisor

The [projection argument for the full small-measure constant](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#the-projection-at-a-small-fixed-threshold) works with $\sigma$ here. In brief the minimizing lattice at width $\lfloor n/2\rfloor$ is nonzero, since otherwise the [binary atom comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $ns\ge\sigma\lfloor n/2\rfloor/48$. Its translates activate every coordinate of $M$. Write $P$ for the $D$ by $n$ orthogonal projection off the minimizing span in orthonormal coordinates, and $J=P\Lambda$. Then

~~~math
        PP^*=I_D,\qquad \|Pe_i\|^2\le 2\sigma,
       \qquad \det J'\ge 1 \quad\text{for all sublattices }J'\subseteq J .
~~~

Here $`*`$ denotes transpose. Indeed the coordinate functionals on $M$ are nonzero and each rank-one orthogonal quotient has length at most $e^\sigma$ by minimality. The last estimate follows by lifting a basis and adjoining $M$. The projected kernel is a lattice by rationality. The same argument works in the native kernel, where $J$ need not have full rank.

In the prime case the common divisor assertions follow from the same projection argument with $e^{(2n-2)\sigma}<p$. In the native case $F$ contains the minimal polynomial, and orthogonalizing a basis of increasing highest indices gives each residual norm strictly larger than the Mahler measure of $F$ by Jensen. Indeed the residual is a real multiple of $F$ with integer nonzero leading coefficient in the quotient by Gauss's lemma, and cannot be a monomial. Comparison with the zero lattice gives $H<\sigma$ in both settings, hence unit end coefficients after normalization. The degree bound follows from the space of multiples and summing the coordinate estimates.

Take the [finite triangular matrix](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#the-finite-triangular-matrix-and-its-projected-determinant) with the [full gcd including repeated roots](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#a-simultaneous-degree-and-measure-bound). Namely $T$ is the lower triangular Toeplitz matrix in width $n$ of the series

~~~math
        \prod_{\beta}\frac{1-z/\beta}{1-\bar\beta z}
~~~

over all open-disk roots of $F$ with multiplicities. The cited identities give, with $`S= PTT^*P^*`$,

~~~math
 \begin{gathered}
     \det T=1,\qquad \|T\|_{\rm op}\le e^H,\qquad
     TT^*=e^{2H}I\ \text{on }\ker P,
     \\ \|(T-I)e_i\|\le\sqrt{3\sigma},\qquad
                        \|S^{-1/2}PTe_i\|\le 5\sqrt\sigma .
 \end{gathered}                                                        \tag{2}
~~~

## The covariance at an arbitrary cut

Put $l=n-m$ and write

~~~math
          P=(P_0\ \ P_1),\qquad
          T=\begin{pmatrix}T_l&0\\ B&T_m\end{pmatrix},\qquad
          Z=T\mathop{\mathrm{diag}}(I_l,T_m^{-1})
               =\begin{pmatrix}T_l&0\\ B&I_m\end{pmatrix}.
~~~

Set $`\Sigma=PZZ^*P^*`$ and

~~~math
               Q=\sigma\Sigma+(1-\sigma)P_1P_1^*.
~~~

Thus $\sigma\Sigma\preceq Q\preceq\Sigma$, $`P_1P_1^*\preceq Q`$ and $\Sigma\preceq (1+e^{2H})I_D$. Also $S\preceq e^{2H}\Sigma$ by the displayed factorization. The column bounds in (2) imply

~~~math
      \|\Sigma^{-1/2}P_1e_i\|\le 8\sqrt\sigma,\qquad
           \|\Sigma^{-1/2}P_0 T_l e_i\|\le 8\sqrt\sigma .              \tag{3}
~~~

Indeed $`\|\Sigma^{-1/2}P_1\|_{\rm op}\le1`$. The last $m$ columns of $PT$ are $P_1 T_m$, and its first $l$ columns are $P_0T_l+P_1 B$. Thus in either case the difference from the corresponding column of $PT$ after applying $\Sigma^{-1/2}$ has norm at most $\sqrt{3\sigma}$, using $T_m-I_m$ or $B$. The column of $\Sigma^{-1/2}PT$ itself has norm at most $5e^H\sqrt\sigma$.

The key determinant estimate is

~~~math
       \boxed{\displaystyle
          \tfrac12\ln\det Q\le -lH-L_m+CD .}                          \tag{4}
~~~

To prove it, take orthonormal columns $V$ spanning $\ker P$. Complementary principal minors in the orthogonal coordinates given by $`P^*,V`$ yield

~~~math
         \det\Sigma=(\det Z)^2\det\big((Z^{-1}V)^*Z^{-1}V\big).
~~~

This also follows by taking a Schur complement of $`ZZ^*`$ in those coordinates. Here $\det Z=1$ and $T^{-1}V$ has all singular values $e^{-H}$ by (2). In

~~~math
              Z^{-1}V=\mathop{\mathrm{diag}}(I_l,T_m)\,T^{-1}V
~~~

the first factor expands volume on any subspace by at most $e^{mH}$ since $`\|T_m\|_{\rm op}\le e^H`$ and it is the identity off the last $m$ coordinates. Hence $\sqrt{\det\Sigma}\le e^{-(l-D)H}$. The matrix $\Sigma^{-1/2}Q\Sigma^{-1/2}$ is at most the identity and has trace at most $\sigma D+64\sigma m$ by (3). The arithmetic-geometric mean bound on its determinant proves (4).

## Counting the support by rounding only the prefix

For the support bound use signs in place of bits, an invertible affine change in either model. Give the last $m$ signs any law whose corresponding binary digits have covariance at most the identity. These signs $b$ then have covariance at most $4I_m$.

Take $v=(v_0,v_1)$ uniform on the cube $[-1/32,1/32]^n$ conditioned on $`\|Pv\|\le\sqrt D/16`$. The conditioning event has probability at least $1/2$ by the second moment. The [section and Gaussian bounds for this cube](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#volume-left-after-taking-residues) show that $X=Pv\bmod J$ has density at most $C^D$ for Euclidean volume on a fundamental domain. Indeed the section estimate bounds the original projected density by $(16\sqrt e)^D$, and any coset meets the indicated ball in at most $7^D$ points. This works also at lower rank. The differential entropy of $X$ is therefore at least $-CD$.

Use the [triangular rounding theorem](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem) with the block matrix

~~~math
       \begin{pmatrix}
             T_l&0\\ Q^{-1/2}P_0T_l/80&I_D
       \end{pmatrix}
~~~

and inputs $(v_0,0)$. The squared off-diagonal column norm is at most $3\sigma+1/100<67/3200$ by (2), (3) and $Q\succeq\sigma\Sigma$. The first $l$ signs $a$ thus satisfy

~~~math
                   \|Q^{-1/2}P_0(a-v_0)\|\le 4080\sqrt D .
~~~

In fact the last inverse errors have absolute value at most $50$ and the last signs have absolute value one. Make the choice measurable by taking the first acceptable sign vector in a fixed ordering.

Now draw $b$ independently and let $Y$ be the full sign reading of $(a,b)$. Its discrete entropy conditional on $v$ equals $h_m$, since the suffix is multiplied by an invertible power of $y$. The class of $P_0a+P_1b$ modulo $J$ is determined by $Y$. Thus, conditional on $Y$, the variable $X$ is a translate on the quotient of the reduction of the error

~~~math
                E=P_0(v_0-a)+P_1(v_1-b).
~~~

Subtracting a fixed vector $e=-P_1\mathbb E b$, we have

~~~math
                  \mathbb E\|Q^{-1/2}(E-e)\|^2\ll D .
~~~

Indeed the prefix has the deterministic bound just proved, the second moment of the input part can grow by at most two under conditioning, and $`P_1P_1^*\preceq Q`$ controls both suffix terms.

For clarity, reduction modulo a lattice cannot increase differential entropy in Euclidean quotient volume. Splitting the density over the translates of a fundamental domain gives the entropy difference as the nonnegative conditional discrete entropy of the translate. Here all ordinary error densities exist, since there are only finitely many possible sign vectors and $Pv$ has a density. The maximum entropy bound at the indicated second moment, after the invertible map $Q^{-1/2}$, gives

~~~math
           \mathsf h(X\mid Y)\le\mathsf h(E\mid Y)
                  \le\mathsf h(E)\le\tfrac12\ln\det Q+CD .
~~~

We use $\mathsf h$ for differential entropy. It follows that $I(v;Y)\ge I(X;Y)\ge-\tfrac12\ln\det Q-CD$. Adding the conditional entropy $h_m$ and bounding the entropy of $Y$ by $S_n$ proves the first line of (1) by (4).

## A bounded smoothed density on the quotient

Return to independent binary digits. Write $U=P_0 a$ and $V'=P_1 b$ for the projections of the random prefix and suffix respectively, now with $a,b$ denoting bits. Let $N_Q$ be an independent centered Gaussian of covariance $Q$. We need that on the same quotient

~~~math
           \|\mathop{\mathrm{density}}(U+N_Q\bmod J)\|_\infty
                         \le \exp(CD+e_m).                             \tag{5}
~~~

We give the changes needed in the [smoothed periodization argument (4)–(5)](the-probability-of-completing-a-binary-tail-to-a-prescribed-residue.md#smoothing-from-a-positive-initial-covariance). Use initial covariance $\Sigma$ and the columns $w_i=P_0e_i$ in reverse order. Their leverage relative to the initial covariance plus the preceding columns is at most $67\sigma$. Indeed, in the original order,

~~~math
   w_i^*\left(\Sigma+\sum_{j>i}w_jw_j^*\right)^{-1}w_i
    =\min_c\left(\left\|\Sigma^{-1/2}
                \left(w_i+\sum_{j>i}c_jw_j\right)\right\|^2
                                        +\sum_{j>i}c_j^2\right).
~~~

This is the least-squares formula. Use the coefficients below the diagonal in column $i$ of $T_l$, then (3) and (2). The leverage can only decrease on including the current column.

Choose a power of two $t\asymp1/\sigma$ with $t\sigma$ sufficiently small. The [simultaneous prefix partition](a-finite-gram-lower-bound-for-entropy-gained-at-every-stride.md#a-partition-for-all-prefixes) after an initial block representing $\Sigma$, as in the periodization proof, gives $t$ colors. Write $U_i$ for the sum of the outer products of the first $i$ columns in reverse order and $U_{i,b}$ for the part of that sum in color $b$. We have at each prefix

~~~math
           -\eta(2\Sigma+U_i)\preceq t U_{i,b}-U_i
                                    \preceq\eta(2\Sigma+U_i)
~~~

for any sufficiently small fixed $\eta>0$, by subtracting the two relative estimates for this prefix and the initial block alone. Here and below the color index $b$ is independent of the notation for the suffix bits.

For the absolute bit Fourier bound take a fixed $0<\kappa<1$ with $`|1-p+p e^{ix}|\le\exp(-\kappa\,\mathrm{dist}(x,2\pi\mathbb Z)^2/2)`$ for $1/4\le p\le3/4$. The two changes from a scalar multiple of the initial covariance are as follows.

* The final quadratic matrix $M_b=Q+\kappa t U_{l,b}$ lies between two absolute positive multiples of the identity. Indeed $`Q+U_l\succeq P_1P_1^*+P_0P_0^*=I_D`$ while $Q\preceq\Sigma\preceq3I_D$ and $U_l\preceq I_D$. Use the partition estimate with small $\eta$.
* The comparison of successive determinant ratios still costs at most $D\ln(1/\sigma)$ because $\sigma\Sigma\preceq Q\preceq\Sigma$.

Here are details of the second assertion and the summation. For a column $w$ occurring at position $i$ of the reversed list in color $b$, put

~~~math
       r_i(L)=\kappa t\,w^*(L+\kappa t U_{i-1,b})^{-1}w
                         \qquad(L=Q,\Sigma).
~~~

The leverage bound and the partition give $r_i(\Sigma)\le C t\sigma\le1$. Also $r_i(\Sigma)\le r_i(Q)\le r_i(\Sigma)/\sigma=O(t)$. In one color the determinant lemma gives

~~~math
 \sum_{i\text{ in }b}\ln\frac{1+r_i(Q)}{1+r_i(\Sigma)}
     =\ln\frac{\det M_b}{\det(\Sigma+\kappa t U_{l,b})}
                         +\ln\frac{\det\Sigma}{\det Q}
     \le D\ln(1/\sigma).
~~~

Thus $r_i(Q)>\sqrt t$ occurs at most $O(D)$ times, and $r_i(Q)>2$ occurs at most $O(D\ln(1/\sigma))$ times in this color.

Apply Hölder to the Fourier inversion as in the cited proof. For each color, replace the nearest Gaussian in each bit factor by the sum over translates by $2\pi\mathbb Z$. Completing squares gives a Gaussian of quadratic matrix $M_b$ times the exponential of minus half the minimized quadratic. The translated Gaussian alone contributes at most $C^D$. This remains true when $J$ has smaller rank. Indeed in its span use frequencies $2\pi J^\vee$ with weight $1/\det J$ and in the orthogonal complement use Lebesgue frequencies with factor $1/(2\pi)$ per dimension. Dominate by a translated isotropic Gaussian using $M_b\succeq cI_D$. Its continuous integral is bounded by an absolute constant per dimension. In the span use Poisson summation to center and then the [stable Gaussian estimate (4)](a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-volume-bound) on $J$.

For the minimized quadratic each successive translate in the color contributes a squared deviation from a center depending only on previous translates, with coefficient $\kappa t/(1+r_i(Q))$ by the rank-one inverse formula. Sum over integer translates in reverse order. The one-dimensional Gaussian sums with coefficients $q\gg1$ are at most $1+C e^{-cq}$ uniformly in their centers. The three ranges $r_i(Q)\le2$, $2<r_i(Q)\le\sqrt t$ and $r_i(Q)>\sqrt t$ therefore cost at most

~~~math
        C\big(l_b e^{-ct}+D\ln(1/\sigma)e^{-c\sqrt t}+D\big)
~~~

on the log scale for $l_b$ columns in this color. The geometric mean over colors proves (5).

## Shannon and peak comparisons

Let $Y$ now denote the full ordinary binary reading. The class of $U+V'$ modulo $J$ is determined by $Y$. It follows by data processing that

~~~math
 \begin{aligned}
    h_n-h_m=I(a;Y)
      &\ge I(a; U+V'+N_Q\bmod J)
      \\ &=\mathsf h(U+V'+N_Q\bmod J)
                                   -\mathsf h(V'+N_Q\bmod J).
 \end{aligned}
~~~

Adding $V'$ to the smoothed prefix does not increase the supremum of its density, so the first term is at least $-CD-e_m$ by (5). The second is at most $\tfrac12\ln\det Q+CD$ by reduction and the Gaussian entropy bound since $`\mathop{\mathrm{Cov}}V'\preceq Q`$. This gives the second line of (1).

For each possible suffix reading $z$ let $p_z$ be its probability and let $\rho_z$ be the least norm of $Q^{-1/2}(v-\mathbb E V')$ over the class of its projected value $v$ modulo $J$. Since $`P_1P_1^*\preceq Q`$, every unit directional projection of $Q^{-1/2}(V'-\mathbb E V')$ has a subgaussian tail with absolute constants by Hoeffding's inequality. A half-net of the unit sphere of cardinality at most $5^D$ by volume packing gives

~~~math
          p_z\le\min(e^{-A_m},\, e^{CD-c\rho_z^2})
                \le e^{-A_m+CD}\exp(-\rho_z^2/(2t_0)),
                     \qquad t_0=C_0(1+A_m/D)
~~~

with $C_0\ge1$ absolute and sufficiently large. For the second bound take weight $D/(D+A_m)$ on the subgaussian estimate and the remaining weight on the peak.

Fix a desired full reading. Given $a$ there is at most one required suffix value. If attainable, its projected class is the class of the target minus $U$. In the last exponential replace the maximum over representatives by the sum over the class. Averaging in $a$ now gives as an upper bound for the probability of the target

~~~math
      e^{-A_m+CD}(2\pi t_0)^{D/2}\sqrt{\det Q}\,
                  \|\mathop{\mathrm{density}}(U+N_{t_0Q}\bmod J)\|_\infty .
~~~

The suffix mean only shifts the evaluation point. As $t_0\ge1$, the supremum here is no larger than in (5) by additional Gaussian convolution. Equations (4)–(5) prove the third line of (1).

## The gain from many prime strides

The next bound concerns the same **one original binary reading** as (1). The number $B$ in it can include degrees and multiplicities from extra factors of $F$. We specify the admissible choices below. Put

~~~math
       R=n/B,\qquad U=\ln(1/H),\qquad
       W_*=\min\{R,H^{-4/3}U\},\qquad
       G(B)=B\min\{R^{1/4}(\ln R)^{3/4},H^{-1/3}U\}.
~~~

**Theorem 2.** Uniformly as $s$ tends to zero, we have $R\to\infty$ and

~~~math
 \boxed{\begin{aligned}
      S_n&\ge nH+cD\ln(1/s)+cG(B),
      \\ h_n\ge A_n&\ge nH(1-Ce^{-c/H})+cD\ln(1/s)+cG(B).
 \end{aligned}}                                                        \tag{6}
~~~

Each of the following choices works with absolute constants.

1. Take $B$ to be the degree of any nontorsion irreducible factor of $F$. In the native case this includes the degree of $y$.
2. Select nontorsion roots $x$ of $F$ with integer weights $`1\le t_x\le\mathop{\mathrm{ord}}_xF`$. Take $B=\sum_x t_x^2$ if no positive powers of any two distinct selected roots have a torsion quotient.
3. With the same weights and $B$, allow arbitrary overlaps of positive powers. Write $a$ for the number of distinct absolute logarithmic heights among the selected roots and $v=\max t_x$. It suffices that each class modulo roots of unity contain at most $`W_*^{1/5}`$ selected roots and $`v^2\ln(2aW_*)\le W_*^{1/5}`$.

Use nonempty selections. For example the third option allows the full square multiplicity sum over nontorsion roots if both restrictions hold for those roots. The condition in this option is needed only for the use of the simultaneous resultant estimate, after establishing $R\to\infty$ for every selection. These estimates can be stronger than using only the minimal polynomial. They leave the fourth-root exponent unchanged in the case of one simple factor with no other nontorsion roots.

### Why all factors of the low-threshold gcd can contribute

Write $B_t(y,j)$ for the lattice minimum at threshold $t$ and width $j$ for the original multiplier. Use $B_t(F,j)$ for the analogous minimum for readings modulo the monic polynomial $F$ over the integers. Put $u=\ln\sqrt2$. The [biased comparison](the-probability-of-completing-a-binary-tail-to-a-prescribed-residue.md#the-contribution-of-the-earlier-bits) gives

~~~math
                      A_j\ge B_u(y,j)/128 .
~~~

Indeed in the mixture there the factor $(1+e^{-w/48})/2$ is at most $e^{-w/128}$ for $0\le w\le u$.

At any width $2\le j\le n$, consider the greatest-rank minimizing lattice at $\sigma$ on the first $\lfloor j/2\rfloor$ powers. If it is zero then

~~~math
                   A_j\ge \lfloor j/2\rfloor\sigma/128
                              \ge j\sigma/384 .                        \tag{7}
~~~

Otherwise the minimizer $M_j$ at width $j$ uses every coordinate and its complementary projections have squared norm at most $2\sigma$, just as at width $n$. Let $k$ be its codimension. The projection of $\mathbb Z^j$ off the minimizing span is a lattice of determinant at least $1/\det M_j$, by completing a basis of the saturation. Choose $k$ independent projected coordinate vectors and apply Hadamard. We obtain

~~~math
                      \tfrac k2\ln(1/(2\sigma))\le\ln\det M_j .
~~~

By [inclusion of minimizing lattices](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) padding takes $M_j$ into the width-$`n`$ minimizer. Thus every row of $M_j$ is divisible by $F$. Using this same lattice as a trial for the remainder reading gives

~~~math
     B_u(F,j)\le B_\sigma(y,j)+(u-\sigma)k
                  \le2 B_\sigma(y,j)\le 2B_u(y,j)\le256 A_j .          \tag{8}
~~~

The use of the small threshold in this comparison is essential for retaining the same common divisor that contributes $nH$ in (6).

### Converting the remainder costs to the earlier gain

At $j=n$ we are always in (8) and $A_n\le ns$. By the [binary atom comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), the fair negative log peak of the remainder modulo $F$ is at most $2B_u(F,n)$. The [shift extraction (10)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#returning-to-ordinary-binary-words) therefore gives a monic multiple $G$ of $F$ with nonzero constant term and

~~~math
                 \deg G+\ln T_G(\lfloor n/4\rfloor)\ll ns ,
~~~

where $T_G$ denotes the volume of consecutive coefficient shifts. Indeed the remainder kernel is saturated, since the additive group of the quotient by a monic polynomial is torsion-free, and shifting is invertible since $F$ has unit constant coefficient. These are precisely the kernel properties used in the extraction. The [quadratic multiplicity estimate (6)](../2026-12-18/a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#iteration-with-several-marked-roots) at width $\lfloor n/4\rfloor+\deg G$ gives, for every selection even before imposing its conditions,

~~~math
          B\le\sum_{x:\,F(x)=0}(\mathop{\mathrm{ord}}_x F)^2
                       \ll ns/\ln(1/s),
~~~

summing over distinct roots. Thus $R\to\infty$. Also (1) at $m=0$ gives $H\le s$ since $L_0\ge CD$ for sufficiently small $s$.

Choose a small absolute $\epsilon>0$ and set

~~~math
         m=\min\{n,\lfloor\epsilon B H^{-4/3}U\rfloor\},
                             \qquad W=m/B .
~~~

Here $`W\ge(\epsilon/2)W_*\to\infty`$. In case (8) at $j=m$, the remainder reading gives

~~~math
             A_m\gg B W^{1/4}(\ln W)^{3/4} .                           \tag{9}
~~~

Indeed apply the same extraction at width $m$ if the fair remainder peak cost is smaller than a small multiple of $m$, and otherwise the conclusion already holds. For the resulting multiple use respectively the [degree-uniform estimate (2)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md), the [propagated multiplicity estimate (1)](../2026-12-18/propagating-multiplicities-through-disjoint-groups-of-prime-strides.md), or the [simultaneous resultants estimate (1)](simultaneous-resultants-at-overlapping-prime-strides.md) with its [relaxation for torsion classes](simultaneous-resultants-at-overlapping-prime-strides.md#using-only-the-later-half-of-the-list). In the last case the ratio at the extracted width is comparable to $W$, so the stated hypotheses with exponent $1/5$ imply the hypotheses of that estimate with $K=1$ for sufficiently small $s$ after $\epsilon$ is fixed. The constant in (9) is independent of $\epsilon$.

Now $mH/(B W^{1/4}(\ln W)^{3/4})=H(W/\ln W)^{3/4}\le\epsilon^{3/4}$ for small $H$ by monotonicity. Take $\epsilon$ sufficiently small for (9) to give $A_m\ge 8mH+cG(B)$. Here we used $B W^{1/4}(\ln W)^{3/4}\gg_\epsilon G(B)$.

If instead (7) applies then $m<n$. In that case $mH\gg\epsilon G(B)$ and $A_m\ge m\sigma/384$ gives the same conclusion with another absolute $c$, since $\sigma=10^6s\ge10^6H$.

### Final comparison

In (1) use this $m$, dropping $L_m$ and using

~~~math
              \tfrac D2\ln(1+A_m/D)\le A_m/2 .
~~~

Then average with (1) at $m=0$. Since $L_0=(D/2)\ln(1/\sigma)$, we get the first line of (6) and

~~~math
           A_n\ge nH+cD\ln(1/s)+cG(B)-Cn\sigma e^{-c/\sigma}.
~~~

By the biased comparison and $ns\le 2 B_u(y,n)$, we also have $A_n\ge ns/256$. If $H\ge s/512$ the last error is $O(nH e^{-c'/H})$. Otherwise average with the direct lower bound $ns/256$, whose margin over $nH$ absorbs the error. This proves (6).
