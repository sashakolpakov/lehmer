# Two blocks suffice for the loss at a single multiplier

Let $\alpha$ be a nontorsion algebraic unit. Write $S_j$ for the log number of distinct ordinary binary readings of $1,\alpha,\ldots,\alpha^{j-1}$. Suppose $s=S_n/n$ is sufficiently small. All logarithms are natural.

Use the integer kernels $\Lambda_j$ of these readings and

~~~math
       B_t(j)=\min_{M\subseteq\Lambda_j}
              ((j-\mathop{\mathrm{rank}}M)t+\ln\det M),
~~~

with Euclidean covolumes in the spans, $\det0=1$, and greatest-rank minimizers $M_j(t)$. Let $F$ be the primitive gcd with positive leading coefficient of the rows of $M_n(u)$ at $u=\ln\sqrt2$. Write

~~~math
       H=\ln M(F),\qquad f=\deg F,\qquad X=S_n-nH ,
~~~

where $M(F)$ denotes Mahler measure. Let $E_F(j)$ be the log volume of the first $j$ coefficient shifts of $F$ minus $jH$.

**Theorem.** Uniformly as $s\to0$,

~~~math
       \boxed{\displaystyle
           2S_n-S_{2n}\ \ge\ (1-o(1)) E_F(n)\ \gg\ X.}                \tag{1}
~~~

In particular $kS_n-S_{kn}\gg kX$ for **every** $k\ge2$ by using disjoint pairs. This sharpens the [block test at a fixed multiplier](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#how-one-multiplier-pays-for-the-preceding-drop), where the lower bound required sufficiently many blocks. The same conclusion applies to the counts at any reducing prime preserving the partition through the tested width.

At the minimizing pairs from that test, use $n=2^j$ and $s_j=S_n/n$. For all large $j$ with $s_j$ sufficiently small,

~~~math
       \boxed{\displaystyle
           c(s_{j-1}-s_j)
                \le s_j-\frac{S_{2n}}{2n}
                \le s_j-s_{j+1}.}                                    \tag{2}
~~~

Both readings in the middle are at the **same** minimizing multiplier of width $n$. Indeed [the lift and the shorter-width comparison](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) give $n(s_{j-1}-s_j)\ll X$ and the last inequality. This rules out a strict decrease followed by an exact plateau in that range. It leaves open the summability of the relative decreases.

The proof gives an asymptotic expression for the log support in terms of a projected cube taken modulo the remaining integer relations. It keeps that volume in both the lower and the upper estimate. A factor of two loss on the volume alone at twice the width will then suffice.

## The volume to be kept

By the [full gcd comparison](the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#passing-to-support-for-the-actual-gcd), $F$ is monic, has unit constant term and vanishes at $\alpha$. Write $`D=n-\mathop{\mathrm{rank}}M_n(u)`$. The comparison and its codimension estimate give

~~~math
       1\le f\le D,\qquad D\ln(1/s)\ll X,\qquad
           B_u(n)-nH\asymp E_F(n)\asymp X,\qquad 0\lt H\le s .            \tag{3}
~~~

For any monic integral $R$ with unit constant term vanishing at $\alpha$, of degree $d\le j$, use the following objects in width $j$.

* $T_j^R$ is the lattice of all integer multiples of $R$ fitting in width $j$, and $D_j^R=\ln\det T_j^R$.
* $P_j^R$ is orthogonal projection off its span, in orthonormal coordinates. Write $Z_j^R=P_j^R[-1/2,1/2]^j$ and $J_j^R=P_j^R\Lambda_j$.
* $V_j^R$ is the volume of $Z_j^R\bmod J_j^R$, using Lebesgue volume on a fundamental domain, also when the lattice has smaller rank.

These projections of integer groups are lattices by rationality of the subspace. We prove

~~~math
          \boxed{\displaystyle
                     S_n=D_n^F+\ln V_n^F+o(X).}                       \tag{4}
~~~

The easy side, valid at all widths, is

~~~math
                 S_j\le D_j^R+\ln V_j^R+d\ln2 .                      \tag{5}
~~~

Indeed the first $d$ coordinate vectors together with the shifts of $R$ form a unimodular basis by monicity. The first $d$ projected vectors therefore give a basis of $P_j^R\mathbb Z^j$ of covolume $e^{-D_j^R}$. Distinct readings have disjoint translates of the corresponding half-open cell modulo $J_j^R$, since their projections differ modulo $J_j^R$ and $J_j^R\subseteq P_j^R\mathbb Z^j$. Their union fits in the projection of $[0,2]^j$ modulo $J_j^R$. Dilation by two on the quotient increases the volume of a set by at most $2^d$ by its local Jacobian. This proves (5).

## Extracting nearly the whole cost in a short suffix

Fix any small $\epsilon>0$. We will use a large integer $b=b(\epsilon)$, a sufficiently small constant $\lambda=\lambda(\epsilon)>0$, then $s$ sufficiently small depending on these constants. For now abbreviate

~~~math
                B(j)=B_\lambda(j),\qquad
                k_j=j-\mathop{\mathrm{rank}}M_j(\lambda).
~~~

Here $0<\lambda<u$. The [minimizing lattice properties](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) hold for the native kernel. Padding takes each minimizer into the one at any later width and any higher or equal threshold. Saturation in the integer lattice holds by torsion freeness.

### Repeating a short interval for a collision bound

For any $m$ with $bm\le n$ the Shannon entropy of the reading on $bm$ consecutive sites, with independent bit biases anywhere in $[1/4,3/4]$, is at least

~~~math
                       (1-\epsilon) B(m)-C_\epsilon k_m .              \tag{6}
~~~

Here $b$ and $C_\epsilon$ can be chosen independent of $\lambda$.

To prove this, integrate the collision probability on the character torus of the additive group $\mathbb Z[\alpha]$ with Haar probability. At argument $z$ in turns, the squared modulus of the bit factor is bounded by

~~~math
              1-4p(1-p)\sin^2(\pi z)
                      \le\exp(-3\|z\|_{\mathbb R/\mathbb Z}^2)
~~~

for all the stated biases $p$. Split the integrand into $b$ blocks of length $m$ and use Hölder with exponent $b$. Multiplication by $\alpha^m$ preserves Haar measure on the dual by the unit condition. Thus the probability is bounded by the integral of the product over the first $m$ sites with the coefficient $3$ in this exponent replaced by $3b$. This step uses $bm$ binary sites to raise the integrand to a power, without dividing the resulting log bound by $b$.

Let $g_a$ be the discrete Gaussian probability on $\mathbb Z$ proportional to $e^{-j^2/(2a^2)}$, with $a^2=3b/(2\pi^2)$. The [Gaussian characteristic function comparison (5)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#choosing-a-sublattice-of-the-kernel) bounds the last integral above by $g_a^{\otimes m}(\Lambda_m)$.

Write $M=M_m(\lambda)$ and let $\Gamma$ be projection of $\Lambda_m$ off $M$. Use the cited [relative Gaussian estimate (4)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice). The dual $M^\vee$ has spanning projections of coordinate vectors of norm at most one, and every rank-$`r`$ sublattice has determinant at least $e^{-\lambda r}\ge2^{-r/2}$ by optimality. Hence, taking $b$ sufficiently large in terms of $\epsilon$ only and $w=1/(2\pi a)$,

~~~math
          \Theta_{M^\vee}(w)
                 \le \Theta_{\mathbb Z}(w)^{m-k_m}(\det M)^\epsilon,
              \qquad \Theta_L(w)=\sum_{v\in L}e^{-\|v\|^2/(2w^2)} .
~~~

Also $\Theta_\Gamma(a)\le e^{C_\epsilon k_m}$ since every sublattice of $\Gamma$ has determinant at least one. Slicing in cosets of $M$ and applying Poisson summation on $M$ and $\mathbb Z$ therefore gives

~~~math
 g_a^{\otimes m}(\Lambda_m)
      \le \Theta_\Gamma(a)
          \frac{(\sqrt{2\pi}a)^{-k_m}}{\det M}
                    \frac{\Theta_{M^\vee}(w)}{\Theta_{\mathbb Z}(w)^m}
      \le e^{C_\epsilon k_m}(\det M)^{-1+\epsilon}.
~~~

The negative log collision probability is a lower bound on Shannon entropy. Absorbing $k_m\lambda$ into the error proves (6).

### Choosing the two widths

Let $\ell$ be the first width with nonzero minimizer at $\lambda$. Then

~~~math
                      \lambda\ell\ll X .                               \tag{7}
~~~

Indeed $\ell\ge2$, and at width $\ell-1$ the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives Shannon entropy at least $(\ell-1)\lambda/48$ for fair bits. In the [earlier entropy support bound (1)](all-earlier-entropies-and-the-full-common-measure-in-one-binary-reading.md) use earlier length $\ell-1$ and decrease the measure term to $H$ by nesting. Its codimension error is $O(X/\ln(1/s))$ by that same bound at length zero. We have $H\le s\le\lambda/96$ eventually, proving (7). Existence of $\ell\le n$ follows from $B(n)\le48ns<n\lambda$.

The function $B(j)-jH$ is nondecreasing up to $n$. In fact, if the last coordinate of the minimizing lattice is active, intersect with the hyperplane where it is zero. Its rank-one orthogonal quotient has length at least $e^H$, since the orthogonal residual of a generator has nonzero integer leading coefficient and is divisible over the reals by $F$ by nesting into $M_n(u)$. Apply Jensen. Comparing with the shorter trial now gives an increment at least $H$. For an inactive coordinate use the dimension term $\lambda\ge H$.

For $2\ell\le j\le n$, every coordinate is active by shifts from width $\ell$ using the two endpoints. We have

~~~math
           \tfrac12 k_j\ln(1/(2\lambda))\le B(j) .                     \tag{8}
~~~

Indeed the coordinate projections off the minimizing lattice have squared norm at most $2\lambda$ by the rank-one quotient bound, and the projected coordinate lattice has determinant $1/\det M_j(\lambda)$ by saturation. Use Hadamard on any $k_j$ independent projected coordinates.

Now choose $m$ from

~~~math
               2\ell,\quad 2\ell(2b),\quad \ldots,\quad
                         2\ell(2b)^{J-1} .
~~~

Take $J$ sufficiently large in terms of $\epsilon$ only. All these lengths and their multiples by $2b$ are at most $n$ for small $s$, since by (7) even the largest tested length is $O_{\epsilon,\lambda}(X)$ and $X\le ns$. The term $jH$ is $o(X)$ on this range. The increase of $B(j)-jH$ over all intervals $[m,2bm]$ in the list sums to at most $B_u(n)-nH\ll X$ by (3). Thus some $m$ satisfies

~~~math
                B(2bm)-B(m)\le 2\epsilon X,\qquad B(2bm)\ll X ,       \tag{9}
~~~

with the last constant absolute.

The codimensions are nonincreasing after $\ell$ by shift inclusion. By (8), or by summing the coordinate projection bound, $k_{bm}\le 2\lambda bm$. Hence there exists $bm\le q<2bm$ with $k_q=k_{q+1}$. By the [consecutive shifts description](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), $M_q(\lambda)=T_q^Q$ for a primitive polynomial $Q$ of degree $d=k_q$ with nonzero endpoints. It vanishes at $\alpha$, and Jensen applied in an echelon basis gives $\ln M(Q)\le\lambda$. Thus it is monic with unit constant term after normalization. Nesting shows $F\mid Q$.

In any independent bit law of the stated biases at width $q$, conditioning on the last $q-bm$ sites leaves the entropy from (6). Consequently (6), (8) and (9) give

~~~math
               h_q\ge D_q^Q-O(\epsilon X),\qquad d\ll\epsilon X .      \tag{10}
~~~

Here $D_q^Q=B(q)-\lambda d$. We choose $\lambda$ so small that $(1+C_\epsilon)/\ln(1/(2\lambda))\le\epsilon$, and also small enough for the rounding below. The implied constant in (10) is absolute. All choices precede the smallness condition on $s$.

## Keeping the whole projected input volume

Write $P=P_n^Q$, $J=J_n^Q$, and split the columns of $P$ into the first $n-q$ and last $q$, denoted $P_0,P_1$. We claim

~~~math
             S_n\ge h_{\min}+D_n^Q-D_q^Q+\ln V_n^Q-Cd ,               \tag{11}
~~~

where $h_{\min}$ is the infimum of suffix entropies in (10). The use of varying biases is helpful here. It allows input representatives of the entire projected cube, including those whose last coordinates have large projected norm.

Take $X_0$ uniform on the projection of $[-1/32,1/32]^n$ modulo $J$. Its differential entropy is at least $\ln V_n^Q-d\ln16$ by dilation by $16$. For each $X_0$ choose a measurable representative $v=(v_0,v_1)$ in this small cube. For example, on a fundamental domain list the possible lattice translates in a fixed order, then use the first feasible vertex in the finite list of basic solutions of the linear fiber constraints in the cube.

Put $P'=P_q^Q$. The last columns satisfy

~~~math
                 P_1=R P',\qquad
                  |\det R|=e^{D_q^Q-D_n^Q} .                          \tag{12}
~~~

Indeed the suffix map annihilates the fitting shifts of $Q$ there, and the last $d$ coordinate vectors along with the shifts form a unimodular basis at both widths by the unit constant term. Taking the ratio of their projected volumes gives (12).

For the prefix use the [early relation construction](one-early-relation-and-the-entire-determinant-increase-at-all-later-widths.md#keeping-the-earlier-normalized-rows). Form $n-q$ columns by translating, to start at sites $1,\ldots,n-q$, the projection of $e_1$ onto the span of $T_q^Q$ divided by its first coordinate, in one-based indices. Each column has first nonzero coordinate one and squared norm below this coordinate at most $2\lambda/(1-2\lambda)\le3\lambda$ by the active projection bound. Each column is annihilated by $P$. Write their matrix as $\binom{C_0}{B_1}$ with $C_0$ square lower triangular. In particular

~~~math
                     P_0 C_0=-R P'B_1 .
~~~

Apply the [triangular rounding theorem](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#the-matrix-rounding-theorem) to $(v_0,0)$ with

~~~math
          \begin{pmatrix}
                 C_0&0
                 \\ P' B_1&I_d
          \end{pmatrix}.
~~~

The squared norm below the diagonal in each column is at most $3\lambda<67/3200$ since projection contracts. Thus we may choose prefix signs $a$ with $v_0-a=C_0w$ and $`\|P'B_1 w\|_\infty\le51`$ by the auxiliary inverse-error bound of $50$ and the auxiliary signs. Use the first feasible sign choice in a fixed order. We have

~~~math
                 \|R^{-1}P_0(v_0-a)\|\le51\sqrt d .
~~~

Conditional on $X_0$ draw the last $q$ signs $a'$ independently with means $v_1$. Let $Y$ be the reading of $(a,a')$. Its support is bounded by $e^{S_n}$ by the affine change between signs and bits, and its conditional entropy is at least $h_{\min}$ since the corresponding bit biases lie in $[1/4,3/4]$.

The projected signs modulo $J$ are determined by $Y$, and the projection error

~~~math
                  U=P_0(v_0-a)+P_1(v_1-a')
~~~

satisfies $`\mathbb E\|R^{-1}U\|^2\le(51^2+1)d`$ by (12) and conditional centering. Its differential entropy is at most $\ln|\det R|+Cd$ by the Gaussian maximum entropy bound. Densities exist since the original projected inputs have density on a fundamental domain and these lifts and shifts are piecewise translations, with only finitely many shifts needed on the compact support. Conditional on $Y$, $X_0$ is the reduction of $U$ plus a known translation. Reduction cannot increase differential entropy in Euclidean quotient volume, by partition into translates of a fundamental domain. Hence

~~~math
            \mathsf h(X_0\mid Y)\le\mathsf h(U\mid Y)
                          \le\mathsf h(U)\le \ln|\det R|+Cd .
~~~

Adding $I(X_0;Y)$ to the conditional discrete entropy of $Y$ proves (11). With (10) this gives

~~~math
                    S_n\ge D_n^Q+\ln V_n^Q-O(\epsilon X).             \tag{13}
~~~

## Passing to the later polynomial

We use two elementary volume estimates. First,

~~~math
                   D_n^F\le B_u(n)+uD .                               \tag{14}
~~~

Indeed, as in the [proof for the full gcd](the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#passing-to-support-for-the-actual-gcd), adjoining shifts of $M_n(u)$ up to some $i\le D$ gives a lattice whose saturation consists of the fitting multiples of $F$ in width $n+i$, with log determinant at most $B_u(n)+uD$. Decreasing the width cannot increase the determinant, by orthogonalizing shifts and Jensen.

Second, the body $`Z_j^R\cap\sqrt d\,\mathbb B_d`$ has volume at least $e^{-Cd}$ for the Euclidean unit ball $\mathbb B_d$. Indeed the projection of uniform input in the unit cube has second moment $d/12$ and density at most $e^{d/2}$ by the [cube section bound](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#volume-left-after-taking-residues). Every central section of this body also has volume at least $e^{-Cd}$ in its own dimension. Its projection to the complementary dimension $a$ has volume at most $(C\sqrt{d/a})^a\le e^{Cd}$ if $a>0$. By integration some parallel section has volume at least $e^{-Cd}$. Subtract a fixed point of this section and halve, using symmetry and convexity.

Identify the projected spaces with the corresponding subspaces of $\mathbb R^n$. Since $F\mid Q$, the $f$-dimensional space for $F$ lies inside the $d$-dimensional one for $Q$. Projecting onto the former takes $Z_n^Q$ onto $Z_n^F$ and $J_n^Q$ onto $J_n^F$. Write $W$ for its kernel in the $d$-dimensional space and

~~~math
               K=W\cap J_n^Q=P_n^Q T_n^F,\qquad
                     \ln\det K=D_n^F-D_n^Q .
~~~

Indeed an integer relation projecting to zero for $F$ is an integer multiple of $F$ by monic division. The determinant identity follows by projection off $T_n^Q$.

For any sublattice $L\subseteq K$, lift a basis along $T_n^Q$ to get a trial at $u$. Then

~~~math
         \ln\det L\ge B_u(n)-D_n^Q-ud
                    \ge \ln\det K-u(D+d).
~~~

Thus any coset of $K$ meets a ball of radius $\sqrt d$ in at most $e^{C(d+D)}/\det K$ points. To check this, apply the [projected lattice Gaussian bound (4)](guessing-the-block-readings-from-their-total.md#a-gaussian-bound-controlled-by-a-single-threshold) at fixed sufficiently large threshold and Gaussian width one. Its maximum over sublattices is at most $C(d+D)-\ln\det K$ by the last display. Center translated Gaussians by Poisson summation and pay $e^{d/2}$ to count the ball.

For every point of $\tfrac12 Z_n^F\bmod J_n^F$, choose a lift in $\tfrac12 Z_n^Q$. One can add to it the entire central section of $`\tfrac12(Z_n^Q\cap\sqrt d\,\mathbb B_d)`$ in $W$ while remaining in $Z_n^Q$. This section has volume at least $e^{-Cd}$, hence volume at least $e^{-C(d+D)}\det K$ modulo $K$ by the multiplicity bound. Integrate in the fibers. Euclidean quotient volumes disintegrate as these fiber volumes times base volume, as one sees by choosing a fundamental domain for $J_n^F$, lifting its lattice basis and then reducing in $W$ modulo $K$. We obtain

~~~math
               V_n^Q\ge e^{-C(d+D)}(\det K)\,V_n^F .                  \tag{15}
~~~

Here we used dilation by two to pass from the half cube to the full one in the base. In view of (3), (10), (13) and the determinant of $K$ this proves the lower bound of (4), since $\epsilon$ was arbitrary. The upper bound follows from (5).

## Doubling the width

We need just the following one-sided volume comparison,

~~~math
                        V_{2n}^F\le e^{CD}(V_n^F)^2 .                 \tag{16}
~~~

Lift any sublattice $L\subseteq J_n^F$ along $T_n^F$ as above. By (14),

~~~math
                  \ln\det L\ge B_u(n)-D_n^F-uf\ge-2uD .
~~~

The same Gaussian argument bounds the number of points of any coset in a ball of radius $\sqrt f$ by $e^{CD}$. Thus the body

~~~math
                       B=Z_n^F\cap\sqrt f\,\mathbb B_f
~~~

has image of volume at least $e^{-CD}$ modulo $J_n^F$. Cover $Z_n^F$ on this quotient by translates of $2B$ with at most $e^{CD}V_n^F$ centers. Indeed take disjoint translates of $B$ centered in the image of $Z_n^F$ until no further translate is disjoint. They all lie in the image of $2Z_n^F$ of volume at most $2^f V_n^F$. Intersecting translates give the asserted cover.

The two halves of $P_{2n}^F$ are $R_iP_n^F$ with $i=0,1$. This holds since each half annihilates the local shifts. Both $R_i$ are contractions by $`R_0R_0^*+R_1R_1^*=I`$, and $R_iJ_n^F\subseteq J_{2n}^F$ by padding relations. Apply both maps to the preceding cover and add. Each pair of sets gives a translate in the quotient of a subset of the Euclidean ball of radius $4\sqrt f$, of volume at most $e^{Cf}$. This proves (16).

Finally,

~~~math
             E_F(2n-f)-E_F(n-f)=o(X) .
~~~

Indeed the [angular width estimate (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) bounds this difference by $O(f+(E_F(n)+f)/\ln(n/f))$. Use the first inequality there for the difference of the two maxima, each within $f/2$ of the corresponding excess, with the energy bounded by twice the earlier maximum. By (3) both terms are $o(X)$.

Apply (4), (5) and (16), recalling $D_j^F=(j-f)H+E_F(j-f)$. Then

~~~math
 \begin{aligned}
        2S_n-S_{2n}
             &\ge 2D_n^F-D_{2n}^F-o(X)
             \\ &=2E_F(n-f)-E_F(2n-f)-fH-o(X)
             \\ &= E_F(n)-o(X) .
 \end{aligned}
~~~

Together with (3) this gives (1).

## A single intersection for ordinary blocks

In the notation of the [worst overlap comparison (10)–(12)](guessing-the-block-readings-from-their-total.md#the-worst-overlap-and-one-count-at-zero), (1) now gives $kX\ll kS_n-S_{kn}$ for all $k\ge2$. Thus that comparison holds throughout this range, in particular at $k=2$. For $A$ the set of readings of width $n$ this says

~~~math
       \boxed{\displaystyle
          2S_n-S_{2n}\asymp
                  \ln |(A-A)\cap\alpha^n(A-A)| .}                      \tag{17}
~~~

Indeed the signed return count $Z_2$ there is exactly the intersection size by symmetry and invertibility of multiplication by $\alpha^n$. At a reducing prime preserving the binary partition through $2n$, the same argument works directly for the modular intersection by the triple-sum bound in that proof. It requires no lifting of arbitrary collisions of signed words.

## The full coefficient for the peak and Shannon entropy

Let $A_n$ denote minus the log largest atom and $h_n$ the Shannon entropy of the ordinary width-$`n`$ reading with independent bits of any biases in $[1/4,3/4]$. Under the assumptions at the start of this note we have uniformly as $s\to0$, with absolute $C,c>0$,

~~~math
 \boxed{\displaystyle
         B_u(n)-o(X)-CnH e^{-c/H}\le A_n\le h_n
                                           \le B_u(n)+o(X).}          \tag{18}
~~~

Here $B_u(n)=nH+E_F(n)+o(X)$. Thus the coefficient of the entire shift volume excess in the lower bound is one up to a vanishing relative error. The width-dependent exponential correction is still present. The entropy conclusions also transfer to any prime preserving the width-$`n`$ partition.

For the upper bound project the bits by $P_n^F$. This discrete vector determines the reading. Add an independent uniform vector on the half-open cell from (5). It contributes differential entropy $-D_n^F$ because the translates are disjoint. Both the projected bits and the projected uniform input defining this cell have covariance at most the identity. The Gaussian entropy bound therefore gives $h_n\le D_n^F+Cf$. Since $T_n^F$ is an admissible trial, (14) yields $D_n^F=B_u(n)+O(D)$. The angular comparison used for (1) gives $B_u(n)=nH+E_F(n)+o(X)$.

### Retaining the initial atom estimate

In (6) the same bound holds for minus the log largest atom after increasing $b$ if necessary. Indeed Fourier inversion bounds the atom by the integral of absolute characteristic functions, so use $3/2$ in place of $3$ in the exponential and choose $b$ to make the resulting $a$ sufficiently large. Adding the remaining independent digits can only decrease the peak. Thus with all the choices through (10), taking $q$ sites now at the **start** of the word, we have

~~~math
                B(q)-C\epsilon X\le A_q\le C X .                     \tag{19}
~~~

For the lower bound use (10) with peak cost and $\lambda d\ll\epsilon X$. For the upper bound use $A_q\le S_q\le2B_u(q)\le2(B(q)+ud)$ by binary comparison and the trial $M_q(\lambda)$, then (9). We can decrease $\lambda$ further as a function of $\epsilon$ in the following argument. All choices precede the smallness condition on $s$.

### Inserting the initial bits into the Fourier estimate

Use $P=P_n^Q$ and $J=J_n^Q$. Let $P_{\rm in}$ be the first $q$ columns of $P$, and put

~~~math
          G=P_{\rm in}P_{\rm in}^*,\qquad
          \Gamma=P M_n(\lambda).
~~~

Let $U$ be the contribution of the first $q$ bits to the projection by $P$, and $Z$ that of all later bits. Denote by $N_C$ an independent centered Gaussian of positive definite covariance $C$. The [constrained Fourier estimate (5)](the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#fourier-inversion-with-the-congruences-imposed-in-order) and [error estimate following (6)](the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#from-the-smoothed-density-to-the-entire-lattice-excess) give

~~~math
   \ln\|\mathop{\mathrm{density}}(Z+N_G\bmod J)\|_\infty
              \le-\ln\det\Gamma+Cd+C\epsilon X+CnH e^{-c/H}.          \tag{20}
~~~

To check applicability, take the starting width $q$ in place of $m$ there. The proof from the shrinking spaces through that estimate uses just $M_q(\lambda)=T_q^Q$, the nesting of all later minimizers with the fitting shifts of $Q$, and the bound $H\le\delta_j=B(j)-B(j-1)\le\lambda$ with nonincreasing increments. The last property follows by submodularity on masks and the relative monotonicity proved above. The sum of $\delta_j-H$ for $j>q$ is at most $B_u(n)-nH\ll X$. In the cited error estimate the coefficient on this sum can be made $\epsilon$ by taking $\lambda$ sufficiently small, since the color parameter there is fixed first. The constants in $CnH e^{-c/H}$ are independent of $\epsilon$.

For each possible reading $z$ on the first $q$ sites let $p_z$ be its probability. Its projected value is determined modulo $J$. Write $\rho_z$ for the least norm of $G^{-1/2}(v-\mathbb E U)$ over that class of representatives $v$. By the [projected atom estimate](all-earlier-entropies-and-the-full-common-measure-in-one-binary-reading.md#shannon-and-peak-comparisons),

~~~math
             p_z\le e^{-A_q+Cd}\exp(-\rho_z^2/(2r)),
                       \qquad r=C_0(1+A_q/d)\ge1 .
~~~

Indeed $G^{-1/2}P_{\rm in}$ has orthonormal rows, so the whitened centered random vector has subgaussian directional tails by Hoeffding. A half-net of size at most $5^d$ gives $p_z\le e^{Cd-c\rho_z^2}$. Interpolate with $p_z\le e^{-A_q}$, putting weight $d/(d+A_q)$ on the subgaussian bound.

Given the later bits there is at most one initial reading needed for a fixed target. Its projected class must equal the target class minus $Z$. Replace the maximum Gaussian over representatives by the sum over that class, then average over the later bits. This bounds the target probability by

~~~math
     e^{-A_q+Cd}(2\pi r)^{d/2}\sqrt{\det G}\,
                       \|\mathop{\mathrm{density}}(Z+N_{rG}\bmod J)\|_\infty .
~~~

The supremum is at most the one in (20) by additional convolution. The determinant identities are

~~~math
             \sqrt{\det G}=e^{D_q^Q-D_n^Q},\qquad
                     \det\Gamma=(\det M_n(\lambda))e^{-D_n^Q}.
~~~

Use the first $d$ coordinate vectors as in (12) and project $M_n(\lambda)$ off $T_n^Q$. As $k_n\le d$, (20) yields

~~~math
     A_n\ge A_q+B(n)-B(q)-C d\ln(2+A_q/d)
                              -C\epsilon X-CnH e^{-c/H}.
~~~

Use (19), $d\ll\epsilon X$ and $B(n)\ge B_u(n)-ud$. The total loss besides the exponential correction is $O(\epsilon\ln(2/\epsilon)X)$. This proves (18) by letting $\epsilon$ be arbitrarily small.

## Retaining the full support excess at every later width

The volume formula gives a stronger version of (1),

~~~math
 \boxed{\displaystyle
      k S_n-S_{kn}\ \ge\ (1-o(1))(k-1)X
                      \qquad\text{uniformly over all integers }k\ge2 .}       \tag{21}
~~~

First, ordinary volume controls **relative** volume after taking residues. For any $m\ge n$ write $Z_j=Z_j^F$, $V_j=V_j^F$, $J_j=J_j^F$. We claim

~~~math
             \frac{V_m}{V_n}
                        \le 4^f\frac{\mathop{\mathrm{vol}} Z_m}
                                      {\mathop{\mathrm{vol}} Z_n}.        \tag{22}
~~~

The first $n$ columns of $P_m^F$ are $R P_n^F$ with $R$ invertible, by the same basis argument as in (12) using the first coordinates. Then $RZ_n\subseteq Z_m$ and $RJ_n\subseteq J_m$. A maximal family of translates of $RZ_n$ with disjoint interiors and centers in $Z_m$ lies in $2Z_m$. Thus the number is at most $`2^f\mathop{\mathrm{vol}}Z_m/(|\det R|\mathop{\mathrm{vol}}Z_n)`$. Doubling these translates about their centers covers $Z_m$ by symmetry and convexity. Modulo $J_m$ each enlarged translate has volume at most $2^f|\det R|V_n$ by the map of quotients induced by $2R$. This proves (22).

For a root $z$ of $F$ put $r_z=|\ln|z||$ and set

~~~math
       U_j=\frac12\sum_z\ln^+\left(\frac{\min(j,1/r_z)}{f}\right),
~~~

counting multiplicities, with $1/0=\infty$. The ordinary volumes satisfy

~~~math
        U_j-C f\le\ln\mathop{\mathrm{vol}}Z_j
             \le U_j+C f\big(1+H+\ln(1+E_F(j-f)/f)\big).             \tag{23}
~~~

The upper bound is the [recurrence volume estimate (7)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space). For the lower bound use the [projection volume argument for (10)](one-early-relation-and-the-entire-determinant-increase-at-all-later-widths.md#integrating-over-the-roots-that-are-close-enough). Explicitly the log volume is at least $\tfrac12\sum_i l_i\ln(1/l_i)$ by its maximal minor expansion, where $l_i$ are diagonal entries of the projection. For distinct roots the cited integration of diagonal bounds gives at least $U_j-Cf$. This part uses only the power space and applies to any distinct nonzero conjugation-invariant nodes. Multiple roots follow by approximation preserving conjugation. For fixed $j,f$ the projection varies continuously since the complementary space is spanned by the fitting shifts of the monic polynomial, of constant rank throughout the approximation. The maximal minors give continuous volume, and $U_j$ is continuous as well.

Using (22)–(23) and $U_m-U_n\le(f/2)\ln(m/n)$ gives

~~~math
         \ln V_m-\ln V_n
            \le C f\big(1+\ln(m/n)+\ln(1+E_F(m-f)/f)\big).
~~~

By the same [angular width estimate (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) as above,

~~~math
          E_F(m-f)-E_F(n-f)
              \ll f+(E_F(n)+f)\frac{1+\ln(m/n)}{\ln(n/f)}.
~~~

Since $f=o(X)$ and $E_F(n)\asymp X$, both differences are bounded above by $o(X)(1+\ln(m/n))$ uniformly in $m$. For the volume term use $E_F(m-f)\ll X(1+\ln(m/n))$ and $f\ln(1+X/f)=o(X)$. Hence (4) and (5) give

~~~math
               S_m-mH\le X+o(X)(1+\ln(m/n)) \qquad (m\ge n).          \tag{24}
~~~

At $m=kn$ this proves (21) since $(1+\ln k)/(k-1)$ is bounded throughout the indicated range.

### The coefficient one for all the overlaps

For each integer $a\ge1$ let $aA$ denote the sum of $a$ copies of $A$. Then

~~~math
           \ln|aA|\le S_n+o(X)+f\ln(a+1).                              \tag{25}
~~~

Indeed in (5) replacing the bits by digits in $[0,a]\cap\mathbb Z$ gives the dilation $a+1$ in place of two. Use (4). In particular $\ln|A-A+A|=S_n+o(X)$ since $-A$ is a translate of $A$.

Write $L_k=kS_n-S_{kn}$. The [worst overlap comparison and injection (10)–(11)](guessing-the-block-readings-from-their-total.md#the-worst-overlap-and-one-count-at-zero) now read

~~~math
        L_k\le\mathsf H((V_i)_i\mid Y)\le\ln\mathbb E N_Y
                 \le\ln\max_y N_y\le\ln Z_k\le L_k+o(kX)
                                    =(1+o(1))L_k .                    \tag{26}
~~~

Here $V_i$ denote the independent uniform block readings in that comparison, $Y$ their shifted total, $N_y$ the number of tuples giving $y$, and $Z_k$ the number of tuples from $A-A$ giving shifted total zero. In (26) these symbols refer to random variables and counts, independently of the volumes and bodies in (22)–(24). The last equality uses (21). Everything is uniform in $k\ge2$. At a prime preserving the binary partition through $kn$, (25) remains an upper bound by reduction. Thus (26) holds there as well. In particular the two sides of (17) have ratio tending to **one**.
