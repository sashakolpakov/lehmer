# Removing one factor from a joint binary reading

For a monic integral polynomial $P$ of positive degree with unit constant term, put

~~~math
 S_P(n)=\ln\#\left\{\sum_{i=0}^{n-1}b_i X^i\bmod P:
                                      b_i\in\{0,1\}\right\}.
~~~

Write $`d_P=\deg P`$, $`H_P=\ln M(P)`$ and $`E_P(v)`$ for the log covolume of the first $v$ coefficient shifts of $P$ less $`vH_P`$. All covolumes are in the real spans. We allow repeated roots. If $A,B$ are coprime, the log number of pairs read at $A$ and $B$ using the **same word** is $`S_{AB}(n)`$, by divisibility over the rationals and monic division.

## The product estimate

Let $A,B$ be coprime and $`S=S_{AB}(n)=o(n)`$ along a sequence. Define $F$ as the primitive gcd with positive leading coefficient of the rows of a greatest-rank minimizing lattice at threshold $u=\ln\sqrt2$ for the kernel modulo $AB$, as specified below. Suppose

~~~math
              F=U R,\qquad A\mid U,\qquad B\mid R,
                           \qquad E_U(n)=o(S).
~~~

Use monic factors. Then

~~~math
 \boxed{\displaystyle
   S_{AB}(n)=nH_U+S_B(n)+o(S)=S_A(n)+S_B(n)+o(S).}                   \tag{1}
~~~

Only the factor on one side needs a small shift excess. In particular there is no lower bound required on $`nH_B/S_B(n)`$.

For example, let $G$ be the analogous gcd for the kernel modulo $A$ alone. Then $G\mid F$ by inclusion of the minimizing lattices. If $G=A C$ with $C$ a product of cyclotomic polynomials and $B$ has only nontorsion roots, one can take $U=G$ as soon as $`E_G(n)=o(S)`$. More generally it suffices that $G$ be coprime to $B$ and have this same small excess. Alternatively, $`E_A(n)=o(S)`$ alone allows $U=A$.

## The volume of the joint reading

Use a general modulus $P$, with $`s=S_P(n)/n\to0`$. Let $`T_j^P`$ denote the lattice of integer multiples of $P$ of degree less than $j$, in coefficient coordinates. For $`t>0`$ take a greatest-rank minimizing lattice $`M_j(t)`$ in

~~~math
 B_t(j)=\min_{M\subseteq T_j^P}
              \{(j-\mathop{\mathrm{rank}}M)t+\ln\det M\},
                    \qquad \det 0=1.
~~~

The [minimizing span argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) applies to these kernels. In particular an isometry taking one kernel into another takes its minimizing lattice into the latter one at an equal or larger threshold. Indeed any projection of the first lattice off the second span of positive rank $r$ would have determinant strictly above $e^{tr}$ by the tie rule in the second kernel, yet at most $e^{tr}$ by contracting an orthogonal quotient of the first lattice. Saturation gives inclusion. Apply this to $`T_n^{AB}\subseteq T_n^A`$ for $G\mid F$ above.

In this section $F$ denotes the gcd for $P$, and $`k=n-\mathop{\mathrm{rank}}M_n(u)`$. For any multiple $Q$ of $P$ with $`d_Q\le n`$, use the orthogonal projection $`\pi_Q`$ off the span of $`T_n^Q`$, and set

~~~math
 D_Q=\ln\det T_n^Q=(n-d_Q)H_Q+E_Q(n-d_Q),\quad
 Z_Q=\pi_Q[-1/2,1/2]^n,\quad
 J_Q(P)=\pi_Q T_n^P,\quad V_Q(P)=\mathop{\mathrm{vol}}(Z_Q\bmod J_Q(P)).
~~~

These lattices are discrete by rationality. Quotient volumes use ordinary Euclidean volume on a fundamental domain, including for a lattice of smaller rank than the ambient dimension. Packing the projected cells for the first $`d_Q`$ sites gives the [upper bound (5)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept)

~~~math
                   S_P(n)\le D_Q+\ln V_Q(P)+d_Q\ln2.               \tag{2}
~~~

Indeed those sites and the shifts of $Q$ form a unimodular basis. Cells over distinct classes are disjoint up to boundaries modulo $`J_Q(P)`$ and fit in a translate of $`2Z_Q`$.

We will use the following extension of the [projected volume formula (4)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) to general $P$, with the error measured against the full log count $`L=S_P(n)`$,

~~~math
 \begin{aligned}
    &P\mid F,\qquad d_F\le k=o(L),\qquad D_F\le B_u(n)+u k,
                         \qquad E_F(n)=O(L),
    \\ &\boxed{\displaystyle L=D_F+\ln V_F(P)+o(L).}
 \end{aligned}                                                       \tag{3}
~~~

Here are details that verify the extension. The [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $`B_u(n)\le48L`$. Thus the minimizing lattice is nonzero, $k\le48L/u$ and $P\mid F$. Orthogonalize an echelon basis in order of increasing degree. Jensen applied to each residual gives $`\ln\det M_n(u)\ge(n-k)H_F`$, since its leading coefficient is a nonzero integer and it is divisible over the reals by $F$. Hence $`H_F=o(1)`$, so the primitive integral $F$ is monic with unit constant term. The [final shifts argument](the-lattice-cost-above-the-fitted-measure.md#returning-to-the-full-shift-lattice) gives the stated bound on $`D_F`$. The shift excess is nonnegative, nondecreasing and concave from zero, since each new orthogonalization has all the previous translated tests available. All rows are multiples of $F$, so $`d_F\le k`$. Thus $`E_F(n)\le nD_F/(n-d_F)=O(L)`$.

Fix $`\epsilon>0`$. In the [short suffix proof (6)–(10)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#extracting-nearly-the-whole-cost-in-a-short-suffix) replace the error scale $X$ by $L$. The collision bound (6) on $bm$ sites with bit biases in $[1/4,3/4]$ holds unchanged. Multiplication by $X$ in $\mathbb Z[X]/(P)$ is an automorphism of a free abelian group, so the successive blocks use Haar-preserving transformations on its character torus. The Gaussian bounds there use only optimality and saturation, which holds since all the kernels have torsion-free quotient. Thus for a fixed $b=b(\epsilon)$ the entropy is at least

~~~math
           (1-\epsilon)B_\lambda(m)-C_\epsilon k_m,
             \qquad k_j=j-\mathop{\mathrm{rank}}M_j(\lambda)
~~~

for $`0<\lambda<u`$. Choose $\lambda$ sufficiently small depending on $\epsilon$.

For the first width $\ell$ with nonzero $`M_\ell(\lambda)`$ we have $(\ell-1)\lambda\le48L$ by the binary comparison and monotonicity of the counts. Thus $\ell=o(n)$. The costs $`B_\lambda(j)`$ increase weakly by intersecting a trial with the last coordinate hyperplane, since an active integer coordinate gives an orthogonal quotient of length at least one. The $`k_j`$ decrease weakly from $\ell$ on by shift inclusion. Starting at $2\ell$, among a fixed sufficiently large number of successive intervals $[m,2bm]$ with the next left endpoint equal to the preceding right endpoint, one has

~~~math
             B_\lambda(2bm)-B_\lambda(m)\le\epsilon L.
~~~

All fit for small $s$, and the total increase is at most $48L$. Both endpoints are active at $\ell$ by minimality and the shift isometries, so every site is active from $2\ell$ on. Thus the projection bound (8) of the short suffix proof gives $`k_j\le 96L/\ln(1/(2\lambda))`$ and $`k_j\le2\lambda j`$ there. Some $`bm\le q<2bm`$ satisfies $`k_q=k_{q+1}`$, and then $`M_q(\lambda)`$ consists of the fitting shifts of a primitive $Q$ of degree $`k_q`$ by the consecutive shifts argument. Jensen and comparison with the zero trial give $`H_Q\le\lambda`$, so $Q$ is monic with unit constant term. Nesting gives $F\mid Q$. By taking $\lambda$ small enough, $`d_Q=k_q\le\epsilon L`$ and $`C_\epsilon k_m\le\epsilon L`$. Also $`k\le k_q`$ by nesting and the shifts of $Q$, proving $k=o(L)$.

Conditioning on the last $q-bm$ bits gives entropy at width $q$ at least $`\ln\det T_q^Q-O(\epsilon L)`$ for all the indicated biases. Consequently the [prefix rounding and entropy estimate (11)–(13)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#keeping-the-whole-projected-input-volume) gives

~~~math
                    L\ge D_Q+\ln V_Q(P)-O(\epsilon L).
~~~

The rounding uses the normalized first column of the projection onto the fitting shifts at $q$ and its translates, with squared tail norm at most $3\lambda$. Multiplication by $X$ preserves the suffix entropy, changing signs to bits preserves equality, and the full reading determines the projection modulo $`J_Q(P)`$. These are the only properties of the reading used there. Finally [the volume comparison (15)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#passing-to-the-later-polynomial) gives

~~~math
           V_Q(P)\ge e^{D_F-D_Q-O(k+d_Q)}V_F(P).
~~~

Indeed the kernel lattice for the map onto the $F$ space is $`\pi_Q T_n^F`$ of log determinant $`D_F-D_Q`$. Each of its sublattices lifts along $`T_n^Q`$ to a trial in $`T_n^P`$, exactly as required there. This proves the lower bound of (3) by letting $\epsilon$ tend to zero. The upper bound follows from (2).

## The quotient volume after projection onto a divisor

Let $B\mid P$ and $B\mid R\mid F$. The same $k$ as in (3) suffices for the estimate

~~~math
                 \boxed{V_F(P)\ge e^{-O(k)} V_R(B).}                 \tag{4}
~~~

The projection from the $F$ space to the $R$ space takes $`Z_F`$ onto $`Z_R`$ and $`J_F(P)`$ into $`J_R(B)`$. Surjectivity on lattices is unnecessary.

To see this, every sublattice $`K\subseteq J_F(P)`$ satisfies

~~~math
                 \ln\det K\ge B_u(n)-D_F-u d_F\ge-2uk
~~~

by lifting along $`T_n^F`$ and using (3). Thus the [Gaussian lattice bound (4)](../2026-12-19/guessing-the-block-readings-from-their-total.md#a-gaussian-bound-controlled-by-a-single-threshold) with width one and a sufficiently large fixed threshold shows that a ball of radius $`\sqrt{d_F}`$ meets any translate of $`J_F(P)`$ in at most $e^{O(k)}$ points. Here the centered Gaussian sum dominates a translated one by Poisson summation, including for lower rank by first projecting the center into the span.

Write $W$ for the kernel of the projection between the two spaces. The central section in $W$ of $`\tfrac12(Z_F\cap\sqrt{d_F}\,\mathbb B)`$ has volume at least $`e^{-O(d_F)}`$ by the [bounded section estimate](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#passing-to-the-later-polynomial), with $\mathbb B$ the Euclidean unit ball. Take one representative in $`\tfrac12 Z_R`$ of each class of this half body modulo $`J_R(B)`$ and lift it into $`\tfrac12 Z_F`$. These choices may be made measurably by listing lattice translates in a fundamental domain and using the first feasible vertex in the bounded cube for each lift. Add the section to each lift. The resulting sets lie in $`Z_F`$. Distinct base representatives cannot meet modulo $`J_F(P)`$, while on each fiber the multiplicity is at most $e^{O(k)}$ by the ball estimate. Orthogonal disintegration before reduction therefore gives (4), since the base volume of the half body modulo $`J_R(B)`$ is at least $`2^{-d_R}V_R(B)`$ by dilation.

## The shift determinant with coefficient one

Return to $P=AB$ and $F=UR$ as in (1). At the common width $n$ use the [capped variational costs and pairing estimate (2)–(3)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials). In their notation, for $T=U,R,F$ write $`f_T(x)=\ln|T(e^{2\pi i x})|-H_T`$ and

~~~math
 \mathcal L_T=\max_{0\le v\le n+d_T,\ \int v=d_T}
       \left(-\int v f_T-\tfrac12\mathcal E(v)\right),
 \qquad \mathcal E(v)=\sum_{j\ge1}|\widehat v(j)|^2/j .
~~~

The widths qualify since $`d_F=o(S)=o(n)`$. The costs lie between $`E_T(n)`$ and $`E_T(n)+d_T/2`$. If $`\nu_R`$ maximizes the cost for $R$, then $`\nu_R+d_U`$ is admissible for $F$, with unchanged energy. The functions $`f_T`$ have mean zero. Therefore

~~~math
   \mathcal L_F\ge\mathcal L_R-\int\nu_R f_U
       \ge\mathcal L_R-2\sqrt{\mathcal L_R\mathcal L_U}-3\mathcal L_U .
~~~

Since $`\mathcal L_F=O(S)`$ and $`\mathcal L_U=o(S)`$, first $`\mathcal L_R=O(S)`$ and then $`E_R(n)\le E_F(n)+o(S)`$. By concavity $`E_F(n)-E_F(n-d_F)\le(d_F/n)E_F(n)=o(S)`$. Also $`d_F H_F=o(S)`$ by (3) and Jensen. It follows that

~~~math
                         D_F\ge nH_U+D_R-o(S).                        \tag{5}
~~~

Now (3), (4), (5) and (2) give

~~~math
       S\ge nH_U+D_R+\ln V_R(B)-o(S)
                            \ge nH_U+S_B(n)-o(S).
~~~

Conversely $`S\le S_A(n)+S_B(n)`$ and $`S_A(n)\le S_U(n)\le nH_U+O(d_U+E_U(n))`$ by the [recurrence zonotope bound (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width). This proves (1).

## Entropies of the two readings

Under the hypotheses of (1) take independent bits with any biases in $[1/4,3/4]$. Let $`Y_T`$ denote the remainder modulo $T$. For Shannon entropy and every Rényi entropy of order at least one, including minus the log largest atom, we have uniformly

~~~math
     \mathcal H(Y_A,Y_B)=\mathcal H(Y_A)+\mathcal H(Y_B)+o(S).          \tag{6}
~~~

In particular the mutual information is $o(S)$.

First, for a general modulus $P$ as in (3), put $`a_P(j)=-\ln\max_y\Pr(Y_P^{(j)}=y)`$ for the reading on the first $j$ sites. We claim

~~~math
                 a_P(n)\ge D_F-o(L).
~~~

To verify this use the [initial atom and Fourier argument (19)–(20)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-initial-atom-estimate) with the same $q,Q,\lambda$ as in (3). Enlarge $b$ at the outset to get the initial atom bound there. Taking absolute values before Fourier inversion on the same character torus only halves the Gaussian exponent in the collision argument. Thus $`a_P(q)\ge B_\lambda(q)-O(\epsilon L)`$, while $`a_P(q)\le L`$ by monotonicity of support size.

In the [constrained Fourier estimate (5)](../2026-12-19/the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#fourier-inversion-with-the-congruences-imposed-in-order) use zero as a lower bound for the increments $`\delta_j=B_\lambda(j)-B_\lambda(j-1)`$ after $q$. They are nonincreasing by submodularity on masks and shift invariance, and at most $\lambda$ by padding. They are positive because a translate of $Q$ ends in a one at the new site. Its distance from the span of the lattice with last coordinate zero is strictly greater than one, since equality would place the last coordinate vector in the saturated minimizing lattice. That vector has nonzero reading since $X$ is invertible modulo $P$. The rest of the estimate uses the nested lattices, saturation and the shifts of $Q$ as before. With the color parameter fixed there, the powers of two $`t_j`$ are comparable to $`1/\sqrt{\delta_j}`$. Hence the error sum of $`t_j^{-1}e^{-c t_j}`$ is bounded by $`\epsilon\sum_{j>q}\delta_j\le48\epsilon L`$ by choosing $\lambda$ small enough.

The [Gaussian insertion after (20)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#inserting-the-initial-bits-into-the-fourier-estimate) now gives

~~~math
 a_P(n)\ge a_P(q)+B_\lambda(n)-B_\lambda(q)
             -O\big(d_Q\ln(2+L/d_Q)+\epsilon L\big).
~~~

Indeed each initial reading determines its projected class modulo $`J_Q(P)`$, and conditioning on the remaining bits leaves at most one initial reading for a target. The covariance and lattice determinant identities use only the shifts of $Q$. Since $`B_\lambda(n)\ge B_u(n)-u d_Q`$ and $`d_Q\le\epsilon L`$, the claim follows from (3) by letting $\epsilon$ tend to zero.

Conversely, for any multiple $T$ of $P$ of degree at most $n$, Shannon entropy of $`Y_P`$ is at most $`D_T+O(d_T)`$. Add an independent uniform point in the projected cell of the first $`d_T`$ sites to the projected bit vector. This adds differential entropy $`-D_T`$ to the discrete entropy of that vector by disjointness. The sum has bounded covariance in operator norm by orthogonal projection, so its differential entropy is at most $`O(d_T)`$. The projected vector determines $`Y_P`$.

Apply the peak estimate to the joint modulus $AB$ and the entropy upper bound with $T=R$ to the modulus $B$. For $A$ use its log support $`nH_U+o(S)`$ from (1). By (5) the joint peak cost is at least the sum of the two individual Shannon entropies less $o(S)$. The individual peak estimates with their own fitted gcds, together with the corresponding entropy upper bounds, show that each individual peak cost also differs from its Shannon entropy by $o(S)$. Shannon subadditivity and the bounds by peak cost and Shannon entropy give (6).
