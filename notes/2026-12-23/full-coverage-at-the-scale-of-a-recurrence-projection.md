# Full coverage at the scale of a recurrence projection

## Bounds at the original bit length

For an $n$-bit prime $p$ and a multiplier $x$ of order at least $n$ modulo $p$, put

~~~math
       A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad S=\ln|A|,\qquad s=S/n,
       \qquad b=\min\{j\ge1:jA=\mathbb F_p\} .
~~~

Here $jA$ is a sum of $j$ copies. Use the [original binary optimizer and finite list](the-recurrences-controlling-all-digit-counts-and-coverage-at-one-prime.md#two-quantities-from-the-same-finite-list) at this input. In particular $G$ is the primitive gcd of the rows of the greatest-rank ordinary optimizer at $u=\ln\sqrt2$ in width $n$. For any monic integral $F$ of positive degree $f$ let $`Y_F`$ have the first $n$ powers of $T$ modulo $F$ as columns in the power basis, and use

~~~math
         K=[-1/2,1/2]^n,\qquad Z_F(n)=\mathrm{vol}_f(Y_F K),
         \qquad Q=\max_{F\mid G,\ F(x)=0\bmod p}
                           \left(\frac{p}{Z_F(n)}\right)^{1/f} .
~~~

The maximum uses monic divisors. Let $`h_n`$ be the minimum positive log Mahler measure of an algebraic unit of degree at most $n$.

**Theorem.** For sufficiently small $s$, uniformly in the input,

~~~math
   \boxed{\displaystyle Q-1\le b\ll
          Q\left(1+\ln\left(1+\frac{\ln n}{\ln Q}\right)\right).}    \tag{1}
~~~

For any fixed $`0<\epsilon<1`$, taking $s$ sufficiently small depending on $\epsilon$, we have

~~~math
   \boxed{\displaystyle
       b\asymp_\epsilon Q\qquad\text{if } Q\ge n^\epsilon
                   \quad\text{or}\quad s\le(2-\epsilon)h_n .}         \tag{2}
~~~

The second condition puts no lower bound on the growth of $Q$ beyond the ordinary determinant estimates. The argument uses the shift on a recurrence space to keep each successive covering problem inside another recurrence space. This allows a lower cutoff on the dimensions appearing in the covering proof.

Write $P=\ln p$, let $`\Lambda_v`$ be the integer relation lattice at $x$ on $v$ sites and put $`\Lambda=\Lambda_n`$. Let $q$ be the maximum of $`(\det\pi\Lambda/\mathrm{vol}_r(\pi K))^{1/r}`$ over rational quotients of positive dimension $r$. By [the volume obstruction (9)–(10)](the-recurrences-controlling-all-digit-counts-and-coverage-at-one-prime.md#from-a-price-to-a-covering-obstruction),

~~~math
      Q\le q\ll Q,\qquad \ln Q\gg n/\mathrm{codim}(M),
      \qquad \ln Z_B(n)\ge P-(\deg B)\ln q                            \tag{3}
~~~

for **any** monic integral $B$ of degree at most $n$ with $B(x)=0\bmod p$. Here $M$ is the ordinary optimizer defining $G$. The last bound follows by using $`Y_B`$ as a quotient map. Its first columns form the identity and $`Y_B\Lambda`$ has index $p$ in $\mathbb Z^{\deg B}$ by evaluation at $x$. In particular the divisors used later need not divide $G$. We have $\ln Q\to\infty$ as $s\to0$.

## Starting on a full recurrence space

At each width $v\le n$ take the greatest-rank minimizer $`M_v`$ of

~~~math
            B_v=\min_{R\subseteq\Lambda_v}
               \{\ln\det R+u(v-\mathrm{rank}\,R)\},
~~~

where the determinant of a lattice is its covolume in its span. The [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $`B_n\le48S`$. The [fair-bit estimate (2)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers) sharpens this to $`B_n\le(1+o(1))S`$ as $s\to0$, since the negative log peak is at most $S$. Intersecting a trial with an initial block gives $`B_v\le B_n`$. Indeed project the lattice onto the other coordinates, using nonnegativity of its log covolume and codimension there.

In the last half of the widths each optimizer is nonzero, since its codimension is $O(S)=o(n)$. It is primitive in the ambient integer lattice, since it is saturated in $`\Lambda_v`$ by optimality and a further index would be $p$, impossible by $`B_v<P`$. The [consecutive-width argument](../2026-12-20/an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#the-last-pair-of-equal-codimensions) applies. Indeed by [ordinary shift inclusion](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) both translates are in the next optimizer, and both endpoints are active by uniqueness under shifts. Thus the codimensions are positive and nonincreasing. At the last equal pair $w,w+1$ through $n$, with common codimension $d$, we get

~~~math
       n-w\le d=O(S),\qquad M_w=\mathcal T_D(w),
       \qquad D(x)=0\bmod p,
~~~

where $`\mathcal T_D(v)`$ denotes all integral multiples of the primitive degree-$`d`$ polynomial $D$ fitting in $v$ coefficient sites. Its end coefficients are nonzero. The rational span description gives the equality of lattices by primitivity and Gauss's lemma. By Jensen on the orthogonalized shifts, each contributing at least $M(D)$ to the covolume,

~~~math
     H_D:=\ln M(D)\le B_n/(w-d)\le(1+o(1))s .                         \tag{4}
~~~

Thus both end coefficients have modulus one and we take $D$ monic. Call any monic divisor of $D$ vanishing at $x$ modulo $p$ marked.

There is a relation in the real span of $`M_w`$ with last coordinate one and earlier coordinates of squared norm at most one. In fact every rank-$`a`$ sublattice of $`M_w^\vee`$ has determinant at least $e^{-ua}$. For a primitive such sublattice, project $`M_w`$ onto its span, obtaining its dual there, and compare the kernel with $`M_w`$ in the minimum. Saturating gives the general case. In particular the projection of the last coordinate vector onto the span of $`M_w`$ has length at least $e^{-u}$ since it is nonzero and belongs to the dual. Normalizing its last entry to one proves the assertion. The first coordinate has the same property.

The dual determinant bound persists for $`\mathcal T_D(n)`$. Each new fitting shift enlarges the rank by one with orthogonal quotient length at most $\sqrt2=e^u$, by translating the last-coordinate relation just obtained. Indeed the new top shift has last coordinate one and the difference is in the span of the earlier shifts. For a sublattice of the enlarged dual project onto the old span. The image lies in the old dual and the kernel is contained in the rank-one dual of the orthogonal quotient. The two covolumes multiply, giving the assertion by induction.

We use the [central section covering estimate (5)](one-metric-for-all-alphabets-and-all-images.md#the-lattice-minimum-in-this-metric). For a centered zonotope in Lewis coordinates, a lattice in a subspace whose dual has all rank-$`a`$ sublattices of determinant at least $e^{-ta}$ covers its span with an $O(e^t)$ dilation of the corresponding central section. In particular the cube $K$ is already in these coordinates. The lattice $`\mathcal T_D(n)`$ therefore covers its span with an $O(1)$ dilation of the section of $K$.

For a marked $F\mid D$ write $`\mu_F`$ for the covering radius of $`Y_F\Lambda`$ with respect to $`Y_FK`$. Lifting a covering in the image of $`Y_D`$ and correcting in its real kernel gives

~~~math
                 \mu(\Lambda,K)\le\mu_D+O(1).                        \tag{5}
~~~

We will reduce the dimension in $`\mu_D`$ while keeping a marked polynomial at every stage.

## Lewis coordinates and the cost of shifting a subspace

Fix a marked $F\mid D$, write $f=\deg F$, and put $`V_F=\mathrm{rowspan}_{\mathbb Q}(Y_F)`$. This is the space of recurrence sequences satisfying $F$ on $n$ sites. They extend uniquely to all integer positions by the two unit ends. The forward shift $T$ acts on the initial values by an integral automorphism. It preserves the lattice of integral sequences, including under its inverse.

Let $`y_i`$ be the column of power $i$ modulo $F$, including $i=n$. Use [Lewis normalization](one-metric-for-all-alphabets-and-all-images.md#the-common-metric) for the columns $`0\le i<n`$. Thus with the positive weights $`w_i`$,

~~~math
     \Omega=\sum_{i=0}^{n-1}y_i y_i^{\mathsf T}/w_i,\qquad
     w_i=\sqrt{y_i^{\mathsf T} \Omega^{-1}y_i},\qquad
     0\lt w_i\le1,\quad \sum_i w_i=f .
~~~

The weights minimize the log determinant of this sum plus the sum of the weights. This follows from the normalization at fixed sum $f$ by a common rescaling. They are unique since in log weights the log determinant is convex by Cauchy–Binet and the sum of weights is strictly convex. Thus a simultaneous invertible transformation of all columns preserves the weights.

For a rational subspace $`U\subseteq V_F`$ with a matrix $X$ of lattice basis rows of $U\cap\mathbb Z^n$, put

~~~math
       h_w(U)=\tfrac12\ln\det(X\,\mathrm{diag}(1/w_i)X^{\mathsf T}),
                   \qquad h_w(0)=0 .
~~~

This is nonnegative by integrality and $`w_i\le1`$. We claim

~~~math
              h_w(TU)\le h_w(U)+c_0,\qquad c_0=(1+\ln2)/2 .          \tag{6}
~~~

Consider the column lists $[0,n)$ and $[1,n+1)$ with their own Lewis matrices $`A_0,A_1`$. The second weights are exactly the first ones translated by one, because the columns are transformed by multiplication by $T$ modulo $F$. Use $`A_*`$ for the Lewis matrix of the common list $[1,n)$, which still spans. For $i=0,1$ we have

~~~math
             A_i\succeq A_*,\qquad
             \ln(\det A_i/\det A_*)\le1+\ln2 .                       \tag{7}
~~~

For the first assertion let $\rho$ be the least relative eigenvalue, so $`A_i\succeq\rho A_*`$. Each common column has new weight at most $1/\sqrt\rho$ times its weight on the common list. Substitution gives $`A_i\succeq\sqrt\rho A_*`$ and hence $\rho\ge1$.

For the second assertion the added end column is a linear combination of the common ones with squared coefficient norm at most one. This follows from the endpoint relations at $`M_w`$ since $F\mid D$ and they can be shifted inside either length-$`n`$ interval. The squared norm of the added column in $`A_*^{-1}`$ is at most one since the old weights are at most one. Test the old weights with weight one on the new column. The determinant increases by a factor at most two and the sum of weights by one. At both optima the weights sum to $f$, proving (7).

Write $`X=L Y_F`$. The shifted rows are a lattice basis on $TU$ by the integral automorphism. The two Gram matrices for (6) are exactly $`L A_0 L^{\mathsf T}`$ and $`L A_1 L^{\mathsf T}`$. For either $`A_i`$ the determinant ratio to $`A_*`$ cannot increase under this compression, by interlacing of relative eigenvalues all at least one. This proves (6).

## The lattice in the projected coordinates

Write $\overline U$ for the reduction modulo $p$ of the integral points of a rational subspace $U$. Call $`U\subseteq V_F`$ marked when it contains $`v_x=(1,x,\ldots,x^{n-1})`$ on reduction, and set $e(U)=1$ in that case and zero otherwise. If $U$ is marked then so is $TU$, since the recurrence extends $`v_x`$ by $x^n$ modulo $p$ and $x\ne0$. For $B\mid F$ the space $`V_B`$ is marked exactly when $B$ is, by testing its recurrence and using its arbitrary integral initial values.

Put $`\Gamma=\Omega^{-1/2}Y_F\Lambda`$ and $`K'=\Omega^{-1/2}Y_F K`$ in the same Lewis coordinates. For a subspace $U$ as above the map $L \Omega^{1/2}$ on these coordinates realizes the quotient given by $X$. Its volume expansion perpendicular to its kernel is $`e^{h_w(U)}`$. Since $X$ is a primitive lattice basis, $X\mathbb Z^n=\mathbb Z^{\dim U}$. Its integer kernel reduces to the perpendicular of $\overline U$, by primitivity. Thus $X\Lambda$ has index $p$ in the image exactly when $U$ is marked, and otherwise index one. Indeed in the latter case the kernel contains an integer vector evaluating nontrivially at $x$, so one can correct any lift. Consequently the covolume of the corresponding orthogonal projection of $\Gamma$ has logarithm

~~~math
                         e(U)P-h_w(U).                               \tag{8}
~~~

All lattice quotients arise this way. Before the invertible change of coordinates the image lattice has finite index in $\mathbb Z^f$, so a kernel spanned by lattice points is cut out by rational rows $L$. The quotient dimension is $\dim U$.

Take $t=\ln q+3$ and minimize

~~~math
                 \Psi(U)=h_w(U)+t\dim U-e(U)P                         \tag{9}
~~~

over the rational subspaces of $`V_F`$, including zero. By (8) this is equivalent, up to the additive constant $\ln\det\Gamma$, to minimizing $`\ln\det R+t(f-\mathrm{rank}\,R)`$ over sublattices $R\subseteq\Gamma$. Indeed at fixed span saturation minimizes that expression, and then the lattice and quotient covolumes multiply to $\det\Gamma$. A minimum exists by discreteness of the exterior power lattices at each rank. Write $`U_0`$ for a minimizer. The corresponding kernel lattice covers its span with an $O(q)$ dilation of the section of $K'$ by the dual determinant test used in (5), now at price $t$.

If $`U_0=0`$ this gives $`\mu_F\ll q`$. Otherwise $`U_0`$ is marked since $`\Psi(U_0)\le0`$. The next step puts it inside an invariant subspace at bounded extra cost per dimension.

## Closing the subspace under shifts

For any two marked subspaces $U,V$, we have

~~~math
             \Psi(U+V)+\Psi(U\cap V)\le\Psi(U)+\Psi(V).              \tag{10}
~~~

Indeed the usual lattice determinant inequality in the fixed diagonal metric gives submodularity of $`h_w`$, with the extra saving of the log index of the sum of the two integral lattices in its saturation. If $U\cap V$ is marked this suffices. Otherwise its reduction is strictly smaller than $\overline U\cap\overline V$ since the latter contains $`v_x`$. Thus the sum lattice loses rank modulo $p$ and its saturation index is divisible by $p$. The extra saving of $P$ proves (10) also in this case.

Set $`U_{i+1}=U_0+TU_i`$ until the first invariant space. These spaces increase and are marked. By (6), (10), and $`\Psi(U_0\cap TU_i)\ge\Psi(U_0)`$,

~~~math
                \Psi(U_{i+1})\le\Psi(TU_i)\le\Psi(U_i)+c_0 .
~~~

The final space is $`V_B`$ for a monic divisor $B\mid F$, since in initial values the shift is cyclic with polynomial $F$. Indeed invariant subspaces of a cyclic module over $\mathbb Q[T]$ correspond to the ideals containing $(F)$, and the kernel of $B(T)$ is $`V_B`$. This includes repeated factors. Write $a=\deg B\ge1$. At most $a$ strict increases were needed, so

~~~math
             h_w(V_B)+ta\le P+c_0a .                                 \tag{11}
~~~

On the other hand the [weighted comparison (3)](the-recurrences-controlling-all-digit-counts-and-coverage-at-one-prime.md#weighted-cost-on-the-modular-kernel) applied to the primitive perpendicular of $`V_B`$, with the present weights as a trial in the complementary determinant, gives

~~~math
           h_w(V_B)+f/2\ge\ln Z_B(n)\ge P-a\ln q .                   \tag{12}
~~~

Here the complementary form of the objective is $`h_w(V_B)+\tfrac12\sum_iw_i`$, since the primitive perpendicular has the same covolume. The second bound is (3), with $B$ marked. By (11), (12) and $`h_w(V_B)\ge0`$ we have

~~~math
                  a\le f/2,\qquad a\le P/\ln q .                    \tag{13}
~~~

The orthogonal quotient for $`U_0`$ is an image of the recurrence quotient for $`V_B`$, since $`U_0\subseteq V_B`$. Explicitly the rows of $X$ for $`U_0`$ are combinations of the rows of $`Y_B`$, and the lattice and body in this quotient are the respective images of $\Lambda$ and $K$. Therefore one can lift a covering at cost $`\mu_B`$ to this quotient. One further correction in the kernel at cost $O(q)$ gives

~~~math
                        \mu_F\le\mu_B+O(q).                           \tag{14}
~~~

Both costs use dilations of the same body before lifting. This step uses the larger recurrence quotient only to cover the smaller quotient. No stability under taking an arbitrary projection of a dual lattice is needed.

## The last possible degree

Write $`d_0`$ for the least degree of a marked irreducible factor of $D$. It is positive. For such a factor $`B_0`$, its roots are distinct and the embedding of its power basis has real determinant $`2^{-r_2}\sqrt{|\mathrm{disc}(B_0)|}`$, where $`r_2`$ counts complex pairs. The image of the zonotope in these coordinates lies in a product of intervals and disks of radii $`n\max(1,|z|)^n`$ over the respective real and complex places $z$. Hence by (3) and (4),

~~~math
       P-d_0\ln q\le\ln Z_{B_0}(n)
                  \le nH_D+O(d_0\ln n),\qquad
       d_0\gg \frac{P}{\ln q+\ln n} .                                \tag{15}
~~~

Every nonterminal step of (14) replaces $f$ by at most $f/2$ and at most $P/\ln q$, and the resulting degree is at least $`d_0`$. Starting at (5), the number of payments of $O(q)$ is therefore

~~~math
               O\left(1+\ln^+\frac{P}{d_0\ln q}\right) .              \tag{16}
~~~

The [integer rounding comparison](the-recurrences-controlling-all-digit-counts-and-coverage-at-one-prime.md#covering-all-residues) gives $b\le\mu(\Lambda,K)\le b+1$. This proves (1) and the first case of (2).

Finally suppose $`s\le(2-\epsilon)h_n`$. Every marked irreducible factor of $D$ is nontorsion. Otherwise its roots have order at least $n$ since $x$ is a reduction, and the [cycle bound (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) applied to $`M_w`$ would give $`\ln\det M_w\gg w-d`$, contradicting $`B_n=o(n)`$. By (4) there can be only one nontorsion factor, with multiplicity one. Write $`D=B_0 C`$ with $C$ a product of cyclotomic polynomials.

For a unit polynomial $R$ let $`E_R(n)`$ denote the log covolume of its first $n$ coefficient shifts minus $n\ln M(R)$. We have $`E_D(n)=O(S)`$ because the first $w-d$ shifts have log covolume at most $`B_n`$ and each additional shift costs at most $u$ as in (5), with $n-w+d=O(S)$. The [cyclotomic removal bound (1)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#the-polynomial-comparison) gives $`E_{B_0}(n)\ll S`$. The [recurrence zonotope estimate (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) now gives

~~~math
                      \ln Z_{B_0}(n)\ll S .
~~~

By (3) this forces $`d_0\ln q\ge P-O(S)`$. The number in (16) is bounded, proving the second case of (2). The argument leaves open an absolute constant in place of the factor in (1) for arbitrary small rates and a uniform positive lower bound on the original binary rate.
