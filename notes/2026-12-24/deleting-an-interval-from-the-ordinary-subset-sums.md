# Deleting an interval from the ordinary subset sums

## One missing interval

Let $n=2^j$. At an $n$-bit prime $p$ take $x$ of order at least $n$. Write

~~~math
 A_m=\sum_{i=0}^{m-1}\{0,x^i\},\qquad S_m=\ln|A_m|,\qquad S=S_n,\quad s=S/n.
~~~

Let $`s_j`$ be the minimum of $s$ at this length. Use the [retained lengths and lifts](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#the-bounds). Thus

~~~math
 i^3s_i\ge j^3s_j\quad(j\lt i\le 2j),\qquad
 s\le (1+O(1/j))s_j,\qquad s_j\longrightarrow0 .
~~~

These lengths exist arbitrarily far out under failure of uniform exponential growth. The lift is a nontorsion unit of degree $d$ with minimal polynomial $P$ and log Mahler measure $H$. Put

~~~math
 X=S-nH,\qquad L=\ln(1/s),\qquad W=Xs^{1/3}/L .
~~~

Here $`0<X\ll S/j`$, $H\sim s$, $d\ll W$, and $s\gg(\ln j/j)^3$. In particular $W\gg X/j$. All the binary partitions below agree exactly at the prime and at the lift.

**Theorem.** At an end we have

~~~math
        0\le S-S_{n-h}\ll W/L\qquad (0\le h\le W/(sL^3)).             \tag{1}
~~~

In the middle let $a+h+b=n$, $a,b\ge n/4$, and put

~~~math
               U=\ln|A_a+x^{a+h}A_b|.
~~~

Then for **every** such gap,

~~~math
 \boxed{\displaystyle
            0\le\min(S,S_a+S_b)-U\ll W .}                             \tag{2}
~~~

There are absolute constants $`0<c<C`$ such that

~~~math
 \begin{aligned}
      S-U &\ll W/L &&(hs\le c X),
      \\ S_a+S_b-U &\ll W/L &&(hs\ge C X).
 \end{aligned}                                                       \tag{3}
~~~

We give the extra argument for the second line below. The bound in (2) measures the error against the smaller of the two elementary upper bounds. Both the order of the positions and the coefficient one on every surviving power are unchanged.

For instance if $hs\le cX$, the mean number of pairs in $`A_a\times A_b`$ per attained total, is between $`\exp(S_a+S_b-S)`$ and $`\exp(S_a+S_b-S+O(W/L))`$. The estimate does not establish an absolute lower bound on $s$.

## The bodies for one or two blocks

Use the [stable multiple](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#choosing-the-multiple-at-a-width-controlled-by-the-excess) $Q$ of $P$ there. The factor $Q/P$ is cyclotomic, allowing products and repetitions. Write $D=\deg Q=O(W)$, $T$ for multiplication by the variable in the power basis modulo $Q$, $`v_i=T^i v_0`$ starting with the first basis vector, and $\pi$ for reduction to the $P$ basis. Both power actions are integral unimodular. Write $\Lambda=\ker\pi\cap\mathbb Z^D$.

For any block $I$ use

~~~math
        Z_I=\sum_{i\in I}[-1/2,1/2]v_i,\qquad
        G_I=\sum_{i\in I}v_i v_i^{\mathsf T}.
~~~

Write $`V_\Gamma`$ for image volume modulo a lattice $\Gamma$, measured by Lebesgue volume on a fundamental domain, with ordinary volume in the noncompact directions. For a positive matrix use $\ell(G)=\tfrac12\ln\det G$. Write $`g_F(t)`$ for this quantity on $t$ consecutive powers modulo any monic unit polynomial $F$ of degree $f$. By complementary minors

~~~math
     g_F(t)=(t-f)H_F+E_F(t-f),
~~~

where $`H_F=\ln M(F)`$ and $`E_F(k)`$ is log covolume of the first $k$ shifts of $F$ minus $`kH_F`$.

Here are the width estimates we need. At the construction width $m\asymp Xs^{-7/6}$ we have $mL^6=o(n)$, $`E_Q(m-D)\ll X`$, and all later increments of $`g_Q`$ are at most $2H$. These follow from (4), (5) and the orthogonal sums in the cited construction. Thus

~~~math
 \begin{aligned}
      g_Q(n)-g_Q(t)&=(n-t)H+O(X/L) &&(t\asymp n,\ t\le n),
      \\ g_F(t)&\ge (t-f)H+c_0 X &&(P\mid F\mid Q,\ n/4\le t\le n)
 \end{aligned}                                                       \tag{4}
~~~

for an absolute $`c_0>0`$ in the second line. For the first, start the [angular width estimate (7)–(8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) at $k=m-D$. Its proof gives $`u\bar h_u\ll(E_Q(k)+D)/\ln(k/D)`$ for every $u\ge 2k$. Apply (7) just between $t-D$ and $n-D$, using $\ln(k/D)\gg L$ and the additive error $O(D)$. For the second line the [volume upper bound (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) applied at the lifted root gives $`X\ll E_F(n)+f`$. Use the same angular comparison between $t-f$ and $n$, since $f\le D=o(X)$.

For long blocks of length at least $n/4$, every column has leverage $`v_i^{\mathsf T}G_I^{-1}v_i\le 4s`$. Indeed keep a subblock of $m+1$ columns with the given site at one end and delete that site. The leverage on the subblock equals one minus the ratio of the two Gram determinants, at most $1-e^{-4H}$.

Let $I,J$ be the two outer blocks and let $Z$ denote the body of all $n$ positions. By the [final block comparison (7)–(8)](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#the-final-block-and-projection),

~~~math
 \begin{aligned}
 S&=\ln V_\Lambda(Z)+O(W/L),
 \\ U&=\ln V_{\mathcal R}(Z_I\times Z_J)+O(W/L),\qquad
 \mathcal R=\{(u,v)\in\mathbb Z^{2D}:\pi(u+v)=0\}.
 \end{aligned}                                                       \tag{5}
~~~

The same comparison applies to one long block and to the two blocks taken separately. To detail the product version, each block admits the required final interval of length $\lceil mL^6\rceil$, and shifting by a power is a unimodular change of basis. Use the product of the two fundamental cells in the upper estimate there, so their log costs add. For the lower estimate take representatives in the translated product shrunk by $1-2/L$. Given the representative, round independently in the two blocks. The conditional discrete entropies add and the differential entropy of the joint error is bounded by the sum of the marginal bounds, which hold for any target distributions. The uniform boxes in the proof on the quotient are taken in the single lattice $\mathcal R$. Scaling a symmetric convex body by $t\ge1$ increases its image volume by at most $t^{\dim}$ by (8) there. This accounts for the same order of error in (5).

## Comparing volumes after a deletion

Here is a useful averaging inequality. For symmetric convex bodies $B,Y$ with $B$ full dimensional and any $\eta>0$,

~~~math
  V_\Lambda(B+Y)\le V_\Lambda((1+\eta)B)
                        \frac{|B+\eta^{-1}Y|}{|B|}.                  \tag{6}
~~~

Use vertical bars for ordinary volume. Subtract a uniform point of $\eta B+Y$ from each point of $B+Y$ on the quotient. The chance of reaching $(1+\eta)B$ is at least $`|\eta B|/|\eta B+Y|`$ by fixing one decomposition. Integrate.

First delete the last $h$ positions. Whiten the old columns so their Gram matrix is the identity. Write $B$ for the old body, $Y$ for the deleted one, and $`\sigma_i`$ for the singular values of the deleted columns in decreasing order. By the bound on increments,
$`\sum_i\ln(1+\sigma_i^2)\le 4sh`$. Then

~~~math
 \frac{|B+tY|}{|B|}
 \le \sum_{r=0}^{\min(h,D)}
      \binom Dr\binom hr^{1/2}(2t\sqrt s)^r\prod_{i\le r}\sigma_i
 \le \exp\big(O(sh+\sqrt{Dtsh})\big).                                \tag{7}
~~~

Indeed fix $D-r$ independent old columns and project onto the orthogonal complement of their span. The absolute old $r$-minors there sum to at least $(2\sqrt s)^{-r}$ because their squares sum to one and each is at most $(2\sqrt s)^r$ by leverage. The corresponding sum for the new columns is at most $`\binom hr^{1/2}\prod_{i\le r}\sigma_i`$ by Cauchy–Binet. Multiply by the fixed parallelotope volume and sum, counting each old basis $\binom Dr$ times. This gives the first inequality by the zonotope formula. For $r>0$, concavity of $\ln(e^u-1)$ gives $`\prod_{i\le r}\sigma_i\le(e^{4sh/r}-1)^{r/2}`$. The resulting terms are at most $`e^{2sh}(C_1Dtsh/r^2)^r`$, summable by the squared exponential series. Use $\eta=1/L$, $t=L$ in (6)–(7) and apply (5) to obtain (1).

For the rest of this section suppose $hs\le C X$ with $C$ any fixed constant. We will prove

~~~math
 0\le\ln V_\Lambda(Z)-\ln V_\Lambda(Z_I+Z_J)\ll_C W/L .               \tag{8}
~~~

Here and below the case $h=0$ is automatic in deletion estimates. For a spanning list of power columns define

~~~math
 M=\sum_i v_i v_i^{\mathsf T}/w_i,\qquad
 \phi=\min_{w_i>0}\Big(\ell(M)+\tfrac12\sum_i w_i\Big).
~~~

Use $M$ for the minimizing matrix. In the [Lewis normalization](../2026-12-23/one-metric-for-all-alphabets-and-all-images.md#the-common-metric),
$`M^{-1/2}v_i=w_i u_i`$ with $`\|u_i\|=1`$, $`\sum w_i u_i u_i^{\mathsf T}=1_D`$, $`\sum w_i=D`$. Thus $`w_i\le1`$. Here $`1_D`$ denotes the identity matrix.

Two features used below are that common weights decrease under addition of columns, and $\phi$ is submodular for lists with spanning intersection. For the first, the equations $`w_i=\sqrt{v_i^{\mathsf T}M^{-1}v_i}`$ show that if the maximum ratio of new to old weights on common sites is $r$, then the new matrix dominates the old one divided by $r$, so $r\le\sqrt r$. In particular the new matrix dominates the old. For the second, keep labels on repeated columns. At the two minima put the larger weights on the intersection and the smaller on the union, retaining the unique weights off the intersection. The determinant inequality follows by diminishing returns of $\ell$ under adding positive matrices, or by integrating the nonpositive mixed derivatives in the coefficients $`1/w_i`$. The linear penalties add exactly. This proves the assertion.

The value of $\phi$ for an interval depends only on length. Its increments decrease once the common interval spans. Also

~~~math
       g_Q(t)+D/2\le\phi_t\le g_Q(t)+D/2+(D/2)\ln(t/D)
~~~

by using constant weights in the upper bound. For reference,

~~~math
 \frac{X}{S}\ln(n/W)\ll\frac{\ln j}{j},
 \qquad D\ln(n/D)\ll W\ln(n/W),                                     \tag{9}
~~~

by $X/S\ll1/j$, $L=O(\ln j)$ and monotonicity of $u\ln(1/u)$ near zero.

We will use a bound for two end intervals of the same length $`b_0`$ within $t$ positions. Their joint $\ell$ in the ordinary Gram metric is at least $`g_Q(b_0)+(t-b_0)H`$. Indeed the whitened second block has Gram $RR^{\mathsf T}$ with $R$ similar to $`T^{t-b_0}`$. The product of singular values above one dominates the modulus of the product of expanding eigenvalues by taking an exterior power. Apply this to $`\ell(1_D+RR^{\mathsf T})`$. This argument works with every positive Gram matrix for the first block and the corresponding translate for the second.

Pack $\gg n/h$ disjoint intervals of length $h$ in the middle third of a word of length $\lfloor n/5\rfloor$. Each individual $\phi$ loss there dominates the target loss, by translating to align the gaps and using submodularity. Their sum is bounded by the loss from deleting the entire middle third. Keeping equal end intervals, the preceding bound and (4) show this last loss is $O(X/L+D\ln(n/D))$. Hence the target loss is

~~~math
       O\big((h/n)(X/L+D\ln(n/D))\big)=O_C(W/L)                      \tag{10}
~~~

by (9), $X/j\ll W$.

Use the weights of the **full** $n$-block and write $`M_0`$ for the remaining matrix after simply dropping the missing summands. Then

~~~math
 \delta=\ell(M)-\ell(M_0)\ll_C W/L,\qquad
 \omega=\sum_{\text{gap}}w_i\ll Dh/n\ll_C W/j .
~~~

Indeed $\delta$ is at most the $\phi$ loss by testing the old list with the restricted weights. A central weight is $O(D/n)$ by comparison to every position in an interval of length $\lfloor n/4\rfloor$ containing the given site, and summation over its possible positions.

Whiten by $`M_0`$ and take the $r$-dimensional projections in the proof of (7). For the old columns, the sum of the squared minors divided by the corresponding products of weights is one. Each absolute minor divided by the product of its weights is at most $e^\delta$, since the normalized columns before changing from $M$ to $`M_0`$ have unit length, and this change expands every exterior volume by at most $e^\delta$. Thus the old absolute sum is at least $e^{-\delta}$. For the gap columns the sum is at most

~~~math
       (\omega^r/r!)^{1/2}(e^{2\delta/r}-1)^{r/2}
~~~

by weighted Cauchy–Schwarz and the singular value argument in (7), using columns divided by $`\sqrt{w_i}`$. Consequently for $`B=Z_I+Z_J`$ and gap body $Y$,

~~~math
         \ln\frac{|B+tY|}{|B|}
                  \ll \delta+\sqrt{Dt}\,(\omega\delta)^{1/4}.
~~~

Indeed the positive-degree terms are bounded by $`e^{2\delta}(C_2Dt\sqrt{\omega\delta}/r^2)^r`$. At $t=L$ this is a log cost $`O_C(W/L)`$ since $L=O(\ln j)$. Equation (6) proves (8).

## Determinant tests at the cut

Use $`B_1=G_I`$, $`B_2=G_J`$ for now. The lattice of opposite displacements $(v,-v)$ for $v\in\mathbb Z^D$ has squared norm given by $`B_1^{-1}+B_2^{-1}`$ in the product metric. Its dual has Gram

~~~math
                     K=(B_1^{-1}+B_2^{-1})^{-1}.
~~~

Write $K[F]$ for restriction to the dual of the remainder map modulo a monic divisor $F\mid Q$, in integral dual basis. This is a primitive sublattice. We claim

~~~math
 \begin{aligned}
   \ell(K[F])&\ge -O_C(W/L) &&(F\mid Q/P,\ hs\le C X),
   \\ \ell(K[F])&\ge c_1 X-hH &&(P\mid F\mid Q)
 \end{aligned}                                                       \tag{11}
~~~

for absolute $`c_1>0`$.

For the second line use $`\ell(K)=\ell(B_1)+\ell(B_2)-\ell(B_1+B_2)`$. The quotient of $K$ by the indicated subspace has determinant no larger than the corresponding quotient of $`B_1`$, since $`K\preceq B_1`$ and quotient norms are infima over lifts. Subtracting its log covolume gives

~~~math
              \ell(K[F])\ge g_F(a)+g_Q(b)-g_Q(n).
~~~

Apply (4) and $D=o(X)$.

For the first line impose additional rows on a full list of $t$ positions, initially mapped to their $Q$ remainder. At a gap add the $h$ coordinate rows of the gap and the $f=\deg F$ rows for the $F$ remainder of the portion strictly to its left. The increase in log row volume is

~~~math
       \ell(G_{\rm left}+G_{\rm right})-g_Q(t)+\ell(K[F]),            \tag{12}
~~~

with the two Grams and $K$ taken on this shorter word. Indeed first project off the gap coordinates. The remaining Gram for the $Q$ rows is the sum on the two sides. The Schur complement for the last rows restricts
$`B_1-B_1(B_1+B_2)^{-1}B_1=K`$ to the $F$ dual. In particular (12) is at most $\ell(K[F])$.

In $t=\lfloor n/5\rfloor$ positions place $k\gg n/\max(h,D)$ such gaps inside the middle third, with at least $D$ positions between consecutive gaps. Here one can first replace $h$ by $\max(h,D)$, since enlarging a gap by shortening one adjacent block only decreases $K$. For $h=0$ the same replacement applies. Each configuration fits inside the original word after translating to align its gap. The determinant on the $F$ dual is preserved by common translation, by unimodularity modulo $F$. Increasing either side with positions fixed increases $K$. Thus each separate increment is at most the target $\ell(K[F])$.

On projecting off the original $Q$ rows, the volume of all additional rows together is at most the product of the separate volumes by orthogonal projection. We lower bound the joint volume as follows. After removing gap coordinates, take successive differences of the partial $F$ readings, also using the $F$ part of the full $Q$ reading. In an integral basis the map now gives each surviving block's $F$ reading and one remaining $Q/F$ coordinate list for the total. Indeed the kernel of reduction from $Q$ to $F$ is multiplication by $F$ on remainders modulo $Q/F$. This is an exact sequence of free integral groups with a splitting as groups.

Keep end blocks of the same length $`b_0=\lfloor t/4\rfloor`$ at the two ends, and at least $D$ positions in each intervening block. Dropping other columns can only lower row volume. Each interior $F$ reading has log row volume at least zero by unimodularity on $f$ consecutive powers. On the ends their total is $`2g_F(b_0)`$. Conditional on these rows, the Gram for the remaining coordinates is a sum of positive matrices. The first end contributes a positive matrix of log volume $`g_Q(b_0)-g_F(b_0)`$ by the Schur complement. The last contributes its translate by $`t-b_0`$ powers modulo $Q/F$, because the action on the kernel is precisely this power action. As $`H_{Q/F}=H`$, the two-end bound gives joint log volume at least

~~~math
              g_Q(b_0)+g_F(b_0)+(t-b_0)H .
~~~

Subtracting $`g_Q(t)`$ loses at most $O(X/L)$ by (4). Hence $k\ell(K[F])\ge-O(X/L)$, proving the first line of (11) by $`(h+D)/n\ll_C 1/j`$.

## From invariant subspaces to every lattice

We give the details used for both metrics. Let $`T_0`$ be a lattice automorphism whose action on every exterior power has norm at most $e^\epsilon$. For a real threshold $z$ minimize

~~~math
                f(R)=\ln\det R-z\mathop{\mathrm{rank}} R
~~~

over sublattices, with the zero lattice allowed. A minimizer $`R_0`$ exists by discreteness at each rank. Replacing it by the primitive lattice on the invariant span generated by $`R_0`$ increases $f$ by at most $r\epsilon$ in ambient rank $r$. Indeed set $`R_i=R_0+T_0 R_{i-1}`$. Submodularity of log determinant and minimality on $`R_0\cap T_0R_{i-1}`$ give $`f(R_i)\le f(R_{i-1})+\epsilon`$. Within $r$ steps the spans stabilize and saturation only reduces the determinant.

Here the exterior bound holds with $\epsilon=O(s)$ for the product power action on the primal with metrics $`B_i^{-1}`$ and the transposed action on the dual with metrics $`B_i`$. For each block, both its Gram and its one-step translate lie below the Gram of the block extended by one. The latter gains at most $2H$ in log volume. Comparing through it bounds expansion on all exterior powers. Inversion costs the same for a determinant-one map by complementary singular values. The same bounds hold on invariant subspaces and their quotients, by restriction and orthogonal projection. In particular the dual of the lattice of opposite displacements has this property. Its rational invariant subspaces are exactly the $F$ duals in (11), since the annihilator is an ideal in $\mathbb Q[T]/(Q)$.

We also use the following Gaussian consequence. For a lattice $M'$ of rank $r$, if $`\ln\det R\ge z\mathop{\mathrm{rank}}R-E`$ on every sublattice, then for $t e^{-z}$ sufficiently small

~~~math
       \ln\sum_{u\in M'} e^{-\|u\|^2/(2t^2)}
                  \le E+O(r\exp(-c_2 e^{2z}/t^2)).                   \tag{13}
~~~

Scale the lattice by $e^{-z}$ and successively take a primitive sublattice of least determinant per dimension and its orthogonal quotient. The successive slopes (roots of determinants) are nondecreasing. The negative log determinants of the blocks of slope below one sum to at most $E$ by taking their combined inverse image. On normalizing each block to slope one, apply the [weak stability bound (2) and quotient inequality (3)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice). For a slope $`\mu<1`$, increasing a Gaussian width by $1/\mu$ costs at most $\mu^{-r'}$ in block rank $r'$ by Poisson summation. This proves (13).

## Short middle gaps

If $hs\le cX$ for sufficiently small $c$, (11) and the invariant span argument give the hypothesis of (13) for the dual of opposite displacements with $z=0$, $E=O(W/L)$. We show why this supplies the missing volume in (5).

Represent each copy of the remainder space in the coefficient space perpendicular to the kernel of its column matrix. The least-norm lifts give precisely the metrics $`B_i^{-1}`$. In the real subspace of opposite displacements take a centered Gaussian with covariance $L^2$ times the identity. Its coordinate variances are $`L^2 u_i`$ with $`\sum u_i=D`$, $`0\le u_i\le4s`$ by leverage. By [Šidák's rectangle inequality](https://www.math.toronto.edu/mccann/assignments/477/Sidak67.pdf), the probability of staying in the cube of radius $1/(2L)$ is at least $\exp(-o(W/L))$. Indeed the sum of the marginal tail bounds is $`O(\sum_{u_i>0}\exp(-c_3/(L^4 u_i)))=o(W/L)`$ using the sum of the $`u_i`$ and their maximum. The singular case follows by approximation.

On reducing by the lattice of opposite displacements, the density relative to Haar probability is bounded by $\exp(O(W/L))$ by Poisson summation and (13) at $t=1/(2\pi L)$. Thus the indicated cube supplies a patch of Haar measure at least $\exp(-O(W/L))$ on this torus.

The determinant-one change $(u,v)\mapsto(u+v,v)$ identifies the quotient in (5) with the product of the quotient by $\Lambda$ and a unit-volume torus. Over every point of $`(1-1/L)(Z_I+Z_J)`$ modulo $\Lambda$ take a lift in the correspondingly shrunken product. Adding the patch stays inside the full product, in that same fiber. Integrating and using (8) proves the first line of (3).

## A choice between two counts

Now use the individual Lewis matrices $`B_1,B_2`$ of the two blocks instead of their ordinary Grams. The exterior estimates still hold with $O(s)$ in place of $2H$. Indeed each matrix and its translate are dominated by the next Lewis matrix. The increment of $\phi$ is $O(S/n)$ by concavity on spanning intervals and $`\phi_n\ll S`$. For the latter apply the angular comparison from $m-D$ to $n-D$, giving $`E_Q(n-D)\ll X(1+\ln(n/D)/L)`$. Here $D\ge d$ and $\ln(n/D)$ may be replaced in this estimate by $\ln(n/m)+O(L)$ since the numerator in the width comparison is $\ln(n/m)+O(1)$. Now use $m\gg X$, (9) and the uniform-weight bound for $`\phi_n`$.

We record a volume comparison for a single block or their product, with total dimension $q=D$ or $2D$ and block diagonal matrix $B$ in the product case. For a lattice $\Gamma$ let $`f_B(\Gamma)`$ be the minimum log covolume of a sublattice in metric $B^{-1}$, allowing zero. For the corresponding body $Y$ we have

~~~math
                  \ln V_\Gamma(Y)=\ell(B)+f_B(\Gamma)+O(q).          \tag{14}
~~~

Here is a direct proof. Normalize by $B^{-1/2}$. The normalized body has volume at least one, since its columns are $`w_i u_i`$ with $`u_i`$ unit, and the absolute-minor sum dominates the Cauchy–Binet expansion of $`\det\sum w_i u_i u_i^{\mathsf T}=1`$. The body lies in the ball of radius $\sqrt q$ by Cauchy–Schwarz. Hence every orthogonal projection has volume at most $\exp(O(q))$, by the ball volume formula. Projecting off any sublattice, each fiber modulo it has volume at most its determinant. This gives the upper estimate. For the lower, integrate the periodization of $`\exp(-\|y\|^2/(2t^2))`$ for a fixed small $t>0$. Its supremum is at most $`\exp(-f_B(\Gamma)+O(q))`$ by (13) and maximality of the centered lattice sum, also on a lower-rank lattice. Its integral over the image is at least the original integral on the normalized body, which is $\exp(-O(q))$ or larger. Undo normalization.

Apply the invariant span argument to a minimizer for $`f_B(\mathcal R)`$ with $`B=B_1\oplus B_2`$, losing $O(Ds)$. Call the resulting invariant lattice $R$. The image of its first component under $\pi$ is either zero or spans the whole rational $P$ space by irreducibility. In the zero case $R\subseteq\Lambda\oplus\Lambda$, so

~~~math
         \ln\det_B R\ge f_{B_1}(\Lambda)+f_{B_2}(\Lambda).
~~~

Here and below $`\det_B`$ uses $B^{-1}$. The inequality follows by taking the kernel and projected image of the first component, since projection can only decrease volumes. Equations (5) and (14) give $`U\ge S_a+S_b-O(W)`$.

In the other case first assume $hs\le C X$. We may saturate $R$ in $\mathcal R$. Its kernel under addition consists of opposite displacements on a primitive invariant lattice $`U_0\subseteq\mathbb Z^D`$. The rational $Q$ space is the direct sum of the $P$ and cyclotomic primary spaces. The projection onto the $P$ space is a polynomial in $T$ by coprimality. Applying this polynomial to both components of the span of $R$ gives opposite displacements projecting onto the whole $P$ space. Thus $`U_0`$ contains that component over the rationals. Its integral annihilator is the dual of a divisor $F\mid Q/P$.

Put $`M=B_1+B_2`$, $`K=(B_1^{-1}+B_2^{-1})^{-1}`$. The log covolume on $`U_0`$ in the opposite-displacement metric is

~~~math
          -\ell(K)+\ell(K[F])\ge -\ell(K)-O_C(W/L).
~~~

The equality follows by completing a primitive basis and dualizing the quotient. The inequality follows from (11), since the Lewis matrices dominate the ordinary Grams and the harmonic matrix increases in either argument. The quotient by all opposite displacements has metric $M^{-1}$ on sums. It follows that

~~~math
  \ln\det_B R\ge-\ell(K)-O_C(W/L)+ f_M(\Lambda).
~~~

Since $`\ell(K)=\ell(B_1)+\ell(B_2)-\ell(M)`$, equations (5) and (14) give

~~~math
        U\ge \ell(M)+f_M(\Lambda)-O_C(W)
          \ge \ln V_\Lambda(Z_I+Z_J)-O_C(W).
~~~

For the last step only the upper bound from (14) is needed. Indeed the combined columns in the $M$ normalization have sum of weights $2D$ and weighted covariance identity, hence radius at most $\sqrt{2D}$ by the same argument. Now apply (8). This proves (2) throughout $hs\le C X$.

## Large gaps and the number of representations

Use the Lewis matrices just defined and project to the $P$ coordinates. Write $`C_i=\pi B_i\pi^{\mathsf T}`$ and $`N=C_1^{-1}+C_2^{-1}`$. Then

~~~math
                 \ell(N)\ge hH-O(X).                                \tag{15}
~~~

Indeed $`\ell(C_1)\le\ln|\pi Z_I|\le aH+O(X)`$ and similarly on the right. For the first inequality project the normalized Lewis body onto the row space of $`\pi B_1^{1/2}`$. Every such projection has volume at least one by the same unit-column minor argument, since projected unit vectors have norm at most one. For the second use the [volume upper bound](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) and $`E_P(n)\ll X`$ from [the lift (3)](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#paying-for-the-initial-lift). The matrix $`C_1+C_2`$ dominates the ordinary Gram of the two end blocks of length $\min(a,b)$ modulo $P$. Thus $`\ell(C_1+C_2)\ge(n-d)H`$ by the two-end bound. Subtract $`\ell(C_1)+\ell(C_2)`$ to get (15).

For $hs\ge C X$ with $C$ sufficiently large, (15) exceeds $2d\ln L$ since $d\ll W$. In the metric $N$ on $\mathbb Z^d$, the power action has exterior expansion at most $e^{O(s)}$ by projection and restriction to opposite displacements. Its only invariant rational subspaces are zero and the whole space. Apply the invariant span argument with $z=2\ln L$. Every sublattice $R'$ then has

~~~math
           \ln\det R'\ge 2\mathop{\mathrm{rank}}(R')\ln L-O(ds).
~~~

By (13) at $t=L$ there are at most $\exp(O(W/L))$ vectors of squared norm at most $8D$ in this metric.

Fix a sum and one pair of readings giving it. Every other pair gives an integral displacement in the first $P$ coordinate and its negative in the second. These displacements distinguish the pairs by exact transfer. Each lies in the projected difference body of each block up to sign, hence has squared $N$ norm at most $8D$ by the Lewis radius bound. Thus **every** fiber has at most $\exp(O(W/L))$ pairs. This proves the second line of (3) and finishes (2).
