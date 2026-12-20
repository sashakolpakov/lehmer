# The critical pressure in narrow angular clusters

We give a sparse signed walk whose final position has small point probabilities, even after fixing every sign. It works when the log mass of the contracting roots has a **singular angular limit on the scale of that log mass**. The singular limit may be continuous. The number of roots in each cluster and their relative radial distances are unrestricted.

## Statement

For a nontorsion algebraic unit $\alpha$ let $S$ be a conjugation-invariant selection of contracting conjugates, with

~~~math
             h=\sum_{z\in S}-\ln|z|\longrightarrow0,\qquad h>0 .
~~~

First take a single cluster about the positive real axis. Write

~~~math
 z=\exp(-h(a_z+\mathrm i w_z)),\qquad
       a_z>0,\qquad \sum_z a_z=1,\qquad |w_z|\le C.
~~~

Assume every weak subsequential limit of $\sum_z a_z\delta_{w_z}$ is singular with respect to Lebesgue measure. For example this holds for angles within $o(h)$ of zero, or for rescaled angles approaching any fixed compact set of length zero.

**Theorem.** Given $\epsilon>0$, at all sufficiently late units and every sufficiently large $n$ at that unit, one can randomly choose a list of at most $\epsilon nh$ exponents in $[0,n)$, allowing repetitions, such that for **every fixed assignment of signs**,

~~~math
       \boxed{\displaystyle
       \max_x \Pr\left(\sum_b \sigma_b\alpha^{j_b}=x\right)
                                    \le e^{-(1-\epsilon)nh}.}         \tag{1}
~~~

Consequently for the [exponential cosine pressure](the-critical-pressure-and-the-decay-of-a-character.md#one-set-for-all-choices-of-the-powers) $P_\alpha$, and the signed return polynomial $Z_n$ assigning weight $z$ to each occupied position,

~~~math
    P_\alpha(h)=o(h),\qquad
    P_\alpha(t)\le(t-h)_++o(h)\quad(t\ge0),\qquad
    \frac{\ln Z_n(\lambda h/2)}{nh}\le(\lambda-1)_++o(1)               \tag{2}
~~~

for every width and locally uniformly for $\lambda\ge0$. If $h\sim\ln M(\alpha)$ this gives the full limiting pressure by the [biased binary lower bound](the-critical-pressure-at-one-real-expanding-conjugate.md#the-limit-at-a-salem-unit). Inverting the unit treats expanding roots by reversing the powers.

To obtain (2), suppose $P_\alpha(h)\ge\delta h$ with $\delta>0$ fixed. The [walk bound (4) and translation argument](the-critical-pressure-and-the-decay-of-a-character.md#a-finite-inequality) at $t=h$, $b=\delta/2$ give a negative log peak at most

~~~math
                   (1-\delta+o_n(1))nh+k\ln(1/b)
~~~

for any list of $k$ steps with fresh fair signs. The proof there only uses the pressure inequality at the indicated coupling. Indeed one sufficiently long fixed interval has a site of mean cosine at least $b$ by convexity. All $n$ translates of that site retain this bound in the enlarged interval by monotonicity, at a fixed overhead in width. Averaging (1) over the signs contradicts this peak estimate for small $\epsilon$. Now use monotonicity, the Lipschitz constant one and $1+t\cos y\le e^{t\cos y}$ with $0\le t\le1$ in the signed integral.

The [extension below](#several-clusters) allows a bounded number of moving clusters with the corresponding singular limit in each. Earlier [narrow grid estimates](../2026-12-18/binary-growth-from-narrow-clusters-of-arbitrarily-many-conjugates.md) treat arbitrarily many grid cells under different hypotheses. Here we use the trace of a finite-time covariance to count how many random exponents are needed.

## One cluster and its covariance

We work along a subsequence with a fixed singular weak limit. All limits below take $h\to0$ first with $R$ large and fixed, then $R\to\infty$. Finding such a further subsequence of every sequence suffices by contradiction. The spaces depend on the unit. All operator and density estimates below are independent of their dimensions.

Use the [continuous Gram coordinates](../2026-12-18/binary-growth-from-narrow-clusters-of-arbitrarily-many-conjugates.md#coordinates-and-a-bounded-inverse-substitute). On the real Euclidean space of conjugation-compatible complex vectors put $`D=\mathop{\mathrm{diag}}(a_z+\mathrm i w_z)`$, $b=\mathbf1$ and

~~~math
 G=\int_0^\infty e^{-tD}bb^*e^{-tD^*}\,dt,\qquad
 A=G^{-1/2}DG^{1/2},\qquad v=G^{-1/2}b .
~~~

The Gram matrix is positive definite by independence of distinct exponentials. Differentiation gives $`A+A^*=vv^*`$, so $`\|v\|^2=2`$ and $`\|e^{-tA}\|\le1`$ for $t\ge0$. Also $`\|A\|=O_C(1)`$. Indeed in a unitary triangularization the strictly upper entries coincide with those of $`vv^*`$ in that basis, so their Hilbert–Schmidt norm is at most two. One step at exponent $j$ gives the vector $e^{-jhA}v$ by evaluation at the selected roots and the change of coordinates.

Put $m=\lfloor R/h\rfloor$, $D_0=mh$, $T=e^{-D_0 A}$, $u(t)=e^{-tA}v$ and

~~~math
     K=I-TT^*=\int_0^{D_0}u(t)u(t)^*\,dt,\qquad
     d_0=1+\mathop{\mathrm{tr}} K,\qquad |\det T|=e^{-D_0}.
~~~

We claim

~~~math
                   \lim_{R\to\infty}\limsup_{h\to0} d_0/R=0.         \tag{3}
~~~

For $s=1/R+\mathrm i y$ the determinant lemma gives

~~~math
       1-v^*(sI+A)^{-1}v
       =\frac{\det(sI-A^*)}{\det(sI+A)}.
~~~

Subtracting the squared modulus from one gives $`2R^{-1}\|(sI+A)^{-1}v\|^2`$ by $`A+A^*=vv^*`$. By Plancherel on $e^{-t/R}u(t)$ extended by zero to negative times and $1-\prod b_j\le\sum(1-b_j)$ for $0\le b_j\le1$,

~~~math
   \frac{\mathop{\mathrm{tr}} K}{R}
        \le C_1\int_{\mathbb R}
          \min\left(1,\sum_z\frac{4 a_z/R}{R^{-2}+(y+w_z)^2}\right)dy .
~~~

At fixed $R$ the integral passes to the weak limit by compact support and the integrable quadratic tail. For a singular measure keep all but arbitrarily small mass on a compact null set. The omitted mass contributes at most $4\pi$ times that mass. The retained part contributes at most the length of a small open neighborhood of the reflected null set plus a term tending to zero, by the kernel tail outside that neighborhood. This proves (3).

## Selecting few columns with two bounds

We need a sampling fact. Let $`K=\int u u^*\,d\nu\preceq I`$ with $\nu$ of mass at most $R$, $`\|u\|\le C_2`$, and let $E$ be the spectral subspace of $K$ for eigenvalues at least $1/2$. Put $`k=\dim E\le2\mathop{\mathrm{tr}}K`$ and denote orthogonal projection onto $E$ by $\Pi$. We can select $l=O(d_0)$ points with positive weights $w_b$ such that, writing $B$ for the matrix with columns $\sqrt{w_b}u_b$,

~~~math
      BB^*\preceq C_3 I,\qquad
      \Pi BB^*\Pi\big|_E\succeq c_3 I_E,\qquad
      \sum_b w_b\le C_3 R,\qquad w_b\le R/d_0.                        \tag{4}
~~~

For $k=0$ take the empty list. Otherwise set $y=(u,1/\sqrt R)/\sqrt2$, $`L=\int yy^*d\nu\preceq I`$ and $z=(K|_E)^{-1/2}\Pi u$, so $`\int zz^*d\nu=I_E`$ and $`\mathop{\mathrm{tr}}L\le d_0`$. We give the barrier argument because the upper bound must hold in the full space while the number of samples depends only on $d_0$.

Starting with $X=Y=0$, add $`a zz^*`$ to $X$ and $`a yy^*`$ to $Y$ at the same point with $a>0$. Keep $X\succ bI$, $Y\prec cI$ and the two potentials

~~~math
  \Phi_b=\mathop{\mathrm{tr}}(X-bI)^{-1},\qquad
  \Psi_c=\mathop{\mathrm{tr}}L(cI-Y)^{-1}
~~~

at most $1/16$. Start with $b=-16k$, $c=16d_0$, and raise the barriers to $b'=b+1$, $c'=c+4$ at each step. Before updating, $Q=(X-b'I)^{-1}$ is positive and $\Phi_{b'}\le1/15$ since every eigenvalue gap at the old barrier is at least 16. Let $S=(c'I-Y)^{-1}$. It suffices to choose

~~~math
    \frac{y^*SLSy}{\Psi_c-\Psi_{c'}}+y^*Sy
        < a^{-1} <
    \frac{z^*Q^2z}{\Phi_{b'}-\Phi_b}-z^*Qz .
~~~

Indeed the rank-one inverse formula then preserves both barriers and makes the updated potentials at most their old values. Integrating, the left side is at most $1/4+1/16$ since $`\mathop{\mathrm{tr}}(SLSL)\le\mathop{\mathrm{tr}}(S^2 L)`$ and $`\Psi_c-\Psi_{c'}\ge4\mathop{\mathrm{tr}}(S^2 L)`$. The right side integrates to at least $1-1/15$ since $`\Phi_{b'}-\Phi_b\le\mathop{\mathrm{tr}}Q^2`$. Thus a suitable point and weight exist.

After $\lceil64d_0\rceil$ iterations divide the weights by the iteration count. The final barriers give the first three bounds in (4), the last coordinate of $y$ controlling the total weight. Splitting large weights into equal pieces of size at most $R/d_0$ costs at most $O(d_0)$ extra points, allowing repetitions. This proves (4).

## Varying the selected times

Apply (4) to the time integral defining $K$. In this section the same argument allows additional parameters at a selected point, held fixed as time varies. We use only $`\|u(t)\|\le C_2`$ and $u(t+s)=e^{-sA}u(t)$ at each fixed choice of these parameters.

Put $\rho=\sqrt{d_0/R}$, eventually at most one by (3). For each selected time $t_b$ choose a direction $\eta_b=\pm1$ pointing toward the longer side of the interval $[0,D_0]$. Set $\delta_b=\gamma\rho\sqrt{w_b}\le\gamma$ with $\gamma>0$ a sufficiently small fixed constant. For $x$ uniform on $[0,1]^l$ and any signs $\sigma_b$, define

~~~math
          Y(x)=\sum_b\sigma_b
                    \int_{t_b}^{t_b+\eta_b\delta_b x_b}u(t)\,dt .     \tag{5}
~~~

All sampled times stay in the interval. At zero the derivative has columns of $B$ multiplied by $\gamma\rho$ and signs. Thus $\Pi DY(0)$ has its $k$ singular values at least $c_4\gamma\rho$. At every $x$,

~~~math
        \|DY(x)-DY(0)\|
          \le\gamma\rho\|B\|(e^{\gamma\|A\|}-1)
          \le c_4\gamma\rho/2 .
~~~

Indeed the term of degree $j\ge1$ has the form $(-A)^j B$ times a diagonal matrix of norm at most $`\gamma\rho\,\gamma^j/j!`$. This avoids any factor depending on the number of columns.

On each slice of the cube parallel to the row space of $\Pi DY(0)$, the projected map $\Pi Y$ is injective with lower Lipschitz constant $c_4\gamma\rho/2$, by integrating the derivative difference along segments. The volume of the cube projected onto the perpendicular space is at most $2^{l/2}$ by the [zonotope volume formula and Cauchy–Binet](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube). Integrating the change of variables on the slices gives

~~~math
             \|\mathop{\mathrm{density}}(\Pi Y)\|_\infty
                           \le 2^{l/2}(C_5/\rho)^k .                 \tag{6}
~~~

We use density one in dimension zero. There is also a positive semidefinite matrix $J$ with

~~~math
      Y(x)Y(x)^*\preceq lJ,\qquad
        \mathop{\mathrm{tr}}J=O(d_0),\qquad \|J\|=O(\rho^2).              \tag{7}
~~~

For example take

~~~math
       J=2(\gamma\rho)^2\sum_{j\ge0}
             \frac{2^j\gamma^{2j}}{(j!)^2} A^j BB^*(A^*)^j .
~~~

Expanding (5), the vector multiplying $(-A)^j B$ has norm at most $`\gamma\rho\sqrt l\,\gamma^j/j!`$. Pair against any vector and apply Cauchy–Schwarz with weights $2^{-j}$. The two size bounds use (4) and $`\mathop{\mathrm{tr}}(BB^*)\le C_2^2\sum_b w_b=O(R)`$.

## Integer exponents in one cluster

Round each time $t_b+\eta_b\delta_b x_b$ to a grid point $hj_b$ with $0\le j_b<m$, within $h$. Use the vector

~~~math
    Y'=-\sum_b \sigma_b A^{-1}
                   \big(e^{-hj_b A}v-e^{-t_b A}v\big).
~~~

The inverse exists since all real parts of the eigenvalues are positive. No bound on its norm is needed. Each summand is exactly the signed integral in (5) with upper limit $hj_b$. Thus $`\|Y'-Y\|\le C_2 lh`$ and, with $D=Y'-Y$, $`DD^*\preceq l^2 h K`$ by Cauchy–Schwarz on the short integration intervals. At fixed $R$, $`\|T^{-1}\|\le e^{R\|A\|}`$ and $l=O(R)$, so eventually

~~~math
     \|T^{-1}(Y'-Y)\|\le1,\qquad
     Y'(Y')^*\preceq C_6 d_0 J',\quad
       \mathop{\mathrm{tr}}J'=O(d_0),\quad\|J'\|=O(1)                   \tag{8}
~~~

with $J'=2J+2l^2h K$. Also $Y'$ is a fixed invertible linear transform of the signed reading in the selected coordinates, plus a translation depending only on the signs. That transform commutes with $T$.

## Smoothing without a cost for the ambient dimension

Let $Z$ be an independent standard real Gaussian. We show a domination of measures with $G_1$ another centered Gaussian independent of $Z$,

~~~math
       \mathcal L(Y'+TZ)
            \le \exp\big(C_7 d_0(1+\ln(1/\rho))\big)
                         \mathcal L(Z+G_1).                          \tag{9}
~~~

Only (6) and (8), $`K=I-TT^*`$, and the definition of $E$ are needed. Split into $E$ and $E^\perp$, where $TZ$ has independent Gaussian components with covariance restrictions $C_E,C_\perp$ of $`TT^*`$.

On $E^\perp$, $I/2\preceq C_\perp\preceq I$. Write $\varphi_C$ for the centered Gaussian density of covariance $C$. For each shift $y$ equal to the perpendicular component of $Y'$, (8) gives

~~~math
      \varphi_{C_\perp}(z-y)
                 \le e^{O(d_0)}\varphi_{I+J'_\perp}(z)
~~~

where $`J'_\perp`$ is the compression of $J'$. Indeed the log determinant cost is bounded by $`\tfrac12\mathop{\mathrm{tr}}J'+\mathop{\mathrm{tr}}K`$ using $-\ln t\le2(1-t)$ on $[1/2,1]$. For the exponents, $`y=(J'_\perp)^{1/2}w`$ with $`\|w\|^2\le C_6d_0`$. The squared norm of $`(I+J'_\perp)^{-1/2}z`$ is at most $`\|z-y\|^2+\|w\|^2`$ by the contraction with block row $`(I+J'_\perp)^{-1/2}[I,(J'_\perp)^{1/2}]`$. This proves the comparison uniformly in the shift.

On $E$, put $y=\Pi Y'$, $y_0=\Pi Y$. By (8), $`\|C_E^{-1/2}(y-y_0)\|\le1`$ and $`\|y\|^2=O(d_0)`$. Hence

~~~math
  \varphi_{C_E}(z-y)
    \le e^{O(d_0)} e^{-\|z\|^2/8}\,
                                \varphi_{4 C_E}(z-y_0).
~~~

In fact use half the quadratic exponent and $C_E\preceq I$ to extract $`e^{-\|z\|^2/8+\|y\|^2/4}`$. Use the remaining half and the unit bound on the normalized difference to move the center, paying the density prefactor $2^k$. Averaging the last Gaussian over the continuous parameters costs at most the bound in (6) by convolution. Absorb the fixed factor per dimension to normalize $`e^{-\|z\|^2/8}`$ on $E$. Together these comparisons prove (9) with covariance $`4I_E\oplus (I+J'_\perp)`$ on the right. In particular even if $`\|T^{-1}\|`$ is very large the density cost does not involve it.

Take $b$ independent blocks with potentially different prescribed signs. Let $p_a$ be the supremum density of

~~~math
             \sum_{i=0}^{a-1} T^i Y'_i+T^a Z .
~~~

Push (9) forward by $T^a$ and convolve with the preceding blocks. The extra independent Gaussian $T^aG_1$ cannot increase the supremum, so $p_{a+1}\le e^{C_7 d_0(1+\ln(1/\rho))}p_a$. An atom of mass $p$ before smoothing at the last step contributes density $p|\det T|^{-b}p_0$ at its center, where $p_0$ is the standard Gaussian peak. Therefore

~~~math
      -\ln p\ge b\left(mh-C_7 d_0(1+\ln(1/\rho))\right).              \tag{10}
~~~

This applies to atoms of the original reading since evaluation, the commuting transform and all the translations preserve equality. The cost divided by $R$ tends to zero by (3) and $x\ln(1/x)\to0$ at zero. Also $l=O(d_0)=o(R)$ in the same order of limits. With $b=\lfloor n/m\rfloor$, first choose $R$ large, then the unit sufficiently late and finally $n$ sufficiently large. Ignoring the last incomplete block proves (1).

## Several clusters

The same conclusions hold if $S$ is partitioned into a bounded number of clusters $S_b$ with moving centers $\theta_b$, in radians, and

~~~math
     z=e^{\mathrm i\theta_b}\exp(-h(a_z+\mathrm i w_z)),
        \qquad |w_z|\le C,\qquad
        \sum_{z\in S}a_z=1 ,
~~~

provided every weak limit of the rescaled angular measures $\sum_{z\in S_b}a_z\delta_{w_z}$ in each cluster is singular. We describe the changes in the proof.

Pass to a subsequence of fixed cluster count, taking weak limits and limits of all pairwise center distances divided by $h$ in $[0,\infty]$. Merge clusters at bounded rescaled distance. This preserves singularity after taking limits of the bounded changes in rescaled centers, since a finite sum of translates of singular measures is singular. By conjugation invariance we can now take centers in opposite pairs or at $0,\pi$ for self-conjugate clusters, adjusting them by $O(h)$ as necessary. Indeed conjugation permutes the groups separated by distances much larger than $h$.

Use the [rotation argument](the-critical-pressure-in-bounded-expanding-dimension.md#coordinates-that-survive-coalescence). For completeness, pass to a further subsequence on which every integer linear combination of the centers, reduced to its principal representative and divided by $h$, either has a finite limit or tends to infinity in absolute value. The combinations with finite limits form a subgroup of the integer lattice and their limits are additive, hence given by pairing with a fixed real vector. Subtract $h$ times that vector from the centers. The opposite pairs and self-conjugate centers are preserved by testing pair sums and twice each self-conjugate coordinate. Now all the finite limits are zero.

Let $K_0$ be the closed subgroup of the product of circles annihilated by those combinations, and let $`\omega_j=(e^{\mathrm i j\theta_b})_b`$. For fixed $R$ the measures

~~~math
               h\sum_{j\lt m}\delta_{(hj,\omega_j)}
               \ \longrightarrow
          \ dt\big|_{[0,R]}\otimes\text{Haar probability on }K_0
~~~

converge weakly. This follows by geometric summation on any time interval for each character, since the annihilator of $K_0$ is the original subgroup by integer diagonalization. Trigonometric approximation then gives convergence. In particular every point of $[0,R]\times K_0$ is approximated to any prescribed fixed accuracy by one of the samples, uniformly in the point, by a finite covering. The coordinate characters on $K_0$ are distinct by separation of the centers.

Form $G,A,v$ separately on each cluster as in the one-cluster proof, using complex coordinates and taking the conjugation-compatible real subspace of their direct sum. The symbols $A,v$ now denote the direct sums. Multiplication by phases $U(\omega)$ on the blocks is orthogonal on this real space for both $\omega\in K_0$ and $\omega=\omega_j$, and commutes with $A$. On the complexification, $`A+A^*`$ has the diagonal blocks $`v_bv_b^*`$ and zero off those blocks. Again $`\|A\|=O(1)`$, $`\|v\|^2=2`$. The actual step is $u(hj,\omega_j)$, with

~~~math
        u(t,\omega)=U(\omega)e^{-tA}v,\qquad
        T=U(\omega_m)e^{-D_0 A},\qquad |\det T|=e^{-D_0}.
~~~

Integration of $`uu^*`$ over $[0,D_0]$ with Haar phases gives $`K=I-TT^*`$ by character orthogonality and differentiation on each block. The proof of (3) applies block by block with the total trace unchanged by complexification. Use this integral in (4) and make (5) with the phase $\omega_b\in K_0$ at each selected point held fixed. Write $\omega_b^{\rm sel}$ for this phase to distinguish it from the actual discrete sequence. The derivative expansion, (6) and (7) hold unchanged.

### Discretization with moving phases

A small phase error need not stay small under $A^{-1}$. Instead take $F=(A+\eta I)^{-1}$ for $\eta>0$. Then $`\|F\|\le1/\eta`$ by accretivity and

~~~math
            \| (I-FA)v\|=O(\sqrt\eta).
~~~

Indeed on each complex block with the block indices suppressed,

~~~math
       Fvv^*F^*=F+F^*-2\eta FF^*\preceq(2/\eta)I .
~~~

Apply this to $\eta Fv$ and sum over the bounded number of blocks. The transform $-F$ is invertible and commutes with $T$.

Here are details ensuring the discretization cost is independent of the ambient dimension. Keep $R$ fixed, so $l\le C_8 R$ and $`\|T^{-1}\|\le e^{C_8 R}`$ for a fixed $C_8$. First round $x\in[0,1]^l$ to a finite mesh $\widetilde x$ so fine that
$`\|Y(x)-Y(\widetilde x)\|\le e^{-C_8 R}/4`$ by the bounded integrands. The number of mesh points times the number of sign assignments is at most $N_R$ depending only on $R$. We will arrange, for all of them,

~~~math
               \|Y'-Y(\widetilde x)\|\le
               \min(e^{-C_8R}/4,N_R^{-1/2}).
~~~

With $s_b=t_b+\eta_b\delta_b\widetilde x_b$ choose a sample $(hj_b,\omega_{j_b})$ near $(s_b,\omega_b^{\rm sel})$ and put

~~~math
      Y'=-\sum_b \sigma_b F
           \big(u(hj_b,\omega_{j_b})-u(t_b,\omega_b^{\rm sel})\big).
~~~

Using the exact target points first replaces each integrand of (5) by $FAu$, for error $O(l\sqrt\eta)$ since $e^{-tA}$ is contractive and commutes with $F$ and the phases. Choose $\eta$ sufficiently small at fixed $R$. Sampling to fixed accuracy $\delta$ then costs $O(l\delta/\eta)$ by the derivative and phase bounds. Choose $\delta$ sufficiently small and use the uniform approximation above for all sufficiently late units. Choices, including the rounding, are independent of the signs.

The sum of the outer products of these errors $Y'-Y(\widetilde x)$ over the entire mesh and all signs has trace at most one. Add twice this matrix to $2J$ and use (7) at the mesh points to obtain (8), including the operator bound. The estimate on $`\|T^{-1}(Y'-Y(x))\|`$ follows from the two rounding bounds. This proves (9) and (10) as before, giving (1) and (2) on several clusters.

Thus a positive limiting pressure at the critical weight would require log mass escaping this description. This proof leaves open the case of rescaled angular limits with an absolutely continuous part and the case where the number of separated clusters grows without bound.
