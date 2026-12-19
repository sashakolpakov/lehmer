# Adding comparable structured and diffuse log masses by Gaussian observation

Let $\alpha$ run through nontorsion algebraic units with $H=\ln M(\alpha)\to0$. Write the members of a conjugation-invariant list of at most $r$ distinct contracting conjugates as

~~~math
         z_i=\exp(-h_i-2\pi\mathrm i\vartheta_i),\qquad
           0\lt h_i\le CH/r,\qquad h=\sum_i h_i,\qquad Q=\lceil r/H\rceil .
~~~

The integer $r$ can be an ambient upper bound on the size of the list. Use turns for angles. Split the list into two conjugation-invariant parts, allowing either to be empty. Constants are independent of the unit.

* On the **structured part**, $h_i\ge cH/r$ for a fixed $c>0$, each arc of length $c/r$ contains at most $C$ angles, and the integers $\lfloor Q\vartheta_i\rfloor\bmod Q$ belong to a bounded number of progressions of bounded rank and cardinality at most $Cr$. Cardinality counts distinct outputs in the cyclic group.
* On the **diffuse part**, each arc of length $H/r$ contains at most $C$ angles. Write $V$ for the real span in $\ell^2(\mathbb N_0)$ of the real and imaginary parts of $(z_i^j)_{j\ge0}$ from this part, and $u_j=\Pi_V e_j$. Assume

~~~math
                       \sum_{j\ge0}|\langle u_0,u_j\rangle|^4=o(H^3).
                                                                    \tag{1}
~~~

**Theorem.** For the pressure on the character torus of $\mathbb Z[\alpha]$, with angles $y_j$ in radians at $\alpha^j$ and Haar probability,

~~~math
   P(t)=\lim_{n\to\infty}\frac1n
         \ln\int \exp\left(t\sum_{0\le j\lt n}\cos y_j\right),
       \qquad
   \boxed{P(h)=o(H),\qquad P(t)\le(t-h)_++o(H)\quad(t\ge0).}         \tag{2}
~~~

In particular the two parts may have the **same contraction scale**. The [earlier addition argument](adding-the-pressure-bounds-for-grid-and-diffuse-conjugates.md) needed the diffuse space to have vanishing operator norm on the structured prefix. Here its norm can be close to one.

For example suppose $h_i\asymp H/r$ throughout and every arc of length $c/r$ contains a bounded number of angles. Suppose that after rounding, a bounded number of progressions as above cover some conjugation-invariant part and the rest has $o(r^3)$ equal pair sums, counting quadruples of indices modulo $Q$. Then (2) holds. Indeed the Poisson convolution calculation in [the scale estimate](one-structured-scale-or-concentration-in-short-arcs.md#estimating-interactions-between-scales) gives (1) by [Blaschke comparison](the-fourth-moment-from-products-of-conjugates.md#from-a-sum-of-poisson-kernels-to-a-blaschke-product) if the remaining mass is comparable with $H$. The calculation uses weights $O(1/r)$ and kernel widths comparable with $1/Q$. At each rounded difference modulo $Q$ the quadruple count is bounded by the equal-sum count by Cauchy–Schwarz. The kernel weights are bounded by $`O(Q/(1+\mathop{\mathrm{dist}}(a,Q\mathbb Z)^2))`$ at difference $a$, giving $o(1)$ after multiplication by $H/r^4$ and summation. A remainder of mass $o(H)$ can simply be discarded.

We prove two auxiliary facts. One controls the number of different cell averages of a nonlinear phase vector. The other gives the diffuse estimate on a finite prefix with Gaussian smoothing. We then combine them with the [progression argument](adding-the-log-masses-of-different-angular-progressions.md). All iterated limits below take $H\to0$ first at fixed block parameter $D$, then $D\to\infty$.

## Cell averages of a diffuse family of phases

Here $j,k$ are independent uniform sites of a finite set, and $r\to\infty$. We use $C_0$ as the common constant in this lemma, reserving $C$ for a covariance matrix. Let $a_j$ be real vectors with

~~~math
    \sup_j\|a_j\|=O(1),\qquad
    \mathbb E_j a_j a_j^*\preceq C_0 I/r,\qquad
    \mathbb E_{j,k}|\langle a_j,a_k\rangle|^4=o(1/r).               \tag{3}
~~~

For a partition into at most $C_0r$ cells and arbitrary fixed complex numbers $|b_j|\le C_0$, consider the conditional averages on those cells of

~~~math
                      b_j\exp(\mathrm i\langle a_j,x\rangle),
                            \quad \|x\|\le C_0\sqrt r .
~~~

**Lemma.** For any fixed positive accuracy in normalized $L^1$ the log covering number of these averages is $o(r)$, uniformly over such partitions and coefficients.

Discard cells of probability less than $\eta/r$ at a cost $O(\eta)$ in that norm. For retained cells $E$ of probability $p_E$ let $F(x)$ have coordinates $\sqrt{r p_E}$ times their respective averages, using real and imaginary parts. Thus $`\|F(x)\|\le C_0\sqrt r`$. Each coordinate is a sum of terms in the vector expression

~~~math
      F(x)=r\,\mathbb E_j\left[
             B_j\cos\langle a_j,x\rangle+B'_j\sin\langle a_j,x\rangle
                             \right].
~~~

Indeed $B_j,B'_j$ occupy the two coordinates of the cell and come from $b_j,\mathrm i b_j$ divided by $\sqrt{r p_E}$, with zero for discarded cells. Both families have bounded norm and second moment operator at most $O(1/r)$, with constants allowed to depend on $\eta$.

Choose **any** finitely supported law of $X$ in the ball. Use $U=(X,F(X))$, and for either family put $v_j=(a_j,0)$, $w_j=(0,B_j)$ or $(0,B'_j)$. Observe

~~~math
          Y_t=tU+W_t
~~~

with $W_t$ a standard Brownian motion independent of $U$. For a fixed $\delta>0$ average $t$ uniformly in $[\delta,2\delta]$. Write $m(y),C(y)$ for the conditional mean and covariance of $U$ at $Y_t=y$, suppressing the dependence on $t$. We will show

~~~math
   \mathbb E_{t,j,Y_t}\left|
      \mathop{\mathrm{Cov}}\left(e^{\mathrm i\langle v_j,U\rangle},
                    \langle w_j,U\rangle\mid Y_t\right)\right|=o(1).
                                                                    \tag{4}
~~~

The uniformity in the prior is important.

### A truncated covariance

Write $D_v$ for differentiation in $y$ in direction $v$. Conditional probabilities are proportional to their prior weights times $`e^{\langle y,U\rangle-t\|U\|^2/2}`$. Thus $D_v m=Cv$. Put $T_l=\partial_{y_l} C$, the matrices of third centered moments with the last index $l$. Along the observation process, with $`dB=dY_t-m\,dt`$, we have

~~~math
         dm=C\,dB,\qquad dC=\sum_l T_l\,dB_l-C^2\,dt .
~~~

Indeed the path up to $t$ gives the same posterior as $Y_t$ by the Gaussian increment densities. Thus $B$ is a continuous martingale of identity quadratic variation per unit time. The conditional moments of $U$ and $`UU^*`$ are martingales with diffusion coefficients given by their $y$ derivatives. Subtracting $`mm^*`$ from the second gives the displayed drift by the product rule. All variables for each prior have bounded moments on the indicated interval. Taking traces and integrating from zero gives

~~~math
        \mathbb E_{t,Y_t}\mathop{\mathrm{tr}}(C^2)=O_\delta(r).
                                                                    \tag{5}
~~~

For fixed $L\ge1$ set $R=(I+C/L)^{-1}$, $J=CR=L(I-R)$. Differentiation gives $\partial_l J=RT_lR$. The drift of $J$ is

~~~math
              -R C^2 R-L^{-1}\sum_l R T_l R T_l R .
~~~

This follows by the second-order inverse expansion, or by differentiating $R(I+C/L)=I$ twice. Both terms are negative semidefinite. Since $0\preceq R\preceq I$, $`\|RT_lR\|_{\rm HS}^2\le\mathop{\mathrm{tr}}(RT_lRT_lR)`$. Integrating the trace from zero and using $`\mathop{\mathrm{tr}} J_0\le\mathbb E\|U\|^2`$ yields

~~~math
      \mathbb E_{t,Y_t}\sum_l\|\partial_l J\|_{\rm HS}^2=O_\delta(Lr).
                                                                    \tag{6}
~~~

Here the Hilbert–Schmidt norm is the Euclidean norm of the array of entries.

We claim for each fixed real $s$ that

~~~math
       \mathbb E_{t,j,Y_t}|w_j^* C(Y_t+s v_j) v_j|=o(1).             \tag{7}
~~~

First work at the unshifted observation. For any real numbers $|\lambda_j|\le1$ the tensors

~~~math
       \mathbb E_j\lambda_j w_j\otimes v_j,\qquad
       \mathbb E_j\lambda_j w_j\otimes v_j\otimes v_j
~~~

have squared norm $o(1/r)$. For the second use Cauchy–Schwarz on the pair sum, since $\mathbb E_{j,k}|\langle w_j,w_k\rangle|^2=O(1/r)$ and (3) holds. For the first, $w_j,w_k$ are orthogonal unless the sites share a retained cell. On a cell $E$ their inner product has magnitude at most $C_0^2/(rp_E)$. Thus its absolute first moment is $O(1/r)$ and, by boundedness, its absolute $4/3$ moment is $O(1/r)$. Use Hölder with the fourth moment in (3). Choosing the signs after observing the matrices, (5) and (6) now give

~~~math
  \mathbb E_{t,j,Y_t}|w_j^*C v_j|=o(1),\qquad
  \mathbb E_{t,j,Y_t}|w_j^*(D_{v_j}J)v_j|=o_L(1).
~~~

Both quantities inside the absolute values are bounded in $L^2$ for fixed $L$. For the first use boundedness of $w_j$ and $`\mathbb E_j v_jv_j^*\preceq C_0I/r`$ in (5). For the second bound the absolute value by a constant times $`\|D_{v_j}J\|_{\rm HS}`$ and use the same second moment in (6).

Finally $0\preceq C-J\preceq C^2/L$. The two second moment bounds for $w_j,v_j$ and (5) give

~~~math
         \mathbb E_{t,j,Y_t}|w_j^*(C-J)v_j|=O_\delta(1/L)
~~~

by Cauchy–Schwarz in the positive form $C-J$. Its $L^2$ norm is bounded independently of $L$ because $(C-J)^2\preceq C^2$.

The density ratio of $Y_t+s v_j$ against $Y_t$ has bounded third moment uniformly for $s$ in compact intervals. Conditional on $U$ this is the elementary Gaussian shift formula with covariance $tI$, and averaging follows by conditional Jensen. Hence each $L^1$ estimate above transfers to that shift with a constant times its one-third power times the two-thirds power of the $L^2$ bound, by interpolation and Hölder. Apply the fundamental theorem of calculus to $`w_j^*J(y+s v_j)v_j`$ along the segment from $y$. The derivative term is $o_L(1)$ in averaged absolute value uniformly along it. The endpoint replacements of $J$ by $C$ cost $O_\delta(L^{-1/3})$ for bounded $s$. Let $L\to\infty$ to prove (7), uniformly on each such interval.

### From real shifts to characters

Let $Z_j=\langle v_j,U-Y_t/t\rangle$. Its unconditional law at a fixed $t,j$ is Gaussian with variance bounded in terms of $\delta$. For a real $s$ set $M_s(y)=\mathbb E(e^{sZ_j}\mid Y_t=y)$. Exponential tilting of the posterior and the derivative of $m$ give

~~~math
   \mathop{\mathrm{Cov}}(e^{sZ_j},\langle w_j,U\rangle\mid Y_t=y)
     = M_s(y)\int_0^s w_j^* C(y+a v_j)v_j\,da .
~~~

If $p_t$ denotes the density of $Y_t$, then
$`M_s(y)p_t(y)=e^{s^2\|v_j\|^2/(2t)} p_t(y+s v_j)`$ by completing the square. Consequently (7), with shifts $a-s$, makes the averaged absolute covariance $o(1)$.

Finite complex linear combinations of $e^{sZ_j}$ with real $s$ approximate $e^{\mathrm i Z_j}$ in $L^2$ to any fixed accuracy uniformly over these variances. First truncate the Taylor series, using Gaussian exponential moments. Then replace each power $z^k$ by $((e^{a z}-1)/a)^k$ for small positive $a$, using the same domination. The averaged covariance error is bounded by a constant times that accuracy since $\mathbb E_j\mathbb E|\langle w_j,U\rangle|^2=O(1)$. Multiplying by the known unit phase from $Y_t/t$ proves (4).

Taking the scalar product of $F$ with its centered version conditional on $Y_t$, the representation of $F$ and (4) give

~~~math
                  \mathbb E_{t,Y_t}\mathop{\mathrm{tr}}
                        \mathop{\mathrm{Cov}}(F(X)\mid Y_t)=o(r).
~~~

For a uniform prior on a packing of outputs at distance $\epsilon\sqrt r$ this gives decoding error $o(1)$ from the nearest point to the posterior mean. On the other hand the mutual information between $U$ and $(t,Y_t)$ is at most $`\mathbb E t\|U\|^2/2=O(\delta r)`$ by comparison with the independent Gaussian of covariance $tI$ at each $t$. If the packing has size $m$, recording the error indicator and the correct label on error bounds the conditional entropy by $\ln2+o(1)\ln m$. Hence $(1-o(1))\ln m\le O(\delta r)+\ln2$. Sending $\delta\downarrow0$ proves the packing bound. A maximal packing covers in the Euclidean norm and hence in normalized $L^1$ after dividing by $\sqrt r$. Taking $\eta$ sufficiently small proves the lemma.

## A finite Gaussian estimate on the diffuse list

Discard a part with log mass $o(H)$ by Lipschitz continuity, passing to subsequences. We can assume that the diffuse mass $g$ and the structured mass are both comparable with $H$. With just a diffuse part use [the fourth moment theorem](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md). With just a structured part use the argument below from [the structured prefixes](#the-structured-prefixes) onwards, omitting the diffuse factors and taking the diffuse phase identically one. When $r$ stays bounded the progressions all merge so in that case the required list of averages is just the constant one. In the mixed case $r\to\infty$, for instance by (1) and the frame bounds below.

Let $A$ be the adjoint on $V$ of the left shift. Thus $u_{j+1}=Au_j$, $|\det A|=e^{-g}$, $`\sum_{j\ge0}u_j u_j^*=I`$, $`I-AA^*=u_0u_0^*`$ and $`\|u_j\|^2\le\|u_0\|^2=1-e^{-2g}`$. For $N=DQ$ with $D$ a positive integer put

~~~math
          a_j=H^{-1/2}A^{-N}u_j,\qquad
          Z_{\rm d}=\mathbb E_G
              \exp\left(g\sum_{0\le j\lt N}\cos\langle a_j,G\rangle\right)
~~~

for a standard real Gaussian $G$ on $V$. We prove

~~~math
             \limsup_{D\to\infty}\limsup_{H\to0}
                        \frac{\ln Z_{\rm d}}{NH}\le0,               \tag{8}
~~~

and (3) for these $a_j$ on the prefix at each fixed $D$.

First $`\|A^{-N}\|=O_D(1)`$. Write $\mathcal B$ for the Blaschke product of the diffuse list. At radius $\rho=\exp(-K H/r)$ with $K>2C+2$ fixed, each factor has modulus bounded away from zero, since the radial distance to the zero is at least a fixed multiple of $H/r$ and the minimum modulus on the circle occurs at the same angle. The sum of one minus the squared moduli is $O(1)$, using the formula

~~~math
         \frac{(1-|z|^2)(1-\rho^2)}{|1-\bar z y|^2}
             \ll_K \frac{(H/r)^2}{(H/r)^2+
                       \mathop{\mathrm{dist}}(\arg y,\arg z)^2},
                           \qquad |y|=\rho ,
~~~

and the occupancy bound on arcs of length $H/r$. Thus $|\mathcal B|\gg1$ there. By [truncated Blaschke inversion](adding-the-pressure-bounds-for-grid-and-diffuse-conjugates.md#a-degree-criterion-with-no-spacing-hypothesis), the inverse of multiplication by $\mathcal B$ truncated to the first $N$ coefficients has norm $O(\rho^{-N})=O_D(1)$. Indeed rescaling the coefficients by $\rho^j$ gives the truncation of $`1/\mathcal B(\rho\,\cdot)`$ for this inverse. By the projection formula this means the squared norm of projection from the prefix to $V$ is at most $1-c_D$ with $c_D>0$. Hence $`A^NA^{N*}=I-\sum_{j<N}u_j u_j^*\succeq c_D I`$.

The norm and operator estimates of (3) follow immediately. For the fourth moment take $p_j=u_j/\sqrt H$. By the [weighted projection calculation](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#a-uniform-fourth-moment-for-weighted-projections) at constant weight and (1), $\sum_{k\ge0}|\langle p_j,p_k\rangle|^4=o(1/H)$ uniformly in $j$. Thus the Hilbert–Schmidt norm squared of $`\mathbb E_{j<N}(p_j\otimes p_j)(p_j\otimes p_j)^*`$ is $o(1/r)$. Applying $A^{-N}\otimes A^{-N}$ on the left and its adjoint on the right proves the claim for $a_j$. In particular $r$ must tend to infinity since the positive tensor second moment for $p_j$ has trace bounded below for fixed $D$ by $`\|A^{-N}\|=O_D(1)`$ and $`\|u_0\|^2\asymp H`$, and rank at most $r^2$.

### Bounding the gain at the first site

Fix $0<\lambda<1$, $t=\lambda g$ and $\epsilon>0$ with $T=t(1+\epsilon)<g$. At each length $1\le M\le N$ use columns $H^{-1/2}A^{-M}u_j$, $0\le j<M$. Let $F_M(\mathbf s)$ be the Gaussian exponential cosine integral on these columns with couplings $s_j$. Maximize

~~~math
                   \ln F_M(\mathbf s)
                       -\sum_{j\lt M}(s_j-t)^2/(2\epsilon t)
~~~

over $s_j\ge0$, and denote the value by $L_M$, with $L_0=0$. At a maximum $s_j=t(1+\epsilon m_j)$ with $m_j$ the tilted cosine means in $[0,1]$. Nonnegativity follows by expanding the exponentials into characters with nonnegative coefficients and taking Gaussian expectations. The quadratic penalty ensures existence and no maximizing coordinate can be zero. Removing the first site restores exactly the shorter columns. By convexity in its coupling,

~~~math
                          L_M-L_{M-1}\le T m_0.                     \tag{9}
~~~

We show that $m_0$ is arbitrarily small when $M/Q$ is sufficiently large, uniformly up to the fixed $D$ in the inner limit. We do not assume monotonicity of the maximizing means.

For any nondecreasing $y_j\in[0,1]$ on the prefix with $m_j\le y_j$, use

~~~math
       K=T\sum_{j\lt M} y_j u_j u_j^*+(T+H)A^M A^{M*},\qquad
       d_i=\langle u_i,K^{-1}u_i\rangle .
~~~

Here $c_D H I\preceq K\preceq(T+H)I$. Its weights divided by $H$ are nondecreasing on the half-line and bounded, with the constant terminal weight $(T+H)/H$. Thus uniformly in these choices

~~~math
          \sum_{j\ge0}|\langle u_j,K^{-1}u_i\rangle|^4=o_D(1/H).
~~~

The [weighted argument](the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#a-uniform-fourth-moment-for-weighted-projections) applies because it uses the positive lower bound only for the **operator** $K/H$ when approximating its inverse by polynomials. Zero initial weights are allowed.

Translate the Gaussian integration contour for the mean of the first harmonic at site $i$ by the imaginary multiple of the real vector $`\sqrt H A^{M*}K^{-1}u_i`$. This changes the angles by imaginary increments $\mathrm i w_j$ with $w_j=\langle u_j,K^{-1}u_i\rangle$. The Gaussian cost in the log is $`H\|A^{M*}K^{-1}u_i\|^2/2`$. The integrals are entire with Gaussian decay on bounded translates. Taking absolute values increases the couplings by $\delta_j=s_j(\cosh w_j-1)$. Maximality bounds the increase of $\ln F_M$ by $\sum_{j<M}(m_j\delta_j+\delta_j^2/(2\epsilon t))$. Since $|w_j|=O_D(1)$, the fourth moment makes all errors after the quadratic terms $o_D(1)$. Therefore

~~~math
 \ln m_i\le -d_i+\tfrac12 H\|A^{M*}K^{-1}u_i\|^2+
                       \tfrac12 T\sum_{j\lt M}y_j w_j^2+o_D(1)
              \le -d_i/2+o_D(1).                                  \tag{10}
~~~

Choose a common positive error $\gamma=o_D(1)$ in (10). Replace $y_i$ by $\min(1,\exp(-d_i/2+\gamma))$ simultaneously on the prefix. This map preserves the upper bound on the means and is increasing in the input by inverse order. Its outputs are nondecreasing in $i$, because $`K-AKA^*\succeq0`$ by the nondecreasing weights, making $K^{-1/2}AK^{1/2}$ a contraction. Starting from ones and iterating gives a decreasing limit fixed point $y$ by continuity.

Suppose $m_0\ge b>0$. Then $K\succeq Tb I$ and $`d_M\le\|u_M\|^2/(Tb)\le r/(MTb)`$ since the squared column norms decrease and sum to $\dim V\le r$. Set $y_{-1}=0$. The determinant and trace of the squared singular values of $K^{-1/2}AK^{1/2}$ give

~~~math
 \begin{aligned}
     1-e^{-2g}
       &\le \mathop{\mathrm{tr}}((K-AKA^*)K^{-1})
       \\ &=T\sum_{i\lt M}(y_i-y_{i-1})d_i+(T+H-Ty_{M-1})d_M
       \\ &\le 2T(1+\gamma)+(T+H)r/(MTb).
 \end{aligned}
~~~

Indeed $d_i/2\le-\ln y_i+\gamma$ at the fixed point and the decreasing integrand $-\ln y$ has integral one on $[0,1]$. Since $T/g<1$ is fixed and $g\asymp H$, this is impossible for $M\ge D_0 Q$ with $D_0$ sufficiently large depending on $b,\lambda,\epsilon$ and the mass comparison. First take $H$ sufficiently small at fixed $D\ge D_0$.

Summing (9) gives $L_N\le T(D_0 Q+bN)$ up to one extra site. The log integral at constant coupling $t$ is at most $L_N$. Let $D\to\infty$, $b\downarrow0$ and finally $\lambda\uparrow1$, using the elementary bound $N(g-t)$ for the last change. This proves (8).

## The structured prefixes

Pass to subsequences and use the [merging and Bohr set estimates](adding-the-log-masses-of-different-angular-progressions.md#merging-and-a-counting-estimate). Symmetrize the progressions, add the generator $1$ of length one to handle conjugate angles, and assign conjugate pairs together. Discard components of size $o(r)$, at cost $o(H)$, and merge pairs of progressions when their sumset is $O(r)$ along the subsequence. After a bounded number of choices we have symmetric progressions $P_1,\ldots,P_q$ of size $O(r)$, supporting disjoint lists of sizes $r_i\asymp r$ and masses $g_i\asymp H$. For distinct indices $|P_i+P_l|/r\to\infty$.

We record the fixed-parameter version of the [common grid construction](adding-the-log-masses-of-different-angular-progressions.md#choosing-all-the-grids-at-a-common-scale). In each progression lattice the small ball can now have fixed radius $\sigma/3$, and contains $\gg 1/H$ points by the Bohr set bound with fixed parameter and $|P_i|=O(r)$. Their first coordinates are separated by $\gg H$ by the fixed occupancy bound. After passage to a subsequence the successive minima either tend to zero or are bounded below. The first tends to zero by packing. Take the subspace spanned by the short independent vectors whose lengths tend to zero. Only $O(1)$ translates of this subspace meet the ball in lattice points since differences outside it have length bounded below. The projection of the first coordinate vector onto the subspace consequently has length bounded below, by the count and separation of first coordinates.

Choose a common positive $\tau_0\to0$ much larger than all lengths tending to zero in these bases. Rescale the projected vectors to first coordinate $\tau_0$ and round their coefficients in the short bases. The rounding costs $o(\tau_0)$ in norm. Thus the resulting grid denominators satisfy $m_i/Q\sim\tau_0$ and the distances of $m_i\vartheta$ to integers on list $i$ are $O(\tau_0)$. In the [grid coordinates](the-sparse-pressure-on-arbitrarily-many-angular-grid-channels.md#coordinates-and-poisson-points), the rescaled angular errors are now bounded, the cap on the weight in a residue is bounded, and $\Delta_i=m_i g_i/r_i\to0$.

Use the same real columns as in [the individual Gaussian integral](adding-the-log-masses-of-different-angular-progressions.md#a-gaussian-integral-on-each-grid) and independent Gaussians $G_i$ of covariance $D^{-2}I$ in dimension $r_i$,

~~~math
       V_{i,j}=A_i^{-1} e^{(N-j)(g_i/r_i)A_i}p_{i,j\bmod m_i},
       \qquad f_i(j)=e^{\mathrm i\langle G_i,V_{i,j}\rangle},
       \qquad
       Z_i=\mathbb E\exp\left(g_i\sum_{j\lt N}\Re f_i(j)\right).
~~~

Here $A_i,p_{i,b}$ denote the grid matrix and its channel vectors. We need the following conclusions.

1. Each $\ln Z_i/(NH)$ has iterated upper limit zero. Indeed the [single-block estimate](adding-the-log-masses-of-different-angular-progressions.md#a-gaussian-integral-on-each-grid) applies along any diagonal sequence with $D\to\infty$ sufficiently slowly that $D=o(\ln(1/\Delta_i))$ for all $i$. This implies the iterated bound, since any positive iterated upper limit would allow a contradicting diagonal with these conditions. The tail sum of squared column norms from $j=N$ onwards is $O(r_i/g_i)$ by the exponential decay in those coordinates.
2. At each fixed $D$ and fixed accuracy $\eta>0$, for $`\|G_i\|\le\sqrt{r_i}`$ the functions $f_i$ can be approximated in normalized $L^1$ to accuracy $\eta$ by functions of modulus one on partitions $\mathcal P_i$ with

~~~math
          |\mathcal P_i|=O_{D,\eta}(r),\qquad
          \max_{\substack{U\in\mathcal P_i,\ V\in\mathcal P_l\\i\ne l}}
                     |U\cap V|/N=o_{D,\eta}(1/r).                    \tag{11}
~~~

Indeed in the [phase approximation](adding-the-log-masses-of-different-angular-progressions.md#approximating-the-phase-vectors) the coefficient and derivative norms are $O_D(1)$ since all grid errors are bounded. Use a sufficiently small fixed time and Bohr mesh depending on $D,\eta$. The number of cells is $O_{D,\eta}(|P_i|)$ and the intersection probabilities are at most $4/|P_i+P_l|$ by Parseval. These are (11). None of the partitions depend on the Gaussian draws.

## Combining the integrals

Write $f_{\rm d}(j)=\exp(\mathrm i\langle G,a_j\rangle)$ for the diffuse phase, independent of the structured Gaussians. We need a short list approximating, on the cells of each $\mathcal P_i$, the averages of

~~~math
                            f_{\rm d}\prod_{l\ne i} F_l ,
~~~

where the $F_l$ are arbitrary functions of modulus at most one on their own partitions and $`\|G\|\le D\sqrt r`$. For each fixed accuracy and fixed $D,\eta$ the log covering number in normalized $L^1$ is $o(r)$.

To prove this, round the other structured values to a fixed sufficiently fine mesh in the unit disk. For each $l\ne i$, retain its cells independently with a small **fixed** probability $p$ and divide retained values by $p$, replacing the others by zero. Leave $f_{\rm d}$ alone. Conditional on all functions, the new averages are unbiased for the rounded averages. Their expected squared error, averaged over the cells $U$ of $\mathcal P_i$ with weights $|U|/N$, is at most

~~~math
       2p^{-(q-1)}\sum_{l\ne i}\sum_{U\in\mathcal P_i}
                     \sum_{V\in\mathcal P_l}
                       \frac{|U\cap V|^2}{N |U|}=o(1).
~~~

Indeed different sites have zero covariance unless they agree on some other structured cell. Use (11) on one intersection factor and sum the other. There is a choice with $o(1)$ error and at most twice the expected number of retained cells. If there are $m=O_{D,\eta}(r)$ cells on the other partitions, the log number of choices with rounded labels is $O(pm(1+\ln(1/p)))$ by the binomial bound, allowing dependence on the fixed mesh. With no other partitions just take the coefficient one.

For each such choice the rescaled product of structured functions gives fixed coefficients bounded by $p^{-(q-1)}$. Apply the cell average lemma using (3) for the diffuse columns. Its uniform $o(r)$ log cost applies to **each** choice. Project the resulting approximants to the unit disk, which only improves the distance to the original averages. Take the upper limit after dividing the total log count by $r$, then send $p\downarrow0$. This proves the claim.

Put $s=g+\sum_i g_i=h-o(H)$. We will show

~~~math
 \limsup_{D\to\infty}\limsup_{H\to0}\frac1{NH}
       \ln\mathbb E \exp\left(s\sum_{j\lt N}
                        \Re\left(f_{\rm d}(j)\prod_i f_i(j)\right)\right)
                     \le0.                                         \tag{12}
~~~

First restrict to $`\|G\|\le D\sqrt r`$ and all $`\|G_i\|\le\sqrt{r_i}`$. At large $D$ the complement contributes negligibly, since Gaussian squared-norm tails cost $\exp(-c'D^2r)$ and $sN=O(Dr)$. For each structured $i$ use the approximations in (11), then the short list at accuracy $\eta$, then restore $f_i$. For some list member $b_i$ of modulus at most one,

~~~math
      \mathbb E_{j\lt N}\Re\left(f_{\rm d}(j)\prod_l f_l(j)\right)
                 \le \mathbb E_{j\lt N}\Re(b_i(j)f_i(j))+O_q(\eta).
~~~

Apply these estimates to the terms with coefficients $g_i$ in the exponent. Leave the term with coefficient $g$ unchanged. Sum over the list choices and remove the Gaussian restrictions for an upper bound. **Integrate the diffuse Gaussian first.** For any fixed complex $b(j)$ of modulus at most one, its integral with exponent $g\sum_{j<N}\Re(b(j) f_{\rm d}(j))$ is bounded by $Z_{\rm d}$ by expansion into characters, since all Gaussian characteristic values are nonnegative. This works with $b=\prod_i f_i$ after fixing the structured draws. The other integrals now separate and are at most $\prod_i Z_i$ by the same positivity. The list count costs $\exp(o(r))$ for fixed $D,\eta$. Let $\eta\downarrow0$ after the inner limit and use (8) and the individual grid bounds. This proves (12).

## Return pressure

For a signed Poisson process of intensity $s$ per site let $X_j$ denote the signed counts. Write $\mathbb Q_N$ for its unconditioned prefix law, and $\mathbb P_N$ for the prefix marginal when conditioning the process on $[0,n)$, $n>N$, to return at $\alpha$. Put

~~~math
       W=\tfrac12\left\|\sum_{j\lt N} X_j a_j\right\|^2+
            \frac1{2D^2}\sum_i\left\|\sum_{j\lt N} X_j V_{i,j}\right\|^2.
~~~

Expanding the exponential in (12) and integrating the Gaussians gives $\ln\mathbb E_{\mathbb Q_N}e^{-W}\le -Ns+o(NH)$ in the iterated sense. Each sum in $W$ is the negative of the corresponding tail on a return, because its coordinates are linear combinations of conjugate readings. By the [conditional signed covariance identity](adding-the-pressure-bounds-for-grid-and-diffuse-conjugates.md#the-law-of-a-prefix-conditioned-on-a-return), the second moment matrix of the whole signed vector under the return law is at most $sI$. The diffuse tail has $`\sum_{j\ge N}\|a_j\|^2=\dim V/H`$ by the frame identity. Together with the grid tail estimates this gives $\mathbb E_{\mathbb P_N}W=O(r)=o(NH)$ in the same limits, uniformly in $n>N$.

Thus $D_{\rm KL}(\mathbb P_N\Vert\mathbb Q_N)\ge-\ln\mathbb E_{\mathbb Q_N}e^{-W}-\mathbb E_{\mathbb P_N}W\ge Ns-o(NH)$. The [prefix comparison](adding-the-log-masses-of-different-angular-progressions.md#the-prefix-conditioned-on-a-return) bounds its density ratio by $e^{Ns}F_{n-N}(s)/F_n(s)$, with $F_n$ the torus integral in (2). Iterating the resulting log increment bound and taking $n\to\infty$ at fixed unit before the two block limits proves $P(s)=o(H)$. Pressure is increasing and 1-Lipschitz, giving (2).

This adds all the listed masses even with overlapping time scales. It still requires the structured progressions to have bounded rank and size $O(r)$ with the stated occupancy, and the remainder to satisfy (1) and its own occupancy condition. No uniform decomposition of general contracting lists into these parts is proved here.
