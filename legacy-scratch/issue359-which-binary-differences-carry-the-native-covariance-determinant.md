# Which binary differences carry the native covariance determinant?

Let $\mu$ be any probability law of finite affinely spanning support in $\mathbb R^d$. Write $C=\mathrm{Cov}(\mu)$, $v(z)=\Pr(U-U'=z)$ for independent samples, and $\epsilon_z=\mathrm{TV}(\mu,\mu(\cdot-z))$. All chains below use native vectors in characteristic zero. For the uniform law on $S$ this defect equals $1-|S\cap(S+z)|/|S|$.

## Directional bounds from maximal chains

For every nonzero $z$,
$$
 C\succeq\frac{\epsilon_z^{-2}-1}{12}\,zz^\top . \tag{1}
$$
For a finite nonempty uniform set $S$, partition it into maximal consecutive $z$-chains. Work separately in each coset of $\mathbb Zz$, starting a new chain after every gap. There are precisely $|S|\epsilon_z$ chains. A chain of length $\ell$ has covariance $(\ell^2-1)zz^\top/12$. Averaging these conditional covariances gives the factor $(\sum\ell^3/|S|-1)/12$. Jensen over chains gives $\sum\ell^3/|S|\ge\epsilon_z^{-2}$. For general $\mu$, let $S_t=\{y:\mu(y)>t\}$. It is a mixture of the uniform laws on the nonempty $S_t$ with probability weights $|S_t|\,dt$. Moreover $\epsilon_z$ is exactly the same mixture of their defects: integrate the pointwise identity for the difference of the two superlevel indicators in absolute value. Total covariance dominates the mean conditional covariance. Jensen for $e\mapsto e^{-2}-1$ proves (1).

For binary $S=A\{0,1\}^m$, $G=AA^\top$ and columns $a_i$, the two translates of the subword omitting $a_i$ give $\epsilon_{a_i}\le1/2$. In particular
$$
 \mathrm{tr}(C^{-1}G)\le\sum_i \frac{12\epsilon_{a_i}^2}{1-\epsilon_{a_i}^2}.
$$
More generally, if $d$ actual independent shifts form the columns of $V$ and their defects are $e_i<1$, Hadamard applied to $C^{-1/2}V$ gives
$|\det V|^2\prod_i(e_i^{-2}-1)\le12^d\det C$.

## Discarding near-periods

Define $C_{\rm keep}=\tfrac12\sum_{\epsilon_z>\delta} v(z)zz^\top$, with $0<\delta<1$. From $C=\tfrac12\sum v(z)zz^\top$ and (1),
$$
 \mathrm{tr}\!\left(C^{-1}(C-C_{\rm keep})\right)
 \le q=\frac{6\delta^2}{1-\delta^2}
                \Pr(0<|U-U'|,\ \epsilon_{U-U'}\le\delta).
 \tag{2}
$$
The squared norm $z^\top C^{-1}z$ is at most $12\epsilon_z^2/(1-\epsilon_z^2)$ whenever its coefficient is positive in (1). For $q<1$, the retained determinant is at least $(1-q)\det C$. Indeed the eigenvalues of the conjugated deleted matrix are nonnegative and their sum is at most $q$; the product of one minus each eigenvalue is at least one minus the sum. Even the universal choice $\delta=1/4$ retains at least $3/5$ of the determinant in every dimension.

This is a bound on the actual squared minors. Give every unordered $d$-subset of the finite difference labels probability proportional to the squared determinant of its columns $\sqrt{v(z)/2}\,z$. Cauchy–Binet gives normalizer $\det C$. The probability that the selected basis uses any discarded channel is exactly $1-\det C_{\rm keep}/\det C$, and hence is at most $q$. Labels can equally well be split into several columns carrying their pairwise conditional weights.

For the original support $S_m(x)$ in $\mathbb F_p$, suppose the native support differences lift faithfully. At logarithmic width in the high-order, slow-support regime of the [tensor overlap bound, (7)](../research/lehmer-mahler-measure/tensor-overlap-moments-for-the-original-binary-support.md), put $Y=|S_m(x)|$ and $\kappa=\ln Y/(m\ln2)$. For $\kappa$ sufficiently small, (7) gives $|B(1/4)|\le\kappa^{1/24}|B(1/2)|\le2Y\kappa^{1/24}$, where $B(t)=\{z:\epsilon_z\le t\}$. Each difference of two uniform endpoints has mass at most $1/Y$. Thus (2) at $\delta=1/4$ gives $q\le(4/5)\kappa^{1/24}$. This branch uses the uncapped native chains. At $m=2d$, a faithful native power word already has $Y\ge2^d$ and $\kappa\ge1/2$.

## Fair modular overlaps with native pair labels

Let $X$ have the law of the difference of two independent fair width-$m$ bit vectors. Its independent coordinates have probabilities $1/4,1/2,1/4$ at $-1,0,1$. Let $A$ be any real rank-$d$ matrix, $G=AA^\top$, and $Q=A^\top G^{-1}A$. For any event $E$ of the actual pair of words, of probability $\pi>0$, form $G_{\rm keep}=2\mathbb E[(AX)(AX)^\top\mathbf 1_{E^c}]$. The complete matrix equals $2\mathbb E[(AX)(AX)^\top]=G$, and
$$
 \mathrm{tr}(G^{-1}(G-G_{\rm keep}))
     \le 2\pi\big[d\ln2+2\ln(1/\pi)\big].                      \tag{3}
$$
The left side is $2\mathbb E[\|QX\|^2\mathbf 1_E]$. For a standard Gaussian $Z$ on the row space, $\exp(\|QX\|^2/2)=\mathbb E_Z\exp\langle Z,X\rangle$. Each signed bit has moment generating function $\cosh^2(t/2)\le e^{t^2/4}$, so averaging yields $\mathbb E\exp(\|QX\|^2/2)\le\mathbb E_Z e^{\|Z\|^2/4}=2^{d/2}$. Conditional Jensen proves (3). For an event of zero probability there is no loss.

Apply this to the actual modular difference $Z_x=\sum_{i<m}X_i x^i$. Write $\nu_x$ for its law, $u=\nu_x(0)$, and $h_{\rm f}(z)=\nu_x(z)/u$. At $m=\lceil\log_2p\rceil$ choose the full native polynomial $D$ at the double-width plateau in the [free-dilation theorem, (8)–(9)](../research/lehmer-mahler-measure/scattering-through-a-free-dilation-between-two-binary-words.md#an-upper-bound-from-the-original-word), and $A$ its width-$m$ remainder matrix in the integral power basis. In that theorem's slow-collision regime $-\ln u=o(m)$, $d=\deg D$. With $c=\ln(\sqrt{3/2}/1.003)>0$ and $\xi=o(1)$ the cited estimates at $L=1$ state precisely
$$
 \mathbb E h_{\rm f}(Z_x)=\frac{\sum_z\nu_x(z)^2}{u}\le e^{-(c-\xi)d}.
$$
For the event $E=\{h_{\rm f}(Z_x)\ge e^{-cd/2}\}$, Markov gives $\pi\le e^{-cd/4}$ once $\xi\le c/4$. Writing $\pi=e^{-cd/4}y$, $y\ln(1/y)\le1/e$, (3) bounds the deleted relative trace by
$$
 q_d=2e^{-cd/4}\big[d\ln2+cd/2+2/e\big].                       \tag{4}
$$
In particular, for large $d$ all modular channels of fair relative overlap at least $e^{-cd/2}$ together carry at most $q_d$ of the Cauchy–Binet basis probability. The matrix for each retained residue is $2\nu_x(z)\mathbb E[(AX)(AX)^\top\mid Z_x=z]$. It accounts for every native pair in that residue, even when different native differences have the same reduction. The archived native estimate (8) without (9) also gives the same assertion at any native power word of rank $d$, using its native difference law. The fair relative overlap in (4) and the total-variation defect in (1)–(2) use different laws and enter separately.

For $k=m-d\ge1$, $H=\ln M(D)$ and the original cancelled scattering quantity $I_{\rho,k}$, the [radial identity (11)–(13)](../research/lehmer-mahler-measure/how-binary-occupancy-in-one-interval-controls-mahler-measure.md#retaining-the-spectral-cancellation) consequently gives, if $q_d<1$,
$$
 \ln\det G_{\rm keep}-2kH+kd\ln\rho
 \ \le\ I_{\rho,k}\ \le\
 \ln\det G_{\rm keep}-2kH-\ln(1-q_d).
$$
At the radial limit the absolute logarithmic error from deleting all these large-overlap channels is $O(d e^{-cd/4})$ as $d\to\infty$. Controlling the determinant of the retained small-overlap differences still requires their native directions.

