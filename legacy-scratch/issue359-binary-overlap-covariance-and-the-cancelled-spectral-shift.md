# What labelled binary overlaps recover from the native scattering determinant

Let $P$ be the minimal polynomial of an algebraic unit $\beta$, of degree $d$. For $m=d+k$ with $k\ge1$, let $A$ have as columns $a_i$ the integral power-basis coordinates of $\beta^i$, $0\le i<m$. Put $G=AA^\top$, $D_k(P)=\det G$, $S=A\{0,1\}^m$, and $Y=|S|$. Write $C$ for the real covariance matrix of the uniform law on $S$. The transpose, the determinant and all lift vectors below refer to the integral power basis, or equivalently to any unimodular change of it.

**Uniform endpoint law.** Both matrices are positive definite since $0,a_0,\ldots,a_{d-1}$ are affinely independent. The following comparison holds:
$$
 \left(\frac{d}{8m}\right)^d D_k(P)\le \det C\le
 \left(\frac{m}{4d}\right)^d D_k(P).                                  \tag{1}
$$
Complementing every bit gives the centre $c=A\mathbf1/2$ for the uniform law. If $s=Aw$, then $\|G^{-1/2}(s-c)\|^2\le m/4$ since $A^\top G^{-1}A$ is an orthogonal projection. Averaging gives $\mathrm{tr}(G^{-1}C)\le m/4$. For each site $i$ let $B_i$ be the set of sums omitting that site. Since $S=B_i\cup(B_i+a_i)$, we have $|B_i|\ge Y/2$. For every real row vector $v$, the sum of the squares of $v(y-c)$ and $v(y+a_i-c)$ is at least $|va_i|^2/2$. Summing over $y\in B_i$ counts each point of $S$ at most twice, giving $vCv^\top\ge |va_i|^2/8$. Thus $a_i^\top C^{-1}a_i\le8$, and $\mathrm{tr}(C^{-1}G)\le8m$. Applying arithmetic-geometric mean to both positive conjugated matrices gives (1).

**Finite-field observations.** Let $x$ be a reduction of $\beta$ in $\mathbb F_p$ and $\pi$ its reduction map on the order. First suppose $\pi$ is injective on $S-S$. For each $z\in\pi(S-S)$ write $\widetilde z$ for the coordinates of its unique lift in $S-S$. Let $h(z)=|\pi S\cap(\pi S+z)|/Y$ be the actual support overlap. For the fair binary endpoint $W$ modulo $p$, put $u=\Pr[W=W']$ and $h_{\rm f}(z)=\Pr[W-W'=z]/u$, taking independent copies. Then exactly
$$
 C=\frac1{2Y}\sum_z h(z)\widetilde z\widetilde z^\top,\qquad
 G=2u\sum_z h_{\rm f}(z)\widetilde z\widetilde z^\top.              \tag{2}
$$
The sums run over actual differences. For two independent uniform endpoints the difference law has mass $h(z)/Y$, and its second moment is twice $C$. For the fair bits the native covariance is $AA^\top/4$ by independence, so the second moment of the fair difference is $G/2$.

If $\pi$ is only injective on $S$, each endpoint $s$ still has a native label $\ell(s)$. In either sum in (2) replace $\widetilde z\widetilde z^\top$ by the conditional expectation of $(\ell(s)-\ell(t))(\ell(s)-\ell(t))^\top$ given $s-t=z$, under the corresponding uniform or fair endpoint-pair law. This restores exactly (2) by conditioning. Without even endpoint injectivity one must retain the native endpoint or word lifts and their conditional distributions; the uniform distribution on modular endpoints can then differ from the native uniform distribution.

**Scattering.** Write $H=\ln M(P)$. Fold the roots of $P$ into the closed disk by replacing each $|\alpha|>1$ by $1/\overline\alpha$. For $0<\rho<1$ let $W_\rho$ be the squared scattering Hankel operator from those folded roots, and $Q_k$ the projection onto indices $k,k+1,\ldots$. The finite-section Borodin–Okounkov identity and radial bound in the occupancy paper give
$$
 I_{\rho,k}=\ln\frac{\det(1-Q_kW_\rho Q_k)}{\det(1-W_\rho)},\qquad
 0\le \ln D_k(P)-2kH-I_{\rho,k}\le-kd\ln\rho.
$$
Consequently the determinant of the fair labelled matrix in (2) gives $\lim_{\rho\uparrow1} I_{\rho,k}=\ln\det G-2kH$. At $m=2d$, (1) gives $d\ln2\le\ln D_d(P)-\ln\det C\le d\ln16$. With the specific cutoff $\rho=e^{-1/d}$ one obtains
$$
 \ln\det C-2dH+d(\ln2-1)\le I_{e^{-1/d},d}
                     \le\ln\det C-2dH+d\ln16 .
$$
These formulas retain the difference of the two logarithmic determinants. The scalar moments $\sum_z h(z)^b$ sum unlabelled values and omit the native vector weights in (2). An upper bound on the latter covariance determinant from the scalar overlap estimates remains to be proved. [The archived occupancy identity and its radial estimate, equations (11)–(13)](../research/lehmer-mahler-measure/how-binary-occupancy-in-one-interval-controls-mahler-measure.md#retaining-the-spectral-cancellation).
