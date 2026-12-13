# Independent modular labels on fair determinant bases

Let $p$ be prime, $x\in\mathbb F_p^\times$ and $X$ the difference of two independent fair width-$m$ binary words. Its coordinates independently have mass $1/2$ at zero and $1/4$ at either sign. Write $Z=\sum_{j<m}X_j x^j$ and $\nu(z)=\Pr(Z=z)$. The autocorrelation inequality gives $\nu(z)\le u=\nu(0)$; put $E=-\ln u$ and assume $E\ge1$. Let $A$ be any real rank-$d$ matrix on the original sites, $G=AA^\top$, and $y(X)=G^{-1/2}AX$. Then $\mathbb E[yy^\top]=I_d/2$.

An ordered determinant basis consists of $d$ actual word pairs, with density
$$
 \frac{2^d}{d!}\det[y(X_1),\ldots,y(X_d)]^2
 \tag{1}
$$
relative to the independent fair law. Equivalently, at a step with $r$ dimensions remaining, let $P_r$ be the orthogonal projection onto the complement of the earlier columns and draw the next original pair with density $2\|P_ry(X)\|^2/r$. Isotropy gives conditional mean one, and multiplying these densities verifies (1) by Gram–Schmidt. Zero residuals have zero selection probability. Cauchy–Binet therefore identifies the probability of any order-independent restriction with its fraction of the full Gram determinant. Coincident modular differences keep their separate word-pair columns.

For any past history and any prescribed residue $z$ of positive mass, the probability that the next label equals $z$ is at most
$$
 2\nu(z)\left[\ln 2+\frac{2}{r}\ln\frac1{\nu(z)}\right].          \tag{2}
$$
Indeed $Q_r=A^\top G^{-1/2}P_r G^{-1/2}A$ is an orthogonal projection of rank $r$. Gaussian linearization and $\mathbb E e^{tX_j}=\cosh^2(t/2)\le e^{t^2/4}$ give $\mathbb E e^{\|Q_rX\|^2/2}\le2^{r/2}$. Conditional Jensen on $Z=z$ proves (2); zero-mass residues never occur.

For each integer $1\le B<p$, the probability of a nonzero relation $\sum_{i=1}^d b_iZ_i=0$ with $|b_i|\le B$ is at most
$$
 6E(2B+1)^d e^{-E}.                                             \tag{3}
$$
For a fixed nonzero coefficient list, condition on the history up to but excluding its last nonzero coefficient. The required residue at that step is uniquely determined since the coefficient is invertible modulo $p$. On $0<t\le e^{-E}$, both $t$ and $t\ln(1/t)$ are increasing as $E\ge1$. Thus (2) is at most $6E e^{-E}$ for every history. Sum over the coefficient lists.

For the double-width native polynomial chosen by the [free-dilation estimate (8)–(9)](../research/lehmer-mahler-measure/scattering-through-a-free-dilation-between-two-binary-words.md#an-upper-bound-from-the-original-word), let $A$ be its original-width remainder matrix at $m=\lceil\log_2p\rceil$. In the slow regime $E=o(m)$ put $c=\ln(\sqrt{3/2}/1.003)$ and $q_d=2e^{-cd/4}[d\ln2+cd/2+2/e]$. The [relative trace estimate (4)](issue359-which-binary-differences-carry-the-native-covariance-determinant.md) shows, for $E/m$ sufficiently small, that the basis contains a label with $\nu(z)/u\ge e^{-cd/2}$ with probability at most $q_d$. On the event that every label passes the complementary strict cutoff, the prescribed residue in the preceding argument must have $\nu(z)<e^{-E-cd/2}$. Applying (2) with this smaller cap shows that the determinant fraction of bases simultaneously passing the cutoff and having no nonzero $B$-bounded modular relation is at least
$$
 1-q_d-6(E+cd/2)(2B+1)^d e^{-E-cd/2}.                         \tag{4}
$$
In particular suppose $d\to\infty$ and $E/d\to\infty$. The latter follows in the slow regime from $d\ll E/\ln(2+m/E)$ in the cited estimate. Set $T=\exp[(E-2\ln(1+E+d))/d]$, $B=\lfloor(T-1)/2\rfloor$. Eventually $T\to\infty$, $1\le B<p$ by $E\le\ln p$, and (4) tends to one. At each passing basis the $(B+1)^d$ modular sums of its labels with digits $0,\ldots,B$ are distinct. Their logarithmic number is at least $E-2\ln(1+E+d)-d\ln4=(1-o(1))E$ since $B+1\ge T/4$ for $T\ge2$. Each label is an actual difference of original words. The box uses repeated copies of those differences; realizing it by a single original binary word would require further information.

