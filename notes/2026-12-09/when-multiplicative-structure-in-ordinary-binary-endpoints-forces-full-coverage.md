# When multiplicative structure in ordinary binary endpoints forces full coverage

Write \(S_n(y)=\{\sum_{i<n}b_i y^i:b_i\in\{0,1\}\}\) in \(\mathbb F_p\), where \(y\ne0\). For each fixed \(\epsilon,\kappa>0\), there is an integer \(k=k(\epsilon,\kappa)\) with the following property at every sufficiently large prime. If for some \(a\in\mathbb F_p\) there is a set \(B\subset(S_n(y)-a)\setminus\{0\}\) satisfying
\[
 |B|\ge p^\epsilon,\qquad
 E_\times(B)=\#\{(u,v,w,z)\in B^4:uv=wz\}\ge\kappa |B|^3,
 \quad\text{then}\quad S_{kn}(y)=\mathbb F_p.                         \tag{1}
\]
In particular a bounded ratio \(|BB|/|B|\) suffices, by Cauchy–Schwarz. All the bits are taken once from the indicated physical interval. The test is simultaneous in the center, subset, width and multiplier.

The more precise count behind (1) uses an affine geometric progression \(C=\{a+b g^j:0\le j<L\}\), with \(b\ne0\) and \(p^\epsilon\le L\le\operatorname{ord}_p(g)\). Let \(\tau=|S_n(y)\cap C|/L\). There is an integer \(k_0(\epsilon)\) such that for fixed \(k\ge k_0(\epsilon)\), \(\sigma>0\), and \(k\tau\ge1+\sigma\), every field element has at least
\[
                   c_{\epsilon,k,\sigma} L^k/p                         \tag{2}
\]
ordered representations from the \(k\) successive \(n\)-site blocks, counting distinct endpoints within each block. The same conclusion holds with \(c_{\epsilon,k,\sigma}\ge\exp[-O_\sigma(k\ln(2k))]\) when \(k\to\infty\) and \(k\ln k=o(\ln\ln p)\), for fixed \(\epsilon,\sigma\). Consequently a miss of even the prescribed half at length \(kn\) forces \(\tau\le(1+o(1))/k\) on every such progression in that growing range. The coefficient one for full coverage is attained in the class of ordinary multipliers: \(y=1\), \(S_n=\{0,\ldots,n\}\), and \(C=\mathbb F_p^\times\) have \(\tau=n/(p-1)\), while \(kn<p-1\) leaves a residue uncovered. This sharpness example has order one.

## Smoothing a subset of a geometric progression

Use normalized counting measure on \(\mathbb F_p\), convolution with this measure, and \(\widehat f(\xi)=\mathbb E_x f(x)e_p(\xi x)\). Put \(\nu=p1_C/L\) and \(f=p1_{C\cap S_n(y)}/L\). Bourgain's bound for incomplete sums, applied with \(\epsilon/2\), gives \(\max_{\xi\ne0}|\widehat\nu(\xi)|\le p^{-\delta}\) with \(\delta=\delta(\epsilon)>0\), for all sufficiently large \(p\). Take a fixed integer \(s\) with \(2s\delta>1\), and \(k_0=2s+1\). Counting equal sums of \(s\) entries gives
\[
                  \sum_\xi|\widehat f(\xi)|^{2s}
                 \le\sum_\xi|\widehat\nu(\xi)|^{2s}\le2.
\]
Translations and nonzero dilations preserve both bounds. [Bourgain, Theorem 3.2](https://www.numdam.org/item/10.1016/j.crma.2004.06.013.pdf#page=5)

For \(0<\gamma<1/10\), let \(\Gamma=\{\xi:|\widehat f(\xi)|>\gamma\}\) and let \(D=\{x:\|\xi x/p\|\le\gamma,\ \xi\in\Gamma\}\). Its density is at least \((\gamma/2)^{|\Gamma|}\): partition the torus of phase vectors into cubes of side at most \(\gamma\) and subtract a point of a most occupied cube from its occupants. We have \(|\Gamma|\le2\gamma^{-2s}\). For \(b=1_D/\mathbb E1_D\), \(\widetilde b(x)=b(-x)\), put \(f_0=f*b*\widetilde b\). Then
\[
 \mathbb E f_0=\tau,\quad f_0\ge0,\quad
 \|\widehat f-\widehat f_0\|_\infty\le 4\pi\gamma,\quad
 \|f_0\|_\infty\le1+p^{-\delta}/\mathbb E1_D .
\]
The approximation uses \(|1-\widehat b|\le2\pi\gamma\) on \(\Gamma\) and \(|\widehat b|\le1\) everywhere. The last inequality follows by positivity from \(f\le\nu\), Fourier inversion and Parseval for \(b\).

For each physical block \(i=0,\ldots,k-1\), put \(F_i(x)=f(y^{-in}x)\) and \(G_i(x)=f_0(y^{-in}x)\). Telescoping the product of Fourier transforms, then applying Hölder to \(2s\) of the other factors in each term, gives
\[
       \|G_0*\cdots*G_{k-1}-F_0*\cdots*F_{k-1}\|_\infty
                     \le 8\pi k\gamma.                                 \tag{3}
\]
All remaining Fourier factors have modulus at most one.

## Counting every target from the disjoint blocks

It suffices to use \(0<\sigma\le1\). Take \(\beta=\sigma/(16k)\) and \(\gamma=\exp[-C_\sigma k\ln(2k)]\) with \(C_\sigma\) sufficiently large. Then \(p^{-\delta}/\mathbb E1_D\le\beta\) for all sufficiently large primes in both stated ranges. Indeed \(\ln(1/\mathbb E1_D)\le2\gamma^{-2s}\ln(2/\gamma)\), which is \((\ln p)^{o(1)}\) in the moving range. Thus \(\{G_i\ge\beta\}\) has density at least \((\tau-\beta)/(1+\beta)\ge(1+3\sigma/4)/k\). Call these sets \(A_i\).

For \(u=\sigma/(32k)\), Pollard's truncated representation theorem gives the following finite estimate. If \(A,B\) each have density at least \(2u\), then
\[
 \frac1p\#\{x:r_{A+B}(x)\ge u^2p\}
       \ge \min\{1,(|A|+|B|)/p\}-3u
\]
for \(p\) sufficiently large with \(up\gg1\). Indeed sum \(\min(r_{A+B}(x),t)\) at \(t=\lceil up\rceil\). Pollard gives at least \(t\min(p,|A|+|B|-t)\); the points below threshold contribute at most \(u^2p^2\). Thin each \(A_i\) to density \(\alpha=\lfloor p(1+\sigma/2)/k\rfloor/p\). Iterate the estimate for the first \(k-1\) thinned sets. The successive popular-set densities satisfy \(d_1=\alpha\) and \(d_{j+1}\ge\min(1-3u,d_j+\alpha-3u)\), so
\[
     d_{k-1}\ge\min(1-3u,(k-1)\alpha-3(k-2)u).
\]
All the densities used are at least \(2u\). Every point in the \(j\)-th popular set has normalized convolution of the first \(j\) indicators at least \((u^2)^{j-1}\). For every target \(z\), the last popular set intersects the translate of the reflected last input in density at least \(d_{k-1}+\alpha-1\gg_\sigma 1/k\); the rounding cost \(k/p\) is negligible. [Pollard's theorem](https://doi.org/10.1112/jlms/s2-8.3.460)

Restoring the lower weight \(\beta\) on each set gives at every \(z\) a lower bound \(\beta^k(u^2)^{k-2}c_\sigma/k\) for the smoothed convolution. The constant \(C_\sigma\) makes (3) less than half that lower bound. The unsmoothed convolution has value \(p/L^k\) times the number of tuples, proving (2). Every endpoint in each tuple admits an ordinary binary representative on its own block.

## Recognizing the multiplicative structure without a given progression

Apply Balog–Szemerédi–Gowers in the multiplicative group to obtain \(B'\subset B\) of size \(\gg_\kappa |B|\) and bounded multiplicative doubling. The usual difference-set formulation bounds the quotient set and implies the product-set version by Plünnecke–Ruzsa. Green–Ruzsa then contains \(B'\) in a proper multiplicative coset progression of dimension \(r=O_\kappa(1)\) and size at most \(C_\kappa|B'|\). Its independent coordinates are one subgroup and \(r\) finite geometric intervals. One coordinate has length at least \((|B'|)^{1/(r+1)}\). The subgroup is cyclic, so it too admits enumeration as one geometric interval. Holding the other coordinates fixed partitions the progression into fibers of that common length. At least one fiber contains a \(1/C_\kappa\) fraction of its entries in \(B'\). Translating back by \(a\) makes it an affine geometric interval in the original word. Formula (2) now proves (1) with constants depending only on \(\epsilon,\kappa\). [Balog–Szemerédi–Gowers with explicit subset size](https://arxiv.org/abs/2308.10245) · [Green–Ruzsa, Theorem 1.1](https://arxiv.org/abs/math/0505198)

Equivalently, along any sequence with \(p\to\infty\) and \(S_{k_p n}(y)\) missing a residue for \(k_p\to\infty\), the supremum of \(E_\times(B)/|B|^3\) over every indicated center and subset of size at least \(p^\epsilon\) tends to zero. This includes high-order multipliers without any assumption on their algebraic lifts.

## More blocks and the arithmetic of the block multiplier

The growing range of (2) extends to \(k\le(\ln p)^{1/(8s+2)}\), with the same representation count. For this improvement smooth all \(F_i\) in their output coordinates. Put \(P(\xi)=\prod_{i<k}|\widehat F_i(\xi)|\). By Hölder, \(\sum_\xi P(\xi)^{2s/k}\le2\). Use the single frequency set \(P(\xi)^{1/k}>k^{-4}\), of size at most \(2k^{8s}\), and a Bohr radius \(v=\exp[-C_\sigma k\ln(2k)]\). The log inverse density of this Bohr set is \(O_\sigma(k^{8s+1}\ln(2k))=o(\ln p)\). With its normalized indicator \(b\), each \(G_i=F_i*b*\widetilde b\) satisfies the same mean and upper bound used above. On the chosen frequencies the change of the Fourier product costs at most \(4\pi k vP(\xi)\), summing to at most \(8\pi k v\). On the others the whole change sums to at most \(2k^{-4(k-2s)}\), since the smoothing multiplier is \(|\widehat b|^{2k}\in[0,1]\). As \(k\to\infty\) both errors are less than half the Pollard lower bound, whose logarithm is \(-3k\ln k+O_\sigma(k+\ln k)\). Fixed \(k\) was already covered.

The dilations in the actual word give a stronger obstruction. Write \(g_0=y^n\), let \(b_k(g_0)\) be the largest number of the sites \(g_0^i,\ 0\le i<k\), on which all ordinary subset sums are distinct, and let \(c_k(g_0)\) be the collision probability of the fair binary sum at these sites. As above \(C\) is any affine geometric progression of at least \(p^\epsilon\) distinct points, \(\tau=|S_n(y)\cap C|/|C|\), and \(\rho=p^{-\delta(\epsilon)}\) bounds all its nontrivial normalized Fourier coefficients. At every miss at width \(kn\), for \(k\ge4s\),
\[
 \tau\le C_\epsilon\big(\exp[-c_\epsilon b_k(g_0)]+p^{-c_\epsilon}\big).
                                                                        \tag{4}
\]
There is no upper bound on \(k\). In terms of the actual fair measurement, for \(L_0=\ln(2/\tau)\), \(\tau>0\), one also has
\[
  -\ln(c_k(g_0)+\rho)\ll_\epsilon
                    L_0\ln(2+k/L_0).                                   \tag{5}
\]

To prove both bounds, let \(B=C\cap S_n(y)\) and \(v_B(\xi)=|B|^{-1}\sum_{z\in B}e_p(\xi z)\). If a residue is missed, Fourier inversion for the \(k\) independent dilates of the uniform law on \(B\) implies \(\sum_{\xi\ne0}\prod_{i<k}|v_B(\xi g_0^i)|\ge1\). Their \(2s/k\)-power sum is at most \(2\tau^{-2s}\) by the preceding moment bound. Some nonzero \(\xi\) therefore gives a product at least \((\tau^{2s}/2)^{1/(1-2s/k)}\). Put \(R_i=|v_B(\xi g_0^i)|\) and choose \(\theta_i\) so that the average over \(B\) of \(u_i(z)=\operatorname{Re}(e^{-i\theta_i}e_p(\xi g_0^i z))\) is \(R_i\). In particular \(D=\sum_i(1-R_i)\le-\sum_i\ln R_i\ll_\epsilon L_0\).

On a dissociated sublist \(I\) of size \(b_k(g_0)\), the product \(Z(z)=\prod_{i\in I}(1+u_i(z)/2)\) has constant Fourier coefficient one and sum of absolute coefficients at most \((3/2)^{|I|}\). The absence of a nonempty signed zero on \(I\) proves the constant-coefficient assertion. Thus \(\mathbb E_C Z\le1+\rho(3/2)^{|I|}\). Positivity and Jensen give the opposite bound \(\mathbb E_C Z\ge\tau(3/2)^{|I|}e^{-D}\), since \(\ln(1+v/2)\ge\ln(3/2)-(1-v)\) for \(-1\le v\le1\). Combining the bounds with \(D\ll_\epsilon L_0\) proves (4).

For (5) use all \(k\) factors with arbitrary real phases \(\psi_i\) and write \(Z_\psi(z)=\prod_i[1+\operatorname{Re}(e^{i(\psi_i-\theta_i)}e_p(\xi g_0^i z))]/2^k\). The constant coefficient is bounded above by \(c_k(g_0)\): before combining repeated frequencies, the absolute coefficient weights are precisely those of the independent fair differences with probabilities \(1/2,1/4,1/4\) at \(0,1,-1\). Their sum is one. Hence \(\mathbb E_C Z_\psi\le c_k(g_0)+\rho\) for every phase choice.

Take independent angles \(\psi_i\) with Poisson kernel of radius \(0\le r<1\) on the unit circle. The Poisson integral of \(\ln(|1+e^{ix}|^2/4)\) equals \(\ln(|1+r e^{ix}|^2/4)\). This follows also by first replacing the boundary radius one by \(t<1\), using the logarithmic power series, then letting \(t\) tend to one in \(L^1\). As a function of \(\cos x\) the last logarithm is concave and lies above its chord joining the endpoints. Its average on the \(i\)-th factor over \(B\) and the angles is therefore at least
\[
 (1+R_i)\ln((1+r)/2)+(1-R_i)\ln((1-r)/2).
\]
When \(0<D\le k\) choose \(r=1-D/k\). Positivity and Jensen, first retaining \(B\) inside \(C\), give
\[
 c_k(g_0)+\rho\ \ge\
       \tau\exp[-2k\,h(D/(2k))],
 \qquad h(t)=-t\ln t-(1-t)\ln(1-t).
\]
The case \(D=0\) follows by a limit. Since \(D\ll_\epsilon L_0\), the binary entropy estimate implies (5).

For instance, if the full \(k\)-site list at \(y^n\) is dissociated, (4) excludes occupancies \(\gg_\epsilon e^{-c_\epsilon k}+p^{-c_\epsilon}\) at a miss. At most \(nk3^k\) possible \(y\) at any prime have a relation on this list, by counting roots of the nonzero polynomials \(\sum_{i<k}\varepsilon_i T^{ni}\), \(\varepsilon_i\in\{-1,0,1\}\). At \(k=\lceil c\ln p\rceil\), with \(c>0\) fixed and \(\operatorname{ord}_p(y^n)>(\log_2p)^2\), one has at every prime
\[
   \tau\le C_{\epsilon,c}
   \exp\!\left[-c_{\epsilon,c}\,k
                   \left(\frac{\ln\ln(3k)}{\ln(3k)}\right)^3\right]
\]
whenever the \(kn\)-site word misses. Indeed the rank inverse gives either \(b_k\gg_c k\) or a nontorsion unit of degree \(d\ll_c b_k\) with log Mahler measure \(H\ll_c b_k/k\); Dobrowolski gives the stated lower bound for \(b_k\). This estimate is uniform in the first block and uses the order of its physical multiplier. [Original prime rank inverse, (1)](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md) · [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)

## From one observed endpoint law to disjoint blocks with fixed offsets

The rank estimate actually applies at every \(1\le m\le C\ln p\) with \(\operatorname{ord}_p(g_0)\ge m\). Thus the last occupancy bound holds with \(k\) in its exponent replaced by \(\min(k,\operatorname{ord}_p(g_0),\lfloor C\ln p\rfloor)\), since adding sites cannot reduce the rank. [Every-prime hereditary rank estimate](../../solved-conjectures/research/lehmer-mahler-measure/randomly-selecting-geometric-powers-with-almost-no-erasures.md#consequences-at-logarithmic-widths)

One can also choose where to place the independent blocks. This gives the following bound at a single prime requiring only the laws of the selected endpoints. For \(s\ge1\) let \(d=b_s(y)\), and let \(\mu_1,\ldots,\mu_{r+2}\) be arbitrary probability laws on \(S_n(y)\). Write \(c_i=\sum_z\mu_i(z)^2\) and \(D_i=\ln p-H(\mu_i)\), using Shannon entropy in nats. There are **fixed disjoint offsets** for \(r+2\) independent original \(n\)-site words, inside \(2n+r(n+s)\) consecutive sites, such that their sum has law \(\pi\) with
\[
 \max_z|p\pi(z)-1|
 \le \sqrt{(pc_1-1)(pc_2-1)}
             \prod_{i=3}^{r+2}\min\{1,\sqrt{2D_i/d}\}.                  \tag{6}
\]
One representative word per selected endpoint suffices. The same positions work for every target. The laws at different blocks may be chosen independently of each other before the offsets are fixed.

Choose a dissociated \(I\subset[0,s)\) of size \(d\), indexed by its exponents. For any probability law \(\mu\) and \(\xi\ne0\), align \(u_j(z)=\operatorname{Re}(e^{-i\theta_j}e_p(\xi y^jz))\) with \(\widehat\mu(\xi y^j)=\sum_z\mu(z)e_p(\xi y^jz)\). Against the uniform field law the product \(\prod_{j\in I}(1+\lambda u_j)\) has mean one for \(0<\lambda<1\). Nonnegativity of relative entropy against this new density bounds its mean logarithm under \(\mu\) by \(\ln p-H(\mu)\). On \([-1,1]\) concavity places \(\ln(1+\lambda v)\) above \(\tfrac12\ln(1-\lambda^2)+v\,\operatorname{arctanh}\lambda\). Optimizing at \(\lambda=\overline R=d^{-1}\sum_{j\in I}|\widehat\mu(\xi y^j)|\), by limits at zero or one, gives
\[
 d\left[\frac{1+\overline R}{2}\ln(1+\overline R)
          +\frac{1-\overline R}{2}\ln(1-\overline R)\right]
                    \le\ln p-H(\mu).
\]
The bracket is at least \(\overline R^2/2\), by its second derivative.

Place the first two blocks at offsets zero and \(n\). Give each subsequent block a separate interval of \(n+s\) sites and choose its starting offset within that interval uniformly from \(I\), independently of the other blocks. At each nonzero output frequency the mean modulus from block \(i\ge3\) is at most the indicated square root, including the predetermined translation of its exponent interval. Cauchy–Schwarz and centered Parseval bound the sum of the products of the first two Fourier moduli by \(\sqrt{(pc_1-1)(pc_2-1)}\). Averaging the sum of the nonprincipal absolute Fourier products and then fixing offsets proves (6) by inversion.

For instance fix \(A,B,C>0\) and take \(n\le C\ln p\) with \(pc_i\le n^B\) at every block. For any fixed integer \(r>2(A+B)\), the laws admit offsets within \((r+2+o(1))n\) original sites with relative error at most \(n^{-A}\), at every sufficiently large prime. Indeed \(|S_n|\ge p/n^B\) forces \(n\gg\ln p\) and \(\operatorname{ord}_p(y)\gg_C n\). For the latter implication a period \(t<n\) gives \(|S_n|\le(2+n/t)^t\), whose logarithm is \(o(n)\) if \(t=o(n)\). At \(s=\lfloor n/\ln n\rfloor\), the cited every-prime rank estimate gives \(d\ge n^{1-o(1)}\). Since \(D_i\le\ln(pc_i)\le B\ln n\), (6) yields the conclusion. It includes uniform choice from any independently specified \(p/n^B\) distinct original endpoints on each block. Earlier results give [coverage from the untrimmed support](how-sparse-power-sums-amplify-the-last-part-of-binary-support-growth.md) and [pointwise mixing of the unmodified fair law from its own collision probability](from-one-fair-collision-bound-to-logarithmic-pointwise-mixing.md).

The \(d^{-1/2}\) dependence in the one-block Fourier average cannot be improved for arbitrary subsets of ordinary endpoints. Take \(y=2,\ n=\lceil\log_2 p\rceil\), so \(S_n=\mathbb F_p\), and choose \(d\) dissociated powers in a shorter interval. At independent uniform signs \(\varepsilon_j\), put \(F(z)=\sum_{j\in I}\varepsilon_j\cos(2\pi y^jz/p)\). Khintchine's inequality and \(\sqrt{\sum v_j^2}\ge\sum v_j^2/\sqrt d\) for \(|v_j|\le1\) give \(\mathbb E_{\varepsilon,z}|F(z)|\gg\sqrt d\). Fix such signs. Orthogonality gives \(\mathbb E_z F=0,\ \mathbb E_z F^2=d/2\), since dissociation excludes opposite frequencies. The set \(A=\{F>0\}\) has density bounded below by an absolute constant by Cauchy–Schwarz and \(\mathbb E F_+=\mathbb E|F|/2\). For its uniform probability law, \(\sum_{j\in I}|\widehat\mu(y^j)|\ge\mathbb E_\mu F\gg\sqrt d\), as claimed.
