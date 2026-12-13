# Short signed returns with prescribed symmetries on the original prime word

Suppose the fair binary sums on a list of \(n\) sites in a discrete abelian group have collision probability \(U=e^{-E}\). Choose any \(m\) nonempty disjoint packets of sites, of size at most \(L\), with any fixed sign at each chosen site. Write \(b_i\) for the signed sum of the jumps in packet \(i\). Let \(\pi_j\) be the probability that two uniformly sampled disjoint \(j\)-subsets of the packets have equal sums of their \(b_i\). Positions remain labeled even when some values coincide.

For \(1\le j\le\min(m/512,m/(8L))\),
\[
 \pi_j\ge e^{-E}-e^{-m/(8L)}-4\sqrt j\,(128j/m)^j .                  \tag{1}
\]
In particular, on the original geometric list of length \(n=\lceil\log_2p\rceil\) at any \(x\in\mathbb F_p^\times\) of order \(>\sqrt p\), let \(E/n\to0\). For every choice of \(m\asymp n\) disjoint pairs with prescribed relative signs, put \(D=\ln(m/E)\). Uniformly for every integer \(j\) from \(\lceil E/(D+\ln D-7)\rceil\) through \(m/512\), one has \(\pi_j\ge(1-o(1))e^{-E}\). Taking the pairs reflected in the midpoint and equal signs gives a nonzero palindrome at the original multiplier, with exactly \(4j\) nonzero coefficients. Opposite signs give an anti-palindrome. The first allowed weight is \((4+o(1))E/\ln(n/E)\), and both kinds of return vanish also at the inverse multiplier. One may omit the midpoint and reflection pairs excluded by a prescribed symmetric mask, provided \(m\asymp n\). The signs may also vary freely between pairs, giving a return obeying all those relative signs at once.

## A pointwise comparison on the original character group

At an additive character write \(e^{2iu_a}\) for the phase of original jump \(a\). Its full fair collision integrand is \(F=\prod_a\cos^2u_a\). For the signed packet phases \(z_i\), put \(v=|m^{-1}\sum_i z_i|\). Since \(|\sin(\sum_a \pm u_a)|\le\sum_a|\sin u_a|\), disjointness and Cauchy–Schwarz give
\[
 m(1-v)\le\sum_i(1-\Re z_i)\le 2L\sum_a\sin^2u_a\le -2L\ln F.        \tag{2}
\]
This remains valid if \(F=0\).

For completeness, the character kernel for two disjoint \(j\)-subsets is \(B_j\) times the angular mean of the normalized elementary symmetric function \(e_k(\Re(e^{it}z_i))/\binom mk\), where \(k=2j\) and \(B_j=4^j/\binom{2j}j\le2\sqrt j\). Rotation keeps exactly the terms with equally many forward and backward phases. The real-rooted derivative estimate in the disjoint-layer proof gives the following pointwise bounds, depending only on the \(m\) input phases. At every angle the normalized function is at least \(-(16k/m)^{k/2}\). If \(v\ge3/4\), rotate so that the average phase is real positive; on \(|\cos t|\ge8\sqrt{k/m}\) it is at least \(|\cos t|^k\exp[-2k(1-v)]\). Here the derivative roots have mean \(v\cos t\), diameter at most \(4\sqrt{k/m}\) and variance at most \(k(1-v^2)/m\). Taylor's inequality for their log absolute product gives the second bound. These estimates apply to arbitrary signs and to repeated packet values. [Angular projection and derivative estimates](equal-sums-on-every-prescribed-disjoint-sparse-layer.md#the-balanced-angular-projection)

By (2) and \(4Lk\le m\), the exponential in the good-angle bound is at least \(F\). Since \(B_j\int|\cos t|^k\,dt/(2\pi)=1\), the omission of the other angles and their possible negative contribution together cost at most \(2B_j(64k/m)^{k/2}\). If \(v<3/4\), (2) gives \(F\le e^{-m/(8L)}\); the unconditional pointwise negative bound still applies. Integration in the character proves (1). For the geometric conclusion the all-prime lower \(E\gg n(\ln\ln n/\ln n)^3\) implies \(j_0=\lceil E/(D+\ln D-7)\rceil\gg\ln n\) and \(E/j_0=D+\ln D-7+o(1)\). Hence \(j_0\ln(m/(128j_0))-E=(7-\ln128+o(1))j_0\); the left side increases through \(m/512\). Both errors in (1) are \(o(e^{-E})\). [Original-width lower bound and rounding](equal-sums-on-every-prescribed-disjoint-sparse-layer.md#exact-sizes-at-the-original-prime)

## Counting primitive packet relations at every prime

For fixed \(L\), assume the packets lie in the same original high-order prime progression. Count a signed zero sum of \(s\) distinct packets as primitive if it has no proper nonempty zero subsum of whole packets with its assigned signs. Count it once up to global sign, and call the count \(P_s\). Even if a packet is zero, the following estimate includes its one-packet relation. Uniformly over all assignments,
\[
                P_s/m\le \exp(C(Ls)^5\ln(2Ls)).                         \tag{3}
\]
A direct argument exposes dependencies inside a primitive packet relation. Label its \(s\) packets temporarily, order the sites of each canonically, and decompose the at most \(Ls\) physical signed sites into minimal vanishing subsums with these signs. The bipartite graph of packets and minimal subsums, joined at their shared sites, is connected: a proper component would already sum to zero on its packets. The packet sizes and signs, partition into physical subsums and orders of exploration cost at most \(\exp(O(Ls\ln(2Ls)))\) possibilities. Start with one specified packet, costing at most \(m\) choices. At a physical subsum meeting the known sites, with \(u>0\) sites undetermined, the known signed subtotal is nonzero by physical minimality. The number of labeled completions is at most \(\exp(Cu^5\ln(2u))\) by the uniform nondegenerate prescribed-sum estimate for the original powers. Every newly determined position identifies its packet uniquely since packets are disjoint; this fixes all its positions and their prescribed relative signs. Entirely known subsums incur no cost. Connectedness allows continuation through the whole support, and \(\sum u\le Ls\) gives (3). The factor \(m\) at arity one allows disjoint translates of the same zero packet.

Here is the primitive consequence for prescribed matchings. Assume each \(b_i\ne0\) and \(m/E\to\infty\). Then for a constant \(c_L>0\) some \(s\) satisfies
\[
 c_L\left(\frac{\ln(m/E)}{\ln\ln(m/E)}\right)^{1/4}\le s
 \le (e/2+o(1))E,\qquad
 (P_s/m)^{1/(s-1)}\ge (2-o(1))m/E.                                   \tag{4}
\]
For pairs of distinct original powers and \(\mathrm{ord}_p(x)>2n\), every choice of the two signs has nonzero sum. Thus (4) applies to every matching of distinct sites, including after adversarial deletion of any packets leaving \(m/E\to\infty\). In particular for fixed \(L\) and no zero packets, if \(K\to\infty\) and \(KE=o(m)\), pairwise disjoint primitive packet returns cover all but \(<KE\) packets, using at least \((2/e-o(1))m/E\) parts. The lower size of each part is \(\gg_L (\ln K/\ln\ln K)^{1/4}\).

To see (4), use independent signed packet digits whose probabilities at \((-1,0,1)\) are proportional to \((t,1,t)\). Their zero-sum probability is the integral of \(\prod_i [1-4t\sin^2(\sum_{a\in i}\pm u_a)/(1+2t)]\). For a packet \(i\), write \(S_i=\sum_{a\in i}\sin^2u_a\). Then \(1-\prod_{a\in i}\cos^2u_a\ge1-e^{-S_i}\ge(1-e^{-1})\min(1,S_i)\), while \(\sin^2(\sum_{a\in i}\pm u_a)\le L\min(1,S_i)\). For \(4Lt\le1-e^{-1}\), the packet Fourier product is therefore at least \(F\). Integrating gives packet return probability at least \(e^{-E}\). Decomposing packet returns into disjoint primitive packet returns now gives
\[
 \ln(1+2t)-E/m\le m^{-1}\sum_{s\ge2}P_s\ln(1+2t^s).
\]
Set \(h'=E/m\), \(G=\lfloor c_L(\ln(1/h')/\ln\ln(1/h'))^{1/4}\rfloor\), \(\varepsilon=G^{-1/3}\) and \(t=(1+\varepsilon)h'/2\). The finite counts (3), for small enough \(c_L\), make the contribution at \(s<G\) at most \(O(t^{3/2})\). If all \(s\ge G\) satisfied \((P_s/m)^{1/(s-1)}\le(1-\varepsilon)/t\), the remainder would be \(O(t(1-\varepsilon)^{G-1}/\varepsilon)=o(\varepsilon h')\), contradicting the left side. In the odd prime field, a support of a primitive return has only one sign choice up to global sign: subtracting two choices after normalizing one sign would give a proper zero subsum, since two is invertible. Hence \(P_s\le\binom ms\), which supplies the upper bound on \(s\). Uniform application on each remaining list of at least \(KE\) packets gives the disjoint covering assertion. The span and arity of the physically primitive pieces can differ from those of primitive packet returns. These conclusions impose prescribed symmetries on returns at the actual prime; they leave open the uniform exponential growth conjecture. [Spectrum estimate on the original sites](the-fair-binary-rate-forced-by-the-whole-primitive-return-spectrum.md)

## Synchronizing any number of multipliers

Let \(a_{ij}\) for \(1\le j\le n\) be jumps in an abelian group \(G_i\), for each of finitely many tests \(i\). Use the same \(n\) fair bits in all tests. Let \(U_i=e^{-E_i}\) denote each collision probability, \(E_*=\sum_iE_i\), and \(U_{\rm joint}=e^{-E_{\rm joint}}\) the collision probability in the product group. The following bounds are uniform in the number of tests:
\[
             E_{\rm joint}\le\sqrt2\, E_* .                              \tag{5}
\]
Moreover a uniformly chosen ordered pair of disjoint \(j\)-subsets passes all the equality tests with probability \(\pi_j^{\rm joint}\) satisfying
\[
 \pi_j^{\rm joint}\ge(1-8a)(e^{-E_*}-e^{-an})
                       -4\sqrt j(128j/n)^j
 \quad(0<a\le1/16,\ 1\le j\le n/512).                                 \tag{6}
\]
If \(E_*=o(n)\), the same probability is at least \((1-o(1))e^{-E_*}\) uniformly on every fixed compact interval of \(j/n\) in \((0,(\sqrt2-1)/2)\). These conclusions apply, for instance, to any set of slow prime multipliers, with one signed word tested at all the corresponding roots. At their original binary width the second-order cutoff following (1) applies with \(E_*\) in place of \(E\) whenever \(E_*=o(n)\), by choosing \(a\downarrow0\) with \(an-E_*\to\infty\). The coefficient of \(E_*\) in this sparse test is one. The previous full fair-joint comparison had constant \(\coth(1/2)\). [Earlier joint collision inequality and the cube-noise estimate](../../solved-conjectures/research/lehmer-mahler-measure/when-one-slow-residue-class-remains-slow-at-all-prime-power-lifts.md#how-many-cheap-lifts-suffice)

Take independent uniform characters of the groups, and write \(\theta_{ij}\) for their angles. Let \(F=\prod_{i,j}\cos^2(\theta_{ij}/2)\). Its integral is \(e^{-E_*}\). Negate each entire character independently with signs \(\sigma_i\); this preserves the joint law. Write \(z_j=\exp(i\sum_i\sigma_i\theta_{ij})\), \(v=|n^{-1}\sum_jz_j|\), and \(A=-\ln F\). Telescoping the product of cosines yields
\[
 n\,\mathbb E_\sigma(1-v)\le\sum_j(1-\prod_i\cos\theta_{ij})
           \le\sum_{i,j}(1-\cos\theta_{ij})\le2A .
\]
If \(A\le an\), Markov gives \(\Pr_\sigma(v\ge3/4)\ge1-8a\). Conditional on this event, Jensen gives \(\mathbb E_\sigma[e^{-2k(1-v)}\mid v\ge3/4]\ge\exp(-4kA/[n(1-8a)])\ge F\) for \(k=2j\le n/256\). Apply the same pointwise angular bounds as in (1), using the uniform negative bound also for the other signs and when \(A>an\). The discarded integral of \(F\) is at most \(e^{-an}\). This proves (6).

For (5), write \(f_u(y)=1-u+u\cos y\), \(0<u\le\sqrt2-1\), and \(b=1-u\). For all \(y,\theta\),
\[
       \sqrt{f_u(y+\theta)f_u(y-\theta)}\ge f_u(y)\cos^2(\theta/2).
\]
Indeed on putting \(x=\cos\theta\), \(v=\cos y\), the squared difference of the two sides, divided by \(1-x\), is affine in \(x\). Its endpoint values are \((b-uv)^2/2\) at \(-1\) and \(b^2-u^2(1+\sin^2 y)\) at \(+1\), both nonnegative as \(b^2\ge2u^2\). Applying the log of this inequality to each sign in succession and then Jensen's inequality proves, at arbitrary real \(t\),
\[
 \mathbb E_\sigma\prod_j f_u(t+\textstyle\sum_i\sigma_i\theta_{ij})
                         \ge f_u(t)^n F .                               \tag{7}
\]
Zeros of a raw cosine factor make (7) immediate. At \(t=0\), the integral of the left side is the joint agreement probability of two fair tapes with coordinate correlation \(\rho=1-2u\). On an endpoint fiber of mass \(p_z\), the cube noise inequality bounds that fiber's contribution by \(p_z^{2/(1+\rho)}\). Interpolating the sum between \(\sum p_z=1\) and \(\sum p_z^2=U_{\rm joint}\) bounds joint agreement by \(U_{\rm joint}^{(1-\rho)/(1+\rho)}\). At \(u=\sqrt2-1\), that exponent is \(1/\sqrt2\), which proves (5).

Finally put \(c=2j/n\) in a fixed compact interval of \((0,\sqrt2-1)\). Use \(u=c+\Delta\), \(\Delta=\sqrt{(E_*+\ln(2n))/n}\), so that \(u\le\sqrt2-1\) eventually. The normalized elementary symmetric polynomial at the real phases has the lower bound given by the sum of the two products of \(f_u\) at opposite signs of the real parts, minus \(O((n+1)e^{-c_0\Delta n})\) for some fixed \(c_0>0\); this is inequality (5) in the positive-density disjoint-layer estimate. The two products have equal angular integrals. Averaging (7) over the characters bounds each by \(e^{-E_*}\int f_u(t)^n\,dt/(2\pi)\) from below. Multiplication by \(2B_j\) supplies \((1+o(1))\sqrt{c/u}\,e^{-E_*}\), using the Gaussian integral at zero. The integrated error after this normalization is \(O(n^{3/2}e^{-c_0\Delta n})=o(e^{-E_*})\). This proves the positive-density assertion. [Krawtchouk comparison and the local Gaussian integral](equal-sums-on-every-prescribed-disjoint-sparse-layer.md#positive-densities-below-one-quarter)

## An obstruction for two arbitrary prime-field lists

The coefficient one in the sparse probability cannot hold for the full fair collision throughout the class of lists. Take the four columns \((1,1),(1,-1),(1,0),(0,1)\) over the integers. Each marginal has three fair unit steps up to signs, with collision \(5/16\). For independent signed differences of occupancy density \(c\), with either sign equally likely, the joint zero probability is
\[
             B(c)=(1-c)^4+\tfrac12 c^3(1-c).
\]
Indeed writing the four signs or zeros as \(a,b,c',d\), a return has \(c'=-a-b\) and \(d=-a+b\). At most one of \(a,b\) is nonzero. There are four nonzero tapes and all have weight three. The fair joint collision is \(B(1/2)=3/32<(5/16)^2\).

This difference persists at sublinear entropy, even with nonzero jumps at the binary width of each sufficiently large prime. Put \(r=\lfloor n^{1/3}\rfloor\) and put one block in each of the radix-eight places \(8^0,\ldots,8^{r-1}\), filling the remaining sites initially with zero in both lists. To make every jump nonzero, add \(8^r\) to each jump in each list. Each new endpoint specifies its old endpoint and the total number of occupied sites. Indeed the difference of two old endpoints has magnitude at most \(3(8^r-1)/7<8^r\), and the old digits identify all block endpoints by the same radix separation. All integer differences have magnitude \(O(n8^r)<p\), so the same statements hold modulo \(p\). Refining by the total count changes either marginal collision exponent, and the joint one, by at most \(\ln(n+1)\), by Cauchy–Schwarz on each fiber. Thus \(E_*/n\to0\) but \(E_{\rm joint}/E_*\to\ln(32/3)/(2\ln(16/5))>1\).

Fix now \(j/n\to 123/500\), so \(c=2j/n\to123/250\). On the prescribed layer both tapes have equal total count, leaving only the old independent block constraints. The marginal law of the signs on the \(4r\) used sites, drawn without replacement from the full sign counts \((j,j,n-2j)\), has pointwise density \(1+O(r^2/n)\) relative to the independent law of respective masses \((c/2,c/2,1-c)\). This follows by comparing each falling factorial with the corresponding ordinary power; all three total counts are bounded below by a fixed multiple of \(n\). Therefore \(\pi_j^{\rm joint}=(1+o(1))B(c)^r\). Direct substitution gives \(B(123/250)<25/256\), so \(\pi_j^{\rm joint}/e^{-E_*}\to0\) exponentially in \(r\). This example puts the obstruction strictly below the single-list quarter threshold. Its two prime-field lists are prescribed jumps, with no geometric-progression assumption.
