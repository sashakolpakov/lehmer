# When two pinned products mix on disjoint sites of one binary word

Write \(S_j(x)=\{\sum_{i<j}e_ix^i:e_i\in\{0,1\}\}\) for \(x\in\mathbb F_p^\times\). In a block of \(w=blm\) sites use the three endpoint sets
\[
 A=S_b(x),\qquad B=S_l(x^b),\qquad C=S_m(x^{bl}).
\]
For a pair of consecutive blocks allow different positive dimensions \(b_i,l_i,m_i\). In block \(i\) put \(N_i=|A_i||B_i|\), \(c_i=|C_i|\), and \(D_i=\ln(2+\min(|A_i|,|B_i|)/\max(1,N_i/p))\). Define
\[
                  \eta=\frac{p^2D_1D_2}{N_1N_2\min(c_1c_2,p)} .
\]
Use uniform, independent pins from each of \(A_i,B_i\). Independently choose a uniform ordered pair of **distinct** endpoints of \(C_i\) and take their difference \(u_i\). Accept all these choices as fixed. Inside block \(i\), independently choose an endpoint of \(A_i\) other than its pin and one of \(B_i\) other than its pin, both uniformly. The product of the two differences from their pins, dilated by \(u_i\), can be translated into the binary support of that block. The two translated products add on their actual disjoint sites. If \(\nu\) is their conditional sum law, then for every \(z>0\),
\[
 \Pr\!\left(p\sum_v\nu(v)^2-1>z\right)
       \ \ll\ \sqrt{\eta/z}+\eta/z .                                    \tag{1}
\]
The constants are absolute. Thus if \(\eta=o(1)\), with probability \(1-O(\eta^{1/3})\) the conditional law has relative squared \(L^2\) error at most \(\eta^{1/3}\), total variation at most \(\eta^{1/6}/2\), and support at least \(p/(1+\eta^{1/3})\). Four blocks, consisting of two such independently sampled pairs with \(\eta=o(1)\), give pointwise relative error \(o(1)\) with probability \(1-o(1)\), and cover every residue. This describes a random construction of words in the original support. The sampling is uniform on axis endpoints, and the resulting physical bits can be dependent.

For identical dimensions it suffices that \(N\min(c,\sqrt p)/(pD)\longrightarrow\infty\). In particular two products approach uniformity, and four give a pointwise cover, if each axis has size at least \(p^{1/3+\varepsilon}\) for any fixed \(\varepsilon>0\). These conclusions hold at every prime, uniformly in the order of \(x\).

## A centered identity for dilations

For field laws \(\mu_1,\mu_2\) write \(L_i=p\sum_v\mu_i(v)^2-1\). Let \(T(s)=p\sum_v(\mu_1*(s\mu_2))(v)^2-1\), where \(s\mu_2\) is the law of \(sY\) for \(Y\) of law \(\mu_2\). Parseval with the unnormalized characteristic functions gives
\[
 T(s)=\sum_{\xi\ne0}|\widehat\mu_1(\xi)|^2|\widehat\mu_2(s\xi)|^2
 \ \ge 0,\qquad \sum_{s\ne0}T(s)=L_1L_2 .                              \tag{2}
\]
Consequently at most \(L_1L_2/z\) ratios have error exceeding \(z\). Translations, a common nonzero scale and the deterministic displacement of the second block preserve this estimate.

For the two inner axes, the pinned grid calculation gives \(\mathbb E L_i\ll pD_i/N_i\). To see the leading constant, write \(a=|A|,\ b'=|B|,\ N=ab'\) and \(v=(a-1)(b'-1)\). The mean over pins of the ordered product collision count is at most \(N^2/p+CND\). Each pin uses exactly \(v\) choices. Therefore \(\mathbb E L\le N^2/v^2-1+CpND/v^2\ll pD/N\): the first excess is \(O(1/a+1/b')\), and each side is at most \(p\). The distinct-endpoint sampling keeps even a singleton difference from producing a zero product. [Pinned grid collision bound, (2)](pinned-products-of-a-prefix-and-its-decimation-in-one-binary-rectangle.md#counting-collisions-for-a-pinned-product)

## How often independent differences select a bad ratio

For arbitrary \(C_1,C_2\subseteq\mathbb F_p\) of sizes at least two, put \(M=|C_1||C_2|\). If \(\Omega\) consists of \(r\) nonzero slopes and \(u_1,u_2\) are the independent differences prescribed above, then
\[
                  \Pr(u_2/u_1\in\Omega)
                     \ll \sqrt{r/M}+r/p .                               \tag{3}
\]
Indeed the numerator before normalization counts ordered distinct pairs in \(C_1\times C_2\) on the allowed non-axis lines; the denominator is at least \(M^2/4\). The assertion is immediate for \(r=0\) or \(r>M\). Otherwise split line occupancies at the ceiling of \(h=\max(2,16M/p,\sqrt{M/r})\). Light lines contribute \(O(rMh)\) since for each slope the occupancies sum to \(M\). The prime-field rich-line theorem bounds the number of lines of occupancy at least \(k\ge h\) by \(O(M^2/k^3+M/k)\). In dyadic ranges their squared occupancies sum to \(O(M^2/h+M\min(|C_1|,|C_2|))\), as a non-axis line has at most the smaller side's size. The two terms are \(O(M^{3/2}\sqrt r)\), and the light contribution also allows \(O(rM^2/p)\). This proves (3). The external input is the 2026 preprint of Miao and Xie, Theorem 1.2. [Prime-field rich lines](https://arxiv.org/html/2609.35190v1#S1.T2)

Given the pins, apply (3) to the bad set in (2), multiplying all its slopes by the inverse of the fixed block displacement if necessary. Average over the independent pins, using \(\mathbb E(L_1L_2)=\mathbb E L_1\,\mathbb E L_2\) and concavity of the square root. This gives (1). The support bound follows by Cauchy–Schwarz. For two good pairs with relative squared \(L^2\) errors \(z_1,z_2\), Fourier inversion and Cauchy–Schwarz bound the pointwise relative error of their convolution by \(\sqrt{z_1z_2}\), also after shifting the second pair's physical sites.

To implement the law, fix a binary representative of each endpoint. In the inner rectangle the two differences from pins have predetermined signs on every occupied cell. Complementing all potentially negative cells translates every product into a binary output. For each outer digit of \(u_i\), repeat this inner binary word on its corresponding rectangle, use its bitwise complement, or leave the rectangle empty, according to whether the digit is \(+1,-1,0\). This realizes the dilated product up to one translation fixed by the pins and outer words. The cell exponents are \(j+b_i k+b_i l_i t\) plus the starting position of the block. No cells of the two blocks coincide.

## Free shifts and more layers

One can instead independently choose actual shifts \(J_i\) from \([0,R)\) and use only inner rectangles of widths \(v_i=b_i l_i\). Put \(t=\operatorname{ord}_p(x)\). For two rectangles start at \(J_1\) and \(v_1+J_2\), and retain \(J_1\le J_2\), an event of probability at least \(1/2\). The whole construction fits in \(v_1+v_2+R-1\) sites. Given \(J_1\), any value of \(x^{J_2-J_1}\) has probability at most \(q_R=\lceil R/t\rceil/R\) before conditioning. From (2), averaging also the pins, the conditional expected relative squared error is at most
\[
                           C q_R\,p^2D_1D_2/(N_1N_2).                    \tag{4}
\]
This pays for the physical shift reserve once. For \(k\) free shifts use starts \(\sum_{h<i}v_h+J_i\) and retain the nondecreasing offsets, which costs at most \(k!\) in an expectation bound. Before this conditioning, for any fixed nonzero frequency the expected squared transform of layer \(i\) is at most \(\min(1,q_R\mathbb E L_i)\). The sum over nonzero frequencies of the first squared transform is exactly \(L_1\) for every displacement. Independence gives the bound \(k!\,\mathbb E L_1\prod_{i=2}^k\min(1,q_R\mathbb E L_i)\) for the conditional expected relative squared error.

For \(k\) independent outer differences on the disjoint three-axis blocks no ordering is necessary. A fixed nonzero difference from \(C_i\) has probability at most \(1/(c_i-1)\). The identical Fourier argument yields \(\mathbb E L_1\prod_{i=2}^k\min(1,\mathbb E L_i/(c_i-1))\). This can prove mixing even if each pinned product has fewer than \(\sqrt p\) possible outputs. For example, if all inner axes have \(p^{1/5+o(1)}\) endpoints and the outer axes have at least \(p^{7/10+o(1)}\), then any fixed \(k\ge8\) gives relative squared error \(o(1)\) in expectation.

The balanced exponent \(1/3\) cannot be decreased in an assertion uniform over all orders and a bounded number of blocks. At \(x=1\) take all three dimensions equal to \(s\), with \(s=p^{\theta+o(1)}\) and \(0<\theta<1/3\). Each axis has \(s+1\) endpoints but even the entire binary word on \(ks^3\) sites has only \(ks^3+1=o(p)\) endpoints. The obstruction has order one. At natural width \(\lceil\log_2p\rceil\), three polynomially large axis supports already require three dimensions of order \(\ln p\); the balanced mixing condition does not give a uniform original-width entropy bound.

## Log-free mixing by choosing the projections

With additional copies of the rectangle, one can also keep independent input words on **every** axis, choose the projection coefficients deterministically, and remove the logarithms from the sufficient condition. This part uses the classical finite-field Cartesian direction estimate. For a probability law \(\mu\) on the field set \(Q(\mu)=\sum_z\mu(z)^2-1/p\). Given two input laws \(\mu,\nu\) of support sizes \(a,c\ge2\), write \(A,B\) for their supports. For any prescribed \(t\ne0\), some nonzero \(u\in A-A,\ v\in B-B\) satisfy
\[
           Q\bigl(\operatorname{law}(vX+tuY)\bigr)
                          \le 12\,Q(\mu)Q(\nu),                          \tag{5}
\]
where \(X,Y\) are independent with the respective laws.

Indeed, when \(ac>p\) every nonzero ratio occurs in \((A-A)/(B-B)\) by pigeonholing the projections of the \(ac\) points. The average in (2), divided by \(p\), then gives (5) with constant \(p/(p-1)\). For \(ac<p\) the Cartesian direction theorem supplies at least \(ac-\min(a,c)\ge ac/2\) nonzero ratios. At each such direction the collision with identical input pairs costs \(U_\mu U_\nu\), where \(U_\mu=\sum\mu^2\). Any two input pairs differing in both positions collide in at most one direction. Thus the least collision costs at most \(U_\mu U_\nu+2/(ac)\le3U_\mu U_\nu\), also after scaling the directions by \(t\). In this second case both supports have size at most \(p/2\), so \(U_\mu\le 2Q(\mu)\) and \(U_\nu\le 2Q(\nu)\). The equality case \(ac=p\) does not occur. [Cartesian direction theorem and two-rectangle encoding](two-rectangles-of-original-bits-separate-a-prefix-and-its-decimation.md)

For positive axis lengths \(b_1,\dots,b_k\), write \(t_0=1,\ t_i=\prod_{j=1}^i b_j,\ V=t_k\). Sample independent endpoints \(X_i\) of laws \(\mu_i\) supported on \(S_{b_i}(x^{t_{i-1}})\), with support sizes at least two. There exist nonzero coefficients and a translation for which the affine sum of all these independent inputs is realized on the first \(2^{k-1}V\) original binary sites and has
\[
                         pQ_{\rm out}
                       \le 12^{k-1}p\,\prod_{i=1}^k Q(\mu_i).             \tag{6}
\]
To preserve the stated axis strides, keep the partially encoded word after axis \(i\) in \(2^{i-1}\) copies of the interval \([0,t_i)\), whose starting exponents are \(hV,\ 0\le h<2^{i-1}\). For the next axis, adding \(jt_i,\ 0\le j<b_{i+1}\), to these old sites makes distinct cells in the same copies of \([0,t_{i+1})\). On one such collection encode the previous word multiplied by a signed difference of axis \(i+1\); complement the word on the negative copies. On a second collection, displaced by \(2^{i-1}V\), multiply the new input by a signed difference between two binary representatives of the previous output. Complement at the negative sites of this fixed difference. These two collections are disjoint. Their relative field scale is the prescribed nonzero \(t\) in (5), and all complements give fixed translations. This implements (5) at each step, proving (6). A uniform field output already stays uniform after subsequent independent sums, including in this construction.

For uniform axis endpoints of sizes \(a_i\) the right side of (6) is at most \(12^{k-1}p/\prod_i a_i\). In particular for three balanced axes no logarithmic loss remains: \(\prod_i a_i/p\to\infty\) suffices at width \(4V\), and two copies give pointwise mixing at width \(8V\). For independent **fair binary input words** on the axes one can use \(Q(\mu_i)=e^{-E_i}-1/p\), with \(E_i\) their actual collision entropies. The final tape reuses input words on the designated copies, so (6) controls this explicit encoding and gives its support as a subset of the ordinary binary support.
