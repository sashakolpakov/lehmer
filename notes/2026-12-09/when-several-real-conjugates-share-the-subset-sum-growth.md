# When several real conjugates share the subset-sum growth

Let \(\alpha\) vary among algebraic units, \(H=\ln M(\alpha)>0\), with \(H\to0\). Suppose \(r\) distinct positive real conjugates \(\beta_i>1\) satisfy
\[
   y_i=\frac{\ln\beta_i}{H}\ge c>0,\qquad
   \sum_{i=1}^r y_i\longrightarrow S .
\]
Here \(r,c\) are fixed. There is no required separation between two \(y_i\). Take a Bernoulli mask with retention \(\theta/H\to\lambda\in(0,\infty)\) on the first \(n\) sites. Use uniform digits \(0,\ldots,q-1\) on the retained sites. For the negative log \(E_q\) of their conditional collision probability, as \(nH\to\infty\),
\[
                 \liminf\frac{\mathbb E E_q}{nH}
                              \ge\min(S,\lambda\ln q).                  \tag{1}
\]
The same assertion holds for a collection of negative real conjugates of modulus above one, or for conjugates of one sign inside the circle using \(y_i=|\ln|\beta_i||/H\). The parity argument below permits any mixture of signs. Thus if a bounded number of real conjugates on one side of the circle accounts for \(1-o(1)\) of \(H\), the **exact** rate is \(\min(1,\lambda\ln q)\), even when every individual place carries only a fraction of the expansion. Conjugates with \(y_i\to0\) may be dropped after taking a subsequence.

For the upper bound in this last assertion, take \(n\to\infty\) at each unit first, or assume \(d\ln(2n)=o(nH)\) for a varying unit of degree \(d\). Then \(\mathbb E\ln Y_q/(nH)\le\min(1+o(1),(\theta/H)\ln q)\), where \(Y_q\) is the conditional support. This follows from \(Y_q\le q^{|J|}\) and the conjugate-box count \(Y_q\le e^{nH}(Cqn)^d\). The same two-sided limit holds for the support, collision entropy and intermediate Rényi entropies. At natural width \(n=\lceil\log_2p\rceil\) it holds also at every reducing prime under these limits, since a nonzero native difference has absolute norm at most \(((q-1)n)^d e^{(n-1)H}\). [One-place crossover and full-degree radicals](the-crossover-in-binary-doubling-on-a-rare-random-mask.md)

## Independent perturbations at several real places

We give the proof for the exterior positive conjugates. Write \(v(t)=(e^{y_i t})_{i=1}^r\), with nodes \(c\le y_1<\cdots<y_r\le1\). Write \(A\) for the invertible linear map sending values \(f(y_i)\) to their successive divided differences \(f[y_1],f[y_1,y_2],\ldots,f[y_1,\ldots,y_r]\). Its determinant is the reciprocal of \(V(y)=\prod_{i<j}(y_j-y_i)\). This map will be applied both to endpoints and to their tolerances.

Fix \(0<\varepsilon<1/4\), a small cell length \(\delta>0\), and then a large \(\Delta\) that is an integer multiple of \(\delta\). A cell consists of \(\lceil\delta/H\rceil\) sites. In its interior omit a fraction \(\varepsilon\) at each edge, up to rounding. Each bin consists of \(\Delta/\delta\) cells and has rescaled length \(\Delta_H\to\Delta\) in the time \(t=Hi\). Take blocks of \(K=\lceil\Delta\rceil\) bins, dropping the final partial block. The probability that a cell interior is occupied tends to \(p_0=1-e^{-(1-2\varepsilon)\lambda\delta}\). Keep exactly
\[
                   k=\left\lfloor(1-\varepsilon)p_0\Delta/\delta\right\rfloor
\]
occupied cells from each bin if every bin in the block has at least \(k\), and discard the block otherwise. In each cell kept, choose one retained site uniformly. The limiting bad-block probability is at most \(K e^{-c_{\varepsilon,\delta,\lambda}\Delta}\) by binomial concentration. Given the chosen cells and the block being good, the sites selected inside them are independent uniform interior positions. The choice of cells depends only on their occupancy indicators and, if needed, independent randomness. Every pair of their rescaled positions is separated by at least \(\varepsilon\delta\) for small \(H\).

In the coordinates at the start of a block, its sites have columns \(v(t)\), with local time \(t\ge0\). Earlier sites have \(t<0\). The difference of any two earlier words is the evaluation at \(y_i\) of a function \(f(y)=\sum_{t<0}d_t e^{yt}\) with \(|d_t|\le q-1\) and at most \(k\) terms per earlier bin. For \(0\le l<r\) and \(y\in[c,1]\), \(|t|^l e^{yt}\le C_{r,c}e^{-c|t|/2}\). Geometric summation and the mean-value bound for divided differences show that \(\|Af\|_\infty\le R=C_{r,c,q} k/(1-e^{-c\Delta_H/2})\). The bound holds for all earlier choices even when the \(y_i\)'s approach one another.

Consider two independent digit tapes in the current block. Call a bin active if at least \(r\) of its \(k\) labels differ. Its probability of being inactive is
\[
        \rho_k=q^{-k}\sum_{l=0}^{r-1}\binom kl(q-1)^l
                  =\exp(-k\ln q+O_{r,q}(\ln(2k))).
\]
If \(j\) is the last active bin, numbered from zero, condition on the cells, digit labels and all positions except \(r\) differing positions there. In increasing order their times are \(j\Delta_H+t_l\) with \(t_l\) in disjoint cell interiors. Their coefficients \(d_l\ne0\) are fixed. Put
\[
          F(t_1,\ldots,t_r)
                   = A\sum_{l=1}^r d_l v(j\Delta_H+t_l).
\]
Equality of the full two words requires \(F\) to hit a translate of the cube \([-R,R]^r\). Its Jacobian determinant throughout the product of cell interiors satisfies
\[
 |\det F'|=
 e^{(\sum_i y_i)j\Delta_H}\Big(\prod_i y_i\Big)\Big(\prod_l |d_l|\Big)
       \frac{\det(e^{y_i t_l})}{V(y)}
 \ \ge\ C_{r,c,\varepsilon,\delta}\ e^{(\sum_i y_i)j\Delta_H}.          \tag{2}
\]
Indeed expanding the exponential kernel by Cauchy–Binet gives a nonnegative term for each strictly increasing tuple of nonnegative powers. The term \(0,1,\ldots,r-1\) equals \(V(y)V(t)/\prod_{l=0}^{r-1}l!\). The other generalized Vandermonde determinants are nonnegative on increasing positive nodes, by their Vandermonde times Schur polynomial formula. Finite Taylor truncations followed by a limit justify the expansion. The gap between cells bounds \(V(t)\) below.

The map \(F\) is injective on that product. For two distinct argument vectors subtract their values using the fundamental theorem of calculus on each variable. The matrix with the resulting averaged derivative columns has determinant equal to the integral of their determinants at independently interpolated positions. Their signs agree everywhere by (2), and that determinant is nonzero. Thus equality forces all argument differences to vanish.

For independent continuous uniform times on the interiors the change-of-variables formula now bounds the hit probability by \(C_{r,c,\varepsilon,\delta} R^r e^{-(\sum_i y_i)j\Delta_H}\). For discrete positions, add independent uniform jitter over one grid interval of length \(H\) and enlarge each interior by at most \(H\). The continuous joint density is bounded by \(C_{\varepsilon,\delta,r}\); the ordering and gap in (2) persist. In divided-difference coordinates the jitter displaces the image by \(O_K(H)\) at fixed bin parameters. Indeed all derivatives in \(y\) through order \(r-1\) of \(y e^{yt}\) are bounded uniformly on \(0\le t\le K\Delta_H+1\). Thus the same bound holds with \(R+O_K(H)\). It is uniform over the target translation and the chosen labels.

For each fixed submask the collision probability after appending a block is at most the earlier collision probability times the probability that the current block difference is within \(R\) in these coordinates. This follows by conditioning on the block difference and bounding each translated earlier difference atom by its zero atom using Cauchy–Schwarz. Independently, all bins later than \(j\) being inactive costs \(\rho_k^{K-1-j}\). The mean close-pair probability on a good block, in the limit superior as \(H\to0\), is therefore at most
\[
 \rho_k^K+
 C_{r,c,\varepsilon,\delta,q}(1+k)^r\!
          \sum_{j=0}^{K-1}\rho_k^{K-1-j} e^{-Sj\Delta}.
\]
Each summand is at most \(\exp(-(K-1)\min(-\ln\rho_k,S\Delta))\). Jensen bounds the expected negative log from below. Summing complete blocks, multiplying by their good probability and dividing by \(nH\) gives in the limit as \(\Delta\to\infty\) at least
\[
                  \min\big(S,(1-\varepsilon)p_0\,\ln q/\delta\big).
\]
The last incomplete block is negligible because \(nH\to\infty\) for each fixed set of bin parameters. The full mask has at least the submask collision entropy by convolution. Send \(\delta\downarrow0\) and \(\varepsilon\downarrow0\) to obtain (1). For a collection of negative conjugates the common sign at each site is fixed by its parity. Condition on the selected sites' parities when applying (2), use the grid of spacing \(2H\), and absorb the common sign into \(d_l\). Earlier differences still have coefficients of modulus at most \(q-1\). For contracting conjugates reverse the tape and rescale coordinates.

## Mixed signs at coalescing expansion rates

For distinct real exterior conjugates of arbitrary signs set \(y_i=\ln|\beta_i|/H\). Assume \(c\le y_i\le1\) and \(\sum y_i\to S\). We prove (1) by passing to any subsequence on which the signs are fixed and all \(y_i\) converge. For each distinct limiting rate \(u\) let \(p_u,m_u\) be the multiplicities with positive and negative sign. Take divided differences separately within each cluster of common limit and sign. On any fixed time window the limiting coordinates on a site of parity \(\tau=(-1)^i\) are
\[
     \frac{t^l}{l!}e^{ut}\quad(0\le l<p_u),\qquad
     \tau\frac{t^l}{l!}e^{ut}\quad(0\le l<m_u).
\]
Convergence is uniform by the integral formula for divided differences. At a block start divide the original coordinates by the **absolute** powers for that start, so the parity is the original site parity. Earlier differences stay in a cube of radius \(O_{r,c,q}(1+k)\) by the same derivative estimate, since within each cluster and sign the earlier coefficient attached to a given site is the same in every row.

Sample the even and odd sites independently as above within each bin. Each parity now has \(k\) sites per good bin with \(p_0=1-e^{-(1-2\varepsilon)\lambda\delta/2}\). Keep a block if both samplings succeed. Declare a bin active for a parity if at least \(L=\sum_u\max(p_u,m_u)\) of its labels differ. Use \(\rho_k\) with \(L\) in place of \(r\). Write \(j_1\ge j_2\) for the last active bins of the two parities, using \(-1\) for a silent parity. There are at most \(2(K+1)^2\) choices.

At the later active parity, retain one row for each order \(l<\max(p_u,m_u)\) in each cluster. The limiting columns there span a subspace of dimension \(L\). The other \(r-L=\sum_u\min(p_u,m_u)\) coordinates can be taken as differences between each pair of duplicate rows, with the sign chosen to annihilate the later parity. On the earlier parity these quotient coordinates are, up to signs, twice the functions of orders \(0,\ldots,\min(p_u,m_u)-1\). If both parities have active bins, leave \(L\) differing positions hidden from the later one and \(r-L\) from the earlier one. In the limiting coordinates the Jacobian is block triangular. For either diagonal block the confluent version of (2) applies: start with distinct nodes in each cluster, apply divided differences within clusters, then take limits. The cross-cluster Vandermonde factors tend to strictly positive numbers. The diagonal determinants have constant sign and magnitudes bounded below by constants times \(\exp(Aj_1\Delta)\) and \(\exp(Bj_2\Delta)\), where
\[
        A=\sum_u u\max(p_u,m_u),\qquad B=\sum_u u\min(p_u,m_u).
\]
Each diagonal block uses ordered separated cells within its own parity. Cells of opposite parities may overlap. The limiting map is injective by the quotient coordinates first and the remaining coordinates second, using the averaged-column argument in each diagonal block. If exactly one parity is active, use just its \(L\) coordinates. The other contributes zero to the volume exponent. These statements also cover \(r-L=0\) with the empty determinant equal to one.

At fixed \(K,\Delta\), convergence to this limiting map changes the target cube by \(o(1)\), uniformly in the sites after each block is rescaled at its start. Rounding times to parity grids changes it by \(O_K(H)\). Thus the volume bound from the limiting map applies, with a polynomial factor in \(1+k\). The agreement cost is \(\rho_k^{(K-1-j_1)+(K-1-j_2)}\) and the volume exponent is at least \((S/2)\Delta\big(\max(j_1,0)+\max(j_2,0)\big)\), since \(A\ge B,\ A+B=S\). In case both are silent use only their agreement cost. The combined negative log is at least
\[
           (K-1)\min(S\Delta,-2\ln\rho_k)-O_{r,c,\delta,\varepsilon,q}(\ln(2K)).
\]
Constants may depend on the limiting clusters, which stay fixed in this order of limits. Summing over the two last bins costs only \(O(\ln(2K))\) more. Sending the bin parameters to their limits proves (1) with all exterior real signs combined. Reversing the word gives the interior version with both signs. There is also a two-real-dimensional theorem for any one nonreal conjugate pair, allowing its argument to vary arbitrarily. [Nonreal pair estimate](the-rare-mask-crossover-at-a-nonreal-conjugate-pair.md)

## An explicit regularized transform

When \(S=1\), put \(u=\ln2,\ v=\ln3,\ a=v-u\). For \(D_\alpha\) the width limit of expected log doubling per site, the rescaled curve \(D_\alpha(\lambda H)/H\) tends to
\[
           g(\lambda)=\min(1,\lambda v)-\min(1,\lambda u).
\]
The same profile holds under the simultaneous width hypothesis above. Its maximum \(1-u/v\) is attained only at \(\lambda=1/v\). At fixed sources the [signature-independent sparse and Gaussian bounds (4)](reading-the-dissociated-rank-from-a-regularized-sum-of-doubling-deficits.md#random-thinning-at-an-algebraic-unit) give an integrable majorant after scaling. Hence, locally uniformly for \(\operatorname{Re}s>0\) in the iterated limit, the Mellin transform of \(D_\alpha(\theta)/\theta\), divided by \(H^s\), tends to
\[
     \Phi(s)=\int_0^\infty\lambda^{s-2}g(\lambda)\,d\lambda
              =\frac1s\int_u^v t^{-s}\,dt .
\]
The equality follows from \(g(\lambda)=\int_u^v\lambda\,{\bf1}_{\lambda t<1}\,dt\). After subtracting \(a/s\) from both normalized transforms, convergence continues locally uniformly to \(\operatorname{Re}s>-1\), by the sparse bound at zero. In particular the regularized deficit is \(a\ln(1/H)+v\ln v-u\ln u-a+o(1)\). The finite-part assertion also holds in the simultaneous limit: the first sparse bound in the harmonic-sum proof is uniform since \(b_n\gg nH\), and the embedding bound gives \(D_n/H\le1+o(1)\) for the large-density tail with weight \(\lambda^{-2}\). These limits describe what any sequence of small units in the stated class would have to exhibit. Existence of a sequence with \(H\to0\) is not assumed in the finite-rank results.


## Zeros seen by a finite cyclic count

For each fixed nonzero integer \(j\), set
\[
             s_j=1+\frac{2\pi i j}{\ln(v/u)} .
\]
Each \(s_j\) is a simple zero of \(\Phi\), by its integral formula. Along any class attaining the full profile with the signature-independent tail bound, every sufficiently small fixed disk around \(s_j\) contains exactly one zero, counted with multiplicity, of the actual width-limit Mellin transform for all sufficiently small \(H\) in the sequence. This follows by locally uniform convergence and Rouché's theorem. More generally the number of zeros in any bounded annulus whose closure lies in \(\operatorname{Re}s>0\) and whose boundary avoids all \(s_j\) eventually equals the number of these \(s_j\)'s inside it.

There are finite prime representatives of these counts. For width \(n\) the actual rational transform in a marked prime is explicitly
\[
 \mathcal M_{n,x}(s)=\frac{(n-1)!\,\Gamma(s)}{\Gamma(s+n)}
                  \sum_{m=1}^n \frac{\ell_m(x)}{m!}(s)_{m-1}.
\]
Here \((s)_{m-1}=s(s+1)\cdots(s+m-2)\) with \((s)_0=1\). This is the beta integral of the binomial mask probabilities times \(\theta^{s-2}/n\). At fixed source the integrands converge locally uniformly after integration on compact subsets of \(\operatorname{Re}s>0\), by domination from \(D_n(\theta)\le a\theta\). At its sufficiently large reducing primes of natural width every labeled count agrees. Thus the zeros in each such disk or annulus are detected by the displayed finite polynomial in the iterated limit. The same conclusion follows at the designated split primes. These are zeros of the transform of endpoint counts. Identifying them with eigenvalues of a scattering operator would require a further identity.

For comparison, take a characteristic-zero radical \(2^{1/t}\) or its faithful finite partition. At finite width the exact run expansion gives
\[
    D_n(\theta)/\theta=a-\sum_{l=2}^n w_l\theta^{l-1},\qquad
    w_l=c_l\,(n-(l-1)t)_+/n,\qquad
    c_l=2f(l-1)-f(l-2)-f(l),
\]
with \(f(l)=\ln(2-2^{-l})\). All \(w_l\ge0\) and \(\sum w_l\le a\) by telescoping. Then \(s\mathcal M_{n,x}(s)=a-\sum w_l+\sum(l-1)w_l/(s+l-1)\). Its imaginary part has strict sign opposite to \(\operatorname{Im}s\) whenever any weight is positive. It is positive on the positive real axis. All its zeros are real and negative, including the empty-zero case of constant \(s\mathcal M_{n,x}\). [Run identity for the radial multipliers](where-the-harmonic-deficit-of-a-power-list-can-diverge.md#a-sharp-bound-at-every-nonunit-and-at-large-or-small-conjugate-moduli)
