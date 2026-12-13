# Which prefixes can reach a random endpoint at a Salem prime

Fix a Salem number \(1<\beta<\sqrt2\), let \(\eta=1/\beta\), and put \(R=1/(1-\eta)\). A bit string \(u\) of length \(b\) has real coordinate \(s(u)=\sum_{j<b}u_j\eta^j\). Associate to it the open interval
\[
                     I_u=(s(u),s(u)+R\eta^b).
\]
Write \(X=\sum_{j\ge0}B_j\eta^j\) with ordinary independent fair bits. At time \(n\) use independent fair bits to generate one endpoint in \(\mathbb Z[\beta]\). For any fixed family \(F\) of initial strings and any fixed family \(G\) of terminal strings read inward from the last site, ask if this endpoint can be reached with **every** pair \((u,v)\in F\times G\). All representations in this question have exactly \(n\) available sites. With nonempty fixed finite families of the respective prescribed widths, the limit of this probability is
\[
        \Pr\{X\in\bigcap_{u\in F} I_u\}\,
        \Pr\{X\in\bigcap_{v\in G} I_v\}.                         \tag{1}
\]
Use a single empty string for an unrestricted end. The same limit holds at every reducing root of the minimal polynomial in \(C_p\), at \(n=\lceil\log_2 p\rceil\), as the prime tends to infinity. This counts endpoints with their fair bit-string probabilities.

In fact the entire finite set of attainable pairs at a sampled endpoint converges in distribution to
\[
     \{u:X\in I_u\}\ \times\ \{v:\widetilde X\in I_v\},
\]
where \(\widetilde X\) is an independent copy. In the unweighted existence question a finite family of prescribed prefixes has a common endpoint at all sufficiently large widths exactly when its intervals have a common point. Equivalently, it suffices that each pair has a common point. The left endpoints and an extremal right endpoint decide this for the whole family.

## Filling the two real intervals with binary digits

Let \(O=\mathbb Z[\beta]\). For an order point \(y\) and a word of width \(N\), write its real coordinates in the normalization
\[
     r_-(y)=\sigma_-(y),\qquad r_+(y)=\beta^{-(N-1)}\sigma_+(y),
\]
where \(\sigma_-(\beta)=\eta\) and \(\sigma_+(\beta)=\beta\). For binary sums both are in \([0,R]\). Write \(v(y)\) for the other embedding coordinates, one per conjugate pair.

We use the following consequence of the native binary window. For any compact interval \(J\subset(0,R)\) there is \(c_\beta>0\) such that for all sufficiently large \(N\), every \(y\in O\) with \(r_-(y),r_+(y)\in J\) and \(\|v(y)\|\le c_\beta N\) has a binary representation on the \(N\) sites. The starting width may depend on \(J\). [Native window, display (5), and finite real mesh](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md)

First take an odd width \(N=2m+1\). Multiplying the native box on \([-m,m]\) by \(\beta^m\) gives fixed real center \(C_0\) and positive radius \(a\) in **each** normalized coordinate and neutral radius \(c m\). Shrink the radii if necessary. To reach other compact normalized real intervals, reserve \(k\) bits at each end. For each \(x\in J\), the lower end can realize a polynomial \(E_k\) with
\[
                 |\eta^{-k}(x-E_k(\eta))-C_0|<a/4 .
\]
Indeed reverse its \(k\) digits. In the expanding coordinate one now needs a sum of the first \(k\) powers of \(\beta\) within \(a/(4\beta)\) of \(\beta^{k-1}x-C_0/\beta\). This target stays a fixed fractional distance from both ends of the attainable real range, and the finite-width binary mesh has error tending to zero there. Take \(k\) sufficiently large depending only on \(J,\beta\). The same steering works from the upper end in reverse order, and the effect of each end on the opposite normalized residual is \(O_{\beta,k}(\eta^N)\). For even widths use \(k\) digits at one end and \(k+1\) at the other, which makes the remaining middle odd. For unequal reserved lengths \(k,l\), the middle normalized coordinates are obtained by subtracting both ends and scaling the lower coordinate by \(\eta^{-k}\), the upper by \(\eta^{-l}\). The neutral cost of all reserved digits is bounded independently of \(N\), and shifting into the middle acts on the neutral coordinates by rotations. For a sufficiently small fixed \(c_\beta\) the cited box now fills the exact residual. The real mesh uses the decay of the gaps between successive binary sums for this Salem range. [Feng, Theorem 1.4](https://arxiv.org/abs/1109.1407)

To impose a specified pair of outer strings of lengths \(b,l\), remove them and divide by the unit \(\beta^b\). For the middle word the lower real coordinate is \(\eta^{-b}(r_-(y)-s(u))+O_{\beta,b,l}(\eta^N)\), and the upper one is \(\eta^{-l}(r_+(y)-s(v))+O_{\beta,b,l}(\eta^N)\). Hence if the original coordinates stay a fixed distance inside the respective intervals and the neutral norm is \(o(N)\), the exact middle can be filled for every indicated pair at once, using a separate representation for each. Conversely a represented endpoint lies in the closed intervals at both ends. For a common initial family whose outer extremal intervals only touch at their boundaries, even the maximum positive finite tail is strictly smaller than \(R\eta^b\), so equality of the extreme separation forbids a common finite endpoint.

## Taking the fair endpoint law

The real coordinates of a fair word converge jointly to \((X,\widetilde X)\). To check independence, truncate to the first and last \(k\) digits, take \(N>2k\), then let \(k\to\infty\). In any neutral embedding the sum has bounded mean and variance \(N/4\), giving \(\|v(y)\|=o(N)\) in probability. The distribution of \(X\) has no atoms. For example, choose a stride \(m\) with \(\eta^m<1/2\). Distinct infinite binary subsequences on that lane have distinct sums, its independent fair law has no atoms, and the remaining lanes convolve with this law. The support is all of \([0,R]\), since the two intervals for the first bit cover it. Excluding arbitrarily small neighborhoods of the finitely many cylinder boundaries now proves (1), convergence of the whole set, and the asserted existence criterion.

Finally every nonzero signed difference at this width has nonzero norm of size at most \(C_\beta\beta^N N^{\deg\beta-2}\). For \(N=\lceil\log_2p\rceil\) this is less than \(p\) at all sufficiently large reducing primes. Thus every native possibility and every impossibility for each bit string are detected on the actual prime cycle.

For Lehmer's degree-ten Salem number, at least \(11.9290\%\) and at most \(11.9741\%\) of fair endpoints in the limit admit all sixteen four-bit prefixes. Its distinct-endpoint fraction at typical widths is \(2\eta^4-1=0.0446863\ldots\). The fair bounds follow from a finite exact count. Put \(Y=(1-\eta)X\), \(Q=2^{20}\), and take \(l=85013713092704/10^{14}\), \(u=l+10^{-14}\). Substitution in the reciprocal polynomial \(T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1\) brackets its unique root \(\eta\) in \((0,1)\). Set \(a_j=\lfloor Q(1-u)l^j\rfloor\), \(0\le j<88\). For \(T=\sum_{j<88}B_j a_j\) one has \(T\le QY\le T+89\), since
\[
 \lceil Q u^{88}\rceil+\sum_{j<88}\left(\lceil Q(1-l)u^j\rceil-a_j\right)=89 .
\]
The event is \(1-\eta^4<Y<\eta^4\). In \(\prod_{j<88}(1+z^{a_j})\), sum the coefficients of integer degrees \(k\) with \(Q(1-l^4)<k<Ql^4-89\) for the lower bound and \(Q(1-u^4)-89<k<Qu^4\) for the upper bound. The respective counts are \(36918471769699907798597632\) and \(37058018769862474890756096\), each with denominator \(2^{88}\). [Distinct-endpoint law and its exceptional widths](the-fraction-of-salem-endpoints-admitting-every-prescribed-prefix.md)

## How the probability drops at the last admissible lengths

Put \(H=\ln\beta\), \(q=\eta^b\). For all \(2^b\) initial strings the intersection has normalized interval \((1-q,q)\) in the coordinate \(X/R\). Thus the exact limiting probability is
\[
                    L_{\beta,b}=\Pr\{1-q<X/R<q\}.                      \tag{2}
\]
For full freedom at both ends of the same width the answer is \(L_{\beta,b}^2\). The limiting probability is zero at \(q\le1/2\), and strictly positive otherwise.

The variance of \(X/R\) is \((1-\eta)/(4(1+\eta))\). Its standardized centered variable is a sum of independent signs with coefficients \(a_j=\sqrt{1-\eta^2}\,\eta^j\). They have squared sum one and third absolute sum \(O(\sqrt H)\), so the Berry–Esseen bound gives a uniform error \(O(\sqrt H)\) in its Gaussian distribution function. In particular, along any sequence of Salem numbers with \(H\downarrow0\), if
\[
                   b=\frac{\ln2}{H}-\frac{u+o(1)}{\sqrt H},
\]
then \(L_{\beta,b}\to (2\Phi(\sqrt2\,u)-1)_+\), with \(\Phi\) the standard Gaussian distribution function. For \(bH\le\ln2-\varepsilon\) with fixed \(\varepsilon>0\), Hoeffding's inequality in (2) bounds the missing probability by \(2\exp(-c_\varepsilon/H)\). The width or prime limit is taken first at each fixed algebraic source. These estimates measure how many fair words can be rewritten with all requested ends. They still allow the log Mahler measure of the source to tend to zero.

## Testing random prescribed strings at one endpoint

Let \(V_{H,b}\) be the limiting fraction of the \(2^b\) possible prefixes attainable from a fair endpoint, with each bit string counted once. The preceding joint convergence identifies this as a random variable. Put \(Y=X/R\) and let \(Y_b'=(1-\eta)\sum_{j<b}B'_j\eta^j\) use independent fresh fair bits. Then
\[
       V_{H,b}=\Pr\{Y-q<Y_b'<Y\mid Y\},\qquad q=e^{-bH}.           \tag{3}
\]
In particular this experiment can be performed on the original prime cycle by independently proposing a prefix after the endpoint is sampled.

A randomly prescribed prefix remains possible on a longer scale than the worst prescribed prefix. If \(bH=\tfrac12\ln(1/H)+s+o(1)\) for fixed real \(s\) as \(H\downarrow0\), then
\[
 \begin{split}
 V_{H,b}&\ \Longrightarrow\ \Phi(G+\sqrt2e^{-s})-
                                   \Phi(G-\sqrt2e^{-s}),\\
 \mathbb E V_{H,b}&\ \longrightarrow\ 2\Phi(e^{-s})-1,
 \end{split}                                                        \tag{4}
\]
where \(G\) is standard normal. In fact \(Y_b'\) has mean \((1-q)/2\) and variance \((1-q^2)\operatorname{Var}(Y)\). Apply the same Berry–Esseen estimate as above to \(Y\) and to the standardized truncated sum, whose omitted fraction of the variance tends to zero. The half-width \(q/(2\sqrt{\operatorname{Var}(Y)})\) tends to \(\sqrt2 e^{-s}\). Averaging over \(G\) uses the variance two of the difference of two independent standard normals.

Already at \(bH\to a>\ln2\), when every endpoint excludes at least one prescribed string, detecting one by sampling independently at a *single* fair endpoint takes an exponential number of proposals in \(1/H\). Define
\[
  \Lambda_v(t)=\int_0^v\ln\frac{1+\exp(t e^{-x})}{2}\,dx,\qquad
  I_v(z)=\sup_t\{tz-\Lambda_v(t)\}.
\]
Write \(J(a)=I_a(1/2)>0\) and let \(t_a>0\) be the unique solution of \(\Lambda_a'(t_a)=1/2\). For each fixed \(a>\ln2\), if \(K\) independent strings are tested, the probability that all are possible tends to one when \(\limsup H\ln K<J(a)\), and tends to zero when \(\liminf H\ln K>J(a)\). At the transition, with \(v=bH\to a\), if
\[
        \ln K= I_v(1/2)/H-h/\sqrt H+o(1/\sqrt H)
\]
for fixed real \(h\), this probability tends to \((2\Phi(\sqrt8 h/t_a)-1)_+\).

Here are details of the tail estimate needed for this sharp transition. For \(z\) in a fixed neighborhood of \(1/2\), take it small enough to stay strictly between the mean \((1-e^{-v})/2\) and the right endpoint \(1-e^{-v}\). For \(v\) close to \(a\) one has uniformly
\[
          \ln\Pr(Y_b'\ge z)=-I_v(z)/H+O_a(\ln(1/H)).
\]
Indeed the scaled logarithmic moment generating function \(H\ln\mathbb E\exp(tY_b'/H)\) is \(\Lambda_v(t)+O_a(H)\), also for its first two derivatives on compact \(t\)-intervals, by Riemann sums and \((1-e^{-H})/H=1+O(H)\). The optimizing positive tilt for the finite sum has tilted mean exactly \(z\) and differs by \(O_a(H)\) from the continuous optimizer. Its tilted variance is comparable to \(H\) and the standardized third absolute moment sum is \(O_a(\sqrt H)\). At that tilt Berry–Esseen gives mass at least \(c_a\sqrt H\) on \([z,z+C_a H]\) for sufficiently large fixed \(C_a\). Undoing the bounded tilt on this interval matches the Chernoff upper bound to the log accuracy stated.

By symmetry of \(Y_b'\), the more probable of the two failure tails in (3) is the upper tail at \(1/2-|Y-1/2|\), up to choices of strict endpoints which have probability zero over \(Y\). The sum of the two tails lies between the larger one and twice it. Since \((Y-1/2)/\sqrt H\Rightarrow G/\sqrt8\), Taylor expansion of \(I_v\) gives
\[
   \sqrt H\big(\ln(1-V_{H,b})+I_v(1/2)/H\big)
                                \ \Longrightarrow\ t_a |G|/\sqrt8 .
\]
The assertion for the sampled proposals follows from \(\mathbb E[V_{H,b}^K]\). For each fixed source and number of probes (3) is first taken in the prime-width limit. Uniformity in the reducing prime as the source itself varies is a separate issue.

Finally, at a fixed source the exponential decay in \(b\) of the success probability of a *single* random prefix is exactly the ordinary fair collision exponent. Let \(c_b\) be the probability that two fair width-\(b\) native sums are equal. Then
\[
            c_b\le \mathbb E V_{H,b}\le C_\beta (b+1)^{d-2}c_b,
                       \qquad d=[\mathbb Q(\beta):\mathbb Q].
\]
For the lower bound the first \(b\) bits of the sampled endpoint themselves supply a prefix value. If an independent head has exactly that value it succeeds. Conversely success requires two independent partial values of \(X\) through width \(b\) to differ by at most \(R\eta^b\). Distinct partial values in the contracting coordinate differ by at least \(c_\beta\eta^b/(b+1)^{d-2}\), because their expanding coordinate difference is \(O_\beta(\beta^b)\), their neutral differences are at most \(b\), and their nonzero integral norm has absolute value at least one. The graph of near pairs therefore has maximum number of neighbors, including the center, at most \(C_\beta(b+1)^{d-2}\). With vertex weights equal to the fair probabilities, \(2w_xw_y\le w_x^2+w_y^2\) gives the upper bound. The polynomial factor disappears from the fixed-source exponential rate. Its dependence on the degree matters for the uniform Lehmer question.
