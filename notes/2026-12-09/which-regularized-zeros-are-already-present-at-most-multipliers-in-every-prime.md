# Which regularized zeros are already present at most multipliers in every prime

Let \(n=\lceil\log_2 p\rceil\), \(u=\ln2,\ v=\ln3,\ a=v-u\). At \(x\in\mathbb F_p^\times\) let \(D_{n,x}(\theta)\) be the expected log doubling of binary subset sums on an independently retained fraction \(\theta\) of the first \(n\) powers, divided by \(n\). Let \(\mathcal M_{n,x}(s)=\int_0^1\theta^{s-2}D_{n,x}(\theta)\,d\theta\), initially for \(\operatorname{Re}s>0\). For every \(A>0\), at every sufficiently large prime, all but \(O_A(p/n^A)\) multipliers satisfy
\[
 \mathcal M_{n,x}(s)
   = \frac{u^s}{s}\int_u^v t^{-s}\,dt
                              +O_{A,K}\!\left(\frac{\ln n}{n}\right)    \tag{1}
\]
on every fixed compact set \(K\) in the complex plane once \(n\) is sufficiently large in terms of \(K\). At zero the common pole \(a/s\) is subtracted from both sides. The same exceptional set works for every \(K\). In particular, the nonnegative regularized sum \(\mathcal B_n(x)\), the negative constant term at zero, satisfies
\[
 \mathcal B_n(x)= v\ln(v/u)-a+O_A((\ln n)/n)
                     =0.1005125895\ldots+O_A((\ln n)/n).               \tag{2}
\]

On each sufficiently small fixed disk around \(s_j=1+2\pi i j/\ln(v/u)\), \(j\ne0\) fixed, exactly one zero occurs, counted with multiplicity. Its distance from \(s_j\) is \(O_{A,j}((\ln n)/n)\). The count on any fixed bounded annulus whose boundary avoids the \(s_j\) and the pole is eventually the number of the \(s_j\) inside it. The same statements apply to a proportion tending to one of the primitive roots at **each** prime. The factor \(u^s\) has no zeros, so these counts coincide with the limiting zero counts for a hypothetical small Salem sequence. The finite part (2) separates the two regimes. [Small-source limiting transform and its zeros](when-several-real-conjugates-share-the-subset-sum-growth.md#zeros-seen-by-a-finite-cyclic-count)

## A root count for the exceptional multipliers

On a uniform \(m\)-subset \(J\), take two independent uniform \(q\)-digit words, \(q=2,3\), with digits from zero through \(q-1\). Denote their conditional collision probability at the fixed mask and mark by \(C_q(J,x)\). The probability of identical label words is \(q^{-m}\). Every other difference polynomial has degree \(<n\) and is nonzero modulo \(p>2\). Summing over its possible roots, then averaging over masks and word pairs, gives
\[
    \sum_{x\ne0}\big(\mathbb E_m C_q(J,x)-q^{-m}\big)\le n .
\]
All terms are nonnegative. Thus, for \(T\ge1\), outside at most \(2n^2p/T\) multipliers, simultaneously for every \(m\) and both alphabets,
\[
                 \mathbb E_m C_q(J,x)\le q^{-m}+T/p .
\]
Write \(Y_q(J,x)\) for the number of distinct endpoints. Cauchy–Schwarz gives \(Y_q\ge1/C_q\). By Jensen and the deterministic upper bound, the mean \(\mathbb E_m\ln Y_q\) differs from \(\min(m\ln q,\ln p)\) by at most \(\ln(2T)\). The same sandwich holds for the conditional fair collision entropy averaged over \(J\). Since \(0\le nu-\ln p<u\), it follows that the mean log doubling \(\ell_m=\mathbb E_m\ln(Y_3/Y_2)\) satisfies
\[
           \left|am-\ell_m-(vm-un)_+\right|\le C(1+\ln T).              \tag{3}
\]

For exact agreement at small \(m\), also exclude every mark with a nonzero difference of coefficient height two supported on at most \(n/10\) sites. By the polynomial root bound their number is at most \(n\sum_{j=1}^{\lfloor n/10\rfloor}\binom nj4^j\le n\exp(n[H_2(1/10)+(\ln4)/10])\), with \(H_2(t)=-t\ln t-(1-t)\ln(1-t)\). The exponent is below \(0.465n\), while \(p>e^{u(n-1)}\). Outside these marks \(am-\ell_m=0\) throughout that range. Taking \(T=n^{A+3}\) proves the claimed exceptional count. Taking \(T=e^{\epsilon n}\) instead gives an \(O_K(\epsilon+1/n)\) transform error outside \(O(n^2p e^{-\epsilon n}+n e^{0.465n})\) marks.

## Integrating every fixed complex frequency

Conditioning on the mask size and using the beta integral yields exactly
\[
 \frac{a}{s}-\mathcal M_{n,x}(s)
 =\frac{\Gamma(n)}{\Gamma(n+s)}
    \sum_{m>n/10}(am-\ell_m)\frac{\Gamma(m-1+s)}{\Gamma(m+1)} .        \tag{4}
\]
It is enough to derive this for \(\operatorname{Re}s>0\) by writing \(a\theta-D_{n,x}\) as the binomial average of the deficits divided by \(n\). Both sides then continue to every fixed compact set for sufficiently large \(n\), with the common singularity at zero removed on the left. Uniformly on such a compact, the coefficient of \(am-\ell_m\) in (4) equals \(n^{-2}(m/n)^{s-2}(1+O_K(1/n))\), by the gamma ratio estimates for \(m>n/10\). Use (3) and the Riemann sum for the piecewise Lipschitz function \((vt-u)_+t^{s-2}\), defined to be zero near \(t=0\). The right side of (4) becomes
\[
           \int_0^1 (vt-u)_+ t^{s-2}\,dt+O_K((1+\ln T)/n).
\]
For positive real part, the complement of this integral in \(a/s\) is the Mellin integral of \(\min(u,\theta v)-\theta u\) with weight \(\theta^{s-2}\). Direct integration gives (1), and analytic continuation gives it throughout the stated domain. Taking the constant term gives (2). The model has precisely the displayed simple zeros because \(\int_u^v t^{-s}dt=(v^{1-s}-u^{1-s})/(1-s)\), with positive value at \(s=1\). Rouché's theorem, or its application after multiplying both transforms by \(s\) at a region containing the pole, gives the zero counts. Simplicity gives the positional error by the local linear lower bound for the modulus of the model.

For the primitive-root claim, \(\varphi(p-1)\ge(p-1)/(1+\log_2(p-1))\). Indeed order the distinct prime factors increasingly, bound the \(i\)-th factor in \((p-1)/\varphi(p-1)\) by \((i+1)/i\), and telescope. Taking \(A>2\) already gives a vanishing exceptional proportion in this subfamily.

The finite-group problem requires control of *every* eligible multiplier on the required primes. For example at every odd reduction of Lehmer's unit and \(n\ge1024\), the [finite Salem separation](reading-the-dissociated-rank-from-a-regularized-sum-of-doubling-deficits.md#a-finite-separation-between-all-nonunits-and-lehmers-number) gives \(\mathcal B_n>0.3169\). Such marks occur at order \(>\sqrt p\) on a positive lower proportion of primes by the [fixed-source reduction and order estimate](what-one-split-prime-certifies-about-dissociation-at-every-other-prime.md#one-finite-small-rank-forces-packets-at-every-later-prime-scale). Thus the bulk constant cannot be an upper bound across all those marks. The explicit sparse exceptional set above contains both bounded outliers and any multipliers where the deficit could become unbounded.

## A growing annulus count and its Abel limit

Outside \(O(p n^2e^{-\sqrt n}+n e^{0.465n})\) marks, there are absolute \(c,C>0\) so that for \(1\le |j|\le c\sqrt n\) the zero corresponding to \(s_j\) has displacement at most \(C|j|/\sqrt n\). All zeros in the strip \(|\operatorname{Re}s-1|\le1/4\) up to height \(c'\sqrt n\) belong to these disks, for a smaller absolute \(c'>0\). Consequently for any \(R\to\infty\), \(R\le c''\sqrt n\),
\[
 \frac1R\#\{s:\mathcal M_{n,x}(s)=0,\ 
       |\operatorname{Re}s-1|\le1/4,\quad R<|s-1|\le2R\}
          =\frac{\ln(v/u)}{\pi}+O(1/R).                                \tag{5}
\]
In particular the limit is \(0.14660\ldots\). Counts include multiplicities. Only \(O(1)\) zeros can cross the annulus boundaries due to their bounded displacements.

Here is a bound uniform in the imaginary frequency. Take \(T=e^{\sqrt n}\) in (3) and let \(F_q(\theta)=n^{-1}\mathbb E_\theta\ln Y_q\), \(c_p=(\ln p)/n\). The deficit \(e_q(\theta)=\min(\theta\ln q,c_p)-F_q(\theta)\) is nonnegative. It increases up to the corner and decreases after it: differentiation of the Bernoulli expectation gives \(0\le F_q'\le\ln q\), by the bounds on each one-site increment. Conditioning on the binomial size, the fixed-size bound in the first section and \(\mathbb E|m-n\theta|\le\sqrt n/2\) give \(\sup e_q\ll n^{-1/2}\). Hence its total variation is \(O(n^{-1/2})\). Replacing \(c_p\) by \(u\) costs \(O(1/n)\) in supremum and total variation, since the difference of two truncated lines is nonnegative and monotone. It follows that \(E(\theta)=D_{n,x}(\theta)-(\min(\theta v,u)-\theta u)\) has both bounds \(O(n^{-1/2})\).

Near zero these errors are much smaller. Up to a fixed \(\theta_0=1/(50\mathrm e)\), the relevant unsaturated alphabet deficit is monotone, starts at zero, and is bounded by
\[
 C\theta\,\Pr(\operatorname{Bin}(n-1,\theta)\ge\lfloor n/10\rfloor)
   \le C\theta(11\mathrm e\theta)^{\lfloor n/10\rfloor}
\]
for all large \(n\), by exact agreement on every small mask. Thus \(\int_0^{\theta_0}\theta^{-1/4}|E'(\theta)|\,d\theta\) is exponentially small, by integrating each nonnegative single-alphabet deficit derivative by parts with the real weight \(\theta^{-1/4}\). Integrating \(E\) with the complex weight \(\theta^{s-2}\) by parts now gives, on \(|\operatorname{Re}s-1|\le1/4,\ |\operatorname{Im}s|\ge1\),
\[
        |\mathcal M_{n,x}(s)-u^s\Phi(s)|
                  \le \frac{C}{\sqrt n\,|\operatorname{Im}s|},
       \qquad \Phi(s)=\frac{1}{s}\int_u^v t^{-s}\,dt .
\]
The bound also holds on a slightly enlarged strip by using the corresponding power at zero. For bounded frequencies the error is \(O(1/\sqrt n)\) by direct integration. On a circle of radius \(r\le r_0\) about \(s_j\), the explicit model has modulus at least \(c_1 r/(1+j^2)\) for a fixed small \(r_0\). Outside the radius-\(r_0\) disks in this strip it is bounded below by \(c_2/(1+|\operatorname{Im}s|^2)\), by periodicity of its numerator up to a nonvanishing factor, treating the removable point \(s=1\) separately. Rouché's theorem at \(r=C_1|j|/\sqrt n\) and the lower bound outside the disks prove the assertions after decreasing \(c,c'\). Equivalently one first uses \(r_0\) to exclude other zeros in the disk, then the smaller radius to locate its unique zero.

For instance take \(\rho=n^{-1/4}\). The Abel limit counting all the strip zeros is
\[
   \rho\!\!\sum_{\substack{\mathcal M_{n,x}(s)=0\\
                        |\operatorname{Re}s-1|\le1/4}}
       e^{-\rho|\operatorname{Im}s|}
                   \ \longrightarrow\ \frac{\ln(v/u)}{\pi}.             \tag{6}
\]
The finite transform has at most \(n-1\) zeros since it has at most \(n\) simple poles and vanishes at infinity. Thus the tail above \(c'\sqrt n\) costs at most \(n\rho e^{-c'\rho\sqrt n}=o(1)\). Below that height replace the boundedly displaced zeros by the arithmetic sequence \(s_j\) and sum the geometric series, with both signs. Each term including its prefactor tends uniformly to zero, and the number of contributing terms grows. The estimates hold on the same set of marks throughout.

## A finite operator for these zeros

There is a real matrix constructed from the finite endpoint counts whose nonreal eigenvalues realize these poles of the inverse transform. Expand \(D_{n,x}(\theta)/\theta=\sum_{k=0}^{n-1}d_k\theta^k\). Then \(\mathcal M_{n,x}(s)=\sum_k d_k/(s+k)\). Set \(w_k=d_k/((1+k)\mathcal M_{n,x}(1))\); the denominator is positive and \(\sum_k w_k=1\). Define
\[
 T=-\operatorname{diag}_{0\le k<n}\big((1+k)^{-1}\big),\qquad
 P=I-\mathbf1 w^\mathsf T,\qquad
 T_x=PT|_{\ker w^\mathsf T}.
\]
The weights are real and may have either sign. At \(z=(s-1)^{-1}\) a resolvent identity gives
\[
  \frac{\mathcal M_{n,x}(s)}{\mathcal M_{n,x}(1)}
   = z\,w^\mathsf T(zI-T)^{-1}\mathbf1
   = z\,\frac{\det(zI-T_x)}{\det(zI-T)}.
\]
For the second equality use the decomposition into the line through \(\mathbf1\) and \(\ker w^\mathsf T\), and take the first diagonal cofactor. Since \(T\) has real spectrum, every nonreal transform zero corresponds to an eigenvalue of \(T_x\) with the same multiplicity. In particular (5) counts these eigenvalues in \(1/(2R)\le|z|<1/R\), with \(|\operatorname{Re}(1/z)|\le1/4\). This locates a growing number near the two imaginary directions at zero. This matrix is an oblique compression of an explicit diagonal operator. The counting identity concerns this compression; an identity for the adjacency matrix of the punctured affine graph would be a further result.

The same compression gives an **exact relative resolvent trace for the Lehmer statistic**, at every odd prime, every width and every nonzero mark, including all the exceptional marks. Neither the determinant identity nor the following differentiation requires the width to be tied to the size of the prime. With eigenvalues counted algebraically and \(\mathcal H_{n-1}=\sum_{k=1}^{n-1}1/k\), it is
\[
 \boxed{\quad
 \frac{\mathcal B_n(x)}{a}
    =\sum_{k=1}^{n-1}\frac{k+1}{k}
          -\operatorname{tr}(I+T_x)^{-1}
    =\mathcal H_{n-1}
          +\sum_{\mu\in\operatorname{spec}T_x}\frac{\mu}{1+\mu}.
       \quad}                                                          \tag{7}
\]
Indeed \(s\mathcal M(s)/a=1-s\mathcal B_n/a+O(s^2)\) by the integral subtraction. Multiplying the determinant identity by \(s/a\) cancels the factor \(z+1\) in its denominator because \(sz=z+1\). The nonzero value at \(s=0\) proves \(I+T_x\) invertible. Take a logarithmic derivative at zero, using \(z'(0)=-1\), to obtain (7). Algebraic multiplicities account for all eigenvalues even if the compression fails to diagonalize. In particular boundedness of (7) at the designated split primes for all eligible marks is equivalent to Lehmer.

The weights in (5) and (7) differ in a measurable way. A conjugate pair in (5) contributes \(2\operatorname{Re}s/|s|^2\) to the last sum in (7), because \(\mu/(1+\mu)=1/s\). Its contribution is \(O(R^{-2})\). Thus the entire sector of that annulus contributes \(O(R^{-1})\) to (7), although its normalized eigenvalue count in (5) has a nonzero limit. In the bulk the trace (7) tends to the constant (2) divided by \(a\). Along a hypothetical small Salem sequence it grows as \(\ln(1/H)+O(1)\). The limiting Mellin transforms after scaling differ by an exponential factor in \(s\), which changes their logarithmic derivative at zero while preserving all their zeros. This identifies the extra control an annular counting proof of Lehmer would need.

There is a consequence for the signs of purely combinatorial coefficients. Read the nonzero \(d_k\) of \(D_{n,x}(\theta)/\theta\) in increasing order of \(k\). Their number of sign changes is at least the total number of nonreal zeros of \(\mathcal M_{n,x}\), counted with multiplicity. In fact if \(m\) residues are nonzero, each pair of consecutive nonzero residues of the same sign forces a real zero between their poles by the intermediate value theorem. The reduced numerator has degree at most \(m-1\). Hence on the set of marks in (5), including almost all primitive roots, the coefficient sequence has at least \(c\sqrt n\) sign changes. This is a statement about the binomial mask averages themselves and rules out extending the one-sign radical expansion to this bulk class.

Retaining the exact finite beta kernels at the two alphabet thresholds gives a finer location near index \(j\) of order \(\sqrt n\). The real parts bend away from one by an explicit multiple of \(j^2/\ln p\) while their imaginary parts stay close to the arithmetic sequence. [Finite beta kernels and parabolic displacement](the-displacement-of-the-mellin-zeros-at-most-prime-multipliers.md)
