# When every nonzero frequency has large energy at a slow binary multiplier

For \(x\in\mathbb F_p^\times\), \(h\in\mathbb F_p\) and \(m\ge1\) put
\[
 A_m(h,x)=\sum_{i=0}^{m-1}\|h x^i/p\|_{\mathbb R/\mathbb Z}^2,\qquad
 b_m(x)=\min_{h\ne0} A_m(h,x),\qquad n=\lceil\log_2 p\rceil .
\]
For fixed \(\sigma>2\), write \(Q=\ln X\) on the prime dyad \(X<p\le2X\) and \(M=\lceil\sigma Q/\ln\ln Q\rceil\). There is \(c_\sigma>0\) such that on a positive proportion of primes in every sufficiently large dyad there are two generators \(x,y\) of the same subgroup of order \(>\sqrt p\) with
\[
 b_M(x),\, b_M(y)\ge(\ln Q)^{c_\sigma},\qquad
 |S_n(x)|=p^{s_L+o(1)},\qquad |S_n(y)|\gg p/(\ln p)^2 .                 \tag{1}
\]
Here one may prescribe any nontorsion algebraic unit \(\alpha\) with \(0<H=\ln M(\alpha)<\ln2\) and any fixed \(L\) with \(s_L=\ln|S_L(\alpha)|/(L\ln2)<1\). The proportion and prime threshold may depend on these choices. The number \(M\) is eventually smaller than \(n\); all subsequent widths satisfy the same energy lower bound. For the golden ratio one can take \(L=3\) and \(s_L=(\log_2 7)/3\). If Lehmer fails, for every \(\delta>0\) one can obtain \(s_L<\delta\). Thus even this growing ball of frequencies can contain only the trivial character at an original prime supporting arbitrarily small binary growth exponents.

At each **fixed positive radius** \(R\) and each linear width \(m=\lceil c Q\rceil\), \(c>0\) fixed, the primes where a reduction from either chosen family has \(b_m\le R^2\) number \(O(X^{1-\epsilon})\), for some \(\epsilon>0\) depending on \(R,c,\alpha,L\). This bound concerns the energy test among the indicated reductions. The relative density exclusion used separately to produce the high multiplicative order and the two support sizes in (1) is unchanged.

There is an all-multiplier comparison as well. At every sufficiently large prime, taking \(Q=\ln p\), all but \(o(p)\) multipliers satisfy \(b_M(x)\ge(\ln Q)^{c_\sigma}\). At the same fixed \(R,c\), all but \(O_{c,R}(p^{1-\epsilon_{c,R}})\) satisfy \(b_{\lceil cQ\rceil}(x)>R^2\). The first assertion of (1) places the slow and the fast marks on the same side of this test.

## The prime family and a weighted count

Let \(K=\mathbb Q(\alpha)\) and \(d=[K:\mathbb Q]\). Fix an odd prime \(s\) and a positive dyadic proportion of primes admitting a base reduction \(z\) of \(\alpha\) of order above \(\sqrt p\), with \(s\nmid p-1\) and some conjugate of \(\alpha^s\) outside the disk of radius two. This is the fixed-power Chebotarev construction. Choose a prime \(k\sim(\log_2 X)/L\) on each dyad; Brun–Titchmarsh allows deletion of the \(o(X/\ln X)\) primes \(p\equiv1\bmod k\). Write \(x=z^{k^{-1}\bmod(p-1)}\), \(y=x^s\). For large \(X\), \(T^k-\alpha\) is irreducible over \(K\): a smaller relative degree is coprime to \(k\) and the relative norm would make \(\alpha\) a \(k\)-th power in \(K\); Northcott excludes that for large prime \(k\). Put \(\beta=\alpha^{1/k}\) and \(\gamma=\beta^s\), taking any complex root. Both \(1,\ldots,\beta^{k-1}\) and \(1,\ldots,\gamma^{k-1}\) are linearly independent over \(K\), since \((s,k)=1\), \(\beta^k=\alpha\), and \(K(\gamma)=K(\beta)\). Evaluation at the chosen residues is obtained by mapping \(\beta\) to \(x\) and \(\alpha\) to \(z\). [Fixed-power construction](../../solved-conjectures/research/lehmer-mahler-measure/isospectral-binary-affine-walks-with-different-logarithmic-growth.md#a-positive-proportion-at-orders-above-the-square-root)

The \(k\) free lanes for \(\beta\) give \(p^{s_L+o(1)}\) native endpoints, of which a proportion \(1-o(1)\) survive after removing \(o(X/Q)\) primes, by the distinct-representative norm count. For \(\gamma\), independence of the lanes and the expanding conjugate of \(\gamma^k=\alpha^s\) give \(2^n\) distinct native words. The difference of two distinct such words has nonzero norm in \(K(\beta)\), of logarithm at most \(kd\ln n+nsH\). Weighting the word pairs by \(4^{-n}\) bounds the sum over dyadic primes of the largest off-diagonal collision at an eligible \(y\) by \(O_{\alpha,L}(\ln Q)\). At most two widths occur. Deleting \(O_{\alpha,L}(X\ln Q/Q^2)\) primes leaves collision at most \(2^{-n}+Q^2/X\). Cauchy–Schwarz proves the fast support bound. If Lehmer fails, choose the fixed source with \(H<\delta\ln2\), then take \(L\) large, since its native support rate is at most \(H\). [Representative sieve and native lanes](how-close-the-first-return-laws-of-two-generators-with-different-binary-growth-can-be.md)

We need the following soft energy for either \((v,\xi)=(x,\beta)\) or \((y,\gamma)\):
\[
 Z_p(v;w,T)=\frac1p\sum_h \exp\!\left[-T\sum_{i<w}(1-\cos(2\pi h v^i/p))\right].
\]
For \(1\le w<k\), \(1\le T\le Q^{O(1)}\), the excess above \(a_T^w\), summed over the dyad and maximized over eligible reductions at each prime, is nonnegative and at most \(O_{\alpha,L}(\ln Q)\). Here \(a_T=\Pr(D_T=0)\le C/\sqrt T\), and \(D_T\) is the difference of two independent Poisson variables of mean \(T/2\). Its characteristic function is \(e^{-T(1-\cos(2\pi u))}\). Fourier inversion and \(1-\cos(2\pi u)\ge8\|u\|^2\) give the bound on \(a_T\).

Indeed \(Z_p\) is the probability that a polynomial with \(w\) independent \(D_T\) digits vanishes at \(v\). In the native field it vanishes exactly when all digits are zero. Each other word has nonzero norm of logarithm at most \(kd\ln(1+\sum_i |D_{T,i}|)+wsH\) for either choice of \(\xi\). Since \(\mathbb E|D_T|\le T\), Jensen bounds the expected number of dyadic prime divisors by \([kd\ln(1+wT)+wsH]/Q=O_{\alpha,L}(\ln Q)\). Charging each nonzero norm before choosing a reduction gives the asserted maximum. In particular, if \(a_T^w\le X^{-1-\epsilon_0}\), the sum of the full \(Z_p\), over all primes admitting these reductions, is \(O_{\alpha,L}(\ln Q)\).

## Amplifying one frequency by shifts within the tested window

Choose constants \(2<a<\sigma\) and \(0<\eta<1\) with \(a(1-\eta)>2\). Set
\[
     w=\lfloor aQ/\ln\ln Q\rfloor,\qquad T=(\ln Q)^{1-\eta},
     \qquad m_0=M-w .
\]
Both \(m_0,w\) are eventually below \(k\). The bound on \(a_T\) gives \(a_T^w\le X^{-1-\epsilon_0}\) for a fixed \(\epsilon_0>0\). The \(\binom{m_0}2\) sums \(v^j+v^\ell\), \(0\le j<\ell<m_0\), are nonzero and distinct at all eligible reductions after removing only \(Q^{O(1)}\) primes. In fact the corresponding native sums are nonzero and distinct by linear independence, and the norms of their differences cost \(O_{\alpha,L}(\ln Q)\) dyadic prime divisors per comparison.

Suppose \(A_M(h,v)\le B\) for a nonzero \(h\). Each frequency \(h(v^j+v^\ell)\) then has \(A_w\le4B\), by adding two real lifted windows and reducing each coordinate. As \(1-\cos(2\pi u)\le2\pi^2\|u\|^2\),
\[
            pZ_p(v;w,T)\ \ge\ \binom{m_0}2\, e^{-8\pi^2T B}.
\]
Choose \(B=(\ln Q)^{\eta/2}\). The right side is \(Q^{2-o(1)}\). The soft-energy bound therefore removes at most \(XQ^{-2+o(1)}=o(X/Q)\) primes, simultaneously for both reductions, proving (1) with \(c_\sigma=\eta/2\).

At \(m=\lceil cQ\rceil\), take \(w=m_0=\lfloor c'Q\rfloor\) with \(c'>0\) small enough that \(w<k\) and \(w+m_0\le m\). Fix \(T\) large enough that \(a_T^w\le X^{-2}\). For \(l=\lfloor\tau m_0\rfloor\) and fixed sufficiently small \(\tau>0\), use the signed sums of \(l\) distinct shifts below \(m_0\). All these sums are nonzero and distinct outside \(O(X^{1/2})\) primes. Every possible collision or zero gives one nonzero polynomial on at most \(2l\) sites with coefficients in \(\{0,\pm1,\pm2\}\), natively nonzero. The number of such polynomials is at most \(\sum_{j=1}^{2l}\binom{m_0}j4^j \le\exp(C\tau\ln(2/\tau)m_0)\), and the norm bound costs \(O_{\alpha,L}(\ln Q)\) per polynomial. Choose \(\tau\) small enough to absorb this cost.

For any selected \(l\)-subset, take independent uniform signs on its shifts. For each site of the short test, the second moment of the signed sum of the centered real phases equals the sum of their squares. After reducing modulo one and adding sites, the expected energy is at most \(l A_m(h,v)\). If \(A_m\le R^2\), at least half of the \(2^l\) signings have short-window energy at most \(2l R^2\). Consequently
\[
          pZ_p(v;w,T)\ \ge\ \binom{m_0}l\,2^{l-1} e^{-4\pi^2 T l R^2}.
\]
Decreasing the fixed \(\tau\) makes the right side \(\ge e^{c_1Q}\) for some \(c_1>0\), since \(\binom{m_0}{l}\ge(m_0/l)^l\). The sum bound on \(Z_p\) now gives \(O(X^{1-\epsilon})\) exceptional primes.

## Counting multipliers without a native source

At a single prime, the same amplification bounds the exceptional multipliers. The comparison for the soft energy is now
\[
   \sum_{v\ne0} Z_p(v;w,T)\ \le\ (p-1)\Pr(D_T\equiv0\bmod p)^w + w.
\]
This follows by counting roots of each nonzero digit polynomial modulo \(p\). A digit vanishes modulo \(p\) with probability at most \(a_T+T/p^2\) by its variance. Thus in each of the two parameter choices the sum is \(O(w)\). Each nonzero polynomial that could identify two of the signed shift patterns has at most \(m_0\) roots. In the first regime this discards only a polynomial in \(\ln p\) multipliers and the remaining exceptions number at most \(p\,O(w)/Q^{2-o(1)}=o(p)\). In the second regime it discards at most \(p^{1/2}\) after the same choice of \(\tau\); the \(e^{c_1Q}\) lower bound at each remaining exception proves the claimed power saving.

The archived fixed-transmission estimate gives an inverse theorem if a nontrivial frequency passes the fixed test. Fixed small-measure sources also give lower counts at sufficiently long primes relative to their dimension. Here the degree grows with the prime. Under failure of Lehmer, choosing successively smaller fixed \(s_L\) and a sufficiently large prime for each gives a sequence with \(\ln|S_n(x)|=o(n)\) and \(b_M(x)\to\infty\). The positive-proportion assertion is for each prescribed exponent tolerance separately. [Fixed-transmission inverse and fixed-source lower count](../../solved-conjectures/research/lehmer-mahler-measure/counting-nearly-lossless-affine-channels-at-a-fixed-transmission-level.md)
