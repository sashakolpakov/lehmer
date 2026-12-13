# The escape rate of a sliding binary window

Let \(S_n\) be the support of \(\sum_{i<n}B_i x^i\) for ordinary independent fair bits. Denote its probability law by \(\mu_n\), its Shannon entropy by \(h_n\), and its collision probability by \(c_n=\|\mu_n\|_2^2\). On the actual set \(S_n\), keep the four equiprobable labelled arrows
\[
                   y\longmapsto xy+u-x^n v,\qquad u,v\in\{0,1\},
\]
killing an arrow if its endpoint leaves \(S_n\). Write \(K_n\) for this matrix and \(\rho_n\) for its spectral radius. Multiplicities count. All finite-window statements apply in \(\mathbb F_p\) for \(x\ne0\), and also at a nonzero algebraic number in characteristic zero.

## Independent blocks at every horizon

For every \(1\le b\le n\) and every \(L\ge1\),
\[
                 c_b^{1/b}\le \rho_n,\qquad
                 \rho_n^L\le |S_n|c_L.                                  \tag{1}
\]
In the second inequality an arbitrary trap \(A\) works in place of \(S_n\), with its own killed radius and \(|A|\). Indeed, from any fixed start the free endpoint after \(L\) steps has a translate of the law of \(X-x^n X'\) for independent \(X,X'\sim\mu_L\). Its maximum atom is at most \(c_L\) by Cauchy–Schwarz and injectivity of multiplication by \(x^n\). Survival requires the last point to belong to the trap.

For the other inequality start with a raw tape of \(n\) fair bits. At each arrow a new independent fair bit is inserted at the low end and the raw highest bit ages out. Generate the proposed outgoing bits independently of this entire raw stream. Partition the outgoing times into consecutive \(b\)-blocks. In each group require that the proposed block, read from high to low, have the same \(b\)-site endpoint value as the raw block that will age out over these times. The tests are independent, with exact probability \(c_b\) each. The raw bits in distinct outgoing blocks are disjoint even when \(b\nmid n\). At the start of every block recode only its highest \(b\) raw sites to the prescribed outgoing block. The value is preserved. Every intermediate arrow is now a true shift of a represented tape, and after the block ends all remaining sites are raw again. Survival for \(jb\) steps therefore has probability at least \(c_b^j\). Taking roots and the finite-matrix norm limit proves (1).

For any fixed source let \(e_2=\inf_{b\ge1}(-\ln c_b)/b\), which is the collision rate since \(c_{a+b}\ge c_a c_b\). At fixed \(n\), first let \(L\to\infty\) on the upper side of (1). Then take \(b=n\) on the lower side. This gives
\[
                  c_n^{1/n}\le\rho_n\le e^{-e_2},
             \qquad \lim_{n\to\infty} -\ln\rho_n=e_2.                    \tag{2}
\]
Thus the infinite-time escape rate of this prescribed finite graph recovers the collision entropy rate in characteristic zero. In a fixed finite field the limiting rate is zero. A binary equality partition at width \(n+1\) determines the whole labelled matrix: an internal edge between binary \(n\)-words is exactly the equality between the \((n+1)\)-words \(T Y+u\) and \(Y'+T^n v\). Hence (2) holds along *every* sufficiently large prime reduction of a fixed algebraic unit with \(H=\ln M(x)<\ln2\), at \(n=\lceil\log_2p\rceil\), using its native \(e_2\). Indeed each nonzero signed \((n+1)\)-word value has integral norm at most \((n+1)^d e^{nH}<p\) eventually, where \(d\) is fixed. The one extra binary site controls arbitrarily long paths of the killed chain.

Several choices of stride admit a single test vector. Put \(f=\sqrt{\mu_n}\) in counting measure, \(\Delta_j=h_n-h_{n-j}\). For any prescribed sequence of lengths \(1\le j_i\le n\), multiply operators \(K_n^{j_i}\) or \((K_n^*)^{j_i}\) in any prescribed order, to obtain \(T_*\). Then
\[
                    \langle f,T_* f\rangle\ge
                             \exp(-\textstyle\sum_i\Delta_{j_i}).          \tag{3}
\]
For a forward block start at \(\mu_n\), draw a raw word conditional on its endpoint, discard its actual highest \(j\) bits, and insert \(j\) fresh bits. The end again has law \(\mu_n\). Relative to \(2j\) independent fair labels from the same start, the expected log likelihood ratio is exactly the mutual information between the outgoing block and the start, namely \(\Delta_j\). All intermediate vertices belong to \(S_n\). Reverse a block path and its labels for a backward step. The change in log likelihood for the reversed conditional path adds the log start mass minus the log end mass, of mean zero. Independently resample the conditional block paths at successive boundaries. Relative to the unnormalized labelled path weights \(4^{-\sum j_i} f(\mathrm{start})f(\mathrm{end})\), the expected log likelihood ratio is \(\sum_i\Delta_{j_i}\), again by equal endpoint marginals. Jensen gives (3), because the sum of the reference weights is the matrix coefficient there. Earlier small-trap bounds use the two ordinary arrows on a scaled support and a stationary choice of the next bit. [Two-arrow stationary construction](../../solved-conjectures/research/lehmer-mahler-measure/closed-binary-walks-and-the-spectral-radius-on-small-sets.md)

## If a set of size \(p^{1-\epsilon}\) loses very little mass

Fix \(0<\epsilon<1\). Take any nonempty \(A\subset\mathbb F_p\) with \(|A|\le p^{1-\epsilon}\). More generally consider arrows \(y\mapsto xy+B+Z\), with \(B\) fair and with iid additive noise \(Z\) of any law independent of the bit stream. This includes both the ordinary affine walk and the sliding walk. Let \(s=-\ln\rho\) for its killed matrix on \(A\), and \(q=\ln p\). There are positive constants \(a_\epsilon,C_\epsilon,s_\epsilon\) such that at every sufficiently large prime, for \(0<s<s_\epsilon\), a monic irreducible unit polynomial \(P\) satisfies
\[
 P(x)=0\bmod p,\qquad
       \ln M(P)\le C_\epsilon s^{a_\epsilon},\qquad
       \deg P\le {C_\epsilon q\over\ln(1/s)}.                            \tag{4}
\]
If \(P\) is cyclotomic then \(\operatorname{ord}_p x=O(q)\) with an absolute implied constant. In particular (4) forces a nontorsion unit when the order exceeds a sufficiently large absolute multiple of \(q\), or when \(\varphi(\operatorname{ord}_p x)\ge\kappa q\) and \(s\) is sufficiently small in terms of \(\epsilon,\kappa\). The constants are independent of \(A\) and the noise. A proper trap cannot have radius one: a closed recurrent class would be invariant under both permutations for any one supported value of the noise, hence under translation by one. Radius zero requires no estimate.

**Long widths with an entropy deficit.** At every length \(l\), some row survives with probability at least \(e^{-sl}\). Conditioning on the independent noise in the unrestricted endpoint shows that some translate of \(A\) has \(\mu_l\)-mass at least \(e^{-sl}\). If \(h_l>(1-\epsilon/2)q\), the lower tail of the binary self-information shows that any such translate has mass at most
\[
  \Pr\{-\ln\mu_l(Y_l)\le h_l-\epsilon q/4\}
                 + |A|e^{-h_l+\epsilon q/4}
       \le 2e^{-c\epsilon^2 q}+e^{-\epsilon q/4}.
\]
Here the fair binary concentration inequality applies at every width and \(h_l\le q\). Fix a sufficiently small absolute \(c_0>0\). At large primes this contradicts the lower bound throughout \(l\le c_0\epsilon^2 q/s\). Thus \(h_l\le(1-\epsilon/2)q\) on that interval. [Information-content inequality (1)](concentration-and-decoding-for-two-geometrically-shifted-binary-words.md)

**Choosing a width for larger digits.** Set \(N_j=2^j\lceil q\rceil\), let \(J\) be the largest \(j\) with \(N_j\le c_0\epsilon^2 q/s\), and put \(g_N=h_N-h_{N-1}\). These increments decrease. Thus \(\sum_{j=1}^J N_jg_{N_j}\le2\sum_{j=1}^J(h_{N_j}-h_{N_{j-1}})\le2q\). Given any \(\gamma_\epsilon>0\), choose a fixed \(a_\epsilon>0\) small enough that \(\sum_{\lceil a_\epsilon J\rceil\le j\le J}(1+j)^{-1}>2/\gamma_\epsilon\) for all sufficiently large \(J\). There is a width \(N=N_j\) in that range with
\[
          (1+j)N g_N\le\gamma_\epsilon q,\qquad
                         N/q\gg_\epsilon s^{-a_\epsilon}.                 \tag{5}
\]
This harmonic choice permits \(N/q\) to grow even when \(\ln |A|\) itself is a fixed positive fraction of \(q\).

**The marked polynomial at that width.** Use the evaluation lattice filtration at any sufficiently large fixed absolute slope \(w\). Its codimensions are at most \(q/w\). At each width \(N\le l\le N+\lfloor q/w\rfloor+1\) take the least power of two \(M\ge C e^w (N/(\epsilon q))^2\), with a sufficiently large absolute \(C\). If the minimizing lattice had full rank, the cube covering bound would give uniform-\(M\)-digit entropy at least \(q-2l\sqrt{2C_1e^w/M}\ge(1-\epsilon/4)q\). On the other hand the radix estimate at that width bounds the same entropy above by \(h_N+C_2 N g_N(1+\ln M)\). Indeed \(l\le2N\), and the entropy increase from independent binary digit planes is at most \(6l g_N\) per additional plane. Since \(\ln M\ll_\epsilon 1+j\), (5) makes this upper bound less than \((1-\epsilon/4)q\) on choosing \(\gamma_\epsilon\) small enough. These comparisons are dimension-uniform, even for arbitrarily large \(N/q\). [Radix bound and digit-cube covering](../../solved-conjectures/research/lehmer-mahler-measure/how-much-information-the-next-binary-power-adds.md#a-test-using-larger-digits)

The positive codimensions are nonincreasing, so two consecutive ones agree. The plateau gives a primitive marked polynomial \(Q\) of degree equal to this codimension \(k\le q/w\), with nonzero constant term. The padded \(N\)-site binary endpoint modulo \(Q\) has conditional entropy over its field endpoint at most \(-k\ln(1-\exp[-e^{2w}/(4\pi\mathrm e)])\). Its native entropy is therefore at most \(2q\), for the fixed \(w\) above. Taking \(s_\epsilon\) smaller ensures \(N\ln2>2q\), so \(Q\) divides a nonzero signed difference. Trimming that word at both ends proves that \(Q\) is a monic unit polynomial up to sign. Choose any factor \(P\) marked at \(x\). The native \(N\)-word modulo \(P\) still has entropy at most \(2q\). [Full plateau degree and decoding](how-long-a-prefix-the-affine-endpoint-can-distinguish.md#retaining-the-whole-quotient-from-the-lattice-filtration)

The native maximum-atom bound gives entropy at least \(N I(\ln M(P))\), where \(I\) increases and \(I(z)\sim z\) at zero. This proves the measure bound in (4). At degree \(d\), consecutive power bases and Hölder bound the largest native atom by \((C_3/\sqrt{\lfloor N/d\rfloor})^d\). Here \(d\le q/w\), and \(N/q\gg_\epsilon s^{-a_\epsilon}\), so the same entropy upper gives the degree bound. For a marked root of unity of order \(r\), the modular order \(t\) divides \(r\). An initial \(\lfloor\min(t,N)/C_4\rfloor\)-site native prefix at that root has maximum atom at most \(\exp[-c\min(t,N)]\), uniformly in large \(t,N\). Conditioning on the remaining digits retains this lower entropy. Since \(N/q\) can be set larger than any required absolute constant, this yields \(t=O(q)\), covering bounded orders too. Alternatively \(\varphi(t)\le\deg P\) combines directly with (4). [Native atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Power bases and the cyclotomic prefix estimate](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

If Lehmer's gap is positive, (4) gives a uniform positive escape exponent on every one of these sets at the indicated high orders. Conversely, under gap failure choose fixed nontorsion units with \(H\downarrow0\). Each has native \(e_2\le H\) by lattice counting in its fixed embedding box, and native binary support at the natural width at most \(p^{H/\ln2+o(1)}\). For each such unit and every fixed \(\gamma<1/2\) there is a positive dyadic proportion of completely split primes with all reductions of order \(>p^\gamma\): remove prime divisors of \(\prod_{j\le (2X)^\gamma}|N(x^j-1)|\), of total log size \(O_x(X^{2\gamma})\). At every retained reduction (2) applies. Thus for each fixed \(\epsilon\) the specific sliding binary windows of size at most \(p^{1-\epsilon}\) already preclude a uniform escape exponent under gap failure. The prime limit is taken with the source fixed before its measure is decreased. [Fixed-source prime and order transfer](how-long-a-prefix-the-affine-endpoint-can-distinguish.md#a-positive-operator-on-the-original-cycle)

## Conductance of the actual binary support

Write \(Y_n=|S_n|\), and start the four-arrow walk uniformly on the distinct points of \(S_n\). Its one-step exit probability \(\Phi_n\) satisfies at every prime and every native source
\[
              \frac{Y_{n+1}-Y_n}{2Y_n}\le\Phi_n
                           \le\frac{Y_{n+1}-Y_n}{Y_n}.                  \tag{6}
\]
For each fixed outgoing bit \(v\), the two incoming images \(xS_n+u\) cover \(S_{n+1}\). Their target \(S_n+x^n v\) is contained in this union and misses exactly \(Y_{n+1}-Y_n\) points. Each missing point counts either once or twice among the two incoming arrows. Sum over both \(v\) and divide by \(4Y_n\).

For a fixed source with support exponent \(h=\lim_n n^{-1}\ln Y_n\), the proportion of widths \(N\le n<2N\) with \(\Phi_n>\delta\) has limsup at most \(h/\ln(1+\delta)\), by summing \(\ln(Y_{n+1}/Y_n)\). In particular, at a fixed unit of small positive log measure \(H\), a proportion \(1-O(\sqrt H)-o_x(1)\) of these widths have \(\Phi_n\le\sqrt H\). Each such large width transfers to all reducing primes of that bit length by the single-extra-site test above, including the indicated positive proportion with large order. This obstruction uses the uniform conductance of the original set.
