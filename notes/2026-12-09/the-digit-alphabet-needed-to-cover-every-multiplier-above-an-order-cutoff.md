# The digit alphabet needed to cover every multiplier above an order cutoff

Put \(Q=\ln p\) and \(n=\lceil\log_2p\rceil\). Let \(\mathcal Y_p\) be any nonempty set of nonzero multipliers and define
\[
       v_p=\min_{y\in\mathcal Y_p}\varphi(\operatorname{ord}_p y),
       \qquad h=\inf_\alpha\ln M(\alpha),
\]
where the infimum ranges over nontorsion algebraic units. A word with digits \(0,\ldots,K\) has support \(K S_j(y)\), the sum of \(K\) copies of the original binary support on its first \(j\) sites. Write \(T_p(K)\) for the largest first covering width among \(\mathcal Y_p\). One alphabet works at all these multipliers, without first finding a short signed relation.

There is an absolute \(A\) such that if \(h>0\), then for every sufficiently large prime
\[
 K_p=\left\lceil A p^{1/v_p}\sqrt{\ln(2n)}\right\rceil
      \quad\Longrightarrow\quad T_p(K_p)\le\lceil Q/h\rceil.            \tag{1}
\]
At **every** prime there is also an unconditional necessary bound. For any \(J\ge1\),
\[
           T_p(K)\le J\quad\Longrightarrow\quad
                        1+2KJ\ge p^{1/v_p}.                            \tag{2}
\]
Thus the leading logarithm \(Q/v_p\) is necessary and sufficient for a covering time of order \(n\) under the gap whenever \(Q/(v_p\ln n)\to\infty\). The polynomial discrepancy between the digit bounds in (1) and (2) applies even when a different alphabet is chosen for each prime.

In particular take \(m=\lfloor\ln(2n)\rfloor\) and \(\mathcal Y_p=\{y:\operatorname{ord}_p y>2m^2\}\). Among alphabets prescribed using **only the bit length**, the optimal leading logarithm, under the gap and for covering all primes in every sufficiently large dyad in \(O(n)\) positions, is
\[
               \left(\frac{e^\gamma}{2}+o(1)\right)
                    \frac{(n\ln2)\ln\ln m}{m^2}.                     \tag{3}
\]
Here \(\gamma\) is Euler’s constant. The lower bound in (3) is unconditional. In contrast, at \(\varphi(\operatorname{ord}_p y)>n\), or at \(\operatorname{ord}_p y>\sqrt p\), the alphabet \(K=\lceil A'\sqrt{\ln(2n)}\rceil\) suffices under the gap. The power \(1/2\) in this last sufficient bound is not claimed to be optimal. The square-root logarithm for high orders already follows from the cube-covering argument in the mixed-collision theorem. An earlier all-multiplier theorem used \((\ln(2n))^{3/2}\) at order above \((\ln p)^2\). The low order cutoff in (3) exposes an additional cost necessary for actual cyclotomic multipliers. [Previous square-root alphabet at high order](../../solved-conjectures/research/lehmer-mahler-measure/the-critical-width-for-a-fixed-fraction-of-mixed-binary-collisions.md) · [Earlier bounded-digit covering time](../../solved-conjectures/research/lehmer-mahler-measure/when-a-bounded-digit-walk-first-covers-the-prime-field.md) · [Covering from a measured short relation](the-time-for-repeated-binary-subset-sums-to-cover-the-prime-cycle.md)

## A cube covering bound in the finite inverse

For \(w\ge4\) set \(b=\lfloor Q/w\rfloor\). At any width \(J\ge4b+6\), if \(K\ge C e^w\sqrt{\ln(2J)}\) and \(K S_J(y)\ne\mathbb F_p\), the finite inverse supplies a primitive integral polynomial \(D\) with nonzero endpoints, vanishing at \(y\), and an integer \(c\) such that
\[
        1\le\deg D\le c\le b,\qquad
                 (J-2c-1)\ln M(D)+wc\le Q.                            \tag{4}
\]
Here the only change to the existing coefficient-lattice proof is the bound on the cube covering radius. At prefix width \(i\le J\), the integral lattice of relations has determinant \(p\). Choose its primitive sublattice minimizing \(\ln\det-w\operatorname{rank}\), taking largest rank in a tie. If this minimizer has full rank, the dual of the relation lattice scaled by \(e^{-w}\) is weakly stable: all sublattices of that dual have determinant at least one, by the quotient inequalities for the minimizer. The cube covering radius of the scaled lattice is at most \(\sqrt{2e/\pi}\,\mathbb E\max_{a\le i}|G_a|\) for standard Gaussian coordinates. The expectation is at most \(\sqrt{2\ln(2i)}\) by the exponential moment bound. Thus every integral coefficient vector reduces into the signed cube of radius \(2\sqrt{e/\pi}\,e^w\sqrt{\ln(2i)}\). Those representatives are integral. Translating the cube and padding the prefix proves full coverage by \(K\) copies, for instance with \(C=6\). If coverage fails, all prefix minimizers consequently have positive codimension. The two padding maps and last equal codimension then give (4) exactly as in the finite inverse. That step depends only on the minimizers, their ranks and determinants. [Finite inverse, (1)–(2) and the stationary-codimension proof](../../solved-conjectures/research/lehmer-mahler-measure/how-many-multipliers-share-a-larger-digit-partition-at-one-prime.md) · [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/html/2610.29238v1#S1.Thm2)

Take \(w=\max(4,Q/v_p+1/n)\), so \(b<v_p\). Since \(h\le\ln((1+\sqrt5)/2)<\ln2\), the choice \(J=\lceil Q/h\rceil\) satisfies \(J\ge4b+6\) eventually. For every \(c\ge1\), \(wc>(2c+1)\ln 2\), so (4) implies \(\ln M(D)<\ln2\). Its endpoint coefficients must therefore be units. There exists an irreducible monic factor \(P\) of \(D\) with \(P(y)=0\bmod p\). If \(P=\Phi_k\), then the order of \(y\) divides \(k\), so its totient is at most \(\varphi(k)=\deg P\le b<v_p\), even in ramified characteristic. Hence \(\ln M(D)\ge\ln M(P)\ge h\). But \((J-2c-1)h+wc>Q\), a contradiction. Since \(\ln(2J)/\ln(2n)\to1\) for fixed positive \(h\), an absolute \(A\) in (1) works eventually.

For (2) choose a multiplier with order \(q\) realizing \(v_p\). Its binary word is a reduction of the word at \(\zeta_q\). Every native endpoint at width \(J\) has absolute value at most \(KJ\) in every complex embedding. Distinct endpoints differ by an algebraic integer of nonzero norm, so their conjugate vectors are separated by at least one in the maximum of the real absolute values and complex moduli. Packing disjoint balls of radius \(1/2\) in this norm counts at most \((1+2KJ)^{\varphi(q)}\) native values. Covering the prime cycle requires at least \(p\).

## Worst bit lengths and the criterion for a gap

For real \(L\to\infty\) let \(V(L)=\min_{q>L}\varphi(q)\). Then
\[
                  V(L)\sim e^{-\gamma}\frac{L}{\ln\ln L}.              \tag{5}
\]
For the lower bound, in the Euler product for \(\varphi(q)/q\) retain all primes through \(\ln q\). The remaining prime divisors have total reciprocal \(O(1/\ln\ln q)\), since each costs at least \(\ln\ln q\) from \(\ln q\). Mertens’ product thus bounds \(\varphi(q)\) below by \((e^{-\gamma}-o(1))q/\ln\ln q\), increasing in its main factor eventually. For the upper bound let \(w=\tfrac12\ln L\). By the prime number theorem the product \(d\) of primes through \(w\) is \(L^{1/2+o(1)}\). The first multiple of \(d\) above \(L\) is \((1+o(1))L\); its totient-to-order ratio is at most the full Mertens product through \(w\). This proves (5).

In fact let \(L=L_n\to\infty\) with \(L_n\le n^{C_0}\) for fixed \(C_0\) and retain all orders strictly above \(L_n\). Set \(V_n=V(L_n)\). Equation (1) gives a common alphabet
\[
              K_n=\left\lceil A\,2^{n/V_n}\sqrt{\ln(2n)}\right\rceil .  \tag{6}
\]
Every dyad contains primes \(p\equiv1\bmod q_n\), where \(q_n>L_n\) realizes \(V_n\). Indeed \(q_n\le 2\varphi(q_n)^2\ll n^{2C_0}\), and Siegel–Walfisz applies uniformly on these dyads. The minimizing order exists in each such prime field. Thus any common digit cap giving \(T_p(K)\le C_1 n\) throughout the dyad must have \(\ln K\ge(n-1)\ln2/V_n-O_{C_1}(\ln(2n))\). Together with (5)–(6) this proves (3). This argument concerns the worst prime in the dyad. It does not assert a fixed positive proportion of primes at the moving minimizing order. [Uniform dyadic Siegel–Walfisz range](the-cyclotomic-contribution-to-the-mean-terminal-collision-count.md#averaging-over-orders)

For each cutoff in the statement, (6), or the indicated smaller high-order alphabet, gives an exact critical time:
\[
            \limsup_{p\to\infty}\frac{T_p(K)}{\ln p}=\frac1h,           \tag{7}
\]
with \(1/0=\infty\). This remains true along any set of primes of relative density one. It also applies to the individual cap (1) when all orders above \(L_n\) are retained. For the high-order cases \(v_p>n\) directly, or by \(q\le2\varphi(q)^2\) at \(q>\sqrt p\), so (1) has bounded \(p^{1/v_p}\). For the lower bound in all cases, \(\ln K=o(n)\). This is immediate also for (6), since \(V_n\to\infty\). Fix any nontorsion unit \(\beta\) with log measure \(H>0\) and degree \(d\). On a positive proportion of the primes in every sufficiently large dyad it has a reduction of order \(>\sqrt p\). Such a root meets all the indicated order screens. At width \(J=\lfloor a\ln p\rfloor\) and any fixed \(a<1/H\), the same conjugate norm packing, now with radii \(KJ\max(1,|\sigma\beta|^{J-1})\), bounds the support by \((1+2KJ)^d e^{JH}<p\). Consequently the limsup is at least \(1/H\), including on every density-one set. Take the supremum over all fixed units and apply (1) if \(h>0\). The necessity in (2) is specific to the low-order contribution, whereas the leading time in (7) detects the nontorsion gap. [High-order reductions of a fixed nontorsion unit](which-primes-can-detect-powers-and-radicals-of-one-small-unit.md#orders-at-all-residue-degrees)
