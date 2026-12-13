# How many prescribed values can a conditioned binary word retain?

Let \(F(T)=\sum_{j<n}b_jT^j\) over \(\mathbb F_p\), where the \(b_j\) are independent fair bits. All conclusions also hold when \(F\) is the difference of two independent such polynomials. Assume \(n<p\). Condition on an arbitrary event \(A\) of probability \(\exp(-E)\). For each distinct nonzero base \(y\) in any test set, prescribe one target \(v_y\) and let \(\rho_y=\Pr(F(y)=v_y\mid A)\). Both the set and the targets are fixed before sampling.

Write \(L=\ln(n/E)\), and suppose \(E=o(n)\) and \(E/L\to\infty\). For any fixed \(0<\rho\le1\), at every prime along this regime,
\[
          \sum_{y:\,\rho_y\ge\rho}\rho_y
                    \le (2+o(1))\,\frac E{\ln(n/E)}.                    \tag{1}
\]
The same holds for thresholds \(\rho\) such that \(\ln(1/\rho)=o(L)\). If \(\limsup\ln(1/\rho)/L\le a<1/2\), the coefficient becomes \(2/(1-2a)+o(1)\). Thus the number of tests retained with probability at least \(\rho\) is at most the right-hand side divided by \(\rho\). The event \(A\) can in particular be the collision of two binary words at a prescribed high-order base. This statement uses only finite-field linear algebra and a count of prescribed evaluations. [Earlier estimate on common returns](when-a-coset-almost-preserves-the-original-binary-collisions.md#how-many-tests-a-typical-slow-collision-preserves)

## Simultaneous evaluations

For \(k\) distinct bases and any prescribed values, their unconditional joint success probability is at most
\[
       c_{\lfloor n/(2k)\rfloor}^{\,k},
       \qquad c_l=4^{-l}\binom{2l}{l}.                                  \tag{2}
\]
To see this split the first \(2lk\) sites into \(2l\) successive blocks of \(k\), where \(l=\lfloor n/(2k)\rfloor\). The evaluation columns on each block form a basis by Vandermonde. In Fourier inversion on \(\mathbb F_p^k\) take absolute values. Each bit at column \(a\) contributes \(|\cos(\pi\langle a,\xi\rangle/p)|\), or its square for difference bits. Bound the latter by the former and discard the remaining sites. Apply Hölder to the \(2l\) blocks with exponent \(2l\) for each, averaging over uniform frequencies \(\xi\). Inside each block the \(k\) arguments now vary independently and uniformly. The scalar average of the \(2l\)-th power is \(c_l\), since only its central Fourier term survives when \(l<p\). The product of all Hölder factors is therefore \(c_l^k\). The case \(l=0\) uses the trivial bound one.

For any \(M\) trial bases let \(X\) be the number of targets passed. For all integers \(k\le m\le M\), counting \(k\)-subsets gives the nonasymptotic tail
\[
       \Pr(X\ge m\mid A)
             \le e^E\frac{\binom Mk}{\binom mk}c_{\lfloor n/(2k)\rfloor}^{\,k}.       \tag{3}
\]
It also gives \(\binom{\lfloor\mathbb E[X\mid A]\rfloor}{k}\le e^E\binom Mk c_{\lfloor n/(2k)\rfloor}^{\,k}\) by the convex piecewise-linear interpolation of \(j\mapsto\binom jk\) on the nonnegative integers.

Apply this expectation inequality to the tests with \(\rho_y\ge\rho\) and put \(R=\mathbb E[X\mid A]\), so \(R\ge \rho M\). Suppose \(R\ge(2/(1-2a)+\varepsilon)E/L\) along a subsequence. Take \(k=\lceil(2/(1-2a)+\varepsilon/2)E/L\rceil\); thus \(k\le(1-c_{\varepsilon,a})R\) for all sufficiently large indices. The ratio \(\binom Mk/\binom{\lfloor R\rfloor}{k}\) is at most \((C_{\varepsilon,a}/\rho)^k\). The central-binomial estimate in (2) then gives
\[
 E\ \ge\ k\left[\tfrac12\ln(n/k)-\ln(1/\rho)-O_{\varepsilon,a}(1)\right].
\]
Here \(\ln(n/k)=L+\ln L+O_{\varepsilon,a}(1)\). The right-hand side exceeds \(E\) for large indices, proving (1) and its extension.

There is a tail version on any chosen set of \(M\) tests with \(M\le (E/L)\exp((a+o(1))L)\), \(0\le a<1/2\). Except with conditional probability \(\exp(-c_{\varepsilon,a}E)\), at most \((2/(1-2a)+\varepsilon)E/L\) are retained. Indeed apply (3) with \(m\) the ceiling of that last bound and \(k\) as in the proof. The combinatorial ratio is at most \((C_{\varepsilon,a} M/m)^k\) when \(m\le M\), which pays \((a+o(1))kL\); for \(m>M\) the event is empty. For zero targets and \(A\) a collision at another base, (1) counts the tests that substantially preserve that same collision. It does not bound the number of bases whose frequent collisions occur on different events.
