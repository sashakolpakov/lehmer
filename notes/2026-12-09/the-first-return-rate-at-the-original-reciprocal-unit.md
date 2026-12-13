# The first-return rate at the original reciprocal unit

At a nontorsion algebraic unit \(\alpha\), let \(c_n\) be the probability that two independent fair binary affine walks coincide after \(n\) steps and \(f_n\) the probability that their first positive-time reunion occurs at step \(n\). Suppose some nonzero signed difference vanishes at \(\alpha\). Let \(g\) be its least possible width, \(d=[\mathbb Q(\alpha):\mathbb Q]\), and set
\[
 e=\lim_n-n^{-1}\ln c_n,\qquad
 t=-\ln\sup_{l\ge1}(4f_{l+1})^{1/l}.
\]
The known one-site splice gives \(4f_{a+b+1}\ge(4f_{a+1})(4f_{b+1})\) for \(a,b\ge1\), and \(t\ge e>0\). The rates are per physical bit position. [One-site splice and ordinary collision bounds](two-consecutive-first-reunions-of-binary-walks-with-three-fixed-comparisons.md#joining-two-first-returns)

For any such source with \(e\le1/5\), as \(g\to\infty\),
\[
 0\le\frac{t-e}{e}\le
 \frac{\ln(g/e)-\ln\ln(g/e)+O(1)}
      {(g-1)\ln2-\ln(1/e)-O(1)}
       =O\left(\frac{\ln g}{g}\right).                                  \tag{1}
\]
All constants are absolute. If \(\alpha\) is reciprocal, then \(f_n>0\) for every sufficiently large \(n\), and
\[
       \lim_{n\to\infty}-n^{-1}\ln f_n=t,\qquad
       4 f_{N+1}\ \ge\ (4 f_{l+1})^{\lceil N/l\rceil}
           \quad(l\ge2,\ N\ge2l^2).                                    \tag{2}
\]
Both conclusions use the original unit. In particular passing to the uninterrupted first event cannot supply a positive uniform exponent on any hypothetical family of nontorsion units of log Mahler measure tending to zero. Indeed eventually they are reciprocal by Smyth, \(e\le\ln M(\alpha)\to0\), and \(d\to\infty\) by Northcott, so \(t/e\to1\) on the entire family. [Native rates and reciprocity](how-often-a-fair-difference-polynomial-can-detect-a-near-invariant-primitive-source.md)

## Where the critical first-return mass can occur

Write \(b_j=e^{ej} f_j\). Renewal gives \(\sum b_j\le1\), since \(\sum_j c_jz^j=1/(1-\sum_j f_jz^j)\) for \(0\le z<e^e\). If \(u=t-e>0\), the splice upper \(b_{j+1}\le(e^e/4)e^{-uj}\) makes the first-return series analytic beyond \(e^e\), so \(\sum b_j=1\) by positivity and the convergence radius of the ordinary return series. Here \(b_1=e^e/2\). For \(2\le j<g\) there is no positive-time first return. For \(j\ge g\) convolution contraction gives \(f_j\le c_j\le c_{g-1}=2^{-(g-1)}\). Put
\[
 L=\left\lfloor\frac{(g-1)\ln2+\ln(e^e-1)-3}{e}\right\rfloor .
\]
Consequently \(\sum_{2\le j\le L} b_j\le e^{e-3}\). Even after removing the immediate return, an absolute positive mass must lie beyond \(L\). Thus \(1\ll e^{-uL}/(1-e^{-u})\), and for large \(L\),
\[
          uL\le\ln L-\ln\ln L+O(1).
\]
For completeness, the house bound \(d\ln\max|\alpha^\sigma|\ge(\ln2)/4\) and the native fair inequality \(e\ge (1-\exp(-2\ln M(\alpha)))/2\) imply \(e\gg 1/d\). Since \(d<g\), \(\ln(1/e)\le\ln g+O(1)\). These estimates give (1). If \(u=0\) the bound holds directly. [House bound](https://arxiv.org/abs/1912.12545) · [Native fair inequality](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

The dimension supplies a second lower scale for that mass. For any sequence with \(u>0\), \(e\to0\), and any fixed \(0<\epsilon<1\), the tilted mass at \(2\le j\le(1-\epsilon)d\ln(1/e)/(2e)\) tends to zero. To verify this, set \(T=(1-\epsilon)d\ln(1/e)/(2e)\). For \(d< j\le d/e\), the first basis block costs \(2^{-d}\) but does not by itself offset \(e^{ej}\) through the upper end. Instead split at \(d/(2e)\). Below this split the tilted mass is at most \(O((d/e)e^{-(\ln2-1/2)d})\), since the first \(d\) sites are injective and the shorter nontrivial events are impossible. From the split to \(T\), group \(k=\lfloor j/d\rfloor\) complete consecutive bases and apply Hölder to their positive collision Fourier factors on the native torus. This gives \(c_j\le[4^{-k}\binom{2k}k]^d\le(C\sqrt e)^d\) there. Hence the mass in that interval is at most \(T\exp[-(\epsilon/2)d\ln(1/e)+O(d)]\), which tends to zero using \(1/e=O(d)\). This argument applies even if the measured shortest return is much later. In the case \(t>e\), the critical first-return law must therefore put almost all its nontrivial mass past the larger of these two observed scales, with any fixed relative slack in the first scale as well. [Full-block Fourier estimate](two-consecutive-first-reunions-of-binary-walks-with-three-fixed-comparisons.md#which-factor-carries-a-slow-first-return)

## Overlapping two excursions at the original root

A first-return signed word has both endpoints nonzero and no proper nonempty prefix of value zero. Either chronological orientation gives the same criterion on a returning word. Normalize its constant term to \(1\). At a reciprocal source, reversing the coefficients of a returning word preserves both return and first return, since the inverse source is conjugate and a cut of a full return vanishes if and only if its complement vanishes.

Take two normalized first returns \(F,G\) of the same degree \(l\ge2\), leading signs \(\varepsilon,\gamma\), and next-to-leading coefficients \(\delta,\nu\). Write \(G^*(T)=T^lG(T^{-1})\). Consider
\[
                  F(T)+\lambda T^{l-1}G^*(T),\qquad\lambda=\pm1 .
\]
There are two overlap positions. Choose every \(\lambda\) for which both resulting digits remain signed. When \(\delta,\nu\) are both nonzero this is possible exactly if \(\delta/\varepsilon=\nu/\gamma\). If exactly one is zero there is one choice; if both are zero there are two. Before the overlap all nonempty prefixes are proper prefixes of \(F\). At the cut within the overlap the value is \(\alpha^{l-1}(\lambda\gamma-\varepsilon\alpha)\ne0\). After it the first word has returned and the corresponding partial sum of the second word is nonzero until the last site. Thus all outputs are first returns of degree \(2l-1\).

For the chosen input degrees the map on eligible triples is injective. Its leading sign recovers \(\lambda\). The digits of \(F\) before the overlap recover its last two coefficients uniquely by \(F(\alpha)=0\), since \(1,\alpha\) are rationally independent. Subtracting \(F\) recovers the remainder of the input.

Dividing by the independent input probabilities, the product digit weight of the resulting word is multiplied by \(4\) when both neighbors are zero, by \(16\) when just one is zero, and by \(64\) when two nonzero neighbors are compatible. This follows from fair difference weights \(1/2,1/4,1/4\). Under the weighted law of one normalized first return let \(p_0,p_+,p_-\) be the probabilities of the three values of its penultimate-to-leading ratio. The sum of the gains over all eligible signs and both independent inputs has expectation
\[
  8p_0^2+32p_0(1-p_0)+64(p_+^2+p_-^2)
       \ \ge\ 8p_0^2+32p_0(1-p_0)+32(1-p_0)^2\ \ge\ 8 .
\]
Each normalized input has half its unrestricted mass. Restoring the sign of the output therefore gives
\[
                        f_{2l}\ge4 f_{l+1}^2.                            \tag{3}
\]
The same inequality is trivial if the inputs do not exist. Along with the one-site splice this gives the same lower weighted count for degrees \(2l-1\) and \(2l\). At degree \(N\ge2l^2\), put \(m=\lceil N/l\rceil\), \(a=ml-N\). Combine \(a\) two-input blocks of degree \(2l-1\) and \(m-2a\) ordinary degree-\(l\) blocks. Both counts are nonnegative. Applying the one-site splice to the resulting blocks proves the finite bound in (2). Choosing any degree with positive mass gives eventual positivity, and then optimizing over \(l\) proves the full limit.

## Requiring disagreement at finitely many other multipliers

Fix a finite set of nonzero nontorsion complex controls \(z\). The conclusion \(\lim -n^{-1}\ln f_n^{\mathrm{pass}}=t\) still holds if every control is distinguished by at least one native first return, where passing means that the same two tapes have unequal endpoints at every control. The condition is necessary for positivity. The controls may require different distinguishing first returns.

For a normalized first return \(F\), its effect under the one-site splice at a control \(z\) is the affine function \(v\mapsto F(z)+g_F(z)v\), with \(g_F(z)=-\operatorname{lead}(F)z^{\deg F}\). Composition corresponds to splicing. All these slopes are nonunit in the sense \(g_F(z)\ne1\), and their nonzero powers are never one. If the functions commute at \(z\), their fixed point is common and nonzero because one distinguishes \(z\). Every splice then distinguishes it. At each remaining control select a noncommuting pair. Its two orders give \(U,V\) of the same degree, with the same slope at all controls and unequal values at the selected one. For \(M\) the number of controls, form \(U^{\star i}\star V^{\star(M-i)}\) for \(0\le i\le M\), omitting empty pieces. These have mutually distinct values at the selected control, by summation of a geometric progression of the common slope. Concatenate one such candidate for each noncommuting control and then any supplied normalized first return. All candidate prefixes have the same total degree and leading sign. Conditional on the other blocks, at most one index out of \(M+1\) gives a zero at the selected control. A union bound gives a passing choice. Only finitely many prefixes occur; using a selected one loses at most a fixed positive multiplicative factor by the one-site splice weights and injectivity at its prescribed cut. This proves the assertion at all large widths via (2). If every control commutes, no prefix is required.

At a fixed reciprocal source of log measure \(H<\ln2\), all the chronological first-return events through \(n=\lceil\log_2p\rceil\) are exactly native at every reducing root for all sufficiently large primes. Indeed every nonzero value of a signed word of width at most \(n\) has absolute norm at most \(n^d e^{(n-1)H}<p\). Thus the complete sequence on these actual prime cycles obeys (2) through the measured width and has the same terminal rate \(t\) along the root primes. The control statement transfers whenever the fixed controls are marked compatibly and their own nonzero prefix or terminal norm bounds are also strictly below \(p\).


## Detecting every splice on the actual returning word

The following exact factorization improves (1) and does not require reciprocity. Put \(R=e^e\) and \(c_R=(4-2R)/(4-R)\). At every noninjective source as above,
\[
 0\le (g-1)(t-e)\le \ln(1/c_R).
\]
Uniformly for \(e\le1/5\), as \(g\to\infty\),
\[
       g\left(\frac te-1\right)
              \le\frac{\ln(1/c_R)}{\ln2}+o(1).
\]
In particular along any sequence \(e\to0\) the two lower scales give
\[
 \limsup\left(\frac te-1\right)
       \max\!\left(g\ln2,\ \frac d2\ln(1/e)\right)\le\ln(3/2).           \tag{4}
\]

To see the factorization, let \(F(T)=\sum_{j=0}^l w_jT^j\) be a normalized nontrivial first return. An internal site \(0<i<l\) is a cut for the one-site splice exactly if
\[
                    w_i=0,\qquad
           \alpha^{-i}\sum_{j<i}w_j\alpha^j\ \in\{-1,1\}.
\]
The negative of the displayed signed value is the unique terminal sign \(\varepsilon\) that completes the left prefix \(U\). Put \(V=-(F-U)/(\varepsilon T^i)\), so \(V(0)=1\). Before the cut the proper partial sums of \(U\) are those of \(F\), and after it the proper partial sums of \(V\) are nonzero scalar multiples of the corresponding partial sums of \(F\). Thus both pieces are first returns. Conversely a one-site splice produces this cut. Every other cut strictly to its left is precisely a cut in \(U\); strictly to its right it is precisely a cut in \(V\), because the residual prefix evaluations are multiplied by \(-\varepsilon\alpha^i\). Consequently cutting at all detected sites gives the unique sequence of first returns without internal cuts that generated \(F\).

Let \(P_l\) be the probability of the first returns of degree \(l\) without an internal cut, counting both signs. In the normalized class give a word eight times its original probability. The one-site splice replaces two nonzero digits by a single zero and these weights multiply exactly. Thus total normalized weight at degree \(l\) is \(4 f_{l+1}\), and the corresponding weight of the pieces is \(4P_l\). Unique concatenation gives the formal identity
\[
 A(z)=\sum_{l\ge1}4 f_{l+1}z^l=\frac{D(z)}{1-D(z)},\qquad
 D(z)=\sum_{l\ge1}4 P_lz^l .                                          \tag{5}
\]
Since \(A\) has radius \(e^t\) and nonnegative coefficients, \(D(e^t)\le1\) by increasing limits. When \(t>e\), the full first-return generating function at \(R\) is \(1=R/2+(R/4)A(R)\), giving \(D(R)=c_R\). Its terms have degree at least \(g-1\). Therefore \(1\ge D(Re^{t-e})\ge c_R e^{(g-1)(t-e)}\), proving the exact bound.

For sharper scales, put \(L'=\lfloor[(g-1)\ln2-\ln(1/e)-\sqrt g]/e\rfloor\). The earlier injective-prefix bound shows \(\sum_{l<L'}4P_l R^l=o(1)\) uniformly for \(e\le1/5,\ g\to\infty\). Thus \((t-e)L'\le-\ln(c_R-o(1))\) with \(eL'=(1+o(1))g\ln2\). The analogous earlier basis-block bound applies with any fixed relative slack below \(d\ln(1/e)/(2e)\) as \(e\to0\). Take the limit and then decrease the slack to zero. Since \(e\gg1/d\) and \(c_R\to2/3\), this proves (4).

This also removes a polynomial prefactor in the bound for full radicals. Write \(a_j=R^j c_j(\beta)\) for a seed \(\beta\), and \(\theta=\sup_{j\ge1}a_j<1\). For a full radical \(\gamma^m=\beta\), the lane formula gives \(R^N c_N(\gamma)\le\theta^m\) for \(N\ge m\), with no nontrivial first return for \(N\le m\). The corresponding atom series for this new source therefore has \(4P_lR^l\le4\theta^m/R\) at every degree. If \(t(\gamma)>e\), its total mass is \(c_R\), so at least \(c_R/2\) occurs past degree \(R c_R/(8\theta^m)-1\). Applying \(D(e^{t(\gamma)})\le1\) as above gives
\[
                  0\le t(\gamma)-e\ll_\beta \theta^m ,
\]
with an absolute implied constant for all sufficiently large \(m\) if \(e\le1/5\) and \(\theta\) is replaced by \(0.764\). This includes varying seeds. [Uniform renewal bound on \(\theta\), and the sharp fixed-seed asymptote](when-a-return-of-the-original-binary-walk-is-already-its-first-reunion.md#the-gap-between-the-two-exponential-rates)

At reciprocal sources a second type of overlap gives measurable variation in the physical lengths even when every input has the same degree. Given \(2m\) independent normalized degree-\(l\) excursions, group them into \(m\) ordered pairs. Compress any chosen \(a\) pairs using the two-site construction, and merge all other interfaces with the one-site splice. The choices of the compressed pairs have disjoint sets of output words. In fact the first \(l-1\) digits determine the next two digits of the first input by its return at \(\alpha\). After subtracting it, the least exponent in the residual polynomial is \(l\) for a one-site overlap and \(l-1\) for a two-site overlap. Divide off this monomial and repeat on the signed or reversed inputs, each still of degree \(l\) and vanishing at \(\alpha\). This determines every interface type. For a fixed choice of types (3) and the one-site splice already bound the total output weight. Consequently
\[
    4 f_{2ml-a+1}\ge {m\choose a}(4 f_{l+1})^{2m}
             \quad(0\le a\le m),\qquad
    4f_{l+1}e^{tl}\le (1+e^{-t})^{-1/2}.                               \tag{6}
\]
For the second inequality use \(4f_{N+1}\le e^{-tN}\) in the first, multiply by the appropriate power \(e^{t(2ml-a)}\), and sum over \(a\). The resulting upper \(m+1\) has \(m\)-th root tending to one. Thus even at one source, independently choosing which overlaps to use changes the weighted count on individual original widths by the stated binomial factor.



## The number of visible cuts in a physical prime-cycle excursion

At every odd prime \(p\) and every \(x\ne0\), start the fair difference walk at zero and record its entire first positive-time reunion \(\tau\), conditional on \(\tau>1\). Its splice pieces, in the polynomial order and normalized to have constant coefficient one, are a sequence of independent identically distributed words stopped at an independent geometric count \(K\) on the positive integers. If \(L\) is the degree of one piece, then at every such mark
\[
 \Pr(K=k)=\tfrac13(2/3)^{k-1},\qquad
 \mathbb E L=\frac{2(p-1)}3,\qquad
 \tau-1=\sum_{j=1}^K L_j .                                              \tag{7}
\]
In particular the actual number of internal splice sites has mean two. Its law is the same on the entire multiplicative group.

The cut criterion in (5) works over every odd prime field: the two possible signs at the erased site are distinct and \(x\) is invertible. The degree-one pieces possible at some small orders cause no change to the argument. The affine difference chain is doubly stochastic and irreducible, because the three available affine permutations generate translations. Thus \(\sum_j f_j=1\) and the mean return time from zero is \(p\). At \(z=1\) the genuine one-step reunion has mass \(1/2\), so \(A(1)=2\) and \(D(1)=2/3\). The product proof of (5) gives the claimed independence of the normalized pieces, with their law proportional to eight times their signed-word probability. In particular \(\Pr(L=l)=6P_l\). Since \(\mathbb E[\tau-1\mid\tau>1]=2(p-1)\) and \(\mathbb E K=3\), (7) follows.

The cuts are visible in chronological order as well. A zero digit at the precursor state \(x^{-1}\) or \(-x^{-1}\) puts the process at \(1\) or \(-1\) and marks an internal splice. From either precursor a specified nonzero digit instead returns to zero. At each visit the two decisive possibilities have probabilities \(1/2\) and \(1/4\). Their ratio is independent of the elapsed time and of the precursor sign. After a continuation, sign symmetry restarts the waiting process from the same normalized state as after the initial unequal bits. This gives a direct path interpretation of the geometric count.

There is a quantitative degree law. Let \(\nu\) denote the probability generating function of \(\tau-1\) conditional on \(\tau>1\), and \(\eta\) that of \(L\). Then \(\eta=3\nu/(1+2\nu)\). For the reference geometric \(\nu^\circ\) of parameter \(1/(2p)\) on \(\{1,2,\ldots\}\), the same formula gives a geometric \(\eta^\circ\) of parameter \(3/(2p)\). The difference of the two formulas has coefficient \(\ell^1\) norm at most \((25/3)\|\nu-\nu^\circ\|_1\), since \((1+2\nu)^{-1}=1-(2/3)\eta\), and similarly for the reference. Let \(g_p\) be the least width of a nonzero modular signed relation. The finite-prime first-return estimate, conditioning its reference law on \(\tau>1\), yields
\[
     \|\mathcal L(L)-\operatorname{Geom}(3/(2p))\|_1
                   \ll (1+g_p)^4 2^{-g_p}.                              \tag{8}
\]
In particular \(L/p\) converges to an exponential of mean \(2/3\) along any sequence with \(g_p\to\infty\). Equation (7) requires no growing-order or growing-width hypothesis. [All-mark discrete first-return error, (6)–(7)](the-first-return-law-at-every-diverging-multiplicative-order.md#the-sharper-error-in-the-length-of-the-first-relation)



At a prescribed width the same factorization gives a direct estimate for the observed shape. Write \(K\) for the number of pieces of a nontrivial excursion. For every \(n\ge2,\ k\ge1\), at a native source,
\[
 \Pr(\tau=n,\ K\ge k)\le
       \frac R4 e^{-en}\frac{c_R^k}{1-c_R}.                            \tag{9}
\]
Indeed \(D(R)\le c_R\) even when \(t=e\), by \(\sum_j R^j f_j\le1\) and (5). Sum \(D(R)^i\) over \(i\ge k\) and keep its contribution at degree \(n-1\). At every odd prime and every multiplier the bound reads \(\tfrac12(2/3)^{k-1}\), independently of the sizes of its endpoint fibers. Thus any imposed positive density of visible cuts costs an absolute exponential factor.

At a fixed noninjective reciprocal source, (2) gives the corresponding conditional estimate at all sufficiently large prescribed widths,
\[
 \limsup_{n\to\infty}\frac1n\ln\Pr(K\ge an\mid \tau=n)
              \le \min\big(0,t-e-a\ln(1/c_R)\big)\qquad(a>0).
\]
In particular if \(t=e\), each fixed positive density loses at least \(a\ln(3/2)\) in the exponent. More generally for each fixed relative slack, along sources with \(e\to0\), (4) shows that densities above \((1+\epsilon)e/\max(g\ln2,(d/2)\ln(1/e))\) have exponentially small conditional probability as the width tends to infinity at each such source. This identifies which first-return shapes remain possible at the slow exponential rate.

