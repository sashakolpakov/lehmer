# Which primitive templates can carry the required growth at a small unit

A primitive return at an algebraic unit is a signed sum of distinct powers which is zero and has no nonempty proper zero subsum with its given signs. Normalize by translating the least exponent to zero and making its sign positive. Write \(T_s\) for the resulting count at size \(s\). For a class of templates \(\mathcal A\) put \(Q(\mathcal A)=\max(1,\sup_{s\ge2} T_s(\mathcal A)^{1/(s-1)})\). All logarithms are natural.

Suppose two real conjugates are \(e^h,e^{-h}\), with \(h>0\), and let \(\mathcal B\) consist of templates with at most two sites of one sign. Uniformly in degree and in the other conjugates,
\[
                  \limsup_{h\to0}hQ(\mathcal B)\le1.                  \tag{1}
\]
This is a bound for actual algebraic returns of unrestricted width. For a Salem number \(H=\ln M=h\), [the full-dictionary lower bound (7)](how-many-primitive-signed-sums-a-fixed-algebraic-unit-can-have.md#what-a-small-measure-forces-in-these-constants) gives \(HQ\ge2-o(1)\). Hence along any sequence of Salem numbers tending to one, the templates with at least three signs of each kind must themselves have \(HQ\ge2-o(1)\). The existence of such a sequence is open. We give an additional restriction on the exponent gcd below.

## A positive target with an uncertain last digit

Write \(\rho=e^h\), with \(0<h\le1\), and fix \(k\ge1\). The following estimate is uniform in a positive target \(y\), an upper limit \(C\) on the largest term (possibly infinite), and the integer exponents. Count decreasing lists \(z_1>\dots>z_b\) of powers of \(\rho\) with \(z_1\le C\), \(b\ge1\), and
\[
             -s z_b\le \sum_i z_i-y\le e^{-1}z_b,\qquad s\ge b.
\]
Their number is at most
\[
           C_k(1+s)^{k+2} L_k(h)^b,
           \qquad L_k(h)=\frac{1+1/k+C_k h}{h}.                    \tag{2}
\]

For details define the Dickman function \(D(x)=1\) on \([0,1]\) and extend by \(xD'(x)=-D(x-1)\) for \(x>1\). The identity \(xD(x)=\int_{x-1}^x D(t)dt\) for \(x\ge1\) follows by differentiating and matching at one. It excludes a first zero, so \(D\) decreases, and \(D(m)\le1/m!\) by the same identity. Put
\[
 f(x)=\int_0^1 D(ax)k a^{k-1}da,\qquad
 Kf(x)=\int_{\max(1,x)}^\infty f(v-1)\frac{dv}{v}.
\]
In particular \(c_k\max(1,x)^{-k}\le f(x)\le C_k\max(1,x)^{-k}\), with lower constant one. For \(b_0=\max(1,x)\) and \(a\in(0,1]\), the part of the integral for \(D(a(v-1))\) over \(b_0\le v<1/a\) costs at most \(\ln^+(1/(ab_0))\). On the rest use \(a(v-1)\ge av-1\), substitute \(w=av\), and integrate \(-D'(w)=D(w-1)/w\). This part costs at most \(D(ax)\). Averaging the logarithmic cost gives exactly \(b_0^{-k}/k\). Thus \(Kf\le(1+1/k)f\).

At a nonfinal digit with current positive target \(y'\) and cap \(C'\), put \(x=y'/C'\). The remaining sum strictly exceeds the current digit after subtracting the allowed positive excess, since there is another digit of size at least \(z_b\). Thus the digit \(z\) is strictly below \(y'\). With \(v=y'/z\) the next target divided by its cap equals \(e^h(v-1)\). The admissible \(v>1\) lie on a geometric grid of ratio \(e^h\) above \(b_0\). Monotonicity bounds the sum of \(f(e^h(v-1))\) there by \(f(b_0-1)+Kf(x)/h\), including the largest term separately. Since \(f(b_0-1)\le C_k f(x)\), this is at most \(L_k(h)f(x)\). It also covers infinite cap with \(x=0\). At the final digit \(1-e^{-1}\le y'/z\le1+s\), so there are at most \(1+h^{-1}\ln((1+s)/(1-e^{-1}))\) choices, and there are none if \(x>1+s\). The terminal bound is therefore at most \(C_k(1+s)^{k+2}L_k(h)f(x)\). Iteration proves (2).

## Cutting the occupied exponents

Reverse all signs if necessary so that the negative side has at most two sites. If every consecutive gap is at most \(1/h\), normalized supports have at most \(\lfloor1/h\rfloor^{s-1}\) possibilities and the two minority positions cost at most \(2(s+1)^2\) including orientations. Otherwise cut at one gap \(G>1/h\). If the left part had only positive terms, at the contracting embedding its smallest term would exceed the entire negative contribution by \(2e^{-hG}<1\). The expanding embedding proves the same statement for the right part. Thus each part contains precisely one negative anchor.

Evaluate the left part at the contracting embedding and divide by its anchor value; this makes its target one. All terms across the gap are at most \(e^{-1}\) times its smallest term, including the anchor when taking this minimum. The signed error of the left positive sum from one is bounded above by the single right anchor and below by the negative of the sum of the right positive terms. When there is at least one left positive term, its error satisfies exactly the hypotheses of (2); dividing by the anchor simply gives integer exponent differences. Apply the same calculation to the right part at the expanding embedding. Parts with no positive term have just one shape. After recording the two shapes relative to their anchors, there is at most one shift between them: the values of both parts at \(\rho\) are nonzero by primitivity, and their ratio uniquely determines the required power of \(\rho\). There are at most \(s+1\) choices for the number of positive terms on the left.

Combining the two cases gives
\[
              T_s(\mathcal B)\le C_k(1+s)^{2k+6}L_k(h)^{s-1}.
\]
For bounded \(s\) the [nondegenerate unit-equation bound](../../solved-conjectures/research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md#a-prescribed-sum-of-powers) is uniform in the source. Hence for \(h\to0\) any positive contribution to the limsup in (1) comes from \(s\to\infty\). Take \((s-1)\)-th roots first, then send \(k\to\infty\). This proves (1). In particular, the factor one in this upper bound does not require an absolute bound on any other conjugate coordinate. No sharpness assertion is made for the restricted count.

## Removing templates supported in a single stride

Here the unit need not have real conjugates. At any nonzero field multiplier \(x\), write \(E_n(x)\) for the negative logarithm of its fair binary collision probability and \(Z_x(n,t)\) for the sum of \(t^{|W|}\) over all signed returns on the first \(n\) sites, including zero. Let \(\mathscr D\) be any collection of integer strides at least two. Call a primitive template retained if its exponent gcd has no divisor in \(\mathscr D\). Let \(T_s^*\) count only retained templates of span less than \(n\). If \(n_a\) counts the positions \(j\equiv a\pmod g\) in the word, then for \(0<t\le1/2\)
\[
 \frac{E_n(x)}{n}\ge\ln(1+2t)
 -\frac1n\sum_{g\in\mathscr D,\ g<n}\sum_{a=0}^{g-1}\ln Z_{x^g}(n_a,t)
 -2\sum_{s\ge2}T_s^* t^s .                                        \tag{3}
\]
Indeed the normalized Fourier factor \((1+2t\cos\theta)/(1+2t)\) dominates the fair factor \((1+\cos\theta)/2\), both nonnegative. For each signed return choose a decomposition into primitive pieces. Give each nonretained piece a single eligible stride and residue class, take the disjoint signed union for each label, and record all remaining placed and oriented pieces. These records recover the full word by addition with its prescribed weights. Summing over all choices bounds its partition sum by the product of all lane partition sums times \(\prod(1+2t^s)\) over retained unoriented placements. There are at most \(nT_s^*\) placements at each arity. Strides no smaller than \(n\) contribute no pairs. Formula (3) is an every-prime observable inequality. For a lane of length \(w\) and maximum dissociated fraction \(\delta\), its cost is at most \(4wt^2/\delta\). [Translated dissociated masks, (1)](../../solved-conjectures/research/lehmer-mahler-measure/randomly-selecting-geometric-powers-with-almost-no-erasures.md#counting-signed-returns-on-a-prescribed-mask)

Suppose now that \(\alpha\) is power-stable, so that every positive power has the same degree. Write \(H=\ln M(\alpha)\) and suppose \(H\to0\) along a sequence. Put \(U=1/H\) and choose any \(Y\le U\) with \(\ln Y/\ln U\to1\), for instance \(Y=U\exp(-\sqrt{\ln U})\). Take for \(\mathscr D\) all primes greater than \(Y\). Whenever \(t/H\) stays in a compact subinterval of \((0,\infty)\), their combined normalized lane cost in (3) is \(o(H)\), uniformly in the full width. For \(Y<g\le U\), the native dissociated fraction on any interval is \(\gg gH\) since \(\ln M(\alpha^g)=gH\). The cost is therefore at most \(Ct^2H^{-1}\sum_{Y<g\le U,\ g\ {\rm prime}}g^{-1}=o(H)\), by Mertens' reciprocal-prime estimate. At every integer \(g>U\) one may instead bound the normalized cost by \(C t^{e^{2gH}}\): the outer-factor Gaussian estimate bounds each lane by \(w\ln\sum_{j\in\mathbb Z} t^{e^{2gH}j^2}\). Since \(e^{2gH}\ge e^2(1+2(gH-1))\), summing even over all these integers gives \(O(t^{e^2}[1+(H\ln(1/t))^{-1}])=o(H)\). [Rank and outer-factor estimates (2)–(3)](../../solved-conjectures/research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md)

Let \(Q^*\) count templates all of whose exponent-gcd prime factors are at most \(Y\), now at unrestricted width. Then
\[
                              H Q^*\ge2-o(1).                          \tag{4}
\]
At each fixed source the native support bound gives \(\limsup_n E_n/n\le H\). If (4) failed, on a subsequence \(H Q^*\le2-\varepsilon\). Choose \(t=(1+\eta)H/2\) for a fixed sufficiently small \(\eta>0\), so \(tQ^*\le1-c_\varepsilon\). For fixed \(S\), uniform unit-equation bounds at each \(s\le S\) cost \(O_S(t^2)\) in (3); the higher arities cost at most \(2t(1-c_\varepsilon)^S/c_\varepsilon\). Take \(n\to\infty\) at each source, then \(H\to0\) and \(S\to\infty\). This would give \(H\ge(1+\eta)H-o(H)\). This contradiction proves (4). In particular the unrestricted growth lower survives the removal of all large-prime dilations simultaneously. For a Salem source, power stability follows because its unique exterior conjugate has no other conjugate of that modulus, and conjugacy transports every putative root-of-unity quotient to one involving that exterior root. Combining (1) and (4) gives (4) within the class satisfying *both* conditions, smooth exponent gcd and at least three terms of each sign: the two counts add at each size, their \((s-1)\)-th-root maximum changes by at most \(2^{1/(s-1)}\), and only growing arities can contribute to either positive scaled limsup in this comparison.

At the natural width \(n=\lceil\log_2p\rceil\), every signed return and every primitive subsum is faithful at each degree-one reduction of a fixed unit with \(H<\ln2\) for all sufficiently large \(p\). A nonzero signed value has absolute norm at most \(n^d e^{(n-1)H}<p\). Thus the estimates above apply to the very same finite lists at the original multipliers. In particular, for each fixed stage of a small-height sequence one can first choose a finite width witnessing its supremum to arbitrary relative precision and then take \(p\) sufficiently large for all these templates to fit and lift. There is a positive lower proportion in every sufficiently large prime dyad with a reduction of order greater than \(\sqrt p\) when \(H<\ln2\). Degree-one prime ideals contribute \((1+o(1))X/\ln X\) pairs, while those with order at most \(\sqrt p\) cost at most \((H+o(1))X/\ln X\) pairs by summing the log norms of \(\alpha^j-1\) through \(\sqrt{2X}\). A rational prime contributes at most \(d\) pairs. The source is fixed before this limit and the proportion may depend on it. [Prime-pair count](the-least-period-that-removes-repeated-nonzero-subset-sums-in-a-radical-family.md#transfer-to-high-order-primes)

There is also a finite-word form with a moving source. Suppose, along a sequence of actual prime words, that the full signed-zero partition agrees with one at a power-stable unit \(\alpha\) with two real conjugates \(e^h,e^{-h}\). Put \(v=E_n(x)/n\to0\) and assume for a fixed \(c>0\) that \(h\ge(1/2+c)v\). Exact agreement follows, in particular, if the given source reduces to \(x\) and \(d\ln n+(n-1)H<\ln p\). The relevant measures already satisfy \(h\le H\ll v\): a dissociated subset of density \(\gg\min(1,H)\) bounds the peak atom, and hence the collision entropy, on the original full word. For \(\ln Y\sim\ln(1/H)\), the restricted supremum computed **only among templates fitting those very \(n\) sites at \(x\)** satisfies
\[
 v Q_{n,x}(\text{at least three of each sign and exponent gcd with all prime factors }\le Y)
                        \ \ge\ 2-o(1).                                \tag{5}
\]
Apply (3) directly at \(t=(1+\eta)v/2\), using native lane costs by the same partition agreement, as a zero on an original lane is a zero on the full word with the remaining coefficients set to zero. Their total is \(o(v)\) because \(H\asymp_c v\). The fixed-arity and geometric-tail argument for (4), with \(v\) the actual left side of (3), first gives \(vQ_{n,x}(\text{smooth gcd})\ge2-o(1)\). By (1) the contribution with at most two sites of one sign has scaled supremum at most \((1+o(1))v/h\le(1+o(1))/(1/2+c)\). Separating these classes at the witnessing growing arities proves (5). Both the rate condition on the real conjugate and exact agreement on subwords matter in this deduction. Pure radicals can put every native primitive on one residue class of a prescribed large modulus. [Exact invariance under full-degree radicals, (6)](how-many-primitive-signed-sums-a-fixed-algebraic-unit-can-have.md#the-optimal-exponential-constant-and-full-degree-radicals)

## A uniform additive error for positive targets

For every real radix \(\rho=e^h>1\), the number of representations of any positive target by \(b\ge1\) distinct positive powers (allowing integer exponents of either sign) is at most
\[
                         (1+1/h)^{b-1}.                               \tag{6}
\]
This improves the geometric-grid error for the exact-target case and is independent of algebraicity. For the capacity \(C_+\) of positive representations, the [Salem support-volume lower bound](how-many-positive-and-negative-sites-a-slow-salem-relation-needs.md#positive-representations-and-reduction-at-a-prime) consequently gives at every Salem source
\[
         (e^h-1)^{-1}\le C_+\le 1+1/h .
\]
The two bounds differ by at most \(3/2\), since \(\coth(h/2)\ge2/h\).

Indeed use the potential \(f(x)=D(x/\rho)\) for \(x>\rho\) and \(f(x)=1\) for all real \(x\le\rho\), including negative arguments. In the recursion of (2), a nonfinal choice has \(v=y'/z>1\), \(v\ge x=y'/C'\), and next state \(\rho(v-1)\). For every \(w\in[v,\rho v]\) we have \(\rho(v-1)\ge w-\rho\). The interiors of the following log-cells are disjoint, whence, writing \(b_0=\max(1,x)\),
\[
 h\sum_v f(\rho(v-1))\le \int_{b_0}^\infty f(w-\rho)\frac{dw}{w}
            =f(x)+\ln^+(\rho/b_0)\le(1+h)f(x).
\]
The equality uses the defining differential equation of \(D\) above \(w=\rho\). Below \(\rho\), the integrand's numerator is one. The final exact digit has at most one choice, possible only if \(x\le1\), where \(f(x)=1\). This proves (6) by induction, also from an infinite initial cap.

For an uncertain final digit one may similarly use \(f_k(x)=\int_0^1D(ax/\rho)k a^{k-1}da\) for \(x\ge0\), extended by one below zero. The integral above is now at most \(f_k(x)+\int_0^1\ln^+(\rho/(ab_0))k a^{k-1}da\). This follows as in (2) by splitting at \(w=\rho/a\). When \(x\ge\rho\) the excess is \((\rho/x)^k/k\le f_k(x)/k\); otherwise it is at most \(h+1/k\), and \(f_k(x)=1\). Thus (2) holds with transition factor exactly \((1+h+1/k)/h\). Its terminal bound still has a polynomial dependence on \(s\) at each fixed \(k\).
