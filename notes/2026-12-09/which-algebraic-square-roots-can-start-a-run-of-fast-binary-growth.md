# Which algebraic square roots can start a run of fast binary growth

Let \(p\) be an odd prime, \(q=\ln p\), \(n=2\lceil(\log_2 p)/2\rceil\), and \(S_n(z)=\{\sum_{j=0}^{n-1}b_jz^j:b_j\in\{0,1\}\}\). Fix \(0<\eta<1/8\) and \(0<\kappa<1\). A run of length \(l\ge1\) starts at \(x\in\mathbb F_p^\times\) if, writing \(Y_i=|S_n(x^{2^i})|\), for every \(0\le i<l\) we have \(Y_i\le p^\eta\) and \(Y_{i+1}\ge Y_i^{2-\kappa}\). Put \(\theta=\eta(2-\kappa)^{1-l}\) and \(\Psi(v)=[\ln(e+v)]^{3/2}/\sqrt{\ln(e+\ln(e+v))}\). In particular \(Y_0\le p^\theta\). The square-step projections give \(Y_{i+1}\le Y_i^2\), including the final step. [The original prime-field projections and run-count test](two-projections-of-the-same-binary-square-in-the-prime-field.md)

## One native chain for all the squares

Away from \(X^{3\eta+o(1)}\) primes per dyad \(X<p\le2X\), every run, of any length and with any \(0<\kappa<1\), has a marked nontorsion algebraic unit \(\alpha\) for which the entire binary partition at each source \(x^{2^i}\) agrees with the one at \(\alpha^{2^i}\), \(0\le i<l\). All of these native powers generate the same number field \(F\) of degree \(d\). If \(H=\ln M(\alpha)\), then
\[
 H\le 2^{1-l}\eta\ln(2)/0.44,\qquad
 d\ll\frac{\theta q}{\Psi(1/\theta)}.                                      \tag{1}
\]
The equality of fields includes the final target \(F=\mathbb Q(\alpha^{2^l})\). After excluding \(X^{5\eta+o(1)}\) primes per dyad, the final target also has its entire binary partition preserved.

Indeed, fix one of the bounded number of widths in the dyad. At exponent \(\delta<1/3\) the full-window catalogue has \(X^{\delta+o(1)}\) monic unit polynomials of degree \(<n\) and measure at most \(\sqrt n\). At all remaining primes it supplies a unique label at every residue having support \(\le p^\delta\) and preserves its complete binary partition. The proof before discarding cyclotomic labels works at every order. Its total exception count is \(X^{3\delta+o(1)}\), and one may remove the discriminants of all these separable labels for \(X^{\delta+o(1)}\) additional primes. The argument applies verbatim at the specified even width by fixing \(n\) first. [The full partition sieve, (2)–(4)](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md)

For monic labels \(P,Q\) and \(k\ge1\), any nonzero \(\operatorname{Res}(P,Q(T^k))\) has logarithmic absolute value at most
\[
 (\deg P)\,[\deg Q\ln2+\ln M(Q)]+k(\deg Q)\ln M(P).
\]
This follows by evaluating at the roots of \(P\) and using \(\|Q\|_1\le2^{\deg Q}M(Q)\). Remove primes dividing these nonzero integers with \(k=2\), for the source catalogue at \(\delta=\eta\). This costs \(X^{2\eta+o(1)}\) more primes. Consecutive source labels now satisfy \(P\mid Q(T^2)\) over \(\mathbb Z\). A root of the first label reducing to \(x\) at a chosen place has successive squares at the indicated source labels. For the final target use the square of the last native source. Every source that occurs has native support at most \((2X)^\eta\); its square has native support at most \((2X)^{2\eta}\) by the square-step projections. For each such catalogue source choose one representative of every native value at its square. Comparing the distinct pairs by their nonzero norms costs \(X^{4\eta+o(1)}\) primes per source, giving the claimed stronger transfer at the target.

At any source with native lift \(z\), reduction gives \(Y_{i+1}\le |S_n(z^2)|\). If \([\mathbb Q(z):\mathbb Q(z^2)]=2\), the even and odd sites give \(|S_n(z)|=|S_{n/2}(z^2)|^2\ge |S_n(z^2)|\), since \(n\) is even. This contradicts the strict increase. Likewise cyclotomic supports never increase on squaring. Each field degree is thus preserved and the logarithmic Mahler measures double exactly. The native support lower bound \(\ln|S_n(z)|\ge0.44n\min(\ln M(z),\ln2)\) applied at the last source gives the height in (1). At the first source the fair collision entropy is at most \(\theta q\), and at least a constant times \(d\Psi(n/d)\), using the independent first \(d\) sites at bounded \(n/d\). This gives the degree estimate. [Native support lower bound, Theorem 1](https://arxiv.org/html/1810.13363v2#Thmtheorem1) · [Cyclotomic monotonicity](when-one-square-increases-the-original-binary-support-past-a-fixed-power-of-the-prime.md) · [Fair entropy at common precision](fair-binary-growth-from-several-prime-directions-at-common-precision.md)

Consequently on these primes the count \(R_l(p)\) of run starts satisfies
\[
 \ln(1+R_l(p))\ll1+\frac{\eta 2^{1-l}\theta q}{\Psi(1/\theta)},\qquad
 (l-1)\ln2\le3\ln\ln q-3\ln\ln\ln q+O_\eta(1)                        \tag{2}
\]
when a run exists in the second bound. The degreewise number of polynomials is \(\exp(O(dH_{\max}+\sqrt d))\) with \(H_{\max}=2^{1-l}\eta\ln(2)/0.44\). At every occupied degree Dobrowolski gives \(\sqrt d\ll dH_{\max}\), absorbs the polynomial root and degree multiplicities, and gives \(H_{\max}\gg(\ln\ln(5q)/\ln(2q))^3\). This proves (2). [Degreewise count and height bound as used in the original run estimate](two-projections-of-the-same-binary-square-in-the-prime-field.md#an-unconditional-upper-bound-for-the-runs)

## An all-prime propagation test

Let \(u=\ln Y_0/q\le\theta\). The following test needs just one marked unit at the first source, of degree \(d\) and log measure \(H\). Write \(h=\eta\ln(2)/0.44\). Suppose \(H\le 2h\) and
\[
                         d\ln n+2(n-1)h<q.                              \tag{3}
\]
Then the native and prime binary partitions coincide at every vertex, all fields remain equal, and (1) holds. For a nonzero native signed value \(W(z)\) of width \(n\), its integral norm in \(\mathbb Q(z)\) is bounded by \(n^{[\mathbb Q(z):\mathbb Q]}M(z)^{n-1}\). Vanishing at the mark forces divisibility by \(p\). Thus at the initial source (3) gives exact faithfulness. Cyclotomicity and degree loss are excluded by the two comparisons above. Exact support and the native lower bound at the slow source give \(H\le h\). At its square the new measure is at most \(2h\) and the new degree at most \(d\), so (3) lifts the next partition. Induction reaches the final target. Notice that \(2(n-1)h/q\le2\eta/0.44+o(1)<0.57\).

In particular (1) and (2) hold at every prime for runs with \(\theta\le c/\ln q\), with an absolute small \(c>0\) and \(q\) large. Indeed the dissociated rank \(b\) at the ordinary natural width is at most \(\theta q/\ln2\). For order \(>C b\) the all-prime inverse gives a marked unit of degree \(O(\theta q)\) and log measure \(O(u)\). For order \(t\le Cb\) take a primitive \(t\)-th root itself. These estimates give (3) and the initial height condition for fixed \(\eta\). In the latter case the first strict increase is impossible. [All-prime rank inverse and small orders](dissociated-original-sites-from-several-prime-directions.md#counting-small-rank-multipliers-at-a-prime-and-across-a-dyad)

At fixed \(\kappa\), the sharper projection estimate allows the test whenever \(\theta\to0\) and \(\theta\ln n\min\{\kappa,1/\Psi(1/\theta)\}\le c\). Indeed its bound on the largest number of native values per modular fiber is \(\exp(Cn e^{-c_0/(\kappa u)})\). This error is \(o_\kappa(uq)\) in the logarithm as \(u\to0\), excluding cyclotomic labels by the gain. The native support bound gives \(H\le(1+o_\kappa(1))u\ln(2)/0.44\), and native fair entropy and the projection estimate give \(d\ll uq\min\{\kappa,1/\Psi(1/u)\}\). Thus (3) holds. At every prime the count bound in (2) also holds whenever this test applies uniformly with \(u\le\theta\). [Projection-based native lift, (1)–(2)](how-the-first-projection-controls-the-degree-at-every-prime.md)

For example at fixed \(\eta,\kappa\), letting \(L=\ln\ln q\), every run at every sufficiently large prime satisfies
\[
 l-1\le\max\left\{\frac{3L-3\ln L+O_\eta(1)}{\ln2},\quad
          \frac{L-\tfrac32\ln L+\tfrac12\ln\ln L+O_{\eta,\kappa}(1)}{\ln(2-\kappa)}\right\}.       \tag{4}
\]
Indeed the preceding test applies if \(\theta\le c L^{3/2}/[(\ln q)\sqrt{\ln L}]\). Above the threshold invert \(\theta=\eta(2-\kappa)^{1-l}\). Bounded \(l\) is automatic for large \(q\).

## How many sources can have the same terminal value or relation

On the first density-one set above, make one further exclusion of \(X^{2\eta+o(1)}\) primes per dyad. For a specified terminal residue \(v=x^{2^l}\) of a run there is then a single terminal field \(F=\mathbb Q(\beta)\), with a specified conjugate \(\beta\) after fixing one place above \(p\). Prescribe also the values of any powers \(x^{k_1},\ldots,x^{k_j}\), with arbitrary positive integer exponents. For \(g=\gcd(2^l,k_1,\ldots,k_j)\), and \(g=2^l\) if none are prescribed, the number of compatible starts is at most
\[
 |\mu_g(F)|\ll\min\left\{g,\quad 2^{-l}\ln M(\beta)
             \left(\frac{\ln(2d)}{\ln\ln(5d)}\right)^4\right\}.             \tag{5}
\]
Here \(\mu_g(F)\) denotes the roots of unity in \(F\) whose orders divide \(g\). In particular the number is at most two if \(F\) has a real embedding. It is at most one if any prescribed exponent is odd. The estimate uses \(\ln M(\beta)\le 2\eta\ln2/0.44\). The maximum of the right side over \(l\) is \(O(\sqrt\eta[\ln(2d)/\ln\ln(5d)]^2)\), and at large \(l\) the second bound actually decreases.

To justify the unique label at \(v\), form the catalogue of minimal polynomials of the squares of roots of each slow source label. It has at most \(X^{\eta+o(1)}\) members, with degrees \(<n\) and log measures \(\le\ln n\). Remove all prime divisors of their discriminants and their pairwise nonzero resultants at the asserted cost. Every root of the original marked polynomial at \(x\) is realized by reduction of some conjugate at the fixed place, since its integral factorization into linear factors reduces there. Its \(2^l\)-th power is a conjugate at the terminal label. Simplicity at the terminal residue selects a single conjugate \(\beta\). The proved equality of fields places every such native starting lift in \(F\). Two lifts differ by a multiplicative ratio in \(\mu_{2^l}(F)\), on which reduction is injective in odd characteristic. Prescribing the further powers thus restricts the ratio to \(\mu_g(F)\).

For the quantitative bound put \(h=|\mu_g(F)|\), a power of two, and \(d'=[\mathbb Q^{\rm ab}(\alpha):\mathbb Q^{\rm ab}]\). Since \(\mathbb Q(\mu_h)\subset F\), one has \(d'\le d/\varphi(h)\). The relative Dobrowolski bound gives \(h_{\mathrm W}(\alpha)\gg d'^{-1}[\ln\ln(5d')/\ln(2d')]^4\); replacing the log ratio by its value at \(d\) costs an absolute constant. Multiplication by \(d\) gives \(2^{-l}\ln M(\beta)\gg\varphi(h)[\ln\ln(5d)/\ln(2d)]^4\). Now \(h\le2\varphi(h)\). The fourth power in both logarithms uses Rovera's relative bound. The earlier Amoroso–Delsinne theorem gives the same conclusion with a third power of \(\ln\ln(5d)\) in the denominator on the right of (5). [Relative bounds and their use in the abelian degree](what-complete-primitive-partition-counts-force-at-one-multiplier.md) · [Rovera, Theorem 1.2](https://arxiv.org/html/2612.08848v1#S1.Thmtheorem2)

Suppose a single nonzero signed word \(W\) of width at most \(n\) vanishes at the terminal mark of every run in a family. At primes with exact terminal partition one obtains the more precise bound
\[
 \#\{\text{starts in the family}\}\le
 \sum_{Q\mid W}^{*}\deg Q\,|\mu_{2^l}(\mathbb Q(\beta_Q))|,               \tag{6}
\]
where the star restricts to distinct irreducible terminal labels and \(\beta_Q\) is any root. Indeed the terminal polynomial genuinely divides \(W\) over the integers; there are at most \(\deg Q\) reductions of its roots. If all the terminal fields have real embeddings this yields \(2\deg W\), regardless of the length of the run. More generally (5) bounds each term using the individual \(\ln M(Q)\), whose sum is at most \(\ln M(W)\). At *every* prime the same common-word bound holds for runs passing the individual norm test (3), without any simple-root or disjoint-label condition. Count first by native terminal conjugates among all roots of \(W\) and allow overcounting when their residues coincide. For each prescribed native conjugate its field still contains all the native lifts assigned to it. A fixed finite collection of terminal words can likewise be replaced by its common divisor.

## The full power profile after a source of small degree

There is a uniform prefix of length \(4d\) beyond which a mark of native degree \(d\) has nearly full ordinary binary support, with an explicit charge for the size of its source catalogue. This is useful even when its measured source exponent stays positive. The earlier weighted two-stride resultant uses the source collision probability or its shortest signed relation. Here the charge can be polynomial in \(\ln p\) for all sources with projection defect \(O(\ln\ln p)\), and the native degree replaces the shortest return width. [The two-stride resultant and its shortest-return version, (1)–(3)](../../solved-conjectures/research/lehmer-mahler-measure/weighted-binary-collisions-on-power-strides-in-a-prime-cycle.md)

For a dyad fix any finite catalogue of monic irreducible nontorsion unit polynomials of degrees at most \(n\) and Mahler measures at most \(\sqrt{2n}\), with one catalogue allowed per relevant width. Let \(A_d\) be its number of labels of degree at most \(d\). Off \(O(X/(\ln X)^2)\) primes per dyad, simultaneously for every catalogue root \(x\) modulo \(p\), every \(1\le k\le p\), and the corresponding native root \(\alpha\) of degree \(d\),
\[
 \begin{split}
 0&\le c_n(x^k)-c_n(\alpha^k)\ll A_d n^6 k^2/p,\\
 0&\le |S_n(x^k)|^{-1}-|S_n(\alpha^k)|^{-1}\ll A_d n^6 k^2/p.          \tag{7}
 \end{split}
\]
Here \(c_n\) is the collision probability of two independent fair binary words. The second upper bound uses a separate pair drawn uniformly among distinct native *values*, with replacement. Neither bound requires exact lifting at the initial residue. To assert that an arbitrarily selected small-support \(x\) actually has such a label one must include the exceptional set of its source classification. For the run starts in (1) this is \(X^{3\eta+o(1)}\) primes. The all-prime source in the projection theorem requires no such additional removal in its stated range.

For the proof, list the labels in order of nondecreasing degree and assign label \(P\) at index \(j\) weight \(1/j\). Their total weight is \(O(n^2)\), since all their coefficients are bounded by \(2^n\sqrt{2n}\). At a chosen \(k\), condition on the two fair words. If the difference \(W\) is nonzero at \(\alpha^k\), the absolute nonzero integer norm of \(W(\alpha^k)\) has logarithm at most \(d\ln n+(n-1)k\ln M(\alpha)\). Each distinct pair \((p,x)\) with \(P(x)=W(x^k)=0\) charges its own factor of \(p\). For fixed \(p\) this follows by the independent evaluation maps on the power order modulo \(p\); the argument counts distinct \(x\) even if their \(k\)-th powers coincide. The same estimate holds if for each \((P,k)\) we choose one representative per native endpoint first, and sample two independent representatives uniformly. Their equal-value probability in the residue field is at least \(1/|S_n(x^k)|\), and their native contribution is exactly \(1/|S_n(\alpha^k)|\). Zero native differences always reduce to zero. The sum over all prime-root pairs of the extra probability in either sampling experiment is \(O((1+k)\ln(2n))\) per \((P,k)\). Sum with weights \(1/(j k^2)\) through \(k\le2X\). The total is \(O(n^3\ln(2n))\) over all dyadic primes. Removing primes with sum greater than \(n^6/(2X)\) costs \(O(X/(\ln X)^2)\). Since \(j\le A_d\) this gives (7).

Dimitrov's house bound gives a conjugate of modulus at least \(2^{1/(4d)}\). For \(k\ge4d\) the final changed site strictly dominates the sum of all earlier changed sites at that embedding. Thus \(c_n(\alpha^k)=|S_n(\alpha^k)|^{-1}=2^{-n}\). In particular if \(A_d=p^{o(1)}\), then uniformly in \(4d\le k\le p^{\xi}\),
\[
                |S_n(x^k)|\ge p^{1-2\xi-o(1)}.                            \tag{8}
\]
The lower exponent is \(1-o(1)\) throughout every prescribed subpolynomial range. This applies, for example, at all the run sources with \(2\ln Y_0-\ln Y_1\le B\ln n\) for fixed \(B\), with \(4d=O_B(\ln n)\). Indeed the projection theorem supplies a marked unit of degree \(O_B(\ln n)\) and bounded measure. Its ambiguity is \(\exp(Cn e^{-c q/(B\ln n)})<2\), so it preserves the source partition, and a cyclotomic source would preclude any increase. Here the projection theorem is applied with the **observed** parameter \(\kappa'=(2\ln Y_0-\ln Y_1)/\ln Y_0\), and its constants are absolute. The degreewise polynomial count gives \(A_d\le\exp(O_B(\ln n))\) for the bounded-measure catalogue. More generally the logarithm of the actual \(A_d\), divided by \(q\), is the additional loss in the exponent in (8). [Dimitrov, Theorem 1](https://annals.math.princeton.edu/articles/22975) · [Projection bounds at the observed deficit](how-the-first-projection-controls-the-degree-at-every-prime.md)

There is also a native identity at *every* power that stays below another fixed threshold. Let \(\delta_0,\delta_1<1/3\) be positive, let \(\xi>0\) with \(\delta_0+\delta_1+2\xi<1\), and use the complete source and target support catalogues at the indicated thresholds. The total dyadic exception count is at most \(X^{\max(3\delta_0,3\delta_1,\delta_0+\delta_1+2\xi)+o(1)}\). If the source has a nontorsion label, \(|S_n(x)|\le p^{\delta_0}\), \(1\le k\le p^\xi\) and \(|S_n(x^k)|\le p^{\delta_1}\), the full partition at \(x^k\) is exactly that of \(\alpha^k\), using the **same** \(\alpha\) for all such powers. Indeed the above resultant bound for \(P,Q(T^k)\) summed over both catalogues and over \(k\) up to \((2X)^\xi\) gives the last exceptional exponent. Native support now gives \(H_k=\ln M(\alpha^k)\le\delta_1\ln2/0.44\), since \(\delta_1<1/3<0.44\). Writing \(d_k=[\mathbb Q(\alpha^k):\mathbb Q]\), one has
\[
         k=\frac{d H_k}{d_k H}\le \frac{\delta_1 d\ln2}{0.44 d_k H},
                  \qquad k\le\frac{4\delta_1}{0.44}\,d.                  \tag{9}
\]
The second bound uses \(H_k\ge k\ln2/(4d)\) directly. Thus every later power through \(p^\xi\) above the explicit cap has support greater than \(p^{\delta_1}\). This conclusion only exempts the cyclotomic sources; on the good primes they are identifiable by the source catalogue.
