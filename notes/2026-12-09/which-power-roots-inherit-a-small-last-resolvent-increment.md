# Which power roots inherit a small last resolvent increment?

Use the weight \(f(t)=(1+2\sin^2(\pi t))^{-1}\), the mass \(Z_n\) of a zero sum of independent bilateral geometric digits, and the last increment \(u_n=-\ln(Z_n/Z_{n-1})\). Write \(c=1/\sqrt3\), \(\alpha=2-\sqrt3\), so the digit law is \(c\alpha^{|j|}\) and \(0\le u_n\le -\ln c\) for algebraic multipliers and their prime reductions. Logarithms are natural. The natural prime width is \(n=\lceil\log_2p\rceil\). [Definitions and the all-prime inverse](a-monotone-resolvent-test-for-the-last-power-in-the-prime-cycle.md)

## A measured shorter width and all its power roots

At every odd prime, if \(y^r=\pm x^{\pm1}\), then
\[
                    u_n(y)\le u_{\lceil n/r\rceil}(x).                 \tag{1}
\]
Retain the last site and its predecessors in the same residue class modulo \(r\). Removing the other sites increases the last increment by the cosine correlation inequality. Dilation normalizes the first power on the retained lane. Evenness of \(f\) removes alternate signs, and reversing all sites shows \(Z_j(x^{-1})=Z_j(x)\) at both widths. This proves (1) without an assumption on the order or on the existence of other roots. In particular a single observation \(u_m(x)\le v\), \(m\ge2\), certifies every available preimage with \(1\le r\le (n-1)/(m-1)\), since the increments decrease.

Fix a nontorsion algebraic unit \(\beta\) with minimal polynomial \(P\). The same bound applies at all its reducing primes with \(u_m(\beta)\) on the right, since taking an additive quotient decreases increments. If \(P(T^r)\) is irreducible, then at every native radical \(\gamma^r=\beta\) the \(r\) residue lanes are independent over \(\mathbb Q(\beta)\). Their zero probabilities multiply and only the final lane length changes. Thus \(u_n(\gamma)=u_{\lceil n/r\rceil}(\beta)\) exactly. More generally, for fixed \(P\) every irreducible factor \(G\mid P(T^r)\) is itself \(P_\xi(T^g)\) irreducible, with \(g\mid r\) and \(\xi^{r/g}\) conjugate to \(\beta\). All the possible \(\xi\) lie in a finite list depending on \(P\). The same formula therefore holds with \(g,\xi\) at every such factor. [Quotient comparison](the-last-resolvent-increment-at-a-cyclotomic-factor.md#pinning-a-quotient) · [Full relative degree at each factor](where-radicals-of-one-unit-first-hit-the-prescribed-half.md#the-transition-at-every-irreducible-factor)

Put \(a=1-\log_2\sqrt3>0\). For every fixed \(A>0\) and \(0<s<a\), outside at most \(X^{1-a+s+o(1)}\) primes in \(X<p\le2X\), the preceding native formula differs from the actual \(u_n(y)\) by \(O(p^{-s})\), simultaneously for all \(r\le(\ln X)^A\), all factors and all their prime roots. Indeed for either width \(N=n-1,n\) take an untruncated bilateral geometric tape \(W\). If its value at a root of \(G\) is nonzero, its absolute norm is at most
\[
       (1+\|W\|_1)^{\deg G} M(G)^{N-1}.
\]
Each distinct shared field root of \(W,G\) costs another factor \(p\) by the nullity of the multiplication matrix in the integral power basis. If \(G\mid W\) all these collisions already occur natively. The expected log of the coefficient factor is \(O(\deg G\ln(2N))\) by Jensen. The sum of the excess return probabilities over the dyad, the at most two widths \(n\), all labels and all marks is polynomial in \(\ln X\), since \(M(G)\le M(P)\). The zero tape gives \(Z_N\ge c^N\) in both models. Markov's inequality at excess \(c^n X^{-s}\) proves the claim for both log masses.

For a real threshold \(v\) define \(j_v=\min\{j\ge1:u_j(\beta)\le v\}\). Set \(l_v=0\) for an empty set and otherwise \(l_v=1/\max(1,j_v-1)\). Among distinct reductions of the irreducible compositions \(P(T^r)\), \(1\le r\le n\), let \(J_p(v)\) count those satisfying \(u_n(y)\le v\) and \(\operatorname{ord}_p(y)>\sqrt p\). Over uniform primes of bit length \(n\),
\[
 \frac{J_p(v)}n\ \longrightarrow\ l_v V_P\quad\text{in law and in all fixed positive integer moments},
 \qquad \lim_{n\to\infty}\frac{\mathbb E J_p(v)}n=l_v a(P).           \tag{2}
\]
Here \(a(P)\) is the density of the admissible exponents and the fixed-source Kummer random variable \(V_P\) has mean \(a(P)\). Indeed the archived measure giving mass \(1/n\) to each root at its normalized exponent \(r/n\) converges to \(V_P\,dt\), with all interval moments. Distinct compositions have disjoint root sets outside polynomially many dyadic primes by their resultants. Fixed-seed low orders affect a vanishing fraction of primes, with uniform integrability from the archived moment bounds. If \(2\le j_v<\infty\), every \(r\le(n-1)/(j_v-1)\) passes even at equality, by (1) and quotient comparison. Every remaining \(r\) fails off the above exceptional primes since \(u_{j_v-1}(\beta)>v\) has a fixed margin. For \(j_v=1\) all pass. If \(j_v=\infty\), restrict first to \(r/n\ge\epsilon\), testing finitely many strictly failing widths, then take \(\epsilon\downarrow0\). Thus (2) includes the threshold atoms. [Prime law and uniform moments for all intervals](the-mean-number-of-full-width-multipliers-from-one-algebraic-unit.md#the-distribution-over-radical-degrees)

For \(v>g(P)=\lim_j u_j(\beta)\), count now every actual high-order root with \(u_n(y)\le v\) of every \(P(T^r)\) through \(r\le n\), allowing reducible compositions. Dividing by \(n\) gives \(Y_p\). Its upper and lower limiting dyadic tail probabilities have the same asymptotic
\[
          -\ln\Pr(Y_p>T)\ \sim\ (2/\ln2)\ln T\,\ln\ln T,
              \qquad T\to\infty,                                       \tag{3}
\]
where either the prime liminf or prime limsup is taken before \(T\to\infty\). By (1) the qualifying family lies between the entire preimage sets through \(r\le l_v n/2\) and \(r\le n\). Both have the stated tail by the fixed-seed prime theorem. In particular, if Lehmer fails then every fixed positive threshold has more than \(A n\) passing marks of order \(>\sqrt p\) at a positive proportion of primes in every sufficiently large dyad, for every fixed \(A\), using a fixed seed with \(g(P)\le\ln M(P)<v\). Equation (3) controls the family coming from that chosen seed. [Sharp dyadic tail for short power preimages](the-sharp-prime-tail-for-all-short-power-preimages-of-a-fixed-unit.md)

## Large measure gives an increment close to its maximum at every width

For every nonzero algebraic number \(z\) with \(H=\ln M(z)\) sufficiently large,
\[
  0\le\ln\sqrt3-u_j(z)\le C\exp[-c_0 e^{H/2}]\qquad(j\ge1).            \tag{4}
\]
For an algebraic unit the exponent \(e^{H/2}\) improves to \(e^H\). All constants are absolute.

Write the bilateral digit as a difference of two independent nonnegative geometric digits of parameter \(\alpha\). Their residues modulo \(M\) are independent of the respective quotients. Omitting those quotients can only increase the zero atom, since the law being convolved is symmetric with its maximum at zero (it is an autocorrelation). The difference of the two residues has weights \(b_i\), \(|i|<M\), satisfying
\[
       b_i\le b_0\alpha^{|i|},\qquad b_0=c(1+\alpha^M)/(1-\alpha^M).
\]
This follows by summing the finite geometric product at each difference. If the positive leading coefficient of the primitive polynomial of \(z\) is at least \(e^{H/2}\), take \(M\) equal to that coefficient. All positive residue words are distinct because the leading coefficient of a nonzero difference has smaller magnitude. Thus the truncated zero probability is \(b_0^N\) at every width \(N\).

Otherwise the product of the moduli of the exterior roots is at least \(e^{H/2}\), and it equals \(e^H\) for a unit. Use their reciprocals as the contracting roots for \(z^{-1}\). The cyclic real companion, normalized by its controllability Gramian, has \(AA^{\mathsf T}=I-(1-a^2)vv^{\mathsf T}\) with \(v\) a unit cyclic vector and \(a=|\det A|\) the reciprocal product. Every polynomial relation at \(z^{-1}\) gives the corresponding vector relation at \(A,v\). Reversal preserves zero probabilities. [Construction of the normalized companion](../../solved-conjectures/research/lehmer-mahler-measure/binary-entropy-at-small-mahler-measure.md#stable-companion-and-entropy)

Take \(t=\sqrt a\), \(M=\lfloor\varepsilon/a\rfloor\) for small absolute \(\varepsilon>0\), and \(\delta^2=1-a^2\). Apply \(y\mapsto Ay+itv\) with masses \(b_i\) to a standard Gaussian. In the scalar coordinate \(x=\langle y,v\rangle\), the density ratio to the original Gaussian is
\[
 a^{-1}\sum_i b_i\exp\!\left(\frac{i^2t^2}{2\delta^2}
        -\frac{\delta^2}{2a^2}(x-it/\delta^2)^2\right).
\]
The first exponential factor absorbs at most \(\alpha^{-|i|}\), since \(a|i|\le\varepsilon\). The remaining periodized Gaussian is bounded uniformly by \(1+C e^{-c_1/a}\). In fact after keeping a nearest center, the two subsequent tails have distances at least \((k+1/2)t/\delta^2\) for \(k\ge0\). Positivity iterates the density bound \(a^{-1}b_0(1+C e^{-c_1/a})\). At its center, each endpoint atom contributes its mass times the height of the Gaussian compressed by \(A^N\), which is \(a^{-N}\) times the original peak. Thus every width-\(N\) return probability is at most \([c(1+C e^{-c_2/a})]^N\), using \(\alpha^M=O(e^{-c_2/a})\). The monotone native increments dominate the limiting mean of \(-\ln Z_N\) per site. For nonunits one can prove their monotonicity on the free abelian group generated by each finite window, with the two end deletions equivalent by dilation. This completes (4).

## All bounded-degree rational transforms of an observed slow mark

Fix a degree bound \(B\ge1\) and \(\kappa>0\). There are constants \(v_0,\tau,s,c_B>0\) such that on a density-one set of primes the following holds simultaneously. Suppose \(\varphi(\operatorname{ord}_p x)\ge\kappa\ln p\) and \(u_n(x)=v\le v_0\). Choose any marked irreducible factor \(P\) supplied by the inverse (2) in the first reference and put \(d=\deg P\). For every nonconstant rational function \(R=U/V\) over \(\mathbb Q\) of degree at most \(B\), with coprime numerator and denominator represented by integer coefficients of magnitude at most \(p^\tau\), the following holds whenever \(U(x)V(x)\ne0\). If \(R\) is not a signed monomial, then
\[
           0\le \ln\sqrt3-u_n(R(x))
             \le C_B\exp[-c_B\exp(c_B d)]+O(p^{-s}).                  \tag{5}
\]
The transformed point has no order requirement. The bound applies to marks selected after seeing the prime. Along \(v\to0\), the degrees tend to infinity by bounded-degree finiteness. For scalar monomials \(R=bT^j\) with \(b\in\mathbb Q^\times\setminus\{\pm1\}\), the same claim uses the separate height argument below.

Here is the one-variable form of the bounded-degree graph argument. For a nontorsion unit \(\xi\) with \(H(\xi)\) sufficiently small and every nonmonomial rational map \(R\) of degree at most \(B\), one has \(h(R(\xi))\ge c_B>0\), where \(h\) is absolute logarithmic height. Otherwise take a sequence with \(H(\xi)\to0\), \(d\to\infty\) and \(h(R(\xi))\to0\). For each fixed \((i,j)\ne(0,0)\), the rational function \(T^iR(T)^j\) is nonconstant with bounded degree. The field degree of its value is at least \(d/\deg(T^iR(T)^j)\), by clearing its denominator. That value has height tending to zero. Bilu equidistribution at every such character gives Haar measure as the joint limit of conjugate arguments of \((\xi,R(\xi))\), with moduli tending in probability to one. Normalize the coefficient vector of \(U-YV\) to Euclidean norm one. Some subsequence converges to a nonzero graph polynomial, which must vanish on the support of the limiting measure by the graph identities. Its squared integral on the two-torus is one by character orthogonality, a contradiction. For a scalar monomial \(bT^j\) with \(b\ne\pm1\), \(h(b\xi^j)\ge\ln 2-Bh(\xi)\) by the height triangle inequality. In both cases \([\mathbb Q(R(\xi)):\mathbb Q]\ge d/B\), so \(H(R(\xi))\gg_B d\) and (4) gives the native part of (5). [Graph argument for several conjugates](which-rational-functions-of-a-slow-conjugate-tuple-can-remain-slow.md#heights-on-graphs-of-varying-rational-functions) · [Bilu's small-points theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

For the field transfer, the inverse gives a common dyadic catalogue of size \(\le\exp(C_\kappa[1+n v_0^2])\). For each member \(P\) with root \(\xi\) and each coefficient pair bounded by \((2X)^\tau\), clear the denominator in the geometric tape as \(V(\xi)^{N-1}W(R(\xi))\). When it is nonzero, its absolute norm in \(\mathbb Q(\xi)\) has logarithm at most
\[
 d\ln(1+\|W\|_1)+(N-1)\big[d\ln((B+1)(2X)^\tau)+B\ln M(P)\big].
\]
As in the radical estimate, charge every distinct marked input to its own factor \(p\), then average the untruncated tape. There are at most \(X^{(2B+2)\tau+o(1)}\) maps and the expected cost per test is polynomial in \(\ln X\). Take \(v_0\) small enough for the native height bound and \(C'_\kappa v_0^2+(2B+2)\tau+s<a\). The exceptional dyadic prime count is at most
\[
        X^{1-a+C'_\kappa v_0^2+(2B+2)\tau+s+o(1)}.                    \tag{6}
\]
At both widths the native and field log masses then differ by \(O(p^{-s})\) simultaneously. This proves (5). The signed power roots in (1) can give arbitrarily large linear packets, while (5) rules out replicating a sufficiently small increment with any other rational map in the stated degree and coefficient range.

## Fewer exceptional primes for a pair of small increments

There are constants \(v_B>0\) and \(D_B\) such that for \(0<v\le v_B\) the following holds **at all multiplicative orders**. Outside at most
\[
       X^{(2B+2)\tau+O_B(v^2)+o(1)}                                   \tag{7}
\]
primes of the dyad, if \(u_n(x),u_n(R(x))\le v\) for a transform as in (5) other than a signed monomial, then both marks have orders at most \(D_B\). The coefficient exponent \(\tau\ge0\) is fixed. For any prescribed smaller list of maps, replace its contribution \(X^{(2B+2)\tau}\) by the size of that list, up to \(X^{o(1)}\), when its coefficients have polynomial height in \(X\).

Indeed the all-order inverse has the same degree and measure bounds before excluding cyclotomic factors. Adding the cyclotomic labels of degrees \(\le Cnv\) costs at most polynomially many labels. For each ordered pair \(P,Q\) on this list and each map, multiply the nonzero algebraic integers \(U(a)-bV(a)\) over root pairs \(P(a)=Q(b)=0\), omitting zero factors. The product is a nonzero rational integer by Galois invariance and integrality. Its log modulus is at most
\[
      (\deg P)(\deg Q)\ln[2(B+1)(2X)^\tau]
          + B(\deg Q)H(P)+(\deg P)H(Q).
\]
This upper bound remains valid when zero factors are omitted, by using the individual majorants, all at least one. Counting its dyadic prime divisors and summing over the squared catalogue proves (7). At a remaining prime lift both residue roots at the same place in a splitting field. Their congruence gives \(b=R(a)\) there in characteristic zero, since \(V(x)\ne0\) ensures \(V(a)\ne0\).

The graph proof above also works when the input is torsion of increasing degree. More precisely there are constants \(d_B,e_B>0\) such that \(d=\deg a\ge d_B\) and \(H(a)\le e_B\) imply \(h(R(a))\ge c_B\) for these maps. Failure would give a sequence with \(d\to\infty\), \(H(a)\to0\), and \(h(R(a))\to0\), exactly the contradiction used in (5). A non-signed scalar monomial satisfies the direct triangle bound there. Take \(v_B\) sufficiently small to exclude this height at the output. The input degree is then bounded, and \(\deg b\le\deg a\). By finiteness at bounded degree and measure, further reducing \(v_B\) makes both marked units roots of unity, of bounded orders. This proves the claim. In particular the conclusion \(u_n(R(x))\to\ln\sqrt3\) in (5) extends to every sequence of observed \(v\to0\) and \(\operatorname{ord}_p x\to\infty\) on its density-one set, after adding the cyclotomic labels to that sieve: every possible input degree then tends to infinity. [All-order inverse and the affine pair exclusion](which-integer-shifts-of-a-slow-resolvent-multiplier-can-also-be-slow.md)
