# Euler's pentagonal pattern at both ends of a first binary reunion

Fix a Salem number \(1<\beta<\sqrt2\), and set \(H=\ln\beta\), \(\eta=e^{-H}\), and \(\delta=1-\eta\). Read a signed word from exponent zero up, after its first digit has been normalized to \(+1\). Its digits specify the difference of two ordinary binary words. Let \(B_E(\beta)\) be the greatest width through which a finite signed return at \(\beta\) can agree with the coefficients of Euler's series
\[
 E(z)=\prod_{j\ge1}(1-z^j)
     =\sum_{k\in\mathbb Z}(-1)^k z^{k(3k-1)/2}
     =1-z-z^2+z^5+z^7-z^{12}-z^{15}+\cdots .
\]
Agreement includes the specified zero digits. Along any sequence of Salem numbers with \(H\to0\),
\[
 B_E(\beta)=\frac{\pi^2}{6H^2}
         +\frac{\ln(1/(2\pi H))}{2H}+O(1).                       \tag{1}
\]
For each fixed Salem source in the indicated range, the same maximum is attained **at both ends of a first reunion at every sufficiently large prescribed width**, normalizing each end by its own sign. In particular it is attained at the bit length \(n=\lceil\log_2p\rceil\) on every sufficiently large prime cycle where the minimal polynomial has a root, at every such root. In fact all modular returns at this width and marked root obey the same upper cutoff. The required prime and width thresholds may depend on the source.

## The cutoff to within a bounded number of sites

Write \(U_b\) for the first \(b\) coefficients of \(E\). The [signed completion theorem](which-signed-prefixes-complete-to-a-return-at-one-salem-number.md) gives the exact test \(|U_b(\eta)|<\eta^b/\delta\). All passing widths form an initial interval since a completing word for one width also completes its prefixes, allowing terminal zero padding. Write
\[
 t_H=\frac1H\ln\frac1{\delta E(e^{-H})},\qquad A=\pi^2/6.
\]
The eta transformation gives
\[
 E(e^{-H})=\sqrt{2\pi/H}\,
          e^{-A/H+H/24} E(e^{-4\pi^2/H}).
\]
In particular \(t_H=A/H^2+\ln(1/(2\pi H))/(2H)+O(1)\). [Euler's identity and the modular transformation](https://dlmf.nist.gov/27.14)

Uniformly for \(A/(2H^2)\le b\le 2A/H^2\), the tail satisfies
\[
             |E(\eta)-U_b(\eta)|\le K e^{-bH}
\]
for an absolute \(K\). Indeed the two increasing pentagonal sequences interlace. Around the \(k\)th pair the successive gaps are \(k\) and \(2k+1\). Beyond \(b\) each gap is therefore at least \(c/H\), and the absolute tail is bounded by a geometric series. Consequently \(e^{bH}|U_b(\eta)|\) differs from \(e^{bH}E(\eta)\) by at most \(K\). At \(b=t_H\) the latter expression equals \(1/\delta\). At a fixed number \(L\) of sites on either side, the change has magnitude \(|e^{\pm LH}-1|/\delta\to L\). Choosing \(L>K+2\) gives a passing integer width below and a failing integer width above \(t_H\), both within \(L+1\) sites. Monotonicity proves (1). The pattern contains \(2\pi/(3H)+o(1/H)\) nonzero digits at this cutoff.

## Prescribing the first-reunion time

Call a signed word a first return if its nonzero initial digit is followed by no zero partial sum through any proper prefix, and its full value at \(\beta\) is zero. Its degree is its last occupied position. The following construction works at any real \(\beta>1\) admitting a first return \(V\) with first two digits \(1,0\). Write \(k=\deg V\ge2\).

Given first returns \(A,D\) of degrees \(m,l\), put
\[
                     A+\epsilon T^m D ,
\]
choosing the sign \(\epsilon\) to cancel the two digits at the shared position. The coefficients remain signed, the degree is \(m+l\), and the result is a first return. Before the shared position the partial sums are those of \(A\). From that position onward they are the scaled partial sums of \(D\).

There is also an attachment \(A+\epsilon T^{m-1}V\) of degree \(m+k-1\), for \(m\ge2\). Choose the sign to keep the coefficient at \(m-1\) in the signed alphabet. The second digit of \(V\) is zero, so the coefficient at \(m\) is admissible. The only new partial sum requiring inspection is the one through position \(m-1\). It equals
\[
              \beta^{m-1}(\epsilon V(0)-a_m\beta)\ne0,
\]
where \(a_m=\pm1\). All earlier partial sums are unchanged and all later ones are scaled partial sums of \(V\). Thus copies of \(V\) can increase the degree by either \(k\) or \(k-1\). These consecutive integers generate all sufficiently large integers under addition.

For the Salem source here, the prefix \(1,0\) passes the completion test because \(1<\eta^2/(1-\eta)\). Cutting its completion at the earliest return supplies \(V\). More generally take two normalized prescribed initial patterns which pass the completion test and have no vanishing nonempty prefix, including the entire prescribed pattern. Complete each and truncate at the first return. Reverse the second word to get the desired terminal pattern. Reversal preserves first returns at this source because \(\beta^{-1}\) is a conjugate of \(\beta\) and a vanishing full sum splits into two vanishing pieces exactly when either piece vanishes. Each prescribed pattern ends strictly before its completion ends. Make one single-position attachment of \(V\) to the initial word to put the subsequent overlaps beyond its protected positions. Use any sequence of the two attachments and finish by a single-position attachment of the desired terminal word. Its protected terminal digits avoid that overlap. This proves the assertion for every sufficiently large exact width, up to the independent choice of end signs.

Every nonempty Euler prefix is nonzero at every real \(\beta>1\). Set \(a_i=i(3i-1)/2\), \(c_i=i(3i+1)/2\), and \(c_0=0\). The prefix through \(a_k\) has value
\[
         \sum_{i=1}^{k}(-1)^i(\beta^{a_i}-\beta^{c_{i-1}}).
\]
The positive magnitudes strictly increase, since \(a_i-c_{i-1}=2i-1\). This sum has sign \((-1)^k\), and adding the term at \(c_k\) keeps that sign. The intervening zero digits preserve the value. The attachment argument therefore applies at the maximal Euler cutoff for every source in the stated range. The strengthened [prescribed-end theorem](which-signed-prefixes-complete-to-a-return-at-one-salem-number.md) also allows prescribing both signs in advance and requiring a simple zero at \(\beta\).

Finally every nonvanishing proper partial sum \(Q(\beta)\) of one of these words of width \(n\) has
\[
         0<|N_{\mathbb Q(\beta)/\mathbb Q}(Q(\beta))|
                       \le C_\beta\beta^n n^{\deg\beta-2}.
\]
The two real places supply at most \(C_\beta\beta^n\) and each remaining conjugate contributes at most \(n\). At \(n=\lceil\log_2p\rceil\) this upper bound is below \(p\) eventually since \(\beta<2\). Every proper partial sum stays nonzero at every reducing root. The last sum reduces to zero, giving an actual first reunion of two binary walks. The same norm bound for the full word shows that every modular return at this width and marked root already vanishes at the algebraic source. Thus the upper cutoff transfers as well. The time needed to complete the pattern is source dependent, and (1) still allows \(H\to0\).

## The first-reunion probability with both ends fixed

For each fixed source, requiring the maximal normalized Euler pattern at both ends also preserves the exponential rate of the ordinary fair first-reunion probability. Write \(f_N\) for the unrestricted probability at exact width \(N\), and \(h_N\) for the probability with both normalized ends prescribed. There are constants \(s\ge0\), \(a>0\) depending on the source such that for all \(N\ge2\)
\[
                    h_{N+s}\ge a f_N,\qquad h_N\le f_N.
\]
Indeed take fixed first returns \(A,D\) carrying the protected initial and final patterns as above. Normalize each middle first return to constant \(+1\), and attach it between \(A\) and \(D\) by two single-position overlaps. Its degree increases by \(s=\deg A+\deg D\). The input is recovered from its interior digits and its constant digit, since its leading digit is uniquely determined by returning at \(\beta\). For \(N\ge2\) its two end digits are distinct positions. Each overlap replaces two nonzero digits by a zero digit, which multiplies the product of their fair difference weights by eight. The costs of the fixed words and of normalizing the input are fixed positive constants. This proves the inequalities, also when a given input width has no return.

It follows that \(\lim_N -N^{-1}\ln h_N=\lim_N -N^{-1}\ln f_N\), since the unrestricted limit exists at the reciprocal source. At \(N=\lceil\log_2p\rceil\) the same equality of exponential rates holds along its reducing primes by the norm estimate. On any hypothetical sequence of Salem numbers tending to one, these rates would tend to zero, even though the prescribed pattern at each end has the maximal length (1). The limit is taken first in width for each fixed source. [First-return exponent and its comparison with the ordinary collision exponent](the-first-return-rate-at-the-original-reciprocal-unit.md)

## A sharp order among zero-free analytic patterns

Let \(F(z)=\sum_{j\ge0}f_j z^j\) have signed coefficients, \(|f_0|=1\), and no zeros in the open unit disk. Suppose a signed return agrees with \(F\) on its first \(b\) sites. Then
\[
                 |F(\eta)|\le 2\eta^b/\delta .
\]
On the disk \(|z-1/4|<3/4\), the function \((1-z)^2F(z)/6\) is bounded by one, is zero-free, and has absolute value \(1/6\) at zero. Harnack's inequality at \(\eta\), as in the [prefix zero estimate](which-zeros-of-a-signed-return-are-visible-in-every-long-prefix.md), bounds minus the logarithm of its absolute value by \(C/\delta\). Combining the inequalities gives \(b\le C'/\delta^2\). This upper bound holds even when the pattern is chosen separately for each return. Euler's infinite product has no interior zeros. Formula (1) therefore attains the optimal order \(H^{-2}\) among this entire class. The optimal leading constant across all templates is undetermined.

## The degree-ten example

For Lehmer's Salem number the exact cutoff is **62 sites**. Its reciprocal is the unique root in \((0,1)\) of \(T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1\). The polynomial is positive at \(l=85013713092704/10^{14}\) and negative at \(u=85013713092705/10^{14}\). At widths 62 and 63 the prescribed polynomial is the same. Its exponents with positive coefficients are \(0,5,7,22,26,51,57\), and those with negative coefficients are \(1,2,12,15,35,40\). For a rational interval certificate, evaluate its positive terms at \(l\) and its negative terms at \(u\) to obtain a lower bound \(L\), and interchange the endpoints for an upper bound \(U\). For each width \(b\), the ratio in the completion test lies between \((1-u)L/u^b\) and \((1-l)U/l^b\). Both endpoints lie in \((0.9317,0.9319)\) at width 62 and in \((1.0959,1.0962)\) at width 63. Thus 62 passes and 63 fails with strict rational margins.

A 94-site witness is the signed polynomial \(W\) with positive sites
\[
             0,5,7,22,26,51,57,82,89,93
\]
and negative sites
\[
           1,2,12,15,35,40,\quad 62\text{ through }74,\quad
                  76,77,78,79,81,84,91.
\]
All other digits are zero. For a two-ended witness use \(W(T)-T^{186}W(1/T)\). It has 187 sites, a simple zero at the Salem number, and the normalized Euler prefix of 62 sites at each end. One explicit prime cycle is given by
\[
\begin{aligned}
 p&=98079714615416886934934209737619787751599303819750539513,\\
 x&=36710413295948186025629139187607436591559076293923491286 .
\end{aligned}
\]
Here \(\lceil\log_2p\rceil=187\), and \(x\) has multiplicative order \((p-1)/6\). Summing the successive signed powers modulo \(p\) gives zero only at step 187. The norm estimate for every signed word of this width is at most \(42(6/5)^{187}187^8<p\), since \(7/6<\beta<6/5\). It follows that even on this explicit prime cycle an Euler head of 63 sites is impossible at this multiplier.

## Angular restriction at any contracting conjugate

The same modular form constrains the other algebraic sources at which the Euler head can occur. Let \(\zeta=e^{-t+2\pi i\theta}\) be any root in the open disk of a signed return having the first \(b\) Euler digits. Put \(y=t/(2\pi)\) and \(\tau=\theta+iy\). For \(0<t\le1\) and an absolute constant \(C\), if \(bt\ge C\ln(2/t)\), there are coprime integers \(a,c\), with \(c\ge1\), satisfying
\[
            (c\theta-a)^2+c^2y^2\le C/b .
\]
In particular \(c\ll1/(t\sqrt b)\). To prove it, move \(\tau\) to the standard modular fundamental domain, at height \(Y=y/|c\tau-a|^2\ge\sqrt3/2\). The eta transformation and its product there give
\[
             |E(\zeta)|\asymp e^{t/24}(Y/y)^{1/4}e^{-\pi Y/12}.
\]
The implied constants are absolute since the product at height at least \(\sqrt3/2\) is bounded above and below. Also \(|E(\zeta)|\le2e^{-bt}/(1-e^{-t})\) by the shared digits. Taking logarithms gives \(Y\gg bt\) under the stated hypothesis. Here \(c\ne0\) since \(y<\sqrt3/2\). Inserting the formula for \(Y\) gives the inequality. Only the existence of a return with this particular pattern enters the argument. [Dedekind eta transformation](https://dlmf.nist.gov/27.14.E14)

The angular constant is sharp for arbitrary signed returns. More precisely, since \(Y\ge y\), the product bound gives \(Y\ge(12/\pi)(bt-\ln(C/t))\). If \(bt/\ln(2/t)\to\infty\), then
\[
                     b|c\tau-a|^2\le 1/24+o(1).
\]
For an unconditional attaining sequence set \(W_b(T)=U_b(T)-\sum_{j=b}^{2b-1}T^j\). At \(t=(1\pm\varepsilon)\sqrt{A/b}\), \(0<\varepsilon<1\) fixed, the omitted pentagonal tail at \(e^{-t}\) is \(O_\varepsilon(e^{-bt})\) by its spacing. The subtracted consecutive block is asymptotic to \(e^{-bt}/t\). In the eta transformation the exponent of \(E(e^{-t})\) is \(-A/t+O(\ln(1/t))\). Hence \(W_b(e^{-t})\) is negative at the smaller \(t\) and positive at the larger one. Taking the zero nearest \(\sqrt{A/b}\) gives a real contracting algebraic unit with \(t_b\sqrt b\to\sqrt A\). Its nearest cusp uses \(a=0,c=1\) and satisfies \(b(t_b/(2\pi))^2\to1/24\). This proves sharpness without any assumption that Salem numbers approach one. The argument bounds one real conjugate and leaves the Mahler measure of its irreducible factor undetermined.
