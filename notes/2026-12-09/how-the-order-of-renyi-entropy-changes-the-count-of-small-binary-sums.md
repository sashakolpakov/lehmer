# How the order of Rényi entropy changes the count of small binary sums

Let \(n=\lceil\log_2p\rceil\), and let \(Y_x=\sum_{i<n}\epsilon_i x^i\) use independent fair bits at \(x\in\mathbb F_p^\times\). Write \(H_a\) for Rényi entropy in nats, including \(H_0=\ln|\operatorname{supp}|\), Shannon entropy at one and minus log largest atom at infinity. Choose any \(\eta=\eta_n\to0\) such that
\[
 L=\frac{n\eta}{\ln(1/\eta)}\longrightarrow\infty.
\]
Allow \(a=a_n\in[0,\infty]\) to vary. Suppose \(\ln^+(1/a)/\ln(1/\eta)\to\gamma\in[0,\infty]\), interpreting the numerator as infinity at zero and zero at infinity. Put \(\beta=(1+\min(\gamma,1))/2\) and \(A=\zeta(2)\zeta(3)/\zeta(6)\). Count the marks
\[
 J_p=\#\{x:H_a(Y_x)\le n\eta,\quad
                \operatorname{ord}_p x\le(1-\sqrt\eta)\ln(p)/\eta\}.
\]
Uniform prime means and maxima within **each bit length** satisfy
\[
 \mathbb E_p J_p\sim\frac{A}{\beta}L,\qquad
 \max_p J_p\sim\frac{A}{2\beta^2}L^2.                                  \tag{1}
\]
For \(\eta=o((\ln\ln n/\ln n)^3)\), both counts include **all multipliers at every prime**, with the order condition removed. A sufficiently small constant times this scale suffices. For general \(\eta\) every additional passing mark has a marked nontorsion unit: a cyclotomic marked factor already forces order \(O(n\eta)\). In particular the actual orders have a gap between \(C n\eta\) and \((1-\sqrt\eta)\ln(p)/\eta\) at every prime. The result also holds with a strict entropy test.

For ordinary support the two constants are \(A,A/2\). At every fixed positive Rényi order, including Shannon, collision and min-entropy, they are \(2A,2A\). The coefficient for the logarithm of support already holds for varying positive order with \(\ln(1/a)\ge(1-o(1))\ln(1/\eta)\). More precisely the arithmetic comparison is
\[
 B_p=\sum_{\substack{t\mid p-1\\\varphi(t)\le L/\beta}}\varphi(t),
 \qquad
 \sup_p|J_p-B_p|=o(L^2),\qquad \mathbb E_p|J_p-B_p|=o(L).              \tag{2}
\]
The inverse-totient constant occurs in the last resolvent increment at scale \(n\eta\). Here \(L\) is smaller by a diverging logarithmic factor and the entropy order changes both leading constants. At polynomial support sizes an earlier all-prime result determines the possible fixed orders. [Polynomial-size ordinary support and exact low-order partitions](../../solved-conjectures/research/lehmer-mahler-measure/polynomial-growth-of-binary-power-sums-in-a-prime-cycle.md) [Increment comparison and prime-count estimates](the-sharp-mean-and-maximum-number-of-small-resolvent-increments.md) · [Sharp fair entropy in linear multiplicative orders at longer widths](the-sharp-entropy-profile-for-linear-orders-in-prime-binary-walks.md)

## Reducing the order at every prime

Let \(u=H_\infty(Y_x)/n\). For small \(u\), the moving-parameter inverse supplies a marked irreducible unit polynomial of degree \(d=O(nu)\). The log of the maximum number of distinct native endpoints over a single prime endpoint is at most \(C n\exp(-c/u)\). This construction works at all orders; the order screen in its nontorsion version enters only to exclude a cyclotomic factor. Consequently at any entropy order the native and measured entropies differ by at most that logarithmic fiber bound. To see this directly, for any nonempty fiber of at most \(M\) atoms use the power mean inequality between the sum of their \(a\)-powers and the \(a\)-power of their sum, gaining at most \(M^{|1-a|}\). The endpoint cases and Shannon's chain rule give the same \(\ln M\) loss. [Every-order moving inverse and projection bound](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

For a marked nontorsion factor \(P\), with \(h=\ln M(P)\), the original native min-entropy bound gives \(h=O(u)\). The sharper native fair min-entropy estimate at small \(h\) gives \(nu+Cn e^{-c/u}\ge nh(1-Ce^{-c/h})\), hence \(h\le u+Ce^{-c'/u}\), with absolute constants. If \(t=\operatorname{ord}_p x\), the nonzero norm of \(\alpha^t-1\) at a root of \(P\) has log between \(\ln p\) and \(th+d\ln2\). At \(u\le\eta\) this rules out a nontorsion mark throughout the stated order screen. Below the given Dobrowolski scale the degree and height bounds rule it out at every order. [Fair largest-atom bound (5)](../../solved-conjectures/research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums) · [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

A cyclotomic marked factor must be \(\Phi_t\), since its index is at most twice the square of its degree and hence less than \(p\). The native min-entropy at a primitive \(t\)-th root is \(\gg\min(n,t)\): keep an initial window of length a sufficiently small constant times \(\min(n,t)\) and condition on all remaining digits. The finite high-order root-of-unity prefix estimate applies, with bounded lengths covered by the first fair bit. The modular-to-native bound now gives \(t=O(n\eta)\) at every passing cyclotomic mark. In particular \(k=\lfloor n/t\rfloor\to\infty\) there. Keeping \(k\) copies of each of the first \(d=\varphi(t)\) powers yields independent binomials in independent integral basis directions. Convolution with the other digits can only increase each Rényi entropy. At every order their native entropy is at least \(\frac12 d\ln k-O(d)\) by the central binomial bound. This gives \(d\le C L\) for every counted order. [Finite cyclotomic prefix estimate](../../solved-conjectures/research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md)

## How many binomial levels count at order \(a\)?

Fix \(0<c<B<\infty\) and first take all orders \(cL\le t\le BL\). Each of the \(t\) residue lanes contributes at most \(k+2\) possible values, so \(u=O_{c,B}(\eta)\), uniformly in every prime and generator in this range. The native norm argument consequently forces a cyclotomic marked factor, and the entropy transfer error is \(o_{c,B}(n\eta)\) for all of them. Also \(\ln k=(1+o_{c,B}(1))\ln(1/\eta)\).

For an individual \(\operatorname{Bin}(k,1/2)\) variable its order-\(a\) entropy is at least \((\beta-o(1))\ln k\) uniformly over this compact order range. When \(\gamma=0\) the largest-atom bound suffices, and at \(a=0\) use its \(k+1\) possible values. If \(\gamma>0\) and \(a>0\), then \(a\to0\). For \(|j-k/2|\le k/4\), factorial bounds give
\[
 \Pr(\operatorname{Bin}(k,1/2)=j)\ge c_1 k^{-1/2}
             \exp[-C_1(j-k/2)^2/k].
\]
Sum the \(a\)-powers of these atoms over the central \(c_2\min(k,\sqrt{k/a})\) integers. After taking logarithms, the factors \(k^{-a/2}\) and the constant loss have total cost \(o(\ln k)\). The log of the number summed is \((\beta+o(1))\ln k\). This proves the lower bound, so the independent basis sites give
\[
            H_a(Y_x)\ge \varphi(t)(\beta-o(1))\ln k-o(n\eta).            \tag{3}
\]

For the opposite inequality fix \(s\mid t\). Split indices into the \(t/s\) residue classes modulo \(t/s\); each is a dilated binary word at a primitive \(s\)-th root of length at most \(s(k+1)\), followed by reduction. Independent sums have joint entropy equal to the sum of their Rényi entropies. Each lane's observable entropy is bounded above by its native value. At fixed \(s\), in the integral power basis of dimension \(d_s=\varphi(s)\) there are \(O_s(k^{d_s})\) possible native points. Each coordinate is the sum of \(O_s(k)\) independent bounded variables. Hoeffding and equivalence of the fixed-dimensional norms bound the atom at \(y\) by
\[
       C_s \exp[-c_s\|y-\mathbb EY\|^2/k].
\]
For \(0<a<1\), summing the \(a\)-powers gives at most \(C_s^{1+a}(1+k/a)^{d_s/2}\) with a possibly increased constant depending only on \(s\). If \(a\) does not tend to zero, or does so very slowly, use the lower order \(a'=\min(a,1/\sqrt{\ln k})\) for this upper bound. Combining it with the support upper, and using that \(\ln^+(1/a')/\ln k\) has the same limit as for \(a\), bounds the lane entropy by \((\beta+o_s(1))d_s\ln k\). At \(a=0\) use the support upper directly. Thus for \(\theta_s=\varphi(s)/s\),
\[
                  H_a(Y_x)\le(\beta+o_s(1))\,t\theta_s\ln k .            \tag{4}
\]
Both compact-range errors in (3)–(4) are uniform over primes and generators, and (4) uses no faithfulness of the modular map.

## The mean and maximum on the actual prime field

Take \(s\) to be the product of the primes at most \(Y\) dividing \(t\), first keeping \(Y\) fixed. Then \(s\) ranges over a finite set and \(0\le\theta_s-\theta_t\le\sum_{\ell\mid t,\,\ell>Y}1/\ell\), whose sum over \(t\le BL\) is \(O(BL\sum_{\ell>Y}\ell^{-2})\). Equations (3)–(4), followed by \(Y\to\infty\), show that the sum of the worst absolute errors in \(H_a(Y_x)/(n\eta)-\beta\varphi(t)/L\) is \(o(L)\) over the compact range. The worst is over all actual roots and primes of that order in the bit interval. Bateman's theorem \(\#\{t:\varphi(t)\le z\}\sim A z\) removes a relative-width strip around \(L/\beta\). Consequently only \(o_{c,B}(L)\) of these orders can disagree with the totient cutoff at any mark or prime of this bit length. [Bateman's inverse-totient asymptotic](https://matwbn.icm.edu.pl/ksiazki/aa/aa21/aa2115.pdf)

The small-order end \(t<cL\) costs at most \(cL\) orders. Above \(BL\) any discrepancy requires \(\varphi(t)\ll L\), which permits only \(O(L/B)\) orders there by the bounded mean square of \(t/\varphi(t)\) on dyads. The whole bit interval has therefore a deterministic list of \(o(L)\) orders that can disagree. Each has weight \(\varphi(t)=O(L)\), hence \(t=O(n^2)\). Siegel–Walfisz gives its expected generator count \(1+o(1)\) uniformly in that interval, proving (2). The same progression average gives the first part of (1). For the maximum the total possible weight is \(\sum_{\varphi(t)\le L/\beta}\varphi(t)\sim A L^2/(2\beta^2)\) by partial summation. For fixed \(B\), some prime in each bit interval is one modulo \(\operatorname{lcm}(1,\dots,\lfloor BL\rfloor)\), whose log is \(O(BL)=o(n)\). At that prime only \(O(L^2/B)\) of the total totient weight can be missing. This progression assertion, including the possible exceptional zero, is proved using the relative Thorner–Zaman estimate in the cited dyadic calculation. Let \(B\to\infty\) and use (2). [Dyadic order tails and prime progression estimate](the-sharp-mean-and-maximum-number-of-small-resolvent-increments.md#a-prime-attaining-the-worst-leading-constant-in-each-bit-length)

## A restriction on high-order marks from the observed seed

The order screen in (1)–(2) may be enlarged to \(2(1-\sqrt\eta)\ln(p)/\eta\). There is a stronger test for each individual nontorsion marked factor, also at a **fixed sufficiently small** \(\eta>0\). Write \(P(T)=P_0(T^g)\), where \(g\) is the gcd of the occupied positive exponents of \(P\). Then \(P_0\) is monic irreducible, of degree \(d_0=d/g\) and log measure \(h=\ln M(P)\). Set
\[
 s=\operatorname{ord}_p(x^g)=t/\gcd(t,g).
\]
For any divisor \(e\mid s\), write \(b\) for the number of distinct roots modulo \(p\) of \(P_0\) that have exact order \(s\). Then
\[
 b\ln p\le d_0\ln\|\Phi_e\|_1+\frac{s\varphi(e)}e h,\qquad
 b\ge2\quad(s>2).                                                      \tag{5}
\]
Indeed \(h\le\eta+C e^{-c/\eta}\) falls below the nonreciprocal Mahler bound when \(\eta\) is sufficiently small. Thus \(P_0\) is reciprocal. Its distinct root \(x^{-g}\) has the same exact order as \(x^g\) for \(s>2\). For a root \(\beta_0\) of \(P_0\), the nonzero norm of \(\Phi_e(\beta_0^{s/e})\) is divisible by \(p^b\): evaluation at each distinct residue root gives an independent null functional on the multiplication matrix over \(\mathbb F_p\). The usual embedding product gives its upper bound in (5). For \(s\le2\) the same test with \(b\ge1,e=1\) already excludes a nontorsion seed at a passing mark, since \(d_0\ll n\eta\). [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

In particular \(e=1\) gives the doubled screen even for \(g=1\). When \(s\) is even, \(e=2\) gives a factor four in the bound for \(s\), with the same \(d_0\ln2\) cost. At the original high orders \(t\ge n^2\), (5) constrains the order left after the full rotation \(g\) is stripped and pays separately for every residue root of the primitive seed at that order. It does not exclude a single slow reciprocal seed with large remaining order.
