# Which reciprocal factors can be read from the parity of a prime collision?

At an odd prime let \(x\ne0\), let \(W(T)=\sum_{j<n}(B_j-B'_j)T^j\) for independent fair bits, and put \(Q=\Pr(W(x)=0)\). The sites at which the two tapes differ give the polynomial \(U=W\bmod2\), uniform on \(\mathbb F_2[T]_{<n}\) before conditioning. For each \(J\subset[0,n)\), let \(Q_J\) be the return probability using only the sites of \(J\). Independently retain every site with probability \(1/2\) and write
\[
                   A=\mathbb E_J Q_J,\qquad \Delta=\ln(A/Q).
\]
Both quantities can be measured at this same mark. Write \(\nu_x\) for the law of \(U\) conditioned on \(W(x)=0\) and \(\mu\) for its unconditioned uniform law. For every width, multiplicative order and mark,
\[
        \sum_u\frac{\nu_x(u)^2}{\mu(u)}\le e^{2\Delta}.                 \tag{1}
\]
This also holds for any additive list in a group with injective doubling, using its compact dual for Fourier inversion.

Given \(U=u\), its occupied signs are independent and fair. Denote their return probability by \(q(u)\). For two independent signings of this same \(u\), color the sites by whether the signings agree, extending the fair colors to unoccupied sites. Adding and subtracting the two sums shows that their joint return is exactly separate return on each color. Conditional on the coloring, the differences on the two complementary lists are independent fair differences. Thus \(\mathbb E_\mu q(U)^2=\mathbb E_J Q_JQ_{J^c}\). In the double Fourier integral for the latter, a single site's factor is \((f+g)/2\), where \(f,g\) are its squared cosine factors at the two characters. This is at most \((1+f)(1+g)/4\), and every factor is nonnegative. Integration bounds the product by \(A^2\). Now \(\nu_x(u)/\mu(u)=q(u)/Q\), proving (1). [Two signings and their agreeing sites](how-many-signings-of-a-sparse-support-can-return-at-the-original-multiplier.md) · [Annealed collision on a retained mask](reading-the-dissociated-rank-from-a-regularized-sum-of-doubling-deficits.md#the-scale-of-the-maximum)

For instance, if a hidden random mark has prior \(\pi\) and supplies one such conditional parity word, their mutual information is at most \(2\sum_x\pi_x\Delta_x\). This follows by comparing the conditional laws to the same uniform \(\mu\), using the relative entropy chain rule and the order-two bound. At reductions of any fixed nontorsion unit of small logarithmic Mahler measure \(H<\ln2\), at natural width the marked and native binary partitions agree for all sufficiently large primes. The same then holds on every submask. The native half-mask Gaussian bound gives \(-\ln A\ge nH(1-Ce^{-c/H})\), while the embedding box gives \(-\ln Q\le nH+O_\alpha(\ln(2n))\). Consequently the upper bound in (1) costs only \(O(nH e^{-c/H})+O_\alpha(\ln(2n))\) in logarithms. This last comparison takes the source fixed first. [All-signature Gaussian estimate](reading-the-dissociated-rank-from-a-regularized-sum-of-doubling-deficits.md) · [Faithfulness of binary partitions](../../solved-conjectures/research/lehmer-mahler-measure/when-two-geometric-walks-have-the-same-dyadic-relation-code.md)

## A list from the observed parity polynomials

Suppose \(k\) independent returns are sampled at this mark. From the observed polynomials over \(\mathbb F_2\), take their monic gcd and then its largest monic reciprocal divisor of unit constant coefficient. Initial powers of \(T\) do not contribute. If all polynomials are zero, declare the outcome uninformative and assign it degree \(n\). Write \(b\) for the resulting degree. For integers \(1\le u\le n\),
\[
   \Pr_{\nu_x^{\,k}}(b\ge u)
       \le C\exp(k\Delta)\,2^{-(k-1/2)u/2}.                            \tag{2}
\]
Under \(k\) independent uniform words, a fixed monic degree-\(j\) divisor through degree \(n\) occurs in every word with probability \(2^{-kj}\), by monic division. There are at most \(2^{\lfloor j/2\rfloor}\) monic reciprocal polynomials of degree \(j\) with constant one. Sum over \(j\ge u\), and include the all-zero probability \(2^{-kn}\). Cauchy–Schwarz against the product density in (1) proves (2). At failure probability \(e^{-s}\) the usable degree ceiling is \(2(k\Delta+s+O(1))/[(k-1/2)\ln2]\), with integer rounding and the trivial ceiling \(n\).

If a marked reciprocal irreducible \(P\) divides a returning tape with conditional probability at least \(1-\epsilon\), its mod-two reduction divides every one of the \(k\) observed parity words with probability at least \(1-k\epsilon\). The all-mask lift supplies this hypothesis with explicit error in the small-energy regime; it is also an empirical or exact-lifting hypothesis one may impose directly. [Measured native lifting at the original prime](../../solved-conjectures/research/lehmer-mahler-measure/what-a-reciprocal-root-pair-costs-at-a-slow-prime-multiplier.md#one-native-factor-controls-all-its-residue-roots)

There is a direct error bound for competing factors. Suppose \(\deg P=d\), and consider \(N\) alternative parity labels of degree \(d\), each having gcd with \(\bar P\) of degree at most \(d-s\). If the true label always divides the returning tape, acceptance of a fixed alternative requires divisibility by their lcm, of degree at least \(d+s\). When that degree exceeds \(n\), only the zero parity word can pass. Therefore the chance of any alternative passing all \(k\) samples is at most
\[
       N\left[e^\Delta 2^{-\min(n,d+s)/2}\right]^k .                   \tag{3}
\]
With an \(\epsilon\) chance that the true label fails on a given tape, add \(k\epsilon\) to the bound. In particular exact lifting forces \(\Delta\ge d\ln2/2\) for \(d\le n\), because the true parity subspace has uniform mass \(2^{-d}\). In (3), whenever \(d+s\le n\), the separation in degree pays only the excess of the measured \(\Delta\) above that unavoidable cost.

## Counting the integral factors consistent with the recorded bits

Let a nonzero parity polynomial \(G\) of degree \(b\) be given, and consider \(r\) distinct monic irreducibles \(P_i\in\mathbb Z[T]\) of degree \(d\), logarithmic Mahler measure at most \(h\), with \(\bar P_i\mid G\). Their reductions need not be distinct or squarefree. Put \(\delta_i=d\ln d-\ln|\operatorname{disc} P_i|\). Then
\[
    r\{(d/b)\ln2-2h\}
       \le \ln(2r)+\frac1{rd}\sum_i\delta_i.                            \tag{4}
\]
For each monic irreducible \(F\mid G\) and \(1\le l\le v_F(G)\) give the coordinate \((F,l)\) weight \(\deg F\). Each \(\bar P_i\) occupies weight \(d\), and the intersection of two records has weight \(g_{ij}=\deg\gcd(\bar P_i,\bar P_j)\). The weighted Cauchy–Schwarz inequality on all \(b\) coordinates, counting weights, gives \(\sum_{i,j}g_{ij}\ge(rd)^2/b\). For \(i\ne j\), \(2^{g_{ij}}\) divides their nonzero resultant by the nullity of the multiplication matrix modulo two. The discriminant of the product contains each pairwise resultant twice and each individual discriminant once. Hadamard on the Vandermonde of all \(rd\) roots bounds its log absolute value by \(rd\ln(rd)+2rd\,rh\). Remove the diagonal \(g_{ii}=d\) to get (4). In particular a single parity class has only \(O_h(\ln(2d))\) such integral factors at \(h<(\ln2)/2\). More generally when \(2h\le (d/2b)\ln2\), (4) gives \(r\ll (b/d)\ln(2b)\) by solving the elementary inequality and using \(\delta_i\le d\ln d\). This count concerns all integral candidates for the parity data, including candidates that never divide the true signed tape. [The two-polynomial discriminant comparison](../../solved-conjectures/research/lehmer-mahler-measure/when-two-geometric-walks-have-the-same-dyadic-relation-code.md#when-the-code-recovers-the-polynomial)

The saving increases when the parity reductions are not squares. Write \(S(P)\) for the monic polynomial obtained by squaring every root, with multiplicities. For any two monic unit polynomials and any \(a,c\ge0\) with nonzero indicated resultant,
\[
 v_2\operatorname{Res}(S^a(P),S^c(Q))
       \ge (1+\min(a,c))\,\deg\gcd(\bar P,\bar Q).                      \tag{5}
\]
Indeed \(S(P)\equiv P\bmod2\). For \(a\le c\) put \(Q'=S^{c-a}(Q)\) and factor each difference of \(2^a\)-th powers of roots. Up to sign and roots of unity, the resultant is the product of the resultants of \(P(T)\) and \(Q'(\zeta T)\) over the \(2^a\)-th roots of unity. In \(\mathbb Q_2(\zeta)\), for \(\zeta\) of order \(2^j\), the ramification degree is \(e=\varphi(2^j)\), also for \(j=0,1\). Modulo a uniformizer, \(\zeta=1\), and the nullity on the full monic quotient is \(g=\deg\gcd(\bar P,\bar Q)\). Each twisted determinant has normalized \(2\)-valuation at least \(g/e\). Its \(e\) twists of the same exact order supply at least \(g\); adding the orders proves (5) with arbitrary repeated residual factors.

Suppose now \(h/2<H(P_i)\le h\), every \(\bar P_i\) is a nonsquare and \(\ell\ge1\). Group the candidates by equality of the terminal polynomials \(S^{2\ell}(P_i)\), and let \(s_0\) be the number of distinct groups. Then
\[
 s_0\left\{\ell(\ell+1)(d/b)\ln2-2\cdot4^\ell h\right\}
       \le \ln(s_0\ell d)+(\ell+1)\ln2.                                \tag{6}
\]
The powered polynomial \(S^j(P_i)\) is a power of the minimal polynomial of a \(2^j\)-th power of a root. The exponent is the relative degree, a power of two by the successive quadratic tower. Nonsquareness of \(\bar P_i\) therefore forces exponent one at every step. Choose a representative per group and use powers \(\ell\le j<2\ell\). All resulting \(s_0\ell\) polynomials are distinct. Equal heights from different \(j\)'s are excluded by the half-open band, since \(H(S^jP_i)=2^jH(P_i)\). Equality at the same \(j\) would give equal terminal polynomials. The original overlap sum on the representatives is at least \(s_0^2 d^2/b\), and repeating each label \(\ell\) times multiplies that lower bound by \(\ell^2\). Subtract \(s_0\ell d\) for the diagonal. Every remaining ordered pair pays \((\ell+1)\ln2\) times its overlap by (5). The full product has degree \(s_0\ell d\) and total log measure at most \(s_0 4^\ell h\); the same Vandermonde estimate proves (6).

For example, as \(Z=d/(bh)\to\infty\), choose \(\ell=\lfloor\ln Z/(2\ln4)\rfloor\). Then (6) yields
\[
 s_0\ll 1+\frac{b}{d}\,
       \frac{\ln(2b)+\ell+\ln(2\ell)}{\ell^2}.
\]
Indeed its left coefficient is \(\gg \ell^2d/b\), and solving \(s_0\ell^2d/b\ll\ln(s_0\ell d)+\ell\) gives the display. At a prescribed odd prime, all *actual odd-order marks* in a single terminal group map injectively by \(x\mapsto x^{2^{2\ell}}\) to at most \(d\) distinct terminal roots. For unrestricted orders replace \(d\) by \(d\,\gcd(p-1,2^{2\ell})\), at most \(2d\) when \(p\equiv3\bmod4\). Thus one can bound the number of field multipliers compatible with the observed parity gcd, even when many different native factors occur at that prime. The unamplified bound (4) multiplied by \(d\) works at every order and includes square parity reductions. The useful range of (6) is \(bh\ll d\); neither count is a uniform bound for the original unsampled set of multipliers.

Some ambiguity is unavoidable even for arbitrarily many exact returns. Fix a Salem unit \(\alpha\) of logarithmic measure less than \(\ln2\), for example Lehmer's unit. At each sufficiently large fixed odd prime \(s\), \(P_\alpha(T^s)\) is irreducible by the prime binomial criterion and the finiteness of nontrivial prime-power divisors of the unit in its fixed number field. On a positive dyadic fraction of primes splitting its normal closure, any chosen reduction \(z\) of the seed can have order \(>\sqrt p\) after the usual norm and shifted-prime divisor exclusions. Its \(s\) distinct preimages have order at least \(\operatorname{ord}(z)\). At least \(s-1\) have the same exact order: if \(s\mid\operatorname{ord}(z)\) all have order \(s\,\operatorname{ord}(z)\), and otherwise one has the seed order and all others have \(s\) times that order. At natural width the bound \(n^{s\deg P_\alpha} e^{(n-1)H(\alpha)}<p\) eventually identifies the whole binary partition at every preimage with the one native irreducible partition. Consequently even the complete signed conditional tape has identical law at these \(s-1\) distinct slow high-order marks. Here \(s\) is fixed before letting the prime grow. [Full radical factor and the high-order sieve](how-many-radicals-can-stay-near-the-limiting-dissociated-rank.md)

## Counting the prime marks when power fields lose degree

The same squared-log saving holds for actual odd-order marks with arbitrary parity multiplicities. Keep the common degree \(d\), height band \((h/2,h]\) and recorded parity host of degree \(b\). From each distinct terminal group select one representative \(P_i\). Write
\[
 S^j(P_i)=Q_{ij}^{\,e_{ij}},\qquad e_i=e_{i,2\ell},\qquad
                  W_*=\sum_i e_i^{-1}.
\]
Here \(Q_{ij}\) is monic irreducible. Each \(e_{ij}\) divides \(e_i\) for \(j\le2\ell\), and \(e_i\le4^\ell\). In any odd prime field the number of odd-order multipliers among **all** the original candidates is at most \(T=dW_*\), the sum of the actual terminal degrees. Moreover, for a nonempty list,
\[
 T\left\{\frac{\ell(\ell+1)\ln2}{b}-\frac{2\cdot4^\ell h}{d}\right\}
   \le \ln(4^\ell\ell T)+(\ell+1)\ln2+\frac{2\cdot4^\ell h}{\ell}.    \tag{7}
\]
This has no nonsquare or field-stability hypothesis. For \(Z=d/(bh)\to\infty\) and \(\ell=\lfloor\ln Z/(2\ln4)\rfloor\),
\[
               T\ll \frac{b}{\ell^2}\{\ln(2b)+\ell+\ln(2\ell)\}.       \tag{8}
\]
Indeed \(4^\ell h\le (d/b)/\sqrt Z\), and \(d\le b\) for a nonempty list. In solving the inequality put \(v=T\ell^2/b\) and absorb \(\ln v\) into \(v\) for large \(v\). For all multiplicative orders multiply the right bound on \(T\) by \(\gcd(p-1,4^\ell)\). This is bounded by two at every \(p\equiv3\bmod4\). On a prime dyad with prescribed \(\ell\) and \(4^\ell\le\sqrt X\), its prime average is \(O(\ell+1)\) by Brun–Titchmarsh, expanding the gcd as \(\sum_{j\le2\ell}\varphi(2^j){\bf1}_{2^j\mid p-1}\). If \(\ell\to\infty\) is prescribed on the dyads, all but a vanishing relative fraction of primes pay at most \(O(\ln(2+\ell))\) instead: the exceptional primes lie in one progression modulo the smallest power of two above this threshold. These comparisons still permit an observed host varying with the prime, provided the numerical upper bound on \(T\) used when averaging is uniform.

For (7), the primitive \(Q_{ij}\) from different selected slots \(\ell\le j<2\ell\) are distinct even with degree drops. Their roots have absolute logarithmic Weil heights \(2^jH(P_i)/d\), so a coincidence requires the same \(j\). At equal \(j\), equality of minimal polynomials forces equal multiplicities by the common original degree \(d\), and hence equality of the terminal groups. Independently retain each \(Q_{ij}\) with probability \(e_{ij}/e_i\). Write \(D,L\) for the total degree and log measure of the retained squarefree product. Then
\[
 \mathbb E D=\ell dW_*,\quad \mathbb E L\le4^\ell h W_*,
                 \quad \operatorname{Cov}(D,L)\le d\,4^\ell hW_* .
\]
Indeed the individual degree and log measure are \(d/e_{ij}\) and \(2^j H(P_i)/e_{ij}\). Independence leaves only the individual Bernoulli variances in the covariance, bounded above by their retention probabilities. The sum of \(2^j\) on the selected levels is below \(4^\ell\).

For distinct slots \((i,j),(k,v)\), the product of their retention probabilities cancels the divisor \(e_{ij}e_{kv}\) when (5) is applied to the two primitive factors. The expected ordered-pair log resultant is therefore at least \((\ell+1)\ln2\,g_{ik}/(e_i e_k)\). Weighted Cauchy–Schwarz gives \(\sum_{i,k}g_{ik}/(e_i e_k)\ge d^2W_*^2/b\); removing equal slots costs at most \(\ell dW_*\) before the factor \((\ell+1)\ln2\). In every realization the retained discriminant has log absolute value at most \(D\ln(4^\ell\ell T)+2DL\), using at most \(4^\ell W_*\) terminal groups and treating an empty product as having discriminant one. The individual nonzero integral discriminants have nonnegative logarithms. Comparison of expectations gives (7) upon dividing by \(\ell dW_*\). Finally \(x\mapsto x^{4^\ell}\) maps every mark in group \(i\) to one of at most \(d/e_i\) terminal roots; this map is injective on odd-order marks. This explains why the possible repeated factors do not cost extra in (8).
