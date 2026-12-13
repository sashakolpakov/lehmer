# How often a radical of a fixed unit misses the prescribed half

Fix a nontorsion algebraic unit \(\beta\) with minimal polynomial \(P\), degree \(d\), log Mahler measure \(H\), and \(u\) conjugates of modulus one, counted with multiplicity. Let \(p\) be uniform on the primes \(X<p<2X\), put \(Q=\ln X\), and fix \(0<C<1/H\) and \(A\ge1\). The integer digit cap \(K=K(X)\) satisfies \(K\to\infty\) and \(\ln K=Q^{o(1)}\). Write \(S_j(y)\) for the values of the binary words on \(1,y,\ldots,y^{j-1}\). Let \(M_p\) count the distinct multipliers \(y\) for which all of the following hold.

- The order of \(y\) exceeds \(\sqrt p\).
- \(P(y^r)=0\) for some \(1\le r\le Q^A\) such that \(P(T^r)\) is irreducible over \(\mathbb Q\).
- \(2^{-1}\notin K S_{\lceil C\ln p\rceil}(y)\).

Set
\[
 B=d\ln K+u\ln\ln K,\qquad R=(1-CH)Q/B.
\]
The admissible exponents \(r\), those satisfying the irreducibility condition, form a periodic set \(\mathcal A_P\) of density \(a(P)>0\) by the binomial criterion. Then
\[
       M_p/R\ \Longrightarrow\ V_P,\qquad
       \mathbb E_p(M_p/R)^j\longrightarrow\mathbb E V_P^j
                          \quad(j=1,2,\ldots),\qquad
       \mathbb E V_P=a(P).                                               \tag{1}
\]
Here \(V_P\) is the characteristic-zero random variable in [the marked radical distribution, (3)](the-mean-number-of-full-width-multipliers-from-one-algebraic-unit.md#the-distribution-over-radical-degrees). It uses one Haar element of the absolute Galois group acting on the conjugates of \(\beta\) and their radicals. In the degree-ten Lehmer example \(a(P)=1\), so the mean number of actual misses is asymptotic to \(R\). One may omit the order restriction in (1).

For a quantitative comparison let \(F_p(T)\) count the distinct eligible roots at admissible exponents \(r\le T\), imposing the same order restriction and omitting the half-target test. If \(b\) is the fixed constant in the [two-sided transition (1)–(2)](where-radicals-of-one-unit-first-hit-the-prescribed-half.md), with its exceptional probability chosen smaller than any specified inverse power of \(Q\), then
\[
 \mathbb E_p |M_p-F_p(R)|
     \le \big(2b\,a(P)+o(1)\big)\frac{(1-CH)Q}{B^2}.                  \tag{2}
\]
The center in (2) uses the measured population at the same prime. The estimate puts a separate bound on the uncertainty due to testing a target. It does not give a rate of convergence of \(\mathbb E_p F_p(R)/R\) to \(a(P)\).

## Prime averages on a translated interval of exponents

For any fixed \(c_0>0\), let \(I=I_X\subset[1,c_0Q]\) be an interval of length \(L\ge Q^{4/5}\). Uniformly in the position of \(I\), the number \(N_p(I)\) of distinct high-order roots at its admissible exponents satisfies
\[
              N_p(I)/L\Longrightarrow V_P,\qquad
              \mathbb E_p N_p(I)=(a(P)+o(1))L.                         \tag{3}
\]
This controls intervals of vanishing relative length. We prove uniform integrability for these intervals directly.

Put \(N=\lceil(2+c_0)Q\rceil\). For a seed root \(z\) at \(p\), denote its index by \(I_z=(p-1)/\operatorname{ord}_p(z)\). At exponent \(r\) the number of preimages is \(g\mathbf1_{g\mid I_z}\), with \(g=(r,p-1)\). For all \(e\le E=N/(\ln N)^4\), the expected number of such \(z\) with \(e\mid I_z\) is
\[
                     \ll_\beta 1/(e\varphi(e)).                       \tag{4}
\]
Here is the needed range of the Kummer estimate. Put \(k=\mathbb Q(\beta)\), \(k_e=k(\zeta_e)\), and \(L_e=k_e(\beta^{1/e})\). The known bounded failure of Kummer degree gives \([L_e:k]\gg_\beta e\varphi(e)\). A qualifying degree-one prime ideal of \(k\) splits completely in \(L_e/k\). For the identity class use the abelian subgroup \(\operatorname{Gal}(L_e/k_e)\) in the effective Chebotarev upper bound. Write \(t=[L_e:k_e]\mid e\). This subgroup is cyclic. For a chosen radical \(\theta\), its minimal polynomial over \(k_e\) is \(T^t-\theta^t\), with unit constant coefficient. Its discriminant bounds the relative discriminant ideal by \((t)^t\). The \(\varphi(t)\) faithful characters have the same conductor, and the other conductors divide it. For \(t=1\) they are trivial. Thus the log norm of the largest conductor is \(O_\beta(e\ln(2e)\ln\ln(4e))\), using \(t/\varphi(t)\ll\ln\ln(4t)\). The log discriminant of \(k_e\) and \([k_e:\mathbb Q]\ln[k_e:\mathbb Q]\) are \(O_\beta(e\ln(2e))\). All these parameters are \(o(Q)\) uniformly in (4). An exceptional real zero costs at most an absolute constant factor for this upper bound. Counting prime ideals cumulatively to \(2X\) and dividing by the dyadic rational-prime count proves (4). The fixed index primes may be omitted. [Kummer degree and the small-divisor estimate](the-sharp-prime-tail-for-all-short-power-preimages-of-a-fixed-unit.md#small-divisors-of-the-index) · [Thorner and Zaman, Theorem 1.4](https://arxiv.org/pdf/1803.02823#page=3)

For \(Y\ge2\) bound the expected total weight on \(I\) from large divisors, divided by \(L\), by
\[
  \frac1L\sum_{r\in I\cap\mathbb Z}\ \sum_{\substack{e\mid r\\e>Y}}
             e\,\mathbb E_p\sum_{P(z)=0}\mathbf1_{e\mid I_z}
            \ \ll_\beta\ Y^{-1/2}+o(1).                               \tag{5}
\]
All \(o(1)\) here are uniform over the stated intervals at fixed \(Y\). For \(Y<e\le E\), (4) and the bound \(L/e+1\) for multiples give total \(O_\beta(L/\sqrt Y+\sqrt N)\), using \(\varphi(e)\gg\sqrt e\).

For \(E<e\le N\), successively divide out prime factors at most \(N^{0.49}\) until the remaining divisor \(g\) first falls below or at \(E\), or until no such factors remain. In the first case \(g>E/N^{0.49}\), so (4) gives a probability \(N^{-1.02+o(1)}\) for \(g\mid I_z\), using \(\varphi(g)=g^{1-o(1)}\). Multiplying by \(e\le N\) costs at most \(N^{-0.02+o(1)}\) per divisor; each \(r\) has \(N^{o(1)}\) divisors. This part is \(o(L)\).

In the other case \(e=s v\) or \(s v w\), with the remaining factors \(v,w\) prime and greater than \(N^{0.49}\). Their product (or \(v\) alone) exceeds \(E\), so \(r=jv\) or \(jvw\) with \(s\mid j\) and \(j\le(\ln N)^4\). Brun–Titchmarsh at modulus \(e\) bounds \(e\,\mathbb E_p\sum_z\mathbf1_{e\mid I_z}\ll_\beta e/\varphi(e)\ll_\beta\ln\ln N\). For fixed \(j\) the number of single-prime candidates is \(O(L/(j\ln N))\) by the ordinary upper-bound sieve on an interval of length \(L/j\). For two primes order \(v\le w\) and sum over \(N^{0.49}<v\le\sqrt N\). The interval for \(w\) has length \(L/(jv)\ge N^{0.29}\) eventually. The same sieve and the bounded reciprocal sum of these \(v\)'s give \(O(L/(j\ln N))\) ordered candidates, including a repeated prime. Each \(j\) has at most \(\tau(j)\) choices for \(s\). Since \(\sum_{j\le(\ln N)^4}\tau(j)/j=O((\ln\ln N)^2)\), their combined expected weight is \(o(L)\). This proves (5). The upper-bound sieve here is just the short-interval Brun–Titchmarsh inequality at modulus one.

To pass to the limiting law, initially count preimages with multiplicity, without an order restriction. Fix two cutoffs \(2\le Y<Z\), put \(m=\operatorname{lcm}(1,\ldots,\lfloor Z\rfloor)\), and replace \(g\) by \(g_m=(r,p-1,m)\) in its multiplicity formula. The resulting count per unit interval length is bounded in terms of \(P,Z\). In the absolute difference, each active weight with \(g>Y\) or \(g_m>Y\) is charged to (5), using its own divisor of \(r\). A remaining discrepancy has an unmatched nonzero weight at most \(Y\) and requires some prime power \(v>Z\) dividing both \(p-1\) and \(r\). This also covers a small surviving weight whose larger counterpart was charged above. Its normalized expected cost is at most
\[
    O_\beta\!\left(
     Y\sum_{Z<v\le N}\frac{1}{v\varphi(v)}
      +\frac{Y}{L}\sum_{v\le N}\frac1{\varphi(v)}\right)
       \ll_\beta Y/\sqrt Z+o_Y(1).
\]
We bounded by all integers \(v\) and used Brun–Titchmarsh and \(\varphi(v)\gg\sqrt v\). At fixed \(m\) the retained weights, including admissibility, are periodic in \(r\). Their dependence on \(p\) is read on one fixed Galois set of radicals and roots of unity. Chebotarev and finite periodic averaging therefore give the same limit on \(I\) as on \([1,\lfloor N'\rfloor]\) for any \(N'\to\infty\) comparable to \(Q\). Let \(Y\) increase and then take \(Z\) sufficiently large for each \(Y\). The two errors tend to zero in mean. The [full-interval distribution and its mean](the-mean-number-of-full-width-multipliers-from-one-algebraic-unit.md#the-distribution-over-radical-degrees) now identify the limiting law and the mean in (3). The bounded approximations in mean give uniform integrability on the translated intervals.

The fixed-unit order estimate removes roots of order at most \(\sqrt p\) on a vanishing dyadic proportion, at vanishing normalized mean cost by that uniform integrability. Distinct admissible exponents yield distinct monic irreducible polynomials of different degrees. Their pairwise nonzero resultants have polynomial logarithm for exponents at most \(Q^A\), so only polynomially many dyadic primes can merge their root lists. At any one exponent a given \(y\) determines \(z=y^r\). These observations turn the multiplicity count into (3) for distinct eligible multipliers. [Order estimate for fixed units](which-primes-can-detect-powers-and-radicals-of-one-small-unit.md#orders-at-all-residue-degrees)

## The count with the observed target test

Outside a proportion \(O_{P,C,A,b}(Q^{-B_0})\), with \(B_0\) prescribed before choosing \(b\), the transition theorem puts the observed count between \(F_p(R_-)\) and \(F_p(R_+)\), with \(R_\pm=(1-CH)Q/(B\mp b)\). On those primes the absolute difference between \(M_p\) and \(F_p(R)\) is at most \(N_p([R_-,R_+])\). This interval has length
\[
           \frac{2b(1-CH)Q}{B^2-b^2}\ge Q^{4/5}
\]
eventually, because \(B=Q^{o(1)}\). Equation (3) bounds its mean. On all remaining primes the trivial total count is \(O_P(Q^{2A})\); choosing \(B_0>2A+2\) pays them and gives (2).

For the higher moments, the [truncated index bound](the-sharp-prime-tail-for-all-short-power-preimages-of-a-fixed-unit.md#small-divisors-of-the-index) bounds the multiplicity sum through \(F_p(T)\), divided by \(T\), by \(\sum_z\tau_{\le n}(I_z)\) whenever \(T\le n=\lceil\log_2(2X)\rceil\). This upper variable has bounded dyadic moments of every fixed order, uniformly also when \(T=o(n)\). Here \(R_+/R\to1\) and \(R_+\le n\). The transition sandwich and (2) give convergence in distribution by (3) on \([1,R]\), and yield bounded moments of every fixed order of \(M_p/R\) on increasing \(B_0\) for that moment. Uniform integrability of each power proves (1). The same reasoning handles any common deterministic shift of \(R\) by \(o(R)\): the two nested populations have normalized mean difference \(o(1)\) by (3) applied to their full prefixes, and the difference tends to zero in every fixed normalized moment by the index bound.

For any fixed finite family of different seed polynomials whose exponent gcd is one, admissible compositions belonging to different seeds are distinct. Indeed equality of two such compositions forces equality of their exponent gcds and then equality of their seeds. Their fixed extensions, translated interval estimates, and resultant exceptions can all be taken jointly. Thus, for seeds satisfying \(CH<1\), their observed misses add in the mean with leading individual terms \(a(P)R\), and their joint distribution uses the same Haar element. The estimates concern that finite family. A bound uniform over varying seed polynomials would also have to control how many such distinct families contribute.


## Detecting the neutral-conjugate correction in the prime mean

The fixed-core translated-interval mean has the effective bound
\[
  \frac{\mathbb E_p N_p(I)}{L}
              =a(P)+O_{\beta,c_0}\big((\ln Q)^{-1/2}\big)
                   \qquad(L\ge Q^{4/5}).                               \tag{6}
\]
Consequently for \(\ln K=O(\sqrt{\ln Q})\), with the other hypotheses of (1), the actual prime mean satisfies
\[
  \mathbb E_p M_p
     =a(P)\frac{(1-CH)Q}{d\ln K+u\ln\ln K}
             +O_{P,C,A}\!\left(\frac{Q}{(\ln K)^2}\right).            \tag{7}
\]
The constant can also depend on the constant in the cap restriction. At \(u>0\) the neutral-conjugate term exceeds the error in the mean. In particular this holds for \(K\asymp\sqrt{\ln Q}\).

Here are the uniform estimates needed to let the truncation grow. We have \(\sum_{e\le t}e/\varphi(e)\ll t\), by expanding \(e/\varphi(e)=\sum_{d\mid e}\mu^2(d)/\varphi(d)\) and summing the convergent series \(\sum_d1/(d\varphi(d))\). Partial summation gives \(\sum_{e>Y}1/(e\varphi(e))\ll1/Y\) and \(\sum_{e\le N}1/\varphi(e)\ll\ln(2N)\). The bound in (5) for \(Y<e\le E\) improves to \(O_\beta(1/Y+\ln N/L)\) after normalization. For \(e>E\) the proof gives \(O_\beta(N^{-0.02+o(1)}+(\ln\ln N)^3/\ln N)\), independently of \(Y\). For the remaining unmatched small weights the normalized error improves to \(O_\beta(Y/Z+Y\ln N/L)\). Take \(Z=c_\beta\ln Q\) and \(Y=\sqrt Z\) for a sufficiently small constant \(c_\beta>0\). The combined mean error is \(O_\beta((\ln Q)^{-1/2})\).

In the Haar model, at every \(e\) the mean number of fixed seed roots with \(e\) dividing the index is \(1/[k(\zeta_e,\beta^{1/e}):k]\). In this statement divisibility denotes pointwise fixation of \(\mu_e\) and fixation of an \(e\)-th root above the selected seed. Indeed each seed embedding contributes a stabilizer of relative index \([k(\zeta_e,\beta^{1/e}):k]\) inside its own point stabilizer. The latter has Haar mass \(1/d\). The degree lower bound used in (4) thus bounds the full Haar incidence, and the proof of the same truncation estimate works there directly for every \(e\), with no large-divisor sieve. The unrestricted Haar mean on each \(r\in\mathcal A_P\) is exactly one by transitivity. Its normalized mean averaged on \(I\) is \(a(P)+O_P(1/L)\) by periodicity.

To compare finite truncated means, put \(m=\operatorname{lcm}(1,\ldots,\lfloor Z\rfloor)\le \exp(2Z)\) for large \(Q\). Take the Galois field obtained from the fixed normal closure of \(k\) by adjoining \(\mu_m\) and one \(m\)-th root of every conjugate of \(\beta\). Its degree \(g\ll_\beta m^{d+1}\), and its only ramified rational primes divide \(m\Delta\) for a fixed integer \(\Delta\ne0\) depending on \(\beta\). The latter follows by unit discriminants away from \(m\) in the binomial radical steps. The normal-extension different bound gives \(\ln|\operatorname{disc}|\ll_\beta g(\ln(2m)+\ln g)\). On taking \(c_\beta\) sufficiently small the degree, log discriminant and every quadratic subfield conductor are at most \(Q^{1/3}\). The effective normal-extension Chebotarev estimate then gives every conjugacy class its Haar probability with relative error \(O_{\beta,j}(Q^{-j})\) at either dyadic endpoint, with the same relative error for the dyadic class proportion after increasing \(j\). A possible very near real zero descends to a rational quadratic subfield, whose conductor is at most \(8\operatorname{rad}(m\Delta)\); the effective quadratic zero bound makes its contribution smaller than any inverse power of \(Q\). The truncated multiplicity at each \(r\) is at most \(dm\), so its dyadic mean differs from its Haar mean by \(O_\beta(Q^{-2})\) upon taking \(j\) sufficiently large. This comparison works at the individual \(r\) before interval averaging. [Normal Chebotarev bounds, quadratic descent, and discriminant estimates](the-exact-prime-proportion-for-a-short-binary-collision-test.md#a-wider-range-from-the-probability-of-fixing-no-qualifying-root)

Finally the dyadic fraction where a seed root has order \(\le\sqrt p\) is \(Q^{-\delta_0+o(1)}\) or smaller, where \(\delta_0=1-(1+\ln\ln2)/\ln2>0\). Below \(y=\sqrt X/Q\) the norm count for the fixed unit costs \(O_\beta(Q^{-2})\) in prime proportion. Otherwise \(p-1\) has a divisor between \(y\) and \(z=\sqrt{2X}\). Ford's shifted-prime upper estimate and the divisor-interval bound give \(O((\ln(z/y)/\ln y)^{\delta_0})=Q^{-\delta_0+o(1)}\) in this range. Thus truncating the eligible list by the order cutoff costs at most the two truncation errors above plus \(O_\beta(m Q^{-\delta_0+o(1)})\), which is negligible by choosing \(2c_\beta<\delta_0/2\). The polynomially many primes where different admissible factors meet also have negligible cost. This proves (6). Applying it to the whole prefix up to \(R\) and then using (2) gives (7). [Fixed-source order sieve and Ford's Theorems 1 and 6](which-primes-can-detect-powers-and-radicals-of-one-small-unit.md#orders-at-all-residue-degrees)

## All radical factors of a fixed seed

One can count every exponent \(r\le Q^A\), including those for which \(P(T^r)\) is reducible. The answer is a finite sum of the same distributions, with fixed periodic restrictions. For clarity let \(h_{\rm abs}\) denote the absolute logarithmic height of a number. The [factorwise transition and finite radical description (6)](where-radicals-of-one-unit-first-hit-the-prescribed-half.md#the-transition-at-every-irreducible-factor) supply a fixed \(t_0=t_0(P)\): every irreducible factor \(G\) at level \(r\) has the form \(P_\eta(T^g)\), irreducibly, for some \(t\le t_0\) and \(\eta^t=\beta\) with \(r=tg\). Here \(P_\eta\) is the minimal polynomial of \(\eta\); one may conjugate its root first. It is harmless to keep all the finitely many pairs \((\eta,t)\) satisfying these last two conditions on \(\eta,t\).

For each such pair, write \(P_\eta(T)=B_0(T^a)\) by taking \(a\) to be the gcd of its positive occupied exponents. Then \(B_0\) is irreducible with exponent gcd one. Write \(d_0,u_0,H_0\) for the degree, neutral conjugate count and log measure of \(B_0\), and write \(\xi\) for its root \(\eta^a\). Group the pairs by \(B_0\). Within that group \(t/a=h_{\rm abs}(\beta)/h_{\rm abs}(\xi)\) is a single positive rational \(\rho_0\). The complete list supplied by this group is exactly \(B_0(T^\ell)\) at
\[
        \ell\in\mathcal D_0
          =\mathcal A_{B_0}\cap\bigcup_{\text{pairs in the group}}a\mathbb N,
        \qquad r=\rho_0\ell .                                          \tag{8}
\]
Indeed for any such \(\ell\), put \(g=\ell/a\). Composing the divisibility \(P_\eta\mid P(T^t)\) with \(T^g\) gives the desired factor; the reverse inclusion follows from the factor description. Taking the gcd of the exponents in \(G\) recovers \(\ell\), then its core \(B_0\), so there is no duplicate. Further, \(H_0=\ln M(P_\eta)=[\mathbb Q(\eta):\mathbb Q(\beta)]H/t\le H\). Thus each core meets the same strict time condition \(CH_0<1\).

Set \(a_0\) equal to the density of the periodic set \(\mathcal D_0\) and \(R_0=(1-CH_0)Q/(d_0\ln K+u_0\ln\ln K)\). The upper range \(\ell\le Q^A/\rho_0\) contains the entire transition window for this core. It lies within the polynomial range of the coverage theorem after enlarging the exponent by one. Every conclusion (1), (2), (6), (7) applies to this group with \(a_0,R_0\) in place of \(a(P),R\). In defining the random variable, average over \(\ell\in\mathcal D_0\) per unit length of the full integer interval. The same finite-level proof works since the additional indicator is periodic, all its retained levels are irreducible, and dropping strides only lowers the error bounds. The finitely many groups converge jointly using a common Galois element, since their finite approximations are read in a compositum. Except at polynomially many dyadic primes the distinct polynomials across groups have disjoint reductions by the resultant argument. Consequently the actual mean over all exponents has leading term \(\sum_{B_0}a_0R_0\); in the cap range (7) its error is \(O_{P,C,A}(Q/(\ln K)^2)\). Its distribution after division by \(Q/\ln K\) is the law of the sum of the corresponding Haar variables weighted by \((1-CH_0)/d_0\), with convergence of every fixed positive integer moment.

## An unconditional lower bound using varying sources

Write \(H_\triangle=\ln M(F)\) for the logarithmic Mahler measure in two variables of
\[
        F(X,Y)=(1+X)Y+(1+X^{-1})Y^{-1}-(1+X+X^{-1}).
\]
Fix \(0<C<1/H_\triangle\). Let \(Z_p\) count **all** multipliers of order greater than \(\sqrt p\) for which \(K S_{\lceil C\ln p\rceil}(y)\) misses \(1/2\bmod p\), with the same cap hypotheses as in (1). There is a constant \(c_C>0\), independent of the dyadic cap sequence, such that for all sufficiently large \(X\)
\[
 \begin{split}
  \mathbb E_p Z_p&\ge c_C L_X,\\
  \Pr_p\{Z_p\ge c_C L_X\}
     &\ge c_C\,\frac{\ln\ln Q}{\ln Q},\qquad
 L_X=\frac{Q\ln Q}{(\ln K+\ln\ln Q)(\ln\ln Q)\ln\ln\ln Q}.            \tag{9}
 \end{split}
\]
For \(K\asymp\sqrt{\ln Q}\) this is \(L_X\asymp Q\ln Q/[(\ln\ln Q)^2\ln\ln\ln Q]\), strictly larger than the \(Q/\ln K\) scale for each fixed seed. Formula (9) concerns an ordinary prime dyad; its prime fraction decreases with \(X\).

For an integer \(m\) sufficiently large, take the even \(D\in[m,2m]\), \(D/4\le k\le D/3\), \((k,D)=1\), in the [Boyd–Mossinghoff two-parameter construction, proof of (3)](a-logarithmic-gain-in-the-split-prime-count-from-several-degrees.md#a-cubic-count-below-the-five-term-threshold). The selected nontorsion irreducible factors of \(F(T^k,T^D)\), shifted to an ordinary polynomial, include \(\gg m^2\) distinct monic polynomials \(P_i\), each of degree \(\asymp m\), with constant term a unit and all roots of modulus at most \(6^{1/k}\). We recall why the required distinctness holds over \(\mathbb Q\). A nondegenerate seven-term return holds at every conjugate except for a fixed finite list of parameter pairs. Each of the \(\gg m^2\) pairs contributes \(\gg m\) conjugates, and the unit-equation bound allows any one root at only boundedly many pairs. Dividing the distinct-root count by the largest degree \(O(m)\) gives the asserted polynomial count. We retain at most one polynomial per pair, so there are \(O(m^2)\) seeds. Each has exponent gcd one: if \(P_i(T)=B(T^a)\), irreducibly with \(a>1\), the seven-term return must split by residue classes modulo \(a\). Nondegeneracy forces just one class, impossible since the exponent differences include the coprime integers \(k,D\). By Lawton specialization, uniformly over these primitive pairs, \(\ln M(P_i)\le H_\triangle+o(1)\); the shortest nonzero integer relation between \(k,D\) has sup norm \(D\to\infty\). Thus \(C\ln M(P_i)<1-\delta\) for some fixed \(\delta>0\) and all sufficiently large \(m\). [Boyd and Mossinghoff, *Small Limit Points of Mahler's Measure*](https://doi.org/10.1080/10586458.2005.10128936)

There is an absolute \(v_0\) such that \(P_i(T^r)\) is irreducible for every \(r\) with no prime factor at most \(v_0\). In fact, if its root \(\beta_i=w^\ell\) in its own field for a prime \(\ell\), the algebraic unit \(w\) has degree \(O(m)\) and house at most \(6^{1/(k\ell)}\). Dimitrov's house lower bound thus bounds \(\ell\) absolutely. Taking \(v_0\ge2\) also excludes the fourth-power exception in the binomial criterion. Distinct pairs \((i,r)\) now yield distinct irreducibles since their exponent gcds recover \(r\). [House bound](https://arxiv.org/abs/1912.12545)

Choose
\[
  V=c_1\ln Q,\qquad m=\left\lfloor c_2\frac{\ln Q}{\ln\ln Q}\right\rfloor,
  \qquad S=\left\lfloor\frac{c_3 Q}{m(\ln K+\ln(2m))}\right\rfloor
\]
with fixed positive constants. First take \(c_1\) small enough that the primorial through \(V\) is at most \(Q^{1/4}\). Then take \(c_2\) small, as specified below. Take \(c_3\) sufficiently small in terms of the measure margin. Here \(S=Q^{1-o(1)}\). On all but an exponentially small fraction of the primes, every root of every \(P_i(T^r)\), \(1\le r\le S\), misses the prescribed half. To verify uniformity in \(i\), the elementary embedding norm packing bounds each lane of width \(v\ge1\) by \(((1+2K)v)^{\deg P_i}e^{v\ln M(P_i)}\), with no source-dependent constant. Thus the total number of representative tuples per seed and stride is at most
\[
 \exp\!\big[(1-\delta)Q+O(mr(\ln K+\ln(2+CQ/r)))+O_C(1)\big]
       \le \exp[(1-\delta/2)Q] .
\]
The term in \(r\) is increasing and \(\ln(2+CQ/S)=O_C(\ln(2m)+\ln K)\). A nonzero resultant with \(2U-1\) charges at most a polynomial in \(Q\) dyadic primes, by its degree and log measure. There are also only polynomially many primes at which the distinct irreducibles for the retained pairs share a root, by their pairwise nonzero resultants. [Uniform lane packing and rational-target sieve (10)](the-time-for-repeated-binary-subset-sums-to-cover-the-prime-cycle.md#how-many-multipliers-can-miss-the-same-prescribed-residue)

Let \(W_p\) count the roots of all the selected \(P_i\) at \(p\). Each averages \(1+o(1)\) roots over the dyad, uniformly: its splitting field degree is at most \((O(m))!\), and a prime of ramification divides the discriminant of that polynomial. The latter has log absolute value \(O(m\ln(2m))\) by the Vandermonde bound and the bounded measure. As in (6), the log field discriminant is at most the field degree times \(O(m\ln(2m))\), and its quadratic subfields have conductor \(\exp(O(m\ln(2m)))\) or smaller. Choosing \(c_2\) sufficiently small makes the parameters at most \(Q^{1/3}\); normal Chebotarev then gives the uniform mean by transitivity. Consequently \(\mathbb E W_p\gg m^2\) and \(W_p=O(m^3)\) deterministically.

Discard primes at which some seed root has order at most \(\sqrt p\). Below \(\sqrt X/Q\), summing the norms of \(\beta_i^j-1\) over \(j\) and the \(O(m^2)\) seeds costs \(O(m^2/Q^2+m^3/(\sqrt X Q))\) in dyadic proportion. The remaining range is the single Ford divisor exception in (6), independently of the number of seeds. These costs are \(o(1/m)\).

Set \(U=(\ln V)^2\) and \(Z(p)=\sum_{U<\ell\le V,\,\ell\mid p-1}1/\ell\), with \(\ell\) prime. Expanding \(e^{UZ(p)}\) as a sum over squarefree divisors \(q\) of the primorial through \(V\), every coefficient is nonnegative and every modulus is at most \(Q^{1/4}\). Brun–Titchmarsh gives \(\Pr_p(p\equiv1\bmod q)\ll1/\varphi(q)\), uniformly. Therefore
\[
 \mathbb E_p e^{UZ(p)}
  \ll\prod_{U<\ell\le V}\left(1+\frac{e^{U/\ell}-1}{\ell-1}\right)
  \ll1,
\]
since \(e^{U/\ell}-1\ll U/\ell\) and \(\sum_{j>U}U/j^2\ll1\). Except on a fraction \(O(e^{-U})\), \(Z(p)\le1\). At each remaining prime take strides that avoid all prime factors \(\le U\), as well as the primes in \((U,V]\) actually dividing \(p-1\). Their periodic density is \(\gg1/\ln U\): Mertens gives this bound through \(U\), and the additional product stays bounded below by \(e^{-2Z(p)}\). Their period is at most \(Q^{1/4}=o(S/\ln U)\), so \(\gg S/\ln U\) such exponents occur up to \(S\). They also avoid the fixed irreducibility exclusions.

The mean of \(\sum_{V<\ell\le S,\,\ell\mid p-1}1/\ell\) is \(O(1/V)\) by Brun–Titchmarsh. Except on a fraction \(O(\ln U/V)\), discarding every multiple of those primes still leaves \(\gg S/\ln U\) exponents coprime to \(p-1\), by applying Markov at a sufficiently small constant times \(1/\ln U\). The two coprimality exceptions total \(o(1/m)\). All discarded primes combined thus cost \(o(m^2)\) in \(\mathbb E W_p\), using its deterministic \(O(m^3)\) cap. This leaves expected root count \(\gg m^2\), and a proportion \(\gg1/m\) with at least a fixed positive multiple of \(m^2\) roots. Each retained seed root has one preimage at every retained stride. All these multipliers are distinct, have order \(>\sqrt p\), and miss the prescribed residue. Multiplying by \(S/\ln U\) proves both claims in (9).

## A density-one lower bound from linearly disjoint Salem fields

There is a stronger prime-proportion statement at the narrower width range \(0<C<1/\ln\rho\), where \(\rho=1.324717\ldots\) is the plastic number, the real root of \(T^3-T-1\). Keep the original unrestricted \(Z_p\) and the cap hypotheses of (9). Put \(U=\ln\ln\ln Q\). For each fixed \(\epsilon>0\), there is \(c_{C,\epsilon}>0\) such that
\[
   \liminf_{X\to\infty}
       \Pr_p\!\left\{ Z_p\ge c_{C,\epsilon}\frac{Q}{\ln K}\,U\right\}
                \ge 1-\epsilon .
\]
With an absolute-in-\(\epsilon\) constant depending only on \(C\), one also has
\[
 \Pr_p\!\left\{Z_p\ge
       c_C\,\frac{Q}{\ln K}\frac{U}{\ln(2U)}\right\}
                 \ge 1-O_C(1/U).                                      \tag{10}
\]
In particular \(Z_p/(Q/\ln K)\) tends to infinity in dyadic probability. Here the fields supplying the distinct seed roots have degree \(2\ell\) with \(\ell\equiv11\bmod30\) prime. The two-parameter family in (9) requires no disjointness but has the smaller threshold measure \(H_\triangle\).

We use the irreducible Coxeter Salem polynomial \(E_d\) of degree \(d=2\ell\) from the [Coxeter support estimate and degree-\(2\ell\) fields](../../solved-conjectures/research/lehmer-mahler-measure/when-the-mean-number-of-small-binary-supports-exceeds-log-p.md#divergence-on-a-set-of-primes-of-density-one). Let \(\lambda_d>1\) be its Salem root. The cited results give \(\lambda_d<\rho\), \(|\operatorname{disc}E_d|\ge(c d)^d\), and \([\mathbb Q(\lambda_{2\ell},\lambda_{2q}):\mathbb Q]=4\ell q\) for distinct such primes. For the degree identity the two totally real trace fields have coprime degrees \(\ell,q\), so all pairs of embeddings occur in their compositum. Their respective quadratic radicands have opposite signs at suitable pairs of embeddings. In fact any nonempty product can be made negative by choosing exactly one of its factors negative. This gives independence of the two square classes. Hence the Galois action on pairs of roots of two distinct polynomials is transitive.

Take the source degrees \(d=2\ell\le m=c\ln Q/\ln\ln Q\), where \(c>0\) is fixed sufficiently small. Let \(Z_{d,p}\) denote the number of roots of \(E_d\) modulo \(p\), and put \(W_p=\sum_d Z_{d,p}/d\), \(U_0=\sum_d1/d\). Mertens' theorem in the fixed progression gives \(U_0\sim U/16\). For any one or two different seeds their joint splitting field has degree at most \((\lfloor m\rfloor !)^{2}\), and all ramified primes divide one of the two polynomial discriminants, whose logarithms are \(O(m\ln(2m))\). As in the proof of (6), normal Chebotarev applies uniformly with relative error \(O(Q^{-5})\) by choosing \(c\) small. Thus \(\mathbb E Z_{d,p}=1+O(Q^{-5})\) and \(\mathbb E Z_{d,p}Z_{e,p}=1+O(Q^{-5})\) for distinct degrees. Since \(0\le Z_{d,p}\le d\), the diagonal contribution to the second moment of \(W_p\) is at most \((1+O(Q^{-5}))U_0\). It follows that \(\operatorname{Var}(W_p)\le U_0+o(1)\) and \(W_p\ge U_0/2\) except on a proportion \(O(1/U)\).

The native word count with cap \(K\) at length \(v\ge d\) is at most
\[
                  \bigl[C_0K(1+v/d)\bigr]^d\rho^v
\]
with absolute \(C_0\). Indeed the Coxeter zonotope proof of its binary version adds the fundamental unit cube and sums the enlarged matrix minors. Dilating the original digit segments by \(K\) multiplies any one minor by at most \(K^d\), and the added cube is unchanged. Choose \(S_d=\lfloor c'_C Q/(d\ln K)\rfloor\). For \(r\le S_d\), each lane at width \(\lceil C\ln(2X)\rceil\) has length at least \(d\) eventually. The sum of the lane log counts is at most
\[
   CQ\ln\rho+rd\bigl[\ln(C_1K)+\ln(2+C_1 Q/(rd))\bigr]+O_C(1)
              \le(1-\delta_C)Q .
\]
This follows by monotonicity in \(rd\), since \(C\ln\rho<1\) and \(c'_C\) can be chosen sufficiently small. The same resultant test as in (9) therefore excludes a hit simultaneously at all these roots outside an exponentially small dyadic fraction.

Here distinctness does not require admissibility. Every positive power of a Salem number has the same degree: two conjugates with equal powers would, upon sending one conjugate to the unique conjugate of greatest modulus, make two distinct conjugates have that greatest modulus. Thus roots at two different seed degrees cannot share any positive powers. For a single seed, equality between unequal positive powers of two conjugates is excluded by their distinct positive absolute heights after powering. It follows that \(E_d(T^r)\) and \(E_e(T^s)\) have no common factor unless \(d=e,\ r=s\). Their degrees and log measures give pairwise resultant logarithms bounded by a polynomial in \(Q\). This excludes at most polynomially many dyadic primes for all possible coincidences. The same high-order norm and Ford screens as in (9) cost \(o(1/U)\) for all these seeds.

Finally take a roughness cutoff \(Y\). Mertens and periodicity give \(\gg S_d/\ln Y\) integers up to each \(S_d\) avoiding primes through \(Y\), uniformly if their primorial is \(o(\min_d S_d/\ln Y)\). By Brun–Titchmarsh and Markov the fraction lost to prime divisors of \(p-1\) larger than \(Y\) costs \(O(\ln Y/Y)\) in prime probability: off that set their reciprocal sum through \(\max_d S_d\) is less than a sufficiently small constant times \(1/\ln Y\). Every retained stride then has exactly one preimage for each seed root. Taking \(Y\) sufficiently large and fixed in terms of \(\epsilon\) proves the first assertion, since the total count is \(\gg_C QW_p/(\ln K\ln Y)\). For (10) take \(Y=U^2\). Its primorial is \(Q^{o(1)}\) and \(\min_d S_d=Q^{1-o(1)}\), so the same estimate applies simultaneously, with prime loss \(O(\ln U/U^2)\) in addition to the variance bound.
