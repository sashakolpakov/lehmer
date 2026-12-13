# How much binary growth one autocorrelation value retains

For a binary polynomial \(U\) on sites \(0,\ldots,n-1\), put
\[
 C_U(T)=U(T)U(T^{-1}),\qquad
 D_n(x)=\{C_U(x):U\text{ binary of width }n\},\qquad
 S_n(x)=\{U(x): U\text{ binary of width }n\}.
\]
The coefficient of \(T^j\), for \(j>0\), counts occupied pairs at distance \(j\). At a nonzero finite-field point, \(C_U(x)\) is computed in the field. On the unit circle it is the squared modulus of \(U\).

For every prime and every \(x\ne0\), with \(n\ge2\),
\[
 \tfrac12\sqrt{|S_n(x)|}\ \le\ |D_n(x)|\ \le\ |S_n(x)|^2 .             \tag{1}
\]
Indeed choose \(U\) on the last \(n-1\) sites. The two measurements \(C_U(x)\) and \(C_{U+1}(x)\) determine the product and the sum of \(U(x),U(x^{-1})\). A quadratic has at most two distinct roots in any characteristic. This gives \(|S_{n-1}(x)|\le2|D_n(x)|^2\), and adding a bit at site zero at most doubles the support. For the upper bound, reversal gives \(|S_n(x^{-1})|=|S_n(x)|\). Consequently the original uniform exponential-support question has precisely the same prime and multiplier quantifiers when stated with \(D_n\).

Two finite refinements follow from the symmetries of the cube. With \(Y=|S_n(x)|\), the upper bound is \(Y(Y+1)/2\), since \(x^{n-1}C_U(x)=U(x)U^*(x)\) for the width-\(n\) reversed word \(U^*\). If \(s=1+x+\cdots+x^{n-1}\ne0\), put \(s'=1+x^{-1}+\cdots+x^{1-n}=x^{1-n}s\). The measurements for \(U\) and its bitwise complement, divided by \(ss'\), are \(ab\) and \((1-a)(1-b)\) with \(a=U(x)/s,\ b=U(x^{-1})/s'\). They recover the unordered pair \(\{a,b\}\). Thus \(|D_n(x)|\ge\sqrt{Y/2}\) in this case, in particular whenever \(\operatorname{ord}_p(x)>n\).

## Uniform multiplicity at a reciprocal unit

Let \(\alpha\) be a nontorsion reciprocal algebraic unit of degree \(d\), \(H=\ln M(\alpha)\), \(K=\mathbb Q(\alpha)\), and let \(\iota\) take \(\alpha\) to \(\alpha^{-1}\). Write
\[
 A=2\big((n-1)H+d\ln n\big),\qquad
 L=C\left(d+\frac{A}{\ln(2+A/d)}\right)
\]
with an absolute constant \(C\). Among the **distinct endpoints** \(u=U(\alpha)\), every value of \(u\iota(u)\) has multiplicity at most \(e^L\). In particular
\[
         e^{-L}|S_n(\alpha)|\le |D_n(\alpha)|\le |S_n(\alpha)| .       \tag{2}
\]
The multiplicity bound holds for every subcollection of endpoints. Under any law on the input words, replacing the endpoint by its relative norm decreases its Shannon entropy by at most \(L\). The same holds for collision entropy, by applying Cauchy–Schwarz in each norm fiber.

Here are bounds with the degree dependence explicit. A nonzero endpoint has
\[
   \sum_{\sigma:K\hookrightarrow\mathbb C}\ln^+|\sigma u|
        \le (n-1)H+d\ln n=A/2 .
\]
The sum of the negative parts is at most the sum of the positive parts because its absolute field norm is a positive integer. Fix \(t=u\iota(u)\ne0\). In the ring of integers the ideal \((u)\) divides \((t)\), and \(\ln |N_{K/\mathbb Q}t|\le A\).

For any integral ideal of log norm at most \(A\), its number of ideal divisors is at most \(\exp(O(d+A/\ln(2+A/d)))\). To see this put \(v=A/d\). Bounded \(v\) follows from \(\prod (e+1)\le 2^{\sum e}\) and \(\sum e\le A/\ln 2\), where \(e\) runs over the prime ideal exponents. For \(v\ge4\), at most \(d\sqrt v\) prime ideals have norm at most \(\sqrt v\), since at most \(d\) lie above each rational prime. By concavity, the sum of \(\ln(1+e)\) on these ideals is at most \(d\sqrt v\,\ln(1+\sqrt v/\ln2)\). On the remaining prime ideals their total exponent is at most \(2A/\ln v\). Together these bounds are \(O(A/\ln(2+v))\). This uses the usual unique ideal factorization in the ring of integers. [Ideal norms and prime decomposition](https://www.math.columbia.edu/~gyujinoh/Spring2024/ANT.pdf)

For a fixed ideal, partition the possible generators \(u\) by rounding each \(\ln|\sigma u|\) down in intervals of length \(1/8\), and each argument in intervals of length at most \(1/8\). The logarithm indices have total absolute value at most \(8A+d\). Stars and bars, the signs of the indices, and the argument bins give at most \(\exp(O(d\ln(2+A/d)))\) possibilities. Two generators in the same cell have unit ratio \(u/v\) with \(|\sigma(u/v)-1|<1\) at every embedding, by the chosen bin widths. Integrality of \(u/v-1\) forces it to be zero. Combining the two estimates proves (2), since \(d\ln(2+A/d)\ll d+A/\ln(2+A/d)\). The zero norm has just the zero endpoint.

The relative norm gives an explicit leading coefficient in this upper bound. As \(v=A/d\to\infty\), uniformly in the field and \(t\),
\[
 \ln\#\{u\in S_n(\alpha):u\iota(u)=t\}
       \le \left(\frac{\ln2}{2}+o(1)\right)\frac{A}{\ln(A/d)}
       \qquad\text{for every attained }t.                              \tag{2a}
\]
For \(t\ne0\), the ideal \(I=(u)\) satisfies \(I\iota(I)=(t)\). At a prime ideal fixed by \(\iota\) its exponent is forced. At a pair interchanged by \(\iota\), the two exponents of \((t)\) have the same value \(e\), and there are only \(e+1\) choices for those of \(I\). The number of candidate ideals is at most the square root of the number of ideal divisors of \((t)\).

To bound that divisor count split at norm \(T=v/(\ln v)^3\). The prime ideals of norm at most \(T\) contribute at most \(dT\ln(1+v/(T\ln2))=o(A/\ln v)\) to its logarithm by concavity. The sum of exponents above \(T\) is at most \(A/\ln T\), giving a further contribution at most \((\ln2)A/\ln T\). Finally the generator bins cost \(O(d\ln(2+v))=o(A/\ln v)\). This proves (2a) for the binary endpoints without requiring attainment of the divisor bound by a single binary norm fiber.

## At the original prime and width

Let \(x\in\mathbb F_p^\times\) be a root of the minimal polynomial of \(\alpha\). For each complex root \(\lambda\) put \(q_\lambda=\min(|\lambda|,|\lambda|^{-1})\), and put \(K_n(q)=\sum_{j=0}^{n-1}q^j\). If
\[
              p>\exp((n-1)H)\prod_\lambda K_n(q_\lambda),               \tag{3}
\]
then reduction preserves both the endpoint partition and the autocorrelation partition of the entire binary cube. Thus (2) and the entropy statements hold with \(\alpha\) replaced by \(x\), including the assertion that evaluating \(C_U(x)\) is a function of \(U(x)\) on these words.

For an endpoint difference, the bound at \(\lambda\) is \(\sum_{j<n}|\lambda|^j=\max(1,|\lambda|)^{n-1}K_n(q_\lambda)\). For \(t=C_U(\alpha)-C_V(\alpha)\), use the **fixed field** \(F=K^\iota\) of degree \(d/2\). Each embedding of \(F\) gives a pair \(\lambda,\lambda^{-1}\) of images of \(\alpha\). In the expansion of \(t\), each ordered pair of sites has coefficient \(U_iU_j-V_iV_j\) of absolute value at most one. Thus at this embedding, with \(r=|\lambda|\), the bound is
\[
    \left(\sum_{j<n}r^j\right)\left(\sum_{j<n}r^{-j}\right)
        =\max(r,r^{-1})^{n-1}K_n(q_\lambda)^2.
\]
The product over pairs is exactly the right side of (3), the same bound as for an endpoint difference. This is at most \(e^{(n-1)H}n^d\). A nonzero difference that vanishes at \(x\) has norm divisible by \(p\). Indeed evaluation on the order \(\mathbb Z[\alpha]\) extends at the level of prime ideals by lying over, and restriction to \(F\) gives a prime ideal above \(p\) there. This proves (3).

For every fixed such unit with \(H<\ln2\), (3) holds at \(n=\lceil\log_2p\rceil\) at all sufficiently large reducing primes. At fixed \(d,H>0\), the discrepancy of the two log counts is \(O_{d,H}(n/\ln n)\), hence they have the same exponential rate. For varying reciprocal units with \(d\ln n=O(nH)\), \(n\to\infty\), the loss in (2) is \(o(nH)\) with absolute bounds, since \(A/d\gg\ln n\). In particular the estimate stays effective at arbitrarily small \(H\) if widths are large enough relative to \(d/H\). This is a relative estimate; a positive lower bound independent of the unit for the rate of either count is still needed.

## The ambiguity in the full autocorrelation

For comparison, the entire formal polynomial \(C_U(T)\) has at most
\[
        n^{1+(\ln 2)/(2\ln\theta)}
\]
binary preimages of width \(n\), where \(\theta>1\) solves \(\theta^3-\theta-1=0\). Trim initial zero sites from a nonzero \(U\). Both extreme coefficients are one. In the unique factorization of \(U(T)T^{\deg U}U(T^{-1})\), the exponents of reciprocal irreducibles in \(U\) are fixed. For a pair of distinct monic reciprocal partners with total multiplicity \(a\) in \(U\), there are at most \(a+1\le2^a\) allocations. Normalize the reciprocal factors to be monic when their constant terms are negative. Smyth's lower bound gives Mahler measure at least \(\theta\) for each nonreciprocal irreducible. Jensen's inequality and Parseval give \(M(U)\le\|U\|_2\le\sqrt n\). Thus the total \(a\) is at most \(\ln n/(2\ln\theta)\). There are at most \(n\) placements of the trimmed word. The zero word contributes a singleton. [Smyth's nonreciprocal bound, equation (15)](https://arxiv.org/abs/math/0701397)

In particular there are at least \(2^n/n^{1+(\ln2)/(2\ln\theta)}\) formal binary autocorrelations. If \(|S_n(x)|=e^{hn}\), some single value of \(C_U(x)\) represents at least \(2^n e^{-2hn}/n^{1+(\ln2)/(2\ln\theta)}\) different formal autocorrelations by (1). At marks satisfying (3), the exponent \(2hn\) in this last denominator improves to \(hn\) by (2). Thus at a slow reciprocal mark, exponentially many distinct full profiles can agree at one sample, even while that sample retains the endpoint growth rate to the precision in (2).

## How many finite-field samples can lose most of the profiles

Put \(\kappa=(\ln2)/(2\ln\theta)\) and \(B_n'=\min(n,3)n^\kappa\). At each prime \(p>n\) and every \(1\le M<2^n/B_n'\),
\[
 \#\{x\in\mathbb F_p^\times: |D_n(x)|\le M\}
 \ \le\ \frac{2(n-1)M}{1-MB_n'2^{-n}}.                                \tag{4}
\]
For a nonzero uniform word \(U\), write \(l,r\) for its numbers of zero bits before the first and after the last occupied site. The extreme nonzero lag determines the trimmed width, including width one. Its formal fiber therefore has at most \((1+l+r)n^\kappa\) words by the same factor count. Set \(l=r=n\) at zero; its singleton fiber also satisfies this bound. Under the unconditioned fair law \(\mathbb E l=\mathbb E r=\sum_{j=1}^n2^{-j}<1\). Thus the mean formal fiber size is at most \(3n^\kappa\), and at most \(n^{1+\kappa}\) by the worst-case bound. Two independent uniform words have formally identical profiles with probability at most \(B_n'2^{-n}\).

On every remaining pair, \(T^{n-1}(C_U-C_V)\) is a nonzero polynomial modulo \(p\), since each integer coefficient has absolute value at most \(n<p\). It has degree at most \(2(n-1)\). Average the number of roots over just these pairs. At a mark in the displayed set their collision probability is at least \(1/M-B_n'2^{-n}\), by Cauchy–Schwarz. This proves (4); the bound is \(4(n-1)M\) if \(M\le2^{n-1}/B_n'\). The same absolute count bounds exceptions in any prescribed collection of orders. At \(n=\lceil\log_2p\rceil\), for example, \(M=p/(\ln p)^2\) gives \(|D_n(x)|>p/(\ln p)^2\) outside \(O(p/\ln p)\) marks for every sufficiently large prime, since \(\kappa<2\).

There is also a bound on specific fibers when the original support is small. Suppose \(n\asymp\ln p,\ \operatorname{ord}_p(x)\ge n\) and \(h=(\ln Y)/n\to0\). For fixed \(0<\delta<1\), every integer \(|s|\le(1-\delta)n\) and either sign,
\[
 \#\{u\in S_n(x):\text{some word }U\text{ with }U(x)=u
                       \text{ has }C_U(x)=\pm x^s\}\ll_\delta hY.       \tag{5}
\]
Reversal places the pair \((U(x),U^*(x))\) in \(S_n(x)^2\), with product \(\pm x^{n-1+s}\). For large \(n\) this exponent lies between \((\delta/2)n\) and \((2-\delta/2)n\). Apply the middle-power hyperbola bound at the given prime. In particular the fiber of \(1\) contains only \(O(hY)\) distinct endpoints, and \(o(1/h)\) such prescribed values cover a vanishing fraction of the support. This endpoint count allows different words at the same endpoint to have different samples. [Reciprocal overlap of the original binary support, (2)](how-inversion-changes-the-boundary-of-the-original-binary-support.md)

## How much fair mass can give a single sample value

At every prime, every \(x\ne0\) and every width, let \(E=-\ln\max_z\Pr(U(x)=z)\) for uniform binary \(U\). Then
\[
       \max_{t\in\mathbb F_p}\Pr(C_U(x)=t)\le3e^{-E/3}.                 \tag{6}
\]
In particular every Rényi entropy of the fair sample, including its Shannon entropy, is at least \(E/3-\ln3\).

Let \(E_j\) be the endpoint exponent of the first \(j\) bits. Each added bit increases it by at most \(\ln2\). Take the first \(m\) with \(E_m\ge E/3\), so \(E_m\le E/3+\ln2\) and \(E_{n-m}\ge E-E_m\). The last inequality follows by requiring each independent block to take a largest-mass value; scaling the tail by a nonzero field element preserves its largest mass.

Split the pair \((U(x),U(x^{-1}))=S+T\) into these independent blocks. Each point mass of \(S\) is at most \(e^{-E_m}\) by projecting onto its first coordinate; the analogous bound for \(T\) is \(e^{-E_{n-m}}\). For \(t\ne0\) let \(\Gamma_t=\{(u,v):uv=t\}\). Two distinct translates of \(\Gamma_t\) meet in at most two points in every characteristic: subtraction gives a nonconstant linear equation, and no line lies in the conic. Put \(q=\Pr(S+T\in\Gamma_t)\), and take a second independent copy \(S'\) of \(S\). Jensen's inequality conditioned on \(T\) gives
\[
    q^2\le\Pr(S+T,S'+T\in\Gamma_t)
          \le e^{-E_m}q+2e^{-E_{n-m}}.
\]
On the diagonal, condition on \(S,T\) and charge the event \(S'=S\) only when \(S+T\in\Gamma_t\). Off the diagonal, \(S,S'\) permit at most two possible \(T\). Solving the inequality yields \(q\le e^{-E_m}+\sqrt2\,e^{-E_{n-m}/2}\le3e^{-E/3}\). When \(t=0\), one coordinate of \(S+T\) vanishes, and each has maximal mass \(e^{-E}\) by reversal. The bound \(2e^{-E}\) covers this case.
