# How many radicals can stay near the limiting dissociated rank?

For a nonzero field element \(z\), let \(r_j(z)\) be the largest number of positions among \(1,z,\ldots,z^{j-1}\) whose binary subset sums are distinct. Put \(r_0=0\) and \(\kappa(z)=\lim_{j\to\infty}r_j(z)/j\). At a fixed nontorsion algebraic unit write \(d=[\mathbb Q(z):\mathbb Q]\). A full radical is a solution \(\beta^b=z\) with \([\mathbb Q(\beta):\mathbb Q(z)]=b\).

For every \(n\ge b\), if a full radical satisfies \(r_n(\beta)\le\delta n\) with \(0<\delta<1\), then \(\kappa(z)<\delta\) and
\[
     b\le n\min\!\left(\frac{\delta}{d},
                     \frac{\delta-\kappa(z)}{1-\kappa(z)}\right).       \tag{1}
\]
Thus the number of admissible denominators contracts at least linearly at the intrinsic rank threshold, uniformly in the source, its degree and its height. The same restriction holds for original prime multipliers whenever the indicated rank threshold lifts. Below we give an exact dyadic prime-mean count for each fixed seed, a finite-prime upper bound at one exact order and an example where the linear order of vanishing is attained.

## Sharing one site between consecutive intervals

In any list of nonzero elements in an abelian group, let two intervals share just one site, with value \(v\). The rank of their union is at most the sum of their ranks minus one. To prove this take a dissociated subset of the union. If it contains the shared site, the two intersections count it twice. Otherwise these intersections have disjoint supports. If neither can adjoin the shared site, both represent \(v\) as a signed sum of their own entries. Subtract the two representations to obtain a nontrivial signed zero on the dissociated set. Nonvanishing of \(v\) rules out empty representations.

For consecutive powers multiplication by a nonzero scalar preserves rank. Hence \(s_j=r_{j+1}-1\) is subadditive for \(j\ge1\). Fekete's lemma, also applied to ordinary disjoint blocks, gives
\[
 \kappa=\inf_{j\ge1}r_j/j=\inf_{j\ge2}(r_j-1)/(j-1),
 \qquad r_j\ge 1+(j-1)\kappa\quad(j\ge1).                            \tag{2}
\]
The inequality applies even to a finite prefix against any longer word: for \(N=1+a(j-1)+r\), \(0\le r< j-1\), one has \(r_N\le1+a(r_j-1)+(r_{r+1}-1)\). The asymptotic density of a fixed algebraic unit is also the supremum of its periodic dissociation densities. [Periodic approximation and measure lower bound](../../solved-conjectures/research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md)

Write \(n=jb+s\), \(0\le s<b\). Across the residue lanes modulo \(b\), the powers \(1,\beta,\ldots,\beta^{b-1}\) are linearly independent over \(\mathbb Q(z)\). A set of sites is dissociated precisely when each lane is dissociated. Its maximum size is therefore \((b-s)r_j+s r_{j+1}\). When \(b>n\) the entire list is independent. Otherwise (2) in every lane gives \(r_n(\beta)\ge \kappa n+(1-\kappa)b\). The first \(bd\) powers are rationally independent, giving \(r_n(\beta)\ge\min(n,bd)\). These two bounds prove (1). They can be used for any relative degree \(e=[\mathbb Q(\beta):\mathbb Q(\beta^b)]\le b\) in the weaker form
\[
 r_n(\beta)\ge \frac eb\big[\kappa(\beta^b)n+(1-\kappa(\beta^b))b\big]
                       \qquad (b\le n).                                 \tag{3}
\]
Every cyclic interval of \(e\) residues yields \(e\) consecutive independent powers up to multiplication by a scalar and by powers of \(\beta^b\). Choose one of at least the mean total lane length \(en/b\), then apply (2) to its \(e\) lanes. At a full degree (3) recovers (1).

## An upper count at the original prime

On the common good primes for the rank catalogue, let \(x\) have \(n=\lceil C\ln p\rceil\), rank at most \(B\le c_C n\), and order \(>K B\). Choose the native unit \(\beta\) specified by the catalogue, of degree at most \(D\ll_C B/\sqrt{\ln(n/B)}\) and logarithmic Mahler measure \(H\ll_C B/n\). Its native rank equals the observed rank. Write its monic minimal polynomial as \(P(T^b)\), taking \(b\) to be the gcd of the positive exponents in that polynomial. Then \(P\) is irreducible, and \(z=\beta^b\) is a seed of degree \(d=\deg P\), measure \(H\), and full relative degree \(b\). In all preceding statements the rank is invariant under choice of conjugate. For each such seed put
\[
 U_P=\max\!\left(0,\left\lfloor\min\!\left\{
          D/d,\ (B-n\kappa(P))/(1-\kappa(P))\right\}\right\rfloor\right)
 \quad(\kappa(P)<1),
\]
using zero for \(\kappa(P)=1\). At any prescribed order the number of these observed marks is at most \(\sum_P r_p(P) U_P\), where \(r_p(P)\) counts the distinct nonzero reduction roots. Indeed for a seed residue of order \(s\), a generator of the prescribed order \(q\) can contribute only if \(q=st\). Its denominator is \(b=tu\) with \((u,s)=1\); for each \(u\le U_P/t\) there are at most \(t\) preimages of the prescribed \(t\)-th power in the unique order-\(q\) subgroup. Across all orders, replace \(U_P\) for each root separately by \(U_P\#\{t\le U_P:t\mid(p-1)/s\}\). These are upper bounds even when some admissible seeds or exponents represent the same residue. The dyadic exceptions are those in the rank catalogue. At every eligible prime the same conclusion uses the available ceiling for the chosen native rank instead of \(B\), e.g. \((2+o_C(1))B\) when \(B/n\to0\), or \(B\) unchanged under the stated exact all-prime rank cutoff. [Catalogue and common good-prime set](dissociated-original-sites-from-several-prime-directions.md#counting-small-rank-multipliers-at-a-prime-and-across-a-dyad) · [All-prime rank comparison](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md) · [Exact order fibers](../../solved-conjectures/research/lehmer-mahler-measure/counting-exceptional-multipliers-of-one-prescribed-order.md#counting-the-preimages-of-one-seed)

## Exact contribution from one fixed seed

For a fixed monic nontorsion unit polynomial \(P\), suppose \(P(T^b)\) is irreducible for every \(b\ge1\). Use \(n=\lceil\log_2 p\rceil\) and fix \(0<\delta<\ln2/\ln3\). Let \(N_p\) count distinct residues arising at some \(1\le b\le n\) with \(P(x^b)=0\), \(\operatorname{ord}_p(x)>\sqrt p\), and \(r_n(x)\le\delta n\). Write \(\mathbb E_X\) for the prime mean on \((X,2X]\). For \(0<t\le1\) and \(j=\lfloor 1/t\rfloor\) set
\[
 R(t)= (r_{j+1}-r_j)+\big(r_j-j(r_{j+1}-r_j)\big)t.
\]
Then
\[
 \lim_{X\to\infty}\mathbb E_X\frac{N_p}{n}
  = |\{0<t\le1:R(t)\le\delta\}|
  \le \min\!\left(\delta/d,\frac{(\delta-\kappa)_+}{1-\kappa}\right)    \tag{4}
\]
when \(\kappa<1\), with zero when \(\kappa=1\). It is positive precisely for \(\delta>\kappa\), since \(R(t)\to\kappa\) at zero. This count concerns the full packet of this fixed seed.

For the threshold comparison choose at every \((n,b)\) with \(b\le n\) one native independent mask of size \(\min(r_n(\beta),\lfloor\delta n\rfloor+1)\). Each nonzero signed word on that mask has nonzero integral norm of log magnitude at most \(bd\ln(2n)+nH(P)\); it eliminates only \(O_P(\ln(2n))\) dyadic primes. The at most two possible widths, all \(b\le n\) and fewer than \(3^{\delta n+1}\) words per mask cost \(o(X/\ln X)\) exceptional primes. On the others, the modular and native tests agree. The latter is exactly \(R(b/n)\le\delta\). Distinct positive exponents have disjoint root sets off the dyadic prime divisors of their pairwise nonzero resultants, of polynomial total logarithm in \(\ln X\). For the original seed, removing all roots of order \(\le\sqrt X/\ln X\) costs \(o(X/\ln X)\) primes by summing \(\ln|N(z^j-1)|\le d\ln2+jH(P)\). Orders from there through \(\sqrt{2X}\) divide \(p-1\) in the near-square-root divisor interval, which costs a further \(o(X/\ln X)\) by the shifted-prime bound. All preimages then have order \(>\sqrt p\). [Near-square-root shifted-prime exclusion](which-frobenius-data-survive-all-power-tests-of-a-moving-low-rank-catalogue.md)

The prime-mean distribution of the exponents \(b/n\) is uniform on the unit interval, and its random normalized mass is uniformly integrable, so deleting those prime sets does not affect (4). The original statement with denominator \(\lfloor\log_2 X\rfloor\) gives the version with \(n\) by squeezing the endpoint intervals and the normalizations, since \(n=\log_2 X+O(1)\). On every interval \([a,1]\) the function \(R\) has finitely many affine pieces. It has no constant piece of value below one: \(r_{j+1}-r_j\in\{0,1\}\), and zero slope requires either \(r_j=0\) (impossible) or \(r_j=j\) and increment one. Thus every cutoff in the indicated range is a continuity set. Let \(a\downarrow0\) and apply (1). [Uniformly integrable prime-mean distribution](../../solved-conjectures/research/lehmer-mahler-measure/the-exact-prime-mean-of-binary-power-preimages.md)

## The coefficient at the golden unit

For \(z=\phi=(1+\sqrt5)/2\) the exact ranks are \(r_j=\lfloor j/2\rfloor+1\) for \(j\ge1\). Read a signed difference from the highest site down, updating a running value \(w\mapsto\phi w+c\), \(c\in\{-1,0,1\}\) on a chosen site and \(c=0\) elsewhere. A prefix that can return to zero has \(|w|<\phi\), by the finite remaining geometric tail. Its conjugate satisfies \(|w'|<\phi^2\) by the finite already-read tail. The integral points \(a+b\phi\) in these two strict intervals are \(0,\pm1,\pm(\phi-1)\): subtract the two evaluations to see \(|b|<2\), and check \(b=-1,0,1\).

Before a nonempty return occurs, track the reachable nonzero signs of absolute values \(1\) and \(\phi-1\). From the empty state a chosen site creates \(\{1\}\), another creates \(\{1,\phi-1\}\), and another then permits a return to zero. A vacant site changes these states in the reverse direction, or leaves the empty state empty. This follows by applying the displayed update, using \(\phi(\phi-1)=1\). The three states therefore record heights \(0,1,2\), with a chosen site raising the height and a vacant site lowering it when positive. A successful mask of length \(j\) contains at most \(\lfloor(j+2)/2\rfloor\) chosen sites. For even \(j\) take the first two then alternate vacant and chosen, and for odd \(j\) alternate starting with a chosen site. This proves the formula. The class of \(\phi\) is primitive modulo torsion: a smaller positive unit \(1<w<\phi\) would have either \(2<w+w^{-1}<3\) or \(0<w-w^{-1}<1\) as integer trace. Taking a relative norm in \(T^b-\phi\) therefore forces relative degree \(b\) for every \(b\).

Here \(\kappa=1/2\), and
\[
 R(t)=\tfrac12+t\psi(1/t),\qquad
 \psi(v)=1-\tfrac12\operatorname{dist}(v,2\mathbb Z).
\]
For \(\delta=1/2+\varepsilon\), (4) has the explicit near-threshold asymptotic
\[
       \lim_{\varepsilon\downarrow0}\frac1\varepsilon
       \lim_{X\to\infty}\mathbb E_X\frac{N_p}{n}=2\ln2.                 \tag{5}
\]
Indeed set \(t=\varepsilon y\), so \(0<y\le2\) and the event is \(y\psi(1/(\varepsilon y))\le1\). On any compact interval bounded away from zero the fast phase \(1/(\varepsilon y)\bmod 2\) becomes uniform independently of \(y\): for each nonzero harmonic integrate by parts on any subinterval, where the derivative of \(1/y\) is bounded away from zero. The limiting event has null boundary, and the omitted interval at zero has arbitrarily small length. Integrating first in \(y\) gives \(\tfrac12\int_0^2\psi(v)^{-1}\,dv=2\ln2\). Thus even with height, degree and seed all fixed, a uniform upper of smaller order than the excess above the limiting rank fails.

## The count in every exact order of a fixed packet

Retain the hypotheses of (4), and write \(I_\delta=\{0<t\le1:R(t)\le\delta\}\). On a set of primes of density one the following holds simultaneously at every prime-field root \(z_p\) of \(P\), of order \(s\), and every \(v\mid(p-1)/s\) with \(v\le n\). Put \(q=sv\), and let \(N_{p,z_p,q}\) count distinct elements of order \(q\) and rank at most \(\delta n\) having \(y^b=z_p\) for some \(b\le n\). Then
\[
    \frac{N_{p,z_p,q}}n
       =\frac{\varphi(q)}q\big(|I_\delta|+o(1)\big).                   \tag{6}
\]
In particular the total over all orders for this one residue equals
\(n(|I_\delta|+o(1))\sum_{v\mid(p-1)/s,\,v\le n}\varphi(sv)/(sv)\).
The error inside parentheses is uniform, so the number of divisors does not affect the relative estimate when \(|I_\delta|>0\). If \(\delta\le\kappa\), every one of the counts is zero there. For fixed \(P\) the prime set may be chosen common to all fixed \(0<\delta<\ln2/\ln3\) by countable diagonalization and monotonicity, using continuity of the sublevel lengths.

To prove this, all seed orders exceed \(\sqrt p\) after the exclusions already used in (4). In a dyad put \(N=\log_2 X\), \(V_0=\exp(\sqrt{\ln N})\). The shifted-prime divisor bound used above, now with \(y=N/(2V_0)\) and \(z=2N\), excludes \(o(X/\ln X)\) primes with any divisor of \(p-1\) in \((y,z]\): \(y\to\infty\), \(y\le\sqrt{3X}\) and \(\ln(z/y)/\ln y\to0\). Thus every eligible \(v\le n\) satisfies \(V=n/v\ge V_0\). This simultaneous exclusion is needed because the normalized integer sums below need not approximate lengths at bounded \(V\). [Ford divisor interval estimate and its shifted-prime form](which-frobenius-data-survive-all-power-tests-of-a-moving-low-rank-catalogue.md)

Uniformly for all \(s\mid p-1\), \(V\ge V_0\) and \(a\in[0,1]\), one has
\[
     \#\{k\le aV:(k,s)=1\}
        =V\frac{\varphi(s)}s(a+o(1)).
\]
Indeed set \(W=\sqrt{\ln V_0\,\ln\ln V_0}\), and keep in \(s_0\) the prime powers of \(s\) supported on primes at most \(e^W\). Off \(O(e^{-cW})\) of the primes, the truncated-modulus sieve gives \(s_0\le V_0^{1/4}\) and \(\sum_{\ell\mid(p-1),\,\ell>e^W}1/\ell\le e^{-W/2}\). Counting full periods of \(s_0\) gives error at most \(s_0\). Restoring the removed prime factors changes the count by at most \(V e^{-W/2}\) and the Euler factor by at most \(e^{-W/2}\). The retained Euler product is \(\gg1/W\) by Mertens, so division by \(V\varphi(s)/s\) preserves a uniform \(o(1)\) error. [Truncated-modulus prime sieve](the-typical-number-of-slow-generators-forced-by-one-prime-multiplier.md#counting-presentations-with-a-truncated-modulus)

The threshold rank test in (4) requires \(b/n\in I_\delta\). At exact order \(q=sv\) the possible denominators are \(b=vk\), \((k,s)=1\), and each such \(k\) supplies exactly \(\varphi(q)/\varphi(s)\) generators by unit-exponent reduction modulo \(s\). They are disjoint since \(s>n\). Apply coprime equidistribution on the finitely many intervals of \(I_\delta\cap[a,1]\), allowing finitely many endpoint terms, and then let \(a\downarrow0\) using the same relative bound on the omitted prefix. Multiplication of the result by \(\varphi(q)/\varphi(s)\) proves (6). For an empty sublevel, use the exact native test directly.

A finite witness also gives a packet at a strict improvement on its observed density. If \(r=r_U(z)<U\) and \(c=(r-1)/(U-1)\), then for every \(j\ge1\),
\[
                   r_j\le c j+r(1-c).
\]
Indeed write \(j=1+a(U-1)+w\), \(0\le w<U-1\), use the shared-site upper bound, and note that \(r_{1+w}-c(1+w)\le\min(r,1+w)-c(1+w)\le r(1-c)\). Therefore every preimage at any prime, or any native radical, satisfies \(r_n(y)\le cn+br(1-c)\) for \(b\le n\); for this upper bound no independence between lanes is required. For \(b\le n/(rU)\) the rate is at most \(r/U\), and for \(b\le n/(2rU)\) it is at most \((r/U+c)/2<r/U\). Thus the fixed-seed logarithmic packet lower bound with its quantitative prime proportion applies at this strictly smaller rank threshold. [Prime proportions for arbitrarily large fixed multiples of a logarithmic packet](how-one-low-rank-source-forces-arbitrarily-large-logarithmic-packets.md#starting-with-a-finite-rank-witness)

## The coefficient as the intrinsic rank tends to zero

Let the seeds vary through any sequence with intrinsic densities \(\kappa\downarrow0\). For positive \(\varepsilon=o(\kappa)\), integrality improves the coefficient in the bound for the whole packet:
\[
        \limsup \frac{|I_{\kappa+\varepsilon}|}{\varepsilon}
                             \le \ln 2.                                   \tag{7}
\]
This is uniform in the seeds and degrees. In its prime-mean interpretation (4) the dyadic limit is taken at each seed first. The degree bound \(|I_{\kappa+\varepsilon}|\le(\kappa+\varepsilon)/d\) remains available. The golden seed attains the integer lower envelope used below at every width, though its intrinsic density is fixed at one half.

Write \(A(v)\) for the linear interpolation on \([1,\infty)\) of \(A(j)=1+\lceil(j-1)\kappa\rceil\). Inequality (2) gives \(R(t)\ge tA(1/t)\). In \(t=\varepsilon y\) the event requires \(0<y\le1/(1-\kappa)\) and \(y[A(v)-\kappa v]\le1\) with \(v=1/(\varepsilon y)\). Put \(w=(v-1)\kappa\). Whenever the distance of \(w\) to the nearest integer exceeds \(\kappa\), the two endpoint ceilings on the interpolation interval coincide. Thus \(A(v)-\kappa v=1-\kappa+\lceil w\rceil-w\).

On every fixed real interval \([a,2]\), \(a>0\), the pair \((y,w\bmod1)\) converges in measure distribution to Lebesgue measure times uniform circle measure. Indeed \(w=(\kappa/\varepsilon)/y-\kappa\) and \(\kappa/\varepsilon\to\infty\), so every fixed nonzero Fourier harmonic integrates to zero in the limit on each subinterval by integration by parts. The vanishing neighborhoods of the discontinuities have measure tending to zero by comparison with any fixed neighborhood. Away from them the limiting event is contained in \(y(2-s)\le1\), \(0<s<1\), which has null boundary. Let \(a\downarrow0\), integrate first in \(y\), and obtain \(\int_0^1(2-s)^{-1}ds=\ln2\).
