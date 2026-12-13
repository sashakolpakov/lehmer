# Reading a small Mahler measure from the first failure of binary relations

Let \(p\) be an odd prime, \(q=\ln p\), \(n=\lceil\log_2p\rceil\), and \(x\in\mathbb F_p^\times\) of order greater than \(\sqrt p\). For each width \(j\), take the integer polynomials \(U-V\) from every pair of distinct binary words of width \(j\) having equal sums at \(x\). Strip their initial powers of \(T\), normalize leading signs, and let \(G_j\) be their monic gcd in \(\mathbb Z[T]\). Use \(G_j=0\) for the empty collection. Define
\[
           T(p,x)=\min\{j:G_j(x)\ne0\bmod p\}.                         \tag{1}
\]
The criterion uses only the signed differences in the original prime and integer polynomial arithmetic. It tests whether a common algebraic factor still describes *all* the observed collisions. In particular it differs from the time of the first collision between distinct binary words. The gcd at width \(n\) is nonzero because \(2^n>p\). The minimum in (1) is always finite. If \(t\) is the order of \(x\), the polynomials \(T^t-1\) and \(\sum_{i=0}^{p-1}T^{it}\) are coprime signed returns, so failure occurs by width \((p-1)t+1\) even at small primes.

Write \(E=-\ln\Pr(U(x)=V(x))\) for independent fair binary words at width \(n\), and \(v=E/n\). Set
\[
             b_n=\frac{\ln\ln n\ \ln\ln\ln n}{\ln n}
\]
for sufficiently large \(n\). Fix \(0<\kappa<\ln2\). At **every** sufficiently large prime with \(v\le\kappa b_n\), there is at least one monic irreducible factor of \(G_n\) vanishing at \(x\bmod p\). All such factors are nontorsion unit polynomials. Let \(H_*\) be the least of their logarithmic Mahler measures. Uniformly for these marks,
\[
        1-\frac{\kappa}{\ln2}-o(1)
              \ \le\ \frac{H_* T(p,x)}{\ln p}\ \le\ 1+o(1).             \tag{2}
\]
Consequently whenever \(v=o(b_n)\),
\[
                       H_*=(1+o(1))\frac{\ln p}{T(p,x)}.                \tag{3}
\]
There is no discarded set of primes. Under the stronger condition in (3), this determines the leading constant in how long exact agreement persists, for moving degrees and signatures.

## The finite upper bound

For \(j\ge n\), \(G_j(x)=0\bmod p\) holds precisely when some irreducible factor \(P\mid G_n\) with \(P(x)=0\bmod p\) divides every return at width \(j\). In that case binary words have exactly the same equivalence classes at \(x\) and at a complex root of \(P\). Divisibility gives one implication, reduction at \(x\) the other. Once the test fails it continues to fail. All factors have degree \(<n\) and unit constant term. A cyclotomic factor would have order \(O(n^2)\) at each of its reductions, by the elementary lower bound for Euler's totient, contrary to the hypothesis for large primes.

The number of binary endpoints at a native factor of logarithmic measure \(H\) is at least \(\exp(j I(H))\), where \(I\) is increasing and \(I(H)=H+O(H^2)\) at zero. The maximum atom bound implies this by summing the atom probabilities. While a marked factor still describes the partition, all these endpoints inject into \(\mathbb F_p\). Thus, whenever \(H_*\) is defined,
\[
                T(p,x)\le \lfloor q/I(H_*)\rfloor+1 .                  \tag{4}
\]
This also proves finiteness of (1), since failure at width \(n\) already bounds \(T\) if no initial factor exists. [Native atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## What the difference sets force in the prime field

There is also an upper bound for (1) entirely in terms of difference sets in \(C_p\). It applies to arbitrary disjoint sets \(I_1,\ldots,I_k\) of exponents among the first \(j\) sites. Let \(D_i\) consist of all differences of two binary subset sums on \(I_i\), evaluated at \(x\). Then
\[
 T(p,x)>j\quad\Longrightarrow\quad
                         \sum_{i=1}^k(|D_i|-1)\le2(p-1).                \tag{5a}
\]
To see this when a nonzero return already exists, take a common marked factor and a root \(\alpha\) of it. For every pair \(\{h,-h\}\) of nonzero residues in \(D_i\), choose opposite signed words on \(I_i\) representing these residues. Their values at \(\alpha\) are nonzero because their reductions are nonzero. On the finite-dimensional rational vector space spanned by all their native values choose a real linear functional nonzero on all the chosen values (equivalently, extend scalars to \(\mathbb R\) and avoid finitely many hyperplanes). Select the member of each pair with positive functional, and adjoin zero, forming \(B_i\) of size \(1+(|D_i|-1)/2\). The same construction works before any return exists by evaluating at a transcendental real number, since a nonzero word cannot return at \(x\) in that window.

Zero has only its all-zero representation in \(B_1+\cdots+B_k\). Otherwise the chosen signed words combine on disjoint sites to a modular return of strictly positive native functional, a contradiction. Remove zero from any nontrivial \(B_i\). The sum of the resulting sets omits zero and has at least \(\min(p,\sum_i|B_i|-k)\) elements by Cauchy–Davenport. This gives (5a); all singleton sets give the claim directly. The same proof requires only that the binary partition have a realization by real linear sums of the original bits. Geometric powers in the realization are one sufficient condition.

For \(k\) consecutive blocks of equal length \(b\), set \(D_b=S_b(x)-S_b(x)\). Multiplication by the block offset is a bijection, so (5a) gives the computable bound
\[
 T(p,x)\le b\left(1+\left\lfloor
                 \frac{2(p-1)}{|D_b|-1}\right\rfloor\right)
                 \qquad(b\ge1).                                        \tag{5b}
\]
For instance \(|D_b|>(2p+1)/3\) forces failure by width \(3b\). A simpler useful bound holds if the binary sums themselves cover the group at width \(b\). Choose one representing word for each residue \(a\). Exact lifting one step further would give native evaluations \(f(a+x^b)=f(a)+\alpha^b\) for all \(a\). Following the cycle gives \(p\alpha^b=0\), hence \(T(p,x)\le b+1\). The factor two in (5a) is sharp for general multipliers: at \(x=1\), distribute \(p-1\) sites into blocks each of length at most \((p-1)/2\). Equality holds and the characteristic-zero value \(1\) still realizes every collision. This sharpness example has order one.

For high-order multipliers, an inverse sumset theorem strengthens this bound by an amount accumulating over disjoint block pairs. Write \(a=(|D_b|+1)/2\). If \(a\ge1000\), \(k\ge3\), and \(x^b\notin\{1,-1\}\), then
\[
 T(p,x)>kb\quad\Longrightarrow\quad
        k(a-1)+\lfloor k/2\rfloor\,a/20 < p-1.                         \tag{5c}
\]
For three blocks, in particular, \(|D_b|\ge 1+40(p-1)/61\) suffices to force failure by width \(3b\) in this range. The same implication holds for any real linear model realizing the binary partition.

Here are the details. The original bound gives \(p\ge3a-2\). For two consecutive oriented sets \(A,B\) of size \(a\), their symmetrizations \(A\cup(-A)\) and \(B\cup(-B)\) are nonzero-scalar multiples of \(D_b\) differing by dilation \(y=x^b\). Put \(e=|A+B|-(2a-1)\). Suppose \(e\le a/20\). Cauchy–Davenport gives \(e\ge0\). Since \(a\ge1000\) and \(p\ge3a-2\),
\[
       2a-1+e\le 2.0527a-3,\qquad
       2a-1+e\le p-9(e+2).
\]
Grynkiewicz's inverse theorem puts \(A,B\) inside arithmetic progressions with a common step and length at most \(a+e\). Each contains zero, so their symmetrizations belong to the same centered interval \(J\) in that step, of size \(M=2a+2e-1<p\). In particular \(|J\setminus yJ|\le 2e\), since \(B\cup(-B)\) belongs to both intervals and has \(2a-1\) elements. [Grynkiewicz, Theorem 1.3](https://arxiv.org/pdf/2402.15028#page=8)

In any unit step coordinates write \(r=|J\setminus yJ|\). The translation defect \(b_J(t)=|J\setminus(J+t)|\) of an ordinary cyclic interval is \(\min(|t|_p,M,p-M)\), where \(|t|_p\) is the least absolute residue. The symmetric difference triangle inequality gives \(b_J(yu)\le b_J(u)+2r\). If \(\min(M,p-M)>6r+2\), taking \(u=1\) gives \(s=|y|_p\le2r+1\). If \(s\ge2\), choose \(u=\lfloor2r/(s-1)\rfloor+1\). Then \(u+2r<su\le6r+1\), so \(b_J(yu)=su>b_J(u)+2r\), a contradiction. Hence \(y=\pm1\). For the present \(J\), both \(M\) and \(p-M\ge a-1-2e\) exceed \(12e+2\), so the lemma applies and contradicts the assumption on \(x^b\).

Thus every adjacent pair gives \(e>a/20\). Group \(\lfloor k/2\rfloor\) disjoint pairs, replacing each by its sumset and leaving any unpaired block alone. The only zero sum from these sets is still the all-zero tuple. Removing zero from one nontrivial set and applying Cauchy–Davenport as before proves (5c). The argument improves a density bound once a block already has many differences; it supplies no lower bound of positive density for a block of logarithmic width.

In fact the interval argument yields growth of the **ordinary binary support at successive widths**, with no model hypothesis. Whenever \(A\subset\mathbb F_p\), \(1000\le a=|A|\le p/3\) and \(y\ne0,\pm1\),
\[
                       |A+yA|>2.05a-1\ \ge2.049a.                     \tag{5d}
\]
Otherwise the same inverse theorem puts \(A,yA\) inside two progressions of common step and length at most \(a+e\), where \(0\le e=|A+yA|-2a+1\le a/20\). Their difference sets \(D=A-A\) and \(yD\) lie in the same centered interval \(J\) of size \(2a+2e-1\), irrespective of the translations of the original progressions. Since \(|D|\ge2a-1\), this again gives \(|J\setminus yJ|\le2e\) and contradicts interval rigidity.

Take \(A=S_b(x)\), \(y=x^b\). Then \(A+yA=S_{2b}(x)\) exactly. With \(r\ge0\), \(|S_b(x)|\ge1000\), and \(x^{2^i b}\ne\pm1\) for \(0\le i<r\), iteration gives
\[
       |S_{2^r b}(x)|\ \ge
              \min\{p/3,\ (2.049)^r |S_b(x)|\}.                       \tag{5e}
\]
The sumsets increase with width, so passing \(p/3\) early also proves (5e). The same iteration works for the actual difference sets because \(D_{2b}=D_b+x^bD_b\). If \(T(p,x)>kb\), \(k\ge8\), \(|D_b|\ge1000\), and the indicated powers through width \(kb\) avoid \(\pm1\), this gives, with \(\gamma=\log_2(2.049)>1\),
\[
            |D_b|(k/16)^\gamma < 1+(p-1)/4 .
\]
Indeed choose \(r=\lfloor\log_2(k/8)\rfloor\). The mask inequality (5a) bounds \(|D_{2^r b}|\le1+(p-1)/4<p/3\). Therefore none of the preceding iterations hit the cutoff and \(2^r>k/16\). At high multiplicative order the power condition is automatic for all widths at most any fixed multiple of \(\ln p\) for large \(p\). The factor in (5e) multiplies once per **doubling** of width, so its contribution alone grows as a power of the width.

## Resultant and degree bounds

There is also a degree-sensitive lower bound for two observed supports that works **even after (1) fails**. Let \(G_{kb}\) be nonzero, put \(d=\deg G_{kb}\), and take \(1\le r\le\min(b,d)\), \(k\ge2\). Then
\[
 |S_{kb}(x)|\ \ge \left[|S_b(x)|^{1/r}+(k-1)|S_{b-r}(x)|^{1/r}\right]^r
 \ \ge\ \left(\frac{k+1}{2}\right)^r |S_b(x)|.                       \tag{5f}
\]
Here \(d\) counts *all* factors and multiplicities of the gcd. The assertion makes no assumption on whether \(G_{kb}(x)=0\bmod p\).

To see this, lift power site \(i\) to \((x^i,\alpha^i)\) in \(\mathbb F_p\times\mathbb Z[T]/(G_{kb})\), with \(\alpha\) the class of \(T\). Projection onto the first coordinate preserves, in both directions, every binary equality on every mask in the window. Indeed every difference returning at \(x\) is a multiple of \(G_{kb}\), and the first coordinate prevents any extra equivalence. Consecutive \(r\) sites generate a free additive group of rank \(r\) because their second coordinates are independent over \(\mathbb Q\). Multiplication by \(\alpha\) is invertible since the gcd is monic with unit constant term.

Use the first block of \(b\) sites in full. Reserve \(r\) consecutive sites from each subsequent block for a free binary cube \(C_r\) and let the other \(b-r\) sites vary. For finite nonempty \(U,V\) in an abelian group containing this free cube, the discrete Brunn–Minkowski inequality gives \(|U+V+C_r|^{1/r}\ge |U|^{1/r}+|V|^{1/r}\). In one coset it follows by thickening with unit cells. The general case follows by applying the one-coset bound to a largest occupied coset of one set and all occupied cosets of the other, in both orders. Iterating proves the first bound in (5f). The second follows from \(|S_b|\le2^r|S_{b-r}|\). Thus the measured change in support between the two widths constrains even factors invisible at the selected residue. [Cube inequality on arbitrary cosets](a-volume-radius-descent-for-the-binary-support-on-adjacent-power-lanes.md#using-only-the-original-sites)

### Estimating the first failure

Three previous estimates enter. First the all-prime inverse theorem at \(v=o(1)\) supplies a monic irreducible marked nontorsion unit \(P_0\) of log measure \(H_0=O(v)\). The congruence estimate on the powers of a nontorsion unit, including powers that lower the degree, gives
\[
           \deg P_0\le (2+o(1))
                     \frac{nv}{\ln(1/v)\ln\ln(1/v)}.                  \tag{5}
\]
Here the comparison of the full modular collision probability with the native probability is at the original width. The same degree bound holds for **any** nontorsion factor that exactly describes the original partition: its native collision exponent is \(E\), its degree \(d\) satisfies \(d\ln2\le E\) by conditioning on the independent first \(d\) sites, and the native congruence estimate applies directly. [All-prime marked polynomial and collision comparison](../../solved-conjectures/research/lehmer-mahler-measure/what-many-simultaneous-power-relations-cost-in-one-binary-word.md) · [Degree bound and its leading constant](common-precision-layers-of-congruent-power-relations.md)

Second, for an irreducible marked polynomial \(P\) of degree \(d\), log measure \(H\), and a signed word \(W\) of width \(j\) with nonzero resultant, the reflected-root estimate gives
\[
 \ln|\operatorname{Res}(P,W)|
 \le (j-1)H+\tfrac d2\ln j+
       \tfrac d2\ln\!\left[C\left(1+(j/d)(\ln(2j)+H)\right)\right].    \tag{6}
\]
Third, the degree-uniform lower bound of Dobrowolski gives \(\ln(1/H)=O(\ln\ln n)\) whenever \(0<H=o(1)\) and \(d<n\). Bounded degrees can be absorbed in the constant. Thus if \(d=O(n/\ln n)\), uniformly for \(n\le j\le 2q/H\), (6) yields
\[
             \ln|\operatorname{Res}(P,W)|
                         \le jH+\tfrac d2\ln n+o(q).                   \tag{7}
\]
In fact \(\ln j=\ln n+O(\ln\ln n)\), and the other error is bounded by \(O(d\ln(n/d)+d\ln\ln n)=o(n)\). A return at \(x\) forces \(p\) to divide the resultant unless \(P\mid W\). [Reflected resultant estimate, (3)](../../solved-conjectures/research/lehmer-mahler-measure/exact-word-relations-from-a-reflected-resultant-bound.md#evaluating-a-bounded-word-on-a-full-conjugacy-class) · [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

For \(v\le\kappa b_n\), (5) gives \((\deg P_0)\ln n/(2q)\le\kappa/\ln2+o(1)\): the denominator \(\ln(1/v)\ln\ln(1/v)\) is at least \((1-o(1))\ln\ln n\,\ln\ln\ln n\). Applying (7) at \(j=n\), with \(H_0=o(1)\), bounds every nonzero resultant strictly below \(p\) in absolute value. Thus \(P_0\mid G_n\), so \(H_*\) is defined and \(H_*\le H_0=o(1)\).

Choose a marked factor attaining \(H_*\), of degree \(d_*\). Its exact original partition gives (5) for \(d_*\). For fixed \(\epsilon>0\), every width with
\[
          n\le j\le
             \big(1-d_*\ln n/(2q)-\epsilon\big)\,q/H_*
\]
has all its returns divisible by that factor, by (7). The interval is nonempty for small enough \(\epsilon\) and large \(n\). Taking the lower limit followed by \(\epsilon\downarrow0\), and combining with (4), proves (2). If \(v=o(b_n)\) then \(d_*\ln n=o(q)\), proving (3). This argument retains the observed degree if it gives a better bound than (5).

## A fixed Salem number gives a second term

For a fixed Salem number \(1<\beta<\sqrt2\) of degree \(d\), with \(H=\ln\beta\), (1) has the more precise form
\[
              T(p,x)=\frac{\ln p-(d-2)\ln\ln p}{H}+O_\beta(1)           \tag{8}
\]
at every sufficiently large prime reduction \(x\) of \(\beta\). In this fixed-source statement no lower bound on the order of \(x\) is necessary.

Indeed every signed word \(W\) at width \(j\) has absolute norm at \(\beta\) bounded by \(C_\beta e^{jH}j^{d-2}\), by bounding it at the expanding real, contracting real, and unit-circle conjugates. Every nonzero native value remains nonzero modulo the chosen root if that bound is below \(p\). In the other direction the native binary support is at least \(c_\beta e^{jH}j^{d-2}\), hence cannot inject into \(\mathbb F_p\) once this exceeds \(p\). To ensure (1) measures the failure for this same source, fix a nonzero native signed relation once and for all. Such a relation exists since the native support is \(O_\beta(e^{jH}j^{d-2})<2^j\) at large \(j\). Every marked candidate at width \(n\) divides this fixed relation. Any different irreducible factor has nonzero resultant with the polynomial of \(\beta\), so it can be marked at the same \(x\) at only finitely many primes. For the remaining primes only the polynomial of \(\beta\) can describe the partition at widths \(j\ge n\). Inverting the two bounds gives (8). [Two-sided native binary support estimate](../../solved-conjectures/research/lehmer-mahler-measure/many-distinct-binary-sums-at-every-prime-reduction-of-a-salem-number-below-the-square-root-of-two.md)

The right side of (3) involves ordinary binary words only. A uniform upper bound for \(T(p,x)/\ln p\) at high order would imply a positive Mahler gap: a fixed algebraic unit with arbitrarily small positive log measure would have arbitrarily long faithful reductions by the elementary norm bound \(j^d e^{(j-1)H}\). High-order reductions exist for such a fixed unit on a positive proportion of each large prime dyad by the degree-one prime count and the norms of its small powers minus one. Conversely a gap bounds (1) uniformly by (4), or by \(n\) when there is no marked factor there. The estimates above determine the statistic in specified regimes; they do not bound it uniformly over all high-order multipliers. [High-order reductions of a fixed small unit](how-many-sites-a-pair-of-equal-sums-must-omit.md#preserving-all-binary-equalities-with-linearly-many-residue-classes)
