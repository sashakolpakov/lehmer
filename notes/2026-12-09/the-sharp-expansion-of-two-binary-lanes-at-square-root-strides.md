# The sharp expansion of two binary lanes at square-root strides

Let \(S_m(t)=\{\sum_{i<m}e_i t^i:e_i\in\{0,1\}\}\) and \(\lambda=2+\sqrt2\). On each sufficiently large dyad \(X\le p\le2X\), outside at most \(\exp(C\sqrt{\ln X})\) primes, the following holds simultaneously for every integer \(r\) with \(m=\lfloor(\log_2 p)/r\rfloor\ge1\), \(r\ge21m\), and every \(x\in\mathbb F_p^\times\) of order \(>2(rm)^2\). Put \(A=S_m(x^r)\). Then
\[
  |A+xA|=|A|^2
   \quad\text{or}\quad
  |A|=2^m\ \text{ and }\ |A+xA|\ge\lambda^m.                         \tag{1}
\]
In particular \(|A+xA|\ge |A|^{\log_2\lambda}\). The exponent \(\log_2\lambda=1.77155\ldots\) is sharp even at orders \(>p^{1/3}\). For \(r=\lceil5\sqrt{\log_2(2X)}\rceil\), at least \(X^{1-o(1)}\) primes on each sufficiently large dyad have a mark with \(|A|=2^m\) and \(\ln|A+xA|=m\ln\lambda+O(1)\). This density estimate allows the relative proportion of primes to tend to zero.

## An indeterminate and one rational function

Let \(B_m=S_m(Y)\) in \(\mathbb Q[Y]\). For any nonzero \(f\in\mathbb Q(Y)\) different from every signed monomial \(\pm Y^j\),
\[
                      |B_m+fB_m|\ge\lambda^m.                          \tag{2}
\]
Multiplying by \(1/f\) and exchanging the lanes preserves their count, so assume \(t=\operatorname{ord}_0 f\ge0\). Write \(f=Y^t g\) with \(g\) regular and nonzero at zero. Work with the power series there. If \(t\ge m\), the first \(m\) coefficients recover the first word and then the second is determined. If \(g(0)\ne\pm1\), reading coefficients in increasing order determines the two input bits at each overlap, since the four possibilities for their contribution are distinct. Both cases give \(4^m\). Otherwise, after translating the second binary lane by complementing its bits, we may change its sign and arrange \(g(0)=1\). Let \(h\ge1\) be the first index where \(g-1\) has a nonzero coefficient \(a\). Such an \(h\) exists by the signed monomial exclusion.

Read the coefficients in increasing order. At a site shared by the two lanes, write the immediate contribution as \(e+d\). When its value is one, keep both choices of \(d\) available and take \(e=1-d\). This choice is first visible a further \(h\) sites later through \(a d\). In a retained history all earlier resolved bits are fixed and the unresolved choices are independent. At the current site at most one earlier choice is first visible, because the delay is fixed. Every still older bit affecting this coefficient has been resolved.

If there is no unresolved old bit to read, the new outputs \(0,1,2\), after translation by known terms, give two branches with a resolved new bit and one with an unresolved new bit. If the old bit is unresolved, its two contributions differ by \(a\). By relabeling these two choices arrange \(a>0\) in this step, allowing a translation. Select the outputs \(0,2+a\) with resolved new bits and \(1,1+a\) with an unresolved new bit. They are distinct. In each branch the old bit has one fixed value independent of the new choices. Thus all higher coefficients involving the old bit will be known, even if \(g\) has further nonzero coefficients.

Give a history with \(s\) unresolved bits weight \(w^s\), \(w=\sqrt2\). Each overlap multiplies total weight by at least \(2+w\) with a single old choice and at least \((2+2w)/w\) with two. Both factors equal \(\lambda\). The \(t\) initial sites have just the first bit and double the weight at each step. In each of the \(t\) terminal sites only the second bit is new. Keep that bit resolved. With two old choices the set \(\{0,1\}+\{0,a\}\) has at least three outputs. This step multiplies weight by at least \(\min(2,3/w)=2\).

At the end, different histories have different output prefixes. All \(2^s\) completions of one retained history are distinct as rational functions. Their differences equal \((g-1)Y^t\) times the nonzero polynomial of differing unresolved second bits, since the matching first bits are complementary. Thus the cardinality dominates the final total weight, at least \(4^t\lambda^{m-t}\). This proves (2).

## Delayed digits at one complex conjugate

Let \(z\) be complex, \(r\ge3\), \(b=z^r\), and \(B=|b|>6\). Then
\[
                  |S_m(b)+zS_m(b)|\ge\lambda^m.                       \tag{3}
\]
Write \(z'\) for either \(z\) or \(-z\) with \(\operatorname{Re}z'\ge0\). Replacing \(z\) by \(z'\) as multiplier of the second lane only translates the sumset. The digit alphabet \(0,1,z',1+z'\) has diameter at most \(1+|z|\) and minimum spacing \(\min(1,|z'-1|)\), since \(|z|>1\). Also \(1+|z|< B-1\), using \(r\ge3\) and \(B>6\). If the spacing exceeds \((1+|z|)/(B-1)\), the leading differing symbol dominates its lower tail and all \(4^m\) words are distinct.

In the remaining case put \(u=z'-1\ne0\). The preceding inequalities give \(|u|\le(1+|z|)/(B-1)\le(2+|u|)/(B-1)\), so \(|u|\le2/(B-2)\). Choose the least \(h\ge1\) for which \(v=u b^h\) has \(|v|>2/(B-2)\). Then
\[
      \frac{2}{B-2}<|v|\le\frac{2B}{B-2}<B-3,\qquad
                 \min(1,|v|)>\frac{2+|v|}{B-1}.                       \tag{4}
\]
Using zero bits outside the word, the exact digits of the endpoint in decreasing powers \(b^j\) are \(e_j+d_j+v d_{j+h}\), including the \(h\) possible negative exponents. Use the same histories in this decreasing order. At a step with an unresolved old bit, relabel its possible contributions \(0,v\) to give a difference \(v'\) of nonnegative real part. This changes all its choices by a common translation. The two resolved symbols \(0,2+v'\) and the two unresolved symbols \(1,1+v'\) have pairwise distance at least \(\min(1,|v|)\). The three choices for a single old bit are separated by one. All digits of all tapes, including the lower tails, have diameter at most \(2+|v|\) at any site. Hence (4) makes different retained branches disjoint in their final complex values.

After the \(m\) ordinary sites, the remaining choices within a single history also give different values, since their differences are \(u\) times a nonzero signed sum of powers of \(b\) and \(B>2\). They provide at least the terminal weight. The same weight multiplication proves (3).

## Transfer from a prime to the two counts

Any failure of the quadratic maximum at \(x\) gives a genuine mixed relation \(P(x^r)=xV(x^r)\) with \(V(x^r)\ne0\), where \(P,V\) have degree \(<m\) and coefficients \(0,\pm1\). Use \(F(T)=P(T^r)-T V(T^r)\) as a host. Strip its initial monomial and choose a monic irreducible factor \(D\) marked at \(x\). It has unit constant term. For any signed two-lane test \(G(T)\), if \(G(x)=0\) and \(D\nmid G\), \(p\) divides the nonzero integer \(\operatorname{Res}(D,G)\). Its absolute logarithm is \(O(rm\ln(2m))\), since \(M(D)\le M(F)\le 2m\), \(\deg G<rm\), and \(\|G\|_1\le2m\). The number of pairs of hosts and tests is at most \(3^{4m}\), and each host has at most \(rm\) factors. There are \(O(\ln X)\) possible strides, each with at most two possible widths on the dyad. Since \(m\le\sqrt{\log_2(2X)/21}\), the union of the primes dividing these nonzero resultants has size at most \(\exp(C\sqrt{\ln X})\). [Related sieve for fixed strides](a-two-dilate-expansion-test-on-the-original-prime-cycle.md#exceptional-multipliers-and-exceptional-primes)

Off this union take any root \(\alpha\) of \(D\) and set \(\gamma=\alpha^r\). All binary endpoint equalities on both lanes agree at \(\alpha\) and \(x\). The nonzero denominator in the original relation gives \(\alpha=P(\gamma)/V(\gamma)\), hence \(\mathbb Q(\alpha)=\mathbb Q(\gamma)\), of degree \(d\). If \(\alpha\) has finite order \(k\), then \(\varphi(k)=d<rm\) and \(k\le2d^2\). Its reduction cannot have the required order. Thus \(\alpha\) is nontorsion.

If \(d\ge2m-1\), the two-lane partition is exactly the partition at the indeterminate \(Y\) with second multiplier \(f(Y)=P(Y)/V(Y)\). Indeed any other signed relation \(P_1(\gamma)-\alpha V_1(\gamma)=0\) gives \(P_1 V-P V_1\) vanishing at \(\gamma\), of degree at most \(2m-2\), so this cross product vanishes identically. The converse follows by evaluation. The function \(f\) cannot be a signed monomial since \(\alpha=\pm\alpha^{rj}\) would give torsion. Also \(|A|=2^m\) by degree. Apply (2).

If \(d\le2m-2\), Dimitrov's theorem gives a conjugate \(z\) of \(\alpha\) with \(|z|\ge2^{1/(4d)}\). Applying its disk formulation to the reciprocal polynomial gives this expanding conjugate. The stride assumption gives \(|z|^r>2^{21/8}>6\). Thus the first lane has \(2^m\) distinct values by leading-digit domination at this place, and (3) proves (1). [Dimitrov, *The Schinzel–Zassenhaus conjecture*](https://annals.math.princeton.edu/articles/22975)

## Sharpness on the natural prime width

Take \(r=\lceil5\sqrt{\log_2(2X)}\rceil\), and take \(\alpha\) a root of \(T^r-T-1\). Its degree is \(r\) by Selmer's theorem, its logarithmic Mahler measure \(H\) is at most \((\ln3)/2\) by Jensen and Parseval, and \(\gamma=\alpha^r=\alpha+1\) also has degree \(r\). At the widths above \(m<r\), tending to infinity. A two-lane signed relation at \(\gamma\) reduces to a polynomial of degree at most \(m\) in \(\gamma\). Consequently \(|A|=2^m\) and the native two-lane partition agrees with the formal one at \(f(Y)=Y-1\). The corresponding cardinality agrees with that at \(1+Y\) by substituting \(-Y\), flipping alternating bit signs in both lanes and translating. [Selmer, Theorem 1](https://doi.org/10.7146/math.scand.a-10478)

For \(f=1+Y\) a digit is \(e_j+d_j+d_{j-1}\). Given an output prefix the possible values of the last bit \(d_{j-1}\) form a singleton or the full two-point set. From a singleton the next coefficient allows two outputs leaving a singleton and one leaving two choices. From the full set the corresponding numbers are two and two, since its four outputs are consecutive integers. Thus the transition count matrix on these two states is
\[
                  \begin{pmatrix}2&1\\2&2\end{pmatrix}.
\]
Start with a singleton and count the final carry in one or two ways, respectively. The endpoint count is between positive absolute multiples of \(\lambda^m\) by the positive eigenvector \((1,\sqrt2)^\mathsf T\).

Write \(K=\mathbb Q(\alpha)\), \(\Delta_K=\lvert\operatorname{disc}K\rvert\). The power-basis determinant bound gives \(\Delta_K\le r^r e^{(2r-2)H}\). Apply Thorner and Zaman's prime ideal estimate to the trivial extension \(K/K\) at \(X,2X\). Its error relative to the main term tends to zero because \(\ln(\Delta_K r^r)=O(r\ln r)=o(\ln X)\). The main term is \(\operatorname{Li}(x)\), with a possible subtraction of \(\operatorname{Li}(x^\nu)\) for an exceptional zero \(\nu\). Its increment on \([X,2X]\) is comparable to \((X/\ln X)\min(1,(1-\nu)\ln X)\) in the exceptional case by differentiating, and to \(X/\ln X\) otherwise. The main terms at both endpoints are at most a constant times that increment, by integrating the same derivative below \(2X\). Bound (1.4) gives \(1-\nu\ge\exp(-O(r\ln r))\). Thus the dyad supplies \(X^{1-o(1)}\) prime ideals. Removing ideals of higher residue degree costs \(O(r\sqrt X)\), and at most \(r\) ideals lie over any rational prime. [Thorner and Zaman, Theorem 1.1 and (1.4)](https://arxiv.org/pdf/1803.02823#page=2)

At every remaining prime with a degree-one reduction \(x\), each nonzero native signed two-lane difference has absolute norm at most \((2m)^r e^{(rm-1)H}<p\) for sufficiently large \(X\), because \(H<\ln2\) with an absolute margin. Thus the full two-lane partition is faithful simultaneously at all these roots. A root with order at most \(p^{1/3}\) requires \(p\) to divide one of the nonzero norms of \(\alpha^j-1\), with \(1\le j\le(2X)^{1/3}\). The logarithm of their product in absolute value is \(O(rX^{1/3}+HX^{2/3})\) by the individual bounds \(2^r e^{jH}\). Removing all such primes leaves \(X^{1-o(1)}\) high-order instances, which proves the claimed sharpness.
