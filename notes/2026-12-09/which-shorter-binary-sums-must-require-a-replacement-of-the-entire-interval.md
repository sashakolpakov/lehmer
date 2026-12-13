# Which shorter binary sums must require a replacement of the entire interval

Let \(x\ne0\) belong to a field. Write \(S_k\) for the distinct sums of binary words on \(1,x,\ldots,x^{k-1}\), and \(Y_k=|S_k|\), with \(S_0=\{0\}\). For a fixed endpoint at width \(j\ge2\), record the feasible pairs consisting of the first and last bits. Let \(R_j\) be the number of endpoints at which exactly the two opposite corners of this two-by-two table are feasible. This counts values, with unit weight per value. It can be read from four translates of the shorter set:
\[
 M_{ab}=a+b x^{j-1}+xS_{j-2},\qquad
 R_j=\big|(M_{00}\cap M_{11})\setminus(M_{01}\cup M_{10})\big|
    +\big|(M_{01}\cap M_{10})\setminus(M_{00}\cup M_{11})\big|.       \tag{1}
\]
Two expressions of the same length may replace one another inside a longer word if they have the same value. Every proper contiguous replacement leaves at least one outer bit fixed. Conversely any two words in the same fiber with the same first bit or the same last bit can be joined by one proper replacement. Thus exactly the endpoints in (1) have more than one component under all proper replacements. Each of them has precisely two components.

## An absolute growth test and the scale of its first failure

For \(1<\rho<2\), a sufficient condition for \(Y_i\ge\rho^i\) at **every** \(i\le n\) is
\[
                     \sum_{j=2}^n R_j\rho^{1-j}\le 2-\rho .             \tag{2}
\]
The test charges one new relation for an endpoint in (1), independently of the multiplicities in its two components. It even gives \(Y_i/Y_{i-1}\ge\rho\) throughout the tested interval.

Here is a direct counting proof. Let \(C_i\) consist of endpoints at width \(i\) admitting both last bits. Then \(|C_i|=2Y_{i-1}-Y_i\). For each endpoint in \(C_i\), if a common first bit is feasible for both last bits, choose it, remove it and divide the remaining sum by \(x\). The shorter endpoint still admits both last bits. Continue until there is no common first bit. This happens at some width \(j\ge2\), since distinct bits at width one have distinct values. The current endpoint has exactly the two opposite feasible corners. Restoring the removed prefix gives
\[
              |C_i|\le\sum_{j=2}^i Y_{i-j}R_j .                         \tag{3}
\]
Indeed the endpoint is determined by the removed prefix sum and the final endpoint, even if the peeling choices were not unique. If all earlier ratios are at least \(\rho\), then \(Y_{i-j}\le\rho^{1-j}Y_{i-1}\). Substitution in (3) proves (2) by induction.

Suppose the first \(d\) bits are injective and \(Y_n<\rho^n\). There must be a width
\[
 d<j\le \min\left(n,1+\frac{\ln Y_n}{\ln\rho}\right)
 \quad\hbox{such that}\quad
 R_j>\frac{6(2-\rho)}{\pi^2}\,\frac{\rho^{j-1}}{(j-d)^2}.               \tag{4}
\]
Take the first \(i\) whose growth ratio is below \(\rho\). Since \(Y_{i-1}\ge\rho^{i-1}\), it satisfies the stated upper bound. By (3) the sum of \(R_j\rho^{1-j}\) through \(i\) exceeds \(2-\rho\). Its terms through \(d\) vanish. The sum of the reciprocal squares proves (4).

In particular, for any sequence with \(d\to\infty\) and \(\ln Y_n=o(n)\), there is a width \(j\) with
\[
       d<j\le(1+o(1))\log_2 Y_n,\qquad
       R_j=2^{j-o(j)},\qquad Y_j=2^{j-o(j)}.                            \tag{5}
\]
Use \(\rho=2-\exp(-\sqrt d)\) in (4). The logarithmic losses are \(O(\sqrt d+\ln j+j\exp(-\sqrt d))=o(j)\). In fact (5) requires only that \(\ln Y_n/n\) stay bounded away from \(\ln 2\). It concerns shorter intervals of the very same power list.

At the original width \(n=\lceil\log_2p\rceil\) and multiplicative order tending to infinity, any sequence of vanishing growth rate has \(d\to\infty\), for \(d\) the longest injective prefix. To see this, a bounded-width collision gives one of finitely many nonzero signed integer polynomials, after discarding an initial power of its variable. Along a subsequence fix such a polynomial and a primitive irreducible factor \(F\) vanishing at the marked residue. Its endpoints are units up to sign, so its roots are nonzero algebraic units. A root of unity would bound the modular order. Otherwise \(F\) has a conjugate \(\lambda\) with \(|\lambda|>1\). Choose a fixed stride \(s\) with \(|\lambda|^s\ge2\). At this conjugate, every nonzero signed difference on that stride has a dominating highest term. The same differences over the first \(m=\lfloor c_F n\rfloor\) sites stay nonzero modulo \(p\): otherwise their resultants with \(F\) would be nonzero integers divisible by \(p\), bounded by \(m^{\deg F} M(F)^m<p\) for sufficiently small fixed \(c_F>0\). This gives \(Y_n\ge2^{\lceil m/s\rceil}\), a contradiction. The result applies in particular at every eligible mark in the binary finite-field formulation. [Finite-field quantifiers, Theorem 4](https://arxiv.org/html/1810.13363v2)

## What the opposite corners imply about actual signed relations

For each endpoint counted by \(R_j\), take two words in opposite components. Decompose their signed difference into inclusion-minimal nonempty zero subsums, with the original signs. In **every** such decomposition the first and last sites belong to the same part. Otherwise flipping only the part containing the first bit would create one of the missing corners. Consequently one can choose a pair at this endpoint differing by just a single primitive signed return whose support includes both outer sites.

Let \(\mathcal P_j\) be the actual primitive signed returns touching both outer sites, counted up to reversal of every sign. Each such return \(w\) can generate at most \(2^{j-|\mathrm{supp}\,w|}\) distinct endpoints by choosing the unchanged bits. In particular
\[
      \frac{R_j}{2^j}\le
        \sum_{w\in\mathcal P_j} 2^{-|\mathrm{supp}\,w|}.                 \tag{6}
\]
Under (5) the right side is at least \(\exp(-o(j))\) at the *same* width. If all these end-to-end returns use at least \(\delta j\) sites for some fixed \(\delta>0\), at least \(2^{\delta j-o(j)}\) different primitive relations are needed there. More generally a fixed gap between the occupied-site fraction and the base-two log-count per site of each arity rules out (5). For example if at all widths after an injective prefix the returns of weight \(s\) satisfy \(\#\{w\in\mathcal P_j:|\mathrm{supp}\,w|=s\}\le2^{s-\eta j}\) for fixed \(\eta>0\), then (6) gives \(R_j\le j2^{(1-\eta)j}\). By (2), for any fixed \(\rho\) strictly between \(\max(1,2^{1-\eta})\) and two, the binary sets grow at least as \(\rho^i\) up to the tested width once the initial injective length is sufficiently large. The earlier matching estimate counts primitive returns across arities and all placements. Formula (6) singles out one span, fixes both ends and requires the absence of both transverse corners for a counted endpoint. [Primitive return counts for the fair word](the-fair-binary-rate-forced-by-the-whole-primitive-return-spectrum.md)

At width (5), at least half the counted endpoints have full fibers of size at most \(2^{j+1}/R_j=\exp(o(j))\), by counting all \(2^j\) input words. One can therefore choose \(2^{j-o(j)}\) pairs of words in different components, at distinct endpoints, with subexponential full-fiber sizes. The number of endpoints matters in this conclusion.

## A calibration at an odd prime

Take \(x=2\) and \(2^{j-1}<p<2^j\). All widths below \(j\) are injective. At width \(j\) the colliding integer endpoints are precisely the pairs \(t,t+p\) with \(0\le t<2^j-p\). Each pair differs in its first bit by parity and its last bit by the cutoff \(2^{j-1}\), and there is no third representation. Thus \(R_j=2^j-p\) exactly. With \(p\) in a fixed interior subinterval of this dyad, a positive fraction of the potential endpoints already exhibit opposite corners while the binary word has full exponential rate. For a slow sequence the additional conclusion (5) is that such complexity must occur by width \((1+o(1))\log_2Y_n=o(n)\), before the original observation ends. An upper bound excluding that possibility at all the required primes remains open.

## Counting words whose every proper interval is uniquely represented

The following argument works for any ordered list of nonzero elements of an abelian group. For an interval \(I\), let \(U(I)\) count the binary words that are the only representations of their values on \(I\). Let \(F(I)\) count words with another representation on \(I\) for which every proper contiguous subword is the only representation of its value on its own sites. There is an exact way to compute \(F(I)\) from the four outer-bit corners. Count each word alone in its corner when the opposite corner is feasible and the two other corners are empty. Indeed an alternative sharing either outer bit gives an ambiguous proper subword, and any ambiguity on a proper interval produces such an alternative. Thus \(F(I)\le 2R(I)\), with at most two counted words at any one value. The signed difference between any counted word and any of its alternatives is a single minimal zero subsum with the given signs. Otherwise a proper zero subsum or its nonempty zero complement omits an end, giving a forbidden shorter replacement.

Write \(U_i=U([0,i))\), starting with \(U_0=1\). A unique word has a unique prefix. If one of the two extensions of a unique prefix is ambiguous, a shortest ambiguous subword of the extension must end at its last bit. Its complementary prefix is unique. This proves
\[
       2U_{i-1}-U_i\le\sum_{j=2}^i U_{i-j} F([i-j,i)).                 \tag{7}
\]
In particular suppose every interval of length at most \(d\) is injective and there are \(Y\) distinct full sums. For a block of \(m\) sites with \(\rho^m>Y\), take its first prefix at which \(U_i<\rho U_{i-1}\), numbering from its left end. This prefix exists since \(U_m\le Y\). Earlier ratios give \(U_{i-j}\le\rho^{1-j}U_{i-1}\), and \(i\le1+\ln Y/\ln\rho\). Thus (4) holds with \(F([i-j,i))\) in place of \(R_j\). This statement applies to every block of that length, including after any reordering that preserves the specified injective intervals.

There is a useful polynomial bound on the loss in the word count. Set \(b=\log_2 Y\), \(\rho=2-1/b\) for \(b\ge2\), and \(m=\lfloor\ln Y/\ln\rho\rfloor+1=b+O(1)\). At first failure, (7) gives \(\sum_{j=d+1}^i F([i-j,i))\rho^{1-j}>1/b\). At least one term exceeds \(1/(bm)\). Since \((\rho/2)^m\) is bounded below by a positive absolute constant, this yields, for some interval \(I\) within the block,
\[
        d< |I|\le b+O(1),\qquad F(I)\ge c\,2^{|I|}/b^2 .               \tag{8}
\]
If \(d/\ln b\to\infty\), these words occupy \(2^{|I|-o(|I|)}\) distinct values. Even without that comparison of scales, (8) holds with an absolute \(c>0\).

## Every short window in a random ordering

Fix \(C>0\). At every prime let \(n\le C\ln p\), with \(\operatorname{ord}_p(x)>2(n-1)\). Uniformly permute the first \(n\) powers. For some \(K_C>0\) let
\[
 L=\left\lfloor\sqrt n\exp\{-K_C(\ln n)^{3/4}(\ln\ln n)^{1/4}\}\right\rfloor .
                                                                         \tag{9}
\]
As \(n\to\infty\), with probability tending to one, **every cyclic window of length \(L\) has all \(2^L\) sums distinct**. In particular this includes windows starting at positions selected after seeing the permutation. The rate is uniform over the indicated primes and multipliers.

Here are the two inputs. If \(r\) is the largest size of a dissociated subset of the original powers and \(Z(t)\) sums \(t^{|\mathrm{supp}(w)|}\) over signed returns including zero, then
\[
       r\gg_C n(\ln\ln n/\ln n)^3,\qquad
       Z(t)\le \exp(4n^2t^2/r)\quad(0\le t\le1/2).
\]
Also, after prescribing one signed site of a return having no proper zero subsum, its number of completions by \(k\) terms is at most \(U'_k=\exp(A_C k^5\ln(2k))\), including sign choices. [Dissociated rank and weighted count, (1)](../../solved-conjectures/research/lehmer-mahler-measure/randomly-selecting-geometric-powers-with-almost-no-erasures.md) · [Signed completions at a prescribed target, (1) and (4)](../../solved-conjectures/research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md)

Take \(k_0=\lfloor a_C(\ln n/\ln\ln n)^{1/4}\rfloor\), with \(a_C>0\) small enough that \(U'_k\le n^{k/10}\) for all \(1\le k\le k_0\). A collision contains a signed return minimal under subsums. Its arity is at least three by the order assumption. A prescribed support of size \(s\) fits a cyclic window with probability at most \(s((L-1)/(n-1))^{s-1}\). Choose which occupied position comes first in the window, then place the rest in its next \(L-1\) slots. There are at most \(2nU'_{s-1}\) candidate supports. The contribution for \(s=3\) is \(O_C(L^2/n)=o(1)\), using the constant \(U'_2\). For \(4\le s\le k_0\), the sum is at most \(2n\sum_{s\ge4}s n^{-2(s-1)/5}=O(n^{-1/5})\).

For larger arities fix a single cyclic window. A prescribed size-\(s\) support lies in it with probability at most \((L/n)^s\). Take \(t=\sqrt r/n\), so \(Z(t)\le e^4\). A union bound for all \(n\) windows and all signed returns of arity at least \(k_0\) now costs at most
\[
                       n e^4(L/\sqrt r)^{k_0}=o(1).
\]
Indeed \(\ln(\sqrt r/L)\ge K_C(\ln n)^{3/4}(\ln\ln n)^{1/4}-O_C(\ln\ln n)\), so \(K_C a_C>3\) suffices. This proves (9).

Apply (8) on this event. If \(b=\log_2 Y_n=o(n)\), **each of \(\lfloor n/m\rfloor\) disjoint blocks** of length \(m=b+O(1)\) in the shuffled order contains an interval \(I\) satisfying
\[
       L<|I|\le m,\qquad
       \#\{\text{distinct values of words counted by }F(I)\}
                            \ \ge c\,2^{|I|}/(2b^2).                   \tag{10}
\]
The same assertion holds for every starting position at once. Each of these values has a representation whose every proper subinterval is unique, with a single sign-compatible minimal relation to each alternative. The shuffle uses exactly the original generators in \(\mathbb F_p\), so the full support is still \(S_n(x)\).

For an injective window \(I\), character orthogonality also gives the absolute fair collision probability
\[
 \frac1p\sum_{t\in\mathbb F_p}
     \prod_{i\in I}\left|\frac{1+e^{2\pi i t a_i/p}}{2}\right|^2
       = 2^{-|I|},
\]
where \(a_i\) is the power placed in slot \(i\). This controls each short product on the same Fourier frequencies. An exponential bound for the integral of the full product is still missing.

## What a typical colliding pair contains in the original order

Suppose \(b=\log_2 Y_n\to\infty\) and \(b=o(n)\). Take \(\zeta=\max\{b^{-1/4},(b/n)^{1/4}\}\), \(B=\lceil(1+\zeta)b\rceil\) and \(k=\lfloor n/B\rfloor\). In the original order, take two independent fair words conditioned on having the same endpoint. With probability tending to one, in at least \((1-2\zeta)k\) of the same disjoint length-\(B\) blocks, **both words** contain a substring counted by \(F\) on its own interval. Their two substrings may occupy different sites within the block.

Indeed a fair block contains no ambiguous substring precisely when the entire block word uniquely represents its value. At most \(Y_n\) words have that property, so its probability is at most \(2^{-\zeta b}\). Block inputs on one unconditioned tape are independent. The probability of at least \(\zeta k\) exceptional blocks is at most \(2^k 2^{-\zeta^2 b k}\). The collision probability of two fair tapes is at least \(1/Y_n\) by Cauchy–Schwarz. Conditioning and taking the union over the tapes costs at most \(2^{b+1}\), which is absorbed since \(\zeta^2 b\to\infty\) and \(\zeta^2 n/b\to\infty\). A shortest ambiguous substring is counted by \(F\). Switching an alternative independently once on each tape in each successful block gives at least \(2^{(2-o(1))n/b}\) distinct ordered pairs at that original endpoint.

## A deliberate ordering at a Salem source

Let \(1<\alpha<2\) be a fixed Salem number, put \(H=\ln\alpha\) and \(s=\lceil\ln 2/H\rceil\). At \(n=\lceil\log_2p\rceil\), consider any root \(x\) of its minimal polynomial modulo a sufficiently large prime. Write \(W^*\) for the greatest width such that, in some cyclic ordering of the \(n\) sites, every window of that width is injective. Then
\[
  \lfloor n/s\rfloor-1\ \le W^*\le\log_2Y_n
      \le nH/\ln 2+O_\alpha(\ln n).                                  \tag{11}
\]
In particular,
\[
 \liminf_{p\to\infty}\frac{W^*}{\log_2Y_n}
       \ge\frac{\ln 2/H}{\lceil\ln 2/H\rceil}
       \ge\frac{1}{1+H/\ln 2}.
\]
The limit inferior concerns primes with such a root. Thus on any hypothetical sequence of Salem sources tending to one, taking the primes large at each source makes the attainable width asymptotic to the full information bound.

For the construction, concatenate the exponent classes modulo \(s\), each in increasing order. Each class has length at least \(m=\lfloor n/s\rfloor\). An interval of length at most \(m-1\) crossing a join takes a tail from one class and a head from the next. Write an exponent as \(sq+r\) with \(0\le r<s\). The smallest tail row \(q\) exceeds the largest head row by at least two, including at the cyclic join. All exponents in the interval are therefore spaced by at least \(s\) when put back in numerical order. Since \(\alpha^s\ge2\), the largest occupied power in a signed sum dominates the sum of all smaller occupied powers. This proves injectivity at the real embedding. It transfers to every indicated prime for large \(n\), since \(n^{\deg\alpha}\alpha^{n-1}<p\) ensures faithfulness for all the signed differences. The upper bound in (11) follows from the standard lattice count \(Y_n(\alpha)\le C_\alpha n^{C_\alpha}M(\alpha)^n\) and \(M(\alpha)=\alpha\). [Lattice count, Lemma 5](https://arxiv.org/html/1810.13363v2) · [Norm transfer and the exact random-order law at fixed sources](the-first-noninjective-interval-in-a-random-order-of-binary-powers.md)
