# From one fair collision bound to logarithmic pointwise mixing

Let \(p\) be an odd prime, \(y\in\mathbb F_p^\times\), \(n=\lceil\log_2 p\rceil\), and let \(\mu_j\) be the distribution of \(\sum_{i<j}B_i y^i\) for independent fair bits. Put \(c_j=\sum_x\mu_j(x)^2\). Fix \(A,B,C>0\). At every sufficiently large prime the single measurement
\[
             L\le Cn,\qquad p c_L\le n^B                               \tag{1}
\]
implies that for some \(J\ll (1+A+B)L\),
\[
              \max_{x\in\mathbb F_p}|p\mu_J(x)-1|\le n^{-A}.            \tag{2}
\]
The implied constant can be absolute; the minimum prime can depend on \(A,B,C\). Every field element is an ordinary binary subset sum by that time. The input in (1) uses the very same digits and multiplier as (2). There is no assumption on the order of \(y\), the arithmetic origin of \(y\), or the distribution of the prime. In particular \(O(\log p)\) mixing in this pointwise sense is equivalent to reaching squared collision mass \((\log p)^{O(1)}/p\) in \(O(\log p)\) steps for any family of multipliers.

Write \(e_p(t)=\exp(2\pi i t/p)\). Use the Fourier transform \(\widehat\mu(h)=\sum_x\mu(x)e_p(hx)\). Then
\[
 F_j(h)=|\widehat\mu_j(h)|^2=\prod_{i<j}\cos^2(\pi h y^i/p),\qquad
  \sum_h F_j(h)=p c_j,\qquad F_{u+v}(h)=F_u(h)F_v(y^u h).
\]
The phases use any integer representatives. In fact (1) gives, for \(s=\lceil L/\ln n\rceil\),
\[
               \max_{h\ne0} F_{L+s}(h)\le n^{-1+o(1)}.                 \tag{3}
\]
The \(o(1)\) is uniform for fixed \(B,C\). A single frequency with larger transmission would produce too many distinct frequencies transmitting through the shorter window.

## Producing frequencies and controlling the cosine zeros

Let \(S_u=\operatorname{supp}\mu_u\). By Cauchy–Schwarz \(|S_L|\ge p/n^B\); consequently \(L\ge n-O_B(\ln n)\). Concatenation gives \(|S_s|^{\lceil L/s\rceil}\ge |S_L|\). Choose a maximal dissociated sublist of the sites \(y^i\), \(0\le i<s\), with index set \(I\) of size \(d\). A sublist is dissociated when all its binary subset sums are distinct. Every site lies in the signed span of the sublist by its maximality. Thus \(|S_s|\le(2s+1)^d\), and \(d\gg_{B,C} n/(\ln n)^2\).

Fix \(0<a<1\), a positive integer \(r\), and suppose \(F_{L+s}(\xi)>n^{-a}\) at a nonzero field frequency. Write \(v_k\in[-1/2,1/2]\) for the centered representative of \(\xi y^k/p\), and \(\ell(v)=-\ln\cos^2(\pi v)\). Then
\[
   \sum_{k<L+s}\ell(v_k)<a\ln n,\qquad
   \sum_{k<L+s}v_k^2\le a\ln n/\pi^2,\qquad
   |\cos(\pi v_k)|\ge n^{-a/2}.
\]
Here \(\ell(v)\ge\pi^2 v^2\) on the centered interval. Define sets of indices
\[
 U=\{k:|v_k|>(8r\sqrt{\ln n})^{-1}\},\qquad
 V=\{k:|v_k|> n^{-a/2}/(10\pi r(\ln n)^2)\}.
\]
For large \(n\), \(U\subset V\), \(|U|\ll_r(\ln n)^2\), and \(|V|\ll_r n^a(\ln n)^5\). Call an \(r\)-subset of \(I\) admissible if no ordered difference of two of its distinct members lies in \(U-V\). For each difference there are at most \(d\) ordered pairs in \(I\). A union bound shows the inadmissible fraction is \(O_r(|U||V|/d)=o(1)\). At any coordinate \(j<L\) of an admissible subset \(D\), either all \(|v_{j+i}|\) are at most the first cutoff, or exactly one exceeds it and the others are below the second cutoff.

Choose independent uniform signs \(\varepsilon_i\) on the **whole** of \(I\). For every realized orientation all the frequencies \(h_D=\xi\sum_{i\in D}\varepsilon_i y^i\) are distinct as \(D\) varies, by dissociation. For an admissible \(D\) and a coordinate with all phases below the first cutoff, Taylor's formula on \(|t|\le1/(8\sqrt{\ln n})\) gives
\[
 \mathbb E_\varepsilon\,\ell\!\left(\sum_{i\in D}\varepsilon_i v_{j+i}\right)
 \le (1+O(1/\ln n))\pi^2\sum_{i\in D}v_{j+i}^2 .
\]
At a coordinate with one larger phase \(v\), the perturbation \(w\) from the other terms has \(|w|\le n^{-a/2}/(10\pi(\ln n)^2)\). Uniformly in signs,
\(\ell(\pm v+w)\le(1+o(1))\ell(v)\).
For \(|v|\le1/4\), the derivative bound \(|\ell'(t)|\ll |t|\) in a neighborhood of this interval and \(|w|=o(|v|)\) prove the estimate. For \(|v|>1/4\), the cosine changes by at most \(\pi|w|=o(|\cos(\pi v)|)\) while \(\ell(v)\ge\ln2\). This controls the singularity of the original fair product.

Summing over \(j<L\), the expected negative log transmission at \(h_D\) is at most \((1+o(1))ra\ln n\). Jensen's inequality gives \(\mathbb E_\varepsilon F_L(h_D)\ge n^{-ra-o(1)}\) for fixed \(r,a\). The count of admissible subsets is \(n^{r-o(1)}\). Summing over them and using distinctness for every orientation now gives
\[
                    n^B\ge\sum_h F_L(h)\ge n^{r(1-a)-o(1)} .
\]
Choose \(r>B/(1-a)\). This contradicts (1) and proves (3).

For (2) use, for example, \(a=1/2\) in (3). Since multiplication by \(y\) permutes the nonzero frequencies, \(k\) further blocks of length \(L+s\) after the first \(L\) yield \(\sum_{h\ne0}F_{L+k(L+s)}(h)\le n^{B-k/2}\). At twice that length Cauchy–Schwarz bounds the sum of the absolute nonconstant Fourier coefficients by the same quantity. Choose \(k=\lceil2(A+B+1)\rceil\). Fourier inversion proves (2), and later times preserve its error bound.

## Most multipliers at each individual prime

For every fixed \(A,D>0\) and every sufficiently large odd prime, all but \(O(p/(\ln p)^D)\) multipliers satisfy (2) at \(J\ll(1+A+D)\log p\). Use \(L=n\) and average over **all** \(y\ne0\). The zero difference word of two independent binary words has probability \(2^{-n}\); each remaining difference polynomial has at most \(n-1\) roots in \(\mathbb F_p\). Consequently
\[
          \sum_{y\ne0} c_n(y) \le (p-1)2^{-n}+n-1\le n .
\]
Taking \(B=D+1\) in (1) and using Markov's inequality proves the claim. This estimate controls the fraction of multipliers at each prime. Lehmer's finite-field question is sensitive even to one exceptional multiplier of large order. [Breuillard and Varjú, finite-field formulation](https://discreteanalysisjournal.com/article/8306-on-the-lehmer-conjecture-and-counting-in-finite-fields) · [Affine-walk mixing and the random-polynomial mean](https://arxiv.org/pdf/1909.09053)

There is a concrete time and error bound. Apart from at most \(p/n^{1/4}\) multipliers, at the deterministic time
\[
              J=5n+3\lceil n/\ln n\rceil
              \quad\text{one has}\quad
              \max_x |p\mu_J(x)-1|\le n^{-1/8}.
\]
Indeed use the preceding mean with \(B=5/4\) and put \(s=\lceil n/\ln n\rceil\). Cauchy–Schwarz on the first two consecutive length-\(n\) blocks gives \(\sum_{h\ne0}|\widehat\mu_{2n}(h)|\le p c_n\). By (3) each of the next three length-\(n+s\) blocks contributes at most \(n^{-11/24}\) to the absolute Fourier product at every nonzero frequency. Thus the sum in Fourier inversion is at most \(n^{5/4-33/24}=n^{-1/8}\). The same time works for all remaining multipliers at the given prime.

## Automatic logarithmic mixing from a return observed at the prime

Here is a way to certify individual multipliers that may lie in the exceptional fraction above. On each dyad \(2^{n-1}<p<2^n\), fix a collection of at most \(n^D\) signed words of degrees at most \(n^D\), for a constant \(D\). Strip monomial factors and normalize the leading sign. Suppose their nontorsion irreducible factors have log Mahler measure at least a fixed \(h_0>0\). On all but a fraction \(O(n^{-A})\) of the primes, **every** root \(y\) of any of these words with \(\varphi(\operatorname{ord}_p y)>n^D\) satisfies (2) at \(J=O_{D,A,h_0}(n)\). One may replace \(n^D\) in the order condition by the degree of the word that certifies \(y\).

Indeed there are at most \(n^{2D}\) native labels. The order condition precludes cyclotomic factors at the mark. At any nontorsion label \(P\), the fair collision at \(L=\lceil 2n\ln2/I(h_0)\rceil\) is at most \(2^{-2n}\) by the native maximum-atom inequality. Every nonzero difference value at a root of \(P\) has log absolute norm at most \((\deg P)\ln(2L)+L\ln M(P)=n^{O_D(1)}\), since \(M(P)\) is at most the coefficient two-norm of its signed host. For fixed difference word, each distinct pair \((p,y)\) at which this nonzero value vanishes contributes a factor \(p\) to the norm, by the Chinese remainder theorem in the power order. Average over the random word, the labels and the dyadic primes. The mean of the sum of the excess modular collision probabilities over the native ones is at most \(2^{-n}n^{O_D(1)}\). Hence outside relative prime frequency \(O(n^{-A})\) all these roots satisfy (1) for a fixed \(B=B(D,A)\). The proof also works for any polynomial-size list of monic unit labels of polynomially bounded degrees and log Mahler measures. [Native maximum-atom inequality](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Norm counting at distinct prime-field roots](a-mahler-gap-from-the-end-spacing-of-a-binary-return.md#growth-at-ordinary-primes-even-with-additional-modular-collisions)

In particular fix \(K,D,\epsilon>0\). A field multiplier can provide its own certificate by satisfying **any** signed word of at most \(K\) terms, of span at most \(n^D\), with the gap at either end at least \(\epsilon\) times its span. Trim and translate first. All such words constitute a polynomial-size list, and their noncyclotomic factors have a uniform gap by the end-spacing theorem, including when the word decomposes. Every qualifying multiplier thus mixes pointwise in logarithmic time at the stated primes, simultaneously over the words and roots. A second application takes all signed words of length at most \(K\ln n\), with unrestricted arity. Under a Mahler gap their factor list qualifies. Conversely, if Lehmer fails then for any fixed proposed time \(J_0 n\) there is a nontorsion unit of sufficiently small positive measure with binary support \(o(p)\) at that time at all of its reductions in this dyad. Indeed, at a fixed unit the archimedean embedding box gives log support at most \(J_0 n\ln M(P)+O_P(\ln n)\). Such a unit has a fixed signed return because its measure is less than two. On a positive proportion of the primes its polynomial has a root; discarding the prime divisors of the finitely many norms through orders \(n^2\) removes only \(n^{O_P(1)}\) dyadic primes. Its fixed word eventually fits the \(K\ln n\) window. Thus a uniform \(O(\ln p)\) full-coverage bound even for these observably selected high-order marks on a density-one set of primes is equivalent to Lehmer. A uniform pointwise mixing bound there is likewise equivalent. Neither follows yet for every high-order multiplier. [Prime-field criterion and native embedding bound](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md)
