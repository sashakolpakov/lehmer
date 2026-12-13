# Which erased power intervals amplify doubling at radicals of two?

Let \(p\) be an odd prime, \(n=\lceil\log_2p\rceil\), and \(x^m=2\) or \(-2\) in \(\mathbb F_p\), with \(1\le m\le n\). For a set \(J\subseteq[0,n)\) of original exponent sites put \(S_J=\{\sum_{i\in J}b_ix^i:b_i\in\{0,1\}\}\). In each residue class modulo \(m\), split \(J\) into its maximal consecutive runs with step \(m\). Let \(\mathcal R_m(J)\) be this collection and \(|I|\) the number of sites in a run. With one absolute error bound simultaneous over every mask and every such root,
\[
 \left|\ln\frac{|S_J+S_J|}{|S_J|}
       -\sum_{I\in\mathcal R_m(J)}\ln(2-2^{-|I|})\right|
 \le m\ln(1+16\sqrt m).                                                   \tag{1}
\]
The original binary list has an injective prefix of length at least \(\max\{0,n-\lceil m\log_2(4\sqrt m)\rceil-2\}\). When \(m\ln(2m)=o(n)\), the full word therefore has rank \(n-o(n)\), and a sequence of masks has a positive lower logarithmic doubling rate per original site if and only if \(\liminf |\mathcal R_m(J)|/n>0\). The run count also equals \(\tfrac12|J\mathbin{\triangle}(J+m)|\), including both ends of the physical interval.

## Counting the actual masked sums

Choose a complex root \(\gamma\) of \(T^m\mp2\) for the given sign. Eisenstein at two makes \(1,\gamma,\ldots,\gamma^{m-1}\) a basis. Every native endpoint is specified by its \(m\) integer coefficients in that basis. In lane \(a\), site \(a+mh\) carries \((\pm2)^h\). In the negative case complement the digits at odd \(h\) for each alphabet, producing a fixed translation and the positive-base counting problem.

A run of \(l\) sites starting at lane exponent \(h\) gives \(2^h[0,2^l-1]_{\mathbb Z}\) with binary digits, and \(2^h[0,2^{l+1}-2]_{\mathbb Z}\) with digits through two. Both counts multiply across runs. Indeed, when the next run starts at \(h'\), its predecessor ends by \(h'-2\), so even the entire earlier ternary range has width at most \(2(2^{h'-1}-1)<2^{h'}\). Counts multiply across the \(m\) independent lanes as well. Thus the run sum in (1) is the exact native log ratio.

In either digit alphabet the lane coordinate ranges have length less than \(2^{1+\lceil n/m\rceil}\le8p^{1/m}\). If two different coordinate vectors have the same reduction at \(x\), their difference \(c\) gives a nonzero algebraic integer \(\sum_{a<m}c_a\gamma^a\) with norm divisible by \(p\). Averaging its squared absolute values over \(\gamma\zeta_m^j\) and applying arithmetic–geometric mean shows
\[
 p^{1/m}\le |N(\textstyle\sum c_a\gamma^a)|^{1/m}
 \le\left(\sum_{a<m}|c_a\gamma^a|^2\right)^{1/2}
 \le 2\sqrt m\,\|c\|_\infty .
\]
Packing disjoint open cubes of that separation around points in the same fiber bounds its size by \((1+16\sqrt m)^m\). For each alphabet the loss from native to reduced log count lies between zero and the logarithm of this common bound, proving (1). At any prefix length \(s\), binary differences have \(\|c\|_\infty<2^{\lceil s/m\rceil}\), hence norm less than \(2^s(4\sqrt m)^m\). When this is less than \(p\), integral and modular binary partitions agree, and the native binary digits are all independent. This gives the stated prefix.

## Random erasures and periodic masks

For a fixed retention probability \(0<\theta<1\), if \(m\ln(2m)=o(n)\), then on an independent Bernoulli mask
\[
 \frac1n\ln\frac{|2S_J|}{|S_J|}
 \ \longrightarrow\ (1-\theta)^2
       \sum_{l\ge1}\theta^l\ln(2-2^{-l})>0                              \tag{2}
\]
in probability, with exponentially small fixed-deviation tails. The same holds at the exact size \(\lfloor\theta n\rfloor\). In an infinite Bernoulli lane the expected contribution per site is the displayed series, since a length-\(l\) run begins with probability \((1-\theta)^2\theta^l\). Truncating to any finite lane changes the expected sum from its length times this mean by \(O(1)\): only runs meeting an endpoint can change. Flipping one bit merges or splits at most two runs and changes the sum by at most \(3\ln2\). Bounded differences give the asserted tail, and conditioning on the mask size costs only \(O_\theta(\sqrt n)\).

For a mask periodic with period \(s\mid m\), every occupied lane is a single run. More generally, if \(K\) consecutive physical intervals have separate periodic patterns, each with a period dividing \(m\), then \(|\mathcal R_m(J)|\le Km\). Thus \(Km=o(n)\) and \(m\ln(2m)=o(n)\) preclude an extensive gain even if the patterns, cuts and densities depend on \(x\). Conversely, for \(s\nmid m\), translation by \(m\) on \(\mathbb Z/s\mathbb Z\) has cycles of common length at least two. Taking alternating residues with no adjacent selected residues on each cycle selects at least a third of all residues. The corresponding \(s\)-periodic mask has only singleton runs and at least \(n/3-O(s)\) retained sites. Its gain is at least \((n/3-O(s))\ln(3/2)-m\ln(1+16\sqrt m)\). In particular, when \(m\ln(2m)=o(n)\), the least period permitting log gain at least \(n\ln(3/2)/4\) is eventually exactly the least positive integer not dividing \(m\). This integer is at most \(m+1=o(n)\).

## Simultaneous obstruction up to logarithmic period at large order

Let \(X\) grow, put \(N=\lfloor\log_2 X\rfloor\), and let \(U\) be the largest integer for which \(m=\operatorname{lcm}(1,\ldots,U)\le N/(\ln N)^2\). By the prime number theorem \(U\sim\ln N\); in particular the least nondivisor of \(m\) is \(U+1\). In every sufficiently large dyad \((X,2X]\) at least
\[
                    \gg\frac{X}{\ln X\,\ln U}                          \tag{3}
\]
primes have a single \(x^m=2\) with \(\operatorname{ord}_p(x)>\sqrt p\). At each of these marks (1)–(2) apply, all masks of period at most \(U\) have \(o(n)\) log gain, and a mask of period \(U+1\) has positive linear gain. Choosing any fixed \(U\ge3\) and its lcm instead gives a positive lower prime proportion, depending on \(U\), in each sufficiently large dyad.

Require \(p\equiv7\bmod8\) and \(p\not\equiv1\bmod\ell\) for every odd prime \(\ell\le U\). Write \(A=\prod_{3\le\ell\le U}(1-1/(\ell-1))\) and \(B=\prod_{3\le\ell\le U}(1-1/\ell)\), over primes. The number of such primes is \((A/4+o(B))X/\ln X\). Indeed the full modulus divides \(8m\ll\ln X\), so the Siegel–Walfisz estimate with an arbitrarily large fixed logarithmic saving can be summed over all reduced classes. The proportion of allowed classes is \(A/4\) by the Chinese remainder theorem. [Siegel–Walfisz, Theorem 4.8](https://people.maths.ox.ac.uk/~sanders/tant/notes.pdf#page=21)

At each such prime, 2 is a square and its order \(q\) is odd, with \((q,m)=1\). In the subgroup of order \(q\) there is an \(m\)-th root of 2 of order \(q\); its negative is also an \(m\)-th root and has order \(2q\). A prime with \(2q\le\sqrt p\) divides \(2^q-1\) for an odd \(q\le\sqrt{2X}/2\) coprime to every odd prime up to \(U\). Each costs at least \(\ln X\) in the log of the product of these integers. The sum of the eligible \(q\)'s is \((B/8+o(B))X\): their density among integers is \(B/2\), and inclusion–exclusion through \(y=\sqrt{2X}/2\) for their first moment costs \(O(y\,2^{\pi(U)})=o(BX)\). The discarded count is therefore at most \(((\ln2)B/8+o(B))X/\ln X\). Finally
\[
 \frac{A}{B}=\prod_{3\le\ell\le U}\left(1-\frac1{(\ell-1)^2}\right)
 \ge\prod_{j\ge2}(1-j^{-2})=\tfrac12 .
\]
The remaining lower coefficient is at least \((1-\ln2)B/8+o(B)\), and Mertens' estimate gives \(B\gg1/\ln U\).

Earlier period tests concern the existence of a relation on a mask and random shuffles that detect rank. Here the observed additive gain is given for all masks by their changes along one stride, even when the original word is almost fully injective. This identifies an obstruction to amplifying the gain with a bounded number of adjacent intervals. A uniform positive rank fraction for arbitrary high-order multipliers remains open. [Short periods and repeated representations](when-every-short-period-fails-to-remove-disjoint-binary-representations.md) · [Doubling on shuffled prefixes](how-additive-doubling-in-one-shuffled-power-list-measures-its-dissociated-rank.md)

## A smaller uniform reduction error

The error in (1) can also be bounded by
\[
                         C m\ln\big(2+\ln(2m)\big).                     \tag{4}
\]
Thus the run criterion and the random-mask rate hold whenever \(m\ln(2+\ln(2m))=o(n)\). The elementary injective-prefix statement retains its original \(O(m\ln(2m))\) loss.

Equip the coefficient space with the Euclidean norm \(\|c\|_\gamma^2=\sum_{a<m}|\gamma|^{2a}c_a^2\). The reduction kernel \(\Lambda\) in \(\mathbb Z^m\) has index \(p\), so its covolume for this metric is \(p\,2^{(m-1)/2}\). Multiplication by \(\gamma\) preserves \(\Lambda\) by inclusion and acts as a similarity of ratio \(2^{1/m}\), since the last coefficient wraps to the first multiplied by \(\pm2\).

Let \(\lambda\) be the least normalized determinant \((\det\Gamma)^{1/k}\) among all nonzero rank-\(k\) sublattices of \(\Lambda\), over all \(k\), and take a minimizing \(\Gamma\). Such a minimum exists by discreteness of each integral exterior power and the finite number of ranks. Start with \(V_{-1}=0\), put \(V_j=\operatorname{span}_{\mathbb R}(\Gamma,\gamma\Gamma,\ldots,\gamma^j\Gamma)\), and let \(k_j=\dim V_j-\dim V_{j-1}\). Irreducibility gives \(V_{m-1}=\mathbb R^m\), by taking the first \(m\) powers of any nonzero vector of \(\Gamma\) in the field. The primitive kernel \(\Gamma\cap\gamma^{-j}V_{j-1}\) has rank \(k-k_j\) and determinant at least \(\lambda^{k-k_j}\). Quotienting \(\Gamma\) orthogonally by its span gives a basis of covolume at most \(\lambda^{k_j}\), as follows by extending an integral kernel basis. Applying \(\gamma^j\) and projecting to \(V_{j-1}^\perp\) gives new columns of exterior norm at most \(2^{jk_j/m}\lambda^{k_j}\): the similarity accounts for the first factor, and the final projection contracts. Lifts of these columns from all stages form \(m\) independent vectors in \(\Lambda\). Hence
\[
      \det\Lambda\le\prod_{0\le j<m}2^{jk_j/m}\lambda^{k_j}
                    \le (2\lambda)^m .
\]
Every sublattice of \(L=2p^{-1/m}\Lambda\), in this same metric, consequently has determinant at least one.

Write \(\rho_s(L)=\sum_{y\in L}\exp(-\pi\|y\|_\gamma^2/s^2)\). The reverse Minkowski theorem gives \(\rho_{1/t}(L)\le3/2\) for \(t=10(\ln m+2)\). Poisson summation and monotonicity of the dual Gaussian give \(\rho_1(L)\le t^m\rho_{1/t}(L)\). Subtracting one representative from every other in a common modular fiber gives distinct points of \(L\) after rescaling. Each has weighted length at most \(32\sqrt m\) by the coordinate ranges above. Their number is at most \(e^{1024\pi m}\rho_1(L)\), proving (4), uniformly over the two alphabets and all masks. [Regev and Stephens-Davidowitz, *A reverse Minkowski theorem*](https://annals.math.princeton.edu/2024/199-1/p01)
