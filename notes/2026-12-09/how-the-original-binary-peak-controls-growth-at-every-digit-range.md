# How the original binary peak controls growth at every digit range

Let \(g_1,\ldots,g_n\) belong to an abelian group \(G\), and write \(V(u)=\sum_i u_i g_i\). For a vector of nonnegative integer bounds \(r=(r_i)\) put \(S(r)=V(\prod_i[0,r_i]_{\mathbb Z})\). A scalar argument means the same bound on all coordinates. Let \(\rho\) be the largest atom of the fair binary sum, \(E=-\ln\rho\), and \(q\) its collision probability. For every \(r\),
\[
          \frac{|S(2r)|}{|S(r)|}\le\frac1\rho\le\frac1q.              \tag{1}
\]
In particular the absolute fair collision exponent dominates the largest logarithmic gain from doubling any digit box on the original power list. One can choose the widths after inspecting the multiplier. The estimate uses the peak at binary digits even when the two support counts use extremely large digits.

There is a stronger carry formula. For integer \(D\ge2\), let \(\rho_D\) be the peak when the digits are independent uniform on \(0,\ldots,D-1\). Split a digit bound as \(m_i=D r_i+s_i\), \(0\le s_i<D\). Independently include site \(i\) in \(J\) with probability \(s_i/D\). For every finite nonempty \(X\subset G\),
\[
         \rho_D\, |D\cdot X+S(m)|
            \le \mathbb E_J |X+S(r+\mathbf1_J)|,                      \tag{2}
\]
where \(D\cdot X=\{Dx:x\in X\}\). Digits on the right remain at their original sites. No invertibility of \(D\) on \(G\) is required.

Select one pair \((x,a)\) for each left-hand endpoint. Let \(B\) be the widest fiber of \(V\) in \(\{0,\ldots,D-1\}^n\), with common value \(y\). For each selected pair and each \(b\in B\), divide coordinatewise in the integers as \(a+b=w+Dc\), \(0\le w_i<D\). Encode the input as
\[
                         (w,\ x+V(c)).
\]
Evaluating \(V(w)+D(x+V(c))-y\) recovers the endpoint and hence its selected pair. Then \(w-a\) modulo \(D\) recovers every digit of \(b\). For fixed \(w\), the output carries obey \(0\le c_i\le r_i+\mathbf1_{\{w_i<s_i\}}\). Counting the possible outputs and dividing by \(D^n\) proves (2). Put \(D=2\), \(s_i=0\), \(X=\{0\}\) for (1).

For every scalar \(K\ge1\), iteration gives
\[
              \ln |S(K)|\le \ln |S(1)|+\lceil\log_2 K\rceil E .       \tag{3}
\]
On the prime cycle let \(K\ge2\) be a digit range whose sums have at least \(p^\beta\) values. Writing \(Y=|S(1)|\), this gives
\[
        -\ln q\ \ge E\ \ge
        \frac{\beta\ln p-\ln Y}{\lceil\log_2 K\rceil}.
                                                                         \tag{4}
\]
This controls the **additional** cost of widening the digit range on the same list. When \(K\) is fixed and \(\ln Y=o(\ln p)\), coverage of \(p^\beta\) values with fixed \(\beta>0\) is impossible. More quantitatively, on a sequence with \(E=o(\ln p)\) and \(Y=p^{o(1)}\), reaching \(p^\beta\) requires \(\ln K\ge(\beta\ln 2-o(1))(\ln p)/E\). Prior bounds compare two supports via their logarithmic sizes or compare binary support to the peak. Formula (2) applies at a prescribed offset and on a specified remaining set of sites. [Cardinality comparison for digit alphabets](../../solved-conjectures/research/lehmer-mahler-measure/sharp-comparison-of-digit-alphabets-for-subset-sums.md) · [Li, comparisons of Rényi entropies for weighted Bernoulli sums](https://arxiv.org/abs/2609.01529)

The coefficient of \(E\) in (1) is optimal for unrestricted lists and boxes. For \(n\) independent coordinate vectors in \(\mathbb Z^n\), one has \(\rho=2^{-n}\) and the ratio is \(((2r+1)/(r+1))^n\) at a common scalar digit width. It tends to \(1/\rho\) at fixed \(n\). For scalar \(D\) the same example gives limiting ratio \(D^n=1/\rho_D\). At a finite prime the same calculation holds for \(g_i=x^{i-1}\) whenever the full wider digit box embeds, for example at the integer base \(x>Dr\) and primes larger than the maximum represented integer. This sharpness example uses widths short enough to avoid modular wrap.

## Reconstructing a binary endpoint from a random subset of its sites

Here is an entropy version that keeps the distribution of the masked endpoint. Let \(A\) be **any** random binary tape, independent of the random mask, including a uniform transversal or a law chosen jointly across the sites. For \(D=2^k\), let \(J\) retain each site with probability \(1/D\), and write \(A_J\) for the tape set to zero off \(J\). With \(H\) denoting Shannon entropy in nats,
\[
 H\big(V(A)-D V(A_J)\mid J\big)
       \le H(V(U))\le k H(V(B_1)),                                     \tag{5}
\]
where \(U\) has independent uniform digits on \(0,\ldots,D-1\) and \(B_1\) is a fair binary tape. To see this, draw \(W\) independently with uniform digits in the same box, take \(J=\{i:W_i=0\}\), and set \(U=(W-A)\bmod D\) coordinatewise. Conditional on any input tape, \(U\) has the stated uniform distribution. The exact identity is
\[
                V(A)-D V(A_J)=V(W)-V(U).
\]
The left side has the same conditional entropy given \(W\) as given \(J\), since \(A\) is independent of \(W\). Translation at fixed \(W\) proves the first inequality. The \(k\) independent binary digit planes of \(U\) give the second.

In particular, for a uniform transversal and \(Y_J=|V(\{0,1\}^J)|\),
\[
 \ln Y-\mathbb E\ln Y_J
   \le k H(V(B_1)),\qquad
 H(V(A)\mid J,V(A_J))\le kH(V(B_1)).                                  \tag{6}
\]
For an odd prime cycle the right side is at most \(2kE\). To justify that constant, Li's fair-bit proof of \(H_{1/2}\le2H_\infty\) applies verbatim there: couple a uniform largest-fiber word to an independent fair word by the coordinatewise exclusive-or. Conditional on the resulting mask, the endpoint distribution is the image of the conditional independent half-sums through a translate of doubling. This map is injective at an odd prime and Cauchy–Schwarz for the two half-sums gives the stated bound. Shannon entropy is at most \(H_{1/2}\). [Li, Lemma 2.1 and (2.5)–(2.7)](https://arxiv.org/html/2609.01529v2)

There is a second bound carrying the sharp coefficient one in front of \(E\),
\[
         \ln Y-\ln\mathbb E Y_J\le k E.                                \tag{7}
\]
Indeed \(\rho_{2^k}\ge\rho^k\) since all \(k\) independent binary planes can have their own peak endpoint, and (2) with \(m_i=1\) applies. Formula (6) controls the expectation of the logarithm and also conditional recovery of the actual endpoint. For example, if \(E=o(\ln Y)\), one may take any \(k\to\infty\) with \(kE=o(\ln Y)\). Markov's inequality then gives \(\ln Y_J=(1-o(1))\ln Y\) in probability despite sampling a vanishing fraction of the sites. In a uniform coloring into \(2^k\) colors, each single color has this mask law. The expected fraction of colors with logarithmic deficit more than \(\eta\ln Y\) is at most \(2kE/(\eta\ln Y)\). These implications concern a possible separation between the two entropy orders; their hypotheses do not follow from subexponential growth alone.

The estimates also pinpoint the missing prime-field input. A fixed positive share of \(\ln p\) gained on doubling some digit box would give a positive binary fair-collision rate at the original width by (1). There are already expanding geometric words for which the unmasked alphabet-doubling gain has sublinear logarithm, as seen below.

## A uniform bound over all scalar digit ranges at fixed small Salem sources

Fix a Salem number \(\beta\) of degree \(d\) with \(1<\beta<\sqrt2\), or a Pisot number \(1<\beta<2\). Let \(u=d-2\) for a Salem number and \(u=0\) for a Pisot number. For \(A=S_n(1;\beta)\), there are constants depending only on the fixed source such that for all \(n\ge d\) and \(r\ge1\)
\[
               c_\beta r^d \beta^n n^u\le |rA|
                       \le C_\beta r^d \beta^n n^u .                    \tag{8}
\]
For the upper bound use the integer lattice of the power order in its embeddings. The coordinate ranges have sizes \(O_\beta(r\beta^n)\) at the expanding place, \(O_\beta(r)\) at each contracting place and \(O_\beta(rn)\) at each neutral place. Counting translates of a fixed bounded fundamental cell gives the result. For Pisot numbers the real binary sums themselves have consecutive gaps at most one and span an interval of length \((\beta^n-1)/(\beta-1)\). The gap assertion follows by adding the translate by \(\beta^{n-1}\) at step \(n\); the space between the two hulls, when disjoint, is at most one. For the stated Salem range the binary inner-box theorem yields \(|A|\gg_\beta \beta^n n^u\). Its centered powers have the same counts after multiplication by a unit. [Represented binary inner box at fixed Salem sources below the square root of two](../../solved-conjectures/research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md) · [Lattice count (3) for the full hull](../../solved-conjectures/research/lehmer-mahler-measure/how-much-of-the-salem-binary-zonotope-remains-unoccupied.md)

Set \(m=\lfloor(r+1)/2\rfloor\). Inside \(rA\) put all words formed by scaling a binary representative by \(m\) and adding digits \(0,\ldots,m-1\) on the first \(d\) sites. These sites are an integral basis of the power order. Reducing modulo \(m\) in that order recovers the extra digits, then the scaled binary sum determines the original endpoint. Thus \(|rA|\ge m^d|A|\), giving (8).

In fact writing \(V=r^d\beta^n n^u\), every reducing prime satisfies
\[
           |S_n(r;x)|\asymp_\beta \min\{p,V\}\qquad(n\ge d).
\]
Two distinct native values in a single modular fiber differ by an element of absolute norm at least \(p\). The product of the bounds on its embeddings other than the expanding real place is \(O_\beta(r^{d-1}n^u)\). Inside the expanding interval of length \(O_\beta(r\beta^n)\) this limits the fiber to \(1+O_\beta(V/p)\) values. Divide (8) by this maximum. The same proof works modulo any finite-index ideal of the power order, replacing \(p\) by its index, which divides the index of the principal ideal of any nonzero difference. [Related thresholds for complete coverage by bounded digits](../../solved-conjectures/research/lehmer-mahler-measure/digit-height-for-covering-geometric-powers-and-their-local-quotients.md)

For any reduction \(\pi\) of this order to a finite prime field, including those with extra modular collisions, one has
\[
 \frac{|\pi(krA)|}{|\pi(rA)|}
       \le\frac{|(k+1)rA|}{|rA|}\le C'_\beta(k+1)^d .                 \tag{9}
\]
Indeed add the largest native fiber of \(rA\to\pi(rA)\) to one representative from \(krA\) per quotient value. The sums are distinct. For \(n<d\) an absolute-in-width bound follows from the digit box itself with at most \(d\) generators, by the same transfer and native independence. In particular, on any of these power lists the unmasked scalar doubling gain in (1) is bounded independently of \(r,n,p\). Even an external offset set \(X\) in (2) cannot force an extensive gain at uniform \(r\) and fixed \(D\) in any finite abelian quotient. Write \(C=\pi(rA)\). The translation-counting bound gives
\[
 |D\cdot X+D C|/|X+C|\le |D C-D\cdot C|/|C|\le |(2D) C|/|C|.
\]
Here \(D C\) is the repeated sumset and \(D\cdot C\) the scalar dilation. Indeed for an endomorphism \(f\) choose one witness \((x,b)\) for every element of \(f(X)+B\). For each \(a\in C\) the pair \((x+a,b-f(a))\) determines the original endpoint and then its chosen witness and \(a\). Hence \(|f(X)+B|\,|C|\le |X+C|\,|B-f(C)|\). Apply this with \(f(x)=Dx\), then use symmetry of \(C\) up to translation and (9).

At \(n=\lceil\log_2p\rceil\) the original binary words lift exactly for all sufficiently large reducing primes because every signed difference has absolute norm at most \(n^d\beta^{n-1}<p\). First-power support is exponential in \(n\) by (8). An arithmetic stride \(s=\lceil\ln2/\ln\beta\rceil\) is injective at the expanding real place, so even its fair peak and the full word's peak are at most \(2^{-\lceil n/s\rceil}\). Thus the boundedness in (9) occurs with genuinely exponential binary growth. [Random restrictions that recover extensive doubling](how-additive-doubling-in-one-shuffled-power-list-measures-its-dissociated-rank.md)

## Reading the degree from the scalar doubling ratio before modular saturation

For a monic irreducible integer polynomial \(P\) of degree \(d\) and a root \(\alpha\), use the real coordinates of the power basis of \(\mathbb Z[\alpha]\). For \(n\ge d\) let \(K_n\) be the image of \([-1/2,1/2]^n\) under evaluation in this real vector space. Write \(v_n=\mathrm{vol}(K_n)\) relative to the power order, and \(s=\sum|P_i|\). At every digit width,
\[
      (r-s-1)_+^d v_n\le |S_n(r;\alpha)|\le (r+1)^d v_n.             \tag{10}
\]
To prove the inner inclusion let \(z_r=(r/2)\sum_{i<n}\alpha^i\). Any order point in \(z_r+(r-s)K_n\), for \(r\ge s\), has a real digit vector \(u\) with entries in \([s/2,r-s/2]\). It also has an integral polynomial representative \(v\) of width \(n\). Their difference in real coefficient space is \(P w\), since the kernel of the map to the real power-basis coordinates consists exactly of multiples of \(P\) of degree below \(n\). Rounding each coefficient of \(w\) to the nearest integer gives a new integral representative within \(s/2\) of \(u\) in every digit. It is inside \([0,r]^n\). The whole support lies inside \(z_r+rK_n\). The centered fundamental cube in the first \(d\) coordinates lies in \(K_n\); adding or subtracting that cube costs at most one in radius. Tiling by its lattice translates gives (10). [Related rounding using one polynomial relation](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-digit-alphabet-from-one-integral-relation.md)

For a fixed \(P\), (10) gives \(|S_n(2r;\alpha)|/|S_n(r;\alpha)|=2^d(1+O_P(1/r))\), uniformly over all \(n\ge d\) as \(r\to\infty\). At a reducing prime this still holds whenever \((2rn)^dM(P)^{n-1}<p\), since a nonzero difference has absolute norm bounded by the left side. In particular, at the original width for **every fixed monic source with \(M(P)<2\)** one can let \(r\) grow like \(p^\sigma\) for any fixed \(0<d\sigma<1-\log_2 M(P)\). Along such ranges the full scalar doubling gain converges to precisely \(d\ln2\). Both the allowed range of \(r\) and the error are explicit in (10); the actual binary entropy at width \(n\) can grow linearly in \(n\).
