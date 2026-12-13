# Five directions give independent binary mixing at Lehmer's Salem number

Let \(\tau=1.176280818\ldots\) be the Salem root of Lehmer's degree-ten polynomial. At a prime \(p\), put \(m=\lfloor(\log_2 p)/5\rfloor\), \(n=5m\), and let \(C_y=S_n(y)\) be all ordinary binary subset sums of \(1,y,\ldots,y^{n-1}\).

On a positive proportion of primes in every sufficiently large dyad there are \(\gg\ln p\) generators \(Y\) of one order \(>p^{1/3}\) with these properties, simultaneously at every base \(y\in Y\).

* Any three distinct partners \(z_1,z_2,z_3\in Y\setminus\{y\}\) give \(|C_y|^4\) distinct sums \(u_0+\sum_{i=1}^3 z_i u_i\). Even four arbitrarily scaled copies cannot cover the field.
* There are four other distinct generators \(z_1,\ldots,z_4\in Y\) such that **five copies cover every residue and give pointwise relative error \(o(1)\) with independent fair bits on every site in all five copies**. Thus five is the exact minimum for coverage. The family also has the prescribed stride-five diagonal exponent arbitrarily close to \(5\log_2\tau\).
* With the base \(y\) alone, independent fair bits on \(\lceil4.305\log_2 p\rceil\) consecutive powers give pointwise relative error \(o(1)\). This also gives a second choice for the four additional scalars. Each can be a power \(y^{a_i}\) with \(1\le a_i\le4n\) and \(\gcd(a_i,\operatorname{ord}_p y)=1\). The prime proportions and family sizes may depend on the chosen slack. [Fourth-power collision certificate and short powers](a-certified-collision-bound-at-the-fourth-power-of-lehmers-salem-number.md)

The previous sample-count and covering arguments give the common-order family, the four-direction injectivity and \(|C_y|\le p^\eta\) for any fixed \(\log_2\tau<\eta<1/4\). In particular four directions attain at most \(p^{4\eta}\) outputs. We prove five-direction mixing and the single-generator mixing assertion. [Family construction and four-direction proof](a-logarithmic-family-of-generators-at-one-order-would-witness-failure-of-lehmer.md) · [Salem source](https://www.maths.ed.ac.uk/~chris/papers/Salem_survey0814.pdf#page=5)

## A periodic choice of positions

Consider first positions congruent to \(0\) or \(4\) modulo \(9\) in a binary word at \(\tau\). Each complete period contributes one of \(0,1,\tau^4,1+\tau^4\) in base \(Q=\tau^9\). The least gap between consecutive digits exceeds the entire possible contribution of all lower periods relative to the leading place:
\[
                  \tau^4-1>\frac{1+\tau^4}{\tau^9-1}.
\]
For example \(1.17628<\tau<1.17629\) certifies the strict inequality by rational arithmetic. Thus all such binary words give distinct native endpoints. Translation modulo nine of the allowed residues preserves injectivity, by a common shift of all exponents and zero padding. A conjugate \(\beta_k\) with \(\beta_k^k=\tau\) and relative degree \(k\) has the same property if \(k\equiv1\bmod9\): split the powers into \(k\) independent coordinates \(1,\beta_k,\ldots,\beta_k^{k-1}\) over \(\mathbb Q(\tau)\). At each coordinate the allowed positions in base \(\tau\) are one of these cyclic translates.

Here is the more general form used for the numerical refinement. Fix a pattern \(P\) of \(d\) positions modulo \(q\) with \(q/d>4\). Suppose that at \(\tau\), on each rotation of the pattern in every interval of \(v\) sites, two independent fair words coincide with probability at most \(C\exp(-Jv)\). At the above radical with \(k\equiv1\bmod q\) the bound is \(C^k\exp(-Jv)\), by independence of the \(k\) coordinates. In the nine-site example one can take \(J=(2/9)\ln2\). Our conclusion holds for \(s\) selected columns of length \(T\) whenever
\[
                      sT\ge(1+\varepsilon)\frac{\ln p}{J}.              \tag{1}
\]
Here \(s\) is any fixed positive integer and \(T=O(\ln p)\). The first column is unscaled. All others are taken from the same family as \(y\).

## Prefixes that already have small collision probability

We give the prime-count details for (1). In the common-order construction enlarge its fixed congruence modulus \(W\) to be divisible by \(q\), as well as by \(2\), \(5\), and the exceptional power primes of the fixed unit. Consequently every candidate index \(k\equiv1\bmod W\) has \(k\equiv1\bmod q\), and its radical has relative degree \(k\). On \(X\le p<2X\) write \(M\asymp\ln X\) for the lower end of the interval \([M,2M)\) of indices. The constant \(M/\ln X\) may be chosen arbitrarily small and fixed. The sieve retains a positive proportion of split primes with \(\gg\ln X\) clusters \(D\). Each cluster contains at least \(s+1\) eligible indices of the form \(Da\), with \(a\) in a fixed interval \([B,9B/8)\). Their common multiple is \(O_B(\ln X)\). Each index belongs to at most \(2B\) clusters. Taking a smaller fixed ratio \(M/\ln X\) and enlarging \(B,W\) preserves these statements. [Cluster sieve and norm averaging](a-logarithmic-family-of-generators-at-one-order-would-witness-failure-of-lehmer.md#how-many-directions-suffice-for-independent-fair-bits)

Choose a shorter common prefix length \(w=\lceil(1+\varepsilon/3)\ln(2X)/(sJ)\rceil\). At a layout with base \(k\) and \(s-1\) distinct other indices in its cluster, the native mixed sum is injective as a function of its \(s\) coefficient values. Indeed, if the least common multiple of the indices is \(L\), the corresponding powers \(1,\delta^{L/j}\), \(\delta^L=\tau\), have distinct residues in the power basis over \(\mathbb Q(\delta^{L/k})\). This holds because \(k/j\) is nonintegral and \(0<|k/j-k/j'|<1\) for distinct other indices in \([M,2M)\). For one column the statement is immediate. The native masked-prefix collision probability is at most \(C^{sk}\exp(-sJw)\le 1/(2X)\) once \(M/\ln X\) is chosen sufficiently small. Also choose it small enough that \(w+qk\le T\) and \(qk\le n\).

A pair with unequal native values can coincide modulo \(p\) only if \(p\) divides its nonzero difference norm in \(\mathbb Q(\delta)\). This norm has log absolute value \(O_{B,\tau,s,q}(m\ln(2m))\), since the field degree is \(O_B(m)\), the polynomial at \(\delta\) has degree at most \(wL/k+L=O_B(m)\) and coefficient one-norm \(O_s(m)\), and \(M(\delta)=\tau\). Thus each such pair contributes at most \(O(\ln(2m))\) dyadic primes. Sum over fair bit pairs with their probabilities, the \(O(m)\) clusters, the bounded number of layouts per cluster and the \(q\) rotations of the mask. For any fixed \(\gamma>0\) the number of \((p,D)\) with some extra collision probability above \(m^{1+\gamma}/X\) is \(O(X\ln(2m)/m^\gamma)=o(X)\). Removing primes that lose a fixed positive fraction of \(m\) clusters costs \(o(X/\ln X)\) primes. The remaining clusters on the good primes still have \(\gg\ln p\) distinct eligible generators in their union. The argument can handle several fixed choices of \(s,T,P\) at once. For each surviving layout and rotation \(c+P\), its mixed prefix law \(\mu_c\) satisfies
\[
                    p\sum_v\mu_c(v)^2\ll m^{1+\gamma}.                  \tag{2}
\]

## Fourier multiplication for overlapping masks

Let \(\psi_c\) be the full-length law on the positions congruent to \(c+P\) and let \(\sigma\) be the law of the full independent binary word on the \(s\) columns. Writing hats for the Fourier transform with \(\widehat\mu_c(0)=1\), independence gives the identity
\[
                |\widehat\sigma(\xi)|^d=\prod_{c=0}^{q-1}
                                      |\widehat\psi_c(\xi)| .           \tag{3}
\]
Each original coin supplies exactly \(d\) factors on the right. Equation (3) is an identity of Fourier magnitudes and does not introduce repeated digits into the actual law.

Every individual \(\psi_c\) contains the independent digits of \(\mu_c\) as a subword, so \(\sum_\xi|\widehat\psi_c(\xi)|^2\ll m^{1+\gamma}\). The same subword can start at any of \(0,q,\ldots,(k-1)q\), since \(w+qk\le T\). For \(\xi\ne0\), the \(k\) frequencies \(\xi y^{qe}\) are dissociated: the corresponding \(q\)-spaced powers are independent over the source field since \((q,k)=1\), and reduction preserves all their binary sums since \(qk\le n\) and the native full list at \(n\) reduces faithfully. On a dissociated frequency set, the Fourier square sum of \(\mu_c\) is at most \(4\ln(p\sum_v\mu_c(v)^2)\). Hence some translated prefix has Fourier magnitude \(O(\sqrt{\ln(2m)/m})\) at each nonzero frequency, which bounds the full masked Fourier magnitude there as well. [Proof of the dissociated Fourier estimate](a-logarithmic-family-of-generators-at-one-order-would-witness-failure-of-lehmer.md#how-many-directions-suffice-for-independent-fair-bits)

Write \(b=q/d\). Hölder's inequality in (3), followed by the last two estimates, gives
\[
 \sum_{\xi\ne0}|\widehat\sigma(\xi)|
   \le\prod_c\left(\sum_{\xi\ne0}|\widehat\psi_c(\xi)|^b\right)^{1/q}
   \ll m^{1+\gamma}\left(\frac{\ln(2m)}m\right)^{(b-2)/2}.             \tag{4}
\]
Choose \(0<\gamma<(b-4)/2\). The right side tends to zero. Fourier inversion proves \(\max_v|p\sigma(v)-1|=o(1)\). At \(q=9,d=2\) we may take \(\gamma=1/8\). Five natural-width columns have \(sn=5\log_2p+O(1)\), with strict slack over \((9/2)\log_2p\); one column of the stated longer width also has strict slack. This proves the assertions. The constants depend on the fixed source. The universal bound on the number of directions for all high-order generators is open.

The same calculation bounds any fixed Fourier moment \(t>0\). For \(b=q/d\) and \(tb\ge2\), Hölder applied to the \(t\)-th power of (3) gives
\[
        \sum_{\xi\ne0}|\widehat\sigma(\xi)|^t
            \ll m^{1+\gamma}\left(\frac{\ln(2m)}{m}\right)^{(tb-2)/2}.
\]
Thus \(tb>4\) suffices, by choosing \(\gamma\) small enough. For the squared Fourier energy (the chi-squared divergence from uniform) we only need \(q/d>2\); the prefix and sieve proofs require no further change. Thinning the even positions by one out of every \(a\) and taking the fixed \(a\) sufficiently large gives a one-generator bound at every strict coefficient above \(2\ln2/h_2(\tau^2)\) times \(\log_2p\). The published correlation-dimension bound at \(1/\tau^2\), by the collision argument below, makes every coefficient above \(4.27059655\) sufficient. On the corresponding logarithmic family the single fair word then has total variation \(o(1)\) from uniform and visits \((1-o(1))p\) residues. [Second-power polynomial and dimension estimate](when-a-single-radical-generator-covers-the-field-with-consecutive-bits.md) · [Correlation-dimension table](https://wrap.warwick.ac.uk/id/eprint/161776/1/WRAP-uniform-lower-bounds-dimension-Bernoulli-convolutions-2021.pdf#page=52)

The same nine-site proof already suffices when all four additional scalars must be short powers of the base of the same order. Outside \(O(X/(\ln X)^2)\) primes, one can choose the four shifts to cover a consecutive interval of \((5-o(1))n\) sites, enough for the single-column bound with coefficient \(9/2+\varepsilon<5\). The shifts can even be selected once per prime for every base. [Two prime candidates for each shift](short-power-shifts-and-the-covering-time-of-one-marked-generator.md#two-candidate-primes-per-shift-give-the-sharp-short-power-count)

## A test entirely in the prime field

The argument in (3)–(4) also gives an individual-prime test for a single generator, with no algebraic source. Let \(n_0=\ln p\), fix \(q,d,B,C\) and a pattern of \(d\) residues modulo \(q\) with \(q/d>2+2B\). Suppose that at one \(y\ne0\), the law of the fair bits on **that one pattern** in the first \(w\le Cn_0\) positions has collision probability at most \(n_0^B/p\). Then independent fair bits on **all** the first \(w+O_q(n_0/\ln n_0)\) positions give
\[
        \max_v|p\sigma(v)-1|\le
                   n_0^{\,B-(q/d-2)/2+o(1)} .                          \tag{5}
\]
All estimates are uniform for the fixed parameters. This implication applies at each prime where the displayed, finitely measurable hypothesis holds.

Indeed any rotation of the pattern at width \(w\) differs from a translated copy by at most \(2q\) binary sites. Deleting one independent fair bit increases the collision probability by at most two; adding one cannot increase it. All rotations therefore have \(p\) times collision probability \(O_q(n_0^B)\). The first pattern has at least \(p/n_0^B\) endpoints and is a sum of \(d\) dilates of subsets of \(S_{\lceil w/q\rceil}(y^q)\). Hence this strided list has at least \((p/n_0^B)^{1/d}\) endpoints. Put \(a=\lceil n_0/\ln n_0\rceil\). By partitioning the strided list into consecutive blocks of at most \(a\) positions, we get \(\ln |S_a(y^q)|\gg_{q,d,C} a\). A maximal dissociated sublist of those \(a\) sites spans them with signed coefficients, so if it has \(k\) members then \(|S_a(y^q)|\le(2a+1)^k\). Consequently \(k\gg a/\ln(2a)=n_0^{1-o(1)}\). At total width \(w+qa\) every translated masked subword starting at a multiple of \(q\) in the selected sublist fits into the corresponding full mask. Chang's estimate gives the bound \(n_0^{-1/2+o(1)}\) for its Fourier modulus at each nonzero frequency. The two-norm estimate and Hölder in (4) now give (5).

## Using the collision count in the fourth power

For any fixed source \(\alpha\) in the construction put
\[
 h_2(\alpha^4)=\lim_{u\to\infty}-\frac1u
       \ln\Pr\big(S^{\rm fair}_u(\alpha^4)=\widetilde S^{\rm fair}_u(\alpha^4)\big),
\]
where the tilde denotes an independent word. Coincidence on each of two blocks implies coincidence on their concatenation. Subadditivity therefore gives this limit as the infimum over all positive \(u\). In particular the collision probability at every width is at most \(\exp[-u h_2(\alpha^4)]\).

There is a useful endpoint of the mask estimate: **every strict width \(sT>(4+\varepsilon)\ln p/h_2(\alpha^4)\) suffices** under the same finite-source hypotheses and prime quantifiers. Here the positive slack is fixed before taking the prime limit. To see this, begin with all positions divisible by four and delete every \(a\)-th one, taking \(a\ge2\) fixed. The period is \(q=4a\) and the number of retained positions is \(d=a-1\), so \(q/d>4\). Deleting \(u'\) fair bits multiplies the coincidence probability by at most \(2^{u'}\): the full words coincide whenever the retained sums coincide and every pair of deleted bits agrees. Thus the rotated masks on an interval of \(v\) physical sites admit
\[
              J_a=\tfrac14\big(h_2(\alpha^4)-(\ln2)/a\big)
\]
in (1), with an absolute bounded endpoint loss for fixed \(a,\alpha\). Taking \(a\) large enough for the supplied slack proves the assertion by (4). No limit in \(a\) is taken at fixed prime.

For \(\tau\), the exact transfer inequality gives \(h_2(\tau^4)\ge\ln(625/328)\). With \(a=1024\), the required coefficient of \(\log_2 p\) is strictly below \(4.305\). By choosing a sufficiently large fixed \(a\), every fixed coefficient strictly above \(4\ln2/\ln(625/328)=4.30033369\ldots\) works in a corresponding family. Four short same-order powers and the unscaled column cover a consecutive interval of at least \((5-\ln2-o(1))n\) sites, which exceeds \(4.305\log_2 p\). Taking one independent bit at each site yields the consecutive word. The remaining independent bits only convolve its law. [Exact integer certificate and mixing deduction](a-certified-collision-bound-at-the-fourth-power-of-lehmers-salem-number.md) · [Verifier](verify_fourth_power_salems_binary_collision_bound.py) · [Selection of the exponents](short-power-shifts-and-the-covering-time-of-one-marked-generator.md#choosing-short-powers-that-preserve-the-exact-order)

There is an independent published input for the last comparison. For \(b=\tau^4=1.9144501\ldots\), Kleptsyn, Pollicott and Vytnova give a correlation-dimension lower bound of \(0.992578125\) for the Bernoulli convolution at \(1/b\). For any \(t\) below that bound the measure has finite \(t\)-energy. If the first \(u\) digits of two samples give equal sums then the infinite sums differ by at most \(O_b(b^{-u})\). The finite-energy bound gives prefix collision probability at most \(C_{b,t}b^{-tu}\). Applying it at \(mu\) to the event of independent collisions in each of \(m\) consecutive blocks and taking \(m\)-th roots removes the prefactor. Therefore \(h_2(b)\ge0.992578125\ln b\). At \(a=1024\) this gives a coefficient below \(4.306<5-\ln2\), enough for the same five short directions. [Kleptsyn, Pollicott and Vytnova, numerical appendix](https://wrap.warwick.ac.uk/id/eprint/161776/1/WRAP-uniform-lower-bounds-dimension-Bernoulli-convolutions-2021.pdf#page=53)

For a general fixed algebraic unit, the embedding bound gives at most \(\exp(4u\ln M(\alpha)+O_\alpha(\ln(2u)))\) endpoints at \(\alpha^4\). Cauchy–Schwarz hence gives \(h_2(\alpha^4)\le4\ln M(\alpha)\). In particular a uniform positive lower bound for this native collision exponent already implies a Mahler gap.

For comparison, merely choosing \(\{0,4,8\}\) modulo \(13\) at \(\tau\) fails the native injectivity test. There is an actual signed relation, with all exponents in those three classes:
\[
 1-T^4-T^8-T^{13}-T^{17}-T^{26}-T^{34}-T^{43}-T^{47}
                  -T^{52}-T^{56}+T^{60}.
\]
Its remainder upon division by \(T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1\) is zero. The fourth-power collision criterion allows such relations and uses their total probability.
