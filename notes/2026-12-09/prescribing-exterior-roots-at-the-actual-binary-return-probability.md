# Prescribing exterior roots at the actual binary return probability

Take any nonzero x in a field. At the n original sites use independent differences η_j=ξ_j−ξ'_j of fair bits. The random integer polynomial W(T)=Σ_{j<n}η_jT^j returns if W(x)=0. Put u=Pr(W(x)=0) and E=−ln u. A sign in what follows is the original integer difference, even in characteristic two.

## The probability of a specified ending, relative to all returns

Let 1≤L≤n, N=⌊n/L⌋, and prescribe a nonzero signed template A of degree <L with s nonzero coefficients on the last L positions, zero coefficients included. Let m be an integer with 1≤m≤N and binom(N,m)>exp(E). Then

    Pr(the last L differences equal A | W(x)=0)
                      ≥ 2^{−(L−s)} 4^{−2ms}.                              (1)

This uses collision entropy itself. The proof does not require a bound on the number of distinct endpoints.

On the N sites 0,L,…,(N−1)L the fair binary endpoint has some fiber of probability at least u. Indeed deleting sites can only increase the collision probability, by contraction of the squared probability norm under convolution, and the largest atom bounds that collision probability from above. Choose a uniform baseline on those N bits, and toggle exactly m coordinates in every possible way. For each prescribed toggle set the transformed word is uniform. The mean number of words landing in the chosen fiber is at least binom(N,m)u>1. Two distinct toggled words therefore differ by a nonzero signed polynomial Q in the stride variable, with at most 2m nonzero coefficients and Q(x^L)=0. Normalize its leading sign to be +1. Its degree d₀ is at most N−1. This is the Hamming-sphere bound applied to the stride subword. [Earlier small moves inside a binary fiber](../../solved-conjectures/research/lehmer-mahler-measure/how-far-binary-words-must-move-inside-one-fiber.md#independent-relations-at-a-smaller-move-size)

The integer polynomial

    T^{n−L−Ld₀} A(T) Q(T^L)

is a signed return. Its exponent shift is nonnegative, its final L coefficients are exactly A, and its coefficients have disjoint block supports, one translated copy of ±A per nonzero coefficient of Q. In two fair words, freeze the differences on those occupied sites and also require the L−s prescribed terminal zeros. Each sign costs a factor 1/4 and each prescribed zero costs 1/2. Their fixed contribution evaluates to zero at x. The untouched independent sites return with probability at least u by the same convolution contraction. Dividing by u proves (1). In particular it is only the specified sites, rather than both complete words, that are fixed.

Along a sequence with E→∞, L=o(E), N/E→∞, one can take m=⌈2E/ln(N/E)⌉. Eventually m≤E and binom(N,m)≥(N/m)^m>exp(E). If s=o(ln(N/E)), (1) gives a conditional probability of at least exp(−o(E)): the ceiling in m costs at most O(s)=o(E), since s≤L. The condition N/E→∞ is equivalent here to LE/n→0. Thus this applies to fixed-size signed templates even when LE/n tends to zero arbitrarily slowly.

## Three prescribed signs and simple roots around one circle

Let φ=(1+√5)/2. Suppose k→∞, k ln k=o(L), L=o(E) and LE/n→0. Prescribe +1,−1,−1 at offsets 0,k,2k down from the highest site n−1, with every other terminal difference zero. By (1) this event has probability at least u exp(−o(E)), jointly with the return. Every polynomial in the event has k distinct simple exterior zeros, one near each φ^{1/k} exp(2πij/k), 0≤j<k. Their angular errors and logarithmic radial errors are o(1/k), uniformly. In particular their logarithmic moduli sum to ln φ+o(1).

Indeed the reversed word is f(z)=1−z^k−z^{2k}+R(z), with |R(z)|≤|z|^L/(1−|z|) inside the unit disk. Around the j-th candidate reciprocal root write z=φ^{−1/k}exp(2πij/k)exp(v/k). On |v|=ε→0 the leading expression is 1−φ^{−1}exp(v)−φ^{−2}exp(2v), whose modulus is at least cε because its zero at v=0 is simple. The remainder there is O(k exp[−(ln φ−ε)L/k]). Since L/k grows faster than ln k, one may take ε→0 sufficiently slowly that this is o(ε). Rouché on each v-disk gives one simple zero, with the k images disjoint. Taking reciprocals gives the assertion. Moreover on |z|=exp[−(ln φ−ε)/k] the leading modulus is at least cε by the two factors in z^k, so there are just k zeros inside that circle. The specified zeros are the whole set in the corresponding outer range of W.

## Two exact returns from one anchor and their common factor

For the following deterministic assertion only 2k<L is required, together with the finite Hamming-sphere hypothesis used in (1). With the same stride polynomial Q and a=n−1−2k−Ld₀≥0, set

    W₀(T)=T^a(T^{2k}−T^k−1)Q(T^L),       V₀(T)=T^a T^{2k}Q(T^L).       (2)

Both vanish at x and belong to the original width. There is one original binary word from which each is the signed difference to a second word in the same endpoint fiber: set the anchor bit to zero where a difference requires +1 and to one where it requires −1. The prescriptions agree wherever both differences are nonzero. Fill all other bits arbitrarily. This gives three actual words at one endpoint, with two individual alternative moves from the common anchor.

Up to its initial monomial and sign, the gcd of the two differences is Q(T^L), since T^{2k}−T^k−1 has nonzero constant and is coprime to T^{2k}. Every nonzero zero of Q(T^L) has modulus <2^{1/L}. In fact at |z|≥2 the leading monomial of the monic signed Q strictly exceeds the sum of the lower monomial moduli. The k exterior zeros of T^{2k}−T^k−1 have modulus exactly φ^{1/k}, whose log is larger than (ln 2)/L because 2k<L and φ²>2. Thus no zero on that circle belongs to V₀ or to the common nonmonomial divisor. Those k roots contribute exactly ln φ to W₀, and are its only roots outside the disk of radius 2^{1/L}. For example k=⌊L/3⌋ yields an explicit exact pair with these properties whenever L→∞. At this choice k ln k=o(L) fails. The exact pair asserts existence and locates its common zeros; the conditional-probability theorem above instead controls every word with its stated ending under the stronger scale separation.

At an original slow prime, n=⌈log₂p⌉, ord_p(x)>√p and E/n→0, one can impose the same native and modular returns simultaneously. The [all-mask comparison](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#the-prime-and-the-original-endpoint-probabilities) gives a single marked nontorsion unit α whose full fair collision exponent lies between E and E+o(E). Apply (1) in characteristic zero with that exponent. Each native return is a modular return, so its probability relative to the original modular returns is at least exp(−o(E)) in the stated regime. Using the native stride polynomial in (2) makes both exact differences vanish at α as well. The exact pair assigns all its golden exterior roots to the added three-term factor, separating this prescribed logarithmic mass from that of the marked source. A lower bound on the latter remains open.
