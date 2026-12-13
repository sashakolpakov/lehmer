# How many prime progressions can be combined before the first binary return?

Fix a nontorsion algebraic unit \(\beta\), and let \(s\) be the least number of nonzero coefficients of a nonzero polynomial vanishing at \(\beta\) with coefficients in \(\{-1,0,1\}\). If there is no such polynomial, all finite lists of distinct exponents are dissociated over the number field. Otherwise \(s\ge3\). A shortest support is the support of such a polynomial with \(s\) terms, translated to have minimum exponent zero. Write \(\mathcal E\) for the set of shortest supports, \(N=|\mathcal E|\), and \(b_E=\max E\).

There is a finite \(L=L(\beta)\) with the following exact threshold. Each progression may have an arbitrary residue. Its stride is at least \(L\), and its sites are restricted to \([0,n)\).

* The union of any \(r<s\) such progressions is dissociated at every width, even when their strides share factors.
* For a union \(J\) of \(s\) such progressions let \(K\) be the number of translated shortest supports it contains. The supports counted by \(K\) are disjoint, and every signed return on \(J\) is a sum of their signed relations on disjoint supports. The ordinary binary support, the fair collision probability and the largest dissociated subset size are respectively
\[
  2^{|J|}(1-2^{-s})^K,\qquad
  2^{-|J|}(1+2^{1-s})^K,\qquad |J|-K.                       \tag{1}
\]
* If these \(s\) strides \(q_1,\ldots,q_s\) are pairwise coprime with product \(P\), then one translated shortest support already occurs at every choice of residues once \(n\ge P+\min_E b_E\). More precisely,
\[
          K=s!\sum_{E\in\mathcal E}\frac{(n-b_E)_+}{P}
                 +O(s!N).                                      \tag{2}
\]
For independent uniform residues the displayed main term is the exact expectation at every width. Thus the ability to combine \(s-1\) progressions without a single loss and the exact loss at the next progression hold for distinct prime strides.

For fixed \(M(\beta)<2\) all three results hold modulo every sufficiently large prime admitting a reduction of \(\beta\), at every width \(n\le\lceil\log_2p\rceil\). In this case a shortest support exists. Indeed the standard archimedean lattice count bounds the number of native endpoints by \(O_\beta(n^{O_\beta(1)}M(\beta)^n)\), eventually less than \(2^n\). Alternatively the assertions can be read conditionally on having one signed relation. For fixed \(\beta\) there are positive-density primes with reducing multipliers of order \(>p^{1/3}\). [High-order reductions of a fixed unit](../../solved-conjectures/research/lehmer-mahler-measure/when-small-strongly-connected-affine-graphs-lift-to-characteristic-zero.md#the-exact-limit-at-fixed-reductions-and-over-high-order-marks)

## Localizing all returns at the threshold

Choose a conjugate \(\lambda\) of modulus \(\rho>1\), and normalize the leading signed coefficient to one. For \(k\le s\) consider the numbers
\[
          1+\sum_{j=2}^k\varepsilon_j\lambda^{-e_j},
         \qquad 0<e_2<\cdots<e_k,\qquad \varepsilon_j\in\{-1,1\}.
\]
The nonzero numbers in this family have modulus bounded below by a fixed \(\Delta>0\). If a sequence of nonzeros tended to zero, pass to a subsequence on which \(k\) and the signs are fixed and each \(e_j\) is constant or tends to infinity. The terms at the fixed exponents sum to zero. By minimality they already number \(s\), so all exponents are fixed and the original sums on the subsequence were zero. The same compactness argument shows that all shortest supports have bounded span \(B\), since an unbounded last exponent would give a zero involving fewer terms. Each support has just one signing up to overall sign. Otherwise take the half-difference after matching leading signs to obtain a shorter nontrivial signed return.

Take \(L>2B+1\) such that \(\rho^{-L}/(1-\rho^{-1})<\Delta\). Scale any return by its highest power and keep its terms at offsets \(0,\ldots,L-1\) below that power. Each progression meets this window in at most one site, so it contains at most \(s\) terms. The entire remaining tail has modulus below \(\Delta\). Thus the retained terms already sum to zero. With fewer than \(s\) progressions this is impossible. With \(s\) progressions the retained terms form one shortest relation, and deleting them gives the same argument for the remainder. This proof only uses the maximum number of sites in a length-\(L\) interval. It applies to arbitrarily placed sites with that occupancy bound.

Two intersecting translated shortest supports lie in an interval of at most \(2B+1\) sites. It holds at most \(s\) occupied positions, so the supports coincide. On each shortest block of \(s\) positions just one pair of binary words collides, and every other value has a unique representative. The decomposition of every signed return proves that adding the endpoint sets from these blocks and the remaining single sites is injective. Multiplication gives (1), and deleting precisely one site from each block attains the stated maximum rank.

Fix a shortest support \(E\). A translate \(j+E\) is covered precisely when the \(s\) distinct sites can be assigned bijectively to the progressions. The assignment is unique since no progression contains two of its sites and there are only \(s\) progressions. For each of the \(s!\) assignments the Chinese remainder theorem gives one allowed \(j\) modulo \(P\), with distinct residues for different assignments. Counting them in \(0\le j<n-b_E\) proves (2) and the stated first occurrence bound. Uniform independent residues give probability \(s!/P\) at each candidate translation.

For the finite-prime transfer, a nonvanishing signed difference \(F(\beta)\) of width \(n\) is a nonzero algebraic integer. Its absolute norm is at most \(n^{\deg\beta}M(\beta)^{n-1}<p\) for the given width and every sufficiently large \(p\). Hence all modular equalities are precisely the native ones. Every theorem above concerns the actual masked words inside that width. [Norm transfer for original positions](how-many-colors-make-each-binary-subset-sum-unique.md)

## How much of a growing family of sparse progressions survives?

Keep the same \(L=L(\beta)\). For \(r\) progressions of strides \(q_i\ge L\) choose independent uniform offsets and put \(T=\sum_i1/q_i\), \(\theta=1-\prod_i(1-1/q_i)\). Their union has expected size \(n\theta\). From this union delete every site \(j\) which is occupied along with at least \(s-1\) other sites among \(j-L+1,\ldots,j-1\). The surviving set is dissociated by the preceding local criterion. For any \(s\) distinct sites in a length-\(L\) interval, covering them requires \(s\) distinct progressions. A union bound over all ordered distinct assignments gives probability at most \(T^s\). Consequently
\[
     \mathbb E(\#\hbox{ erased sites})
          \le n\binom{L-1}{s-1}T^s.                                 \tag{3}
\]
For \(T\to0\) this keeps a \(1-O_\beta(T^{s-1})\) proportion of the expected sampled size, and the deterministic choice maximizing retained size keeps at least \(n(\theta-O_\beta(T^s))\) positions. In particular all the prime strides in \([Q,2Q]\) together admit selected offsets with \((1-o_\beta(1))n\ln2/\ln Q\) dissociated positions as \(Q\to\infty\). This follows from partial summation in the prime number theorem, \(T\sim\ln2/\ln Q\), and it needs no lower bound on the word width relative to the product of the strides.

The order \(T^s\) of (3) cannot generally be improved. At \(s\) comparable pairwise coprime strides, (1) requires exactly \(K\) erasures, and (2) gives \(\mathbb E K\asymp_\beta nT^s\) when \(n\) exceeds twice the maximal shortest span. For the golden ratio the unique shortest support is \(\{0,1,2\}\). In a three-term relation its top power must equal the other two. After division by the second largest, the left side is at least \(\phi\) and the right side is at most \(1+\phi^{-1}=\phi\), forcing consecutive exponents. Thus two sufficiently spaced progressions always combine freely and the third gives \(K=6(n-2)/(q_1q_2q_3)+O(6)\) exactly independent defects up to this bounded counting error. [Golden shortest pattern and independent local collisions](when-one-random-set-of-sites-detects-a-collision-at-some-multiplier.md#counting-the-distinct-subset-sums-themselves)

## The leading loss for almost all offsets in a whole band

There is a sharper expansion for many progressions. Assume \(q_i>2L+2B\). For a mask \(J\) write \(R_J\) for the largest dissociated subset size, \(c_J\) for its fair collision probability and \(S_J\) for its binary support. Form the three deficits
\[
 D(J)=\left(|J|-R_J,\enspace |J|\ln2-\ln|S_J|,\enspace
                  \ln(2^{|J|}c_J)\right),\qquad
 d_s=\left(1,\enspace-\ln(1-2^{-s}),\enspace\ln(1+2^{1-s})\right).
\]
With independent uniform offsets, \(T\le1\), and \(e_s\) denoting the elementary symmetric polynomial,
\[
   \mathbb E D(J)=d_s\,s!\,e_s(q_1^{-1},\ldots,q_r^{-1})
             \sum_{E\in\mathcal E}(n-b_E)_+ + O_\beta(nT^{s+1}).       \tag{4}
\]
All errors here are coordinatewise. Delete the latest site of every group of \(s+1\) sampled sites in a length-\(L\) window. The expected number deleted is \(O_\beta(nT^{s+1})\) by the distinct-assignment bound used in (3). The remainder satisfies the proof of (1), since every length-\(L\) interval now contains at most \(s\) positions. Removing a site destroys at most \(sN\) shortest placements. Inserting or removing one bit changes the first coordinate of \(D\) by at most one and the other two by at most \(\ln2\). For the collision coordinate this follows from \(c/2\le c_{\rm added}\le c\) by expanding the squared norm of the average of a law and its translate. Thus it suffices to compute the expected number of shortest placements in the full mask.

Any one fixed placement of \(s\) distinct sites of span \(B\) is entirely covered with probability
\[
   \sum_{k=0}^{s}(-1)^k\binom sk\prod_i(1-k/q_i)
      =s!\,e_s(q_1^{-1},\ldots,q_r^{-1})+O_s(T^{s+1}).
\]
The first expression follows by inclusion-exclusion among uncovered sites. Expanding the product, the finite difference in \(k\) kills degrees below \(s\) and gives \(s!\) at degree \(s\) with the indicated sign. The remaining terms are bounded in total by \(2^s\sum_{l>s}(sT)^l/l!=O_s(T^{s+1})\). This proves (4).

For the full band of primes \(Q\le q\le2Q\), take \(Q\to\infty\), \(Q\le n\). Then with probability tending to one over the offsets,
\[
               D(J)=\bigl(N d_s+o_\beta(1)\bigr)
                       n\left(\frac{\ln2}{\ln Q}\right)^s,\qquad
               |J|\sim n\,\frac{\ln 2}{\ln Q}.                         \tag{5}
\]
Here \(s!e_s\sim T^s\) by removing repeated indices from \(T^s\), since \(\max_i1/q_i=o(T)\). Changing one offset affects at most \(2\lceil n/Q\rceil\) sites. The bounded-differences variance inequality therefore bounds the variance divided by \(n^2\) of each coordinate and of \(|J|\) by \(O(1/(Q\ln Q))=o(T^{2s})\). Apply Chebyshev and \(1-\prod_i(1-1/q_i)\sim T\). This counts the first loss for combining an entire prime band in one original word.

The constants \(L,s,N\) here belong to the fixed algebraic unit. A bound on the erasures for a varying slow generator needs control of the corresponding local relations at the band of strides actually sampled. Formula (3) makes the loss from that dependence explicit.

## Positive-density sampling at a varying slow generator

There is a uniform finite-group conclusion about combining the prime progressions, even as the native label varies. Use the exact compression for a high-order slow sequence on its density-one set of primes. Thus \(g\) is the largest splitting stride, \(m=\lceil n/g\rceil\to\infty\), and at \(z=y^g\) one native label of degree \(d\le m\) reproduces all binary equalities on the compressed positions. Its log Mahler measure is at least \(c(\ln\ln(6m)/\ln(6m))^3\). Fix \(0<\gamma<\eta<1\), take the primes \(m^\gamma\le q\le m^\eta\) preserving the degree of this label, and for each \(q\) and each original class \(i\bmod g\) select a uniform independent residue modulo \(q\) in its compressed index. Let \(J_q\) be the union of the selected progressions over the original classes and \(J=\bigcup_q J_q\). [Compressed classes and the criterion for full injectivity](which-prime-strides-split-an-ordinary-binary-collision-into-separate-returns.md#keeping-all-the-independent-classes-inside-the-original-tape)

Each entire \(J_q\) is dissociated. Indeed at the preserved degree the powered Mahler measure exceeds \(\sqrt m\), making every nonzero signed word of width at most \(m\) nonvanishing at the powered native label by Jensen and Parseval. The actual tested sites are among the first \(m\) compressed positions and their binary relations transfer exactly. Different original classes add injectively with any choice of the residues. All strides in this construction have lengths in compressed coordinates tending to infinity.

The union \(J\) has positive marginal sampling probability \(\theta=1-\prod_q(1-1/q)\to1-\gamma/\eta\). The number of omitted primes is \(O(\ln m/\ln(m^\gamma-1))=O_\gamma(1)\) by the degree-drop bounds. Mertens' prime sum proves the limit and \(T=\sum_q1/q=O_{\gamma,\eta}(1)\). For **any** \(k\) distinct prescribed original sites, the total variation error on their inclusion indicators from \(k\) independent Bernoulli\((\theta)\) bits is
\[
            O_{\gamma,\eta}\!\left(k^2 m^{-\gamma}\right).              \tag{6}
\]
To see this, compare the \(k\) single-stride indicators in each original class with independent Bernoulli\((1/q)\) bits. If all \(h\) residues tested there are distinct, the actual vector is either a singleton or zero. Its distance to the product law is \(O(h^2/q^2)\) by bounding the probability of at least two independent hits and the changes in the singleton and zero probabilities. For coincident residues first select one representative at each distinct residue. In the actual vector the other sites copy that representative. Replacing each copy by an independent Bernoulli bit costs \(O(1/q)\) in total variation per duplicated site, by coupling. Bound the number of duplicated sites by the number of colliding pairs. Across all primes a fixed pair in one class has a nonzero compressed difference \(D\) with \(|D|\le m\). At most \(\ln m/\ln(m^\gamma)=1/\gamma\) of the primes divide \(D\), and the reciprocal sum over these primes is at most \(m^{-\gamma}/\gamma\). Classes are sampled independently. Single-stride errors add under independent products and cannot increase under taking the union. Since \(\sum 1/q^2\le Tm^{-\gamma}\), this gives (6).

Write \(b=\min(1-\gamma/\eta,\gamma/\eta)\). For every \(c<\gamma/\ln(1/b)\), on \(k\le c\ln m\) sites the probability of **each prescribed pattern** is \(1+o(1)\) times its independent Bernoulli\((\theta)\) probability, uniformly over the sites and patterns. Indeed every ideal pattern has probability at least \((b-o(1))^k\), and (6) is smaller by a power of \(m\). Applied at two sites (6) also gives \(\mathrm{Var}(|J|)/n^2=O_{\gamma,\eta}(m^{-\gamma}+1/n)\), so \(|J|/n\to1-\gamma/\eta\) in probability. With \(\eta=2\gamma\) the density tends to one half, and \(\gamma\) can approach \(1/2\). Thus at any fixed \(a<1/2\) the pattern estimate can hold through \(a\log_2 m\) positions at half density. The resulting set consists entirely of jointly sampled individually injective masks \(J_q\). Formula (6) concerns which sites are included. The uniform entropy of their combined endpoint sums remains open.

In fact, conditional on all \(k\) prescribed sites being covered, with probability \(1-o(1)\) **no one sampled stride covers two of them** in this range of \(k\). For two sites in distinct original classes the probability that both belong to any one \(J_q\) is at most \(\sum_q1/q^2\). In one original class it is at most \(\sum_{q\mid D}1/q\le m^{-\gamma}/\gamma\) as above. A union bound over pairs and division by the probability of full coverage proves the claim. For an arbitrary prescribed family of signed returns of weights up to \(c\ln m\), linearity gives their expected number present as \((1+o(1))\sum_R\theta^{|R|}\). Only an \(o(1)\) fraction of this expectation can come from a return in which one stride covers two sites. Thus a fixed short return, when it survives this superposition, generally needs a separate stride for every one of its sites.

At half density the leading logarithmic threshold for relative errors on **all** prescribed patterns is sharp. Set \(\eta=2\gamma<1\), and take any preserving prime \(q_0\in[m^\gamma,2m^\gamma]\), which exists by the prime number theorem and the bounded exception count. In one original class test the \(k\) compressed positions \(0,q_0,\ldots,(k-1)q_0\). They fit for \(k=O(\ln m)\) and are themselves jointly dissociated. With probability at least \(1/q_0\gg m^{-\gamma}\), the offset of \(q_0\) alone covers all \(k\) sites. The independent probability \(\theta^k\) is at most \(m^{-\gamma-\delta+o(1)}\) if \(k\ge(\gamma+\delta)\log_2m\), \(\delta>0\) fixed. Formula (6) gives relative equivalence uniformly through \(k\le(\gamma-\delta)\log_2m\). Thus the sampling rule itself sets the transition at \(\gamma\log_2m\), even on a collision-free list.

This distinction gives a quantitative obstruction in the actual prime field. Take Lehmer's Salem unit \(\tau=1.176280818\ldots\) and high-order reducing primes at \(n=\lfloor\log_2p\rfloor\). Here take \(g=1,\ m=n\) directly and the above half-density prime family with no omission of strides. Every individual chosen progression is dissociated because \(\tau^q\ge2\) for large \(q\) at the real embedding, and exact transfer at width \(n\) follows from \(M(\tau)<2\) as above. The same Bernoulli-pattern result applies since its offset proof only uses the strides. Yet for **every** choice of offsets
\[
      \log_2|S_J(y)|\le n\log_2\tau+O_\tau(\ln n).
\]
Indeed the full native word fits an archimedean coefficient lattice box with expanding side \(O_\tau(\tau^n)\), bounded contracting side and neutral sides \(O(n)\). Counting lattice points after enlarging the box by a fixed fundamental parallelepiped gives the estimate. Reduction and restriction to \(J\) can only decrease the support. Consequently with probability \(1-o(1)\), any dissociated subset of \(J\) omits at least a fraction \(1-2\log_2\tau-o(1)>0.53-o(1)\) of its sites. Perfect recovery on each component progression and the growing collection of Bernoulli-pattern tests coexist with a loss exceeding half the sampled bits when those progressions are added. [Fixed-source counts for Lehmer's Salem unit](five-directions-give-independent-binary-mixing-at-lehmers-salem-number.md)

The first obstruction is explicit at this same unit. Its shortest weight is five and its six shortest supports have respective spans \(19,15,19,14,15,12\). In fact **any four progressions of strides at least 350 are jointly dissociated**, and the union of any five such progressions satisfies (1) with \(s=5\). To check the numerical threshold, read an indecomposable signed return downward with offsets \(0=e_1<e_2<\cdots\) from its leading exponent. For each proper top segment of \(k\le5\) terms, multiplying its normalized sum by \(\tau^{e_k}\) gives a nonzero algebraic integer whose nine other conjugates have modulus at most \(k\). Its magnitude at the expanding conjugate is therefore at least \(k^{-9}\). The entire normalized lower tail has modulus at most \(\tau^{-e_{k+1}}/(1-\tau^{-1})\). Hence
\[
        \tau^{e_{k+1}-e_k}\le k^9/(1-\tau^{-1}).
\]
If there were six terms, \(\tau^{e_6}\le120^9\,7^5<(7/6)^{349}\), using \(\tau>7/6\) and the direct integer inequality \(120^9\,7^5\,6^{349}<7^{349}\). Six positions cannot then belong to five such progressions. Applying the same bound to the first four increments excludes five terms in four progressions (their span is strictly less than 349). Intersecting shortest supports in the five-lane case would have all their sites in an interval of length at most 39, also impossible unless they coincide. With five distinct prime strides of product \(P\) and \(n\ge19\), the exact mean defect count over offsets is \(120(6n-94)/P\), with a uniform deterministic error at most 720. Thus even **four-lane joint decoding at every choice of lanes** coexists with the 53 percent loss for their half-density union. [Six five-term words and the finite exact enumeration](the-first-zeros-of-the-even-return-polynomial-at-high-order-multipliers.md)

## Recovering the available exponential growth on a sparse sample of a Salem word

Suppose the compressed native label has just one expanding conjugate, of modulus \(\rho\). This includes Salem labels. Write \(H=\ln\rho=\ln M(\alpha_z)\), \(d=\deg\alpha_z\) and \(b=\lceil\ln2/H\rceil\). Consider a slow sequence with \(H\to0\). In the construction above, independently at each prime and original class, activate the chosen progression with probability \(t\in(0,1]\). Every \(J_q\) is still dissociated. The marginal density is now \(\theta=1-\prod_q(1-t/q)\). Uniformly in \(t\) the local total variation bound (6) still holds. Within one class at one prime, the probability of each individual hit is \(t/q\), and mutually distinct residues still produce at most one hit. Duplicated sites cost at most \(2t/q\) per pair. The same proof therefore applies.

If \(\theta/H\to\infty\), the combined sample contains at least
\[
                 (1-o(1))\,\frac{nH}{\ln2}                              \tag{7}
\]
jointly dissociated positions with probability tending to one. Its density can tend to zero, for instance by taking \(t=\sqrt H\). If also \(d\ln(2m)=o(mH)\), then (7) is asymptotic both to the maximum dissociated size in the sampled mask and to the base-two logarithm of the **full unmasked** support. Thus a vanishing density of actual sites can retain the entire leading growth exponent along such a family.

Here is the sampling estimate. In each class take a largest selection of occupied compressed exponents spaced by at least \(b\), using the leftmost available position and skipping the next \(b-1\) each time. The greedy algorithm is optimal by exchanging the first selected position with the first available one. Write \(P_b\) for its cardinality summed across the classes. Since \(\rho^b\ge2\), every selected power dominates the sum of the moduli of all earlier selected powers at that conjugate. Exact binary transfer and independent-class addition make the full selection dissociated.

Under independent Bernoulli\((\theta)\) sampling in a block of \(B\) positions, if \(K\) is the greedy cardinality and \(U\) the number of unexamined sites skipped after successes, then \((b-1)K-(b-1)\le U\le (b-1)K\). Each examination uses a fresh bit, so \(\mathbb E K=\theta(B-\mathbb E U)\). Consequently \(\mathbb E K\) differs from \(B/(b-1+1/\theta)\) by at most one. Take \(B=\lfloor m^{\gamma/4}\rfloor\). The degree bound gives \(b=O(1/V_m)\ll B\). At the actual prime, on each block of length at most \(B\), (6) costs at most \(O(B^2m^{-\gamma})\) in total variation. Since the packing size there is at most \(1+B/b\), this bounds the error in its expectation by \(O((1+B/b)B^2m^{-\gamma})\). Separate each original class into consecutive blocks, allowing a shorter terminal block. Pasting their selections loses at most one selected site per join, since an interval of length \(b-1\) in an individually selected block contains at most one site. Summing gives
\[
  \frac{\mathbb E P_b}{n}
    =\frac{1}{b-1+1/\theta}+O_{\gamma,\eta}\bigl(B^{-1}+B^2m^{-\gamma}/b\bigr).
\]
Changing one choice of activation and residue alters the total packing number by at most \(2\lceil m/q\rceil\), the number of sites in the two affected progressions. Bounded differences gives \(\mathrm{Var}(P_b)/n^2=O_{\gamma,\eta}(m^{-\gamma})\) by summing squared impacts over all \(g\) classes and using \(m^\eta=o(m)\), \(\sum1/q^2=O(m^{-\gamma})\) and \(gm\sim n\). This is \(o(b^{-2})\). When \(\theta/H\to\infty\), the displayed mean is \((1+o(1))H/\ln2\), proving (7). The same variance bound applies to \(|J|/n\). Its relative variance vanishes since \(\theta\gg H\gg V_m\), so \(|J|/n=(1+o(1))\theta\) with probability tending to one.

For the matching upper bound, at each embedding of the compressed label the full class endpoints lie in an interval or disk of radius at most \(m\max(1,|\sigma\alpha_z|)^m\). Cover each real or complex coordinate by boxes of diameter strictly below one. Distinct algebraic integers cannot lie in the same product box since the absolute norm of their nonzero difference is at least one. Counting boxes gives at most \((Cm)^d e^{mH}\) possibilities per class with absolute \(C\). Multiplying the corresponding bounds with each class's actual length gives \(\ln|S_n(y)|\le nH+O(gd\ln(2m))\). The assumed degree margin makes the error \(o(nH)\). A dissociated selection of \(P_b\) positions gives \(2^{P_b}\) distinct endpoints in the sampled mask, which is itself contained in the full support. This proves the matching assertions. The family and degree hypotheses in (7) concern the size of the available growth, whose uniform positivity remains the unresolved conjecture.

The same calculation locates both sides of the sampling-density transition. Under the degree margin above, if \(\theta/H\to\lambda\in(0,\infty)\), then with probability tending to one
\[
 \frac{\lambda}{1+\lambda\ln2}-o(1)\ \le\
       \frac{R_J}{nH}\ \le\ \min\{\lambda,1/\ln2\}+o(1).
\]
The upper bounds use the sampled size and the unmasked volume. The two bounds differ by at most a factor two in the limit. On the dilute side \(\theta/H\to0\) with \(\theta m^{\gamma/4}\to\infty\), the packing estimate and variance give \(R_J=(1+o(1))|J|\) in probability without a degree margin. For instance sampling at density of order \(H^2\) retains asymptotically every sampled bit, whereas density of order \(\sqrt H\) retains the full available leading log support under the degree margin.

## A sharper recovery rate when the density is proportional to the log measure

At \(\theta/H\to\lambda\in(0,\infty)\) the greedy rule based on the accumulated sum gives the stronger bound \(R_J/(nH)\ge r(\lambda)-o(1)\) in probability, where
\[
 r(\lambda)=\left[\lambda^{-1}+
        \lambda\int_0^\infty e^{-\lambda x}\ln(1+e^{-x})\,dx\right]^{-1}. \tag{8}
\]
No degree margin is needed for this lower bound. The error concerns the limit along the fixed-\(\lambda\) sequence. In particular \(r(\lambda)/\lambda=1-(\pi^2/12)\lambda^2+O(\lambda^3)\) as \(\lambda\downarrow0\). Thus the guaranteed relative loss in the dilute scaling is quadratic in the density-to-measure ratio. This follows by expanding \(e^{-\lambda x}\) under the exponentially convergent integral and using \(\int_0^\infty\ln(1+e^{-x})\,dx=\sum_{j\ge1}(-1)^{j-1}/j^2=\pi^2/12\).

Use consecutive blocks of length \(B=\lfloor m^{\gamma/4}\rfloor\) as before. Within each block divide magnitudes by its first power, start with a virtual sum of two, and accept the earliest occupied site whose magnitude strictly exceeds the current sum. Add its magnitude to the sum and repeat. This maximizes the number of choices for the fixed initial budget because at each selection its indices and associated partial sums are no larger than those of any competing admissible selection. Removing one site changes the optimum by at most one since every subsequence of a valid selection stays valid. On joining consecutive blocks the previously selected actual sum of magnitudes is smaller than twice the last selected magnitude, by the strict acceptance rule. It is bounded by the new virtual budget at the next block. Inductively the whole selection is superincreasing in that conjugate. This again gives actual binary dissociation in the prime field.

For the iid Bernoulli law in one block, extend the sample infinitely for analyzing the selection times. After every eligibility threshold the number \(G_i\) of examined failures before the next occupied site has the geometric law on \(\{0,1,\ldots\}\) with parameter \(\theta\), independently at successive thresholds. If \(A\) is the current accumulated sum divided by the last accepted magnitude, the first strictly eligible offset is \(\lfloor\ln A/H\rfloor+1\). After \(G_i\) failures the new normalized sum has the form \(1+\exp(-HG_i-\delta_i)\) with \(0<\delta_i\le H\). The first threshold similarly uses the initial virtual budget two. Consequently the index \(j_k\) of the \(k\)-th acceptance satisfies
\[
 Hj_k=\ln2+\sum_{i=1}^k HG_i
           +\sum_{i=1}^{k-1}\ln(1+e^{-HG_i})+O(kH).
\]
Here \(HG_i\) converges to the exponential law of rate \(\lambda\), with uniformly bounded second moments and mean tending to \(1/\lambda\). For any \(k\asymp BH\to\infty\), the variance bound for sums of independent terms gives \(Hj_k/k\to1/r(\lambda)\) in probability. Comparing \(k\) just above and just below \(BH r(\lambda)\) proves that the accepted count divided by \(BH\) tends in probability to \(r(\lambda)\). It also converges in mean since the budget more than doubles at each success and the final normalized budget is at most \(2e^{BH}\).

For actual offsets, (6) transfers this normalized block mean with error \(o(1)\). Short terminal blocks in the \(g\) classes contribute an \(o(1)\) fraction since \(B=o(m)\). The independent-offset bounded-differences variance for the globally pasted count divided by \(n\) is \(O(m^{-\gamma})=o(H^2)\), by its one-site Lipschitz property and the preceding variance calculation. This proves (8).
