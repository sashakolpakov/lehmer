# Which interlaced binary class sums can the original endpoint decode?

Let \(S=\sum_{i<n}B_i y^i\) in \(\mathbb F_p\) for independent fair bits and \(y\ne0\). Use natural logarithms for entropy and put \(H=H(S)\). If \(A\) is any prescribed set of \(m\ge1\) original sites, let \(P_{\rm guess}(B_A\mid S)\) be the maximum probability of recovering every bit on \(A\) from the ordinary endpoint, averaged over the fair word. At every prime,
\[
     P_{\rm guess}(B_A\mid S)
       \le \min\!\left\{1,\ 2^{-m}(1+8\sqrt{mH/n})^m,\
                              2^{-m}|\operatorname{supp}S|\right\}.       \tag{1}
\]
When \(n/H\) is sufficiently large, (1) on a submask gives
\[
         P_{\rm guess}(B_A\mid S)\le \exp[-c\min(m,n/H)]                 \tag{2}
\]
for an absolute \(c>0\). When \(mH/n\to0\), (1) gives \(2^{-(1-o(1))m}\), attaining the rate of independent guessing. The upper bound holds even if one chooses the most favorable mask after inspecting \(p,y\), provided it is selected before observing the fair word.

On the density-one prime set in the ordinary power estimate, let \(n=\lfloor\log_2p\rfloor\), \(\operatorname{ord}_p(y)>p^{1/3}\), and let the collision entropy in bits be \(E=-\log_2\Pr(S=S')=o(n)\). Fix any family of residue classes of strides \(4\lceil E\rceil\le k=p^{o(1)}\) within the original \(n\) sites, with \(p^{o(1)}\) tests in total. Write \(A\) for their union. The best probability of recovering the **vector of all their actual class sums** from \(S\) is at most
\[
             \exp[-c'\min(|A|,n/E)]+p^{-1+o(1)} .                      \tag{3}
\]
For one class at \(k\asymp E\), its own sum determines its full \(m\asymp n/E\) bit string except with probability \(p^{-1+o(1)}\), but guessing that same sum from the ordinary endpoint succeeds with probability at most \(\exp(-c'm)\). For any union with \(|A|=o(n/E)\), the stronger rate in (1) transfers. Overlap between the chosen strides costs only the duplicated physical sites. These estimates quantify an obstruction to reconstructing separately fast class sums from a shorter ordinary endpoint. [Ordinary power estimate, equations (1) and (2)](how-quickly-the-powers-of-an-arbitrary-slow-generator-recover-binary-growth.md)

## Information about masks of physical bits

Write \(f(J)=H(\sum_{i\in J}B_i y^i)\), \(h_t=f([0,t))\), and \(\Delta_t=h_t-h_{t-1}\). Adding a site to \(J\) increases entropy by the mutual information between that bit and the augmented sum. Enlarging \(J\) further adds independent noise, which can only decrease this mutual information. Hence \(f\) is submodular and increasing. Multiplication by \(y\) also gives shift invariance, so \(\Delta_t\) decreases and \(\Delta_1=\ln2\).

The mutual information \(I(S;B_A)\) equals \(H-f([0,n)\setminus A)\), since subtraction of the known contribution leaves independent noise. For any ordering of the full sites, this difference is at most the sum over \(i\in A\) of the marginal entropy increments of that ordering. Indeed, exposing \(A\) in order with its entire complement already present only decreases those increments. The increasing order gives \(I(S;B_A)\le\sum_{i\in A}\Delta_{i+1}\). Each residue class modulo \(k\) contributes at most \(H/k+\ln2\) to this last sum: the class starting at zero is largest, and after its first term, each term is bounded by the mean of its preceding \(k\) terms, counting that term itself. If \(A\) is the union of one prescribed class for each of a multiset of strides \(k_j\), this gives
\[
           I(S;B_A)\le\sum_j(H/k_j+\ln2).                               \tag{4}
\]

For an arbitrary mask one also has \(I(S;B_A)\le 2mH/n\). For this, choose an ordering starting at \(a\), visiting \(a,\ldots,n-1\) and then \(a-1,\ldots,0\). All prefixes are intervals. For a fixed \(i\), its total charge over the \(n\) starting sites is \(h_{i+1}+(n-1-i)\Delta_{n-i}\le2H\) by decreasing increments. Average the ordering bound over \(a\). The same argument works for \(F(J)=\mathbb E f(J\cap T)\) where \(T\) is an independent Bernoulli-\(\theta\) mask, since it remains increasing, submodular and shift invariant. [Averaged ordering estimate for a thinned word](a-whole-ball-of-signed-power-sums-inside-one-original-binary-reserve.md#information-about-each-target-in-a-sampled-reserve)

## Allocating disjoint bit sets for the decoding bound

Let \(T\) retain each site other than a prescribed \(i\) independently with probability \(\theta\) and let \(Z_T\) be the sum of the corresponding independent fair bits. The last ordering argument applied to the singleton \(i\) for \(F\), and \(F([0,n))\le H\), gives
\[
     \mathbb E_T I(B_i;Z_T+B_i y^i\mid T\text{ fixed})
                     \le 2H/(n\theta).
\]
Here the increment of \(F\) on inserting \(i\) is exactly \(\theta\) times this expectation. The expression inside the expectation is the Jensen–Shannon divergence between the two conditional endpoint laws. Pinsker's inequality bounds the square of their total variation distance by twice this divergence. Thus
\[
   \mathbb E_T\|\mathcal L(Z_T\mid T)-\mathcal L(Z_T+y^i\mid T)\|_{\rm TV}
                       \le 2\sqrt{H/(n\theta)}.                          \tag{5}
\]

Assign each original site independently to one of \(K=4m\) colors, all equally likely. For each target \(i\) and color \(j\) omit \(i\) itself when computing the total variation \(v_{ij}\) in (5) for that color. Some deterministic coloring has \(\sum_{i\in A}\sum_{j\le K}v_{ij}\le2mK\sqrt{KH/n}\). Discard all colors meeting any target. For each target in turn, assign an unused remaining color minimizing \(v_{ij}\). At least \(K/2\) choices remain at every step. Its assigned distance \(v_i\) is therefore at most twice its row average over all original colors. Consequently the assigned sets \(R_i\) are disjoint, avoid \(A\), and obey
\[
                         \sum_{i\in A}v_i\le 8m\sqrt{mH/n}.              \tag{6}
\]

Now reveal the separate sums \(Z_{R_i}+B_i y^i\) and all leftover bits. This information determines the ordinary endpoint and only improves decoding. The blocks are independent. The optimal joint success probability from them factors as \(\prod_i(1+v_i)/2\), since the optimal probability for distinguishing two equiprobable laws is \((1+v_i)/2\). Arithmetic–geometric mean and (6) give the second term of (1). The last term holds because each target word has probability \(2^{-m}\) and there are only \(|\operatorname{supp}S|\) possible observations. For (2) retain \(\min(m,\lfloor n/(1024H)\rfloor)\) targets, so the second term in (1) on these targets is at most \((5/8)^{\min(m,\lfloor n/(1024H)\rfloor)}\).

The block construction also gives fair, independently switchable target bits within the original tape. In each block and within each fixed block endpoint, pair words of opposite target bits up to the smaller class size; leave surplus words fixed. These are measure-preserving involutions on disjoint sites. Under a fair word, target \(i\) is unpaired with probability \(v_i\), independently between blocks. Given the resulting orbit and every leftover bit, the paired target bits are independent fair coins and the ordinary endpoint is fixed. Thus (6) also bounds the expected number of unpaired targets. Chernoff bounds apply to their sum. This is a posterior probability statement for arbitrary prescribed masks; earlier arbitrary-mask switches guarantee feasibility of all assignments at typical endpoints. [Feasibility for prescribed bits](how-many-prescribed-bits-can-all-be-changed-at-most-fair-endpoints.md) · [Measure-preserving switches for initial bits](how-many-initial-bits-can-be-switched-independently-at-a-fair-prime-endpoint.md)

## Guessing a long class even with a Hamming error allowance

For a single stride \(k\), there is a sharper bound that uses its placement. Let \(r\) be a residue class with \(m\) sites in the original word. Starting at its first site, take \(m-1\) disjoint contiguous blocks of length \(k\), each beginning with one tested bit. Ignore the last tested bit. Reveal the block sums separately and the bits outside the blocks. This information determines \(S\). On each block the first bit has mutual information exactly \(h_k-h_{k-1}=\Delta_k\) with its block sum. For equal priors its optimal error probability is at least
\[
          e_k=h_{\rm bin}^{-1}(\ln2-\Delta_k),
\]
where one inverts the binary entropy in nats on \([0,1/2]\). This follows by averaging the binary conditional entropy and using concavity. Given the separate observations, the posterior target bits are independent. For any fixed Hamming radius the coordinatewise most probable bit string maximizes the mass of the ball, by increasing its probability of a match in each coordinate. Under fair sampling its errors on the \(m-1\) blocks are independent and identically distributed. Thus **any decoder from the ordinary endpoint**, even allowing arbitrary computation, satisfies
\[
 \Pr\big(\text{at most }b(m-1)\text{ errors on the class}\big)
       \le \exp[-(m-1)D_{\rm bin}(b\Vert e_k)]\qquad(0\le b<e_k).        \tag{7}
\]
Here \(D_{\rm bin}\) is the binary relative entropy. The full class event implies the same error bound on the first \(m-1\) positions.

At \(k\ge4\lceil E\rceil\) we have \(\Delta_k\le H/k\le(\ln2)/2\) by decreasing increments and the fair Shannon–collision comparison. So \(e_k\ge h_{\rm bin}^{-1}((\ln2)/2)>0.1100\). Recovering the class bits even with ten percent errors has exponentially small probability in \(m\). At \(k/E\to\infty\), \(e_k\to1/2\), and every fixed error rate below one half has the same exponential obstruction. For a general set \(A=\{a_1<\cdots<a_m\}\), the same proof uses independent consecutive blocks of lengths \(a_{j+1}-a_j\) for \(j<m\); its upper tail is the lower tail of a sum of independent Bernoulli variables with error parameters at least \(e_{a_{j+1}-a_j}\). This permits unevenly spaced tests chosen from several different strides.

## Passing from bit recovery to the actual short class sums

At the stated primes let \(c_j(z)\) be the collision probability at width \(j\). For any class of stride \(k\), its independent \(b\le\lceil n/k\rceil\) bits have law at \(y^k\), up to scalar multiplication. The ordinary power estimate gives
\[
     c_b(y^k)-2^{-b}\ll 2^E k^2(\ln p)^6/p .
\]
For \(b\le1\) there are no distinct collisions. For larger \(b\), a uniform bit string whose class sum has another representation contributes at least \(2^{-b}\) to its conditional off-diagonal collision probability. Thus its probability is bounded by \(2^b(c_b(y^k)-2^{-b})\). Here \(E\to\infty\): Fourier inversion and Hölder over the \(n\) nonzero individual sites bound \(c_n(y)\) by \(4^{-n}\binom{2n}{n}\) when \(n<p\). In particular \(b=o(n)\), so the ambiguity probability is \(p^{-1+o(1)}\) uniformly in these classes. A union bound gives the same error for all tests. Simultaneous correct guesses for the vector of class sums therefore yield the correct bit word on their union except on this event, even for overlapping classes. Finally \(H\le2(\ln2)E\) by the fair-sum entropy comparison. Substitution in (1)–(2) proves (3). This calculation leaves open whether the multiple class sums force ordinary exponential growth through their additive relations. [Fair Shannon–collision comparison](fair-collision-growth-on-every-mask-in-the-multiplicative-order-band.md)
