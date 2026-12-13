# How many sites a pair of equal sums must omit

Let \(n=\lceil\log_2p\rceil\) and let \(Y_n(x)\) count the different subset sums of \(1,x,\ldots,x^{n-1}\) in \(\mathbb F_p\). Define \(u_n(x)\) as the smallest number of sites omitted by two disjoint subsets with the same sum. Either subset may be empty. Define \(u_n^{=}(x)\) by also requiring their cardinalities to agree. These definitions include the pair of empty sets. Thus \(u_n(x)\) is exactly the fewest zero coefficients in a length-\(n\) signed polynomial that vanishes at \(x\), where both end positions count even when unused.

Fix a nontorsion algebraic unit \(\beta\) with monic minimal polynomial \(P\) of degree \(d\ge2\) and \(H=\ln M(P)<\ln2\). For length \(k\) over \(\mathbb Z[\beta]\), let \(S_k\) and \(B_k\) be the value sets of polynomials of degree below \(k\) with coefficients in \(\{0,1\}\) and \(\{-1,0,1\}\), respectively. Write \(D_k\) for the fewest zero coefficients of a length-\(k\) signed polynomial vanishing at \(\beta\).

For **each fixed \(k\) with \(|B_k|<2^k\)**, every sufficiently large dyad \(X<p\le2X\) contains a positive proportion of primes with a multiplier \(x\) of order greater than \(\sqrt p\) at which
\[
 \frac{\ln Y_n(x)}n=\frac{\ln|S_k|}k+o(1),\qquad
 \frac{u_n(x)}n=\frac{D_k}k+o(1),\qquad
 \frac{u_n^{=}(x)}n=\frac{D_k}k+o(1).
 \tag{1}
\]
Errors tend to zero with \(X\) for the fixed input. The proportions may depend on \(\beta\). Infinitely many such \(k\) have \(D_k\ge1\) and \(\ln|S_k|/k\le H+\epsilon\), for every \(\epsilon>0\). In particular there are actual prime power lists for which **every** equal pair omits a positive fraction of the sites even at a prescribed growth exponent arbitrarily close from above to \(H\).

## Preserving all binary equalities with linearly many residue classes

Set \(n_0=\lfloor\log_2 X\rfloor\). Take the largest prime \(m\le n_0/k\). The prime number theorem gives \(m\sim n_0/k\). For every prime in the dyad, \(n=km+r\) with \(0\le r=o(m)\). The maximum width \(N=n_0+2\) also has this property. Take a root \(\gamma\) of \(T^m-\beta\). For all large \(m\), \(1,\ldots,\gamma^{m-1}\) are independent over \(K=\mathbb Q(\beta)\). Indeed if \(e=[K(\gamma):K]\), the norm gives \(N_{K(\gamma)/K}(\gamma)^m=\beta^e\). In the free part of the unit group of \(K\) some fixed coordinate of \(\beta\) is nonzero. Taking that coordinate forces the large prime \(m\) to divide \(e\), and \(e\le m\). In particular \(P(T^m)\) is the minimal polynomial of \(\gamma\).

In an exponent class \(i\bmod m\), a signed word evaluates to \(\gamma^i b_i\) with \(b_i\in B_k\) or \(B_{k+1}\), according to its length. Independence makes these coordinates unique. Hence the number of signed values at width \(N\) is exactly
\[
 |B_k|^{m-r_N}|B_{k+1}|^{r_N}
   =\exp\{(\ln |B_k|/k+o(1))n_0\},\qquad r_N=N-km.
\]
From each nonzero value take one representative \(G(\gamma)\). Its nonzero integral norm has the bound
\[
 \ln|N_{\mathbb Q(\gamma)/\mathbb Q}G(\gamma)|
     \le dm\ln N+(N-1)H .
\]
In fact \(|G(z)|\le N\max(1,|z|)^{N-1}\) and \(M(P(T^m))=M(P)\). Each norm therefore has \(O_{\beta,k}(\ln n_0)\) prime divisors above \(X\). Since \(\ln|B_k|/k<\ln2\), the union of these prime divisors has size \(o(X/\ln X)\). Counting distinct values before taking norms is what permits \(m\) to grow linearly in the width.

On a positive proportion of the dyad, \(P\) has a root \(z\) of order greater than \(\sqrt p\). For completeness, the prime ideal theorem in \(K\) gives \((1+o(1))X/\ln X\) degree-one prime ideals in the dyad. A pair of low order divides one of \(\beta^j-1\) for \(j\le\sqrt{2X}\). The sum of log absolute norms through this cutoff is at most \(HX+O_\beta(\sqrt X)\), since each term is at most \(jH+d\ln2\). Each low-order pair costs at least \(\ln X\). Removing the finitely many index and discriminant primes, and dividing the remaining pair count by \(d\), proves the assertion since \(H<1\). Also discard the primes \(p=1\bmod m\). Brun–Titchmarsh bounds their count by \(O(X/((m-1)\ln(X/m)))=o(X/\ln X)\). [Degree-one and order count](disjoint-nonzero-binary-representations-at-minus-lehmers-number.md)

At every remaining such prime outside the norm exceptions there is a unique \(x\) with \(x^m=z\), and \(x\) has the same order as \(z\). Evaluation at \(x\) maps \(\mathbb Z[\gamma]\) to \(\mathbb F_p\) since \(P(x^m)=0\). Every nonzero signed value at width \(N\) stays nonzero, by the norm exclusion. Thus every binary equality at width \(n\) holds exactly when it holds at \(\gamma\).

## Counting the compulsory omissions

The split into exponent classes now gives exact identities at these primes:
\[
 Y_n(x)=|S_k|^{m-r}|S_{k+1}|^r,\qquad
 u_n(x)=(m-r)D_k+rD_{k+1}.
\]
For the equal-cardinality requirement, pair off the classes of each length. On each pair use the same optimal signed word in opposite orientations. This balances the two cardinalities. At most one class of each length is left over. Omitting both leftovers gives
\[
                u_n(x)\le u_n^{=}(x)\le u_n(x)+2k+1.
\]
Dividing by \(n\) proves (1).

To force omissions, put \(\overline P=P\bmod 2\), and let \(\tau\) be the multiplicative order of \(T\) modulo \((T-1)\overline P\) in \(\mathbb F_2[T]\). The constant coefficient is one. Since the modulus has degree \(d+1\ge3\), \(\tau\ge3\). A signed word of length \(s\) using every site reduces to \(1+T+\cdots+T^{s-1}\) in characteristic two. If it vanishes at \(\beta\), this polynomial must be divisible by \(\overline P\), which is equivalent to \(\tau\mid s\). Hence when \(k=1\bmod\tau\), both \(D_k\) and \(D_{k+1}\) are at least one, and every equal pair at the marked primes omits at least \(m\) sites.

Finally \(|B_s|\le C_\beta(1+s)^d e^{sH}\). In the Minkowski embedding of \(\mathbb Z[\beta]\), the coordinates of a signed value are bounded by \(s\max(1,|\sigma\beta|)^{s-1}\) for every embedding \(\sigma\). Enlarging this box by a fixed fundamental parallelepiped bounds its lattice-point count by the claimed volume, counting complex coordinates twice. The progression \(k=1\bmod\tau\) consequently supplies arbitrarily large fixed lengths with \(\ln|B_k|/k<\min(\ln2,H+\epsilon)\).

## What this gives for the uniform question

Fix **any** prescribed nonnegative \(g(n)=o(n)\). Lehmer's conjecture is equivalent to the following finite-field assertion. For some \(h_0>0\), on a set of primes of natural density one, every multiplier of order greater than \(\sqrt p\) satisfies at least one of
\[
            \ln Y_n(x)\ge h_0 n,\qquad u_n(x)\le g(n).
\]
The equivalence also holds with \(u_n^{=}\). If Lehmer holds, the first alternative follows from the published counting theorem. If Lehmer fails, choose a fixed nontorsion unit with \(H<\min(h_0,\ln2)\). Select \(k=1\bmod\tau\) as above with \(\ln|B_k|/k<h_0\) and \(<\ln2\). On a positive proportion of every sufficiently large dyad the full list then has \(\ln Y_n(x)<h_0n\) and \(u_n(x)\ge m\sim n/k>g(n)\). This contradicts density one. Thus even the existence of one almost fully supported signed return would suffice **if it could be proved uniformly below a fixed positive growth threshold**. Establishing this dichotomy remains open. The known interior-layer estimate guarantees equal pairs when the number of allowed omissions exceeds a constant times the collision exponent. [Finite-field counting theorem, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3) · [Prescribed-layer estimate](how-many-nonzero-repeated-residues-occur-at-each-prescribed-layer.md)

## A linear version using only the parity of the collisions

In the binary vector space \(\mathbb F_2^n\) let \(C_n(x)\) be the linear span of the supports of all signed zero sums. Equivalently it is the span of the XOR differences of binary words with the same endpoint. Define \(v_n(x)=\mathrm{dist}(\mathbf 1,C_n(x))\), using Hamming distance. Always \(v_n(x)\le u_n(x)\). At the constructed primes the code is the direct sum of \(m-r\) copies of the length-\(k\) native code and \(r\) copies of the length-\(k+1\) native code. Indeed each returning word returns separately on every class, and each single-class returning word is itself an allowed return on the full list.

For \(k=1\bmod\tau\), on each class the binary remainder of the all-ones word modulo \(\overline P\) is nonzero, while the whole local code has remainder zero. Hence \(v_n(x)\ge m\). More explicitly, on each of the \(m\) classes there is an odd-size set of at most \(k+1\) sites such that the parity of the selected bits on that set is determined by the endpoint of the full word. Choose a binary linear functional on the local remainder space that takes value one on the remainder of the all-ones word. Its values on the monomials specify the asserted sites. These \(m\) parity checks have disjoint supports and are independent. Their \(2^m\) joint outcomes all occur. The density-one dichotomy above thus remains equivalent to Lehmer when \(u_n\) is replaced by the weaker \(v_n\). It suffices for a linear combination over \(\mathbb F_2\) of actual collision supports to cover all but \(g(n)\) sites with odd multiplicity.

There is an elementary lower bound on the size of any one nonzero parity check at an arbitrary \(x\). Let \(l\) be the least degree of a nonzero signed return after removing its initial zero coefficients. Its first and last coefficients are then odd. When \(l<n\), orthogonality to its shifts at all positions through \(n-1-l\) gives a binary recurrence of order \(l\) for each vector of \(C_n(x)^\perp\). A run of \(l\) zeros in the vector propagates forward and backward throughout the vector, so a nonzero check has weight at least \(\lfloor n/l\rfloor\). Also \(2^l\le Y_n(x)\) since the first \(l\) sites have no collision. This bounds the weight of a check from below in terms of the observed growth rate. It does not exclude checks of growing fixed weight as the choice of the unit varies. [Dyadic relation codes of geometric walks](../../solved-conjectures/research/lehmer-mahler-measure/when-two-geometric-walks-have-the-same-dyadic-relation-code.md)

## Support and the weighted return when full preservation is unnecessary

Keep \(k\) fixed, with the same prime \(m\) and high-order reductions. Even without the assumption \(|B_k|<2^k\), outside \(o(X/\ln X)\) primes the following rates hold at all such roots for any fixed real \(t\ge2\):
\[
 \frac{\ln Y_n(x)}n=\frac{\ln|S_k|}k+o(1),\qquad
 \frac1n\ln R_{n,x}(t)=\frac1k\ln R_{k,\beta}(t)+o(1),
\]
where \(R_{s,y}(t)=\sum_W t^{\#\{i:W_i=0\}}\) sums over the length-\(s\) signed words returning to zero at \(y\). In particular \(R_{n,x}(2)/4^n\) is the fair binary collision probability. Fourier orthogonality gives the prime-field formula
\[
 R_{n,x}(t)=\frac1p\sum_{a\bmod p}\prod_{i=0}^{n-1}
       \bigl(t+2\cos(2\pi a x^i/p)\bigr).
\]
The expression on the left has nonnegative coefficients. Its order of vanishing at \(t=0\) is \(u_n(x)\).

Here are the estimates for the two possible widths in the dyad. Pick one binary representative per distinct native endpoint at a given width, and let \(S=|S_k|^{m-r}|S_{k+1}|^r\). For distinct representatives, the difference is a nonzero signed native value, whose norm has \(O_{\beta,k}(\ln n)\) prime divisors above \(X\). Sum over dyadic primes the fraction of ordered pairs of representatives that are distinct and acquire equal endpoints, taking the largest such fraction over reducing roots at each prime and zero when there are none. The sum is \(O_{\beta,k}(\ln n)\), since the maximum of a sum of nonnegative terms is bounded by the sum of their maxima. Outside \(o(X/\ln X)\) primes that fraction is at most \((\ln X)^3/X\), for both widths. Cauchy–Schwarz gives \(Y_n(x)\ge(1/S+(\ln X)^3/X)^{-1}\), while \(Y_n(x)\le S\le2^n=O(X)\). This proves the rate, including when \(|S_k|=2^k\).

Similarly give each signed word probability \(t^{\#\text{zeros}}/(t+2)^n\). The total mass of words that acquire a new zero at any specified reducing root is at most \((\ln X)^3/X\) outside \(o(X/\ln X)\) primes, by the same norm count and Markov inequality. The native return polynomial is exactly \(R_{k,\beta}(t)^{m-r}R_{k+1,\beta}(t)^r\). The all-zero word alone has probability \((t/(t+2))^n\ge2^{-n}\) for \(t\ge2\). Thus the extra probability costs at most a factor \(1+O((\ln X)^3)\) relative to the native return probability. Taking logarithms proves the second rate.

A positive fraction of compulsory omissions also survives under the weaker hypotheses \(D_k>0\) and \(|S_k|<2^k\). For \(z\in B_s\), let \(d_s(z)\) be the fewest holes among signed words taking value \(z\), and set \(A_s(t)=\sum_{z\in B_s}t^{d_s(z)}\). Then \(A_k(0)=|S_k|\), since a full sign word takes the value twice an ordinary subset sum minus the fixed sum of all sites. Choose \(0<t<1\) and then \(0<\eta<D_k/k\) so that \(t^{-\eta k}A_k(t)<2^k\). At most
\[
       t^{-\eta n}A_k(t)^{m-r}A_{k+1}(t)^r
\]
distinct native values admit a realization with at most \(\eta n\) holes, by additivity of the minimum over independent classes. None is zero for all large dyads, since \((m-r)D_k>\eta n\). Their total number is \(\exp((\ln2-c)n)\) or smaller for some \(c>0\). Excluding their norm divisors at both widths again costs \(o(X/\ln X)\) primes. Every remaining high-order root has \(u_n(x)>\eta n\) and the stated support exponent, even when extra collisions can occur elsewhere.

## A dimension-independent limit for the logarithmic derivative

For the full prime list put \(R(t)=R_{n,x}(t)\) and \(u=u_n(x)\). For \(0<t<1\) give each signed return probability proportional to \(t^{\#\text{zeros}}\). The normalized mean number of holes is \(L(t)=tR'(t)/(nR(t))\). Its approximation to the minimum is uniform in both the width and the multiplier:
\[
       0\le L(t)-u/n\le\frac{\ln3}{\ln(1/t)}.                       \tag{2}
\]
Indeed the entropy of this law is \(\ln R(t)+nL(t)\ln(1/t)\), at most \(n\ln3\). At least one return has \(u\) holes, so \(\ln R(t)\ge-u\ln(1/t)\). This proves (2), including when the only return is the zero word.

The same uniform estimate holds for the normalized count \(N(r)\) of complex zeros of \(R\) in \(|z|\le r\), counted with multiplicity, for \(0<r<1\):
\[
       0\le N(r)-u/n\le\frac{\ln3}{\ln(1/r)}.                       \tag{3}
\]
Divide \(R\) by \(t^u\) to give a monic integral polynomial \(Q\) with positive constant coefficient. Its Mahler measure satisfies \(M(Q)\le\max_{|z|=1}|Q(z)|\le R(1)\le3^n\). Factoring \(Q\) gives \(\sum_{0<|z_i|<1}\ln(1/|z_i|)=\ln M(Q)-\ln Q(0)\le n\ln3\). This proves (3). The logarithmic derivative in (2) can also be written \(n^{-1}\sum_{R(z_i)=0} t/(t-z_i)\). Positive real \(t\) never hits a zero. These zeros belong to the explicitly displayed return polynomial.

Thus the uniform question can be asked entirely of this one polynomial. There must exist \(h_0>0\) and a set of primes of density one such that
\[
 \lim_{t\downarrow0}\limsup_{p\to\infty}
 \max_{\substack{\mathrm{ord}_p(x)>\sqrt p\\
       R_{n,x}(2)>4^n\exp(-h_0 n)}} \frac{tR'_{n,x}(t)}{nR_{n,x}(t)}
       =0,                                                           \tag{4}
\]
with the primes restricted to that set and an empty maximum assigned zero. The same criterion uses \(N(t)\) in place of the logarithmic derivative. If Lehmer holds, the finite-field theorem gives exponential support there. The lexicographically least representatives of the endpoints then shatter a linearly large set of sites. Such sites have distinct binary sums, so the maximal binary endpoint probability, hence also the fair collision probability, is exponentially small. Choosing \(h_0\) smaller than this exponent proves (4). If Lehmer fails, choose the unit and \(k\) in the dichotomy above so that \(\ln|B_k|/k<h_0\) and each large dyad has the stated positive proportion of marks. There \(R(2)/4^n\ge1/Y_n(x)>\exp(-h_0n)\), by Cauchy–Schwarz, and \(u/n\ge1/k-o(1)\). Both counts in (2) and (3) are then bounded away from zero on those marks for every \(0<t<1\). This disproves (4) under failure of Lehmer. The uniform error bounds justify taking the long-width limit first. The remaining estimate in (4) concerns the multiplicity at the origin for the specified high-collision marks. [Shattering argument for binary endpoint sets](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md#support-size-and-dissociation)

## One set of omissions supporting exponentially many balanced signings

An unconditional bound complements the obstruction. Given any list \(a_1,\ldots,a_n\) in any abelian group with \(Y=\exp(o(n))\) binary endpoints, let \(b\) be the maximum number of sites having all binary subset sums distinct. One can discard a **single fixed set of \(O(b+1)\) sites** and obtain \(2^{n-o(n)}\) different signings of every remaining site with both signed sum zero and equally many plus and minus signs. In particular each resulting signing yields a pair of complementary, equal-size subsets of that same retained set with the same sum. In odd prime order every pair so obtained has one and the same target, half the sum of the retained set.

Here are finite bounds. Use the augmented sites \((a_i,1)\), and write \(b'\) for their maximum dissociated size. Put \(V(n,j)=\sum_{i=0}^{\min(j,n)}\binom ni\) and \(s=\lceil\sqrt{2n\ln(2(n+1)Y)}\rceil\). At least half of all binary words \(B\) have a word \(B'\) in the same augmented endpoint fiber with \(d(B,B')\ge n-s\). Indeed the words in each fiber with no such partner form a family of Hamming diameter at most \(n-s-1\). Kleitman's diameter theorem and the binomial tail bound give density at most \(\exp(-(s+1)^2/(2n))\) for each such family, and there are at most \((n+1)Y\) fibers. The statement also holds directly for \(s\ge n\) by taking \(B'=B\). [Per-fiber diameter bound](../../solved-conjectures/research/lehmer-mahler-measure/how-many-prescribed-signs-can-belong-to-one-zero-sum.md#the-diameter-bound-in-the-actual-endpoint-fiber)

For each of these \(B\), begin with the signed word \(B-B'\), having at most \(s\) omitted sites. While its omitted sites support a nonzero signed return of the augmented list, include one such return on those sites. This leaves at most \(b'\) omissions, and the signs already assigned never change. Complete the final ternary word to a binary word by turning its signs into bits and choosing a fixed bit at its zeros. This binary word agrees with \(B\) everywhere that \(B-B'\) was nonzero. Consequently at most \(V(n,s)\) input words can yield the same final ternary word. There are at most \(V(n,b')\) final sets of omissions. One fixed set therefore supports at least \(2^{n-1}/[V(n,s)V(n,b')]\) balanced signings returning to zero.

To see \(b'=O(b+1)\), on \(r=b'\) augmented-dissociated sites there are at least \(2^r/(r+1)\) original endpoints. The shattering bound on those sites gives at most \(V(r,b)\) endpoints. These inequalities force \(r=O(b+1)\) by the binary entropy bound on \(V(r,b)\). Since \(b\le\log_2Y=o(n)\) and \(s=o(n)\), the finite estimate has the claimed exponent.

This also quantifies which small positive weights can be reached in the return polynomial. On every sequence of such lists, if \(t_n\downarrow0\) with \((b+1)\ln(1/t_n)=o(n)\), this one fixed mask gives \(R_{n}(t_n)\ge 2^{n-o(n)}\). The unrestricted upper bound \((2+t_n)^n\) has the same exponent. Thus \(\ln R_n(t_n)/n\to\ln2\). For example one may take \(t_n=\exp(-\sqrt{n/(b+1)})\). In the uniform dichotomy, \(h_0\) must be fixed first. For any fixed seed and lane length in the obstruction above, every full-list return still has at least \(n/k-o(n)\) holes.

A bound directly in terms of the measured collision probability is available at every width. Write \(E=-\ln(R_n(2)/4^n)\) and \(s_E=\lceil\sqrt{2n(E+\ln2)}\rceil\). Then for \(0<t\le1\),
\[
 R_n(t)\ \ge\ \frac{2^{n-1}e^{-E}}{V(n,s_E)}\,t^{E/\ln2}.          \tag{5}
\]
Use an original endpoint fiber of mass at least \(e^{-E}\), since the maximum mass dominates the collision probability. Its words without a partner at distance at least \(n-s_E\) have cube mass at most \(e^{-E}/2\) by the same diameter estimate. On each of the other words perform the preceding extension using the original sites. The result has at most \(b\) holes. There is no need to group by the final omission set for (5). Each final word has at most \(V(n,s_E)\) preimages. Conditioning on all sites outside a dissociated \(b\)-set gives \(e^{-E}\le 2^{-b}\), so \(t^b\ge t^{E/\ln2}\). This proves (5).

In particular, for \(0<h\le10^{-4}\), \(n\ge10/h\) and \(E\le hn\), one has \(R_n(t)\ge2^{n/2}\) simultaneously for \(\exp(-c/h)\le t\le1\), where \(c=(\ln2)^2/4\). Indeed \(s_E/n\le2\sqrt h\le0.02\), so \(n^{-1}\ln V(n,s_E)\) is at most the binary entropy at \(0.02\), which is below \(0.1\). The term \(t^{E/\ln2}\) costs at most \(n\ln2/4\) in the logarithm. Substituting in (5) proves the bound. The \(1/h\) scale in the logarithm is necessary for general lists. For example, take \(b\) independent powers of two in a prime field large enough to preserve their binary sums, and \(n-b\) zero sites. Here \(E=b\ln2\) and \(R_n(t)=t^b(2+t)^{n-b}\). Extending the lower bound to arbitrarily small \(t\) at a fixed \(h\) requires more information about the geometric list.

## An explicit instance at the golden ratio

Take \(\beta=\varphi\), \(\varphi^2=\varphi+1\), and \(k=10\). Here \(\tau=3\), \(|S_{10}|=232\) and \(|B_{10}|=905<1024\). The counts can be reproduced starting with the single pair \((0,0)\), adding each allowed multiple of \((a,b)\) to every current pair and removing duplicates. Start with \((a,b)=(1,0)\) and update to \((b,a+b)\) at each step. The successive signed counts through length ten are \(3,9,19,37,67,117,199,333,551,905\). Three adjacent disjoint translates of \(T^2-T-1\) use nine of ten sites, so \(D_{10}=1\). At length eleven use two such blocks and \(T^4-T^3-T-1=(T^2-T-1)(T^2+1)\) on the last five sites to get \(D_{11}=1\). This gives explicit high-order prime lists with \(u_n(x)=m\), \(u_n^{=}(x)=m+O(1)\) and \(\ln Y_n(x)/n\to\ln(232)/10\). Their largest possible common cardinality is \((9/20+o(1))n\). This example has a positive growth exponent.

Keeping multiplicities in the same recursion and weighting a zero digit by \(t\) gives
\[
 R_{10,\varphi}(t)=32t+12t^2+48t^3+64t^4+8t^5+12t^6+16t^7+t^{10}.
\]
The exact factorization \(R_{n,x}=R_{10,\varphi}^{m-r}R_{11,\varphi}^{r}\) holds for every prime and root retained in (1). In particular its normalized zero count has an atom tending to \(1/10\) at the origin.
