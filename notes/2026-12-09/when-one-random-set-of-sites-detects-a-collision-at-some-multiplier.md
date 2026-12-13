# When one random set of sites detects a collision at some multiplier

Take all binary subsets of a random set of positions in the same word. Testing one multiplier and allowing the multiplier to be selected after the positions are known have different sharp thresholds, even on the same prime and among multipliers of the same large order.

Let \(\alpha\) be a fixed nontorsion algebraic unit with \(0<H=\ln M(\alpha)<\ln2\). Let \(s\) be the smallest number of nonzero coefficients of a polynomial with coefficients in \(\{-1,0,1\}\) that vanishes at \(\alpha\). Let \(T\) count the distinct size-\(s\) relations after translating their least exponent to zero and fixing its sign. In particular \(3\le s<\infty\) and \(1\le T<\infty\). For \(\phi=(1+\sqrt5)/2\), \(s=3\) by \(\phi^2=\phi+1\).

On \(X<p\le2X\) put \(n=\lceil\log_2p\rceil\). Choose \(R=R(X)\to\infty\) with \(R=o(\ln X)\). There are a fixed positive integer \(A_\alpha\) and a fixed \(\eta_\alpha>0\). At a prime with a reducing root \(z\) of the minimal polynomial of \(\alpha\), consider the strides
\[
 \mathcal D_p=\{R\le r<(1+\eta_\alpha)R:\ \gcd(r,A_\alpha(p-1))=1\},
 \qquad D=|\mathcal D_p|.
\]
Set \(x_r^r=z\) in \(\mathbb F_p^\times\), using the unique root there. Outside \(X^{H/\ln2+o(1)}+O_\alpha(X^{2/3})\) primes, the \(x_r\) at each such \(z\) are distinct, all have the order of \(z\), exceeding \(p^{1/3}\), and the full ordinary word at each satisfies
\[
      |S_n(x_r)|\le\exp(nH+o(n)).
\]
The excluded set is common to all \(z,r\) on the dyad.

Select each site independently with probability \(\theta\to0\), and let \(B\) count the \(r\in\mathcal D_p\) at which two different binary subsets of the selected sites have the same sum. Conditional on any such prime and choice of \(z\), along \(D\to\infty\),
\[
 Dn\theta^s\to\lambda<\infty
 \quad\Longrightarrow\quad B\ \Longrightarrow\ {\rm Poisson}(T\lambda).
 \tag{1}
\]
If \(Dn\theta^s\to\infty\) and \(n\theta^s\to0\), then \(B/(TDn\theta^s)\to1\) in probability. For a single prescribed \(r\), the probability of a collision in this latter regime is at most \(O_\alpha(n\theta^s)=o(1)\). The estimates hold also for a uniform sample of exactly \(m\to\infty\) sites with \(\theta=m/n\). The threshold at an individual prime uses its actual \(D\).

More generally, fix \(k\ge1\), and count a stride only if the selected sites support \(k\) signed relations with disjoint supports at that stride. The probability that *some* stride qualifies tends to zero or one according as
\[
                 D(n\theta^s)^k\longrightarrow 0
        \qquad\text{or}\qquad D(n\theta^s)^k\longrightarrow\infty ,
 \tag{2}
\]
when \(D\to\infty\). Each such stride loses a factor at least \((2^s/(2^s-1))^k\) from the count \(2^{|J|}\) of all words when the \(k\) witnesses have size \(s\), as in the construction below. No lower bound on the full support exponent independent of \(\alpha\) follows from these thresholds.

## Why all the finite relations are accounted for

Write \(K=\mathbb Q(\alpha)\), \(d=[K:\mathbb Q]\). Take \(A_\alpha\) divisible by two and by every prime \(q\) for which \(\alpha\) is a \(q\)-th power in \(K\). There are finitely many such primes since a root is again a unit and the image of \(\alpha\) in the free part of the unit group is nonzero. For \(r\) coprime to \(A_\alpha\), \(T^r-\alpha\) is irreducible over \(K\) by the binomial criterion. Thus \(\beta_r=\alpha^{1/r}\) has degree \(rd\) over \(\mathbb Q\), and \(1,\beta_r,\ldots,\beta_r^{r-1}\) are independent over \(K\). In particular a native signed polynomial vanishes at \(\beta_r\) precisely when its subword in each residue class modulo \(r\) vanishes at \(\alpha\). [Capelli's criterion, Theorems 8.1–8.2](https://arxiv.org/pdf/0904.3057#page=27)

At a fixed \(\alpha\), the number of distinct native values of signed words of length \(l\) is at most \(e^{lH}(C(l+1))^d\). Each embedding lies in a box of radius \(l\max(1,|\sigma\alpha|)^l\). Subdivide real and imaginary coordinates into intervals of length \(1/3\). Two values in the same cell would have a nonzero integral difference norm of modulus below one. This proves the count and, since \(H<\ln2\), also gives a collision of binary words at some finite length. The number of native signed values at \(\beta_r\) is therefore at most \(\exp(nH+O_\alpha(r\ln(2+n/r)))=\exp(nH+o(n))\). Each nonzero value has absolute integral norm at most \(n^{rd}e^{nH}\) by the embedding bound and \(M(\beta_r)=M(\alpha)\). It can vanish at a reducing root on \(O_\alpha(1+r\ln n/\ln X)\) primes of the dyad. Sum over values, the two possible widths, and \(O(R)\) strides. Outside the first exceptional set every signed zero at *any* of these roots lifts. The support bound itself holds even without this exclusion.

The log norm of \(\alpha^j-1\) is at most \(d\ln2+jH\). Summing through \((2X)^{1/3}\) and dividing by \(\ln X\) excludes the second exceptional set. For the remaining primes the common order exceeds the stride interval length. Equality of two roots \(x_r=x_{r'}\) for the same \(z\) would give \(x_r^{r-r'}=1\).

At fixed size \(l\), every primitive signed relation at \(\alpha\) (one having no proper zero subsum with its signs) has gaps at most \(d\ln(l)/H\). Indeed, divide the suffix at a gap \(g\) by its least power. The resulting nonzero algebraic integer has modulus at most \(l\) at each nonexpanding embedding and at most \(l|\sigma\alpha|^{-g}\) at the expanding ones, by using the prefix there. The integral norm gives the assertion. Thus there are finitely many shortest templates. Each shortest support admits exactly one signing up to reversal of all signs, since half the difference of two inequivalent signings would be a shorter relation. For all lengths the number of normalized primitive templates of size \(l\) is at most \(C_\alpha^l\). [Proof of the all-length bound](how-many-primitive-signed-sums-a-fixed-algebraic-unit-can-have.md)

A primitive relation at a lifted root must come from a single residue class modulo \(r\). Consequently every shortest support is of the form \(a+rE\), where \(E\) is one of the \(T\) normalized supports and the translate fits the word. Each such support has \(n-O_\alpha(R)\) possible starting sites per stride. For the shortest supports consider the finite list of their strictly positive internal differences. Choose \(\eta_\alpha\) small enough that the ratio of two distinct entries of the list never lies in \([(1+\eta_\alpha)^{-1},1+\eta_\alpha]\). Then supports belonging to different strides share at most one physical site. Indeed, two shared sites would give equal positive differences \(r u=r'v\). For the same stride, a given shortest support intersects only \(O_\alpha(1)\) other shortest supports. These statements account for shared positions even when the two signings are different.

## Counting a random sample

Let \(Z\) count the selected shortest supports over all strides. Its mean is \(T D n\theta^s(1+O_\alpha(R/n))\). For one support, at each other stride there are \(O_\alpha(1)\) intersecting placements, each sharing at most one site. On its own stride another intersecting support shares at most \(s-1\) sites. Events on disjoint sites are independent. The sum of joint probabilities over ordered intersecting *distinct* supports is therefore
\[
      O_\alpha(D^2 n\theta^{2s-1}+Dn\theta^{s+1}).
\]
At finite positive mean this tends to zero since \(n\theta\to\infty\) (use \(D\le n\), \(s\ge3\)). The corresponding sum of products, including diagonal products, also tends to zero. The dependency graph Poisson bound proves (1) for \(Z\). At diverging mean these bounds, plus the diagonal variance, are \(o((\mathbb EZ)^2)\). [Dependency graph Poisson approximation, Theorem 1](https://dornsife.usc.edu/larry-goldstein/wp-content/uploads/sites/221/2023/06/pacs-1.pdf#page=4)

Longer primitive witnesses have expected count at most \(Dn\sum_{l>s}(C_\alpha\theta)^l=O_\alpha(Dn\theta^{s+1})\). Two shortest witnesses on the same stride have expected pair count \(O_\alpha(Dn^2\theta^{2s}+Dn\theta^{s+1})\), considering disjoint and overlapping pairs separately. Thus replacing \(Z\) by the count of actual bad strides costs \(o(1)\) in expectation at bounded mean and \(o(\mathbb EZ)\) at diverging mean if \(n\theta^s\to0\). This also proves the zero-mean endpoint by Markov's inequality. For one stride the first moment over all primitive lengths is \(O_\alpha(n\theta^s)\).

For (2), \(k\) disjoint signed returns contain \(k\) disjoint primitive ones. By the template bound the expected number of such configurations is \(O_{\alpha,k}(D(n\theta^s)^k)\). For the reverse bound use just one shortest support \(E\). Partition the positions into \(k\) consecutive intervals of comparable length. For each stride in each interval one can choose \(\asymp_{\alpha,k}n\) placements of \(a+rE\) with pairwise disjoint supports: all but \(O_\alpha(R)\) boundary positions are available and each placement excludes only \(O_\alpha(1)\) others. Count \(k\)-tuples comprising one chosen placement from each interval at a common stride. Their expected number is \(\asymp_{\alpha,k}D(n\theta^s)^k\). For distinct strides, requiring an overlap in \(j\) specified intervals costs \(O_{\alpha,k}(n^{-j})\) of the pairs and saves at most \(j\) sampled sites. The relative contribution of intersecting pairs of this type is \(O_{\alpha,k}(1/(n\theta))\). For equal strides placements in an interval coincide or are disjoint. The relative contribution of all equal-stride pairs is at most \(O_{\alpha,k}(D^{-1}(1+(n\theta^s)^{-1})^k)\). Both estimates vanish in the diverging regime, proving the lower assertion by the second moment. On each selected shortest support two binary patterns agree, so on disjoint witnesses the counts multiply as claimed.

For fixed-size sampling, couple Bernoulli selections of means \(m-m^{2/3}\) and \(m+m^{2/3}\) by a common random ordering. With probability tending to one they bracket its first \(m\) sites. All events counting at least a specified number of bad strides are monotone, and changing the density by this factor \(1+o(1)\) preserves each threshold and limiting mean. These counts concern the same sampled sites at all the multipliers.

The explicit fixed-size first moments hold at every width because the probability of including any prescribed \(l\) sites is \((m)_l/(n)_l\le(m/n)^l\). For the golden source the Poisson parameter in (1) is exactly \(\lambda\). In a shortest relation the largest of three positive powers is the sum of the other two. If their exponents are \(a<b<c\), then \(\phi^{c-b}=1+\phi^{a-b}\le1+\phi^{-1}=\phi\), so \(c-b=b-a=1\) and \(T=1\).

For a deterministic set \(J\) of \(m\) sites the number of these golden strides with a three-site witness is at most \(m^{11/6}\). Indeed any witness has sites \(a,a+r,a+2r\). The endpoint pairs have projections onto either coordinate in \(J\), and their sums lie in \(2\cdot J=\{2j:j\in J\}\). The restricted difference bound of Katz and Tao gives at most \(m^{11/6}\) different endpoint differences \(2r\). In particular a set certifying a fixed fraction of the \(D\) strides by three-site collisions needs \(\gg D^{6/11}\) sites, even if chosen after seeing the prime. [Katz and Tao, Theorem 1.1](https://www.intlpress.com/site/pub/files/_fulltext/journals/mrl/1999/0006/0006/MRL-1999-0006-0006-a003.pdf)

## Counting the distinct subset sums themselves

Write \(J\) for the common sample. Let \(E_r=|J|\ln2-\ln|S_J(x_r)|\), and put \(c_s=\ln(2^s/(2^s-1))\). Let \(M_r=\sum_E(n-r\max E)_+\) be the number of placements of all shortest templates at stride \(r\), and \(Z_r\) the number actually found. For Bernoulli sampling,
\[
       \mathbb E|E_r-c_s Z_r|=O_\alpha(n\theta^{s+1}),\qquad
       \mathbb E E_r=c_s M_r\theta^s+O_\alpha(n\theta^{s+1}).
       \tag{3}
\]
Indeed mark the sites of all longer primitive witnesses and of all intersecting pairs of shortest witnesses at this stride. The expected number \(v\) of marked sites is \(O_\alpha(n\sum_{l>s}l(C_\alpha\theta)^l+n\theta^{s+1})\). Delete them. Every remaining primitive witness is shortest and the surviving witnesses are disjoint. On each such support exactly two of the \(2^s\) patterns have the same value and all other values occur once. Any equality on the remaining sites decomposes into primitive signed returns on these disjoint supports. Hence the number of distinct sums is exactly the product of the local counts and of the two choices for each remaining free site. Each deleted site meets at most \(O_\alpha(1)\) shortest placements at this stride. Adding it back changes the log deficit by a number between zero and \(\ln2\), since the enlarged support is a union of two translates of the earlier one. These deterministic comparisons prove (3). For uniform fixed-size sampling use \((m)_s/(n)_s\) for the leading placement probability.

In particular, at the finite-mean threshold of (1), \(\sum_r E_r\) converges in law to \(c_s\) times a Poisson variable of mean \(T\lambda\). At any diverging \(Dn\theta^s\) the sum divided by \(c_s T Dn\theta^s\) tends to one in probability, without a further upper restriction on \(n\theta^s\). This follows from (3), the variance bound for \(Z\), and \(M_r/n\to T\) uniformly.

There is also a simultaneous estimate on the individual supports. If \(\theta\to0\) and \(n\theta^s/\ln n\to\infty\), then
\[
       \max_{r\in\mathcal D_p}
       \frac{|E_r-c_s M_r\theta^s|}{n\theta^s}\longrightarrow0
       \quad\text{in probability}.                                      \tag{4}
\]
Equivalently (4) holds over all admissible integer strides throughout the faithful dyad on a common \(N\)-site tape, with \(N\) in the placement count. To verify it when \(\theta\ge n^{-1/(4s)}\), changing a single mask bit changes \(E_r\) by at most \(\ln2\). Bounded differences and a union bound over \(O(n)\) strides give maximum deviation from the mean \(O(\sqrt{n\ln n})=o(n\theta^s)\) with probability tending to one. For smaller \(\theta\), with probability tending to one no primitive witness larger than \(12s\) occurs anywhere, since \(O_\alpha(n^2\sum_{j>12s}(C_\alpha\theta)^j)=o(1)\). At a given stride, configurations consisting of one witness of size \(\le12s\), or two intersecting shortest witnesses, come from a fixed finite list of patterns up to translation. Their occurrence indicators split into boundedly many classes of disjoint supports, by coloring their intersection graph of bounded maximum degree. Chernoff's inequality on each class gives uniformly in \(r\) a deviation of \(O_\alpha(\sqrt{n\theta^s\ln n}+\ln n)\) for the count of shortest witnesses and an upper bound \(O_\alpha(n\theta^{s+1}+\ln n)\) for the number of other marked configurations. A union bound proves (4). For uniform samples bracket with the two Bernoulli sizes as above; \(E_r\) is monotone under inclusion and their leading terms have ratio \(1+o(1)\).

## Which primes see the simultaneous effect

For each \(\epsilon>0\) there is \(c_{\alpha,\epsilon}>0\) such that \(D\ge c_{\alpha,\epsilon}R\) outside at most an \(\epsilon\) fraction of the dyad's primes for all sufficiently large \(X\). To see this, first exclude from the strides all multiples of primes dividing \(A_\alpha\) or at most a fixed large \(Q\). The remaining count is \(\gg_\alpha R/\ln Q\) for large \(R\), by periodicity and Mertens' product bound. Averaged over the primes of the dyad, excluding the multiples of larger primes dividing \(p-1\) costs
\[
   O_\alpha\!\left(\sum_{Q<q\le (1+\eta_\alpha)R,\ q\ {\rm prime}}
             \frac{R/q+1}{q-1}\right)
   =O_\alpha(R/Q+\ln\ln(3R)).
\]
Here Brun–Titchmarsh applies uniformly because \(q=O(\ln X)\). Choose \(Q\) depending on \(\epsilon\), then use Markov's inequality. The split primes with a degree-one root of the fixed source have positive density by Chebotarev (completely split primes alone suffice). For \(\phi\) the two splitting classes modulo five have relative density \(1/2\).

For instance, take \(R=n^{1-o(1)}=o(n)\) (using the dyad width to define \(R\)). With \(s=3\), \(n^{1/3+\epsilon}\le m\le n^{2/3-\epsilon}\) and fixed \(0<\epsilon<1/6\), one common uniform \(m\)-set detects a collision at some golden radical on a fraction \(1/2-o(1)\) of primes, in probability. One may use the first \(\lceil\log_2 X\rceil\) sites on every prime to make the sample literally common; losing at most one site has no effect on any estimate. To pass from each prime to the same random sample, average the missing-prime fraction over samples, use the preceding bound for each fixed \(\epsilon'\) on the prime exceptions, let \(\epsilon'\downarrow0\), and apply Markov. At every prescribed stride its collision probability tends to zero uniformly on the faithful primes. More sharply, if \(m/n^{1/3}\to\infty\), choose \(R=n/L\) with \(L\to\infty\) and \(L=o(m^3/n)\) to obtain detection by the same argument, using monotonicity for larger \(m\). If \(m=o(n^{1/3})\), the first moment rules it out across the entire family on the faithful primes. The competing powers here have full support at most \(p^{\log_2\phi+o(1)}\). The prime counting problem for arbitrarily small fixed support exponents remains open. [Finite-field equivalence, Theorem 4](https://arxiv.org/pdf/1810.13363)

## An equivalent prime test with sparse observations

Failure of Lehmer's conjecture is equivalent to the following assertion entirely about the finite binary words. For every \(0<\delta,\epsilon<1\) and \(L>0\) there are \(c_1,c_2>0\) with this property. Write \(N=\lceil\log_2 X\rceil\). Take \(\lfloor N^L\rfloor\) uniform samples of \(\lfloor N^{1-\epsilon}\rfloor\) positions of \([0,N)\), using the same samples for all primes in the dyad. With probability tending to one, at least a \(c_1\) fraction of its primes each admit at least \(c_2 N\) distinct multipliers of order \(>p^{1/3}\) such that

* their full natural-width binary support has size at most \(p^\delta\);
* every sample has all \(2^{\lfloor N^{1-\epsilon}\rfloor}\) binary sums distinct at every one of these multipliers.

The samples may have any dependence with the specified uniform marginals. The constants and the lower threshold on \(X\) may depend on \(\delta,\epsilon,L\).

Indeed, under failure of Lehmer choose one fixed nontorsion unit \(\alpha\) with \(H<\delta\ln2/4\) and with no signed relation of length \(s\le (2+L)/\epsilon\). Such a choice follows by passing to a suitable power of a small unit, using the uniform bound on nondegenerate unit equations. It is important here that the weight exclusion holds for all exponent spans. [Small-measure units avoiding every fixed sparse shape](slow-binary-multipliers-without-sparse-relations-of-any-native-width.md)

Now take \(R=c_\alpha N\) with \(c_\alpha>0\) fixed and sufficiently small. The lane value count still has exponent at most \(H+O_\alpha(c_\alpha\ln(2+1/c_\alpha))<\delta\ln2/2\); the norm sieve above costs \(X^{\delta/2+o(1)}\) primes. The coprime-stride count still gives \(\gg_\alpha N\) choices on a positive fraction of the primes with a root, by taking its exceptional fraction smaller than half their density. The order and distinctness arguments still apply. On every faithful prime a collision would require the sample to contain some \(a+rE\) for a primitive template \(E\) of the fixed unit. Across all \(O(N)\) strides, including those inadmissible at some primes, there are \(O(N^2 C_\alpha^j)\) positioned candidates at each size \(j\ge s(\alpha)\). With the fixed-size first moment, the probability of even one occurrence anywhere on any of the \(N^L\) samples is at most
\[
       O_\alpha\!\left(N^{L+2}
               \sum_{j\ge s(\alpha)}(C_\alpha N^{-\epsilon})^j\right)=o(1).
\]
This proves the forward implication on prime and multiplier sets chosen before sampling. Conversely the asserted positive fraction, at every fixed \(\delta>0\), already contradicts the bad-prime bound of Theorem 4 under Lehmer. An order \(>p^{1/3}\) exceeds its iterated-log cutoff, and shorter binary words are contained in the full natural-width word. In particular the conditional conclusion concerns arbitrarily small fixed support exponents, unlike the unconditional golden calculation. The equivalence leaves its existence alternative undecided.
