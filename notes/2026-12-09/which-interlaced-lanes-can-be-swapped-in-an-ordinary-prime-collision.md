# Which interlaced lanes can be swapped in an ordinary prime collision?

At \(y\in\mathbb F_p^\times\), sample two independent original fair \(n\)-bit words. Partition the sites into lanes, and let \(D_i\in\mathbb F_p\) be their endpoint difference on lane \(i\), with its original powers in place. Condition on the full collision \(A=\{\sum_{i<r}D_i=0\}\), and put \(E=-\ln\Pr(A)\). Swapping the two words on lanes in \(I\) changes the first endpoint by \(\pm\sum_{i\in I}D_i\), with one fixed overall sign. Each new endpoint still uses ordinary binary digits.

There are genuine high-order prime examples in which every lane is injective, yet all \(r\) lanes of a typical returning pair participate in a **single minimal zero sum**. In particular a bound on the number of lanes in such a component cannot hold uniformly, even for the one known degree-ten Salem source. The finite-group estimate below instead describes the dissociated set that a slow collision forces among its random lane differences.

## A finite bound conditional on the actual return

Before conditioning, the \(D_i\) are independent. Suppose \(\max_z\Pr(D_i=z)\le e^{-h}\) for every lane. Their maxima are attained at zero, by Cauchy–Schwarz on the two copies of the same endpoint law. Given a realization of \((D_i)\), let \(R\) be the dimension over \(\mathbb F_p\) of the span of all vectors \(v\in\{-1,0,1\}^r\) for which \(\sum_i v_iD_i=0\). For every odd prime and \(1\le s\le r\),
\[
          \Pr(R\ge s\mid A)\le\min\{1,\exp[E-s(h-r\ln3)]\}.             \tag{1}
\]
Indeed select any fixed \(s\)-row signed matrix of row rank \(s\). Conditional on the nonpivot lane differences, simultaneous satisfaction of its equations determines all pivot differences uniquely. The unconditional probability is at most \(e^{-sh}\). Sum over at most \(3^{rs}\) ordered matrices and divide by \(\Pr(A)\). Conditional on \(R\), there is a set of at least \(r-R\) dissociated lane differences: delete pivot columns for their entire signed relation space. Its remaining coordinates admit no nonzero signed relation. Swapping just these lanes yields at least \(2^{r-R}\) distinct ordinary binary endpoints.

If a collision admits a partition into \(s\) nonempty zero-sum blocks, their disjoint indicator rows are independent. A sharper bound for this event is
\[
          \Pr(\text{such a partition}\mid A)\le e^E {r\brace s}e^{-sh},
\]
where \({r\brace s}\) counts set partitions. Each predetermined partition imposes \(s\) independent conditions by the pivot argument. More generally, disjoint zero sums on at least \(s\) subsets without requiring complete coverage have conditional probability at most \(e^{E-sh}(s+1)^r\), by assigning each lane a block or the unused class. If with conditional probability \(\rho\) at least \(\theta r\) lanes can be covered by disjoint zero sums of size at most \(b\), take \(s=\lceil\theta r/b\rceil\) of those sums to get
\[
                         E\ge sh-r\ln(s+1)+\ln\rho .
\]
Thus injective lanes of length \(m\gg\ln r\) would force positive per-site collision growth if this covering held at fixed \(b,\theta>0\) with \(-\ln\rho=o(rm)\).

For the original positions one can supply fast lanes before testing that extra condition. Fix \(0<\gamma<1/2\) and take \(n=\lceil\log_2p\rceil\). On a density-one set of primes, every \(y\) of order \(>p^{1/3}\) has, among all primes \(r\in[n^\gamma,2n^\gamma]\), at most \(O_\gamma(1)\) exceptions to full injectivity of every residue-class lane modulo \(r\). Indeed the prime-stride theorem tests a prefix of \(y^r\) of length \(\asymp\ln p\), longer than each of these lanes, and its stride threshold is polylogarithmic in that length. Its totient condition holds since \(\varphi(t)\ge\sqrt{t/2}\). In (1) take \(h=\lfloor n/r\rfloor\ln2\). For every sequence of these marks with \(E=o(n)\), conditional on \(A\) the same pair has \((1-o(1))r\) dissociated lane differences at every nonexceptional stride in the band with probability tending to one. For each fixed \(\epsilon>0\), the probability that any such stride has \(R\ge\epsilon r\) is at most \(\exp[-(\epsilon\ln2-o(1))n]\) by (1) and a union bound. In particular a subexponential support would force this simultaneous property. [Prime strides with full injectivity](../../solved-conjectures/research/lehmer-mahler-measure/prime-strides-with-nearly-all-binary-positions-independent.md)

## An exact calculation at Salem radicals

Let \(\tau=1.176280818\ldots\) have minimal polynomial
\[
            P(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1.
\]
Put \(d=10\), \(w=9\) for the number of nonzero coefficients, \(H=\ln\tau\), and let \(\beta=\tau^{1/k}>0\), where \(P(T^k)\) is irreducible. Use \(r\) residue classes modulo \(r\) at the original word width. For \(g=\gcd(r,k)\) write \(\mathcal C\) for the signed vectors whose coordinates are constant on each residue class modulo \(g\).

At \(\beta\), and at **every** reducing root \(y\bmod p\) whenever \(dk\ln n+(n-1)H<\ln p\), there are absolute \(c,C>0\) for this fixed Salem source such that
\[
  \Pr\big(\{v\in\{-1,0,1\}^r:\sum v_iD_i=0\}\ne\mathcal C\mid A\big)
             \le \min\{1,C3^r\exp[-c n/(r+k)]\}.                        \tag{2}
\]
In particular for \(r(r+k)=o(n)\) and \(n/(r+k)\to\infty\) the failure probability tends to zero. The prime condition holds at \(n=\lceil\log_2p\rceil\) for \(k=o(n/\ln n)\). A difference word and every signed weighting of its lanes are signed polynomials of degree below \(n\). Any nonzero native value of such a polynomial has integral norm of log absolute value at most \(dk\ln n+(n-1)H\), since the Mahler measure of \(P(T^k)\) is \(\tau\). Hence both zero tests transfer in both directions.

On a native return the contributions from each class of sites modulo \(k\) vanish separately: \(1,\beta,\ldots,\beta^{k-1}\) are a basis over \(\mathbb Q(\tau)\). In particular the contributions from each class modulo \(g\) vanish. This proves \(\mathcal C\) is always present. To bound any other signed vector \(v\), periodicity modulo \(r\) and failure of invariance under the shift by \(k\) give an index \(0\le t<r\) with \(v_t\ne v_{t+k}\), interpreting indices modulo \(r\). The signed polynomial \(T^tP(T^k)\) is an ordinary return, but its weighted endpoint is nonzero. Indeed, after removing \(\beta^t\), its weighted endpoint is
\[
        \sum_{j=0}^{d}v_{t+kj}P_j\tau^j .
\]
For this to vanish the displayed coefficient polynomial of degree at most \(d\) would have to be proportional to \(P\). Its coefficients at \(0\) and \(1\), where \(P_0=P_1=1\), rule this out.

Choose a positive multiple \(B\) of \(r\) with \(dk<B\le dk+r\). The copies of the return starting at \(t,t+B,t+2B,\ldots\) have disjoint supports. Their nonzero weighted endpoints are successive multiples of \(\beta^B>\tau^{10}>2\) of a common scalar, so their binary subset sums are all distinct. At least \(n/(dk+r)-O(1)\) such copies fit in the word. Let their number be \(M\) and let \(A_v\) be the event that both the ordinary and the weighted difference are zero.

For each subset \(I\) of the copies prescribe the signed digits of the return on the \(w\) occupied sites of each chosen copy, and require a joint zero on all other original digits. The first prescription costs \(4^{-w|I|}\). The probability of joint zero on the remaining sites is at least \(\Pr(A_v)\): their joint difference is a difference of independent, identically distributed vectors and peaks at zero, and adding independent coordinates averages translates of that distribution. These prescriptions all give ordinary returns and their weighted endpoints distinguish the different \(I\). Thus
\[
            \Pr(A)\ge(1+4^{-w})^M\Pr(A_v).
\]
There are at most \(3^r\) signed vectors. This proves (2). [Local changes of actual returning words](when-two-ordinary-prime-collisions-recover-the-whole-polynomial-gcd.md#a-local-change-of-a-return)

Under the good event in (2), each residue class modulo \(g\) contains \(r/g\) lanes and supplies exactly one primitive zero sum using all its members. Two binary swap masks give the same endpoint precisely when their difference is constant on each class. Within one class this identifies only the empty and the full choice. Therefore one conditioned pair produces exactly
\[
                         (2^{r/g}-1)^g
\]
different ordinary endpoints by lane swaps. With \(k=1\) and any \(r\to\infty\) with \(r=o(\sqrt n)\), there is exactly one primitive component on all \(r\) lanes. Each lane is injective once \(\tau^r>2\), by leading-term separation and the same norm bound. Meanwhile the entire support has at most \(\exp[nH+O(\ln n)]\) members by counting integral values in the archimedean box, so its bit-normalized exponent is at most \(\log_2\tau+o(1)\). High-order degree-one reductions of \(\tau\) occur on a positive proportion of the dyadic primes. At \(r=5k\) the same formula gives \(31^k\) distinct swap endpoints and \(k\) primitive five-lane components. These examples exhibit the exact information loss in treating separately injective lanes as jointly injective. They do not yield a uniform positive support rate as the source varies. [High-order Salem reductions and exact native tests](when-two-ordinary-prime-collisions-recover-the-whole-polynomial-gcd.md#every-large-reduction-of-a-fixed-small-salem-number)

## Even a rare bounded-size decomposition at the Salem source

For the actual \(k=1\) source, fix an integer \(b\ge1\) and \(0<\theta\le1\), let \(r\to\infty\) with \(r\ln(2r)=o(n)\), and keep the native or faithful prime model above. Conditional on \(A\), the probability that some disjoint zero sums of at most \(b\) lanes cover at least \(\theta r\) lanes is at most \(\exp(-c_{b,\theta}n)\) for large \(n\). Thus the subexponential conditional probability in the sufficient criterion is genuinely stronger than a consequence of positive growth.

Fix a proposed collection of \(s=\lceil\theta r/b\rceil\) disjoint nonempty blocks \(B_1,\ldots,B_s\) of size at most \(b\); any cover of the stated size contains at least this many. For large \(r>b\) each block has a member \(t_j\) with \(t_j+1\notin B_j\) cyclically. These chosen residues are distinct. The \(P\)-edit at phase \(t_j\) changes the statistic for \(B_j\), by the preceding polynomial argument with \(v=\mathbf1_{B_j}\). Let \(U_j=t_j+\operatorname{supp}(P)\bmod r\). Join two distinct blocks if \(U_i\cap B_j\ne\varnothing\), \(U_j\cap B_i\ne\varnothing\), or \(U_i\cap U_j\ne\varnothing\). Each \(U_i\) meets at most \(w\) of the disjoint blocks. Its intersections with other \(U_j\)'s allow at most \(w^2\) distinct \(t_j\)'s. The conflict graph has at most \((w+w^2)s\) edges, hence an independent set of at least \(s/(1+2w+2w^2)\) vertices by the greedy random-order independent-set bound.

At each retained phase plant the edits at \(t_j+lr\) fitting in the word. There are at least \(n/(2r)\) per phase for large \(n\); they do not overlap across phases and, since \(r>d\), they do not overlap within a phase. They alter only their own statistic among the retained blocks. The \(\tau^r\)-geometric progression of nonzero changes at each phase is dissociated. Consequently subsets of all these edits give distinct **vectors** of auxiliary endpoints while preserving the ordinary endpoint. Apply the joint zero-probability comparison with this vector and the ordinary endpoint. The conditional probability that all proposed blocks vanish is at most \((1+4^{-w})^{-c s n/r}\). There are at most \((r+1)^r\) collections of labeled blocks with an unused class, counting with repetitions of labels if necessary. Their logarithmic cost is \(o(n)\), which proves the bound.

## One short return is enough in the prime field

There is a finite-field test for the same obstruction that uses no lift of the multiplier. Let \(r\) be an odd prime stride with \(r^{r-1}<p\), \(r\le n/10\), and suppose all lanes of the word are binary-injective. Suppose some nonzero signed return \(F(y)=0\) has weight \(w\) and, after dropping its initial monomial, degree at most \(n/2\). Then at this very prime
\[
 \Pr\big(\text{a nonconstant signed vector annihilates the lane differences}
                       \mid A\big)
     \le 3^r\exp[-c\,4^{-w} n/(r(1+w^2))]                               \tag{3}
\]
with an absolute \(c>0\). In particular for bounded \(w\) and \(r=o(\sqrt n)\) a typical return has exactly one primitive zero-sum block consisting of all lanes. For \(n^\gamma\le r\le2n^\gamma\), \(0<\gamma<1/2\), the same holds with probability tending to one when \(w\le(1-2\gamma-\epsilon)\ln n/\ln4\) for fixed \(\epsilon>0\).

To prove (3), group the terms of \(F(y)\) by residues modulo \(r\), writing their sums as \(U_0,\ldots,U_{r-1}\). This vector sums to zero and is nonzero because each occupied lane is binary-injective. Let \(v\) be any nonconstant signed vector, and write \(V(T)=\sum_{j<r}v_jT^j\). The prime cyclotomic polynomial \(\Phi_r\) does not divide \(V\) over the rationals, since proportionality would force constant coefficients. Moreover \(0<|\mathrm{Res}(\Phi_r,V)|\le r^{r-1}<p\). Hence the transform of \(v\) at every nontrivial character of \(\mathbb Z/r\) is nonzero over the algebraic closure of \(\mathbb F_p\). If \(\sum_i U_i v_{t+i}\) vanished identically in \(t\), the cyclic Fourier transform would force all nontrivial Fourier coefficients of \(U\) to vanish, and its sum is zero as well. Orthogonality applies since \(p\ne r\), contradicting \(U\ne0\).

Take a phase \(t\) with nonzero result. Among the \(\gg n/r\) shifts \(t+jr\) fitting \(F\) in the word, two copies overlap only when their displacement is a difference of sites in its support. At least \(c n/[r(1+w^2)]\) pairwise disjoint copies can therefore be selected. Their weighted changes are a common nonzero multiple of \(y^{jr}\), binary-dissociated by the free-lane hypothesis. Apply the same prescription-and-deletion inequality as for (2), now entirely over the prime field, and sum over signed \(v\).

For fixed \(w,b,\theta\), the probability of a disjoint bounded-size cover as in the previous section is also \(\le\exp[-c_{w,b,\theta}n]\) provided \(r\to\infty\), \(r\ln r=o(n)\) and the stated finite-field conditions hold. For each proposed block choose any changing phase as in the Fourier argument. Its translated support meets the block, hence no phase is chosen for more than \(w\) of the disjoint blocks. The translated support of each chosen phase intersects at most \(w\) tested blocks and overlaps at most \(w^3\) other chosen supports, counting repeated phases. The resulting graph again has a positive fraction of pairwise independent blocks. Within each such phase greedily retain the disjoint copies just counted. Their weighted changes distinguish all joint choices, with exponential cost \(\exp[-c_w s n/r]\) for \(s\) tested blocks. The earlier union bound completes the proof.

In particular (3) applies eventually to **every fixed nontorsion algebraic unit** \(\alpha\) with \(\ln M(\alpha)<\ln2\) at its reducing roots. A fixed signed return exists because its native support at width \(j\) has size at most \(C_\alpha(1+j)^d M(\alpha)^j<2^j\) for large \(j\), by archimedean box counting. At every prime admitting reduction the same word returns. For all sufficiently large strides, some expanding conjugate has \(|\sigma\alpha|^r>2\), proving binary injectivity in each native lane by leading-term dominance. The earlier norm bound transfers it to every large reducing prime at the stated natural width. Thus even for sources of arbitrarily small fixed positive measure, if such sources exist, most pairs colliding at the ordinary endpoint have globally coupled lane differences at every large prime stride \(r=o(\sqrt n)\).
