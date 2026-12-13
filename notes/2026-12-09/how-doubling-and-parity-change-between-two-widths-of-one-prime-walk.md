# How doubling and parity change between two widths of one prime walk

Let \(S_j(x)\) be the binary subset sums of \(1,x,\ldots,x^{j-1}\). Take \(n=\lceil\log_2p\rceil\) and use the original fair walks whose first reunion at \(n\) separates at the three comparison multipliers \(-x,x^2,-x^2\). Write \(g\) for the probability of this event, \(s=n^{-1}\ln(2/g)\), and \(d,H,e\) for the degree, log Mahler measure and fair collision exponent of its selected algebraic unit \(\alpha\). In each dyad, fix \(0<\kappa<1/2\) and consider every mark with \(g\ge X^{-\kappa}\) on the simultaneous good primes in the [moving-source theorem, (5)–(6a)](how-long-all-subset-sums-at-a-slow-first-reunion-agree-with-one-algebraic-source.md). The exceptional proportion is \(O_A((\ln X)^{-A})\) for arbitrary fixed \(A>0\).

Along any such sequence with \(s\to0\), every fixed \(0<c<(\ln2)^2\) gives the following bounds at the **original width**. Put \(S=S_n(x)\). Uniformly in positive integers \(k,h\) with \(kh\le \exp(c/s)\),
\[
  \ln\frac{|khS|}{|hS|}
  \ \ge\ d\ln k-O\!\left(d\,\frac{s\ln(2h/s)}{h}\right).              \tag{1}
\]
In particular \(|2S|\ge 2^{d-o(d)}|S|\). The bound uses the measured cardinalities at a single width. The known lower bound from reserving any one basis is \((3/2)^d\). [Single-basis estimate](../../solved-conjectures/research/lehmer-mahler-measure/bounded-binary-doubling-recovers-every-native-quinary-relation.md#the-degree-cost-of-doubling)

There are explicit holes as well. Suppose \(j\ge d\) and the binary partition is Freiman-isomorphic to its native partition through order \(K\). For integers \(m\ge2,\ h\ge1\) with \(m<p\) and \(m(h+1)-1\le K\), the \(m^d\) sets
\[
        hS_j(x)+m^{-1}\sum_{i<d}a_i x^i,\qquad 0\le a_i<m,             \tag{2}
\]
are pairwise disjoint. Thus every nonzero translate displayed in (2) misses the original \(hS_j(x)\). To prove this, clear \(m\) in an intersection. All coefficients in the resulting signed relation lie in \([-K,K]\), which is the difference of two \(K\)-fold binary boxes. The relation lifts. Reduction modulo \(m\) in the integral power basis of \(\mathbb Z[\alpha]\) forces the two digit vectors \(a\) to coincide. At \(j=n\) one may take \(K=\lfloor\exp(c/s)\rfloor\).

## Removing one basis and retaining almost all the volume radius

Consider a list in a free abelian group of rank \(d\), with \(L\ge1\) disjoint blocks each forming an integral basis. Let \(A\) be its binary support, of cardinality \(Y\). Some basis block has complement with support \(U\) satisfying \(|U|\ge Y^{1-1/L}\). Indeed, choose the lexicographically first binary representative at each endpoint, uniformly over the endpoints. On restriction to a set of sites its representative is still the first for its partial sum. The complements of the \(L\) basis blocks cover every site at least \(L-1\) times. Shearer's inequality gives \((L-1)\ln Y\le\sum_B\ln |S_{B^c}|\). This deletion estimate holds also for lists in a finite group and for blocks of any prescribed size. [Fractional covers of binary sumsets](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md#support-size-and-dissociation)

Let \(C\) be the binary cube of the selected basis, so that \(A=U+C\). In this basis, adding the half-open unit cell to any finite integer set gives volume equal to cardinality. The sum of the thickenings of two finite sets \(V,U\) lies in \(V+U+C+[0,1)^d\). Brunn–Minkowski gives \(|V+U+C|^{1/d}\ge |V|^{1/d}+|U|^{1/d}\). Applying this \(k-1\) times, starting with \(V=A\), gives
\[
     \frac{|kA|}{|A|}\ \ge\
     [1+(k-1)\exp(-\ln Y/(Ld))]^d.                                    \tag{3}
\]
No regularity with respect to changes of width is required. For \(L\) repeated copies of a single basis the exact ratio is \(((kL+1)/(L+1))^d\), so the leading \(k^d\) cannot be increased under these list hypotheses when \(L\to\infty\).

For the power list at a unit, \(L=\lfloor n/d\rfloor\) consecutive blocks qualify. The list consisting of \(h\) copies of the original list has \(hL\) disjoint integral bases and support \(hS_n(\alpha)\). Under Freiman agreement through \(kh\) all support sizes in (3) are the same in the field. The maximal dissociated size of the original field list is at most \(ns/\ln2\) from \(g\le c_n(x)\) and conditioning on the other bits. Binary cube compression gives \(\ln|hS_n(x)|\ll ns\ln(2h/s)\). Finally \(d=o(n)\) by the original degree bound, so \(Ld\sim n\). Applying (3) to the repeated list and using \(1+(k-1)e^{-v}\ge k e^{-v}\) proves (1).

## Many parity classes at the later width, already with digits zero, one and two

In an arbitrary odd prime field let \(Y=|S_j(x)|\), fix a marked integral unit \(\alpha\) of degree \(d\le j\), and put \(L=\lfloor j/d\rfloor\). Delete a \(d\)-block \(D\) by the finite-group argument above, and set \(T=S_{[0,j)\setminus D}(x)\). Write
\[
      b=\ln(p/|T|)\le \ln(p/Y)+(\ln Y)/L .
\]
Choose \(t\) uniformly in \(T\) and a fair binary vector \(a\) on \(D\), independently. Form the field endpoint \(z=2t+\sum_{i\in D}a_i x^i\), using only the digits \(0,1,2\). For each \(t\) fix one original binary representative. Each vector \(a\) in a given fiber determines \(t\) uniquely since \(p\) is odd. The native values in that fiber lie in distinct classes modulo \(2\mathbb Z[\alpha]\), since the \(d\) consecutive powers form an integral basis. For each \(u>0\), with probability at least \(1-e^{-u}\) this single field endpoint has at least
\[
                  2^d\exp(-b-u)                                       \tag{4}
\]
distinct native parity classes of lifts. Indeed the total weight of all fibers smaller than this is at most \(p\,2^d e^{-b-u}/(2^d|T|)\). The differences of their parity vectors have linear span of codimension at most \((b+u)/\ln2\).

This also forces sparse aliases on the deleted basis. If \(\sum_{i=0}^{r}\binom di>\exp(b+u)\), the Hamming balls of radius \(r\) around the parity vectors in any fiber satisfying (4) cannot be disjoint. Two different vectors in it differ on at most \(2r\) basis sites. For signs \(\epsilon_i\in\{-1,1\}\), this gives
\[
     \tfrac12\sum_{i\in I}\epsilon_i x^i\in T-T,\qquad
                    \varnothing\ne I\subseteq D,\quad |I|\le 2r .     \tag{5}
\]
At the algebraic unit the half-sum in (5) is outside its power order, by reduction in that same integral basis. Thus the actual prime equality has no native counterpart.

Now take \(j=\lceil\ln p/e\rceil\). The label-weight estimate in the proof of (6a) of the moving-source theorem gives \(\ln(p/Y)\ll_A dH+\sqrt d+\ln(2n)\). Since \(e\le H\), \(d=o(n)\), and \(H\to0\), the deletion costs \((\ln Y)/L=O(dH)\). Therefore if \(d/\ln n\to\infty\) then \(b=o(d)\) and for any \(u\to\infty\) with \(u=o(d)\), (4) gives \(2^{d-o(d)}\) classes with probability tending to one. One may take \(|I|=O(1+(b+u)/\ln(d/(1+b+u)))=o(d)\) by the binomial bound \(\binom dr\ge(d/r)^r\). This is a statement about the displayed sampling law on the actual ternary endpoints. It supplies a relation at digit height two on the physical interval, while its odd coefficients occupy only a sparse subset of one consecutive basis. The preceding estimates do not settle whether the half of an individual basis site must occur in \(T-T\).

## A low-degree parity obstruction to reaching the signed half

At any odd prime and any \(x\in\mathbb F_p^\times\), take integers \(j>d\ge1\), the first \(d\) sites as the basis block, and \(T=x^dS_{j-d}(x)\). Set
\[
     B=\left\lceil\log_2(p/|T|)\right\rceil .
\]
If \(B<d\), there is a polynomial \(G\in\mathbb F_2[Z]\), with \(G(0)=1\) and \(\deg G\le B\), such that every binary polynomial \(Q\) of degree \(<d\) whose reduction modulo two is divisible by \(G\) satisfies
\[
       Q(x)/2\ \in\ (2B+1)\big(S_{j+B}(x)-S_{j+B}(x)\big).             \tag{6}
\]
On the left \(Q\) is evaluated with its original integer coefficients \(0,1\). In particular \(G=1\) puts the prescribed half itself in this signed digit box. If the half is missing, a nonconstant polynomial of degree at most \(B\) divides every basis parity difference in the fiber used below, after removing its common initial power of \(Z\). The signed box is equivalent to its positive-digit box after one common translation of every target.

For the proof, select a largest fiber of \((t,a)\mapsto2t+\sum_{i<d}a_ix^i\) over \(T\times\{0,1\}^d\). Its set \(\mathcal C\) of binary polynomials has \(|\mathcal C|\ge 2^d|T|/p\ge2^{d-B}>1\). Differences of members, taken modulo two, form a set \(\mathcal D\). Each of these differences is the reduction of a field relation \(W\) whose first \(d\) integer coefficients belong to \(\{-1,0,1\}\), with every remaining coefficient even of absolute value at most two. Indeed subtract the two input polynomials, using one original binary representative of each \(t\) on the sites outside the basis. Let \(a_0\) be the smallest exponent appearing in any member of \(\mathcal D\). All the corresponding integer relations have actual zero coefficients before \(a_0\). Dividing them by \(Z^{a_0}\) therefore gives relations on the original nonnegative sites, of no greater width or height, since \(x\ne0\).

Subtract a fixed member of \(\mathcal C\) in characteristic two and divide by \(Z^{a_0}\) to obtain a set \(C\) of the same size. Now \(C+C\) consists of the compressed parity differences, and \(0\in C\). Set \(V=\operatorname{span}_{\mathbb F_2}(C+C)\), \(r=\dim V\ge d-B\), and \(D=\max_{v\in V}\deg v\le d-1\). The monic gcd \(G\) of \(V\) has constant term one and degree \(g\le D+1-r\le B\), by counting fitting multiples.

To control the number of shifts, put \(V_i=V+ZV+\cdots+Z^iV\). Its maximal degree is \(D+i\) and its gcd is always \(G\). For any nonzero polynomial space \(U\) of dimension \(m\), adjoining \(ZU\) increases its dimension by at least one. If the increase is exactly one, the space \(\{u\in U:Zu\in U\}\) has codimension one in \(U\). Requiring successively \(Zu,\ldots,Z^{m-1}u\in U\) removes at most one more dimension at each step, since the preceding iterate already belongs to \(U\). Some nonzero \(u\) and all its first \(m-1\) shifts thus form a basis by their distinct degrees. In this case \(U\) consists of all fitting multiples of its gcd. Consequently the deficit \(D+i-g+1-\dim V_i\) decreases by at least one per step until zero, then stays zero. Its initial value is at most \(B\). As \(D\ge r-1\ge d-B-1\), all multiples of \(G\) of degree \(<d\) belong to \(V_B\).

It remains to control the integer digit cost. Let \(\mathcal A=\bigcup_{i=0}^{B} Z^i(C+C)\). It generates \(V_B\) and contains \(C+C\). For any nonzero target in \(V_B\) choose a shortest sum of \(l\ge1\) generators. Every subword of a shortest sum is shortest for its own value. The generators in it are independent over \(\mathbb F_2\), since a zero subsum could be deleted. The \(2^{l-1}\) even subsets of the word produce disjoint translates of \(C\): an intersection would put a nonempty even symmetric difference of the two subsets in \(C+C\), giving a representation in at most one step instead of its minimum of at least two. All translates lie in the polynomial space of dimension at most \(d+B\). It follows that \(2^{l-1}|C|\le2^{d+B}\), hence \(l\le2B+1\).

Each generator lifts to an integer relation of height two on \([0,j+B)\). Summing the \(l\) lifts gives a relation \(W\) with \(W\equiv Q\bmod2\). The coefficients of \((Q-W)/2\) are integers of absolute value at most \(l\), by parity and the bound \(|W_i|\le2l\). Its value at \(x\) is \(Q(x)/2\), proving (6).

For the selected slow marks one can take precisely \(j=\lceil\ln p/e\rceil\) here. Indeed \(Y_{j-d}(\alpha)\ge e^{(j-d)e}\ge p e^{-de}\). The simultaneous estimate (1) of the moving-source theorem with its label weight in (6a), applied at \(j-d\), gives \(B=O_A(dH+\sqrt d+\ln(2n))\). Therefore when \(d/\ln n\to\infty\) the degree of the obstruction, the extra width and the signed digit cap in (6) are all \(o(d)\). The argument does not require \(x\) to have a prescribed order.

The obstruction can be tested using other observed relations on the same prime list. Adjoin to \(C+C\), **before** taking its span and shifts, the mod-two reductions of any family of signed integer polynomials of degree \(<d\) vanishing at \(x\). Use the original uncompressed parity differences here and suppose one adjoined polynomial has nonzero constant term, so \(a_0=0\). Every new generator has a field-zero lift of height one, and \(C+C\) is still present for the geodesic argument. All dimensions, width bounds and digit costs in (6) remain valid. Now \(G\) divides the mod-two gcd of all the adjoined words. If that observed gcd has no irreducible divisor of degree at most \(B\), every binary \(Q\) of degree \(<d\) passes (6), including the single target \(1/2\). One signed field return with irreducible mod-two reduction of degree \(>B\) already suffices. Equivalently, a miss of the signed half at the displayed width and cap forces a common low-degree factor on these independently chosen short relations.

For this last test on a slow mark, use a block large enough to contain the auxiliary relations. At the original degree \(d\) its first \(d\) sites are already dissociated by exact lifting. More generally let \(m\le n\) be the largest width to be tested, independent of the degree of the native factor. Apply the finite field result (6) with initial block length \(m\) instead of \(d\), and with
\[
 B_m=\left\lceil\log_2\big(p/|S_{j-m}(x)|\big)\right\rceil
       \ll_A me+dH+\sqrt d+\ln(2n),\qquad j=\lceil\ln p/e\rceil .
\]
This follows from the same label estimate and \(Y_{j-m}(\alpha)\ge p e^{-me}\). The additional width is \(B_m\) and the signed cap is \(2B_m+1\), whenever \(B_m<m\). In particular \(m=n\) permits all original-width signed returns and gives \(B_n=o(n)\) on every slow sequence. In the range of exact binary lifting their common mod-two gcd is divisible by the reduction of the native \(P_x\), since Gauss's lemma divides each original word by this monic polynomial over \(\mathbb Z\). The sufficient test requires every irreducible factor of the entire observed gcd to have degree above \(B_m\). It imposes no assumption that this always happens.
