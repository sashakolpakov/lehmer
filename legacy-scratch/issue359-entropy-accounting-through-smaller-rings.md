# Entropy accounting through smaller native quotients

Let \(E_j(V)\) be the negative logarithm of the collision probability for the first \(j\) fair binary powers of a marked unit in a finite monogenic ring \(V\). Write \(Q_V=\ln|V|\), \(m_V=\lceil Q_V/\ln2\rceil\), and abbreviate \(F(V)=E_{m_V}(V)\). Eligibility means that in every residue field the marked unit has multiplicative order \(t\) with \(\varphi(t)>A Q_V\), for fixed \(A\ge1\).

## The budget that must survive a descent

Suppose a step \(V\to U\) with \(Q_U<Q_V\) costs at most \(\Delta\) in transferring to a native word and retains at least \(T\) from sites or observations independently of the observation in \(U\). The actual assertion needed at this step is \(F(V)\ge F(U)+T-\Delta\). For each \(c>0\) it gives exactly
\[
 F(V)-cQ_V\ge F(U)-cQ_U+T-\Delta-c(Q_V-Q_U).
\]
Along a chain the signed terms add. Thus a coarse terminal lower bound can propagate whenever the cumulative positive excess pays the cumulative negative excess. Replacing \(Q_V,Q_U\) by \(m_V,m_U\) gives the analogous per-bit invariant with \(c\) measured per bit. Inside one width cell a size change costs no word sites. At every width crossing the omitted sites must be paid for.

When \(T=\Delta=0\), the multiplicative factors in the rate inequality have product
\[
 \prod_i Q_{V_{i+1}}/Q_{V_i}=Q_{\rm terminal}/Q_{\rm initial}.
\]
This is independent of the arithmetic precision of any one step. In particular the relative losses cannot have a bounded sum along all complete chains to a bounded terminal log size as \(Q_{\rm initial}\to\infty\), if the individual relative losses are bounded away from one: \(-\ln(1-u)\asymp u\) on any such range. If one loss tends to one, a single step instead destroys the rate. Testing all rings at a common width \(m\) also has a stopping condition. Even a completely mixed ring gives entropy only \(Q_U\). When \(Q_U\ll m\), \(E_m(U)/m\ll1\) need not identify a slow native factor. In the inverse filtration the saturation cost depends on \(Q_U/E_m(U)\), which may be near one.

There is a genuine increment available if \(U\) is a quotient of the native order of a unit \(\alpha\) of degree \(d\) and log measure \(H\), and \(m_V\ge m_U\). Put \(B(s)=-\ln[(1+\exp(-s/2))/2]\). If \(F(V)+\Delta\ge E_{m_V}(\alpha)\), the original one-bit tilt gives the explicit edge
\[
 F(V)\ge F(U)+(m_V-m_U)
 B\big(\max\{\exp(2H)-1,\,2^{d/m_V}-1\}\big)-\Delta.
\]
One can use the larger of this increment and \((m_V-m_U)(H-O(H^3))-Cd\) in the small-height range. This follows by applying the native estimates from “How much an added block reduces collision at a slow prime multiplier” on \([m_U,m_V]\) and projecting the shorter native word into \(U\). When \(m_U<d\), the first \(d\) native increments are \(\ln2\), which only strengthens the estimate. These rates remain source-dependent.

## A fixed source can share its entire original partition across a finely spaced size interval

For each fixed nontorsion unit \(\alpha\), fixed \(A\ge1\) and fixed \(0<\theta<1\), every sufficiently large \(Q\) has two distinct degree-one residue fields of \(\mathbb Z[\alpha]\) with the following property. Simultaneously for every \(S\in[\theta Q,Q]\) there is an eligible product of primary quotients on the two residue characteristics with
\[
 S-O_{\alpha,\theta}((\ln Q)^3/Q)\le \ln |U|<S .
\]
The threshold can also depend on \(A\). No moving-degree density assertion is required.

Indeed put \(T=Q^8\). The fixed-source high-order reduction theorem (“When small strongly connected affine graphs lift to characteristic zero”, last section) supplies \(\gg_\alpha T/\ln T\) rational primes in \((T,2T]\) with a degree-one reduction of order \(t>\sqrt\ell\). Thus \(\varphi(t)\ge\sqrt{t/2}\) and \(\varphi(t)>A Q\) for all sufficiently large \(Q\). Partition their log sizes into bins of width at most \(w=K_{\alpha,\theta}(\ln Q)^3/Q\) using \(O(1/w)\) bins. One bin contains \(\gg_\alpha Tw/\ln T\) such rational primes. The gap between the logs \(a<b\) of its two extremes, \(\delta=b-a\), is at most \(w\) and at least \(c_\alpha w/\ln T\) by distinct-integer spacing and the mean-value theorem. Choose the constant so that \(\delta\ge 3[\ln(2T)]^2/(\theta Q)\). For \(S\in[\theta Q,Q]\), start with \(k=\lceil S/a\rceil-1\) layers: \(0<S-ka\le a\) and \(k\delta\ge a\) eventually. Replace \(\lceil(S-ka)/\delta\rceil-1\) layers of size \(a\) by layers of size \(b\). This leaves a strictly positive gap at most \(\delta\). Composition-series quotients exist for every retained length at each maximal ideal; the two isotypic quotients combine by CRT. Their residue-order test holds at total size below \(Q\).

If \(H<\theta\ln2\) and \(m=\lceil Q/\ln2\rceil\), all these quotients have exactly the same binary partition at *every* width through \(m\), namely that of \(\alpha\). A nonzero signed difference \(W\) has \(|N(W(\alpha))|\le m^d e^{(m-1)H}\). If \(W\) vanished in \(U\), its cardinality would divide that norm by the index of \(W(\alpha)\mathbb Z[\alpha]\). The inequality on \(H\) makes this impossible for all sufficiently large \(Q\). The same norm argument applies to the original high-order prime mark whenever \(Q=\ln p\) and \(\alpha\) reduces to it. This demonstrates rapid CRT size approximation together with zero gain from changing the observed modulus at a fixed word width. It does not rule out other gains from the added sites.

## The height budget on all free leaves of a reserve tree

Start from a native generator \(\alpha\) of degree \(d\) and total logarithmic Mahler measure \(H\). Allow arbitrary successive splits into residue classes of the exponents, in any order. At a node with generator \(\gamma\), virtual length \(w=m/K\) for cumulative stride \(K\), split with radix \(s\). A free child is one whose field span adds one new dimension over \(\mathbb Q(\gamma^s)\). There are exactly \(e=[\mathbb Q(\gamma):\mathbb Q(\gamma^s)]\) such children, each of virtual length \(w/s\), degree \(\deg(\gamma)/e\) and total log measure \(sH(\gamma)/e\). The degree statement and measure statement follow respectively from the field tower and the repetition of each powered conjugate \(e\) times.

Consequently, on any finite frontier of the free subtree, with arbitrary branch-specific radices and stopping times, both the sum of the degrees and the sum of the products (virtual length times total log measure) are conserved. In particular there are at most \(d\) leaves. Free leaves of total log measure at least \(\eta>0\) together use at most \(mH/\eta+d\) *actual* original binary sites, since each leaf is one arithmetic progression and its actual length is at most its virtual length plus one. Even if all those sites give fully independent output bits, the logarithm of their combined number of choices is at most \((mH/\eta+d)\ln2\).

The archived uniform-in-the-tree bound in “What finite quotients add to the original binary word after splitting its positions” controls the *sum* of the finite side-module contributions by \(O_d((1+H)\sqrt m+\ln(2m))\) at each fixed source. Combining these estimates, a method charging only the finite side-module entropy and leaves of height at least \(\eta\) can certify at most
\[
 (mH/\eta+d)\ln2+O_d((1+H)\sqrt m+\ln(2m)).
\]
For each fixed source one may take \(m\) arbitrarily large; a diagonal sequence \(H\downarrow0\), if such sources exist, makes the certified fraction tend to zero for fixed \(\eta\). This is an upper bound on what this particular method charges, not an upper bound on the actual binary entropy. A uniform-rate proof using this decomposition must obtain an additional contribution from genuinely small-height free lanes or from observations outside the finite side-module accounting.
