# What slow growth at powered multipliers forces at the original binary endpoint

Put $n=\lfloor\log_2 p\rfloor$. At a multiplier $y$ of order $>p^{1/3}$ let $c_m(y)$ be the probability that two independent fair words on its first $m$ powers have equal sums. Write $E=-\ln c_n(y)$, and let $b$ be the longest injective binary prefix through width $n$. If $b<n$, the first signed return has width $b+1$. Use the function
$$
 v(u)=\left(\frac{\ln\ln(5+u)}{\ln(3+u)}\right)^3,\qquad u\ge1.
$$

The following implications hold on one density-one set of primes. Fix $0<\delta<1$. Consider any sequence there with $E=o(n)$. Form any collection $S$ of integers $j\ge2$ for which
$$
 -\ln c_n(y^j)\le(1-\delta)n\ln2,\qquad
 \text{least prime factor of }j\ \ge C_\delta/v(b).                       \tag{1}
$$
Assume the logarithm of the largest chosen stride is $o(\ln p)$. Let $A$ be their least common multiple, with empty lcm one. Then $A\mid b$. Every collision at $y$ splits exactly across the residue classes of the exponents modulo $A$. With absolute implied constants,
$$
 E-b\ln2\ \gg\ n\,v(b/A)+A\ln(n/b).                                     \tag{2}
$$
In particular $A=o(b)$. The entropy gain in (2) is in the ordinary word at $y$ after its last fully injective prefix. A sufficient condition for the first inequality in (1) is $|S_n(y^j)|\le2^{(1-\delta)n}$. The power condition permits repeated prime factors in an individual stride and overlapping factors across measurements.

There is a version in which smaller primes can be used after larger ones. Begin with $A_0=1$. At step $i$ take a stride $j_i$ satisfying the entropy inequality. Remove its overlap with $A_{i-1}$ by writing $k=j_i/\gcd(j_i,A_{i-1})$. If $k>1$, require its least prime factor to be at least $C_\delta/v(b/A_{i-1})$. Put $A_i=A_{i-1}k$. Along the same slow sequences every legal step satisfies $A_i\mid b$ and (2) holds with $A_i$. Consequently for fixed $\delta,\kappa>0$ and a prescribed subpower upper bound for the exponents, marks where the process reaches or crosses $\kappa b$ have $E\ge c n$ for some fixed $c>0$ at sufficiently large good primes. This follows by contradiction along a putative sequence with $E/n\to0$ and includes a last step jumping past $b$.

## Transferring collision probabilities for all factors of a short return

There is an absolute $C$ such that the same density-one prime set satisfies the following finite estimate. For every nonzero signed word $F$ of width $w\le n$, take any monic irreducible nonmonomial factor $P$ after removing an initial monomial and normalizing the sign. Take any root $y$ of $P$ modulo $p$ and any complex root $\alpha$ of $P$. Simultaneously for $1\le m\le n$ and $1\le j<p$,
$$
 0\le c_m(y^j)-c_m(\alpha^j)\le C n^6 3^w j^2/p .                       \tag{3}
$$
The difference measures the probability of a genuine extra modular collision. This transfers probabilities for each individual mark without requiring an exact identification of all its words.

In a dyad $X=2^N\le p<2X$, take a random difference $G$ of two independent $m$-bit words. If $G(\alpha^j)\ne0$ and $G(y^j)=0$, then $p$ divides the nonzero integer $\operatorname{Res}(P,G(T^j))$. The identically zero $G$ never contributes. Summing the logarithms of the absolute nonzero resultants over the distinct factors $P$ of the fixed $F$ costs at most
$$
  (w-1)\ln m+j(m-1)\ln M(F)\le C N(1+j)\ln(2N).
$$
This uses the sum of their degrees, the multiplicativity of Mahler measure, and $M(F)\le\|F\|_2\le\sqrt w$. Thus the sum over $P$ of the counts of dyadic prime divisors is $O((1+j)\ln(2N))$. Average over $G$; sum over $j\le2X$ with weights $j^{-2}$, over signed $F$ with weights $3^{-w}$, and over $w,m\le N$. The total over primes is $O(N^3\ln(2N))$. Discard primes where the nonnegative sum exceeds $N^6/X$. Their number is $O(X\ln(2N)/N^3)=o(X/N)$. Each remaining prime satisfies (3) for every marked $P$, with all the possible modular roots covered by the same divisibility event. Native equality always implies modular equality.

On a slow sequence $b\ln2\le E=o(n)$, so a shortest return exists and $b=o(n)$. Choose any such $F$ and any factor $P$ marked at $y$; the monic unit factors of $F$ include at least one. Its degree $d$ is at most $b$. Its root is nontorsion: a cyclotomic factor of degree at most $b$ has order at most $2b^2$ by the elementary totient bound, whereas the order of the reduction exceeds $p^{1/3}$. Taking $w=b+1$ in (3) makes the error $p^{-1+o(1)}$ for all chosen exponents, including one. Hence $-\ln c_n(\alpha)=E+o(1)$, and the prefix at $\alpha$ is injective through width $b$ since it reduces to an injective prefix. Write $H=\ln M(\alpha)$. The native entropy bound $-\ln c_n(\alpha)\ge n I(H)$ gives $H=o(1)$. Here
$$
 I(H)=\tfrac12[(1+t)\ln(1+t)+(1-t)\ln(1-t)],\qquad t=\sqrt{1-e^{-2H}} .
$$
It is increasing, $I(H)/H\to1$ at zero, and $I(H)\to\ln2$ at infinity. It follows by bounding every atom and observing that the collision probability is at most the largest atom. [Native atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md)

Fix $A_\delta$ such that $I(A_\delta)>(1-\delta/2)\ln2$. Any exponent $j\le p^{o(1)}$ with $\ln M(\alpha^j)\ge A_\delta$ fails the deficit test in (1), since (3) gives $c_n(y^j)\le e^{-n I(A_\delta)}+p^{-1+o(1)}$. In particular if $j H\ge A_\delta$ and the deficit is observed, then $[\mathbb Q(\alpha^j):\mathbb Q]<d$, by the power rule for absolute Weil height.

## A relative norm detects complete splitting at a rough stride

Let $\alpha$ be any nontorsion algebraic unit of degree $d$, $j\ge2$, $K_0=\mathbb Q(\alpha^j)$, $e=[\mathbb Q(\alpha):K_0]\le j$, and $t=\gcd(e,j)$. Then
$$
                  \ln M(\alpha^j)\gg (j/t)\,v(d/e).
$$
Indeed write $N=N_{\mathbb Q(\alpha)/K_0}(\alpha)$ and choose integers $u,w$ with $ue+wj=t$. Since $N^j=(\alpha^j)^e$, the unit $\beta=N^u(\alpha^j)^w\in K_0$ satisfies $\beta^j=(\alpha^j)^t$. It is nontorsion, has absolute logarithmic Weil height $h(\beta)=t h(\alpha)$, and degree at most $d/e$. Thus $\ln M(\alpha^j)\ge (j/t)\ln M(\beta)\gg (j/t)v(d/e)$ by ordinary Dobrowolski, using that $v$ decreases up to an absolute constant. [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)

If $e<j$, then $j/t$ is at least the least prime factor of $j$. At a marked factor of degree $d\le b$, choosing $C_\delta$ sufficiently large in (1) would therefore give $\ln M(\alpha^j)\ge A_\delta$ and contradict the deficit via (3). Consequently $e=j$. This is equivalent to $j\mid a$, where $a$ is the exponent gcd of the minimal polynomial $P$: writing $Q_j$ for the minimal polynomial of $\alpha^j$, $P$ divides $Q_j(T^j)$, and their degrees agree precisely when $e=j$. Conversely the polynomial-in-$T^j$ form forces relative degree $j$. The observed lcm $A$ therefore divides $a$, the measure of $\alpha^A$ equals that of $\alpha$, and $\alpha^A$ has degree $d/A$. In particular $H\gg v(b/A)$.

For the successive test write $A=A_{i-1}\mid a$, $r=\gcd(A,j_i)$, $k=j_i/r$, $s=A/r$, and $\gamma=\alpha^A$. The conjugates of $\alpha$ comprise all $A$-th roots of all conjugates of $\gamma$. Raising them to $j_i$ gives all $s$-th roots of all conjugates of $\gamma^k$, since $\mu_A^{j_i}=\mu_s$ and $(\alpha^{j_i})^s=\gamma^k$. Hence the minimal polynomial of $\alpha^{j_i}$ is the minimal polynomial of $\gamma^k$ evaluated at $T^s$, so $\ln M(\alpha^{j_i})=\ln M(\gamma^k)$. The test applied to $\gamma$ of degree $d/A$ and polynomial exponent gcd $a/A$ yields $k\mid a/A$ when $k>1$. This proves the successive divisibility assertion including overlapping strides.

## A separate estimate for all prime degree drops

For any nontorsion algebraic unit $\alpha$ of degree $d$ and $H=\ln M(\alpha)\le1$, and any finite set $S$ of primes lowering its degree on powering, one has
$$
             D=\prod_{\ell\in S}(\ell-1)\le d,\qquad H\gg v(d/D).       \tag{4}
$$
The first inequality is also a theorem of Dubickas for arbitrary algebraic numbers. The height assertion uses both absolute and relative lower bounds. [Dubickas, Roots of unity as quotients of two conjugate algebraic numbers](https://doi.org/10.3336/gm.52.2.03)

Write the minimal polynomial $P(T)=Q(T^a)$, where $a$ is the gcd of its positive exponents. Then $Q$ is irreducible with exponent gcd one, $\gamma=\alpha^a$ has degree $d_0=d/a$, and $\ln M(\gamma)=H$. If $\ell\in S$ and $\ell\nmid a$, a distinct conjugate of $\alpha$ with the same $\ell$th power differs from it by a primitive $\ell$th root of unity. Raising these conjugates to $a$ still gives two distinct conjugates of $\gamma$ with the same $\ell$th power. Put $K=\mathbb Q(\gamma)$, $K_0=\mathbb Q(\gamma^\ell)$ and $e=[K:K_0]$. Then $1<e<\ell$. Equality $e=\ell$ would give the entire $\ell$-element orbit above each conjugate of $\gamma^\ell$, making $Q$ a polynomial in $T^\ell$. Now $z=N_{K/K_0}(\gamma)$ satisfies $z^\ell=(\gamma^\ell)^e$. Choose $u,v$ with $ue+v\ell=1$; then $z^u(\gamma^\ell)^v\in K_0$ has the same $\ell$th power as $\gamma$. Their quotient is a primitive $\ell$th root of unity in $K$.

Let $B=\prod_{\ell\in S,\ell\nmid a}(\ell-1)$. The cyclotomic compositum for these distinct primes is an abelian subfield of $K$ of degree $B$, so $D\le a B\le d$. Set $u=d/D\ge1$. The degree $j$ of $K$ over this abelian field is $d_0/B\le u$. The relative height bound gives $h(\gamma)\gg[j(\ln(2j))^{13}]^{-1}$. Multiplication by $d_0$ gives $B\ll H(\ln(2u))^{13}\ll(\ln(2u))^{13}$ and hence $d_0\ll u(\ln(2u))^{13}$. Ordinary Dobrowolski at $\gamma$ now gives $H\gg v(d_0)\gg v(u)$. In the last comparison the logarithmic factor in $d_0$ changes the bound by at most an absolute constant, with bounded arguments absorbed into that constant. [Amoroso and Zannier, A relative Dobrowolski lower bound over abelian extensions](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0/) · [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)

## The entropy left after the injective prefix

Put $R=E-b\ln2$. The native rank increment gives $R\ge(d/2)\ln(n/b)-Cd-o(1)$, since $d\le b$ and the native entropy agrees with $E$ at width $n$ up to $o(1)$. Thus $d=o(R)$ along any slow sequence. The native Mahler increment at the same source gives $R\ge(n-b)(H-CH^3)-Cd-o(1)$. Here $H=o(1)$, $b=o(n)$ and $d=o(R)$, so $R\gg nH$. Combining the two bounds and using $d\ge A$ and $H\gg v(b/A)$ proves (2). If $b/A$ stayed bounded this would contradict $E=o(n)$. More generally inversion gives $A\le b\exp[-c(n/R)^{1/3}\ln(2+n/R)]$ along the same sequences. [Native rank increment](../../solved-conjectures/research/lehmer-mahler-measure/how-much-collision-entropy-a-longer-binary-word-gains-over-its-prefix.md) · [Native Mahler increment, proof in the power order](../../solved-conjectures/research/lehmer-mahler-measure/how-much-an-added-block-reduces-collision-at-a-slow-prime-multiplier.md)

## Which prime strides stay slow, and what splits at the original multiplier

On the same slow sequences, after intersecting with one more density-one set of primes, there is an integer $a\mid b$ with the following properties. Write $S_m(x)$ for the ordinary binary sums at width $m$, with $S_0(x)=\{0\}$ and $c_0(x)=1$.

* For every $j\mid a$, every $m\le n$, and $m=kj+r$, $0\le r<j$, there are exact identities
  $$
  \begin{aligned}
   |S_m(y)|&=|S_k(y^j)|^{j-r}|S_{k+1}(y^j)|^r,\\
     c_m(y)&=c_k(y^j)^{j-r}c_{k+1}(y^j)^r .
  \end{aligned}                                                          \tag{5}
  $$
  The sums on the $j$ residue classes determine the original endpoint bijectively. In particular $|S_m(y^j)|\le |S_m(y)|$ and $-\ln c_m(y^j)\le-\ln c_m(y)$. The first signed return at $y^j$ has span exactly $b/j$.
* For any sequence of integers $j\ge2$ with $\ln j=o(\ln p)$ and least prime factor $q$ satisfying $qv(b)\to\infty$, either $j\mid a$ and (5) holds, or, along the subsequence with $j\nmid a$,
  $$
                  -\ln c_n(y^j)=(1-o(1))n\ln2 .                          \tag{6}
  $$
  In particular every such stride not dividing the observable span $b$ gives almost maximal entropy at its powered multiplier. Among strides dividing $b$ in this range the test identifies precisely the divisors of $a$. Every collection of the slow strides splits the original endpoint simultaneously by their least common multiple.

To get the exact factor, first note that the largest cardinality $h$ of a dissociated subset of the $n$ powers satisfies $h\ln2\le E$. Indeed convolution with the independent remaining sites cannot increase the squared $\ell^2$ norm of the uniform law on the $2^h$ dissociated sums. Choose the lexicographically first word for each endpoint. Any set shattered by this family is dissociated, since a repeated local sum allows the larger local pattern to be replaced by the smaller one with all outside bits fixed. Sauer–Shelah gives $|S_n(y)|\le\sum_{i=0}^h\binom ni=\exp(o(n))$. The bound persists at width $\lceil\log_2p\rceil$ on multiplying the support by at most two. Apply the exact small-support theorem at $C=1/\ln2$ and any fixed $0<\delta_0<1/3$, then restrict to width $n$. It supplies an irreducible unit polynomial $P$ with $P(y)=0\bmod p$ such that *every* binary equality at $y$ through width $n$ already holds at its complex root $\alpha$. In particular this label divides every shortest signed return, so both (3) and the height estimates above apply. [Exact small-support theorem, (2)](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md)

Take $a$ to be the exponent gcd in $P(T)=Q(T^a)$. For each divisor $j\mid a$, $\alpha$ has relative degree $j$ over $\mathbb Q(\alpha^j)$, by the irreducibility of $P$ and the form of this polynomial. Hence a signed relation $G(\alpha)=0$ splits into $j$ relations $G_s(\alpha^j)=0$, where $G(T)=\sum_{s<j}T^sG_s(T^j)$. These all reduce at $y$. The converse over the prime is immediate by addition. Thus two words at $y$ agree if and only if their corresponding sums in every class agree at $y^j$. The classes use independent bits, proving (5). For comparison, concatenate independent blocks of these same $j$ lengths at $y^j$ to form the width-$m$ word at $y^j$. Its value is a function of the block values, so it can only have fewer values and more collisions than the tuple in (5).

Normalize any shortest return $F$ to start at exponent zero and end at $b$. Each of its nonempty residue classes gives a return at $y$ after setting all other coefficients to zero. Any such class missing either endpoint would be a strictly shorter return after translating down. Thus every occupied exponent is a multiple of $a$ and $a\mid b$. Compressing $F$ by $j\mid a$ produces a return of span $b/j$ at $y^j$; any shorter one could be dilated back to contradict minimality of $b$.

For $j\nmid a$ the relative degree $e$ is strictly smaller than $j$, and the norm inequality gives $\ln M(\alpha^j)\gg qv(b)\to\infty$. Now (3) and the limit of $I$ give (6), including strides that partially lower the degree. If the lcm $A$ of the observed slow strides is used in (5), both the first relation span and the individual block widths decrease by the same factor up to integer rounding. The factorization thus permits slow growth to persist on the shorter lists.

## A reduction measurable entirely from the finite subset sums

There is a canonical choice of modulus for an exact split at the observed width. A signed return is *minimal under deletion* if no nonempty proper subcollection of its signed terms sums to zero. Let $g$ be the gcd of the positive differences of positions in all such returns of width at most $n$ at $y$. This definition only needs the additions in $\mathbb F_p$. It applies whenever there is a return. Every return partitions into deletion-minimal ones by repeatedly taking a minimal zero subsum. Consequently every return splits into separate returns modulo $g$. Conversely, if all returns split modulo some $j$, each deletion-minimal return lies in a single residue class modulo $j$. Thus $j\mid g$. In particular $a\mid g$, $g\mid b$, and both identities (5) hold with $j=g$ and with every divisor of $g$. [Earlier finite-width spacing reduction](../../solved-conjectures/research/lehmer-mahler-measure/multiplicative-relations-between-multipliers-with-the-same-binary-partition.md#a-primitive-multiplier-at-the-same-prime)

Set $z=y^g$ and keep the original width $n$. The exact identities and the concatenation argument give
$$
             |S_n(z)|\le |S_n(y)|,\qquad -\ln c_n(z)\le E.                \tag{7}
$$
The first-return span at $z$ is $b/g$. Compress every deletion-minimal return at $y$ by translating its first position to zero and dividing its positions by $g$. Each compressed return is still deletion-minimal at $z$ since a proper zero subsum would dilate back. Their position differences have joint gcd one, already within width $\lceil n/g\rceil$. The gcd measured at $z$ at the original width $n$ is therefore one.

On a single density-one set of primes this operation also preserves eligibility on slow sequences. For detail, on a dyad $X\le p<2X$ choose $\epsilon>0$ with $\epsilon\log_2 3<1/5$. List the nontorsion factors of all signed words of width $\le\epsilon\log_2(2X)$; there are at most $3^{\epsilon\log_2(2X)}O(\ln X)$ such factors. For each exclude dyadic prime divisors of the nonzero norms of $\alpha^k-1$ up to $k\le(2X)^{2/5}$. Each logarithm is at most $d\ln2+kH$, with $d=O(\ln X)$ and $H=O(\ln\ln X)$. The number of excluded primes is $O(X^{4/5+\epsilon\log_2 3}(\ln X)^{O(1)})=o(X/\ln X)$. On any slow sequence the shortest word eventually enters this list. Thus $\mathrm{ord}(y)>p^{2/5}$ there and $\mathrm{ord}(z)\ge\mathrm{ord}(y)/g>p^{1/3}$. This exclusion only concerns slow marks with the nontorsion label identified above.

Apply the exact transfer also at $z$. Its label must have exponent gcd one since that gcd divides the gcd just measured in the finite group. Consequently every $j\ge2$ with $\ln j=o(\ln p)$ and least prime factor $q$ satisfying $qv(b/g)\to\infty$ satisfies (6) at $z$. For example it suffices that all prime factors of $j$ exceed $(\ln(2b/g))^3$. At smaller prime strides, (4) separately bounds the product of $\ell-1$ over all prime degree drops for this primitive label by $O(H_z(\ln(2b/g))^{13})$, where $H_z$ is its log Mahler measure. Any degree-preserving prime with $\ell H_z\to\infty$ also satisfies (6).

It therefore suffices for the original density-one conjecture to prove exponential growth at high-order multipliers where the position differences in all deletion-minimal returns have gcd one. Words with no returns are already injective. Indeed a failure of a positive lower exponent on the intersection of the candidate good primes and our density-one set would yield a sequence with $\ln |S_n(y)|=o(n)$; (7) gives a sequence at the same primes of no larger support, still of order $>p^{1/3}$, with gcd one. The converse restriction of the conjecture is immediate. On a hypothetical slow sequence remaining after this reduction, full-length entropies are already asymptotically maximal at every prime stride in the polylogarithmic range above. A lower bound at the single unpermuted word for these gcd-one marks is the outstanding step.

## Growth at every large integer stride after compression

The condition on prime factors can be removed at a slightly larger cutoff. Put
$$
             L(u)=\left(\frac{\ln(2u)}{\ln\ln(5u)}\right)^4,\qquad u\ge1 .
$$
At the compressed multiplier $z=y^g$, write $b_0=b/g$. For **every** sequence of integers $j$ with $\ln j=o(\ln p)$ and $j/L(b_0)\to\infty$,
$$
             -\ln c_n(z^j)=(1-o(1))n\ln2,\qquad
                          |S_n(z^j)|=2^{n-o(n)}.                           \tag{8}
$$
The numbers $j$ may be arbitrarily smooth, including powers of two. For example, $j\ge(\ln(2b_0))^4$ suffices. At the uncompressed multiplier $y$, a fixed deficit of size $\delta n\ln2$ implies
$$
             \frac{j}{\gcd(j,g)}\le \frac{j}{\gcd(j,a)}
                  \ll_\delta L(d/a)\ll_\delta L(b)                        \tag{9}
$$
for every tested subpower stride. This condition uses the finite group's observed $g$ on the left.

To prove it let $\gamma$ have primitive irreducible polynomial in the sense of exponent gcd one. For any $k\ge1$ put $F=\mathbb Q(\gamma^k,\mu_k)$. The extension $F(\gamma)/F$ is the splitting field of $T^k-\gamma^k$. Its Galois group embeds into $\mu_k$ by $\sigma\mapsto\sigma(\gamma)/\gamma$, with image $\mu_s$ for some $s\mid k$. All $\gamma\mu_s$ are thus conjugates of $\gamma$ over $\mathbb Q$. Conjugating this inclusion shows that multiplication by $\mu_s$ preserves the full set of rational conjugates. If $s>1$ this makes the minimal polynomial a polynomial in $T^s$, contradicting its exponent gcd. Thus $\gamma\in F$. Over the maximal abelian extension of the rationals the degrees of $\gamma$ and $\gamma^k$ agree, and their common degree $D$ is at most $u=[\mathbb Q(\gamma^k):\mathbb Q]$.

The corrected explicit relative height bound gives $h(\gamma)\gg (D L(D))^{-1}\gg (u L(u))^{-1}$. Consequently $\ln M(\gamma^k)=kuh(\gamma)\gg k/L(u)$. Here $\gamma$ is nontorsion. The fourth power uses Theorem 1.2 of Rovera's December 2026 preprint, which corrects the rational-base case of the earlier explicit bound. Independently the published Amoroso–Zannier theorem gives this argument with exponent 13 in $L$ throughout. [Rovera, Theorem 1.2](https://arxiv.org/pdf/2612.08848#page=2) · [Amoroso and Zannier](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0/)

At $z$ take $\gamma$ to be its primitive label, with $u\le b_0$. Equation (3) and $I(H)\to\ln2$ now give (8); the support bound uses $|S_n|\ge1/c_n$ and $|S_n|\le2^n$. At the original $y$ take $\gamma=\alpha^a$, $k=j/\gcd(j,a)$. The full-root calculation in the proof of the successive test gives $\ln M(\alpha^j)=\ln M(\gamma^k)$, while $u\le d/a$. A fixed deficit forces $\ln M(\alpha^j)<A_\delta$, proving (9).

Equation (9) gives a test back at the original multiplier even when the observed strides are smooth. Take $K=\lceil C_\delta L(b)\rceil$ large enough in (9) and $W_K=\mathrm{lcm}(1,\ldots,K)$. For any collection of subpower strides with the fixed deficit, put $J=\mathrm{lcm}\{j\}$. Then
$$
                A_*=\frac{J}{\gcd(J,W_K)}\ \mid\ a\ \mid\ b .
$$
Indeed $j/\gcd(j,a)\le K$ implies $j\mid aW_K$ for every tested stride, so $J\mid aW_K$. Prime valuations give the claim. Consequently the full partition splits exactly modulo $A_*$ and (2) holds with $A_*$ by applying the degree and entropy bounds to this divisor of $a$. A single sequence of fixed-deficit strides with $j/(\gcd(j,b)L(b))\to\infty$ forces $\liminf E/n>0$ on the good primes, by contradiction along any subsequence where $E/n\to0$. This last test needs only the first return span and sums at the chosen power.

## The first stride giving full exponential growth for a fixed Salem number

There is a comparison where the whole change of exponent can be calculated. Fix a Salem number $1<\beta<2$ and $K=\lceil\ln2/\ln\beta\rceil$. On the same density-one set, for reducing primes $p$ and roots $y$ of its minimal polynomial, at the original width
$$
     \frac{\ln|S_n(y^j)|}{n}=\min\{j\ln\beta,\ln2\}+o(1)                 \tag{10}
$$
uniformly over $1\le j\le J_p$ for every $J_p=p^{o(1)}$. All $j\ge K$ in this range also have $-\ln c_n(y^j)=(1-o(1))n\ln2$. There are positive-density primes with such roots of order $>p^{1/3}$, by complete splitting and the fixed-source order estimate.

For $j<K$, the number $\lambda=\beta^j$ still has only one expanding conjugate and $1<\lambda<2$. Its support at width $n$ is between $\lambda^n$ and $C_\lambda n^{\deg\beta}\lambda^n$: the lower bound follows by covering the interval $[0,1/(\lambda-1)]$ by its two affine copies at every step, and the upper bound by packing the power order in its archimedean embeddings. At fixed $j<K$, every nonzero signed evaluation at $\lambda$ has norm at most $n^{\deg\beta}\lambda^{n-1}<p$ eventually, so its word partition reduces faithfully. There are finitely many such $j$. For all $j\ge K$ the native base $\beta^j\ge2$ has distinct binary sums by domination of the largest nonzero term of a signed difference. Choose one fixed nonzero signed word vanishing at $\beta$; it exists by the strict sub-binary growth bound at $\beta$. Apply (3) at that word's width to get $2^{-n}\le c_n(y^j)\le 2^{-n}+p^{-1+o(1)}$ uniformly over the stated range. This proves (10). [Native upper bound and fixed-Salem growth](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md#the-critical-exponent-of-the-logarithmic-count)

For Lehmer's degree-ten number $\beta=1.176280818\ldots$ the first full-growth stride is five. The original support has exponent $\ln\beta/\ln2=0.2342\ldots$ in base two while every stride from five through $p^{o(1)}$ has exponent tending to one. The same threshold five is the least number of permutations of the original coefficients needed to recover all words, by a separate reconstruction argument. [Optimal permutation theorem](how-many-permutations-of-the-original-power-sites-separate-binary-words.md)

## An exact split at a 256-bit word length

Let $p=2^{256}+596443$ and take the residue
$$
y=106794020852175539612279619440460573889352582124661485679486991075899425964888.
$$
Here $p$ and $(p-1)/2$ are prime, $y^{(p-1)/2}=-1\bmod p$, and $y^6-y^3-1=0\bmod p$ with $y\ne-1$. Thus $y$ has order $p-1$. For a complex root $\alpha$ of the irreducible $P(T)=T^6-T^3-1$ one has $M(P)=\varphi=(1+\sqrt5)/2$. Every signed polynomial $G$ of width at most 256 with $G(\alpha)\ne0$ has nonzero absolute norm at most $256^6\varphi^{255}<p$. In particular the prime and native partitions agree for every word at the original width. The inequality follows already with $13/8$ in place of $\varphi$. The primality, order and polynomial tests and the rational norm margin were checked in PARI/GP. Here $a=3$, $b=6$, and the exact class lengths are 86, 85, 85.

With Fibonacci numbers $F_0=0,F_1=1$, $|S_m(\varphi)|=F_{m+3}-1$. Indeed the integral linear map on $\mathbb Z[\varphi]$ sending $1$ to $1$ and $\varphi$ to $2$ sends the powers to $F_{i+2}$. Its kernel is generated by $\varphi-2$, whose conjugate has absolute value $\varphi^2$. A difference of binary sums has conjugate of modulus at most $\sum_{i<m}\varphi^{-i}<\varphi^2$, so the map is injective on the sums. The Fibonacci weights fill every integer from zero to their sum by induction. Applying (5) at the indicated prime therefore gives
$$
 |S_{256}(y)|=(F_{89}-1)(F_{88}-1)^2
             =2154118843187149850769976328807441649416602395326881200.
$$
This example checks the full-width splitting mechanism directly. It uses a fixed algebraic unit with positive exponential growth.

An independent finite check enumerated all signed returns at every nonzero multiplier for the odd primes through 61, at width $\min(7,\lfloor\log_2 p\rfloor+1)$. Among the 482 cases with a return, 18 had $g>1$. In all 482 cases the compressed first span, the compressed gcd, both exact products in (5) for every prefix, and both inequalities in (7) agreed with direct enumeration.

## Composite strides

For the same marked factor one can choose one squarefree $L$ with $\varphi(L)\le d$ such that every $j$ coprime to $L$ preserves degree. The divisibility-minimal integers at which the degree drops belong to the finite list of orders of nontrivial root-of-unity ratios of conjugates. Choose a maximal pairwise coprime subfamily $m_1,\ldots,m_r$ of these integers. The general form of Dubickas's theorem gives $\varphi(\prod_i m_i)\le d$. Put $L=\operatorname{rad}(\prod_i m_i)$, taking $L=1$ for the empty family. Every degree-dropping integer is a multiple of a minimal one, which shares a prime with this product. Thus all $j\le p^{o(1)}$ coprime to $L$ with $jH\to\infty$ satisfy $-\ln c_n(y^j)=(1-o(1))n\ln2$ by (3). This version covers composite integers without asserting that a drop at a composite stride must already occur at a prime divisor.

The remaining case for the original conjecture includes marks for which the powered words have already regained almost full growth before sufficiently many deficient prime strides can be collected. Proving the required positive entropy rate at the original multiplier remains open. The older [two-independent-return sieve](how-quickly-the-powers-of-an-arbitrary-slow-generator-recover-binary-growth.md) gives near-full growth at every subpower stride beyond a linear multiple of $E$. The present bounds can begin at polylogarithmic strides and feed deficits at several such powers back into the original prefix.
