# Binary description length of powers and ordinary subset sums

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, and $A$ the set of subset sums of $1,x,\ldots,x^{n-1}$ modulo $p$, for $x\in\mathbb F_p^\times$. Represent residues by the integers in $[0,p)$, padded on the left to $n$ bits. There is an absolute $C$ and a set of primes of relative density one on which the following statements hold simultaneously for all sufficiently large $p$ and every $x$.

* If the membership indicator of $A$ satisfies a truncated irreducible equation modulo two of total degree at most $(1-\epsilon)\sqrt n$ for fixed $\epsilon>0$, and $x\ne\pm1$, then $|A|>\sqrt p/(2n^2)$. Here the truncation is at $T^p$. Equation (3) gives the corresponding power-indicator bound. For $\operatorname{ord}_p x\ge n$ the same total-degree test works for the coefficients counting the binary representations modulo two, directly from the cyclic group ring.
* If some $x^j\ne1$, with $1\le |j|\le\exp(n/\ln(2n))$, has binary Hamming weight differing from $n/2$ by more than $Cn/\sqrt{\ln(2n)}$, then $|A|>\sqrt p/(2n^2)$. One biased power suffices, even for a negative exponent or an exponent beyond the subset-sum window.
* Suppose an $s$-state deterministic binary automaton accepts, among the canonical length-$n$ words, only members of $A$ and accepts at least one canonical value at least $\sqrt p$. If $s\le (1/2-\epsilon)n/\log_2 n$ for fixed $\epsilon>0$, then $|A|>\sqrt p/(2n^2)$ for all sufficiently large such $p$. In particular this applies to a recognizer for the entire set $A$ whenever $x\ne1$. The automaton may depend on both $p$ and $x$. Its state count includes the information used to specify its transitions, with no auxiliary input besides the word.

A holomorphic modular form of weight times level index below $(6-\epsilon)n$ gives another sufficient condition. Its reduction modulo two may disagree with the actual cyclic word-count parities at up to $(1/2-\epsilon)n$ of the first $p$ coefficients. The precise modular-form test is (5).

The Hamming-weight condition is satisfied, for example, by any fixed positive bias in the fraction of ones, once $p$ is sufficiently large. The estimates below also allow statistics other than Hamming weight.

## Two bounds for prescribed lists of binary integers

On the dyad $X=2^{n-1}<p\le 2X$, fix two lists of integers in $[2,2^n)$. The lists $D_n,E_n$ may depend on $n$, and are fixed before choosing $p$ or $x$. Suppose

~~~math
 |D_n|\le 2^n\exp(-C_0 n/\ln(2n)),\qquad
 |E_n|\le 2^{n/2}\exp(-C_0 n/\ln(2n)).                         \tag{1}
~~~

An absolute $C_0$ suffices. On a set of primes of relative density one depending on these lists, whenever $|A|\le \sqrt p/(2n^2)$,

1. every $x^j\ne1$ with $1\le |j|\le \exp(n/\ln(2n))$ has its canonical representative outside $D_n$,
2. every canonical $y\in A$ with $y\ge\sqrt X/16$ lies outside $E_n$.

To prove this, put $V=\sqrt X/n^2$. The short-collision catalogue supplies $O(n^2V)$ monic irreducible unit polynomials marking every input with $|A|\le V$. Discarding $O(n^2 V^2\ln(2n))=o(X/\ln X)$ primes ensures that a marking polynomial $P$ has fewer than $\lceil2V\rceil$ distinct native subset sums $A_P$ at its complex root $\alpha$. Here the word “native” means that the sums are taken in $\mathbb Z[\alpha]$ before reduction to $\mathbb F_p$. The degree $d$ is at most $n$. Write $H=\ln M(P)$ for its log Mahler measure. The finite word estimate gives

~~~math
    (1-e^{-2H})/2\le (\ln |A_P|)/n\le (\ln 2)/2+o(1).
~~~

In particular $M(P)<1.9$ for all sufficiently large $n$. There are at most $\exp(C_1 n/\ln(2n))$ possible polynomials, with $C_1$ absolute. The bound also includes cyclotomic polynomials. [Short-collision catalogue, merger count, finite word bound and polynomial count](ordinary-binary-growth-from-one-nonintegral-rational-digit-sum.md#a-small-catalogue-without-a-specified-collision-width)

For every $y\in D_n$ and every exponent in the stated range, the algebraic integer $\alpha^j-y$ is nonzero. Indeed $\alpha^j$ is a unit, and an integer $y\ge2$ is a nonunit. Its norm has log absolute value at most $d\ln(1+y)+|j|H$. This follows by bounding each conjugate separately and using $M(\alpha^{-1})=M(\alpha)$ for an algebraic unit. An equality at the mark forces $p$ to divide that norm. For $J=\lfloor\exp(n/\ln(2n))\rfloor$ the number of primes in the dyad excluded by all these norms is at most

~~~math
    \exp(C_1 n/\ln(2n))\,|D_n|\,O(Jn+J^2/n).
~~~

This is $o(X/\ln X)$ for $C_0$ sufficiently large.

For the second assertion restrict to $y\in E_n$ with $y\ge\sqrt X/16$. Every native endpoint $v$ satisfies $|N(v)|\le n^d e^{(n-1)H}$ by the conjugate bounds on a binary word. If $v$ equals a rational integer then $|v|\le n M(P)^{(n-1)/d}$. When $d\ge2$ this is at most $n(1.9)^{(n-1)/2}<\sqrt X/16$ for large $n$. A degree-one source is $1$ or $-1$ and gives $|v|\le n$. Thus all differences $v-y$ are nonzero. Their norms have log absolute value at most $d\ln(n+y)+(n-1)H=O(n^2)$, so each costs $O(n)$ possible dyadic primes. There are fewer than $\lceil2V\rceil$ native endpoints per polynomial. Removing primes dividing any of these norms costs at most

~~~math
       \exp(C_1 n/\ln(2n))\,|E_n|\,(2V+1)\,O(n)=o(X/\ln X).
~~~

Since every member of $A$ has a preimage in $A_P$, this proves the second assertion. The dyadic exceptional estimates yield relative prime density zero and $\sqrt p/(2n^2)\le V$ on the dyad.

## Hamming weight, individual descriptions and automata

Among all $2^n$ padded binary words, at most $2^{n+1}\exp(-2t^2/n)$ have Hamming weight differing from $n/2$ by at least $t$, by the elementary binomial tail bound. With $t=Cn/\sqrt{\ln(2n)}$ these words fit in $D_n$ after removing $0,1$. This proves the Hamming-weight implication.

For a more general statistic fix a decoding rule, such as a universal machine. Programs may take the width $n$ as input. At most $2^{k+1}$ integers can be output by programs of at most $k$ bits. Taking this list with $k=n-O(n/\ln(2n))$ for $D_n$ and $k=n/2-O(n/\ln(2n))$ for $E_n$, with sufficiently large absolute losses, gives these lower bounds on the description length of each individual power and each large endpoint respectively, under the small-support hypothesis. The counting argument permits lists defined using partial machines. Neither the decoder nor its programs receive the particular prime as an auxiliary input.

Trim the automaton to the states reachable from its initial state. At $r$ reachable states there are at most $r^{2r}2^r$ labeled transition tables and accepting sets with a prescribed initial state. Each isomorphism class has exactly $(r-1)!$ such labelings: an automorphism fixing the initial state fixes the state reached by every word. Thus there are at most $2^{s\log_2 s+O(s+\log(2s))}$ isomorphism classes on at most $s$ reachable states, by summing the factorial quotient. For each such table select the least integer at least $\sqrt X$ represented by an accepted length-$n$ word, omitting tables without such a word. The selection depends only on the table and $n$; leading zeros are retained. Taking $s\le(1/2-\epsilon)n/\log_2 n$ gives at most $2^{(1/2-\epsilon+o(1))n}$ possible selected integers, within the $E_n$ budget. Equivalently put all tables up to the largest $s$ for which their total count satisfies (1) into a single list at each $n$. This works for every fixed $\epsilon>0$ on the same primes. If the accepted canonical words encode a subset of $A$ containing a value at least $\sqrt p$, the selected integer lies between $\sqrt X$ and that canonical value. It therefore belongs to $A$ and contradicts the second list bound at a small support. The automaton may assign either answer above the modulus. Either digit-reading direction gives the same estimate. If the accepted canonical values $y\ge2$ form a nonempty subset of the tested powers, selecting the least accepted integer at least two and using $D_n$ instead gives the threshold $(1-\epsilon)n/\log_2 n$ states.

Every full recognizer for $A$ with $x\ne1$ meets this size-of-value condition. Otherwise the least positive representatives $a_j$ of the first $n$ powers would all be less than $\sqrt p$. Then $a_{j+1}=a_1 a_j$ as integers for $0\le j<n-1$, because the product is less than $p$. But $a_1\ge2$, giving $a_{n-1}\ge2^{n-1}>\sqrt p$ for large $p$. This contradiction completes the automaton proof.

## Algebraic generating functions modulo two on the observed prefix

Let $F(T)\in\mathbb F_2[[T]]$. Suppose its first $p$ coefficients are the membership indicators for $A$, with $x\ne1$. If a nonzero equation $Q(T,F)=0$ over $\mathbb F_2[T]$ has respective degrees at most $a,b$, with $b\ge1$ and

~~~math
                        (a+1)(b+1)\le (1/2-\epsilon)n,                \tag{2}
~~~

then $|A|>\sqrt p/(2n^2)$ for large $p$ on density-one primes. The equation and formal branch may vary with the input. It is enough for the support through $p-1$ to be contained in $A$ and to include one value at least $\sqrt p$.

There are at most $2^{(a+1)(b+1)}$ possible equations for the specified degrees. Each nonzero equation has at most $b$ roots in the field $\mathbb F_2((T))$. For each formal power series root choose the least integer $y$ in $[\sqrt X,2^n)$ whose coefficient is one, if it exists. Counting all choices of the two degrees up to $n$ adds only a polynomial factor. The resulting list meets the $E_n$ budget, and the choice of least index keeps $y<p$ whenever a qualifying canonical coefficient exists. A single list with the maximum degree budget allowed by (1) works for every fixed $\epsilon>0$.

If the first $p$ coefficients instead indicate any nonempty subset of the powers $x^j\ne1$, $1\le |j|\le\exp(n/\ln(2n))$, the same conclusion holds throughout $(a+1)(b+1)\le(1-\epsilon)n$. Now select the least occupied index at least two and use $D_n$. Both tests apply when only the truncated equation $Q(T,F)=0\bmod T^p$ is given and $Q_U(0,F(0))=1$, where $U$ is the second variable. Indeed the coefficient of degree $k$ in the substituted equation depends on the new coefficient of $F$ with multiplier one, for each $k\ge1$. The formal branch extends uniquely and agrees through the prescribed width.

## A finite inequality in terms of irreducible expansion complexity

For $B(T)\in\mathbb F_2[T]$ let $iE_p(B)$ be the least total degree of a nonzero irreducible $Q(T,U)$ such that $Q(T,B(T))\equiv0\pmod{T^p}$. This finite statistic is called irreducible expansion complexity. Let $B_A$ be the indicator polynomial of $A$ and $B_O$ the indicator polynomial of the distinct canonical residues $x^j\ne1$, $1\le j<n$. On density-one primes with $x\ne\pm1$ and $|A|\le\sqrt p/(2n^2)$,

~~~math
       iE_p(B_A)\ge(1-o(1))\sqrt n,\qquad
       iE_p(B_O)\ge(\sqrt2-o(1))\sqrt n.                              \tag{3}
~~~

The losses are uniform in $x$. Thus finding one lower-degree equation on the observed prefix yields the near-square-root bound without asserting any infinite identity. [Gómez-Pérez, Mérai and Niederreiter on irreducible expansion complexity](https://arxiv.org/abs/1702.05329)

For either indicator there is a canonical index between $\sqrt{p/2}$ and $p-\sqrt{p/2}$ with coefficient one. Otherwise all the centered representatives $c_j$ of $x^j$, $0\le j<n$, would have $|c_j|<\sqrt{p/2}$. Every product $c_1c_j$ would be the centered representative of the next power, since its absolute value is less than $p/2$. This forces $|c_{n-1}|=|c_1|^{n-1}\ge2^{n-1}$ because $x\ne\pm1$. This proves the assertion about the index.

Suppose $Q$ has total degree $D=O(\sqrt n)$ and satisfies the truncated equation. A polynomial independent of $U$ cannot qualify for $D<p$. If $Q_U=0$, then $Q_T\ne0$, since over $\mathbb F_2$ a polynomial with both derivatives zero is a square. By irreducibility, primitivity over $\mathbb F_2[T]$ and Gauss's lemma, $Q,Q_T$ are coprime over $\mathbb F_2(T)$: otherwise $Q$ would divide its nonzero derivative in $\mathbb F_2[T,U]$. Their nonzero $U$-resultant has degree in $T$ at most $2D^2$. As a polynomial combination of $Q,Q_T$, it would vanish to order at least $p-1$ after substituting $B$, since $Q_T(T,B)=(Q(T,B))'$ when $Q_U=0$. This is impossible for large $n$.

Thus $Q_U\ne0$. Its resultant with $Q$ is nonzero by irreducibility, and has degree at most $2D^2$ in $T$. The same polynomial combination shows that $e=\operatorname{ord}_T Q_U(T,B)\le2D^2$, since $p>2D^2$. As $p>2e$, the approximate branch lifts to $F\in\mathbb F_2[[T]]$ with $Q(T,F)=0$ and $F\equiv B\pmod{T^{p-e}}$. Indeed if the current error has order $m>2e$, the Newton correction $-Q/Q_U$ has order $m-e>e$, preserves the derivative valuation, and raises the error order to at least $2(m-e)>m$. Iteration converges in the formal power series ring. A zero error already gives the branch.

The guaranteed index above is smaller than $p-e$ and at least $\sqrt{X/2}$ for all sufficiently large $n$. For $B_A$ select the least occupied index of the lifted branch in $[\sqrt{X/2},2^n)$; for $B_O$ select the least occupied index in $[2,2^n)$. Each selected index belongs to the observed set. There are at most $2^{(D+1)(D+2)/2}$ equations of total degree at most $D$, each with at most $D$ possible branches. Keeping this product below the respective budgets in (1) rules out every $D\le(1-\epsilon)\sqrt n$ or $D\le(\sqrt2-\epsilon)\sqrt n$ for each fixed $\epsilon>0$. Taking the largest $D$ respecting each budget at each width gives (3) on common primes.

For example, $x=2$ has $B_O$ equal through $T^{p-1}$ to $F(T)=\sum_{j\ge1}T^{2^j}$. The next exponent $2^n$ already exceeds $p$, and the earlier positive powers are canonical representatives. Thus $F^2+F=T^2$ supplies a quadratic equation. In this example ordinary binary representation gives the exact value $|A|=p$.

## The parity of the number of representations in the cyclic group ring

Let $a_j$ be the canonical representative of $x^j$. Compute

~~~math
       R(T)=\prod_{j=0}^{n-1}(1+T^{a_j})\pmod{T^p-1}
                    \quad\text{in }\mathbb F_2[T],\qquad \deg R<p .
~~~

Its coefficient at $y$ is the parity of the number of ordinary binary words giving $y$. On density-one primes at every $x$ of order at least $n$ with $|A|\le\sqrt p/(2n^2)$,

~~~math
                     iE_p(R)\ge(1-o(1))\sqrt n.                         \tag{4}
~~~

To find a nonzero coefficient far from either end of the observed interval, use the same small native catalogue as in (1). View $\mathbb Z[\alpha]$ as a lattice of rank $d$, and form the zonotope $Z$ which is the sum of the segments $[0,\alpha^j]$ in that real vector space. For each direction $\alpha^j$ take a real linear functional zero along that line and nonzero on all the generators outside it. Its maximizing face is a segment obtained by taking the maximizing choices on all generators outside the line. The two ends are vertices, each represented by exactly one binary word: a small tilt of the functional in either direction makes every generator pairing nonzero and fixes every binary choice. The rank-one case has just the segment itself. Fix these at most $2n$ vertices for each polynomial before considering its reductions.

Delete all primes in the dyad dividing any nonzero norm of $u-v$ with $u$ one of the chosen vertices and $v\in A_P$. There are $O(nV)$ pairs per polynomial, and each norm has logarithmic absolute value at most $d\ln n+(n-1)H=O(n\ln(2n))$. Thus the number of further deleted primes is at most $\exp(C_1 n/\ln(2n))O(nV\ln(2n))=o(X/\ln X)$. Every chosen vertex is now still represented by exactly one binary word at each mark. Its canonical index is an occupied coefficient of $R$.

If two native directions are parallel, the ratio of their generators is rational because their lattice coordinates are integral. It is a rational algebraic unit, hence $1$ or $-1$. The order assumption makes the $n$ modular powers distinct. Consequently at a retained mark each line has $m_j=1$ or $2$ generators and the difference of its two exposed vertices is $\pm m_j\alpha^j$. If every chosen vertex had centered representative of absolute value less than $L=\sqrt p/16$, each $m_jx^j$ would have a representative of absolute value less than $2L$. Since $m_j\mid2$, the centered representatives $c_j$ of $2x^j$ then have $|c_j|<4L$. Their identities $c_jc_{j+2}=c_{j+1}^2\pmod p$ hold over the integers, since the absolute differences are less than $2(4L)^2<p$. They are nonzero integers in geometric progression with reduced rational ratio $u/v$ and positive denominator $v$. Its reduction is $x\ne\pm1$ for large $n$, so $\max(|u|,v)\ge2$. Integrality gives $v^{n-1}\mid c_0$ and $|c_{n-1}|\ge |u|^{n-1}$. This contradicts $\max(|c_0|,|c_{n-1}|)<4L$.

Thus an occupied index of $R$ lies in $[\sqrt p/16,p-\sqrt p/16]$. It lies before $p-e$ in the preceding Hensel argument. Choosing the least occupied index at least $\sqrt X/16$ of the lifted branch now contradicts the $E_n$ bound at the same total-degree cutoff. This proves (4). The group ring identity $(1+T)R(T^x)=(1+T^{x^n})R(T)\bmod(T^p-1)$ always holds by shifting the factors. An equation in $T,R(T)$ of the degree required above does not follow just by writing this substitution identity.

## Approximation by an actual modular form

Fix $\epsilon>0$. Suppose $\operatorname{ord}_p x\ge n$, and let $f$ be a holomorphic modular form of positive integral weight $k$ on $\Gamma_0(N)$, with trivial character and integral Fourier coefficients. Put $I_N=[\mathrm{SL}_2(\mathbb Z):\Gamma_0(N)]$. If

~~~math
       k I_N\le(6-\epsilon)n,\qquad
       \#\{0\le y<p : [T^y]R\ne [T^y]f\bmod2\}
                 \le(1/2-\epsilon)n,                                  \tag{5}
~~~

then $|A|>\sqrt p/(2n^2)$ on density-one primes. The form, weight and level can all be chosen after observing $p,x$. The same implication holds with $B_A$ in place of $R$. For odd order or order at least $2n$, the allowed number of errors in both statements rises to $(1-\epsilon)n$. For $B_O$ the constants six and one-half in (5) can be replaced by twelve and one, respectively. No infinite algebraic equation for the modular form is required.

Here is the larger supply of singleton fibers needed for the approximation. For each small native label take a generic real linear projection of the zonotope onto a plane. The rank $d$ is at least two at an eligible mark for large $p$, and a generic projection preserves nonparallelism of all pairs of nonparallel generator directions. In the plane the projected zonotope is a convex polygon with two edges per direction, obtained by moving its supporting normal around the circle. Each normal orthogonal to exactly one direction exposes the two adjacent endpoint choices on that line. Its $2h$ distinct vertices, where $h$ is the number of directions, lift to the same kind of unique-word vertices as above, since a supporting normal strictly inside each normal cone pairs nontrivially with every generator. Protect these $2h\le2n$ vertices by the same norm sieve. We have $h\ge n/2$ at the mark since no direction occurs more than twice. If the order is odd or is at least $2n$, a ratio between two distinct powers at these sites cannot be $-1$, so $h=n$.

Also delete primes dividing any nonzero norm of $m\alpha^j-z$ for $m=1,2$, $0\le j<n$ and signed integers $|z|\le\sqrt{2X}$. Each logarithmic norm is $O(n^2)$, giving a total cost $\exp(C_1n/\ln(2n))O(n^2\sqrt X)=o(X/\ln X)$. If such a norm vanishes over the number field then $\alpha^j$ is a rational unit, hence $\pm1$. Consequently every edge outside the directions with $x^j=\pm1$ has centered modular difference of magnitude greater than $\sqrt p$. There are at most two exceptional indices and thus at most four exceptional polygon edges. Each of the other $2h-4$ edges has some endpoint of centered magnitude at least $\sqrt p/16$, by the triangle inequality on the circle. A polygon vertex is incident with just two edges. The protected distinct vertices therefore supply at least $h-2\ge n/2-2$ distinct occupied coefficients of $R$ in $[\sqrt p/16,p-\sqrt p/16]$. All belong to $A$ as well. For the power indicator, the same signed-integer sieve at $m=1$ puts all $n-O(1)$ distinct nontrivial, nonexceptional powers in this interval.

Sturm's congruence theorem encodes each reduction modulo two of weight $k$ and level $\Gamma_0(N)$ by its first $1+\lfloor kI_N/12\rfloor$ coefficients, including the constant. Since $I_N=N\prod_{\ell\mid N}(1+1/\ell)\ge N$, summing over the allowed positive levels and weights costs a polynomial factor in $n$. Thus the first bound in (5) yields at most $2^{(1/2-\epsilon/12)n+O(\log n)}$ candidate series. [Sturm's theorem](https://wstein.org/books/modform/modform/newforms.html#sturm-s-theorem) · [Level index and Sturm bound](https://www.lmfdb.org/knowledge/show/cmf.sturm_bound)

With at most $t\le(1/2-\epsilon)n$ disagreements, at least one central occupied coefficient survives as an occupied coefficient of the modular form. In each candidate series list the first $t+1$ occupied indices in $[\sqrt X/16,2^n)$, or all of them if there are fewer. Before a first true positive there can be at most $t$ false positives, and the guaranteed surviving index is canonical. Hence at least one of the listed indices lies in $A$, and adding this factor $O(n)$ to the catalogue still meets the $E_n$ budget. This proves (5). For $B_O$ list the first $t+1$ occupied indices at least two, use $t\le(1-\epsilon)n$, and apply the larger $D_n$ budget. For simultaneous density one at every fixed $\epsilon$, take at each width the largest Sturm bit budget allowed by (1) after paying the polynomial factors, and list the first $n+1$ indices for each candidate.

These conclusions leave open whether every eligible multiplier produces a biased power or an inner language of the indicated size. Binary powers with balanced digits and high description complexity are consistent with the bounds.
