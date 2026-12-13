# When the first power readings attain the triangular growth rate

For $t$ readings and one binary word $w$ of length $n$, write $W(T)=\sum_{i<n}w_iT^i$ and let $\mathcal S_{n,J}(x)$ be the set of tuples $(W(x^j))_{j\in J}$, with $J\subseteq\{1,\ldots,t\}$. Write $S_n(x)$ for the single original support. For every real $x>1$, if $t^2(1-x^{-1})<1/4$, then at **every** width
$$
           |\mathcal S_{n,J}(x)|\ \ge\ x^{n\sum_{j\in J}j}.                 \tag{1}
$$
In particular, the lower-bound exponent for all the first $t$ readings is $n(1+2+\cdots+t)\ln x$. The digits are shared between the coordinates. For fixed Salem $x$ the lower bound gives the exact exponential rate, including at every sufficiently large reducing prime at $n=\lfloor\log_2p\rfloor$. A second argument below transfers (1) to varying real expanding conjugates on one density-one prime set without a degree-dependent norm hypothesis. The single-endpoint result (4) applies when several of its conjugates expand along the real line.

## Rounding simultaneous real power sums

Let $M$ be a nonsingular real matrix of spectral radius below one, and $v$ a real cyclic vector, meaning that the powers of $M$ applied to $v$ span the space. Suppose there are real numbers $a_k$ at finitely many positive lags with
$$
              v=\sum_{k\ge1} a_k M^k v,\qquad K=\sum_k |a_k|<2 .
$$
Then the signed attractor $\mathcal A=\{\sum_{i\ge0}d_iM^iv:d_i\in\{-1,1\}\}$ contains the set of all $\sum_{i\ge0}u_iM^iv$ with $|u_i|\le2-K$. Indeed take $e_i=0$ for $i<0$, and for each $i\ge0$ choose $d_i=\pm1$ so that $e_i=d_i-u_i+\sum_k a_ke_{i-k}$ lies in $[-1,1]$. This is possible because $|u_i-\sum_k a_ke_{i-k}|\le2$. By absolute convergence, summing $d_i-u_i=e_i-\sum_k a_ke_{i-k}$ against $M^iv$ gives zero. The first $\dim M$ continuous coefficients alone sweep out a parallelotope with nonempty interior. Thus $\mathcal A$ has finite positive volume. Its level-$n$ covering by translates of $M^n\mathcal A$ needs at least $|\det M|^{-n}$ distinct translations, since their volumes add to at least that of $\mathcal A$. Translation and scaling change signs to binary digits. This is the bounded-error digit argument behind simultaneous real expansions. [Hare and Sidorov, Theorem 3.1 and its proof](https://arxiv.org/pdf/1410.4101#page=11)

Put $q=x^{-1}$ and choose $N$ with $q^N\le1-q$. Every point in $[0,1]$ is within $1-q$ of one of $q,q^2,\ldots,q^N$. For every real polynomial $f$ of degree at most $t$, Markov's inequality gives $\|f'\|_\infty\le2t^2\|f\|_\infty$ on $[0,1]$. Hence
$$
 |f(1)|\le [1-2t^2(1-q)]^{-1}\max_{1\le k\le N}|f(q^k)|.
$$
The constant is strictly below two under the stated condition. Extending the evaluation functional from the sampled polynomials to $\ell^\infty_N$ gives real $a_k$ of total absolute sum at most this constant and $\sum_k a_k f(q^k)=f(1)$. Take $f(X)=X^j$ for $j\in J$. The preceding rounding lemma applies to $M=\operatorname{diag}(q^j)_{j\in J}$, $v=(1,\ldots,1)$, cyclic by Vandermonde. Reversal of the $n$ bits and nonzero coordinate scalings turn its cylinder translations into the prescribed tuple at $x$. This proves (1). [Markov's polynomial derivative inequality](https://link.springer.com/article/10.1007/s00208-015-1294-9)

## A dimension-independent version at real expanding conjugates

For a real matrix $M$ as above with exclusively real eigenvalues put $H=-\ln|\det M|$. If all eigenvalues are positive use $s=1$; in general use $s=2$. Then
$$
             22sH<1\quad\Longrightarrow\quad
             \operatorname{int}(\mathcal A)\ne\varnothing .                \tag{2}
$$
This condition is independent of the dimension and admits real Jordan blocks. For any real linear functional $u$, $f(r)=u((M^s)^r v)$ for $r\ge0$ is a real linear combination of $r^h e^{-\lambda r}$, with positive $\lambda$ given by the negative logarithms of the distinct eigenvalues of $M^s$. At each eigenvalue the polynomial degree is less than its algebraic multiplicity. Newman's inequality for Müntz polynomials, under $x=e^{-r}$, gives
$$
                    \|f'\|_{[0,\infty)}\le 11sH\|f\|_{[0,\infty)} .       \tag{3}
$$
For simple exponents the bound uses their sum. Repeated exponents follow by replacing each group with nearby distinct positive exponents and taking finite differences. This convergence and the convergence of the first derivatives are uniform on $[0,\infty)$, since every exponent in each fixed group is bounded away from zero and the exponential dominates all polynomial factors. Counting multiplicities gives the sum $sH$. [Newman's inequality, Theorem 1.3](https://people.tamu.edu/~terdelyi/papers-online/LpJAT_rev.pdf#page=2)

Every $r\ge0$ is within one of a positive integer, so (3) gives $|u(v)|\le (1-11sH)^{-1}\sup_{k\ge1}|u(M^{sk}v)|$. The convex hull of $\{0,\pm M^{sk}v:k\ge1\}$ is compact in finite dimension. Separation gives a finite representation of $v$ by the $M^{sk}v$ with sum of absolute coefficients at most $(1-11sH)^{-1}<2$. The rounding lemma proves (2). Hare and Sidorov prove the general cyclic-matrix result under $H\le(\ln2)/\dim M$ and ask about a dimension-independent threshold. Here only matrices with real spectrum are required. [Hare and Sidorov, Theorem 1.1 and Remark 1.2](https://arxiv.org/pdf/1506.08714#page=1)

Let $\alpha$ be an algebraic unit and select any subset of its distinct real expanding conjugates. Write $H_R$ for the sum of the logarithms of their absolute values. At the single original endpoint,
$$
                  |S_n(\alpha)|\ \ge\ \exp(nH_R)                          \tag{4}
$$
whenever $22sH_R<1$, taking $s=1$ for positive selected conjugates and $s=2$ otherwise. Indeed an equality at $\alpha$ holds at each selected conjugate. Use their inverses for the diagonal entries in (2) and reverse the digits. If every expanding conjugate is real and $44\ln M(\alpha)<1$, the support exponent is exactly $\ln M(\alpha)$, uniformly in the sense that the lower bound (4) has no prefactor or minimum width. The matching asymptotic upper bound for each fixed unit follows by packing the algebraic integers in the embedding box, or from Lemma 5 of the finite-field formulation. At any prime where the full native partition transfers, (4) holds for $|S_n(y)|$ itself. [Native upper bound](https://arxiv.org/pdf/1810.13363#page=4) · [Full binary partition at slow prime multipliers](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md)

There are two useful extensions of (2). First suppose $M^s$ has exclusively positive real spectrum for some integer $s\ge1$, even when $M$ has complex eigenvalues. For each distinct eigenvalue $r$ of $M^s$, let $m_r$ be the size of its largest Jordan block. Apply (3) with $sH$ replaced by $B=\sum_r m_r|\ln r|$: only these distinct exponential functions and their required derivatives occur. This gives a volume bound $|\det M|^{-n}$ whenever $22 B<1$, including the original multiplicities in the determinant. For example rotating a full $s$-tuple of eigenvalues into one positive number can reduce the number of terms in the interpolation without reducing the output dimension.

Second the numerical constant in (2) can be improved. The sharper Müntz derivative bound is $C B$ with $C=8.29$. Let $r=CB$ and $\mathcal L=\sup_{u\ge1}|f(u)|$. Since shifting and differentiating preserves the exponential space, $\sup_{u\ge1}|f^{(k)}(u)|\le r^k\mathcal L$. Linear interpolation between successive integers gives $\mathcal L\le\max_{k\ge1}|f(k)|+(r^2/8)\mathcal L$. Taylor expansion at one gives $|f(0)|\le |f(1)|+(e^r-1)\mathcal L$. Thus $e^r+r^2/8<2$ suffices for a representation with coefficient norm less than two. In particular $B\le0.08$ works. [Erdélyi, Theorems 1.3 and 2.2](https://people.tamu.edu/~terdelyi/papers-online/LpJAT_rev.pdf)

In fact let **every** expanding conjugate of an algebraic unit $\alpha$ be real and take any finite set of distinct positive strides $J$. Set $W_J=\sum_{j\in J}\ln M(\alpha^j)$. If $sW_J\le0.08$, with $s=1$ when all the expanding roots in the packet are positive and $s=2$ otherwise, then $|\mathcal S_{n,J}(\alpha)|\ge\exp(nW_J)$ at every width. Use all expanding roots of the distinct minimal polynomials of $\alpha^j$; polynomials with different $j$ have disjoint root sets since absolute logarithmic heights differ. The inverse diagonal matrix on all these roots has determinant modulus $e^{-W_J}$ and its digit vector is cyclic. At fixed sources, the product of the individual embedding-box bounds gives the matching exponential upper rate.

If the exponent gcd of the irreducible polynomial of $\alpha$ is one, then $W_J=(\ln M(\alpha))\sum_{j\in J}j$ in this real-expanding case. Indeed a degree drop at $j$ would give two distinct conjugates with the same $j$th power above any conjugate of $\alpha^j$, in particular above an expanding value. Both roots above it must be real, hence negatives. An irreducible unit polynomial with a pair of opposite roots is a polynomial in $T^2$, contradicting primitivity. The dimension-independent triangular rate therefore applies to such units even when many conjugates expand.

## Finite primes and conditional counts

For a fixed Salem number $\beta>1$ satisfying (1)'s parameter condition, write $h=\ln\beta$ and let $y$ be any root of its minimal polynomial modulo $p$. For every $j\le t$ we have $\beta^j<2$: indeed $t[-\ln(1-1/(4t^2))]\le1/3$. A nonzero signed word at $\beta^j$ has absolute norm in $\mathbb Q(\beta)$ at most $n^{\deg\beta}\beta^{j(n-1)}<p$ for large $p$ and $n=\lfloor\log_2p\rfloor$. Hence all the individual and joint equalities lift. Each separate support has size at most $C_{\beta,j}n^{O_\beta(1)}\beta^{jn}$ by the conjugate-box bound. Together with (1) this yields, for fixed $t$ and any $J\subseteq[1,t]$,
$$
       nh\sum_{j\in J}j\ \le\ \ln|\mathcal S_{n,J}(y)|
                 \ \le\ nh\sum_{j\in J}j+O_{\beta,t}(\ln(2n)).             \tag{5}
$$
In particular there exists a single fixed tuple of the readings at $2,\ldots,t$ compatible with $\exp(nh-O_{\beta,t}(\ln(2n)))$ distinct values of the ordinary reading at stride one. This follows by dividing the lower bound for the full tuple by the upper bound for its projection. More generally one can fix any subcollection and retain the full complementary exponential rate inside some fiber. This is an assertion about occupied values, independently of the distribution of fair words between the fibers.

There is a two-reading instance at Lehmer's actual number $\tau=1.176280818\ldots$. For any $1<u<v$ with $uv+v-u<2$, the two roots $u,-v$ satisfy $1=(u-v)\lambda^{-1}+uv\lambda^{-2}$. The rounding lemma shows that the joint support at $(u,-v)$ is at least $(uv)^n$ for every $n$. For $u=\tau$, $v=\tau^2$, the coefficient sum is less than $(6/5)^3+(6/5)^2-6/5=246/125<2$, using $\tau<6/5$. At every sufficiently large prime reduction $y$, the word equalities at both bases lift by the same norm bound as above. Thus the number of distinct pairs $(W(y),W(-y^2))$ is $\exp(3n\ln\tau+O(\ln n))$. Some fixed second reading leaves at least $\tau^n/n^{O(1)}$ possible ordinary sums, and some ordinary sum admits at least $\tau^{2n}/n^{O(1)}$ second readings. The minus sign in the second base is part of this pair theorem.

For comparison, the **first** native collisions of $(\tau,-\tau^2)$, $(\tau,\tau^2)$ and $(\tau,\tau^3)$ have widths 22, 24 and 23 respectively. Write $P$ for Lehmer's polynomial and $Q$ for the minimal polynomial of the second base. In each case the first normalized signed return is $PQ$ times, respectively, $1-T$, $1+T^3$ and $1+T^2$. These are unique at the first width after setting the constant coefficient to one. To check minimality, compute $Q$ by $\mathrm{Res}_X(P(X),T\mp X^j)$. For each proposed multiplier degree $h$ from zero through the indicated degree, start $u_0=1$ and independently prescribe the next $h$ coefficients of $P Q U$ in $\{-1,0,1\}$. Since $P Q$ has constant term one, ascending substitution determines the entire multiplier $U$. Checking its nonzero last coefficient and the remaining product coefficients gives exactly the three shortest multipliers above. In contrast $(\tau,\tau^4)$ and $(\tau^2,\tau^3)$ separate every finite binary word. [Full reconstruction and exact interval certificates](how-many-subcritical-power-readings-recover-every-binary-word.md#exactly-which-subcritical-readings-decode-lehmers-number)

For varying sources there is one density-one set of primes with the following guarantee. Let $P$ be a monic nonmonomial irreducible factor of any signed return of width $o(n)$ and let $y$ be any of its nonzero modular roots. If $P$ has a real root $x>1$, $t=p^{o(1)}$ and $t^2\ln x<1/4$, then
$$
            |\mathcal S_{n,[1,t]}(y)|\ge x^{n t(t+1)/2}.                  \tag{6}
$$
To see this take a dyad $X\le p<2X$, fix a small absolute $\epsilon=1/100$, and list factors from signed words of width at most $\epsilon\log_2(2X)$. Their number counting all real roots is at most $X^{\epsilon\log_2 3}(\ln X)^{O(1)}$. For each $P,x$ and $t\le X^\epsilon$ meeting the condition choose $B=\lceil x^{nt(t+1)/2}\rceil$ binary representatives distinguished at $x$; (1) gives these and $B\le 1+\exp(n/4)$. There are at most two possible widths $n$. For each pair choose one distinguishing index $j\le t$. Its signed evaluation at $x^j$ has nonzero absolute norm in $\mathbb Q(x)$ with logarithm at most $(\deg P)\ln n + j(n-1)\ln M(P)$. Here $\deg P=O(\ln X)$ and $M(P)\le\sqrt n$ by the Euclidean norm of the signed word. Thus at most $X^\epsilon(\ln X)^{O(1)}$ dyadic primes can identify this pair at any root of $P$. The union over pairs, lists and $t$ costs at most
$$
      X^{1/(2\ln2)+(2+\log_2 3)\epsilon}(\ln X)^{O(1)}=o(X/\ln X).
$$
All the chosen representatives remain distinct at every remaining root. A sequence of widths $o(n)$ and strides $p^{o(1)}$ is eventually covered by these fixed cutoffs. This proves (6) for the original prime and the original word length. In particular if $h=\ln x\to0$ and $t=\lfloor c/\sqrt h\rfloor=p^{o(1)}$ for fixed $0<c<1/2$, the joint prime count is at least $\exp((c^2/2-o(1))n)$.

If $t=o(n)$, the same transfer holds simultaneously for every $J\subseteq[1,t]$, with the actual sum of the retained indices in (6). Listing all such $J$ adds at most $2^{\epsilon\log_2(2X)}$ candidates once $t\le\epsilon\log_2(2X)$, which preserves the strict exponent saving. The identical sieve transfers the lower bound $\exp(nW_J)$ for real-expanding labels in the preceding section whenever $sW_J\le0.08$. For this application take representatives of distinct native tuples at the indicated set $J$; their number can be chosen at most $1+e^{0.08n}$. The same bound on a nonzero norm tests each chosen pair.

For the ordinary count the general inequality is $|\mathcal S_{n,J}(y)|\le |S_n(y)|^{\sum_{j\in J}j}$. Indeed a width-$n$ word at $y^j$ fits into a length-$jn$ word at $y$, which splits into $j$ consecutive blocks of width $n$. Combining this inequality with the triangular product recovers the factor $e^{nh}$ at stride one. A uniform positive exponent at stride one when the logarithmic height tends to zero remains open.

## A simultaneous lower bound for arbitrary compressed multipliers

For an arbitrary hypothetical slow sequence on density-one primes, write $z$ for the same-prime, same-width compression whose deletion-minimal returns have spacing gcd one, $b$ for its first return span, and $v(b)=(\ln\ln(5+b)/\ln(3+b))^3$. Write $c_{n,J}$ for the probability that two independent fair words agree at every reading $z^j$, $j\in J$. If $t=p^{o(1)}$ tends to infinity, then uniformly over all $J\subseteq[1,t]$ missing at most $t/32$ indices,
$$
    -\ln c_{n,J}\ \ge\ n\,I(c\,t^2v(b))-o(n),\qquad
    I(x)=\tfrac12[(1+u)\ln(1+u)+(1-u)\ln(1-u)],\
    u=\sqrt{1-e^{-2x}},                                                    \tag{7}
$$
with an absolute $c>0$. Thus for $t\sqrt{v(b)}\to\infty$ every such tuple has at least $2^{n-o(n)}$ values on the original $n$ bits, even if the missing readings are chosen after seeing $z$. This addresses all signatures of the native label. It concerns collision entropy; the elementary inequality in the preceding paragraph explains the remaining loss at stride one.

Indeed $z$ has an exact native label $\alpha$ of degree $d\le b$ whose irreducible polynomial has exponent gcd one. Put $H_*=\min_{\xi\in\mu(\mathbb Q(\alpha))}\ln M(\xi\alpha)$, where the minimum is over roots of unity in the field. The primitive-field counting lemma proves that at least $t/12$ of the first $t$ indices satisfy $\ln M(\alpha^j)\ge jH_*$. The proof uses the action on root-of-unity quotients of conjugates. Discarding the missing $t/32$ and all $j<t/32$ still leaves at least $t/48-O(1)$ such indices. Every twist in the definition of $H_*$ is nontorsion of degree at most $d$, so ordinary Dobrowolski gives $H_*\gg v(b)$. The sum of the log measures for retained factors is therefore at least $ct^2v(b)$. The factors are distinct since the absolute logarithmic heights of their roots differ. The native atom bound applied to their product gives $c_{n,J}(\alpha)\le\exp[-n I(ct^2v(b))]$. [Native primitive-field counting lemma and product atom bound](../../solved-conjectures/research/lehmer-mahler-measure/recovering-one-binary-word-from-the-first-powers-of-a-connected-multiplier.md#how-frequently-a-power-retains-its-measure-after-twisting)

For the transfer, a modular joint collision that fails natively must be an extra scalar collision in at least one of the first $t$ readings. The weighted resultant estimate for this label gives total probability at most $O(n^6 3^{b+1}t^3/p)=p^{-1+o(1)}$, simultaneously for every $J$. Here $b=o(n)$ along slow sequences, and $I(x)\le\ln2$. Taking logarithms proves (7). Dividing the joint collision bound by the collision probability at stride one also bounds the chance that a genuine original collision survives all the retained tests when $1\in J$. [Compression and weighted estimate (3)](what-several-deficient-prime-strides-force-at-the-original-binary-endpoint.md)
