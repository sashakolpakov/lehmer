# Which lattice directions force growth at the original binary width

Let $p$ be prime, $Q=\log p$, $n=\lceil\log_2p\rceil$, and let $x\in\mathbb F_p^\times$ have order at least $n$. Write $Y_n$ for the number of ordinary subset sums of $1,x,\ldots,x^{n-1}$ and $g_n=(\log Y_n)/n$. The integral relation lattice $L\subset\mathbb Z^n$ is the kernel of evaluation at $x$. Write its Euclidean filtration log-slopes, with multiplicities, as $0\le\lambda_1\le\cdots\le\lambda_n$. Their sum is $Q$. In terms of determinants, their partial sums form the lower convex hull of the least log covolumes attainable at each rank, starting at the origin.

At **every prime**, either of the following conditions gives $g_n\ge c>0$ uniformly for all sufficiently large $p$, with $c$ depending only on the fixed parameter in the condition.

* Some single log-slope satisfies $\lambda_n\ge\eta Q$ for a fixed $\eta>0$.
* The number $q$ of log-slopes exceeding one is bounded by a fixed integer.

More quantitatively, whenever $q\to\infty$,

~~~math
          g_n\ge(9/4-o(1))(\log\log q/\log q)^3.                    \tag{1}
~~~

There is a complementary estimate at the upper edge. For $k=\lfloor Q/\lambda_n\rfloor\to\infty$ with $k^2\log n=o(Q)$, the right side of (1) also holds with $k$ in place of $q$. The possible positive limits of $\lambda_n/Q$ are classified in (4), with their finite-width correction in (5). If $g_n\to0$, a vanishing fraction of the directions must carry almost all $Q$ above every fixed positive cutoff, and **every individual direction carries $o(Q)$**. The proof identifies an actual marked unit from a sublattice of specified rank and covolume.

## An inverse estimate for one integral sublattice

For this step the word width $n$ can be arbitrary. Suppose $M\subset L$ is a sublattice of rank $n-q$, with $q\ge1$ and $u=\log\det M<Q$. Put

~~~math
                  k=\left\lfloor\frac{qQ}{Q-u}\right\rfloor .
~~~

If $n\ge2k+2$, there is a primitive irreducible integral polynomial $P$ with $P(x)=0\pmod p$ and

~~~math
            1\le\deg P\le k,\qquad
            \log M(P)\le\frac{u}{n-2k}.                              \tag{2}
~~~

Here $M(P)$ denotes Mahler measure. If the second bound is strictly below $\log2$, the leading sign can be chosen so that $P$ is monic with constant coefficient $\pm1$. It is nontorsion whenever $\varphi(\operatorname{ord}_p x)> k$.

For width $j\le n$, let $M_j=M\cap\mathbb R^j$ and let $L_j$ be the full modular kernel at that width. The rank of $M_j$ is at least $j-q$, and $\det M_j\le e^u$, since the complementary projection of $M$ onto the remaining coordinate axes is integral with determinant at least one. Choose $w<(Q-u)/q$ sufficiently close to that bound that $\lfloor q+u/w\rfloor=k$. Truncate the stable filtration of $L_j$ after its last log-slope at most $w$. Denote the low span by $V_j$ and the complementary rank by $k_j$.

At every $j>k$, the rank $k_j$ is positive. In fact, saturation of $M_j$ inside $L_j$ can only reduce its determinant. The complementary quotient has rank at most $q$ and log determinant at least $Q-u>wq$. Its rank is nonzero because $\det L_j=p>e^u$. Thus the largest slope exceeds $w$. In the other direction, the low lattice minimizes log determinant minus $w$ times rank. Comparison with $M_j$, using integrality of the low lattice, gives $k_j\le q+u/w$, hence $k_j\le k$.

Zero padding and the polynomial shift both send $V_j$ into $V_{j+1}$. Since $V_j\ne0$ for $j>k$, their spans together have dimension at least $\dim V_j+1$, so the integers $k_j$ do not increase there. Among the widths $k+1,\ldots,n$ some adjacent positive ranks agree. At the last such pair $j,j+1$ we have $j\ge n-k$. The equality of dimensions shows that $V_j$ is a primitive polynomial $P_0$ times the space of polynomials of degree below $j-k_j$, with $\deg P_0\le k_j$. All its integer points vanish at $x$, since a surviving evaluation would give the low modular lattice determinant at least $p$, although its nonzero high quotient has log determinant greater than zero. Thus $P_0$ has an irreducible factor $P$ vanishing at $x$. [Stable filtration, padding and the consecutive-pair lemma](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair)

Truncate the filtration of $M_j$ itself at $w$ and call the resulting lattice $M'_j$. The slopes of $M_j$ in its own span are nonnegative by integrality, so $\log\det M'_j\le u$ and $\operatorname{rank} M'_j\ge j-q-u/w$, hence at least $j-k$. It is contained in $V_j$. Indeed any nonzero projection of $M'_j$ into the high quotient of $L_j$ would have determinant strictly greater than $e^{wi}$ at its rank $i$. Its source modulo the primitive kernel has determinant at most $e^{wi}$, and the projection contracts volumes.

Any rank-$h$ integral lattice of multiples of a primitive polynomial $P$ has determinant at least $M(P)^h$. To see this, take an echelon basis of integral cofactors with increasing pivot positions. Reflect the interior roots of $P$ to make an outer polynomial with the same boundary modulus and constant coefficient of modulus $M(P)$. Parseval preserves the Gram matrix. In the pivot rows of the new products the basis minor is triangular, with diagonal entries of modulus at least $M(P)$ because the cofactor pivots are nonzero integers. Cauchy–Binet proves the bound. All members of $M'_j$ are multiples of $P$, so $u\ge(j-k)\log M(P)\ge(n-2k)\log M(P)$, proving (2). [Outer polynomial and integral pivots](../../research/lehmer-mahler-measure/certifying-ordinary-binary-growth-by-digit-tests-on-the-original-powers.md)

## The total after capping each log-slope at one

Put $T=\sum_i\min(\lambda_i,1)$ and let $u$ be the log determinant of the filtration sublattice ending at log-slope one, so $T=u+q$ with $q$ as in (1). For any list of $n$ elements generating a nontrivial finite abelian group, with $Y$ distinct subset sums and $L$ its relation lattice, there are absolute constants such that

~~~math
       \frac{c T}{1+\log\log(4n/T)}
         \le\log Y\le C T\log(2n/T).                                 \tag{3}
~~~

To prove the upper bound, saturate the low lattice $M$ inside $\mathbb Z^n$ and let $I$ be its index in this saturation. Project orthogonally off its span. The lattice $\Gamma$ of projected integer vectors has determinant $I/e^u$, since the ambient integral lattice has determinant one. Its covering radius is at most $\sqrt n/2$ by rounding in the original coordinates. The projected cube lies in a ball of radius $\sqrt n/2$ and each projected integer value allows at most $I$ endpoints modulo $L$. The disjoint Voronoi cells centered at the projected cube values therefore fit in a $q$-ball of radius $\sqrt n$ centered at the projected cube center. This gives $\log Y\le u+(q/2)\log(Cn/q)$ by the Euclidean ball volume bound, with the second term zero at $q=0$. It implies the stated upper bound.

For the lower bound write $\rho_s(B)=\sum_{v\in B}\exp(-\pi\|v\|^2/s^2)$. Each filtration quotient, in its own span, is $r U$ for $r=e^\lambda\ge1$ and a determinant-one stable lattice $U$ of rank $h$. This means all its sublattices have determinant at least one, and the dual has the same property. Set $r'=\min(r,e)$. By monotonicity, Poisson summation and the stable Gaussian mass bound,

~~~math
 \frac{\rho_s(rU)}{s^h}\le (r')^{-h}\rho_{r'/s}(U^*)
       \le (r')^{-h}(1-e^{-s^2/(2e^3)})^{-h}.
~~~

Translated masses are at most the centered mass. Multiplying along the filtration and using $\rho_s(\mathbb Z)\ge s$ gives a maximum modular atom at most $\exp(-3T/4)$ for independent integer Gaussian digits when $s^2=C_1\log(4n/T)$ with sufficiently large absolute $C_1$. A Gaussian tail bound puts all $n$ digits in $[-b,b]$ with probability at least $e^{-T/4}$ for $b=\lceil C_2\log(4n/T)\rceil$ and sufficiently large absolute $C_2$. In detail the one-digit tail is at most $T/(8n)$ by comparison with the Gaussian integral, and $(1-T/(8n))^n\ge e^{-T/4}$. Thus the box produces at least $e^{T/2}$ endpoints. Translate the digits by $b$ and split them into $\lceil\log_2(2b+1)\rceil$ binary places to get the lower bound in (3). [Letwin, Reis and Rothvoss, Corollary 4.4 and equation (4.6)](https://arxiv.org/pdf/2610.29238#page=19)

In the prime cycle $T$ has a formulation using integer matrices alone. It is the minimum of $Q$ and the quantities

~~~math
                 h+\tfrac12\log\det(BB^{\mathsf T}),
~~~

over integral $h$-row matrices $B$ mapping $\mathbb Z^n$ onto $\mathbb Z^h$, with $1\le h\le n$, whose row span modulo $p$ contains $(1,x,\ldots,x^{n-1})$. Indeed the capped slope sum minimizes log determinant plus codimension among primitive sublattices of $L$. Any competitor improving on $Q$ is saturated even in $\mathbb Z^n$, since the index of its saturation inside the ambient integer lattice over its saturation inside $L$ divides $p$, and index $p$ would force determinant at least $p$. Conversely a saturated sublattice is the kernel of such an integral quotient matrix, and its determinant is $\sqrt{\det(BB^{\mathsf T})}$ by orthogonal projection or complementary minors. Containment of the kernel in $L$ is exactly the stated row-span condition.

## Positive growth from the upper part of the filtration

First suppose the largest slope has multiplicity $h$ and put $a=h\lambda_n/Q$, so $0<a\le1$. Take the filtration sublattice just before this top block. Then $u=(1-a)Q$, and (2) applies with $k=\lfloor Q/\lambda_n\rfloor$. Since $a=h/(Q/\lambda_n)\ge1/(k+1)$, the hypothesis $k^2\log n=o(Q)$ (also true for bounded $k$) gives

~~~math
      k\log n+\frac{n(1-a)Q}{n-2k}<Q .
~~~

Indeed the second term is at most $(1-a)Q+O(k)$ and $k\log n=o(aQ)$. Its strict upper bound also gives $\log M(P)<Q/n\le\log2$. The marked factor is therefore a unit polynomial. Its degree $d\le k=o(\sqrt n)$ excludes every cyclotomic factor because $\varphi(\operatorname{ord}_p x)\ge\sqrt{n/2}$. A signed difference at width $n$ with nonzero value at a root $\alpha$ of $P$ has nonzero integral norm at most $n^dM(P)^{n-1}<p$. Thus the whole binary partition agrees at $x$ and $\alpha$. Its log support per site is at least $(1-e^{-2H})/2$, with $H=\log M(P)$. For bounded $k$ this gives a positive uniform lower bound, by finiteness of polynomials in bounded degree and measure. For $k\to\infty$, Louboutin's estimate gives the coefficient $9/4-o(1)$ in the bound stated with $k$. Only the case $H\to0$ needs the leading coefficient since the right side then tends to zero. [Native support and the norm test](the-ordinary-growth-rate-and-cubic-valuation-from-one-short-binary-collision.md#the-marked-factor-and-the-protected-widths) · [Louboutin's asymptotic coefficient](https://arxiv.org/pdf/math/0701397#page=5)

To prove the bounds in terms of $q$, it suffices to consider sequences with $g_n\to0$. By (3) they have $T=o(n)$, and hence $u=o(Q)$ and $q=o(n)$. If $q=0$, then $T=Q$, which is impossible on such a sequence. Apply (2) to the low sublattice with $k=(1+o(1))q$ (and $k=q$ when $q$ stays bounded). We get $H=o(1)$, $d\le k$. For $q\le Q/(\log Q)^2$, the degree is smaller than $\varphi(\operatorname{ord}_p x)$ by the usual lower bound $\varphi(r)\gg r/\log\log(3r)$ for $r\ge n$. The full word transfers since $d\log n+nH=o(Q)$. Bounded $q$ is now impossible, and for growing $q$ the same native lower bound proves (1). For $q>Q/(\log Q)^2$ one has $\log q\sim\log n$, and the existing all-prime lower growth estimate at order at least $n$ gives (1) directly. [All-prime largest-atom bound and Louboutin constant](../2026-12-13/the-frequency-of-exceptional-lists-of-increasing-integers.md) · [Observed-atom and degree estimates](../../research/lehmer-mahler-measure/certifying-ordinary-binary-growth-by-digit-tests-on-the-original-powers.md)

These conclusions force the asserted distribution of slopes along a slow sequence. For every fixed $b>0$, the number of directions above $b$ and the total log determinant below or at $b$ are both $O_b(T)=o(n)$. If any one direction carried a fixed proportion of $Q$, the top-block argument would give positive uniform growth. Whether a slow sequence with this remaining distribution of directions exists is open.

## All positive limits of the largest slope

The possible positive limits of $\lambda_n/Q$ along sequences of eligible marks with $p\to\infty$ are exactly

~~~math
    \left\{\frac{1-H/\log2}{d}\,:
      P\text{ is the minimal polynomial of a nontorsion algebraic unit},
      \ d=\deg P,\ H=\log M(P)<\log2\right\}.                         \tag{4}
~~~

Only finitely many values in (4) lie above any given positive cutoff. There is a more precise statement for a fixed $P$. Let $v$ count all its roots of absolute value one, counting both members of a conjugate pair. At every sufficiently large prime and every marking $P(x)=0\bmod p$, exactly the final $d$ slopes grow with $p$, and

~~~math
    \lambda_{n-j}
       =\frac{Q-nH-(v/2)\log n}{d}+O_P(1)
       \qquad(0\le j<d).                                              \tag{5}
~~~

All the preceding slopes are at most $\log\|P\|_2$. The constants in (5) can depend on the fixed polynomial.

To see this, fix a root $\alpha$ and let $R$ be the integral coefficient vectors of width $n$ divisible by $P$. This lattice is saturated in $\mathbb Z^n$ and contained in $L$. Its $n-d$ ordinary shift generators have length $\|P\|_2$. Every orthogonal quotient of $R$ of rank $i$ consequently contains $i$ independent generators of lengths at most $\|P\|_2$ and has determinant at most $\|P\|_2^i$. This bounds its largest slope. In the power basis of $\mathbb Z[\alpha]$, evaluation is an onto integral matrix $W$ with kernel $R$, so $\det R=\sqrt{\det(WW^{\mathsf T})}$. For each conjugate $z$ normalize the evaluation row $(1,z,\ldots,z^{n-1})$ by dividing by $z^n$ if $|z|>1$, by $\sqrt n$ if $|z|=1$, and by one if $|z|<1$. The normalized Gram matrix tends to a positive definite matrix. In the contracting and expanding blocks the limits are Gram matrices of independent geometric progressions, read forward and backward respectively. The distinct neutral rows become orthogonal and all cross-block inner products tend to zero. The change from $W$ to embedding coordinates has fixed nonzero determinant. Thus $\det R\asymp_P e^{nH}n^{v/2}$. [Full Gram determinant including neutral conjugates](../2026-12-09/the-slopes-of-two-binary-lane-relations-at-small-measure.md#the-full-covolume-including-neutral-conjugates)

Write $\pi$ for orthogonal projection off the span of $R$, and $\Gamma=\pi L$, of rank $d$ and determinant $p/\det R$. For each nonzero $\pi F\in\Gamma$ the algebraic integer $F(\alpha)$ is nonzero and reduces to zero under the marking. Its norm is divisible by $p$. Evaluation at each conjugate annihilates the span of $R$, so Cauchy–Schwarz gives

~~~math
    p\le |N(F(\alpha))|
      \le \|\pi F\|^d \prod_{P(z)=0}
                  \left(\sum_{j<n}|z|^{2j}\right)^{1/2}
      \ll_P \|\pi F\|^d e^{nH} n^{v/2}.
~~~

Thus the shortest nonzero vector of $\Gamma$ has length at least $c_P(\det\Gamma)^{1/d}$. Packing disjoint balls of half that radius in the span of any rank-$i$ sublattice gives it determinant at least $c'_P(\det\Gamma)^{i/d}$, uniformly for $1\le i\le d$. The filtration of $\Gamma$ therefore has each slope at least $(\log\det\Gamma)/d-O_P(1)$. Since their sum is fixed by the determinant, each slope is within $O_P(1)$ of this mean. The mean tends to infinity because $H<\log2$, while all slopes of $R$ stay bounded. Choosing a slope cutoff strictly between these two ranges recovers $R$ as the filtration sublattice of $L$. Indeed for every sublattice its log determinant is at least the sum of those of its intersection with $R$ and its image in $\Gamma$. Subtracting the cutoff times rank favors all of $R$ and zero image in $\Gamma$. The subsequent filtration is the quotient filtration, proving (5).

If $\lambda_n/Q$ tends to a positive limit, (2) applied to the final block supplies a marked nontorsion unit of bounded degree and of height at most $(1-\eta/2)\log2$ for any fixed $\eta$ strictly below that limit and all sufficiently large $p$. There are finitely many such minimal polynomials by their coefficient bounds. On a subsequence one $P$ recurs, and (5) gives its value in (4). Conversely the primes splitting completely in the splitting field of any fixed $P$ in (4) have positive density. In $X<p\le 2X$, the primes at which some marked root has order less than $\lceil\log_2 p\rceil$ divide the product of the nonzero integers $N(\alpha^j-1)$ for $1\le j\le\lceil\log_2(2X)\rceil$. Its log absolute value is $O_P((\log X)^2)$, costing at most $O_P(\log X)$ primes in this interval. The exceptional prime reciprocals thus have finite sum, while the completely split primes have positive Dirichlet density. Infinitely many eligible marks remain, and (5) gives the required limit. Finally a limit at least $\eta$ requires $d\le1/\eta$ by (4), giving the asserted finiteness above each cutoff. [Chebotarev density for completely split primes](https://math.stanford.edu/~conrad/154Page/handouts/dirdensity.pdf#page=4)

## A determinant condition for the longer reaching width

For $\varphi(\operatorname{ord}_p x)>Q$ put $D=(\log Q/\log\log Q)^3$. There is a prefix $t\ll QD$ with every log-slope in $[0,1]$. Suppose that, at such a prefix, the log-slopes at least $b$ carry at least $\eta Q$ in total for fixed $0<b\le1$ and $0<\delta<\eta\le1$. Then the fair ordinary word has collision probability at most $p^{-\delta}$ at width $O_{b,\eta,\delta}(QD)$. The ranks of its stable quotients can grow without bound. [Prefix and Fourier comparison, equation (6)](the-degrees-and-theta-series-at-a-long-binary-reaching-width.md#a-fixed-gaussian-scale-on-the-stable-quotients)

In fact at width $lt$, for any fixed positive integer $l$, the cited comparison bounds collision by $\rho_s(L_t)/\rho_s(\mathbb Z)^t$ with $s=\sqrt l$. The initial filtration lattice on slopes below $b$ has Gaussian mass at most $\rho_s(\mathbb Z)$ raised to its rank, since projection to a suitable independent set of coordinate axes is injective there and decreases norms. On the rest apply the Poisson estimate in (3)'s proof. Its product, after normalization, is at most $\exp(-\eta Q+\epsilon_s Q/b)$ where $\epsilon_s=-\log(1-e^{-s^2/(2e^3)})$. Here there are at most $Q/b$ tail directions and none of their slopes exceeds one. Choose $l$ so that $\epsilon_s<b(\eta-\delta)$. This gives the stated collision estimate. It leaves the case where the determinant at each such prefix lies mostly in slopes arbitrarily close to zero.
