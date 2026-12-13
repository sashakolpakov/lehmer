# What the first extra prime equality costs in the native directions

Fix a monic irreducible unit polynomial $P$ of degree $d$, a root $\alpha$ and a nonzero root $y$ modulo a prime $p$. A native endpoint is the sum of an ordinary binary word evaluated at $\alpha$. Reduction sends native endpoints to prime endpoints. Write $E_j(x)$ for the min-entropy of the ordinary uniform binary word at $x$ on $j$ sites. The estimates below apply in particular to a marked noncyclotomic factor. They use the original multiplier throughout.

## The two branches at the first extra equality

Suppose $b$ is the first width at which two distinct native endpoints reduce to the same prime endpoint. Each ambiguous prime fiber at width $b$ contains exactly two distinct native endpoints. All words in either native branch have their first bit fixed and their last bit fixed; the two branches have opposite bits at both ends. Indeed dropping a common last bit would give a prime equality on the faithful first $b-1$ sites. Dropping a common first bit and dividing by the nonzero multiplier gives the same contradiction. There are only two choices for each of these bits. In particular,

$$
 E_b(y)\ge\min\{E_b(\alpha),\;\ln2+E_{b-2}(\alpha)\}.
 \tag{1}
$$

The two branches contribute at most two copies of a largest native fiber on the interior $b-2$ sites. In a fiber with a unique native endpoint use the native bound at width $b$.

More generally let $n=b+c-1$ with $c\ge1$. Two distinct native endpoints over one prime endpoint have disjoint sets of possible first $c$ patterns. Their possible last $c$ patterns are also disjoint. In particular each prime endpoint has at most $2^c$ native preimages. A word at an ambiguous endpoint must fail to realize at least one possible first-$c$ pattern by native changes alone, and the same holds at the other end.

Fix $c\le m\le n/2$. In each boundary block of $m$ sites, suppose each of the $c$ end bits has $k$ matchings that can flip that bit without changing the native endpoint. Each matching uses an assigned set of additional sites; all $ck$ sets in the block are mutually disjoint and avoid the $c$ end bits. Each matches at least a fraction $1-\tau$ of the words on its bit and assigned sites. Conditional on either value of its bit, the unmatched fraction is at most $\tau$ since a matching uses the same number of words of either sign. Conditional on all end bits, failure of every matching of a given bit has probability at most $\tau^k$. If each bit has some successful matching, these flips commute on disjoint sets and realize all $2^c$ patterns. The two boundary blocks are independent. Hence, with $\delta=\min(1,c\tau^k)$,

$$
 \Pr(\text{the word has an ambiguous prime endpoint})\le\delta^2,
 \qquad E_n(y)\ge\min\{E_n(\alpha),\ E_{n-2m}(\alpha)+2\ln(1/\delta)\}.
 \tag{2}
$$

For the second inequality, condition on the boundary blocks. The independent middle block has width at most $b-1$ and therefore the same binary partition at both marks. At an ambiguous endpoint both failures are necessary. In addition, the conditional Shannon entropy of the native endpoint given the prime endpoint is at most $\delta^2 c\ln2$.

The archived matching theorem applies in each boundary block with $ck$ requests and $u=h_m(\alpha)/m$, where $h_m$ is native Shannon entropy. For $cku\le1/1536$ it gives $\tau\le\sqrt{384cku}\le1/2$. Thus at the first exception one can have a genuine extra equality while the proportion of words affected is at most $4^{-\lfloor1/(1536u)\rfloor}$ whenever that floor is positive. More generally (2) controls the following widths for which $c2^{-\lfloor1/(1536cu)\rfloor}$ is small. [Disjoint matchings for prescribed bits](../../solved-conjectures/research/lehmer-mahler-measure/how-slow-binary-growth-can-pass-every-local-independence-test.md#disjoint-ways-to-change-prescribed-bits-while-keeping-the-endpoint).

There is also an exact constraint on different escape values at the first width. For each distinct nonzero $v=W(\alpha)$ realized by a signed prime return with $W_0=1$, take the least weight $s(v)$ of such a word. A witness of weight $s(v)$ gives $2^{b-s(v)}$ choices of the first binary word in a representation $W=X-Y$ with $X_0=1$, $Y_0=0$. Witnesses for different $v$ cannot share a first word, because all possible second words with first bit zero then have the same native endpoint. In a modular ambiguous fiber each such first word has its first bit fixed. Global bit complementation interchanges the two possibilities for that bit and preserves ambiguity. Thus

$$
 \sum_v 2^{1-s(v)}\le\Pr(\text{ambiguous at width }b).
 \tag{3}
$$

## What moderately frequent escapes imply at the original width

Choose an original width $N\ge d$ and put $b'=N-d+1$. Let $W$ be the signed difference of independent fair $b'$-site words. Set $\eta=\Pr(P\nmid W\mid W(y)=0)$. Let $U$ be the real span of all degree-below-$N$ multiples of $P$ in coefficient space and let $\Pi$ denote projection onto $U^\perp$. Take any ordered independent integral basis of this real space $U$ consisting of polynomials vanishing at $y$. Let $B_0$ be the sum of its squared Gram–Schmidt lengths. For example the $N-d$ consecutive shifts of $P$ always qualify, even if $P$ itself is not signed. If $\eta>0$, then for every positive integer $k$,

$$
 \ln p\le k E_N(y)+N\ln\!\left(1+\frac{C}{2^k}
 \sqrt{\frac{B_0+4d\big((d/2)\ln2+\ln(2/\eta)\big)}{N}}\right)
 \tag{4}
$$

with an absolute constant $C$. This replaces a worst-case basis cost of $d$ times the weight of an escaping word by a cost controlled by its observed conditional frequency. It requires no bound on the number of shorter native returns or the size of their coefficients.

First, the existing index bound works for **ordered orthogonalized lengths**. Let $u_i$ be independent integral columns in an integer relation lattice $L\subseteq\mathbb Z^N$ whose quotient labels ordinary binary endpoints. Let $u_i^*$ be their Gram–Schmidt vectors. To represent an element of the saturation modulo $L$, work through the columns in reverse order. For the current residual, round its coefficient along $u_i^*$ to either adjacent integer with its conditional mean preserved, then subtract that integer times $u_i$. The component left in direction $u_i^*$ is $\xi_i u_i^*$, with $\xi_i$ conditionally centered and confined to an interval of length one. Components already treated stay fixed. The resulting integral representative is $Z=\sum_i\xi_i u_i^*$. For coordinate $j$, conditional Hoeffding gives one-sided tails $\Pr(\pm Z_j\ge uD_j)\le e^{-2u^2}$, and martingale orthogonality gives variance at most $D_j^2/4$, where $D_j^2=\sum_i(u_i^*)_j^2$. These are exactly the hypotheses of the coordinate weight estimate (4) in the archived proof. It therefore applies with $\sigma^2=N^{-1}\sum_i\|u_i^*\|^2$. [Integer relation bound and coordinate weights](how-the-average-weight-of-integer-relations-bounds-the-largest-subset-sum-fiber.md#a-sharper-bound-using-the-coordinate-rounding-probabilities).

Conditionally on $W(y)=0$ the signed tape satisfies $\mathbb E e^{\langle t,W\rangle}\le e^{\|t\|^2/2}$. If $S_j$ is the isometric embedding shifting the $b'$ digits by $j$, $0\le j<d$, a standard Gaussian integral on $U^\perp$ gives $\mathbb E\exp(\|\Pi S_j W\|^2/4)\le2^{d/2}$. Indeed $S_j^*$ is a contraction, and $\Pi$ has rank $d$. By convexity the same bound holds with the squared norm replaced by its average over $j$. With conditional probability at least $1-\eta/2$ that average is at most $4((d/2)\ln2+\ln(2/\eta))$. Hence some escaping tape satisfies this estimate. As $P$ is irreducible, its $d$ shifted values $\alpha^j W(\alpha)$ are independent over $\mathbb Q$. Appending their coefficient vectors after the native basis spans all $N$ dimensions, and the sum of their squared orthogonalized lengths is at most their total squared projected norm. Every column lies in the full congruence kernel of index $p$. Applying the orthogonalized index bound proves (4). [Conditional tilt at the prime](how-many-prime-collisions-can-escape-a-prescribed-algebraic-factor.md#the-conditioned-norm).

Independent branches can be used directly at width $N$. Suppose that on the full conditioned $N$-site difference tape, after choosing $i$ independent native escape values, the probability of lying outside their rational span is at least $\eta_i>0$ for $0\le i<d$. Repeat the Gaussian estimate with the projection off the span of the native basis and the $i$ already selected escaped columns. Its rank is now $d-i$. Inductively choose the next return with squared orthogonalized length at most $4(((d-i)/2)\ln2+\ln(2/\eta_i))$. The sum of these $d$ bounds can replace the second numerator term of (4). A uniform bound on either the escape frequencies or the native basis cost in all varying-degree cases remains open.

## Counting all shifts by their projected volume

One may choose any $b'\le N-d+1$ and use $h=N-b'+1$ available shifts. In the integral power basis of $\mathbb Z[\alpha]$, let $A_j$ have columns $1,\alpha,\ldots,\alpha^{j-1}$ and set $G_j=A_jA_j^t$ for $j\ge d$. The projection in (4) is $\Pi=A_N^tG_N^{-1}A_N$. Let $S_i$ denote the embedding of a $b'$-site tape at offset $i$ and put $L=\sum_{i<h}S_i^t\Pi S_i$. For any escaping $W$, the product of the $d$ positive eigenvalues of the Gram matrix of its projected shifts is

$$
  |\operatorname{Norm}(W(\alpha))|^2\,\frac{\det G_h}{\det G_N}
  \ \ge\ p^2\,\frac{\det G_h}{\det G_N}.
  \tag{5}
$$

Indeed the native columns are $M_W A_h$, where $M_W$ is integral multiplication by $W(\alpha)$ in the power basis. Their projected Gram matrix equals the Gram matrix of $G_N^{-1/2}M_WA_h$. The product of its nonzero eigenvalues is the determinant of that latter matrix times its transpose, giving (5), or equivalently the Cauchy–Binet sum of squared full minors. Reduction at $y$ shows that $p$ divides the nonzero norm. The trace of the same Gram matrix is $W^t L W$. Its arithmetic and geometric means, followed by the same conditional Gaussian integral, give the finite bound

$$
 \eta\le\inf_{0<t<1/(2\|L\|)}
   \frac{\exp[-td(p^2\det G_h/\det G_N)^{1/d}]}{\sqrt{\det(I-2tL)}}.
 \tag{6}
$$

Extra shifts can reduce the cost on the right of (4). Among the $\lfloor h/d\rfloor$ disjoint runs of $d$ shifts, choose a run $J$ with $D=\operatorname{tr}L_J\le b'd/\lfloor h/d\rfloor$, where $L_J=\sum_{i\in J} S_i^t\Pi S_i$. This follows from $\sum_i S_i S_i^t\le b'I$ and $\operatorname{tr}\Pi=d$. Its operator norm $K$ is at most $\min(d,D)$. With $x=\ln(2/\eta)$ there is an escaping tape costing at most $D+2\sqrt{DKx}+2Kx$ for these $d$ projected columns. Indeed the Gaussian determinant bound gives this quadratic-form tail by expanding $-\ln(1-2t\lambda)$ and using $\operatorname{tr}L_J^2\le DK$. Every consecutive run spans all the native directions since $\alpha$ is a unit. Alternatively, for a particular observed escaping tape, the least-cost run costs at most $d\max_{|z|=1}|W(z)|^2/\lfloor h/d\rfloor$. The convolution matrix with columns the shifts of $W$ has operator norm bounded by that circle maximum by Parseval. Taking the trace after a rank-$d$ projection and averaging over the runs proves the claim.

## Finite checks

For $P=T^2-T-1$, we enumerated both prime and native endpoint partitions through the first exception at every one of the 23 marked reductions for primes from 5 through 101. Each ambiguous fiber had the two opposite boundary patterns, (1) held in every case, and (3) was an equality at 11 reductions. At $p=79$, $y=30$ has order $78$. The usual prime width is six. The first extra equality occurs at width seven, where exactly two of the 128 words have an ambiguous endpoint. Of the 370 ordered pairs with the same prime endpoint, exactly two have different native endpoints. The largest prime and native fibers both have five words. At width $N=8$ use the escaping coefficients $(-1,1,-1,-1,-1,-1,-1)$. Its two projected shifts have total squared norm $54/7$ and squared area $6241/441$. Direct calculation gives $|\operatorname{Norm}W(\alpha)|=79$ and $\det G_2/\det G_8=1/441$, verifying (5) exactly. This example exhibits a true first failure of faithfulness with no change in the largest individual fiber.
