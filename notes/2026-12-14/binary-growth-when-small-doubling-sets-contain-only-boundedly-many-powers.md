# Binary growth when sets of small doubling contain only boundedly many powers

At an odd prime $p$, put $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2 n\rfloor$, and $`W=\{1,x,\ldots,x^{a-1}\}`$ for $x$ of order at least $n$. Let $Y(W)$ count the distinct sums obtained by choosing each site at most once. The question is whether $Y(W)\ge e^{ca}$ for some absolute $c>0$ at all sufficiently large primes.

Fix **any** $K\ge1$ and $0<\eta<1$. There is a constant $C(K,\eta)$ such that it suffices to prove the inequality on full rows satisfying

~~~math
 |W\cap A|\le C(K,\eta)
 \quad\text{for every } A\subseteq\mathbb F_p
 \text{ with } |A|\le p^{1-\eta},\quad |A+A|\le K|A|.
~~~

The constant is independent of the width, prime and multiplier. More precisely, failure of uniform exponential growth gives a single sequence with $\log Y(W)/a\to0$ that eventually has the displayed property for each fixed $K,\eta$. The exponential estimate on such rows remains open. An earlier reduction allowed a prescribed bound tending to infinity with $a$. [Previous visit bounds and the role of the degree](the-least-doubling-needed-to-cover-a-positive-fraction-of-the-powers.md)

## Growth under repeated addition on the same full row

A stronger conclusion describes ordinary addition in the prime field. For each fixed $r\ge1$ there is an integer $J(r)$ such that eventually every $E\subseteq W$ with $|E|>J(r)$ satisfies

~~~math
 |kE|\ge {k+r\choose r}\qquad
 \left(1\le k\le R_r(p)=
 \left\lfloor\frac{(p/\log p)^{1/r}}{(\log\log p)^{1+1/r}}\right\rfloor\right).
~~~

Here $kE$ permits exactly $k$ summands and allows repetitions. One choice of $r+1$ sites in $E$ gives the whole lower bound at all indicated $k$. We prove this simultaneously for every $E$, without enumerating subsets of the prime field.

For fixed $r$, take a nontorsion algebraic unit $\alpha$ with at least $r+1$ conjugates pairwise distinct modulo roots of unity. Every rational linear subspace of dimension at most $r$ in $\mathbb Q(\alpha)$ contains at most $J(r)$ powers of $\alpha$. To see this, project the subspace through the chosen $r+1$ embeddings. A nonzero linear form annihilates its image over the splitting field. Each power in the subspace therefore satisfies $\sum_i c_i\beta_i^j=0$, with the $\beta_i$ among the chosen conjugates. Fix one nonzero term. At every zero a minimal vanishing subsum contains that term. After division by it, the ratios of the remaining powers range in a multiplicative group of rank at most one. A tuple of ratios determines $j$, since the quotient of distinct bases is nontorsion. The quantitative unit-equation theorem bounds the number of tuples, uniformly in the coefficients and field. Summing over subsums gives, for example,

~~~math
 J(r)=\left\lceil 2^{r+1}\exp\big(2(6r)^{3r}\big)\right\rceil.
~~~

A one-term form has no zeros, and a two-term subsum determines at most one exponent directly. It follows that a set of more than $J(r)$ powers contains $r+1$ affinely independent powers. Otherwise its linear span has dimension at most $r$. [Evertse, Schlickewei and Schmidt, Theorem 1.1](https://annals.math.princeton.edu/2002/155-3/p04)

Suppose the full exponential bound fails. There are nontorsion units with $H=\log M(\alpha)\to0$ for which all conjugates are distinct modulo roots of unity. Indeed the native-rate transfer gives units of measure tending to one, and taking products in the torsion-quotient classes preserves this measure. Their degrees tend to infinity by bounded-degree finiteness. For any fixed $r$ choose one of these units with degree greater than $r$. Its native number of sums through width $a$ is at most $(C a)^d e^{(a-1)H}$ by packing the conjugate vectors of integral sums in coordinate boxes. [Transfer and binary rate](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint) · [Class products and packing bound](a-prescribed-almost-arithmetic-list-for-the-three-site-interval-test.md#choosing-the-width-before-reduction)

In a dyad $(X,2X]$, a positive proportion of primes split completely at this fixed source. Excluding the prime divisors of the product of norms of $\alpha^j-1$ for $1\le j\le\lceil\log_2(2X)\rceil$ costs $O_\alpha(\log X)$ dyadic primes and makes all scalar reductions eligible. We can also exclude $o_\alpha(X/\log X)$ primes so that each affinely independent tuple of $r+1$ native sites gives distinct reduced sums using nonnegative coefficients of total exactly $k$, for all $k\le R_r(p)$. Indeed divide through by the site with least exponent to write the independent differences as $\alpha^{i_j}-1$, with $0<i_j<a$ for $1\le j\le r$. A failure makes the prime divide a nonzero norm of $\sum_j c_j(\alpha^{i_j}-1)$ with $|c_j|\le R_r(p)$. At most $O_r((\log\log X)^rR^r)$ norms occur, using the maximum $R$ of the radii on the dyad. Each has log absolute value at most $d\log(2rR)+aH=O_{\alpha,r}(\log X)$ and thus excludes only $O_{\alpha,r}(1)$ dyadic primes. The total cost is $O_{\alpha,r}(X/(\log X\log\log X))$. This proof allows all scalar reductions and all tuples at once. [Split primes and the simultaneous norm argument](testing-binary-growth-when-every-dilated-interval-meets-at-most-four-powers.md)

Any $E$ with more than $J(r)$ sites now contains one of these tuples. Distinct coefficient choices of total $k$ give the claimed binomial count. To obtain the single sequence, at stage $s$ choose a source of degree at least $s+1$ and $H<1/s$. Use all the finitely many sieves $1\le r\le s$. Choose a surviving prime sufficiently large that the packing bound gives $\log Y(W)/a<2/s$. This proves the simultaneous assertion.

## Passing to arbitrary sets of bounded doubling

Green and Ruzsa place every nonempty $A$ with doubling at most $K$ inside a proper coset progression of rank at most $b=b(K)$ and volume at most $f(K)|A|$. For $|A|\le p^{1-\eta}$ at sufficiently large primes the subgroup in this progression is trivial. If the side lengths are $L_i$, dilating the coordinate box for $k$ sums gives $|kA|\le \prod_i(k(L_i-1)+1)\le k^b f(K)p^{1-\eta}$. [Green and Ruzsa, Theorem 1.1](https://arxiv.org/abs/math/0505198)

Choose an integer $r>b/\eta$ and put $k=R_r(p)$. If $|A\cap W|>J(r)$, the repeated-sum estimate gives $k^r/r!\le |kA|$. But $k^{r-b}=p^{1-b/r+o(1)}$ eventually exceeds $r! f(K)p^{1-\eta}$. Thus $C(K,\eta)=J(r)$ works. The single sequence above works for all fixed choices. Conversely any uniform positive exponent on the restricted rows would rule out this sequence. This is equivalence for the existence of a positive exponent.

The dependence on the size exponent has a geometric reason. Any fixed $m\ge3$ residues fit inside some translated and dilated interval of length $O_m(p^{1-1/(m-1)})$. Apply the pigeonhole principle to the $p$ simultaneous multiples of their $m-1$ differences from the first site, partitioning each coordinate into $\lfloor(p-1)^{1/(m-1)}\rfloor$ intervals. Two points in the same box give a common nonzero dilation compressing all differences. Consequently even for doubling two a single visit bound independent of $\eta$ cannot cover the displayed range as $\eta\downarrow0$.

## A positive bound at every prime for smaller sets

Fix $K\ge1$ and $B>0$. There are constants $J_K$ and $c_{K,B}>0$ such that, at every sufficiently large eligible prime, even $J_K+1$ powers lying in one set with $|A+A|\le K|A|$ and $|A|\le p^{B/a}$ imply $\log Y(W)\ge c_{K,B}a$. Here $J_K$ is independent of $B$.

Take $b\ge1$ a rank bound in the progression theorem above and put $J_K=J(b+1)$. If there is a binary collision, the short-width transfer gives a nontorsion unit $\alpha$ of degree $d<a$ with the same binary equalities, reducing to $x$ at a prime ideal. Its measure $M$ is at most $\sqrt a$, since it divides a signed polynomial of degree below $a$. With no collision the rate is $\log2$. If there are at most $b+1$ conjugate classes modulo roots of unity, their class products give a nontorsion unit of degree at most $b+1$ and the same measure. Bounded-degree finiteness then gives a uniform lower bound for $M>1$, and the native rate bound $(1-M^{-2})/2$ applies. [Short-width transfer, class products and rate estimates](how-many-minimal-linear-dependencies-among-powers-have-a-fixed-number-of-terms.md#many-distinct-modular-patterns-give-a-positive-subset-sum-exponent)

Otherwise the rational subspace bound gives $b+2$ affinely independent native powers among the visits. In the prime field their images belong to one progression of rank at most $b$ with side lengths of product at most $f(K)p^{B/a}$. Subtract the coordinates of the first visit from those of the other $b+1$ visits. The resulting integer columns in dimension at most $b$ have a nonzero dependence. On a minimal dependent subset, the signed maximal minors of an independent row selection give coefficients bounded by $b!\prod_i L_i$ since entries in row $i$ have magnitude less than $L_i$. A zero column gives the same conclusion directly. Restoring the anchor gives a nonzero affine relation on the reduced sites with coefficients at most $(b+1)! f(K)p^{B/a}$.

The same combination at the native sites is nonzero by affine independence. Its norm is divisible by $p$ and has absolute value at most $(C_K p^{B/a})^d M^{a-1}$. If $d<a/(2B)$ this is at most $p^{1/2+o(1)}$, an impossibility. Thus $d\ge a/(2B)$, and binary sums on the first $d$ powers are distinct both natively and by the transfer at $x$. This supplies the positive rate $(\log2)/(2B)$ in this case. Taking the minimum of the three lower rates proves the claim.
