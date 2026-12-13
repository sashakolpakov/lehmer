# A fixed distance in the four-letter Hamming graph detects prime-field subset-sum growth

Group the bits of a word into pairs, using $00,01,10,11$ as four letters. Join two words when they differ in exactly $\lfloor 2K/3\rfloor$ of their $K$ letters. At the original prime and multiplier, exponential growth of ordinary subset sums is equivalent to exponentially few edges having endpoints with the same sum. Inequality (7) gives explicit constants. The final section isolates the integral factors that can make the edge count large.

## A bound for arbitrary block lengths

Let $x$ be nonzero in an odd prime field. Split the first $Kb$ binary digits on the powers of $x$ into $K$ consecutive blocks of width $b\ge1$. Write $\rho$ for the probability that two independent full words have the same sum. Independently generate two fair words within one block, subtract their sums, and condition the result to be nonzero. Denote this conditional difference by $D$. For $1\le j\le K$, choose a uniform $j$-subset $J$ of the block positions and independent copies $D_i$ of $D$. Define the actual cancellation probability

```math
 B_j=\Pr\left(\sum_{i\in J} x^{bi} D_i=0\right),\qquad 0\le i\lt K.
```

For **every prescribed even** $2\le j\le K$ one has

```math
 \rho\le B_j+\left(e^5 j/K\right)^{j/2}.                         \tag{1}
```

The error is independent of the prime, the multiplier, and the internal collisions in each block. For $b=1$ the test is particularly simple. Choose exactly $j$ distinct exponents, give each an independent fair sign, and count zero sums. No inactive digit on these $j$ sites is allowed. A final incomplete block can be retained in the full word because convolving by its endpoint law can only decrease collision probability.

## The distance spectrum of the binary cube

For a sign vector of length $K$ with $l$ negative entries, denote its mean product on a uniform $j$-subset by $k_j(l)$. These are the eigenvalues of the normalized distance-$`j`$ graph of the binary cube, obtained by evaluating its averaging operator on the sign characters. Write $t=K-2l$. Then

```math
 {K\choose j}k_j(l)=[z^j](1+z)^{K-l}(1-z)^l.
```

The corresponding monic polynomial $P_j(t)=j!{K\choose j}k_j(l)$ satisfies $P_0=1$, $P_1=t$, and

```math
 P_j=tP_{j-1}-(j-1)(K-j+2)P_{j-2}.
```

This follows by differentiating the generating polynomial. It is also the characteristic-polynomial recurrence for the real symmetric tridiagonal matrix of size $j$ with zero diagonal and off-diagonal entries $\sqrt{h(K-h+1)}$, $1\le h<j$. Every eigenvalue has modulus at most $2\sqrt{jK}$ by the maximum absolute row sum. For even $j$ the sign of the monic polynomial is positive beyond either extreme root. Any negative $k_j(l)$ therefore has $|t|\le2\sqrt{jK}$.

For such $t$ pair the opposite factors in the generating polynomial. On the circle of radius $q=\sqrt{j/K}$ the modulus is at most

```math
 (1+q^2)^{(K-|t|)/2}(1+q)^{|t|}
 \le \exp(Kq^2/2+|t|q)\le e^{5j/2}.
```

Cauchy's coefficient estimate and $\binom Kj\ge(K/j)^j$ give $|k_j(l)|\le(e^5j/K)^{j/2}$ wherever the eigenvalue is negative.

## Passing the spectrum through a block with internal collisions

Let $F(h)$ be the squared modulus of the characteristic function of the fair one-block sum and $\pi=\mathbb E_h F(h)$ its collision probability, with uniform $h$ in the field. We have $0<\pi\le1/2$ because conditioning on every bit except the first bounds every atom by $1/2$. The nonzero-conditioned difference has real characteristic function $v(h)=(F(h)-\pi)/(1-\pi)$. Conditional on $h$, draw independent signs $s_i$ with means $v(x^{bi}h)$. The mean of $`k_j(\#\{i:s_i=-1\})`$ over these signs and $h$ equals $B_j$ by character orthogonality. Moreover

```math
 \Pr(s_i=1\mid h)=\tfrac12(1+v(x^{bi}h))\ge F(x^{bi}h).
```

The inequality follows from $\pi\le1/2$ and $F\le1$. Hence the event that all signs are positive has probability at least $\mathbb E_h\prod_i F(x^{bi}h)=\rho$. On this event $k_j=1$. The lower bound for its negative values everywhere else gives (1). In particular, $j$ is specified before observing any returns.

## Choosing the number of active blocks

Write $E=-\ln\rho$. If $E=o(K)$, set $L=\ln(K/(E+1))$. For any fixed $\eta>0$, let $j$ be the smallest even integer at least $(2+\eta)(E+1)/L$ and at least two. Then for all sufficiently large $K$,

```math
                         B_j\ge\rho/2.                               \tag{2}
```

Indeed $j=o(K)$ and $\frac j2[\ln(K/j)-5]\ge E+\ln2$ eventually. To check rounding, put $T=(2+\eta)(E+1)/L$. If $T\ge2$, monotonicity of $s\ln(K/(e^5s))$ for $s=o(K)$ lets us evaluate at $T$, where $\ln(K/T)=L+\ln L-\ln(2+\eta)$. If $T<2$, evaluate at two using $E+1<2L/(2+\eta)$ and $L\le\ln K$. The same argument applies to any prescribed larger even $j$ as long as the displayed error in (1) is at most $\rho/2$.

In particular, at the original prime and width $n=\lfloor\log_2 p\rfloor+1$, let $A=|S_n(x)|$. With unit blocks, $\rho\ge1/A$. A hypothetical sequence with $\ln A=o(n)$ must have at least $1/(2A)$ of its signed subsets closing **at each** even size for which $j\ln(n/(e^5 j))\ge2\ln(2A)$. The factor $\ln(n/(\ln A+1))$ in (2) permits considerably fewer active sites than $\ln A$ when the growth exponent tends to zero. For unit blocks an earlier estimate already prescribes the exact sizes of both signs in a balanced relation. Formula (1) permits arbitrary block widths and conditions on the endpoint difference inside each selected block. [Equal sums on every prescribed disjoint sparse layer](../2026-12-09/equal-sums-on-every-prescribed-disjoint-sparse-layer.md)

There is a converse at fixed positive densities. For $b=1$, choose a largest dissociated set of positions $R$ of size $d$, meaning that all its binary sums are distinct. Conditional on $J$ and the signs off $R$, at most one signing on $J\cap R$ works, since doubling is injective. Consequently

```math
 B_j\le\mathbb E_J 2^{-|J\cap R|}\le(1-d/(2K))^j.
```

The last bound is the elementary symmetric mean inequality applied to $d$ entries equal to $1/2$ and $K-d$ equal to one. Lexicographically first representatives of the $A$ sums can shatter only dissociated sets. Otherwise the later of two equal-sum assignments could be replaced by the earlier one while keeping the other coordinates fixed. The binary shattering bound gives $A\le\sum_{i\le d}\binom Ki$, so exponential support forces $d\ge cK$ for some $c>0$. Thus at any fixed $0<\gamma<1/2$, using the sharpened spectral bound below, exponential support at the original mark is equivalent, up to changing the exponent, to exponential decay of $B_j$ at the single even size nearest to $\gamma K$. All comparisons are pointwise in $p,x$. The uniform upper bound on this explicit signed-return count at the required large-order marks remains open. [Binary shattering bound](../../solved-conjectures/research/lehmer-mahler-measure/one-positive-abel-trace-at-three-quarters-detects-slow-binary-subset-sums.md#an-upper-bound-from-dissociated-positions)

## How close the prescribed size can come to half of the blocks

Let $u=j/K<1/2$ with $j$ even. Pairing opposite factors on the circle of radius $q=j/(K-j)$ gives a second bound on every negative eigenvalue,

```math
 |k_j(l)|\le(K+1)[1-2u(1-u)]^{[K/2-\sqrt{j(K-j+1)}]_+},             \tag{5}
```

where $[z]_+=\max(z,0)$. Indeed the largest Jacobi off-diagonal is at most $\sqrt{j(K-j+1)}$ in this range, so at a negative eigenvalue the smaller of $l,K-l$ is at least the exponent in (5). Pairing that many opposite factors saves $(1+q^2)/(1+q)^2=1-2u(1-u)$ for each pair. At radius $q$ the $`j`$th binomial term is a mode, hence $\binom Kj q^j\ge(1+q)^K/(K+1)$. This proves (5). For $u\to\gamma\in(0,1/2)$ the exponent divided by $K$ tends to $1/2-\sqrt{\gamma(1-\gamma)}>0$. The error in (1) may thus be replaced by $e^{-c_\gamma K}$ at every such density.

For $1/4\le j/K<1/2$, write $s=K/2-j$. Rationalizing the exponent gives $K/2-\sqrt{j(K-j+1)}=(s^2-j)/(K/2+\sqrt{j(K-j+1)})$. When $s^2\ge K$ it is at least $s^2/(2K)$. Since $1-2u(1-u)\le5/8$ on this interval, taking $s^2\ge 2K(E+\ln(2K+2))/\ln(8/5)$ gives $B_j\ge\rho/2$. This reaches within $O(\sqrt{K(E+\ln K)})$ of half the blocks when $E=o(K)$. At precisely half, $4\mid K$ gives $k_{K/2}(2)=-1/(K-1)$ by counting the signs of a random subset at two marked sites. Thus the unweighted distance graph itself loses the exponential bound there.

## Retaining the internal collision rate when block width grows

Write $a=(1-\pi)/\pi\ge1$ and $D_r=\sum_{i=0}^r\binom Ki a^i$, for $1\le r\le K$. Then

```math
 \rho\le D_r^{-1}+(1-D_r^{-1})\max_{1\le j\le\min(2r,K)}B_j.      \tag{3}
```

In particular if $D_r\ge2/\rho$, some $j\le2r$ has $B_j\ge\rho/2$. This retains the internal collision rate even when $K\ll-\ln\rho$. For example, if $-\ln\pi\ge cb$ and $b\to\infty$, take $r=\lceil(E+\ln2)/\ln a\rceil$ whenever $r\le K$ and $a>1$. At most $O_c(E/b+1)$ blocks then have to participate, occupying at most $O_c(E+b)$ sites. A fixed choice of $j$ in (1) and the flexible choice in (3) give different tradeoffs.

Conditional on the same uniform $h$, draw independent flags $Z_i$ with success probabilities $F(x^{bi}h)$. Set $U_i=Z_i/\pi-1$, whose two values are $a,-1$. For any block set $J$ the mean of $\prod_{i\in J}U_i$ is $a^{|J|}\beta_J$, where $\beta_J$ is the nonzero-conditioned return on that particular mask and $\beta_\varnothing=1$. This follows because the conditional mean is $a v(x^{bi}h)$. Let $P=\sum_{|I|\le r}\prod_{i\in I}U_i$. On the all-success event, of probability exactly $\rho$, its value is $D_r$. Hence $\rho\le\mathbb E P^2/D_r^2$. Use $U_i^2=a+(a-1)U_i$ to expand. The constant coefficient is $D_r$, coming precisely from equal index sets in the two factors. All coefficients are nonnegative and symmetric in the indices. Evaluating the expansion at the all-success vector gives $D_r^2$. Dividing by this value and taking expectations gives a convex combination of $B_j$ for $0\le j\le\min(2r,K)$, putting mass $1/D_r$ at $j=0$. This proves (3).

There is a bound in the other direction for **every individual mask**. Write $n=Kb$ and let $d$ be the largest number of dissociated power sites in the full list. Then for every $b\ge1$ and every $J$,

```math
               \beta_J\le (4/5)^{d b|J|/(2n-1)}.                     \tag{4}
```

To see this, translate a fixed dissociated exponent set by shifts from $-(n-1)$ to $n-1$ and intersect with the $b|J|$ sites of the mask. Some translate meets them in at least $d b|J|/(2n-1)$ sites by double counting. The intersection remains dissociated because translation multiplies every value by the same nonzero field element. Denote the numbers selected in each block by $k_i$.

For $b=1$ simply condition on every sign outside the dissociated sites as above. For $b\ge2$ the first two bits give $\pi\le3/8$ at an odd prime. Their four outputs are either all distinct or have multiplicities $1,2,1$. Additional bits can only decrease the collision probability. Also $\pi\le2^{-k_i}$ by conditioning on the other bits and using dissociation. On $0\le F\le1$ the line segment joining the two endpoint values of $|F-\pi|$ bounds this convex function from above. It gives

```math
 |v|\le\frac{\pi+(1-2\pi)F}{1-\pi}.
```

In each block, $F$ is bounded by the product of the squared cosines from just its selected sites. In the expansion of the resulting product of the linear upper bounds, the joint phase average of any such subset of squared cosines is $2^{-s}$ for $s$ selected sites, by dissociation and character orthogonality. The integrated bound factors over the blocks into terms $[\pi+(1-2\pi)2^{-k_i}]/(1-\pi)$. For $k_i=0$ it is one. For $k_i=1$ it is at most $4/5$. For $k_i\ge2$ it increases with $\pi$ and at $\pi=2^{-k_i}$ equals $2^{1-k_i}\le(4/5)^{k_i}$. This proves (4). Thus exponential growth forces decay at a rate proportional to the number of occupied sites on every mask, including wide blocks. The unresolved direction is proving the decay at the eligible multipliers from their arithmetic.

## Odd and even sizes through the block's natural activation rate

For $b\ge2$ the internal collision rate allows a stronger choice of graph weights. Write $u=\pi/(1-\pi)\le3/5$, $c=j/K$, and $m=1-(1+u)c$. For every integer $j\ge1$ with $c<1-\pi$, we have $m>0$ and

```math
             B_j\ge\rho-[1-(1-u)c]^{Km^2/6}.                         \tag{6}
```

Hence one may prescribe either parity and any fixed density bounded away from zero and from $1-\pi$ on its lower side, with an exponentially small additive error in $K$. For example every $b\ge2$ admits any fixed density below $5/8$. For distinct two-bit sums the threshold improves to $3/4$.

To prove this, conditional on a frequency use independent variables taking the value $1$ with probability $F(x^{bi}h)$ and $-u$ otherwise. Their means are exactly the nonzero-conditioned characteristic functions. The all-positive event has probability $\rho$. If $l$ of their signs are negative, the conditional average product over all $j$-subsets is $k(l)=\mathbb E(-u)^{|J\cap L|}$ for a fixed $l$-set $L$. Its average over the variables and the frequency is $B_j$. By intersection symmetry $k(l)$ also averages products of $l$ entries drawn without replacement from a population containing $j$ copies of $-u$ and $K-j$ ones. The population sum is $Km$, and each entry $v$ satisfies $v^2=(1-u)v+u$. Extending an $l$-subset by one site therefore gives

```math
 (K-l)k(l+1)=[Km-(1-u)l]k(l)-ul k(l-1),
 \qquad k(0)=1,\quad k(1)=m.
```

As long as $1\le l\le Km^2/6$, induction gives $k(l+1)\ge(m/2)k(l)>0$. Indeed substituting $k(l-1)\le(2/m)k(l)$ costs at most $l(1-u+2u/m)\le Km/2$. Every negative value thus has $l>Km^2/6$. The normalized elementary symmetric mean of the absolute population entries bounds $|k(l)|$ and is at most $[1-(1-u)c]^l$. Averaging the all-positive event and bounding all negative contributions proves (6). At the threshold $c=1-\pi$ when it is attained exactly, the population has mean zero and mean square $u$. Thus $k(2)=-u/(K-1)$. Above the threshold $k(1)=m<0$. These eigenvalues identify the endpoint of the uniform exponential lower estimate for this graph.

## A fixed combinatorial test at the original prime

Take $n=\lfloor\log_2p\rfloor+1$, $K=\lfloor n/2\rfloor$, $x\ne0,1,-1$ and $j=\lfloor2K/3\rfloor$. Choose exactly $j$ distinct pairs of positions from $(0,1),(2,3),\ldots,(2K-2,2K-1)$. Independently in each selected pair, do the following.

- With probability $2/3$, choose one of the two positions uniformly and give it a fair sign.
- With probability $1/3$, give both positions independent fair signs.

Write $P(T)$ for the resulting signed polynomial and let $B=\Pr(P(x)=0)$. This sampling rule is independent of $x$ and of $p$. It is precisely the two-bit difference conditioned to be nonzero, since the four subset sums of $1,x$ are distinct. Here $\pi=1/4$ and $u=1/3$, giving the explicit estimate for $3\mid K$,

```math
             \frac1{|S_n(x)|}\le B+(5/9)^{K/486}.                    \tag{7}
```

For every $K\ge6$, without the divisibility restriction, the same estimate holds with $(2/3)^{K/486}$ since $1/2\le j/K\le2/3$. An odd final site can only increase the support. Cauchy–Schwarz on the $2K$ sites gives the first inequality. Conversely, if $|S_n(x)|\ge e^{\delta n}$ then the $2K$ sites account for at least half the full support. Their dissociated rank is at least $c_\delta K$ for sufficiently large $K$ by the shattering argument. Bound (4) now gives $B\le e^{-c'_\delta K}$. This proves pointwise exponential equivalence for this particular polynomial law, including all the large-order marks in the finite-field formulation. [Finite-field formulation, Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3)

There is a direct graph interpretation. View the two-bit letters as elements of the additive group $\mathbb F_2^2$. A uniform directed edge in its distance-$`j`$ Hamming graph starts with a uniform word and replaces its letters on a uniform $j$-subset by independent, uniformly chosen different letters. The integer digit differences along that edge have exactly the stated polynomial law. Color each word by its ordinary endpoint in $\mathbb F_p$. Then $B$ is the fraction of edges whose endpoints have the same color. The eigenvalue on a character nontrivial at $l$ letters is $k(l)$ from (6) with $u=1/3$, since averaging a nontrivial character over the three nonzero letters gives $-1/3$. The squared norms of the constant projections of the color indicators sum to $\rho$. This yields $B\ge\rho+(1-\rho)\min_l k(l)$ directly from the adjacency operator. The prime enters through the coloring.

Every sampled polynomial is formally nonzero with degree at most $2K-1$. Consequently $`\sum_{x\in\mathbb F_p^\times\setminus\{1,-1\}} B(x)\le2K-1`$ at every prime. For any $s>0$ at most $(2K-1)e^{sK}$ of those multipliers can have $B(x)\ge e^{-sK}$. To prove the conjecture one must bound the number of primes admitting even one eligible multiplier with a large return probability. This average over multipliers allows such a multiplier at every prime.

## Which integral factors can account for the edges of a single color

Modulo two, the random polynomial on the selected pairs has an especially simple law. Its $K$ coefficient pairs form the uniform sphere of radius $j$ in $(\mathbb F_2^2)^K$, since the three nonzero pairs each have probability $1/3$ on an active site. Let $f\in\mathbb F_2[T]$ be monic of degree $1\le d\le2K$ with $f(0)=1$. Write $h=\lfloor d/2\rfloor$, $e=d-2h$, $s=\lfloor K/\lceil d/2\rceil\rfloor$ and $t=1-2j/(3K)$. For **every residue** $z$ in the quotient by $f$,

```math
 \left|2^d\Pr(P\bmod (2,f)=z)-1\right|
 \le (1+3t^s)^h(1+t^s)^e-1.                                        \tag{8}
```

The polynomial may be reducible or have repeated roots. For a linear functional $\lambda$ on the quotient, let $l$ be the number of pairs of powers with at least one nonzero reading by $\lambda$. The characteristic function on this character equals the Hamming eigenvalue $k(l)$. Its absolute value is at most $t^l$ by the elementary symmetric mean estimate in the proof of (6). In each of $s$ disjoint windows of $\lceil d/2\rceil$ pairs, the first $d$ powers form a basis because multiplication by $T$ is invertible. Thus for uniform $\lambda$ its first $d$ readings within each such window are independent fair bits. Count the pairs detected by these readings, including a final single bit when $e=1$, and call this count $l_v$ in window $v$. Since $l\ge\sum_v l_v$, Hölder gives

```math
 \mathbb E_\lambda t^l\le \prod_v(\mathbb E_\lambda t^{s l_v})^{1/s}
 =2^{-d}(1+3t^s)^h(1+t^s)^e .
```

The zero functional contributes one to the unnormalized sum. Removing it and applying Fourier inversion proves (8). In particular for fixed $j/K$ bounded below, $d\ln(2d)=o(K)$ gives relative error $o(1)$ uniformly in the residue. At every degree the $s=1$ upper bound still gives exponential decay in $d$.

This also gives a dyadic estimate for primes where the modular count has no frequent integral factor. Fix the common width on a dyad $X=2^a\le p<2X$ and write $n=a+1$. For each monic irreducible integral factor $Q$ of a possible $P$ write $a_Q=\Pr(Q\mid P)$. For a nonzero field element $x$ let $a(x)$ be the largest $a_Q$ among factors with $Q(x)=0\bmod p$, taking zero when the set is empty. The averaged resultant argument gives

```math
 \sum_{X\le p<2X}\ \sum_{x\ne0,1,-1} B(x)(B(x)-a(x))
                   \le 3n\ln(2n)/\ln X.                              \tag{9}
```

Indeed for any pair of draws the monic squarefree part $D$ of their product has degree below $2n$ and Mahler measure at most $n$ by the coefficient Euclidean norm bound. Every pair $(p,x)$ where two different integral factors meet at $x$ costs a factor $p^2$ in its nonzero discriminant, counted separately for distinct common roots through the rank of the resultant matrix modulo $p$. The Vandermonde bound $|\mathrm{disc}(D)|\le (\deg D)^{\deg D}M(D)^{2\deg D-2}$ gives the displayed budget. At a mark, assign a vanishing polynomial to one of its factors through $x$ by a fixed rule. The label probabilities sum to $B(x)$ and each is at most $a(x)$. Two independent draws vanish with different labels with probability at least $B(x)(B(x)-a(x))$. Averaging proves (9). The distribution used here is supported entirely on nonzero signed polynomials. [Averaged resultant argument](../../solved-conjectures/research/lehmer-mahler-measure/an-averaged-resultant-bound-for-full-length-prime-field-collisions.md)

It follows that among marks with $B(x)\ge\tau$, at most $3n\ln(2n)/(\eta\tau^2\ln X)$ lack a single factor accounting for at least $(1-\eta)B(x)$, for $0<\eta<1$. Outside this many prime–multiplier pairs, a maximizing $Q$ has constant coefficient $\pm1$ since removing initial powers of $T$ from a draw leaves constant and leading coefficients of modulus one. Reduction of $Q$ modulo two preserves degree and makes the constant term one. Estimate (8) at zero now gives the explicit degree bound

```math
 d\ln2\le\ln\frac1{(1-\eta)B(x)}+\lfloor d/2\rfloor\ln(1+3t^s)
                 +(d\bmod 2)\ln(1+t^s).                              \tag{10}
```

For fixed $\eta$ and $j=\lfloor2K/3\rfloor$, along any such marks with $-\ln B(x)=o(K)$, first use $s\ge1$ and $t\le2/3$ to get $d=O(1-\ln B(x))=o(K)$. Then $s\to\infty$, so the correction in (10) is $o(d)$. More explicitly, putting $L=\log_2(1/((1-\eta)B(x)))$, the first bound gives $d=O(1+L)$ and substitution back in (10) gives $d\le L+O((1+L)\exp[-cK/(1+L)])$ for an absolute $c>0$. Thus even the additive error vanishes when $L\ln(2+L)=o(K)$. Thus the count in one prescribed distance graph identifies a factor of controlled degree outside an explicit exceptional set. The required exponential upper bound on the cancellation probability at large-order multipliers remains open. The degree bound still permits factors of growing degree.
