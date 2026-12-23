# Overlaps of the changed rows at the threshold

Consider the [one-distance test](exact-distances-in-rows-of-an-individual-binary-word.md#a-test-without-a-random-mask) near the [upper limit on the full collision cost](encoding-low-cost-row-masks-at-every-prime.md#consequences-for-an-individual-word). We find many shifts at which a typical successful set of changes has **four times** the intersection size of an ordinary random set. The shifts can be obtained from the unmasked prefixes alone. We also describe the alternative in which every fixed fraction of the prefix already carries the entire collision cost.

## Statement

At an $n$-bit prime take $x$ of order at least $n$, $N=qL\in[n/2,n]$, $L\to\infty$, $q\ge16$. Use the rows $a+q[0,L)$, $`0\le a<q`$. Write $u(m)$ for the negative log probability that two independent fair binary sums of the first $m$ powers agree. Suppose

~~~math
                      u(N)/q\longrightarrow\ln2 .
~~~

Fix any center and target with more than $2^{Lj}$ words giving the target at distance exactly $j=\lfloor q/8\rfloor$ rows from the center. Sample one of those words uniformly and let $A$ be its changed rows. Work on the circle $\mathbb Z/q$ of row offsets.

Suppose that for some fixed $\eta\in(0,1)$ and $\epsilon>0$,

~~~math
                    u(N)-u(\lfloor\eta N\rfloor)\ge\epsilon q.        \tag{1}
~~~

There is a probability law $w$ on shifts, depending only on the prime, multiplier, rectangle and $\eta$, with $`\max_l w(l)\ll_{\eta,\epsilon}1/\ln L`$. Draw $l$ independently from this law. Then

~~~math
                    \boxed{\displaystyle
             \frac{|A\cap(A+l)|}j\longrightarrow\frac12}             \tag{2}
~~~

in probability. In fact, for each fixed positive integer $k$ and each binary pattern $a$ of length $k$, the fraction of $i\in\mathbb Z/q$ with this pattern in $`\mathbf1_A`$ at $i,i+l,\ldots,i+(k-1)l$ tends in probability to

~~~math
                     \tfrac34\mathbf1_{a=0}+\tfrac14\,2^{-k}.         \tag{3}
~~~

The assertions are uniform in the choice of center and target. For a uniform $j$-set the ratio in (2) tends to $1/8$, as follows by sampling without replacement and computing the second moment. In (3) the same distribution on shifts works for every fixed pattern length. For any fixed finite collection of patterns and any fixed tolerance, there are $`\gg_{\eta,\epsilon}\ln L`$ shifts each giving all the indicated estimates with probability $1-o(1)$ over the successful words, by averaging.

If no fixed $\eta,\epsilon$ give (1) even along a subsequence, then $u(\lfloor\eta N\rfloor)=u(N)+o(q)$ for every fixed $\eta>0$ below one. In particular $LH\to0$ for the unit supplied by the [exact lift](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) at the original width, as proved below. The last section gives an explicit law when $LH\to\ln2$ and, in this same regime, short shifts when one conjugate contributes a positive fraction of $H$.

## The sets containing the changes

Use the notation and [lattice properties](encoding-low-cost-row-masks-at-every-prime.md#the-lattice-comparison)

~~~math
 C_t(I)=\min_{M\subseteq\Lambda_I}
           \{\ln\det M+t(|I|-\mathop{\mathrm{rank}}M)\},
 \qquad
 \Lambda_I=\left\{z\in\mathbb Z^I:\sum_{i\in I}z_i x^i=0\bmod p\right\}.
~~~

The chosen minimizer $`M_t(I)`$ has largest rank at ties. Write $`C_t(m)`$ for the initial interval, $I(B)$ for the union of the rows of $B$. Use the parameters

~~~math
   b=(\ln L)^{-1/8},\qquad
   \delta=(\ln\ln L)^{-1/8},\qquad t=\delta^{-1/2}/L .
~~~

Here $t$ is a lattice threshold. The [transfer at a violating input](encoding-low-cost-row-masks-at-every-prime.md#the-transfer-at-a-violating-input) gives a nontorsion unit of degree $d\ll q/\ln L$, so $q\to\infty$.

For every fixed $c>0$ we have uniformly for $cN\le m\le N$

~~~math
                          C_t(m)=u(m)+o(q).                          \tag{4}
~~~

Indeed $`C_t(m)\le(1+o(1))u(m)=O(q)`$ by the Fourier bound there. Every minimizer on a prefix of length at least $cN/3$ is nonzero for large $L$, since $tN/q\to\infty$. By the [two shift embeddings](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) such a minimizer uses both ends. Translating a half-length minimizer inside the $m$ sites gives activity at every coordinate. Thus the codimension at $t$ is $O(q/\ln L)$ by [the active coordinate bound (5)](encoding-low-cost-row-masks-at-every-prime.md#the-lattice-comparison). Using the same lattice at threshold $\ln2$ gives $`u(m)\le C_{\ln2}(m)\le C_t(m)+O(q/\ln L)`$.

With probability tending to one there is a set $B\supseteq A$ from a fixed family of $\exp(o(q))$ sets satisfying

~~~math
             |B|=2j+o(q),\qquad C_t(I(B))\le |B|\ln2+o(q).           \tag{5}
~~~

Here and below errors for the retained sets can be taken uniform, decreasing the speed of convergence as needed. To see this, the probability of a specific changed set $A$ is bounded by the largest atom on $I(A)$, since there are at most $2^{Lj}$ times that atom many successful words with that changed set. Hence we may discard the sets with $`C_b(I(A))>10q`$ at exponentially small probability. For the rest use the [encoding (10)–(11)](encoding-low-cost-row-masks-at-every-prime.md#describing-all-the-low-cost-masks). It supplies $B\supseteq A$ from the asserted family with

~~~math
 C_b(I(A))\ge |B|\ln2-o(q),\qquad C_t(I(B))\le C_b(I(A))+o(q).
~~~

Indeed the encoded witnesses there omit only $O(\delta N)$ sites of $I(B)$, which can be restored at cost $O(t\delta N)=o(q)$ after decreasing the threshold to $t$. Assign a single $B$ to each $A$. Since the probability of $A$ is at most $`\exp(-(1-o(1))C_b(I(A)))`$, counting at most $`2^{|B|}`$ masks for each $B$ shows that $`C_b(I(A))\le |B|\ln2+o(q)`$ except on a vanishing fraction. Replacing $`2^{|B|}`$ by $`\binom{|B|}j`$ rules out $`||B|-2j|\ge\epsilon' q`$ for every fixed $\epsilon'>0$ by binomial concentration. This proves (5).

In fact for these $B$, with $`\rho=|B|/q`$, we have

~~~math
             C_a(I(B))=\rho C_a(N)+o(q)\qquad (0\le a\le t).         \tag{6}
~~~

The successive increments of $`C_a`$ on prefixes are nonincreasing in the site index by submodularity and translation, and lie in $[0,a]$. Their sum on $I(B)$ differs from $`\rho C_a(N)`$ by at most $qa$, by bounding the variation within each block of $q$ sites and telescoping. This gives the lower bound by submodularity. For the other direction let $`k_s(I)`$ denote codimension of $`M_s(I)`$. For each shift $`0\le j'<q`$, nesting of minimizing spans gives

~~~math
       k_s(I(B))\ge\sum_{i\in I(B)+j'} P_{ii},
~~~

where $P$ projects off the minimizing span of the first $N+q$ sites at $s$. Indeed the projection on the shifted mask has rank at most its own codimension and trace at most that rank. Each site of $[q,N)$ occurs $`|B|`$ times in the shifts. Averaging gives $`k_s(I(B))\ge\rho(k_s(N+q)-2q)`$. Integrate from $a$ to $t$, using the codimensions as right derivatives, $`C_t(N+q)\ge C_t(N)`$ and $`C_a(N+q)\le C_a(N)+qa`$. This proves (6) by (4)–(5).

## A prediction vector at each position

Fix $\eta$ as in (1) and put $`m_0=q\lceil\eta L\rceil`$. Let

~~~math
         \Delta_i=C_t(i+1)-C_t(i),\qquad V_i=\mathop{\mathrm{span}}M_t(i).
~~~

Call $i$ regular if $`\dim V_{i+1}-\dim V_i=1`$. After $\eta N/2$ every rank gain is at least one and there are $O(q/\ln L)$ irregular indices by (4) and the two shift embeddings. For each such late $i$ let $`v_i`$ be the shortest real vector of $`V_{i+1}`$ with coefficient one at $i$. Reverse the coordinates so the leading coordinate is numbered zero, and extend by zeros in $`\ell^2(\mathbb Z_{\ge0})`$. Write $`w_i=v_i-e_0`$. At a regular index,

~~~math
                   \|v_i\|^2=e^{2\Delta_i}.                         \tag{7}
~~~

In fact restriction of $`M_t(i+1)`$ to the last coordinate has image $\mathbb Z$ since the orthogonal quotient length is at most $`e^t<2`$. Its kernel is $`M_t(i)`$ by rank, nesting and primitivity in the relation lattice. The determinant ratio is therefore the length of $`v_i`$.

For $j'\ge i$, a shift of the earlier span embeds into the later one, keeping the leading coordinate in the reversed order. Orthogonality gives

~~~math
             \|w_i-w_{j'}\|^2=\|v_i\|^2-\|v_{j'}\|^2.
~~~

As $`\Delta_i\le C_t(N)/(i+1)`$, choosing a regular index between $\eta N/2$ and $`m_0`$ shows $`\|w_i\|^2\ll_\eta 1/L`$ throughout $`[m_0,N)`$.

The following spread estimate is useful. Uniformly for $`i\ge m_0`$, $`i<N`$, and any residue $a$,

~~~math
      \sum_{l\equiv a\bmod q}|(w_i)_l|^2
                  \ll \frac{\|w_i\|^2}{\ln L}.                      \tag{8}
~~~

Indeed in the original coordinate order the tail $`w_i`$ on the preceding $i$ sites is orthogonal to $`V_i`$. Put $`P_i`$ equal to the projection off $`V_i`$. At each coordinate $j'$ its squared value is at most $`\|w_i\|^2(P_i)_{j'j'}`$. For $`q\le j'<i-q`$,

~~~math
       (P_i)_{j'j'}\le \frac1q\sum_{a'=0}^{q-1}
                              (P_{i-q})_{j'-a',j'-a'} .
~~~

This follows by embedding the shorter span with each of the $q$ shifts and taking the squared distance of a coordinate vector. The intervals in this average are disjoint when $j'$ runs over one residue class. The sum is at most the shorter codimension divided by $q$, hence $O(1/\ln L)$. At the two ends at most two terms remain, each at most $2t$ by activity. Reversing the coordinates preserves residue classes up to relabeling, proving (8).

## Paying for the missing coordinates

For every $B$ as in (5) let $T=I(B)$. By the increment argument of (6),

~~~math
  0\le \sum_{i\in T}
       \left(C_t(T\cap[0,i+1))-C_t(T\cap[0,i))-\Delta_i\right)=o(q).   \tag{9}
~~~

Each summand is nonnegative. Call a site of $T$ regular for $T$ when the corresponding rank gain of its minimizing lattices is one. Among sites of $T$ after $`m_0`$ the number of exceptions is $`O_\eta(q/t)`$. Indeed a rank gain of zero costs $t$ by nesting and primitivity. Since $`\Delta_i\ll_\eta1/L=o(t)`$, (9) permits only $o(q/t)$ such sites. The number of gains above one is at most this number plus the initial codimension on $`T\cap[0,m_0)`$, at most $`C_t(N)/t`$.

At a regular sparse site the new coordinate must occur. Otherwise removing that unused coordinate gives a lattice at the preceding minimum (or below it) with rank exceeding the largest minimizing rank. The rank-one quotient then gives integer image $\mathbb Z$ as in (7). At a site regular for both lists the sparse increment equals the log length of its own shortest unit-leading vector, as in (7). That vector is in $`V_{i+1}`$ and vanishes at the missing sites. Its squared length exceeds the full squared length by at least

~~~math
                \sum_{l\ge1:\ i-l\notin T}|(w_i)_l|^2 .
~~~

This is Pythagoras for the real affine space with leading coefficient one. Both squared lengths are at most $e^{2t}$. Thus (9) bounds the sum of these missing squared coefficients by $o(q)$. The exceptional indices of both kinds together contribute at most $`O_\eta(q/(Lt))=o(q)`$, by the bound on $`\|w_i\|^2`$.

For $`m_0/q\le b'<L`$ freeze the vector throughout the corresponding block at $`w_{b'q}`$. The sum of squared changes over indices in all these blocks is at most $`q\|w_{m_0}\|^2=O_\eta(q/L)`$ by the nested distance identity. Using $`|u+v|^2\le2|u|^2+2|v|^2`$, the total missing squared coefficients stay $o(q)$ after this replacement. Define

~~~math
          W_l=\sum_{m_0/q\le b'\lt L}|(w_{b'q})_l|^2,\qquad
          W=\sum_{l\ge1}W_l .
~~~

The mass is bounded below. By monotonicity of the norms and (7),

~~~math
    qW\ge\sum_{i=m_0}^{N-1}\|w_i\|^2
         \ge 2(C_t(N)-C_t(m_0))-o(q)\ge2\epsilon q-o(q).
~~~

The omitted irregular increments are each at most $t$. The last step uses (4), (1), and $`|m_0-\lfloor\eta N\rfloor|\le q`$.

Take $w$ to be the probability $`W_l/W`$ reduced modulo $q$. Estimate (8) gives its maximum atom. If $a\in B$ and $a-l\bmod q\notin B$, the corresponding predecessor is missing in every block. Hence the preceding calculation proves

~~~math
              \mathbb E_{l\sim w}|B\triangle(B+l)|=o(q).             \tag{10}
~~~

The same law works for the entire family of retained sets.

## From the containing set to the changes

For a fixed $B$ consider a random subset obtained with independent fair bits on $B$ and zeros elsewhere. At a fixed length $k$, for every shift $l$ of order at least $k$, the number of occurrences of each pattern differs from its expectation by $o(q)$ except on a set of probability $e^{-\Omega(q)}$ for each fixed positive tolerance. Indeed a single bit changes the count by at most $k$, so the bounded differences inequality applies. The union over all $q$ shifts and $2^k$ patterns still has an exponential saving. These deviations apply to the actual changed sets as well. The probability of any one assigned mask in (5) is at most $`2^{-|B|}\exp(o(q))`$, and there are only $\exp(o(q))$ possible containing sets. First take fixed tolerances, then let them decrease sufficiently slowly.

The number of shifts of order below $k$ is bounded in terms of $k$, so their total probability tends to zero by (8). For the others the number of starts where the $k$ sites mix positions inside and outside $B$ is at most $`(k-1)|B\triangle(B+l)|`$. Thus by (10) all but $o(q)$ starts are homogeneous with probability tending to one. On starts inside $B$ each pattern has probability $2^{-k}$, and on starts outside $B$ only the zero pattern occurs. Since $`|B|/q\to1/4`$, this proves (3), and $k=2$ gives (2).

## A shift law from the expanding conjugates

There is an alternative to (1) when using the unit from the [exact lift (2)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md). It applies since $`C_{\ln\sqrt 2}(n)/n=O(1/L)`$ by the [transfer argument](encoding-low-cost-row-masks-at-every-prime.md#the-transfer-at-a-violating-input), the bound on codimension at $t$, and subadditivity. The same minimizing lattices occur at $x$ and the unit for all thresholds used below. In particular, at regular indices of (7) the unit-leading vector reversed back to polynomial order vanishes at all conjugates. Jensen, or the Blaschke factorization below, gives $`\Delta_i\ge H`$. Hence (1) holds whenever $\liminf LH>0$. Also $d\ll q/\ln L$ by the codimension bound on the full interval, and $LH\le\ln2+o(1)$ from the determinant bound at the full interval at threshold $t$ if $H\le t$, or by (7).

Suppose now $LH\to\ln2$. Form the [finite Blaschke product](random-partitions-of-the-same-binary-words.md#a-determinant-cost-at-the-missing-indices) $`\Phi(z)=\sum_{l\ge0}\phi_lz^l`$ with zeros at the reciprocals of conjugates outside the unit circle, $`\phi_0=e^{-H}`$. We can use the following explicit law for (2)–(3),

~~~math
                  w(l)=\frac{|\phi_l|^2}{1-e^{-2H}}
                     \qquad(l\ge1),
~~~

reduced modulo $q$. Indeed the [missing-index proof (5)](random-partitions-of-the-same-binary-words.md#a-determinant-cost-at-the-missing-indices) applies directly at $\alpha$. It charges each pivot at $i\in T$ at least $`H+b_i`$ where $`b_i=\tfrac18\sum_{l\ge1:\ i-l\notin T}|\phi_l|^2`$. Each nonpivot already pays $`t\ge H+b_i`$ since $`b_i\le H/4`$ and $Lt\to\infty$. Comparing this lower bound with (5) proves (10) for the explicit law.

To see that this law is diffuse, in the Hardy space of square-summable Taylor coefficients put $`K_\Phi=H^2\ominus\Phi H^2`$. The function $`f=(\Phi-\phi_0)/z`$ lies in $`K_\Phi`$, by orthogonality to every $\Phi z^j$ for $j\ge0$. The projection onto $`K_\Phi`$ has diagonal

~~~math
                  p_i=1-\sum_{l\le i}|\phi_l|^2
                     =\sum_{l>i}|\phi_l|^2 .
~~~

This follows by projecting onto the orthonormal list $\Phi z^j$. The diagonal is decreasing with sum at most $d$ by the argument principle. Each $`|\phi_l|^2\le(1-e^{-2H})p_{l-1}`$ by projecting the coordinate vector onto $`K_\Phi`$. Summing on each residue class and separating the first term gives $`\max_a w(a)\le1-e^{-2H}+d/q`$.

Finally retain $LH\to\ln2$ and suppose some conjugate contributes at least $cH$ to the log measure for fixed $c>0$. Then for some positive integer $m$ bounded in terms of $c$ alone, (10) also holds uniformly over **all** shifts in $m[0,CL]$ for every fixed $C$. To prove this, write $`a_k=q^{-1}\sum_{i\in B}e^{-2\pi\mathrm i ki/q}`$. By Parseval, (10) gives

~~~math
     \sum_k |a_k|^2\big(1-\Re\widehat w(k)\big)=o(1).
~~~

Except on a set with total squared Fourier mass $o(1)$, we may take $1-\Re\widehat w(k)=o(1)$ uniformly. For $\zeta=e^{2\pi\mathrm i k/q}$ this says $`\|\Phi(\zeta z)-\Phi(z)\|_2^2=o(H)`$. The same holds for every bounded power of $\zeta$ by telescoping. At the reciprocal $`z_0`$ of the indicated conjugate, $`1-|z_0|\asymp_c H`$, so evaluation by Cauchy–Schwarz gives $`|\Phi(\zeta^j z_0)|=o(1)`$ for every bounded $j$.

Each of these points is within $o(H)$ of a zero of depth at least $c'H$ for some $c'>0$ depending only on $c$. Indeed at any point $u$ of the same radius the sum of the deficits of the squared Blaschke factors is

~~~math
    \sum_{a:\Phi(a)=0}\frac{(1-|u|^2)(1-|a|^2)}{|1-\bar a u|^2}
                      \ll_c H^{-1}\sum_a(1-|a|)\ll_c1 .
~~~

If the product tends to zero a factor tends to zero, since $`-\ln y\ll_\epsilon 1-y`$ on $[\epsilon,1]$. A factor of modulus $o(1)$ gives $`|u-a|=o(H)`$ by $`|1-\bar a u|\le1-|u|^2+|u|\,|u-a|`$. This proves the depth claim. There are at most $1/c'$ such zeros. Two of the first $\lfloor1/c'\rfloor+1$ points therefore approach the same zero. Taking $`m=\mathop{\mathrm{lcm}}(1,\ldots,\lfloor1/c'\rfloor)`$ gives $`|1-\zeta^m|=o(H)`$ uniformly on the retained frequencies. All shifts in $m[0,CL]$ thus have phases $1+o(1)$ there. Parseval gives the asserted uniform version of (10). With a single expanding conjugate one can take $m=1$.

The constraints (2)–(3) therefore apply also at every nonzero shift in that short range whose order tends to infinity. They do not exclude such structured sets of changes.
