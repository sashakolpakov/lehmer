# The rank needed to capture most sites of a slow binary list

Let $`A`$ be an indexed list of $`n=\lceil\log_2p\rceil`$ elements of a prime cycle, and let $`Y`$ be its number of distinct binary subset sums. Write $`h=(\ln Y)/n`$. Fix $`0<\eta,\theta<1`$. If $`h\to0`$, a single symmetric generalized arithmetic progression of presentation volume at most $`p^\theta`$ contains at least $`(1-\eta)n`$ sites. Its rank is at most
```math
             O_{\eta,\theta}\left(1+\frac{\ln Y}{\ln(1/h)}\right) .      \tag{1}
```
The case $`Y=1`$ uses the zero progression. The list and the prime are arbitrary. The factor growing in the denominator improves the rank from taking a maximal binary-dissociated sublist. The order of growth in (1) is attainable with distinct elements, as proved below.

## Integer relations among blocks of sites

Call a tuple independent up to $`H`$ if the only integer relation with every coefficient of magnitude at most $`H`$ is zero. For the set $`B`$ of binary sums of an independent $`d`$-tuple the iterated sumset $`tB`$ has exactly $`(t+1)^d`$ values whenever $`1\le t\le H`$. If $`S`$ is any nonempty subset of the group, Plünnecke's inequality gives $`|tB|\le (|S+B|/|S|)^t |S|`$. Put $`w=|S|^{1/d}`$. If $`w\le H/3`$, take $`t=\lceil2w\rceil\le H`$. Then
```math
         |S+B|^{1/d}\ge w\left((t+1)/w\right)^{1/t}
                   \ge w+w(\ln2)/t \ge w+(\ln2)/3 .
```
Thus $`M`$ disjoint such tuples force
```math
        Y^{1/d}\ge \min\{H/3,\ 1+M(\ln2)/3\}.                          \tag{2}
```
Use their binary sumsets in succession starting at the singleton zero. After first exceeding $`H/3`$ the root cardinality cannot decrease. [Petridis, Theorem 3.1](https://arxiv.org/pdf/1101.3507#page=7)

Build these tuples greedily from unused sites. If the construction stops at an independent tuple $`v_1,\ldots,v_l`$, $`l<d`$, each remaining unused element $`a`$ satisfies $`b a=\sum_i c_i v_i`$ with $`0<|b|\le H`$ and $`|c_i|\le H`$. Indeed a relation at the enlarged tuple must involve its last site. Assume $`H<p`$, and take $`D=\mathrm{lcm}(1,\ldots,H)`$. The stopped tuple and every remaining site lie in
```math
          \sum_{i=1}^{l}[-HD,HD]_{\mathbb Z}\,(v_i/D).
```
Inverting $`D`$ in the prime field is permitted. A rank-zero progression covers a remaining list of zeros. The presentation volume is at most $`(2HD+1)^{d-1}`$. Only the previously completed tuples were discarded. The elementary estimate $`\ln D=O(H)`$ follows, for example, by splitting prime powers at each dyadic half. For integer $`m`$, each prime power in $`(m,2m]`$ contributes a factor of its prime to $`\binom{2m}m`$ by the factorial valuation formula, and two powers of the same prime cannot occur in that interval. Applying the resulting estimate on dyadic intervals up to the first power of two above $`H`$ gives $`\ln D\le4H\ln2`$. In particular the log volume is at most $`C d H`$ for an absolute $`C`$.

For $`d=o(n)`$, choose $`H=\lfloor c_\theta n/d\rfloor`$ with $`c_\theta>0`$ small enough for the prescribed volume cap. Stop after $`M=\lfloor\eta n/d\rfloor`$ completed tuples. Either the stopped progression contains at least $`(1-\eta)n`$ positions or (2) gives
```math
                      \ln Y\ge d\ln(c_{\eta,\theta} n/d).              \tag{3}
```
For (1), set $`d=\max(2,\lceil 2nh/\ln(1/h)\rceil)`$. If $`nh\ge\ln(1/h)`$, the right side of (3) exceeds $`nh`$ for all sufficiently small $`h`$. Indeed $`d\ge2nh/\ln(1/h)`$, while $`n/d\gg\ln(1/h)/h`$. If $`nh<\ln(1/h)`$, then $`d=2`$ and $`nh<\ln(n/(nh))\le\ln n+O(1)`$ since $`Y\ge2`$. This also contradicts (3), proving the rank estimate.

## What changes for consecutive powers

For $`A=(1,x,\ldots,x^{n-1})`$, every consecutive $`d`$-block is a nonzero scalar multiple of the first one, for $`x\ne0`$. Thus either $`x`$ is a root of a nonzero integer polynomial of degree less than $`d`$ and coefficient height at most $`H`$, or (2) holds with $`M=\lfloor n/d\rfloor`$. This is an all-prime test. When $`\ln Y/\ln(1/h)\to\infty`$, take $`d=\lceil nh/\ln(1/h)\rceil`$ and $`H=\lfloor n/d\rfloor`$. The lower bound in the second alternative has log at least
```math
        d\ln(cn/d)>nh
```
for all sufficiently small $`h`$. To check rounding, $`d\ge nh/\ln(1/h)`$ and $`d=(1+o(1))nh/\ln(1/h)`$, hence $`\ln(cn/d)=\ln(1/h)+\ln\ln(1/h)+O(1)`$. The resulting polynomial has degree at most $`(1+o(1))nh/\ln(1/h)`$ and height at most $`(1+o(1))\ln(1/h)/h`$. This directly bounds the coefficients of the relation; it imposes no irreducibility or monicity requirement. Stronger degree and multiplier-count estimates using marked algebraic units are already available. [Marked unit degree and count](../2026-12-11/how-many-high-order-multipliers-have-a-small-binary-set-at-one-prime.md#the-degree-and-height-of-a-factor-at-a-slow-multiplier)

## Trading presentation volume for rank

For $`t=\ln Y/\ln(1/h)\to\infty`$ and $`t\ln(2t)=o(n)`$, the leading constant in (1) can be reduced:
```math
   \mathrm{rank}\le(1-\theta+o(1))t,\qquad
   \mathrm{volume}\le p^\theta .                                      \tag{4}
```
This holds at any fixed capture density $`1-\eta`$. In the greedy proof take $`d=\lceil t\rceil`$ and $`H=\lfloor n/(d\sqrt{\ln(n/d)})\rfloor`$. Then $`dH=o(n)`$, while $`\ln(cH)=\ln(1/h)+\tfrac12\ln\ln(1/h)+O(1)`$ for any fixed $`c>0`$. Thus (2) forces the stopped progression of rank at most $`d`$ and log volume $`o(n)`$.

We give the finite-dimensional reduction used on this progression. Suppose a set in the prime cycle lies in a rank-$`d`$ box of volume $`V=\prod_i L_i`$ with integer side cardinalities $`L_i\ge1`$. For $`1\le r<d`$ there is a containing rank-$`r`$ progression of volume at most
```math
       \exp(O(d\ln(2d)))\, V^{r/d}p^{1-r/d},                           \tag{5}
```
whenever the displayed upper bound with a sufficiently large absolute constant is less than $`p`$. Translate the box to start at zero and scale coordinate $`i`$ by $`1/L_i`$. Its sites lie in the Euclidean ball of radius $`\sqrt d`$ in the lattice $`\Gamma`$ of covolume $`1/V`$. The kernel of its map to the prime cycle has covolume $`p/V`$ whenever the map is nonzero. By Minkowski's second theorem take independent kernel vectors at its successive Euclidean minima. The product of the first $`d-r`$ lengths is at most $`d^{O(d)}(p/V)^{1-r/d}`$, using the geometric mean of the smallest minima. Let $`E`$ be their span. The covolume of $`\Gamma\cap E`$ in $`E`$ is at least $`1/V`$, because one nonzero coordinate minor of an integral basis before scaling is an integer of magnitude at least one. Hence the sublattice generated by the chosen vectors has index at most $`d^{O(d)}V^{r/d}p^{1-r/d}<p`$ in $`\Gamma\cap E`$. The image of the latter group has order dividing both this index and $`p`$, so it is trivial.

The orthogonal projection $`\Gamma'`$ to $`E^\perp`$ is a rank-$`r`$ lattice through which the residue map now factors. Its covolume is $`\det(\Gamma)/\det(\Gamma\cap E)`$ by extending a basis of the primitive sublattice $`\Gamma\cap E`$. Hadamard's inequality applied to the chosen vectors gives $`1/\det\Gamma'\le d^{O(d)}V^{r/d}p^{1-r/d}`$. The projected original axis steps generate $`\Gamma'`$ and have length at most one. Hence every nonzero dual vector has length at least one, since some pairing with those generators is a nonzero integer.

Choose a dual lattice basis $`b_i`$ with $`\|b_i\|\le r\lambda_i`$, where $`\lambda_i`$ are the successive Euclidean minima of the dual. To see this, take independent $`v_i`$ at these minima; along the chain of saturated spans, a primitive lift of the next rank-one quotient generator has coefficient $`1/m_i`$ on $`v_i`$ for some positive integer $`m_i`$. Subtract integer multiples of the earlier $`v_j`$ to reduce their coefficients to magnitude at most $`1/2`$. These primitive lifts form a basis and have the asserted lengths. By Minkowski again, $`\prod_i\|b_i\|\le d^{O(d)}/\det\Gamma'`$. The coordinates $`\langle b_i,z\rangle`$ of a projected site are integers of magnitude at most $`\sqrt d\|b_i\|`$. Taking the residue images of the primal basis gives a progression of volume at most $`\prod_i(1+2\sqrt d\|b_i\|)`$, proving (5). The zero residue map uses a singleton. [Related projection for an algebraic source](../2026-12-12/the-rank-and-volume-needed-to-cover-ordinary-powers-in-a-prime-cycle.md#a-proper-progression-of-each-rank)

Pad the stopped progression with trivial coordinates up to $`d`$. In (5) we now have $`\ln V+d\ln(2d)=o(\ln p)`$. Choose $`r/d`$ above $`1-\theta`$ by a term tending to zero sufficiently slowly to absorb this error and integer rounding. The upper bound is at most $`p^\theta<p`$, proving (4).

## Distinct lists attaining the order of the rank bound

Fix $`\eta,\theta`$ as above and let $`k\to\infty`$ arbitrarily slowly, with $`k=o(\ln n)`$. Distribute $`\lceil\log_2(n+1)\rceil`$ binary factors as evenly as possible over $`k`$ coordinates to form side cardinalities $`L_i`$ which are powers of two and at least two. Their product $`V`$ satisfies $`n+1\le V\le 2(n+1)`$. Take any $`n`$ distinct nonzero coefficient vectors in the box $`\prod_{i=1}^k[0,L_i-1]_{\mathbb Z}`$. Map them to the prime field by dot product with independent uniform $`g_1,\ldots,g_k`$. With probability tending to one all images are distinct and nonzero, since each nonzero difference or site maps to zero with probability $`1/p`$ and there are at most $`n^2+n`$ such tests.

Every subset of at least $`\beta n`$ coefficient vectors spans dimension at least $`k-O_{\beta}(1)`$ over the rationals, uniformly in the choice of the sites. Indeed a subspace of dimension $`l`$ projects injectively on some $`l`$ coordinate axes. Its intersection with the integer box therefore has size at most $`V/2^{k-l}`$. For any linearly independent tuple of these vectors, some square minor is a nonzero integer of absolute value at most $`k! V<p`$ for sufficiently large $`n`$, by the determinant expansion along the chosen coordinate columns. Such a tuple remains independent modulo $`p`$. Under the random dot product its image entries are independent and uniform.

Consequently, if a translated progression of presentation volume $`\le p^\theta`$ captures $`(1-\eta)n`$ elements, it contains all the images of some independent tuple of length $`l=k-O_\eta(1)`$, with $`l`$ chosen deterministically from the preceding dimension lower bound. For a uniform bound over progressions, round each side cardinality up to a power of two. The rounded volume is at most $`2^r p^\theta`$ in rank $`r`$. There are at most $`p^{r+1}(2+\log_2p)^r`$ rounded choices and at most $`n^l`$ ordered index tuples. A union bound gives log probability at most
```math
       \big[r+1-(1-\theta)l\big]\ln p
                    +O\big(r\ln n+rl+l\ln n\big).
```
In particular with probability tending to one every such capture has rank at least $`(1-\theta-o(1))k`$; for instance one may exclude ranks up to $`\lfloor(1-\theta)k-\sqrt k\rfloor`$ and pad smaller ranks with sides of length one.

The entropy scale can also be determined for this example. The upper bound $`Y\le \prod_i(1+nL_i)\le (n+1)^k V`$ holds for every projection. With probability tending to one no nonzero integer difference vector with coordinates bounded by $`knL_i`$ maps to zero, by a union bound costing at most $`(2kn+1)^k V/p=o(1)`$. Take $`d=k-O(1)`$ so any half of the $`n`$ vectors spans dimension at least $`d`$. Extract $`\lfloor n/(2d)\rfloor`$ disjoint independent $`d`$-tuples successively in rational coordinates. On the indicated event each is independent up to $`H=n`$ after projection, since all test vectors lie in the excluded difference box. Equation (2) gives the matching leading order
```math
             \ln Y=(1+o(1))k\ln n,\qquad
             \ln(1/h)=(1+o(1))\ln n.
```
Hence rank at least $`(1-\theta-o(1))\,\ln Y/\ln(1/h)`$ is necessary, irrespective of the fixed capture density. The same list fits in the original projected box of rank $`k`$ and volume $`V`$. For the upper bound (1), if $`\ln Y/\ln(1/h)\to\infty`$ then in (3) one may use $`d=\lceil nh/\ln(1/h)\rceil`$ just as in the consecutive-powers calculation. This gives the leading constant one in that regime. Taking $`\theta`$ arbitrarily small brings the example's leading constant arbitrarily close to one.

This example uses an arbitrary list of distinct field elements. The established lower bounds for stable algebraic power sources also force growing rank, conditionally along any sequence with Mahler measures tending to one. [Rank obstruction for positive-density sets of powers](../2026-12-12/the-rank-and-volume-needed-to-cover-ordinary-powers-in-a-prime-cycle.md#covering-a-positive-fraction-of-the-powers)
