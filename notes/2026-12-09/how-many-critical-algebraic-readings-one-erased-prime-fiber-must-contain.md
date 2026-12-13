# How many critical algebraic readings one erased prime fiber must contain

Fix $k\ge2$. Put $q=q_k\in(0,1)$ for the solution of $q+q^k=1$ and write $t_k=-\ln q$. For $n=\lfloor\log_2 p\rfloor$ and $1\le k<n$, suppose $y\ne0$ and there is no signed word on sites $k,\ldots,n-1$ of value one modulo $p$. Every two different $k$-separated binary words of width at most $n-k$ then have different values at $y$. A $k$-separated word has all its ones at distances at least $k$. This implication holds at every prime by normalizing the first disagreement of a collision. [Separated-word lemma](how-widely-separated-ones-force-a-small-nonzero-signed-tail.md)

Write $S_n(y)$ for the set of all ordinary binary readings at $y$. When $1-y-y^k\ne0$ in $\mathbb F_p$, the set of joint readings $(W(q),W(y))$ of ordinary width-$`n`$ words satisfies
```math
          \#\{(W(q),W(y))\}\gg_k \exp(2t_{2k}n).
          \tag{1}
```
Consequently one ordinary prime fiber contains $\gg_k e^{2t_{2k}n}/|S_n(y)|$ words with pairwise different exact algebraic readings at $q$. No difference of two of those words vanishes at $q$, even though all of them vanish at $y$. The univariate polynomial of least degree for $q$ is therefore absent from **every pair difference** in this family. In contrast, forcing an extra algebraic factor in an already large family is possible by pigeonholing all of its algebraic labels. Estimate (1) forces families with the opposite property.

If also $R_k(p,y)>p^{1-\epsilon}$, cyclic spacing gives $|S_{n-k}(y)|<p^\epsilon$ and $|S_n(y)|<2^k p^\epsilon$. Thus (1) forces a same-residue family of size $\gg_k p^{2t_{2k}/\ln2-\epsilon}$. At $k=12$ and $\epsilon$ approaching the separated-word lower exponent $0.2301424386\ldots$, the difference of the exponents in this estimate approaches $0.0542866254\ldots$. The extra count is in algebraic readings at a single actual prime endpoint. To deduce a larger uniform support exponent by this method requires an upper bound on such conditional multiplicities.

## Replacing ones without changing the algebraic reading

Take a $k$-separated word with sites $i<n-k$. Two different such words have different readings at $q$: orient and shift their first disagreement to give a one at zero. The other word after shifting starts at a positive site and has value strictly less than the infinite maximum $q/(1-q^k)=1$.

One may replace $T^i$ by $T^{i+1}+T^{i+k}$ without changing the reading at $q$. Under this replacement the prime value changes by $(y+y^k-1)y^i$. Partition the occupied sites of the original word into maximal chains of successive gaps exactly $k$. In each chain choose any suffix of its sites for replacement. All final coefficients remain binary. The two children of a site are distinct. Children at the same offset from two parents are distinct, and a collision across the two different offsets would require original gap $k-1$. A child at $i+k$ cannot coincide with an unreplaced site there, since the replacements form a suffix of that chain. The degree stays below $n$.

Different suffix choices in the same original word give distinct prime endpoints: the sums of $y^i$ over the chosen sites are readings of distinct $k$-separated words at width $n-k$, and $y+y^k-1$ is nonzero. Across original words the reading at $q$ distinguishes the resulting joint endpoints. This proves injectivity of the joint reading on the decorated words.

Here is their growth count. A chain of $a\ge1$ occupied sites has $a+1$ choices of suffix. Counting from its first site through its last, its length is $1+k(a-1)$. Put
```math
  C(z)=\sum_{a\ge1}(a+1)z^{1+k(a-1)}
       =\frac{z(2-z^k)}{(1-z^k)^2},\qquad B(z)=\frac{z^k}{1-z}.
```
There are at least $k$ intervening empty sites between distinct chains. Including arbitrary initial and final zeros, the generating function for the weighted lengths is
```math
  \frac1{1-z}+\frac{C(z)}{(1-z)^2(1-B(z)C(z))}.
```
Its smallest positive pole $r$ satisfies $(1-r^k)^2=r$. This is $r=q_{2k}^2$. It is simple by strict increase of $BC$ there and is the only pole of its modulus since the nonnegative series $BC$ has positive coefficients on consecutive powers. The numerator at that pole is positive. Taking words of length $n-k$ proves (1) for fixed $k$.

For high-order $y$ the condition on $1-y-y^k$ can always be met in one of the two orientations. Its reciprocal polynomial cannot vanish there simultaneously: from $1-y-y^k=0$ and $y^k-y^{k-1}-1=0$ one obtains $y^2-y+1=0$ and hence $y^6=1$. If the forward polynomial vanishes, reverse each replaced word in the same fixed width, taking $q^{-1}$ for its algebraic label. The change of prime reading is now a nonzero scalar times a sum over the reversed parent positions. To apply the no-one-tail injectivity lemma, index all parent choices in the initial window of length $n-k$ and reflect that window for the parent differences; the remaining fixed power is an invertible common scalar. The same joint count thus holds at the original $y$ using this alternative label.

## A larger family obtained by repeatedly replacing a generated power

Write $P(T)=1-T-T^k$ and $m=n-k$. Choose two $k$-separated binary polynomials $A,C$ of width $m$ for which
```math
                           W=A-PC
```
has coefficients in $`\{0,1\}`$. The output has width at most $n$. For every such pair its joint reading determines $A$ and $C$ uniquely. Indeed $W(q)=A(q)$ recovers $A$. Then $C(y)=(A(y)-W(y))/P(y)$ recovers $C$ by the no-integer-tail injectivity hypothesis. This continues to hold in the reversed orientation just described.

Here is an explicit subfamily. Choose any $k$-separated set $U$ in $[0,m)$, with two color choices at each of its sites. Write $a_i,c_i$ for the coefficients of $A,C$, taking them to be zero off $U$. At each $i\in U$ in increasing order, use its color to choose either $(1,0)$ or $(1,1)$ when $c_{i-k}=0$. If $c_{i-k}=1$, choose either $(0,1)$ or $(1,1)$. Then $U$ and all colors are recoverable from $(A,C)$. At a site of $U$ one has $c_{i-1}=0$, and the rule makes $a_i-c_i+c_{i-k}$ zero or one. Off $U$, at most one of $c_{i-1},c_{i-k}$ is one since their index difference is $k-1$. Thus all coefficients of $W$ are binary. The count is $Z_m=\sum_U2^{|U|}$ with $Z_m=Z_{m-1}+2Z_{m-k}$ and $Z_j=1$ for $j\le0$. Hence the joint support has at least $\Lambda_k^{n-k}$ elements, where $\Lambda_k^k=\Lambda_k^{k-1}+2$. This improves (1) for every $k\ge2$. In fact at the reciprocal root of the earlier bound, $r=q_{2k}^2$, one has $1-r=(2-r^k)r^k<2r^k$.

All admissible pairs can be counted directly, including those for which $\mathrm{supp}(A)\cup\mathrm{supp}(C)$ is not $k$-separated. Before the current site let $a$ be the distance to the last one of $A$ capped at $k$ and $b$ the corresponding distance in $C$ capped at $k+1$. The empty initial state is $(k,k+1)$. The next bits $s,c$ must satisfy
```math
     s=1\Longrightarrow a\ge k,\qquad c=1\Longrightarrow b\ge k,\qquad
     0\le s-c+\mathbf{1}_{b\in\{1,k\}}\le 1.
```
The indicator is exactly $c_{i-1}+c_{i-k}$ because $C$ is $k$-separated. Update each age to one after a one, and otherwise increase it subject to its cap. At the end the remaining $k$ output sites automatically have binary coefficients, since only incoming bits from $C$ can occur. Let $M$ count transitions on reachable states, with one transition per allowed bit pair. The full pair count is the coordinate at the empty state of $f_m=M^m\mathbf{1}$.

At $k=12$ there are 145 reachable states. Exact integer multiplication gives the following componentwise bounds for every one of them,
```math
  1238271848464\, f_{500}
        \ \le\ 10^{12} f_{501}
        \ \le\ 1238271848465\, f_{500}.
```
Both bounds persist on multiplying by any nonnegative power of $M$. Consequently the base-two exponential rate of the full pair count is between the base-two logarithms of these two rational multipliers, each equal to $0.30832807657$ to eleven decimal places. Its existence also follows directly from the positive return to the empty state by appending $k+1$ zeros and the loop there of length one. At the twelfth-erasure threshold this upgrades the conditional exponent in the single actual prime fiber to at least $0.0781856379\ldots$ in the limit. [Exact transfer check](verify_critical_reading_pair_transfer.py)

A fixed binary background improves the joint count at $k=12$. Put $W=B+A-PC$, where the coefficient $B_i$ is the $`i`$th bit of the periodic string formed by repeating $10001000100$ on the first $m$ sites and is zero beyond them. Its value in either reading is known. Recovering first $A$ and then $C$ proceeds as before. In the same two-age test one now requires $`B_i+s-c+\mathbf{1}_{b\in\{1,k\}}\in\{0,1\}`$. Let $M_j$ be the corresponding transition matrix for background bit $j$, on all $12\cdot13$ possible age pairs, and let $T$ be the product of the eleven matrices in the displayed chronological order. For $g=T^{60}\mathbf{1}$ the two exact componentwise inequalities are
```math
       14444112421452\,g\le 10^{12}Tg\le14444112421453\,g .
```
There are 144 nonzero coordinates in $g$, including the empty initial state. Therefore the joint exponent, in bits per site, is at least
```math
                    \frac{1}{11}\log_2(14.444112421452)
                         =0.35021905\ldots>0.35 .
```
For a width not divisible by eleven use the preceding complete period and zero padding; this only costs a fixed factor. In particular at the twelfth-erasure threshold the required same-residue family with pairwise different critical readings has exponent at least $0.1200766203\ldots$. The same verifier checks this periodic certificate with integer arithmetic.

## Shared prime residues for two critical readings

Let $a=\log_2\lambda_{12}$ and $b=\log_2(14.444112421452)/11$. Suppose on a sequence of marks at $k=12$ that the retained signed words do not attain one and $|S_n(y)|\le p^{a+o(1)}$. First take the forward orientation with $P(y)\ne0$. Make a bipartite graph with a left vertex for each of the separated inputs $A$ and right vertices the attained prime residues. Join $A$ to $W(y)$ for every periodic-background pair just counted. The joint injectivity ensures all these edges are distinct. Their number $E$ is at least $p^{b-o(1)}$. There are at most $p^{a+o(1)}$ vertices on either side: on the left the separated-word recurrence gives $N_k(m)\ll_k\lambda_k^m$ by the same induction as for its lower bound after increasing the multiplicative constant.

If the two side sizes are $L,J$, the sum of the common-neighbor counts over ordered pairs of distinct left vertices is at least $E^2/J-E$, by Cauchy–Schwarz on right degrees. Hence there are two distinct separated skeletons sharing at least $p^{2b-3a-o(1)}$ prime residues. Interchanging the sides gives two distinct prime endpoints with at least this many common exact critical labels. Here $2b-3a=0.0100108021\ldots>0$ using the certified lower multiplier in $b$. For a shared prime residue, its two centers satisfy
```math
       P(y)\big(C_1(y)-C_2(y)\big)=A_1(y)-A_2(y)\ne0.
```
The right side is nonzero by separated-word injectivity. As the common residue varies, the ordered pairs of center residues are distinct in each coordinate. This produces exponentially many distinct realizations of the same nonzero difference using the separated readings in the original finite group.

More quantitatively, put $`X=\{A(y): A\text{ is }k\text{-separated on the first }m\text{ sites}\}`$ and $`r_X(d)=|\{(x,x')\in X^2:x-x'=d\}|`$. Each ordered pair of distinct edges at one prime vertex supplies one ordered quadruple in $X^4$, and the quadruple recovers its two edges. Therefore
```math
       \sum_{d\ne0}r_X(d)\,r_X(d/P(y))\ge E^2/J-E
                         \ge p^{2b-a-o(1)}.
```
This lower bound exceeds $|X|^2$ by a factor $p^{2b-3a-o(1)}$. In the reversed construction use the separated inputs read in their reversed width $m$ and replace the slope $P(y)$ by $P(y^{-1})$; the common overall powers of $y$ cancel in the ratio. These difference counts describe a necessary finite-group structure at a near-critical mark. The strict increase of the marginal prime-support exponent at all marks remains unproved.

There is also an explicit triple of skeletons with many common prime readings at $k=12$. In periods of length 13 prescribe the background and the possible centers on the residues $`I=\{0,2,4,6,8\}`$, and the possible skeletons on $`J=\{10,11\}`$. Take an integer number of full periods inside $m$. The sets $I$, $J$, and $(I+1)\cup(I+12)$ modulo 13 are pairwise disjoint. Every $12$-separated $C$ on $I$ and $12$-separated $A$ on $J$ therefore give a binary $B+A-PC$ independently: a center flips its own background one to zero, adds at two vacant sites, and two added bits cannot coincide since their parent difference would be $11$. The last $12$ spillover sites remain available.

There are three independent skeleton choices in each period, with rate $h_A=\log_2(3)/13$. A center word has at most one occupied residue per period. During consecutive nonempty periods their chosen even residues must be weakly increasing; any empty period resets this restriction. Thus a run of $s\ge0$ occupied periods followed by an empty period has $\binom{s+4}{4}$ choices. The renewal sum is $x/(1-x)^5$, giving per-site rate $h_C=5\log_2(\lambda_5)/13=0.1560327812\ldots$. Boundary runs give the same rate, for example by counting strings that end at an empty reset. Hence the graph contains $L=p^{h_A+o(1)}$ left labels each of degree $D=p^{h_C+o(1)}$. Its right side has size $J'\le p^{a+o(1)}$. Since $h_A+h_C>a$, the average right degree tends to infinity exponentially. Discard right vertices of degree less than half the average, retaining at least half the edges. Counting ordered triples of distinct incident edges at the remaining vertices gives $\gg (LD)^3/(J')^2$ triples with a common prime reading. Some three distinct critical skeletons therefore share at least $p^{3h_C-2a-o(1)}$ prime readings, with $3h_C-2a=0.0078134666\ldots$. The two nonzero center differences from the first skeleton to the other two are simultaneously realized at every one of these readings.

A second period strengthens the common-residue exponent. In length eleven use the same five even center residues and the single skeleton residue $10$. The two translated copies of the center sites now both occupy odd residues modulo eleven. Skeletons occupy a subset of nonconsecutive periods, at rate $u_A=\log_2((1+\sqrt5)/2)/11$. In a run of occupied center periods the five even phases increase strictly, so a run of length $s$ has $\binom5s$ possible phase lists. The reset equation is $x(1+x)^5=1$ and the rate is $u_C=-\log_2(x)/11$. Use length-eleven periods on $19/20$ of the input, length-thirteen periods on the rest, with twelve vacant sites between the two pieces and bounded end padding. This gives independent skeleton and center rates $H_A=(19u_A+h_A)/20=0.0660532657\ldots$ and $H_C=(19u_C+h_C)/20=0.1641162802\ldots$. Their sum exceeds $a$ (respectively $0.23016954\ldots$ and $0.23014243\ldots$). The preceding incidence count therefore produces three distinct critical labels sharing at least $p^{3H_C-2a-o(1)}$ ordinary residues, where $3H_C-2a=0.03206396\ldots$. Two distinct labels share at least $p^{2H_C-a-o(1)}$ residues, where $2H_C-a=0.09809012\ldots$.

## The first and last differences at a fixed reciprocal source

Suppose $\beta>\lambda_k$ is a positive algebraic unit with $\beta^{-1}$ conjugate to $\beta$, and two constructed words $W=B+A-PC$, $W'=B+A'-PC'$ have the same algebraic value at $\beta$. Then their two $k$-separated inputs satisfy the following order constraints. In the lexicographic order starting from the constant site, $A,A'$ have the same order as $C,C'$. In the order starting from the highest site, the two orders are opposite. Moreover the first differing site of $C,C'$ is strictly earlier than the first differing site of $A,A'$.

For the proof put $z=\beta^{-1}<q_k$. Two distinct $k$-separated words whose first differing index is $j$ have difference of absolute value strictly between $z^j P(z)/(1-z^k)$ and $z^j/(1-z^k)$ at $z$. For the lower bound the word with a one at $j$ has at least $z^j$, while the other contributes strictly less than $z^{j+1}/(1-z^k)$ after removing their common prefix. For the upper bound use the infinite geometric maximum beginning at $j$. The sign of this difference is determined by the first disagreement. Equality of the two constructed words holds at $z$ by conjugacy, hence $A(z)-A'(z)=P(z)(C(z)-C'(z))$. As $P(z)>0$, the signs agree, and the two strict bounds show that the first disagreement of $C,C'$ must occur earlier. At $\beta>1$, reversing on the common input width and reading at $z$ shows that the final disagreement determines the sign. Since $P(\beta)<0$, the two final signs are opposite. At a fixed Salem source below two, the conclusions apply also to actual collisions of these binary outputs at its sufficiently large reducing primes at the original width, by the norm bound for a nonzero signed difference.
