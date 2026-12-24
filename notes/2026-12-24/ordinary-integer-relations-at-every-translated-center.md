# Ordinary integer relations at every translated center

## A free center before taking reciprocals

At an $n$-bit prime $p$ let $x$ have order at least $n$, and put

~~~math
       A=\sum_{j=0}^{n-1}\{0,x^j\},\qquad N=|A|,\qquad S=\ln N .
~~~

Here $N$ includes zero. Use the hypotheses of the [untranslated estimate](a-uniform-saving-for-reciprocal-relations-without-short-subsum-zeros.md#an-exponent-strictly-below-one-third). Namely $x$ lifts to a nontorsion algebraic unit $\alpha$ of degree $d\to\infty$ and log Mahler measure $H$ with

~~~math
         T=nH+d\ln n\sim S=o(\ln p),\qquad d\ln n=o(S).
~~~

They hold at the [retained near-minima of vanishing rate](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate).

Choose **any** $`c\in\mathbb F_p`$ and $`t\in\mathbb F_p^\times`$. Define

~~~math
 D_{c,t}=\{a\in\mathbb Z:p/3\lt a\lt p/2,\quad
                         c+t/a\in A\bmod p\}.
~~~

The center $c$ may depend on the entire binary set. We do not require it to have a short binary representation.

**Theorem.** There is an absolute $\eta>0$ such that, uniformly in both choices, the number of ordered tuples of distinct elements of $`D_{c,t}`$ satisfying any prescribed signs in

~~~math
                        \sum_{i=1}^k\epsilon_i a_i=0\bmod p
~~~

is at most

~~~math
                          \boxed{N^{(1/3-\eta)k}} .                   \tag{1}
~~~

This holds for every fixed $k\ge4$. One can also let $k$ grow with

~~~math
    3k^2T<\ln p,\qquad k d\ln n=o(S),\qquad
                              k^2\ln(2k)=o(\ln S).                     \tag{2}
~~~

In particular (1) applies to ordinary integer equality. For the larger set of all reciprocals of nonzero $y-c$ with $y\in A$, the unpaired count below also holds without the interval condition.

The idea is to lift one common center for all relations. Its field and size may grow. At every embedding where the center is large, differences of two choices for an entry are still bounded by the original binary scale. This exactly pays for the enlarged budget in the ordering argument.

## An integer test allowing families of centers

At each dyadic bit length $n=2^j$ take one minimizing input for $S$. Uniform exponential growth is equivalent to the following condition. For some fixed $h\ge2$, at every sufficiently late length, **some** $c,t$ give at least $N^{2h/3}$ ordered solutions in distinct entries of $`D_{c,t}`$ to

~~~math
                     a_1+\cdots+a_h=a_{h+1}+\cdots+a_{2h}             \tag{3}
~~~

in the ordinary integers. There is no size requirement on the selected slice.

Indeed under growth take just $c=0$ and maximize the size over $t$, giving at least $N/7$ entries eventually. As in the [integer moment argument](a-uniform-saving-for-reciprocal-relations-without-short-subsum-zeros.md#a-test-with-ordinary-integer-addition), for all sufficiently large fixed $h$ there are at least $(1-o(1))(N/7)^{2h}/(hp)$ such solutions, which exceeds the threshold. If uniform growth fails, the retained minima of vanishing rate occur arbitrarily late and (1) contradicts the proposed lower bound.

A second equivalent condition allows adding the counts in (3) over $N^b$ choices of $(c,t)$, for any fixed $b>0$, requiring the same total $N^{2h/3}$ for arbitrarily large fixed $h$ at all sufficiently late lengths depending on $h$. The selections may vary with the input. Under failure the total is at most $N^{b+(1/3-\eta)2h}$ along the retained sequence, insufficient once $2h\eta>b$. In particular one may use **all** $c\in A$, with $t$ optimized separately for each center. The lower bound is open even with this freedom.

## Lifting one common center

For arbitrary signs and $k\ge3$ satisfying (2), first consider all tuples $`y_i\in A\setminus\{c\}`$ with

~~~math
 \sum_i \frac{\epsilon_i}{y_i-c}=0,\qquad
                 \frac{\epsilon_i}{y_i-c}+
                 \frac{\epsilon_j}{y_j-c}\ne0\quad(i\ne j)           \tag{4}
~~~

in the prime field. We prove an upper bound $N^{k/3+o(k)}$ for these, improved to $`N^{(1/3-\eta_0)k}`$ for $k\ge5$ if no subsum of sizes three or four vanishes, with absolute $`\eta_0>0`$.

Use $K=\mathbb Q(\alpha)$ and the same letters for the unique lifts of binary readings in $K$. Fix a prime ideal over $p$ with $\alpha$ reducing to $x$. The lifts are unique since a nonzero difference has absolute norm at most $`e^T<p`$. For each embedding $\sigma$ of $K$ write

~~~math
               W_\sigma=n\max(1,|\sigma\alpha|)^n,\qquad
               |\sigma y_i|\le W_\sigma,\qquad
                        \sum_\sigma\ln W_\sigma=T.
~~~

Form for each solution the polynomial

~~~math
                f(Z)=\sum_i\epsilon_i\prod_{j\ne i}(Z-y_j).
~~~

It is nonzero since at each different pole all copies have the same sign by (4). It vanishes at $c$ on reduction. The coefficients are integral and bounded at $\sigma$ by $`B_\sigma=k2^k W_\sigma^{k-1}`$. Thus $`\sum_\sigma\ln B_\sigma\le(k-1)T+O(kd)`$, and the degrees are preserved on reduction.

If any solutions exist let $r\le k-1$ be their maximum polynomial degree. The coefficient matrix of all $Z^j f$ with $`0\le j<r`$ in the powers of degree below $2r$ preserves rank on reduction. Indeed the log absolute norm of any nonzero minor is bounded by

~~~math
        2r\left(\sum_\sigma\ln B_\sigma+(d/2)\ln(2r)\right)<\ln p
~~~

by Hadamard and (2). In either field the rank is $2r$ minus the degree of the common gcd. To see this, take one polynomial of degree $r$. Its indicated shifts span the multiples in this range. Modulo it, the other shifts span the ideal generated by the remaining polynomials because every multiplier reduces to a polynomial of degree below $r$.

The monic gcd over $K$ is integral locally at the chosen prime as a monic divisor of a polynomial with unit leading coefficient there. Its reduction divides all reduced polynomials, hence equals their monic gcd by the rank comparison. Thus in a splitting field we can pick a root $z$ of the gcd reducing to $c$. All solutions of (4) hold simultaneously over $L=K(z)$, with $e=[L:K]\le r$. Every $`y_i-z`$ reduces to a nonzero element at this chosen place. Every prescribed nonvanishing subsum remains nonzero upstairs.

## Separating the size of the translation

Use all embeddings $\tau$ of $L$, counting conjugates separately, and write $`\sigma=\tau|_K`$. For each finite prime ideal $\mathfrak q$ of the maximal order of $L$ let $`v_{\mathfrak q}`$ be its integral valuation. Normalize all log norms in $L$ by division by $e$. Put

~~~math
 \begin{aligned}
      Q_f&=\frac1e\sum_{\mathfrak q}(-v_{\mathfrak q}(z))_+
                                         \ln\mathrm N\mathfrak q,
      \\ V_\tau&=\max(W_\sigma,|\tau z|),\qquad
      Q_a=\frac1e\sum_\tau\ln(V_\tau/W_\sigma),
      \\ Q&=Q_f+Q_a,\qquad U=T+Q+d\ln 4 .
 \end{aligned}
~~~

Take $Q=0$ when $z=0$. We have $Q=O(kT)$. Indeed for a polynomial above with leading coefficient $b$, $bz$ is integral and $`Q_f\le\ln|\mathrm N_{K/\mathbb Q} b|`$. The ordinary root bound gives $`\max(1,|\tau z|)\le 2 B_\sigma/|\sigma b|`$. Summing the logs proves the claim.

Write $`w_i=\epsilon_i(y_i-z)`$. At each finite place where $z$ has a pole all $`w_i`$ have that same pole order. At the other places their valuations are nonnegative. The normalized log norm of the numerator ideal of $`w_i`$ is

~~~math
              d_i=Q_f+\frac1e\sum_\tau\ln|\tau w_i|
                         \le T+Q+d\ln2 .
~~~

The numerator ideal of $`w_i+w_j\ne0`$ similarly has normalized log norm at most $U$, since its denominator divides that of $z$.

Use the [valuation levels](the-third-power-saving-for-unpaired-reciprocal-relations.md#one-index-at-a-time) on the nonnegative valuations. For each positive integer level at $\mathfrak q$ take the set of indices attaining it, with weight $(\ln\mathrm N\mathfrak q)/e$. Each level has size at least two because $`\sum 1/w_i=0`$. Each vertex has incident weight $`d_i`$. For an order write $`F_i,L_i`$ for the weights on which vertex $i$ is respectively first and last. The pair-only weight on $`\{i,j\}`$ plus the total weight incident to both is at most $U$. This follows from the numerator bound for $`w_i+w_j`$ by the [pair divisibility argument (5)](the-third-power-saving-for-unpaired-reciprocal-relations.md#averaging-the-order).

The small-set cut estimate also holds when subsums of size at most four are excluded. For any such nonempty $I$ with $`d_i=(1-o(1))U`$ throughout $I$, put $`b_I=\sum_{i\in I}1/w_i\ne0`$. Then

~~~math
   \frac1e\sum_\tau\ln|\tau b_I|
       \le -\frac1e\sum_\tau\ln V_\tau + o(U)
       =-T-Q_a+o(U).
~~~

Indeed the nonnegative deficits $`\ln(2V_\tau/|\tau w_i|)`$ sum over $\tau$ to $`e(T+Q+d\ln2-d_i)=o(eU)`$ for each of at most four entries. This pays for the largest reciprocal at every embedding, including when the largest occurs at different indices. At each pole of $z$, $`b_I`$ has a zero of at least the pole order. Thus its numerator ideal has normalized log norm at least $`Q_f`$ and its denominator has normalized log norm at least $U-o(U)$. As in the [small-set cut proof](a-uniform-saving-for-reciprocal-relations-without-short-subsum-zeros.md#small-sets-must-have-weight-leaving-them), that denominator is bounded by the crossing levels, by writing $`b_I`$ also as the negative complementary sum.

## A smaller packing cost than the translated height

First record the integer bins of $`\ln|\tau w_i|`$. Their absolute values are $O(eU)$ by the upper radii and the lower bound $`-Q_f`$ on the normalized log absolute norm. The log cost is $O(ked\ln S)=o(kS)$, using $e\le k$, $T\sim S$ and (2).

At a given stage the prior choices and recorded levels force differences of possible $`y_i`$ to be in an ideal of $L$ of normalized log norm

~~~math
                            d_i-F_i+L_i.                             \tag{5}
~~~

This is the [last-index congruence](the-third-power-saving-for-unpaired-reciprocal-relations.md#one-index-at-a-time), applied where the valuations are nonnegative. It uses only subtraction of the equations of two possible completions. The sign at each index is fixed, so the difference of two $`w_i`$ is up to sign the difference of the $`y_i`$.

There is a gain at the archimedean places because differences belong to $K$. Let $`b_{\tau i}`$ be the upper endpoint of the recorded log bin. At each embedding $\sigma$ of $K$ the absolute difference is at most

~~~math
               R_{\sigma i}
                 =2\min_{\tau\mid\sigma}
                          \min(W_\sigma,\exp b_{\tau i}).
~~~

For every $\tau$ we have

~~~math
        \ln\min(W_\sigma,\exp b_{\tau i})
               \le \ln|\tau w_i|-\ln(V_\tau/W_\sigma)+O(1).
~~~

If $`|\tau z|\le2 W_\sigma`$ use the bin. Otherwise $`|\tau w_i|\ge|\tau z|/2`$ and we use $`W_\sigma`$. Averaging over the $e$ extensions at each $\sigma$ and summing yields

~~~math
                    \sum_\sigma\ln R_{\sigma i}
                             \le d_i-Q+O(d).                        \tag{6}
~~~

The paired conjugate embeddings can be given identical bounds since all bins respect conjugation.

Divide the coordinates of the possible $`y_i`$ by these radii. They have diameter at most one in the maximum norm on the real $d$-dimensional embedding space of $K$. A nonzero difference has log absolute norm in $K$ at least (5), since its absolute norm in $L$ is the $e$-th power of that norm. Hence after division the points have mutual separation at least $`\exp((Q-F_i+L_i-O(d))/d)`$. Volume packing bounds the log number of choices at this stage by

~~~math
       (F_i-L_i-Q)_++O(d)
           \ \le\ \frac{U-Q}{U}(F_i-L_i)_++O(d).                   \tag{7}
~~~

The first bound is determined by the records and earlier choices up to $O(d)$ since $`d_i`$ is known to this precision and $`d_i-F_i,L_i`$ are known exactly. The second inequality uses $`F_i-L_i\le U`$. It removes the cost of the common translation even when $Q$ is larger than $T$.

For completeness, specifying the levels costs $o(kS)$, also in the extension. At the prime ideals of norm at most $S^{1/4}$, record all valuations in advance. There are $O(e(d+S^{3/4}))$ such ideals. Indeed their contractions have at most that norm and have at most $e$ primes above each. In $K$ use the [small prime ideal estimate (2)](../2026-12-16/products-after-arbitrary-translations-of-ordinary-binary-sums.md#small-prime-ideals-in-the-field-generated-by-a-unit) if $d\ge\sqrt S$, and the bound $d S^{1/4}$ otherwise. Each valuation costs $O(\ln S)$ in logarithms by $eU=O(k^2S)$ and (2). For larger primes, a new level's prime ideal and level number are known as soon as its first entry is given. List the indices on each such level, with separators, in the order of discovery and a fixed order within each step. There are at most $4ekU/\ln S$ incidences. Thus the log cost is

~~~math
       O\left(k e(d+S^{3/4})\ln S+
                  \frac{ekU\ln(2k)}{\ln S}\right).
~~~

This is $o(kS)$ by (2) since $e\le k$ and $U=O(kS)$.

The order itself costs $O(k\ln k)$, and we can choose the best order separately for each tuple. Given the records, the number of completions is bounded by the largest product of the successive branching counts on a path, as in the [sequential encoding argument](the-third-power-saving-for-unpaired-reciprocal-relations.md#the-cost-of-describing-the-levels). Normalize all weights by $U$. The [average-order proof](the-third-power-saving-for-unpaired-reciprocal-relations.md#averaging-the-order) uses just the degree and pair bounds established above, so gives some order with $`\sum_i(F_i-L_i)_+\le kU/3`$. For $k\ge5$ without subsum zeros of sizes at most four, the [consecutive-pair ordering proof](a-uniform-saving-for-reciprocal-relations-without-short-subsum-zeros.md#ordering-pairs-consecutively) gives at most $`(1/3-c_0)kU`$ with absolute $`c_0>0`$. Its additional input is precisely the small-set cut estimate verified above. Using (7) and $U-Q=T+O(d)$ proves the assertions about (4).

## The fourth order

For four distinct entries with no cancellation, the same strict improvement holds for the two sign patterns needed in (1), two against two or three against one. We show this by ruling out any sequence with log count $(4/3-o(1))S$.

First we claim that such a sequence would have $Q=o(T)$. Otherwise pass to a subsequence with $Q/U$ tending to a positive limit less than one, using $Q=O(T)$ here. There would be a sequence of tuples whose least cost over orders, computed with the first expression in (7) without the $O(d)$, is at least $(4/3-o(1))T$. This follows from the same encoding with that cost. Divide the level weights by $U$ and pass to limits of the total weights on each of the finitely many possible supports. The least cost before clipping, namely $`\sum_i(F_i-L_i)_+/U`$ minimized over orders, must then equal $4/3$ by (7) and the average-order bound. Every order has this same cost since their average is at most $4/3$.

By the [slack in the averaging bound](a-uniform-saving-for-reciprocal-relations-without-short-subsum-zeros.md#reduction-to-ordering-a-weighted-graph), all four degrees tend to one in normalized units and only pairs and triples have positive limiting weight. Use the limiting symmetric edge weights $`q_{ij}`$ from that proof, twice the pair weight plus the weights of triples containing both. They have row sums two and lie in $[0,1]$. For any entry strictly between zero and one, put $j$ first and $i$ second. Then $`(F_i-L_i)/U`$ tends to $`1-q_{ij}`$ in $(0,1)$, giving strict loss in the second inequality of (7), impossible. If all entries are zero or one the graph is a four-cycle. Ordering along this cycle gives unclipped cost one, also impossible. This proves the claim.

Suppose $z\in K$ with $Q=o(T)$. The denominator ideal of $z$ has log norm $o(T)$. It contains a nonzero element $b$ with every embedding of modulus at most $\exp(o(T)/d)$. Indeed apply Minkowski to the embedding lattice of this ideal with equal radii. The field discriminant has log size $O(d\ln(2d))=o(T)$ by the power basis and Vandermonde bound, and the real and complex ball volume factors cost $O(d)$. Then $`b w_i`$ are algebraic integers whose log product of common embedding radii is at most $T+o(T)$, since $`Q_a=o(T)`$. They satisfy the reciprocal equation with no cancellation. The [varying-field count on the Cayley cubic](constructing-reciprocal-relations-in-the-binary-set.md#counting-four-entries-in-varying-fields) uses just these bounds on integral elements and $d\ln n=o(S)$. It gives $N^{1+o(1)}$ tuples.

It remains to consider $e\ge2$. For the balanced equation the cleared polynomial has degree at most two, hence $e=2$. Write $z=a+r$ with $a\in K$, $r^2=D\in K^\times$ and $r\notin K$. For $v=y-a$, the reciprocal of $y-z$ has coordinates

~~~math
         (u,w)=\left(\frac v{v^2-D},\frac1{v^2-D}\right)
               \quad\text{on }1,r,\qquad u^2-D w^2=w .
~~~

A repeated sum of two points on this conic with different unordered pairs must be twice the center $(0,-1/(2D))$. Indeed reflection through any other midpoint gives a distinct conic with the same quadratic part. Common points then lie on a line, cutting the nonsingular conic in at most two points. At twice the center the sum of the two reciprocals is $-1/r$, so the two $v$ values have product $D$.

There are $N^{o(1)}$ such pairs. If $b$ is the leading coefficient of a cleared quadratic, then $2ba$ and $4b^2D$ are integral with embedding bounds of total positive log $O(T)$ by the coefficient formulas for the quadratic. Thus $(2b)^2D$ is a fixed nonzero product of the two integral factors $2b(y-a)$, each with embedding bounds of total positive log $O(T)$. The [divisor and generator estimates](high-moments-of-reciprocals-of-ordinary-sums.md#bookkeeping-for-ideals-and-generators) prove the count.

For three against one fix the fourth entry $`y_4`$ on the one-term side. Put

~~~math
       P_3(Z)=\prod_{i=1}^3(Z-y_i),\qquad
       f(Z)=(Z-y_4)P_3'(Z)-P_3(Z).
~~~

This cubic has leading coefficient two, vanishes at $z$ and satisfies $`f'(y_4)=0`$. It is uniquely determined. Indeed for $e=3$ it is twice the monic minimal polynomial of $z$ over $K$. For $e=2$ write it as the minimal quadratic times $2Z+b$. The derivative of the quadratic at $`y_4`$ cannot vanish, since otherwise $`f'(y_4)`$ would be twice the nonzero value of that quadratic there. Thus $b$ is uniquely determined. Now $`-f(y_4)=\prod_{i=1}^3(y_4-y_i)`$ is a fixed nonzero product of algebraic integers of bounded embedding sizes as above. Again there are $N^{o(1)}$ factorizations, hence at most $N^{1+o(1)}$ tuples. This completes the strict fourth-order bound.

## Returning to integers

For the entries in (1) write $`y_i=c+t/a_i`$. After dividing by $t$ the modular relation becomes (4). No signed pair or triple vanishes in this interval with distinct entries. A four-term vanishing subsum cannot have all signs equal, since the sum of four positive entries lies strictly between $4p/3$ and $2p$. Successively remove four-term zeros. Each has the strict saving just proved at the same center. A nonempty remainder has at least five terms, so the strict bound from (7) applies. The choices of blocks and placements cost $\exp(O(k\ln(2k)))=N^{o(k)}$, absorbed by decreasing the absolute saving. This proves (1).
