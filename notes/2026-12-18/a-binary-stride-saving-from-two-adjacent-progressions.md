# A binary stride saving from two adjacent progressions

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$ and $\mathrm{ord}_p(x)\ge n$. Write $S_w(y)$ for the set of sums of subsets of $1,y,\dots,y^{w-1}$ modulo $p$. Put
~~~math
   k=\lfloor n^{1/3}\rfloor,\qquad m=\lfloor n^{2/3}\rfloor,\qquad
   b=\frac{\ln |S_k(x)|}{k},\qquad Y_q=|S_n(x^q)|.
~~~
For each positive integer $q$ take $A=S_m(x^q)$. Let $h_q$ be the largest $h\le q$ for which
~~~math
       A^h\longrightarrow\mathbb F_p,\qquad
           (a_0,\ldots,a_{h-1})\longmapsto\sum_{i=0}^{h-1}x^ia_i
                                                                         \tag{1}
~~~
is injective. Each $a_i$ is a field element, so different words giving the same element are already identified.

There exist absolute $b_0,c>0$ such that at every sufficiently large $n$ with $b\le b_0$, simultaneously for
~~~math
                     2\le q\le\frac{c}{b\ln(1/b)},
~~~
the following dichotomy holds.
~~~math
 \boxed{\displaystyle
     Y_q\le Y_1^{q-1}
      \quad\Longleftrightarrow\quad
     (A-A)\cap x(A-A)=\{0\}.}                                          \tag{2}
~~~
In the injective case in (2) we get $Y_q^2\le Y_1^q$. In the other case $Y_q>Y_1^{q-1/2}$. Thus a single nonzero common difference on two short arithmetic progressions of exponents forces nearly full growth in the [ordinary stride ratio](the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#returning-to-ordinary-binary-sums).

In fact for $1\le q\le c/b$ we have
~~~math
 \begin{aligned}
        Y_q^{h_q} &\le Y_1^q,
        \\ 0&\le \frac q{h_q}-\frac{\ln Y_q}{\ln Y_1}
            \le C\frac q{h_q}\left(
                   e^{-c_1h_q/(qb)}+\frac{(\ln n)^4}{n^{2/3}}\right).
 \end{aligned}                                                         \tag{3}
~~~
Here $C,c_1>0$ are absolute. In the smaller range of (2) the additive error tends to zero uniformly as $b\to0$. All progressions in (1) then lie in the original word of length $n$.

## One short relation

For $b_0<\ln2$ there are two words of length $k$ with the same value. Their nonzero signed difference, after stripping initial zeros and adjusting the sign, is a monic integer polynomial with constant coefficient $\pm1$, degree below $k$ and root $x$ modulo $p$. Take a monic irreducible factor $P$ vanishing at $x$ and a complex root $\alpha$. Put $d=\deg P$ and $H=\ln M(P)$. Jensen's inequality and Parseval give $H\le\frac12\ln k$ by applying them to the original signed polynomial. The unit $\alpha$ is nontorsion. Otherwise its order $r$ would be at least $n$ by reduction, whereas $d=\varphi(r)\ge\sqrt{r/2}>k$ for large $n$. The totient inequality follows by multiplying the prime power factors of $\varphi(r)^2/r$, all at least one except possibly the factor $1/2$ at two.

For a signed polynomial $Z$ of degree below $w$, a congruence $Z(x)=0$ implies $Z(\alpha)=0$ whenever
~~~math
                         wH+d\ln w<\ln p.                             \tag{4}
~~~
Otherwise the nonzero norm of $Z(\alpha)$ is divisible by $p$ but has log magnitude at most the left side. The reverse implication always holds. In particular (4) applies at $w=k$, recovering the exact binary partition there.

We use the [native bounds (4) and (5)](a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor) at multiplicity one. At a nontorsion unit of log measure $L$, the log support per site of binary sums of **any** length is at least
~~~math
          c_2\min(1,L),\qquad
          L(1-C_2e^{-c_3/L})\quad\text{for small }L                     \tag{5}
~~~
with the first bound valid for every $L$. Indeed both hold for minus the log peak per site. Applying these inequalities at length $k$ first gives $H\ll b$ and then $H\le2b$ for small enough $b_0$. Also $H\gg(\ln n)^{-3}$ by the [degree bound](the-first-derivative-to-reach-one-for-an-arbitrary-binary-collision.md#location-of-the-crossing). Hence $q\ll(\ln n)^3$ throughout (3).

Choose $c$ sufficiently small. Now (4) holds even for $w=qn$ since $qH\le2c$ and $d\ln(qn)=o(n)$. This recovers all binary partitions on all the sites used below, including simultaneous comparisons between progressions.

## Reading a field degree on adjacent progressions

Write $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$. Then $e\le q$, and $\alpha^q$ has degree $d/e$ and log measure $L=qH/e$. In the number field, the first $e$ powers of $\alpha$ are independent over $\mathbb Q(\alpha^q)$. The recovery above transfers this independence for the sums in (1), giving $h_q\ge e$.

For the reverse inequality suppose $e<q$. By (5),
~~~math
         \ln |A|\ge \frac{mqH}{e}(1-C_2e^{-c_3e/(qH)}).
~~~
On the other hand the image in (1) for $h=e+1$ lies inside $S_{mq}(x)$. Its log size is at most
~~~math
                       mqH+d\ln(1+2mq).                               \tag{6}
~~~
Indeed for a unit of degree $d$ and log measure $H$, distinct algebraic outputs of width $w$ have maximum distance at least one across the embeddings by the integral norm. Pack open balls of radius $1/2$ in the maximum of the real and complex absolute values, keeping one coordinate per complex pair. Each coordinate lies in a ball of radius $w\max(1,|\alpha_i|)^w$ before enlargement. Comparing volumes gives $wH+d\ln(1+2w)$, which also bounds log support after reduction.

Choose $c$ small enough that $(e+1)C_2e^{-c_3e/(2c)}<1/2$ for every integer $e\ge1$. Then
~~~math
     (e+1)\ln |A|\ge mqH+\frac{mqH}{2e}
                      > mqH+d\ln(1+2mq)
~~~
for large $n$, since $mH\gg n^{2/3}/(\ln n)^3$. Thus (1) fails to be injective at $e+1$, proving
~~~math
                   h_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)].        \tag{7}
~~~
The equality holds for every choice of the factor in the short relation argument. It forces simultaneous restrictions on the observed ranks. If $s\mid q$, the tower of fields gives $h_s\mid h_q$. In particular a nonzero common difference at $q$ forces one at every divisor $s\ge2$. Also, for any pairwise coprime $q_1,\ldots,q_t$ in range,
~~~math
                       \prod_{i=1}^t h_{q_i}\le d\lt k.                   \tag{8}
~~~
To see this, let $v$ be the product of the preceding $q_j$. The $h_{q_i}$ conjugates of $\alpha$ over $\mathbb Q(\alpha^{q_i})$ have ratios that are $q_i$-th roots of unity. Raising these conjugates to $v$ keeps them distinct and makes them conjugate over $\mathbb Q(\alpha^{vq_i})$. Thus $[\mathbb Q(\alpha^v):\mathbb Q(\alpha^{v q_i})]\ge h_{q_i}$. Multiplication along the tower proves (8), even if the product of the strides lies outside the range of (3).

## The ordinary ratios

For $0\le i<q$ let $m_i$ count the positions below $n$ in residue class $i$ modulo $q$, and set $A_i=S_{m_i}(x^q)$. Splitting a word of length $n$ into successive blocks of lengths $m_i$ gives $Y_q\le\prod_i|A_i|$. For any group of at most $e$ consecutive indices $i$, the sums $\sum_i x^ia_i$ with $a_i\in A_i$ are distinct by the field independence used in (7), after dividing out the first power of $\alpha$. All these sums lie in $S_n(x)$.

Use the $q$ cyclic intervals of $e$ indices to avoid any rounding loss. In an interval crossing zero, replace each wrapped index $i$ by $i+q$ in the independence argument. The factor $\alpha^{-q}$ is a scalar in $\mathbb Q(\alpha^q)$ and does not affect independence. Every original $A_i$ is counted $e$ times. Multiplication gives $Y_q^e\le Y_1^q$.

Finally (5) at $\alpha^q$ and (6) at width $n$ give
~~~math
      \frac{\ln Y_q}{\ln Y_1}
       \ge \frac q e
           \frac{1-C_2e^{-c_3e/(qH)}}{1+d\ln(1+2n)/(nH)}.
~~~
This proves (3). In the range of (2), decreasing $c$ if needed, the exponential error after multiplication by $q$ is $O(b^2)$ since $q\le1/b$. The other error is $O(n^{-2/3}(\ln n)^7)$. Thus when $h_q=1$ the ratio is greater than $q-1/2$ for sufficiently small $b_0$ and large $n$. When $h_q\ge2$ the upper bound is at most $q/2$. This proves (2).

## A test using only the first part of the word

The uniform lower bound $Y_1\ge e^{an}$ for some $a>0$ at all sufficiently large eligible pairs is equivalent to the following statement.

> There exist a fixed integer $q\ge2$, a constant $\eta>0$ and an unbounded set of bit lengths such that at every eligible pair of those lengths with $|S_k(x)|\le e^{\eta k}$ one has
> ```math
> (S_m(x^q)-S_m(x^q))\cap x(S_m(x^q)-S_m(x^q))=\{0\}.
> ```

For necessity, split the full word into blocks of length at most $k$. Then $\ln Y_1\le\lceil n/k\rceil kb$, so for $\eta<a/2$ the condition is vacuous.

For sufficiency, suppose uniform growth fails. By the [Tauberian criterion](a-sharp-tauberian-threshold-for-one-value-at-one-multiplier.md#sharp-bounds-at-each-bit-length) there exist nontorsion units of arbitrarily small positive log measure. As in [simultaneous sharpness](the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#simultaneous-sharpness), group conjugates whose quotients are roots of unity and replace each group by its product. These products form a single orbit, have no torsion quotients between distinct members, and preserve log measure. Fix such a unit $\alpha$ of log measure $H$ so small that $2H<\min(\eta,b_0)$ and $2qH<c$, with $c$ from (3).

For every sufficiently large bit length take an eligible reduction of this fixed unit by [fixed polynomial recovery](counting-strict-increases-in-the-lattice-cost-at-one-multiplier.md#recovering-the-depths-of-a-fixed-polynomial). Packing as in (6) gives $b\le H+O_\alpha(\ln k/k)\le2H$. For large $n$ the fixed unit itself satisfies (4) at width $qn$, so the proof of (7) applies directly to it. Its field degree does not drop under any positive power, hence $h_q=1$. There is a nonzero common difference at every such length, a contradiction. This proves the equivalence even with the stride prescribed in advance, for instance $q=2$.

The outstanding step is to prove this disjointness for one fixed stride under the small prefix hypothesis. The proof shows that when two adjacent progressions do interact, their interaction is large. For $h_q=1$ and $qb\to0$, (5) and (6) imply
~~~math
                  \frac{|A|^2}{|A+xA|}\ge\exp((1-o(1))mqH).
~~~
Thus the mean number of representations per element of $A+xA$ is at least $|A|^{1-o(1)}$, using also $|A|\le|S_{mq}(x)|$.
