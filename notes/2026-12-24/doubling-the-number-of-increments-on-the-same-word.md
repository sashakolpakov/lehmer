# Doubling the number of increments on the same word

## A test comparing two lengths

As in the [repeated increment problem](the-loss-from-repeating-one-integer-increment.md#two-changes-of-regime-on-a-square-array), let $p$ be a prime of $k^2$ bits, $x\ne2$ of order at least $k^2$ modulo $p$, and $`F_x`$ the reading of an integer's binary digits at $x$ in the field. Take $B$ uniform on the integers in $[0,2^{k^2})$ and put

~~~math
 s=\sum_{i\lt k}2^{ki},\qquad D_j=F_x(B+js)-F_x(B+(j-1)s),
 \qquad A_m=-\frac1k\ln\max_z\Pr((D_1,\ldots,D_m)=z),
 \qquad f_m=\min_{p,x} A_m .
~~~

All readings include overflow. Put $h=h(k)$ for the least positive log Mahler measure of a unit of degree at most $k$. Consider $m\to\infty$ with $\ln m=o(k)$.

**Theorem.** For any fixed $\epsilon>0$, when $m\ge h^{-2-\epsilon}$, with $`M=2^{\lceil\log_2 m\rceil}`$,

~~~math
 \boxed{\displaystyle f_m=-\tfrac12\ln\pi_m+o(1),\qquad
                       \pi_m=\frac{M-2m/3}{M^2}.}                    \tag{1}
~~~

In particular the formula holds unconditionally from $(\ln k)^{6+\epsilon}$ onward by the [degree bound](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution), using a smaller exponent in (1). For **every** input with $`A_m=f_m+o(1)`$,

~~~math
          \boxed{ A_{2m}-A_m=\tfrac12\ln2+o(1).}                     \tag{2}
~~~

This also holds with $f$ in place of $A$.

If uniform exponential growth fails, on a density-one set of dyadic indices $j$ at $k=2^j$ there is a different formula throughout $mh\asymp1$. In particular, for $m$ a power of two with $1\le mh\le 4$,

~~~math
                   f_m=1+\ln(2mh)+o(1).                             \tag{3}
~~~

Thus at the first power of two with $mh\ge1$, every input attaining $`f_m+o(1)`$ has $`A_{2m}-A_m\ge\ln2-o(1)`$.

It follows that uniform growth is equivalent to the following coupling estimate. For some fixed $\eta>0$, for all sufficiently large integers $m,k$ with $m$ a power of two and $m\le(\ln k)^3$,

~~~math
                      f_{2m}\le f_m+(1-\eta)\ln2.                    \tag{4}
~~~

Equivalently demand this bound on $`A_{2m}-A_m`$ at every exact minimizer for $m$. Indeed under uniform growth $h$ stays bounded below by the [one-increment comparison](one-sparse-integer-increment-in-the-original-prime-cycle.md#a-square-array-at-a-single-bit-length), so (1) and (2) apply. Under failure $h\to0$, and the degree bound puts the just-described power of two in range. Proving (4) remains open.

## A weighted estimate with arbitrarily many lists

Write $y=x^k$ and $\delta k$ for the maximum number of sites of $1,y,\ldots,y^{k-1}$ with distinct binary sums. We will use lists of terms $`a_{bi}=c_b y^i`$, where $`c_b\ne0`$, $1\le b\le B$, $`i\in I_b\subseteq[0,k)`$. Assume the terms are all distinct up to sign. Give a nonzero digit on list $b$ weight $`w_b`$, with $`0\le w_b\le z/b^4`$. For every fixed integer $D\ge4$, the weighted number $Z$ of signed returns with digits $0,1,-1$, including the empty one, satisfies

~~~math
         \boxed{\displaystyle
             \ln Z\ll_D k\left(z^3/\delta+\delta(z/\delta)^D\right).} \tag{5}
~~~

There is no dependence on $B$. For bounded $B$ and $z\le\delta$ this follows from the [estimate on several lists](short-equations-with-arbitrary-coefficients-at-every-prime.md#several-lists) after extracting short primitive returns as in [the proof after (2)](short-equations-with-arbitrary-coefficients-at-every-prime.md#a-power-saving-for-nonzero-targets). Each primitive of size below $D$ has at least three sites and there are $`O_{B,D}(k)`$ by the short equation theorem. The cost of all such choices is at most $`\exp(O_{B,D}(k z^3))`$.

To remove the list bound let $`C_a=\Re\chi(a)`$ for a uniform additive character and put

~~~math
         V=2\sum_{b,i}w_b C_{a_{bi}},\qquad
         P(w)=\ln\mathbb E e^V-\sum_b|I_b|w_b^2 .
~~~

Throughout the next estimates it suffices that $`\sum_b w_b\ll z`$ and $z/\delta$ is small. With density proportional to $e^V$ the mean of any $`C_a`$, $a\ne0$, is nonnegative and $O(z/\delta)$. Indeed cosine covariances are nonnegative by the [two-copy inequality](a-uniform-power-saving-for-sparse-signed-returns.md#random-masks-and-a-uniform-bound-on-all-character-means). Enlarge the lists to full intervals of length $2k$ starting at zero. The original mean is bounded by the enlarged mean at every $ay^j$, $`0\le j<k`$, by translating the original lists first. Add the potential $`z\sum_{j\lt k} C_{ay^j}`$ and use convexity. The log integral increases by at least $kz$ times the original mean, while its final value is $O(kz^2/\delta)$ by splitting into intervals of length $k$ and applying Hölder with the [translated rank estimate](the-rank-from-the-roots-of-the-signable-set-polynomial.md#two-estimates-on-the-positive-ray).

Fourier expansion gives $`Z=\mathbb E\prod_{b,i}(1+2w_b C_{a_{bi}})`$. In the log product the second-order term is $`-\sum_{b,i}w_b^2(1+C_{2a_{bi}})`$. Thus

~~~math
                       |\ln Z-P(w)|\ll k z^3/\delta .
~~~

For the lower comparison apply Jensen under the tilted law and the preceding mean bound. For the upper comparison replace the negative harmonic couplings in the exponential by positive ones, an upper bound by the triangle inequality on the Taylor expansion since every product of cosines has nonnegative integral. Integrating the same mean bound on the added lists gives the stated error. The Taylor remainder in the log product is $O(k z^3)$.

For each $b$ the second derivative of $P$ in $`w_b`$ is at least $-O(k(z/\delta)^2)$. Indeed the off-diagonal covariances are nonnegative and each variance is at least $1/2-O((z/\delta)^2)$ by the double-angle identity and the mean bound. Independently retain list $b$ with probability $b^{-2}$, multiplying its weight by $b^2$ if retained and setting it to zero otherwise. Denote the new weights by $w'$. Even the sum of all increased weights is $O(z)$. Applying the second derivative bound one list at a time and summing variances gives

~~~math
                  P(w)\le\mathbb E P(w')+O(kz^4/\delta^2).
~~~

If $N$ lists survive, on reindexing in order their weights are at most $N^2 z/b^4$, since the new $`b`$th weight is at most $z/b^2$. The random variable $N$ has uniformly bounded exponential moments of every fixed order.

For fixed input take the supremum $S$ of the positive part of $P(w)$ divided by the right side of (5) without its constant, over all such lists and $z>0$. This is finite since there are finitely many distinct nonzero labels and the linear and quadratic Taylor coefficients vanish by orthogonality. For $z/\delta$ bounded below use $P(w)\ll kz$. Choose a fixed cutoff $`N_0`$ such that $`\mathbb E[N^{2D}\mathbf1_{N>N_0}]\le1/2`$. In the expectation above apply the bounded-list comparison when $`1\le N\le N_0`$ and the definition of $S$ otherwise, with scale $N^2z$. This gives $`S\le O_D(1)+S/2`$, proving (5) by the comparison with $Z$ and the unrestricted product bound for larger $z$.

## Which blocks can cancel in pairs

Write $`a=\log_2 M`$ and $Q=2^k$. Use the [independent block calculation and deletion rule (2)](the-loss-from-repeating-one-integer-increment.md#the-independent-block-calculation). On a set $I$ of blocks the independent readings after removing the constant and invertible factor $x-2$ are sums of $`y^i V_j(b_i)`$, where $`b_i`$ are uniform on $[0,Q)$ and

~~~math
      G(l)=1+x+\cdots+x^{l-1},\quad G(0)=0,\qquad
                      V_j(b)=G(\nu_2(b+j)).
~~~

Each block chooses $r$ uniformly in $[1,M]$ with $M\mid b+r$ and independently chooses $`t=\nu_2((b+r)/M)`$, a geometric variable with probabilities $2^{-t-1}$ truncated by pooling $t\ge k-a$ at $k-a$. The label is $(r,t)$ for $r\le m$ and just $r$ otherwise. It specifies the vector of the $`V_j`$. The infinite geometric law gives probability $`\pi_m`$ of a label match for two independent blocks. Truncation changes this by $O(2^{-2(k-a)}/M)$, giving match probability $\pi'$.

Set $L=M/16$ for $m$ large. Group the $m$ coordinates according to $j=g+lL$ with $1\le g\le L$, $`0\le l<d_g`$, so $`8\le d_g\le16`$. Project each group by a linear form killing the constants. A label $`r=g+l_0L`$, $`0\le l_0<16`$, then contributes only in group $g$. Within that group, after dropping the constant $G(a-4)$ and scaling by $x^{-(a-4)}$, its vector has entries

~~~math
       G(\nu_2(l-l_0))\quad(l\ne l_0),\qquad
                      G(4+t)\quad(l=l_0).
~~~

These vectors are nonzero and pairwise nonproportional modulo constants. Each is supported on its own parity, equals one on the other residue of that parity modulo four, and varies on its own residue modulo four. Indeed the latter contains at least one entry $G(2)$ and another $G(3)$ or $G(4+t)$. All $G(j)$ here are distinct since $x$ has order at least $k^2$. Thus different parities cannot be proportional modulo constants. Within a parity the additive constant is zero, the varying residue must agree, and the entries equal to one force the scalar to be one. The entries different from $G(2)$ on the varying residue determine $`l_0`$ modulo eight. Of the two possible slots differing by eight at least one is present, so the diagonal entry distinguishes them and determines $t$ when applicable.

Choose the linear form in each group so that the resulting scalar labels $w$ are nonzero and $y^i w$ agree up to sign only for identical labels with $y^i=\pm y^{i'}$. Each forbidden equality excludes a proper hyperplane and there are $`O(k^4)<p`$ in a group. Hence the only two-site cancellations possible in a projected group are opposite powers given the same label.

## Stability of the largest probability

Let $u$ count the sites among the $k$ powers of $y$ having no opposite there. Opposite pairs are disjoint. Suppose $\delta\ge m^{-1/2+\gamma}$ for fixed $`0<\gamma<1/2`$. Choose $R=m^{\gamma/5}$. In the independent experiment on $I$, record the set of matched opposite pairs and remove those pairs. Each specified match costs $\pi'$ in probability.

For one group $g$ the remaining target can be bounded by a signed count. For each of its labels of conditional probability $`q_b`$ given $g$, use the list of $`y^i w_b`$, taking one representative of each opposite pair and all unpaired powers. A plus or minus sign indicates the orientation. Two opposite sites cannot use the same label in the remainder. Thus the signed words in all groups recover the remaining assignment, even though the enlarged count permits extra assignments. Give that list weight $`R\sqrt M q_b/L`$ per nonzero site. The ordered $`q_b`$ decay geometrically since there are at most sixteen slots. The weights satisfy (5) with $z=O(R/\sqrt M)$. A signed count at any target is at most the zero count by Fourier inversion with nonnegative factors. Multiplying (5) over the groups costs $\exp(o(k))$, since

~~~math
                 m z^3/\delta=o(1),\qquad
                  m\delta(z/\delta)^D=o(1)
~~~

for sufficiently large fixed $D$ depending on $\gamma$. Each remaining site originally had probability $`q_b/L`$, so its ratio to the assigned weight is $1/(R\sqrt M)$.

With $v$ opposite pairs inside $I$, summing over possible matches therefore bounds every target probability by

~~~math
      e^{o(k)}\big(\pi'+1/(R^2M)\big)^v(R\sqrt M)^{-(|I|-2v)}
      \le e^{o(k)} \pi_m^{|I|/2}(\sqrt3/R)^{u-(k-|I|)} .
~~~

Here $`M\pi_m\ge1/3`$. The deletion rule with exceptional probability $(m+1)/Q$ and cost $O(\ln m)$ per lost site now gives

~~~math
                   A_m\ge-\tfrac12\ln\pi_m+
                            \frac{u}{k}\ln(R/\sqrt3)-o(1).           \tag{6}
~~~

Conversely one can require all opposite pairs to match and all other sites to have a prescribed label of mass $1/(2M)$. Exclude $t=k-a$ on active slots, leaving a pair probability $`\pi_m(1-o(1))`$. No block then overflows and the readings are fixed. This gives

~~~math
                    A_m\le-\tfrac12\ln\pi_m+O(u\ln m/k)+o(1).
~~~

We have $\delta\gg h$ by the [rank estimate following (5)](the-loss-from-repeating-one-integer-increment.md#independent-readings-at-low-rank). Thus (6) applies whenever $m\ge h^{-2-\epsilon}$ with a sufficiently small fixed $\gamma$. The [opposite-pair construction](the-loss-from-repeating-one-integer-increment.md#matching-constructions) has $u\le1$, proving (1) since $\ln m=o(k)$. At any input attaining $`f_m+o(1)`$, (6) forces $u\ln m=o(k)$. Apply both estimates at $2m$ to this same input, using $`\pi_{2m}=\pi_m/2`$, to get (2).

## The curve when the number of additions is comparable to the inverse measure

Suppose $mh\asymp1$. Sort the label probabilities of the infinite geometric model in decreasing order. These are $M-m$ copies of $1/M$ and $m$ copies of each $2^{-l-1}/M$ for $l\ge0$. Let $`P_q`$ be the sum of the first $q$ probabilities. We claim

~~~math
                   f_m\ge\min_{q\ge1}(qh-\ln P_q)-o(1),              \tag{7}
~~~

with equality up to $o(1)$ on the dyadic set under failure in (3).

For the lower bound we may assume $`A_m`$ bounded since $`P_M\ge1/2`$. By [estimate (3) for repeated additions](the-loss-from-repeating-one-integer-increment.md#a-bound-at-every-multiplier) we then have $\delta\asymp h$, using $\delta\gg h$. Use the [independent readings at low rank](the-loss-from-repeating-one-integer-increment.md#independent-readings-at-low-rank). After the stated deletion of exceptional digits, a prescribed vector of readings on $I$ specifies all the label sums at $y$ up to $\exp(o(k))$ possibilities. Indeed the row sums at levels $a-1$ and above give each active slot $r\le m$ and its successive tails in $t$, with higher omitted tails empty on nonexceptional digits. The row at level $a-2$ gives the sum for the residue of $r$ modulo $M/2$. Subtracting the active slot gives each inactive slot since $m>M/2$. Drop the nonexceptional restriction after obtaining the equations. In the independent experiment write $`p_b`$ for the label probabilities including truncation.

Use independent uniform characters $`\chi_b`$. The probability of prescribed label sums is bounded by

~~~math
           \mathbb E\prod_{i\in I}|Z_i|,\qquad
                       Z_i=\sum_b p_b\chi_b(y^i).
~~~

Define $`\Phi(v)=k^{-1}\ln\mathbb E_\chi\exp(v\sum_{i\lt k}\Re\chi(y^i))`$. The [signed count (5)](the-loss-from-repeating-one-integer-increment.md#independent-readings-at-low-rank) gives $\Phi(h)=o(h)$ by replacing each exponential by its linear term with relative cost $e^{O(h^2)}$. Convexity from zero and the unit Lipschitz bound give $`\Phi(v)\le(v-h)_++o(1)v`$ uniformly for $v\ge0$.

Approximate all $`Z_i`$ simultaneously by using the same $J=\lfloor\sqrt M\rfloor$ independent labels drawn from $`p_b`$. Let $`U_i`$ be the corresponding empirical mean of the phases and $`d_i=\overline{U_i}/|U_i|`$, using one if zero. Conditional on the characters, $`\mathbb E|U_i-Z_i|\le1/\sqrt J`$, so $`|Z_i|\le\mathbb E\Re(d_i Z_i)+2/\sqrt J`$. For any $`a_0\asymp1`$ use $`\ln r\le a_0r-1-\ln a_0`$ and Jensen in the exponential. Fix the sampled labels and their characters after this step. They cost at most $`ka_0 J/M`$ in the exponent. The other characters are independent and each contributes at most $`\exp(k\Phi(a_0p_b))`$, since removing the rotations $`d_i`$ and filling missing sites can only increase the integral by the triangle inequality on the Fourier expansion. Thus the log probability is at most

~~~math
          -(1+\ln a_0)|I|+k\sum_b(a_0 p_b-h)_++o(k).
~~~

The exceptional probability in the low-rank argument is $o(1)$, so the deletion rule applies with bounded cost. Undoing the terminal pooling changes the sum by $o(1)$.

Interpolate $`P_q`$ linearly from $`P_0=0`$ and choose a real minimizer $`q_*`$ of $`qh-\ln P_q`$. Then $`P_{q_*}\gg1`$ by comparison with $q=M$, so $`a_0=1/P_{q_*}\asymp1`$. The probabilities above $`h/a_0`$ precede the cut at $`q_*`$, and those below follow it, by the one-sided derivatives. Consequently

~~~math
      1+\ln a_0-\sum_b(a_0p_b-h)_+=q_*h-\ln P_{q_*}+o(1).
~~~

Rounding up costs at most $h$, proving (7).

On the stated dyadic set the [small-unit construction](the-loss-from-repeating-one-integer-increment.md#matching-constructions) has log support of ordinary sums at $y$ at most $(1+o(1))kh$. Require every site to use one of the first $q$ labels at an integer minimizer. Since $q=O(M)$ these labels use only bounded $t$ on active slots and no overflow is possible. The event costs $`-k\ln P_q`$, and the $q$ ordinary label sums determine every increment. The log number of outcomes is at most $(1+o(1))kqh$. This proves the matching bound. When $m=M$ the first $m$ probabilities are $1/(2m)$, and for $mh\ge1$ the real minimizer is $`q_*=1/h\le m`$, giving (3).

## An extension by half and one prescribed bit

Write $m=2^a$ with $a\ge1$. In each of the $k$ consecutive blocks of $k$ bits of $B$, counting within a block from zero, require **bit $a-1$ to be zero**. Let $`V_m`$ be the largest number of words with a prescribed vector of $m$ increments, maximized over eligible inputs as well as vectors. Let $`V_m^0`$ denote the same maximum with the bit requirement. Keep the original counts of words, without normalizing by the size of the restricted cube. Thus $`V_m=2^{k^2}\exp(-k f_m)`$.

Each of the following is equivalent to uniform growth, with some fixed $\eta>0$ and the same range of $m,k$ as in (4).

~~~math
       \boxed{\displaystyle
          f_{3m/2}\ge f_m+\eta
          \qquad\text{or, as a separate test,}\qquad
          V_m^0\le e^{-\eta k}V_m .}                               \tag{8}
~~~

In fact, under uniform growth, as $m\to\infty$ with $\ln m=o(k)$,

~~~math
      f_{3m/2}-f_m\to\tfrac12\ln(4/3),\qquad
               k^{-1}\ln(V_m/V_m^0)\to\tfrac12\ln2 .                \tag{9}
~~~

The first limit is (1), since $`\pi_m=1/(3m)`$ and $`\pi_{3m/2}=1/(4m)`$. For the second, $b+r\equiv0\bmod m$ with $1\le r\le m$ means that the bit restriction on a block digit $b$ is exactly $r>m/2$, including $r=m$ at residue zero. The independent match probability for a pair to agree and satisfy the restriction is therefore $\pi'/2$. In (6) we can sum over the same choices of matched pairs, charging this probability for each pair. The bound for the remaining sites is unchanged by dropping the bit restriction after fixing the matches. This replaces the factor $\pi'+1/(R^2M)$ by $\pi'/2+1/(R^2M)$. Since $`1/(R\sqrt M)=o(\sqrt{\pi_m/2})`$, the independent target probability is at most $`e^{o(k)}(\pi_m/2)^{|I|/2}`$. The same deletion rule applies even if one ignores the restriction on the exposed sites. Conversely use the opposite-pair construction with $u\le1$, allowing only the specified half of the labels on matched pairs and using $r=m,t=0$ on a spare site. The pair cost is $`\pi_m(1-o(1))/2`$ after excluding overflow. These bounds prove the second limit.

Under failure, take $k$ on the dyadic set of (7) and choose the first power of two with $mh\ge2$. Then $`2\le mh<4`$ and $m\le(\ln k)^3$ eventually. **Both differences in (9) tend to zero.** For $3m/2$ the new power of two is $2m$. The first $m/2$ labels in (7) are inactive slots of weight $1/(2m)$ each. Thus the real minimizer $1/h$ fits in this first segment, exactly as at $m$, and the values agree up to $o(1)$. For the bit restriction at $m$ there are $m/2$ allowed labels with $t=0$, also of weight $1/(2m)$ each. Use $\lceil1/h\rceil$ of these in the construction proving the upper bound in (7), possible since $1/h\le m/2$. Its probability before specifying sums is $(\lceil1/h\rceil/(2m))^k$. Specifying all the label sums costs at most $\exp((1+o(1))k)$ in the count ratio. Together with (3), this gives $`V_m^0\ge e^{-o(k)}V_m`$, proving both equivalences in (8).
