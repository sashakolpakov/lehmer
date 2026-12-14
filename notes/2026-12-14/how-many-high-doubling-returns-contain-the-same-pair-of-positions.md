# How many high-doubling returns contain the same pair of positions?

Let $\alpha$ be algebraic of infinite multiplicative order. A **minimal support** is an inclusion-minimal set $S$ of integer exponents on which a signing gives $\sum_{i\in S}\epsilon_i\alpha^i=0$. A $B_3$ set is a set of integers in which equality of sums of three elements, with repetitions allowed, implies equality of the unordered triples. Each $B_3$ set is Sidon, so every positive difference occurs once and every unordered pair has a distinct sum.

For each fixed $K$, a positive fraction of the weight of any finite set of positions can be retained on a set $J$ such that **even the union of two translates of $J$** contains no primitive signed support of doubling at most $K$. For reciprocal $\alpha$, the incidence estimate below treats near-quadratic doubling. After a further positive-fraction selection, any remaining minimal support with $|S+S|\ge\gamma\binom{|S|+1}{2}$ forces as many distinct primitive relations of high doubling through a single pair of positions as prescribed. These auxiliary relations have coefficients of magnitude at most two. The selection fraction may depend on $K$, $\gamma$ and the prescribed count. The analogous difference-set result applies without reciprocity.

Fix $K\ge1$ and an integer $\lambda\ge0$. In the original interval $[0,a-1]$ suppose each pair of positions belongs to at most $\lambda$ distinct minimal supports $T$ with $|T+T|>K|T|$. This quantity is the **pair codegree**. It counts supports through a given pair, regardless of the number of other positions they share.

On every subset $I$ of that interval one can keep a fixed positive fraction of its positions containing no $B_3$ minimal support. The same conclusion holds for arbitrary nonnegative weights. In particular, if every minimal support in the interval either has doubling at most $K$ or is a $B_3$ set, bounded pair codegree for the high-doubling supports gives a positive fraction of the original positions with distinct binary sums. Apply the hereditary bounded-doubling selection on the retained set. [Selection for bounded doubling](avoiding-all-minimal-returns-of-bounded-additive-doubling.md)

## Cancelling at all differences

Let $S$ be a $B_3$ minimal support of size $s$ and span $m$. Translate $S$ to $[m,2m]$. For each of its $\binom{s}{2}$ distinct positive differences $d$, the intersection $S\cap(S+d)$ has one site. Add a signing on $S$ to its translate, with an overall sign chosen to cancel at their common site. The resulting nonzero signed relation contains a minimal support $T$. Each of the two portions away from the common site is dissociated by minimality of $S$, so $T$ meets both. If more sites of $T$ lie in the translated copy, replace $T$ by $T-d$ and the shift by $-d$. The resulting support satisfies

```math
       T\subseteq S\cup(S+e),\qquad |e|=d,\qquad
       |T\cap S|\ge |T|/2,\qquad T\setminus S\ne\varnothing .
```

All the resulting supports lie in $[0,3m]$. A fixed actual $T$ can be obtained from at most two values of $d$. Indeed, choose any $u\in T\setminus S$. For a contributing signed shift $e$, write $u=i+e$ and $e=j-k$ with $i,j,k\in S$. Since $u\notin S$, the term $k$ differs from $i$ and $j$. Two expressions $u=i+j-k=i'+j'-k'$ give equal triple sums. The $B_3$ property forces $k=k'$ and $`\{i,j\}=\{i',j'\}`$ as multisets. Only $i-k$ and $j-k$ are possible signed shifts.

Suppose every choice gives $|T|>L$, where $L$ is a positive integer with $L\ge8K$. Set $v=\lceil(L+1)/2\rceil$. Writing $t=|T|$ and $k_T=|T\cap S|$, Sidonicity gives

```math
              |T+T|\ge\binom{k_T+1}{2}
                          \ge \frac{t(t+2)}{8}>Kt.
```

There are at least $\binom{s}{2}/2$ distinct resulting supports, each covering at least $\binom{v}{2}$ pairs of $S$. Consequently the **average** number of distinct high-doubling minimal supports in $[0,3m]$ through a pair of $S$ is at least

```math
                            \frac12\binom{v}{2}.                    \tag{1}
```

In particular, if that average is at most $\lambda$, choosing

```math
           L=\max\{\lceil8K\rceil,\ 4\lceil\sqrt\lambda\rceil+4\}
```

forces at least one cancellation to have a minimal support of at most $L$ sites. This implication uses only the local average through pairs of $S$ in its translated window. A bound on the pair codegree throughout the input implies the needed bound whenever $3m<a$.

## Keeping original positions

For the marked $\alpha$, let $m_L$ be the larger of one and the number of distinct spans of native minimal supports of size at most $L$. The unit-equation theorem bounds $m_L$ in terms of $L$ alone. Choose $\theta\in\mathbb R/\mathbb Z$ satisfying $`\|h\theta\|>1/(4m_L)`$ for all these spans $h$. The union of the excluded sets has measure at most one half. [Unit-equation count for the spans](cancelling-a-common-endpoint-of-two-minimal-signed-returns.md#a-positive-fraction-from-bounded-depth)

Split $[0,a-1]$ into three consecutive intervals of sizes differing by at most one. Keep the one containing the greatest weight of $I$. Each of its supports has span $m\le\lceil a/3\rceil-1\le(a-1)/3$. By translating an arc of length $1/(8m_L)$ on the circle, retain at least that fraction of the weight in this interval at positions $i$ with $\theta i$ in the arc. Any $B_3$ minimal support $S$ left would have a cancellation as above giving $T$ of size at most $L$. Every difference of $T$ is a sum of at most two differences of $S$, including after translating or reorienting the supports. Thus its span $h$ satisfies $`\|h\theta\|\le1/(4m_L)`$, a contradiction. Altogether the retained fraction is at least $1/(24m_L)$.

If the local average hypothesis is imposed on each $S$ in its own translated native window $[0,3m]$, the same proof skips the split into thirds and gives $1/(8m_L)$ on any finite set of integer positions. Conversely, if $D(I)$ is the maximum dissociated size, each maximal disjoint family of minimal supports outside the bounded-doubling and qualifying $B_3$ families covers all but $O_{K,\lambda}(D(I))$ sites. Its complement has only covered supports and the two hereditary selections apply there. On the prescribed short prime lists the common nontorsion lift preserves all signed equalities in the full original interval. [Transfer at the original prime](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

The incidence proof also accepts less rigid exponent sets. Suppose at least $\gamma\binom{s}{2}$ positive differences occur exactly once, every pair sum has at most $g$ unordered representations, and each $u\in(S+S-S)\setminus S$ belongs to at most $R$ of the translates $S+e$ by nonzero signed differences occurring exactly once. For $L\ge8gK$, the proof gives the lower bound $(\gamma/R)\binom{v}{2}$ in (1). This covers all fixed positive $\gamma$ and fixed finite $g,R,\lambda$ with the same hereditary selection after adjusting $L$. A uniform estimate on the supports outside these hypotheses remains open.

## Excluding relations in the union of two translates

Suppose a family of finite supports has at most $B^t$ translation classes of size $t$ for every $t\ge3$ and has no smaller supports. On any finite $I$ one can retain a fraction depending only on $B$ of its weight on a set $J$ such that **no member of the family lies in the union of two translates of $J$**. The same choice also excludes members in one translate of $J$ and one translate of $-J$.

For a support of size $t$, take all of its subsets of size $q\ge t/2$ and their reflected copies. Each has $q\ge2$. Up to translation the number at fixed $q$ is at most $2\sum_{t=q}^{2q}(2B)^t\le A^{q-1}$ for an absolute function $A=A(B)$, increasing $B$ to at least one. Select sites independently with probability $1/(3A)$ and remove a minimum-weight site of every completely selected listed subset. Per shape the sum of removal costs over fitting translates is at most the total initial weight, charging each translate to its least site. The expected surviving fraction is at least $1/(6A)$ by the geometric series. A putative member in a union of two copies would have at least half its sites in one copy, giving an excluded subset. The same counting works for any fixed number $M$ of translated or reflected copies when all family members have size greater than $M$, using $q\ge t/M$.

We apply this with all supports of primitive vanishing polynomials of size at most $L$ **or** doubling at most $K$, with coefficients in $`\{-2,-1,1,2\}`$. Here primitive means no proper subset vanishes with the inherited full coefficients, each site treated as a single term. The bounded-doubling count allows at most $5^{Mt}$ choices of coefficients including zero in a progression box of volume $Mt$, and restricting characters to each torus translate still detects a vanishing subsum. For bounded $t$, dividing by the first term gives finitely many lists of coefficient ratios and unit equations in the powers of $\alpha$ of bounded rank. There are no one- or two-site relations in this alphabet for a nontorsion algebraic unit, since a rational algebraic unit equals $\pm1$. A marked $\alpha$ with any ordinary signed return is automatically a unit, by its monic signed equation with constant term $\pm1$ after translation and overall sign. [Counting signed primitive patterns of bounded doubling](avoiding-all-minimal-returns-of-bounded-additive-doubling.md#counting-exponent-sets-from-signed-polynomials)

## Using the whole cancelled relation

There is a hereditary estimate covering every ordinary Sidon minimal support without requiring distinct three-term sums. Its incidence hypothesis counts all signed-primitive supports of high doubling, including those that can carry another relation on a proper subset with different signs. Suppose each pair of sites in the input belongs to at most $\lambda$ such distinct supports. Use the preceding selection with $L=6\lambda+2$ and split into thirds as above. Every primitive component in a union of two translates of a retained support has size greater than $L$ and doubling greater than $K$.

For each positive difference of a putative Sidon minimal support $S$, partition the entire cancelled signing on $2s-2$ sites into disjoint primitive signed subrelations by repeatedly taking a minimal vanishing subsum with inherited signs. Orient each component $C$ by a translation so $k_C=|C\cap S|\ge |C|/2$. Each meets both copies because the participating parts of each copy are proper subsets of $S$. A given oriented support $C$ arises at most $s$ times, since any $u\in C\setminus S$ belongs to $S+e$, with at most $s$ possibilities for $e$. For one oriented shift each resulting $C$ occurs at most once. Writing $t=|C|>L$ gives

```math
       \binom{k_C}{2}\ge\frac{t(t-2)}8\ge\frac{t(L-1)}8 .
```

For each difference the component sizes sum to $2s-2$. Summing over the $\binom{s}{2}$ differences, dividing by the multiplicity bound $s$, and averaging over the pairs of $S$ forces pair codegree at least $(1-1/s)(L-1)/4\ge(L-1)/6$. This contradicts the chosen $L$. The retained weight is a fixed positive fraction depending only on $K,\lambda$.

## Near-quadratic sumsets and differences with repeated representations

The following extension applies to **every** exponent set with a near-quadratic number of distinct differences, and for reciprocal $\alpha$ to every set with a near-quadratic sumset. Its incidence hypothesis uses higher coefficients only up to two. Count distinct primitive coefficient patterns of doubling greater than $K$ through a given pair of exponent sites, with coefficients in $`\{-2,-1,1,2\}`$ and patterns identified up to an overall sign. Suppose this pair codegree is at most $\lambda$ throughout the original interval.

Fix $\gamma>0$. One can retain a positive fraction depending only on $K,\lambda,\gamma$ of the weight on every $I$ such that every minimal signed support $S$ left, of size $s$, satisfies

```math
  |\{d>0:d\in S-S\}|<\gamma\binom{s}{2}.
```

If $\alpha^{-1}$ is conjugate to $\alpha$, the same selection also gives

```math
                        |S+S|<\gamma\binom{s+1}{2}.
```

Use $`L=\max\{\lceil4/\gamma\rceil,\lceil16\lambda/\gamma\rceil+2\}`$ in the two-translate selection and keep the heaviest interval in the split into thirds. Thus $s>L$ for any remaining minimal support. Work on its translate to $[m,2m]$, where $m$ is its span. First take all translated copies $S+d$ for positive differences $d$, writing $r_d=|S\cap(S+d)|$. For each $d$ reverse the overall sign of the translated relation if necessary to cancel at least one shared site. After collecting equal exponents, the remaining terms have nonzero coefficients of magnitude one or two and occupy at least $2(s-r_d)$ sites. Partition these terms into primitive subrelations with their inherited full coefficients. Orient each component $C$ so at least half of its sites lie in $S$. For every resulting pattern $C$, one of the following gives an anchor $u$ belonging to the second copy:

- A site in $C\setminus S$ must belong to that copy.
- If $C\subseteq S$, at least one coefficient of $C$ has magnitude two, since a site of $S$ was erased and a unit-coefficient pattern would be a signed relation on a proper subset of $S$. A doubled site belongs to both copies.

The anchor can be fixed from the oriented marked pattern and $S$. Its signed shift satisfies $e=u-i$ for some $i\in S$. For each such $e$, the original positive shift was $|e|$ and the sign of $e$ specifies whether the component was translated back. The recovered support therefore specifies at most one component of the disjoint partition. This gives at most $s$ occurrences per oriented pattern. The selection excludes all small and all bounded-doubling primitive components even if the orientation is reversed. Summing the pair-incidence inequality from the preceding section gives

```math
       \lambda \ \ge\ \frac{L-1}{4s\binom{s}{2}}
                         \sum_{d>0,\ d\in S-S}(s-r_d)
       = \frac{L-1}{4}
          \left(\frac{|\{d>0:d\in S-S\}|}{\binom{s}{2}}-\frac1s\right).
```

For reciprocal $\alpha$, reflection preserves each vanishing coefficient pattern. For each $c\in S+S$ use the reflected copy $c-S$ and put $r_c=|S\cap(c-S)|$. Now the orientation step can reflect $C$ across $c/2$, and the same anchor gives at most $s$ choices $c=u+i$. For each $c$ an oriented support $C$ can come from either $C$ or $c-C$ in the disjoint partition. Each preimage occurs at most once, giving at most $2s$ occurrences overall. Both copies lie in $[0,3m]$. An identical reflected copy contributes zero to $s-r_c$ and can be omitted if the cancelled polynomial is zero. Since $\sum_c r_c=s^2$, the calculation yields

```math
       \lambda\ \ge\ \frac{L-1}{8}\,
                          \frac{|S+S|-s}{\binom{s}{2}}.
```

If either of the asserted strict bounds fails, the corresponding parenthesis or ratio is at least $\gamma/2$, since $s>L\ge4/\gamma$. The translation estimate gives $\lambda\ge(L-1)\gamma/8$ in the first case and the reflection estimate gives $\lambda\ge(L-1)\gamma/16$ in the second. Each contradicts $L>1+16\lambda/\gamma$.

For an original prime input with $a\ge6$ the extra coefficient patterns can also be checked directly at the prime. For every such polynomial $V$ on the prefix and the marked factor $P$, the root-product bound is

```math
 |\mathop{\mathrm{Res}}(P,V)|\le (2a)^{a-1}a^{(a-1)/2}
           <2^{\,2^a-1}\lt p .
```

For the strict inequality one may use $\log_2a\le a/2$ for $a\ge4$, and $(a-1)(1+3a/4)<2^a-1$ for $a\ge6$, checking six and doubling. Thus the same lift identifies all these vanishing patterns and their inherited subsums on the input. The incidence hypotheses remain to be proved in general. Even with bounded pair codegree the last estimate allows $|S+S|/s$ to grow sublinearly in $s$.
