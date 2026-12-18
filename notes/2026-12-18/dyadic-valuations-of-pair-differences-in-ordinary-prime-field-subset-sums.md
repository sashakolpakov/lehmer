# Dyadic valuations of pair differences in ordinary prime-field subset sums

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, and $x,u\in\mathbb F_p^\times$. Let $S_n(x)$ be the set of subset sums of $1,x,\ldots,x^{n-1}$ and let $X$ be the sum formed with independent fair bits. Fix a real number $B\ge1$. For each distinct integer $k\ge0$, count it once if $2^k>nB$ and there are two sites $0\le i<j<n$ and an integer $w$ such that

```math
    0<|w|\le Bp,\qquad v_2(w)=k,\qquad
    w\equiv u(x^i-x^j)\ne0\pmod p .
```

Write $D$ for the number of counted valuations and $r=\lceil D/2\rceil$. The witnesses at different valuations can be chosen independently. At every odd prime,

```math
  |S_n(x)|\ge 2^r,\qquad
  \max_z\Pr(X=z)\le(3/4)^r,\qquad
  \max_z\Pr(X-X'=z)\le(5/8)^r ,
```

where $X'$ is an independent copy of $X$. In particular $D\ge\delta n$ implies a support growth rate of at least $(\delta/2)\ln2$ and a collision entropy rate of at least $(\delta/2)\ln(8/5)$. The bound uses only the marked prime and has no exceptional primes. Whether all eligible multipliers have positive support growth remains open.

For a version using a single list of integers, take the least nonnegative residues $a_i$ of $ux^i$ and count the different valuations of their nonzero differences. With $B=1$, discard at most $1+\lfloor\log_2 n\rfloor$ low valuations from that count. Every remaining valuation qualifies.

## Disjoint pairs whose binary choices inject modulo the prime

Choose one oriented edge between the two witnessing sites for each of the $D$ valuations. Give it its signed integer difference $w$ and reverse the sign when traversing it in the opposite direction. Suppose these edges contained a cycle, including a possible two-edge cycle between the same sites. Its signed sum would be $mp$ for an integer $m$ with $|m|\le nB$, by telescoping modulo $p$ and using at most $n$ edges. If $k$ is the least valuation in that cycle, then $2^k$ divides $m$, since $p$ is odd. Thus $m=0$. On the other hand, the edge of least valuation is unique, so the signed sum has exactly that valuation and cannot vanish. The edges therefore form a forest.

In each tree we can make $\lfloor v/2\rfloor$ pairs from its $v$ vertices so that the paths joining the pairs share no edge. Root the tree. After processing a child subtree, pass up at most one unpaired vertex together with its unused path to the parent. At the parent, collect those vertices and the parent itself, pair them arbitrarily and pass up the single leftover vertex if there is one. Each child edge belongs to at most one completed path. This leaves at most one vertex unpaired in each tree. Since $\lfloor v/2\rfloor\ge(v-1)/2$, we obtain at least $r$ pairs with distinct endpoints.

For each pair take the signed sum of its path weights, denoted $b_j$. Its residue is the difference between the two endpoint sites after dilation by $u$. Its valuation is the least edge valuation on the path. These valuations are different across the pairs because their paths share no edge. Moreover,

```math
       \sum_j |b_j|\le \sum_{e}|w_e|\le nBp .
```

Every nonzero signed choice of the $b_j$ with coefficients in $`\{-1,0,1\}`$ has a unique term of least valuation. Its integer sum is nonzero and divisible by a power of two greater than $nB$. If the sum vanished modulo $p$, its absolute value would exceed $nBp$, contradicting the displayed bound. Taking either endpoint of each pair therefore gives at least $2^r$ distinct sums modulo $p$. Negating any chosen $b_j$ also preserves this injectivity.

## Single-word and two-word concentration

Use $r$ of the pairs and reveal the bits outside them. On each pair reveal its bit total. A pair with total one has a fair, independent choice of orientation and all other pairs are determined. Conditional on the revealed data, the orientation choices give distinct sums. Each pair has total one with probability $1/2$. Averaging the conditional maximum mass bounds it by $((1/2)+(1/2)/2)^r=(3/4)^r$.

For $X-X'$, reveal the pair totals in both words. At every pair with total one in either word, retain one orientation bit and reveal any other orientation bit. The retained bits are fair and independent. Changing a retained bit changes the difference by $b_j$ or $-b_j$ after dilation, depending on the chosen word and orientation. Injectivity still holds. The chance of retaining a bit at each pair is $3/4$, independently across the pairs. Averaging gives $((1/4)+(3/4)/2)^r=(5/8)^r$ for every prescribed difference.

## A range of rational powers with linearly many valuations

Fix a positive stride $s$ and coprime nonzero integers $a,b$ with $a$ even and $b$ odd. Put $R=\max(|a|,|b|)\ge2$. For primes away from $ab(a-b)$, suppose $x^s=a/b$ in the field. Take

```math
    m=\min\!\left(\left\lfloor\frac{n-1}{s}\right\rfloor,
                   \left\lfloor\frac{\ln(p/2)}{\ln R}\right\rfloor\right),
      \qquad u=b^m\bmod p .
```

At sites $si$ for $0\le i\le m$, the dilated powers have integer lifts $a^i b^{m-i}$ of magnitude at most $p/2$. For $0\le i<m$, the difference of consecutive lifts, up to sign, is $a^i b^{m-i-1}(a-b)$. Its magnitude is at most $p$, and its valuation is exactly $i v_2(a)$. With $B=1$ this gives

```math
     D\ge m-1-\left\lfloor\frac{\log_2 n}{v_2(a)}\right\rfloor,
       \qquad
     \liminf\frac{D}{n}\ge\min\!\left(\frac1s,\frac{\ln2}{\ln R}\right)
```

along any unbounded sequence of these marked primes. At $x=2$, this gives $D=n-O(\log n)$ at every odd prime. The order $t$ of this multiplier always satisfies $t\ge n$, since $p$ divides $2^t-1$. The multiplier $x=2/3$ qualifies at every prime $p>3$, giving $D/n\ge\ln2/\ln3-o(1)$. The valuation test also permits witnesses on unrelated pairs of sites and with unrelated integer lifts.
