# Counting multipliers with a failing weighted subset prefix

Fix a prime $p$ and $x\in\mathbb F_p^\times$. For a set of positions $I$ and $y\in\mathbb F_p$, give the nonempty subsets $S\subseteq I$ with $\sum_{i\in S}x^i=y$ total weight $U_{I,y}=\sum_S 2^{-|S|}$. Say $I$ passes if every $U_{I,y}\le1$, including at $y=0$. Write $D_a(x,2)$ for the largest size of a passing subset of the first $a$ positions, numbered from zero. [The local test and its worst-multiplier formulation](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md)

For every $1\le r<a$, the number of multipliers with $D_a(x,2)\le r$ is at most

```math
                  \frac52 r(2^{r+1}-1).
```

Restricting to multipliers of order at least $r+1$ improves the factor $5/2$ to $2$. Both bounds already hold for the larger set where the consecutive prefix of size $r+1$ fails. They apply separately at every prime.

At width $m=r+1$, grouping representations by their size and their pairwise distance gives $O(m^8 2^{\gamma m})$, uniformly in the prime, for the explicit constant

```math
   \gamma=\max_{0\le u\le1}\big[h_2(2u(1-u))-u^2\big]<0.90 ,
```

where $h_2$ is binary entropy in bits. In particular the **entire** prefix of size $\lceil\log_2 p\rceil$ passes outside $O(p^{0.90})$ multipliers, of any order.

## Removing the common part of two representations

Suppose the prefix of size $m=r+1$ fails. Take an inclusion-minimal failing subset $I$ and one of its failing fibers $\mathcal F$ of nonempty words. Write $w_S=2^{-|S|}$ and $U=\sum_{S\in\mathcal F}w_S>1$. Since $w_S\le1/2$, the ordered pairs of distinct representations carry weight

```math
            U^2-\sum_{S\in\mathcal F}w_S^2
               \ge U^2-U/2>1/2 .
```

For a pair $(S,T)$ put $A=S\setminus T$, $B=T\setminus S$ and $C=S\cap T$. The disjoint ordered pair $(A,B)$ specifies a nonzero signed word $z=1_A-1_B$ satisfying $\sum_i z_i x^i=0$. Once $(A,B)$ is fixed, the common subsets $C$ all give the same sum on $I\setminus(A\cup B)$, a proper subset of $I$. It passes by minimality. The nonempty $C$ therefore have total dyadic weight at most one. If their prescribed sum is nonzero, $C$ cannot be empty and $\sum_C w_C^2\le1/2$. If the sum is zero, each nonempty $C$ has at least two positions since each $x^i$ is nonzero. Allowing the empty $C$ gives $\sum_C w_C^2\le1+1/4$. Thus for every $(A,B)$, the sum of $w_Sw_T$ over its pairs is at most $(5/4)2^{-|A|-|B|}$. In particular

```math
 Z_m(x)=\sum_{\substack{0\ne z\in\{-1,0,1\}^{m}
                         \\ \sum_i z_i x^i=0}}
                  2^{-|\mathrm{supp}\,z|}>2/5 .
```

If $x$ has order at least $m$, all $m$ powers are distinct. The failing fiber has at most one singleton, so $\sum_S w_S^2\le U/4+1/8$. Its off-diagonal weight exceeds $5/8$, giving $Z_m(x)>1/2$.

Every nonzero signed word has at most $r$ roots, since it is a nonzero polynomial modulo $p$ of degree at most $r$. At $p=2$ different signed words can define the same polynomial, and the sum counts their weights separately. Summing first over words gives

```math
          \sum_{x\in\mathbb F_p^\times} Z_m(x)
                       \le r\big((1+2/2)^m-1\big)
                       =r(2^m-1).
```

Dividing by the lower thresholds proves the counts. The removal of $C$ matters for the exponential rate. Counting ordered pairs with their common parts left in would cost $(3/2)^{2m}$.

## The size and distance of two words from the same fiber

Use the same inclusion-minimal $I$ and failing fiber $\mathcal F$. If two of its words have at most $m/20$ entries each, their nonzero signed difference has at most $m/10$ entries. There are at most $2^{(h_2(1/10)+1/10+o(1))m}$ such signed polynomials, each with fewer than $m$ roots. This exponent is below $0.6$, whereas $\gamma\ge3/4$ by taking $u=1/2$.

Otherwise the words with fewer than or equal to $m/20$ entries have total weight at most $1/2$. Some layer of size $t>m/20$ therefore contains $M>2^t/(2m)$ words. Write $u=t/m$, and consider two independent uniform words of this layer. If $q_i$ is the fraction of the words using position $i$, then $\sum_iq_i=t$, including the unused positions. The expected Hamming distance is $2\sum_i q_i(1-q_i)\le 2u(1-u)m$ by Cauchy–Schwarz.

At least $1/(m+1)$ of the ordered pairs have distance at most $2u(1-u)m+1$, by Markov's inequality. Identical pairs account for only $1/M$, exponentially small. At one nonzero distance $2k$ in this range there are consequently at least $M^2/O(m^2)$ ordered pairs, for all sufficiently large $m$. A fixed signed difference at that distance has $k$ positive and $k$ negative positions. The possible common parts all have size $t-k$ and the same endpoint on a passing proper submask. There are at most $2^{t-k}$ such common parts, also when $t=k$. So at least $2^{t+k}/O(m^4)$ distinct signed polynomials of this type vanish at $x$.

Over all $x$ the supply of these signed polynomials is exactly $\binom m{2k}\binom{2k}{k}$. Each has fewer than $m$ roots. Set $v=2k/m$. Double counting bounds the number of multipliers with this choice of $t,k$ by

```math
          O(m^5)2^{m(h_2(v)+v/2-u)},\qquad
          v\le 2u(1-u)+1/m.
```

The function $h_2(v)+v/2$ is increasing on $[0,1/2]$. Since $2u(1-u)\le1/2$, the exponent per position is at most $h_2(2u(1-u))-u^2+h_2(1/m)+1/(2m)$. Here entropy concavity gives $h_2(v+s)-h_2(v)\le h_2(s)$. The extra exponent costs a factor $O(m)$ since $2^{mh_2(1/m)}\le em$. Summing over at most $m^2$ choices of the sizes proves the estimate. A larger absolute constant covers the bounded widths.

For an explicit check of $\gamma<0.90$, twice differentiating entropy gives $1-h_2(v)\ge2(v-1/2)^2/\ln2$. Hence $1-\gamma$ is bounded below by the minimum of the convex polynomial $g(u)=u^2+(5/7)(1-2u)^4$, using $\ln2<7/10$. Its tangent at $3/11$ has slope $82/9317>0$ and value $10502/102487>1/10$ at zero. It bounds $g$ from below throughout $[0,1]$.

## The prefix length at a typical multiplier

With $n=\lceil\log_2 p\rceil$ and any fixed $0<c<1/\gamma$, the entire prefix of size $\lfloor cn\rfloor$ passes outside $p^{c\gamma+o(1)}=o(p)$ multipliers. For each such $x$ those positions produce at least $(3/2)^{\lfloor cn\rfloor}-1$ distinct subset sums, by adding their nonempty dyadic masses. On the shorter schedule $a=\lfloor\log_2 n\rfloor$ the number failing the entire prefix is at most $n^{\gamma+o(1)}$ at each prime.

The finite bound in terms of $r$ also gives a tail estimate with absolute constants. For uniform $x$ and $1\le k<n$, failure of the prefix of size $n-k$ has probability at most $O(n2^{-k})$.

More generally, with weight $L^{-|S|}$ for fixed $L>1$, the off-diagonal weight exceeds $1-L^{-1}$. The sum of squared common-part weights on a proper submask is at most $1+L^{-2}$, and all signed words on $m$ positions have total weight $(1+2/L)^m$. Hence the number of failing multipliers is at most

```math
      \frac{1+L^{-2}}{1-L^{-1}}(m-1)\big((1+2/L)^m-1\big).
```

The exceptional count permits an individual high-order multiplier to fail at every prime. A uniform positive fraction of passing positions at the worst such multiplier remains open.
