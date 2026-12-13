# Overlapping primitive returns and rank at a two-class failure

Let $p$ be prime, $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2n\rfloor$, and let $x$ have multiplicative order at least $n$. For $2\le k\le a$ put $m=\lfloor a/k\rfloor$ and $B=\Sigma_m(x^k)$, the distinct binary sums on $1,x^k,\ldots,x^{k(m-1)}$. The two-class support $S=B+xB$ uses $N=2m$ sites. This note gives two tests on the signed relations at a failure $|S|^4\le |B|^5$.

- Every set of more than $25N/32$ of the $N$ sites contains two distinct primitive return supports sharing at least half the sites of the smaller one.
- The rational span of the signed return vectors on these sites has dimension at least $3N/4$. Reserving a rational power basis gives $m\ge4d\log_2(3/2)$, with $d$ the degree of the lift. The raw test at six therefore passes for $6\le a\le791$, and the augmented test at five passes for $5\le a\le659$.

Here the augmented test also accepts $|B|=2^m$. The two conditions below apply to returns of any support size. The all-width comparisons at five and six remain open. [Two-class comparison and its lift](a-measure-bound-at-a-failure-of-the-two-class-test-at-six.md) · [Primitive-degree bound at five](the-primitive-degree-at-a-failure-of-the-augmented-fifth-stride-test.md)

## Binary fibers when primitive supports have small intersections

Work first with any list in an abelian group. A primitive return is a signed zero sum on a nonempty set of sites for which no proper nonempty subset sums to zero with the inherited signs. A flip at a binary word changes its bits on a specified support. The change in the output has sign $+1$ where the word had zero and $-1$ where it had one. Call a flip primitive at that word if these changes form a primitive return.

On a mask $J$, suppose every pair of distinct primitive supports $E,F\subseteq J$ satisfies
```math
                 2|E\cap F|<\min(|E|,|F|).                           \tag{1}
```
Then the primitive flips at any fixed word on $J$ have disjoint supports. Indeed, suppose two of them have intersecting supports $E,F$. Neither contains the other, since their signs agree on the overlap and a contained return would violate primitivity of the larger one. Subtract the two signed returns. The common sites cancel and a nonempty signed zero sum remains on $E\mathbin{\triangle}F$. A primitive subword $H$ of this difference meets both $E\setminus F$ and $F\setminus E$, again by primitivity. At least half of $H$ lies in $E$ or in $F$, contradicting (1) for that pair with $H$.

Any word with the same output differs from the fixed word by a disjoint union of primitive flips applicable there, by decomposing its signed difference into minimal subwords. Conversely every union of these disjoint flips gives a word in that fiber, and distinct unions give distinct words. The fiber is therefore a cube with one binary choice for each applicable flip. If the shortest primitive support on $J$ has size $g$, this proves $|\Sigma_J|\ge2^{(1-1/g)|J|}$. A mask with no returns has all its sums distinct.

For the prime power list this yields the stronger uniform estimate
```math
                       |\Sigma_J|\ge 2^{4|J|/5}                         \tag{2}
```
whenever (1) holds. First, $`\mathop{\mathrm{ord}}_p(x)\ge n\ge2^a>2(a-1)`$. Two distinct exponents in the original prefix therefore give neither equal nor opposite powers, and all powers are nonzero. Thus $g\ge3$ at every eligible prime under consideration. The parameter range $a\ge k\ge2$ also excludes characteristic two.

Under (1), a primitive support of size three or four is disjoint from every other primitive support. An intersection of two or more sites violates (1), while at a singleton intersection the two signs can be made to agree by negating one return. Assign a word on their union realizing both flips, contradicting disjointness at that word. On an isolated primitive support $E$ of size $s$, the native sum has exactly $2^s-1$ values. Indeed on $E$ all primitive returns have full support, and any two zero signings of that support agree up to overall sign, since subtracting them and dividing by two would give a proper zero subword otherwise. Hence just one pair of opposite words is identified. All collisions on $J$ decompose into primitive subwords, so every isolated subtotal is determined by the full sum. The cardinality factors across these isolated supports and their complement. Sizes three and four satisfy $7^5>2^{12}$ and $15^5>2^{16}$, respectively. The remaining supports have size at least five, where the cube bound gives exponent $4/5$. This proves (2).

At a failed comparison $|S|\le 2^{5N/8}$. Since $\Sigma_J\subseteq S$, (2) implies $|J|\le25N/32$ for every mask satisfying (1). This proves the first asserted restriction. In particular any deletion destroying all pairs with the stated overlap needs at least $7N/32=7m/16$ sites.

There is also a statement about the actual signs at a typical word. At a failure, except for a fraction at most $2^{-N/512}$ of the $2^N$ words, **every** deletion of at most $\lfloor N/256\rfloor$ bits leaves two overlapping primitive flips applicable at that word. For a fixed deletion of $t$ sites fix their bits and the output. If any word in this restricted fiber has disjoint applicable primitive flips on the remaining sites, the entire restricted fiber is a cube of size at most $2^{(N-t)/3}$ by the decomposition argument. Thus the exceptional fraction for this deletion is at most $2^{t+(N-t)/3-N}|S|$. A smaller deletion with this property can be extended to size $t=\lfloor N/256\rfloor$. Take the union bound over all size-$`t`$ deletions. For $t\ge1$ use $\binom Nt\le(eN/t)^t\le(256e)^{N/256}$ by monotonicity of $u\ln(eN/u)$ for $u\le N$. The same upper bound holds at zero. Since $\log_2 e<3/2$, the resulting base-two log probability is bounded by $N[-1/24+(19/2+2/3)/256]=-N/512$.

## A rank bound calculated from the signed returns at the prime

For two arbitrary disjoint lists of sites in an abelian group $G$, write $A,C$ for their subset-sum supports and $S=A+C$. Let $V$ be the rational vector space on the entire labelled list modulo the span of all signed return vectors. Lift each site $b_i$ to $(b_i,[e_i])$ in $G\times V$. Projection to $G$ preserves the complete equality partition of the binary words on every mask because any signed difference vanishing in $G$ is a defining relation in $V$. This retains the cardinalities even when the original group has torsion.

Choose any $s>0$ sites whose projections to $V$ are independent, $s_0$ from the first list and $s_1=s-s_0$ from the second. Their binary sums form a cube $Q$ on a free integral basis of a subgroup $\Gamma$ of $G\times V$. If the complementary supports of the two lists have sizes $u,v$, then
```math
      |S|^{1/s}\ge u^{1/s}+v^{1/s}
      \ge (|A|/2^{s_0})^{1/s}+(|C|/2^{s_1})^{1/s}.                    \tag{3}
```
For completeness, thicken each of two finite subsets of $\Gamma\cong\mathbb Z^s$ by the half-open unit cube. Brunn–Minkowski and $`[0,1)^s+[0,1)^s=\{0,1\}^s+[0,1)^s`$ give the first inequality for supports lying in single cosets. For arbitrary supports let $u_0,v_0$ be their largest coset sizes. Add a largest second coset to each occupied first coset and include $Q$. The outputs are in distinct cosets and together have size at least $u(1+(v_0/u_0)^{1/s})^s$. Reversing the roles gives at least $v(1+(u_0/v_0)^{1/s})^s$. One of these bounds is at least $(u^{1/s}+v^{1/s})^s$, according as $v_0/u_0\ge v/u$ or $v_0/u_0\le v/u$. Finally, restoring $s_h$ bits can multiply a support by at most $2^{s_h}$, proving (3). [Discrete cube inequality in the signed-relation lift](../../research/lehmer-mahler-measure/bounded-binary-doubling-recovers-every-native-quinary-relation.md#the-degree-cost-of-doubling)

Let $R=\dim V$ and take a full basis in (3). Arithmetic–geometric mean gives $|S|\ge2^{R/2}\sqrt{|A||C|}$. Even for unequal lists, failure of $|S|^8>(|A||C|)^5$ implies $4R\le\log_2(|A||C|)$. For $2m=N$ sites of the equal two-class problem this gives $R\le N/4$. All return vectors decompose as sums of primitive ones, so the primitive signed returns themselves span dimension at least $3N/4$.

For equal cardinalities $|A|=|C|=L$ and $s$ independent sites all in one list, (3) gives $|S|\ge(3/2)^s L$. More generally, suppose one list contains $q$ pairwise disjoint sets of $s$ independent sites. Some such set can be reserved with complementary support at least $L^{1-1/q}$. To see this, choose one lexicographically first word for each output in that list and sample the $L$ words uniformly. On any mask the projection of every representative is still lexicographically first for its restricted sum. Otherwise replace just those bits by the smaller word. Let $h_i$ be the conditional binary-digit entropy in a fixed order given all previous bits. The entropy of a projection is at least the sum of $h_i$ over its sites, by the chain rule and conditioning. The $h_i$ sum to $\ln L$. One of the $q$ disjoint independent sets therefore costs at most $(\ln L)/q$ in this sum. Its complement projects to at least $L^{1-1/q}$ distinct sums. In (3) this gives the observable bound
```math
          \frac{|S|}{L}\ge
          \left(1+\max\{1/2,L^{-1/(qs)}\}\right)^s.                      \tag{4}
```
For consecutive native powers of degree $d$ in one stream one may use $s=d$, $q=\lfloor m/d\rfloor$ whenever $m\ge d$. The same inequality holds with any available disjoint independent sets in the rational signed-relation space directly at the prime.

At a failed raw test with $k=6$, the native lift has $\mathbb Q(\alpha^k)=\mathbb Q(\alpha)$ and degree $d\ge56$. The augmented failure at $k=5$ gives the same two properties. If $m<d$, all $m$ sites in a stream are independent, and (3) would give $|S|\ge(3/2)^mL>L^{5/4}$ since $L\le2^m$. Thus $m\ge d$ at a failure. Taking $s=d$ gives $2^m\ge L\ge(3/2)^{4d}$. The integer comparison $3^{224}>2^{355}$ proves $m\ge132$ whenever $d\ge56$. The resulting prime-width cutoffs in the introduction follow by taking $m=\lfloor a/k\rfloor$. [Native degree and field equality at six](a-measure-bound-at-a-failure-of-the-two-class-test-at-six.md) · [Augmented test at five](the-primitive-degree-at-a-failure-of-the-augmented-fifth-stride-test.md)
