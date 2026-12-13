# A cyclotomic resultant test for the components sharing one binary partition

Fix $0<\delta<1/2$. For each prime $p$ put $n=\lfloor\log_2p\rfloor$. The vertices are the $x\in\mathbb F_p^\times$ of order greater than $(\log p)^2$ for which the binary subset sums of $1,x,\ldots,x^{n-1}$ take at most $p^\delta$ values. Join two vertices if $x^a=y^b$ for nonzero exponents of magnitude at most $(\log p)^2$. Let $J_p(\delta)$ be the maximum, over labeled width-$`n`$ binary-word partitions, of the number of connected components containing a vertex with that partition. Take the maximum to be zero if the graph is empty.

At this **same** $\delta$, the following are equivalent.

1. $J_p(\delta)$ is bounded by a constant on a set of primes of relative density one.
2. The total number of components is bounded by a constant on a set of primes of relative density one.
3. A sequence of integers $A_m(\delta)$ computed from finite binary words, rational polynomial factorizations and cyclotomic resultants is bounded.

The sequence has an ordinary limit in the nonnegative integers together with infinity. If it tends to infinity, then for each $R$ a single fixed irreducible polynomial supplies more than $R$ components with exactly the same partition on a set of primes of positive lower relative density. The polynomial may depend on $R$. This tests an individual conjugacy orbit even when the small native support exponent at the specified $\delta$ is the only information available. Earlier results treated the failure of Lehmer's conjecture and the Boyd–Mossinghoff specialization separately, or bounded the number of different irreducible polynomials that share a partition. [Earlier single-partition graph bounds](the-entire-small-support-spectrum-in-one-prime-cycle-at-full-width.md#the-same-word-partition-in-arbitrarily-many-components) · [Comparison of different minimal polynomials](what-one-binary-partition-determines-about-its-algebraic-sources.md) · [Earlier prime-mean estimates](../2026-12-11/how-often-many-distinct-slow-multiplicative-lines-occur.md)

## Counting the lines of one polynomial

A rational multiplicative line is a one-dimensional rational subspace of $\overline{\mathbb Q}^\times/\mu_\infty$, written additively. Let $P$ be a monic irreducible noncyclotomic unit polynomial of degree $d$. Write $c(P)$ for the number of lines meeting its conjugate roots. Define

```math
 R_-(Z)=\mathop{\mathrm{Res}}_T(P(T),P(ZT)),\qquad
 R_+(Z)=\mathop{\mathrm{Res}}_T(P(T),T^dP(Z/T)).
```

For either sign let $E_\pm$ be the total degree, **with multiplicity**, of the cyclotomic part of $R_\pm$. Then

```math
 c(P)=\frac{d^2}{E_-+E_+},\qquad
 E_\pm=\sum_{\substack{1\le j\le2d^4\\\varphi(j)\le d^2}}
            \varphi(j)\,v_{\Phi_j}(R_\pm).
```

The product formula for each resultant gives one zero for every ordered pair of conjugates. For $R_-$ it is their ratio and for $R_+$ it is their product. A torsion value of order $j$ lies in their joint field of degree at most $d^2$, so $\varphi(j)\le d^2$ and $j\le2\varphi(j)^2\le2d^4$. The inequality follows from the prime-power formula for $\varphi$, with only the prime power $2$ contributing a factor less than one to $\varphi(j)^2/j$.

All conjugates have the same positive absolute logarithmic height. If $\alpha_i^a/\alpha_j^b$ is a root of unity then $|a|=|b|$, so their ratio or product is torsion. The two conditions are disjoint since $\alpha_i$ is nontorsion. Thus $E_-+E_+$ counts ordered pairs on the same line. Galois transitivity makes the size of every line fiber the same, giving the formula. For a reciprocal $P$, inversion permutes the roots, so $E_+=E_-$ and $c(P)=d^2/(2E_-)$. For example, $T^3-T-1$ has $(E_-,E_+)=(3,0)$ and Lehmer's degree-ten polynomial has $(E_-,E_+)=(10,10)$. Their conjugates occupy three and five lines, respectively.

One can also compute $c(P)$ as a degree using one element of the rational algebra $\mathbb Q[T]/P$. Put $L=(2d^4)!$ and $s=T^L+T^{-L}$ in that algebra. Then

```math
 c(P)=[\mathbb Q(s):\mathbb Q].
```

Indeed $u+u^{-1}=v+v^{-1}$ holds exactly when $u=v$ or $u=v^{-1}$. Raising two conjugates to the power $L$ kills every torsion ratio or torsion product in the preceding count. Conversely equal or inverse $L$-th powers put the original roots on the same line. The conjugates of $s$ therefore correspond bijectively to the conjugate lines of $P$. For a proposed upper bound $R$, express $1,s,\ldots,s^R$ in the rational power basis of $T$ and use these columns to form the matrix $V$. The single nonnegative integer $\det(V^{\mathsf T}V)$ is zero exactly when $c(P)\le R$. All coordinates are integral because $P$ is monic with unit constant term. A common factorial using the degree bound $u$ from the next section works simultaneously for its whole catalogue. This gives a determinant criterion without requiring that the ordinary complex traces of powers form a positive pairing.

## Recovering source factors from a single partition

Write $S_m(z)$ for the values at $z$ of the width-$`m`$ binary polynomials. Set $T_m=\lfloor2^{m\delta}\rfloor$ and $u=\lfloor\log_2 T_m\rfloor+1$, so $u\le m$. For a proposed partition $\Pi$ with at most $T_m$ parts, take the monic gcd of the differences of distinct words in the same part. At least one such signed difference is supported in the first $u$ positions by pigeonhole. Remove all powers of the variable and take the squarefree part, giving $G$. Choose one binary polynomial $F_i$ from each part. Remove from $G$ all its cyclotomic factors and every irreducible factor dividing $\prod_{i<j}(F_i-F_j)$. Denote the result by $G_\Pi$.

The irreducible factors of $G_\Pi$ are exactly the minimal polynomials of the nontorsion algebraic units realizing $\Pi$. Indeed, the gcd imposes all within-part equalities while the product tests all between-part inequalities. The first signed difference, with its initial zero coefficients stripped, has leading and constant coefficients in $`\{-1,1\}`$, so all the nonzero roots of $G$ are units. In particular $\deg G_\Pi<u$. Starting from one signed difference of this short width, at most $u-1$ further equality witnesses suffice for the gcd: each witness that changes it strictly lowers its degree. One unequal pair per unwanted irreducible factor suffices for the subsequent between-part tests. This bounds the number of witnesses in a certificate, while finding them can still require inspecting many words. [Earlier prime-field gcd for preserving collisions](../../solved-conjectures/research/lehmer-mahler-measure/how-many-multipliers-can-preserve-the-same-binary-collisions.md)

At any prime where the graph has exact native labels and its components are their lines, the number of components realizing an observed slow partition $\Pi$ is at most $\sum_{P\mid G_\Pi} c(P)$, summing distinct irreducibles. Here one can use the actual cutoff $T=\lfloor p^\delta\rfloor$ for the prefix pigeonhole argument. A line shared by multiple polynomials contributes only once to the graph. [Exact lifting and the ordinary graph](the-entire-small-support-spectrum-in-one-prime-cycle-at-full-width.md#consequence-for-ordinary-geometric-progressions)

## The finite sequence and its limit

Define $A_m(\delta)$ as the maximum of $c(P)$ over the factors of all $G_\Pi$ with at most $T_m$ parts, with empty maximum zero. One can bypass enumeration of partitions. Factor the signed polynomials on the first $u$ positions, discard zero roots and cyclotomic factors, and retain each distinct irreducible $P$ for which the number of distinct binary word remainders modulo $P$ at width $m$ is at most $T_m$. Apply the resultant formula to these factors. Pigeonhole and the gcd characterization show that these two finite procedures agree.

For a root $\alpha$ let $b(\alpha)=\lim_{m\to\infty}\log_2|S_m(\alpha)|/m$. Submultiplicativity makes this limit equal to the infimum. Define $A_\delta$ to be the supremum of $c(P)$ over nontorsion unit roots with $b(\alpha)<\delta$, with empty supremum zero. Then

```math
 \lim_{m\to\infty}A_m(\delta)=A_\delta .
```

Indeed $|S_m(\alpha)|\ge 2\cdot2^{(m-1)b(\alpha)}$. If $b(\alpha)\ge\delta$, this exceeds $2^{m\delta}$ since $\delta<1$. Thus every retained factor has rate strictly below $\delta$, including at the cutoff. Conversely every fixed source with rate strictly below $\delta$ is retained for all sufficiently large $m$. For each integer $r\le A_\delta$ attained or exceeded by one source, this gives $A_m(\delta)\ge r$ eventually. This proves the limit, with eventual equality when it is finite. [Shared-digit lower bound](../../solved-conjectures/research/lehmer-mahler-measure/one-shared-digit-in-binary-subset-sums.md#counting-along-the-cut)

## Passing between a single orbit and the prime graph

Let $N_\delta$ be the number of rational lines containing a nontorsion unit of rate strictly below $\delta$. We first show that $A_\delta$ is finite exactly when $N_\delta$ is finite. Every conjugate has the same native partition and rate, so $c(P)\le N_\delta$ for each eligible $P$. Conversely, the atom estimate gives $I(H)\le b(\alpha)\log 2$ at $H=\log M(\alpha)$, where $I$ is strictly increasing. In fact $H<\log2$ throughout our range, since $I(\log 2)>(1-2^{-2})/2=3/8>(\log 2)/2$ by the positive series for $I$. [Atom estimate and its positive series](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Partition the conjugates by torsion ratio, and write $t=E_-/d$ for the common class size. The product of the roots in the class of $\alpha$ is a torsion multiple of $\alpha^t$. Products of distinct classes have nontorsion quotients and are permuted transitively, so this product has degree $d/t$ and the same logarithmic Mahler measure as $\alpha$. Each line contains at most two such classes by equality of heights. Thus $d/t\le2c(P)$. A bound on $A_\delta$ supplies a bound on the degrees of these products as well as their Mahler measures. Only finitely many monic integral polynomials occur by the coefficient bound, and each original line contains its class product. Hence $N_\delta$ is finite. [Conjugate-class normalization](bounded-mahler-measure-in-short-multiplicative-relations.md#counting-conjugate-tuples)

Outside a density-zero set, every slow mark has a label with the same partition, and labels on the same line occupy at most one component. Its rate must be strictly below $\delta$: the shared-digit bound at $b(\alpha)\ge\delta$ gives $|S_n(\alpha)|\ge2\cdot2^{(n-1)\delta}>2^{1-2\delta}p^\delta$. Consequently the total component count is at most $N_\delta$ there. [Full-width graph theorem](the-entire-small-support-spectrum-in-one-prime-cycle-at-full-width.md#consequence-for-ordinary-geometric-progressions) · [Critical exponent for the total count](the-critical-support-exponent-for-independent-slow-multipliers.md#from-native-lines-to-prime-field-marks)

If $A_\delta>R$, fix one eligible $P$ with more than $R$ conjugate lines. Take primes splitting completely in its normal closure, a set of positive density. All conjugates have the same native partition and, eventually, support at most $p^\delta$ by strictness of their common rate. For any nonzero evaluation of a signed word at a conjugate, the absolute norm is at most $n^d e^{(n-1)H}<p$ for large $p$ because $H<\log2$. Thus every conjugate reduction has exactly the native labeled partition. Choose one conjugate on each of $R+1$ lines. Outside a density-zero subset they have order greater than $(\log p)^2$ and no two satisfy a short common-power equation. Indeed, at $Y<p\le2Y$ there are $O_R((\log Y)^4)$ nonzero integer norms to consider, from powers equaling one and the differences of powers from distinct lines. Each has log absolute value $O_P((\log Y)^2)$. On the density-one set where the full graph is a disjoint union of cliques, the surviving vertices therefore lie in different components even allowing paths through other marks. This proves the three equivalences. In the finite case the argument supplies the lower bound $A_\delta$ and the upper bound $N_\delta$ on the smallest possible density-one bound for $J_p(\delta)$. Equality of these two integers is not required. [Earlier splitting-prime witnesses](../../solved-conjectures/research/lehmer-mahler-measure/multiplicative-relations-between-multipliers-with-the-same-binary-partition.md) · [Finite representatives on each line](../2026-12-11/the-limiting-sizes-of-all-slow-multiplicative-classes-in-a-prime-field.md)

There is an explicit conversion of a component bound into a Mahler bound. For every monic irreducible nontorsion unit polynomial $P$, the conjugate-class product above has degree at most $2c(P)$ and measure $M(P)$. Dimitrov's house bound for that algebraic integer therefore gives

```math
 c(P)\log_2 M(P)\ge\frac18 .
```

If $J_p(\delta)\le R$ on density-one primes for an integer $R\ge1$, then every nontorsion algebraic unit satisfies $\log_2 M(\alpha)\ge\min(\delta,1/(8R))$. Indeed the embedding lattice bound gives $b(\alpha)\le\log_2 M(\alpha)$. At $\log_2 M(\alpha)<\delta$ the single-orbit lower bound gives $c(P)\le R$ and the displayed estimate applies. When $R=0$ the resulting lower bound is $\delta$. [Dimitrov's Schinzel–Zassenhaus theorem](https://annals.math.princeton.edu/articles/22975) · [Embedding bound for binary words](../../solved-conjectures/research/lehmer-mahler-measure/counting-multipliers-in-one-interval-of-binary-subset-sum-sizes.md#interpolating-between-native-support-sizes)

## One resultant in the small-exponent range

At $0<\delta\le33/100$ every retained $P$ is reciprocal. Indeed let $\theta$ be the real root of $T^3-T-1$. We have $\theta>33/25$, so $1-\theta^{-2}>464/1089$. The first four terms of the positive series give

```math
 I(\log\theta)>
 \sum_{j=1}^4\frac{(464/1089)^j}{2j(2j-1)}
 >\frac{231}{1000}>\frac{33}{100}\log2.
```

Smyth's theorem gives $M(P)\ge\theta$ for a nonreciprocal irreducible nontorsion unit polynomial. This contradicts $I(H)\le b(\alpha)\log2<\delta\log2$. Thus the finite test uses only $R_-$ in the entire range up to the proven upper bound $0.328186033$ for the critical exponent. A uniform bound for the test at some positive exponent in that range, or a proof that it diverges at every positive exponent, remains open. [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169) · [Bound for the critical exponent](the-critical-support-exponent-for-independent-slow-multipliers.md#the-integral-giving-the-upper-bound)

