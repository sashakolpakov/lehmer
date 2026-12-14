# One list of ordinary subsets and its collision polynomial

At width $a$ write $W_w(T)=\sum_{i<a}w_iT^i$ for a binary word $w$. At a scalar $z$ let $p_z$ be the probability that two independent uniform words have the same sum at $z$. Its collision entropy in bits is $H_2(z)=-\log_2 p_z$. At every sufficiently large width there is **one ordering of all binary words** with the following properties. In the first $N$ words let $C_z(N)$ be the number of unordered pairs of different words giving the same ordinary sum. Simultaneously for every $1\le N\le2^a$ and every nontorsion algebraic unit $z$,
```math
                  2C_z(N)\le 4\big(N\sqrt{p_z}+4a\big)^2.                  \tag{1}
```
The same ordering works for all the eligible prime-field inputs at that width, by transfer of their complete signed collision partitions. The ordering can be selected by a finite search at each width. [Prime-field lifting and finite census](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

There is also a two-sided estimate. Write $p_{z,N}=(N+2C_z(N))/N^2$, the collision probability when sampling from the first $N$ words with replacement. The ordering may be chosen to satisfy
```math
   \tfrac14\max(p_z,1/N)\le p_{z,N}\le 6\max(p_z,1/N)
                         \qquad(N\ge(40a)^2).                             \tag{2}
```
Thus one prefix of the list recovers $\min(H_2(z),\log_2 N)$ to within three bits simultaneously at every input. At least $\min(N,1/p_z)/6$ different ordinary subset sums occur on that prefix. If $H_2(z)-\log_2 N\ge\epsilon a$ and $N\ge2^{\eta a}$ for fixed positive $\epsilon,\eta$, (1) shows that an exponentially small fraction of the sampled words share their sum with another sampled word. A dissociated set of $b$ sites gives $H_2(z)\ge b$ by conditioning on all other sites.

## Counting the coincidences in a random order

There are at most $1+a3^a$ native signed collision partitions. Any nontrivial one has a monic irreducible marked polynomial dividing a nonzero signed word of degree less than $a$. Every such word has at most $a$ irreducible factors, and conjugates give the same partition. The collision-free partition accounts for the extra one.

Fix one partition and write its output probabilities as $p_i$, so that $p=\sum_i p_i^2$. Start with a uniform random permutation of the binary words. For $r=2a$ and all sufficiently large $a$,
```math
               \mathbb E(2C(N))^r\le 2\big(N\sqrt p+2r\big)^{2r}.          \tag{3}
```
Expand the left side over ordered lists of $r$ ordered pairs of different sample indices. There are $2r$ index slots. If $l$ repeat earlier indices, the number of lists is at most $\binom{2r}{l}(2r)^l N^{2r-l}$, by choosing which slots repeat, their earlier slots and the first occurrences. The edges on the $v=2r-l$ distinct indices have components of size at least two. With independent uniform words, a component of size $s$ has collision probability $\sum_i p_i^s\le p^{s/2}$. Independence between components gives a bound $p^{v/2}$. A random permutation at the $v$ specified indices has the distribution of independent words conditioned to be different. The latter event has probability at least $1-\binom{2r}{2}2^{-a}\ge1/2$. Summing over $l$ proves (3). Markov's inequality bounds the probability of violating (1) by $2\cdot4^{-r}$. Even after multiplying by $2^a(1+a3^a)$ this tends to zero.

For the lower estimate, define $g(w)=p_i/\sqrt p$ when word $w$ has output $i$. It lies in $[0,1]$ and its population mean is $\sqrt p$. The average of a product of $N$ different population values of $e^{-g}$ is at most the $`N`$th power of their arithmetic mean. This is the elementary symmetric mean inequality, which also follows by successively replacing two nonnegative values by their common average while holding their sum fixed. Using $e^{-g}\le1-(1-e^{-1})g$ gives
```math
  \Pr\!\left[\sum_{j\le N}g(w_j)\lt N\sqrt p/2\right]
         \le \exp\big(-(1/2-e^{-1})N\sqrt p\big).
```
If $p\ge1/N$ and $N\ge(40a)^2$, the exponent is less than $-5a$. A union bound over the same partitions and prefix lengths gives positive probability for all these lower bounds and (1) together. Let $q_i$ be the empirical output probabilities on the prefix. On this event $\sum_i q_i p_i\ge p/2$, so Cauchy–Schwarz gives $\sum_i q_i^2\ge p/4$. Always $\sum_i q_i^2\ge1/N$. The upper bound in (2) follows from (1) and $4a/N\le1/(10\sqrt N)$.

## One integer polynomial from the sampled words

Fix $0<\kappa<1$ and take $N=\lfloor2^{\kappa a}\rfloor$. For any $N$ distinct binary words form the nonzero polynomial
```math
      V(T)=\prod_{1\le i\lt j\le N}\big(W_{w_i}(T)-W_{w_j}(T)\big).
```
Its degree is at most $(a-1)\binom N2$. If $P$ is the monic irreducible polynomial of $z$, its multiplicity satisfies
```math
                   C_z(N)\le v_P(V)\le(a-1)C_z(N).                        \tag{4}
```
Each colliding pair contributes a factor of multiplicity between one and $a-1$. For $R=10aN$ let $E$ be the monic squarefree part of $\gcd(V,V',\ldots,V^{(R)})$, with $T$ and the cyclotomic factors removed. In characteristic zero this selects exactly the noncyclotomic unit factors with multiplicity greater than $R$, since every nonmonomial factor of any signed word is a unit factor after monic normalization.

**A sufficient arithmetic bound for the uniform question.** Suppose there is a fixed $\kappa>0$ and an unbounded sequence of widths with a choice of $N$ words and one positive $h_a=o(a)$ at which $E$ has at most $B$ irreducible factors whose nonconstant exponents have gcd $h_a$. Then every nontorsion unit satisfies
```math
                         \ln M\ge\frac{\kappa\ln2}{u_{B+1}}
                               \ge\frac{\kappa\ln2}{2(B+1)},
```
where $u_j$ lists the totients of the squarefree positive integers in increasing order with repetitions. Conversely a uniform gap allows some fixed $\kappa>0$ and choices with $E=1$ at all sufficiently large widths. The sufficient implication holds for **any** proposed word lists.

Indeed fix an irreducible nontorsion unit polynomial $P$ with $H=\ln M(P)<\kappa\ln2$ and a root $z$ of $P(T^h)$. For some $\epsilon>0,c_P>0$ and every $h\le c_Pa$, the total number of distinct endpoints at $z$ is at most $\exp[(\kappa\ln2-\epsilon)a]$. This follows by splitting the sites into their $h$ residue classes and using the power-basis lattice count at a root of $P$ on each sufficiently long class. Cauchy–Schwarz gives $N+2C_z(N)\ge N^2/\exp[(\kappa\ln2-\epsilon)a]$ for every list. Thus $C_z(N)>10aN$ for large $a$, so $P(T^h)\mid E$ by (4) and separability. Applying the squarefree-twist argument for $B+1$ distinct normalized sources gives the claimed bound. In the converse direction a uniform gap gives an absolute positive lower bound for the dissociated fraction, hence for $H_2/a$. Choose $\kappa$ below that bound and the ordering from (1). Then $C_z(N)\le8N$ for large $a$ at every native input, so $E=1$. The unresolved step is a bounded count at one sublinear gcd for lists of a fixed positive rate. [Source normalization, twist count and finite row bounds](counting-common-factors-with-one-prescribed-exponent-gcd.md) · [Native selection from a measure gap](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

The parity test on common factors also applies directly to this one polynomial. In that test replace its raw common squarefree polynomial by the squarefree derivative gcd just constructed, before discarding cyclotomic factors or $T$. Every factor has degree below $a$. The small-measure substitution product still divides it and the same cyclotomic cleanup costs degree less than $4a$. An odd resulting integer resultant along unbounded rows would give $\ln M\ge\kappa\ln2$. [Cyclotomic parity criterion](a-single-cyclotomic-parity-test-for-the-common-exceptional-factors.md)

For a finite example take all sixteen words of width four. At the positive root of $T^2-T-1$ there are twelve endpoints and four colliding pairs. At $T=1$ there are five endpoints and 27 colliding pairs, while the factor $T-1$ has multiplicity 28 in the product. This checks both the relation to ordinary collisions and the distinction between pair count and zero multiplicity.
```gp
words=vector(16,b,sum(i=0,3,bittest(b-1,i)*x^i));
V=prod(i=1,16,prod(j=i+1,16,words[j]-words[i]));
stats(P)={my(Y=apply(w->w%P,words));[#Set(Y),sum(s=1,16,sum(t=s+1,16,Y[s]==Y[t])),valuation(V,P)]};
if(poldegree(V)!=272||stats(x^2-x-1)!=[12,4,4]||stats(x-1)!=[5,27,28],error("pair counts and multiplicities"));
```

## Deterministic compression to one signed difference per comparison

A second construction samples ordered **pairs** of subsets. It achieves a smaller polynomial and an absolute error in each multiplicity that is independent of the size of the sample. There is a deterministically constructible ordering of all $4^a$ ordered word pairs. For a dyadic prefix length $M$ form $B_M$ by multiplying the monic squarefree parts of its nonzero differences, replacing a zero or a nonzero constant difference by one. For every native irreducible $P$ of degree $d$ and every dyadic $1\le M\le4^a$ this same ordering satisfies
```math
 \deg B_M\le (a-1)M,\qquad
 \left|v_P(B_M)-M\big(p_z-2^{-a}\big)\right|\le\frac{4(a-1)}d,
 \qquad P(z)=0.                                                        \tag{5}
```
The subtracted term counts pairs of identical words, which coincide at every scalar. This bound controls each individual multiplicity even when the true number of coincidences is exponentially large.

For a proof make one column per ordered pair, with a one on each irreducible row dividing its nonzero difference; identical words have an empty column. Weight the rows by their degrees. The total weight on each column is at most $a-1$. Split any even list of columns into two equal halves by grouping the columns in pairs and choosing one of each. For each paired pair of columns write $b_j$ for their vector difference. This signed vector has total absolute row weight at most $2(a-1)$. Begin with fractional choices $x_j=1/2$. As long as some choices are fractional, preserve the weighted choices on every row $P$ that still has more than $2(a-1)/d$ fractional indices with nonzero entries. Each such row uses more than $2(a-1)$ units of incidence weight. There are fewer preserved rows than fractional variables by the column bound. A rational nonzero null vector on the fractional variables therefore keeps all the required row sums unchanged. Move along it until at least one more choice hits zero or one. Each row is preserved until its release, after which its total possible error is at most $2(a-1)/d$. The same error bound holds on the complementary half. This proves the claimed equal split; at $a=1$ the columns are empty after ignoring monomials or constants as appropriate, and (5) for nontorsion factors is immediate.

Repeat this split inside the first half down to one column, ordering the successive nested halves as dyadic prefixes. A row count in a child differs from half its parent count by at most $2(a-1)/d$. The errors form a geometric sum bounded by $4(a-1)/d$. At the full length the count is exactly $4^a(p_z-2^{-a})$, proving (5). The construction can use only rational polynomial gcds to obtain the incidence rows. Refine the monic squarefree differences into a pairwise coprime basis by splitting at every nontrivial gcd. The irreducibles within one final basis polynomial have identical incidence. Weight that row by its full degree, which gives at least the asserted accuracy for each individual factor. Constructing the ordered comparisons uses the full finite population; the degree estimate in (5) concerns the resulting certificate.

For any native $P$ with $a\ge d$, (5) and the finite lattice bound give
```math
 \ln M(P)\ge
 \frac{\ln M-\ln\big(v_P(B_M)+4(a-1)/d+M2^{-a}\big)-d\ln(6a)}a .
```
Here the integer $M$ is the prefix size and $M(P)$ is Mahler measure. Indeed the inverse population collision probability lower bounds the number of distinct endpoints, which is at most $(6a)^d M(P)^a$.

For the uniform problem choose $M=2^{\lfloor\kappa a\rfloor}$, and take the squarefree part of the derivative gcd of $B_M$ through order $5a$, discarding monomial and cyclotomic factors. One bounded count at an exponent gcd $h_a=o(a)$ on unbounded widths gives the same gap $\kappa\ln2/u_{B+1}$ as above for these constructed lists (or lists satisfying (5)). In fact $H_2(z)\ge\kappa a$ gives $v_P(B_M)\le1+4(a-1)/d\le5a$. Conversely a source with too few endpoints at a root of $P(T^h)$ has $p_z\ge1/Y$. For $1\le h\le c_Pa$ as above, (5) then forces the multiplicity of each marked factor to grow exponentially, above $5a$. The squarefree-twist and single-parity arguments apply without change. This reduces the certificate degree to $(a-1)2^{\lfloor\kappa a\rfloor}$ and the number of required derivatives to $5a$. Bounding the exceptional factors in these explicitly balanced samples remains open.

A variant uses the **raw differences** in the output product, replacing zero differences by one. For a gcd-only construction refine the squarefree multiplicity levels of each input difference into a common coprime basis, so each basis row has a single multiplicity in each column. Put the ordinary multiplicity $v_P(F)$ on each nonzero entry of the original incidence matrix. The column bound still holds by degree additivity. In the splitting proof preserve a row as long as the sum of absolute values of its still-fractional entries exceeds $2(a-1)/d$. The same degree charge and geometric sum apply. The resulting raw prefix product has multiplicity within $4(a-1)/d$ of $M R_P$, where $R_P$ is the full-population mean multiplicity when identical words contribute zero. One has
```math
 p_z-2^{-a}\le R_P\le\frac{a-1}{d}(p_z-2^{-a})
```
for $d\le a-1$; for larger $d$ both quantities vanish. Thus $H_2(z)\ge\kappa a$ bounds the raw prefix multiplicity by $5(a-1)/d$. All the sufficiently small sources still produce exponentially large multiplicities. The single derivative gcd through order $5a$ works for this deterministically balanced product of raw differences as well.

## A nested binary linear checksum

If a linear remainder is preferred, use a single invertible $a$-by-$`a`$ binary matrix with $A_t$ its first $t$ rows. For a support $S$ let $f_z(S)$ be the fraction of all signings on $S$ that return to zero at $z$, including $f_z(\varnothing)=1$. The symmetric difference of two independent binary words is a uniform support and its signs are independent conditional on the support. Hence $\sum_S f_z(S)=2^{a-H_2(z)}$. Define $W_t(z)=\sum_{A_t S=0} f_z(S)$. For each width a matrix can be fixed so that simultaneously over all inputs and $t$,
```math
 \max(0,a-t-H_2(z))\le\log_2 W_t(z)
      \le \max(0,a-t-H_2(z))+1+\lceil\sqrt{2a}\rceil
```
for all sufficiently large $a$. This probes only $2^{a-t}$ supports. The lower bound holds for every matrix because the joint collision probability of endpoint and checksum is $2^{-a}W_t(z)$, and splitting each endpoint into up to $2^t$ buckets reduces collision probability by a factor of at most $2^t$.

For the upper bound take a random invertible matrix and set $r=\lceil\sqrt{2a}\rceil$, $M=2^{a-H_2(z)-t}$. Any linearly independent $r$-tuple of supports lies in the kernel with probability at most $2^{-tr}$ by sampling an ordered independent tuple of images. Thus its total expected $f_z$-weight, summed over all independent tuples in the kernel, is at most $M^r$. If $W_t(z)>2^{r+1}\max(1,M)$, any fewer than $r$ previously chosen supports span a space of weight at most $2^r$ since $0\le f_z\le1$. The weighted number of independent tuples then exceeds $(2^r\max(1,M))^r$ by successive choice. The probability is at most $2^{-r^2}$, sufficient for a union bound over all partitions and $a+1$ truncations.
