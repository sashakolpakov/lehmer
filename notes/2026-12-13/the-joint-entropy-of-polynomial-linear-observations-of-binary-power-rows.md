# The joint entropy of polynomial linear observations of binary power rows

Let a nontorsion algebraic unit $\alpha$ of degree $d$ and logarithmic Mahler measure $H$ reduce to $x\in\mathbb F_p^\times$ at an odd prime. Put $\beta=\alpha^q$, $K=\mathbb Q(\alpha)$, $K_0=\mathbb Q(\beta)$, $e=[K:K_0]$, $d_0=d/e$ and $G=\ln M(\beta)=qH/e$. For integers $q,w\ge1$ take $q$ independent fair ordinary rows $A_i=\sum_{j<w}B_{ij}\beta^j$. Neglecting an incomplete last column of sites, the original consecutive word is $\sum_{i=1}^q \alpha^{i-1}A_i$.

Consider any finite tuple $Z=(\sum_i c_{ai}(\alpha) A_i)_a$, where the integer polynomials $c_{ai}$ have degrees at most $L$ and coefficient one-norms at most $B\ge1$. Let $r$ be the rank over $K_0$ of its $q$ columns in $`K^{\#\{a\}}`$. Irrespective of the number of observations, every Rényi entropy $H_\lambda(Z)$, from log support at order zero through negative log peak at infinity, satisfies

```math
 r w I(G)\le H_\lambda(Z)\le
 r\left[\left(w-1+\frac{L+e-1}{q}\right)G+d_0\ln(3qweB)\right].      \tag{1}
```

Here $`I(G)=v\mathop{\mathrm{arctanh}}(v)-G`$ with $v=\sqrt{1-e^{-2G}}$, and $I(G)=G-O(G^2)$ as $G\downarrow0$. The same inequalities hold for the actual tuple of residues at $x$ whenever

```math
          d\ln(qwB)+(q(w-1)+L)H<\ln p.                                 \tag{2}
```

For example take $m=\lceil\log_2p\rceil$, $w=\lfloor m/q\rfloor$, $H\to0$ and $d\ln m=o(mH)$. For fixed $q,L,B$ and every subtuple the entropy is $(r+o(1))mH/e$. Thus after normalization by $mH/e$, joint linear observations satisfy precisely the rank formula at leading order, including the dependencies of overlapping readings. For $e=1$ any fixed invertible mixing of the rows with bounded polynomial coefficients has total correlation $o(mH)$, the difference between the sum of the marginal Shannon entropies and their joint entropy. [Critical marks and disjoint power rows](which-disjoint-power-lanes-retain-the-diameter-of-the-full-binary-word.md)

## A finite estimate independent of the number of readings

Condition on all but $r$ rows whose columns are independent over $K_0$. The remaining map is injective on the row values, since all these values are in $K_0$. Their largest individual atom is at most $\exp(-wI(G))$, so even the largest conditional atom of the joint reading is at most $\exp(-rwI(G))$. This proves the lower bound. [Finite binary atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

The $e$ functions $`z\mapsto\mathop{\mathrm{Tr}}_{K/K_0}(\alpha^jz)`$, $0\le j<e$, span the $K_0$-dual of $K$ by the nondegeneracy of the trace pairing and the power basis. Applying them in each output coordinate gives enough functions to select $r$ which determine the whole tuple on its column span. These selected trace values are algebraic integers of $K_0$. For any embedding $\sigma$ of $K_0$ the $e$ possible images of $\alpha$ above it all have modulus $|\sigma\beta|^{1/q}$. Consequently the absolute value in that embedding of any one selected trace reading is bounded by

```math
            R_\sigma=qweB\max(1,|\sigma\beta|)^{w-1+(L+e-1)/q}.
```

The exponent is nonnegative. Two distinct integers of $K_0$ differ by an element of absolute norm at least one. Rescaling the conjugate intervals and complex disks by $R_\sigma$ therefore gives separation at least $(\prod_\sigma R_\sigma)^{-1/d_0}$ in the maximum norm, with complex embeddings counted separately in the product. Packing gives at most $3^{d_0}\prod_\sigma R_\sigma$ values per reading. Multiplication over the $r$ selected readings gives the upper bound. A zero column rank gives a constant tuple.

Any difference of two individual outputs has a polynomial representative of degree at most $q(w-1)+L$ and coefficient one-norm at most $qwB$. At a nonzero native difference its absolute norm is bounded by the exponential of the left side of (2). A modular equality would make this norm divisible by $p$. Thus under (2) equality of any selected outputs has the same partition of binary tapes before and after reduction.

More generally $q$, $L$, $B$ and the number of readings may vary. Provided $G\to0$, $L+e=o(qw)$ and $d_0\ln(3qweB)=o(wG)$, (1) gives $H_\lambda(Z)=(1+o(1))r wG$ uniformly over the order and the whole coefficient class, with rank zero interpreted separately. For instance under the preceding $m,d,H$ assumptions, polynomially bounded $B$, $q=o(m)$ and $L=o(m)$ ensure these estimates and (2) whenever $qH/e\to0$. The error is relative also for growing positive rank. Field indices with $qH/e$ bounded away from zero are covered by the finite inequality (1).

## A parity contribution below the leading scale

For disjoint binary lists in a torsion-free lattice let $U,V$ denote their independent fair sums. If $R$ is the rational rank of their union, then

```math
          2 H_1(U+V)\ge H_1(U)+H_1(V)+R\ln2 .                           \tag{3}
```

The pair $(U+V,U-V)$ determines both independent inputs. Its two marginals have the same entropy, by complementing all the bits of the second list and translating. They share their residue modulo $2\Lambda$, where $\Lambda$ is the integer span of the union. This residue is uniform on a group of size $2^R$: the digit columns span $\Lambda/2\Lambda$ and their coefficients are independent fair bits. Mutual information bounds the entropy of this shared reading from below. This proves (3).

Suppose the coefficient matrix has $b\ge1$ pairwise disjoint column bases, each with $r$ columns. Retain $2^k$ of the bases, where $k=\lfloor\log_2 b\rfloor$. Each basis gives an injective copy of $r$ independent row values. The rational rank of its digit columns is $r\min(w,d_0)$, by column independence over $K_0$. Every larger union of these bases has at least this rational rank. Apply (3) along a balanced binary tree merging the bases, and restore any discarded independent summands by convolution. This gives the Shannon bound

```math
 H_1(Z)\ge r H_1(A_1)+\tfrac12 k r\min(w,d_0)\ln2 .                   \tag{4}
```

For the original consecutive word every $e$ consecutive row scalars form a column basis. Thus (4) applies with $r=e$ and $b=\lfloor q/e\rfloor$. In particular when $e=1$ and $w\ge d$, the ordinary Shannon entropy exceeds the single-row entropy by at least $d\lfloor\log_2 q\rfloor\ln2/2$. Under (2) the same bound holds at the prime. A reflected Gaussian argument previously gave related dimension terms for ordinary peak and collision entropies. [Reflected Gaussian estimate](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

There is a version of (3) directly in the odd prime field without a lifting hypothesis. Let $C$ be the binary linear span of all bitwise differences of pairs of tapes that have the same endpoint on the two lists together, and put $`s=\mathop{\mathrm{codim}} C`$. The coset of the input tape modulo $C$ is a uniform $s$-bit function of its endpoint. Complementing all bits of the second list adds a fixed coset. Hence the same $s$ bits are determined by the sum and by the difference. The pair of readings recovers the two component endpoints because two is invertible in the field. This proves (3) with $s$ in place of $R$ using only original prime-field word comparisons.
