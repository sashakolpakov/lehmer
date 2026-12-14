# How few terms a sparse multiplier can leave in a primitive return

Let $\alpha$ be a nonzero algebraic number of infinite multiplicative order. A signed Laurent polynomial $F=\sum_{i=1}^t\epsilon_i X^{e_i}$ is **primitive at $\alpha$** if the exponents are distinct, each $`\epsilon_i\in\{-1,1\}`$, $F(\alpha)=0$, and no proper nonempty subsum vanishes with the given signs. Write $`\|G\|_0`$ for the number of nonzero coefficients after collecting equal powers.

Fix $K\ge1$ and $A>0$. From any finite set of positions one can retain a fraction $c(K,A)>0$ of any nonnegative site weights on a set containing no support of a primitive $F$ for which

```math
   1\le\|D\|_0\le K,\qquad
   \|DF\|_0\le A\big(t/\ln(2t)\big)^{1/5} .                            \tag{1}
```

Here $D$ can be any nonzero complex Laurent polynomial chosen separately for each signed return, including one that vanishes at $\alpha$. Its coefficient magnitudes, its exponents and the gaps in $F$ are unrestricted.

## Recording cancellations in a product

Write $D=\sum_{j=1}^k u_j X^{d_j}$ with $d_1<\cdots<d_k$ and $k\le K$. For given $k,t$ record the signs of the ordered terms of $F$. Sort the $kt$ sums $d_j+e_i$ into increasing order, breaking ties by the index $j$. Within each of the $k$ lists the order is already known. Thus the ordered list of column labels $j$ needs at most $k^{kt}$ choices. Mark the equalities between consecutive entries by at most $2^{kt}$ further choices. Every group of tied sums has coefficient $v\cdot u$ for a row $`v\in\{-1,0,1\}^k`$ determined by the record, since a fixed $j$ occurs at most once in that group.

Specify which of these at most $3^k$ row types are canceled. Their common kernel over $\mathbb C$ has a nonzero vector and is defined over $\mathbb Q$. Choose once for each possible collection of row types one nonzero integer vector $`u'`$ in its kernel. Replacing $u$ by $`u'`$ preserves all the named cancellations and may create others. The replacement polynomial $`D'`$ is nonzero since the $d_j$ are distinct. Its product $`D'F`$ has $`b\le\|DF\|_0`$ surviving labeled groups, with fixed nonzero integer coefficients $c_j$ and exponent forms $L_j=e_i+d_\ell$ given by their first entries. The number of records through this point is $\exp(O_K(t))$.

Partition the $b$ surviving terms at $\alpha$ into minimal vanishing subsums with inherited coefficients. There are at most $b^b$ partitions. Within a part of size $s\ge2$, divide by its first term. The remaining $s-1$ coefficient ratios are fixed and the unknown powers of $\alpha$ belong to the product of $s-1$ cyclic groups. The equation is nondegenerate. At size two it gives at most one relative exponent. At larger sizes the unit-equation bound gives at most $(8(s-1))^{4(s-1)^4(2s-1)}$ ordered tuples. Each tuple determines every exponent difference $L_j-L_{\rm first}$ in the part since $\alpha$ is nontorsion. Summing $O(s^5\ln(2s))$ over the parts costs $O(b^5\ln(2b))$ in logarithmic count, which also absorbs the partitions. [Amoroso and Viada, Theorem 6.2](https://iris.unito.it/retrieve/handle/2318/1944876/1212223/Duke5.pdf#page=27)

## Keeping track of the order of vanishing

Let $m$ be the multiplicity of the zero of $`D'`$ at $\alpha$, taking $m=0$ at a nonzero value. It is at most $k-1$. Indeed, writing $`E=X\,d/dX`$, the equations $`(E^jD')(\alpha)=0`$ for $0\le j<k$ would annihilate the vector with entries $`u'_\ell\alpha^{d_\ell}`$ by the Vandermonde matrix on the distinct $d_\ell$. Record $m$. The product $`D'F`$ vanishes at $\alpha$ to order at least $m+1$.

The recorded parts so far have order at least one and fixed relative exponents. Suppose that all parts have order at least $j$, where $1\le j\le m$. Write each part as $X^{a}H(X)$, with $a$ a reference exponent and the relative polynomial $H$ fixed by the record. Its contribution to the order-$`j`$ Euler derivative at $\alpha$ equals

```math
             \alpha^a\big((E+a)^j H\big)(\alpha)
                         =\alpha^a(E^j H)(\alpha).
```

The equality uses the vanishing of the lower derivatives. Thus the new coefficient $(E^jH)(\alpha)$ is fixed independently of the unknown translation. A zero coefficient means the part already has order at least $j+1$, so retain it. The nonzero contributions sum to zero. Partition them into primitive subsums and record the differences of their reference exponents using the same unit-equation bound. Joining the parts in each subsum gives a new part with fixed relative exponents and order at least $j+1$. The lower Euler derivatives vanish by linearity, and the derivative of order $j$ vanishes by construction. At $\alpha\ne0$ these conditions give the claimed multiplicity. This procedure also permits all contributions to be zero at some stage. After at most $K-1$ additional stages the total logarithmic count is $O_K(b^5\ln(2b))$.

## Why one record gives just one translated support

Take two realizations of the same record, using unprimed exponents $e_i,d_j$ in the first. Write $\delta e_i,\delta d_j$ for the second exponents minus the first. Introduce the Laurent polynomials

```math
     F(X,z)=\sum_i\epsilon_i X^{e_i}z^{\delta e_i},\qquad
     D(X,z)=\sum_j u'_j X^{d_j}z^{\delta d_j}.
```

Terms tied in the original product have the same integer $\delta e_i+\delta d_j$, because both realizations satisfy all recorded ties. Therefore the canceled groups also cancel in $D(X,z)F(X,z)$. In each remaining final part the recorded exponent differences imply that every surviving term has the same exponent of $z$. Its coefficient as a Laurent polynomial in $X$ is divisible by $(X-\alpha)^{m+1}$. Thus this power divides $D(X,z)F(X,z)$.

Specializing $z=1$ gives $`D(X,1)=D'(X)`$ of exact order $m$, so $(X-\alpha)^{m+1}$ cannot divide $D(X,z)$. Since $X-\alpha$ is prime in the Laurent polynomial ring, it divides $F(X,z)$. For every attained integer $\delta e_i$, the terms of $F$ carrying that value thus sum to zero at $\alpha$. Primitivity at the first realization forces all sites to have the same $\delta e_i$. This is a common translation. In particular the record uniqueness permits products $DF$ with many vanishing subsums.

The number of translated shapes at size $t$ is at most $\exp(O_K(t+b^5\ln(2b)))$ when $b$ is an upper bound on the surviving size, hence at most $B^{t-1}$ under (1), with $B=B(K,A)$. For each shape the costs of removing one minimum-weight site from every fitting translate sum to at most the total initial weight, by charging each translate to its least position. Independent site sampling with probability $1/(3B)$, followed by these removals on wholly selected translates, preserves expected fraction at least $1/(6B)$. The same shape count gives a positive fraction on which (1) is excluded even in the union of two translated or reflected copies. [Two-copy selection](how-many-high-doubling-returns-contain-the-same-pair-of-positions.md#excluding-relations-in-the-union-of-two-translates)

## Progressions with arbitrary steps and displacements

Suppose the signed sites of $F$ can be partitioned into $R$ arithmetic progressions. Along each progression of step $h>0$, the signs are constant or alternate, with successive-sign ratio $`\eta\in\{-1,1\}`$. Write $r$ for the number of distinct pairs $(h,\eta)$ used across all the progressions. All step sizes, displacements and lengths may vary. A fixed positive fraction can be kept avoiding **every** such primitive return satisfying

```math
                    2^r R\le A\big(t/\ln(2t)\big)^{1/5}.              \tag{2}
```

For fixed $r$ this already follows from (1). Multiplying by the product of $1-\eta X^h$ over the $r$ direction and sign pairs changes each progression's own geometric sum into its two endpoints. The full product has at most $2^rR$ remaining terms and the multiplier is nonzero at $\alpha$.

For growing $r$ use the same partition and Laurent-variable argument directly at the endpoints. Record the ordered progression lengths, initial signs and direction labels, and one $\eta$ for each label. For fixed $R,r\le t$ there are at most $t^R 2^{R+r} r^R$ records. Condition (2) bounds their logarithms by $O_A(t)$, including the choices of $R,r$. Introduce variables for the $R$ starts and the $r$ strides. Every original site is an affine-linear integer form in them with known signs. The geometric sum identity gives a product with at most $2^r R$ labeled signed endpoint terms, also with known affine-linear exponent forms. Keep coinciding endpoints as separate terms, including canceling pairs. Partition all these labeled terms into primitive vanishing subsums and record within-part exponent differences as above. For two parameter realizations, substitute $\alpha^{v}z^{\delta v}$ for the monomial associated to each free parameter $v$. The same product identity holds as a Laurent-polynomial identity, the endpoint sum vanishes by its records, and the multiplier is nonzero at $z=1$. Thus all original exponent displacements are identical, giving the exponential shape count and the asserted selection.

In particular (2) admits any fixed multiple of $(t/\ln(2t))^{1/5}$ constant-sign runs on one common arbitrary step, after adjusting $A$. With an independent arbitrary step on every run, it admits $\lfloor c\log_2 t\rfloor$ runs for every fixed $c<1/5$ and all sufficiently large $t$. Neither bound involves the degree of $\alpha$ or the span divided by a step.

At the prescribed high-order short prime lists, lift the original signed returns to their common nontorsion marked unit. Applying the selection there leaves the same original positions. Any maximal disjoint family of inclusion-minimal signable supports outside the selected classes covers all but $D(I)/c(K,A)$ positions for the test (1), where $D(I)$ is the maximum dissociated size. Indeed the uncovered positions have only covered minimal supports left, and selection there gives distinct binary sums. Thus if $D(I)/|I|\to0$, almost every position belongs to one of a disjoint collection of minimal supports whose signings resist all the multipliers in (1). The general positive fraction on that remaining class is open. [Short-list transfer](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)
