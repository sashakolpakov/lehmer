# How the first extra equality at three controls the one at four

Let $f$ be an irreducible monic integral unit polynomial of degree $d$ with nontorsion root $\alpha$. Write $R=\mathbb Z[\alpha]$ and let $r_f(q)$ be the least width at which two distinct binary sums in $R$ agree modulo $qR$. Then
```math
                        r_f(4)\le d+r_f(3).                             \tag{1}
```
In particular if $f$ has a coefficient of modulus greater than one, $r_f(4)\le2d+1$. If $f$ is ternary, write $g$ for the shortest separation between nonzero coefficient positions. In this case $r_f(4)\le2d+g+1$.

Along any hypothetical sequence with $H=\ln M(f)\to0$, we have $r_f(4)\le(2+o(1))d$. Conversely, for each fixed $\epsilon>0$, $r_f(4)>(2+\epsilon)d$ implies a uniform positive lower bound on $H$, and hence $r_f(2^d)\le C_\epsilon d^2$, at sufficiently large degrees. These conclusions use the exact modulus-three formula, the bounded-term lower bound for the log measure of a ternary $f$, and the entropy upper bound for $r_f(2^d)$. [The formula at three and the bounded-term estimate](the-first-extra-binary-equality-modulo-an-integer.md#the-first-equality-at-two-and-three) · [Bounds at every modulus](the-first-extra-binary-equality-modulo-an-integer.md#bounds-at-every-modulus)

## The parity circuits available to a signing

Work with the columns $v_i=\alpha^i$ and their reductions $\bar v_i$ in $R/2R$. A **circuit** is a minimal nonempty set of columns with sum zero modulo two. Suppose a tail of consecutive positions after the first $d$ sites contains a basis modulo two. Take all its positions, and add just those sites of the initial basis that make the resulting index set $K$ sum to zero modulo two. Let $A$ be the binary matrix of the columns in $K$ and $U=\ker A$. The signed sums on $K$ that vanish modulo four are indexed by a nonempty affine space $b_0+U$. Indeed their defining equation is
```math
                  A b=\tfrac12\sum_{i\in K}v_i \pmod{2R},
```
which is solvable since the selected columns span. The entries of $b$ prescribe a minus sign when they equal one.

Suppose every one of these signed sums vanishes in $R$. On $u\in U$ this gives the identity
```math
                 \sum_{i\in K}(-1)^{b_{0,i}}(-1)^{u_i}v_i=0.
```
Partition $K$ into classes of equal coordinate functionals $u\mapsto u_i$ on $U$. Orthogonality of its characters gives a signed integer equality on each class separately. In particular each class indicator lies in $U$ by reduction modulo two. Conversely every element of $U$ is constant on each class by definition. Thus $U$ consists of all unions of these classes, its circuits are pairwise disjoint, and each circuit admits a signing that vanishes in $R$. If the tail contains two intersecting distinct circuits, or one circuit admitting no genuine signing, some signing of $K$ gives a new equality at four.

## Applying the circuit criterion

The parity support of $f$ is a circuit among $1,\alpha,\ldots,\alpha^d$. These $d+1$ columns have rank $d$ and their unique nonzero parity relation is $f\bmod2$. Every translate of this support is also a circuit because $\alpha$ is a unit. If $f$ is nonternary, this circuit admits no vanishing signing. Such a signing would be a ternary polynomial of degree $d$ with nonzero constant term divisible by $f$, hence would be $\pm f$. A tail of length $d+1$ contains the offending circuit and a basis, proving $r_f(4)\le 2d+1$.

If $f$ is ternary, its support and its translate by $g$ meet and are distinct. Both fit in a tail of $d+g+1$ sites, again with a basis. The criterion gives $r_f(4)\le2d+g+1$. The right sides are exactly $d+r_f(3)$ in the respective cases, proving (1). To obtain the stated limiting bound, the bounded-term theorem forces the number of nonzero coefficients of a ternary $f$ to tend to infinity at small $H$. Its shortest separation is at most $`d/(|\mathop{\mathrm{supp}} f|-1)`$.
