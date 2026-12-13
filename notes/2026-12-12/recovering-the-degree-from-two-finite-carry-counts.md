# Recovering the degree from two finite carry counts

Let $A_n(x)$ be the set of ordinary subset sums of the first $n$ powers of a nonzero prime-field mark. Write $D_K=K(A_n-A_n)$ and $Z_K=D_K\cap x^{-n}D_K$, where the integer $K\ge1$ denotes an iterated additive sum. Thus an element of $Z_K$ has two representations with digits between $-K$ and $K$, respectively on sites $0,\ldots,n-1$ and $-n,\ldots,-1$.

Take $n=\lfloor\log_2 p\rfloor$, $`\mathop{\mathrm{ord}}_p(x)>p^{1/3}`$ and $s_n=n^{-1}\log|A_n|$ less than a sufficiently small absolute constant. Set $z=1+\log |Z_1|$, $e_0=\lceil4z/\log 2\rceil$. Along any such sequence with $z=o(\sqrt n)$, define the integer cap
```math
                        K=n\,2^{e_0}.
```
For all sufficiently large $n$, the degree of the arithmetic lift of the mark is exactly the nearest integer to
```math
                      \log_3\frac{|Z_{3K}|}{|Z_K|}.
```
There is a version with polynomial caps. Under the same assumptions, for any fixed $\epsilon>0$, if $R=|Z_{3n}|/|Z_n|\le n^{1-\epsilon}$, the same degree is the nearest integer to $\log_3 R$. Both rules use only finite prime-field cardinalities as input.

## Digit rounding at the two representations

First work in characteristic zero at a unit $\beta$ of degree $d$ with monic minimal polynomial $P$. Let $O=\mathbb Z[\beta]$ and work in $O\otimes_{\mathbb Z}\mathbb R$. Assume a monic relation $F(\beta)=0$ with coefficients in $`\{-1,0,1\}`$ and degree $d\le e<n$. Let $U$ be the image of $[-1,1]^n$ under evaluation of the coefficient vector at $\beta$, and set $B=U\cap\beta^{-n}U$. Use the native definitions of $D_K,Z_K$. Then, with $`b=\|P\|_1/2`$ and $K>b$,
```math
                 O\cap(K-b)B\ \subseteq\ Z_K\ \subseteq\ O\cap KB.
```
For the first inclusion, take $y\in O\cap(K-b)U$ and a real polynomial $g$ of degree below $n$ representing it with coefficients bounded by $K-b$. Use the unique integer representative $h$ of $y$ of degree below $d$. The real polynomial $g-h$ is divisible by $P$, since evaluation takes place in the full real algebra $O\otimes\mathbb R$. Round the coefficients of the quotient to nearest integers, reconstructing an integer polynomial from $h$ plus $P$ times this rounded quotient. Its coefficients differ from those of $g$ by at most $b$, its degree is below $n$, and it has the same value. Apply this separately to $y$ and $\beta^n y$. The right inclusion follows directly from the definitions.

For $F=\sum f_iT^i$ consider the $d$ tails at cuts $j=e,e-1,\ldots,e-d+1$. The element $q_j=\sum_{i\ge j}f_i\beta^{i-j}=-\sum_{i<j}f_i\beta^{i-j}$ lies in $Z_1$. The tails have successive degrees $0,1,\ldots,d-1$ with leading coefficient one, giving an integral basis of $O$. The centered fundamental cell of this basis lies in $(d/2)B$ by convexity and symmetry. In particular $B$ has positive volume. Put $`V=\mathop{\mathrm{vol}}(B)/\mathop{\mathrm{covol}}(O)`$ using any common Lebesgue measure. Translating the cell to the order points gives, for $K>b+d/2$,
```math
                 (K-b-d/2)^d V\ \le\ |Z_K|\ \le\ (K+d/2)^d V.
```
For the lower bound, each point of $(K-b-d/2)B$ lies in a cell centered at a point of $O\cap(K-b)B$. For the upper bound, cells centered at the counted points have disjoint interiors and lie in $(K+d/2)B$. In particular whenever $K\ge2(b+d)$,
```math
           \left|\log\frac{|Z_{3K}|}{|Z_K|}-d\log3\right|
                      \le C\,d(b+d)/K
```
for an absolute $C$, independently of every volume and archimedean radius involved.

## Transfer and the smaller-cap test

The short-relation inverse at the stated slow marks gives one monic signed relation of degree $e<e_0$ vanishing at the mark, and an infinite-order unit root $\beta$ of a marked irreducible factor $P$. It has $d\le e$ and $2H\le(\log2)/2$, with $H=\log M(P)$, eventually along the stated sequences. [Short-relation inverse](how-two-block-carries-bound-the-upper-edge-of-the-ordinary-graph.md#exact-arithmetic-models-for-the-remaining-finite-marks)

The comparisons for caps through $3K$ have width at most $2n$ after shifting by $n$, and coefficient height at most $6K$. A nonzero evaluation at $\beta$ has absolute integral norm at most $(12nK)^d e^{2nH}$. Its log is below $\log p$ since $d\log(12nK)=O(z\log n+z^2)=o(n)$. Thus evaluation at the mark identifies the native and finite sets and their cardinalities, including the intersections. One has $`2b=\|P\|_1\le 2^d e^H`$ by multiplying the linear factors of $P$. The chosen $K$ gives $d(b+d)/K=o(1)$, which proves the rounding rule.

For the cap $n$, take a native $a\in Z_n$ and add an arbitrary sum of distinct basis tails to $2a$. Both digit representations have cap at most $2n+d\le3n$. The $2^d$ choices give different residues modulo $2O$, and within each choice distinct $a$ give distinct elements. Hence $R\ge2^d$. If $R\le n^{1-\epsilon}$ then $2^d\le n^{1-\epsilon}$, $d=O(\log n)$ and $d(b+d)/n=o(1)$. The volume estimate at $K=n$ proves the second rule.

The test measures degree on a branch where a small binary support and a sufficiently small ordinary carry set have already been established. It gives no absolute bound on that degree as the prime varies.
