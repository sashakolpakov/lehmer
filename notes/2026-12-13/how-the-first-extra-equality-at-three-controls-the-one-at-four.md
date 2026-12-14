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

## Conditions at the sharp candidate width

At width $2d+1$ one can put the positions into two sets $B,C$ of size $d$ and one remaining site $e$. Whenever both $B$ and $C$ are bases modulo two, the fundamental parity circuit of $e$ with $B$ must admit a true signing if there is no extra equality at four. Indeed take $`B\cup\{e\}`$ and complete its parity using a subset of $C$. The resulting set contains $B$, so the circuit criterion applies. In particular, in the rational basis $B$, the actual coordinates of $v_e$ must all be $0,1,-1$. The signed relation has coefficient $\pm1$ on $e$.

This proves the following necessary condition for $r_f(4)>2d+1$. For every $j$ with odd coefficient in $f$, the remainder of $T^{d+j}$ modulo $f$ must be ternary. The same must hold for the monic reciprocal polynomial $f(0)T^df(1/T)$. Take $B$ to be the first $d$ positions and $e=d+j$. Removing $e$ from the last $d+1$ positions leaves a basis modulo two, since $e$ lies in their unique parity circuit. Reversal is allowed because multiplying a reversed word difference at $\alpha^{-1}$ by a power of $\alpha$ gives the original difference in $R$. In particular the remainder of $T^{2d}$ must be ternary in both directions.

The bound $r_f(4)\le2d+1$ follows in each of the following cases.

- The order of $\alpha\bmod2R$ is at most $2d$. Then $v_t$ equals $v_0$ modulo two for some $1\le t\le2d$. Partition $[1,2d]$ into its two consecutive power bases and attach site zero to the basis containing $t$. The circuit consisting of zero and $t$ cannot be signed to a genuine equality since $\alpha^t\ne\pm1$.
- Write $f=T^d-P$. If $\deg P<d/2$ and $P$ contains at least two terms, the remainder of $T^{2d}$ is just $P^2$. Its coefficient at the least positive index of $P$ is $\pm2$. Reversal supplies the corresponding test for a gap at the other end.
- Every irreducible nontorsion trinomial passes. For a ternary trinomial use reversal to place its middle exponent $g$ at or below $d/2$. The strict case was just proved. For $d=2g$ the cases with constant term $+1$ are cyclotomic products. With constant term $-1$, the equation for $u=\alpha^g$ is $u^2=1\pm u$, so $u^4=2\pm3u$ violates the remainder test.
- If $P$ has nonnegative coefficients and at least two nonzero terms, the coefficient at its least positive exponent already gets a contribution of two from $P^2$. Replacing higher powers by $T^d=P$ in the reduction adds only nonnegative contributions. This case also applies after the change $T\mapsto -T$ and monic normalization, which modifies the signs of the word digits and preserves the ternary-witness question.

Equality occurs in unbounded degrees. For $f=T^{2s}-T^s-1$ with $s$ a power of two, the $s$ exponent classes are independent over the golden-ratio order. The first new equality modulo four in one class has width five, so the full width is $4s+1=2d+1$. [Degree and first equality in the base case](the-first-extra-binary-equality-modulo-an-integer.md#the-first-equality-at-two-and-three) · [Splitting independent exponent classes](the-first-extra-binary-equality-modulo-an-integer.md#the-first-possible-integer-quadratic-constant)

## A witness from three support positions

There is also a witness that can be read directly from the coefficients of a ternary $f$. Write $`S=\mathop{\mathrm{supp}} f`$. Suppose a triple $J\subseteq S$ satisfies
```math
                \left|\sum_{j\in J} f_j f_{j+t}\right|\le1
                               \qquad(t\ne0),                           \tag{2}
```
where coefficients outside $[0,d]$ are zero. Then
```math
            W(T)=f(T)\sum_{j\in J} f_j T^{d-j}-4T^d
```
is ternary of degree at most $2d$. Its central coefficient is $3-4=-1$, and $W(\alpha)=-4\alpha^d$. In particular (2) holds whenever each of the three positive separations between members of $J$ occurs only once among all pairs of $S$. Two distinct contributions at a shift $t\ne0$ would repeat the separation between their two originating positions. Thus in a counterexample the graph joining support pairs whose separation occurs exactly once is triangle-free. At least $\binom{|S|}{2}-\lfloor |S|^2/4\rfloor$ support pairs then have a repeated separation, by the triangle-free graph bound.

This proves $r_f(4)\le2d+1$ for **every irreducible nontorsion quadrinomial**. To see this for a ternary quadrinomial, suppose two positive separations between support points agree. If the pairs share an endpoint, they form a three-term arithmetic progression. Otherwise the four points form a parallelogram $`\{0,u,v,u+v\}`$. If there is no repeated separation, any triple works.

In the parallelogram case write the coefficients in that order as $c_0,c_u,c_v,c_d$. If $c_0c_d=c_uc_v$, the polynomial factors into two binomials with roots of unity. Otherwise the two products from edges of difference $u$ cancel, as do those from edges of difference $v$. The other positive differences, $v-u$ for $u<v$ and $d$, contribute just one product each. This remains valid when $v=2u$, since the canceling pair can be removed first. Thus the off-center coefficients of $f(T) T^df(1/T)$ are $0,\pm1$, its central coefficient is four, and subtracting $4T^d$ supplies a witness.

Suppose the support is not a parallelogram. If it contains just one three-term progression, omit that progression's midpoint to get the triple $J$. All its internal separations are unique, since every repeated separation in this case comes from the two adjacent pairs in this one progression. If there are at least two progressions, translate and rescale the first to $`\{0,1,2\}`$. The fourth point must be one of $-2,-1,1/2,3/2,3,4$ by completing one more progression through two of these points. Up to translation, reflection and scaling, the resulting set is either $`\{0,1,2,3\}`$, a parallelogram, or $`\{0,1,2,4\}`$. In the latter case, after reversal if necessary, $f(T)=g(T^s)$ with $g$ an irreducible nontorsion unit polynomial of degree four and $d=4s$. The finite check below gives a width-nine witness at $g$. Substitution $T\mapsto T^s$ gives width at most $8s+1=2d+1$ at $f$. Its value at $\alpha$ is the original nonzero multiple of four at $\alpha^s$. This completes the four-term case.

## The reciprocal five-term case

The bound $r_f(4)\le2d+1$ holds for every irreducible nontorsion reciprocal polynomial with five nonzero coefficients. Only ternary polynomials require proof. Their form is
```math
       f(T)=T^{2n}+a(T^{2n-r}+T^r)+bT^n+1,\qquad
                  0\lt r\lt n,\qquad a,b\in\{-1,1\}.                        \tag{3}
```
The following coefficient rule also tests reciprocal polynomials with more terms. For a monic polynomial of degree $d$, write $R_m$ for the remainder of $T^m$ and $`f^*(X)=X^d f(1/X)`$. If the leading term and the next term are separated by $r$, then
```math
              [T^{d-r}]R_m=[X^{m-d+r}]\frac1{f^*(X)} .                \tag{4}
```
In general the generating function for $[T^j]R_m$, indexed by $m\ge0$, is $`X^j(\sum_{k=0}^{d-j-1} f_{d-k}X^k)/f^*(X)`$. Multiplication by $`f^*(X)`$ expresses the order-$`d`$ recurrence, with the first $d$ terms supplied by the coordinate basis. For $j=d-r$ the numerator sum is one, proving (4).

For (3), the endpoint test at $m=3n$ therefore includes the coefficient of $X^{n+r}$ in $1/f(X)$. If $r\nmid n$, this coefficient equals $2ab$. Expand about $1+aX^r$. The term $-bX^n/(1+aX^r)^2$ contributes $2ab$. The unperturbed series has only exponents divisible by $r$, and $-aX^{2n-r}/(1+aX^r)^2$ can contribute only if $r\mid n$. Higher perturbation terms start past $n+r$. Thus this case passes the test.

For $r\mid n$, put $Y=T^r$ and $t=n/r$. By changing $Y$ to $-Y$ if needed, the degree-$`2t`$ polynomial becomes
```math
                  g(Y)=Y^{2t}-Y^{2t-1}+\epsilon Y^t-Y+1,
                  \qquad \epsilon\in\{-1,1\}.
```
The original irreducible polynomial forces its compressed polynomial to be irreducible and nontorsion. For $t=2,3$ the degree-four and degree-six verifications below apply. For $t\ge4$, the coefficient of $X^{t+1}$ in $1/g(X)$ is $1-2\epsilon$. It is the leading coefficient of $R_{3t}$ by (4), so $\epsilon=-1$ already gives a witness. At $\epsilon=1$ the coefficient of $X^{2t}$ is $2-t$. Indeed the series through that degree is
```math
     (1-X)^{-1}-(X^t-X^{2t-1}+X^{2t})(1-X)^{-2}
                             +X^{2t}(1-X)^{-3} .
```
By (4) this gives the leading coefficient of $R_{4t-1}$, another tested endpoint, and its modulus is at least two. Substitution of $\pm T^r$ in the compressed witness gives the claimed width at $f$.

For a reciprocal ternary polynomial of arbitrary weight, let $r$ be its first positive support index. Suppose $s$ is the first support index not divisible by $r$. A failure at $2d+1$ forces $f_{s+r}=f_r f_s$, taking a coefficient above degree $d$ to be zero. Indeed the endpoint at $d+s$ includes the coefficient of $X^{s+r}$ in $1/f$ by (4). Separate $f$ into its terms of index divisible by $r$ and the rest. A contribution to this coefficient uses exactly one index from the rest since $r<s$ and $s+r<2s$. Only $s$ and $s+r$ are possible, giving $2 f_r f_s-f_{s+r}$. A ternary answer requires the stated sign.

## A second test when the reduction modulo two is squarefree

Assume $\bar f=f\bmod 2$ is squarefree. Then $R/2R$ is a product of finite fields and squaring permutes it. Consequently the first $d$ even powers of $\alpha$, and also the $d$ odd powers, give two bases modulo two. Set $\beta=\alpha^2$. Its first $d$ powers are rationally independent, so $\mathbb Q(\beta)=\mathbb Q(\alpha)$.

If $r_f(4)>2d+1$, all of the following hold.

1. The minimal polynomial of $\beta$ is ternary, with precisely the support of $\bar f$. The even positions contain a unique parity circuit, supported on the doubled indices in $`\mathop{\mathrm{supp}}\bar f`$. Complete their parity with the odd basis. A genuine signing of this circuit yields a degree-$`d`$ ternary polynomial vanishing at $\beta$.
2. For every $`j\in\mathop{\mathrm{supp}}\bar f`$, the element $\alpha^{2j-1}$ has ternary coordinates in $1,\beta,\ldots,\beta^{d-1}$. Take the odd basis together with position $2j$. The remaining even positions form a basis, so this fundamental circuit must be signable. Divide its integer relation by $\alpha$.
3. The orders $\mathbb Z[\alpha^2]$ and $\mathbb Z[\alpha]$ coincide. The case $j=0$ in the preceding test puts $\alpha^{-1}$ in $\mathbb Z[\beta]$. As $\alpha^{-1}$ is an algebraic unit, its inverse is an integral polynomial in $\alpha^{-1}$ and belongs there as well.

For reciprocal $f=T^{d/2}F(T+T^{-1})$ the last condition forces $|F(0)|=1$. Indeed the index of $\mathbb Z[\alpha^2]$ in $R$ is $\left|\prod_{i<j}(\alpha_i+\alpha_j)\right|$ by the quotient of the two power-basis Vandermonde determinants. Within each reciprocal pair the factor is $\tau_i=\alpha_i+\alpha_i^{-1}$, and between two pairs the four factors multiply to $(\tau_i+\tau_j)^2$. Thus the index equals $|F(0)|$ times the square of the absolute index of $\mathbb Z[\tau^2]$ in $\mathbb Z[\tau]$, with $\tau=\alpha+\alpha^{-1}$. The Vandermonde product is nonzero because $\alpha^2$ has full degree.

## Exact finite verification

Through degree 14 the endpoint condition alone proves $r_f(4)\le2d+1$ for every eligible polynomial. Among all $`3^{14}-3=4\,782\,966`$ monic ternary polynomials of degrees 2 through 14 with constant coefficient $\pm1$, discard the 26 binomials, which have only roots of unity. Exactly 336 polynomials pass both endpoint tests. Factoring each over $\mathbb Z$ gives only cyclotomic factors. The nonternary case was proved in every degree above. [Reproduce the two remainder tests and exact factorizations](verify_modulus_four_endpoint_remainders.py)

The verifier evaluates at $B=2^{d+5}$ to test all coefficients of a remainder simultaneously. Multiplication by $T$ in the power basis increases the maximum coefficient modulus by a factor of at most two for ternary $f$. Starting at $T^{d-1}$, every remainder up to $T^{2d}$ thus has coefficient moduli at most $2^{d+1}$. Its value at $B$ has absolute value less than $f(B)/2$ and is recovered as the centered residue of the integer power modulo $f(B)$. Adding $\sum_{i<d} B^i$ converts a ternary remainder into digits $0,1,2$. The coefficient bound ensures uniqueness in the reverse direction. The degree-unrestricted ternary case remains open.
