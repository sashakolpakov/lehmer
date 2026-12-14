# How many conjugate traces can lie in a small finite field

Let $B(X)=X^s Q(X+X^{-1})$ be a reciprocal monic irreducible nontorsion unit polynomial of degree $2s$, with $s\ge2$. Assume no two distinct conjugates have root-of-unity quotient. The normalized reciprocal signed factors have this property, as does every Salem polynomial. Put $H=\ln M(B)$. At any prime $p$, let $U_p$ be the **distinct** roots of $\bar Q$ in an algebraic closure of the residue field. Write $D_k(z+z^{-1})=z^k+z^{-k}$.

Suppose $s\to\infty$, $q=p^f\le A s$ and at least $\eta s$ roots of $\bar Q$ lie in $\mathbb F_q$, with $A,\eta>0$ fixed. Then

```math
                 \liminf H\ \ge\ \frac{\eta^2\ln2}{4A}.             \tag{1}
```

There is a version in which the proportion of all traces tested tends to zero. If $f$ is fixed, $q\sim s/\ln s$, and at least $\eta q$ distinct traces lie in $\mathbb F_q$, then $\liminf H\ge\eta^2/(4f)$. For an original Salem mark in this second case take $b=1+\lfloor4f\ln2/\eta^2\rfloor$. Every sufficiently large member then retains every $`b`$th original position with distinct subset sums, because its exterior root raised to $b$ is greater than two. For example $f=1$ and $\eta=1/2$ give **one position in twelve**, although the detected fraction of all traces can tend to zero. All these hypotheses can be tested by the degree of $\gcd(\bar Q,Y^q-Y)$, including at ramified primes. They allow many simple roots in a common field, even when no single residue root has significant multiplicity. An earlier test counts ramification-weighted returns of individual prime ideals. The bound below uses pairs of distinct trace residues, and its translated version also allows every individual oriented residue to have large order. [Earlier single-unit bound](../../research/lehmer-mahler-measure/ramification-weighted-residue-orders.md) · [A multiplicity criterion](../2026-12-13/deep-frobenius-congruences-from-repeated-residue-roots.md)

## Counting pairs inside a common power fiber

For a positive integer $k$ let $n_{p,v}(k)$ be the number of $u\in U_p$ with $D_k(u)=v$. In the fibers above $v=2$ or $v=-2$ let $n'_{p,v}(k)$ count only $`u\notin\{2,-2\}`$. Count the distinct target values just once if $p=2$. For any finite set $E$ of rational primes put

```math
 W(k,E)=\sum_{p\in E}\ln p\left[
       \sum_v n_{p,v}(k)(n_{p,v}(k)-1)
       +\sum_{v\in\{2,-2\}}n'_{p,v}(k)(n'_{p,v}(k)-1)\right].
```

Then

```math
  2(s-1)k H\ \ge\ \ln|\mathop{\mathrm{disc}}Q|+W(k,E)-s\ln(4s-3).     \tag{2}
```

For the first sum apply the single-stride discriminant bound to the polynomial on the $s$ traces $D_k(t_i)$. Each collision of distinct residues contributes at least one valuation to the Vandermonde product divided by the original Vandermonde. The finite-prime proof groups all lifts of each of the two residue labels. [The integral determinant and its archimedean bound](when-powers-from-different-inverse-pairs-agree-at-large-order.md#one-polynomial-gcd-for-several-strides)

For the second sum take two distinct traces $u,v$ away from the endpoints with the same image $2$ or $-2$. Fix a place of the normal closure over $p$. Above each of $u,v$ choose one oriented residue root of $X^2-uX+1$ or $X^2-vX+1$. The two orientations above each trace are distinct. Consequently each native trace in its fiber has exactly one oriented lift $z_i$ with the specified residue. Inertia permutes these lifts within their respective fibers. All their $`k`$th powers have the same residue $1$ or $-1$ because $w+w^{-1}=\pm2$ has just one root. Factor each numerator as

```math
 D_k(t_i)-D_k(t_j)=(z_i^k-z_j^k)(1-(z_i z_j)^{-k}).
```

Each of the two products over all lifts of $(u,v)$ has positive valuation and is invariant under inertia. With $v_p(p)=1$, each valuation is therefore an integer at least one. The denominators $t_i-t_j$ are units in these fibers. The same conclusion holds in characteristic two. This gives the extra copy for each pair before squaring the Vandermonde and proves (2).

For $u\in U_p\cap\mathbb F_q$ away from the endpoints, Frobenius sends an oriented root above $u$ either to itself or to its inverse. One of $k=q-1,q+1$ therefore sends at least $(r-2)/2$ different non-endpoint traces to $2$, where $r=|U_p\cap\mathbb F_q|$. With $h$ their number, (2) gives $2(s-1)kH\ge2h(h-1)\ln p-s\ln(4s-3)$. If $r\ge\eta s$ and $q\le As$, then $q\ge\eta s$ as well, so the archimedean cost divided by $sk$ tends to zero. This proves (1). When $q\sim s/\ln s$, the leading lower bound is $r^2\ln p/(4sq)$ and $\ln p=(\ln q)/f$, giving the second assertion.

A translated multiplicative subgroup can also contribute. Suppose each of $r$ distinct residue traces has an orientation in $b\mu_k$ for some nonzero residue scalar $b$, where $\mu_k$ denotes the group of $`k`$th roots of unity. They give $n_{p,v}(k)\ge r$ at $v=b^k+b^{-k}$. The order of $b$ need not divide any prescribed integer. The first sum in (2) applies to this fiber even for an arbitrary target. Distinct targets, or different primes, can contribute to one bound with the same $k$. For example, if $k\asymp s$, it suffices that the sum over these distinct prime-target pairs of $(r/s)((r-1)/s)\ln p$ have positive lower limit. No individual prime or target needs to carry a fixed proportion. Counts from overlapping subfields or cosets at the same prime and target are taken on their union to avoid repetition.

## A signed Salem family of unbounded degree

Take $e\ge3$ odd, $q=2^e$, $m=q-2$, and

```math
 B_m(X)=X^m-X^{m-1}-\cdots-X+1,\qquad
 (X-1)B_m(X)=X^m(X-2)-(1-2X).
```

This is an irreducible Salem polynomial of degree $m$. For completeness, on the unit circle $|X-2|=|1-2X|$. Multiplying $1-2X$ by a factor $0<c<1$, Rouché gives exactly $m$ interior roots and one exterior root. At $c=1$ there are at most one exterior root and, by antireciprocity, one interior root. The derivative at one is $3-m<0$ and the value at two is positive, so there is a root in $(1,2)$. Modulo two the full product is the squarefree polynomial $X^{m+1}-1$. A torsion root in characteristic zero has odd order part dividing $m+1$ by reduction at two. Its order is indivisible by four, since any such cyclotomic factor would have repeated roots modulo two. Hence $z^{m+1}=\pm1$. Substitution in the displayed identity gives $z=z^{-1}$ in the positive case and $z+z^{-1}=1$ in the negative case. Only $1$ occurs, since $6\mid m$. All roots are simple. The irreducible unit factor containing the exterior root must contain the unique interior root by the unit norm. Any further factor would be cyclotomic by Kronecker. This proves the claim. [Related Salem construction and torsion calculation](../../research/lehmer-mahler-measure/a-half-period-symmetry-of-the-minimizing-salem-form.md#an-infinite-salem-family-with-two-opposite-local-signs)

Modulo two the oriented roots of $B_m$ are exactly $`\mathbb F_q^\times\setminus\{1\}`$. Thus $s=(q-2)/2$, all $s$ distinct traces are away from the endpoint, and $k=q-1=2s+1$ sends them to $2$. Formula (2), using only $`|\mathop{\mathrm{disc}}Q|\ge1`$, gives

```math
 H\ \ge\ \frac{2s(s-1)\ln2-s\ln(4s-3)}{2(s-1)(2s+1)},
              \qquad \liminf_{e\to\infty} H\ge\tfrac12\ln2.
```

The resulting finite bound gives at least one in three of the original positions for all sufficiently large members at every marked width, by taking every third power at the exterior Salem root and applying the signed-relation transfer. For this family the local valuation two in the pair argument is exact. Indeed $z^k-1=2(z^m-z)$, so $(D_k(t)-2)/4=(z^m-z)^2/z^k$ reduces to $t^2$. Distinct trace residues have distinct squares. [Signed-relation transfer](one-rotated-gcd-pattern-remains-after-removing-finitely-many-signed-factors.md)

The common-stride test can also hold when every finite field of linear size misses almost all trace roots. For $j\ge1$ take the same $B_m$ with $m=7^j-1$. Again $6\mid m$, so the proof of irreducibility applies verbatim. Modulo two its oriented roots are all nonidentity $`7^j`$th roots of unity. Taking $k=7^j=2s+1$ in (2) gives the same bound. For a primitive $`7^a`$th root $z$, its trace lies in $\mathbb F_{2^f}$ only if $2^f\equiv\pm1\bmod 7^a$. The multiplicative order of two modulo $7^a$ is $3\cdot7^{a-1}$, by $2^3-1=7$ and lifting the exponent at seven. This odd order excludes $-1$. Every oriented root contributing such a trace therefore has order at most $7f/3$ and all their orders are powers of seven. They lie in a single cyclic group of size at most $7f/3$. In particular each field of size $O(s)$ contains only $O(\ln s)$ of the traces. The uniform density here comes from their shared power, independent of which fields contain the individual residues.

For the **original weighted test** both families in fact retain all positions, including the smallest degrees above. This stronger conclusion uses the real root. Put $\phi=(1+\sqrt5)/2$. For $m\ge6$ the value of $(X-1)B_m$ at $\phi$ is $-\phi^{m-2}+2\phi-1<0$, so its exterior root $\lambda$ exceeds $\phi$. For any positive radix $\lambda\ge\phi$, a finite nonempty representation of a target $y$ whose largest exponent is $j$ must satisfy
```math
            \lambda^j\le y<\frac{\lambda}{\lambda-1}\lambda^j.
```
The half-open interval for $j$ has length at most two because $\lambda/(\lambda-1)\le\lambda^2$. There are at most two choices for the largest remaining digit at each stage, including after earlier larger digits have been removed. At a fixed target and width all representations are leaves of this binary tree: a zero remainder terminates the representation since all powers are positive. Giving each edge a factor $1/2$ makes the total leaf weight at most one by induction. Thus each nonzero target satisfies the required cap and no nonempty subset sums to zero. Transfer of the full equality partition gives the same cap on **all** the original prime positions. In particular there are at least $(3/2)^a$ different subset sums at width $a$. Each fixed member occurs at unbounded prime widths. Infinitely many primes divide its integer values since its constant term is one, by evaluating at multiples of any proposed finite list. At a root of order $t$ modulo such a prime $r$, one has $`r\le|\mathop{\mathrm{Res}}(B_m,X^t-1)|\le 2^m\lambda^t`$. Since $\lambda<2$, this makes the root eligible for all sufficiently large $r$, at which the polynomial itself fits on the available positions. The real argument needs no congruence hypothesis; the subfield bound (1) applies even when this exterior-root test is unavailable. [Earlier largest-digit estimate](../2026-12-11/how-sign-runs-and-exponent-gaps-bound-primitive-partitions-at-a-salem-number.md) · [Finite prime transfer](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

## The contribution certified by Frobenius at every pair of strides

There is an obstruction to proving a universal gap just by adding all polynomial congruences along prime-power strides. Write $`\delta=s/|\mathop{\mathrm{disc}}Q|^{1/s}`$. Let $K$ be a finite set of distinct positive integers with $m'=|K|$, $S=\sum_{k\in K}k$. For $a<b$ in $K$ such that $b/a=p^j$ for a prime $p$ and integer $j\ge1$, give the pair weight $(1+v_p(a))\ln p$. The other pairs receive weight zero. Let $G(K)$ be twice the sum of the weights divided by $m'$.

This counts each of the guaranteed coefficient congruences at its known prime-power precision. For $b/a=p^j$, the polynomials on $D_a(t_i)$ and $D_b(t_i)$ are coefficientwise congruent modulo $p^{1+v_p(a)}$. One way to see this is to expand each elementary symmetric coefficient as a power sum of a Galois-stable multiset of algebraic unit monomials in the oriented roots. The integral power-sum Euler congruence applies to this multiset at each adjacent prime-power step. Evaluating the coefficientwise difference at each of the $s$ roots gives divisibility of the cross resultant by $p^{s(1+v_p(a))}$. [Coefficient congruence for trace polynomials](../../research/lehmer-mahler-measure/sign-changes-between-trace-polynomials-of-prime-power-conjugates.md#the-characteristic-polynomials-of-the-powers)

In the multistride discriminant estimate, retain the original trace discriminant once per stride and these forced contributions at every pair. The resulting certified lower bound on $H$, replaced by zero whenever negative, is

```math
 B(K)=\frac{[G(K)-\ln((4m'-3/s)\delta)]_+}{2(1-1/(m's))S}.
```

Then, uniformly in $s\ge2$ as $\delta\to\infty$,

```math
 \exp[-(\sqrt{8\ln2/3}+o(1))\sqrt{\ln\delta}]
 \ \le\ \sup_K B(K)
 \ \le\ \exp[-(\sqrt{\ln2}-o(1))\sqrt{\ln\delta}].                 \tag{3}
```

These are bounds on the numerical expression $B(K)$. Actual cross resultants can have larger valuations, including valuations at primes carrying weight zero in $G(K)$. Formula (2) uses some of that additional divisibility. Trace discriminant defects diverge in a gap-closing sequence by Matveev, since $`|\mathop{\mathrm{disc}}B|=|Q(2)Q(-2)|\,|\mathop{\mathrm{disc}}Q|^2`$ and $Q(2)Q(-2)$ is a nonzero integer. The all-pairs calculation here permits every edge across every chosen stride simultaneously. [Matveev's discriminant estimate](https://doi.org/10.4213/mzm1729) · [Earlier bound for binary-tree matchings](../2026-12-11/the-most-that-pairing-prime-power-congruences-can-contribute.md)

To prove the upper bound, charge each pair to its larger endpoint $b$. For $p^v\parallel b$ there are at most $v$ smaller endpoints on the same $p$-power line. Their total weight is at most $v(v+1)\ln p/2$. Since $v\le(\ln b)/\ln2$, summing over primes and averaging gives $G(K)\le\ln S+(\ln S)^2/\ln2$. For $B(K)>0$ the latter expression must exceed $\ln\delta$. Thus $`u=\ln S\ge\sqrt{\ln2\,\ln\delta}-O(1)`$, and $B(K)\le(u+u^2/\ln2)e^{-u}$. This is decreasing for all sufficiently large $u$ and gives the upper bound in (3).

For the lower bound let $L$ be an integer and use $`K=\{2^a:\lfloor L/4\rfloor\le a\le L\}`$. Write $h=\lfloor L/4\rfloor$, $m'=L-h+1$. Summing all pairs gives

```math
 G(K)=(m'-1)(h+(m'+1)/3)\ln2=(3/8)L^2\ln2+O(L),\qquad S<2^{L+1}.
```

Take $L=\lceil\sqrt{8\ln\delta/(3\ln2)}\rceil+C$ with a sufficiently large absolute constant $C$. Then $G(K)\ge\ln(4m'\delta)+1$ for sufficiently large $\delta$. The resulting $B(K)\ge1/(2S)$ proves the lower bound. A uniform positive mass beyond this forced contribution on the remaining signed factors is open.
