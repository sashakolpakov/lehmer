# How spread out the residue roots of a small-measure unit must be

Let $\alpha$ be any nontorsion algebraic unit with monic minimal polynomial $P$, degree $d$ and $H=\ln M(P)$. At a prime $\ell$ put mass $p_z=m_z/d$ at each geometric root $z$ of $\bar P$, where $m_z$ is its multiplicity. Define
```math
 T(v)=\sum_z\min(v,p_z),\qquad
 C(\bar P)=\sup_{y\ge0}\bigl(yT(e^{-y})-\ln(1+y)\bigr).
```
For each fixed $C$ there is $c_C>0$ such that **$`H\ge c_C`$ whenever $C(\bar P)\le C$ at some prime**. In particular a fixed bound on the Shannon entropy $-\sum_z p_z\ln p_z$ suffices. Neither the number of distinct roots nor the auxiliary prime needs to be bounded. The conclusion applies directly to the minimal polynomial, regardless of the coefficient heights or existence or degree of a signed host. The usual all-width selection bound gives exponentially many distinct original binary sums on every prime prefix marked by such a unit. [All-width selection and transfer](../2026-12-13/a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers)

There is a separate positive estimate at **every** Salem number. Fix $A,r$ and $\eta>1/2$. If $\ell\le A d(1+\ln d)$ and at most $r$ geometric roots carry at least $\eta d$ marked degrees, then $H\ge c_{A,r,\eta}>0$, with arbitrary distribution of all remaining roots. More generally this holds if all $\ell$-power exponents preserve the degree of $\alpha$. A version below gives a condition on the one power degree actually used. This majority theorem uses no entropy assumption.

## An integer norm estimate at an arbitrary Frobenius stride

Let $s$ be an $\ell$-power, including one, and put $b=d/s$. Choose any monic $G$ over $\mathbb F_\ell$ of degree $t$. Let $g=\deg\gcd(\bar P,G(X^s))$, including multiplicities. For an integer $k\ge1$ satisfying $t\le k+1$ and $k<[\mathbb Q(\alpha^s):\mathbb Q]$,
```math
       \frac{k}{b}H\ \ge       \left(\frac gd-\frac{t}{k+1}\right)\ln\ell-\frac12\ln(k+1).       \tag{1}
```
Take the lattice of integer polynomials $W$ of degree at most $k$ for which the reduction is divisible by $G$. Its index in $\mathbb Z^{k+1}$ is $\ell^t$ by division with remainder. Each such $W(X^s)$ vanishes modulo $\ell$ on at least $g$ marked degrees, allowing the identically zero reduction too. Multiplication on the integral power basis has nullity at least $g$ modulo $\ell$, so the integer norm of $W(\alpha^s)$ is divisible by $\ell^g$. The degree hypothesis makes this norm nonzero for nonzero $W$.

Form the $d$ by $k+1$ matrix on the conjugates $z_i$ of $\alpha$ with entries
```math
          V_{ij}=\frac{z_i^{sj}}{\sqrt d\max(1,|z_i|)^{sk}},
                         \qquad 0\le j\le k .
```
The Gram matrix $`V^*V`$ is real by conjugation symmetry, positive definite by the degree hypothesis, and has determinant at most one since each column has squared norm at most one. Minkowski's convex body theorem in the norm $`\|Vw\|_2`$ gives a nonzero lattice vector with
```math
             \|Vw\|_2\le\sqrt{k+1}\,\ell^{t/(k+1)} .
```
Indeed the Euclidean ball of radius $\sqrt{k+1}$ contains the cube $[-1,1]^{k+1}$. Changing metric multiplies its volume by $`\det(V^*V)^{-1/2}\ge1`$. Dilate by $\ell^{t/(k+1)}$ and pass to the limit from larger radii. By the arithmetic-geometric mean inequality the absolute norm of $W(\alpha^s)$ is at most $`e^{skH}\|Vw\|_2^d`$. Comparison proves (1). The one-half coefficient in the loss is useful when the number of prescribed vanishing conditions grows with the prime.

## Passing to a smaller degree

For $K=\mathbb Q(\alpha)$, $K'=\mathbb Q(\alpha^s)$, put $h=[K:K']$ and $u=N_{K/K'}\alpha$. This is a nontorsion unit since $u^s=(\alpha^s)^h$. Grouping the archimedean embeddings in the norm gives $\ln M(u)\le H$. Its residue distribution is the pushforward of that of $\alpha$ by $z\mapsto z^h$. To see this fix a place above $\ell$ in a normal closure and count embeddings uniformly. Reduction of the identity for $u^s$ and injectivity of the $`s`$th power on the residue field give $`\overline{\sigma u}=\overline{\sigma\alpha}^{\,h}`$. Each conjugate of $u$ is counted equally often.

When masses merge, $T(v)$ can only decrease, as $\min(v,p+p')\le\min(v,p)+\min(v,p')$. Thus $C$ does not increase in this descent. If the new degree is bounded in terms of the fixed parameters then $H$ already has a positive lower bound by Northcott finiteness for nontorsion units below a fixed measure threshold. This use of the norm permits degree drops of any size.

Two further consequences of $C(\bar P)\le C$ will be used. First, for fixed $C$ choose $Y$ large enough that $(C+\ln(1+Y))/Y\le1/8$. The set of roots with mass greater than $e^{-Y}$ is stable under Frobenius, has at most $r=\lceil e^Y\rceil$ elements, and carries at least seven eighths of the mass. Second, for every descended unit of degree $n$ with $H\le1$,
```math
                           \ell\le A_C n(1+\ln n)                      \tag{2}
```
for all sufficiently large $n$, with bounded degrees already covered. Indeed if its reduction has $N$ distinct roots, $T(1/n)=N/n$. Thus $(N/n)\ln n\le C+\ln(1+\ln n)$. The discriminant has $\ell$-valuation at least $n-N$, by applying the multiplication matrix to the derivative, and absolute value at most $n^ne^{2n}$ by Hadamard on the power-basis Vandermonde. Hence $\ln\ell\le(\ln n+2)/(1-N/n)$. Substituting the preceding bound gives $\ln\ell\le\ln n+\ln(1+\ln n)+O_C(1)$, since $(\ln(1+\ln n))^2/\ln n$ is bounded. This proves (2). [Discriminant and norm argument for a residue polynomial with few roots](a-positive-fraction-for-every-factor-of-a-signed-polynomial-with-few-residue-roots.md)

## The terminal degree and the middle of a stride interval

Suppose first that a marked unit of degree $n\le M\ell$ satisfies (2) and a Frobenius-stable set of at most $r$ residue roots carries mass at least $\eta>0$. Here $M\ge1$ is fixed. Use stride $s=\ell$ and let $G$ be the product of the linear factors at the $`\ell`$th powers of these roots. This gives $t\le r$ and $g\ge\eta n/M$ since each multiplicity $m\le M\ell$ satisfies $\min(m,\ell)\ge m/M$. Choose a fixed $k$ with $k+1\ge4rM/\eta$. If the power degree does not exceed $k$, the norm descent has bounded degree. Otherwise (1) gives
```math
       \frac{k\ell}{n}H\ge \frac{3\eta}{4M}\ln\ell-\frac12\ln(k+1).
```
For large $\ell$ this gives a fixed positive lower bound on $H$. In fact $(n/\ell)\ln\ell$ is bounded below by (2) and $n\le M\ell$. At any bounded $\ell$ use the first $\ell$-power at least $n$ on the same product of linear factors. It then has at most $r+1$ terms, span $O(n)$ and detects $\eta n$ degrees, so the uniform sparse gcd estimate applies. The same bounded-prime argument works at every initial degree. [Sparse gcd estimate at the marked unit](../2026-12-13/a-uniform-fraction-from-a-sparse-polynomial-modulo-any-prime.md)

For the general degree $d$, use the largest $\ell$-power $s\le d$, so $1\le b=d/s<\ell$. Take the head set $S$ of at most $r$ roots of mass at least $7/8$ in total. If $b\le8r$, the $`s`$th power of the radical of $S$ already detects at least $7d/(8b)$ with at most $r+1$ terms and linear span, by $\min(s,m)\ge m/b$. Otherwise prescribe the polynomial
```math
             G(Y)=\prod_{z\in S}(Y-z^s)^{\lfloor m_z/s\rfloor}.
```
Its degree $t$ satisfies $3b/4\le t\le b$, and $G(X^s)$ divides $\bar P$ with degree $s t$. Put $k=\lceil8b\rceil$. If the power degree exceeds $k$, (1) gives
```math
          \frac{k}{b}H\ge\frac58\ln\ell-\frac12\ln(k+1)
                       \ge \frac18\ln\ell-\frac12\ln 10 .
```
We used $b<\ell$ and $k+1\le10\ell$. This gives uniform positive $H$ for large $\ell$ because $k/b\le9$. Otherwise the norm descent gives a unit of degree $n\le k\le9\ell$ with the same upper bound on $C$ and no greater logarithmic measure. The terminal-degree argument applies with $M=9$. This proves the first theorem in all cases.

To see why bounded Shannon entropy suffices, for entries $p_z\le e^{-1}$ one has $y\min(p_z,e^{-y})\le -p_z\ln p_z$ for every $y\ge0$, using that $y e^{-y}$ decreases at $y\ge1$. There are at most two larger entries, each contributing at most $1/e$. Thus $C(\bar P)$ is bounded in terms of the Shannon entropy. The converse can fail even for multiplicities of the right denominator. Put one mass at $1-j/d$ and $j$ masses at $1/d$, with $j=\lfloor d\ln(1+\ln d)/\ln d\rfloor$ for large $d$. The entropy grows as $\ln(1+\ln d)$. Nevertheless $C(\bar P)$ stays bounded for this profile. For $0\le y\le\ln d$ bound the contribution from the first mass by $1/e$ and the rest by $yj/d$. The convex function $yj/d-\ln(1+y)$ is nonpositive at both endpoints. For $y\ge\ln d$ all terms of $yT(e^{-y})$ decrease.

For the majority theorem, fix $\eta>1/2$. The set can be made Frobenius-stable by discarding roots of mass below a fixed small cutoff and including every conjugate of the rest. This costs an arbitrarily small fixed loss in $\eta$ and still leaves a strict majority on boundedly many sites. Choose $\delta>0$ with $\eta>1/2+3\delta$ for the resulting set. At $b$ above a fixed threshold the same $G$ satisfies $t/b\ge\eta-\delta$. Choose $k=\lceil b/\delta\rceil$; then $g/d-t/(k+1)>1/2+\delta$. Inequality (1) wins against $\tfrac12\ln(k+1)$ for large $\ell$ if the power degree exceeds $k$. At bounded $b$ or bounded $\ell$ use the sparse certificates above. If $s=1$ use the terminal-degree argument directly with $M=1$ and the assumed prime bound in (2). If $s\ge\ell$ and the power keeps its degree, then $d=sb>k$ for all large $\ell$. More generally the degree condition is needed only at this one $s$ and only when the other cases do not apply. For a Salem number there is a unique conjugate outside the unit disk. A strict degree drop would give at least two conjugates with the same power as that exterior conjugate, which is impossible.

## When the mass is spread over a growing number of repeated roots

At the same largest stride $s\le d$ one can use **all** observed roots, without choosing a head set. Put
```math
        \lambda=\frac{s}{d}\sum_z\lfloor m_z/s\rfloor .
```
Use the product $G(Y)=\prod_z(Y-z^s)^{\lfloor m_z/s\rfloor}$ in (1). Here $t=\lambda b$, $g/d=\lambda$, and $0\le t\le b<\ell$. For any $0<\delta<1$, if
```math
      \lambda\ge\frac{\ln b}{2\ln\ell}+\delta,
      \qquad [\mathbb Q(\alpha^s):\mathbb Q]>k=\lceil4b/\delta\rceil ,
```
then $H\ge c_\delta\ln\ell-O_\delta(1)$. In fact $t/(k+1)\le\delta/4$, $k+1\le(4/\delta+2)b$ and $k/b\le4/\delta+1$. For bounded primes the same lower growth hypothesis on $\lambda$ gives a fixed positive gap even without this rank test, since $G(X^s)$ has at most $\ell+1$ terms, span at most $d$ and detected fraction at least $\delta$. For power-degree-stable units the rank test is automatic at all sufficiently large primes when $s\ge\ell$. This certificate allows even uniform mass on a growing number of roots.

For example, suppose $d=b\ell$ for an integer $1\le b<\ell$ and the reduction is an exact $`\ell`$th power. Then $\lambda=1$. If $[\mathbb Q(\alpha^\ell):\mathbb Q]>4b$, (1) at $k=4b$ gives
```math
               H\ge\frac{\ln\ell}{16}-\frac{\ln5}{8}.
```
In particular no marked Salem factor of a signed binary collision can have this profile for arbitrarily large $\ell$: its exterior root is less than two by the geometric series bound for signed coefficients. This conclusion is uniform in all the residue root orders and in $b$.

The stated profile with an unbounded number of equal masses occurs among genuine Salem units. For odd primes $\ell\to\infty$ take $m=\lfloor(\ell-3)/4\rfloor$, $L=m\ell$ and distinct $a_1,\ldots,a_m$ in the prime field different from $\pm2$. There are monic irreducible integer trace polynomials $Q$ of degree $L$ with one root above two and all others in $(-2,2)$ such that $\bar Q=\prod_i(Y-a_i)^\ell$. To see this, take a monic integer polynomial $J$ of degree $L-1$ with distinct roots in $(-2,2)$, for instance the Chebyshev polynomial $U_{L-1}(Y/2)$. By the Chinese remainder theorem choose $E$ of degree below $L$ such that $YJ+E$ has the required residue polynomial at $\ell$ and equals $Y^L+2$ modulo four. Put $Q=(Y-M)J+E$ with $M$ a sufficiently large positive multiple of $4\ell$. It is Eisenstein at two. Sign changes near each simple root of $J$ give at least $L-1$ real roots in the interval, and their sum with the remaining root is $M+O(1)$, putting that last root above two.

The lift $X^LQ(X+X^{-1})$ is irreducible. The field generated by a root $v>2$ of $Q$ is totally real, while $v^2-4$ is negative at an embedding with $|v|<2$, so cannot be a square there. The lift has one exterior root and one interior root, giving a Salem unit. Its reduction is $\prod_i(X^2-a_iX+1)^\ell$ with $b=2m$ distinct roots each of mass $1/b$. Thus both the bounded-entropy and fixed-majority hypotheses can fail throughout this class, while the degree and full-stride multiplicity estimate applies.

## How many roots can carry a fixed fraction of the degree?

The ceiling at each root gives a test on *any* part of the marked residue distribution. For a Frobenius-stable set $S$ of $R_S$ roots carrying mass $\rho$, prescribe
```math
       G(Y)=\prod_{z\in S}(Y-z^s)^{\lceil m_z/s\rceil}.
```
Now $g/d=\rho$ and $t\le\rho b+R_S$. This time $s$ can be any positive power of $\ell$. Consider a sequence with $\ell\to\infty$, $s\ge\ell$, $b=d/s\ge1$, and
```math
                  \frac{\ln b}{\ln\ell}\longrightarrow\gamma<2.
```
Assume the power $s$ preserves the degree. If $H\to0$, then **every set of $O(b\ln\ell)$ residue roots carries at most $(\gamma/2+o(1))d$ of the marked degree**. At primes comparable to $\sqrt d$, no such set can carry a fixed fraction above one half; at primes comparable to $d$ with $\ell\le d$, its mass must tend to zero. In both statements one takes $s=\ell$.

Indeed fix $\lambda>1$, set $k=\lceil\lambda(b+R_S)\rceil$ and first take $S$ stable under Frobenius. If $R_S=O(b\ln\ell)$ then $k=O_\lambda(b\ln\ell)=o(d)$, so the rank hypothesis of (1) holds. Divide (1) by $\ln\ell$. Its left side tends to zero because $H\to0$. The coefficient cost $t/(k+1)$ is at most $1/\lambda$, and the logarithmic loss has limsup at most $\gamma/2$. Let $\lambda$ tend to infinity. For an arbitrary set of size at most $K=\lceil A b\ln\ell\rceil$ discard elements of mass below $\epsilon/K$ and include all roots above or equal to that threshold. This costs at most $\epsilon$ in mass and uses a Frobenius-stable set of size at most $K/\epsilon$. Let $\epsilon$ tend to zero. Positively, a fixed excess of the mass over $\gamma/2$ in such a set gives a fixed lower bound for $H$ along the sequence, by the same inequalities.

For a bounded-measure sequence with $H\le H_0$ let $R$ count *all* distinct roots. Then
```math
          \liminf \frac{R}{b\ln\ell}
                          \ge \frac{(1-\gamma/2)^2}{4H_0}.          \tag{3}
```
On any subsequence with bounded $R/(b\ln\ell)$ apply the preceding computation with $g=d$. It yields $\lambda H_0\liminf R/(b\ln\ell)\ge 1-1/\lambda-\gamma/2$ along a subsequence attaining the lower limit. Take $\lambda=2/(1-\gamma/2)$. For instance at primes comparable to $\sqrt d$ every Salem number below two has at least $(1/(16\ln 2)-o(1))(d/\ell)\ln\ell$ distinct geometric roots. On a sequence with $H\to0$ the ratio on the left of (3) must tend to infinity.

The degree-stable obstruction applies in the search for a counterexample to the general gap conjecture. If a power of a nontorsion unit generates a smaller field, take the relative norm to that field. This strictly lowers the degree, keeps the unit nontorsion and does not increase its log Mahler measure, by the norm argument above, which has no prime restriction for these two properties. Iteration terminates at a unit for which every positive power preserves the field degree. Thus a sequence contradicting the universal gap would yield such a sequence with the stated residue-mass constraints. This replacement does not assert that the new unit marks the same original finite prefix.

It remains open to bound the original selection fraction on inputs where the marked distribution spreads out at every auxiliary prime. Indeed when $H\to0$, the infimum of $C(\bar P)$ over all primes must tend to infinity by the theorem.
