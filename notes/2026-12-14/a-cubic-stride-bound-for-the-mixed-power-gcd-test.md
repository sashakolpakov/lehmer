# A cubic stride bound for the mixed-power gcd test

Let $B$ be a monic irreducible reciprocal polynomial of degree $2s$, with $s\ge2$, defining a nontorsion unit. Choose its inverse pairs $z_i^{\pm1}$ with $|z_i|\ge1$. Put $t_i=z_i+z_i^{-1}$, $Q(X)=\prod_i(X-t_i)$, $`\Delta=|\mathop{\mathrm{disc}}Q|`$, and $H=\ln M(B)=\sum_i\ln|z_i|$. Let $D_k(z+z^{-1})=z^k+z^{-k}$ and set
```math
                  W_k=\prod_{i\ne j}(D_k(t_i)-t_j).
```
This is a nonzero rational integer. An equality would imply $z_i^k=z_j^{\pm1}$, forcing $k=1$ by equality of positive heights, and then the two inverse pairs would agree. The valuations of $W_k$ at $p\nmid\Delta$ count mixed-power coincidences modulo successive powers of $p$. [Integer matrix and congruence counts](when-powers-from-different-inverse-pairs-agree-at-large-order.md#a-single-finite-test-whose-supremum-is-the-logarithmic-measure)

## One finite calculation for every degree

Assume $0<H\le\ln(4s)$, as holds for every factor of a signed collision. Take **prescribed** integers $K=1024s^3$ and $L=64s^3$. From $\prod_{K\le k<K+L}|W_k|$ remove every prime power supported on primes dividing $\Delta$, and call the result $U$. Write $J=\sum_{K\le k<K+L}(k+1)$. Then
```math
    \frac H2\ \le
    \ A(B):=\frac{\ln U/(s-1)-Ls\ln4}{J}
           \ \le\ H.                                                 \tag{1}
```
Thus a uniform positive lower bound for this one expression is equivalent to a uniform positive measure gap in the reciprocal signed class. No choice of prime, precision or exponent enters the test. Repeatedly dividing by the gcd with $\Delta$ computes $U$ without factoring. A fixed lower bound on $A(B)$ gives a fixed fraction of original positions whose binary subset sums are all distinct. The constant in (1) compares the test with the actual measure; the existence of an absolute positive lower bound for $A(B)$ remains open. [Normalization and extraction](one-rotated-gcd-pattern-remains-after-removing-finitely-many-signed-factors.md)

In particular, for a fixed integer $b\ge1$, the test $A(B)\ge(\ln2)/b$ is the exact integer comparison
```math
                   U^b\ \ge\ 4^{bLs(s-1)}2^{(s-1)J}.                \tag{4}
```
Every factor with $H\ge2(\ln2)/b$ passes. For a Salem mark, passing guarantees that every $`b`$th original position can be kept, since at the exterior root its $`b`$th power is at least two. In the general reciprocal case the all-width extraction theorem applies to the same height lower bound. A single $b$ working in (4) for the entire marked class would give the required uniform result.

## Computing the test in the original prime cyclic group

At an eligible prime $p$, set $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor$ and suppose $a\ge128$. If a signed collision occurs among the $a$ sites, take one of its signed polynomials $F$, trimmed of leading powers of $X$. Let $B$ be the monic irreducible factor marked by $x$ modulo $p$. The following computation applies whenever $B$ is reciprocal. A reciprocal quadratic nontorsion unit has integer trace of absolute value at least three and hence a root of modulus greater than two, impossible for a signed collision. Thus $s\ge2$. Powers substituted into $B$ and roots differing by roots of unity are allowed.

One can recover $B$ canonically from finite residues alone. Among monic polynomials of degree below $a$ whose integer coefficients have absolute value at most $4^a$ and whose value is zero at $x$ modulo $p$, choose one of least degree. This polynomial exists and is unique. Indeed $M(B)\le\sqrt a$ from the signed host by Jensen and Parseval, and every coefficient of $B$ is bounded by $2^{\deg B}\sqrt a\le4^a$. If $V$ is any candidate, then
```math
    |\mathop{\mathrm{Res}}(B,V)|\le (a4^a)^{\deg B} M(B)^{\deg V}\lt p .
```
The bound follows by evaluating at the conjugates; the strict inequality follows from $\log_2 p>2^a-1$. The resultant is divisible by $p$ and must be zero. Hence $B$ divides every candidate, proving uniqueness. In practice one can instead factor any single short signed collision over the integers and select the factor vanishing at $x$. [Transfer of the full binary equality partition](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

The height hypothesis in (1) follows directly from the degree of $B$, even when the collision is much longer. Trim $F$ so its constant has absolute value one and put $d=2s$, $r^2=d/(d+1)$. In Jensen's formula at $r$, the contracting roots of $B$ contribute at least $H+d\ln r$. The mean log absolute value of $F$ there is at most $-\tfrac12\ln(1-r^2)$ by the coefficient square sum. Hence $H\le(1+\ln(d+1))/2<\ln(4s)$.

Compute the trace polynomial $Q$ from $B$, its discriminant, and the product of the $W_k$ **modulo the input prime $p$**. For example use the divided-difference determinant in the linked matrix formula. Both integers are recovered exactly from their balanced residues by taking absolute values. Indeed $s<a$, $H\le(\ln a)/2$ and the archimedean bounds give
```math
  \log_2\!\left(2\max\left\{\Delta,\prod_{K\le k\lt K+L}|W_k|\right\}\right)
       \le 70000 a^7(1+\log_2 a)<2^a-1<\log_2 p .
```
For the product use $J\le64\cdot1088s^6$, and for the discriminant use the bound proved below. The middle inequality holds at 128 and its left side grows by a factor less than two at each later integer. Stripping the common prime divisors of these two recovered integers now gives $U$. In particular the test uses no search for favorable auxiliary primes and needs no torsion-class normalization. The primes where $W_k$ has useful divisibility need not include the original prime itself.

## Discarding the largest loss at each place

The following estimate allows **any** set $S$ of $m$ excluded rational primes. Let $I$ be an interval of $L\ge2$ consecutive positive strides and write $U_S(k)$ for the part of $|W_k|$ prime to $S$. One may delete at most $2s(s-1)(m+1)$ strides, obtaining $I'$, for which
```math
 \sum_{k\in I'}\left((s-1)kH-\ln U_S(k)\right)_+
       \le (s-1)L\big[2s\ln2\,(2+\ln L)+LH\big].                  \tag{2}
```
Here $(x)_+=\max(x,0)$. The estimate is independent of the sizes of the excluded primes.

At the chosen complex embedding,
```math
 D_k(t_i)-t_j=z_i^k(1-z_j z_i^{-k})(1-z_j^{-1}z_i^{-k}).
```
For each of the $2s(s-1)$ choices $(i,w)$ with $w=z_j^{\pm1}$, $j\ne i$, use the archimedean loss $\ln^-|1-wz_i^{-k}|$, where $\ln^-x=\max(0,-\ln x)$. At each $p\in S$ fix one place of the splitting field and use the loss $v_p(1-wz_i^{-k})\ln p$, normalizing $v_p(p)=1$. All these local factors are integral at $p$ since the roots are units. The sum of losses dominates the positive part in (2).

For each choice of pair and place delete a stride attaining its largest loss. Among the $r$ largest losses for the same pair and place, $r\ge2$, two strides differ by some $1\le j\le(L-1)/(r-1)$. The identity
```math
 1-z_i^{-j}=(1-wz_i^{-k-j})-z_i^{-j}(1-wz_i^{-k})
```
bounds the $`r`$th largest loss by the loss on $1-z_i^{-j}$ at this place, with an extra $\ln2$ at the complex embedding. This uses $|z_i^{-j}|\le1$ there and the ultrametric inequality at $p$. In particular the bound uses the separation of two powers of the same root, independent of the target $w$.

The losses for these short differences have a common integer budget. Put $`R_j=|\mathop{\mathrm{Res}}(B,X^j-1)|\ge1`$. Writing $\ln^+x=\max(0,\ln x)$ gives
```math
 2\sum_i\ln^-|1-z_i^{-j}|+\ln R_j
      =jH+2\sum_i\ln^+|1-z_i^{-j}|\le jH+2s\ln2.
```
Also $v_p(R_j)=2\sum_i v_p(1-z_i^{-j})$. Thus, after summing over all targets $w$, sources $i$ and places in the estimate at rank $r$, the short differences cost at most
```math
              (s-1)\sum_{j\le(L-1)/(r-1)}(jH+2s\ln2).
```
In the sum over $2\le r\le L$, each $j$ occurs at most $(L-1)/j$ times. Add the archimedean $\ln2$ per rank and pair, and use $\sum_{j<L}1/j\le1+\ln L$. This proves (2), including when some excluded primes ramify.

## Proof of the cubic bound

The discriminant of $Q$ is at most $(4s-3)^s e^{2(s-1)H}$. Indeed its Vandermonde determinant can use the monic basis $1,D_1,\ldots,D_{s-1}$, and the squared norm of row $i$ is at most $(4s-3)|z_i|^{2(s-1)}$. For $H\le\ln(4s)$ fewer than $8s$ primes divide $\Delta$. Otherwise the product of even the smallest $8s$ distinct primes would exceed $(4s)^{4s}$, more than the discriminant bound. Taking $S$ to be those primes, (2) therefore deletes at most $L/4$ indices. Since $U_S(k)\ge1$ also on all the deleted indices,
```math
 \frac{\ln U}{(s-1)L}\ge (3K/4-L)H-2s\ln2\,(2+\ln L).
```
Dimitrov's house bound at degree $2s$ gives $H\ge(\ln2)/(8s)$ by reciprocity. For $L=64s^3$ and $s\ge2$, $3+\ln L\le5s$. Consequently $2s\ln2(3+\ln L)\le80s^3H$. Subtracting $s\ln4$ from the preceding lower bound gives at least $(768-64-80)s^3H$. Since $J/L\le K+L=1088s^3$, the lower side of (1) follows. The upper side follows from $\ln|W_k|\le(s-1)(k+1)H+s(s-1)\ln4$ at each stride. [Dimitrov's theorem](https://annals.math.princeton.edu/articles/22975) · [Archimedean bound for the mixed product](when-powers-from-different-inverse-pairs-agree-at-large-order.md#an-integer-that-measures-all-the-equalities)

For the signed Salem quartic $X^4-X^3-X^2-X+1$, the prescribed product has $3{,}391{,}386$ binary digits after removing the prime 13. The exact comparison $U^2>16^{2L}2^J$ certifies $A(B)>(\ln2)/2$ and hence distinct sums on every second position at every marked width. This example runs the same prescribed calculation used in (1). Here $Q=X^2-X-3$ and the other trace is $1-z$ for a root $z$ of $Q$.

```gp
q=x^2-x-3; z=Mod(x,q); s=2; K=1024*s^3; L=64*s^3; D=abs(poldisc(q));
a=2; b=z; vals=vector(L);
for(k=2,K+L-1,c=z*b-a;a=b;b=c;if(k>=K,u=abs(norm(b+z-1));if(!u,error("zero"));vals[k-K+1]=u/D^valuation(u,D)));
U=prod(i=1,L,vals[i]); J=L*(2*K+L+1)/2;
if(gcd(U,D)!=1||logint(U,2)+1!=3391386||U^2<=16^(2*L)*2^J,error("quartic bound"));
```

## Which primes carry the measure at almost every stride?

Fix $B$, without an upper bound on $H$, and let $o_p$ be the smallest multiplicative order of any root of $B$ in the residue algebraic closure. For a set of strides of natural density one,
```math
 \frac1{(s-1)k}
   \sum_{\substack{p\nmid\Delta,\ p>k\sqrt{\ln k}
                     \\ o_p>\sqrt{k}(\ln k)^{1/4}}}
       v_p(W_k)\ln p\ \longrightarrow\ H.                           \tag{3}
```
In particular the contribution comes from actual mixed-power coincidences at primes larger than the stride, with all root orders simultaneously above the displayed cutoff. Valuations include repeated coincidences through higher powers of a prime.

For a dyad $X\le k<2X$ one can exclude any set $S_X$ of $m=o(X)$ primes chosen even after inspecting the entire dyad. Partition into intervals of length $L=\lceil\sqrt{X(m+1)}\rceil$ and discard a last incomplete interval. By (2) the fraction deleted is $O_B((m+1)/L+L/X)=o(1)$. Over the other strides the average positive loss, divided by $X$, is $O_B((L+\ln L)/X)=o(1)$. The upper bound for $\ln|W_k|$ then gives convergence to $H$ in density. Taking a sequence of tolerances tending to zero slowly gives convergence on one density-one set of integers.

Choose $S_X$ to include the divisors of $\Delta$, primes at most $2X\sqrt{\ln(2X)}$, and primes with $o_p\le T=\sqrt{2X}(\ln(2X))^{1/4}$. The elementary prime-count bound $\pi(y)\ll y/\ln y$ makes the first size cutoff cost $O(X/\sqrt{\ln X})$ primes. The order cutoff costs the same: all such primes divide $\prod_{j\le T} R_j$, whose log is $O_B(T^2)$. A product of $b$ distinct primes is at least $(b+1)!$, so $b=O_B(T^2/\ln T)$. Both counts are $o(X)$, proving (3). The estimate is for each fixed factor; the uniformity across degrees in (1) uses the smaller list of primes dividing $\Delta$.

If no two distinct native roots have torsion quotient, the source root of every counted coincidence can also be required to have order **greater than $k^{2/3}(\ln k)^{1/3}$** in (3). This bound concerns the root being raised to the $`k`$th power. To prove it, take two native roots $u,v$ from different inverse pairs. They are multiplicatively independent modulo torsion: a relation between their powers forces equal absolute exponents by their equal positive heights, contrary to the normalization even after inversion. If the reductions generate a subgroup of order at most $T$, the products $u^a v^b$ for $0\le a,b\le\lfloor\sqrt T\rfloor$ cannot all be distinct there. This prime divides one of the nonzero absolute norms of $1-u^i v^j$ with $|i|,|j|\le\sqrt T$, $(i,j)\ne(0,0)$. There are $O(T)$ such norms and each has log at most $O_B(\sqrt T)$, by the triangle inequality at every embedding. Accounting for all native pairs gives $O_B(T^{3/2}/\ln T)$ possible primes. At $T=(2X)^{2/3}(\ln(2X))^{1/3}$ this is $o(X)$. Exclude all these primes in the dyadic argument. At a mixed hit $u^k=v^{\pm1}$ in the residue field, the joint subgroup has precisely the order of $u$. This permits the extra restriction without changing the limit. [Small-subgroup counting for inverse-pair representatives](the-only-rotated-gcd-profile-left-at-small-measure.md)

In this class there are also linearly many **distinct strides with distinct prime witnesses**. Let $g=2s(s-1)$. For all sufficiently large $X$ depending on $B$, one can match at least $X/(1024g)$ strides in $[X,2X)$ to different primes at which these mixed hits occur, with all three cutoffs just proved. To see this, take a maximal matching outside the $o_B(X)$ primes excluded in the dyadic proof, with cutoffs chosen at $2X$. Suppose its size is below $X/(1024g)$, and add the matched primes to the exclusions. Split the dyad into 16 intervals of length $L=\lfloor X/16\rfloor$ and disregard fewer than 16 residual indices. For large $X$ the number deleted by (2) over all intervals is at most $X/16$. On remaining indices with $U_S(k)=1$ the positive loss is at least $(s-1)XH$. Their number by (2) is at most $X/16+O_B(\ln X)$. Consequently more than half the strides have a prime witness outside the enlarged exclusion set. A maximal matching must already match every one of these strides, a contradiction. This supplies many individual primes. A field-independent positive lower bound on their total logarithmic weight at the scale of (1) would require a further estimate.
