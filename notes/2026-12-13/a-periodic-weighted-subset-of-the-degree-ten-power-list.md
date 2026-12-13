# A periodic weighted subset of the degree-ten power list

The supplied manuscript *Weighted subset sums of powers modulo a prime* retains every third position in its degree-ten example. Its branching argument can be iterated with different gaps. Let $\rho=1.17628081825\ldots$ be the positive root greater than one of
```math
 P(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1 .
```
For every width $a$, retain the positions
```math
 J_a=\{\lfloor 48j/19\rfloor:j\ge0\}\cap[0,a).
```
Then $|J_a|=\lceil19a/48\rceil$. Every real subset sum of the powers $\rho^i$ on $J_a$ receives total weight at most one, giving each subset $S$ weight $2^{-|S|}$ **including** the empty subset. In fact the same cap holds for the total mass in any closed interval of length $2^{-25}$. The proof below gives a finite integer certificate for the bound at every width.

## Transfer to the prime cyclic group

Let $p$ be a prime, $n=\lceil\log_2p\rceil$, and $a=\lfloor\log_2 n\rfloor$. If every signed relation of degree less than $a$ at $x\in\mathbb F_p^\times$ also vanishes at $\rho$, all subset words in a modular fiber have the same real sum. Hence the explicit $J_a$ passes at $x$, including the nonempty test at zero. This hypothesis holds at every root of the minimal polynomial $f$ of $\rho$ modulo every sufficiently large reducing prime. Indeed a nonzero norm of a signed word evaluated at $\rho$ has absolute value at most $a^{\deg f}M(f)^{a-1}<p$.

For these multipliers the bounds on the best size $D_a(x,2)$ now give
```math
 \frac{19}{48}\ \le\ \liminf\frac{D_a(x,2)}a
    \le\limsup\frac{D_a(x,2)}a
    \le\frac{\ln\rho}{\ln(3/2)}<0.400424 .
```
Here the lower bound is $0.3958333\ldots$. The upper bound follows by counting all native subset sums in the embedding box and comparing their count with the total nonempty weight $(3/2)^{|J|}-1$. The polynomial has only $\rho$ outside the unit circle, so $M(f)=\rho$. The same norm estimate at $T^r-1$ gives $p\le 2^{\deg f}\rho^r$ for the order $r$ of $x$, hence $r\ge n$ eventually. [Embedding count and the every-prime criterion](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md)

## A direct strengthening of the two-branch argument

For any finite positive increasing list with successive ratios at least $\beta>(1+\sqrt5)/2$, choose an integer $L\ge1$ with $\beta^2-\beta-1>\beta^{2-2L}$. Let $K_L$ solve $\sum_{j=1}^{L} K_L^{-j}=1$, so $1\le K_L<2$. At every exact sum the full weight of its representations, now giving each subset weight $K_L^{-|S|}$, is at most one. This applies to every sublist since deleting terms preserves the ratio bound. At $\beta=\rho^3$ the inequality already holds for $L=5$.

To represent a positive target $y$, discard all available terms exceeding it. If the largest remaining term is $v$, the largest chosen term must be $v$ or its immediate predecessor. The sum of all terms below both is strictly less than $v/[\beta(\beta-1)]<v\le y$. Denote these choices by $A$ and $B$ respectively, removing terms at and above each choice before continuing. A choice $B$ always leaves a positive residual target.

There cannot be $L$ consecutive choices $B$. After such choices the original target, divided by $v$, would be at most
```math
 \sum_{j=0}^{L-1}\beta^{-(2j+1)}+
 \frac{\beta^{-2L}}{1-\beta^{-1}}
 =\frac{\beta+\beta^{2-2L}}{\beta^2-1}<1 .
```
Thus every completed representation of a positive target starts with one of $A,BA,\ldots,B^{L-1}A$. Each such string determines all the sites it selects from the given list and target. For the remaining sites, induction on the length bounds the mass by one, including at residual target zero. The possible initial strings have total weight at most $\sum_{j=1}^L K_L^{-j}=1$. This proves the claim. The mixed-gap selection above goes further at the original weights by permitting some successive ratios below the golden ratio.

## The interval recurrence

Write $v_j=\rho^{\lfloor48j/19\rfloor}$. Successive ratios are $\rho^g$ with $`g\in\{2,3\}`$. Index a phase by the gap from one retained site to the next. The sequence of gaps has period 19. The proof also works for positive lists starting at any phase with first term at least one, when the ratios vary independently in the following intervals for the prescribed gaps. Put $Q=10^8$ and use
```math
  (l_2,h_2)=(138363655,138363658),\qquad
  (l_3,h_3)=(162754514,162754515),\qquad
  l_g/Q\le v_j/v_{j-1}\le h_g/Q .
```
Exact substitution into $P$ gives opposite signs at $1.17628081825$ and $1.17628081826$. In ascending degree the coefficients of $P(1+u)$ have one sign change, so $P$ has only one real root greater than one. Squaring and cubing the endpoints give the inclusions for $\rho$.

Fix $w=2^{-25}$. For a prefix ending in $v$, let $F(t)$ be the weight of all its subsets whose sums lie in $[tv-w,tv]$. If $F_{\rm old}$ is the function for the preceding prefix and $s=v/v_{\rm old}$, then
```math
 F(t)=F_{\rm old}(st)+\tfrac12 F_{\rm old}(s(t-1)).
```
The two terms correspond to omitting and using the last site. The function is zero at $t<0$ and $t\ge4$. Indeed successive ratios are greater than $15/11$, so all subset sums divided by the latest term are bounded above by $1/(1-11/15)=15/4$, and $w/v<1/4$.

## An integer upper bound for every interval location

Let $B=2^{23}$ and split $[0,4)$ into $4B$ half-open cells $[j/B,(j+1)/B)$. Store upper bounds on $F$ in integer units of $2^{-29}$, with one additional zero entry for the upper exterior. Start with one on every cell. For the gap $g$, the possible input cells for the first term of the recurrence have indices in
```math
 \left[\left\lfloor\frac{l_gj}{Q}\right\rfloor,
       \left\lceil\frac{h_g(j+1)}{Q}\right\rceil-1\right].
```
Cap both indices at $4B$. Write $z_j$ for the maximum of the previous bounds on that range. The raw bound at cell $j$ is $z_j$ plus half of $z_{j-B}$ rounded upwards in integer units. The latter contribution is zero for $j<B$. A phase passes at this depth if the largest **raw** value is at most one. Before proceeding to the next phase, cap each entry at one.

To justify capping, suppose some finite prefix in this class violates the result and take a violation of least length. All its proper prefixes satisfy the cap for every interval. Choose a passing depth for the phase of its last position. Start the recurrence that many steps back, bounding the earlier prefix by one, and use the cap on proper prefixes only. If the actual prefix is shorter than the passing depth, start at the table just before its first site. For this empty prefix choose a virtual preceding term giving the prescribed ratio, so $v_{\rm old}>1/2$. Its mass is nonzero only for $0\le t\le w/v_{\rm old}<1/B$. Every table has value one in cell zero, since dilation of that cell meets cell zero. Thus the table dominates the empty prefix also in this case. At the last step the raw bound itself is at most one, contradicting the proposed violation. This argument proves all widths once each phase has a passing depth.

The [integer verifier](verify_periodic_weighted_prefix.cpp) follows one cyclic sequence of tables. Each cell range uses a floor and an integer ceiling, and each halving rounds upward. All 19 phases pass. In their cyclic order the first passing depths recorded in this run are
```text
305 173 326 137 233 215 235 160 256 162 258 183 260 223 281 168 302 208 228
```

From the repository root the certificate can be reproduced with a C++17 compiler.
```sh
c++ -O3 -std=c++17 notes/2026-12-13/verify_periodic_weighted_prefix.cpp -o /tmp/verify-periodic-weighted-prefix
/tmp/verify-periodic-weighted-prefix
```

The prefix and interval bounds use the two specified ratio ranges. Obtaining a fixed positive density for every eligible multiplier remains open.
