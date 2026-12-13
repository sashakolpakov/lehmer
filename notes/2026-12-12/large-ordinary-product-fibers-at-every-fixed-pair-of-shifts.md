# Large ordinary product fibers at every fixed pair of shifts

Let $1<\lambda<\sqrt2$ be a fixed Salem number, $K=\mathbb Q(\lambda)$, $H=\log\lambda$, and $A_n$ the binary subset sums of $1,\ldots,\lambda^{n-1}$. For any fixed $h_1,h_2\in K$,
```math
  \log\max_{t\ne0}
     \#\{(u,v)\in A_n^2:(u-h_1)(v-h_2)=t\}
        =(2(\log2)H+o(1)) n/\log n .
```
The same asymptotic holds at every sufficiently large degree-one reduction at the natural width $n=\lfloor\log_2p\rfloor$. Moreover, for every fixed shift $h\in K$ the multiplicative graph on $`(A_n-h)\setminus\{0\}`$ has $(H+o(1))n/\log n$ directions with distinct subset products and largest eigenvalue at least $1/2-o(1)$. This also transfers to those reductions. Constants and width thresholds may depend on the shifts.

## Placing products in a prescribed translate

Use $D\ge1$ with $D h_i\in\mathcal O_K$ for both shifts and $M\ge1$ with $M\mathcal O_K\subset D\mathbb Z[\lambda]$. For any growing integer $k$, take distinct narrow-principal prime ideals of norm in $[X,2X]$, where $X=Ck\log(2k)$ for a sufficiently large constant depending on the field and $M$. Choose totally positive generators with both real logs within a fixed constant of $(\log X)/2$ and all neutral moduli bounded by one. Indeed the unit log lattice permits fixed negative log targets at the neutral places and allocates the remaining log norm equally between the two real places, with bounded log errors. Choosing the initial count to be a sufficiently large multiple of $k$, at least $3k$ such generators have one common invertible residue $r$ modulo $M\mathcal O_K$. Only the finitely many primes over $M$ can give a nonunit residue. No uniform distribution of these residues is required. [Narrow-class primes and the normalization](which-entire-layers-of-a-multiplicative-cube-fit-inside-the-ordinary-salem-sums.md#normalizing-all-products-in-one-layer)

Here is the common placement fact used below. Fix $h$ among the stated shifts, and let a family of positive-at-both-real-places products $b$ have the same residue $r^s$, neutral moduli at most one, and its two real logs in a rectangle with fixed small side length $\eta_h>0$ and center $(l_+,l_-)$. Suppose $l_++l_-\le(1-\epsilon)nH$ for a fixed $\epsilon>0$. There is one nonzero
```math
         g\in-Dh r^{-s}+M\mathcal O_K
             \quad\text{such that}\quad h+gb/D\in A_n
                         \quad\text{for all the products }b .
```
Indeed $h+gb/D\in\mathbb Z[\lambda]$ by the congruence. Choose $t_+,t_-\in(1/4,3/4)$ with $t_-\ne h_-$, where subscripts indicate the expanding and contracting real places. Prescribe the target scalar components
```math
    D(t_+\lambda^{n-1}-h_+)e^{-l_+},\qquad
    D(t_--h_-)e^{-l_-}
```
at the two real places and fixed nonzero bounded components at the neutral ones. For fixed sufficiently small relative errors and $\eta_h$ sufficiently small, the normalized expanding coordinate of $h+gb/D$ and its contracting coordinate both belong to a fixed compact subinterval of $(0,1)$. All neutral coordinates are bounded in terms of $h$ and $D$. The weighted product of the scalar target radii is at least $\exp(\epsilon nH-O_h(1))$. The congruence coset hits the required relative neighborhood for all sufficiently large $n$: divide by a balancing unit so that the archimedean radii become comparable, then use the fixed covering radius of the lattice $M\mathcal O_K$, valid for every translate of that lattice. The resulting native Salem window gives the assertion. [Binary coverage for bounded neutral coordinates](../2026-12-09/exact-parity-omissions-and-littlewood-multiples-at-a-small-salem-number.md#reaching-the-midpoint-in-both-real-places)

## Matching the upper bound for a shifted product

Choose even $k=(2\tau H+o(1))n/\log n$, with $0<\tau<1$ fixed. Form the products $b_S$ and $b_{S^c}$ of the prime generators on two complementary sets, each of size $k/2$. Each product satisfies the placement congruence with $s=k/2$. Its two real logs sum to at most $(k/2)\log X+O_K(k)\le(\tau+o(1))nH$. Partition the four real logs of the two products into boxes of sufficiently small fixed side lengths for $h_1,h_2$. The possible logs are $O_K(n)$, so one box contains at least $\binom{k}{k/2}/O_{K,h_1,h_2}(n^4)$ allocations. Apply the placement fact for each factor to obtain two fixed scalars $g_1,g_2$. The resulting ordered pairs of endpoints have common shifted product $g_1g_2\prod_i a_i/D^2$, which is nonzero. Distinct first-factor ideals make the pairs distinct. Let $\tau\uparrow1$.

For the upper bound, the integral nonzero product $D^2(u-h_1)(v-h_2)$ has norm at most $\exp(2nH+O_{K,h_1,h_2}(\log n))$. Its ideal divisors and the polynomially many compatible generators of each give the stated upper coefficient by the fixed-field divisor estimate. After reduction, equality of two shifted products compares degree-two expressions with the fixed shift parameters. After clearing the fixed denominators, the same norm cutoff with a fixed factor bounds any nonzero difference by less than $p$, using $2H<\log2$. The endpoint and shifted product tables transfer exactly, including exclusion of zero. [Divisor bound and transfer argument](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md#upper-estimate-and-exact-transfer)

## One-step graph overlaps after arbitrary fixed translation

Choose $k=(\tau H+o(1))n/\log n$. Pair $2k$ of the selected prime generators in such a way that within each pair their log coordinates at *both* real places differ by at most $k^{-1/4}$. This is possible by subdividing the bounded square of real logs after subtraction of $(\log X)/2$ from each coordinate. There are $O_K(k^{1/2})$ bins, hence at most that many unmatched elements when pairing within bins. Denote the pairs by $(a_i,b_i)$ and take the direction $z_i=a_i/b_i$ in each. The $2^k$ possible products $v$ selecting one generator from each pair are distinct by their ideals. Each has residue $r^k$, two real logs with sum at most $k\log X+O_K(k)\le(\tau+o(1))nH$, and bounded neutral coordinates.

In the plane of the two real logs, tile by squares of side $\eta_h$ and choose the grid offset uniformly in one square. The probability that a given cube edge crosses a grid line is at most $2k^{-1/4}/\eta_h$. Some offset thus cuts $o(k2^k)$ edges. In that grid at least one square contains a nonempty vertex set whose mean internal degree is at least $(1-o(1))k$, since the sum of all internal degrees over squares is $(1-o(1))k2^k$. The placement fact gives one scalar with $gv/D\in A_n-h$ throughout this square. The uniform unit vector on the resulting endpoints has Rayleigh quotient at least $(1-o(1))/2$ under the symmetric $2k$-term averaging operator for these directions, by counting each internal cube edge in both orientations. Thus its largest eigenvalue satisfies the asserted bound. Taking $\tau\uparrow1$ by a diagonal choice gives $(H+o(1))n/\log n$ directions.

All cube choices remain distinct after reduction, even choices outside the retained square. The norm of their nonzero difference is at most $\exp(k\log X+O_K(k))<p$ by the two real bounds and the neutral bound. The prime generators themselves reduce away from zero since their norms are below $p$. Thus the reduced directions have distinct subset products, and the same graph test holds at the prime. The construction supplies a spectral lower bound at each fixed translated Salem source; an absolute lower bound across all slow finite multipliers is still required. [Spectral criterion](a-multiplicative-cayley-graph-test-for-large-ordinary-product-fibers.md)

## The short-word threshold after translation

For $C>0$ and $m=\lfloor C\log n\rfloor$, require each graph direction on the width-$`n`$ set $`(A_n-h)\setminus\{0\}`$ to be a ratio of two nonzero elements of $A_m-h$. If $S_{n,m}(h)$ is the maximum $k\rho^2$ over dissociated directions with this property, then both natively and at the stated prime reductions,
```math
 \lim_{n\to\infty}\frac{\log S_{n,\lfloor C\log n\rfloor}(h)}{\log n}
     =\min(CH,1),\qquad
 S_{n,\lfloor C\log n\rfloor}(h)\asymp_{\lambda,h,C} n/\log n
                      \quad\text{when } C\ge1/H.
```
For $C>1/H$ the construction still has $(H+o(1))n/\log n$ directions and $\rho\ge1/2-o(1)$.

Indeed the common placement fact already succeeds whenever $mH-l_+-l_-$ exceeds a sufficiently large *constant* depending on $K,h,D,M$, since all normalized scalar boxes then contain a ball larger than the lattice covering radius. For a pair $a_i,b_i$ in the same fine bin this sum of logs is at most $\log X+O_K(1)$, and both have residue $r$. Thus their ratio lies in $(A_m-h)^\times/(A_m-h)^\times$ whenever $X\le c_{K,h}\exp(mH)$ for a sufficiently small constant. Here the superscript denotes removal of zero. At $C>1/H$ this holds with every fixed $\tau<1$ used above. At $C=1/H$ the floor gives $\exp(mH)\ge ne^{-H}$, so it holds with a sufficiently small fixed $\tau>0$. At $C<1/H$, take $k$ of order $\exp(mH)/m$ with a sufficiently small constant to guarantee the same constraint on $X=C_0 k\log(2k)$. The products across the long cube then have sum of real logs $o(nH)$ and the same grid argument goes through. 

Conversely the norms of integral nonzero width-$`m`$ factors $D(u-h)$ are at most $\exp(mH+O_{K,h}(\log m))$. Every short-word ratio, including a chosen lift of every reduced one, uses only prime ideals up to that bound. Each log modulus and valuation is $O_{K,h}(m)$ in absolute value. Counting valuation vectors and logarithms of possible unit multiples across the $2^k$ subset products of any dissociated family gives $k\le\exp(mH+O_{K,h}(\log m))$ as in the unshifted short-word argument; a modularly dissociated family has dissociated native lifts. The second upper bound $k\rho^2\le 2\log P(A_n-h)\ll_{K,h}n/\log n$ follows from the Cayley inequality and the shifted-product upper bound above with $h_1=h_2=h$. This proves the claimed threshold. [Short-word valuation estimate](a-multiplicative-cayley-graph-test-for-large-ordinary-product-fibers.md#how-long-the-words-defining-the-directions-must-be)

## The mean multiplicity on one subset also attains the peak coefficient

For a finite set $A$ of nonzero elements of an abelian group, write $U(A)=\max_{\varnothing\ne B\subseteq A}E(B)/|B|^2$, with $E(B)$ counting ordered quadruples in $B$ having equal pair products. At every fixed shift in the theorem,
```math
     \lim_{n\to\infty}\frac{\log n}{n}\log U((A_n-h)^\times)
                       =2(\log2)H .
```
The same limit holds for the weighted fourth-moment maximum and for $\sup_D |D|\rho_D^2$ over finite symmetric sets of nonidentity directions when relations among the directions are unrestricted. Their comparisons with $U$ lose only powers of $\log(3|A_n|)$. [Comparison and full layer energy calculation](which-uniform-multiplicative-walk-recovers-the-sharp-product-count.md)

For the lower bound take $0<\delta<1/4$, $0<\tau<1$ fixed, $s\sim\tau nH/\log n$ and $k\sim s/\delta$ with $s$ integral. Use $B$ consisting of all products of $s$ out of $k$ balanced prime generators of the same residue from the construction above. Its size is $\binom{k}{s}$, and it satisfies the same real and neutral bounds for the placement fact. Two independent uniform $s$-subsets have expected intersection $s^2/k$. Reassigning indices occurring exactly once between their two factors, the central binomial coefficient bound and Jensen give $E(B)/|B|^2\ge 4^{s(1-s/k)}/(2s+1)$.

Partition $B$ into $N=O_{K,h}(n^2)$ rectangular log cells $B_j$ as above. Some scalar multiple of every $B_j$ lies in $A'=(A_n-h)^\times$. The scalar can depend on the cell. In the common ambient multiplicative group, the triangle inequality in the Fourier fourth norm, Parseval, and the definition of $U$ give
```math
  E(B)^{1/4}\le\sum_j E(B_j)^{1/4}
     \le U(A')^{1/4}\sum_j |B_j|^{1/2}
     \le U(A')^{1/4}(N|B|)^{1/2}.
```
The Fourier argument uses the compact character group of the finitely generated multiplicative subgroup of all elements under consideration. Thus $U(A')\ge E(B)/(N^2|B|^2)$. Taking $\delta\downarrow0$ and $\tau\uparrow1$ gives the lower coefficient. The shifted product-table maximum bounds $U(A')$ from above. At the reducing primes the full table transfers, giving the same $U$ and preserving the other comparisons.
