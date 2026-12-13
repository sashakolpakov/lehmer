# What fails when the first binary block no longer uses consecutive powers

Let $p$ be any sufficiently large prime with $m=\lceil\log_2p\rceil=2s$ even. Fix $L=(\ln m)^a$ with $a=2$ or $4$. There is a primitive root $x$ and a set $J\subset\mathbb Z/(p-1)$ of exactly $s$ indices with $J\cap(J+s)=\varnothing$. Put $z=x^s$, and for an index set $E$ write $S(E)$ for the ordinary subset sums of $x^e$ over $e\in E$. Let $A=S(J)-S(J)$, and let $D,D'$ be the diameters for the step sets $A,A+zA$, respectively. Then
```math
 \begin{gathered}
     D=\exp(L+O(1)),\qquad D'/D=1/2+o(1),
     \\ \ln |S(J\cup(J+s))|\ll m\ln m/L,
     \\ C_k(z)\ge p^{1/(k+1)}/m^{11}\qquad(1\le k\le m).
 \end{gathered}                                                         \tag{1}
```
Here $C_k(z)$ is the least coefficient one-norm of a nonzero integral polynomial of degree at most $k$ vanishing at $z$ modulo $p$. The dilation has essentially maximal relation heights across all ranks. The doubled word uses $m$ distinct powers of the same primitive root. Its second block is the translate of its first block by the same exponent $s$ as in the consecutive-word problem. Thus these hypotheses allow a bounded-factor change in diameter and a subexponential ordinary support. Consecutiveness of the first block is material to the conjectured power change. [Consecutive-word diameter criterion](the-ordinary-binary-support-when-repeated-half-words-miss-one-residue.md#the-exact-diameter-change-when-the-word-doubles-in-length) · [The criterion with maximal relation heights](how-short-polynomial-relations-at-the-central-dilation-affect-the-original-binary-word.md#restricting-the-conjecture-to-dilations-with-maximal-relation-heights)

## Selecting the actual dilation

For each $k$ use the box $B_k=p^{1/(k+1)}/m^{11}$. If $B_k\ge1$, the number of nonzero integral polynomials of degree at most $k$ with coefficients of magnitude at most $B_k$ is at most $(3B_k)^{k+1}$. Each has nonzero reduction as $B_k<p$ and vanishes at most $k$ times in the field. Thus all but $o(p/m^3)$ elements satisfy the last part of (1), simultaneously; the cases $B_k<1$ follow by integrality.

For $r\ge1$ put $`B_r(z)=\sum_{i<r}\{-z^i,0,z^i\}`$ and let $D_r(z)$ be its diameter. Write $Q=\ln p$. At each $1\le r\le m$, except at $O(p/m^6)$ elements $z$, one has
```math
               Q/r-O(1)\le\ln D_r(z)\le Q/r+8\ln m+O(1).                \tag{2}
```
The lower bound follows by counting the digit vectors to radius $D_r$. For the upper bound choose $b=\lceil p^{1/r}\rceil$, with $r\ge2$, and take independent uniform digits in $[0,b-1]$ on these $r$ sites. Two distinct words agree for at most $r$ multipliers since their difference polynomial is nonzero modulo $p$. Including identical words, the collision probability averaged over all multipliers is at most $b^{-r}+r/p\le(r+1)/p$. Markov's inequality gives collision probability at most $m^6(r+1)/p$ outside the stated exception. The corresponding support has at least $p/(m^6(r+1))$ distinct points by Cauchy–Schwarz. Cauchy–Davenport shows that $O(m^6(r+1))$ copies of this support fill the field, since its cardinality tends to infinity uniformly. Each copy uses digits at most $b-1$. This proves (2); at $r=1$ the result is immediate. All widths through $m$ hold outside $O(p/m^5)$ elements.

The number of distinct $`s`$th powers of primitive roots is at least $\varphi(p-1)/s\gg p/m^2$. For the elementary estimate, listing the distinct prime factors $p_i$ of $p-1$ in increasing order gives $p_i\ge i+1$, hence $\varphi(p-1)/(p-1)\ge1/(1+\log_2 p)$. Each $`s`$th power has at most $s$ preimages. Consequently one may take $z=x^s$ with $x$ primitive, satisfying (2) simultaneously with all the asserted relation-height inequalities.

## Finding consecutive widths with almost identical diameters

Consider the interval of integers $r$ with
```math
              L+30\ln m\le Q/r\le L+40\ln m .
```
Its length is of order $m\ln m/L^2$, tending to infinity much faster than $\ln m$. On it, (2) locates all log diameters inside an interval of length $O(\ln m)$. Since $D_r$ is nonincreasing, telescoping gives an interior $r$ with $\ln(D_{r-1}/D_{r+1})=O(L^2/m)=o(1)$. One can sum these two-step drops over all interior sites, costing at most twice the total one-step drop. Thus $D_{r-1},D_r,D_{r+1}$ all agree up to a factor $1+o(1)$. Set $T=e^L$ and choose an integer $\ell$ with
```math
            b=3\cdot2^\ell\le D_r/T<2b .
```
The choices give $m^{29}\le b\le m^{50}$ and $\ell=O(\ln m)$. There are $r\asymp m/L$ coefficient positions.

## Realizing the digit boxes with exactly the prescribed number of bits

At an even lane $i$ from zero through $r-1$, place the field elements $u z^i$ with coefficients $u$ from $1,2,\ldots,2^\ell$ in powers of two, together with $2^\ell+1$. The positive subset sums form the whole interval from zero to $3\cdot2^\ell=b$ by binary expansion and the overlap of the two intervals after adjoining $2^\ell+1$. At odd lanes use $3,6,\ldots,3\cdot2^{\ell-1}$ and $5$. Their signed sums contain every integer in $[-(b-8),b-8]$, since any residue modulo three is one of $0,5,-5$ and the signed multiples of three reach $\pm(b-3)$. The two coefficient lists are disjoint for all large $\ell$ and their unpadded total in each lane is at most $b+2$.

Give each lane $\lfloor s/r\rfloor$ or $\lceil s/r\rceil$ sites to get total $s$. This number is of order $L$, exceeding the $O(\ln m)$ initial coefficients. Pad even lanes to this count with distinct positive integers congruent to one modulo five, and odd lanes with integers congruent to two modulo five, avoiding both initial lists. Enough choices of size $O(L)$ are available after these deletions. The total added in a lane is $O(L^2)=o(b)$. Palettes on adjacent lanes remain disjoint. Within a lane all jumps are distinct. Across different lanes, including those in the second block after multiplication by $z$, an equality between two jumps would give a nonzero polynomial in $z$ of degree at most $r$ and one-norm $O(b)$. Yet the last condition of (1) gives $C_r(z)\ge p^{1/(r+1)}/m^{11}$, much greater than $b$ by (2), $Q/(r(r+1))=o(1)$ and $L\gg\ln m$. Across the two blocks in the same lane the coefficients come from the disjoint adjacent palettes. This proves that all $2s$ jumps are distinct. Taking their discrete logs to the primitive root $x$ gives the asserted index sets.

Writing $b_-=b-8$ and $b_+=\lceil b+2+O(L^2)\rceil$ with the absolute padding constant chosen sufficiently large, we have
```math
           b_- B_r(z)\subseteq A\subseteq b_+ B_r(z),\qquad
           2b_- z B_{r-1}(z)\subseteq A+zA\subseteq2b_+ B_{r+1}(z).
```
The second lower inclusion uses only the overlapping interior lanes, to which both blocks contribute independently. The diameter for $h B_r(z)$ is exactly $\lceil D_r(z)/h\rceil$. These inclusions and the stable neighboring diameters give $D=(1+o(1))D_r/b$ and $D'=(1+o(1))D_r/(2b)$; rounding is negligible since $D_r/b\ge T\to\infty$. The full ordinary word is contained in the box of coefficients $[0,2b_+]$ on $r+1$ lanes. Hence its logarithmic size is at most $(r+1)\ln(2b_++1)\ll m\ln m/L$, as claimed.

This construction uses first-block indices selected on the multiplicative orbit. For the genuine consecutive first block the site order is fixed. The existence of a uniform positive exponent in that case remains open.
