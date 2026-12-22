# The degree between two sample sizes after the Abel transition

Take an $n$-bit prime $p$, a multiplier $x$ of order at least $n$, and the list $1,x,\ldots,x^{n-1}$ modulo $p$. On a set of positions $V$ let $`r_V(y)`$ count the subsets with sum $y$. Use either statistic

~~~math
 N(V)=\max_y r_V(y),\qquad M(V)=2^{-|V|}\sum_y r_V(y)^2 .
~~~

Write $Q$ for the choice. Put $`a_j=\mathbb E_{|V|=j}\ln Q(V)`$ for a uniform $j$-set. For an integer $h\ge1$ let $z=e^{-1/h}$ and use the [finite Abel deficit](the-sharp-abel-bound-for-splitting-ordinary-binary-sums.md#two-statistics-using-the-same-subsets)

~~~math
 L=\tfrac12\ln2-2(1-z)^2\sum_{j=1}^n
             (a_j-a_{\lfloor j/2\rfloor}-a_{\lceil j/2\rceil})z^{j-1}.
~~~

For absolute constants, at all sufficiently large primes we have

~~~math
       \boxed{\displaystyle
         1\le h\le c n\quad\Longrightarrow\quad
                       L\gg (h\ln(2h))^{-2/3}.}                       \tag{1}
~~~

If $L$ and $h/n$ are sufficiently small, there is a nontorsion algebraic unit reducing to $x$, of degree $d$ and log Mahler measure at most $1/1000$, such that

~~~math
       \boxed{\displaystyle
              \frac{1}{\sqrt L}\ll d\ln(2d),\qquad d\ll hL .}        \tag{2}
~~~

The upper bound uses the increase of the negative log peak **after** the change in rate. At the change itself the Abel weights vanish to first order and a direct estimate loses a square root. In the opposite direction a small degree limits how much the numbers of selected sites in separate blocks can fluctuate. The two estimates apply to the same degree.

The [equivalence with exponential growth](the-sharp-abel-bound-for-splitting-ordinary-binary-sums.md#the-two-implications-for-powers) requires an absolute positive lower bound in (1). The proof here still allows $L$ tending to zero.

## Two intervals of the weights

For either statistic put $`A_j=j\ln2-a_j`$, writing $`A_j^N,A_j^M`$ when we need to distinguish them. Both $`A_j`$ and $`a_j`$ have increments in $[0,\ln2]$. Let

~~~math
       m=\lceil h\ln(1+z)\rceil,\qquad
       \Gamma_Q(m)=m\ln2-a_{2m}+2a_m
                    =a_m+(A_{2m}-A_m).
~~~

Assume $8h\le n$. We will use

~~~math
 \begin{aligned}
       A_{4h}-A_h &\ll hL,
       \\ \Gamma_Q(m)+|A_{2h}-m\ln2| &\ll 1+h\sqrt L .
 \end{aligned}                                                       \tag{3}
~~~

Indeed the [weight identity (3)](the-sharp-abel-bound-for-splitting-ordinary-binary-sums.md#exact-deficit-and-the-location-of-the-change) bounds $L$ below by

~~~math
    2\sum_{j\lt m}|w_j|(a_{j+1}-a_j)
         +2\sum_{m\le j\lt n}w_j(A_{j+1}-A_j),
 \qquad w_j=(1-z)z^j(1-(1+z)z^j).
~~~

On $`h\le j<4h`$ we have $`w_j\gg1/h`$, giving the first line. On $`0\le j<2h`$ the mean value theorem gives
$`|w_j|\gg |j-h\ln(1+z)|/h^2`$. Within distance $1+h\sqrt L$ of the zero, use the trivial bound on the increments. Off this interval the sum of the indicated increments costs $O(h^2 L/(1+h\sqrt L))$. This bounds $`a_m+(A_{2h}-A_m)`$ and proves (3).

Cauchy–Schwarz on a convolution of two independent fair sums on disjoint $j$-sets, and comparison of collision with peak, give

~~~math
                    A_j^N\le A_j^M\le A_{2j}^N .
~~~

Consequently, even for the collision statistic,

~~~math
                 A_{4h}^N-A_{2h}^N\ll hL.                            \tag{4}
~~~

Writing $S$ for log support on the entire list, the [frequency estimate (13)](the-frequency-band-at-a-nearly-sharp-collision-split.md#the-abel-deficit-enters-linearly) gives $S\ll h+1+nL$. We take $c$ sufficiently small, and can assume $L$ sufficiently small since (1) is immediate otherwise.

## A rank estimate from the later interval

Choose $V$ uniformly of size $4h$. On each such set fix a largest sum fiber and let $X$ be uniform in it. Take $U$ uniformly of size $2h$ inside $V$ and write $W=V\setminus U$. The entropy at fixed sets, in nats, satisfies

~~~math
       2h\ln2-\mathsf H(X_U)
                \le 2h\ln2-\ln N(V)+\ln N(W).
~~~

This follows by counting completions. Thus the mean deficiency $D$ of these projections satisfies

~~~math
                 D\le A_{4h}^N-A_{2h}^N\ll hL .                      \tag{5}
~~~

There is no cost for the multiplicity at size $2h$ separately.

Take a minimizing sublattice of the integer relations on the full list for log covolume plus $t$ times codimension, with $t$ a sufficiently large absolute constant. Let $\pi$ be orthogonal projection off its real span and $`\iota_V`$ extension by zero. The [rank proof (6)–(7)](the-real-linear-constraints-on-a-largest-binary-fiber.md#a-rank-bound-without-exact-labels) gives

~~~math
                 \mathbb E_V\mathop{\mathrm{rank}}(\pi\iota_V)\ll D .
~~~

Indeed there the fixed-set rank is bounded by the mean deficiency on halves of that set, before the last averaging in (6). The argument tests the squared length of a projection on the sampled coordinates, and bounds the entropy of its labels using the large minimum covolumes in the projected lattice.

As $S/n$ is sufficiently small, the [same lift as in (8)–(9)](the-real-linear-constraints-on-a-largest-binary-fiber.md#powers-and-their-reductions) gives a nontorsion unit as above. Its rational coordinate matrix factors through $\pi$. Each $d$ consecutive columns are independent, so its expected rank on $V$ is $\gg\min(d,h)$. In particular $\min(d,h)\ll hL$. For sufficiently small $L$ we conclude

~~~math
                    1\le d\ll hL .                                   \tag{6}
~~~

This also lets us absorb the additive one in (3) and assume $m\asymp h$ is larger than any required absolute constant.

## Fluctuations at the change in rate

Write $R=d\ln(2d)$. When $m\ge C R^2$ for a sufficiently large absolute $C$ we have

~~~math
                     \Gamma_Q(m)\gg m/R .                            \tag{7}
~~~

For $N$ this is the [block fluctuation bound (1)](block-count-fluctuations-at-the-critical-peak-split.md#a-finite-inequality-on-any-list). Here are details for the extension to $M$. In this range all binary partitions agree with those at the unit, by the [norm test (7)](block-count-fluctuations-at-the-critical-peak-split.md#exact-reduction-to-a-prime-cycle) since $n\ge 2m$. Thus all collision probabilities can be computed at the unit.

On a set $I$ let $`Z_I`$ be the difference of two independent fair sums, $`I_0(I)=\Pr(Z_I=0)`$, $`A(I)=-\ln I_0(I)`$ and $F(I)=\ln M(I)$. We have $`\sup_y\Pr(Z_I=y)=I_0(I)`$ by Cauchy–Schwarz. Both $A,F$ increase under inclusion and $F$ is superadditive on disjoint sets. If $U$ is a uniform half of a uniform $2m$-set $V'$, then
$`\mathbb E F(U)\le\Gamma_M(m)`$ and $`\mathbb E A(V')\le m\ln2+\Gamma_M(m)`$ by the identity defining $`\Gamma_M`$.

Partition the original list into consecutive blocks of nearly equal lengths and write $`V_i`$ for their intersections with $V'$. For each block other than the last let $`C_i`$ be the number of values expressible on both $`V_i`$ and the union of the later $`V_j`$ with coefficients in $`\{-2,-1,0,1,2\}`$. Given the previous block differences, all choices of the present difference consistent with a zero total differ from any one such choice by values counted in $`C_i`$. The last choice is forced. Independence between blocks therefore gives

~~~math
            \Pr(Z_{V'}=0)\le\prod_i I_0(V_i)\prod_{i<\mathrm{last}} C_i .
~~~

These are exactly the inequalities used in the [finite block argument (2)–(5)](block-count-fluctuations-at-the-critical-peak-split.md#a-finite-inequality-on-any-list). With $r$ blocks and $m/r$ sufficiently large, the case of one standard deviation gives
$`\Gamma_M(m)+\mathbb E\sum_{i<r}\ln C_i\gg\sqrt{rm}`$. In the [archimedean estimate (6)](block-count-fluctuations-at-the-critical-peak-split.md#the-cost-of-a-cut-at-a-unit) the coefficient bound two merely doubles each conjugate radius, costing $O(d)$ per cut. Thus the expected sum is $O(rd\ln(2d+2m/r))$. Taking $r=\lfloor m/(K R^2)\rfloor$ for a sufficiently large fixed $K$, then $C\ge 2K$, absorbs the cut term and proves (7).

By (3) and (6), inequality (7) gives $1/R\ll\sqrt L$. In the other case $`m<C R^2`$ we already have $1/R\ll 1/\sqrt h\ll\sqrt L$ by (6). This proves (2). Combining the two sides of (2) gives $1\ll h L^{3/2}\ln(2h)$, proving (1).

## Where the transition must occur

For the original log count $S$ set $\ell=\ln(n/S)$. Under the same smallness assumptions as in (2),

~~~math
 \boxed{\displaystyle
   \left|1-\frac{h(\ln2)^2}{S}\right|\ll \sqrt L+L\ell .}            \tag{8}
~~~

In particular a fixed fractional separation of $h(\ln2)^2$ from $S$ forces $L\gg 1/\ell$ with a constant depending on the separation. More precisely, writing $w$ for the absolute value in (8), we have $L\gg\min(w^2,w/\ell)$. This distinguishes a shift in the center of the transition from a continuing increase after the transition.

For the proof, the collision quantities satisfy

~~~math
      A_h^M=m\ln2+O(h\sqrt L),\qquad A_{2h}^M-A_h^M\ll hL.
~~~

For $Q=M$ this follows from (3) and (6). For $Q=N$, use $`A_h^N\le A_h^M\le A_{2h}^M\le A_{4h}^N`$ with the same estimates.

In the notation of the [bound on the original subset count (9)](how-much-a-small-increase-in-collision-entropy-leaves-unseen.md#consequence-for-the-original-subset-count), $S\le2B\le96S$, so $B/n$ is sufficiently small. By $`A_h^M\le S`$ we have $h\le5B$, since $m\ln2=h(\ln2)^2+O(1)$ and $(\ln2)^2>2/5$. Thus we may use that bound with $`v=(A_{2h}^M-A_h^M)/h\ll L`$. It gives

~~~math
    0\le S-A_h^M\ll S L(\ell+\ln^2(2/L)).
~~~

Since $L\ln^2(2/L)\ll\sqrt L$, $h\ll S$ and $1\ll hL$, this proves (8). In particular any sequence with $L\ell\to0$ must have $h\sim S/(\ln2)^2$. The lower bound (1) still applies at that precise scale.
