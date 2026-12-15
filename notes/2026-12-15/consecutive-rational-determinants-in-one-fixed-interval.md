# Consecutive rational determinants in one fixed interval

The uniform gap is equivalent to a bound on the length of a run in a finite list of rational numbers. The interval tested is fixed, and all matrix and polynomial operations defining a list are integral.

For each degree $d\ge2$, enumerate the monic irreducible noncyclotomic integer polynomials $P$ with constant coefficient $\pm1$ and $|P_i|\le(237/200)\binom di$. Let $C$ be the companion matrix of $P$, let $t_d$ be the smallest integer with $2^{t_d}\ge3d$, and use the indices $1\le j\le \lceil t_d^3/10\rceil$. At each index form

~~~math
        P_j(T)=\det(TI-C^j),\qquad
        r_j=\frac{\Delta_{d^2}(P_j)}{\Delta_{d^2-1}(P_j)} .
~~~

Here $\Delta_k(B)$ is the Gram determinant of the coefficient vectors of $B,TB,\ldots,T^{k-1}B$. Multiplicities in $P_j$ are retained. A run consists of consecutive indices for one $P$ whose $r_j$ are pairwise distinct and satisfy

~~~math
                (59/50)^2\lt r_j<(237/200)^2 .
~~~

Let $L_d$ be the maximum run length over this finite degree list, taking zero if there is no hit. Then $\sup_d L_d<\infty$ if and only if the Mahler measures of nontorsion algebraic units are uniformly bounded away from one. More explicitly, a bound $L_d\le L$ for $d\ge50000$ implies in every degree

~~~math
             M\ge \min\!\left(e^{1/864},(1184/1181)^{1/(L+1)}\right).
~~~

It even suffices to bound the runs along an unbounded subsequence of factorial degrees. On the two infinite families computed below there are hits in exactly seven degrees, with last degree 120. The universal run-length bound is open. The total number of indices searched per polynomial is cubic in the bit length of its degree.

## Why each list stops

Put $h=\log M(P)$. Even when powers merge, the characteristic polynomial counts every powered conjugate with multiplicity, so $\log M(P_j)=jh$. The variational Gram inequality gives $\tfrac12\log r_j\ge jh$. A hit therefore needs $jh<\log(237/200)<1/5$ and $M(P)<237/200$, justifying the coefficient box. Voutier's bound gives $h>2/\log^3(3d)$. It follows that $j<\log^3(3d)/10<t_d^3/10$. Under a global log gap $`h\ge h_*>0`$, every hit satisfies $`j<\log(237/200)/h_*`$, giving the forward implication. [Gram inequality and finite error](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md) · [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

## Why a small unit forces consecutive distinct entries

Given any nontorsion unit, take one of least degree among those with no greater measure and let $h$ be its log measure. Distinct conjugates then have nontorsion quotients, since taking the product in each class of conjugates differing by roots of unity would otherwise preserve the measure and decrease the degree. Thus all powers retain degree $d$. If $d<50000$, Voutier gives $h>2/12^3=1/864$, since $\log150000<12$. [Measure-preserving descent](an-abel-mean-that-bounds-the-last-degree-to-check.md#how-one-unit-contributes-to-infinitely-many-degrees)

For $d\ge50000$ take all consecutive positive integers $j$ with $1181/1000<e^{jh}<1184/1000$. If this set is nonempty, its base polynomial belongs to the stated box. Uniformly over these indices the finite Gram error gives

~~~math
       jh\le \tfrac12\log r_j\le jh+E_d,\qquad E_d=\frac{2\log(3d)}d .
~~~

Indeed the explicit upper error is $((d-1)jh+(d/2)\log(d^2+d))/d^2\le E_d$. At all $d\ge50000$,

~~~math
         E_d<\frac1{\log^3(3d)}\lt h/2,\qquad
         E_d<1/1185\le\log(1185/1184).
~~~

For the first comparison, $d/\log^4(3d)$ increases there and $2\cdot12^4<50000$. For the second, $E_d$ decreases and $24/50000<1/1185$. Therefore all these rationals lie in the required interval. Their half-logarithms lie in disjoint intervals, in order, with gaps greater than $h/2$. They are all inside the prescribed index list by the stopping bound. The number of integers in the open interval for $j$ is at least $\log(1184/1181)/h-1$, which also holds if the interval is empty. Hence $L_d+1\ge\log(1184/1181)/h$, proving the stated global bound. [Related count allowing arbitrary polynomials in a fixed measure interval](the-degree-count-after-removing-all-bounded-sparse-relations.md#keeping-only-measures-in-a-prescribed-interval)

## Reading only factorial degrees

In fact it suffices to bound $L_{m!}$ on **one unbounded subsequence** of positive integers $m$. If its lower limit is at most a specified $L$, then in every degree

~~~math
                        M\ge (237/236)^{1/(L+1)} .
~~~

Thus if the gap fails, the run length tends to infinity along the entire factorial sequence. Occasional bounded readings there would suffice for a gap. The existence of such readings remains open.

Take a unit $\alpha$ of least degree $d$ and then least log measure $h$ among the representatives used above. Its minimal polynomial $P$ has $P(T^k)$ irreducible for every $k$. Indeed neither sign of $\alpha$ is a prime power in its own field, by minimality and the height identity. This also excludes the exceptional quartic case of the binomial irreducibility criterion. Fix all the integers $j$ in the open interval $\log(59/50)<jh<\log(237/200)$. If there are none, its length in the $j$ variable is at most one. Otherwise, for every sufficiently large $m$ write $D=m!=dk$. Each selected $j$ divides $k$. Take as the single degree-$`D`$ input $P(T^k)$, of measure $e^h<237/200$. [Irreducibility for the minimal representative](an-abel-mean-that-bounds-the-last-degree-to-check.md#how-one-unit-contributes-to-infinitely-many-degrees)

For the power index $j$, its characteristic polynomial is $P(T^{k/j})^j$. In fact the $k$ roots above each conjugate of $\alpha$ map with multiplicity $j$ to its $k/j$ roots. The shift residues modulo $k/j$ separate the Gram matrix into blocks. At width $D^2$ all blocks have size $D^2/(k/j)=d^2kj$. Deleting the last shift shortens just one block. Hence the exact ratio read in degree $D$ is $R_{d^2kj}(P^j)$. For each fixed $j$ this tends to $M(P^j)^2=e^{2jh}$ as $m\to\infty$.

For clarity, the last limit also holds for a fixed monic real polynomial $B$ with repeated roots. Reflect each exterior root through the unit circle to obtain a monic $B_0$ with $|B|=M(B)|B_0|$ on the circle. The reversed polynomial $V(T)$ of $B_0$ has constant one and is a product of factors $1-\gamma T$ with $|\gamma|\le1$. For $0<r<1$, the Taylor polynomials of $1/V(rT)$ converge uniformly on the unit circle and have constant one. Multiplying by $V(T)$ thus approximates $V(T)/V(rT)$ in circle norm. The latter converges to one almost everywhere as $r\uparrow1$, and is bounded by $2^{\deg B}$ since each factor ratio has modulus at most two. This gives norm arbitrarily close to one. Reversing the polynomial multipliers and using the variational Gram identity yields $\limsup_{i\to\infty}R_i(B)\le M(B)^2$; one can increase the allowed degree of a reversed multiplier by padding zeros. Jensen's inequality gives the matching lower bound.

The selected $j$ form a fixed finite consecutive set. Their distinct limiting values lie strictly inside the band. Consequently all the corresponding readings are distinct and inside the band for every sufficiently large $m$. They are included by the stopping rule in degree $D$. The resulting lower bound for $\liminf_m L_{m!}$ is $\log(237/236)/h-1$, which proves the claim.

## A finite stopping index from a proved recurrence

The same propagation proof works at $D_m=\mathrm{lcm}(1,2,\ldots,m)$, since each fixed $dj$ divides $D_m$ eventually. Put $A_m=\max_{1\le i\le m}L_{D_i}$, with $L_1=0$. The gap holds exactly when these integers are bounded, hence eventually constant. In particular they then satisfy the eventual recurrence $A_{m+1}=A_m$. Conversely, **any** proved linear recurrence with polynomial coefficients for this particular sequence, supplied with its starting index, gives a computable stopping index and an explicit measure gap.

Write the supplied identity as $\sum_{i=0}^{r}p_i(m)A_{m+i}=0$ for $m\ge m_0$, with $p_r$ nonzero. Take $n_0\ge m_0$ beyond all integer zeros of $p_r$ and let $v=\max_i\deg p_i$ over the nonzero polynomials. Set $s=r+v+1$. Choose $2s$ distinct primes, two for each shift $i=1,\ldots,s$. By the Chinese remainder theorem choose $m\ge n_0$ so that $m+i$ is divisible by both primes assigned to it. None of these $s$ integers is a prime power. The lcm increases only at a prime power, so $A_m=A_{m+1}=\cdots=A_{m+s}=C$. All the finitely many degree lists through this index can be computed.

If $C=0$, the recurrence and the choice of $n_0$ force the future values to stay zero. If $C>0$, the recurrence on the constant stretch gives more than $v$ zeros of $\sum_i p_i$. This polynomial is identically zero, so the constant sequence also satisfies the recurrence everywhere. Uniqueness of forward continuation forces $A_i=C$ for every $i\ge m$. The same conclusions hold for order zero directly from $p_0(i)\ne0$. The resulting bound is $M\ge(237/236)^{1/(C+1)}$. The recurrence would have to be proved for the defined integer sequence. Finite agreement with a proposed recurrence supplies no identity at later prime powers.

## An exact cutoff of 120 on two infinite families

Restrict the input $P$ to nontorsion unit polynomials of stable degree at most 55, where stable degree is the least degree of a positive power of a root. The same result holds if one also includes every irreducible signed power substitution of a noncyclotomic factor of a Pisot shift of order at least three. The generating polynomial of the restricted run lengths is exactly

~~~math
                 \sum_{d\ge2} L_d^{\rm restricted}z^d
                    =z^{60}+z^{70}+z^{80}+z^{90}+z^{100}+z^{110}+z^{120}.
~~~

Indeed, a hit requires $M(P)<237/200$. In the first class the complete stable-degree census below $6/5$ leaves two measures, and the second exceeds $237/200$. For the Pisot-shift class the exhaustive base list below $6/5$ gives the same two measures. Every remaining input is a signed substitution at Lehmer's degree-ten polynomial $L$, with measure $\tau=1.1762808\ldots$. Its indices $j\ge2$ cannot hit since $\tau^2>237/200$. [Stable-degree census](../2026-12-14/the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65) · [Pisot-shift enumeration and root values](../2026-12-14/the-degree-generating-polynomial-for-pisot-shifts-at-least-three.md)

At degree $d=10k$, the first ratio for either sign is $R_{100k}(L)$ by splitting the shifts into residue classes modulo $k$. It decreases with $k$. Exact integer computations give

~~~math
 R_{500}(L)>(237/200)^2>R_{600}(L),\qquad
 R_{1200}(L)>(59/50)^2>R_{1300}(L).
~~~

These four comparisons settle every substitution index, including the infinite tail. Both signed degree-ten templates have irreducible substitutions at every $k$. The only hit is therefore $j=1$ precisely for $6\le k\le12$, proving the formula. [Integer verifier](verify_degree_abel_mean.py) · [Gram block identity](an-abel-mean-that-bounds-the-last-degree-to-check.md#the-coefficients)
