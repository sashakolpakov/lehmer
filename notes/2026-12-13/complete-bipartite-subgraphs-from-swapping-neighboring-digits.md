# Complete bipartite subgraphs from swapping neighboring digits

Let $p$ be prime, $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2 n\rfloor$, and let $x$ have order at least $n$. For $a\ge4$ put $m=2\lfloor a/4\rfloor$. Look at the $m$ weights
```math
                     c_i=x^{i+1}-x^{-i},\qquad 0\le i\lt m .
```
For a binary word $u$ write $Y(u)=\sum_i u_i c_i$. Swap the two bits in each adjacent pair to get $\pi u$. Form a bipartite graph with one copy of the attainable residues on each side. Each word gives the edge $(Y(u),Y(\pi u))$. Count distinct ordered edges, writing $e_m$ for their number. Repeated words giving the same edge count once. Up to scaling each weight is the difference between two powers in a reflected pair of the original list. All the weights are determined at the given prime.

**Open graph problem.** Is there a fixed $b>1$ such that, at every sufficiently large prime and every eligible multiplier, the presence of $K_{m,m}$ in this graph implies $e_m\ge b^m$? The two vertex sets of a complete bipartite subgraph lie in the two separate copies of the residue set.

The existence of such a base is equivalent to a uniform positive fraction of original positions having distinct subset sums. At the specific base $b=4/3$ the implication holds at every input of width $4\le a\le827$. In fact, in that range even one vertex with two neighbors forces $e_m\ge(4/3)^m$. At base $2^{1/5}$ the same implication holds through $a=2563$. The all-width assertions remain open.

## Recovering the even subtotal from an edge

Put $B=\Sigma_m(x^2)$, where $\Sigma_m(z)$ denotes the binary sums on $1,z,\ldots,z^{m-1}$. Extend the formula for $c_j$ to all integral indices. The identities
```math
 c_{-j-1}=-c_j,\qquad c_j-x^{-1}c_{j-1}=(x-x^{-1})x^j
```
recover $B$ from a linear projection of the edges, up to translation and a nonzero scalar. Indeed take $j=1-m,3-m,\ldots,m-1$. Each positive odd $j$ gives the index pair $(j,j-1)$, and its opposite $-j$ gives $(-c_{j-1},-c_j)$ in the two coordinates. Complement the bit on each negative pair to remove the minus signs, adding a fixed translation. These are precisely the choices for the edge coordinates at each adjacent pair. The original projection gives the sums on $x^{1-m},x^{3-m},\ldots,x^{m-1}$. Hence $|B|\le e_m$ at every input.

Suppose a vertex has two neighbors. By symmetry there are two words with the same first reading and different second readings. Subtract them to obtain coefficients $`u_k,v_k\in\{-1,0,1\}`$ on positions $2k,2k+1$. The difference of the first readings vanishes. Upon multiplication by $x^{m-1}$ it is a nonzero signed polynomial $P(x)$ on the first $2m$ original positions, with
```math
                      P(T)=-T^{2m-1}P(T^{-1}).
```
The powers $m+i$ and $m-1-i$ used by different folded sites are all distinct. Thus the short-word lifting theorem gives a nontorsion unit $\alpha$ preserving every binary equality on the entire original prefix, including the nonzero difference of second readings. [Exact lifting at every eligible input](a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

Write $\beta=\alpha^2$, $U(T)=\sum_k u_kT^k$, $V(T)=\sum_k v_kT^k$. In the following formulas $U,V$ on the right denote evaluation at $\beta$ and $\widetilde U,\widetilde V$ evaluation at $\beta^{-1}$. The first and second folded readings of the difference are
```math
 A+\alpha D,\qquad \beta D+\alpha\beta^{-1} A,\qquad
 A=\beta V-\widetilde U,\qquad D=U-\beta^{-1}\widetilde V .
```
The first is zero and the second is nonzero, so $D\ne0$ and $\mathbb Q(\alpha)=\mathbb Q(\beta)$. The even and odd subtotals of $P(\alpha)$ are therefore both nonzero. Swapping neighboring coefficients in $P$ gives $P^\pi(\alpha)\ne0$. Indeed if $P(T)=I(T^2)+TJ(T^2)$, its swapped value is $(1-\alpha^2)J(\beta)$ at this root. Swapping commutes with reversal of the even-length coefficient list. Hence both $P$ and $P^\pi$ are anti-reciprocal with respect to the same width $2m$, allowing zero end coefficients.

When $\alpha$ is reciprocal, the edge projection above is injective on the native edges. The involution sending $\alpha$ to $\alpha^{-1}$ acts on every $c_j$ by the same factor $-\alpha^{-1}$. A difference of projected edges can vanish only if $y=\alpha^{-1}z$ for their two coordinate differences. Applying the involution then also gives $y=\alpha z$, forcing $y=z=0$. On a prefix with exact binary transfer, projection equality and both coordinate equalities involve binary differences on at most $2m$ sites, so $e_m=|B|$ there as well.

## Copying one branching vertex into a complete bipartite graph

Fix the unit $\alpha$ and a witness $P$ constructed at some even half-width $m_0$. Write $l=2m_0$. Choose an embedding in which $R=|\alpha|>1$. Translate $P$ by an even number $h$ of sites and use its signed coefficients as a change of the binary word on those sites. This means exchanging its negative and positive indicator words. With $c_i=\alpha^{i+1}-\alpha^{-i}$ its first reading changes by zero because $P(\alpha)=P(\alpha^{-1})=0$. Its second reading changes by
```math
 q_h=\alpha^{h+1}P^\pi(\alpha)-\alpha^{-h}P^\pi(\alpha^{-1})
     =P^\pi(\alpha)\big(\alpha^{h+1}+\alpha^{1-l-h}\big).
```
Using $P^\pi$ in the same window instead interchanges the effects on the two readings.

Choose an even $h_0$ with $R^{2h_0+l}\ge2$ and an even $L\ge l$ with $R^L\ge8$. For $h=h_0+jL$, the modulus of $q_h$ is between one half and three halves of $|P^\pi(\alpha)|R^{h+1}$. Consequently each modulus exceeds the sum of all preceding moduli. The $q_h$ therefore have distinct subset sums, and the windows are disjoint. In alternate windows use $P$ and $P^\pi$, fixing all unused bits. At half-width $m$ there are $s=\max(0,1+\lfloor(m-l-h_0)/L\rfloor)$ windows. Let their choices vary independently. The edges contain the Cartesian product of two translated binary cubes, each of dimension at least $\lfloor s/2\rfloor$. In particular they contain $K_{r,r}$ with $r\ge2^{\lfloor s/2\rfloor}$.

All distinct coordinate values in this construction remain distinct at sufficiently large scalar reductions of the fixed source on the prescribed schedule. Each folded difference, multiplied by the appropriate power to clear negative exponents, is a signed polynomial on the first $2m$ original sites. A nonzero evaluation there has absolute norm at most $(2m)^{\deg\alpha} M(\alpha)^{2m}$, which is less than $p$ at large reductions. Thus the exponentially large complete bipartite graph occurs at the prime with its coordinate cubes intact.

## Universal quantifiers and the finite bound

Fix $1<b\le4/3$. Each of the following conditions is equivalent to $G(\alpha^2)\ge\ln b$ for every nontorsion algebraic unit $\alpha$ with $\mathbb Q(\alpha)=\mathbb Q(\alpha^2)$, where $G(z)=\inf_{r\ge1}r^{-1}\ln|\Sigma_r(z)|$.

* At every eligible input of width at least four, a vertex with two neighbors implies $e_m\ge b^m$.
* At every sufficiently large prime in a set of relative prime density one, and for every multiplier of odd squarefree order above $\sqrt p$, a copy of $K_{m,m}$ implies $e_m\ge b^m$.

In the second condition $m$ may be replaced as the required side length by any positive integers $k_m$ with $\ln k_m=o(m)$ and $k_m\ge2$. The first condition implies the second since a matching contains none of those graphs. A failure of the first condition yields the field equality by the branching calculation and $|\Sigma_m(\alpha^2)|\le e_m<b^m$, giving $G(\alpha^2)<\ln b$.

For the converse suppose a fixed $\alpha$ violates the rate bound. Write $H=\ln M(\alpha)$. The finite theta estimate gives $M(\alpha)<1.156$ and $G(\alpha^2)>0.99(2H)$, using field equality. In particular $\alpha$ is reciprocal and $G(\alpha^2)>H$. Count its folded values in the field fixed by inversion: each $Y/c_0$ belongs to this field, and $c_0=\alpha-1\ne0$. In each reciprocal pair of embeddings the folded weights grow at most as a fixed constant times $\max(|\sigma\alpha|,|\sigma\alpha|^{-1})^m$. They are bounded on the unit circle. Over the embeddings of the fixed field the product of these exponential factors is $e^{mH}$, with complex embeddings counted twice. The denominators divide the fixed $c_0$ in the full integer lattice, so the number of folded values is at most $O_\alpha(m^{\deg\alpha/2}e^{mH})$ by covering lattice points with fundamental cells. But $e_m=|\Sigma_m(\alpha^2)|\ge e^{mG(\alpha^2)}$ by the injective projection. Thus some fixed even width has a branching vertex. Copying it as above gives complete bipartite graphs of exponential side length at all sufficiently large widths. Meanwhile $e_m<b^m$ eventually by convergence to $G(\alpha^2)$. A positive proportion of the primes in each sufficiently large dyadic interval carry a scalar reduction of the required order, proving failure of the second condition. [Theta margin and prime quantifiers](which-short-word-slopes-must-occur-on-the-even-positions.md#the-rate-margin-and-finite-range)

Finally, if $b=4/3$ and the branching implication fails at any single input, the same theta and primitive-degree bounds give $d=\deg(\alpha^2)\ge56$. For $m\le413$ the independent-block bound at that degree gives $|B|\ge(4/3)^m$, a contradiction. This includes every even half-width in the stated range. At the smaller base $2^{1/5}$ the same degree cutoff applies, and the bound $23^{40}24^{240}>2^{1280}$ covers $m\le1280$, equivalently $a\le2563$. Allowing any fixed $b>1$ in the graph problem is equivalent to allowing one in $(1,4/3]$ by monotonicity. The growth criterion above is equivalent to the original uniform fraction in that existential form. [Finite range, degree obstruction and equivalence](which-short-word-slopes-must-occur-on-the-even-positions.md)

## A graph at the prescribed prime width

Take the prime $p=2^{4423}-1$ and the least nonnegative scalar root $x$ of $T^4-T^3-T^2-T+1$ modulo $p$. This gives $a=12$ and $m=6$. Modular factorization gives four scalar roots. Direct powering of the least root gives $x^k\ne1$ for $1\le k<4423$, as required for eligibility. Enumerating the 64 words gives 56 vertices on each side and 64 edges. On each side 48 vertices have degree one and eight have degree two. Every two distinct left vertices have at most one common neighbor, so the graph already branches but contains no $K_{2,2}$ at this width. The branching construction uses longer widths at reductions of the source. [Hurwitz's primality calculation](https://www.ams.org/mcom/1962-16-078/S0025-5718-1962-0146162-X/S0025-5718-1962-0146162-X.pdf)
