# The exact five radii of the Salem Gram generating function

Let $P$ be the minimal polynomial of a Salem number $\lambda>1$, of degree $d=2h\ge4$. Its inverse pairs have representatives $a_1=\lambda,a_2,\ldots,a_h$, with $|a_j|=1$ for $j>1$. Let $\Delta_k$ be the Gram determinant of the coefficient vectors of $P,TP,\ldots,T^{k-1}P$, set $\Delta_0=1$, and write $G_P(z)=\sum_{k\ge0}\Delta_k z^k$.

**The rational function $G_P$ has exactly $(5^h+1)/2$ distinct poles.** For each vector $e$ satisfying

~~~math
 e\in\{-2,-1,0,1,2\}^h,\qquad \sum_j e_j\equiv0\pmod 2,
~~~

there is one pole at $z=\prod_j a_j^{-e_j}$ of order $1+2h-\sum_j|e_j|$. These locations are pairwise distinct and exhaust the poles. The reduced denominator has degree $(5^h+1)/2+2h5^{h-1}$.

In particular, the five radii and their populations depend only on $\lambda$ and $h$. With $B_+=(5^{h-1}+1)/2$ and $B_-=(5^{h-1}-1)/2$, the entries for a pair of radii in the table apply to **each** radius separately.

| Radius | Distinct poles | Sum of pole orders |
| --- | ---: | ---: |
| $1$ | $B_+$ | $3B_++2(h-1)5^{h-2}$ |
| $\lambda$ or $\lambda^{-1}$ | $B_-$ | $2B_-+2(h-1)5^{h-2}$ |
| $\lambda^2$ or $\lambda^{-2}$ | $B_+$ | $B_++2(h-1)5^{h-2}$ |

For the degree-ten Salem polynomial $T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$, the central circle holds 313 distinct poles, each circle at $\lambda^{\pm1}$ holds 312, and each at $\lambda^{\pm2}$ holds 313. Counting multiplicities gives 1939, 1624 and 1313 respectively on each indicated circle, hence 1563 distinct poles and denominator degree 7813. The pole count is independent of how close the five circles are to one another. A degree cutoff for all Salem polynomials would require further control as $\lambda$ approaches one. [The fixed-degree determinant reduction](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

## Independence and an upper bound on each order

The pair representatives are multiplicatively independent even modulo roots of unity. Indeed, suppose $\prod_j a_j^{v_j}$ is a root of unity with $v_j\in\mathbb Z$. For each $i$ choose a Galois automorphism of the splitting field taking $a_i$ to $\lambda$. Its inverse $a_i^{-1}$ goes to $\lambda^{-1}$, so every other representative goes to the unit circle. Taking absolute values gives $\lambda^{v_i}=1$. Thus every $v_i=0$.

Index the $d$ roots by $\alpha_i$. Set $N=k+d$ and $C_{ij}=(\alpha_i/\alpha_j-1)^{-1}$ for $i\ne j$. Root evaluation and Cauchy–Binet give

~~~math
 \Delta_k=-\frac{\det K_N}{|\mathop{\mathrm{disc}}P|},\qquad
 (K_N)_{ii}=N,\qquad (K_N)_{ij}=C_{ij}\big((\alpha_i/\alpha_j)^N-1\big).
~~~

The minus sign comes from the single pair of roots off the circle. [Derivation of the Gram identity](../2026-12-14/what-the-pole-at-one-and-the-ratio-poles-of-a-gram-series-determine.md#two-pole-orders-with-exact-coefficients)

In the expansion of $\det K_N$, let $S$ be the set moved by a permutation $\sigma$ and let $L\subseteq S$ be the rows on which the exponential is chosen. The contribution is a constant times $N^{d-|S|}\beta^N$, where the exponent on the individual root $\alpha_i$ is $v_i=1_L(i)-1_{\sigma(L)}(i)$. Each $v_i$ lies in $`\{-1,0,1\}`$ and $\sum_i v_i=0$. The exponent $e_j=v(a_j)-v(a_j^{-1})$ on a pair lies between $-2$ and $2$. Its sum over the pairs is even. Independence identifies the resulting base $\beta_e=\prod_j a_j^{e_j}$ uniquely with $e$.

Write $2t=\sum_j|e_j|$. The number of nonzero individual exponents is at least $2t$, and each such index belongs to $S$. Thus the polynomial multiplying $\beta_e^N$ has degree at most $d-2t$. To get the exact pole order one must show that its coefficient at this degree survives summation.

## Why the leading contributions have the same phase

For a term of degree $d-2t$, every moved index must carry an exponent $+1$ or $-1$. Denote those index sets by $I,J$ respectively. They are disjoint, each has size $t$, and $\sigma$ takes $I$ bijectively to $J$ and $J$ to $I$. The exponential is chosen on $I$ and the constant on $J$. Summing all these permutations for fixed $I,J$ gives $\det C_{IJ}\det C_{JI}$ as the coefficient of $N^{d-2t}\beta_e^N$. The sign from swapping the blocks cancels the signs of the $t$ constant entries.

Write $`A=\{\alpha_i:i\in I\}`$ and $`B=\{\alpha_j^{-1}:j\in J\}`$. The multiset union of $A$ and $B$ consists of $|e_j|$ copies of $`a_j^{\mathop{\mathrm{sgn}}(e_j)}`$ for each nonzero $e_j$. Equality in the move bound forces precisely these copies. Each doubled element uses one position on each side. Of the elements occurring once, half go on each side, since the total size $2t$ is even. Conversely every such partition gives admissible $I,J$ and hence contributes. In particular at least one partition exists.

For $u\in A,v\in B$, the corresponding entries of $C_{IJ}$ and the transpose of $C_{JI}$ are $1/(uv-1)$ and $-uv/(uv-1)$. No two oriented elements are inverses, and no root is $1$ or $-1$. Therefore

~~~math
 \det C_{IJ}\det C_{JI}
 =(-1)^t\beta_e\left(\det_{u\in A,v\in B}\frac1{uv-1}\right)^2.
~~~

Introduce $D(u,v)=(u-v)^2/(uv)$ and $H(u,v)=(uv-1)^2/(uv)$. The Cauchy determinant rewrites the last expression as

~~~math
 (-1)^t\prod_{\text{pairs on the same side}}D(u,v)
        \prod_{\text{pairs on opposite sides}}H(u,v)^{-1}.
~~~

Products range over the unordered pairs of occurrences in the multiset. No element can repeat on the same side. For two distinct unit-circle elements, $D$ and $H$ are strictly negative real numbers. For a real element and a unit-circle element, $H=\overline D$, so $H^{-1}=D/|D|^2$. Equal occurrences always lie on opposite sides and supply the same nonzero factor in every partition. There is only one oriented real element available. Consequently all the displayed products have the same complex phase and are nonzero. Their sum gives a nonzero coefficient at degree $d-2t$, including the empty product for $e=0$.

A term $\beta_e^{k+d}$ times a polynomial in $k+d$ of exact degree $d-2t$ gives a pole of exact order $1+d-2t$ at $1/\beta_e$. Distinct bases give distinct poles. The finite exponential-polynomial expansion above accounts for all of $G_P$.

## Counting the radii

The radius is $\lambda^{-e_1}$. Among the five choices for each remaining coordinate, three are even and two odd. For $n=h-1$ coordinates, the difference between the even-sum and odd-sum populations is $(3-2)^n=1$, and their sum is $5^n$. This yields $B_+$ or $B_-$ according to the parity of $e_1$.

The order is $1+\sum_j(2-|e_j|)$. For any free coordinate, the sum of $2-|e_j|$ over its even choices is two and the sum over its odd choices is also two. Fixing all its fellow coordinates thus gives weight two for either imposed parity. Its contribution on one circle is $2\cdot5^{h-2}$, while the fixed coordinate and the initial one in the order formula contribute $3-|e_1|$ per pole. This proves the table. Applying the same count to all $h$ coordinates without fixing a radius gives the claimed denominator degree.

Writing $H=\log\lambda$, the sum of $(\log|z|)^2$ over all distinct poles is $(5^h+3)H^2$. The mean per pole is $2(5^h+3)H^2/(5^h+1)$. Voutier's bound $H>2/\log^3(3d)$ makes the unnormalized sum diverge for every sequence of increasing Salem degrees, even if $H$ tends to zero. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110)

## Angular distribution on each circle

Fix any one of the five radii and let $\mu$ be the uniform probability measure on the arguments of its distinct poles. If $1<\lambda\le2$, then, uniformly in the radius, in $P$, and in the angular interval $I$,

~~~math
 \left|\mu(I)-\frac{|I|}{2\pi}\right|
 \ll \frac{\log\lambda}{d\log d}.
~~~

Here $|I|$ is the angle in radians and the implied constant is absolute. In particular every fixed open sector contains an asymptotically proportional share of the poles on each individual circle for bounded Salem numbers up to two, throughout the interval of possible measures.

To prove the estimate, put $n=h-1$, fix $e_1=b$, and define $D_\sigma(y)=\sum_{r=-2}^2(\sigma y)^r$ for $|y|=1$ and $`\sigma\in\{1,-1\}`$. The parity filter gives the sum of the $m$-th angular powers on this circle as

~~~math
 \frac12\left(\prod_{j=2}^h D_+(a_j^m)+(-1)^b\prod_{j=2}^h D_-(a_j^m)\right).
~~~

Inversion of $a_j^m$ has no effect on these symmetric factors. For $m\ge1$ the nonzero integer $`\mathop{\mathrm{Res}}(P,T^m-\sigma)`$ has absolute value at least one. Its two real factors together have absolute value at most $(\lambda^m+1)(1+\lambda^{-m})\le4\lambda^m$, giving

~~~math
 \prod_{j=2}^h|1-\sigma a_j^m|^2\ge\tfrac14 e^{-mH}.
~~~

For $w=\sigma y$ on the unit circle,

~~~math
 25-|D_\sigma(y)|^2=\sum_{\ell=1}^4(5-\ell)|1-w^\ell|^2
 \ge 4|1-\sigma y|^2.
~~~

By the arithmetic-geometric mean inequality, the mean of $|1-\sigma a_j^m|^2$ over the $n$ neutral pairs is at least $4^{-1/n}e^{-mH/n}$. Applying the same inequality to $|D_\sigma(a_j^m)|^2$ bounds the product of their absolute values by $(25-4\cdot4^{-1/n}e^{-mH/n})^{n/2}$. The circle contains at least $(5^n-1)/2$ distinct poles. Consequently its normalized moment satisfies

~~~math
 |\widehat\mu(m)|\le \frac{2}{1-5^{-n}}
 \exp\!\left(-\frac{2n}{25}\,4^{-1/n}e^{-mH/n}\right).
~~~

For $n\ge2$ take $K=\lfloor n\log n/(2H)\rfloor$. All $1\le m\le K$ satisfy $|\widehat\mu(m)|\le(5/2)e^{-\sqrt n/50}$. The Erdős–Turán inequality bounds the discrepancy by an absolute constant times $1/(K+1)+\sum_{m=1}^K |\widehat\mu(m)|/m$. Voutier's lower bound gives $K=O(n\log^4(3d))$, so the moment sum is $O(e^{-\sqrt n/50}\log(3d))$. This is $O(H/(d\log d))$ by the same lower bound, and $1/(K+1)\le2H/(n\log n)$. The quartic case $n=1$ is covered by increasing the absolute constant, again using Voutier's bound. [Erdős–Turán inequality, Theorem F.3](https://personal.science.psu.edu/rcv4/Vol2/Vol2.pdf#page=406) · [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110)

## An exact quartic check from the coefficient vectors

Take $P=T^4-T^3-T^2-T+1$. Modulo two this is the irreducible fifth cyclotomic polynomial. Its trace polynomial $U^2-U-3$, with $U=T+T^{-1}$, has one root above two and one in $(-2,2)$, proving that $P$ is Salem. The formulas give 13 distinct poles and total order 33. Direct Gram determinants give the first eight coefficients $1,5,25,120,476,1840,6864,25200$. The first 66 coefficients give a nonsingular Hankel matrix of size 33 and the following characteristic polynomial of the recovered recurrence.

~~~math
 (X-1)^5
 (X^4-3X^3+X^2-3X+1)^3
 (X^4+X^3+9X^2+X+1)
 (X^4+3X^3+5X^2+3X+1)^3.
~~~

It also predicts the next six computed determinants. The recurrence calculation uses only the scalar products of coefficient shifts. The following PARI/GP commands reproduce the check over the rationals.

~~~gp
{
P=x^4-x^3-x^2-x+1; v=Vecrev(P); d=#v-1;
a=vector(d+1,j,sum(i=1,d+2-j,v[i]*v[i+j-1]));
s=vector(72,k,if(k==1,1,matdet(matrix(k-1,k-1,i,j,if(abs(i-j)<=d,a[1+abs(i-j)],0)))));
b=33; H=matrix(b,b,i,j,s[i+j-1]); c=matsolve(H,-Col(s[b+1..2*b]));
Q=x^b+sum(j=1,b,c[j]*x^(j-1)); print(factor(Q));
expected=(x-1)^5*(x^4-3*x^3+x^2-3*x+1)^3*(x^4+x^3+9*x^2+x+1)*(x^4+3*x^3+5*x^2+3*x+1)^3;
if(Q!=expected,error("characteristic polynomial"));
if(s[1..8]!=[1,5,25,120,476,1840,6864,25200],error("initial determinants"));
for(i=1,#s-b,if(s[i+b]+sum(j=1,b,c[j]*s[i+j-1]),error("recurrence")));
}
~~~
