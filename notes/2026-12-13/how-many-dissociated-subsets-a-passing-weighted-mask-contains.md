# How many dissociated subsets a passing weighted mask contains

Let $J$ be a nonempty list of $m$ nonzero elements of an abelian group. Give each nonempty subset $S$ weight $2^{-|S|}$ at the sum of its entries, including at zero. Suppose every sum receives weight at most one. A subset of positions is dissociated if all its binary subset sums are distinct, including the empty sum. Write $D$ for the maximum size of a dissociated subset of $J$. Then
```math
       D>q m,\qquad
       -q\ln q-(1-q)\ln(1-q)=\ln(3/2),\qquad 0\lt q<1/2.
```
Here $q=0.1402765069\ldots$. Thus for every eligible multiplier in the prime problem the largest weighted mask has size less than $7.129$ times the largest dissociated mask. Section 1 of the supplied manuscript *Weighted subset sums of powers modulo a prime* gives the factor 15. This argument applies inside every individual passing mask and gives a count of the dissociated subsets it contains.

## Counting one binary representative per sum

For any $I\subseteq J$, let $Y(I)$ count all distinct subset sums on $I$. Take the lexicographically first binary word for each sum in a fixed coordinate order. If a set of positions $U$ is shattered by these words, every binary pattern on $U$ occurs as a restriction. Two distinct patterns on $U$ with the same sum would allow replacement of the later pattern inside its representative by the earlier one, keeping the coordinates outside $U$ fixed. Hence every shattered set is dissociated.

Any family of binary words has at least as many shattered sets as words. For a proof, split by the last bit into families $F_0,F_1$ on the other sites. All sets shattered by $F_0\cup F_1$ are shattered without using the last site. Each set shattered by $F_0\cap F_1$ can also be extended by that site. Induction gives at least $|F_0\cup F_1|+|F_0\cap F_1|=|F_0|+|F_1|$ sets, including the empty-family case. It follows that $Y(I)$ is bounded by the number of dissociated subsets of $I$. [Earlier use of binary representatives at a prime](../../research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md)

Every restriction $I$ still passes. Its total nonempty weight is $(3/2)^{|I|}-1$, so $Y(I)\ge(3/2)^{|I|}-1$. In particular
```math
        (3/2)^m-1\le\#\{S\subseteq J:S\text{ is dissociated}\}
                       \le\sum_{i=0}^D\binom mi .
```
More locally, choose position $i$ independently with any probability $0\le t_i\le1$ and apply the same count to the resulting $I$. Taking expectations gives
```math
   \sum_{S\text{ dissociated}}\prod_{i\in S}t_i
          \ \ge\ \prod_{i\in J}(1+t_i/2)-1 .
```
The subtraction of one accounts for the omitted empty subset at zero.

## The finite constant

A singleton is dissociated, so $D\ge1$. Suppose $s=D/m\le q$. Then $s<1/3$ and $z=s/(1-s)<1/2$. With $h(s)=-s\ln s-(1-s)\ln(1-s)$,
```math
 e^{m h(s)}
  =\sum_{i=0}^m\binom mi z^{i-D}
  > 1+\sum_{i=0}^D\binom mi
  \ge (3/2)^m .
```
Indeed each weight through $i=D$ is at least one and the weight at $i=0$ is greater than two. This contradicts $h(s)\le h(q)$. The estimate holds at every finite width.

In fact for large $m$ there are at least $(1-O(m^{-1/2}))(3/2)^m$ dissociated subsets of size greater than $qm$. The sum of the binomial coefficients up to $\lfloor qm\rfloor$ is $O((3/2)^m/\sqrt m)$ by Stirling's formula and a geometric bound on successive coefficients. Subtract this from the preceding lower bound for the total number of dissociated subsets. This comparison still requires a passing mask of positive density to produce a dissociated one of positive density at every eligible multiplier.

## Combining the two periodic selections

The supplied finite manuscript also proves that for its degree-ten polynomial $P$ with real root $\rho>1$, the optimum at every root of $P(x^h)=0$ with $a>10h$ is the sum of the optima over the residue classes of positions modulo $h$. Indeed $P(T^h)$ is irreducible, and the first $h$ powers of $\rho^{1/h}$ are linearly independent over $\mathbb Q(\rho)$. The signed collision partition transfers to each of these prime-field roots by the resultant bound $a^{10h}\rho^{a-1}<p$ for $a>10h$ on the prescribed schedule. The native subset sums at $\rho$ are positive except for the empty word. Thus the full weights multiply across the classes, with weight one at zero.

Insert the independently certified $19$-of-$`48`$ selection in each class. The resulting single mask consists of the sites $j+h\lfloor48i/19\rfloor<a$ with $0\le j<h$ and integers $i\ge0$. A class of length $L$ contributes $\lceil19L/48\rceil$ sites, so this gives $B(p,x)\ge\lceil19a/48\rceil$ for all such $h,x$. The finite manuscript's original pattern gives $17/43$. Along $h=o(a)$ its upper limiting bound $\ln\rho/\ln(3/2)<0.400424$ leaves an interval of less than $0.460$ percentage points. [Proof and integer certificate for the 19 phases](a-periodic-weighted-subset-of-the-degree-ten-power-list.md)

For the field degree used here, the relevant argument from the supplied manuscript can be checked directly. Set $K=\mathbb Q(\rho)$. The polynomial for $\rho+\rho^{-1}$ is $Z^5+Z^4-5Z^3-5Z^2+4Z+3$. Modulo two it has no factor of degree one or two, so is irreducible. Four of its roots lie in $(-2,2)$ and the fifth exceeds two, by its signs at $-2,-3/2,-1,0,1,2,3$. Its field is totally real, and cannot contain $\rho$ since the real equation $t+1/t=z$ has no solution for those four conjugates $z$. Consequently $[K:\mathbb Q]=10$.

If $K$ contained a positive $u$ with $u^k=\rho$ for an integer $k\ge2$, then $\mathbb Q(u)=K$ and eight of the ten conjugates of $u$ would be on the unit circle. Its irreducible polynomial would be reciprocal since it shares a unit-circle conjugate with its reciprocal. The other two conjugates would therefore be $u,1/u$. Consider the nonzero algebraic integer $(1-u)^5(1+u)$. At any unit-circle conjugate its squared modulus is $(4-v)^5v<17^2$ with $v=|1+u_i|^2$, by maximizing over $[0,4]$. At the two real conjugates the product of the absolute values is $(u+1/u-2)^5(u+1/u+2)<5/150^5$. This follows from $1<u\le\sqrt\rho$ and the certified interval for $\rho$, which gives $\rho+2+1/\rho<(2+1/150)^2$. The absolute norm would be below $5\cdot17^8/150^5<1$, a contradiction. Finally if $l=[K(\rho^{1/h}):K]$, the relative norm of the positive real $\rho^{1/h}$ is real and has modulus $\rho^{l/h}$, since every relative conjugate has the same modulus. Hence $\rho^{l/h}\in K$. If $l<h$, Bézout gives a forbidden positive root of order $h/\gcd(h,l)$ in $K$. Thus $l=h$ as claimed.
