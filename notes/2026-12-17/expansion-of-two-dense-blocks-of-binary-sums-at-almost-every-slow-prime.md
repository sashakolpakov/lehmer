# Expansion of two dense blocks of binary sums at almost every slow prime

For an element $`z`$ in a ring let $`S_m(z)`$ consist of the sums of subsets of $`1,z,\ldots,z^{m-1}`$, let $`S_0(z)=\{0\}`$, and write $`Y_m(z)=|S_m(z)|`$. All unmarked logarithms are natural. Fix $`0<\eta<1`$. There are $`s=s(\eta)>0`$ and a set of primes $`\mathcal E_\eta`$ with $`|\mathcal E_\eta\cap[1,X]|=O_\eta(X^\eta)`$ with the following property. At every sufficiently large prime $`p\notin\mathcal E_\eta`$ take any $`x\in\mathbb F_p^\times`$ satisfying

~~~math
 n=\lceil\log_2p\rceil,\qquad \mathop{\mathrm{ord}}_p(x)\ge n,
 \qquad g=n^{-1}\ln Y_n(x)\le s.
~~~

There is a nontorsion algebraic unit $`\alpha`$ of degree $`d`$ reducing to $`x`$ such that, for every $`0<\gamma<1`$, all but at most $`ng/(\gamma\ln2)`$ integer widths $`\lceil n/2\rceil\le m\le n`$ satisfy the following bounds simultaneously. Choose any nonempty $`E,F\subseteq S_m(x)`$, and write $`\delta_E=|E|/Y_m(x)`$ and $`\delta_F=|F|/Y_m(x)`$. Then

~~~math
 \frac{|E+x^mF|}{\sqrt{|E||F|}},\quad
 \frac{|E+F|}{\sqrt{|E||F|}}
 \quad\ge\quad
 2^{(1-\gamma)d/2}\sqrt{\max(\delta_E,\delta_F)}.                 \tag{1}
~~~

In particular the same bound with $`\sqrt{\delta_E}`$ applies to $`|E+E|/|E|`$. Taking both selections to be the full support gives $`Y_{2m}(x)/Y_m(x)\ge2^{(1-\gamma)d/2}`$. The exponent uses the degree of one unit valid for all these widths. The [all-prime progression estimate](rank-and-volume-of-progressions-containing-dense-sets-of-binary-sums.md) instead gives bounds in terms of the original support rate.

## Parity classes of one block

Write $`O=\mathbb Z[\alpha]`$ for any algebraic unit of degree $`d`$, and omit $`\alpha`$ from native support notation. For $`0\le k\le d`$, every fiber of $`S_m\longrightarrow O/2O`$ has at most $`Y_{m+k}/2^k`$ elements. Indeed $`1,\alpha,\ldots,\alpha^{d-1}`$ give a basis of $`O/2O`$, and multiplication by $`\alpha^m`$ is invertible there. The $`2^k`$ possible endings on the next $`k`$ sites translate the fiber to disjoint parity classes of $`S_{m+k}`$.

For nonempty $`E\subseteq S_m`$ and any nonempty finite $`B\subseteq O`$, put $`K=|E+B|/|E|`$. There is a nonempty $`Z\subseteq E`$ with $`|Z+B+B|\le K^2|Z|`$ by [Petridis's proof of Plünnecke's inequality](https://arxiv.org/abs/1101.3507). Choose one representative from each parity class occupied by $`Z`$. There are at least $`2^k|Z|/Y_{m+k}`$ representatives. For each representative $`z`$, the points $`z+2b`$ with $`b\in B`$ are all distinct because $`O`$ is torsion-free. Different representatives supply disjoint sets inside $`Z+B+B`$. Hence

~~~math
 K^2\ge\frac{2^k|B|}{Y_{m+k}},\qquad
 \frac{|E+B|}{\sqrt{|E||B|}}\ge\sqrt{\frac{2^k|E|}{Y_{m+k}}}.        \tag{2}
~~~

For $`E,F\subseteq S_m`$ use $`B=uF`$ with $`u=1`$ or $`u=\alpha^m`$. Exchanging the sets after multiplying by $`u^{-1}`$ gives the maximum of $`|E|`$ and $`|F|`$ inside the last square root. This step uses the unit hypothesis even when $`u^{-1}E`$ involves negative powers.

## One exceptional set for all choices at the prime

For any sufficiently small fixed $`s`$, the [count of possible collision factors, (1), (3) and (4)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) supplies at width $`n`$ a list of $`\exp(O(ns^2/\ln(1/s)))`$ monic irreducible nontorsion unit polynomials. Every eligible $`x`$ with $`g\le s`$ has a witness on this list, of log Mahler measure $`H\le g+O(e^{-c/g})`$ for an absolute $`c>0`$. Retain only polynomials with $`Y_n(\alpha)\le e^{2sn}`$ and $`H\le2s`$. The cited native support estimate $`n^{-1}\ln Y_n(\alpha)\le g+O(e^{-c/g})`$ guarantees retention of a witness for each such $`x`$. For each retained polynomial $`d<n`$ when $`2s<\ln2`$, because the first $`\min(d,n)`$ sites have distinct binary sums.

For one retained polynomial form the native set

~~~math
 U=S_{2n}(\alpha)\ \cup\ \big(S_n(\alpha)+S_n(\alpha)\big).
~~~

Its size is at most $`2Y_n(\alpha)^2`$ by splitting the first set into two blocks. Each point has a polynomial representative of degree below $`2n`$ and coefficient one-norm at most $`2n`$. Choose one per point. Each difference $`D`$ representing two distinct points has nonzero integral norm with

~~~math
 \ln|N_{\mathbb Q(\alpha)/\mathbb Q}(D(\alpha))|
 \le d\ln(4n)+(2n-1)H=O(n\ln(2n)).                                \tag{3}
~~~

This follows by multiplying the evaluation bounds over the embeddings. If two points coalesce at any reduction root modulo $`p`$, their norm is divisible by $`p`$ since it is the resultant with the monic minimal polynomial. Discard all primes dividing one of these norms in the width-$`n`$ dyad. Each norm contributes at most $`O(n\ln(2n))`$ prime divisors. There are $`O(Y_n(\alpha)^4)`$ pairs for one source, so the count for the entire list is at most

~~~math
 O(n\ln(2n))\exp\!\left(8sn+O\left(\frac{ns^2}{\ln(1/s)}\right)\right).
~~~

Choose $`s=s(\eta)`$ small enough that the exponential coefficient is below $`\eta\ln2/2`$ and $`s<\ln2/2`$. The polynomial factor is absorbed for large $`n`$. Summing over $`n\le\lceil\log_2 X\rceil`$ gives $`O_\eta(X^\eta)`$ primes. Away from this set reduction is injective on $`U`$ for every retained source and every reduction root. Evaluation already preserves native equalities. In particular both sums in (1) have exactly their native cardinalities, for every choice of the two endpoint subsets, by lifting each subset uniquely to $`S_m(\alpha)`$.

## How many widths have a small parity fiber

Fix the witness and put $`a_j=\ln Y_j(\alpha)`$. The sieve gives $`a_n=ng`$, so $`d\ln2\le ng`$ and $`d\le n/2`$. Let $`h=\lceil n/2\rceil`$. The sequence $`a_j`$ is nondecreasing and subadditive by concatenation. Each elementary increment occurs in at most $`d`$ of the following windows, giving

~~~math
 \sum_{m=h}^n(a_{m+d}-a_m)
 \le d(a_{n+d}-a_h)\le d(a_n+a_d-a_h)\le dng.
~~~

At most $`ng/(\gamma\ln2)`$ widths can have $`a_{m+d}-a_m>\gamma d\ln2`$. At all other widths apply (2) with $`k=d`$ and use the injectivity just proved. This gives (1). The estimate controls the increase from one block to two. A uniform positive lower bound for $`g`$ still requires control of the resulting growth across widths.

## A fourth-moment estimate for the endpoint generating polynomial

At each of the widths satisfying (1), let $A=S_m(x)$ and $Y=|A|$. For every nonempty $E\subseteq A$ of density $\delta=|E|/Y$, put $P_E(T)=\sum_{a\in E}T^{[a]}$, where $[a]$ denotes the representative in $[0,p-1]$. There is an absolute constant $C$ such that

~~~math
 \frac{1}{p|E|^3}\sum_{j=0}^{p-1}\big|P_E(e^{2\pi i j/p})\big|^4
 \le C\left(\delta\,2^{(1-\gamma)d}\right)^{-2/17}.                 \tag{4}
~~~

Each distinct endpoint has weight one. Character orthogonality identifies the left side with $1/K$, where $|E|^3/K$ counts the quadruples in $E^4$ with $a+b=c+e$ in the prime field.

By the energy theorem of Reiher and Schoen there is a subset $Z\subseteq E$ of size at least $|E|/(2\sqrt K)$ with $|Z-Z|/|Z|\le C_1 K^4$ for an absolute $C_1$. Put $t=\sum_{i<m}x^i$. Complementing a binary word maps $A$ to $t-A=A$, so both $Z$ and $t-Z$ lie in $A$. Applying (1) to these two sets gives

~~~math
 C_1 K^4\ge\frac{|Z-Z|}{|Z|}
 \ge 2^{(1-\gamma)d/2}\sqrt{\frac{|Z|}{Y}}
 \ge 2^{(1-\gamma)d/2}\sqrt{\frac{\delta}{2\sqrt K}}.
~~~

Solving for $1/K$ gives (4). In particular any collection of at least $\rho Y^2$ pairs from $A\times A$, for $0<\rho\le1$, produces at least $`C^{-1}\rho^2Y\,2^{2(1-\gamma)d/17}`$ distinct sums $a+vb$ for **every** nonzero scalar $v$. Indeed the mixed energy of $A,vA$ is at most the geometric mean of their individual energies by Cauchy–Schwarz on their difference multiplicities. These energies are equal by scaling. Apply Cauchy–Schwarz again to the representation counts on the selected pairs. This includes the adjacent-block scalar $v=x^m$. [Reiher and Schoen, Theorem 1](https://arxiv.org/abs/2308.10245)

One can state the fourth-moment restriction using only observable quantities in the prime field. Take $\gamma=1/2$ and $E=A$. As $g$ decreases, the possible degrees in (4) satisfy $\log d\gg g^{-1/3}\log(1/g)$. Indeed their log measures satisfy $H\le 2g$ for small $g$, while Voutier gives $4H>(\log\log d/\log d)^3$ in large degree. The degrees tend to infinity by bounded-degree finiteness. Setting $w=\log d$, the inequality $w/\log w\gg g^{-1/3}$ first gives $w\gg g^{-1/3}$ and then the asserted extra logarithm. Thus for sufficiently small $g$, at all but $2ng/\ln2$ of the indicated widths, the normalized fourth moment in (4) is at most $\exp[-\exp(g^{-1/3})]$. The exceptional-prime bound still holds for every prescribed $\eta$. This rules out large additive energy on a positive fraction of widths along such a sequence of slow multipliers. It leaves open whether slow multipliers with small additive energy can occur at sufficiently many primes. [Voutier, effective height bound](https://arxiv.org/abs/1211.3110)
