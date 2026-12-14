# The limiting weighted fraction at any one sublinear exponent gcd

For a nontorsion algebraic unit $z$, take the sites $1,z,\ldots,z^{k-1}$. A mask $`I\subseteq\{0,\ldots,k-1\}`$ passes if, at every endpoint $y$,
```math
     \sum_{\substack{\varnothing\ne S\subseteq I
                      \\ \sum_{i\in S}z^i=y}}2^{-|S|}\le1.
```
Let $r_k(z)$ be the largest size of a passing mask. For a monic minimal polynomial $F$ let $g(F)$ be the gcd of its positive exponents with nonzero coefficient. Put
```math
       R_{k,h}=\min_{z:\ g(F_z)=h}r_k(z),\qquad
       \rho_* =\inf_{z,\,m\ge1}r_m(z)/m .
```
Then
```math
                    \lim_{k/h\to\infty}\frac{R_{k,h}}{k}=\rho_* .       \tag{1}
```
The limit is uniform over both positive integers. In particular if $R_{k,h}\ge ck$ along **any** sequence with $k/h\to\infty$, then $r_m(z)\ge cm$ for **every** native unit and every width $m$. The exponent gcd can grow arbitrarily or stay fixed. A positive $c$ on one such sequence remains unproved.

The original prime-field input is a list of powers in the additive cyclic group. Where its short prefix has a faithful native lift, all subset equalities and the weighted cap agree with those of the lift. An injective prefix passes in full. Thus a positive lower bound obtained from (1) would transfer to the original inputs. Equation (1) concerns the minimum over native polynomials of the specified exponent gcd; it does not prescribe which polynomial occurs at a given rational prime. [Original prime schedule and lifting](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

## Including the empty subset

Call a mask strongly passing if its full weighted fibers, now including the empty subset of weight one, are all at most one. This adds exactly the condition that no nonempty subset has sum zero. Write $s_k(z)$ for the largest size of such a mask and set $s_0=r_0=0$. Both notions are hereditary under deleting sites and invariant under a common nonzero scaling of all entries. Restrict an optimal mask to two consecutive blocks to obtain subadditivity for both ranks as functions of the width. Thus each rank divided by the width converges to its infimum.

At every fixed $z$ the two limits coincide. To see this, partition a width-$`n`$ passing mask into consecutive blocks of $L$ sites and a remainder. There are at most $2^L$ full blocks containing a nonempty subset of sum zero. One such subset per block would contribute at least $2^{-L}$ each to the original zero fiber. Every other full block is strongly passing. Therefore
```math
          r_n(z)\le \lfloor n/L\rfloor s_L(z)+L2^L+L .
```
Let $n$ tend to infinity and then take the infimum over $L$. Together with $s_n\le r_n$ this proves
```math
       \rho(z):=\lim_n r_n(z)/n=\inf_n r_n(z)/n
               =\lim_n s_n(z)/n=\inf_n s_n(z)/n.                      \tag{2}
```
The argument treats zero returns with their actual positive weights. Negating selected digits can change this test.

## Powers in independent residue classes

Suppose the minimal polynomial of $z$ is $P(T^h)$ with $P$ irreducible, and write $y=z^h$. The degree of $z$ over $\mathbb Q(y)$ is $h$, so $1,z,\ldots,z^{h-1}$ are an independent basis over this field. In a subset sum, residue class $j\bmod h$ supplies the $`j`$th coordinate, an ordinary sum at $y$. The full fiber weight of a mask factors as the product of its row fiber weights, since disjoint row subsets have multiplicative weights. If $k=qh+b$ with $0\le b<h$, this gives the exact formula
```math
                s_k(z)=(h-b)s_q(y)+b s_{q+1}(y).                       \tag{3}
```
The upper bound follows by restriction to each row. For the lower bound take optimal strong masks independently on all rows. For the original cap the bounds are
```math
 s_k(z)\le r_k(z)\le
    \min\{(h-b)r_q(y)+br_{q+1}(y),\ s_k(z)+(q+1)2^{q+1}\}.             \tag{4}
```
For the last estimate at most $2^{q+1}$ rows of a passing mask have a nonempty zero return, by their total contribution to the zero fiber. Every other row is strongly passing. Equations (2) and (3) imply $\rho(z)=\rho(y)$ for fixed $h$.

For an arbitrary power $z=\beta^j$, even when these residue classes are dependent, restricting a length-$`jm`$ passing mask at $\beta$ to each class gives $r_{jm}(\beta)\le j r_m(z)$. Consequently
```math
                              \rho(\beta)\le\rho(z).                    \tag{5}
```

## Choosing one polynomial permitting every substitution

From each unit $z$ we can reach a unit $y$ with $\rho(y)\le\rho(z)$ such that its minimal polynomial $Q$ has exponent gcd one and $Q(T^h)$ is irreducible for every $h\ge1$. Here is a descent that preserves the unsymmetrized weighted inequality. At each stage put $K=\mathbb Q(z)$ and $H(z)=\ln M(z)$.

1. If $u=g(F_z)>1$, write $F_z(T)=P(T^u)$ and replace $z$ by $z^u$. The field degree drops by $u$, and (2)–(3) preserve $\rho$. Each conjugate of $z^u$ has $u$ preimages among the conjugates of $z$, giving $H(z^u)=H(z)$.
2. If $z=\beta^p$ for some prime $p$ and $\beta\in K$, replace $z$ by $\beta$. Then $\mathbb Q(\beta)=K$, $H(\beta)=H(z)/p$, and (5) applies.
3. If $z=-4c^4$ with $c\in K$, replace it by $\beta=(1+i)c$. This is an actual fourth root of $z$. Its field is $K(i)$ because $K\subseteq\mathbb Q(\beta)$, $c\ne0$ and $i=\beta/c-1$. The degree over $K$ is at most two, so $H(\beta)=[K(i):K]H(z)/4\le H(z)/2$. Again (5) applies, including at the zero endpoint.

Restart the checks after every change. Each replacement is a nontorsion algebraic unit, since taking a root of an algebraic unit gives an algebraic unit. The auxiliary field $K(i)$ can only stay fixed or shrink under these operations, including the third. Hence every degree remains bounded by twice the starting degree. At bounded degree and bounded Mahler measure only finitely many monic integral polynomials occur, by the elementary symmetric coefficient bounds. All the measures here exceed one by Kronecker's theorem. Steps 2 and 3 therefore occur only finitely often, and between them step 1 strictly decreases the degree.

At termination the binomial form of Capelli's theorem gives irreducibility of $T^h-y$ over $\mathbb Q(y)$ for every $h$. Its possible obstructions are $y\in K^p$ for a prime $p\mid h$ and $y\in-4K^4$ when $4\mid h$. The degree tower now makes $Q(T^h)$ irreducible over $\mathbb Q$; its exponent gcd is exactly $h$. This also proves nonemptiness of the source class in $R_{k,h}$, and finiteness of the integer rank range gives the asserted minimum. [Capelli's binomial criterion, Lang's Algebra, Theorem VI.9.1](https://web.math.utk.edu/~finotti/s12/m552/Lang-Algebra-V-VI.pdf#page=77)

## The two bounds on the limiting fraction

Every candidate for $R_{k,h}$ has $`r_k(z)\ge k\rho(z)\ge k\rho_*`$ by (2). Conversely fix $\epsilon>0$ and start at a source with $`\rho(z)<\rho_*+\epsilon`$. The descent produces one $y$ with the same upper bound, available at **every** exponent gcd by taking the full irreducible substitution. For this fixed $y$ choose $L$ so that $r_q(y)/q\le\rho(y)+\epsilon$ whenever $q\ge L$. If $k/h\ge L$ then (4) gives
```math
              R_{k,h}\le \big((h-b)q+b(q+1)\big)(\rho_*+2\epsilon)
                        = k(\rho_*+2\epsilon).
```
This proves (1) without any uniform convergence assumption on the ranks of different fixed units.

For a passing mask of size $r$ its total nonempty weight $(3/2)^r-1$ is at most its number of attained endpoints. At a fixed unit their number at width $k$ is at most $e^{kH(z)}(k+1)^{O_z(1)}$ by the embedding lattice count. Thus $`H(z)\ge\rho_*\ln(3/2)`$ for every $z$. Conversely a measure gap gives a positive density of dissociated sites, which pass the weighted cap. [Endpoint count and all-width selection](how-long-a-second-binary-reading-must-be-to-distinguish-every-message.md)

## What a bounded row length requires

For fixed $q$ the finite formula (3) and error bound (4) describe the opposite regime as well. Form the finite catalogue of exponent-gcd-one irreducible nontorsion factors of nonzero signed differences of width at most $q+1$. Include the identity reading with all row subsets distinct. Retain a catalogue polynomial $Q$ precisely if $Q(T^h)$ is irreducible. Then $R_{k,h}$ differs by at most $(q+1)2^{q+1}$ from the minimum of the right side of (3) over these readings, taking $y$ to be a root of $Q$. Any source missing the catalogue has no row collision and gives $r_k=k$. Including an identity reading cannot introduce an artificially small minimum because every rank is at most $k$.

For each catalogue root $y$, only finitely many primes $p$ can have $y\in\mathbb Q(y)^p$. An in-field $`p`$th root would have the same degree and logarithmic measure $H(y)/p$, and the preceding finite coefficient count bounds $p$. Capelli's criterion therefore determines the retained catalogue using only the divisibility of $h$ by finitely many primes and by four. For bounded row length this is a finite set of possible divisibility patterns with an additive rank error independent of $h$. For unbounded row length (1) instead identifies the common limiting fraction.

The additive error in (4) can also be removed by a finite calculation. For a row mask $J$ let $a(J)$ be its full weight at zero and $b(J)$ its greatest full weight at a nonzero endpoint, using zero for the latter if there is no such endpoint. For selected row masks $J_i$, write $A=\prod_i a(J_i)$. The **exact** joint passing conditions are
```math
            A\le2,\qquad
            A\max_i\frac{b(J_i)}{a(J_i)}\le1 .                         \tag{6}
```
Necessity follows by reading zero everywhere or selecting one nonzero coordinate. Conversely the second condition implies every ratio is at most one, since $A\ge1$. In any nonzero fiber the product of its nonzero-coordinate ratios is at most their largest individual ratio. Multiplying by $A$ gives the required upper bound.

For a fixed catalogue polynomial, tabulate $(|J|,a(J),b(J))$ for all masks of each of the two row lengths. Enumerate multisets of at most $2^{q+1}$ rows with $a(J)>1$, subject to the available numbers of rows of each length. For each multiset compute $A$, impose (6) on its selected rows, and fill each remaining row with a largest mask satisfying $a(J)=1$ and $b(J)\le1/A$. The empty mask always qualifies. Maximizing the resulting size over the multisets gives $r_k$ exactly by (6). Taking the minimum over the retained catalogue and the identity gives $R_{k,h}$ exactly. For bounded $q$ the catalogue, the row tables and the range of multiset sizes are all bounded independently of $h$.

In particular, fix an integer $m\ge1$ and let $k=mh$. There are finitely many arithmetic classes of $h$, on each of which there are integers $S,E$ depending only on $m$ and the class such that
```math
                        R_{mh,h}=hS+E \qquad (h>m2^m).                 \tag{7}
```
To see this, first fix an admissible polynomial and write $s=s_m(y)$. With all rows of length $m$, there are at most $2^m$ exceptional rows. For each possible multiset of those rows the optimum is an affine function of $h$, with slope the largest strong row allowed at its computed threshold $1/A$. This integer slope is at most $s$, and its intercept is at most $m2^m$. The empty multiset already gives $hs$, so when $h>m2^m$ every optimum has slope $s$. Equivalently, put $`b_*`$ equal to the least $b(J)$ among strong rows of size $s$. A multiset permits that slope exactly when $`Ab_*\le1`$. Its gain over $hs$ is the sum of $|J|-s$ over its exceptional rows. Maximize this gain subject to $A\le2$, $`Ab_*\le1`$ and $A b(J)/a(J)\le1$ on each exceptional row. The result $e_m(y)$ lies in $[0,m2^m]$ and is independent of $h$.

Now take the lexicographically least pair $(s_m(y),e_m(y))$ among the admissible catalogue, including the identity with pair $(m,0)$. This gives $(S,E)$ in (7) since the possible intercepts differ by less than $h$. Let $M_m$ be the least common multiple of four and the obstruction primes for the catalogue through width $m$. Admissibility depends only on $\gcd(h,M_m)$, since each obstruction tests divisibility by a single prime or by four. Thus (7) is an exact finite classification for each fixed number of sites per residue class. The resulting positive fractions may depend on $m$; (1) identifies what must be bounded as the row length increases.

## The coprime class realizes the minimum

The comparison between the finite gcd cases has a definite direction. For $h>m2^m$ coprime to $M_m$, **every** polynomial in the catalogue is admissible. Thus its pair $(S,E)$ is lexicographically at most the pair from any other gcd class at the same $m$. This identifies the worst class without comparing their numerical answers one at a time.

In particular let $b_m=\min_z s_m(z)$. Its minimum is attained at exponent gcd one by the finite-width permutation, which also preserves the cap with the empty subset included. The preceding catalogue therefore computes $b_m$ as its smallest slope. For every $h>m2^m$ coprime to $M_m$,
```math
                      b_m=\left\lfloor R_{mh,h}/h\right\rfloor .
```
For every integer $j\ge1$, subadditivity at a minimizer for $b_m$ gives $b_{jm}\le j b_m$. Consequently the rational numbers $b_{j!}/j!$ decrease weakly to $`\rho_*`$. Indeed each is at least $`\rho_*`$ by (2), whereas for every fixed $m$ its eventual upper bound is $b_m/m$ by divisibility. Taking the infimum over $m$ and using (2) gives equality. This gives one exact sequence of finite tests for the positive percentage. A lower bound at one factorial alone supplies no lower bound for the tail. [Finite-width permutation](one-robust-binary-reference-recovers-the-worst-fair-entropy-at-every-width.md#the-worst-exponent-gcd-is-one-at-every-finite-width) · [Values through six sites](sharp-weighted-mask-fractions-for-exponent-gcds-down-to-one-sixth-of-the-width.md#where-the-first-finite-failure-occurs)
