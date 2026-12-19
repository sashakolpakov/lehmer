# Short multiplicative relations and injective binary readings between minimizers

Two multipliers can have very small binary readings separately. We show that, outside a precise power coincidence, their **product** has completely injective binary readings through a very long interval. This applies to algebraic lifts of the consecutive minimizing pairs and to any choices of their conjugates. We also get exact packing of short products in the union of the conjugate sets, using additive energy in a rational vector space.

This result concerns a new reading at a product. The [joint count at two consecutive minima](the-joint-count-at-two-consecutive-minima.md) reads the two multipliers separately on the same word. Its selected series remains open.

## The packing theorem

Use additive notation in the rational vector space

~~~math
                  V=\overline{\mathbb Q}^{\,\times}/\mu_\infty,
                    \qquad x_\alpha=[\alpha] .
~~~

Here $\mu_\infty$ is the group of all roots of unity. Divisibility and the absence of torsion give the rational vector space operations. The line of a nontorsion number is $\mathbb Q x_\alpha$. Equality of two lines means equality of two nonzero integer powers up to a root of unity. Write

~~~math
     H(\alpha)=\ln M(\alpha),\qquad
     r(\alpha)=\#\{\sigma x_\alpha:\sigma\in
                              \mathop{\mathrm{Gal}}(\overline{\mathbb Q}/\mathbb Q)\},
     \qquad L(R)=\ln(3R),\quad l(R)=\ln(3 L(R)).
~~~

Use the minimal polynomial for the Mahler measure. All the numbers under consideration are nontorsion algebraic units.

**Theorem 1.** There is an absolute constant $`c>0`$ with the following property. Suppose $\alpha_1,\ldots,\alpha_k$ satisfy $H(\alpha_i)\le1$ and have pairwise distinct lines. Put $R=\max_i r(\alpha_i)$. If the vectors $x_{\alpha_i}$ are dependent but every proper sublist is independent, then

~~~math
                   k\ \ge\ c\left(\frac{L(R)}{l(R)}\right)^{1/4}.       \tag{1}
~~~

In particular choose one representative from every line in **any union** of conjugate sets with $H\le1$ and $r\ge R_0$ for large $R_0$. Products of at most $m$ representatives raised to arbitrary nonzero integer exponents, using distinct representatives in each product, are all distinct modulo roots of unity for

~~~math
                    2m\lt c(L(R_0)/l(R_0))^{1/4}.
~~~

Products are indexed by their coefficient vectors. Indeed a collision gives a nonzero relation on at most $2m$ lines, from which we take a minimal dependence. The function $L/l$ is increasing for $R\ge1$.

## Orbit counting and small-dimensional subsets

If $\alpha$ has degree $d$, write $r=r(\alpha)$ and $e=d/r$. Each class of conjugates modulo roots of unity has size $e$ by transitivity. Let $a$ be the product of all the conjugates in the class of $\alpha$. Then

~~~math
             [a]=e x_\alpha,\qquad
             [\mathbb Q(a):\mathbb Q]=r,\qquad H(a)=H(\alpha).        \tag{2}
~~~

Indeed these products are permuted with the classes and are distinct even modulo roots of unity. For the last identity use $H(a)=r h(a)$ with the absolute logarithmic height $h$, and $h(a)=e h(\alpha)$ since $a/\alpha^e$ is torsion. In particular the stabilizer of $x_\alpha$ is exactly the stabilizer of $a$.

The arithmetic input is [Amoroso and Viada, Corollary 1.6](https://iris.unito.it/retrieve/0630f714-d1ca-4a2c-bf92-9b8e6623c880/Commentarii3.pdf#page=5). For $t$ multiplicatively independent algebraic numbers $a_i$ in a number field of degree $D$ it gives

~~~math
     D\prod_i h(a_i)\ge
                (1050t^5\ln(3D))^{-t^2(t+1)^2}.                      \tag{3}
~~~

Consequently, for any $t$ independent vectors drawn from specified conjugate orbits of sizes $r_i\le R$ with $H\le1$, their ordered tuple has orbit of size at least

~~~math
       \frac{\prod_i r_i}{\Lambda_t(R)},\qquad
       \Lambda_t(R)=\exp(Ct^4 l(R)),\qquad 1\le t\le L(R).            \tag{4}
~~~

Indeed take the corresponding products from (2). Their joint field has degree equal to the tuple orbit size and at most $R^t$. Each has height at most $1/r_i$. Insert these bounds into (3), increasing the absolute $C$ as needed.

Here is the key restriction on an individual orbit $A$ of size $R$. If $X\subseteq A$ is nonempty with rational linear span of dimension $t\le L(R)$, then

~~~math
                        \ln |X|\ll t^3 l(R).                          \tag{5}
~~~

As long as a proper linear subspace of the current span holds more than half the remaining points, restrict to it. This leaves a subset $Y$ of size at least $`2^{-t}|X|`$ spanning a space $W$ of dimension $1\le u\le t$. Greedy choice gives at least $`(|Y|/2)^u`$ ordered bases of $W$ from $Y$.

By (4) there are at most $\Lambda_u(R)$ orbits of independent ordered tuples in $A^u$. In a single orbit there are at most $3^{u^2}$ ordered bases of $W$. Indeed an automorphism sending one such basis to another stabilizes $W$. Its restriction belongs to a finite subgroup of $`\mathop{\mathrm{GL}}(W)`$, since the action on the span of $A$ factors through a finite permutation group. A finite rational linear group preserves a lattice by adding the images of a full lattice. In a lattice basis reduction modulo three is injective on this group. To see this, any nontrivial kernel contains a matrix of prime order $p$, say $I+3^b B$ with $b\ge1$ and $B$ nonzero modulo three. Its $p$-th power differs from $I$ modulo $3^{b+1}$ if $p\ne3$, and modulo $3^{b+2}$ if $p=3$, by the binomial formula. This proves the claimed bound. Now

~~~math
                    (|Y|/2)^u\le 3^{u^2}\Lambda_u(R),
~~~

which proves (5).

## From additive energy to exact independence

For a finite subset $A$ of $V$ let $E(A)$ be its additive energy, counting ordered quadruples with $x+y=z+w$. First, for a single conjugate orbit as above we have, for large $R$,

~~~math
                E(A)\le R^3 \exp(-c_1(L(R)/l(R))^{1/3}).               \tag{6}
~~~

Indeed take $K=\max(2,R^3/E(A))$. By [Manners, Theorem 1.5](https://arxiv.org/pdf/1512.06272#page=3), there is a subset $X$ with

~~~math
       |X|\ge R \exp(-C(\ln K)^2),\qquad
               \dim_{\mathbb Q}\mathop{\mathrm{span}} X\le C\ln K .
~~~

To pass to the integer version of the theorem, choose rational coordinates in the finite span, clear denominators and apply a linear functional with integer coefficients separating all distinct sums in $A+A$. This is a Freiman isomorphism onto a subset of the integers and preserves energy. The Freiman dimension of the image of $X$ bounds the affine dimension of the original $X$ by the definition, using lattice coordinates on the differences. Passing to the linear span adds at most one. If $`C\ln K>L(R)`$ the desired bound already follows at large $R$. Otherwise (5) gives $\ln R\ll(\ln K)^3 l(R)$, which proves (6).

Now consider a minimal relation as in Theorem 1 with $3\le k\le L(R)$, multiplying each vector by its nonzero coefficient to get vectors $z_i$ summing to zero. Write $A_i$ for their orbits, of sizes $r_i$. Rational scaling preserves sizes, energy and stabilizers. Choose the first orbit of size $R$, the last of minimum size $r_k$, and any remaining orbit as the second. By (4) on all but the last coordinate, the orbit of the relation contains at least

~~~math
               \frac{\prod_{i\lt k} r_i}{\Lambda_{k-1}(R)}
~~~

distinct tuples. Fixing coordinates $3,\ldots,k-1$ suitably leaves at least $R r_2/\Lambda_{k-1}(R)$ distinct pairs in $A_1\times A_2$ with sum in a fixed translate of $-A_k$. Each pair determines the last coordinate. Cauchy–Schwarz on the sums, then on the two difference counts, gives

~~~math
       \frac{R^2 r_2^2}{r_k\Lambda_{k-1}(R)^2}
          \le\sum_z \#\{(x,y)\in A_1\times A_2:x+y=z\}^2
          \le\sqrt{E(A_1)E(A_2)} .
~~~

Using $E(A_2)\le r_2^3$ and $r_k\le r_2\le R$ yields

~~~math
                    E(A_1)\ge R^3/\Lambda_{k-1}(R)^4.                 \tag{7}
~~~

For $k=3,4$ this contradicts (6) for all sufficiently large $R$. Thus **no minimal dependence on three or four distinct lines** with large maximum orbit remains.

This first step improves (6) to the sharp order

~~~math
                             E(A)\le 3R^2.                             \tag{8}
~~~

Indeed two elements of one orbit on the same line must be equal or opposite, since the orbit is finite and an automorphism acting on that line by a rational scalar has finite order there. In a relation $x+y-z-w=0$ group the terms by line. Nonzero totals would give a dependence among at most four distinct lines of this orbit, already excluded. Thus the four signed vectors pair off as opposites. Each of the three pairings contributes at most $R^2$. In fact the energy is $2R^2-R$ if $A\cap(-A)$ is empty and $3R^2-3R$ if $A=-A$, by counting the pairwise intersections of these pairings. The triple intersection is empty since the vectors are nonzero.

Finally (7) and (8) imply $\ln R\le \ln3+4C(k-1)^4 l(R)$, proving (1). The case $`k>L(R)`$ and bounded $R$ are included by decreasing $c$.

## A mixed product has large measure

**Theorem 2.** Let $H(\alpha),H(\beta)\le1$ and let their lines be distinct. Put $R=\max(r(\alpha),r(\beta))$. For all large $R$, every pair of nonzero integers $u,v$ satisfies

~~~math
       H(\gamma)\ \gg\ R/(\ln(3R))^{36},
                 \qquad \gamma=\alpha^u\beta^v .                       \tag{9}
~~~

The same bound holds after multiplying $\gamma$ by any root of unity. There is no restriction on the size of either exponent.

Take $r(\alpha)=R$, $r(\beta)=r$, and form $a,b,g$ by (2) for $\alpha,\beta,\gamma$ respectively. Their heights need no common choice of root of unity. Put $D=[\mathbb Q(a,b):\mathbb Q]$. The field contains $g$, since any automorphism fixing $a,b$ fixes $x_\gamma$ and hence $g$. Each orbit point of $x_\gamma$ has at most four preimages in the orbit of the ordered pair $(x_\alpha,x_\beta)$.

To prove the last assertion, compare two expressions for the same vector as $u x+v y$, with $x,y$ drawn from the respective orbits. A line containing a vector with orbit size $R$ consists, away from zero, entirely of vectors with that orbit size, since rational scaling preserves the stabilizer. Group the four terms of the difference by line. If a nonzero total remains on a line of size $R$, a minimal dependence involving that line exists on at most four distinct lines. Indeed express the vector on that line by a minimal subset of the others, which is independent. This contradicts (1) for large $R$. If $`r<R`$ this already fixes $x$ and therefore $y$. If $r=R$ all totals vanish and the two distinct lines in a representation must be the same unordered pair in every representation. On these two lines there are at most four choices for $x$ by the equal-or-opposite property, and each fixes $y$. This proves the assertion.

Consequently $D\le4 r(\gamma)$. The numbers $a,g$ are multiplicatively independent, since $u,v$ are nonzero and the original lines are distinct. Apply (3) with $t=2$ in $\mathbb Q(a,b)$ to obtain

~~~math
             \frac{D}{R}\frac{H(\gamma)}{r(\gamma)}
             \ \ge\ D h(a)h(g)
             \ \gg\ (\ln(3D))^{-36}.
~~~

Since $D\le R^2$, this proves (9).

The immediate consequence is full binary growth,

~~~math
         Y_m(\gamma)=2^m
              \qquad\left(\ln m\le c_2 R/(\ln(3R))^{36}\right).        \tag{10}
~~~

A collision would give a nonzero integer polynomial with coefficients in $`\{-1,0,1\}`$ of width at most $m$ vanishing at $\gamma$. Its Mahler measure is at most $\sqrt m$ by Jensen and Parseval and at least $\exp H(\gamma)$ by integral divisibility. Use a sufficiently small $`c_2>0`$.

In particular the existence of **any** binary collision in the range (10) forces the same line for the two original multipliers. For a fixed $\alpha$ at most two classes in the conjugate orbit of $\beta$ can meet that line, and none if $r(\alpha)\ne r(\beta)$.

## What can be discarded in the series of losses

Use the [ordinary minimum and its algebraic lift](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths). At $n=2^j$ take a minimizing multiplier at a prime of bit length $n^2$, with order at least $n^2$. Write $\alpha_j$ for its lift of degree below $n$ with the same binary partition through width $2n$. Let

~~~math
       S_j=\ln Y_n(\alpha_j),\quad s_j=S_j/n,\quad
       b_j=1-\frac{\ln Y_{2n}(\alpha_j)}{2S_j},\quad
       r_j=r(\alpha_j),\quad T_j=\left\lfloor\exp(n/j^{45})\right\rfloor .
~~~

Use all sufficiently large indices with $s_j\le c_0$ for a sufficiently small absolute constant $c_0\le1/100$. These include the entire tail if the minimum rate tends to zero. Fix arbitrary representatives $\beta_i$ conjugate to the earlier lifts at these indices. Let $f_j$ be the fraction of conjugates $z$ of $\alpha_j$ such that for **some** earlier representative, some nonzero integers $u,v$ and some root of unity $\zeta$,

~~~math
                     Y_{T_j}(\zeta z^u\beta_i^v)<2^{T_j}.
~~~

The following bounds hold uniformly over the choices of minimizers and earlier representatives,

~~~math
 \boxed{\displaystyle
    \sum_{\substack{j\ge J\\ r_j< 2^j/j^7}} b_j
          +\sum_{j\ge J} f_j b_j \ll J^{-2}.}                          \tag{11}
~~~

Thus the same upper bound holds on any subset, in particular on the [selected indices of the joint count](the-joint-count-at-two-consecutive-minima.md#a-single-series-with-no-assumption-on-individual-losses). The collision condition is tested at the native units. Products of residues at unrelated primes are never required.

First $H(\alpha_j)\le s_j$. Indeed the [full gcd estimate (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) gives this for small $s_j$. The [earlier support inequality (2)](an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support) gives $\ln Y_m(\alpha_j)\ge mH(\alpha_j)$ at every width. Apply it to multiples of $m$ with initial width one, divide by the number of blocks and use subadditivity before taking the limit. On the other hand the product $a$ in (2) is an admissible competitor for the native minimum. The [embedding count](../2026-12-18/the-generating-function-of-extra-ordinary-words-at-one-multiplier.md#identifying-the-coefficients) at this competitor gives

~~~math
      b_j S_j\le S_j-nH(\alpha_j)\le r_j \ln(1+2n).                    \tag{12}
~~~

As $s_j\gg j^{-3}$ by the minimum comparison, the first sum in (11) is at most $C\sum_{j\ge J}j^{-3}$. At the remaining indices $r_j\ge n/j^7$. For any earlier representative the range in (10) contains $T_j$ since $n/j^7\le R\le n$. Each such representative excludes at most two of the $r_j$ classes and these have equal size among the conjugates. Thus $f_j\le 2j/r_j\le 2j^8/2^j$ there. This proves (11).

At these remaining indices one can consequently choose $\beta_j$ successively to have **no** such collision with any earlier representative. This preserves the full labeled partition at each index, including all joint counts obtained by taking intersections of the individual partitions.

## Many earlier readings at once

Keep the successive choices just made at indices with $r_j\ge 2^j/j^7$. For a large $J$ take any distinct such indices $j_1,\ldots,j_k$ from $[J,2J]$ with

~~~math
                  2\le k\le c_3 (J/\ln J)^{1/4}.
~~~

For every choice of nonzero integer exponents $u_i$ and root of unity $\zeta$ we have, writing $\gamma=\zeta\prod_i\beta_{j_i}^{u_i}$,

~~~math
       H(\gamma)\ge 2^{(k-1)J/2},\qquad
                  Y_m(\gamma)=2^m \quad(\ln m\le 2^{(k-1)J/2}).       \tag{13}
~~~

Indeed the chosen lines are pairwise distinct. Write $r_i'=r_{j_i}$ and form the products $a_i$ from (2) for the $\beta_{j_i}$. All orbits have size between $2^J/(2J)^7$ and $2^{2J}$. By (1), every choice of at most $2k$ distinct lines represented in their union is independent for sufficiently small $c_3$. In particular the chosen vectors are independent, and $\gamma$ is nontorsion.

The joint field of the $a_i$ has degree $D\le 2^{2Jk}$ and contains the product $g$ from (2) for $\gamma$. As in the proof of (9), each orbit point of $x_\gamma$ comes from at most $2^k k!$ ordered tuples. The lines in any two representations must agree up to permutation by independence on their union, and each position has at most two choices on its assigned line. Thus $D\le 2^k k! r(\gamma)$. Apply (3) to $a_1,\ldots,a_{k-1},g$, which are multiplicatively independent. It gives

~~~math
               \ln H(\gamma)
                      \ge \sum_{i\lt k}\ln r_i'-C k^4\ln J .
~~~

The term $\ln(2^k k!)$ is included in the error. Decreasing $c_3$ gives the first bound of (13). The second follows by the same collision test as (10).

The argument excludes short multiplicative dependencies among a growing number of distinct lines and makes every mixed product in (13) an injective binary reading. It does not bound the total loss of the original separate readings when these product tests are injective.
