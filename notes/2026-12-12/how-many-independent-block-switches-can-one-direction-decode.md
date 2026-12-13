# How many independent block switches can one direction decode?

Give disjoint intervals of $[0,N)$ two ordinary binary words each. The product code consists of all independent choices, one in each interval. Fixed bits elsewhere can be set to zero. Say the code passes if, for every nonzero complex $z$ of infinite multiplicative order, either evaluation at $z$ or evaluation at $1/z$ is injective on its entire list. For a word difference this is the same inversion test as physical reversal, up to the common factor $z^{N-1}$. Let $k(N)$ be the largest number of nontrivial binary choices in such a product code.

Write $L(N)$ for the minimum log Mahler measure of a nontorsion algebraic unit of degree at most $N$. For all sufficiently large $N$ there is an absolute $c>0$ such that

```math
 c\left(\frac{N L(N)}{\ln N}\right)^{2/3}
       \le k(N)\le(2\ln3+o(1))\frac{N}{\ln N}.
                                                                    \tag{1}
```

The lower bound uses consecutive equal-width blocks, with two words drawn independently and uniformly in each. Dobrowolski's bound makes the lower bound $N^{2/3-o(1)}$ unconditionally. The upper bound allows arbitrary spacers, word lengths, and choices of the two words. Thus even a positive Mahler gap would leave these binary block products with zero rate per physical position. Unrestricted lists satisfy a different bound, and the earlier three-copy obstruction used equal spacings of one fixed block. [Unrestricted word lists and the equal-spacing obstruction](one-list-of-binary-words-and-its-reversal-at-all-large-order-multipliers.md) · [Degree-dependent Mahler lower bound](../../solved-conjectures/research/lehmer-mahler-measure/effective-degree-and-the-number-of-small-supports-for-growing-digit-alphabets.md#the-effective-degree-in-the-lower-bound)

## Pairing rows around a center chosen from the two tests

Take $k$ blocks of length $w=\lfloor N/k\rfloor$. In block $i$, indexed from zero, subtract its first random word from its second. The resulting digits $D_j$ are independent, with probabilities $1/4,1/2,1/4$ on $-1,0,1$. All switches are nonzero except on an event of probability at most $k2^{-w}$. A pair of failures would give two nonzero vectors $a,b\in\{-1,0,1\}^k$ for which $W_a(z)=W_b(1/z)=0$, where

```math
        W_a(T)=\sum_{j<kw}a_{\lfloor j/w\rfloor}D_jT^j,\qquad
        W_b(T)=\sum_{j<kw}b_{\lfloor j/w\rfloor}D_jT^j.
```

When the switches are nonzero each polynomial is nonzero. Any common failure parameter is a nontorsion algebraic unit of degree at most $N$: strip the initial monomial of the first signed polynomial and normalize its leading sign. Put $f=1/L(N)$, so $f$ is bounded below by an absolute positive constant and is $O((\ln N/\ln\ln N)^3)$.

Let $s$ be the size of the union of the two row supports. Partition those rows into four classes according to whether only $a$ occurs, only $b$ occurs, $b_i=a_i\ne0$, or $b_i=-a_i\ne0$. If a one-sided class has at least $s/4$ rows, reveal the other rows. The other test supplies at most $N$ possible roots when it is nonzero. On the fresh sites the native arbitrary-mask rank bound gives a dissociated subset of size $\gg sw/f$ at each candidate unit, also at its inverse. Conditioning on one fair word and on all remaining digits of the second gives an upper bound $2^{-\Omega(sw/f)}$ for any target. If the fixed polynomial is zero the event under study, which requires nonzero switches, is empty. [Arbitrary-mask dissociation, equation (2)](../../solved-conjectures/research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md)

Otherwise some class $I$ of at least $s/4$ rows has common sign ratio $b_i/a_i=\xi\in\{-1,1\}$. Choose an integer $r$ maximizing $v=|I\cap(r-I)|$. Counting ordered pairs in $I$ by their sum gives

```math
                  v\ge\max\{1,|I|^2/(2k-1)\}.
```

Set $q=rw+w-1$. Reflection $j\mapsto q-j$ pairs all sites in these $v$ rows, reversing the order within each row. Reveal all digits outside them. At a failure both $W_a$ and $V=\xi T^q W_b(1/T)$ vanish. On the matched rows put $Y_j=a_{\lfloor j/w\rfloor}D_j$. These independent digits have the original symmetric law. The coefficients of $W_a+V$ there are exactly $Y_j+Y_{q-j}$. Reveal these sums and any digit at the center. The resulting Laurent polynomial has span at most $3N$, and the probability it is identically zero is $e^{-\Omega(wv)}$ because each disjoint opposite pair sums to zero with probability $3/8$.

On the lower side of the center choose disjoint adjacent starts $j,j+1$ within matched rows, using each reflected orbit at most once. A pair of different rows provides $\lfloor w/2\rfloor$ starts, and a row reflecting to itself provides $\lfloor w/4\rfloor$. Thus there are $\gg wv$ trials. Both revealed sums in a trial have absolute value one with probability $1/4$, independently between trials. Except on an event of probability $e^{-\Omega(wv)}$, there are $\gg wv$ such starts. Conditional on the sums, their unrevealed opposite-digit differences are independent fair signs.

At each possible nontorsion unit root $z$ of degree at most $N$ of the revealed nonzero polynomial, retain a subset $J$ of the successful starts with distinct binary sums of $z^j$ and $|J|\gg wv/f$, by the same arbitrary-mask theorem. The weights of the unrevealed signs in $W_a-V$ are $u_j=z^j-z^{q-j}$ and $u_{j+1}$. The identity

```math
                 u_{j+1}-z^{-1}u_j=(z-z^{-1})z^j
```

makes the maps with weights $(u_j)_{j\in J}$ and $(u_{j+1})_{j\in J}$ jointly injective on one input cube. For fibers $E_1,E_2$ of the two maps, coordinatewise addition injects $E_1\times E_2$ into $\{0,1,2\}^J$. An equality of sums would give a binary difference in both kernels. Hence the product of their maximum fiber sizes is at most $3^{|J|}$. For two independent fair inputs the maximum atom of the sum is bounded by the smaller of the two individual maximum atoms, at most $(\sqrt3/2)^{|J|}$. Translation and scaling give the same bound for the signs. Summing over the roots costs at most $3N$. [Reflected coefficients and the two-fiber estimate](../../solved-conjectures/research/lehmer-mahler-measure/when-a-random-polynomial-shares-a-root-with-its-reversal.md#two-binary-fibers)

The two cases bound the failure probability for this fixed pair of patterns, jointly with nonzero switches, by

```math
       C N\exp\!\left[-c_1(w/f)\max(1,s^2/k)\right].
```

There are at most $\binom{k}{s}8^s$ pairs with this union size. Since $s/\max(1,s^2/k)\le\sqrt{k}$, the sum over all $s$ tends to zero whenever $w/f\ge C_1\sqrt{k}\ln N$ for a sufficiently large absolute $C_1$. The probability of a zero switch also tends to zero. Taking $k=\lfloor c(N/(f\ln N))^{2/3}\rfloor$ proves the lower bound in (1). Each passing construction gives $2^k$ distinct words with genuinely independent choices in the specified physical blocks.

There is an every-prime version with the same exponent $2/3$. For $n=\lceil\log_2 p\rceil$, construct one code at $N=\lfloor n/(4\ln n)\rfloor$ and pad to width $n$. At every prime of this width and every mark of order greater than $2n^2$, the whole product is injective in one of the two directions. Indeed if nonzero signed differences $P(T)$ and $Q(1/T)$ both vanished there, clear monomials and remove all cyclotomic factors of $P$. Their conductors are at most $2N^2$ by the degree bound for the totient. The remaining normalized polynomial $P_0$ is coprime to the signed reversal of $Q$ by the complex test. Any common modular root forces the resultant to be divisible by $p$. Its log absolute value is at most $N\ln N+N\ln M(P_0)\le(3/2)N\ln N<\ln p$, a contradiction. This proves simultaneous injectivity for a product with at least $c[N L(N)/\ln N]^{2/3}=n^{2/3-o(1)}$ independent choices in the lower-bound sense. [Resultant bound for a passing list](one-list-of-binary-words-and-its-reversal-at-all-large-order-multipliers.md)

## Why variable spacings still limit the number of binary choices

Normalize a switch by removing its first monomial and choosing its leading sign positive. For each normalized shape $D$, let $S_D$ be the physical positions of its first nonzero digit among the switches of this shape. Every $S_D$ must be a Sidon set, meaning each unordered sum of two members, repetitions allowed, has a unique representation.

Indeed a repeated sum gives $i<j\le k<l$ in $S_D$ with $i+l=j+k$. Set $g=l-i$ and $a=j-i$. Independence supplies two word differences

```math
       T^iD(T)(T^g-T^a-1),\qquad
       T^iD(T)(1-T^{g-a}-T^g).
```

The first trinomial has a real root $z>1$ and the second vanishes at $1/z$. Overall signs of the individual switches can be chosen freely in a difference of two product words. The construction includes $j=k$, the three-term progression case.

A Sidon subset of $[0,N)$ has size at most $\sqrt N+O(N^{1/4})$. For its increasing enumeration $a_1,\ldots,a_b$ and $u=\lfloor N^{1/4}\rfloor<b$, the $ub-u(u+1)/2$ differences $a_{i+j}-a_i$ for $1\le j\le u$ are distinct positive integers. Their sum is at least half the square of their count and at most $Nu(u+1)/2$ by telescoping separately at each $j$. The same bound holds trivially if $b\le u$. In particular arbitrary spacings of one switch give at most $(1+o(1))\sqrt N$ independent choices.

For arbitrary switches, the number with interval width at most $v$ is $O(3^v\sqrt N)$ by grouping their signed shapes. Disjointness allows at most $N/(v+1)$ longer intervals. With $v=\lfloor(\tfrac12\ln N-2\ln\ln N)/\ln3\rfloor$ this proves the upper bound (1). It also bounds the number of nontrivial blocks with more than two choices, by restricting to any pair in each. Consequently a product whose largest local log alphabet size is $o(\ln N)$ has total log cardinality $o(N)$.

A Sidon set can still fail. The singleton switches at $0,2,10,11,15$ have all ten positive differences distinct. Yet their difference polynomial factors as

```math
 T^{15}-T^{11}+T^{10}+T^2-1
 =(T^5+T^4+T^3-T-1)
  (T^{10}-T^9+T^7-T^6+T^5-T^4+T^3-T+1).
```

The second factor is reciprocal, takes the values $-1$ and $1291$ at $-1$ and $-2$, and thus has a nontorsion real root and its inverse.

## A finite menu of prime-field marks witnesses exponential losses

Fix $0<\delta\le1$. At a positive natural density of primes $p$, the following holds at $n=\lceil\log_2 p\rceil$. There is a set of at most $C_\delta$ marked residues of orders greater than $2n^2$ such that **every** layout of $k\ge\delta n$ independent binary switches on disjoint intervals has, at some mark $x$ in that set,

```math
       \max\{|C(x)|,|C(x^{-1})|\}\le 2^k e^{-c_\delta n}.
```

The layout and its words may be chosen after the prime and the menu are known. At least half the switches have width at most $\lceil 2/\delta\rceil$. Some normalized shape therefore occurs at $\eta n$ starts, for a constant $\eta>0$ depending only on $\delta$. Split $[0,n)$ into intervals of fixed length $R$, chosen so large that the Sidon upper bound is less than $\eta R/2$. After discarding the short final interval, at least $c_{\eta,R}n$ of the remaining intervals have more than $\eta R/2$ starts of the chosen shape, by counting starts. Choose one repeated pair sum per such interval. At least $c'_{\eta,R}n$ of these disjoint groups have the same $(g,a)$, with $0<a<g<R$, from the reflected-triple proof.

Let $z_{g,a}>1$ be a fixed real root of $T^g-T^a-1$. At $z_{g,a}$ the first triple in each group gives at most seven endpoint values from eight binary choices. At $1/z_{g,a}$ the reflected triple gives the same bound. When $j<k$ the fourth switch in a group contributes at most a factor of two in either direction. Bounding the support of a sum by the product of the individual support sizes gives the loss factor $(7/8)^{c'_{\eta,R} n}$ in both directions. These explicit equalities also hold whenever $z_{g,a}$ is reduced.

Take the primes completely split in the compositum of the splitting fields for the finitely many trinomials with $0<a<g<R$; these primes have positive density. At each such prime choose one reduction per stated real root. On a dyad $X<p\le2X$, primes where any of those reductions has order at most $2\lceil\log_2(2X)\rceil^2$ divide a product of nonzero integer norms $N(z_{g,a}^j-1)$ over these roots and exponents up to that cutoff. Its log absolute value is $O_\delta((\ln X)^4)$ since each field and root are fixed. Removing these primes costs density zero. The remaining reductions comprise the required menu. [Fixed-source splitting and order estimate](https://arxiv.org/abs/1810.13363)

## Random spacings of a fixed number of singleton switches

For fixed $k\ge3$, a uniform $k$-subset of $[0,N)$ fails the two-direction test with probability $\Theta_k(1/N)$. An arithmetic progression on the first three points drawn without replacement gives the lower bound. For the upper bound, view the sampled exponents as an ordered distinct tuple $(a_i)$. A failure requires the point $(z^{a_1},\ldots,z^{a_k})$ to belong to the intersection of two torus hypersurfaces defined by $\sum u_iY_i$ and $\sum v_iY_i^{-1}$ with ternary coefficients. Each must use at least three sites since a signed binomial at distinct exponents has only torsion nonzero roots. Both forms are irreducible over the complex Laurent polynomial ring. Equality up to a Laurent unit would identify the spans of the exponent differences, forcing the support index sets to coincide, then would make a simplex of dimension at least two centrally symmetric. Thus the two forms are nonassociate and every component of their intersection has codimension at least two. The rank-one torus intersection theorem gives a nonzero bounded integer vector $b$ with $\sum b_i a_i=0$ at a nontorsion failure. The coefficient pairs, components and possible $b$ form a finite list depending only on $k$. Conditional on all but one exponent with $b_i\ne0$, at most one value for that exponent works. This gives the claimed $O_k(1/N)$ bound. The constants in this argument are for fixed $k$. [Amoroso, Leroux and Sombra, Theorem 3.1](https://www.maia.ub.edu/~sombra/publications/Surdetermine/SparsePolys.pdf#page=11)

For three singleton switches the only failures are the arithmetic progressions. Translate their positions to $0<a<b$ together with zero. A nontorsion failure requires two signed trinomials. Normalizing signs in the first gives $u+v=1$, where $u=\pm z^a$ and $v=\pm z^b$. The inverse relation has the form $c/u+d/v=1$ with $c,d\in\{-1,1\}$. Thus $u$ satisfies a monic quadratic of unit constant term. Both $u$ and $v$ are nontorsion units in this quadratic field. If the field were imaginary quadratic their conjugates would all have modulus one. In the real quadratic case $\operatorname{Tr}(u)=1+N(u)-N(v)$, so the three possible nontorsion cases have $(N(u),N(v))=(-1,1),(1,-1),(-1,-1)$. The two units in each case are signed powers of the golden ratio, with absolute logarithmic heights in the respective ratios $1/2,2,1$, as follows by solving the three quadratics. The height ratio must be $a/b<1$, so $b=2a$. The Sidon obstruction proves the converse. The exact failure probability is consequently $\lfloor (N-1)^2/4\rfloor/\binom N3$.

There are also explicit growing sets of singleton switches. Start with $0,1$. If $k$ passing sites lie in $[0,W]$, any next site

```math
                      L>W+(8W/\ln2)\ln k
```

preserves the test. At a new failure choose the direction using the last site and write its signed equation as $z^L=U(z)$ with $U$ supported on the old sites up to sign. If the opposite equation uses only old sites then $\deg z\le W$. Otherwise $z^{-L}=V(1/z)$ and $U(T)V(1/T)-1$ supplies a relation of span at most $2W$. If this Laurent polynomial is identically zero, $U,V$ are signed monomials and $z$ is torsion. In every remaining case $z$ is an algebraic unit of degree at most $2W$. Dimitrov gives a conjugate of modulus $R\ge 2^{1/(8W)}$. The new equation at this conjugate implies $R^{L-W}\le k$, a contradiction. Taking the least allowed integer at each step gives $\ln W_k\le k(\ln\ln k+O(1))$, hence at least $(1-o(1))\ln N/\ln\ln\ln N$ explicit singleton switches through width $N$. The range between this construction and the Sidon upper bound remains open here. [Dimitrov's house bound](https://annals.math.princeton.edu/articles/22975)
