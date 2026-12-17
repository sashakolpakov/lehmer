# Exponential subset-sum growth at most strides in one power progression

For a prime $p$ and $y\in\mathbb F_p^\times$, put

~~~math
 Y_w(y)=\left|\left\{\sum_{i=0}^{w-1}\epsilon_i y^i:\epsilon_i\in\{0,1\}\right\}\right|,
 \qquad Q=\log p,\qquad L(w)=\left(\frac{\log(2w)}{\log\log(5w)}\right)^3.
~~~

Let $x$ have multiplicative order $r$. There are absolute constants $c>0$ and $C>0$ with the following properties for integers $w\ge2$, $T\ge1$ and sufficiently large $p$. Assume $r>2Tw^4$.

1. If $w^2+Tw\le cQ$, at most $Cw L(w)$ indices $1\le j\le T$ satisfy $Y_w(x^j)\le e^{w/4}$.
2. For any $a\in\mathbb F_p^\times$, if $w^3+Tw^2\le cQ$, at most $Cw L(w)$ indices $1\le j\le T$ satisfy $Y_w(ax^j)\le e^{w/4}$.

For example, take $r\ge\sqrt p$, $w\to\infty$ with $w^2L(w)=o(Q)$, and $T=\lfloor cQ/(2w)\rfloor$. At **every** sufficiently large prime a proportion tending to one of these strides have more than $e^{w/4}$ subset sums. All the progressions $0,j,\ldots,(w-1)j$ fit inside the original $\lceil\log_2p\rceil$ positions (decrease $c$ to at most one). For translated multipliers the same proportion follows when $w^3 L(w)=o(Q)$ and $T=\lfloor cQ/(2w^2)\rfloor$.

There is also a result **at the full width**, with an exceptional set of primes. Fix $0<\sigma<1/3$. Outside at most $X^{3\sigma+o(1)}$ primes in each dyad $X<p\le2X$, set $n=\lceil\log_2 p\rceil$. For every $a,x\in\mathbb F_p^\times$ with $r\ge\sqrt p$, and $T\le p^\sigma$,

~~~math
 \#\{1\le j\le T:Y_n(ax^j)<e^{n/16}\}\ \ll\ n L(n).                 \tag{1}
~~~

This count sums over every order attained in the progression. Previous full-width counts in progressions gave a polylogarithmic bound across orders and a linear bound at each specified order. The estimate uses the minimum positive spacing between selected indices with comparable lift degrees. [Previous progression count](../2026-12-15/counting-slow-multipliers-in-multiplicative-progressions.md) · [Minimum-spacing comparison for fixed degree](how-many-small-height-readings-fit-in-a-short-orbit-of-powers.md)

## Counting sites once the exponent relations lift

Consider indices in $[1,T]$ with unit lifts $\alpha_j$ of $ax^j$ at one common place over $p$. Assume each has degree at most $w$ and log Mahler measure at most an absolute $H_0$. Its absolute logarithmic Weil height is $h(\alpha_j)=\log M(\alpha_j)/\deg\alpha_j$. Split the indices into classes with degrees in $[D,2D)$ for dyadic $D$. Suppose each distinct triple $u,v,z$ from one class satisfies

~~~math
      (\alpha_z/\alpha_u)^{v-u}=(\alpha_v/\alpha_u)^{z-u}.            \tag{2}
~~~

In fact it suffices to have equality modulo roots of unity, since absolute height ignores such factors. If a class has at least two members, choose a closest pair $u<v$, write $s=v-u$ and put $\gamma=\alpha_v/\alpha_u$. Its degree is at most $\min(w^2,4D^2)$. A root of unity of degree at most $w^2$ has order at most $2w^4$ by $\varphi(t)\ge\sqrt{t/2}$. Its reduction would have order at least $r/s>2w^4$. Hence $\gamma$ is nontorsion. Dobrowolski's lower bound yields $h(\gamma)\gg 1/(D^2 L(D))$, uniformly also at bounded degrees. [Dobrowolski's inequality, Smyth §4.2](https://arxiv.org/pdf/math/0701397#page=5)

Equation (2) gives $|z-u|h(\gamma)\le2sH_0/D$ for every member $z$ of the class, including $u,v$ by direct inspection. These indices have spacing at least $s$, so there are at most $1+4H_0/(D h(\gamma))\ll 1+D L(D)$ of them. Summing dyadically gives $O(wL(w))$ over all classes. The same argument applies with degree ceiling $n$ and order condition $r>2Tn^4$.

## Lifting ordinary subset sums at every prime

If $Y_w(y)\le e^{w/4}$, two binary words coincide at $y$. Trim the zero ends of their signed difference and normalize its leading sign. An irreducible factor that vanishes at $y$ modulo $p$ is monic, has constant coefficient $\pm1$, degree $d<w$ and log Mahler measure $H\le(\log w)/2$ by Parseval and Jensen. At a common place of $\overline{\mathbb Q}$ above $p$ choose a root $\alpha$ of that factor reducing to $y$. Such a root exists by reducing the monic factorization into linear factors. The absolute norm of any nonzero signed word of width $w$ evaluated at $\alpha$ is at most $w^d e^{(w-1)H}$. Its logarithm is less than $Q$ under either width condition for sufficiently small absolute $c$. Thus the word partitions at $y$ and $\alpha$ coincide. The native largest-atom estimate gives $w(1-e^{-2H})/2\le\log Y_w(\alpha)\le w/4$, hence $H\le(\log2)/2$. This also holds for torsion lifts. [Finite-width norm and largest-atom estimates](the-ordinary-growth-rate-and-cubic-valuation-from-one-short-binary-collision.md#the-marked-factor-and-the-protected-widths)

For translated multipliers and a triple from one degree class, set

~~~math
 U=\alpha_z^{v-u}\alpha_v^{u-z}\alpha_u^{z-v}.
~~~

It reduces to one. If $U\ne1$, its difference from one is an algebraic integer with absolute norm divisible by $p$ in the compositum $K$ of the three lifts. Hence

~~~math
 Q\le [K:\mathbb Q](\log 2+h(U))\le 8D^3\big(\log2+3T H_0/D\big).
~~~

The second width condition excludes this for small $c$ and yields (2). For $a=1$ it suffices to test pairs. For indices $i,j$ in the same degree class, the unit $\alpha_i^j/\alpha_j^i$ reduces to one and its nonzero difference from one would give $Q\le 4D^2(\log2+2T H_0/D)$. The first width condition therefore gives $\alpha_i^j=\alpha_j^i$. In the multiplicative group modulo torsion the vectors of the lifts are proportional to their indices, by dividing this identity by $ij$ in the rationalized group. This yields (2) modulo torsion, which suffices for the count.

## The full-width count on a density-one set of primes

Take $B=\lceil\log_2(2X)\rceil$. At every sufficiently large prime, every $y$ of order at least $n$ with $Y_n(y)<e^{n/16}$ has a unit lift of degree below $n$ and log Mahler measure below $7/25$. All such lifts and conjugates belong to a single catalogue of $\exp(O(B/\log B))=X^{o(1)}$ elements. Choose one common place over each $p$, as above. [Full-width support threshold](../2026-12-15/the-ordinary-subset-sum-determinant-at-a-reducing-prime.md#an-exponential-count-outside-a-short-list-at-every-prime) · [Bounded-measure catalogue](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

For each ordered catalogue triple and each integer triple $(l_1,l_2,l_3)$ with $\sum l_i=0$, $|l_i|\le(2X)^\sigma$, form $U=\prod_i\alpha_i^{l_i}$. When $U\ne1$, the nonzero norm of $U-1$ in their compositum has logarithmic absolute value $O(B^3(1+X^\sigma))$. There are $O(X^{2\sigma})$ coefficient triples for each choice of lifts. Each dyadic prime divisor costs at least $\log X$ in this log norm. Discarding all such divisors costs at most $X^{3\sigma+o(1)}$ primes. At every remaining prime (2) holds for all selected triples in all the given progressions. For sufficiently large $p$ the order condition follows from $r\ge\sqrt p$ and $T\le p^\sigma$. There can also be at most one position with order below $n$, since two would give $x^{j-i}$ of order at most $n^2$, whereas $r/T>n^2$. The spacing estimate proves (1).

A specific stride, including $j=1$, may belong to the exceptional positions in (1). The short-width estimates give many expanding subsets of the original positions. A uniform lower bound on the support exponent at the original multiplier still requires control on how their sums overlap.

## Largest atoms on a positive fraction of the power positions

Let $n=\lceil\log_2 p\rceil$, let $x$ have order $r$ and take *any* set of indices $S\subseteq\{0,\ldots,n-1\}$ of size at least $\kappa n$, where $0<\kappa\le1$ is fixed. For independent fair bits $e_i$, write $Z_S=\sum_{i\in S}e_i x^i$. There is an absolute $c>0$ such that for all sufficiently large $p$ depending on $\kappa$,

~~~math
 -\log\max_{z\in\mathbb F_p}\Pr(Z_S=z)
 \ \ge\ c\kappa\log n\min\left\{\sqrt r,\frac{\log n}{\log\log n}\right\}.           \tag{3}
~~~

In particular the largest atom is smaller than $n^{-B}$ for every fixed $B$ along any sequence with $r\to\infty$. At $r\ge n$ its negative logarithm is at least $c\kappa(\log n)^2/\log\log n$. The conclusions also hold on a translated block of positions because shifting the indices multiplies the sum by a nonzero scalar. On a block with step $s$ apply (3) to $x^s$, using its own order $r/\gcd(r,s)$. Conditioning on independent additional summands preserves each upper bound for the largest atom.

Put $h=\lceil(\log n)^2\rceil$ and $k=\lfloor\sqrt n\rfloor$. At either length $m=h,k$, partition the index interval into full blocks of $m$ sites and one final remainder of fewer than $m$ sites. Once $m\le\kappa n/2$, the full blocks contain at least $\kappa n/2$ selected positions in total. Hence one full block contains at least $\kappa m/2$. Choose such a block at each length, independently of the bits. In using one block, condition on all other bits and subtract its initial exponent from all local indices.

If the selected sites of the $h$-block have distinct subset sums, they already give an atom bound $2^{-\kappa h/2}$, which implies (3). Otherwise a nonzero signed word of degree below $h$ vanishes at $x$. As above, after trimming its zero ends it provides a monic irreducible unit factor $P$ vanishing at $x$ modulo $p$, with degree $d<h$ and measure $M(P)\le\sqrt h$. Choose a root $\alpha$ reducing to $x$. For any width-$k$ signed word with nonzero evaluation at $\alpha$, the logarithm of its absolute norm is at most

~~~math
 d\log k+(k-1)\log M(P)\ \le\ h\log k+\tfrac12 k\log h=o(\log p).
~~~

It therefore cannot vanish at $x$. In the chosen $k$-block the partitions of the fair words by their sum agree exactly at $x$ and at $\alpha$, including all fiber sizes and for every choice of occupied positions. This argument does not require the two chosen blocks to overlap.

Partition the $k$-block into $q=\lfloor k/d\rfloor$ full blocks of $d$ sites and a remainder of fewer than $d$ sites. Condition on the remainder. Write $s_j$ for the number of occupied positions in full block $j$. We have $q\ge n^{2/5}$ for all sufficiently large $n$, since $d<h$. Also $\sum_{j=1}^q s_j\ge\kappa k/2-d\ge\kappa k/3$ for all sufficiently large $n$ depending on $\kappa$.

Each full block is an integral basis of $\mathbb Z[\alpha]$, since the first $d$ powers form a basis and multiplication by $\alpha$ is an automorphism. Under Haar probability on its dual torus, the character angles of any selected coordinates in one basis are independent uniform elements of $\mathbb R/\mathbb Z$. Fourier inversion bounds the largest point probability by the integral of the product of the absolute cosine factors, one per bit. Apply Hölder with exponent $q$ to the $q$ block factors (empty blocks contribute one). The resulting upper bound is

~~~math
 \left(\int_0^1|\cos(\pi u)|^q\,du\right)^{(\sum_j s_j)/q}
 \le (C/\sqrt q)^{\kappa d/3}.
~~~

Here $\sum_j s_j/q\ge\kappa d/3$ because $q\le k/d$, and $C/\sqrt q<1$ eventually. The integral estimate follows by comparison with a Gaussian in the distance to the nearest integer. This gives a negative log atom at least $c_1\kappa d\log n$ for absolute $c_1>0$.

If $\alpha$ is a root of unity of order $t$, then $r\mid t$ and $d=\varphi(t)\ge\sqrt{t/2}$. The basis estimate proves (3) in that case. It also proves (3) whenever $d\ge (\log n)/(50\log\log n)$. It remains to treat a nontorsion unit of smaller degree. Its largest conjugate modulus $\rho$ exceeds one. Indeed if all moduli were at most one, the monic polynomials with roots the $m$th powers of the conjugates would have bounded integer coefficients for all $m\ge1$. Their roots would form a finite set containing every $\alpha^m$, forcing torsion.

Let $K=\lfloor n^{1/10}\rfloor$. If $\rho^K<2$, then for each $1\le m\le\lfloor K/d\rfloor$ the $d$ integers $\operatorname{Tr}_{\mathbb Q(\alpha)/\mathbb Q}(\alpha^{mj})$, $1\le j\le d$, have absolute value below $2d$. Newton's identities recover from them the monic polynomial with roots the $m$th powers of the conjugates, counted with multiplicity. Its largest root modulus is $\rho^m$, so the tuples for distinct $m$ are distinct. But there are at most $(4d+1)^d$ possible tuples. For the indicated small degrees, $d\log(4d+1)\le(1/50+o(1))\log n$, whereas $\log\lfloor K/d\rfloor=(1/10+o(1))\log n$. This proves $\rho^K\ge2$ for all sufficiently large $n$.

In the selected $k$-block some residue class of indices modulo $K$ contains at least $\kappa k/(2K)$ occupied sites. At a conjugate with modulus $\rho$, the magnitudes of consecutive powers on these sites grow by at least a factor two. In any nonzero signed difference the largest term strictly dominates the finite sum of the earlier magnitudes. All the corresponding binary sums are distinct. Conditioning on the other sites gives a negative log atom $\gg\kappa n^{2/5}$, which implies (3) in the remaining case.
