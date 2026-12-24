# The Buchstab factor in counting slow multipliers

## A test with only two indices

Write $X=2^n$ and take primes $`X/2<p\le X`$. Put

~~~math
    S_n(x)=\ln\left|\sum_{j=0}^{n-1}\{0,x^j\}\right|
    \qquad (x\in\mathbb F_p^\times).
~~~

Fix a sufficiently small positive $s$. For an integer $B\ge1$ take the largest possible size $`R_{p,B}(s)`$ of a list satisfying the following three conditions. Allow the empty list.

1. Each $`x_i`$ has multiplicative order at least $n$ and $`S_n(x_i)\le sn`$.
2. Join $i$ and $j$ if $`x_i^u=x_j^v`$ for some integers $`1\le |u|,|v|\le n^8`$. The graph is connected.
3. For every distinct $i,j$ and all integers $`1\le |a|,|b|\le B`$ require

~~~math
                 \mathop{\rm ord}_p(x_i^a/x_j^b)\ge n .                \tag{1}
~~~

Write $`R_{n,B}(s)`$ for the $\lceil X/n^2\rceil$-th largest of these counts among the primes, padding by zeros if necessary. Replacing $n$ in (1) by $n/2$ gives the same asymptotic below.

**Theorem.** For every sequence $B\to\infty$ with $B=o(n)$, we have

~~~math
 \boxed{\displaystyle
       R_{n,B}(s)=\big(\lambda(s)+o(1)\big)
               \frac{n}{\ln B}\,
                  \omega\left(\frac{\ln n}{\ln B}\right).}            \tag{2}
~~~

Here $\omega$ is Buchstab's function, given by $u\omega(u)=1$ on $[1,2]$ and $(u\omega(u))'=\omega(u-1)$ for $u>2$. The same $\lambda(s)$ works at every scale. In particular for $B=\lfloor n^a\rfloor$ the coefficient of $n/\ln n$ is

~~~math
 \begin{cases}
    \lambda(s), & 1/2\le a<1,
    \\ (1+\ln(1/a-1))\lambda(s), & 1/3\le a\le1/2 .
 \end{cases}
~~~

**Second theorem.** Keep conditions 1 and 2, but replace (1) by injectivity of the map

~~~math
             \{0,\ldots,B\}^k\longrightarrow\mathbb F_p^\times,
               \qquad (c_i)\longmapsto\prod_i x_i^{c_i}.
~~~

Let $`I_{n,B}(s)`$ denote the resulting count with the same convention over primes. For $B=o(n)$ and $B\ln B/\ln n\to\infty$,

~~~math
        \boxed{\displaystyle I_{n,B}(s)
                        =(\lambda(s)+o(1))\,\frac n{\ln n}.}         \tag{3}
~~~

The same answer holds on imposing the [simultaneous binary growth and prefix tests](slow-generators-with-fast-products-throughout-a-multiplicative-box.md#a-rank-test-on-a-single-prime-cycle) on **every** mixed product with $`|c_i|\le B`$. Thus the two counts agree to leading order at the square root. At $B=\lfloor n^{1/3}\rfloor$ the coefficient for pairs is larger by a factor $1+\ln 2$ if $\lambda(s)>0$. There is no prescribed base, prime root degree or initial row collision.

For **fixed** $B\ge1$ the pair count $`R_{n,B}(s)`$ is $`O_s(n)`$, and is $`\gg_{s,B}n`$ whenever $\lambda(s)>0$. In particular, to prove uniform exponential growth it suffices to show $`R_{n,1}(s)=o(n)`$ at one small fixed $s>0$. At $B=1$ only the orders of the product and quotient of each pair need to be tested in (1).

The [three and four index counts](three-and-four-multipliers-at-the-cube-root-cutoff.md#the-change-between-three-and-four-tests) locate the transition at $B=\lfloor n^{1/3}\rfloor$. For smaller $B$, the [logarithmic range](counting-slow-multipliers-at-logarithmic-exponent-bounds.md#a-criterion-with-just-three-exponent-choices) gives the extra factor for the injectivity and mixed product counts.

## The constant and the open question

A line consists of all nontorsion algebraic units equivalent under $\alpha\sim\beta$ when $\alpha^u=\beta^v$ for some nonzero integers $u,v$. Use the same log count $`S_m`$ in characteristic zero. For $`0<\theta\le1`$ and $m=\lfloor1/\theta\rfloor$ set

~~~math
 \begin{aligned}
    D_\beta(\theta)&=((m+1)\theta-1)S_m(\beta)
                         +(1-m\theta)S_{m+1}(\beta),
    \\ E_\beta(s)&=\{\theta\in(0,1]:D_\beta(\theta)\le s\},
    \\ \lambda(s)&=\sup_{\text{lines }L}
                   \left|\bigcup_{\beta\in L}E_\beta(s)\right|.
 \end{aligned}                                                       \tag{4a}
~~~

The bars denote length. By the [single-unit bound (5)](the-exact-rank-at-a-common-base-for-slow-binary-generators.md#controlling-the-right-side) every admissible pair satisfies

~~~math
        H(\beta)+0.38\theta\deg\beta\le s,\qquad H(\beta)=\ln M(\beta).
                                                                         \tag{4}
~~~

In particular for $\theta\ge\epsilon>0$ there are only finitely many possible units and each set is a finite union of intervals and points. Discarding smaller $\theta$ costs at most $\epsilon$ in (4a). A positive supremum is attained since any line contributing more than half the supremum must meet one fixed finite list.

Let $`\kappa(s)=\max_\beta|E_\beta(s)|`$. The [estimate for the largest admissible parameter](the-decrease-of-the-inverse-rank-at-adjacent-scales.md#a-bound-for-two-consecutive-decreases) gives

~~~math
        \kappa(s)\le\lambda(s)\le\sup_{\beta,\,\theta\in E_\beta(s)}\theta
                         \le(1+o(1))\kappa(s)
                             \quad(s\downarrow0),                    \tag{5}
~~~

with zero for empty sets. Also $\lambda(s)>0$ precisely when some nontorsion unit has $`H<s`$, by (4) and the [embedding bound](the-exact-rank-at-a-common-base-for-slow-binary-generators.md#controlling-the-right-side). Thus $\lambda$ decays faster than every power of $s$, and vanishing at any positive level remains open.

## One line at a prime

We first exclude $X^{o(1)}$ primes. All applications below use one fixed place on the algebraic numbers above each remaining prime $p$. By the [two-stride lift (1)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients) each $`x_i`$ is the reduction of a nontorsion unit $`z_i`$ satisfying

~~~math
           H(z_i)\le s,\qquad \deg z_i\le n/4 .
~~~

Indeed the measure bound holds for the entire polynomial there and the degree bound follows for small $s$. We can choose the conjugates independently at our one place since a monic polynomial reduces as a product of its linear factors.

The [polynomial count (1)](../2026-12-20/a-linear-height-bound-for-the-logarithm-of-the-polynomial-count.md) bounds the number of possible $`z_i`$, including conjugates, by $\exp(O(n/\ln n))$. For any two candidates $z,w$ and any exponents as in condition 2, a nonzero $z^u-w^v$ has nonzero integer norm from $\mathbb Q(z,w)$ with log modulus at most $n^2(\ln2+2n^8)$. This follows by bounding every conjugate of each unit and its inverse by $e$. Exclude all prime divisors of all these nonzero norms. The asserted exception count follows. Thus the power equations on **all edges** hold at the chosen lifts. Connectedness puts the entire list on one line.

### The integers attached to the list

For each $`z_i`$, consider the conjugates differing from it by a root of unity. Let $`f_i`$ count them, including $`z_i`$ itself. Their product $`b_i`$ has degree $`d=\deg(z_i)/f_i`$ and $`H(b_i)=H(z_i)`$ by [reduction of the degree](../2026-12-22/no-short-relations-between-distinct-lines-of-small-measure.md#passing-to-the-reduced-degree). In fact $`K=\mathbb Q(b_i)`$ is the same field for every $i$. An automorphism of the algebraic numbers fixes $`b_i`$ precisely when it preserves the class of $`z_i`$ modulo roots of unity. The latter stabilizer is the same for every nonzero rational multiple of this class. It contains every automorphism fixing $`z_i`$, so $`K\subseteq\mathbb Q(z_i)`$.

In the units of $K$ modulo torsion the intersection of the line with the unit lattice is cyclic. Take a generator represented by $\alpha$. It generates $K$ by the same stabilizer argument, and we have

~~~math
      z_i^{f_i}=\zeta_i\alpha^{u_i},\qquad
      u_i\in\mathbb Z\setminus\{0\},\qquad
      |u_i|H(\alpha)=H(z_i),\qquad
      \zeta_i\in\mathbb Q(z_i)\text{ a root of unity}.                \tag{6}
~~~

We will use bounds depending only on $d$, even when $n$ is arbitrarily large. Let $A=\mathbb Q^{\rm ab}$ and define

~~~math
             t_i=[A(z_i):AK],\qquad \delta_i=z_i^{t_i}.
~~~

The extension is Galois since $`z_i`$ is a radical over $AK$ by (6) and $A$ contains all roots of unity. Its automorphisms act by the full group of $`t_i`$-th roots of unity. Thus $`\delta_i\in AK`$ and $`K\subseteq\mathbb Q(\delta_i)`$ by the stabilizer characterization. Moreover $`[\mathbb Q(z_i):\mathbb Q(\delta_i)]=t_i`$ by the rotations and the equation defining $`\delta_i`$. Consequently $`t_i\mid f_i`$ and $`H(\delta_i)=H(z_i)`$.

Write $`k_i=[\mathbb Q(z_i)\cap A:\mathbb Q]`$. Since $`[A(z_i):A]=t_i[AK:A]`$ and $`[A(\delta_i):A]=[AK:A]`$, the compositum formula gives

~~~math
      k_i=[\mathbb Q(\delta_i)\cap A:\mathbb Q]
               =\frac{d}{[AK:A]}\,\frac{f_i}{t_i}.
~~~

The [relative height estimate (1)](../2026-12-19/abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate) applied to $`\delta_i`$ gives $`k_i\ll\ln^3(2d)`$, since its degree over $A$ is at most $d$ and $`H(\delta_i)\le1`$. Indeed $`h(\delta_i)\gg 1/([AK:A]\ln^3(2d))`$. Applying the same estimate to $\alpha$ and using $`\varphi(\mathop{\rm ord}\zeta_i)\le k_i`$ and $l\le2\varphi(l)^2$ yields, for an absolute $C$,

~~~math
          |u_i|,\quad \mathop{\rm ord}\zeta_i,\quad f_i/t_i
                          \ \le\ W=C\ln^6(2d).                       \tag{7}
~~~

## Why small prime factors disappear

For any $B\ge1$ there is a crude bound for the size of the list,

~~~math
                       k\ll \frac n d W^3 .                         \tag{8}
~~~

Indeed two identical triples $`(f_i,u_i,\zeta_i)`$ imply $`(x_i/x_j)^{f_i}=1`$ with $`f_i\le n/4`$. There are at most $n/(4d)$ choices of $`f_i`$, at most $2W$ choices of $`u_i`$ and at most $O(W^2)$ roots of unity of order at most $W$. This proves the upper bound for fixed $B$ as well.

Suppose now $B\to\infty$. If $d>(\ln B)^2$, (8) is $o(n/\ln B)$ uniformly. Otherwise $W\ll(1+\ln\ln B)^6$. There is a much stronger restriction. For any positive integer $g$ there is at most one index of the form

~~~math
                    f_i=g a_i,\qquad 1\le a_i\le B/W^3.              \tag{9}
~~~

In fact for two such indices set $`w=(\mathop{\rm ord}\zeta_i)(\mathop{\rm ord}\zeta_j)`$. By (6),

~~~math
              (x_i^{a_i u_j w}/x_j^{a_j u_i w})^g=1 .
~~~

The exponents have absolute value at most $B$ and $g\le n/4$, contradicting even the weaker order test. In particular the $`f_i`$ are distinct.

Set $L=(\ln B)^2$ and $y=B/(\ln B)^4$. If $`f_i`$ has any divisor in $[L,B/W^3]$, choose one and use it as $`a_i`$ in (9). There are at most $n/L=o(n/\ln B)$ such indices, since the quotients $g$ are distinct. For each remaining index write

~~~math
         f_i=h_i r_i,\qquad h_i\lt L,\qquad
                  \text{all prime factors of }r_i\text{ exceed }y .   \tag{10}
~~~

Indeed multiply the prime factors at most $y$ with multiplicity. If their product reaches $L$, the first product doing so is at most $Ly\le B/W^3$ eventually. The values $`r_i`$ in (10) are all distinct by (9). Since $y>W$, (7) implies $`r_i\mid t_i`$. Thus **every retained integer $`r_i`$ gives an actual field degree**,

~~~math
       \beta_i=z_i^{r_i},\qquad
       [\mathbb Q(z_i):\mathbb Q(\beta_i)]=r_i,\qquad
                S_n(z_i)=nD_{\beta_i}(r_i/n).                        \tag{11}
~~~

The degree follows from the subgroup of rotations of order $`r_i`$. For the last equality use the independent basis $`1,z_i,\ldots,z_i^{r_i-1}`$ and group positions modulo $`r_i`$. The $`r_i`$ row lengths are $m$ or $m+1$ with respective multiplicities $`(m+1)r_i-n`$ and $`n-mr_i`$, where $`m=\lfloor n/r_i\rfloor`$.

## The upper count

We can exclude another $\exp(ns+o(n))$ primes so that every candidate $z$ reducing to a slow multiplier satisfies $`S_n(z)\le n(s+\xi)`$ for any fixed $\xi>0$. To see this, choose one word for each of the $`N=\exp(S_n(z))`$ distinct readings at $z$. The nonzero difference of two chosen readings has integer norm of log modulus at most $nH(z)+(\deg z)\ln n$. Thus at most $O(\ln n)$ primes in the interval can identify this pair. Average over two independent uniform representatives, counting only distinct pairs. The sum over primes of the collision probabilities is $O(\ln n)$. If $N>e^{n(s+\xi)}$ and the reduction has at most $e^{ns}$ readings, the collision probability there is at least $e^{-ns}-1/N\ge e^{-ns}/2$ by Cauchy–Schwarz. Sum over the $\exp(o(n))$ possible lifts. All exclusions together cost $o(X/n^2)$ primes.

For the integer count put $U=\ln n/\ln B$ and $Q=n\omega(U)/\ln B$. For $z=B$ or $z=y$ and any fixed interval $I\subseteq[0,1]$ the number of integers $r\in[1,n]$ with $r/n\in I$ and all prime factors greater than $z$ is

~~~math
                              (|I|+o(1))Q .                          \tag{12}
~~~

Indeed at each fixed positive endpoint $c$ use [Fan, equations (1.1) and (1.3)](https://arxiv.org/pdf/2306.03347#page=2) for $z\le\sqrt{cn}$. Above that threshold only one and primes are counted, so the prime number theorem gives the same formula since $z=o(n)$. Here $\ln z\sim\ln B$. For bounded $U$ use continuity of $\omega$ on $[1,\infty)$, and for $U\to\infty$ use $\omega(U)\to e^{-\gamma}$ with Euler's constant $\gamma$. This also shows $Q\asymp n/\ln B$.

Fix $\epsilon>0$ and first take $`r_i\ge\epsilon n`$. Within our list all $`\beta_i`$ lie on one line. By (11) and the prime exclusions, $`D_{\beta_i}(r_i/n)\le s+\xi`$. For $`0<\xi\le s`$ every $`\beta_i`$ here belongs to the same finite collection determined by (4) with $2s$ and $\epsilon$. Apply (12) to the finite union of sublevel intervals and points for each possible line in this collection. For the remaining $`r_i<\epsilon n`$ use (12) with interval $[0,\epsilon]$. Equations (8)–(10) then give

~~~math
    \limsup_{n\to\infty}\frac{R_{n,B}(s)}{Q}
       \le \epsilon+
          \max_L \left|[\epsilon,1]\cap
                       \bigcup_{\beta\in L} E_\beta(s+\xi)\right| .
~~~

Include zero when the collection is empty. First let $\xi\downarrow0$ using continuity from above on this fixed finite collection, then let $\epsilon\downarrow0$. This proves the upper bound. In fact it holds outside $o(X/n^2)$ primes at each fixed positive tolerance.

## Realizing the lower count

Fix a line and $\epsilon>0$. On $[\epsilon,1]$ take the finite list of units $\beta$ on it that contribute to (4a). Assume this list is nonempty. For every integer $r$ counted by (12) with $z=B$ and $r/n$ in the union of their sublevel sets on this interval, select one such $`\beta_r`$. We can discard nonsquarefree $r$ at cost at most $`n\sum_{l>B}l^{-2}=O(n/B)=o(Q)`$.

In the fixed number field generated by the finite list take a simultaneous reduction to $`\mathbb F_p`$. This is possible at $\gg X/n$ primes by the [degree-one prime argument](slow-generators-with-fast-products-throughout-a-multiplicative-box.md#choosing-the-generators) for a fixed field. We omit every $r$ with $\gcd(r,p-1)>1$. By [Brun–Titchmarsh, in the form of Lemma 2.6 here](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.1024.pdf#page=6), the total omissions over the bit interval are at most

~~~math
          \sum_{\substack{B\lt l\le n\\l\ {\rm prime}}}
                   \frac n l\frac{C X}{(l-1)\ln X}
                       \ll X/B=o((X/n)Q).
~~~

Thus at $\gg X/n$ primes the omissions are $o(Q)$. For every remaining $r$ take the unique $`x_r`$ with $`x_r^r=\bar\beta_r`$. Grouping the binary positions gives $`S_n(x_r)\le nD_{\beta_r}(r/n)\le ns`$ by reduction, even at the endpoint of a sublevel set. The graph in condition 2 is complete, since for any two units in the fixed list some bounded nonzero powers agree. We may ensure every $`\bar\beta_r`$ has order at least $n$ by excluding the prime divisors of the norms of $\beta^j-1$ for $`1\le j<n`$, at polynomial cost.

Take distinct retained $r,t$. Each has a prime divisor missing from the other, since they are squarefree, their ratio lies in $[\epsilon,1/\epsilon]$ and every prime divisor exceeds $B\to\infty$. If (1) fails, then for some $`1\le h<n`$ we have

~~~math
                  \bar\beta_r^{aht}=\bar\beta_t^{bhr}.
~~~

The corresponding units in characteristic zero are distinct. Indeed write their classes modulo torsion as fixed nonzero integer multiples of one class, using the finitely generated group of the fixed list. Cancel $h$ in that rational line. A prime dividing $r$ but not $t$ cannot divide $a$ or the fixed nonzero multiplier of the class of $`\beta_r`$, for large $n$. This contradicts equality. Once more exclude prime divisors of nonzero norms. There are polynomially many tests and the logarithms of the norms are polynomial in $n$, so $\gg X/n$ primes remain.

We obtain the lower bound from (12), then send $\epsilon$ to zero and maximize. For fixed $`B_0`$ the asserted linear lower bound follows by monotonicity. If $`R_{n,B_0}(s)/n\to0`$ on a subsequence, take $B\to\infty$ so slowly there that $`(\ln B)R_{n,B_0}(s)/n\to0`$, with $B\le\sqrt n$. This contradicts (2) when $\lambda(s)>0$.

## The square root and all mixed products

We prove (3) starting with the weakest requirement, injectivity on the box. We still have (6)–(7) from connectedness. For any subset of $k'$ indices, take $M$ divisible by all $`f_i\mathop{\rm ord}\zeta_i`$ there. Each product $P$ from their box in characteristic zero satisfies

~~~math
     P^M=\alpha^j,\qquad
        j=\sum_i c_i u_i M/f_i,\qquad |j|\le k' B W M .
~~~

At most $M$ products give the same $j$. Injectivity after reduction implies injectivity before reduction, so

~~~math
          (B+1)^{k'}\le M(1+2k' B W M),\qquad
          k'\ln(B+1)\le 2\ln M+O(\ln n).                              \tag{13}
~~~

Here $k'\le n$ by counting in the prime field.

Set $`C_0\ge1`$ so large that $`W^3/d\le C_0`$ for every $d$, and set $`L=\min(B/C_0,n^{1/4})`$. Then $L\ln B/\ln n\to\infty$. First take all indices for which every prime factor of $`f_i`$ is at most $n/L$. In (13) use for $M$ the product of $\mathop{\rm lcm}(1,\ldots,\lfloor W\rfloor)$ with the least common multiple of all prime powers at most $n$ whose base prime is at most $n/L$. The prime number theorem and the bound $\sqrt n\ln n$ for the log contribution beyond first powers give

~~~math
               \ln M\ll W+n/L+\sqrt n\ln n\ll n/L .
~~~

These indices contribute $o(n/\ln n)$.

Every other $`f_i`$ has a unique prime factor $q>n/L\ge n^{3/4}$. Write $`f_i=q a_i`$ with $`a_i\le L/d`$. If $q\nmid p-1$ there is at most one index for this $q$. Indeed two such indices give the relation from (9) with $g=q$ and exponents bounded by $LW^3/d\le B$. Since raising to $q$ is injective modulo $p$, the relation contradicts box injectivity by separating positive and negative exponents.

Except at $o(X/n^2)$ primes there are fewer than $\lceil n^{1/4}\rceil$ primes $q\in(n/L,n]$ dividing $p-1$. Indeed for $j=\lceil n^{1/4}\rceil$ the number of such exceptional $p$ is at most

~~~math
            \frac X{j!}\left(\sum_{n^{3/4}\lt q\le n,\ q\ {\rm prime}}
                                       \frac1q\right)^j=o(X/n^2)
~~~

by counting multiples and even the bound $O(\ln n)$ for the sum. For each of those $q$ use (13) with $M$ equal to $q$ times the two least common multiples up to $\lfloor L\rfloor$ and $\lfloor W\rfloor$ respectively. This costs $O(L+W+\ln n)$ indices per prime, hence $o(n/\ln n)$ in total.

Now $`q\mid t_i`$ by (7). Discard $`q<\epsilon n`$ at cost at most $(\epsilon+o(1))n/\ln n$. For $q\ge\epsilon n$ use (11) with $q$ in place of $`r_i`$, then the upper count with the prime number theorem in place of (12). After letting $\xi$ and $\epsilon$ decrease to zero this gives the desired upper bound in (3).

### A lower bound with every mixed product tested

For every integer vector with $`|c_i|\le B`$ and at least two nonzero entries require

~~~math
           S_n\left(\prod_i x_i^{c_i}\right)\ge(\ln2-s)n
~~~

and binary injectivity through width $\lfloor n(\ln2-s)/\ln3\rfloor$ there. These conditions imply box injectivity. A coincidence on one coordinate contradicts the order, and a coincidence on at least two contradicts the displayed bound since $`S_n(1)=\ln(n+1)`$.

Repeat the construction of the lower count using just primes $r\ge\epsilon n$ with $r/n$ in the given union of sublevel sets. By the prime number theorem their count is the length of this union on $[\epsilon,1]$ times $n/\ln n$ up to $o(n/\ln n)$. These primes exceed $B$ eventually. The omissions for $r\mid p-1$ cost $o(n/\ln n)$ at $\gg X/n$ primes by the same Brun–Titchmarsh estimate with lower endpoint $\epsilon n$. By (4) and the divergence of the least possible degree as $s\downarrow0$, every admissible $r$ is at most $sn/100$ for sufficiently small $s$. Work in the fixed field $F$ of the lower construction. For any coefficient vector supported at two or more primes before omissions, with zeros available at omitted primes, set

~~~math
            v=\prod_{c_r\ne0}r,\qquad
            \rho=\prod_{c_r\ne0}\beta_r^{c_r v/r}\in F .
~~~

For each $r\mid v$ the unit $\rho$ is not an $r$-th power in $F$. All terms except the $r$-term are $r$-th powers, and $`c_r v/r`$ is prime to $r$. None of the fixed nontorsion units is an $r$-th power in $F$ for sufficiently large $r$, by the unit lattice. If $w^v=\rho$, taking the norm down to $F$ shows $r\mid[F(w):F]$ for every such $r$, hence $[F(w):F]=v$. This also applies after conjugation. Each root of the monic integral polynomial

~~~math
               P(Z)=\prod_{\sigma:F\hookrightarrow\mathbb C}
                                 (Z^v-\sigma\rho)
~~~

has degree at least $v\ge\epsilon^2 n^2>n$, while every corresponding mixed product is a root modulo $p$.

The prime number theorem gives $\ln v\le(s/100+o(1))n$ and bounds the logarithm of the number of coefficient vectors by $(s/100+o(1))n$. Since $`h(\rho)\ll_F n^2 v`$ with a constant allowed to depend on the finite list, the resultant with a nonzero signed word of width at most $n$ is nonzero of log modulus $`O_F(n^3 v)`$. Thus each word vanishes at any of these products at at most $e^{sn/20}$ primes eventually.

Exclude all such primes for words of the prescribed prefix width, costing at most $X e^{-19sn/20}$. For two independent uniform binary words of length $n$, the probability of distinct words agreeing at any mixed product, summed over primes, is at most $e^{sn/20}$ by the same calculation. Outside $X e^{-9sn/20}$ more primes this probability is at most $e^{sn/2}/X$. Including identical words, Cauchy–Schwarz gives log support at least $n\ln2-\ln(1+e^{sn/2})\ge n(\ln2-s)$ at every mixed product. All exclusions are negligible compared with $X/n$. This proves the same lower bound with both additional requirements.
