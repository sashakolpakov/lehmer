# The proportion of frequencies covered by ordinary subset sums

The decay of a finite count detects two integers. The power of the bit length counts conjugates off the unit circle. A smaller term in the exponent gives the degree. The key lower bound counts **distinct frequencies**, controlling the overlaps directly in the prime cycle.

## The experiment

Fix an integer $L\ge68$. At an odd $n$-bit prime $p$, put

~~~math
             m=Ln,\qquad a_n=\lceil\log_2 n\rceil,\qquad
             Q=Q_n=2^{6+\lceil a_n^{2/3}\rceil},\qquad
             r=1/(mQ).
~~~

For each $x$ of order at least $m$ form the ordinary subset sums and the aligned frequencies

~~~math
 \begin{aligned}
       A &= \left\{\sum_{i=0}^{m-1} c_i x^i:c_i\in\{0,1\}\right\},
       \\ B &= \{y\in\mathbb F_p:\ \|yx^i/p\|\le r
                              \text{ for every }0\le i\lt m\}.
 \end{aligned}
~~~

Here the norm signs denote distance to the nearest integer. Let $C(p,x)$ be the fraction of nonzero $\xi$ such that $\xi b\in B$ for some nonzero $b\in A$. Equivalently,

~~~math
      C(p,x)=\frac1{p-1}
             \left|\left\{\frac yb: y\in B\setminus\{0\},
                                    \ b\in A\setminus\{0\}\right\}\right|.
~~~

Let $`C_L(n)`$ be the maximum over these $p,x$, taking zero for an empty maximum.

Use the collection $`\mathcal P_L`$ of monic irreducible polynomials over the integers defining nontorsion algebraic units of log Mahler measure $`H<(\ln2)/L`$. At $P$ in this collection put

~~~math
          d=\deg P,\quad \nu=\#\{z:P(z)=0,\ |z|=1\},\quad h=d-\nu .
~~~

**Theorem.** If $`\mathcal P_L`$ is empty then $`C_L(n)=0`$ for all $n\ge2$. Otherwise minimize the pair $(h,d)$ lexicographically over $`\mathcal P_L`$, obtaining $`(h_0,d_0)`$. Then

~~~math
                  \boxed{\displaystyle
             C_L(n)\asymp_L n^{-h_0} Q_n^{-d_0}.}                       \tag{1}
~~~

At **every** reduction of any fixed $`P\in\mathcal P_L`$, for all sufficiently large $n$,

~~~math
                       C(p,x)\asymp_{P,L} n^{-h} Q_n^{-d}.             \tag{2}
~~~

There is also an exact finite test for each pair of integers $1\le u\le v$. Repeat the experiment with $Q=64n$ and $Q=64n^2$, writing $`C_1,C_2`$ for the two fractions at the same input. At every sufficiently large bit length the eligible inputs satisfying

~~~math
   \boxed{\displaystyle
        n^{-u-jv-1/2}\le C_j(p,x)\le n^{-u-jv+1/2}
                        \quad(j=1,2)}                                \tag{3}
~~~

are exactly the roots modulo $p$ of members of $`\mathcal P_L`$ with $h=u,\ d=v$. The mean number of passing multipliers per prime of that bit length tends to the number of these polynomials. This integer is computable for each fixed pair.

The [generating function consequences](the-first-unbounded-derivative-of-the-frequency-series.md#the-two-integers) include a criterion for uniform exponential growth. The coverage bounds below also apply to the two choices of $Q$ in (3).

## One aligned frequency gives a degree bound

Assume $C=C(p,x)>0$. Put $J=\lfloor Q/8\rfloor$ and $a=\lfloor(J+1)/2\rfloor$. Write $`S_j`$ for the binary sums through position $j-1$. Every $y\in B$ has

~~~math
                \|yv/p\|\le Jmr\le1/8\qquad (v\in JA).
~~~

Here $JA$ is the sum of $J$ copies of $A$. The average character on $JA$ has real part at least $1/\sqrt2$ at every such $y$. Orthogonality gives $`|B||JA|\le2p`$. A nonzero $y$ also gives $`|JA|<p`$.

We use the [box lifting argument (4)–(5)](../2026-12-20/an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#lifting-all-relations-in-a-box) with this $J$. Here the character is already given. More directly, the signed sum of the centered phases on any relation of length at most $m$ and height at most $J$ is an integer of absolute value at most $`mJr<1`$. Thus the real phases annihilate the relation span. Every integral vector in the span is a modular relation by reduction modulo one.

For clarity, at width $j$ let $`k_j`$ be the codimension of that rational span. The quotient of the integer lattice by its intersection with the span is free of rank $`k_j`$. Adding representatives modulo $a$ in this quotient to $a$ times the binary readings gives $`a^{k_j}|S_j|`$ distinct readings in $JA$. The representatives use digits $0,\ldots,a-1$, so all digits after addition are at most $J$. The last equal pair of codimensions in the linked argument gives $w,D$ with $`m-w\le D=k_w`$ and a monic irreducible unit polynomial $P$ vanishing at $x$ with

~~~math
         P\in\mathcal P_L,\qquad d\le D,\qquad
         mH<\ln p,\qquad |JA|\ge a^D|S_w| .
~~~

Indeed $`1\le k_j<n/\log_2 a`$ throughout, so the last-pair proof applies. Its measure cutoff uses only $a\ge4$, $`|JA|<p`$, the displayed bound at $w$, and the order and length hypotheses here.

Since $`|A|\le2^D|S_w|`$, counting pairs before removing coincidences gives

~~~math
               C\le\frac{|A||B|}{p-1}\le 3(2/a)^D .                 \tag{4}
~~~

In particular $C\ge n^{-K}$ for a fixed $K$ forces $`d=O_K((\ln n)^{1/3})`$ for $`Q_n`$ and $`d=O_K(1)`$ for the two tests in (3).

## A bound uniform in the lifted degree

Write $\beta$ for a root of $P$ and $O=\mathbb Z[\beta]$ for the order it generates. Use the real embedding space with a plane for each complex pair. Count both embeddings of a pair in all products. Let $N$ be the field norm. For each conjugate $z$ set

~~~math
 \begin{aligned}
       U_z&=\begin{cases}m,& |z|=1,
                           \\ \max(1,|z|^m),& |z|\ne1,\end{cases}
       & S&=\prod_z U_z=m^\nu e^{mH},
       \\ R_z&=r\min(1,|z|^{-m}),
       & V&=\prod_z R_z=r^d e^{-mH}.
 \end{aligned}
~~~

For an embedding box of radii $`T_z`$ equal in each complex pair, a set whose distinct differences have absolute norm at least $\eta>0$ has size at most

~~~math
                 4^d\left(1+\prod_z T_z/\eta\right).                 \tag{5}
~~~

Divide by the radii. The separation in maximum modulus is then at least $`(\eta/\prod_z T_z)^{1/d}`$. Pack disjoint balls of half that radius in the enlarged unit box.

Binary readings in $O$ lie in the box with radii $`U_z`$ multiplied off the circle by at most $`6/|1-|z|^2|`$, by geometric summation and $`1/2<|z|<2`$. The product of these losses is $\exp(O(d^2))$. Indeed

~~~math
                    \prod_{z,z'} (T-zz')\in\mathbb Z[T].
~~~

Remove all factors $T-1$ and evaluate at one. The resulting integer has modulus at least one. The selected factors with $z'=\overline z$ and $`|z|\ne1`$ therefore have product of moduli at least $5^{-d^2}$, since each other factor has modulus at most five. Applying (5) with $\eta=1$ gives

~~~math
                         |A|\le e^{O(d^2)} S .                       \tag{6}
~~~

### The numerator lattice

Use the linear form $\lambda$ taking the coefficient of $\beta^{d-1}$ in the monomial basis. The pairing $\lambda(uv)$ on $O$ is unimodular, since the matrix has ones on the reverse diagonal and zeros before it. On the real embedding space interpolation gives

~~~math
                   \lambda(u)=\sum_z\frac{u_z}{P'(z)} .
~~~

Write $\bar b$ for the image of $b\in O$ under $\beta\mapsto x$. Define $\Lambda$ by requiring that $w$ in the real embedding space has, for some $`y\in\mathbb F_p`$,

~~~math
                  \lambda(wb)\equiv y\bar b/p\pmod1
                                       \quad\text{for every }b\in O .
~~~

Unimodularity gives one coset of $O$ for each $y$. Thus $O\subset\Lambda\subset p^{-1}O$ with $[\Lambda:O]=p$. The map $\pi(w)=y$ satisfies $\pi(bw)=\bar b\pi(w)$, so $\Lambda$ is stable under $O$. Every nonzero $w\in\Lambda$ has

~~~math
                          p|Nw|=[\Lambda:wO]\ge1.                    \tag{7}
~~~

Assume now $`d=O_K((\ln n)^{1/3})`$. For $y\in B$ take the centered phases of $yx^i/p$ for $`0\le i<m`$. They satisfy the real recurrence of $P$ because its residuals are integers of magnitude at most $`r\|P\|_1\le r2^d e^H<1`$ for sufficiently large $n$. The first $d$ values give the unique $w\in\Lambda$ with these initial values of $\lambda(w\beta^i)$, and the recurrence gives all remaining values.

For each $z$ apply $\lambda$ to $w$ times $P(T)/(T-z)$ evaluated at $\beta$, extending the functional by complex linearity. This gives exactly $`w_z`$ by interpolation. The sum of absolute coefficients is at most $2^d e^H$. Starting at position $m-d$ gives the same bound on $`w_z z^{m-d}`$. Since $`|z|\le2`$,

~~~math
                        |w_z|\le 2^{2d}e^H R_z .
~~~

By (5) and (7), $`|B|\le e^{O(d^2)}(1+pV)`$. If $B$ contains a nonzero frequency then the product of the radii must already be at least $1/p$. We may therefore omit the additive one at the cost of changing the absolute constant in the exponent. With (6) this gives

~~~math
         \boxed{\displaystyle
           C(p,x)\le e^{O(d^2)} S V
                  = e^{O(d^2)} m^{-h} Q^{-d}.}                        \tag{8}
~~~

## A matching lower bound at every fixed polynomial

Fix $`P\in\mathcal P_L`$ and a reduction at an $n$-bit prime. The strict inequality $`LH<\ln2`$ implies

~~~math
        S=o(p),\qquad pV\ge e^{c_P n},\qquad
                       SV=m^{-h} Q^{-d}\longrightarrow0              \tag{9}
~~~

for large $n$, with $`c_P>0`$ depending also on fixed $L$. The order is at least $m$ since the nonzero norms of $\beta^i-1$ for $1\le i\le m$ are bounded by $`2^d e^{mH}<p`$. The same reasoning with the bound $m^d e^{mH}$ gives injectivity of reduction on the binary readings.

In the remaining estimates constants may depend on $P,L$. The [binary count (6)](../2026-12-20/an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#uniform-binary-counts-at-the-measure-cutoff) gives $\gg S$ distinct binary readings $b$ in $O$. They satisfy $`|b_z|\ll U_z`$ at every embedding. We can keep $\gg S$ of them with

~~~math
                          |b_z|\asymp U_z\quad\text{for all }z .      \tag{10}
~~~

Indeed the number with any one modulus below $`\delta U_z`$ is $O(1+\delta S)$ by (5). Choose a sufficiently small fixed $\delta$. Call the retained set $E$.

Take the box $W$ of radii $`\kappa R_z`$ with $\kappa>0$ small enough that $`|\lambda(w\beta^i)|\le r`$ throughout for $`0\le i<m`$. This is possible by interpolation. Every $w\in W\cap\Lambda$ has $\pi(w)\in B$, and the only one with $\pi(w)=0$ is zero by the integer norm on $O$. We show that

~~~math
       \#\{(b,w)\in E\times(W\cap\Lambda):\ bO+(pw)O=O,\ w\ne0\}
                           \gg S pV .                               \tag{11}
~~~

### Counting coprime pairs in the order

Fix a large integer $T$ independently of $n$, and let $D$ be the product of the rational primes up to $T$. For $p>T$ impose $pw\equiv1\bmod DO$. This is one coset of $D\Lambda$, since $w\mapsto pw\bmod DO$ maps $\Lambda$ onto $O/DO$ already on $O$, and $[\Lambda:D\Lambda]=D^d$.

This coset contributes $\gg pV/D^d$ points in $W$, with the implied constant independent of $T$ once $n$ is sufficiently large in terms of $T$. Here are details to handle arbitrarily unequal radii. Divide each coordinate by $`\kappa R_z`$. The transformed lattice has covolume comparable to $1/(pV)$. A volume pigeonhole argument in a box of volume twice this covolume gives a nonzero vector of length $O((pV)^{-1/d})$, by subtracting points congruent modulo the lattice. Before rescaling this vector is a nonzero field element. Its multiples by $1,\beta,\ldots,\beta^{d-1}$ remain in the lattice and are independent. In scaled coordinates they have the same length bound up to a fixed factor. Taking $D$ times these vectors, round any coset representative in the resulting real basis to find a point of the coset within distance $O(D(pV)^{-1/d})$ of zero. Independent integer steps of size up to $c(pV)^{1/d}/D$ along these basis vectors stay in the unit box for sufficiently small fixed $c>0$. This proves the count.

Failure of coprimality gives a maximal ideal $\mathfrak q$ containing $b,pw$ above a prime $\ell>T$. It cannot be above $p$, since $`0<|Nb|\ll S=o(p)`$. Write $`f=|O/\mathfrak q|`$, so $f\ge\ell$. There are at most $d$ maximal ideals above each prime by factoring $P\bmod\ell$. These facts need no maximality assumption on the order $O$.

For each $\mathfrak q$ the number of $b\in E\cap\mathfrak q$ is $O(S/f)$ by (5), since norms of nonzero elements of $\mathfrak q$ are divisible by $f$, and a nonempty count implies $f\ll S$. For $w$ in the specified coset with $pw\in\mathfrak q$, differences have the form $Du$ with $u\in\Lambda$ and $pu\in\mathfrak q$. The kernel of $\Lambda\to O/\mathfrak q$ given by $u\mapsto pu$ has index $f$ and contains $uO$ for every such $u$. Thus (7) gives $`|N(Du)|\ge D^d f/p`$ for nonzero differences. The number of possible $w$ is

~~~math
                              O(1+pV/(D^d f)).
~~~

Sum the constant term over ideals containing each $b$ separately. There are $O(\ln(2S))$ choices per $b$ by prime divisibility of $`|Nb|`$. For the other term use the estimate for $E\cap\mathfrak q$. The total number removed is at most

~~~math
           O\left(S\ln(2S)+\frac{SpV}{D^d}
                          \sum_{\ell>T}\frac{d}{\ell^2}\right).
~~~

All implied constants are independent of $T$. Choose $T$ first and then use (9). This proves (11).

### Removing coincidences in the prime cycle

Send each retained pair to $\pi(w)/\bar b$. Equal images imply $b'w-bw'\in O$. In each embedding the modulus is $`O(U_z R_z)`$, so the absolute norm is $`O(SV)<1`$. Hence $b'w=bw'$ in the field. Multiplying by $p$ and using the two coprimality conditions gives $b\mid b'$ and $b'\mid b$ in $O$ by Bézout. The quotient is a unit bounded in every embedding by (10). There are only finitely many such units. Once the quotient is fixed, $w'$ is determined as well.

Thus the fibers have bounded size. We obtain $\gg SpV$ distinct nonzero frequencies, proving the lower bound in (2). The upper bound follows from (8). This argument avoids any comparison of two entire words with a Haar orbit of length $2m$, which would consume twice the available measure budget.

## Taking the maximum and reading the prime mean

If the collection is empty, (4) and its lift exclude every nonzero value. Otherwise fix a polynomial realizing $`(h_0,d_0)`$. The [mean root count](../2026-12-20/an-exact-finite-list-for-adding-positions-instead-of-repeating-the-set.md#equality-with-the-list) over primes of each bit length tends to one. Therefore (2) supplies the lower bound in (1) at every sufficiently large bit length.

For the upper bound consider a maximizing input. By this lower bound its fraction is at least $`n^{-h_0-1}`$ eventually. The lift in (4) has $`d=O_L((\ln n)^{1/3})`$. If $`h>h_0`$, (8) loses a full factor of $n$ relative to $`n^{-h_0}`$, whereas $`e^{O(d^2)} Q_n^{d_0}=n^{o(1)}`$. If $`h=h_0`$ then $`d\ge d_0`$. In case $`d>d_0`$ the error in (8) is absorbed by $`Q_n^{d-d_0}`$, since $`d^2/(d-d_0)=O_L(d)=o(\ln Q_n)`$. This proves (1).

For (3), the first threshold and (4) give a bounded degree depending only on $u,v$. There are only finitely many possible polynomials, because the coefficient of degree $i$ is bounded in absolute value by $2\binom di$. Apply (2) with the two indicated precisions to each of them. The two integer exponents are $h+d$ and $h+2d$. The half-unit margins force $h=u,d=v$, and every such polynomial passes both tests eventually. Distinct polynomials in this finite list have disjoint roots modulo all sufficiently large primes by their nonzero resultants. Their mean root counts add, proving the assertion. The list itself can be computed using irreducibility, algebraic root comparisons and the test $`1<M(P)^L<2`$.

## Progressions at one precision

Here is a single-set version of the remaining question. For an $n$-bit prime $p$, $m=Ln$ and $x$ of order at least $m$, use the set $U$ of nonzero frequencies $\xi$ for which some nonzero ordinary subset sum $b$ on the first $m$ positions satisfies

~~~math
                 \|\xi b x^i/p\|\le 1/(64mn)\qquad (0\le i\lt m).
~~~

Count steps of progressions from zero in $`U\cup\{0\}`$ by

~~~math
           D=\{\xi\ne0:\ k\xi\in U\quad (1\le k\le8n)\}.
~~~

Each multiple can use a **different** subset sum. The open question is whether there exists one fixed integer $L\ge68$ such that, at infinitely many bit lengths, every eligible $p,x$ satisfies

~~~math
                      \boxed{(p-1)|D|\le n |U|^2 .}                  \tag{12}
~~~

This is equivalent to uniform exponential growth. Under failure, for every fixed $L$ a positive fraction of the primes at every sufficiently large bit length have an input satisfying

~~~math
                    (p-1)|D|\gg_L n^2 |U|^2>0 .
~~~

In fact at every sufficiently large reduction of any fixed $`P\in\mathcal P_L`$,

~~~math
              \frac{|U|}{p-1}\asymp_{P,L} n^{-h-d},\qquad
              \frac{|D|}{p-1}\asymp_{P,L} n^{-h-2d}.                \tag{13}
~~~

Thus the ratio $`(p-1)|D|/|U|^2`$ grows like $n^h$.

### Returning to a single subset sum

Write $U(Q)$ for the set of covered frequencies at radius $1/(mQ)$. We show at the stated reductions that

~~~math
                  U(512n^2)\subseteq D\subseteq U(64n^2).           \tag{14}
~~~

The first inclusion uses the same denominator for every multiple and holds at all inputs. The second is where the possibility of changing denominators matters.

For $\xi\in D$ represent $\xi=\pi(w)/\bar b$ at $Q=64n$ as in the proof of (8). Thus $b$ is a binary reading, $`|b_z|\ll U_z`$ and $`|w_z|\ll R_z`$. In particular $`0\lt|Nb|\lt p`$ for sufficiently large $n$. Choose a prime $`n<k\le8n`$ not dividing $Nb$.

Such a prime exists since the product of the primes in this interval exceeds $2^n$ eventually. Indeed $\binom{8n}{4n}\ge2^{8n}/(8n+1)$, and each prime power in its factorization is at most $8n$ by summing the differences of floors in the factorial valuations. The primes at most $\sqrt{8n}$ contribute at most $(8n)^{\sqrt{8n}}$, while larger primes occur at most once. The product of primes up to $n$ is at most $2^{4n}$ by rounding $n$ up to the next power of two and using $`\prod_{s\lt\ell\le2s,\ \ell\ {\rm prime}}\ell\le\binom{2s}s\le2^{2s}`$ on dyadic intervals.

Represent $k\xi=\pi(w')/\bar b'$ at the original precision. The element $kb'w-bw'$ belongs to $O$ and has absolute norm at most

~~~math
                  O_{P,L}(k^d S V)=O_{P,L}(n^{-h})<1 .
~~~

Hence $kb'w=bw'$ in the field. Multiplication by $b$ is invertible modulo $kO$ because its determinant is $Nb$. Thus $bO+kO=O$. Both $b(w'/k)=b'w$ and $k(w'/k)=w'$ belong to $\Lambda$, so $w'/k\in\Lambda$. The phases of $w'$ on the whole length $m$ were centered real values of absolute value at most $1/(64mn)$. Dividing them by $k$ gives phases at most $1/(64mn^2)$, and $\pi(w'/k)=\xi\bar b'$. This proves (14). Only the first step and the prime steps between $n$ and $8n$ were needed for the upper inclusion.

The proof of (2) is unchanged for $Q=512n^2$, so (14) proves (13). Every nontorsion unit has at least one expanding and one contracting conjugate, hence $h\ge2$. If $`\mathcal P_L`$ is nonempty, choose one member. Its mean root count tends to one and it has at most its degree many roots at each prime, which proves the positive proportion claim. If the collection is empty, $U$ is empty at every eligible input by the lift. The [equivalence with uniform growth](the-first-unbounded-derivative-of-the-frequency-series.md#the-two-integers) completes the proof of the criterion.
