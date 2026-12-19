# The height for splitting a binary return by residue classes

Split one ordinary collision into two integer words. Require the first word to sum to zero on **each residue class** of one modulus, and the second to sum to zero on each class of another modulus. How small can the coefficients be?

If uniform growth fails, there are slow multipliers at which splitting a random collision below a certain height is exponentially unlikely. Impose one more class condition on the second word. For almost every choice of this much smaller modulus, the first splitting and splittings of a large family have the same leading log height. It is the **sum** of the costs of the two main moduli.

## A test using only sums in a prime cycle

Take $n=2^k$, an $n$-bit prime $p$, and $y\in\mathbb F_p^\times$ of order at least $n$. For an integer word $Z=(z_0,\ldots,z_{n-1})$ put

~~~math
 C_q(Z)=\left(\sum_{\substack{0\le i\lt n\\i\equiv j\bmod q}}z_i y^i\right)_{0\le j\lt q},
 \qquad u=\frac1n\ln|\{ C_1(f): f\in\{0,1\}^n\}|.
~~~

Fix

~~~math
             a=2^{\lceil 8\log_2 k\rceil},\qquad b=a+1,\qquad L=a+b-1=2a .
~~~

A splitting consists of two different binary words $f,g$ and two integer words $A,B$ with

~~~math
    f-g=A+B,\qquad C_a(A)=0,\qquad C_b(B)=0.                          \tag{1}
~~~

The first equality is over the integers. The other two are in the prime field. In particular $C_1(f)=C_1(g)$. Take the height to be the largest absolute coefficient of either integer word. For odd $k^6\le r<2k^6$ let $K_r$ be the least height in (1) subject to the extra condition $C_r(B)=0$, with infinity if none exists.

**Theorem.** If uniform exponential growth fails, at every sufficiently large $k$ there are $2^{n-o(n)}$ primes with a multiplier as above, $u\to0$, at which

~~~math
 \boxed{\displaystyle
    Lu-\ln(2n)-1\ \le\ \ln K_r\ \le
                 \ (L+2k^6)u+O(\ln k) .}                              \tag{2}
~~~

The upper estimate holds for every $r$. There are at most $O(k^4)$ exceptions to the lower estimate among the $k^6/2+O(1)$ choices. In particular $\ln K_r/(Lu)=1+O(k^{-2})$ off the exceptional set. One can impose all the [joint power, order and overlap tests](joint-binary-sums-and-an-exponential-interval-of-powers-at-one-prime.md#a-restriction-on-the-finite-search) at the same multiplier.

For each $r$ and **any** nonempty family $\mathcal F$ of binary words there is a subfamily of size at least

~~~math
                 |\mathcal F|\exp(-nu-o(nu))                         \tag{3}
~~~

in which every pair of different words splits under the upper height bound in (2), including the extra condition. Starting from the full cube this gives the average size of an ordinary fiber up to a factor $\exp(o(nu))$. With no extra condition the upper log height in (3) is $Lu+O(\ln k)$.

It would suffice for uniform growth to prove, at every sufficiently slow eligible multiplier and large $k$, that at least a fixed positive fraction of the $r$ admit even one splitting below the lower threshold in (2). The estimates below leave this existence question open.


## The common lift and the cost of a list of classes

Use the [trial unit and primes in (3)–(5)](joint-binary-sums-and-an-exponential-interval-of-powers-at-one-prime.md#the-trial-unit), at $x=k-2\lfloor\sqrt k\rfloor$. Thus $y$ is the reduction of a nontorsion unit $\beta$ of degree $d$ and log Mahler measure $H$. We have

~~~math
 H\gg k^{-3},\qquad H\le u\le H+d\ln(2n)/n,\qquad
             d k^j=o(n)\quad\text{for every fixed }j .
~~~

All powers of $\beta$ generate the same field, so no quotient of distinct conjugates is a root of unity. We only need $H$ below a small absolute cap, say $1/100$. The trials have $H\to0$ under failure.

Identify words with polynomials in increasing order of degree. For any list $J$ of the moduli under consideration, let $\Omega_J$ be the union of their sets of complex roots of unity, and put $s_J=|\Omega_J|$. Form

~~~math
        P_J(T)=\prod_{\xi\in\Omega_J}\prod_{\alpha\sim\beta}(T-\xi\alpha)
~~~

where the inner product runs over the conjugates. This monic polynomial is integral by Galois invariance. Its roots are distinct, its degree is $s_Jd$ and its log measure is $s_JH$. For singleton sets use $P_q$.

For words of length $n$ and height at most $\exp(k^{10})$,

~~~math
                 C_q(Z)=0\ \ (q\in J)
                 \quad\Longleftrightarrow\quad P_J\mid Z .            \tag{4}
~~~

In fact every nonzero algebraic class sum at $\beta$ has log absolute norm at most $d(k^{10}+\ln n)+nH<\ln p$. Thus all class equalities lift. Fourier inversion on the classes at $\beta$ says precisely that $Z(\xi\beta)=0$ for all the indicated rotations. Conjugating gives (4), with the reverse implication following by inversion and reduction. The prime need not contain any of the roots of unity used here.

For digits bounded by $D\le\exp(k^{10})$ the log number of tuples of class readings on $J$ is at most

~~~math
                    n s_JH+s_Jd\ln(1+2nD).                          \tag{5}
~~~

Indeed factor $P_J$ into distinct monic irreducibles. For a root $\gamma$ of one factor of degree $e$ and log measure $h$, the possible readings lie in the ball of radius $nD$ for the norm
$\max_\sigma |\sigma z|/\max(1,|\sigma\gamma|)^n$ in its real embedding space. Distinct readings are separated by at least $e^{-nh/e}$ by the nonzero integer norm of their difference. Disjoint balls of half this radius give at most $(1+2nD e^{nh/e})^e$ possibilities. Multiply over the factors. The tuple of algebraic readings determines the class sums by Fourier inversion and then reduction.


## A single ratio below the threshold

Consider **all** splittings (1), with or without a third modulus, of height at most $K$ where

~~~math
                         \ln K\lt Lu-\ln(2n)-1 .                         \tag{6}
~~~

Neither $A$ nor $B$ can be zero. Otherwise the signed difference $F=f-g$ is divisible by $P_b$ or $P_a$, impossible since its log measure is at most $\frac12\ln n$ by Jensen and Parseval while $aH\gg k^5$.

For any two splittings, the polynomial

~~~math
              A_1B_2-A_2B_1=F_1B_2-F_2B_1
~~~

is divisible by $P_aP_b$, including the multiplicities at the common roots. Its integral of the absolute value on the unit circle with probability measure is at most $2nK$ by Cauchy–Schwarz and Parseval. A nonzero polynomial here would therefore satisfy

~~~math
                (a+b)H\le\ln(2nK)< Lu-1 ,
~~~

which is impossible since $L(u-H)=o(1)$. This proves that all splittings in (6) have **the same** rational function $B/F$.

Suppose there is at least one. Work over $\mathbb Q[T]$ and let $W$ be the monic gcd of all their differences $F$. It is integral since these have leading coefficient $\pm1$. The common ratio implies that there is one polynomial $V$ with

~~~math
               F=WD,\qquad B=VD,\qquad P_b\mid V                     \tag{7}
~~~

for every splitting, with $D$ depending on the splitting. Indeed write $W$ as a polynomial linear combination of the $F$ and multiply by $B/F$. The same linear combination of the second words is $V$ and is divisible by $P_b$.

## Excluding all but a small number of extra moduli

Let $\mathcal R$ be the extra moduli attained in (6) and fix any one splitting $F_0,A_0,B_0$ in that range. For each $r\in\mathcal R$ choose a witnessing splitting. The ratio identity gives

~~~math
                  P_r\mid B_r F_0=B_0 F_r .
~~~

Here $B_r,F_r$ are the words in the witnessing splitting. To account for factors of $F_r$ which might cancel, keep the primitive orders separately.

Let $T_r$ be the monic polynomial on the rotations of the conjugates by roots of unity of **exact** order $r$. Its log measure is $\varphi(r)H$. The polynomials $T_r$ are integral, squarefree and pairwise coprime. Every irreducible factor of $T_r$ divides $B_0$ or $F_r$. The factors dividing $F_r$ contribute at most $\frac12\ln n$ to the log measure. Consequently

~~~math
 H\sum_{r\in\mathcal R}\varphi(r)
     \le \ln M(B_0)+\tfrac12|\mathcal R|\ln n
     \le \ln(K\sqrt n)+\tfrac12|\mathcal R|\ln n .
~~~

In particular the sum of the totients is $O(k^8+k^4|\mathcal R|)$. For $X\ge1$,

~~~math
 \sum_{X\le r<2X}\frac1{\varphi(r)}
 \le\frac1X\sum_{r<2X}\sum_{d\mid r}\frac{\mu^2(d)}{\varphi(d)}
 \le 2\prod_{\ell\ {\rm prime}}\left(1+\frac1{\ell(\ell-1)}\right)
 \le 2\mathrm e .
~~~

We used the divisor expansion of $r/\varphi(r)$ and the telescoping sum of $1/(j(j-1))$ for $j\ge2$. Cauchy–Schwarz now gives $|\mathcal R|^2\ll k^8+k^4|\mathcal R|$, hence $|\mathcal R|\ll k^4$. This proves the lower bound in (2), taking the union over integer heights in (6), which have a largest member.

## Two moduli alone and the probability of a splitting

Let $f,g$ be independent uniform binary words. For $K$ in (6), without any extra modulus,

~~~math
 \Pr\big(f\ne g,\ (1)\text{ holds at height at most }K
                       \mid C_1(f)=C_1(g)\big)
             \le \exp(-(\ln2-2H-o(1))bd).                            \tag{8}
~~~

In particular under failure the exponent is $-(\ln2-o(1))bd$. One can replace $bd$ in that last bound by $b$ to use only the prescribed moduli.

Indeed assume a splitting exists. Let $l=\min(\deg W,bd)$ and $s=bd-l$. When $s>0$, (7) and $\deg V\ge bd$ force $\deg F<n-s$. Hence the last $s$ coefficients of $F$ vanish. The first $l$ are determined by the middle $n-bd$ coefficients, since two possibilities would differ by a multiple of $W$ of degree less than $l$. The same uniqueness holds for $s=0$. This also bounds the size of any family with pairwise splittings at this height by $2^{n-bd}$, by fixing one word and projecting onto the middle.

Let $P$ be the ordinary collision probability on the middle interval. At every specified value the probability of the middle difference sum is at most $P$ by Cauchy–Schwarz. The two end intervals together have at most $\exp(bdH+2d\ln(1+2n))$ distinct signed sums by the single-reading argument of (5) on each interval, after removing its initial power. Thus the probability of a middle sum allowing a return is at most this number times $P$. Given the middle coefficients, the probability of the required end coefficients is at most $2^{-bd}$ since each difference bit has largest atom $1/2$. Meanwhile the ordinary collision probability on the full word is at least $P\exp(-bdH-2d\ln(1+2n))$ by requiring separate collisions on the middle and the combined ends. Dividing gives (8) since $\ln n=o(b)$.


## A large family above the threshold

Write $`J=\{a,b,r\}`$ and $`I=\{b,r\}`$, or omit $r$ in both sets. For a list of moduli write $C_J$ for the tuple of its readings. Put $h=s_JH$. Because $a$ is a power of two while $b$ and $r$ are odd, the two root sets for $a$ and $I$ intersect just at one. Thus

~~~math
             L\le s_J\le L+2k^6,\qquad
             a+s_I-s_J=1 .
~~~

There is a set $\mathcal Z$ of integer words with digits from $0$ to $D-1$, where

~~~math
       D=\lceil 128 e^h\ln(8n)\rceil,\qquad
       |\mathcal Z|\ge e^{nh},\qquad C_J\text{ injective on }\mathcal Z .
                                                                        \tag{9}
~~~

To see this first take the additive reading modulo the monic polynomial $P_J$. Every rank-$`j`$ sublattice of its relations has determinant at least $e^{jh}$. Indeed put an integer basis in echelon form with strictly increasing last occupied positions by integral row operations. After orthogonalizing against earlier rows, each residual polynomial still has its nonzero integer leading coefficient and is still a real multiple of $P_J$ in the polynomial ring. Jensen and Parseval therefore give Euclidean length at least $e^h$. Multiply over the rows. The [finite alphabet theorem (1)](a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md) now gives $e^{nh}$ or more distinct remainders. Keep one word for each. The partition is preserved by (4), since $\ln D=O(k^8)$.

On $\mathcal F\times\mathcal Z$ count the outputs

~~~math
                          (C_a(Z), C_I(f-Z)).
~~~

Their log number is at most $n(h+H)+O((a+s_I)d\ln(1+2nD))=n(h+H)+o(nu)$ by (5). For a fixed $f$ the output determines $C_J(Z)$ and hence $Z$. Some fiber therefore contains at least $|\mathcal F|\exp(-nH-o(nu))$ **different** words $f$. For any two members $(f,Z),(g,Z')$ take $A=Z-Z'$ and $B=f-g-A$. The equal outputs give all the required class equations and the height is at most $D$. This proves (3) and the upper estimates, since $\ln D=h+O(\ln k)$ and the full cube gives a fiber of size greater than one.

## A median at every sufficiently slow multiplier with small overlap

We now drop the choice of trial. Use any $n$-bit prime, $n=2^k$, and $y$ of order at least $n$. Let $M_n$ be the log maximum number of decompositions of a total $v+y^n w$ into two length-$`n`$ binary readings, counting each ordered pair of values once, with $v=w$ allowed. Assume for a sufficiently small absolute $\tau_0>0$ that

~~~math
           u\le\tau_0,\qquad
           M_n\le 2^{k-\lfloor\sqrt k\rfloor+1}.
~~~

Vary the moduli. Use all ordered pairs of different primes $a,b$ in $[k^8,2k^8]$, and primes $r$ in $[k^6,2k^6]$. For each triple compute $K(a,b,r)$ by (1) with the extra condition $C_r(B)=0$. Then

~~~math
     \boxed{\displaystyle
       \frac{\ln K(a,b,r)}{a+b-1}=u(1+O(k^{-2}))}                    \tag{10}
~~~

for all but an $O((\ln k)/k^4)$ fraction of the triples. In particular the median gives this approximation. The upper estimate also allows the family conclusion (3) for these triples.

Indeed the [transport theorem (1)–(2) and its fixed tolerance conclusion](transporting-small-overlaps-to-shorter-and-longer-binary-words.md#the-loss-and-the-maximum-overlap) give a nontorsion lift $\beta$ of degree $d\ll M_n$ with log measure $H\le u$. The ordinary partition agrees, so $u-H\le d\ln(2n)/n$ by the embedding estimate. In particular $H\gg k^{-3}$, $dk^j=o(n)$ for every fixed $j$, and (4) works whenever the rotations in use are distinct. The only issue is that conjugates of this lift can have torsion quotients.

Call a set of up to three primes in the two intervals bad if raising the conjugates to the product of the primes identifies two of them. Choose a maximal family of disjoint bad sets. If there are $t$ such sets then $2^t\le d$. To see this, for each set and every starting conjugate there is another conjugate whose quotient by it is a nonidentity root of unity of order dividing that product, by Galois transitivity. Starting at $\beta$, for each successive set either stay or move to one such conjugate, using a fixed choice at each vertex. Two different sequences have different endpoints. The quotient at the first differing step is nontrivial and the remaining steps have orders coprime to it. This proves the bound.

Omit the at most $3\log_2 d=O(k)$ primes in this maximal family. Every remaining triple preserves the degree at $abr$, so the rotations for that triple are distinct. For fixed remaining $a,b$, the determinant and ratio proof works across **all** remaining $r$ at once. The exact-order factors for distinct remaining $r,r'$ are pairwise coprime because powering by $rr'$ preserves degree too.

Since $\varphi(r)=r-1\ge k^6-1$ and $\ln n/H=O(k^4)$, the measure bound for $\mathcal R$ leaves only $O(k^2)$ exceptional $r$ per remaining pair $a,b$. Each of the two prime intervals $[X,2X]$ has $\gg X/\ln X$ primes by the prime number theorem. Thus the omitted primes and exceptional third choices together cost at most the fraction claimed. The upper bound holds on every remaining triple before excluding $\mathcal R$, as the root sets for $a$ and $`\{b,r\}`$ intersect only at one. Inserting the sizes of the three moduli into (2) proves (10).


## Replacing the ordinary rate in the Abel comparison

One can even use a fixed family size in place of the small-rate restriction. Fix $\delta>0$ with $96\delta<\tau_0$, and a cap $\tau<\delta/2$. For each triple let $K^\delta$ be the least height permitting a family of at least $2^n e^{-\delta n}$ binary words in which every two different members split, with the extra condition. Use infinity if impossible. Minimize the median of $\ln K^\delta/(a+b-1)$ over $p,y$ with order at least $n$ and $M_n\le 2^x$, capped at $\tau$. Call the result $V_k(x)$.

For $k-2\lfloor\sqrt k\rfloor\le x\le k-\lfloor\sqrt k\rfloor+1$, the [original capped minimum](absolute-errors-in-comparing-the-overlap-price-to-the-original-binary-minimum.md#two-constrained-minima-per-width) $W_k(x)$ satisfies

~~~math
                   |\ln V_k(x)-\ln W_k(x)|\ll k^{-2}.               \tag{11}
~~~

Indeed a single qualifying family lies in one ordinary fiber, so the [largest atom bound (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $u\le96\delta$. Apply (10) and $K^\delta\ge K$ for the lower comparison. For the reverse comparison use (3) on the full cube whenever the original winner is below the cap. This gives the required family size for more than half of the triples, proving (11).

In the two-endpoint log ratio divided by $\lfloor\sqrt k\rfloor$, replacing $W$ by $V$ thus costs $O(k^{-5/2})$. The absolute sum of these errors after index $J$ is $O(J^{-3/2})$. The [sharp cutoff and Abel formulas (3)–(4)](absolute-errors-in-comparing-the-overlap-price-to-the-original-binary-minimum.md#two-constrained-minima-per-width) follow with the same error orders and a possibly different constant. This preserves the convergence question. A uniform bound on the partial sums remains open.
