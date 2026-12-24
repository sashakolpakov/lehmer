# A binary collision test on larger composite cosets

## A question about two ordinary words

Put $X=2^n$, $J=\ln n$, $L=\ln J$. Throughout, $n$ is sufficiently large. Define

~~~math
    M=\prod_{3\le q\le \sqrt J,\ q\ {\rm prime}}q,\qquad
    R=\frac{n L}{J}.
~~~

For a fixed positive integer $k$ choose just one order

~~~math
          r=r(n,k)=\max\{M3^i:i\ge0,\ M3^i\le R/k\}.
~~~

Thus $`R/(3k)<r\le R/k`$. At the $n$-bit primes $p$ take the cosets

~~~math
     C=\{x\in\mathbb F_p^\times:x^r=b\},\qquad
     |C|=r,\quad C\subseteq(\mathbb F_p^\times)^2,\quad
     \mathop{\mathrm{ord}}_p b>\frac{\sqrt p}{n^2}.
~~~

Before looking at the cosets one can discard **any** set of at most

~~~math
                          \frac{X J^2}{n^3 L}                         \tag{1}
~~~

primes. For an integer $B\ge1$ let $`W_B(n,k)`$ be the maximum over remaining cosets of the first width $w$ at which two words on $0,\ldots,B$ agree at some member and disagree at another. In other words there must be a polynomial $F$ with integer coefficients of absolute value at most $B$ such that

~~~math
               \deg F\lt w,\qquad 0<\#\{x\in C:F(x)=0\}\lt r .
~~~

Set the maximum to zero if the family is empty. The first width is finite. For example at a large enough multiple of $p-1$ one can realize every linear polynomial over the field by repeats of positions zero and one.

**Binary theorem.** Uniform exponential growth of the ordinary subset sums is equivalent to

~~~math
 \boxed{\displaystyle
           \sup_{k\ge1}\ \liminf_{n\to\infty}\frac{W_1(n,k)}n<\infty .} \tag{2}
~~~

The same holds with limit superior. The order differs by a fixed factor depending on $k$ from $n\ln\ln n/\ln n$. The row length at width $`C_0 n`$ is only $`O_{k,C_0}(\ln n/\ln\ln n)`$.

In particular, suppose that for some fixed $`C_0>0`$ at all large bit lengths and every remaining prime, every class of multipliers of order at least $n$ with **identical binary partitions** through width $`\lceil C_0 n\rceil`$ has size

~~~math
                        o\left(\frac{n\ln\ln n}{\ln n}\right)
~~~

uniformly. This suffices for the conjecture. It improves the scale in the [earlier growing-class criterion](../../research/lehmer-mahler-measure/how-many-multipliers-can-preserve-the-same-binary-collisions.md). Only the displayed cosets need be tested. If growth fails then for every $`C_0`$ there is a fixed $k$ for which at **every** sufficiently large length more primes than (1) have an entire such coset in one class.

## A quantitative version with larger digits

Write $`d_\alpha=\deg\alpha`$ and $`H_\alpha=\ln M(\alpha)`$ for log Mahler measure, with the argument distinguishing Mahler measure from the integer $M$ above. Define

~~~math
       V(y)=\max_{\alpha}\frac{\ln2-d_\alpha/y}{H_\alpha},
                       \qquad y\ge20,
~~~

over nontorsion algebraic units. The golden ratio gives $V(y)>1.2$. It suffices to consider $`d_\alpha<y\ln2`$, $`H_\alpha<\ln2`$, a finite set by expansion in the roots. By the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) we have $V(y)\ll(\ln(2y))^3$.

**Theorem.** There is an absolute integer $`A_0`$ such that for any fixed integer $`A\ge A_0`$, uniformly for integers $20\le y\le J^{1/3}$, we may take

~~~math
       Ay\le k\le 2Ay,\qquad D=n/r,\qquad B=\lceil e^{D/y}\rceil .
~~~

Then, even with the discards (1),

~~~math
 \boxed{\displaystyle
          \frac{W_B(n,k)}n
             =V(y)+O_A\left(\frac{L^2(\ln(2y))^3}{J}\right).}          \tag{3}
~~~

The error is $`O_A(L^5/J)`$ throughout the range and tends to zero. The alphabet bound is $`n^{O_A(1/L)}`$. The lower bound in (3) also holds for binary words.

Two different savings matter here. For the prime supply the degree of a cyclotomic field costs $\varphi(r)$ in place of $r$. For the word count we exclude primes using one representative of each **row value**. Directly bounding the norm of every possible word by $p$ would charge $`rd_\alpha\ln n`$, larger than $n$ at this scale even for fixed $y$ and fixed positive degree.

## Prime supply with a small squarefree part

Take $Ay\le k\le2Ay$ as in (3), a field $K$ of degree $`b_0\le2y`$ and absolute discriminant $\Delta$ with $\ln\Delta\ll y\ln(2y)$ with a fixed absolute implied constant. Let $\beta$ be a nontorsion unit of $K$. We claim that for sufficiently large $A$ there are

~~~math
        \gg\frac{X}{n b_0 r\varphi(r)}
        \gg\frac{A^2 y X J^2}{n^3 L}                               \tag{4}
~~~

distinct primes in $(X/2,X)$ admitting a degree-one prime of $K$ at which $\beta$ has $r$ distinct $r$-th roots in the prime field. Both constants are absolute.

Indeed $\ln M\le (\sqrt J)\ln J=\sqrt J L$. Expanding the product of geometric series over primes through $\sqrt J$ includes the harmonic sum up to that cutoff. Removing the factor at two gives

~~~math
          \varphi(r)/r=\varphi(M)/M\ll 1/L .
~~~

In particular $`M<R/k`$ eventually, uniformly. Set

~~~math
      E_0=K(\zeta_M),\quad E=K(\zeta_r),\quad F=E(\beta^{1/r}),
      \qquad a=[E:\mathbb Q]\le b_0\varphi(r),\quad s=[F:E]\mid r .
~~~

Here $F/E$ is cyclic since the Galois group embeds in the $r$-th roots of unity by its action on one root. Use the parameters $Q$ and $\mathcal Q$ of the [prime-order argument](a-smaller-conductor-for-the-prime-coset-count.md#two-conductor-bounds). Thus $Q$ is the largest norm of a character conductor and $\mathcal Q$ includes also the base discriminant and its degree to its own power. The ray modulus for $E/K$ divides $r$ with infinite places allowed, as in that argument. Hence

~~~math
      \ln|\Delta_E|\le \varphi(r)(\ln\Delta+b_0\ln r).
~~~

We check the relative conductor because $r$ is composite. For each prime power $q^e$ exactly dividing $s$, let $`F_q/E`$ be the subextension of degree $q^e$. With $\theta=\beta^{1/r}$, $\theta^s$ is a unit in $E$ and $\theta^{s/q^e}$ generates $`F_q`$. The relative discriminant divides the discriminant ideal of the power basis, so its norm is at most $(q^e)^{a q^e}$. All $\varphi(q^e)$ faithful characters have the same conductor. By the [conductor-discriminant formula (2.18)](https://arxiv.org/pdf/1803.02823#page=11) their individual conductor norms are at most $(q^e)^{2a}$. Other characters are powers of these, and a product of characters has conductor dividing the product of their conductors. Therefore

~~~math
       Q(F/E)\le s^{2a},\qquad
       \ln\mathcal Q(F/E)\ll y\varphi(r)J\ll n/A,\qquad
       a\ll n/(AJ).                                                 \tag{5}
~~~

Apply [Thorner and Zaman, Theorem 1.4](https://arxiv.org/pdf/1803.02823#page=3) to the identity class of $F/E$, taking the entire group as abelian subgroup. At both $X$ and $X/2$ the relative error is at most $1/10$ for large enough $A$ by (5). Any exceptional term comes from a real character. Since $s$ is odd this gives a real zero $\rho$ of $`\zeta_E`$. For $E/K$ we have $\ln\mathcal Q(E/K)=O(yJ)$. By [Theorems 3.1 and 3.3](https://arxiv.org/pdf/1803.02823#page=11) either $1-\rho\gg1/(yJ)$ or the zero comes from a real character of $E/K$. In the latter case the character is trivial on the odd-order group of $`E/E_0`$ and thus comes from $`E_0/K`$. The primitive Hecke character is unchanged. Now

~~~math
       \ln\mathcal Q(E_0/K)
           \le\ln\Delta+b_0\ln M+b_0\ln b_0=o(J).
~~~

Stark's bound in Theorem 3.3 gives $1-\rho\ge n^{-o(1)}$ in this case. Consequently $(1-\rho)\ln X\to\infty$ in both cases. The exceptional term is negligible at both endpoints.

Dyadic subtraction gives $\gg X/(ns)$ prime ideals of $E$ splitting completely in $F$. The prime ideals of norm $p^f$ with $f>1$ contribute at most $a\sqrt X$. Each remaining rational prime occurs at most $a$ times, and $p>r$ preserves the order of $`\zeta_r`$. This proves (4).

## Preserving every binary collision across the coset

Take a maximizing unit $\alpha$ for $V(y)$, with degree $d$, polynomial $P$ and log measure $H$. The polynomial $P(Z^r)$ is irreducible. Indeed $\alpha$ is no $q$-th power in $\mathbb Q(\alpha)$ for any prime $q\mid r$, since such a root would be a unit of the same degree and log measure $H/q$. To see irreducibility directly, adjoin the roots one prime step at a time. After a full degree $t$ step, a root $\gamma$ of $Z^t-\alpha$ has relative norm $\alpha$ since $t$ is odd. A $q$-th root of $\gamma$ in that field would give a $q$-th root of $\alpha$ in the base by taking norms. Thus the next prime step has full degree. A smaller degree $`j<q`$ for a root would make $\gamma^j$ a $q$-th power by the norm, and Bézout would make $\gamma$ one as well.

Apply (4) with $\beta=\sqrt\alpha$ and $K=\mathbb Q(\beta)$. The degree is at most $2d$ and the log measure at most $H$ by factoring $P(Z^2)$. The power-basis discriminant bound by Hadamard gives the required $\ln\Delta\ll y\ln(2y)$. Squaring the $r$ roots of the reduction of $\beta$ gives $r$ distinct squares over the reduction $b$ of $\alpha$. The primes with some such $b$ of order at most $\sqrt X/n^2$ cost at most

~~~math
    \frac{1}{\ln(X/2)}
       \sum_{1\le i\le\sqrt X/n^2} (iH+d\ln2)\ll X/n^5
~~~

by the nonzero integral norms of $\alpha^i-1$.

Put $u=D/y$, so $`AJ/L\le u<6AJ/L`$ and $\ln B=u+O(e^{-u})$. Choose a sufficiently large absolute $C$ and set

~~~math
                  w=\left\lfloor nV(y)-Crd\,\ln D/H\right\rfloor .
~~~

Here $d\le y$ and $1/H\ll(\ln(2y))^3$ by the same degree bound as above. Thus $w>n$ eventually, and $w/r\le D V(y)=O(D(\ln(2y))^3)$.

Group a signed word of width $w$ and digits in $[-B,B]$ by positions modulo $r$. In each row evaluate the resulting polynomial at $\alpha$. A row of length $h$ has at most

~~~math
                    (8hB)^d e^{hH}
~~~

possible values. Indeed its absolute value at a conjugate $z$ is at most $`hB\max(1,|z|)^h`$. The [embedding box bound](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) follows also by subdividing into boxes of side less than $1/2$ in real and imaginary coordinates, since a nonzero difference has absolute norm at least one. Thus the number of row vectors has logarithm at most

~~~math
      wH+rd(u+O(\ln D))\le n\ln2-2rd\ln D,                          \tag{6}
~~~

using $nV(y)H+rd u=n\ln2$. This is the [row counting method](../../research/lehmer-mahler-measure/binary-sums-at-power-preimages-of-a-fixed-unit.md) with the alphabet and field now varying.

For each nonzero row vector choose one signed word $F$. Its value at an $r$-th root of $\alpha$ is nonzero by the basis of the degree $r$ extension. Hence the resultant with $P(Z^r)$ is a nonzero integer. Its log modulus is at most

~~~math
                         wH+rd\ln(wB)=O_A(n L).
~~~

It costs $`O_A(L)`$ primes in the interval. Every word representing that vector agrees with the chosen one throughout the coset, by reduction of the row equalities. The zero vector vanishes throughout. Removing all the bad primes in (6) costs $o(XJ^2/(n^3 L))$ since $`r\gg_A nL/J^{4/3}`$. The remaining count in (4) exceeds (1) by taking $A$ large enough.

At every one of these primes all members of the coset have identical partitions through width $w$. This gives the lower bound in (3) since

~~~math
             \frac{rd\ln D}{nH}\ll_A
                      \frac{L^2(\ln(2y))^3}{J} .
~~~

## The upper bound at the same order

Fix one admissible coset. If it has no changing collision through width $mr$, then

~~~math
      Y_m=\left|\sum_{i=0}^{m-1}\{0,\ldots,B\}b^i\right|
                 \quad\text{satisfies}\quad
                    \ln Y_m\le(\ln p)/r\lt D\ln2.                       \tag{7}
~~~

Indeed an arbitrary vector of $r$ such row values can be read at any one member. Two different vectors agreeing there cannot agree at all $r$ roots, by the root bound in degree below $r$.

Use the largest multiple $mr$ strictly below the first changing width on this coset, with $m$ capped at $\lceil2DV(y)\rceil$. It suffices to consider $m\ge D$. There is a binary collision at $b$ by (7) since $2^m\ge2^D$. Also a collision exists on the first

~~~math
                l=1+\lfloor D\ln2/\ln(B+1)\rfloor
~~~

positions with digits through $B$. Choose an irreducible primitive factor $Q$ vanishing at $b$ of this latter difference. The content has modulus below $p$. We have $`d=\deg Q<l`$, $d\le y\ln2$ and $H=\ln M(Q)\le\ln(lB)$. All digit collisions in the $m$ positions agree exactly with divisibility by $Q$, since

~~~math
                     mH+d\ln(mB)=o(n)
~~~

bounds the log modulus of a nonzero resultant. The binary collision implies $Q$ has unit endpoints after normalization, and $Q$ cannot be cyclotomic by the order condition and $\varphi(t)\ge\sqrt{t/2}$. Thus it defines a nontorsion unit.

Apply the [projected fiber argument](a-degree-cutoff-from-one-missing-short-sum.md#counting-a-fiber-by-projecting-a-parallelotope) at width $m$. In detail, a square minor of the first $m-d$ shifts of $Q$ has modulus at least $e^{(m-d)H}/\sqrt{\binom md}$ by orthogonalization and Cauchy–Binet. Projecting onto those rows sends each fiber injectively into a translate of the lattice of the minor. Adjoining a fundamental cell enlarges the side of the digit box to at most $`B+\|Q\|_1`$. Take the binary difference above. Jensen and Parseval on this multiple give $H\le(\ln m)/2$, hence $`\|Q\|_1\le2^d\sqrt m`$ and $`m\|Q\|_1/B=o(1)`$. Dividing the word count by the fiber bound now gives

~~~math
          D\ln2>\ln Y_m\ge mH+du-O(d\ln D).
~~~

Therefore $m/D\le V(y)+O(d\ln D/(DH))$ by testing this unit in the maximum. The error is $`O_A(L^2(\ln(2y))^3/J)`$, so the cap on $m$ cannot have been reached. The next multiple costs $1/D$ in normalized width, within the same error. This proves (3).

## Returning to binary words

Uniform growth means that some $\delta>0$ gives $`\ln|A_n(x)|\ge\delta n`$ at every sufficiently large $n$-bit prime for every multiplier of order at least $n$, where $`A_n(x)`$ uses bits on the first $n$ powers starting at one. It implies the same bound at $b$. By partitioning into consecutive blocks we have $`\ln |A_m(b)|\ge\delta n/\lceil n/m\rceil`$. Take $m=\lceil 2D\ln2/\delta\rceil$. For each fixed $k$ this contradicts (7) with $B=1$ eventually. The upper bound on normalized width is independent of $k$.

Conversely, failure of uniform growth implies the existence of nontorsion algebraic units of arbitrarily small log measure by the [two-stride lift (1)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients). Thus $V(y)\to\infty$ by testing each fixed unit as $y$ grows. For any $`C_0`$ fix an integer $y$ with $`V(y)>C_0`$ and then fix $k=Ay$. The proof of (6) gives the asserted classes on more primes than (1) at all sufficiently large lengths. This proves (2).

## One prescribed order and a bound for binary words

One may prescribe a **single order at each length**. Choose $k=\lfloor\sqrt L\rfloor$ and take the order $r(n,k)$ above. Then $r\asymp n\sqrt L/J$. Equation (3) applies with $y=\lfloor k/A\rfloor$ eventually. Consequently growth holds precisely when the normalized binary widths stay bounded. Under failure they tend to infinity, even with the discards.

Unconditionally, without discards, for every $1\le k\le L$ we have

~~~math
      \boxed{\displaystyle
          \frac{W_1(n,k)}n
             \le\left(\frac{4\ln2}{9}+o(1)\right)
                        \left(\frac{L}{\ln L}\right)^3 .}             \tag{8}
~~~

To see this, suppose (7) holds for binary words with
$m=\lceil c D(L/\ln L)^3\rceil$ and fixed $c>4\ln2/9$. Here $D\asymp kJ/L$ and $\ln D\sim L$. Pigeonholing at width $\lfloor D\rfloor+1$ gives a nonzero signed difference at $b$. As in the proof above a marked irreducible factor is a nontorsion unit polynomial of degree at most $D$, log measure $H=O(\ln D)$, and the whole binary partition through width $m$ lifts since $mH+D\ln m=o(n)$. The [binary volume bound and converse](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) give $`mH\le\ln Y_m`$ since $`\ln Y_m/m<(\ln2)/150`$. But the degree estimate gives $H\ge(9/4-o(1))(\ln L/L)^3$, contradicting (7). Thus even at any prescribed member a changing collision must occur by $mr$, using the two-vector argument for (7). Letting $c$ decrease proves (8).

In the [short-row test](the-first-change-and-the-growth-rate-in-one-binary-coset.md#two-observations-in-the-prime-field) one can impose a collision in just the first $h(n)$ positions at $b$, for any prescribed $h(n)\to\infty$, and recover the growth rate from the first change. Removing the growing factor from (8) remains open.
