# Reflected triple sums with two unbounded prime-power factors in the span

Let $0<D<m$ be integers, $s\in\{-1,1\}$, and put
~~~math
 N=m+D,\qquad W(T)=1+2sT^D-2sT^m-T^N .
~~~
A zero modulo $p$ gives an equality between reflected triples of powers with a repeated site. Translations of the exponents preserve the equality at a nonzero multiplier. Such reflected triples are among the possibilities left by the [three-sum inverse estimate](../2026-12-15/when-three-sums-of-powers-force-exponential-growth-at-the-original-prime.md).

If $N=2^a3^b$, **every noncyclotomic irreducible factor** $P$ of $W$ satisfies
~~~math
                  \ln M(P)\ge\frac{\ln5}{8}.
                  \tag{1}
~~~
Both exponents and the common divisor of $m,D$ can be arbitrarily large. In particular all such factors of degree at least 20 lose to the degree-ten Graeffe benchmark at every width. At every prime $p$ and every $x$ of order at least $n=\lceil\log_2p\rceil$,
~~~math
   W(x)=0\pmod p,\qquad N\le31n
              \quad\Longrightarrow\quad Y_n(x)>\exp(n/55),             \tag{2}
~~~
where $Y_n$ counts ordinary subset sums of the first $n$ powers. The same explicit implication holds for **every prime factorization of the span** if $N/D\le146$. The same implication with a positive, possibly smaller exponent holds for $N\le A n$ and $N=2^a v q^b$ with any fixed $A>0$, odd $v\ge1$ and odd prime $q$. The earlier odd-prime-power shortening estimate allowed $N=cq^b$ with bounded $c$. Here the multiplicity $2^a$ of every residual root can grow without limit. A qualitative version below permits any fixed set of prime divisors of $N$, with no coprimality assumption on $D,m$. [Earlier shortening argument](../2026-12-14/shortening-odd-prime-power-periods-in-signed-relations.md)

## Complete clusters at two

First assume $\gcd(D,m)=1$. Write $N=2^a L$ with $L$ odd. Every monic irreducible factor is a unit polynomial. Modulo two the host is $(T^L-1)^{2^a}$. For a residual root of exact odd order $r\mid L$, put $f(r)=\mathrm{ord}_r(2)$ when $r>1$ and $f(1)=1$. Write $d=\deg P$. If $P$ has a residual root of order $r>1$, then
~~~math
                             d\ge 2^a f(r).                               \tag{3}
~~~
In fact that entire residue class occurs in $P$ with multiplicity $2^a$.

Take the unramified extension of $\mathbb Q_2$ of degree $f(r)$ and the unique root of unity $\zeta$ of order $r$ lifting the chosen residue. As $r\mid N$ we have $\zeta^m=\zeta^{-D}$. Now $\zeta^D$ and $\zeta^{-D}$ are different modulo two because $r>1$ is odd and $\gcd(D,N)=1$. Consequently
~~~math
             W(\zeta)=2s(\zeta^D-\zeta^{-D}),\qquad v_2(W(\zeta))=1.
~~~
The monic associate of $W(\zeta+U)$ reduces to $U^{2^a}$ times a polynomial with nonzero constant. Hensel factorization separates a monic factor reducing to $U^{2^a}$ and a complementary factor which is a unit at zero. The former has constant of valuation one. It is Eisenstein over the unramified local ring, hence irreducible. If $\bar P$ has the specified root, the local factor divides $P(\zeta+U)$ by Hensel factorization and divisibility in the characteristic-zero polynomial ring. Frobenius invariance of $\bar P$ gives the same multiplicity at all $f(r)$ conjugate roots. [Hensel factorization, Sutherland, Lemma 9.19](https://math.mit.edu/classes/18.785/2018fa/LectureNotes9.pdf#page=7)

If $r=1$ and $a\ge3$, a noncyclotomic $P$ containing the residue one has $d\ge2^a-2$. Indeed $D,m$ are both odd and $W$ vanishes at $\pm1$. Its derivative at one is
~~~math
               W'(1)=4sD-(2s+1)N,\qquad v_2(W'(1))=2 .
~~~
The monic associate of $W/(T^2-1)$ has value $\pm W'(1)/2$ of valuation one at one, and its zero at one in characteristic two has multiplicity exactly $2^a-2$. The same Hensel and Eisenstein argument applies. For $a\le2$ use $d\ge2$ for any nontorsion algebraic unit; in particular $2^a\le2d$. For $a\ge3$ we also have $2^a\le2d$ if $r=1$ occurs.

## A short return of the whole residual polynomial

Suppose $L=v q^b$ with $q$ an odd prime and $v$ odd. Define $e=f(q)$ and $C_q=q^{v_q(2^e-1)}/e$. For $j\ge1$,
~~~math
                 q^j\le C_q f(q^j).
~~~
Indeed $v_q(2^{ek}-1)=v_q(2^e-1)+v_q(k)$ by the odd-prime lifting-the-exponent identity. Let $j$ be the largest $q$-adic valuation among orders occurring in $\bar P$. All those orders divide $v q^j$. If $j>0$, some occurring order $r$ has $q^j\mid r$, hence $d\ge2^a f(q^j)$ by (3). If $j=0$, we have $2^a\le2d$ by the preceding estimates. It follows that
~~~math
     \bar P\mid T^k-1,\qquad k=2^a v q^j\le v\max(2,C_q)d .            \tag{4}
~~~
The divisibility includes multiplicities because every residual multiplicity in the host is at most $2^a$. For $v=1,q=3$ we have $C_3=3/2$, giving $k\le2d$.

For completeness, a full return as in (4) gives $k\ln M(P)\ge d\ln5/4$. For a root $\alpha$, $\alpha^k-1\in2\mathbb Z[\alpha]$, by monic division and reduction modulo two. Thus $U=|\mathrm N(\alpha^{2k}-1)|\ge4^d$ and $V=|\mathrm N(\alpha^{2k}+1)|\ge2^d$. Both are nonzero. For each conjugate $z$ of $\alpha^{2k}$, replace $z$ exterior to the disk by $1/\bar z$. The products of $|1-z|$ and $|1+z|$ after replacement are $U/M(P)^{2k}$ and $V/M(P)^{2k}$. Hölder's inequality and $|1-z|^2+|1+z|^2\le4$ now give $U^{2/d}+V^{2/d}\le4M(P)^{4k/d}$. The left side is at least 20. This proves (1) and in general gives
~~~math
                 \ln M(P)\ge \frac{\ln5}{4v\max(2,C_q)}.                \tag{5}
~~~
Since $5^{1/8}>1.22$ exceeds the benchmark measure $\tau<1.1763$, the lower score bound $2^d M(P)^j$ in degree $d\ge20$ exceeds the benchmark upper bound $2^{20}\tau^j$ for every $j\ge1$. [Full-return bounds](the-exact-modular-level-of-the-prime-parts-of-cyclic-resultants.md#a-level-bound-that-excludes-a-first-drop)

More generally, suppose the odd divisors of $L$ can be covered by $w$ chains under divisibility and $r/f(r)\le K$ for all those divisors. These hypotheses can be restricted to the orders actually present in $\bar P$. One chain then carries at least $d/w$ of its residual degree, counting multiplicities. Take its largest occurring member $r$ and put $k=2^a r$. By (3) and the treatment of $r=1$ we have $k\le\max(K,2)d$. The polynomial $T^k-1$ captures the entire degree on this chain. For fixed $w,K$, the [fractional-return Vandermonde inequality](../2026-12-14/shortening-odd-prime-power-periods-in-signed-relations.md#every-factor-can-use-its-own-shorter-period) gives a positive lower bound on $\ln M(P)$. Explicitly choose $J\ge2$ with $\ln J/(J-1)\le\ln2/(2w)$. Then $\ln M(P)\ge3\ln2/(2w\max(K,2)(J+1))$. For a fixed index bound there is a second argument that dispenses with the chain condition.

## Removing coprimality at the explicit original-prime rate

Continue to suppose $N=2^a3^b$, now with arbitrary $g=\gcd(D,m)=2^z3^h$. Write $D_0=D/g$, $m_0=m/g$, $N_0=N/g$, $u=a-z$, and $W(T)=W_0(T^g)$. We prove (1) for every noncyclotomic irreducible factor $P$, including all common divisors.

Let $r$ be the largest odd order in $\bar P$. These orders are powers of three. If $r>3^h$, it does not divide $D$, because $\gcd(D,N)=g$. At a Teichmüller lift of order $r$ the same valuation-one computation gives $d\ge 2^a f(r)$. The full residual period $k=2^a r$ satisfies $k/d\le3/2$, proving (1) in this case.

Now suppose $r\mid3^h$. Every occurring Teichmüller lift $\zeta$ satisfies $\zeta^g=1$. If $u=0$, the factor $T^g-1$ of $W$ accounts for the entire host multiplicity $2^z=2^a$ at every such residue. If $u\ge1$, the relatively prime exponents $D_0,m_0$ are both odd, and $W_0$ vanishes at $1,-1$. Divide $W$ by $T^{2g}-1$ and write the quotient $V(T)=V_0(T^g)$, where $V_0(Y)=W_0(Y)/(Y^2-1)$. Noncyclotomic $P$ divides this quotient. The binary multiplicity at every such residue is now
~~~math
                       E=2^z(2^u-2).
~~~
In particular $u=1$ leaves no residual root, as also happened at $u=0$. When $u\ge3$, one has $v_2(V(\zeta))=v_2(W_0'(1)/2)=1$ from the derivative computed above. The Hensel–Eisenstein argument gives $d\ge E f(r)$, including at $r=1$. Take $k=2^a r$ again. Then
~~~math
                  \frac{k}{d}\le\frac{2^u}{2^u-2}\frac r{f(r)}\le2.
~~~
Thus (1) holds.

The case $u=2$ with every residual order dividing $3^h$ is impossible. For a root $\alpha$ of $P$, consider $\beta=\alpha^g$, a nontorsion root of $W_0$. Every two-adic conjugate of $\beta$ is the $g$th power of a two-adic conjugate of $\alpha$ and therefore reduces to one. Its monic irreducible polynomial divides $V_0$, which has a residual root of multiplicity $2^u-2=2$ at one. Consequently $\beta$ has degree at most two. A rational unit would be torsion.

For quadratic $\beta$ of norm one its trace is even because its reduction is $(T-1)^2$. A nontorsion quadratic of this type must have absolute trace at least four and house at least $2+\sqrt3$. But every root of $W_0$ has modulus below three. Indeed for $|z|\ge3$, the root equation gives $|z|^{m_0}\le (1+2|z|^{D_0})/(|z|^{D_0}-2)\le7$, while $m_0\ge2$. If instead the norm is minus one, the other quadratic root is $-1/\beta$. Reciprocity up to sign of $W_0$ then makes $-\beta$ a root. As $m_0,D_0$ are odd, adding the equations at $\beta,-\beta$ gives $\beta^{N_0}=1$. This excludes both quadratic cases and proves (1) for arbitrary $g$.

The same reasoning applies to $N=2^a q^b$ for any odd prime $q$. Replace $3^h$ by the odd part of $g$ and $3/2$ by $\max(1,C_q)$. If $u=2$ and every residual order divides $g$, the normalized quadratic contradiction uses neither $q$ nor $b$. Thus every noncyclotomic factor in this case of one odd prime in the span satisfies
~~~math
                   H\ge\frac{3\ln5}{16\max(1,C_q)}.
~~~
In particular (1) holds for any odd prime $q$ for which $2$ is a primitive root modulo $q^2$, since then $C_q=q/(q-1)\le3/2$. The common divisor of the original exponents can grow arbitrarily.

The explicit implication (2) also holds for every $N=2^a v q^b$ with $v$ odd, $q$ an odd prime and $v\max(1,C_q)\le16$, still with arbitrary common factors of $m,D$. Choose an occurring order $r$ maximizing $j=v_q(r)$. Every order divides $v q^j$, and $q^j/f(r)\le\max(1,C_q)$. If $r\nmid g$, its orbit has multiplicity $2^a$ as above. If $r\mid g$ with $u=v_2(N/g)\ge3$, its nontorsion orbit has multiplicity $E\ge(3/4)2^a$ after torsion removal. In either case $k=2^a v q^j$ is a full residual period with $k/d\le(4/3)v\max(1,C_q)$. This gives $H\ge3\ln5/(16v\max(1,C_q))>3/160$, using $\ln5>8/5$. At $u=0,1$ no exceptional order $r\mid g$ can occur. In the remaining case $u=2$ and $r\mid g$, the same $k$ is at most $4vg$. Indeed the full-return estimate gives $d\ln5\le16vgH$. The house $R$ satisfies $g\ln R\le D\ln R\le\ln5$ by $R^N\le5 R^m$ in the host equation. Thus $d\ln R\le16vH$ and the house and measure inequality gives $160vH^2+6H\ge1$. Since $C_q\ge q/(q-1)>1$ the hypothesis implies $v\le15$. For $H\le3/160$ the quadratic left side would be at most $153/160<1$, completing the uniform estimate. [House and measure inequality](../../research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md)

## A bound from the odd orders alone

In this section $D,m$ may have any common divisor. Let $I\ge1$ and $0<\eta\le1$. Suppose at least $\eta d$ of the degree of $\bar P$, with its multiplicities, occurs on roots with odd order $r$ satisfying $r/f(r)\le I$. Then $H=\ln M(P)$ has a positive lower bound depending only on $I,\eta$.

Indeed choose a conjugate $z$ with $R=|z|$ equal to the house of a root $\alpha$ of $P$. Since $|z|>1$,
~~~math
                  R^N\le1+2R^D+2R^m\le5R^m .
~~~
Thus $D\ln R\le\ln5$. The integral house theorem gives $d\ln R\ge(\ln2)/4$, so $D/d\le4\ln5/\ln2$. Also
~~~math
                 \alpha^m=\frac{1+2s\alpha^D}{2s+\alpha^D}.
~~~
At $\alpha^D=-2s$ the numerator would equal $-3$ and the equation would be impossible. The projective height of this pair increases the absolute logarithmic height of $\alpha^D$ by at most $\ln 3$, using row sums at the infinite places and integral entries at all finite places. As $\mathrm h(\alpha)=H/d$, this gives
~~~math
            (m-D)H\le d\ln3,\qquad
            \frac{N}{d}\le \frac{\ln3}{H}+\frac{8\ln5}{\ln2}.        \tag{6}
~~~
Now $\bar P\mid T^N-1$. For $H\le1$, equation (6) gives the required schedule $N/d\le B/H$ in the divisor-cover theorem. Its hypothesis on the gcd degree is exactly the bounded-index assumption above. That theorem gives $H\gg_{I,\eta}1$. [Dimitrov's house theorem](https://annals.math.princeton.edu/articles/22975) · [Divisor-cover theorem and its proof](../2026-12-14/shortening-odd-prime-power-periods-in-signed-relations.md#one-period-with-arbitrarily-many-prime-divisors)

For example, write $L$ for the odd part of $N$. If $L/f(L)\le I$, then every $r\mid L$ has $r/f(r)\le I$, since the kernel of reduction from units modulo $L$ to units modulo $r$ has size at most $L/r$. The preceding theorem applies with $\eta=1$. If the odd primes dividing $N$ belong to a fixed finite set, the required $I$ is uniform even as every exponent varies. Indeed for each such $q$, the integer $f(L)$ is divisible by $q^{\max(0,v_q(L)-v_q(2^{f(q)}-1))}$. These powers for different $q$ are coprime. Multiplying them bounds $L/f(L)$ in terms of the fixed primes. Consequently the all-prime conclusion $Y_n(x)\ge \exp(cn)$ holds for these spans whenever $N\le A n$, with $c>0$ depending only on $A$ and the fixed primes. This corollary allows arbitrary common factors of $D,m$.

## An all-prime bound from the two exponent gaps

Here $g$ and the prime factorization of $N$ are arbitrary. If $c=N/D\le146$, every noncyclotomic factor of $W$ has $H>3/160$, giving (2) through span $31n$. More generally every fixed bound on $c$ gives a uniform positive lower bound on $H$.

Indeed $\bar P\mid T^N-1$, so the full-return inequality gives $d\ln5\le4NH$. At a conjugate of house $R$, put $t=R^D>1$. We have $t\le5$ and $t^{c-1}(t-2)\le1+2t$ by the host equation. Therefore
~~~math
              1\le(6+10d\ln R)H
                  \le 6H+40c\frac{\ln t}{\ln5}H^2 .
~~~
For $c\le63$ one may take $t\le5$. At $H=3/160$ the right side is then at most $639/640<1$. For $c>63$ we have $t\le 2001/1000$. Otherwise $t^{c-1}(t-2)>2^{62}/1000>11\ge1+2t$. The elementary comparison $(2001/1000)^{44}<5^{19}$ gives $\ln t/\ln5<19/44$. With $c\le146$ and $H\le3/160$ the upper bound is then $<1$, since $6(3/160)+40(146)(19/44)(3/160)^2<1$. This proves the all-prime bound without testing residue orders.

There is a necessary asymptotic in the range with $c$ unbounded. On any sequence of reflected nontorsion factors with $H\to0$,
~~~math
 \frac{D}{d}=O(H),\qquad \frac{mH}{d}\longrightarrow\ln2,\qquad
 \frac{N H}{d}\longrightarrow\ln2.                                  \tag{7}
~~~
The exterior conjugates also have a specified asymptotic count. If $v$ is the number of its exterior conjugates counted with multiplicity, then
~~~math
                \frac{D H}{v}\longrightarrow\ln2,\qquad
                \frac{vm}{dD}\longrightarrow1 .
~~~

For (7), the house inequality and $D\ln R\le\ln5$ give $D/d\le 10H\ln5/(1-6H)$ for $H<1/6$. Set $y=\alpha^D$. Then $\mathrm h(y)=DH/d\to0$. The two integral factors in
~~~math
                         (2s+y)(2s-\alpha^m)=3
~~~
give multiplication matrices in $\mathbb Z[\alpha]$ with product $3I$. Thus every Smith invariant of the first matrix divides three. Its determinant has absolute value $3^e$, where $e$ is its nullity modulo three. Polynomial division gives $e=\deg\gcd(\bar P,T^D-s)\le D$, here reducing modulo three. Since $\alpha^m$ is a unit and represents the projective ratio $(1+2sy)/(2s+y)$, its height is
~~~math
 \frac{mH}{d}
       =\frac1d\sum_\sigma\log\max\{|2s+\sigma y|,|1+2s\sigma y|\}
                       -\frac e d\ln3 .
~~~
The sum runs over all embeddings of $\mathbb Q(\alpha)$. Each embedding of $\mathbb Q(y)$ occurs equally often. The summand minus $\log^+|\sigma y|$ is a bounded continuous function on the Riemann sphere, since the two linear polynomials have no common zero. The average of the subtracted term is $\mathrm h(y)$. By equidistribution of nontorsion algebraic numbers of height tending to zero, the limit is the circle average of $\log|2s+e^{i\theta}|$, namely $\ln2$. This applies for each of the two signs. As $e/d\le D/d\to0$, the middle limit in (7) follows. The last uses $DH/d\to0$. [Bilu, *Limit distribution of small points on algebraic tori*](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf#page=1)

We already know $c\to\infty$. For any exterior conjugate $z$ put $w=z^D$. The identity $z^m=(1+2sw)/(2s+w)$ gives
~~~math
      \frac{|z|^{2m}-1}{|z|^{2D}-1}=\frac{3}{|2s+w|^2}\ge\frac{m}{D}.
~~~
The inequality on the left ratio follows from the tangent bound $u^{m/D}\ge1+(m/D)(u-1)$ for $u>1$. Hence every exterior conjugate has $|z|^D=2+O(\sqrt{D/m})$, uniformly. Summing logs over those conjugates gives $DH/v\to\ln2$. Division of the two limiting formulas gives $vm/(dD)\to1$. A hypothetical sequence of Salem factors must therefore have $D\sim(\ln2)/H$ and $m\sim dD$. In the positive real Salem case $s=-1$, since a positive exterior root cannot have its $D$th power close to $-2$.

## Removing common prime factors for arbitrary primitive spans

There is an absolute effective $C$ such that **every** nontorsion root $\alpha$ of any reflected host above satisfies
~~~math
                  \log M(\alpha)\ge C^{-1}\log M(\alpha^g),
                  \qquad g=\gcd(m,D).                                  \tag{8}
~~~
There is no restriction on the prime divisors of either $N$ or $g$. Hence a uniform positive height bound for primitive reflected triples implies one for all reflected triples, with a single absolute loss.

Indeed $\beta=\alpha^g$ is a zero of the primitive four-term host $W_0$ of width $N_0$. Its measure is at most $M(W_0)\le\|W_0\|_1=6$. The height calculation (6) for the primitive relation gives
~~~math
             N_0\,\mathrm h(\beta)
                   \le \ln3+(8\ln5/\ln2)\ln6 .
~~~
The sparse division-line theorem bounds the ratio of $\log M(\beta)$ to the least positive logarithmic measure on its rational power line in terms of the number of terms and $N_0\,\mathrm h(\beta)$ alone. The right side above and the term count four are absolute constants. Since $\alpha$ is on this line, (8) follows. [Sparse division-line theorem in the height-times-width form](../../research/lehmer-mahler-measure/a-sparse-division-line-gap-without-field-torsion-bounds.md#exponent-bounds-in-terms-of-height-times-width)

In particular for $N\le An$ the original prime-field word has a uniform positive exponential rate if the odd part $L_0$ of $N/g$ satisfies $L_0/f(L_0)\le I$ at fixed $I$, with $f(1)=1$. The bounded-index theorem applies to the primitive host, (8) transfers its gap to every original factor, and the following argument returns to the original multiplier. The primes in $g$ can vary freely. Taking the primitive odd prime divisors in a fixed finite set suffices.

## Transfer to the original binary word

For $n\le255$ successive additions of two-point sets give $Y_n\ge\min(p,n+1)>e^{n/55}$. Otherwise, suppose $g=(\ln Y_n)/n\le1/55$. The fixed-scale inverse theorem at this order supplies a nontorsion unit polynomial $P$ with $P(x)=0\bmod p$, $d\le(\ln p)/12$ and $H=\ln M(P)<3/160$. If $P$ does not divide $W$, its nonzero resultant with $W$ is divisible by $p$. But
~~~math
    \ln|\mathrm{Res}(P,W)|\le d\ln 6+NH
           \le(\ln p)(\ln6)/12+(31n)(3/160)<\ln p .
~~~
The strict inequality uses $\ln6<1.8$ and $(\ln p)/n>(255/256)\ln2>0.689$. Hence $P\mid W$, which contradicts (1) even for noncoprime $m,D$, or the stated lower bound for the other families. For either (5) or the bounded-index result, with fixed $A$, if the finite-field rates along a sequence tended to zero, the small-rate inverse would give marked polynomials with $d=o(n)$ and $H=o(1)$. The same resultant transfer at $N\le A n$ then contradicts the relevant uniform measure bound. In the bounded-index application with a hypothesis on only some of the residual degree, impose it on each noncyclotomic irreducible factor of the host. Consequently a positive exponential rate holds at all sufficiently large primes; the finite remaining eligible inputs have positive rate as well. The uniform estimate for primitive reflected triples at arbitrary spans remains open. [Fixed-scale inverse and constants](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word) · [Small-rate inverse](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)
