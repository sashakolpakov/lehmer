# Ordinary subset sums at powers that reduce to singular moduli

Let $p$ be a prime, $n=\lceil\log_2p\rceil$, and $x\in\mathbb F_p^\times$. Write $Y_n(x)$ for the number of distinct sums of subsets of $1,x,\ldots,x^{n-1}$ and $g=n^{-1}\ln Y_n(x)$. For a negative quadratic-order discriminant $D$, let $H_D$ denote the monic ring class polynomial of its complex $j$-invariants.

On a density-one set of primes, every $x$ for which $x^a$ is a supersingular $j$-invariant at some $1\le|a|\le n$ has $Y_n(x)\ge p^{1/2-o(1)}$. For any fixed $0<\kappa<1/8$, the same assertion holds through all $1\le|a|\le p^\kappa$. This includes every nonzero supersingular invariant $x$ itself. The estimate applies to the original binary word at $x$.

Suppose $H_D(x^a)=0$ modulo $p$ for some $1\le |a|\le n$. At **every** sufficiently large prime, under $\operatorname{ord}_p(x)\ge n$, a sequence with $g\to0$ must satisfy
~~~math
                   |D|\gg\frac{1}{g^2\ln^2(1/g)}.                       \tag{1}
~~~
If $x^a$ is the invariant of an elliptic curve with a cyclic self-isogeny of degree $N\ge2$ prime to $p$, there is such a $D$ with $|D|\le4N$. In particular (1) gives the same lower bound on $N$. Self-isogenies give a stronger degree obstruction than the one known for arbitrary pairs of powers. [Two distinct isogeny endpoints](ordinary-binary-collisions-at-the-two-ends-of-a-three-isogeny.md#intersecting-a-curve-with-its-image-under-inversion)

On a density-one set of primes there is a stronger estimate with **no order hypothesis**. For every fixed $0<\beta<2/3$, all $x$ with such a self-isogeny of degree $N\le p^\beta$ at some power $1\le|a|\le n$ satisfy
~~~math
                       Y_n(x)\ge p^{\,\max(1/2,1-3\beta/2)-o(1)}.                  \tag{2}
~~~
For any prescribed subpower cutoff $N\le p^{o(1)}$ the lower bound is $p^{1-o(1)}$. Here a single prime set works for every allowed multiplier, stride and degree for that cutoff. The estimates apply when a power of the given multiplier meets the specified locus.

## Ring class polynomials at arbitrary discriminants

Write $h_D=\deg H_D$. We use
~~~math
 h_D\ll \sqrt{|D|}\ln(2|D|),\qquad
 \ln\|H_D\|_1\ll \sqrt{|D|}\ln^2(2|D|).
 \tag{3}
~~~
The coefficient norm is the sum of absolute values. Enge's height theorem and class number bound give (3). Both estimates also follow directly for nonmaximal orders as below. [Enge, Theorem 1.2 and Section 4](https://arxiv.org/pdf/cs/0601104#page=2)

Indeed the ring class number formula expresses $h_D$ as $w_D\sqrt{|D|}L(1,\chi_D)/(2\pi)$, where $w_D\le6$ and $\chi_D$ is the possibly imprimitive quadratic character of discriminant $D$. This follows from the field class number formula and the conductor Euler factors. A nonprincipal periodic character modulo $|D|$ has partial sums of size at most $|D|$. Splitting at $|D|$ and using partial summation on the tail bounds its $L$-value by $O(\ln(2|D|))$. [Class numbers of imaginary quadratic orders, Cox, Theorem 7.24](https://www.math.utoronto.ca/~ila/Cox-Primes_of_the_form_x2%2Bny2.pdf#page=158)

For a reduced primitive form $[A,B,C]$ of discriminant $D$, $A\le X=\sqrt{|D|/3}$ and $|B|\le A$. Its CM point lies in the standard fundamental domain at imaginary part $\sqrt{|D|}/(2A)$. The expansion of $j$ at infinity and continuity on its compact complement there give $\ln(1+|j|)\ll1+\sqrt{|D|}/A$. Put $s\in\{0,1\}$ equal to the parity of $D$. Writing $B=2b+s$ gives the congruence $W(b)=0\bmod A$ for the monic quadratic $W(T)=T^2+sT+(s^2-D)/4$. Each allowed residue of $b$ occurs at most twice. If $\rho(A)$ is the number of these roots modulo $A$, then $\rho$ is multiplicative. At each rational prime $\ell$, with normalized Haar measure and $v_\ell(\ell)=1$,
~~~math
    \sum_{k\ge1}\frac{\rho(\ell^k)}{\ell^k}
       =\int_{\mathbb Z_\ell}v_\ell(W(t))\,dt\le\frac2{\ell-1}.
~~~
The equality follows by summing the probabilities of divisibility by $\ell^k$. Each of the two integral roots $z$ of $W$ in an algebraic closure contributes at most $1/(\ell-1)$ to the integral. For a real $u>0$, the condition $v_\ell(t-z)\ge u$ confines $t$ to at most one residue class modulo $\ell^{\lceil u\rceil}$ by the ultrametric inequality. Integrating in $u$ gives the bound. The Euler product restricted to $\ell\le X$ now gives
~~~math
 \sum_{A\le X}\frac{\rho(A)}A
     \le\prod_{\ell\le X}\left(1+\frac2{\ell-1}\right)
     \le\prod_{\ell\le X}(1-1/\ell)^{-2}\ll\ln^2(2X)
~~~
by Mertens' theorem. Multiplying $1+|j|$ over the $h_D$ reduced forms bounds $\|H_D\|_1$ and gives (3). This argument allows primes dividing the conductor inside $A$. [Mertens' prime product](https://mathworld.wolfram.com/MertensTheorem.html)

## A nonzero norm at the original prime

For $g\to0$ the all-prime inverse theorem gives a nontorsion algebraic unit $\alpha$ whose minimal polynomial vanishes at $x$ modulo $p$. Write $d=[\mathbb Q(\alpha):\mathbb Q]$, $H=\ln M(\alpha)$, and $L=\ln(1/g)-\ln\ln(1/g)-C_0$. An absolute constant $C_0$ can be chosen so that
~~~math
                      H+(d/n)L\le g+O(g^3).
~~~
The number $H_D(\alpha^a)$ is a nonzero algebraic integer for every nonzero $a$: the power is a unit, and no singular modulus is an algebraic unit. Its norm is divisible by $p$, by evaluating the order $\mathbb Z[\alpha,\alpha^{-1}]$ at $x$. At the archimedean places its log norm is at most $d\ln\|H_D\|_1+|a|h_D H$, using $M(\alpha^{-1})=M(\alpha)$. Thus
~~~math
 \frac{\ln p}{n}\le(g+O(g^3))
        \max\left\{\frac{\ln\|H_D\|_1}{L},\frac{|a|h_D}{n}\right\}.
 \tag{4}
~~~
This bound is uniform even when $D$ and $a$ vary, and $\ln p/n\to\ln2$. For $|a|\le n$ and $|D|\le g^{-2}$, (3) bounds the maximum by $O(\sqrt{|D|}\ln(1/g))$. For $|D|>g^{-2}$ conclusion (1) already holds. [Bilu, Habegger and Kühne, *No singular modulus is a unit*](https://arxiv.org/abs/1805.07167) · [All-prime inverse estimate, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

## The diagonal of the modular polynomial

Over $\mathbb C$, every root $j_0$ of $\Phi_N(T,T)$ is the invariant of an elliptic curve admitting a cyclic self-isogeny of degree $N$. Such an endomorphism is non-scalar for $N\ge2$, since a scalar map of degree greater than one has noncyclic kernel. It generates an order of discriminant $t^2-4N<0$, where $t$ is its integer trace. The full endomorphism order contains that order with some finite index $f$, so its discriminant is $D=(t^2-4N)/f^2$. By the main theorem of complex multiplication these $j$-invariants have minimal polynomial $H_D$. Hence the diagonal polynomial is an integer constant times a product of monic $H_D$, all with $|D|\le4N$. [Ring class polynomials and CM conjugates, Sutherland, Theorem 22.1](https://math.mit.edu/classes/18.783/2017/LectureNotes22.pdf)

To see why $p\nmid N$ suffices for this factorization to detect every modular root, use the product of $j(q)-j(\zeta_c^u q^{v/c})$ over $vc=N$, $0\le u<c$, $\gcd(v,u,c)=1$. It is $\Phi_N(j(q),j(q))$. From $j(q)=q^{-1}+744+O(q)$ each leading coefficient for $v\ne c$ is a root of unity up to sign. For $v=c$ we have $N=c^2$ and $c>1$. Here the product of leading coefficients is $\prod_{(u,c)=1}(1-\zeta_c^{-u})$, the value of the $c$th cyclotomic polynomial at one. Every prime factor divides $c$, by the cyclotomic factorization of $(T^c-1)/(T-1)$ at one. In particular the product has a nonzero leading term. Its coefficient is also the integer leading coefficient of $\Phi_N(T,T)$, as $j(q)$ has leading coefficient one. Thus every rational prime dividing the constant in the factorization divides $N$. For $p\nmid N$ a cyclic self-isogeny at $x^a$ implies $H_D(x^a)=0\bmod p$ for one of the indicated discriminants. [Product over cyclic sublattices, Breuer, Gijón Gómez and Pazuki](https://doi.org/10.1112/plms.70020)

## The cost of a collision over a prime interval

For any prescribed $B_n\ge3$ and $\omega_n\to\infty$, there is a density-one prime set such that every $x$ having $H_D(x^a)=0$ for $|D|\le B_n$ and $1\le|a|\le n$ satisfies
~~~math
 Y_n(x)\ \ge\ K_n(x)\ \ge\
 \frac{p}{\omega_n n^2 B_n^{3/2}\ln(2B_n)(\ln(2n)+\ln(2B_n))}.
 \tag{5}
~~~
Here $K_n(x)$ is the reciprocal collision probability for two independent uniform binary words. The first inequality is Cauchy–Schwarz. The maps $x\mapsto x^{-1}$ and word reversal preserve the collision probability because $x^{n-1}\sum_{j<n}e_j x^{-j}=\sum_{j<n}e_{n-1-j}x^j$. It therefore suffices to control all positive strides for all multipliers.

Take two independent binary words and let $F$ be their difference polynomial. On $F\ne0$ all its nonzero complex roots are algebraic units, by removing its initial monomial and adjusting the sign to make it monic with unit constant coefficient. For $D\ne-3$ the roots of $H_D(T^a)$ are nonzero and none is an algebraic unit, by the singular-unit theorem. The exceptional $H_{-3}(T)=T$ has no admissible modular root. Consequently each $R=|\operatorname{Res}(F,H_D(T^a))|$ is a positive integer. From $\|F\|_1\le n$, $\deg F<n$ and $M(H_D(T^a))=M(H_D)$ we have
~~~math
             \ln R\le a h_D\ln n+n\ln\|H_D\|_1 .
~~~
Any prime where $F$ and $H_D(T^a)$ share a root divides $R$. On the interval $2^{n-1}<p\le2^n$ the number of such primes is at most $\ln R/((n-1)\ln2)$. Summing this count over $a\le n$, $|D|\le B_n$ and averaging over all nonidentical word pairs with their original probabilities bounds the sum by
~~~math
         O\left(n B_n^{3/2}\ln(2B_n)(\ln(2n)+\ln(2B_n))\right).
~~~
For a prime violating (5), choose one offending multiplier and its discriminant and stride, inverting the multiplier if necessary. Its probability of a collision with *different* words is $1/K_n(x)-2^{-n}$, at least $(Q_n-1)2^{-n}$ where $Q_n$ denotes the full denominator on the right in (5). This probability counts toward the preceding sum. There are $\asymp 2^n/n$ primes in the interval, so the fraction violating (5) is $O(1/\omega_n)$. Summing dyadic intervals gives natural density zero for the exceptions, including cutoffs inside an interval by comparison with the preceding full interval. For the exponent $1-3\beta/2$ in (2) take $B_n=4\cdot2^{\beta n}$ and, for instance, $\omega_n=n$. The same calculation works with $\ln B_n=o(n)$. The existence of a suitably small self-isogeny or CM discriminant at one power of every eligible multiplier remains open.

## Excluding small supports with a catalogue of unit polynomials

Fix $\beta,\kappa\ge0$ with $3\beta/2+2\kappa<1$. Take any prescribed bounds $B_n\ge3$, $A_n\ge1$ with $B_n\le 2^{\beta n+o(n)}$ and $A_n\le 2^{\kappa n+o(n)}$. Then on a density-one set of primes,
~~~math
 H_D(x^a)=0\pmod p,\quad |D|\le B_n,\quad 1\le|a|\le A_n
 \qquad\Longrightarrow\qquad Y_n(x)\ge p^{1/2-o(1)}.                 \tag{6}
~~~
There is no condition on the order of $x$.

To prove (6), fix $0<\delta<1/2$. Off a density-zero set of primes the fixed-rate inverse theorem supplies, for every $x$ with order greater than $(\log_2 p)^2$ and $Y_n(x)\le p^\delta$, a monic irreducible polynomial $P$ with $P(x)=0\bmod p$, all roots algebraic units, degree at most $n$ and Mahler measure bounded in terms of $\delta$ alone. The list of all such $P$ in the dyadic prime interval has size $2^{o_\delta(n)}$. Include also the cyclotomic polynomials of indices $1\le r\le n^2$. They cover every smaller order and have degree at most $n^2$ and measure one. [Fixed-rate inverse and the bounded-measure catalogue](the-original-binary-rates-after-testing-every-short-rational-translate.md#varying-the-original-multiplier-and-taking-the-infimum)

As before, take $a>0$ by inverting $x$ when needed. For every listed polynomial $P$, the singular-unit theorem gives $\operatorname{Res}(P,H_D(T^a))\ne0$. Its log absolute value is at most
~~~math
             (\deg P)\ln\|H_D\|_1 + a h_D\ln M(P).
~~~
If the two polynomials share a root at $x$ modulo $p$, their resultant is divisible by $p$. Summing its log absolute value over the entire list, all $|D|\le B_n$ and all $1\le a\le A_n$, gives at most $2^{(3\beta/2+2\kappa)n+o_\delta(n)}$ by (3). Thus the extra primes discarded on this interval have vanishing relative density. All remaining multipliers meeting the displayed CM condition have $Y_n(x)>p^\delta$. Taking a sequence $\delta\uparrow1/2$ on successive dyadic tails where the discarded fractions tend to zero gives a single density-one set with (6). At strides at most $n$, combining (5) and (6) proves (2).

A finite collection of rational singular moduli $c$ can be used as additional origins, for example $c=1728$. In (1), (5) and (6) one may replace $x^a$ by $c+x^a$ or $c-x^a$. Each $c$ is an integer and the nonzero roots of $H_D(c\pm T)$ are, up to a sign, differences of distinct singular moduli. Li proved that none of these differences is an algebraic unit. Remove any power of $T$ dividing the translated polynomial and normalize the leading sign. Its degree is at most $h_D$ and its coefficient norm is at most $(1+|c|)^{h_D}\|H_D\|_1$. The same upper bounds (3), with constants depending on the fixed origins, and the same three nonvanishing arguments apply. [Li, *Singular units and isogenies between CM elliptic curves*](https://arxiv.org/abs/1810.13214)

## Supersingular invariants in the prime field

Kaneko proved that for each supersingular $j$-invariant in $\mathbb F_p$ there is a negative order discriminant of absolute value at most $(4/\sqrt3)\sqrt p$ whose class polynomial vanishes there modulo $p$. Apply (6) with $\beta=1/2$ and any fixed $0<\kappa<1/8$. This proves $Y_n(x)\ge p^{1/2-o(1)}$ simultaneously whenever one of $x^a$, $1\le|a|\le p^\kappa$, is supersingular. The assertion also holds for the fixed translated origins above whenever the corresponding invariant is nonzero after subtracting its origin, as is automatic here. In particular, a sequence of multipliers with $Y_n(x)\le p^{1/2-\epsilon}$ for fixed $\epsilon>0$ on these primes has only ordinary invariants along this entire segment of powers and its fixed CM translates, for all sufficiently large $p$. [Kaneko, *Supersingular $j$-invariants as singular moduli mod $p$*, Theorem 1](https://www2.math.kyushu-u.ac.jp/~mkaneko/papers/06supersingular_j_invariants.pdf#page=1)

In fact most multipliers miss these supersingular values throughout the stated window. From (3) and Kaneko, the number of possible supersingular residues is $O(p^{3/4}\ln p)$, by summing the degrees of the class polynomials. Each fixed nonzero exponent $a$ has at most $|a|$ preimages per residue. Even after the finitely many translations, at most $O(p^{3/4+2\kappa}\ln p)=o(p)$ multipliers hit the union. For the uniform exponential-growth question it suffices to treat multipliers whose powers and translates all give ordinary invariants in this window.

## A density-one reduction at the endpoint

Fix a finite set $\mathcal C$ of rational singular moduli, including zero, and a constant $L>0$. A positive uniform Mahler gap for nontorsion algebraic units is equivalent to the following assertion solely in prime fields. There exist $\epsilon>0$ and a density-one set of primes such that $Y_n(x)\ge p^\epsilon$ for every multiplier satisfying
~~~math
 \sqrt p<\operatorname{ord}_p(x)\le(p-1)/2,\qquad
 c\pm x^a\ \text{is ordinary for every }c\in\mathcal C
       \text{ and every integer }0<|a|\le Lp^{1/8}.
 \tag{7}
~~~
One may also require ordinarity for the additional strides $a=\pm2^j$ with $j\ge0$ and $2^j\le Lp^{1/4}$. This criterion concerns the multipliers missing the supersingular locus up to the **endpoint**. The unconditional bound (6) for multipliers meeting that locus used a strict exponent inequality.

For the forward implication the all-prime inverse estimate preceding (4) gives $H\le g+O(g^3)$ at a nontorsion unit whenever $g\to0$ and $\operatorname{ord}_p(x)\ge n$. A positive gap excludes such a sequence, including in (7). We prove the converse by exhibiting a positive lower proportion of rational primes for a fixed unit of sufficiently small log measure.

The estimate that removes a logarithmic loss at the endpoint is
~~~math
                     \sum_{|D|\le Z} h_D\ll Z^{3/2}.                    \tag{8}
~~~
Indeed each class has a reduced positive definite form $[A,B,C]$ with $|B|\le A\le C$ and $4AC-B^2\le Z$. Then $A\le\sqrt{Z/3}$ and $C\le(Z+A^2)/(4A)\le Z/(3A)$. For each $A$ there are at most $2A+1$ choices for $B$ and at most $Z/(3A)$ positive choices for $C$. Summing over $A$ proves (8), even when imprimitive forms and boundary repetitions are included.

Let $\alpha$ be a fixed nontorsion unit, put $K=\mathbb Q(\alpha)$, $d=[K:\mathbb Q]$, $H=\ln M(\alpha)$, and take $E=K(\sqrt\alpha)$. Write $e=[E:K]\le2$. For a degree-one prime ideal $\mathfrak q$ of $E$ above an odd rational prime $p$, let $x$ be the reduction of $\alpha$. It is a nonzero square, so its order divides $(p-1)/2$. In the dyad $X<p\le2X$ the sum of $\ln p$ over these ideals is $X+o_E(X)$ by the prime ideal theorem for the fixed field. Ideals of residue degree at least two contribute $O_E(\sqrt X\ln X)$ to the weighted count of prime ideals with norms at most $2X$. [Prime-ideal count and square reductions](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md#putting-roots-in-the-order-interval)

Ideals giving $\operatorname{ord}_p(x)\le\sqrt p$ contribute at most
~~~math
      e\sum_{1\le j\le\sqrt{2X}}(d\ln2+jH)
          \le eHX+O_{E,\alpha}(\sqrt X).
~~~
Charge each ideal at its exact order to the integer norm of $\alpha^j-1$ from $E$. Distinct degree-one ideals dividing this element each contribute one factor $p$ to its absolute norm, including when they lie over the same rational prime.

For the supersingular exclusions, take $Z=(4/\sqrt3)\sqrt{2X}$. Let $S_X$ consist of the positive integers through $L(2X)^{1/8}$ together with powers of two through $L(2X)^{1/4}$. Thus $|S_X|=O_L(X^{1/8})$ and $\sum_{a\in S_X}a=O_L(X^{1/4})$. For each $a\in\pm S_X$, $c\in\mathcal C$, both signs, and $|D|\le Z$, put $u=H_D(c\pm\alpha^a)$. It is a nonzero algebraic integer by Li's difference-of-singular-moduli theorem. The triangle inequality at the archimedean places gives
~~~math
 \ln|N_{E/\mathbb Q}u|
   \le e\left[d\big(\ln\|H_D\|_1+h_D\ln(1+|c|)\big)+|a|h_DH\right].
~~~
If a tested translate is supersingular at $\mathfrak q$, Kaneko's theorem puts that ideal in the divisor of at least one such $u$. Sum the displayed log norms. The terms involving $d$ are $O_{E,\mathcal C,L}(X^{7/8}\ln^2(2X))$ by (3). The height terms are $O_{\mathcal C,L}(HX)$ by (8) and $e\le2$. The coefficient of $HX$ is independent of both $\alpha$ and its degree. The argument works for any common dyadic envelope of positive strides with sum $O_L(X^{1/4})$: distinct positive strides then number $O_L(X^{1/8})$.

If a positive uniform gap fails, choose $\alpha$ with $H$ so small that the coefficient times $H$ in the two exclusions combined is below $1/4$. After fixing this unit and taking $X$ sufficiently large, at least $X/2$ in prime-ideal weight remains. Each rational prime supports at most $[E:\mathbb Q]$ ideals, so a positive lower proportion of rational primes in every large dyad has at least one root $x$ obeying (7), including the optional power-of-two tests. Reduction preserves every native equality of binary words, and conjugate-coordinate packing gives $Y_n(x)\le (6n)^d e^{nH}$. Consequently $\ln Y_n(x)/\ln p\le H/\ln2+o_\alpha(1)$ there. Taking $H$ also below $\epsilon\ln2/2$ contradicts (7)'s proposed growth bound on any density-one set of primes. This proves the equivalence. The positive lower bound on $Y_n$ for the remaining ordinary invariants is open. [Native binary packing bound](the-first-drop-as-a-ratio-of-two-theta-coefficient-counts.md#what-a-short-binary-collision-supplies)
