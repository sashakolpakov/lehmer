# When a short binary collision forces coverage at a power

Let $S_n(u)$ be the set of sums of subsets of $1,u,\ldots,u^{n-1}$ in $\mathbb F_p$. Write $L S_n(u)$ for its ordinary $L$-fold sumset. The multiplier $L$ permits digits from zero through $L$ at each site. Take $n=\lceil\log_2p\rceil$. A collision at $x$ is a nonzero polynomial $G$ with coefficients in $`\{-1,0,1\}`$ and $G(x)=0$. It involves cancellation between residue classes modulo $q$ if at least one $G_a(x^q)\ne0$ in the decomposition
```math
                     G(T)=\sum_{a=0}^{q-1}T^aG_a(T^q).
```
This can be tested by subtracting the two ordinary subset sums separately within each class of positions. Removing an initial power of $T$ and normalizing the leading sign preserve the condition at a nonzero $x$. Let $s$ be the degree after this normalization (the span of the collision), and let $w$ be the number of nonzero coefficients.

Fix a prime $q$. Suppose a collision at $x$ involves cancellation between classes modulo $q$, $2s\le n$, and $u=x^q$ has multiplicative order greater than $2s^2$. Put
```math
                       L=w^q+8s .                    \tag{1}
```
If even one residue is missing from $L S_n(u)$, there is a nontorsion algebraic unit $\gamma$ of degree at most $s$ with $M(\gamma)<2^{1/q}$. This is a finite implication with the displayed constants. In the other direction, the existence of a nontorsion unit of measure strictly below $2^{1/q}$ yields, after choosing a unit of least possible degree, one fixed collision, with fixed $s,w,L$, which passes this missing-residue test at a positive proportion of primes in every sufficiently large dyadic interval.

Consequently Lehmer's conjecture is equivalent to the following statement about subsets of prime cyclic groups. For some prime $q$, every binary collision with the stated order, span and cancellation conditions gives $L S_n(x^q)=\mathbb F_p$ for every sufficiently large prime $p$. The implication for each individual $q$ detects the specific threshold $2^{1/q}$. All tests need only the operation of addition on the sets of subset sums and the specified progression of powers.

## Representing residues by bounded digits

The polynomial $R(Y)$ having the $`q`$th powers of the complex roots of $G$ as its multiset of roots is monic integral, of degree $s$ and constant coefficient of absolute value one. The identity between $R(T^q)$ and the product of $G(\zeta T)$ over the $`q`$th roots of unity, up to a factor of absolute value one, gives $`\|R\|_1\le w^q`$ and $R(u)=0\bmod p$.

Use the free rank-$`s`$ abelian group $A=\mathbb Z[Y]/(R)$, put $b=Y\bmod R$, and let $\Lambda$ be the kernel of evaluation at $u$ from $A$ onto $\mathbb F_p$. It is a full lattice. In the real space of $A$ take the symmetric convex body
```math
               Z=\left\{\sum_{i=0}^{n-1}t_i b^i:\ |t_i|\le1\right\}.
```
It has interior since the initial $s$ powers are a basis. Write $\mu$ for the covering radius of $\Lambda$ in the norm defined by $Z$.

If $`2\mu+\|R\|_1\le L`$, every residue has a representation with digits through $L$. Indeed the image of the real boxes of coefficients centered at $L/2$, with half-width $`(L-\|R\|_1)/2`$, contains a representative of each coset of $\Lambda$ in $A$. This follows by covering the real space with lattice translates of $`(L-\|R\|_1)Z/2`$. For the representative obtained, let $V$ be the real polynomial of degree below $n$ supplied by the box and let $B$ be its integral representative of degree below $s$. Then $V-B=R C$ for a real polynomial $C$. Rounding the coefficients of $C$ to nearest integers changes each coefficient of $V$ by at most $`\|R\|_1/2`$ and preserves its class in the real space. It therefore gives integer digits in $[0,L]$ of degree below $n$. This also works for repeated roots of $R$.

For transference use the ellipsoid $E$ obtained as the image of the Euclidean unit ball of $\mathbb R^n$ under the same coefficient map. It has dimension $s$ and lies in $Z$. Its polar norm on a functional $\ell$ is $\big(\sum_{i<n}|\ell(b^i)|^2\big)^{1/2}$. Euclidean covering-radius transference after a linear change of coordinates gives
```math
        \mu(\Lambda,E)\min_{0\ne\ell\in\Lambda^*}
                   \left(\sum_{i\lt n}|\ell(b^i)|^2\right)^{1/2}\le s/2 .  \tag{2}
```
Since $\mu(\Lambda,E)\ge\mu$, a missing residue implies $`\mu(\Lambda,E)>(L-\|R\|_1)/2\ge4s`$. Hence there is a nonzero functional with $\big(\sum_{i<n}|v_i|^2\big)^{1/2}<1/8$, where $v_i=\ell(b^i)$. [Euclidean covering-radius transference](https://arxiv.org/abs/1907.09020)

Each $z_i=pv_i$ is integral because $pA\subseteq\Lambda$. Modulo $p$ these integers have the form $h u^i$ for a single $h\ne0$. Indeed $\ell\bmod\mathbb Z$ factors through $A/\Lambda$. If this character were trivial, all $v_i$ would be integers, hence zero, contrary to nonvanishing on the span of the first $s$ powers.

## Extracting a factor of measure below two

The readings $z_i$ extend bilaterally since $R$ is monic with unit constant coefficient. Their monic minimal recurrence $D$ divides $R$ in $\mathbb Z[Y]$ and has degree $1\le t\le s$. Its first recurrence equation implies $D(u)=0\bmod p$. Let $k=n-2t+1\ge1$ and take the two $t$-row Hankel matrices $U=(z_{i+j})$ and $V=(z_{k+i+j})$ with indices starting at zero. Minimality makes $U$ invertible: a dependence would give a shorter relation vanishing at $t$ consecutive shifts, which then propagates under $D$. The modular rank of $U$ is at most one, so $|\det U|\ge p^{t-1}$. The companion shift $C$ gives $V=C^k U$. Thus $\det(YU-V)$ has Mahler measure $|\det U|M(D)^k$. For $|Y|=1$ each column of $YU-V$ has Euclidean norm at most $`2p\|v\|_2`$. Hadamard's inequality yields
```math
          M(D)^{n-2t+1}\le p\left(2\|v\|_2\right)^t
                          < p(1/4)^t < 2^{n-2t+1}.
```
Here $p\le2^n$. Select an irreducible factor $Q$ of $D$ marked at $u$. It is a monic unit polynomial with $M(Q)<2$. It is nontorsion: for a cyclotomic factor of conductor $v$, the order of its reduction divides $v$, and $\varphi(v)\ge\sqrt{v/2}$. The order hypothesis therefore excludes a cyclotomic factor of degree at most $s$. [Hankel construction for modular progressions](../../solved-conjectures/research/lehmer-mahler-measure/recovering-a-common-integer-recurrence-from-one-narrow-orbit.md#one-survivor-supplies-the-polynomial)

Every root $\beta$ of $Q$ is the $`q`$th power of a root of $G$, since $Q\mid R$. If $Q(T^q)$ were irreducible, it would divide $G(T)$. Comparing coefficients by exponent modulo $q$ would then give $Q\mid G_a$ for all $a$, although one $G_a(u)\ne0$. Hence $Q(T^q)$ is reducible. For $F=\mathbb Q(\beta)$, the polynomial $T^q-\beta$ is reducible over $F$ by the tower formula for the degree of a root. Choose a root $\alpha$ of relative degree $1\le e<q$ and put $v=N_{F(\alpha)/F}(\alpha)$. Since $v^q=\beta^e$, Bézout gives a unit $\gamma\in F$ with $\gamma^q=\beta$. Then $\mathbb Q(\gamma)=F$, so $M(\gamma)^q=M(Q)<2$. This also describes how to extract the unit by factoring the polynomial of degree $s$ made from the submitted collision.

## Obtaining a fixed binary collision from a small unit

Choose a nontorsion unit $\alpha$ of least degree among those with $H=\log M(\alpha)<(\log2)/q$. Put $\beta=\alpha^q$. If $e=[\mathbb Q(\alpha):\mathbb Q(\beta)]>1$, the norm $a=N_{\mathbb Q(\alpha)/\mathbb Q(\beta)}\alpha$ has $a^q=\beta^e$. It is nontorsion and $\log M(a)\le H$: its absolute logarithmic height is $e$ times that of $\alpha$, and its degree is at most $\deg(\alpha)/e$. This contradicts least degree. Thus the field degrees agree and $\log M(\beta)=qH$.

Write $h(v)=\lim_{m\to\infty}\log |S_m(v)|/m$ in characteristic zero. The limit exists by concatenation and subadditivity. Lattice counting gives $h(\alpha)\le H$. The binary word fiber estimate gives $h(\beta)\ge I(qH)$ with $I(0)=0$, $I'(t)=(1-a^2)\mathop{\mathrm{arctanh}}(a)/a$ and $a=\sqrt{1-e^{-2t}}$. Since $I'(t)\ge e^{-2t}$, one has $I(t)\ge(1-e^{-2t})/2>t/2$ for $0<t\le\log2$ by concavity and the endpoint $3/8>(\log2)/2$. Consequently $h(\beta)>h(\alpha)$ even for $q=2$. [Finite binary fiber estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

If every binary collision at $\alpha$ vanished in every residue class of positions, the $q$ residue classes in a word of length $qj$ would give $|S_{qj}(\alpha)|=|S_j(\beta)|^q$ for all $j$. This contradicts the strict rate inequality. Choose one witnessing signed polynomial $G$. On the primes splitting completely in the fixed normal closure, all its relations reduce. The chosen nonzero partial sum remains nonzero outside the prime divisors of its fixed norm. The order condition excludes only finitely many more primes since $s$ is fixed and $\beta$ is nontorsion. These split primes have positive density in each sufficiently large dyad by Chebotarev. [Chebotarev density theorem](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf#page=3)

At all these primes the $L$-fold sumset has size at most $C_{\beta,L}(n+1)^{\deg\beta} M(\beta)^{n-1}$. Indeed at each embedding the sums with digits through $L$ have absolute value at most $Ln\max(1,|\sigma\beta|^{n-1})$. Count the points of the fixed lattice $\mathbb Z[\beta]$ in that product of intervals and disks by a bounded fundamental domain, then reduce modulo $p$. Since $qH<\log2$, the upper bound is $o(p)$, with $s,w,L$ all fixed. This proves the converse.

## Using parity alone at consecutive squarings

At one prime let $x_j=x^{2^j}$ for $0\le j\le k$, with $k\ge1$. At each $x_j$, $0\le j<k$, suppose two binary subset sums agree but their even-position contributions differ. Use a signed difference of span at most $s$ and weight at most $w$ for each such equality. Assume
```math
     2s\le n,\qquad \mathop{\mathrm{ord}}_p(x_k)>2s^2,
               \qquad w^{2s}2^s\lt p .
```
One missing residue at the last step,
```math
                 (w^2+8s) S_n(x_k)\ne\mathbb F_p ,
```
implies a nontorsion unit $\gamma$ of degree at most $s$ with $M(\gamma)<2^{1/2^k}$. Conversely the existence of any such small measure (without prescribing degree) produces a fixed chain of $k$ binary collisions and a missing residue on a positive proportion of primes in every sufficiently large dyad. Thus Lehmer is equivalent to a uniform bound on the number of consecutive squarings that can satisfy these finite tests. The final sumset is the only one whose coverage is tested.

Apply the preceding argument to the last collision to obtain a nontorsion polynomial $Q_k$ of degree at most $s$, marked at $x_k$, with $M(Q_k)<2$. For the descent, suppose $Q_j$ is already known, and let $G$ be the normalized signed difference at $x_{j-1}$. The polynomials $Q_j(T^2)$ and $G$ have a common root modulo $p$. If coprime in characteristic zero their nonzero resultant has absolute value at most $w^{2\deg Q_j} M(Q_j)^s<p$, by evaluating $G$ at all complex roots of the first monic polynomial. This contradicts divisibility by $p$. If $Q_j(T^2)$ were irreducible it would divide $G$, forcing the even and odd contributions to vanish separately. Thus for a root $\beta$ of $Q_j$ there is a square root in $\mathbb Q(\beta)$. Both square roots generate this same field, have degree $\deg Q_j$, and have Mahler measure $M(Q_j)^{1/2}$. The two corresponding monic irreducible factors exhaust $Q_j(T^2)$ by degree, counting multiplicities. At least one is marked at $x_{j-1}$ since their product vanishes there. Choose that factor as $Q_{j-1}$ and continue. This proves the claim uniformly in $k$.

For the converse choose a least-degree unit below the specified threshold. All its powers preserve its field: at any power a proper drop would give, by the same relative norm calculation, a smaller-degree nontorsion unit of no greater measure. Its first $k+1$ squared powers have log measures $2^j H$. For every successive pair the support-rate argument above at $q=2$ produces a fixed parity collision. Reduce all $k$ collisions simultaneously, avoiding their finitely many nonzero partial-sum norm divisors. The bounded digit alphabet at the last power misses a proportion tending to one of the prime field because $2^k H<\log 2$. All additional finite inequalities then hold for the fixed $s,w$.

Dobrowolski's bound gives the unconditional constraint
```math
              k\le 3\log_2\!\left(\frac{\log s}{\log\log s}\right)+O(1)
```
for large $s$. This follows from $\log M(\gamma)<(\log2)/2^k$ and the lower bound in degrees at most $s$, with bounded degrees handled by finiteness. The required upper bound independent of $s$ remains open. [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401)

Two successive squarings really can pass. Let $\tau$ be Lehmer's degree-ten Salem number. At $\tau$ use its minimal polynomial. At $\tau^2$ the second polynomial below is its minimal polynomial, obtained by taking the squares of the roots of the first:
```math
\begin{aligned}
 G_0(T)&=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1,
 \\ G_1(T)&=T^{10}-T^9-T^7+T^6-T^5+T^4-T^3-T+1 .
\end{aligned}
```
Each has weight nine, span ten, and an even-position contribution that differs from the full monic degree-ten polynomial. Its even contribution at the corresponding root is nonzero since a monic polynomial of degree ten vanishing there would have to coincide with the minimal polynomial. Salem powers preserve degree because the unique expanding conjugate stays distinct from every other conjugate after powering, giving relative degree one. Here $M(\tau^4)=\tau^4<2$, so at the reductions above the $161$-fold sumset at the fourth power misses a proportion tending to one of the residues. A verified three-step example would already give $M(\gamma)<2^{1/8}$. [Lehmer's polynomial and measure](https://annals.math.princeton.edu/wp-content/uploads/annals-v166-n2-p02.pdf#page=2)

## Full coverage for four unmatched terms at every odd prime stride

Under the original order, span and cancellation hypotheses, if $w\le4$ and $q$ is any odd prime, then $(w^q+8s)S_n(x^q)=\mathbb F_p$. The exponents of the unmatched terms are arbitrary. Here is how the uncertainty principle for a cyclic group of prime order enters.

Suppose a residue is missing and take $Q,\beta,\gamma,F$ as above, so $F=\mathbb Q(\beta)=\mathbb Q(\gamma)$ and $\gamma^q=\beta$. There is a root $\alpha=\zeta\gamma$ of $G$ with $\zeta^q=1$. Write $e=[F(\zeta):F]$. As $\mathbb Q(\alpha)$ contains $\alpha^q=\beta$, it equals $F(\zeta)$ and $M(\alpha)=M(\gamma)^e$. All $e$ conjugates of $\zeta$ over $F$ are zeros of
```math
                A(Z)=\sum_{a=0}^{q-1}\gamma^aG_a(\beta)Z^a .
```
This polynomial is nonzero since $G_a(u)\ne0$ for at least one $a$ and $Q(u)=0$. Let $b$ be its number of nonzero coefficients. The nonvanishing of every square minor of the complex Fourier matrix of prime order $q$ implies $e\le b-1$. Indeed any $b$ evaluations at distinct $`q`$th roots would give an invertible system in those $b$ coefficients. [Prime-order Fourier minors, Lemma 1.3](https://arxiv.org/pdf/math/0308286#page=3)

If $e=b-1$, the kernel of the evaluation system has dimension one and is defined over $\mathbb Q(\zeta_q)$ for a primitive $`q`$th root $\zeta_q$. The ratios of any two nonzero coefficients of $A$ are therefore in this cyclotomic field. If two of the corresponding residue classes each consist of a single signed monomial of $G$, they give $\gamma^{i-j}\in\mathbb Q(\zeta_q)$ up to sign for distinct exponents $i,j$.

This last possibility is excluded for every nontorsion unit with $M(\gamma)<\sqrt 2$. Indeed if a positive power $a$ of $\gamma$ lies in a cyclotomic field, then $a/\overline a$ is a unit all of whose conjugates have modulus one because conjugation commutes with the Galois group. By Kronecker it is torsion. Hence some $\gamma^N$ lies in a totally real field. The norm $v$ of $\gamma$ down to $\mathbb Q(\gamma^N)$ is a nontorsion totally real unit with $M(v)\le M(\gamma)$ by the relative norm identity above. Every conjugate $z$ of $v$ would satisfy $0<|1-z^2|<1$, contradicting the nonzero integer norm of $1-v^2$.

For $w\le4$ we have $b\le4$. If $e\ge3$, then $e=3$, $b=4$, and all four classes are singleton monomials, already excluded. Thus $e\le2$. When $q=3$ and $e=2$, all three classes must occur and at least two are singleton monomials, also excluded. We conclude that $M(\alpha)<2^{1/3}$ at $q=3$ and $M(\alpha)<2^{2/5}$ for every $q\ge5$. Both are below the plastic number, the real root $\theta>1$ of $T^3-T-1$. Smyth's theorem forces $\alpha$ to be reciprocal. [Smyth's nonreciprocal lower bound](https://doi.org/10.1112/blms/3.2.169)

A signed polynomial with at most four nonzero terms cannot have a reciprocal nontorsion root. For four terms write $G=A+BT^a+CT^b+DT^s$ with coefficients in $`\{1,-1\}`$ and $0<a<b<s$. A reciprocal root also annihilates the difference
```math
 G(T)-AD\,T^sG(1/T)=(BT^a+CT^b)(1-ABCD\,T^{s-a-b}).
```
A nontorsion root forces $s=a+b$ and $ABCD=1$, in which case $G=A(1+ABT^a)(1+AC T^b)$ itself has only torsion roots. For three terms $A+BT^a+DT^s$ the same subtraction gives $B(T^a-AD T^{s-a})$. The only exceptional identity is $s=2a$ and $AD=1$, when $T^a$ satisfies a cyclotomic quadratic. The binomial case is immediate. This contradiction proves full coverage.

For arbitrary weight the same argument gives a useful structural statement. If every nontorsion irreducible factor of $G$ is nonreciprocal, a hole forces $e> q\log_2\theta$ and at least $e+1$ occupied residue classes. Equality at $e+1$ actual nonzero classes precludes having two singleton monomials among those classes. This supplies coverage for a class of words of unbounded weight as well.

### A missing residue at stride two

At the prime $p=2^{127}-1$, take
```math
\begin{aligned}
 x&=39044413866529879294324972167649967304,
 \\ u&=x^2\bmod p=86709145768854365983294416802936929106 .
\end{aligned}
```
The identity $x^3=x+1$ is a binary collision involving three terms. Its even-position difference is $-1$. Here $s=w=3$, $n=127$, $L=33$, and $u^j\ne1\bmod p$ for $1\le j\le18$. One explicit missing residue is
```math
                    a=95279384692256241993021917952199662352 .
```
For $h=170005809215352257384610819952858224583$, exact modular arithmetic gives
```math
    ha\bmod p=(p-1)/2,\qquad
    \sum_{j=0}^{126}|[h u^j]_p|=1362853604558665350020769678916128628 .
```
Here brackets denote the centered integer representative. The displayed sum multiplied by $33$ is less than $(p-1)/2$, so no allowed integer digit vector represents $a$. This example verifies a strict difference between the prime stride two and all odd prime strides in the three- and four-term range.

## An exponential bound for ordinary binary sums

There is an absolute $c>0$ such that, for all sufficiently large $n$, the four-term theorem has the following stronger conclusion whenever $s\le cn/\log(2n)$:
```math
           w^q S_n(x^q)=\mathbb F_p,\qquad
                         |S_n(x^q)|\ge p^{1/w^q}.                        \tag{3}
```
In particular at stride three, for collisions on at most four unmatched positions, the ordinary subset sums have size at least $p^{1/64}$. The constant in the span bound is independent of the odd prime $q$. The proof uses the separation between integer and noninteger characters of the lattice quotient.

First every monic irreducible $Q\mid R$ marked at $u$ has $M(Q)\ge B$, where $B=\theta^{5/2}>2$ is absolute. Indeed the order hypothesis excludes torsion. The same mixed collision forces $Q(T^q)$ reducible, so there is $\gamma\in\mathbb Q(\beta)$ with $\gamma^q=\beta$, for a root $\beta$ of $Q$. If $M(\gamma)\ge\sqrt2$, then $M(Q)\ge 2^{q/2}>B$. Otherwise the Fourier argument bounds $e$ by one for $q=3$ and by two for $q\ge5$. The nontorsion root $\zeta\gamma$ of the signed polynomial on at most four sites is nonreciprocal, hence has measure at least $\theta$. Thus $M(Q)\ge\theta^3$ at $q=3$ and $M(Q)\ge\theta^{q/2}$ at $q\ge5$.

Use the Euclidean norm with unit ball $E$ above. For every $`\ell\in\Lambda^*\setminus A^*`$ its restrictions modulo one give a nonzero multiplier $h$. Its nonzero integral sequence $p\ell(b^i)$ has minimal recurrence $D\mid R$ of degree $t\le s$, and some factor of $D$ is marked at $u$. The Hankel estimate yields the following bound for its dual norm, without any smallness assumption on the readings:
```math
  \|\ell\|_*\ge\frac{1}{2}p^{-1/t}B^{(n-2t+1)/t}
                   \ge \frac{1}{2B^2}(B/2)^{n/s}.
```
For all $s\le cn/\log(2n)$ with a sufficiently small absolute $c$, this exceeds $10n$ for large $n$.

We show that every coset of $\Lambda$ in $A$ has a representative of Euclidean norm at most $1/4$. Give $A$ the probability proportional to $`\exp(-\pi\|a\|^2/\sigma^2)`$ with $\sigma=1/(4\sqrt n)$. In Poisson summation for a coset, all characters in $`A^*`$ have phase one. Relative to their sum, the total absolute contribution from the other characters is at most
```math
                p\,2^{s/2}\exp(-\pi\sigma^2(10n)^2/2)=o(1).
```
For details, factor out the displayed exponential from each nontrivial coset in $`\Lambda^*/A^*`$ and sum the remaining Gaussian at half the exponent. A Gaussian sum on a shifted lattice is at most its sum at zero shift by Poisson summation and positivity of the transformed Gaussian. Halving its exponent increases the zero-shift sum by a factor at most $2^{s/2}$, by Poisson summation once more. The two primal covolumes differ by the index $p$. The probability of any one coset is therefore at least $(1-o(1))/p$. The probability of $`\|a\|>1/4`$ is at most $2^{s/2}\exp(-\pi n/2)<1/(2p)$ by the same half-exponent estimate on $A$. Hence each coset meets $E/4$.

Such a representative has a real digit vector of Euclidean length at most $1/4$. Rounding modulo $R$ as above gives integer digits of absolute value at most $`\lfloor \|R\|_1/2+1/4\rfloor=\lfloor\|R\|_1/2\rfloor`$. Translating all the signed digit boxes by the same integer vector gives ordinary nonnegative digits through $`\|R\|_1\le w^q`$. This proves coverage. The cardinality bound in (3) follows from $|L S|\le |S|^L$. The argument supplies exponential growth in this family. Binary collisions with arbitrarily many unmatched positions remain outside its uniform bound.

### The ordinary sums at the original multiplier

For the original ratio $x$ one can omit the condition about residue classes. If $G(x)=0$ has $w\le4$ nonzero signed terms, $\mathop{\mathrm{ord}}_p(x)>2s^2$, and $s\le c' n/\log(2n)$ with sufficiently small absolute $c'>0$, then for every sufficiently large prime
```math
   2\lfloor w/2\rfloor\, S_{3n}(x)=\mathbb F_p,\qquad
         |S_n(x)|\ge p^{1/(6\lfloor w/2\rfloor)}\ge p^{1/12}.            \tag{4}
```
In particular three unmatched terms give exponent $1/6$. Use $R=G$ and $3n$ readings in the ellipsoid argument. Every marked irreducible factor is nontorsion by the order bound, is nonreciprocal by the signed polynomial calculation, and has measure at least $\theta$. Thus the dual gap is at least $(\theta^3/2)^{n/s}/(2\theta^2)$, exceeding $10n$ in the stated range. The same Gaussian and rounding proof gives symmetric digits of magnitude at most $\lfloor w/2\rfloor$. Translation gives the first equality. Splitting $3n$ binary positions into three consecutive blocks yields $|S_{3n}(x)|\le |S_n(x)|^3$ and hence (4).

A qualitative exponential bound also holds throughout the entire width $s<n$ under the usual eligibility condition $\mathop{\mathrm{ord}}_p(x)\ge n^2$. This follows from the earlier all-prime inverse estimate for ordinary words. If $|S_n(x)|\le p^\delta$ for a sufficiently small fixed $\delta>0$, the largest fiber has probability at least $p^{-\delta}$. The estimate provides a marked nontorsion irreducible polynomial and lifts every relation on four sites in this window. Its logarithmic Mahler measure can be made smaller than $\log\theta$ by choosing the absolute $\delta$ small enough. It would divide $G$, contradicting the signed polynomial calculation and Smyth's bound. The explicit exponent in (4) comes from the covering argument in the specified smaller span range. [All-prime lifting and the measure bound for its factor](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#consequence-for-the-gap)
