# What a binary difference and its reversal isolate

Subtract two independent uniform binary words of width $n$ to form $F$. Its coefficients independently take values $-1,0,1$ with probabilities $1/4,1/2,1/4$. Write $`F^*(T)=T^{n-1}F(1/T)`$. For nonzero $F$ let $J(F)$ be the monic gcd of $`F,F^*`$ after stripping every power of $T$ and every cyclotomic factor. Multiplicities are retained. Events specifying $J(F)$ require $F\ne0$.

For a fixed monic reciprocal irreducible nontorsion unit polynomial $P$, suppose there is at least one nonzero polynomial with coefficients in $`\{-1,0,1\}`$ divisible by $P$. Let $G_P$ be the noncyclotomic part of the monic gcd of all such polynomials, again stripping powers of $T$. Write $\rho_n(P)=\Pr(P\mid F)$, including zero differences. For all sufficiently large $n$,

```math
 e^{-C_P(\log n)^4}\rho_n(P)\ \le\ \Pr(J(F)=G_P)\ \le\ \rho_n(P).             \tag{1}
```

This identifies exactly what can be recovered from one difference and its reversal at the exponential rate of a single collision. For instance, if $P$ itself has coefficients in $`\{-1,0,1\}`$ then $G_P=P$. The general fixed-source estimate allows extra mandatory factors and multiplicities, and its constant depends on a finite family of signed relations for $P$.

There is a separate uniform conclusion at varying degree. Put $m(d)=\lceil d(\log(2d))^4\rceil$. If Lehmer's conjecture fails, there are degrees $d\to\infty$ and reciprocal degree-record polynomials $P$ of degree $d$ with $H=\log M(P)\to0$ such that

```math
                \Pr(J(F)=P)=\exp[-(1+o(1))m(d)H],\qquad n=m(d).             \tag{2}
```

Consequently Lehmer's conjecture is equivalent to uniform exponential decay, in $m(d)$, of the probability that $J(F)$ is a single simple irreducible of degree exactly $d$ at that width. The statistic takes two fair masks as input. The proof of (2) avoids the source-dependent constant in (1).

## Varying the distance between two blocks

For a nonzero polynomial $A$ its span is the highest exponent with a nonzero coefficient minus the lowest such exponent. Write $`A^\#(T)=A(T^{-1})`$. For signed polynomials $A,B$ each fitting within width $n$ form

```math
         F_j=A+T^j B,\qquad C=A A^\#-B B^\# .                              \tag{3}
```

A common nonzero root $z$ of $`F_j,F_j^*`$ satisfies $A(z)=-z^jB(z)$ and $A(z^{-1})=-z^{-j}B(z^{-1})$. Multiplication gives $C(z)=0$. The largest exponent in $`A A^\#`$ equals the span of $A$, with nonzero coefficient. Thus unequal spans imply $C\ne0$.

If $C\ne0$, then $T^{n-1}C$ is integral, has degree at most $2n-2$, and has modulus at most $2n^2$ on the unit circle. Its logarithmic Mahler measure is at most $\log(2n^2)$. Every noncyclotomic irreducible unit factor of degree at most $2n$ has logarithmic measure at least $c(\log(2n))^{-3}$ for an absolute $c>0$ by Dobrowolski, treating bounded degrees separately. All integral primitive factors have nonnegative logarithmic Mahler measure. Multiplicativity thus bounds the number of eligible irreducibles of $C$ by $O((\log(2n))^4)$, even with multiplicity. The same bound applies to the eligible factors of a single nonzero signed block of width $n$. [Dobrowolski's degree bound](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/34/4/102213/on-a-question-of-lehmer-and-the-number-of-irreducible-factors-of-a-polynomial)

Suppose the stripped noncyclotomic gcd of $A,B$ is $G$, and $G$ is reciprocal up to sign. For every shift making the two signed blocks disjoint, $G$ divides both $F_j$ and its reversal. At most $O((\log(2n))^4)$ such shifts can give $J(F_j)\ne G$, regardless of the gap range. Indeed, all nonzero roots of $F_j$ are algebraic units because its two extreme coefficients are signs. For any candidate irreducible $R$ of $C$ having a nontorsion unit root $z$, let $v=\min(v_R(A),v_R(B))$. Testing whether $R^{v+1}\mid F_j$ gives

```math
          (A/R^v)(z)+z^j(B/R^v)(z)=0.                                       \tag{4}
```

At least one of the two evaluated coefficients is nonzero. Equation (4) holds for at most one integer $j$ since $z$ has infinite multiplicative order. If $J(F_j)$ has an excess irreducible, that factor must divide $C$ by (3), and (4) must hold for that shift. The counting argument ranges over irreducible polynomials, so conjugate roots do not multiply the bound.

For a finite example take $P=T^4-T^3-T^2-T+1$, $A=P(1-T^5)$ and $B=P(-1-T^5+T^{10})$. These are signed blocks with gcd $P$ and different spans. At $j=10$ the whole word is $P(T)P(T^5)$, so its reciprocal gcd contains an additional nontorsion factor. At each of the shifts $11$ through $17$ the full monic gcd is precisely $P$, by the Euclidean algorithm in $\mathbb Q[T]$.

## One long random block for a fixed source

A finite list of nonzero signed relations $W_1,\ldots,W_t$ for $P$ has stripped gcd $G_P$. To see this, take a first relation and minimize the multiplicity of each of its finitely many noncyclotomic factors over all relations. Choose a witness attaining each minimum. Translate by powers of $T$ to give every witness a nonzero constant coefficient. Since $P$ is reciprocal, reversing a trimmed signed relation gives another signed relation. Therefore $G_P$ is reciprocal up to sign, including multiplicities.

Let $g=\lceil K(\log(2n))^4\rceil$ for a sufficiently large absolute constant $K$. Reserve the last $k=O_P(g)$ positions of the word. Use the other $a=n-k$ positions for a fresh ordinary random difference $A$. The short block $B$ consists of the $t$ witnesses, one in each of $t$ disjoint slots. A slot for $W_i$ allows a start shift $s_i$ independently uniform in $`\{0,\ldots,g\}`$. Give the finished short block an additional independent global shift $j=a+u$, $0\le u\le g$. For example, with $w_i=1+\deg W_i$ one can take $k=g+\sum_i(w_i+g)$, concatenate slots of widths $w_i+g$, and fill every unused position with zero. For any shifts these prescriptions specify exactly $k$ digits of the actual word with probability at least $4^{-k}$, independently of $A$.

Fix a nonzero long block $A$ divisible by $P$. Every such block and every witness is divisible by $G_P$. For each noncyclotomic $R\mid A$ whose multiplicity in $A$ exceeds $v=v_R(G_P)$, there is at least one witness $W_i$ with $v_R(W_i)=v$. Condition on all shifts except $s_i$. Evaluating $B/R^v$ at a root of $R$ gives a fixed term plus a nonzero coefficient times $z^{s_i}$. There is at most one shift which makes this zero. The number of relevant $R$ is $O((\log(2n))^4)$ by the factor count. A union bound shows that the stripped gcd of $A,B$ equals $G_P$ with probability at least $3/4$ over the internal shifts, for $K$ sufficiently large.

If $A$ has span greater than $k$, it exceeds the span of every short block. Thus $C\ne0$, and the global shift eliminates every excess factor of the reciprocal gcd with probability at least $3/4$ conditional on success for the internal shifts. The chance of success for both shift choices exceeds $1/2$.

For completeness, $\rho_a(P)$ decreases with $a$. The collision probability is the squared $\ell^2$ norm of the distribution of one binary endpoint, and adjoining an independent bit convolves that distribution with a probability measure. It is also supermultiplicative by concatenation of two collisions. A fixed signed relation of width $w$ supplies a nonidentical colliding pair, so $\rho_w(P)>2^{-w}$. Repeating this block shows $\rho_a(P)\ge c_P\exp[-(\log2-\delta_P)a]$ for some $\delta_P>0$. The unconditional probability that $A$ is zero or has span at most $k$ is at most $(a+1)2^{-a+k+1}$, by requiring all nonzero digits to lie in one interval of width $k+1$. This is $o(\rho_a(P))$.

For each fixed combination of shifts the actual product law therefore dominates the probability of success under its prescribed suffix by a factor $4^{-k}$. Averaging this inequality over shifts gives $\Pr(J(F)=G_P)\ge4^{-k}(1-o(1))\rho_a(P)/2$. Since $\rho_a(P)\ge\rho_n(P)$ and $P\mid G_P$, this proves both inequalities in (1).

## Matching the exponent as the degree varies

Assume Lehmer fails. Choose degree records $P$ with $H\to0$ such that all nontorsion unit polynomials irreducible of degree at most $m=m(d)$ have logarithmic measure at least $(1-o(1))H$, and $d\log(2m+1)=o(mH)$. The record selection and the two block estimates used below are proved in the preceding note. Smyth's bound makes these $P$ reciprocal eventually. Fix $g=\lceil K(\log(2m))^4\rceil$, $a=\lfloor m/3\rfloor$, $b=m-a-g$. Take independent random differences $A,B$ of lengths $a,b$ and assemble $F_j=A+T^jB$ for $a\le j\le a+g$. Each shift prescribes exactly $g$ zero coefficients in the width-$`m`$ word, with probability $2^{-g}$. [Degree records and binary collision estimates](which-factor-two-ordinary-binary-collisions-recover.md#choosing-record-degrees-where-all-competing-factors-are-too-large) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

At lengths $l=a,b$ the bound on the number of binary endpoints gives $\rho_l(P)\ge(2l+1)^{-d}\exp[-(l-1)H]$. Conditional on both blocks being collisions, $A$ is nonzero with probability tending to one. Fix such an $A$. If the stripped common gcd has an excess irreducible $R$, including a repeated $P$, then $PR\mid B$ for one of at most $a$ candidates dividing $A$. The binary remainder estimate at $PR$, whose log measure is at least $(2-o(1))H$, gives conditional probability at most $\exp[-(2-o(1))bH]/\rho_b(P)$ for each candidate. Their sum tends to zero. Also $B=0$ or $`\mathop{\mathrm{span}}(B)\le a`$ has unconditional probability at most $(b+1)2^{-b+a+1}$, which is $o(\rho_b(P))$. Thus, conditional on both collisions, with probability $1-o(1)$ the stripped common gcd is exactly $P$ and $C\ne0$.

For these block pairs at least half of the $g+1$ shifts give $J(F_j)=P$ by (3)–(4). Averaging over shifts into the actual width-$`m`$ law gives

```math
 \Pr(J(F)=P)\ge 2^{-g-1}(1-o(1))\rho_a(P)\rho_b(P)
                  \ge \exp[-(1+o(1))mH],
```

since $g=o(mH)$. For the reverse inequality $J(F)=P$ implies $P\mid F$. The binary remainder estimate at $P$ gives $\rho_m(P)\le\exp[-m I(H)]$ with $I(H)=H+O(H^2)$ from the same note. This proves (2), including the coefficient one in the exponent. It also gives $\Pr(J(F)=P\mid P\mid F)\ge\exp[-o(mH)]$ on this sequence. This conditional lower bound need not tend to one.

## The uniform upper bound under a Mahler gap

Suppose all nontorsion units have logarithmic measure at least $h>0$. The reflected-pair argument for random polynomials gives $\Pr(J(F)\ne1,\ F\ne0)\le Cn\exp[-cn\min(1,h)]$ for the present difference law as well. Here are the changes in the conditioning step. Reveal $s_i=c_i+c_{n-1-i}$ in the reflected pairs, and the middle coefficient when present. Their values determine $`F+F^*`$. Its probability of vanishing identically is at most $(3/8)^{\lfloor n/2\rfloor}$. Otherwise it has fewer than $n$ candidate roots. Only nontorsion units can contribute to $J(F)$. Call a pair visible when $|s_i|=1$, which has probability $1/2$. Its two orientations give a fair choice of the difference $c_i-c_{n-1-i}$ in $`\{-1,1\}`$. Orientations are conditionally independent. [Reflected-pair atom bound and dissociated powers](../../solved-conjectures/research/lehmer-mahler-measure/when-a-random-polynomial-shares-a-root-with-its-reversal.md#conditioning-on-the-reflected-coefficients)

Among the disjoint adjacent starts $(0,1),(2,3),\ldots$ in the first half, a positive fraction have both sites visible except with probability $O(e^{-cn})$. For each candidate $z$ the cited dissociation estimate and translation averaging select at least $cn\min(1,h)$ such starts whose powers $z^i$ have distinct binary subset sums. Put $w_i=z^i-z^{n-1-i}$. The identity $w_{i+1}-z^{-1}w_i=(z-z^{-1})z^i$ implies joint injectivity of the two sums with weights $w_i,w_{i+1}$ on the same binary input. For any fibers of the respective maps, pairwise addition injects their product into the ternary cube. Thus on $r$ selected starts their maximum binary atom probabilities have product at most $(3/4)^r$. The sum using the two independent orientation inputs has every atom of probability at most $(\sqrt3/2)^r$. A common root must annihilate $`F-F^*`$, imposing one such atom. Union over the revealed candidates proves the asserted uniform upper bound and completes the equivalence. Proving the requisite exponential decay without assuming a Mahler gap remains open.

## The optimal exponent at every superlinear degree window

For even $D$ let $u_{m,D}$ be the probability that $J(F)$ is a single simple reciprocal irreducible of degree $D$. For each nontorsion algebraic unit $z$, let $\lambda_2(z)$ denote the exponential decay rate of equality of two independent ordinary binary endpoints at $z$. For every integer schedule $m=m(D)$ with $m/D\to\infty$ through even degrees,

```math
 \liminf_{D\to\infty,\ 2\mid D}\frac{-\log u_{m(D),D}}{m(D)}
                           =\inf_z\lambda_2(z),                             \tag{5}
```

with $-\log 0=+\infty$. On the right a single algebraic source is fixed before taking its word-length limit. Formula (5) identifies the exact liminf for a pair of words and their difference's reversal. The corresponding formula for three ordinary words has the three-word collision rate on the right. [Three-word theorem and irreducible degree inflation](three-ordinary-words-at-every-superlinear-degree-window.md)

Write $\rho_n(z)$ for the two-word collision probability at $z$. Concatenating collisions gives supermultiplicativity, so $\lambda_2(z)=\inf_n[-n^{-1}\log\rho_n(z)]$. The binary remainder bound and the support bound give $I(\log M(z))\le\lambda_2(z)\le\log M(z)$. Put $`\lambda_* =\inf_z\lambda_2(z)`$. Lehmer's degree-ten unit yields $`\lambda_*\le\log(1.18)`$. Thus a positive lower bound in (5) is equivalent to Lehmer's conjecture. [Binary support and atom bounds](which-factor-two-ordinary-binary-collisions-recover.md#counting-the-factors-that-a-second-collision-can-keep)

### A finite cutoff for factors of large measure

At every $m$, let $L_m$ be the event that $F\ne0$ has a common root with $`F^*`$ whose minimal polynomial has measure at least eight. For $p_m=\lfloor m/2\rfloor$,

```math
 \Pr(L_m)\le (3/8)^{p_m}+m\exp[(3/64)m](5/8)^{p_m}.                       \tag{6}
```

To prove this, reveal $s_i=c_i+c_{m-1-i}$ for $0\le i<p_m$ and the middle coefficient when present. This determines $`S=F+F^*`$. The probability $S=0$ is at most $(3/8)^{p_m}$. Otherwise, conditional on the revealed values, there are fewer than $m$ candidate roots of $S$. Any nonzero root of a nonzero signed word is a unit. A root with measure at least eight has an integral monic minimal polynomial $Q$ with unit constant term. No independence of $Q$ from the revealed values is assumed.

Use additional independent mixture flags conditional on the sums. At $|s_i|=1$, the two orientations of the coefficient pair are equiprobable. At $|s_i|=2$ its orientation is fixed. At $s_i=0$, write the three orientations as $a=(-1,1)$, $b=(0,0)$ and $c=(1,-1)$, with conditional probabilities $1/6,2/3,1/6$. They can be sampled by choosing among three equally probable flags. Take a fair choice from $`\{a,b\}`$, a fair choice from $`\{b,c\}`$, or the fixed value $b$. Each fair choice varies the coordinate values by exactly one. Unconditionally $|s_i|=1$ has probability $1/2$ and $s_i=0$ has probability $3/8$. Thus the number $r$ of pairs with a remaining fair orientation has law $\mathrm{Binomial}(p_m,3/4)$. The fair choices are independent conditional on the sums and flags.

Fix these data and any one candidate polynomial $Q$ of measure at least eight. At each coordinate of a fair pair subtract the smaller of its two possible signed values. Each varying coordinate is now zero or one. At every fixed coordinate subtract the known value. Thus the $2^r$ equiprobable signed words are a fixed translate of a subset of the width-$`m`$ binary cube, and the translation depends only on the sums and flags. If $Q\mid F$, the corresponding binary vector must belong to one specified residue class modulo $Q$. Consequently the conditional probability for this $Q$ is at most

```math
               2^{-r} 2^m e^{-m I(\log M(Q))}.
```

This bound is simultaneous for the at most $m$ individual candidates after revelation. Put $x=(1-\sqrt{1-M(Q)^{-2}})/2\le1/128$. The identity $\log 2-I(\log M(Q))=-x\log x-(1-x)\log(1-x)$ bounds this exponent loss by $x(1-\log x)\le(1+\log128)/128<3/64$. A union bound on $S\ne0$ followed by unconditional averaging uses $\mathbb E[2^{-r}]=(5/8)^{p_m}$. This proves (6), including the exceptional zero polynomial $S$ without any conditioning on the candidate list. Its lower decay rate is at least $\tfrac12\log(8/5)-3/64\ge3/13-3/64>0.18>\log(1.18)$, using $\log t\ge2(t-1)/(t+1)$ for $t\ge1$.

For degrees $D$ and measure at most eight, Dubickas and Konyagin's count gives at most $\exp(O(D))$ integral candidate polynomials. Each contributes at most $`\rho_m(z)\le e^{-m\lambda_*}`$ for a root $z$ of that polynomial, because $Q\mid F$ is necessary. At $m/D\to\infty$ this bound combined with (6) gives the lower bound on the liminf in (5). [Polynomial count, equation (3)](https://nyjm.albany.edu/j/2024/30-37p.pdf#page=2)

### Realizing the rate after degree inflation

Call a reciprocal nontorsion irreducible $P$ admissible when two signed words have stripped gcd exactly $P$. The infimum of $\lambda_2$ is unchanged when restricted to admissible $P$. Here is how the mandatory-factor argument applies to two ordinary words. Since $I(\log(5/4))\ge9/50>\log(1.18)$, one may take a sequence approaching $`\lambda_*`$ among units of measure below $5/4$. They are reciprocal by Smyth's theorem. Each has a nonzero signed relation since its support exponent is less than $\log2$. For each such $P$, choose among the irreducibles dividing every signed relation for $P$ a nontorsion irreducible $Q$ of least log measure $s$. Its measure is at most $M(P)$, as $P$ is one of the candidates. Every binary collision at $P$ is a collision at $Q$, so $\lambda_2(Q)\le\lambda_2(P)$.

If all relations at $Q$ were divisible by $QR$ for a further nontorsion irreducible $R$, the binary endpoint partition modulo $QR$ would be that modulo $Q$. Its support bound together with the binary atom upper bound would give $I(s+\log M(R))\le s$. Since $I(2s)>s$ throughout $0<s\le\log(5/4)$, this forces $\log M(R)<s$. Such an $R$ would divide every signed relation for $P$, contrary to minimality. This covers $R=Q$ as well. Hence $G_Q=Q$, and two signed witnesses for $Q$ can be obtained by the disjoint-shift construction. Fix a first relation. For each of its excess irreducibles select a $Q$-relation avoiding it, testing after division by $Q$ for a repeated $Q$. Join these witnesses into a second word using disjoint translations. Each exclusion rules out at most one translation of its own witness conditional on the other translations. [Quantitative inequalities and joint witness construction](three-ordinary-words-at-every-superlinear-degree-window.md#finding-two-signed-relations-at-the-infimum)

Fix an admissible $P$ with $M(P)<5/4$, write $d=\deg P$, fix a root $z$ and take two signed witnesses $W_1,W_2$. For sufficiently large primes $k$, $P_k(T)=P(T^k)$ is irreducible of even degree $D=kd$, is reciprocal and retains measure $M(P)$. Choose $v$ with $v^k=z$. Linear independence of $1,v,\ldots,v^{k-1}$ over $\mathbb Q(z)$ separates the coordinates by residues modulo $k$. For $l=ak+b$, $0\le b<k$, the independent lanes give

```math
              \rho_l(v)=\rho_a(z)^{k-b}\rho_{a+1}(z)^b .
```

In particular $-l^{-1}\log\rho_l(v)\to\lambda_2(z)$ whenever $l/k\to\infty$. The two inflated signed witnesses $W_i(T^k)$ have stripped gcd exactly $P_k$. This follows by substitution into a Bézout identity for $W_1,W_2$ and from the fact that $T^k$ takes a nontorsion unit to another nontorsion unit. The common multiplicity of $P_k$ is one since substitution into a witness with a simple $P$ produces a simple $P_k$. [Prime-degree irreducibility](three-ordinary-words-at-every-superlinear-degree-window.md#isolating-a-fixed-factor-after-degree-inflation)

In the one-long-block construction above, use these two inflated witnesses. The reserved suffix has length $q=O_P(k+(\log(2m))^4)$, since each witness has span $O_P(k)$ and each of the three shift ranges has length $O((\log(2m))^4)$ independent of its degree. The number of excluded factors is bounded by the same absolute multiple of $(\log(2m))^4$ as before. Along the schedule $m=m(kd)$ the suffix length satisfies $q=o(m)$, and the long random block has length $l=m-q$ with $l/k\to\infty$. The chance it is zero or has span at most $q$ is at most $(l+1)2^{-l+q+1}=o(\rho_l(v))$, since $\lambda_2(z)\le\log M(P)<\log 2$. As in (1), the shifts succeed for at least half their choices for each other long block divisible by $P_k$. Prescribing the suffix digits costs at most the factor $4^q$. It follows that at these prescribed degrees

```math
   \Pr(J(F)=P_k)\ge \tfrac12\,4^{-q}(1-o(1))\rho_l(v)
                      =\exp[-m\lambda_2(z)+o(m)].
```

The upper bound by $\rho_m(v)$ has the same rate. Since this construction works on prime multiples of each fixed admissible degree, taking the infimum over the admissible sources gives the upper bound on the liminf in (5). The proof uses inflated polynomials and a subsequence of degrees. Establishing a positive value for this liminf remains equivalent to the uniform Mahler gap.

### A finite bound when the width is proportional to the degree

For every even $D\ge2$ and $m\ge D$ one has the unconditional estimate

```math
                 u_{m,D}\le (3/8)^{\lfloor m/2\rfloor}+m(5/8)^{D/2}.         \tag{7}
```

If $m<D$ the probability is zero. Hence every bounded ratio $m/D$ gives a positive exponential rate independently of the conjecture.

For (7), use the same reflected sums and flags as in (6). On $S\ne0$, consider any candidate root $z$ of a reciprocal nontorsion irreducible of degree $D$. Set $x=z+z^{-1}$. The map $z\mapsto z^{-1}$ gives a nonidentity automorphism of $\mathbb Q(z)$ fixing $x$, and $z$ is quadratic over $\mathbb Q(x)$ by its equation $z^2-xz+1=0$. Therefore $[\mathbb Q(x):\mathbb Q]=D/2$.

Number the reflected pairs by increasing distance from the center, starting with $j=0$ and omitting a singleton middle position. At even width $m=2t$, the weight of a fair orientation in pair $j$ is $z^{t-1}(1-z)\sum_{i=-j}^{j}z^i$, up to sign. At odd width $m=2t+1$ it is $z^t(z^{-1}-z)\sum_{i=0}^j z^{j-2i}$, up to sign. For either parity the sum after the common nonzero factor is a monic polynomial of degree $j$ in $x$, by the recurrence for $z^i+z^{-i}$ or for the displayed sum itself. The weights of the nearest $D/2$ pairs are consequently linearly independent over $\mathbb Q$. Condition on all fair orientations outside those pairs. If $r_0$ of the central pairs have a fair orientation, their $2^{r_0}$ outcomes give distinct values at $z$. The chance of a specified value is at most $2^{-r_0}$ for each candidate. There are at most $m$ candidates on $S\ne0$. Averaging over the same independent flags gives $\mathbb E[2^{-r_0}]=(5/8)^{D/2}$, proving (7).
