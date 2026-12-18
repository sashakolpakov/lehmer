# Ordinary subset sums from the cusps of the unsigned collision gcd

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and let $x\in\mathbb F_p^\times$ have multiplicative order at least $n$. With independent fair bits $B_i$, write $Z=\sum_{i=0}^{n-1} B_i x^i$, $Y=|\mathrm{supp}(Z)|$, and $H_\infty(Z)=-\ln\max_z\Pr(Z=z)$. All estimates below hold at every such prime.

Since $p<2^n$, some pair of different words has the same value. For every pair of different words with the same value at $x$, form the signed difference polynomial $W$ over the integers and reduce it modulo two. Write $G\in\mathbb F_2[T]$ for the monic gcd of **all** these reductions. Its constant coefficient is one, since removing an initial power of $T$ from a collision gives another collision within the same width. Fix a monic divisor $D\mid G$ of positive degree $d$. The bound below also applies if a proposed $D$ is verified to divide every unsigned collision by some other method.

## An injective family at the original multiplier

For any integer $1\le C<n$ and any $u\in\overline{\mathbb F}_2^\times$, put

~~~math
 b_C(u)=\deg\gcd(D,T^C-u),\qquad k=\left\lfloor\frac{n-1}{C}\right\rfloor.
~~~

Take the $b=b_C(u)$ progressions of sites $a+Cj$ with $0\le a<b$ and $0\le j<k$. They are disjoint because $b\le C$. Each lies within the original word. Independently choose a prefix of length $`t_a\in\{0,\ldots,k\}`$ from each progression. All $(k+1)^b$ resulting subset sums are distinct at $x$. In fact the conclusion holds with any choice of a fixed sign for each progression. In particular

~~~math
                 \ln Y\ge\max\{d\ln2,\ b_C(u)\ln(k+1)\}.
~~~

For the proof let $R_g(U)=1+U+\cdots+U^{g-1}$. Suppose two different prefix tuples give equal signed sums. Let $g$ be the gcd of their nonzero differences in prefix lengths, taken in absolute value. In progression $a$ where they differ, the corresponding difference polynomial is a signed monomial times $R_{|t_a-t'_a|}(T^C)$. Divide the whole difference by $R_g(T^C)$. This factor is nonzero at $x$ because $Cg\le Ck<n\le\mathrm{ord}_p(x)$. The quotient is still a nonzero signed collision. Each nonempty progression now contributes, up to sign, the polynomial

~~~math
 T^{a+C\min(t_a,t'_a)}R_{|t_a-t'_a|/g}(T^{Cg}).
~~~

Its coefficients lie in $`\{0,1\}`$ on that progression and the progressions remain disjoint. It therefore occurs as a difference of two ordinary binary words of width at most $n$. This step uses divisibility of **every** collision by $D$ after reduction.

In the quotient over $\overline{\mathbb F}_2$ by $\gcd(D,T^C-u)$, we have $T^C=u$, and $1,T,\ldots,T^{b-1}$ are linearly independent over $\overline{\mathbb F}_2$. Consequently every nonempty progression has $R_{|t_a-t'_a|/g}(u^g)=0$. If $u^g=1$, this says every normalized length is even. Otherwise the order of $u^g$ divides every normalized length. Both conclusions contradict their gcd being one. The argument uses the full quotient by the gcd, so it retains any repeated roots.

For the separate bound $d\ln2$, the remainder of every word modulo $D$ is determined by its endpoint at $x$. These remainders are uniform in the $d$-dimensional vector space over $\mathbb F_2$, since the first $d$ bits range over a basis and the remaining bits are independent. Thus $H_\infty(Z)\ge d\ln2$ as well.

## The fair word

Put

~~~math
 L_k=\max\left\{\ln2,\ \ln\frac{k+1}{2+(k-1)2^{-k}}\right\}.
~~~

Then $`H_\infty(Z)\ge\max\{d\ln2,b_C(u)L_k\}`$. In particular the collision probability of two independent fair words is at most $\exp(-H_\infty(Z))$.

Indeed signed selections of **one site** $a+Ct_a$ in each of the $b$ progressions, with $0\le t_a<k$, also give distinct values for any prescribed progression signs. This follows by multiplying a prefix sum by $1-x^C$ and using $(1-x^C)R_t(x^C)=1-x^{Ct}$, with $R_0=0$. The same injectivity holds on a subset of the progressions by fixing the other choices.

In each progression expose its count $h$ of ones. For $h>0$ expose a uniformly chosen subset of $h-1$ of these ones. The last one is uniform among the $k-h+1$ remaining sites. For $h=0$ there is no hidden choice. Condition also on the bits outside the progressions. The hidden choices in the different progressions are independent and their sums are distinct by the one-site conclusion. Each conditional point probability is at most the product of $1/(k-h+1)$ over the nonempty progressions. Averaging independently over the $b$ binomial counts gives an upper bound on every point probability of

~~~math
 \left(2^{-k}+2^{-k}\sum_{h=1}^k
                {k\choose h}\frac1{k-h+1}\right)^b
 =\left(\frac{2+(k-1)2^{-k}}{k+1}\right)^b.
~~~

Together with the uniform remainder bound and $b\le d$ this proves the assertion. When $k=1$ the exposure leaves no hidden randomness. The remainder bound gives $H_\infty(Z)\ge d\ln2$ and the prefix construction gives $2^b$ distinct sums in this case.

## A bound for the mass at a cusp

For a distinct geometric root $y$ of $D$ let $m_y$ denote its multiplicity and $r_y$ its multiplicative order. All $r_y$ are odd. At a positive integer denominator $c$, the normalized cusp mass is

~~~math
 S_D(c)=\frac1d\sum_y m_y\,\frac{\gcd(c,r_y)^2}{c r_y}.
~~~

For the discriminant product $F_D(z)=\prod_y\Delta(r_y z)^{m_y}$, this equals the limit of $-cv\ln|F_D(1/c+iv)|/(2\pi d)$ as $v\downarrow0$. The divisor $D$ here comes from ordinary word equalities in the finite cyclic group. [Discriminant transformation and cusp normalization](a-cusp-order-bound-for-the-residual-roots-of-a-first-drop-candidate.md)

Take any $C=2^jc<n$ with $j\ge0$. In the sum for $S_D(c)$ replace $m_y$ by $m'_y=\min(m_y,2^{v_2(C)})$, keeping the denominator $d$. Call the result $s$. If $2^{v_2(C)}\ge\max_y m_y$, then $s=S_D(c)$. With the same $k$ as above, put

~~~math
 B_*(s)=\max\left\{\big(1-\sqrt{1-s}\big)^2,\frac{3s-1}{2}\right\}.
~~~

The original support and fair word then satisfy

~~~math
 \ln Y\ge\max\{d\ln2,\ d B_*(s)\ln(k+1)\},\qquad
 H_\infty(Z)\ge\max\{d\ln2,\ d B_*(s)L_k\}.
~~~

In particular one can replace $`B_*(s)`$ by $s^2/4$.

To prove this, let $B=\max_u b_C(u)$. The multiplicities of $T^C-u$ at its roots are exactly $2^{v_2(C)}$, so $b_C(u)=\sum_{y^C=u}m'_y$. Moreover $\mathrm{ord}(y^C)=\mathrm{ord}(y^c)$ in characteristic two. The cusp weight at $y$ equals $`\gcd(c,r_y)/(c\,\mathrm{ord}(y^C))`$. Thus

~~~math
 s\le \frac1d\sum_u \frac{b_C(u)}{\mathrm{ord}(u)}.
~~~

At most $t^{-2}$ elements of $\overline{\mathbb F}_2^\times$ have reciprocal order at least $t$ for $0<t\le1$. Indeed the number is at most $\sum_{j\le1/t}j\le t^{-2}$. Their total normalized multiplicity is at most $\min(1,B/(dt^2))$. Integrating in $t$ gives $s\le2\sqrt{B/d}-B/d$. Also each $u\ne1$ has order at least three, so $s\le1/3+2b_C(1)/(3d)$. These inequalities give $`B\ge d B_*(s)`$. Applying the two progression bounds proves the claim.

The cusp estimate contributes a positive exponential rate in $n$ on any range where $`d B_*(s)\ln(k+1)\ge\epsilon n`$ with fixed $\epsilon>0$. The fair estimate has the same property since $L_k/\ln(k+1)$ is bounded below by an absolute positive constant for every $k\ge1$. For a single divisor the gain over the uniform remainder estimate is quantitative when $C\ll n$. Indeed $B\le\min(d,C)$ gives $B\ln(k+1)\le d\ln(1+n/d)$ by monotonicity of $v\ln(1+n/v)$. If $d=o(n)$ this upper bound for the contribution is $o(n)$ as well. The unrestricted exponential bound remains open. [Earlier short-period criterion for reciprocal divisors of the unsigned gcd](../2026-12-17/short-period-factors-of-the-unsigned-collision-gcd.md)

## Arbitrary erased sites and a sharper bound on a single atom

Let $I$ be any subset of the original sites, $Z_I$ the sum of their independent fair bits, and $Y_I$ its support size. Fix a period $m\ge1$ and a nonconstant common divisor $E$ of $G$ and $T^m-1$ over $\mathbb F_2$. Let $N_a$ count the retained sites congruent to $a$ modulo $m$. Choose any set $A$ of distinct residue classes with $N_a>0$ whose columns $T^a\bmod E$ are independent over $\mathbb F_2$. Then

~~~math
          Y_I\ge\prod_{a\in A}(1+N_a),\qquad
          \max_z\Pr(Z_I=z)\le\prod_{a\in A}\frac1{\max(2,N_a)} .
~~~

For the proof, allow either no site or one site in each chosen class and prescribe a fixed sign for that class. These selections have distinct endpoints. At a putative collision, reduction modulo $E$ shows that the occupied classes are identical, since $T^m=1$ there and the columns are independent. Each changed class contributes $\pm T^{a+mi}(T^{m h_a}-1)$ to the difference for some $h_a>0$. Put $g=\gcd_a h_a$ and divide the difference by $T^{mg}-1$. This factor is nonzero at $x$ since $mg\le m h_a<n\le\mathrm{ord}_p(x)$. The quotient is again a signed binary collision on disjoint lanes in the original word. It may use erased sites, which is why $G$ uses collisions at full width. Its reduction modulo $E$ is $\sum_a(h_a/g\bmod2)T^a$. Some normalized length is odd, contradicting independence. All positive signs give the support bound.

For the probability bound fix the bits outside the chosen classes. Every word in a fixed endpoint fiber has the same parity of its bit count in each class, by independence of the columns. Put $M=\sum_{a\in A}N_a$. Choose a subset $A'$ of classes, and in each prescribe either turning a zero into a one or turning a one into a zero. Around each word in the fiber take all words obtained by one such flip in each class of $A'$ and no other flips. These sets are disjoint. A word reached from two centers would give equal increments at their common original endpoint. Injectivity of signed selections identifies the flip sites and hence the centers. The resulting words belong to one parity class, of size $2^{M-|A|}$.

Average the resulting packing inequality over independent equiprobable flip directions in each class of $A'$. Each center contributes on average $\prod_{a\in A'}(N_a/2)$ words. The conditional probability of the fiber is at most $2^{-|A|}\prod_{a\in A'}(2/N_a)$. Choose $A'$ to consist of the classes with $N_a>2$ and average over the initially fixed bits. This proves the bound, including when some classes contain just one or two sites.

In the earlier coset construction let $e$ be the order of $u$, take $m=Ce$, and write $h=[\mathbb F_2(u):\mathbb F_2]$. For each $a<b_C(u)$ the columns $T^{a+Cj}$ with $0\le j<h$ equal $T^a u^j$ in the geometric quotient. Their union over $a$ is independent over $\mathbb F_2$, by independence of the $T^a$ over the algebraic closure and of the first $h$ powers of $u$ over $\mathbb F_2$. This also proves independence modulo $E=\gcd(D,T^{Ce}-1)$ over $\mathbb F_2$, since the geometric gcd divides $E$ after scalar extension. For $k\ge e$, each such class has at least $\lfloor k/e\rfloor$ sites on the full progressions. In particular the fair atom is bounded by $\max(2,\lfloor k/e\rfloor)^{-b_C(u)h}$. When $u=1$ this gives $\max(2,k)^{-b_C(1)}$ and retains the full factor $k$ per long lane. The single-divisor subexponential limitation above still applies.
