# Excluding growing composite power collisions at the first binary crossing

At a selected first crossing, the degree of the lift stays unchanged on **every** stride coprime to six up to an absolute multiple of $k^{4/3}\ln k$. The multiplier stays fixed. The argument uses a factor of two in comparing the excesses of two Gram determinants, uniform in the moving exponent.

## Result

Use the [first binary crossing](all-strides-at-the-first-binary-crossing.md#statement-in-prime-cycles). Thus $u_k=(\ln 2)/k$ and $w=v_k$ is the first width at which some nontorsion algebraic unit $\beta$ has

~~~math
   S=S_w(\beta)=\ln\#\left\{\sum_{i=0}^{w-1}a_i\beta^i:
                a_i\in\{0,1\}\right\}\lt w u_k.
~~~

Take any such $\beta$ and assume, along a sequence $k\to\infty$ of finite crossings, that every nontorsion algebraic unit of degree at most $w$ has log Mahler measure at least $(1-o(1))u_k$. This includes [all the selected intervals of thresholds](all-strides-at-the-first-binary-crossing.md#selecting-entire-intervals-of-thresholds) in the event of zero gap. Write $e_q=[\mathbb Q(\beta):\mathbb Q(\beta^q)]$, and let $\ell(q)$ denote the least prime divisor of $q\ge2$.

**Theorem.** For an absolute $c>0$, all sufficiently large indices and all $q\ge2$,

~~~math
 \boxed{\displaystyle
  q/\ell(q)\le c k^{4/3}\ln k
         \quad\Longrightarrow\quad
     e_q\mid 2^{v_2(q)}3^{v_3(q)}.}                                    \tag{1}
~~~

In particular $e_q=1$ throughout this range if $\gcd(q,6)=1$. At every crossing pair in a prime cycle of bit length $w^2$, this removes the divisor loss in [the signed count (1)–(2)](all-strides-at-the-first-binary-crossing.md#statement-in-prime-cycles) for these strides up to $w$. For **every** $2\le q\le k/68$ coprime to six, the two classes zero and one modulo $q$ admit $\exp((1+o(1))S)$ distinct nonzero values in the first class with opposite values in the second. The coefficients are signed bits and the width remains $w$.

## A uniform factor of two

Here is the determinant estimate used below, independent of the threshold assumptions. Write $P$ for the monic minimal polynomial of a nontorsion algebraic unit $\beta$, $d=\deg P$, $H=\ln M(P)$. For any monic $R$ use

~~~math
 E_R(n)=\tfrac12\ln\det\mathop{\mathrm{Gram}}(R,TR,\ldots,T^{n-1}R)
                         -n\ln M(R)
~~~

on coefficient vectors. Suppose a power $q$ identifies two roots of $P$ while every proper divisor acts injectively. Assume the common size of a nonempty fiber equals $p=\ell(q)\ge5$. Let $G$ be the minimal polynomial of $\beta^q$, and $B$ that of the relative norm $\eta$ of $\beta$ down to $\mathbb Q(\beta^q)$. Then $B$ has degree $d/p$ and log measure $H$, since $\eta^{q/p}=\beta^q$ by multiplying the phases of all $p$ roots. In fact the occupied indices modulo $q$ have pairwise invertible differences by first collision, so project bijectively modulo the odd prime $p$.

**Lemma.** For absolute constants $C_0,C$ and $n\ge C_0qd/p$,

~~~math
 \boxed{\displaystyle 2 E_B(n)\le E_P(n)+C d(1+qH/p).}                \tag{2}
~~~

To prove this set $U=G(T^q)$, $D=\deg U=qd/p$, $H_U=\ln M(U)=qH/p$. Fix a primitive $`q`$th root $\zeta$ and write $`A_z=\{i\bmod q:P(\zeta^i z)=0\}`$ for $U(z)=0$. The key is that any two **distinct** sets $A,A'$ from this list satisfy

~~~math
                    |A\cap A'|\le p-\lceil p/3\rceil .               \tag{3}
~~~

Indeed the stabilizer of $z^q$ in the Galois group of a splitting field containing $\zeta$ acts transitively on the $p$ occupied positions by affine maps $i\mapsto a i+b$ modulo $q$. Any two of the roots are conjugate, and an automorphism sending one to the other fixes their common power. The action is faithful on the group of induced affine maps because a map fixing two positions with invertible difference is the identity. By Cauchy's theorem this group contains a map of order $p$, acting by a single cycle of length $p$. Modulo $p$ it acts by a nonzero translation. In particular $p^2\nmid q$, since if $p^2\mid q$, $a\equiv1\bmod p$ would give

~~~math
       b(1+a+\cdots+a^{p-1})\equiv pb\not\equiv0\bmod p^2.
~~~

Normalize the cycle by raising it to a suitable power so the translation is by one. For each prime power $l^h\parallel q$ with $l>p$, indexing the graph by $x\bmod p$ gives the recursion $f(x+1)=a f(x)+b\bmod l^h$. Its first differences are units, so $a$ is a unit and $a^p=1$. If $a=1\bmod l$ the cycle is a translation modulo $l$, necessarily trivial since $l\ne p$, impossible. Hence

~~~math
                       f(x)=c_1+c_2 a^x\bmod l^h .
~~~

If two graphs differ they differ on at least one such component. On that component their difference satisfies the order-three recurrence with polynomial $(T-1)(T-a)(T-a')$, where $T$ shifts $x$ by one. Three consecutive zeros would force it to vanish everywhere. Thus at least $\lceil p/3\rceil$ of the cyclic indices are different. This proves (3).

Use the [density splitting argument, equations (3)–(8)](splitting-a-single-density-to-contract-colliding-powers.md#charging-the-powered-polynomial-once) on this $U$ with $r=a=p$ in its notation. For clarity we give the changes to the estimates. Group roots of $U$ by their labels $A_z=A$ into factors $V_A$ and put

~~~math
        C_A=\{j\bmod q:p j\equiv\sum_{i\in A}i\bmod q\}.
~~~

Each $C_A$ has size $p$. The products on labels with $j\in A$ are rotations of $P$, those with $j\in C_A$ are rotations of $B(T^p)$. In the cited equation (8) subtract **twice** the upper estimate divided by $p$, at width $pn$. Its coefficient matrix and mean cost become

~~~math
     b_{AA'}=|A\cap A'|-\frac2p|C_A\cap C_{A'}|,
             \qquad \frac{dp+2np}{q}(\bar h+\varepsilon).
~~~

The diagonal is $p-2$. By (3) the deficits $p-2-b_{AA'}$ lie in $[0,p]$ and vanish on the diagonal. Consequently (6)–(7) there still bound the total subtracted off-diagonal pairing by $d(H_U+\bar h+\varepsilon)$ after averaging over embeddings and taking the smoothing limit. Indeed the deficits are fixed on the original labels during the average, and the algebraic integer resultants of distinct factors contribute a nonnegative average log modulus. The constant matrix contributes $(p-2)/(2q)$ times the squared energy norm of the full density.

Put $m=n+d-D$. Applying the cited estimate (3) for this density and its mean, exactly as after (8), gives

~~~math
 E_P(n)-2 E_B(n)
 \ge \frac{p-2}{q} E_U(m)
     -O\left(\frac pq\frac{E_U(m)+D}{\ln(m/D)}+d(1+H_U)\right).
~~~

Here the residue classes give $E_{B(T^p)}(pn)=pE_B(n)$ and the absolute constant in the mean error grows by at most a factor of two. Since $p-2\ge3p/5$, taking the absolute $C_0$ large proves (2).

## The excess available at the crossing

Return to the hypotheses of (1). By the [unrestricted width comparison](all-strides-at-the-first-binary-crossing.md#the-unrestricted-width-and-its-realization), $d<w$, $H\sim u_k$ and $(w-1)u_k\le S<wu_k$. In fact at this width **every** nontorsion algebraic unit has log support at least $(w-1)u_k>S-u_k$, by monotonicity and the definition at width $w-1$. The [degree comparison](all-strides-at-the-first-binary-crossing.md#the-possible-degrees-of-powers-at-a-first-crossing) gives $e_q\mid q$ at every exponent since its proof only requires the degree cutoff lower bound to exceed $H/2$.

Set $X=S-wH=o(S)$. We have

~~~math
               X\gg d k^{1/3}\ln k,\qquad
                      w/d\gg k^{4/3}\ln k .                            \tag{4}
~~~

Indeed $R=w/d>k$ by independence of the first $d$ powers. By [the additive gain (1)](an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md),

~~~math
          R/k\gg X/d\gg
                 \min\{R^{1/4}\ln^{3/4}R,\ k^{1/3}\ln k\}.
~~~

In either case $R\gg k^{4/3}\ln k$ and substitution gives (4).

For a monic polynomial $A$ of degree $d_A>0$ write

~~~math
 U_w(A)=\tfrac12\sum_{A(z)=0}
    \ln^+\left(\frac{\min(w,1/|\ln|z||)}{d_A}\right)
~~~

with repetitions and $1/0=\infty$. We need the identity

~~~math
                       X=E_P(w)+U_w(P)+o(X).                         \tag{5}
~~~

We detail why the [calculation (8)–(14) at binary minima](the-size-of-a-power-fiber-at-arbitrary-exponents.md#the-entire-shift-excess-after-removing-the-cyclotomic-factors) applies at these widths. Use the full gcd $F$ for $\beta$ at threshold $\ln\sqrt2$. By the [full gcd bound (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) we have $P\mid F$, $\deg F\le w$ and $\ln M(F)\le S/w$. Every nontorsion irreducible factor has log measure at least $(1-o(1))u_k$ by the assumed degree cutoff. Thus $F=PC$ with $C$ purely cyclotomic. In particular $S-w\ln M(F)=X$, $\deg F=o(X)$ and $E_F(w)\ll X$. The [removal estimate (4) and the observation immediately after it](one-representative-per-power-fiber-at-a-binary-minimum.md#statement) give $E_P(w)\ll X$, and the signed combination bound gives $E_C(w)\ll X$.

For the prime comparison in that calculation, powering by an odd prime $l$ is injective by the degree comparison. The polynomials on the powered roots for distinct primes are coprime since their roots have distinct absolute logarithmic heights $lH/d$. For any fixed finite list, the excess at each prime is $\ll X$ with an absolute constant by the [interleaving proof of (13)](one-representative-per-power-fiber-at-a-binary-minimum.md#comparing-two-powers), which uses only $E_P(w)\ll X$, $d\ll X$ and $l\le w/S$. These are all inputs of the [negative correlation argument](the-size-of-a-power-fiber-at-arbitrary-exponents.md#negative-correlation-would-repeat-at-every-large-prime), including its final comparison against the fitting multiples of $P$ at the same unit. Hence $E_C(w)=o(X)$ and $E_F(w)=E_P(w)+o(X)$.

Now use [the projected volume calculation (14)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#computing-the-projected-volume-and-the-joint-excess) with $m=n=w$, $`I=\{1\}`$ and $A=P$. Its full gcd $F'$ is exactly $F$, since the native reading is reduction modulo $P$. Thus no comparison to any other minimizing reading or doubled width is needed. Explicitly, the cyclotomic determinant bound gives $(\deg C)\ln(w/\deg C)=o(X)$ with zero understood for $C=1$. The projected lattice argument following (14) then changes the log volume by $o(X)$, the radial term is $U_w(P)+o(X)$ and the fitting log determinant is $wH+E_P(w)+o(X)$. This proves (5).

For any competing nontorsion unit $\eta$ of degree $d_B\le d$, minimal polynomial $B$, log measure $H$ and $E_B(w)=O(X)$ we need only

~~~math
         S_w(\eta)\le wH+E_B(w)+U_w(B)+o(X).                          \tag{6}
~~~

This follows from the [ordinary volume bounds (5) and (23)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) using $B$ itself, monotonicity of the excess and $d_B(1+\ln(1+O(X)/d_B))=o(X)$ by (4).

## Proof of the theorem

First suppose $\gcd(q,6)=1$ and $e_q>1$. Passing to a divisor we may assume a first collision, since $q/\ell(q)$ cannot increase on passing to a divisor greater than one. Write $p=\ell(q)$. The invertible differences give $e_q\le p$ and $e_q\mid q$ forces equality. By (4), if $q/p\le c k^{4/3}\ln k$ with $c$ sufficiently small then $w\ge C_0qd/p$ and $d(1+qH/p)\le o(X)+O(cX)$. The lemma gives

~~~math
               E_B(w)\le \tfrac12 E_P(w)+O(cX)+o(X).
~~~

The conjugate moduli of $\eta$ are the $`p`$th powers of those of $\beta$ with each fiber counted just once. Thus

~~~math
               U_w(B)\le U_w(P)/p+(d/2p)\ln p
                             \le U_w(P)/p+o(X).
~~~

Combining (5)–(6) with minimality at $w-1$ gives

~~~math
       X-u_k\le S_w(\eta)-wH
                 \le X/2+O(cX)+o(X),
~~~

a contradiction for sufficiently small absolute $c$.

Finally suppose a prime $l\ge5$ divides $e_q$ for any $q$ in the range of (1). Choose a divisor $t\mid q$ minimal under divisibility such that $l\mid e_t$. For each prime $b\mid t$, $e_t/e_{t/b}$ is a field degree divisible by $l$, and is at most $b$ by the equation for $\beta^{t/b}$ over $\mathbb Q(\beta^t)$. Hence every such $b$ is at least $l$, contradicting the coprime case at $t$. Together with $e_q\mid q$ this proves (1).

## One divisibility test up to a set of vanishing density

There is a stronger conclusion on the whole interval $2\le q\le R_k=\lfloor c k^{4/3}\ln k\rfloor$, including the factors two and three. The exponents with $e_q>1$ are exactly the union of the multiples of **at most four** exponents in that interval. Moreover, if $b$ is the smallest of these exponents, then uniformly in $1\le L\le R_k$,

~~~math
       \#\{q\le L:e_q>1\}=\lfloor L/b\rfloor+o(L),                     \tag{7}
~~~

where $b=\infty$ for an empty list. In particular at least $(3/4-o(1))L$ exponents through $L$ have $e_q=1$, counting $q=1$. If $U_w(P)\gg X$ this proportion is $1-o(1)$.

Indeed use the [abelian group of the power subfields](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#many-degrees-stay-unchanged). Its hypotheses hold since the exponent gcd is one by first crossing, and $H$ is less than twice the minimum positive log measure through degree $d$ by the degree cutoff. A nonunit algebraic number of positive measure has log measure at least $\ln2$ from the leading or constant coefficient. The group fixing $\beta^q$ has order $e_q$. By (1), if nontrivial in our interval it contains a subgroup of order two or three. The ambient group has at most three subgroups of order two and at most one of order three by [the prime-power subgroup count](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#one-prime-preserving-almost-every-index). Each subgroup, with generator $\sigma$, is present precisely on multiples of the order of $\sigma(\beta)/\beta$. Retain only the minimal periods under divisibility in the interval. These are first collisions, all at least four by injectivity at two and three.

We justify the additional assertion that the second smallest retained period tends to infinity, treating a missing one as infinity. Suppose instead that two distinct first collisions $v_1,v_2$ are fixed on a subsequence, and write $`Q=\mathop{\mathrm{lcm}}(v_1,v_2)`$. We verify the inputs of the [fixed-order uniqueness argument](uniqueness-of-the-first-colliding-exponent.md#two-first-collisions-inside-a-common-orbit) at this crossing. After a subsequence fix the list of first collisions dividing $Q$. For each such $v$ the fiber size is the least prime $`p\in\{2,3\}`$ of $v$ by (1), invertible differences and $e_v\mid v$. With $G_v$ the minimal polynomial at $\beta^v$ and $B_v$ that of the relative norm, [the single-density bound (1)](splitting-a-single-density-to-contract-colliding-powers.md#a-quantitative-comparison) gives

~~~math
         E_{B_v}(w)+\frac{p-1}{4}E_{G_v}(\lfloor w/v\rfloor)
                             \le E_P(w)+o(X).
~~~

The relative norm has degree $d/p$ and log measure $H$ also at $p=2$. By (5)–(6), $U_w(B_v)\le U_w(P)/p+o(X)$ and minimality at $w-1$, we necessarily have

~~~math
 U_w(P)=o(X),\qquad E_P(w)\sim E_{B_v}(w)\sim X,\qquad
                    E_{G_v}(w)=o(X)
~~~

using subadditivity at the fixed factor $v$. This already excludes even one fixed period when $U_w(P)\gg X$.

For clarity, the remaining inputs in the uniqueness argument hold here without an assumption of dyadic minimality.

* The rooted counts for every divisor of $Q$ are constant across occupied positions and orbits by ordinary conjugacy of the roots of $P$. An automorphism carrying one occupied point to another multiplies all their relative indices by the same unit modulo $Q$. This gives the same counts after reindexing the unit parameter. The three-point graphs for odd first collisions follow from the cycle proof of (3), which works for $p=3$ as well. Their multiplier subgroups are the same across orbits since a single affine map carries any occupied graph to any other. At each prime component the multiplier has order three, so each prime dividing $v/3$ is one modulo three.
* The displayed excesses and $d=o(X)$ give [the common scalar products and equality condition](uniqueness-of-the-first-colliding-exponent.md#the-common-scalar-products) with $n=w$. In detail, interleaving from $G_v$ gives $E_{G_Q}(w)=o(X)$, and the fixed-factor width comparison gives $E_{B_v(T^p)}(w)=pX+o(X)$. The products at the common modulus are obtained by gcds of finitely many rotations of $P$, so their bounds and the averaged resultant signs there apply unchanged.

Thus distinct occupied sets must agree up to one replacement in every nonempty row, simultaneously for every first collision dividing $Q$. The [comparison of the changes](uniqueness-of-the-first-colliding-exponent.md#comparing-the-changes-across-rows) excludes such a pair. Here two odd periods are already impossible by the unique subgroup of order three. For a mixed pair the size of the $Q$-fiber has prime divisors only two and three by (1). For an even pair, after excluding any odd first collision dividing $Q$, its size is a power of two since an order-three subgroup would give an odd first collision by [the order-three period formula](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#many-degrees-stay-unchanged). These are the respective arithmetic hypotheses in that comparison. This proves the divergence assertion.

The contribution of the remaining at most three periods to the count through $L$ is at most $3L$ divided by the second smallest period. This proves (7), and the claim with $U_w(P)\gg X$ follows by divergence of the first period as well.

These bounds control losses of degree for the original multiplier. They do not exclude the common signed values on different injective strides or resolve the existence of the selected crossings.
