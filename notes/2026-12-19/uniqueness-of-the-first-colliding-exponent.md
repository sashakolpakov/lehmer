# Uniqueness of the first colliding exponent

At a binary minimum with small loss on doubling, all noninjective powers in any fixed initial interval are multiples of a single exponent in that interval. The proof compares the equality conditions for two different first collisions inside the same larger orbit. The order of the quantifiers matters. The threshold on the rate and loss can depend on the endpoint of the interval.

## Statement

Use the [ordinary minimum and common polynomial](one-representative-per-power-fiber-at-a-binary-minimum.md#statement) in width $n=2^j$. Write $S$ for the minimum log support over nontorsion algebraic units and $\alpha$ for any minimizing unit. Set

~~~math
        s=S/n,\qquad b=1-\frac{\ln Y_{2n}(\alpha)}{2S}.
~~~

Let $P$ be the nontorsion part, with multiplicities, of the full gcd at threshold $\ln\sqrt2$. Let $Z$ be its set of distinct roots. We call $d$ a **first collision** if $z\mapsto z^d$ fails to be injective on $Z$ and every proper divisor of $d$ gives an injective map.

**Theorem.** For each fixed integer $N\ge1$, uniformly over the minimizing choices for all sufficiently small $s,b$, one of the following holds.

* All power maps through $N$ are injective on $Z$.
* There is a unique first collision $d\le N$, and the noninjective exponents through $N$ are exactly $d,2d,\ldots,\lfloor N/d\rfloor d$.

In the second case $d$ is either even with $d\ge4$ or of the form $3L$ with $L>1$ and every prime divisor of $L$ congruent to one modulo three. In particular at least $N-\lfloor N/4\rfloor$ of the powers through $N$ are injective. One of the two lists of exponents through $N$ obtained by omitting all multiples of two or by omitting all multiples of three is entirely injective.

The theorem still allows a single first collision.

## Two first collisions inside a common orbit

Suppose the conclusion fails along a sequence with $s,b\to0$. A multiple of a noninjective exponent is noninjective, and any noninjective exponent has a first collision as a divisor. The finiteness of the interval lets us fix two distinct first collisions $d,f$ along a subsequence. Put $`Q=\mathop{\mathrm{lcm}}(d,f)`$, which is fixed even if $Q>N$.

We use [the power fiber estimates (1), (8)–(12) and (15)–(17)](the-size-of-a-power-fiber-at-arbitrary-exponents.md) and [the composite power theorem](composite-powers-at-a-minimizing-multiplier.md#result). Here are the relevant consequences. Write

~~~math
         H=\ln M(P),\qquad X=S-nH,\qquad D=\deg P .
~~~

The [two-block estimates (3) and (21)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) give $`0<X=o(S)`$, and $D=o(X)$. Thus the linear cost hypotheses hold eventually at every divisor of $Q$. For each $v\mid Q$ all the nonempty fibers on $Z$ have a common size $r(v)$ dividing $v$, with equal multiplicity inside each fiber. If $v\mid w\mid Q$, then $r(v)\mid r(w)$ by partitioning the larger fiber.

Every first collision dividing $Q$ has least prime divisor $p=2$ or $3$ and fiber size $p$. At two itself the [sign pairing is excluded](one-representative-per-power-fiber-at-a-binary-minimum.md#excluding-the-sign-pairing). For an odd first collision the stated form $3L$ follows from the first-collision theorem. We may fix the entire list of first collisions dividing $Q$ along a further subsequence, since $Q$ has finitely many divisors.

In fact the only possible prime divisors of $r(Q)$ are two and three. If a prime $\ell\ge5$ divides it, take a divisor $v$ of $Q$ minimal with $\ell\mid r(v)$. For every prime $t\mid v$ the integer $r(v)/r(v/t)$ is at most $t$ and is divisible by $\ell$. Hence all prime divisors of $v$ are at least five, contradicting [injectivity at fixed exponents coprime to six](the-size-of-a-power-fiber-at-arbitrary-exponents.md#excluding-first-collisions-at-every-fixed-exponent-with-least-prime-at-least-five). The same argument shows that if $3\mid r(Q)$, there is an odd first collision dividing $Q$.

If $d,f$ are both odd, each is divisible by three only once. Then $Q$ is odd and $3\parallel Q$. Thus $r(Q)\mid3$. Each occupied $Q$-fiber must have size three and be a single $d$-fiber as well as a single $f$-fiber. The ratio of two of its distinct roots has order dividing $\gcd(d,f)$, contradicting minimality. From now on at least one first collision is even.

## A simultaneous equality condition

Fix a primitive $Q$-th root of unity $\zeta$. An occupied orbit is a set $z\langle\zeta\rangle$ meeting $Z$. For any base point $z$ in this orbit, including points outside $Z$, let

~~~math
             A_z=\{i\bmod Q:\zeta^i z\in Z\}.
~~~

Write $\mathcal A$ for the collection of all such sets, each of size $r=r(Q)$. For a first collision $v\mid Q$ with least prime $p$, call a residue class modulo $Q/v$ a row for $v$. A nonempty row of $A\in\mathcal A$ has $p$ occupied positions. In local indices $j\bmod v$ of the row, any two of these positions have unit difference by minimality of $v$.

**Claim.** For sufficiently late indices there exist distinct $A,A'\in\mathcal A$ with the following property simultaneously for every first collision $v\mid Q$.

* The nonempty rows for $v$ coincide for the two sets.
* In each nonempty row either the two sets agree or exactly one occupied position is replaced.

### The common scalar products

Use $E_W=E_W(n)$ for log shift volume minus $n\ln M(W)$, and $G_v$ for the polynomial on the $v$-th powers of the roots of $P$ with maximum multiplicities. For every first collision $v\mid Q$ the [equalities (15)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#excluding-first-collisions-at-every-fixed-exponent-with-least-prime-at-least-five) and [the excess formula (9)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#the-entire-shift-excess-after-removing-the-cyclotomic-factors) give

~~~math
      E_P=(1+o(1))X,\qquad E_{G_v}=o(X),\qquad
                 E_{R_v}=pX+o(X),                                   \tag{1}
~~~

where $R_v=B_v(T^p)$ is the polynomial of centers. For the last equality use the orthogonal residue classes of shifts and the fixed-factor width comparison. We also have $E_{G_Q}=o(X)$. Indeed $G_Q$ is the first powered layer of $G_v$ at the fixed stride $Q/v$, so [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) at block width $2n$ gives this bound by subadditivity and $D=o(X)$. The measure term there is $O_Q(DH)$.

We recall the construction of [the scalar products for occupied sets](the-size-of-a-power-fiber-at-arbitrary-exponents.md#polynomials-for-the-occupied-sets). It works at $Q$ even though this exponent need not be a first collision. Put

~~~math
    P_i(T)=\zeta^{-iD}P(\zeta^iT),\qquad
    W_A=\gcd_{i\in A}P_i,\qquad U=\prod_{A\in\mathcal A}W_A=G_Q(T^Q).
~~~

A point is a root of $W_A$ precisely when its occupied set equals $A$, by uniformity of the size $r$. The multiplicity is that of any occupied point in its orbit. Thus the $W_A$ are pairwise coprime. With the optimizing densities and scalar product in [the angular comparison (10)–(12)](the-size-of-a-power-fiber-at-arbitrary-exponents.md#a-scalar-product-for-the-excess), form

~~~math
                 M_{AA'}=\tfrac12\mathbb E_\sigma
                     \langle v_{\sigma W_A},v_{\sigma W_{A'}}\rangle ,
~~~

averaging over cyclotomic embeddings. The hypotheses of that comparison hold since every $W_A$ has degree at most $D$, log measure at most $H$ in every embedding and averaged excess $O_Q(X)$ by at most $Q$ uses of [the gcd bound (5)](one-representative-per-power-fiber-at-a-binary-minimum.md#averaging-the-cost-over-rotations). This controls each embedding since $Q$ is fixed. We have

~~~math
       M_{AA'}\le o(X)\quad(A\ne A'),\qquad
       \sum_{A,A'} M_{AA'}=E_U+o(X)=o(X).                              \tag{2}
~~~

The sign follows from the nonnegative average log absolute value of the nonzero algebraic integer resultant. The last equality uses $E_{G_Q}=o(X)$ and the $Q$ orthogonal classes of shifts.

### Center indices in each row

For each first collision $v$ construct a set $C_v(A)$ with $p$ positions in every nonempty row of $A$ and none elsewhere. Write a row as $i_0+(Q/v)j$, $j\bmod v$.

For $v=3L$ keep the three local indices with second coordinate equal to the mean of the occupied second coordinates in $\mathbb F_3\times\mathbb Z/L\mathbb Z$. For even $v$ with local occupied indices $j_1,j_2$, keep the two solutions of

~~~math
                         2j=j_1+j_2-1\bmod v .
~~~

There are two since the difference $j_1-j_2$ is odd. With $\eta^2=\zeta^{Q/v}$ and $\eta$ a primitive $2v$-th root, these represent the square roots of the product of the occupied pair after a common rotation by $\eta^{-1}$. This rotation is fixed across all rows and all orbits. Thus in both cases the rule is independent of the row origin, commutes with translating all indices, and the indicated positions give the roots of $R_v$ up to a single common rotation. In particular there is no ambiguity from rows with unequal multiplicities, since in one $Q$-orbit all those multiplicities coincide.

For a fixed $h\bmod Q$, the product of the $W_A$ with $h\in A$ equals $P_h$. The product over $h\in C_v(A)$ equals a rotation of $R_v$ by translation equivariance. Each cyclotomic embedding preserves the excess of both products because $P,R_v$ are integral and rotations are isometries. One may average over a field containing all the $\eta$ as well, which leaves $M$ unchanged. Using the scalar product formula and averaging over $h$ therefore gives

~~~math
        E_P=\frac1Q\sum_{A,A'} |A\cap A'| M_{AA'}+o(X),\qquad
        E_{R_v}=\frac1Q\sum_{A,A'} |C_v(A)\cap C_v(A')|M_{AA'}+o(X).    \tag{3}
~~~

### Equality in every row

For each ordered pair $A,A'$ the coefficient

~~~math
               c_v(A,A')=|A\cap A'|-|C_v(A)\cap C_v(A')|/p
~~~

is at most $(p-1)r/p$. Indeed sum over the $r/p$ nonempty rows of $A$. An identical row contributes $p-1$, an unmatched row contributes zero, and a differing row with an occupied counterpart contributes at most the number of common positions, at most $p-1$. Thus the diagonal attains the bound. Equality requires every nonempty row to have an occupied counterpart differing by at most one position. The two sets have the same number of nonempty rows.

By (1)–(3), writing $`c_*=(p-1)r/p`$,

~~~math
        \sum_{A,A'}(c_*-c_v(A,A'))M_{AA'}=o(X).
~~~

All coefficients are nonnegative and the diagonal coefficients vanish. There are boundedly many terms depending only on $Q$, and each off-diagonal scalar product is at most $o(X)$. Consequently every strictly positive coefficient forces $M_{AA'}=o(X)$, since positive coefficients are at least $1/p$. On the other hand (3) and (1) give $\sum_A M_{AA}\gg_Q X$ by the same upper bound on off-diagonal entries. By (2) there must exist an off-diagonal entry at most $-c_Q X$ with $c_Q>0$. It must attain equality in all the coefficient bounds, proving the claim.

## Centers of the projected rows

We next establish two facts valid in any occupied set $A$ of a $Q$-orbit. Fix an odd prime $\ell$ with $\ell^E\parallel Q$, $\ell\nmid r$. Write $A_\ell$ for its projected set of residues modulo $\ell^E$. The projection modulo $\ell$ is nonconstant. Indeed at least one of $d,f$ contains the full prime power $\ell^E$, so differences of distinct positions in one of its nonempty rows are units modulo $\ell$. Use the mean

~~~math
                      C_\ell(A)=r^{-1}\sum_{x\in A}x\bmod\ell^E .
~~~

**First fact.** If a first collision $v\mid Q$ contains $\ell$ and has least prime $`p<\ell`$, then $\ell^E\mid v$ and the mean of **every** nonempty row for $v$ in the $\ell^E$-coordinate is $C_\ell(A)$.

To prove this, put $b_v=Q/v$ and $\ell^e\parallel v$. Fix a row, writing its positions $x=x_0+b_v j_x$ in terms of local indices $j_x\bmod v$. Write $c$ for their local mean modulo $\ell^e$. When $p=2$ the local projections are a pair with unit difference. When $p=3$ they are a three-point orbit about $c$ by [the graph description (3)](composite-powers-at-a-minimizing-multiplier.md#result). Either way $j_x-c$ is a unit, and

~~~math
       \sum_{\substack{z\ne x\\ z\text{ in the same row}}}
                    (j_z-j_x)^{-1}=-\frac{p-1}{2(j_x-c)}\pmod{\ell^e}.
                                                                         \tag{4}
~~~

For two points this is immediate. For three, the two ratios $(j_z-c)/(j_x-c)$ are inverse third roots of unity. Writing one as $t$ gives $(t-1)^{-1}+(t^{-1}-1)^{-1}=-1$.

Use [the rooted counts (8)](composite-powers-at-a-minimizing-multiplier.md#a-common-center-in-a-larger-fiber) with arbitrary residues as shifts, valid at $Q$ by their linear-cost proof. Thus for each $t\bmod Q$ the number of units $i\bmod Q$ with

~~~math
                           x+b_v i,\ x+ti\in A
~~~

is independent of $x\in A$ and of the orbit. For each fixed $t\bmod\ell^e$ sum over the remaining lifts of $t$. The first point $z=x+b_v i$ fixes $i=j_z-j_x\bmod v$, leaving $\varphi(Q)/\varphi(v)$ possibilities. For each of those $i$ and each $y\in A$ the second condition $x+ti=y$ determines $t\bmod Q$ uniquely. Its prescribed projection equals $(y-x)/(j_z-j_x)$ modulo $\ell^e$. Divide the counts by the integer free factor $\varphi(Q)/\varphi(v)$ before taking any modular sums. Weighting by $t$ modulo $\ell^e$, (4) now shows that

~~~math
                       \frac{C_\ell(A)-x}{j_x-c}\pmod{\ell^e}
~~~

is constant, since $r,p-1,2$ are invertible modulo $\ell^e$. Substitute $x=x_0+b_v j_x$ and compare two positions in the row with unit difference in local indices. We obtain $C_\ell(A)=x_0+b_v c\bmod\ell^e$. If $E>e$, then $\ell\mid b_v$ and every occupied position, in every row, is congruent to $C_\ell(A)$ modulo $\ell$. This contradicts the nonconstant projection. Thus $E=e$ and the asserted row mean follows.

**Second fact.** No two distinct points of $A_\ell$ have the same reduction modulo $\ell$. In particular no nonempty multiset supported in $A_\ell$ is invariant under translation by a nonzero element modulo $\ell^E$.

Indeed by [affine transitivity of the prime-power projections](the-size-of-a-power-fiber-at-arbitrary-exponents.md#affine-permutations-of-every-prime-power-projection), a subgroup of the affine group modulo $\ell^E$ acts transitively on $A_\ell$. The reduction modulo $\ell$ has size $m=r(Q)/r(Q/\ell)$. This is between two and $\ell-1$ since $\ell\nmid r$. Every affine permutation of the reduced set fixes its mean. No point of the reduced set equals that mean by transitivity and $m>1$. Thus any affine map stabilizing one occupied residue modulo $\ell$ is the identity modulo $\ell$, as it has two distinct fixed points there. Its stabilizer in the transitive group lies in the kernel of reduction, an $\ell$-group. This stabilizer acts transitively on the points over that residue, so the number of such points is an $\ell$-power. It divides $|A_\ell|=r(Q)/r(Q/\ell^E)$ by transitivity on residues, hence is one. Finally a nonzero translation generates a subgroup containing $\ell^{E-1}$, which would give either two such lifts when $E>1$ or the entire residue set when $E=1$.

## Comparing the changes across rows

Take $A,A'$ given by the simultaneous claim. Put $B=A\setminus A'$ and $B'=A'\setminus A$. These are nonempty. For each first collision $v\mid Q$ there is a bijection $\psi_v:B\to B'$ replacing each changed position by the new one in its row. Still using $\ell$ as above, put

~~~math
                      \Delta_\ell=C_\ell(A')-C_\ell(A).
~~~

If $\ell\nmid v$, every row for $v$ is constant in its $\ell^E$-coordinate. If $\ell\mid v$ and the least prime $p$ of $v$ is smaller than $\ell$, the sums of the $p$ positions in the old and new rows differ by $p\Delta_\ell$. All but one position agree. Thus

~~~math
       \psi_v(x)-x\equiv
          \begin{cases}
                0& \ell\nmid v,
                \\ p\Delta_\ell& \ell\mid v,\ p<\ell
          \end{cases}
                     \pmod{\ell^E}\qquad(x\in B).                      \tag{5}
~~~

Any two applicable shifts in (5) must be identical. Otherwise the projection of the multiset of points of $B$ would be invariant under their nonzero difference, since each shift gives the projection of the same $B'$. This would violate the second fact.

### An odd and an even first collision

Suppose $d=3L$ is odd and $f$ even. Choose any prime $\ell\mid L$, so $\ell\ge7$ and $\ell\nmid r$. By (5) we get $3\Delta_\ell=0$ or $3\Delta_\ell=2\Delta_\ell$ according as $\ell\nmid f$ or $\ell\mid f$. Thus $\psi_d$ preserves the $\ell^E$-coordinate.

This is impossible in a changed row of $d$. In local indices its two occupied sets are the graphs

~~~math
         j\longmapsto c+b t^j,\qquad
         j\longmapsto c'+b'(t')^j
                   \quad(j\in\mathbb F_3)
~~~

in the second component modulo $L$, with $b,b'$ units. The two graphs agree at two labels. If $t'=t$, these two equalities force $c=c'$ and $b=b'$ since differences of distinct powers of $t$ are units. Thus $t'\ne t$. The common order-three subgroup assertion in the graph theorem implies $t'=t^2$. At every prime $\ell\mid L$ the elements $1,t,t^2$ are distinct modulo $\ell$, so the three functions $1,t^j,(t^2)^j$ are linearly independent there by Vandermonde. The two graphs cannot agree at the third label even modulo $\ell$, since $b$ is a unit. As $Q/d$ is prime to $\ell$ by the first fact, the global changed coordinate also differs modulo $\ell$. This contradiction excludes a mixed pair. The argument applies to any fixed such pair, using its own least common multiple.

## Two even first collisions

Suppose $d=2^a L$, $f=2^b M$, with $a\ge b\ge1$ and $L,M$ odd. Here $a,b$ denote integer exponents only in this section. There is no odd first collision dividing $Q$, by the mixed case. Hence $r$ is a power of two, as shown at the beginning. Both facts about projected centers now apply to every odd prime dividing $Q$.

### A third pair of points

In one occupied set take any occupied position $x$ and its two partners $y,z$ in the rows for $d,f$, respectively. They are distinct from each other because the corresponding ratios with $x$ have exact orders $d,f$. At every odd prime $\ell$ common to $d,f$, both partners have the same coordinate $2C_\ell(A)-x\bmod\ell^E$ by the first fact. Thus the order of $\zeta^{y-z}$ omits every such prime. Take a first collision $u$ dividing that order. It is even and divides $Q$. In particular no odd prime divides all three of $d,f,u$.

If $a=b$, then $y-x$ and $z-x$ are both odd in the $2^a$-component by the unit differences in each row. Hence $y-z$ is even and $`v_2(u)<a`$. If $a>b$ we already have $`v_2(f)<a`$. In both cases there is a first collision $v$ among $f,u$ with

~~~math
                              1\le v_2(v)\lt a.                          \tag{6}
~~~

If $a=1$ this is itself impossible. The argument requires no assertion that $u$ is different from both $d,f$ when $a>b$.

### The changed positions agree in every odd component

For each odd prime $\ell\mid Q$ at least one of $d,f,u$ omits $\ell$. Its shift in (5) is zero. Thus every $\psi$ for $d,f,u$ preserves that component by the comparison following (5).

The replacements preserve parity as well. In a changed row of an even first collision $w$ the old and new positions are both partners of the same retained position. Their differences from it are $Q/w$ times odd numbers. Hence the old and new positions have the same parity. It follows that $\psi_d(x)$ and $\psi_v(x)$ agree in every odd component and in parity. If they were distinct, the ratio of the corresponding roots would have order dividing $2^{a-1}$, a proper divisor of $d$. This is excluded by injectivity at that divisor. Thus

~~~math
                        \psi_d(x)=\psi_v(x)\qquad(x\in B).             \tag{7}
~~~

### The ratio of the two partner increments

For any occupied $x$ of any $Q$-orbit write $g_w(x)$ for its partner minus $x$ modulo $2^a$ in its row for $w=d,v$. The increment $g_d(x)$ is odd and $g_v(x)$ is even by (6). We show that

~~~math
                   g_v(x)=c g_d(x)\pmod{2^a}                         \tag{8}
~~~

with a single even $c$ independent of the point and orbit.

Write $b_d=Q/d$, $b_v=Q/v$, so $b_d$ is odd. For each unit $t\bmod Q$ use the rooted counts with shifts $b_d,b_v t$. We count units $i\bmod Q$ with both $x+b_d i$ and $x+b_v ti$ occupied. The first point must be the unique partner for $d$, fixing $i$ modulo $d$ to a unit and leaving $\varphi(Q)/\varphi(d)$ choices. For each such $i$ the second point must be the unique partner for $v$, fixing $t$ modulo $v$ to a unit, with $\varphi(Q)/\varphi(v)$ choices. Every match has

~~~math
                 b_v t\, b_d^{-1}=g_v(x)g_d(x)^{-1}\pmod{2^a}.
~~~

Summing the rooted counts separately for each value of $`b_v t\,b_d^{-1}\bmod2^a`$ therefore detects the single occupied value. The counts are independent of $x$ and the orbit, proving (8).

Finally take $x\in B$ and its common replacement $x'$ in (7). In both rows the partner of $x$ stays fixed as the partner of $x'$. Put $\delta=x'-x\bmod 2^a$. Both increments change by subtracting $\delta$. Apply (8) before and after replacement to get $(1-c)\delta=0$. Since $c$ is even, $1-c$ is invertible. Thus $\delta=0$. The two positions also agree in every odd component, giving $x'=x$ modulo $Q$, contrary to $x\in B$.

This excludes two even first collisions and completes the proof.
