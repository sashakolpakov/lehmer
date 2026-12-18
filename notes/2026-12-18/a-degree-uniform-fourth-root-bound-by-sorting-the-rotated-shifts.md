# A degree-uniform fourth root bound by sorting the rotated shifts

Let $\alpha$ be a nontorsion algebraic unit of degree $d$. Write $R=N/d$ and, for independent fair bits, put
~~~math
        A_N(\alpha)=-\ln\max_y\Pr\left(\sum_{i=0}^{N-1} B_i\alpha^i=y\right).
~~~
**Theorem.** For all sufficiently large $R$, with absolute constants,
~~~math
                    A_N(\alpha)\gg d R^{1/4}(\ln R)^{3/4}.              \tag{1}
~~~
In particular this lower bound applies to the logarithm of the number of distinct ordinary binary sums. There is no restriction on the degree or on ratios of conjugates.

Here is the determinant version. Let $F\in\mathbb Z[X]$ be monic with $F(0)\ne0$, $F(\alpha)=0$, and degree $D$. Write $T_F(k)$ for the volume of the coefficient vectors of $F,XF,\ldots,X^{k-1}F$, with $T_F(0)=1$. Then
~~~math
                    D+\ln T_F(N)\gg d R^{1/4}(\ln R)^{3/4}.             \tag{2}
~~~
We prove this first when the minimal polynomial of $\alpha$ has no expression $P_0(X^a)$ with $a>1$.

The [successive resultant estimate](a-fourth-root-bound-from-successive-resultants-at-prime-strides.md) adjoins one polynomial at each prime $q$, charging a resultant for each increase in degree. If the power $\alpha^q$ loses degree by a factor $e$, its minimal polynomial only contributes $d/e$ to that calculation. Here we sort the rotations of $F$ to find a polynomial containing $\alpha^q$ at a determinant cost reduced by a factor of order $e$. A second powering and a substitution then supply degree $qd/e$ at cost of order $q/e$ times the original cost. We control the common factors even when the auxiliary polynomial is larger than the width normally used for the comparison.

## Sorting the rotations

For complex monic polynomials take volumes using the Hermitian norm. At common width $L$ write
~~~math
                     t_L(A)=\ln T_A(L-\deg A).
~~~
Each shift contributes a new leading coordinate one, so all these logarithms are nonnegative and $\ln T_A(k)$ is nondecreasing in $k$. It is also subadditive in $k$, by splitting consecutive columns into two groups.

For monic $A,B$ put $J=\gcd(A,B)$ and $C=\mathop{\mathrm{lcm}}(A,B)$, also monic. If $L\ge\deg C$ then
~~~math
 t_L(A)+t_L(B)\ge t_L(J)+t_L(C)+\ln|\mathrm{Res}(A/J,B/J)|.            \tag{3}
~~~
Indeed combine the first $\deg(B/J)$ shifts of $A$, the first $\deg(A/J)$ shifts of $B$ and the first $L-\deg C$ shifts of $C$. Their joint volume is $\exp(t_L(J))$ times the absolute resultant. In the shift basis of $J$ the first two groups give the Sylvester matrix for $A/J,B/J$ and the last group completes it triangularly with diagonal entries one. Project the first two groups off the span of the last group. The joint projected volume is bounded by the product of the two projected volumes. Combining either original group with the last gives a triangular change of its own full shift basis with diagonal entries one, proving (3). This includes a constant quotient, for which the resultant has absolute value one.

Suppose $q$ is prime and $qD\le N/2$. Let $\zeta$ be a primitive $q$-th root of unity. Take the $q$ monic rotations
~~~math
                   \zeta^{-jD} F(\zeta^j X),\qquad 0\le j\lt q.
~~~
Replace pairs by their least common multiple and gcd in that order, using a fixed sequence of comparisons sorting $q$ numbers in decreasing order. For example, use successive passes of adjacent comparisons. Each root multiplicity is then sorted individually, since the two operations take its maximum and minimum. The total degree stays $qD$, so (3) applies throughout at $L=N$.

The polynomials are monic with algebraic integer coefficients in $\mathbb Q(\zeta)$, since their roots are algebraic integers and the gcd and least common multiple are defined over that field. Average (3) over the embeddings of this field. The resultant term has nonnegative average by the norm of a nonzero algebraic integer. Initially all volumes at all embeddings are those of $F$ because coordinate rotations are unitary. The sorted outputs are invariant under Galois and their roots with multiplicities are invariant under multiplication by $\zeta$. They are of the form $G_i(X^q)$ with $G_i\in\mathbb Z[X]$, $1\le i\le q$. For $w\ne0$,
~~~math
  \mathrm{mult}_{G_i}(w)
      =\text{the }i\text{-th largest of }
           \{\mathrm{mult}_F(x):x^q=w\},                                \tag{4}
~~~
counting the $q$ entries including zeros. We have proved
~~~math
         \sum_{i=1}^q t_N(G_i(X^q))\le q\ln T_F(N),\qquad
         i\deg G_i\le D.                                                \tag{5}
~~~
The degree inequality follows by summing the first $i$ output degrees.

## The polynomials for a single prime

For any monic integer polynomial $A$ with nonzero constant term, write $\Pi_q A$ for the monic polynomial whose roots are the $q$-th powers of its roots, with **maximum** multiplicity over each fiber. It is integral by Galois invariance. The [coordinate restriction argument (3)](a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots) gives, for every $k\ge1$,
~~~math
                   \ln T_{\Pi_q A}(k)
                         \le \ln T_A(q(k+\deg\Pi_q A)).                  \tag{6}
~~~
Indeed restrict the multiples of $A$ to the coordinates $0,q,\ldots,(k+\deg\Pi_q A-1)q$. The resulting multiples are precisely those of $\Pi_q A$ after taking out the stride. Intersecting an integer lattice with a coordinate space can only decrease its covolume, since projection onto the omitted coordinates gives an integer lattice of covolume at least one.

Put $P_j$ equal to the minimal polynomial of $\alpha^j$. For an odd prime $q$ write
~~~math
          e=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)],\qquad
          h_q=\begin{cases}1 & e=1,\\ q/e & e>1.\end{cases}
~~~
Assume $qD\le N/2$. We construct a monic integer polynomial $V_q$, of degree $v_q$, containing a specified squarefree divisor $U_q$ with
~~~math
 \begin{aligned}
       \deg U_q&=d h_q,\qquad v_q\le 2h_qD,
       \\ \ln T_{V_q}(k)&\ll h_q\left(1+\frac{q(k+v_q)}N\right)\ln T_F(N)
                      \qquad(k\ge1).
 \end{aligned} \tag{7}
~~~
All roots of $U_q$ have absolute logarithmic Weil height $q$ times that of $\alpha$. In particular the $U_q$ for different primes are pairwise coprime. Equivalently their possible conjugate polynomials are separated by the maximum modulus of the conjugates of $\alpha$ raised to the power $q$.

If $e=1$, take $V_q=\Pi_q F$ and $U_q=P_q$. Then (7) follows from (6) and subadditivity. For $e>1$, choose an index $e/2<i\le e$ with
~~~math
                       t_N(G_i(X^q))\le 2h_q\ln T_F(N)
~~~
by (5). In particular $i\ge2$. The polynomial $G=G_i$ contains $P_q$ by (4) since $e$ conjugates of $\alpha$ have $q$-th power $\alpha^q$. Take
~~~math
                V_q(X)=(\Pi_q G)(X^q),\qquad U_q(X)=P_{q^2}(X^q).
~~~
The [prime square lemma (3)](a-degree-uniform-power-bound-on-the-largest-binary-atom.md#a-degree-drop-at-an-odd-prime) gives $e<q$ and $\mathbb Q(\alpha^{q^2})=\mathbb Q(\alpha^q)$ because of the hypothesis on the minimal polynomial. Thus $U_q$ has degree $qd/e$ and is squarefree since its roots are nonzero. Its roots are conjugates of $\alpha^q$ times $q$-th roots of unity, proving the height assertion. We also have $v_q\le q\deg G\le 2h_q D$.

For the determinant put $r=\lfloor N/(2q)\rfloor$. Since $q\deg G\le qD\le N/2$, the first $qr$ shifts of $G(X^q)$ fit at width $N$. Splitting them into orthogonal classes modulo $q$ gives
~~~math
                   q\ln T_G(r)\le 2h_q\ln T_F(N).
~~~
The first $k$ shifts of $V_q$ similarly give at most $q$ groups of at most $\lceil k/q\rceil$ shifts of $\Pi_q G$. For each group apply (6) with input $G$. The required number of shifts of $G$ is at most $k+q+v_q$. Here $v_q\ge q$ since $V_q$ is nonconstant in $X^q$. Subadditivity and $r\asymp N/q$ prove (7).

## Allowing common roots at every step

Let $C$ be any monic integer multiple of $F^m$ with $m\ge2$. Write $V=V_q$, $J=\gcd(C,V)$, $g=\deg(V/J)$ and $l=\lfloor m/2\rfloor$. We claim
~~~math
         \ln|\mathrm{Res}(C/J,V/J)|\ge
                       l\left(g-\frac{4h_q D}{m}\right)\ln q .         \tag{8}
~~~
Keep in $F$ the full powers of precisely those irreducible factors for which the multiplicity in $J$ is at most $m/2$ times the multiplicity in $F$. Call their product $F_0$. Then $F_0^l\mid C/J$.

When $e=1$, the reduction of $V/J$ modulo $q$ divides that of $F$ by Frobenius on the full multiset of roots. Also $\deg(F/F_0)\le2\deg J/m\le2D/m$. The modular gcd of $V/J$ and $F_0$ consequently has degree at least $g-2D/m$, giving (8) as in [the successive resultant bound (7)](a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#charging-the-degree-at-each-step). In general a modular gcd of degree $a$ for coprime monic integer polynomials gives a factor $q^a$ of the resultant by reducing their finite quotient ring modulo $q$.

Now suppose $e>1$. For each $w$ with multiplicity $a(w)>0$ in $G$, there are at least $i\ge2$ distinct $x$ with $x^q=w$ of multiplicity at least $a(w)$ in $F$. Call $w$ good if two such roots remain in $F_0$. For any good $w$ and any $y$ with $y^q=w^q$, the minimal polynomial of $y$ modulo $q$ divides that of some retained $x$ modulo $q$.

To verify this last assertion take $K=\mathbb Q(w)$ and the two distinct retained roots of $X^q-w$. If either generates a degree $q$ extension of $K$, use that $x$. Otherwise the norm of either root of relative degree $j<q$ has $q$-th power $w^j$, so Bézout gives a root $z\in K$. At least one retained $x$ differs from $z$. Its field contains a primitive $q$-th root of unity, by taking $x/z$. In either case
~~~math
             [\mathbb Q(y):\mathbb Q]\le[\mathbb Q(x):\mathbb Q],
~~~
since $y$ lies in $K(\zeta)$, of degree at most $q-1$ over $K$, and in the second case $K(\zeta)\subseteq\mathbb Q(x)$. Now $y^q=x^{q^2}=w^q$. By Frobenius, the minimal polynomials of $y$ and $x$ reduce modulo $q$ to powers of the same reduced minimal polynomial of $w^q$, with exponents proportional to their degrees. This proves the divisibility, including all multiplicities.

For every irreducible factor of $V/J$ having even one such root $y$ arising from a good $w$, its resultant with $F_0$ is therefore divisible by $q$ to the power of its full degree. We use this separately for every copy of every such factor, by multiplicativity.

To bound the remaining degree, let $b(w)$ be the common multiplicity in $V$ of the $q$ roots of $X^q-w$. This is well defined because $V$ is a polynomial in $X^q$. If $w$ is bad, at least one of the $i$ original roots $x$ was removed. Consequently
~~~math
            a(w)<\frac{2}{m}\mathrm{mult}_J(x)\le\frac{2b(w)}m .
~~~
Each bad $w$ can supply at most $q a(w)$ roots counted with multiplicity to $V$, by the definition of $\Pi_q$. Thus the total degree unaccounted for is at most
~~~math
        \sum_{w\ \mathrm{bad}}q a(w)
            \le \frac{2}{m}\sum_{w\ne0} q b(w)
            =\frac{2v_q}{m}\le\frac{4h_q D}{m}.
~~~
The sum over nonzero $w$ has finite support. The use of the same $b(w)$ throughout one fiber avoids another factor $q/e$ in the loss. Since $F_0^l\mid C/J$, this proves (8).

## The choice of width and a large individual degree

Suppose (2) fails along a sequence with $R\to\infty$, still excluding pure compositions of the minimal polynomial. Put
~~~math
      Q=\sqrt{R\ln R},\qquad W=\lfloor N/(8Q)\rfloor,\qquad s=W/d,
      \qquad E=D+\ln T_F(N).
~~~
Then $s\asymp Q/\ln Q$, and the failure means
~~~math
                    E=o(d\sqrt{s}\ln Q),\qquad D=o(d\sqrt s).            \tag{9}
~~~
For the second estimate first note from $D\le E$ that $N/D\ge\sqrt Q$ eventually. The [disjoint block determinant bound](a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#a-multiple-with-one-prescribed-factor) then gives $\ln T_F(N)\ge (D/4)\ln Q$.

Use all primes in $[Q,4Q]$, numbering $\asymp s$ by the [elementary prime estimates](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). Since $4QD=o(N)$, all the constructions above apply. We will use the [finite Toeplitz inequality (4)](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-finite-toeplitz-inequality-for-a-power-of-one-polynomial) in the form
~~~math
                 \ln T_{F^m}(k)\le m^2 E\qquad(0\le k\le N).            \tag{10}
~~~

Suppose one prime gives $v=v_q\ge W/2$. In this case just compare $F^m$ and $V_q$ at width $v+mD$, choosing
~~~math
                          m=\left\lceil\frac v{d\sqrt s}\right\rceil .
~~~
Then $m\to\infty$, $mD=o(v)$ by (9), and $v\le2qD=o(N)$. The increase in degree $g$ of (8) is at least $v-mD$, and $4h_qD/m=o(v)$ since $h_q\le v/d$ and $m\ge\sqrt s/2$. Equations (3), (7), (8) and (10) give
~~~math
 \begin{aligned}
            m v\ln Q
             &\ll \ln T_{F^m}(v)+\ln T_{V_q}(mD)
             \\ &\ll \left(m^2+h_q(1+v/W)\right) E\ll m^2 E .
 \end{aligned}
~~~
Indeed $h_q(1+v/W)\le 3v^2/(dW)\le 3m^2$. This implies $E\gg d\sqrt s\ln Q$, a contradiction. Thus all $v_q<W/2$. Extending the shifts in (7) in proportion to the large degree is what allows this argument even if $q/e$ is large.

## The remaining primes together

Select primes until the sum of their $h_q$ first reaches $\delta s$ for a sufficiently small absolute $\delta>0$. There are enough, since $h_q\ge1$. Also $h_q\le v_q/d<s/2$, so the selected sum is $O(s)$.

Take $m=\lceil\sqrt s\rceil$ and start with $C=F^m$, of degree $o(W)$ by (9). Adjoin the selected $V_q$ successively, replacing $C$ by $\mathop{\mathrm{lcm}}(C,V_q)$. Stop when the degree first reaches $W/2$ or all selected primes have been used. All degrees fit at width $W$ since each increase is less than $W/2$. The final degree is $\gg W$ in either case. Indeed if all primes are used the final polynomial is divisible by their pairwise coprime $U_q$, of total degree at least $d\delta s$.

The sum of the increases $g$ is therefore $\gg W$. The sum of the losses $4h_qD/m$ in (8) is $O(sD/m)=o(W)$. Summing (8), using $\ln q\asymp\ln Q$, gives a total log resultant $\gg mW\ln Q$. In (3) the terms for successive $C$ telescope. By (7) and (10) the same total is at most
~~~math
               t_W(F^m)+\sum_q t_W(V_q)
                   \ll \left(m^2+\sum_q h_q\right) E\ll sE .
~~~
This again gives $E\gg d\sqrt s\ln Q$, contradicting (9). This proves (2) for the stated class of minimal polynomials.

## Ordinary sums and arbitrary compositions

First keep the same condition on the minimal polynomial. If $A_N(\alpha)$ is at least a small fixed positive multiple of $N$, (1) holds immediately for large $R$. Otherwise the [shift extraction (10)](a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#returning-to-ordinary-binary-words) gives a monic integer $F$ with $F(\alpha)=0$, $F(0)\ne0$ and
~~~math
                \deg F+\ln T_F(\lfloor N/4\rfloor)\ll A_N(\alpha).
~~~
Apply (2) at this shorter width, whose ratio to $d$ is comparable with $R$.

For an arbitrary minimal polynomial take $a$ maximal such that it has the form $P_0(X^a)$. The unit $\beta=\alpha^a$ has minimal polynomial $P_0$ and degree $d/a$. The first $a$ powers of $\alpha$, starting at one, are independent over $\mathbb Q(\beta)$. Splitting the sum into residue classes modulo $a$ and shortening to the shortest class gives
~~~math
                    A_N(\alpha)\ge a A_{\lfloor N/a\rfloor}(\beta).
~~~
The ratio of width to degree on the right belongs to $[R-1,R]$, proving (1). Finally the shifts of any $F$ as in (2) are $N$ independent integer relations at width $N+D$. The [projected cube bound](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube) gives
~~~math
      A_N(\alpha)\le A_{N+D}(\alpha)\le D\ln2+2\ln T_F(N).
~~~
This proves (2) also for arbitrary compositions.

## Consequences at small rates

All the following constants are absolute. If $A_n(\alpha)\le nb$ with $b>0$ sufficiently small, then
~~~math
 \begin{aligned}
      d&\ll n b^{4/3}/\ln(1/b),
      \\ A_j(\alpha)-2jb&\gg d b^{-1/3}\ln(1/b),\qquad
      j=\lfloor c d b^{-4/3}\ln(1/b)\rfloor\le n
 \end{aligned} \tag{11}
~~~
for sufficiently small fixed $c>0$. Indeed (1) at $j$ gives $A_j\gg c^{1/4}d b^{-1/3}\ln(1/b)$, with an absolute implied constant when $b$ is sufficiently small after $c$ is chosen. This exceeds $4jb$ for small fixed $c$. If $j>n$, concatenating independent blocks attaining their largest atoms and using monotonicity would give $A_j\le\lceil j/n\rceil A_n\le2jb$. This proves (11). At the [minimizers in the first bit experiment](a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#how-much-early-injectivity-costs), the Shannon rate $b_n$ and loss $C_n$ consequently satisfy
~~~math
                    C_n\gg d b_n^{-1/3}\ln(1/b_n)
~~~
whenever $b_n$ is sufficiently small. Here the Shannon entropy at $j$ dominates $A_j$, and the last information increment at $n$ is at most $b_n$.

Take a sufficiently large prime $p$, $n=\lceil\log_2p\rceil$ and a multiplier $x$ of order at least $n$. For a rank-$`h`$ integer matrix $A$ with $h>0$ rows giving relations on the first $n$ powers of $x$, put
~~~math
                    \lambda=\frac{\ln\det(AA^{\mathsf T})}{2h}.
~~~
If $\lambda$ is sufficiently small, a nontorsion algebraic unit $\alpha$ reducing to $x$ satisfies
~~~math
                  \ln M(\alpha)\le\lambda,\qquad
                  \deg\alpha\ll n\lambda^{4/3}/\ln(1/\lambda).           \tag{12}
~~~
Indeed $\lambda>0$ since a row lattice of covolume one would be a coordinate lattice by Cauchy–Binet, and no coordinate vector is a relation. The [first change and exact lift argument for (13)](a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-bound-at-a-prime-and-the-loss-at-the-first-bit) gives such a unit with $A_n(\alpha)\ll n\lambda$ and the log measure bound. Only the last step in that argument required a shrinking upper bound on $\lambda$. Use (11) at a constant multiple of $\lambda$ instead.

The [integer matrix inequality](one-integer-ratio-at-the-full-width-of-a-prime-cycle.md#a-version-without-any-minimization) would require a uniform positive lower bound on $\lambda$ in its specified order range. The degree estimate (12) still permits small $\lambda$ when the degree is small relative to $n$.
