# One common stride and two possible gaps for collisions on two short rows

For a single stride, the [four-offset theorem](../2026-12-14/four-exceptional-offsets-for-two-rows-of-binary-powers.md) limits the relative positions of two rows that can collide. Here we compare **different strides**, even coprime ones. For collisions on two short parallel progressions, all strides divide one common integer smaller than the word length. Moreover the actual gaps between the two first occupied sites take at most two values across **all** strides, including stride one.

This gives a sufficient condition for uniform exponential growth using just two binary collisions. Their two supports can be disjoint. Neither collision has to lie in one arithmetic progression of short length.

## The finite statement

Use $n=2^k$, primes $p$ of $n$ bits and multipliers $y$ of order at least $n$. Let $S_n(y)$ be the log number of binary sums on the first $n$ powers starting with $1$. Write $R_k=\min_{p,y} S_n(y)/n$. Fix any $C>0$ and take **all** pairs satisfying

~~~math
                  S_n(y)/n\le
                   \left(1+\frac{C}{k(\ln\ln k)^2}\right)R_k .         \tag{1}
~~~

A signed return is a nonzero vector $`c\in\{-1,0,1\}^n`$ with $\sum_i c_i y^i=0$. Its support is the set of differing sites in a binary collision. For $2\le q\le n$ put $J_q\subset\mathbb Z/q\mathbb Z$ equal to the set of differences of the two classes, in either order, for signed returns supported on exactly two nonempty residue classes modulo $q$. Put

~~~math
                        q_0=\lceil\sqrt n\,k^8\rceil,\qquad
                        W=\lfloor\sqrt n/k^8\rfloor .
~~~

A representation on two short rows partitions the support of a signed return into two nonempty sets, each lying on a progression with at most $W$ steps and the same positive stride $q$. The progressions can overlap, and the two sets can even be in the same residue class. The gap is the positive distance between their first occupied sites.

**Theorem.** If uniform growth fails, there are infinitely many $k$ such that every pair in (1) has the following properties.

* There is no return on a single class at any $q\ge k^{11}$.
* If any representations on two short rows exist, there are positive integers $L<n$ and $u$ such that every stride used divides $L$ and **every gap is either $u$ or $2u$**. This holds over all representations and all returns at this pair.
* In particular, since $\lfloor(n-1)/q\rfloor\le W$ at $q\ge q_0$, either $J_q$ is empty for every $q\ge q_0$, or there are integers $q_0\le L<n$ and $u$ such that

~~~math
 \boxed{\begin{aligned}
      &\varnothing\ne J_L\subseteq\{u,-u,2u,-2u\}\pmod L,
      \\ &J_q=
       \begin{cases}
          J_L\bmod q & q\mid L,
          \\ \varnothing & q\nmid L
       \end{cases}
                   &&(q_0\le q\le n).
 \end{aligned}}                                                       \tag{2}
~~~

No projected offset in (2) is zero. Every signed return on two classes at a stride covered by (2) splits into signed returns on two classes modulo $L$, keeping the signs and using disjoint supports.

* The common stride and gap conclusion also holds for representations by two nonempty residue classes, with no restriction on their lengths, at the following strides. In (2) replace $q_0\le q\le n$ by **all multiples** $q\le n$ of any prescribed $b\ge k^{11}$. In this case $L$ when needed is a multiple of $b$, with $b\le L<n$. The conclusions hold simultaneously for all $b$, and $L,u$ may depend on $b$.
* In any set $I$ of sites one can retain at least $|I|/3$ sites supporting no signed return on two short rows for **any** stride. The same fraction works separately for each family of multiples.

For example it would suffice to show that, for some fixed $C,\tau>0$ and all sufficiently late $k$ with $R_k<\tau$, some pair in (1) has two signed returns on two classes each at **distinct primes** $q,q'\ge q_0$. Their product exceeds $n$ so (2) precludes this. Two composite strides with least common multiple at least $n$ also suffice if both have short rows, or if both are multiples of the same $b\ge k^{11}$ in the unrestricted row case. Another sufficient condition is to find at one such pair two representations on short rows with gap ratio outside $`\{1,2,1/2\}`$. Their strides can even coincide. A single such representation with unequal spans or unequal numbers of occupied sites also suffices, by the reciprocity argument below. The existence of such witnesses is open.

## A common degree bound for all powers

Under failure there are infinitely many indices at which all pairs (1) lift to nontorsion units $\alpha$ with log measure tending uniformly to zero, preserving every signed return and satisfying

~~~math
                  [\mathbb Q(\alpha^b):\mathbb Q]\ge D,
             \qquad D=\lfloor n/k^5\rfloor,\qquad b\ge 1.             \tag{3}
~~~

Here is the detail upgrading the [single collision argument (9)–(12)](one-collision-at-the-original-prime-size-on-any-short-progression.md#a-single-collision-through-length-n-divided-by-a-fifth-power-of-the-logarithm). Write $s_k$ for the minimum log binary count per site on nontorsion units at length $2^k$. As there, mark indices $j$ with $s_j-s_{j+1}>1/j$. Whenever $k,\ldots,k+A-1$ are unmarked, for the fixed constant $A$ of that proof, $R_k=s_k$ eventually. At these $k$ the degree estimate (7) there gives $\deg(\alpha)\ln n=o(n)$ for every pair (1). All signed returns lift by the norm bound there, and $\alpha$ is reciprocal by [Smyth's theorem](https://www.pure.ed.ac.uk/ws/portalfiles/portal/1874954/Smyth240707.pdf#page=8).

If the assertion fails, at every sufficiently large such $k$ some lift has a power of degree below $D$. Its relative norm down to that power field is a nontorsion unit of degree below $D$ with log measure at most $S_n(y)/n$, by [the relative norm argument](one-marked-progression-at-a-sparse-sequence-of-widths.md#removing-the-stride-by-a-norm). This is exactly the input of (12) in the cited single collision argument, with $P_k=\ln(1+C/(k(\ln\ln k)^2))$. The first unmarked index after a marked index followed by $A$ unmarked ones contradicts (12) for large $k$, so only finitely many marks remain by summability of the absolute decreases of $s_j$. The [shorter window summation](one-collision-at-the-original-prime-size-on-any-short-progression.md#summing-shorter-windows) now gives the same contradiction since $\sum P_k/\ln k<\infty$. This proves (3).

Work at one of these indices. A single short row cannot support a return since $W<D$. No single row with $q\ge k^{11}$ can support a return since its length is below $D$.

## The integer attached to one return

Consider either kind of representation in the theorem. Subtract the least occupied position, and start each row at its own first occupied position. Its polynomial has the form

~~~math
           A(X^q)-X^h B(X^q),\qquad
      0\lt h\lt n,\quad m=\max(\deg A,\deg B)\le (n-1)/q .          \tag{4}
~~~

Here $A,B$ are signed polynomials with constant terms in $`\{-1,1\}`$. The gap $h$ may exceed $q$. We have $m\le W$ for short rows and $m\le n/k^{11}$ for the family of multiples. Setting $R=A/B$ gives $\alpha^h=R(\alpha^q)$, with both evaluations nonzero by (3). The rational function is not a monomial times a constant, since it is nonvanishing and regular at zero and that constant would be a sign, contradicting nontorsion. In particular $m\ge1$. Reciprocity and (3) give the identity

~~~math
                           R(T)R(T^{-1})=1.
~~~

Indeed it holds at $T=\alpha^q$ and the cleared polynomial has degree at most $2m<D$. Equivalently $A(T)A(T^{-1})=B(T)B(T^{-1})$. Comparing the outer and constant coefficients gives equal spans and equal numbers of occupied sites in the two rows. Consequently the nonzero finite zeros and poles of $R$ are algebraic units, none a root of unity. The unit assertion follows from the outer coefficients of the two rows. A root of unity would have the same order of vanishing as its inverse by complex conjugation, while the identity gives opposite orders.

Let $\lambda(R)$ be the number of nonzero scalars $\zeta$ for which $R(\zeta T)/R(T)$ is constant. They form a finite group of roots of unity since they permute the finite nonempty set of nonzero finite zeros and poles. Equivalently, the reduced numerator and denominator are polynomials in $T^{\lambda(R)}$, with this exponent maximal. Indeed each has nonzero constant term, so preserving its roots with multiplicities preserves the polynomial under the rotation. In particular $1\le\lambda(R)\le m$. Attach to (4) the integer

~~~math
                              L=q\lambda(R)\lt n.                        \tag{5}
~~~

It will be enough to show that (5) is the same for any two returns in the stated range.

## Comparing strides with a large common divisor

Use subscripts $1,2$ for the data in (4)–(5), and put $g=\gcd(q_1,q_2)$. If $g\ge k^{11}$, choose integers $b_1,b_2$ not both zero with $|b_i|\le\lceil\sqrt g\rceil$ and $b_1h_1+b_2h_2=ag$ for an integer $a$. This follows by taking differences among pairs with both entries from zero through $\lceil\sqrt g\rceil$. The identity

~~~math
              R_1(Z^{q_1/g})^{b_1}R_2(Z^{q_2/g})^{b_2}=Z^a           \tag{6}
~~~

holds at $Z=\alpha^g$. Clearing the denominators gives degree $O(n/\sqrt g)<D$, by (4) and $|a|\ll n/\sqrt g$. Thus (6) holds identically. Neither $b_i$ is zero since both ratios have a nonzero finite zero or pole. A rotation preserves one of the two factors up to constants precisely when it preserves the other up to constants. Taking a nonzero power does not change this group. Substitution $T=Z^r$ multiplies its order by $r$, by taking all preimages under the power map. We obtain $q_1\lambda(R_1)=q_2\lambda(R_2)$.

## Comparing two arbitrary strides on short rows

Now take any two representations on short rows. We compare the two rational graphs by cutting their product with two monomial equations. The proof works for coprime strides.

### Finding two equations with small product of degrees

Put $Q=n/\min(m_1,m_2)$, so $q_i,h_i/m_i\le Q$. We seek two independent rows of integers $v=(a,b,c,d)$ satisfying

~~~math
             a q_1+b h_1=c q_2+d h_2 .
~~~

Give a row size $`\|v\|=\max(|a|,m_1|b|,|c|,m_2|d|)`$. Two such rows $v_1,v_2$ exist with

~~~math
             \|v_1\|\|v_2\|\ll (Qm_1m_2)^{2/3}
                         \ll n/k^{16/3}=o(D).                         \tag{7}
~~~

To see this, the integer points of size at most $t\ge1$ number at least $t^4/(m_1m_2)$, and the difference of the sides takes $O(Qt)$ values. Thus a fiber has at least a constant times $t^3/(Qm_1m_2)$ elements. A shortest nonzero solution $v_1$ has size $s\ll (Qm_1m_2)^{1/3}$ by differencing in one fiber. If all differences in a fiber are on the line of $v_1$, it has at most $1+2t/s$ elements by spacing. Taking $t$ a sufficiently large constant times $\sqrt{Qm_1m_2/s}$ supplies the second row of size at most $2t$, giving the first bound. For the second, $Qm_1m_2=n\max(m_1,m_2)\le nW$.

For each row consider the equation

~~~math
               T^a R_1(T)^b = U^c R_2(U)^d .                         \tag{8}
~~~

The pair $(\alpha^{q_1},\alpha^{q_2})$ satisfies both equations, away from poles and zeros of their factors. Clearing denominators gives nonzero polynomials of total degrees $`O(\|v_i\|)`$, since $T,R_1(T)$ are multiplicatively independent modulo constants, and likewise for $U,R_2(U)$.

These polynomials have a common irreducible complex curve through the pair. Otherwise remove their common polynomial gcd over the rationals. The remaining coprime polynomials still vanish at the pair and their nonzero resultant in $U$ vanishes at $\alpha^{q_1}$. It has degree at most twice the product of their degrees, by the Sylvester determinant, contradicting (3) and (7). If both were independent of $U$, coprimality itself would preclude the pair.

### Recovering a common parameter

Work in the function field of this curve. The first two columns of the row matrix form an invertible two-by-two block, and so do the columns $(c,d)$. Indeed if the first block were singular, an integer combination eliminates the first two columns and leaves a nonzero row on the second block. Equation (8) would then force $U$ constant. At least one first block row is nonzero, since the integer relations on $q_2,h_2$ alone have rank one. It would force $T$ constant too, impossible on the curve. Interchanging the blocks gives the other assertion. In particular both parameters vary.

Over $\mathbb C$, the two common functions (8) generate a subfield of $\mathbb C(T)$ containing $T^e$ for a positive integer $e$, by the first block determinant. Since $\mathbb C(T)/\mathbb C(T^e)$ is cyclic under the rotations by the $e$-th roots of unity, the subfield has the form $\mathbb C(T^l)$ for some $l\mid e$. By the other block the same field is $\mathbb C(U^j)$ for a positive integer $j$. Thus

~~~math
                    Z=T^l,\qquad Z'=U^j,\qquad Z'=M(Z)                \tag{9}
~~~

for a fractional linear map $M$. Indeed the rational maps in the two directions have degrees multiplying to one.

The map $M$ is defined over $\mathbb Q$. For clarity, both common functions written on the left in (8) belong to $\mathbb Q(T^l)$ since they belong to $\mathbb Q(T)$ and are invariant under rotations by $l$-th roots. This can also be seen by expanding in the power basis over $\mathbb Q(T^l)$. Likewise the two functions on the right belong to $\mathbb Q(U^j)$. One can express $U^j$ rationally in those right-hand functions with rational coefficients. In fact a representation with complex coefficients exists, and after fixing its numerator and denominator degree bounds, clearing gives linear equations over $\mathbb Q$ as identities in $U$. A rational basis of their solution space has at least one member with denominator not identically zero. Substituting the left-hand functions therefore gives $M$ over $\mathbb Q$.

Among rational points of the $Z$-line, exactly $0,\infty$ are zeros or poles of at least one of the two common functions. For $0,\infty$ this follows from the power $T^e$ obtained by a monomial combination. Every other zero or pole must come from a nonzero finite zero or pole of $R_1$, raised to the power $l$. Such a power cannot be rational since a rational algebraic unit is a sign and we excluded roots of unity. The same reasoning applies to $Z'$. The rational map $M$ therefore permutes $0,\infty$, so $M(Z)=c_0Z^{\pm1}$ with $c_0$ nonzero rational.

This monomial identity holds on the curve and hence at our original point, since both coordinates there are nonzero. It gives $\alpha^{j q_2\mp lq_1}=c_0$. As $\alpha$ is a nontorsion unit, the exponent must vanish and $c_0=1$. Thus $Z'=Z$ and $j q_2=l q_1$.

Finally consider rotations of $Z$ preserving each of the two common functions up to a constant multiplier. On lifting a rotation to $T$, this condition is equivalent to preserving $R_1$ up to constants, since some $b$ in (8) is nonzero. The rotation group in $Z$ therefore has order $\lambda(R_1)/l$, since the kernel of the rotation map from $T$ to $Z$ consists of all $l$-th roots of unity. Computing the same group in $Z'=Z$ gives $\lambda(R_2)/j$. Together with $j q_2=l q_1$ this proves the equality of (5) for the two returns.

## Splitting and projecting the offsets

For (2), take the representations with exactly two classes at $q\ge q_0$, or the family of multiples. If any returns exist, the comparison just proved gives a common $L$. For a particular return write $\lambda=L/q$. By (5) the rows after cancellation can be written

~~~math
         A(T)=D_0(T)P(T^\lambda),\qquad
         B(T)=D_0(T)Q_0(T^\lambda)
~~~

for polynomials over $\mathbb Q$ with nonzero constant terms. Split $D_0(T)$ into its parts $T^r D_r(T^\lambda)$ by residue modulo $\lambda$. The corresponding splits of $A$ and $B$ are disjoint on each row, so each part has the original signed coefficients. Substituting each nonzero part in (4) gives a return at $\alpha$, since the bracket after the common factor is removed vanishes there. Indeed $D_0(\alpha^q)\ne0$ by (3). Reduction gives signed returns at $y$. Each part uses two classes modulo $L$, different already modulo $q$. This gives $J_L\ne\varnothing$ and $J_q\subseteq J_L\bmod q$.

Conversely if $q\mid L$ belongs to the range, any return on two classes modulo $L$ is a return on two classes modulo $q$. They cannot merge into one since single rows are injective. This proves the projection rule and excludes zero projections.

## The actual gaps

Return to all representations on two short rows, or separately to all representations on two classes for a given family of multiples. Assume at least one exists. In either case we have the common $L$ of (5). Put

~~~math
    M=
    \begin{cases}
       \min(W,\lfloor(n-1)/L\rfloor)&\text{for short rows},
       \\ \lfloor(n-1)/L\rfloor&\text{for multiples}.
    \end{cases}
~~~

We have $ML\le n$ and $\sqrt{nM}=o(D)$, since in the second case $L\ge k^{11}$. For any two representations write $R_i(T)=S_i(T^{L/q_i})$ by (5), so $S_i$ is nonconstant of degree at most $M$, with $S_i(0)=\pm1$ and

~~~math
                            S_i(\alpha^L)=\alpha^{h_i}.
~~~

For $t=C_0\sqrt{nM}$ with $C_0$ a sufficiently large absolute constant, there is a nonzero integer triple with

~~~math
          aL+b h_1+c h_2=0,\qquad |a|\le t,\quad |b|,|c|\le t/M.
~~~

Indeed, among nonnegative triples in this box the sum takes at most $1+3nt/M$ values while the number of triples exceeds $t^3/M^2$. Take a difference. Hence

~~~math
                         Z^a S_1(Z)^b S_2(Z)^c=1
~~~

at $Z=\alpha^L$. Clearing gives degree at most $3t<D$, hence an identity. Taking orders at zero gives $a=0$. Both $b,c$ must be nonzero.

Normalize each $S_i$ by its constant term. Its first nonconstant Taylor coefficient $s_i$ belongs to $`\{\pm1,\pm2\}`$, as in the [four-offset argument](../2026-12-14/four-exceptional-offsets-for-two-rows-of-binary-powers.md#an-integer-sumset-from-every-mixed-collision). Indeed substituting $T^{L/q_i}$ preserves that coefficient, and in the ratio of two signed polynomials normalized to one at zero it is their first nonzero coefficient difference. Since the product of the normalized powers is one, the first nonconstant exponents must agree, and $bs_1+cs_2=0$. Therefore

~~~math
                        h_1/h_2=s_1/s_2\in\{1,2,1/2\}.
~~~

Take $u$ to be the minimum gap. This proves the gap assertion, including the four possible signed offsets modulo $L$ in (2).

## Retaining sites

Color site $i$ by $\lfloor i/u\rfloor\bmod 3$. No two sites at distance $u$ or $2u$ have the same color. Thus each color avoids every representation in the family, since the first occupied sites of its two rows have different colors. Retain the most frequent color in $I$, or all sites if the family is empty.

In particular if every inclusion-minimal signed return at such a pair admitted a representation on two short rows, the full word would have at least $2^{n/3}$ distinct sums. The theorem leaves open how to force any such representations with incompatible strides or gaps from small growth alone.
