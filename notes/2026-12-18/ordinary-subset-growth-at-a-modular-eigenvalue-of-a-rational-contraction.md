# Ordinary subset growth at a modular eigenvalue of a rational contraction

Let $p$ be prime, $n=\lceil\log_2p\rceil$ and $x\in\mathbb F_p^\times$ have order at least $n$. Choose a rational $m\times m$ matrix $U$ contracting some $\ell^q$ norm, $1\le q\le\infty$. Give its columns positive integer lengths $a_i$. Write

~~~math
 A=[\mathbb Z^m+U\mathbb Z^m:\mathbb Z^m],\qquad
 D=\sum_{i=1}^m a_i,\qquad
 B_U(T)=\det\bigl(I-U\mathop{\mathrm{diag}}(T^{a_1},\ldots,T^{a_m})\bigr).
~~~

Assume $p\nmid A$ and that $B_U(x)=0$ in $\mathbb F_p$. This is equivalent to the existence of a nonzero vector $v$ over the same prime field with $`v=U\mathop{\mathrm{diag}}(x^{a_i})v`$. If $A\le A_0$ and $D\le Cn$ for fixed $A_0,C$, there is a constant $c_{A_0,C}>0$ such that the ordinary binary sum $\sum_{j<n}\epsilon_jx^j$ of independent fair bits satisfies

~~~math
          \max_{t\in\mathbb F_p}\Pr\!\left(\sum_{j\lt n}\epsilon_jx^j=t\right)
             \le e^{-c_{A_0,C}n}.
             \tag{1}
~~~

In particular the unweighted powers at the original multiplier have at least $e^{c_{A_0,C}n}$ distinct subset sums. For $A\le2$ and $D\le24n$ their number exceeds $e^{n/55}$ at every eligible prime. Both assertions allow the dimension, lengths, matrix entries, and norm exponent to vary with the prime. Real orthogonal matrices with rational entries and rational transition matrices with column sums one and nonnegative entries are among these contractions. The usual unitary determinant and the Ising partition polynomial provide related circle constructions. [Alon and Vinzant, Section 1.2](https://www.lioralon.net/_files/ugd/594002_cc7c836b2bf14f439e1334ee1689b028.pdf#page=2)

## How the lattice index bounds the number of active rows

We may use an exponent $1\le q\le2$. Transposition exchanges $q$ with its dual and preserves $B_U$, by transposition and $\det(I-XY)=\det(I-YX)$. It also preserves $A$. Indeed if $N$ clears the entries of $U$, the lattice quotient in the definition of $A$ is the image of $NU$ on $(\mathbb Z/N\mathbb Z)^m$. Its cardinality depends only on the integer Smith invariants of $NU$, which transposition preserves. A real matrix contracting $\ell^q$ on real vectors also contracts it on complex vectors. For finite $q$, apply the real bound to $\Re(e^{it}v)$ and integrate its $`q`$th power in $t$: the mean of $|\Re(e^{it}w)|^q$ is a fixed positive multiple of $|w|^q$ for every complex scalar $w$. For $q=\infty$ the row-sum norm formula gives the same conclusion.

Let $R$ consist of the row indices that contain a nonintegral entry. Add columns one at a time whose classes enlarge the subgroup they generate modulo $\mathbb Z^m$. Let $h_j\ge2$ be the relative orders of the added classes, so $\prod_j h_j=A$. In a coordinate where all earlier columns have integral entries, multiplying the new column by $h_j$ gives an integer coordinate. If this coordinate has just become nonintegral, its absolute value before multiplying was at least $1/h_j$. Every column has $`q`$th-power norm sum at most one, so at most $h_j^q$ rows first become nonintegral at this step. After the chosen columns generate the whole lattice quotient, every nonintegral row has been counted. It follows that

~~~math
           |R|\le\sum_j h_j^q\le A^q\le A^2.
           \tag{2}
~~~

For the middle inequality use $u^q+v^q\le(uv)^q$ for integers $u,v\ge2$. When $A=1$ there are no nonintegral rows. Every minor of $U$ lies in $A^{-1}\mathbb Z$: up to sign it is an $m$-dimensional determinant completed by coordinate columns, and those columns and the chosen columns of $U$ lie in the common lattice of covolume $1/A$.

## Eliminating deterministic transitions

An integral column is either zero or a signed coordinate vector. Regard the latter as a directed edge from its column index to its one row, with weight $\pm T^{a_i}$. A nonintegral column is supported entirely on $R$, since a nonzero integral coordinate would exhaust its norm. From each $r\in R$, follow the deterministic edges until a nonintegral column $c(r)$ is reached. In this case let $b_r$ be the sum of all lengths from $r$ through $c(r)$ inclusive, and let $s_r$ be the product of the intervening edge signs. A path starting at a nonintegral column uses its own length and sign product one. Paths that stop at a zero column or enter an entirely deterministic cycle have no subsequent nonintegral transition.

On the coordinates indexed by $R$ form a matrix $V$: its column at $r$ is $s_r U_{R,c(r)}$ for a path reaching $c(r)$, and zero otherwise. Set $b_r=1$ for a zero column. For $q=1$ this matrix is a contraction by its column sums in absolute value. For $q>1$ each row of $U$ has dual norm at most one. A row hit by a deterministic edge has no other nonzero entry. Thus no deterministic edge can enter $R$, and paths starting at distinct $r$ cannot merge. The nonzero columns of $V$ then come from distinct columns of $U$, so coordinate restriction and sign changes preserve the contraction bound.

The determinant $B_U(T)$ factors as the product of $1-\sigma T^h$ over all entirely deterministic directed cycles and the polynomial
~~~math
                G(T)=\det\bigl(I-V\mathop{\mathrm{diag}}(T^{b_r})\bigr).
~~~
Here $h$ is the sum of lengths on the cycle and $\sigma$ its sign product. One verification uses the cycle expansion of a determinant. A cycle using a nonintegral transition enters $R$ immediately after that transition. Cutting at every such entrance gives exactly the paths used in the columns of $V$. In the principal-minor expansion of $G$, a set of starting rows whose paths end in the same column $c(r)$ has determinant zero by proportionality of those columns. For a set with distinct endpoints the deterministic paths are disjoint: shared vertices would have the same ultimate endpoint. Replacing each compressed edge of its cycle cover by its deterministic path and final nonintegral edge gives the corresponding cycle cover in $B_U$, with identical sign and weight. Conversely each cycle cover upstairs with some nonintegral transitions compresses uniquely if the entirely deterministic cycles are removed. These deterministic cycles can be included independently. The paths of any nonzero minor are disjoint, so $\deg G\le D$ even when some of the available paths merge.

Every principal minor of $V$ is either zero or a signed minor of $U$, and has magnitude at most one. For this last assertion each principal submatrix contracts the same norm by coordinate restriction. Its determinant is at most one in magnitude by inclusion of its real unit ball in itself and comparison of volumes. It follows that $AG$ has integral coefficients and

~~~math
                      \|AG\|_1\le A\,2^{|R|}\le A\,2^{A^2}.
                      \tag{3}
~~~

The polynomial $G$ has no zero at $|T|<1$, since $V$ contracts the complex norm and its diagonal factor has norm strictly less than one there.

## Binary growth from the marked factor

If $B_U(x)=0$, either an entirely deterministic cycle supplies a binomial vanishing at $x$, or $AG(x)=0$. Choose the vanishing polynomial $F$ accordingly. It is nonzero of degree at most $D$, with $`\|F\|_1\le\max(2,A2^{A^2})`$, and has no zero in the open unit disk. Its roots therefore include no nontorsion algebraic unit. Indeed a unit with all conjugates of modulus at least one has every conjugate on the circle by the product formula and is torsion by Kronecker's theorem. [Kronecker's theorem](https://webhomes.maths.ed.ac.uk/~chris/papers/variations1905-4.pdf#page=1)

Write $u=-n^{-1}\ln\max_t\Pr(\sum_{j<n}\epsilon_jx^j=t)$. On any sequence with $u\to0$ the known all-prime inverse at order at least $n$ supplies a monic irreducible nontorsion unit polynomial $P$ marked at $x$, of degree $d=o(n)$ and log Mahler measure $H=o(1)$. Since $P$ and $F$ are coprime over $\mathbb Q$ and share $x$ modulo $p$, their nonzero integral resultant is divisible by $p$. Evaluation on the roots of $P$ gives

~~~math
                       \ln p\le d\ln\|F\|_1+D H .
                       \tag{4}
~~~

For bounded $A,D/n$ the right side is $o(n)$, contradicting $\ln p>(n-1)\ln2$. Bounded primes are absorbed by decreasing $c_{A_0,C}$, since the first fair bit already bounds each atom by $1/2$. This proves (1). [Largest-atom inverse at eligible orders](../2026-12-17/how-many-multipliers-at-one-prime-have-a-small-ordinary-subset-sumset.md#applying-the-census-at-a-single-prime)

For the numerical bound, if the binary support counted at most $e^{n/55}$ endpoints and $n\ge256$, the fixed-scale inverse would supply such a $P$ with $d\le(\ln p)/12$ and $H<3/160$. For $A\le2$ the log norm in (4) is at most $\ln32$. Since $\ln p/n>11/16$ for $n\ge256$, (4) would give $1\le(\ln32)/12+(9/20)(16/11)<0.944$, a contradiction. For $n\le255$ each nonzero binary summand enlarges a proper nonempty sumset by at least one until saturation, giving $n+1>e^{n/55}$ at odd primes. The case $p=2$ is immediate. [Fixed-scale inverse and constants](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

## Dependence on the index and a four-coordinate family

More generally take $q\le2$ after transposition as above, put $L=2+\ln A+A^q\ln2$, and let $\Psi(v)=v^{3/2}/\sqrt{\ln v}$ for $v\ge2$, extended by a positive constant below two. Uniformly at sufficiently large eligible primes, the same argument gives the quantitative min-entropy estimate

~~~math
                u\gg\min\!\left(1,\frac{n}{D},
                                  \frac{\Psi(\ln L)}{L}\right).
                \tag{5}
~~~

Indeed the cited inverse gives $d\ll nu/\Psi(\ln(1/u))$ and $H\ll u$ at small $u$. In (4), either $Du\gg n$ or $Lu\gg\Psi(\ln(1/u))$. The second alternative implies the last term of (5) when $u\le L^{-1/2}$. Larger $u$ also exceeds a constant multiple of that term. For column-stochastic matrices (2) uses $q=1$, so the cost in $L$ is linear in $A$.

For an orthogonal example take $U$ to be half the $4\times4$ Sylvester Hadamard matrix in its usual order, the tensor square of $`\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)`$. Its four column classes modulo $\mathbb Z^4$ are the same class of order two. Thus $A=2$ and all four rows are nonintegral, attaining (2) at $q=2$. Arbitrary positive delays of total at most $24n$ give the numerical exponential bound at every root of its determinant modulo $p$. Any channel may be replaced by a path of signed unit transitions of the same total length and sign, so the determinant condition can also be realized in larger matrices.

For example take the delays $1,2,4,8$. The polynomial $2B_U$ is integral, has constant coefficient two, leading coefficient of magnitude two, and linear coefficient minus one. Its complex roots all have modulus one: the disk argument excludes interior roots and the product of the root moduli is one. At least one irreducible factor $Q$ over $\mathbb Z$ has nontorsion roots, since otherwise the leading coefficient two would divide every coefficient of the product of the monic cyclotomic factors with its scalar. This $Q$ has leading coefficient of magnitude two and no algebraic unit roots. At every prime with a root of $Q$ modulo $p$, distinct binary words of width $l$ have different endpoints whenever $2^{l-1}l^{\deg Q}<p$. Indeed a nonzero trimmed word difference has only algebraic unit roots, so its nonzero resultant with $Q$ is bounded in absolute value by $2^{l-1}l^{\deg Q}$ using the unit-circle roots of $Q$. A collision would make that resultant divisible by $p$. Hence at these marked roots the ordinary full-width support has size at least $p/n^{O(1)}$. Such roots occur at all but finitely many primes splitting completely in the splitting field of $Q$, a positive-density set. Almost all these primes have every such root of eligible order: in a dyad at binary width $n$, any smaller order makes the prime divide a nonzero $\mathrm{Res}(Q,T^j-1)$ with $j<n$. Their product has logarithmic size $O_Q(n^2)$ by the same circle bound, and hence has $O_Q(n)$ prime divisors in the dyad. [Chebotarev density theorem, Milne, Corollary 8.32](https://www.math.ucsd.edu/~csorense/teaching/math204B_W19/Milne_ANT.pdf#page=148)
