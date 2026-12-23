# Weighted sums of arbitrarily many copies from two ordinary counts

## Two counts at the original prime width

At an $n$-bit prime $p$ take $x$ of order at least $n$. Write

~~~math
 A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad
 S=\ln|A|,\qquad k=\log_2\frac{|A+A|}{|A|}.
~~~

Here $k$ uses base two. For a nonzero list $`a=(a_1,\ldots,a_l)`$ of integers define

~~~math
  A(a)=\{a_1y_1+\cdots+a_ly_l:y_i\in A\},\qquad R=\sum_i|a_i|.
~~~

Take **primitive lists**, meaning that the gcd of all the coefficients is one. Neither the number of coefficients nor the size of a smallest sublist witnessing coprimality is fixed.

**Theorem.** Suppose $n\to\infty$, $S=o(n)$ and $k\le n^{1-\delta}$ for any fixed $`0<\delta<1`$. Uniformly for every such list with $2\le R\le\exp(n/(4k))$,

~~~math
 \boxed{\displaystyle
       \min\left(S,\ln\frac{|A(a)|}{|A|}\right)
                    =(1+o(1))\min(S,k\ln R).}                         \tag{1}
~~~

Thus the **entire expansion up to the square of the original count** is determined to leading order by $`|A|`$ and $`|A+A|`$. A separate [exact crossing estimate](a-single-missing-value-for-any-primitive-list-of-weights.md#sharp-location-of-the-crossing) forces the full square once $R$ exceeds a polynomial times the progression length in (2). For two nonzero coefficients the left side never needs truncation, since the input has just $`|A|^2`$ pairs. For longer lists the assertion above the transition is a lower bound $`|A(a)|\ge |A|^{2-o(1)}`$.

Let $L$ be the greatest integer such that $A$ contains $y,y+w,\ldots,y+Lw$ for one nonzero $w$. Then

~~~math
           \boxed{\displaystyle \ln L=(1+o(1))S/k.}                   \tag{2}
~~~

One can attain (2) with a single progression that survives prescribing bits at any sites with pairwise distances at least $\lceil k(\ln n)^5\rceil$. The word realizing each point can depend on the prescription. If we use $A-A$ and require $y=0$, the answer in (2) is unchanged. There is no search cutoff in (2).

## The lift and the size of a progression

Put $N=n$ in the [degree bound (3)](a-finite-list-from-small-doubling-on-a-fraction-of-the-subset-sums.md#a-degree-bound-for-a-small-part-of-one-row), using the whole set as the subset. The hypotheses hold since $k\ln 2\le n^{1-\delta}\ln 2$. There is a nontorsion algebraic unit $\theta$ reducing to $x$, with minimal polynomial $P$ of degree $d=O(k)$ and log measure $H$, with

~~~math
        nH\le S\le nH+d\ln(8n).
~~~

Here $H\to0$, $d\to\infty$, and $d\ln n=o(nH)$ by the [degree estimate (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution). Thus $S\sim nH$. Apply [binary doubling at every decay rate (1)](rounding-from-both-ends-and-binary-doubling-at-every-decay-rate.md#the-estimate) with $`T=c_\delta\ln d`$ for a sufficiently small fixed positive $`c_\delta`$. Indeed $n\ge d e^{2T}$ and $\sigma=o(T)$ there. It follows that

~~~math
                         k=(1+o(1))d .                               \tag{3}
~~~

All weighted comparisons needed in (1) lift exactly. Any nonzero difference has log absolute norm at most

~~~math
           nH+d\ln(nR)\le (1/4+o(1))n<\ln p.
~~~

Thus a vanishing reduction implies equality at $\theta$. We use the same letter for a sumset before reduction when no ambiguity arises.

The [grid with prescribed bits](a-binary-grid-with-arbitrary-local-bit-prescriptions.md#a-progression-inside-the-sumset-after-fixing-digits) gives in characteristic zero the inclusion

~~~math
       w\left\{\sum_{i=0}^{d-1}b_i\theta^i:0\le b_i\lt M\right\}
           \subseteq A-y,\qquad w\ne0,\qquad
       \ln M=nH/d-O(\ln n).                                           \tag{4}
~~~

Precisely, $y$ is the translation into $A$. To detail the change of width, in the proof there take the lifted degree $d$ in place of $r$ and use $n$ positions. The short multiplier and initial width depend only on the unit. The window has length $O(d\ln(2d)/H)=O(d(\ln n)^4)=o(n)$, so eventually it meets at most one prescribed site. All estimates before reduction apply. The step count at budget $dM$ is at least $\exp(nH-d\ln(dM)-O(d\ln(2n)))$ by the [zonotope construction (9)](a-common-grid-in-the-differences-at-the-quadratic-width.md#constructing-all-steps-and-all-their-combinations). Choose the implicit loss in $\ln M$ sufficiently large and round down. This gives a nonzero step. Properness follows from independence over $\mathbb Q$ and transfer of the binary equalities.

For the converse let $v,qv\in A-A$ with $v\ne0$ and $q=\lfloor n\exp(nH/d)\rfloor+1$. The relation lifts since $`nH+d\ln(n(q+1))\le 2nH+O(d\ln n)<\ln p`$. Then the norm of the lifted $qv$ is at least $q^d$ in absolute value and at most $n^d\exp(nH)$, impossible. Any longer progression inside $A$ or starting at zero in $A-A$ would give such a pair. This proves (2).

## The lower bound up to almost the full height

Discard zeros and translate the weighted set to use positive coefficients, using $`-A=A-\sum_i\theta^i`$. For this positive list $A(a)\subseteq R A$, so the upper estimate in (1) follows at once from the [doubling theorem (1)](rounding-from-both-ends-and-binary-doubling-at-every-decay-rate.md#the-estimate) with $j=1,t=R$. We prove a matching lower bound first for

~~~math
              R\le\exp(nH/d-C\ln n)                                  \tag{5}
~~~

for a sufficiently large absolute $C$. The proof must also handle bounded $R$, where an error of order $d\ln n$ could exceed the entire gain.

Use $`Q,D=d+a_0,B,Z`$ and the interval $I$ of the [two-ended rounding argument](rounding-from-both-ends-and-binary-doubling-at-every-decay-rate.md#choosing-the-interval-by-volume), with $`a_0=o(d)`$ the extra degree. Put

~~~math
             B'=\mathcal C_1(I;1/n)\cap\mathbb Z^D .
~~~

By (3)–(4) there, $`\ln|B'|\ge\ln|Z|-o(d)`$, and for $b\in B'$ we have

~~~math
               b+\left(\mathbb Z^D\cap (2/n)Z\right)\subseteq B.       \tag{6}
~~~

We will count weighted sums above every $b$ simultaneously.

There is a saturated sublattice $\Lambda\subseteq\mathbb Z^D$ of rank $d$ with a basis $`u_i`$ such that

~~~math
                u_i\in \frac1{10ndR}Z\qquad(1\le i\le d).             \tag{7}
~~~

To see this write $Q=P F$. The [bound on the extra factor](a-longer-starting-width-for-doubling-at-small-measure.md#estimating-the-extra-degree) gives $`E_F(d)\ll d\ln(2d)`$ with $E$ the log determinant excess of the shifts, and $F$ is a product of cyclotomic factors, possibly empty. If a pure substitution $X\mapsto X^e$ was used, split the $d$ shifts into $e$ residue classes as in the [short multiplier proof](a-common-grid-in-the-differences-at-the-quadratic-width.md#a-short-multiplier-between-two-relation-lattices). Minkowski gives a nonzero integral multiple $G$ of $F$ of degree below $D$ with $`\|G\|_1\le d^{O(1)}`$. Since $P\nmid F$ and $`\deg(G/F)<d`$, we have $P\nmid G$.

Put $h=n-D-d$. The power columns modulo $P$ at length $h$ map the coefficient cube of radius $1/2$ onto a zonotope of volume at least $\exp((h-d)H)$ by the Gram determinant argument preceding [equation (9)](a-common-grid-in-the-differences-at-the-quadratic-width.md#constructing-all-steps-and-all-their-combinations). Scale that body by

~~~math
                     \epsilon=\frac1{100 n d^2 R\|G\|_1}.
~~~

Its new volume exceeds one by (5). Subtract two integral points of a translate, obtaining a nonzero integral reading $z$ with a real representative bounded by $\epsilon$ in every coefficient. Multiply by $X^iG$ for $`0\le i<d`$ and reduce modulo $Q$. Each reading is integral since replacing the representative by its integral power coordinates changes the product by a real multiple of $Q$. They lie in $`2\epsilon\|G\|_1 Z`$ and are independent by reduction modulo $P$. Take the saturation of their span over the integers. A basis of this saturation may be chosen with each vector a combination of the displayed vectors with coefficients of magnitude at most one. Indeed intersect the lattice with the successive real spans, take a generator of each rank-one quotient, and reduce the earlier coefficients modulo one using the original vectors. The new coefficient is at most one since the original vector was available. This proves (7).

For each $`0\le v<R`$ there are integers $`c_i(v)`$ with

~~~math
               \sum_i a_i c_i(v)=v,\qquad |c_i(v)|\le 2R .
~~~

Choose an index with maximal coefficient $`M_0`$. Work modulo $`M_0`$ using the other coefficients, which generate the whole cyclic group by primitivity. Reduce each coefficient of this combination into $`[0,M_0-1]`$ and correct the result at the maximal index. This gives the indicated bound independent of the list length.

Now for each $b\in B'$ and every $`v=(v_1,\ldots,v_d)\in\{0,\ldots,R-1\}^d`$, the sum

~~~math
          Rb+\sum_{j=1}^d v_j u_j
           =\sum_i a_i\left(b+\sum_{j=1}^d c_i(v_j)u_j\right)          \tag{8}
~~~

is a weighted reading on $B$ by (6)–(7). All $`|B'|R^d`$ results are distinct. Indeed any collision gives $R(b-b')\in\Lambda$, so $b-b'\in\Lambda$ by saturation. The coordinates modulo $R$ then identify $v$, and $b$ follows.

Projecting to $P$ loses at most $`r_R`$ points per fiber in the [kernel estimate (5)](rounding-from-both-ends-and-binary-doubling-at-every-decay-rate.md#removing-the-extra-directions). Since $`r_1|A|\le |Z|\exp(o(d))`$ and $`r_R/r_1\le(1+4R)^{a_0}`$, we conclude

~~~math
          \ln\frac{|A(a)|}{|A|}
                  \ge d\ln R-a_0\ln(1+4R)-o(d).
~~~

This proves the lower bound in (1) throughout (5).

## Crossing the threshold with any primitive list

We use an elementary interval observation. For $`J=\{0,\ldots,M-1\}`$, $M\ge2$, one has

~~~math
             \left|\sum_i a_i\cdot J\right|
                     \gg M\min(M,R)                                  \tag{9}
~~~

in the integers, with the dot denoting scalar multiplication. If $`M_0=\max_i a_i\ge M/2`$, the other coefficients generate the residues modulo $`M_0`$. Starting at zero, at most $M-1$ additions reach at least $`\min(M,M_0)`$ residues, since the reached set grows at every step before it is full. Adding $`M_0\cdot J`$ gives $M$ values per residue. If $`M_0<M/2`$, reserve the entire maximal coefficient for the end. Each residue has a representative from at most $`M_0-1`$ additions. On each other coefficient at least $\lfloor M/2\rfloor$ copies remain. Make a chain with these copies of the other coefficients. Starting from each chain point, add a residue representative and then $0,\ldots,M-1$ copies of the maximal coefficient. Every residue representative is between $0$ and $`(M_0-1)M_0`$. Thus the resulting sets contain the entire integer interval from the chain point plus $`(M_0-1)M_0`$ to the chain point plus $`(M-1)M_0`$. The intervals overlap or touch, as the gaps are at most $`M_0`$. Together they give $\gg MR$ values. This proves (9).

Use (4) for each input to $A(a)$, varying the $d$ coordinates independently. In characteristic zero the resulting count is at least the $d$-th power of (9), by independence of the power basis and cancellation of the common nonzero step. It survives the reduction by the norm check after (3). For $R$ beyond (5) we have $\ln M,\ln R\ge nH/d-O(\ln n)$, so

~~~math
             \ln|A(a)|\ge 2nH-O(d\ln n)=(2-o(1))S .
~~~

This finishes (1).
