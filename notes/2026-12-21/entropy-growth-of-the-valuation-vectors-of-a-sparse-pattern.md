# Entropy growth of the valuation vectors of a sparse pattern

## When the sumset of the chosen residues is small

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, let $q\ge2$ be an integer and suppose $\beta=\alpha^q$ has degree $d$. Write $H=\ln M(\alpha)$ and $s=\ln M(\beta)=qH$. Take $`A\subseteq\{0,\ldots,q-1\}`$ with $m=|A|$. For a finite set of integer positions $I$ in these residue classes, let $\Lambda_I$ be the lattice of integer relations on the powers $\alpha^i$ for $i\in I$, in the Euclidean coefficient metric. Sumsets and additive energy of residue sets are taken in $\mathbb Z/q\mathbb Z$.

**Theorem.** There are absolute $\kappa>0$ and $m_0$ such that whenever

~~~math
          m\ge m_0,\qquad s\le\ln(m/100),\qquad |A+A|\le m^{1+\kappa},
~~~

every nonzero sublattice $M\subseteq\Lambda_I$ satisfies

~~~math
         \boxed{\displaystyle
           \frac{\ln\det M}{\mathop{\mathrm{rank}}M}\ge\frac{s}{m}.}     \tag{1}
~~~

Here $\det$ means covolume in the span. In particular the result applies to any interval or arithmetic progression of $m$ residues, even if its ordinary integer representatives preserve every additive quadruple in the cycle. The [earlier arbitrary-row bound](a-logarithmic-threshold-for-arbitrary-residue-classes.md#keeping-the-entropy-of-the-whole-word) gives (1) through $s=m\ln m/(2(m-1))$ for unrestricted $A$.

More precisely, keeping just the size and measure hypotheses, a violation of (1) forces a subset $D\subseteq A$ of size at least $m/12$ with the following property. Every collection of at least $m^{2-\kappa}$ ordered pairs in $D^2$ gives **more than $m^{1+\kappa}$ distinct sums**. In particular

~~~math
      \#\{(a,b,c,e)\in D^4:a+b=c+e\pmod q\}\le 2m^{3-\kappa}.        \tag{2}
~~~

Indeed the sums of multiplicity at least $m^{1-\kappa}$ number at most $m^{1+\kappa}$. They account for fewer than $m^{2-\kappa}$ pairs, each having at most $m$ partners in an equality of sums. All other pairs have fewer than $m^{1-\kappa}$ partners. Taking all pairs also gives the stated sumset criterion after increasing $m_0$.

For ordinary sums with independent fair bits on $I$, (1) implies

~~~math
      -\ln\max_y\Pr\left(\sum_{i\in I} B_i\alpha^i=y\right)
                         \ge (1-o(1))\frac{s}{m}|I|                  \tag{3}
~~~

as $m\to\infty$, uniformly over the finite sets. In fact at threshold $v=s/m\to0$ the zero lattice minimizes the lattice cost. Use the [scalar Fourier estimate (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) with auxiliary integer $\lfloor1/v\rfloor$ and the bound $|\cos(y/2)|\le\exp(-(1-\cos y)/4)$ on the absolute characteristic factor. For $N$ full periods this retains $(1-o(1))NqH$ even when $m/q\to0$. The same bounds on binary counts hold at reductions preserving binary equalities on $I$. For example on $N$ periods it suffices that $\ln p>Ns+d\ln(qN)$ by the integral norm of a nonzero difference. The exponent per selected site in (3) can still tend to zero.

## Finding one equation on many rows

Suppose (1) fails, and set $v=s/m$. Translating all positions by a multiple of $q$ and padding by zeros, we obtain a violation on a rectangle of $m$ rows indexed by $A$ and $N$ times $0,\ldots,N-1$. A coefficient at row $a$ and time $j$ multiplies $\alpha^a\beta^j$. On width $J$ let $M_J$ be the greatest-rank minimizing lattice for the cost

~~~math
 C_v(J)=\min_{L\subseteq\Lambda_{A+q[0,J)}}
       \{\ln\det L+v(mJ-\mathop{\mathrm{rank}}L)\},
~~~

using integer times, with $\det 0=1$. Put $w=C_v(N)/N<s$. For multiples $J$ of $N$, disjoint copies give $C_v(J)\le wJ$. All limits in $J$ below fix every input to the violation.

Use $T$ for the time shift on each row. By the [fixed-cost shift argument](a-logarithmic-threshold-for-arbitrary-residue-classes.md#shifting-at-fixed-cost), the spans over $\mathbb Q(T)$ stabilize at a space $W$ of dimension $r\ge1$ containing no coordinate axis. We have

~~~math
       \mathop{\mathrm{rank}} M_J=rJ-O(1),\qquad
       \ln\det M_J\le vrJ-(s-w)J .
~~~

Write $b$ for the number of rows used by $W$, so that $r<b\le m$. All but $O(1)$ positions of these rows are active, by shifting a fixed polynomial basis. The [active coordinate bound (4)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs) therefore gives

~~~math
              (b-r)\ln(1/(2v))\le 2s.
~~~

Since $v\le\ln(m)/m$, it follows that $b-r\le2$ for all sufficiently large $m$.

Let $B$ count the sets of $r$ rows onto which $W$ projects isomorphically. The [coordinate projection argument](a-logarithmic-threshold-for-arbitrary-residue-classes.md#volume-in-several-coordinate-projections) gives

~~~math
                 \tfrac12\ln B\le vr-(s-w)\lt vr .
~~~

Indeed use all $B$ projections in that argument. The number of omitted Fourier frequencies remains $O(1)$ as $J$ grows with the list fixed, and the sum of the squared projection volumes at each frequency is one. Since $B\ge r+1$, we have $r>m/3$ for large $m$. Otherwise $\ln(r+1)/(2r)\ge 3\ln(1+m/3)/(2m)>v$.

Write $W$ on its $b$ used rows as the kernel of a $(b-r)\times b$ matrix over $\mathbb Q(T)$ of full row rank. Its columns are nonzero because $W$ contains no coordinate axis. If $b-r=2$, the number of unordered pairs of nonparallel columns is $B$, by projecting onto the complementary rows. Unless a parallel class contains more than $b/2$ columns, there are at least $b^2/4$ such pairs. This is impossible since $B<e^{2s}\le m^2/10000$. If $b-r=1$, all columns are parallel.

In either case choose a parallel class $D_0$ of size $h>b/2>m/6$. Let $L_J$ be the sublattice of $M_J$ supported on $D_0$. Its polynomial rows $X_a(T)$ satisfy one equation

~~~math
               \sum_{a\in D_0} u_a(T) X_a(T)=0,
                    \qquad u_a\in\mathbb Q(T)\setminus\{0\}.          \tag{4}
~~~

In fact $W$ supported on $D_0$ has dimension $h-1$. The projection of $W$ onto the outside rows has dimension $r-(h-1)$, hence on polynomial lists of width $J$ that projection has rational dimension at most $(r-h+1)J$ by selecting independent coordinates. Thus

~~~math
      \mathop{\mathrm{rank}} L_J=(h-1)J-O(1),\qquad
                       \ln\det L_J\le wJ .                            \tag{5}
~~~

Here and below the sublattice supported on a coordinate subset has covolume at most that of the original lattice. Indeed projection to the omitted coordinates has integral image and contracts the orthogonal quotient by the kernel.

## How a pair of rows specializes

For distinct $a,b'\in D_0$, write $u_a/u_{b'}=P/Q$ with nonzero integer polynomials coprime in $\mathbb Z[T]$. We claim

~~~math
           \ln M(P),\ \ln M(Q)\le w,\qquad
              Q(\beta)\ne0,\qquad P(\beta)/Q(\beta)=\alpha^{a-b'}.    \tag{6}
~~~

Indeed retaining only these two rows in $L_J$ leaves rank $J-O(1)$ by (5). All pairs have the form $(QZ,-PZ)$ with $Z\in\mathbb Z[T]$, by (4) and unique factorization. Either single-row projection is injective on this lattice and contracts volume. A rank-$`k`$ lattice of integral multiples of a nonzero integer polynomial $F$ has log covolume at least $k\ln M(F)$. In an integer basis with increasing last nonzero position, each orthogonal residual is a real polynomial multiple of $F$ with leading coefficient a nonzero integer multiple of that of $F$. Jensen and Parseval give length at least $M(F)$, including for nonmonic $F$. Applying this to each projection and letting $J$ grow proves the measure bounds.

If $\alpha^a Q(\beta)\ne\alpha^{b'}P(\beta)$, every such $Z$ must vanish at $\beta$ by the original scalar equation. Then each $QZ$ is an integral multiple of $Q$ times the monic minimal polynomial of $\beta$. This would give $w\ge \ln M(Q)+s\ge s$. Consequently the equality holds, and coprimality rules out both values being zero. This proves (6).

## A large subset preserving the quadruples

Write $p_{a,j}$ for the squared length of the projection of a coordinate vector off the span of $L_J$ in the $hJ$ coordinates. Their sum is $J+O(1)$ by (5). Thus on an infinite subsequence of $J$ there is a fixed $D\subseteq D_0$, $|D|\ge h/2$, such that

~~~math
                 \frac1J\sum_{j=0}^{J-1}p_{a,j}\le 3/h
                                      \qquad(a\in D).                 \tag{7}
~~~

Pass to that subsequence. For every quadruple $a,b',c,e\in D$ with $a+b'\equiv c+e\pmod q$ we have

~~~math
                 u_a u_{b'}=T^z u_c u_e,
                       \qquad z=(a+b'-c-e)/q .                       \tag{8}
~~~

Here are the details with averaged projection lengths. Interchange the sides to have $z=0$ or $1$. The case $a=e$ or $b'=c$ is immediate. In two copies of $L_J$ replace by sums each of the following disjoint pairs.

* Row $a$ at time $j$ in the first copy and row $c$ at time $j+z$ in the second, for $0\le j<J-z$.
* Row $e$ at time $j$ in the first copy and row $b'$ at time $j$ in the second, for $0\le j<J$.

Leave all other coordinates alone. The [two-copy argument](a-logarithmic-threshold-for-arbitrary-residue-classes.md#two-copies-and-an-additive-quadruple) shows that if (8) fails then this map is injective on the product of the spans. The common kernel would have to satisfy (4) on each copy, with polynomial lists of the form $(X e_a+Y e_e,-T^z X e_c-Y e_{b'})$ in row unit vectors. The determinant of those two equations is nonzero. The image has rank $2(h-1)J-O(1)$ among $2(h-1)J+z$ coordinates. It satisfies the scalar relation obtained by adding the first reading to $\alpha^{e-b'}$ times the second. Restricting to the second family of paired outputs leaves rank $J-O(1)$ on a single row at $\beta$, so the image has log covolume at least $Js-O(1)$.

For the upper bound, first project off the normalized pair differences. The squared volume ratio on the two spans equals the determinant of the Gram matrix of these differences projected off the two spans, by $\det(I-UV)=\det(I-VU)$. Each diagonal entry is the mean of the two input projection lengths squared. By (7) their average over the $2J-z$ pairs is at most $6J/(h(2J-z))$. Hadamard's inequality and the arithmetic-geometric mean inequality, followed by a factor $\sqrt2$ per pair for the unnormalized sums, bound the log covolume of the image above by

~~~math
        2wJ+\frac{2J-z}{2}\ln\frac{12J}{h(2J-z)}
                        = J(2w+\ln(6/h))+O(1).
~~~

This contradicts the lower bound since $w<s\le\ln(m/100)<\ln(h/6)$. Hence (8) holds.

## A map into a short integer ball

Let $\theta>1$ be the real root of $X^3-X-1$, and let $\lambda=\ln\theta$. By [Smyth's nonreciprocal bound](https://arxiv.org/pdf/1211.3110#page=2), every primitive nonreciprocal irreducible polynomial other than $T$, normalized to have positive leading coefficient, has log measure at least $\lambda$. Here reciprocity allows either sign. The bound is immediate if the leading coefficient has magnitude at least two. Since $H\le\ln(m)/m$, for large $m$ the unit $\alpha$ is conjugate to $\alpha^{-1}$.

Use the finitely many such nonreciprocal factors occurring in the numerators or denominators of (4). For $a\in D$ put

~~~math
                F(a)=(\mathop{\mathrm{ord}}_P u_a)_P\in\mathbb Z^j .
~~~

The order is the exponent of an irreducible factor in a rational function. From (6) and multiplicativity of Mahler measure,

~~~math
                    \|F(a)-F(b')\|_1\le 2w/\lambda .                 \tag{9}
~~~

If the vectors agree, $R=u_a/u_{b'}$ has only reciprocal factors and powers of $T$, up to a rational scalar. Thus $R(1/T)=\pm T^i R(T)$ for some integer $i$. Applying the field automorphism $\alpha\mapsto\alpha^{-1}$ to (6) gives $\alpha^{-(a-b')}=\pm\alpha^{qi+a-b'}$, forcing $q\mid 2(a-b')$ since $\alpha$ is nontorsion. Each vector therefore has at most two preimages. Finally (8) shows that $F(a)+F(b')$ is determined by $a+b'\bmod q$, as $T$ is excluded from the list of factors.

## Entropy growth in the integer ball

We use natural logarithms. For each fixed $K>0$ there is $\gamma_K>0$ with the following property for finitely supported integer random variables $X,Y$, which may be dependent. Write $h=\mathsf H(X)+\mathsf H(Y)$. If

~~~math
       \mathbb E(|X|+|Y|)\le Kh,\qquad
       \mathsf I(X;Y)\le\gamma_K h ,
~~~

then

~~~math
                   \mathsf H(X+Y)\ge(1/2+\gamma_K) h .              \tag{10}
~~~

To prove this, first note that an integer variable with mean absolute value $M$ has entropy at most $\ln(C(1+M))$ for an absolute $C$, by comparison with the probability proportional to $\exp(-|x|/(1+M))$. Thus $h$ is bounded in terms of $K$. If (10) failed for arbitrarily small $\gamma_K$, take a sequence with positive $h$, mutual information $o(h)$ and sum entropy at most $(1/2+o(1))h$.

If $h$ stays bounded away from zero, take a limit of the joint laws. They are tight by the first moments. The marginal and sum entropies converge, since a tail of mass $p$ and bounded absolute first moment contributes at most $p\ln(C(1+M/p)/p)$. The joint entropies converge as well by using the sum of the two conditional marginal bounds in the tail. The limiting variables are independent and have equal positive entropies, since the sum of independent variables has entropy at least the larger entropy. Equality would force the law of one variable to be invariant under translation by a nonzero difference of values of the other. This is impossible for an integer probability law.

If $h\to0$, put $p=\Pr(X\ne0)$, $r=\Pr(Y\ne0)$ and $t=\Pr(X\ne0,Y\ne0)$. Then $p+r\le Kh$, and the two binary entropies give $p+r=o(h)$. Comparing the joint law to the product law on the event of two nonzeros gives

~~~math
               \mathsf I(X;Y)\ge t\ln(t/(pr))-t ,
~~~

with zero contribution when $t=0$. If $t\ge h^{3/2}$ then $\ln(t/(pr))\ge\tfrac12\ln(1/h)-2\ln K$. Hence $t\ln(1/t)=o(h)$ in that case, and the same conclusion holds directly when $t<h^{3/2}$. Given $X+Y$ and outside this event, there are at most two possible pairs. Only a nonzero sum permits two possibilities there. On the event itself the conditional first moments are at most $Kh/t$. Thus

~~~math
     \mathsf H(X,Y\mid X+Y)
          \le h_2(t)+(p+r)\ln2+2t\ln(C(1+Kh/t))=o(h)
~~~

where $h_2$ is binary entropy and the last term is zero at $t=0$. This contradicts the assumed sum entropy since $\mathsf H(X,Y)=h-o(h)$. This proves (10).

## Sums from a large collection of pairs

Suppose at least $m^{2-\kappa}$ pairs of $D$ give at most $m^{1+\kappa}$ sums. Choose one pair uniformly from this collection, map its entries by $F$, and translate both vectors by the same fixed vector so that their $\ell^1$ norms are at most $2w/\lambda$, using (9). Write $X,Y$ for the resulting random vectors. The fiber bound and (8) give

~~~math
 \begin{aligned}
        \mathsf H(X,Y)&\ge(2-\kappa)\ln m-\ln4,
     &  \mathsf H(X+Y)&\le(1+\kappa)\ln m .
 \end{aligned}
~~~

At coordinate $i$, condition on both vectors at all preceding coordinates. Write $h_i$ for the sum of the two marginal entropies of the conditional law, $I_i$ for its mutual information, and $M_i$ for its expected sum of absolute values. These are functions of the conditioning data. The chain rule gives

~~~math
 \begin{aligned}
     \sum_i\mathbb E h_i &\ge \mathsf H(X,Y),&
     \sum_i\mathbb E I_i
         &= \sum_i\mathbb E h_i-\mathsf H(X,Y)\le \kappa\ln m+\ln4 ,

     \\ \sum_i\mathbb E M_i&\le (4/\lambda)\ln m .
 \end{aligned}
~~~

Here $\sum_i\mathbb E h_i\le\mathsf H(X)+\mathsf H(Y)\le2\ln m$. Fix $K=32/\lambda$ and let $\gamma=\min(\gamma_K,1/4)$. Choose $0<\kappa\le\gamma/16$. The terms failing either $M_i\le Kh_i$ or $I_i\le\gamma h_i$ have total expected $h_i$ at most

~~~math
           (\ln m)/8+(\kappa\ln m+\ln4)/\gamma .
~~~

Consequently the remaining terms carry at least $\ln m$ in expected $h_i$ for large $m$. On these use (10). On all others the entropy of the conditional sum is at least $h_i/2-I_i$ by further conditioning on either summand. The chain rule for $X+Y$ conditions on less information than the preceding vector pairs. It follows that

~~~math
 \begin{aligned}
  \mathsf H(X+Y)
     &\ge \tfrac12\sum_i \mathbb E h_i-\sum_i\mathbb E I_i+\gamma\ln m

     \\ &\ge (1+\gamma-3\kappa/2)\ln m-\tfrac32\ln4 .
 \end{aligned}
~~~

This contradicts the upper bound and proves the theorem.
