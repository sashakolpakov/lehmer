# A common progression for the gaps of all primitive collisions

## The union of the gaps

Let $\alpha$ be a nontorsion algebraic unit. Fix $A\ge1$ and an integer $K\ge3$. For distinct integer positions consider all relations

~~~math
   \sum_{i=0}^{l-1}c_i\alpha^{t_i}=0,\qquad
   0=t_0\lt t_1<\cdots\lt t_{l-1},\quad l\le K,\quad
   c_i\in\mathbb Z\setminus\{0\},\qquad \ln\sum_i|c_i|\le K^A
~~~

with no proper nonempty zero subsum. Call these relations primitive. Let $U$ be the union of all differences $`t_i-t_j`$ in these relations, with **no span limit**. Fix any one of the relations $F$, with positions $`0,s_1,\ldots,s_m`$.

**Theorem.** For each fixed $`0<\epsilon\le1`$ there is one positive integer $d$ for which

~~~math
 \begin{aligned}
     d&\mid b\,\mathop{\mathrm{lcm}}(1,\ldots,\lfloor K^\epsilon\rfloor),
                   \qquad b\le K^{O_{A,\epsilon}(1)},
     \\ d U &\subseteq
      \left\{\sum_{i=1}^m a_i s_i:\ a_i\in\mathbb Z,\quad
                             |a_i|\le K^{O_{A,\epsilon}(K)}\right\}.
 \end{aligned}                                                       \tag{1}
~~~

One can instead take $`d\le K^{O_A(1)}`$ if the coefficient bound in (1) is increased to $`K^{O_A(K\ln K)}`$.

In particular, the largest number of elements of $U$ with pairwise distinct subset sums is

~~~math
                    \boxed{O_A(mK\ln K).}                             \tag{2}
~~~

Indeed, use (1) with $\epsilon=1$. For $r$ such elements and coefficient bound $R$, we have $2^r\le(1+2rR)^m$. Taking logs and absorbing $\ln(r/m)$ gives (2). More generally the sum of $j$ copies of $U$ has size at most $(1+2jR)^m$. These bounds concern addition of the **integer gaps themselves**.

## A test at the original prime

Let $`n=\lceil\log_2 p\rceil`$ for an odd prime $p$ and let $x$ have order at least $n$ modulo $p$. Use the primitive signed collisions among the first $n$ powers of $x$, with at most $K$ nonzero terms. Primitivity refers to the signed terms after cancelling positions common to both binary readings. If any such collision has $m+1$ terms, then either

~~~math
         \frac1n\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|
                    \gg\frac1{\ln(2K)}                               \tag{3}
~~~

or the union of the integer differences of positions from **all** these collisions satisfies (1) and (2) with $A=1$. The generators can be the differences from the first position of that chosen collision. In particular one may use any [first collision](a-strip-of-distinct-binary-sums-at-a-first-collision.md#the-prime-bound-and-the-rate) of weight at most $K$ as the reference. Its primitivity follows by splitting any vanishing proper subsum from its complement, one of which must have smaller span.

Indeed, outside (3) the [all-prime inverse after (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) lifts all these signed relations simultaneously to a single nontorsion unit $\alpha$. Any zero subsum at $\alpha$ would reduce to a zero subsum at $x$. Thus every lifted relation is primitive. This test leaves open the case of a small joint set of gaps and the case where all collisions are heavy.

## A small collection of relations

Fix a constant $B\ge1$. Take $F$ together with any list of at most $w\le B\ln(2K)$ further relations. Use separate variables for each positive position in each relation, even if the same integer occurs twice in the list. There are $N\le(w+1)K$ variables. Write $u$ for the vector of their actual positions.

The [simultaneous hypersurface theorem](a-polynomial-bound-on-the-last-lattice-minimum.md#a-simultaneous-model-and-a-separating-direction) applied to the linear equations at $\alpha^u$, with size parameter $(w+1)K$, gives a free abelian group $J=\mathbb Z^N/\Lambda$ of rank $a\ge1$. Write $`g_i`$ for the images of the coordinate vectors, with $`g_1,\ldots,g_m`$ those from $F$, and use zero for every constant term. A homomorphism $\ell:J\to\mathbb Z$ recovers the actual positions. A rationally irreducible noncyclotomic Laurent polynomial $P$ in the character ring divides all the equations in $\mathbb Q[J]$ and vanishes at $Y^g=\alpha^{\ell(g)}$. There are $N-a$ independent lattice rows of maximum norm at most $`((w+1)K)^{O_A(1)}`$. A surjection $J\to\mathbb Z$ separating the labels of $F$ gives $F$ span at most

~~~math
       R_0=\exp\big(C_{A,B}(w+1)K\ln(2K)\big).                       \tag{4}
~~~

We enlarge the constant in (4) below.

The support differences of $P$ generate $J$. Translate its support into the subgroup of differences and split each equation by cosets of this subgroup. Each nonempty component remains divisible by the translated $P$, as is seen by splitting the quotient. Each would vanish at the mark. By primitivity each equation occupies just one coset, and that coset contains zero. This proves the assertion since the labels together generate $J$.

Consequently $`J_F=\langle g_1,\ldots,g_m\rangle`$ has full rank in $J$. Indeed any rational linear functional zero on these labels gives $F$ width zero. Widths add under multiplication, so this functional is zero on the support differences of $P$.

Choose $a$ independent labels from $F$. Their coordinate vectors together with the $N-a$ lattice rows above form an invertible integer matrix. By Hadamard all its minors have magnitude at most $`R_0`$ upon enlarging the constant. It follows that

* $`[J:J_F]\le R_0`$, by computing the index using these rows and labels before saturation,
* every label in $J\otimes\mathbb Q$ is a rational combination of the chosen labels with integer numerators and common positive denominator at most $`R_0`$ in absolute value,
* the kernel of $\mathbb Q^m\to J\otimes\mathbb Q$ on the reference labels is spanned by integral rows of maximum norm at most $`R_0`$, by clearing denominators in the expressions for the remaining reference labels.

## A polynomial bound on the index

For all sufficiently large $K$ depending only on $A,B$ we claim

~~~math
                           [J:J_F]\le K^{A+5}.                        \tag{5}
~~~

Put $`h=[J:J_F]`$ and $`E=\mathbb Q(\mu_h)`$. Choose an irreducible Laurent factor $R$ of $P$ over $E$. All such factors are conjugate up to units. Thus their supports agree up to translation and the differences of the support of $R$ generate $J$, since they generate a subgroup containing all differences for the product. The $h$ characters of $`J/J_F`$ act by multiplying each monomial by the respective root of unity. Their translates of $R$ are pairwise nonassociate, as a nonzero translation cannot preserve a finite support and no nontrivial character is constant there. Each divides $F$, which the characters fix.

Use the [projective measure and determinant estimate (4)](a-relative-measure-bound-over-a-prime-cyclotomic-field.md#the-determinant-estimate) with the separating direction in (4) as last coordinate. The last degree $D$ of $R$, after translating its least exponent to zero, satisfies $`1\le D\le R_0`$. Indeed a factor of zero span would divide the single leading monomial of $F$. The product of the distinct normalized conjugates of $R$ is $P$ up to units. We give the details of the adjustment to a composite conductor.

In that argument omit all primes dividing $h$. For each remaining prime $q$ the automorphism on $E$ raising $h$-th roots to their $q$-th powers is Frobenius at every place above $q$ and these places are unramified, by the same squarefree reduction of $X^h-1$. For any list of distinct remaining primes the degree of adjoining their roots of unity to $E$ is the product of $q-1$, by multiplicativity of Euler's function. Thus the [root collision exclusions](a-relative-measure-bound-over-a-prime-cyclotomic-field.md#which-primes-preserve-distinct-roots) discard $O(\ln(2D))$ more primes. The local gains and determinant estimate are unchanged since they use only these unramified automorphisms and the distinct power images of the rational norm equation.

Put $X=K^{6/5}$, $v=\lceil2X/\ln X\rceil$ and $j=v^2$. Since $`\ln(2hD)=O_{A,B}(K\ln^2(2K))=o(X)`$, we can choose $j$ good primes in $[X,100vX]$ by the elementary prime count in the same proof. Giving the first polynomial multiplicity $v$, the determinant estimate yields

~~~math
 Dv j\ln X
 \le \tfrac D2(v^2+j)\ln((v+j)D)
        + (v+j)D(v+100jvX)m_E(R).
~~~

The left side is at least $2DjX$ and the first term is $o(DjX)$. Hence $`m_E(R)\gg v^{-3}\ge K^{-4}`$ for large $K$. The projective measure is additive, nonnegative, and unchanged by the rotations, since the multipliers are units at every finite place and Haar measure is invariant at infinity. Therefore

~~~math
                 h\,m_E(R)\le m_E(F)\le K^A,
~~~

proving (5).

## One denominator for the entire family

Fix a budget $w$ and take the same bound $`R_0`$ for every list of at most $w$ additional relations. Define

~~~math
 V=\mathbb Q^m/\mathop{\mathrm{span}}_{\mathbb Q}
  \left\{z\in\mathbb Z^m:\ z\cdot s=0,\quad
                                  \|z\|_\infty\le 2R_0^2\right\},
 \qquad L=\mathop{\mathrm{image}}(\mathbb Z^m\to V).
~~~

Here $`s=(s_1,\ldots,s_m)`$. Evaluation by $s$ descends to $V$. For every chosen list there is a linear map $J\otimes\mathbb Q\to V$ sending the reference labels to the images of the corresponding coordinate vectors. This follows from the kernel bound after (4). The image in $V$ of a label at a given position $t$ is independent of the list and of the relation. Indeed two rational representations from (4) differ, after clearing both denominators, by a row of norm at most $`2R_0^2`$ killed by $s$. Write $`v_t`$ for this common image. Use zero at $t=0$.

For each list, the subgroup generated by its $`v_t`$ modulo $L$ has size at most $K^{A+5}$ by (5), as it is an image of $`J/J_F`$. Each individual order is bounded, so all of them have a finite least common multiple $d$.

For (1) take $w=\lceil(A+6)/\epsilon\rceil$. For each prime power $q^a\Vert d$ with $q^a>K^\epsilon$, choose one relation containing a label whose order is divisible by $q^a$. If the product of these prime powers were greater than $K^{A+5}$ then some selection of at most $w$ of them would already exceed that bound. Their witnessing relations would violate (5), since the order of their generated subgroup is divisible by the product. This proves the required divisibility of $d$, with $b$ equal to that product.

For the polynomial denominator variant take $`w=\lceil(A+6)\log_2 K\rceil`$. Adjoin one witnessing relation at a time whenever it increases the least common multiple of orders. Each increase at least doubles it. Thus if $d>K^{A+5}$ we would again contradict (5) within budget. In both versions $B$ can be fixed before the construction. For bounded $K$ use the result at a sufficiently large fixed cutoff and absorb the entire resulting denominator into the constants.

Finally $`d v_t\in L`$. From (4) it has a rational lift of norm at most $`dR_0`$. Subtract this lift from any integral lift. The difference lies in the defining subspace of $V$, so express it in a basis chosen from the displayed defining rows. Rounding each coefficient to the nearest integer and subtracting the resulting integral combination from the integral lift leaves an integral lift of norm at most $`dR_0+mR_0^2`$. Evaluating by $s$ gives $dt$. Subtract two such representations for a gap. In (1) we have $`\ln d=O_{A,\epsilon}(K\ln K)`$ even by the factorial bound. Substitution of the two budgets in (4) proves the stated coefficient estimates.
