# The last coordinate of a relation between row labels

## An obstruction at codimension two

Let $\alpha$ be a reciprocal nontorsion algebraic unit, $q$ a prime, $\beta=\alpha^q$ and $b=\ln M(\beta)$. Use the [admissible spaces](paying-only-for-the-remaining-dimension-when-translating-row-relations.md#how-many-labels-have-an-equation-of-bounded-height) on a set $A$ of $n$ distinct labels in $[0,q)$. Thus $K=\mathbb Q(T)$, and $U\subset K^A$ is admissible if every polynomial row $f$ in $U$ satisfies $`\sum_{i\in A} f_i(\beta)\alpha^i=0`$. Write $h(U)$ for the circle mean of the log Euclidean norm of its primitive integral polynomial tuple of maximal minors, with $h(0)=0$.

**Theorem.** Suppose $U$ is admissible of codimension two and $n\ge3$. Put $h=h(U)$. Then

~~~math
  \boxed{\displaystyle
     b>64(h+1)\sqrt{q/n}
       \quad\Longrightarrow\quad
              h\ge\frac{\ln2}{36}(n-2).}                              \tag{1}
~~~

In particular if $b\ge64\sqrt{qn}$ the conclusion holds without a hypothesis on $h$. The cost per dimension stays positive as the number of labels grows. The obstruction uses two facts. The powers represented by two input coordinates either separate into two families or depend on a single algebraic function of degree at most two. Then the [common step](one-step-for-all-small-algebraic-relations-at-a-prime-stride.md#a-common-progression) comes with a polynomial divisibility at each successive coordinate. We prove this last assertion at arbitrary codimension.

## A bound for one coordinate

Here $U\subseteq K^A$ is any row space. Let $w\ne0$ be algebraic over $K$, with primitive integral minimal polynomial $P(T,Z)$ and leading coefficient $a(T)$ in $Z$. Write $m$ for logarithmic Mahler measure in all indicated variables.

Suppose that for integer $`j_i`$ and distinct integer $`m_i`$ on a subset $I\subseteq A$,

~~~math
                   \sum_{i\in I} f_i T^{j_i} w^{m_i}=0
                                     \qquad(f\in U).                 \tag{2}
~~~

We require this identity for **all** rows, even if they also use coordinates outside $I$. Among coordinates of $I$ used by $U$ let $l$ have largest $`m_i`$. Then

~~~math
      \boxed{\displaystyle
        h(U)-h(U\cap\{f_l=0\})\ge m(P).}                             \tag{3}
~~~

In particular, writing $`\pi_I`$ for coordinate projection, iteration gives

~~~math
             h(U)\ge h(\ker(\pi_I|_U))
                          +\dim(\pi_I U)\,m(P).                       \tag{4}
~~~

If the identity holds only on rows supported on $I$, one may instead apply (4) to $U\cap K^I$. Its height is at most $h(U)$ by repeated intersection with coordinate kernels as below.

To prove (3), let $`U'=U\cap\{f_l=0\}`$. The primitive minors of $U$ containing $l$ are, up to signs, the primitive minors of $U'$ times a common integral polynomial $g$. This follows by expanding with a basis of $U'$ and one extra row, then using primitivity. Each of these minors is itself the coordinate at $l$ of an integral polynomial row in $U$. Indeed fix the other pivot columns and vary the last column of the minor over $A$. Expansion on this last column gives the desired row, including after dividing out the common factor of all minors.

For any such row the Laurent polynomial $`\sum_{i\in I} f_i T^{j_i} Z^{m_i}`$ is divisible by $P$ by (2) and Gauss's lemma, after shifting away any negative powers. When $`f_l\ne0`$ the leading coefficient is $`f_l T^{j_l}`$. Hence $a$ divides $g$ in $\mathbb Z[T^{\pm1}]$ and $m(g)\ge m(a)$.

At almost every circle value of $T$ each row $v$ of the specialized complex span gives a polynomial $`\sum_{i\in I} v_i T^{j_i} Z^{m_i}`$ divisible over $\mathbb C$ by the specialized $P$ after the same shift. This follows by specializing the divisibilities for a polynomial basis. For $`v_l\ne0`$, Parseval and Jensen in $Z$ now give

~~~math
         \ln\frac{\|v\|_2}{|v_l|}
               \ \ge\ \sum_{P(T,z)=0}\ln^+|z|,
~~~

counting roots with multiplicity. We used distinct $`m_i`$ and $`|T|=1`$. The minimum on the left is $`-\tfrac12\ln\ell_l`$, where $`\ell_l`$ is the projection diagonal at $l$ of this complex span. By [the minor formula for the projection](keeping-every-random-row-at-powers-arbitrarily-close-to-one.md#two-coordinates-and-the-remaining-dimension),

~~~math
     h(U)-h(U')=m(g)-\tfrac12\int_{\mathbb T}\ln\ell_l
           \ge m(a)+\int_{\mathbb T}\sum_{P(T,z)=0}\ln^+|z|=m(P).
~~~

This proves (3), including the contribution of a nonunit leading coefficient.

## Forcing one generator by counting products

The following criterion allows the degree $e$ of a field $E/K$ to exceed two. Assume $`e<q`$ and $q$ prime. Suppose $`c_i\in E^\times`$ on $N\ge2$ labels $I$ satisfy $`c_{i_0}=1`$ for an anchor $`i_0`$, and there are simultaneous embeddings with $T\to\beta$ and $`c_i\to\alpha^{i-i_0}`$. For all products $c$ of $k$ ratios $`c_i/c_j`$, with repetitions, suppose the primitive minimal polynomial $`P_c`$ satisfies

~~~math
                  m(P_c)\le k B,\qquad k B+e\ln2\lt b.               \tag{5}
~~~

For $N\ge3$ take $k=2+\lfloor\sqrt{2q/(N-2)}\rfloor$. Then

~~~math
                c_i=T^{j_i} w^{m_i}\quad(i\in I)                    \tag{6}
~~~

for one $w\in E^\times$ with no positive power an integral power of $T$, integers $`j_i`$ and distinct integers $`m_i`$. For $N=2$ this conclusion holds without (5).

As in the [generator argument](one-step-for-all-small-algebraic-relations-at-a-prime-stride.md#the-generator-and-its-degree), the group generated by $T$ and the $`c_i`$ modulo integral powers of $T$ is torsion free. Indeed if a word $y$ has $y^s=T^a$ with $s>0$, its limit $\alpha^f$ gives $sf=qa$. Taking norms and orders at zero gives $s\mid ae$, so $q\mid f$. Then $yT^{-f/q}$ is a root of unity tending to one, hence is one. The $N$ classes are distinct by specialization, and one is the identity.

If two $k$-term sums of labels agree modulo $q$, the ratio $c$ of the corresponding products has limit $\beta^z$ for an integer $z$. Thus $`P_c(\beta,\beta^z)=0`$. Unless $`P_c(T,T^z)=0`$ identically, its log measure is at least $b$ and at most $`m(P_c)+e\ln2`$ by factoring in the last variable. This contradicts (5). Hence $c=T^z$. Consequently the $k$-fold sumset of classes in this torsion-free group has size at most $q$.

If the group has rank at least two, project its real span to the plane, preserving the distinct points and some noncollinear triple. This is possible by avoiding finitely many proper algebraic conditions. Triangulate the convex hull using all the points as vertices, subdividing edges at any additional points on them. There are at least $N-2$ nondegenerate triangles by Euler's formula. Each gives $\binom{k-1}2$ distinct sums using all three vertices with positive integer multiplicities totaling $k$. After division by $k$ these lie inside their triangle. Hence

~~~math
                         q\ge(N-2)\binom{k-1}2>q ,
~~~

a contradiction. The rank is therefore one, proving (6). For $N=2$ there is only one nontrivial generator from the start. By the [one-variable Mahler bound](../2026-12-22/a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md), the primitive minimal polynomial $`P_w`$ satisfies

~~~math
                 m(P_w)\ge\frac{\ln2}{18e}.                          \tag{7}
~~~

Thus whenever $`\sum_{i\in I} f_i c_i=0`$ for every $f\in U$, (3) applies with at least the gain in (7).

## The two input coordinates

Assume the hypothesis of (1). The annihilator of $U$ has a primitive Plücker tuple of height $h$ by complementary minors. Its specialization contains $`(\alpha^i)_{i\in A}`$ by admissibility. Indeed bases of the saturated polynomial modules of the two spaces have full rank on specialization since the quotients are free. Choose a pivot pair $a,r$ with primitive minor $Q$ nonzero at $\beta$. The corresponding column basis normalized to the identity on this pair gives a column over $K(Z)$ with entries

~~~math
              R_i(T,Z)=\frac{A_i+B_i Z}{Q},\qquad
                      R_a=1,\quad R_r=Z .
~~~

Here $`A_i,B_i`$ are zero or signed entries of the same primitive tuple. Write $\rho(T)$ for the Euclidean norm of that tuple on the circle. Evaluating at $\beta$ and $`Z_0=\alpha^{r-a}`$ gives $\alpha^{i-a}$.

First suppose every row uses just one input, so $`A_i B_i=0`$ identically for each $i$. Choose the larger group $I$ using the same input, of size $N\ge n/2$, and use that pivot as anchor. The corresponding basis column is supported on $I$ with entries $`c_i=A_i/Q`$ or $`c_i=B_i/Q`$. Thus $`\sum_{i\in I} f_i c_i=0`$ for every $f\in U$. Here $`\dim(\pi_I U)=N-1`$ since the two basis columns have disjoint supports. For each product of $k$ ratios, numerator and denominator can both be taken of modulus at most $\rho^k$ on the circle. By Jensen and cancellation $`m(P_c)\le kh`$.

Otherwise take one label $l$ with $`A_l B_l\ne0`$. Because $\alpha$ is conjugate to its inverse, $`Z_0`$ is a root at $T=\beta$ of

~~~math
 G(T,Z)=(A_l+B_lZ)(A_l^* Z+B_l^*)-QQ^*Z,\qquad
                        F^*(T)=F(T^{-1}).
~~~

This polynomial has degree two in $Z$. Its coefficient one-norm there is at most $2\rho(T)^2$ on the circle. Hence $`m(G)\le2h+\ln2<b`$. Choose an irreducible integral Laurent factor $P(T,Z)$ vanishing at $`(\beta,Z_0)`$. It must have positive $Z$-degree since a factor in $T$ alone vanishing at $\beta$ costs at least $b$. Take a root $z$ over $K$ with embeddings tending to $`Z_0`$ as $T\to\beta$, by the [simultaneous specialization argument](one-step-for-all-small-algebraic-relations-at-a-prime-stride.md#simultaneous-choices-of-roots). Put $E=K(z)$ and $`c_i=R_i(T,z)`$ on all $N=n$ labels with anchor $a$. These entries are nonzero by specialization and annihilate all of $U$.

For a product of $k$ ratios $`c_{i_s}/c_{j_s}`$ use the resultant in $Z$ of $P$ and

~~~math
             \prod_{s=1}^k(A_{i_s}+B_{i_s}Z)
                     -Y\prod_{s=1}^k(A_{j_s}+B_{j_s}Z).
~~~

This nonzero integral polynomial is divisible by $`P_c(T,Y)`$ by Gauss's lemma. At each root $\lambda$ of $P$ the two products are bounded in modulus by $`(\sqrt2\,\rho)^k\max(1,|\lambda|)^k`$ on the circle. Factoring the resultant and integrating first in $Y$ gives

~~~math
     m(P_c)\le k m(P)+e k(h+\tfrac12\ln2)
                            \le k(4h+2\ln2).
~~~

The leading coefficient of $P$ in the resultant occurs to a power at most $k$ and has nonnegative log measure, as used in the first bound.

For either construction with $N\ge3$ we have $k\le6\sqrt{q/n}$ since $N-2\ge N/3\ge n/6$. Thus (5) holds with $B=4h+2\ln2$ by (1), and $`e\le2<q`$. In the mixed case (4) and (7) give $h\ge(n-2)\ln2/36$. In the separated case they give $h\ge(N-1)\ln2/18$, also for $N=2$, which implies the same bound. This proves (1). The result controls codimension two. Uniform exponential growth would require further control as the codimension increases.
