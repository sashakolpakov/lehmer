# Expressing one more residue class by several translated relations

## Random sets of rows almost as large as the stride

Let $p>2^{n-1}$ be an odd prime, and let $x$ have order at least $n$ modulo $p$. At a stride $q$, row $a$ is the set of sites in $[0,n)$ whose exponents are $a$ modulo $q$. For a set $J$ of sites put

~~~math
         S_J(y)=\ln\left|\sum_{j\in J}\{0,y^j\}\right|.
~~~

For sufficiently large $n$ let $2\le Q\le n/2$. Except for $O(\ln n/\ln Q)$ primes $q\in[Q,2Q]$, choose $m$ distinct rows uniformly without replacement, $1\le m\le q$.

**Theorem.** We can discard a number $D$ of the sampled rows with

~~~math
        \boxed{\displaystyle
          \frac{\mathbb E D}m\ll
                     \frac{m(\ln n)^3}{q(\ln\ln n)^2} .}                 \tag{1}
~~~

Every nonempty subset $J$ of sites in the retained rows satisfies $`S_J(x)\ge (\ln2/68)|J|`$. If $`S_{[0,n)}(x)=o(n)`$ this improves to $`S_J(x)\ge(\ln2-o(1))|J|`$ uniformly in $J$.

For polynomially large $Q$ this retains a fraction $1-o(1)$ with probability tending to one at $m=\lfloor q^\theta\rfloor$ for every fixed $`0<\theta<1`$. At $`\theta<1/2`$ the **whole sample** works with probability tending to one by $\Pr(D>0)\le\mathbb E D$. The [previous estimates (5), (8)](the-cost-of-completing-a-polynomial-kernel-by-shifted-relations.md#random-labels-up-to-the-square-root-of-the-stride) gave the ranges $`\theta<1/2`$ and $`\theta<1/4`$ respectively.

Under the [additional hypotheses for exact injectivity](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#exact-injectivity-at-slow-inputs), all readings on the retained rows with digits from zero through $\lfloor n^C\rfloor$ can be required to be distinct for any fixed $C\ge1$, with the alternative estimate

~~~math
                  \frac{\mathbb E D}m\ll_C
                     \frac{m(\ln n)^4}{q(\ln\ln n)^2}.
~~~

The loss in (1) is small only for a vanishing fraction of the stride. The proof below gives a width-independent bound in terms of the log Mahler measure, but leaves open uniform exponential growth on the full interval.

## A bound on the number of forbidden extensions

Let $\alpha$ be a nontorsion algebraic unit with $`0<H=\ln M(\alpha)\le1`$ and $q\ge2$ such that $\beta=\alpha^q$ satisfies $\ln M(\beta)=qH$. We use the $q$ labels $0,\ldots,q-1$ as coordinates over $\mathbb Q(T)$. Call a row space $V$ over this field admissible if every polynomial row $f$ in it satisfies

~~~math
                   \sum_{j=0}^{q-1} f_j(\beta)\alpha^j=0.
~~~

Let $`P_V`$ be a tuple of Plücker coordinates of $V$ in integral polynomials with no common nonunit divisor in $\mathbb Z[T]$. Define

~~~math
                h(V)=\int_{|T|=1}\ln\|P_V(T)\|_2 ,
~~~

using normalized measure, with $h(0)=0$. This height is nonnegative by using any nonzero coordinate and Jensen's formula. Fix $u\ge1$. Call a set $A$ of labels good if every nonzero admissible space supported there has $h(V)>u\dim V$.

**Extension bound.** Suppose $A$ is good, $`|A|=m\ge1`$. Write $E$ for all labels outside $A$ whose addition destroys this property. Put

~~~math
        L=\ln(2u/H),\qquad
        F=u+L+\frac{uL}{\ln(2+L/u)} .
~~~

Then

~~~math
               \boxed{\displaystyle
                      |E|\ll mF/H.}                   \tag{2}
~~~

Each forbidden label is expressible in terms of $A$ by an equation over $\mathbb Q(T)$ specialized at $\beta$. The difficulty is that the denominators of all these expressions might be different. We translate the entire family several times. This gives multiple expressions for each of many labels, using a small common set of variables. We choose the expression separately at each polynomial factor and separately at every angle of the circle. To limit the number of variables, we also express many labels in the translating sets themselves using only earlier translates.

## Height and specialization

We record the two facts about height used below. First,

~~~math
                         h(V)\ge H\dim V
                       \quad(V\text{ admissible}).                    \tag{3}
~~~

Indeed take a $\mathbb Q[T]$-basis of the polynomial rows in $V$, clearing constant denominators. The polynomial module is a direct summand since the quotient is torsion free. Its basis matrix has full row rank at every complex input, so its maximal minors have no common nonconstant factor. By the [saturated volume estimate (3)](the-cost-of-completing-a-polynomial-kernel-by-shifted-relations.md#the-volume-of-a-saturated-polynomial-space), the first $k$ shifts of the rows by powers of $T$, after saturation in integer coefficient space, have log covolume at most $kh(V)+o(k)$. Read $f$ as $`\sum_j X^j f_j(X^q)`$, which permutes the coefficients. Every such polynomial vanishes at $\alpha$, also after saturation. In order of increasing degree in an integral echelon basis, each orthogonal residual has nonzero integral leading coefficient and is a real polynomial multiple of the minimal polynomial of $\alpha$. Parseval and Jensen give log norm at least $H$. The rank is $k\dim V$. Let $k\to\infty$.

Second, with $I=V\cap W$,

~~~math
                   h(V+W)+h(I)\le h(V)+h(W).                         \tag{4}
~~~

If $V,W$ are admissible and $V+W$ is not, the left side can be increased by $qH$. Also, intersecting a space with a coordinate hyperplane cannot increase its height, by (4) applied with that hyperplane.

To verify (4), view the tuples as exterior vectors. Write $`P_V=P_I\wedge B`$ and $`P_W=P_I\wedge C`$. Then $`P_I\wedge B\wedge C=aP_{V+W}`$ is independent of the choices. Here $a$ is a nonzero integral polynomial. Indeed for each irreducible $\pi$ of $\mathbb Z[T]$, including ordinary primes, one coordinate of $`P_I`$ is a unit in the valuation ring at $\pi$. In a basis over that ring making $`P_I`$ a coordinate wedge, we can take $B,C$ integral there. Primitivity of $`P_{V+W}`$ gives the claim. At almost every point of the circle the volume inequality for the two lists projected off $I$ gives

~~~math
           |a|\|P_{V+W}\|_2\|P_I\|_2\le\|P_V\|_2\|P_W\|_2 .
~~~

Integrate the logarithm. At the minimal polynomial of $\beta$, if $a$ is a unit, the same wedge identity says that the specialized sum is spanned by the two specialized spaces. Indeed the primitive exterior vectors give their full ranks there by the polynomial basis argument above. Thus failure of admissibility of the sum of two admissible spaces forces $\ln M(a)\ge qH$.

## One equation for each new label

For every $i\in E$ choose a nonzero admissible space $`U_i`$ on $`A\cup\{i\}`$ of height at most $`u\dim U_i`$. Descend to a proper subspace whenever needed so that for every subspace $`W\subseteq U_i`$,

~~~math
                  h(U_i)-h(W)\le u(\dim U_i-\dim W).                 \tag{5}
~~~

A violating subspace is nonzero and still qualifies. By goodness of $A$ the coordinate $i$ occurs. Put $`R_i=U_i\cap\{z_i=0\}`$. The part of $`P_{U_i}`$ containing coordinate $i$ is, up to signs, $`g_iP_{R_i}`$ with $`g_i`$ a nonzero integral polynomial by primitivity. The other part describes that same wedge extended by a row of the form $`e_i+c_i`$ with $`c_i`$ on $A$, modulo $`R_i`$.

At almost every circle point let $`d_i`$ be the least Euclidean norm of $`c_i`$ after adding vectors in $`R_i`$, and set $`\omega_i=\tfrac12\ln(1+d_i^2)`$. By the projected volume formula and (5),

~~~math
            \ln M(g_i)+\int\omega_i=h(U_i)-h(R_i)\le u .             \tag{6}
~~~

We also have a local choice at every irreducible $\pi$ of $\mathbb Z[T]$. We can choose $`e_i+c_i\in U_i`$ with all coordinates of valuation at least $`-v_\pi(g_i)`$. Use a pivot minor containing $i$ of valuation exactly $`v_\pi(g_i)`$, and normalize in those columns. The other entries are ratios of maximal minors.

A translation of all labels by $j\in[0,q)$ sends coordinate $i$ to $i+j$ modulo $q$ and multiplies its entry by $T^{\lfloor (i+j)/q\rfloor}$. This preserves admissibility by multiplying the specialized equation by $\alpha^j$. The inverse has only powers of $T$ as denominators, so specialization of the whole translated space also works. Heights of all subspaces and the functions $`\omega_i`$ are unchanged. We can use the same valuations of $`g_i`$ at all $\pi$ other than $T$. From now on work with Laurent polynomials, for which powers of $T$ are units of log measure zero.

## Several expressions for the same output

Use an ordered list of translates. Write $`A_h,E_h`$ for the translates of $A,E$ by the $h$-th shift. Write $B$ for the union of the translates of $A$, $`b=|B|`$, and $O$ for any subset of the union of the translates of $E$ **outside** $B$. For $a\in O$ let $`I_a`$ list the original labels $i\in E$ for which a translate takes $i$ to $a$. Each gives a translated witness as above, supported on $`B\cup\{a\}`$. Suppose

~~~math
                              2ub\lt qH.                                \tag{7}
~~~

When a label $a$ first occurs in $`A_h`$, check whether $`a\in E_l`$ for some $`l<h`$. If so choose one such $l$ and include its witness for $a$ in a second list. This witness has support in $`A_l\cup\{a\}\subseteq B`$. Let $f$ be the number of labels of $B$ for which no such earlier $l$ exists.

There exists an admissible space $R$ supported on $B$, with $h(R)\le2ub$, containing all translated old-coordinate slices $`R_i`$ of both lists and the full witnesses of the second list. For each $a\in O$ the expressions $`e_a+c`$ given by its witnesses agree modulo $R$.

Start with $R=0$ and adjoin the translated slices of both lists. For a translated witness $U$ with slice $R'$ that raises the dimension by $t\ge1$, the cost of adjoining $R'$ in (4) is at most

~~~math
             h(U)-h(R\cap R')\le u(t+1)\le2ut
~~~

by (5) and $h(R')\le h(U)$. By (7) the extra term in (4) for a failed specialization is impossible. After all slices are included, adjoin the full witnesses of the second list. Each addition that raises the rank increases it by one and costs at most $u$ by (5) since the slice is already present. These additions keep the space admissible by (4), (7). In particular

~~~math
                        1\le d=b-\dim R\le f .
~~~

Indeed for each of the $b-f$ labels with an earlier witness the space now contains a vector $`e_a+c`$ with $c$ supported only on labels that occurred strictly earlier. These vectors are linearly independent in order of first occurrence. Admissibility excludes the full coordinate space on $B$.

Now take two witnesses for the same $a\in O$ whose expressions disagree modulo $R$. Adjoin both and then intersect with the coordinate space on $B$. The height rises by at most $2u$, since each adjoining costs at most $u$ by (5) using its slice already in $R$. The resulting dimension on $B$ rises by one, as we obtain the nonzero difference modulo $R$. Thus even the intermediate height bounds are at most $2ub$, and (4) ensures admissibility throughout. Continue until there is no disagreement. Use $d$ for the final codimension on $B$, still between one and $f$.

Let $V$ be the sum of $R$ and one such expression for each $a\in O$. It is admissible. In fact $qH>u$ and (6) imply $`g_i(\beta)\ne0`$. For each output we can therefore use a row $`e_a+c`$ regular at $\beta$ using the local pivot choice. In any polynomial vector of $V$ subtract these rows multiplied by its output coordinates. What remains belongs to $R$ and is regular at $\beta$, so we may clear denominators nonvanishing there and specialize. In particular

~~~math
                               h(V)\ge H|O|                          \tag{8}
~~~

by (3).

## Estimating the height from all the available expressions

Choose any nonnegative integer thresholds $`l_\pi`$ with finite support for irreducibles $\pi\ne T$ up to associates, and a nonnegative integrable threshold function $w$ on the circle. Set

~~~math
 \begin{aligned}
         v_{a,\pi}&=\min_{i\in I_a}v_\pi(g_i),&
         w_a&=\min_{i\in I_a}\omega_i,
         \\ P&=\sum_\pi l_\pi\ln M(\pi)+\int w,&
         P_a&=\sum_\pi(v_{a,\pi}-l_\pi)_+\ln M(\pi)
                                      +\int(w_a-w)_+ .
 \end{aligned}
~~~

Then

~~~math
       h(V)\le h(R)+dP+\frac d2\ln(1+q/d)+\sum_{a\in O}P_a.          \tag{9}
~~~

Indeed take the rational exterior vector $`P_R\wedge\bigwedge_{a\in O}(e_a+c_a)`$ in a fixed order. It is unchanged by all choices of witnesses and representatives modulo $R$. At $\pi$ choose each row with denominators of valuation cost at most $`v_{a,\pi}`$ by the local pivot choice. Every term in a coordinate of this exterior vector uses at most $d$ entries of the $`c_a`$, since each term uses $b-d$ columns of $B$ for the wedge of $R$, leaving just $d$ columns of $B$ available. Thus multiplication by

~~~math
                    \prod_{\pi\ne T}\pi^{d l_\pi+
                                \sum_{a\in O}(v_{a,\pi}-l_\pi)_+}
~~~

gives integral Laurent coordinates. Removing any common factor can only decrease the integral of the log norm.

On the circle project off $R$ and choose each witness attaining $`w_a`$ pointwise. Write $D$ for the matrix of the projected $`c_a`$. The volume factor beyond $`\|P_R\|_2`$ is $`\det(I+DD^*)^{1/2}`$. Scale each row of $[I\ D]$ by $`\exp(-(w_a-w)_+)`$. The logarithm of the volume decreases by $`\sum_{a\in O}(w_a-w)_+`$. Restoring the identity block can only increase volume by positive semidefinite order. The scaled second block has rank at most $d$ since the original rows of $D$ lie in the orthogonal complement of $R$ on $B$. It has squared Frobenius norm at most $q e^{2w}$. Its contribution to log volume is at most

~~~math
                   \frac d2\ln(1+qe^{2w}/d)
                           \le dw+\frac d2\ln(1+q/d)
~~~

by the arithmetic-geometric mean inequality. This proves (9).

## Choosing the translates

Put $`N=|E|`$ and assume $N>0$. Set

~~~math
   \delta=\frac{u}{2(u+L)},\qquad
   j=1+\left\lceil\frac{\ln(100u/H)}{\ln(1/\delta)}\right\rceil
            \ll\frac{L}{\ln(2+L/u)},\qquad
   k=\lceil 16jq/N\rceil .
~~~

For nonnegative values $`z_i`$ on $E$ use as threshold $z$ the entry of rank $\lceil(1-\delta)N\rceil$ in increasing order. At most $\delta N$ entries exceed $z$ and at least $\delta N$ entries are at least $z$. Thus $`z\le \delta^{-1}N^{-1}\sum_i z_i`$. Take these thresholds for $`v_\pi(g_i)`$ and for $`\omega_i`$ pointwise on the circle. The resulting $`l_\pi,w`$ satisfy $P\le u/\delta=2(u+L)$ by (6).

Choose $k$ independent uniform translates, allowing repetitions, so $b\le km$. For each of the $m$ labels in $`A_h`$, conditioning on the $h$-th shift leaves all earlier translates independent. The chance of missing every earlier $`E_l`$ is $(1-N/q)^{h-1}$. Summing counts even those occurrences which are not first occurrences, so

~~~math
             \mathbb E f\le m\sum_{h=1}^k (1-N/q)^{h-1}
                             \le mq/N .
~~~

This bound has no factor $j$.

Keep as $O$ only labels outside $B$ covered by at least $j$ translates of $E$, counted with multiplicity. Consider any one label before excluding $B$. Its number $X$ of hits has binomial law with parameters $k,N/q$, so

~~~math
        \Pr(X\lt j)\le e^j \mathbb E e^{-X}
             \le\exp\big(j-(1-e^{-1})kN/q\big)<1/100 .
~~~

Conditional on which translates hit the label, each hitting translate sends an independent uniform member of $E$ to it. If there are at least $j$ hits, let $`i_1,\ldots,i_j`$ be the sources of the first $j$. For any threshold as above the positive excess of the minimum over **all** hits is at most

~~~math
                 z_{i_1}\prod_{h=2}^j\mathbf1_{\{z_{i_h}>z\}}.
~~~

Its conditional expectation is at most $`\delta^{j-1}N^{-1}\sum_i z_i`$. Apply this to each valuation and pointwise on the circle, assigning zero excess to labels with fewer than $j$ hits. Removing the labels in $B$ only decreases the nonnegative sum. Thus (6) gives

~~~math
                 \mathbb E\sum_{a\in O}P_a\le qu\delta^{j-1}\le qH/100 .
~~~

By Markov's inequality there is a choice with $f\le4mq/N$, at most $q/4$ labels hit fewer than $j$ times and total excess at most $qH/8$.

We have $b\le km\le17jqm/N$. If $b>q/4$ or (7) fails, this already gives $N\ll mu j/H$. Otherwise $`|O|\ge q/2`$ and (8), (9) imply

~~~math
             qH\ll ub+d\big(u+L+\ln(1+q/d)\big),\qquad d\le4mq/N .
~~~

If the first term alone is at least a fixed small multiple of $qH$ we again have $N\ll mu j/H$. Otherwise $d\gg qH/(u+L)$. Indeed for $y=qH/d\ge1$ the remaining inequality gives $y\ll u+L+\ln y$, sufficient by absorption. This yields $N\ll m(u+L)/H$ in this case. The bound on $j$ now proves (2).

## Greedy sampling and the prime cycle

For the algebraic unit, expose a uniform sample of $m$ labels sequentially without replacement. Keep a label when its addition preserves goodness. A singleton is good since a whole coordinate line is inadmissible. By (2), conditional on every history, the probability of a rejection at a step is $O(mF/(qH))$ for $m\le q/2$. Thus

~~~math
                    \frac{\mathbb E D}m\ll\frac{mF}{qH}.        \tag{10}
~~~

When the right side up to constants is not small, we may simply discard all labels. We can therefore assume $`mu<qH`$.

On a good set of at most $m$ labels, **at every finite width**, any nonzero vector of integer relations among the powers of $\alpha$ has length greater than $e^u$. Otherwise its row of polynomials, grouped by label, has primitive height at most $u$ by Jensen and Parseval. Its content cannot contain the minimal polynomial of $\beta$ since that has log measure $qH>u$. Thus the primitive row still vanishes under specialization, contradicting goodness.

We need also a volume bound. Minimize log covolume plus $u$ times codimension over sublattices of these relations, taking greatest rank in ties. If the minimizer is nonzero, let $s$ be its rank over $\mathbb Q(T)$, so $1\le s\le m$. The [formal module estimate (5)](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#the-cost-of-a-common-system-of-polynomial-relations) gives a basis of the module of polynomial rows in its formal span satisfying the specialized equation. After clearing rational constants, the log volume of its maximal minors integrated on the circle, with their common integer content removed, is at most $su$. Here the volume means the Euclidean norm of the tuple. Since $`su<qH`$, the minors cannot have a common polynomial factor vanishing at $\beta$. Thus the basis specializes at full rank, so the entire formal span is admissible. Its primitive height is at most $su$, a contradiction. The minimizer is therefore zero.

It follows from the [projection and Gaussian estimate (4)](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#a-deterministic-inequality-for-the-row-labels) that every subset $J$ of the selected sites has $`S_J(\alpha)\ge(\ln2-o_{u\to\infty}(1))|J|`$. This conclusion applies simultaneously to all finite subsets of the infinite rows.

Finally use the [common lift and exceptional strides](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#returning-to-the-prime-cycle). If the desired constant bound holds on every mask we may use the full sample for that bound. Otherwise the lift gives one nontorsion unit $\alpha$ of degree at most $n$, with $`H<1`$, satisfying

~~~math
       S_J(x)\ge S_J(\alpha)-\epsilon|J|,\qquad
               \epsilon\le0.000006
~~~

on every mask, with $\epsilon\to0$ for a slow full word. The [single mask proof](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#statement) uses only the lower bound on $p$. By the [degree estimate](the-degree-correction-in-the-finite-prime-bound.md#the-determinant-with-real-weights) and bounded-degree finiteness, $H\gg(\ln\ln n/\ln n)^3$. Except for the stated number of primes, $\mathbb Q(\alpha^q)=\mathbb Q(\alpha)$, as in the exceptional stride argument, so the required log measure is $qH$. Take $u=\ln\ln\ln n$ in (10), so $L\ll\ln\ln n$. The function $z/\ln(2+z/u)$ is increasing for positive $z$. Hence $uL/\ln(2+L/u)\ll\ln\ln n$, giving $F\ll\ln\ln n$ and proving (1).

For the digit conclusion instead use the reducing unit with $H=o(1)$ and degree $d$ satisfying $d\ln n=o(n)$ from the additional hypotheses, and take $u=(C+1)\ln n$ in (10). Then $`L\ll_C\ln\ln n`$, $`F\ll_C(\ln n)\ln\ln n`$ and (10) gives the claimed alternative estimate. All nonzero digit differences have norm at most $`n^{C+1/2}<e^u`$. A nonzero value at this unit has log absolute norm at most $`nH+d(C+1)\ln n<\ln p`$ eventually. Its vanishing under reduction would force divisibility by $p$. This proves the digit assertion.
