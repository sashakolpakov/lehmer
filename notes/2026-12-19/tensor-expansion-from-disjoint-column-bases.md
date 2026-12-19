# Tensor expansion from disjoint column bases

Take any linear map over one prime field. If its matrix contains $k$ disjoint column bases, it gains almost a factor $k$ in each of many independent directions when applied to a Cartesian product of small ordinary binary sets. The matrix can be chosen after seeing the sets. At the original bit length the estimate works at every eligible prime. We first give an exact bound under the [fixed stride conditions](a-single-collision-or-bounded-expansion-at-one-fixed-stride.md#a-question-in-a-prime-field).

## The short word

Let $q\ge2$, $w\ge\max(68,q)$, $p>2^{w^3}$ prime, $y=x^q$ in $\mathbb F_p^\times$ of order greater than $2w^2$, and

~~~math
 A=\left\{\sum_{i=0}^{w-1}b_i y^i:b_i\in\{0,1\}\right\},
 \qquad B=|A|\le2^{w/68}.
~~~

Use the [lift at a single input](a-single-collision-or-bounded-expansion-at-one-fixed-stride.md#lifting-at-a-single-input). It gives a unit $\beta$ reducing to $y$, of degree $d\le\log_2 B\le w/68$ and log Mahler measure $H<(\ln2)/68$. Its binary set of width $w$ has cardinality exactly $B$. Put

~~~math
                 c(w,d)=B^{-1/(d\lfloor w/d\rfloor)}\ge2^{-1/67}.
~~~

Indeed $d\lfloor w/d\rfloor>w-d\ge67w/68$.

**Theorem 1.** Let $M$ be a $t$ by $r$ matrix over $\mathbb F_p$ with $k$ pairwise disjoint sets of $t$ columns, each giving an invertible matrix. Assume $k,t\ge1$ and $r\le w^2/\ln(2w)$. For $A^r$ the Cartesian power,

~~~math
            \boxed{\displaystyle
              |M A^r|\ge B^t\left(1+(k-1)c(w,d)\right)^{td}.}          \tag{1}
~~~

In particular every nonzero scalar $a$ in the field satisfies

~~~math
             \frac{|A+aA|}{B}\ge (1+2^{-1/67})^d .
~~~

Taking $a=x$ improves the [bound from the triangle inequality](a-single-collision-or-bounded-expansion-at-one-fixed-stride.md#a-lower-bound-that-grows-with-the-stride). Taking any $k$ nonzero scalars, repeated or distinct, gives expansion by at least $(1+(k-1)2^{-1/67})^d$ in the same range of lengths. In (1) one may ignore all columns outside the chosen bases by setting their inputs to zero. Thus the restriction on $r$ need only hold for $kt$.

### Deleting one block and adding its cube

Here are two elementary facts used also at the original bit length.

* Suppose a binary reading of width $w$ takes values in a real vector space, has $b$ distinct readings and every $d$ consecutive steps are linearly independent. Its support can be written $R+V$, with $V$ the vertices of a parallelepiped on $d$ independent steps and
  $|R|\ge b^{1-1/\lfloor w/d\rfloor}$. Indeed use the [block deletion argument](transitions-between-disjoint-minimizers.md#deleting-a-basis-before-adding-two-copies). Choose a distinct value uniformly and its lexicographically first word. On any retained sites this word still gives the first representation of the retained sum. By the entropy chain rule, the sum over disjoint blocks of their conditional entropies given all other sites is at most $\ln b$. Delete one of $\lfloor w/d\rfloor$ disjoint consecutive blocks of size $d$ at cost at most their average bound. Use all binary assignments on the remaining sites for $R$.
* In a real vector space, let $V$ be the vertices of the unit cube in the basis of a lattice $L$ of rank $h$, and let $R$ be a nonempty finite subset of $L$. For every nonempty finite set $X$ in the ambient space,
  ~~~math
            |X+R+V|^{1/h}\ge |X|^{1/h}+|R|^{1/h}.                    \tag{2}
  ~~~
  Partition $X$ by cosets of $L$. In one such coset translate the part $X_i$ back into $L$ and use lattice coordinates. Add $[0,1)^h$ to each of $X_i$ and $R$. Their Minkowski sum has volume $|X_i+R+V|$ since $[0,2)^h=V+[0,1)^h$. Brunn–Minkowski gives at least $(|X_i|^{1/h}+|R|^{1/h})^h$. This is at least $|X_i|(1+(|R|/|X|)^{1/h})^h$. The output cosets are disjoint, so summing proves (2).

Here and below these arguments also apply to rational vector spaces after extension to the reals. For a product of $t$ copies of the first reading, one deleted block per factor gives $h=td$ and $|R|^{1/h}\ge b^{(1-1/\lfloor w/d\rfloor)/d}$. The remaining readings lie in the lattice of the deleted steps whenever those steps give an integral basis in each factor.

### Lifting the relations of a matrix with arbitrary entries

Let $K=\mathbb Q(\beta)$ and $O=\mathbb Z[\beta]$. Write $A_0\subset O$ for the native binary readings. Take the $K$-span $W\subseteq K^r$ of the differences of pairs in $A_0^r$ whose reductions have equal $M$-image. Then the number of images of $A_0^r$ in $K^r/W$ is a lower bound on $|M A^r|$.

We claim that the quotient map is injective on each coordinate $t$-plane corresponding to a chosen column basis. Choose a row basis of $W$ from the generating differences. Every nonzero square minor of size $l$ of this row matrix stays nonzero after reduction. Indeed each entry at an embedding $\sigma$ has modulus at most $w\max(1,|\sigma\beta|)^{w-1}$. By Hadamard the log absolute norm of a nonzero minor is bounded by

~~~math
   dl\ln(w\sqrt l)+l(w-1)H
       \le dr\ln(w\sqrt r)+rwH\lt w^3\ln 2<\ln p .                     \tag{3}
~~~

Here $r\le w^2/\ln(2w)$, $d\le w/68$ and $H<(\ln2)/68$. A vanishing reduction would force divisibility of the norm by $p$. Thus the rows stay independent and their reduced span lies in $\ker M$. Deleting the columns of any chosen basis still leaves full row rank modulo $p$, because the kernel meets its coordinate plane trivially. The same rank holds over $K$, proving the claim. The zero row space requires no check.

Each chosen basis now contributes a copy of $A_0^t$ in the quotient. Within one copy, the deleted consecutive powers give an integral basis in each factor because multiplication by $\beta$ preserves $O$ invertibly. Start with one complete copy of cardinality $B^t$. Each further copy increases the $td$-th root of the size by at least $c(w,d)B^{1/d}$ by (2), whether or not the different copies have the same lattice. This proves (1).

## Expansion at the prime bit length

Now take any odd prime $p$, a width $1\le n\le\lceil\log_2 p\rceil$, and $y$ of order at least $n$. In particular one may use the full bit length. Use width $n$ in the definition of $A$, put $B=|A|$ and $s=(\ln B)/n$. There is no root or stride restriction.

**Theorem 2.** There are absolute positive constants $a,C$ such that for all sufficiently large $n$ and sufficiently small $s$, one can choose a positive integer $D$ with

~~~math
 \exp\big(a s^{-1/3}\ln(1/s)\big)
                \le D\le Cns/\ln(1/s),\qquad
 \delta=\exp\big(-a\ln(1/s)/s\big).                                  \tag{4}
~~~

For every $t\ge1$, every nonempty $X\subseteq\mathbb F_p^t$ and every invertible $t$ by $t$ matrix $T$ over the field,

~~~math
 \boxed{\displaystyle
      |X+T A^t|^{1/(tD)}
            \ge e^{-\delta}\big(|X|^{1/(tD)}
                            + e^{-\delta} c(n,D) B^{1/D}\big).}       \tag{5}
~~~

Here $c(n,D)=B^{-1/(D\lfloor n/D\rfloor)}=1-O(s)$. Consequently for any $t$ by $r$ matrix $M$ with $k\ge1$ disjoint column bases,

~~~math
 \boxed{\displaystyle
          (|M A^r|/B^t)^{1/(tD)}
              \ge e^{-k\delta}\big(1+(k-1)c(n,D)\big).}               \tag{6}
~~~

Indeed start with one invertible image, apply (5) to each further basis and ignore unused columns. One can use fewer bases in (6) at will. In particular the right hand side is $(1-o(1))k$ as $s\to0$ with $k\delta\to0$. This is a bound for arbitrary matrices over the original field, including scalar lists of repeated shifts. The dimension and the error are chosen before the matrix and the set $X$.

### An auxiliary alphabet and a local count

Suppose a finite subset $A_0$ of a lattice of rank $D$ maps onto $A$ by an additive homomorphism from that lattice to $\mathbb F_p$. Suppose further that $A_0=R+V$ with $V$ the vertices of a basis cube for a rank-$`D`$ sublattice, $R$ in that same sublattice and $|R|^{1/D}\ge c(n,D) B^{1/D}$. It suffices to find a nonempty finite set $S$ in the lattice such that

~~~math
       |S+A_0|\le e^{D\delta}|S|,\qquad
       \max_{z\in\mathbb F_p}|\{u\in S:\bar u=z\}|\le e^{D\delta},     \tag{7}
~~~

where the bar is the homomorphism. In fact (2) remains true if $R$ lies in a union of cosets, as shown below.

Apply $T^{-1}$ to the input $X$ first, so it suffices to add $A^t$. At each $z\in\mathbb F_p^t$ use

~~~math
                X_z=\{u\in S^t:z+\bar u\in X\}.
~~~

Then $\sum_z |X_z|=|S|^t |X|$ and $|X_z|\le e^{tD\delta}|X|$. For each nonempty $X_z$, (2) in dimension $tD$ gives

~~~math
      |X_z+A_0^t|\ge |X_z|\left(1+
           \frac{c(n,D) B^{1/D}}{e^\delta |X|^{1/(tD)}}\right)^{tD}.
~~~

Each pair counted on summing over $z$ gives a point $u'\in(S+A_0)^t$ and an output $z+\bar u'\in X+A^t$. These determine the pair. Thus the sum is at most $|S+A_0|^t |X+A^t|$, proving (5).

For completeness, if $R$ lies in several cosets of the cube lattice in (2), write $X_i,R_j$ for the nonempty coset parts. Let $a_i=|X_i|^{1/h}$, $b_j=|R_j|^{1/h}$, with maxima $`a_*,b_*`$. Pair a maximizing $X_i$ with every $R_j$. The outputs lie in distinct cosets and have size at least $`(a_*+b_j)^h\ge (a_*+b_*)^h (b_j/b_*)^h`$. Interchanging $X,R$ gives the other bound. Hence the $h$-th root of the output size is at least

~~~math
       (a_*+b_*)\max\{|X|^{1/h}/a_*,|R|^{1/h}/b_*\}
                      \ge |X|^{1/h}+|R|^{1/h}.
~~~

Thus the auxiliary alphabet only needs $D$ independent deleted steps. We use this form in the proof.

### Choosing the dimension and the threshold together

A direct use of (3) at width $n$ would need control of a term of size $dr\ln(n\sqrt r)$ against $\ln p$. Instead we allow a small number of identifications in (7) and work in the orthogonal complement of a lattice of relations.

For width $m$ use $`\Lambda_m=\{z\in\mathbb Z^m:\sum_i z_i y^i=0\bmod p\}`$ and the cost

~~~math
       C_m(v)=\min_{L\subseteq\Lambda_m}
                  \big(v(m-\mathop{\mathrm{rank}} L)+\ln\det L\big).
~~~

Use covolume in the span and choose the greatest-rank minimizing lattice $M_m(v)$ with codimension $k_m(v)$. Put $u=\ln\sqrt 2$, $b=C_n(u)/n$ and $L_0=\ln(1/b)$. By the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) we have $s/2\le b\le48s$. We use the [minimizing spans and slope bound (7)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). In particular

~~~math
        k_m(u)\le 4nb/L_0\quad(m\ge n),\qquad
        C_{2n}(u)\le2nb .
~~~

The latter follows by taking a direct sum of two minimizing lattices. For the first bound the argument at the link works also at every shorter width. Its only prime size condition for the slope bound is $nb<\ln p$. In detail, for $\lceil n/2\rceil\le j\le n$ the codimension at $u$ is at most $nb/u$ by monotonicity of the cost. The codimensions decrease weakly by the two shift inclusions, so some successive ones equal $h$. At that pair the determinant bound (6) at the link gives $nb\ge(h/2)\ln\lfloor j/h\rfloor\ge h L_0/4$. This also bounds the later codimensions. Codimensions are nonincreasing as the threshold increases by nesting. The costs are nondecreasing in width by intersecting with the coordinate hyperplane at the last site.

Start at $v=L_0/(256b)$. Using the minimizer at $u$ as a trial gives $C_{2n}(v)\le 2nb+n/64$. As long as $k_{2n}(v)<n e^{-v/4}$, double $v$. Each doubling costs at most $v k_{2n}(v)<n v e^{-v/4}$ by the same trial argument. The sum of these bounds over all attempted doublings is $o(n)$ as $s\to0$. Thus throughout, $C_{2n}(v)<\ln p$. A full-rank lattice in $\Lambda_{2n}$ has covolume at least $p$, so $k_{2n}(v)\ge1$ and the procedure stops. Denote the final threshold by $\lambda$.

On $n\le m\le2n$ the codimensions at this threshold are positive, bounded above by $4nb/L_0=o(n)$ and nonincreasing in $m$ by the two shift inclusions. Choose $m<2n$ in this interval with $k_m(\lambda)=k_{m+1}(\lambda)=D$. Thus

~~~math
        n e^{-\lambda/4}\le D\le4nb/L_0,\qquad
                       \lambda\ge L_0/(256b).                       \tag{8}
~~~

By the [consecutive shift argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) the span of $M_m(\lambda)$ consists of the fitting real multiples of a primitive polynomial $G$ of degree $D$ with nonzero constant coefficient. The lattice is saturated in $\mathbb Z^m$ since its determinant is less than $p$ and it is primitive in the index-$`p`$ kernel. Hence $G(y)=0$ in the field.

To check the lower bound of (4), choose a primitive irreducible factor $P$ of $G$ reducing to zero at $y$. Every row of $M_n(u)$ vanishes at the roots of $P$ by padding and nesting. Thus the log support on the first $n$ powers of a root $\beta$ of $P$ is at most $2nb$ by the same binary comparison. It is less than $n\ln2$, so a nonzero signed polynomial vanishes at $\beta$. Trimming and applying Gauss's lemma makes $\beta$ a unit. If it were a root of unity its order would be at least $n$ by reduction. The [cycle determinant bound](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md) would then give $`\ln\det M_n(u)\ge (\ln2)\mathop{\mathrm{rank}}(M_n(u))/3`$, impossible since its rank is $n-o(n)$ and $\ln\det M_n(u)\le nb$. The [native collision rate bound (7)](../2026-12-18/an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs) gives $\ln M(\beta)=O(b)$ since its rate lower bound is increasing with positive derivative at zero. Indeed the collision probability is at least the reciprocal support size. The [degree estimate (8) there](../2026-12-18/an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs) gives $\ln D\gg s^{-1/3}\ln(1/s)$ by $D\ge\deg P$. This proves (4) after choosing $a$ sufficiently small.

### Counting the local identifications

Project orthogonally off the span of $M_m(\lambda)$ by $\pi$. Put $`A_0=\pi(\{0,1\}^n\times\{0\}^{m-n})`$ and use the lattice $\pi\mathbb Z^m$. By saturation, evaluation at $y$ defines a homomorphism on this lattice with kernel $J=\pi\Lambda_m$. Every consecutive block of $D$ projected steps is independent, since a dependence would give a nonzero polynomial $X^j F$ divisible by $G$ with $\deg F<D$ and $G(0)\ne0$. By block deletion and $|A_0|\ge B$ we obtain the required $R,V$ for the version of (2) allowing multiple cosets.

Set $N=\lfloor e^{\lambda/2}\rfloor$. In this paragraph $jA_0$ means a sum of $j$ copies. Since the inputs can use every digit from zero through $j$, we have $|N A_0|\le2^n |\lfloor N/2\rfloor A_0|$ by covering the digit interval with two translates. Telescoping gives some $\lfloor N/2\rfloor\le j<N$ with

~~~math
       \ln\frac{|(j+1)A_0|}{|jA_0|}\ll n/N\ll D e^{-\lambda/4}.
~~~

Use $S=jA_0$. For its fibers, all positive-rank sublattices of $J$ have determinant greater than $e^\lambda$ to the power of their rank by [the minimizing lattice inequalities](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Hence $e^{-\lambda}J$ is weakly stable. Every point of $S$ has Euclidean norm at most $N\sqrt n$. For $R_0=e^{3\lambda/4}$ the number of points of $S$ in a given fiber is bounded by

~~~math
 \begin{aligned}
   \exp\left(\frac{N^2n}{2R_0^2}\right)
            \sum_{u\in J+z} e^{-\|u\|^2/(2R_0^2)}
      &\le \exp\left(\frac{n e^{-\lambda/2}}2
                                 + O(D e^{-c e^{\lambda/2}})\right)
      \\ &\le \exp(O(D e^{-\lambda/4})).
 \end{aligned}
~~~

Here $z$ is a representative of the fiber. We used the [Gaussian estimate (2) and its translate bound](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) at scale $R_0 e^{-\lambda}=e^{-\lambda/4}$, followed by (8). Taking $a$ smaller if necessary, both errors are bounded by $D\delta$ in the logarithm. This proves (7) and completes the theorem.

For example, as $s\to0$, (6) forces $|A+y^j A|/|A|\ge(2-o(1))^D$ at every shift $j$, including shifts that give the same set.

### Interleaving at a prescribed stride

Take $z$ of order at least $kn$, with $kn$ at most the bit length, and apply (6) at $y=z^k$. Its order is at least $n$. Write $B_l(z)$ for the set of all binary readings on its first $l$ powers. Using the single row $1,z,\ldots,z^{k-1}$ gives the unconditional estimate

~~~math
    \ln|B_{kn}(z)|-\ln|B_n(z^k)|
            \ge D\big(\ln k-O(s)-k\delta\big),
        \qquad s=\frac{\ln|B_n(z^k)|}{n},
~~~

whenever $s$ is sufficiently small. Indeed the row uses exactly the $k$ classes of positions modulo $k$. Thus even at the actual bit length the gain is at least $D(\ln k-o(1))$ when $s\to0$ and $k\delta\to0$.

For fixed $s>0$ the estimates permit a bounded dimension as $p$ grows. They leave open whether the expansion must diverge at one fixed stride.
