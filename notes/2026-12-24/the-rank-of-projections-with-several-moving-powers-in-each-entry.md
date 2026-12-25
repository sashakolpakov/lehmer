# The rank of projections with several moving powers in each entry

## Two finite rank bounds

Use the [list and center](linear-independence-over-the-multipliers-retaining-a-full-deficit.md#simultaneous-ranks-for-all-column-shifts) notation at a minimizing pair on the retained bands under failure of uniform exponential growth. Write $`U=U_A`$ for the signed sums on the concatenated lists in one experiment, $`|A|=(t+o(1))n`$, $`0<t<1`$, $S=ns$ for the full binary log count, and

~~~math
              d(c)=\ln|U+cU|-\ln|U|.
~~~

We calculate **all** of the log size of an image, including intermediate values between full overlap and no overlap. Each entry of the matrix can contain several powers, each shifted by an arbitrary amount $O(n)$, with coefficients of cost $o(S)$. The shifts may depend on the data.

Work on the events of probability tending to one where the simultaneous rank bound (2) in the linked note holds for all fixed rational matrices with a single shift per column, and $`\ln|qU|=tS+o(S)`$ for every fixed positive integer $q$. These events can be chosen once by diagonalization over the rational matrices, integer bounds on shifts divided by $n$, and $q$. Here $qU$ denotes repeated addition. All conclusions below are deterministic on such sequences.

Take a fixed number of integer shift sequences of size $O(n)$ and use their additive span. Pass to a subsequence on which $`|A\triangle(A+h)|/n`$ converges for every integer combination $h$. Identify shifts with difference giving limit zero. The triangle inequality gives a finitely generated abelian group $G$ of classes. Choose a representative $`h_g`$ of each class $g$, with $`h_0=0`$. Use ordinary translations in $\mathbb Z$.

For a finite $D\subset G$ containing zero and fixed matrix sizes $r,m$, put

~~~math
           P=\sum_{u\in D}x^{h_u} C_u,\qquad
            C_u\in\mathbb F_p^{r\times m},\qquad
                    d((C_u)_{ij})=o(S).
~~~

Zero coefficients are allowed. A change of representative can be absorbed in the coefficients because $`d(x^h)=s|(A+h)\setminus A|+o(S)`$ and the costs are subadditive under multiplication of nonzero scalars. Finite sums of scalars of cost $o(S)$ again have cost $o(S)$ by the [field argument](linear-independence-over-the-multipliers-retaining-a-full-deficit.md#the-field-and-the-cancellation-rule).

For any fixed finite nonempty $F\subset G$ form the block matrix $M$ with columns indexed by $g\in F$ and rows by $j\in F+D$. Its blocks are

~~~math
 M_{j,g}=\begin{cases}
          x^{h_g+h_{j-g}-h_j} C_{j-g}, &j-g\in D,
          \\ 0,&j-g\notin D .
          \end{cases}
~~~

All entries have cost $o(S)$. For each integer $i$ keep the block columns with $`i+h_g\in A`$ and let $`R_F(i)`$ be their rank over $`\mathbb F_p`$. Define $`Q_F=n^{-1}\sum_{i\in\mathbb Z}R_F(i)`$, a finite sum. Then

~~~math
 \boxed{\displaystyle
     \frac{Q_F}{|F+D|}-o(1)
          \ \le\ \frac{\ln|P(U^m)|}{S}
          \ \le\ \frac{Q_F}{|F|}+o(1).}                              \tag{1}
~~~

In particular the gap between the bounds is at most $`mt(1-|F|/|F+D|)+o(1)`$. It can be made arbitrarily small. Indeed balls in a finite generating set containing $D$ have polynomial growth by commutativity, so the ratio of successive sizes approaches one along some sequence. For finite $G$ take $F=G$. First fix $F$, then let the bit length increase.

An application to [a sum of two powers](#a-path-count-for-two-powers) gives a series with limiting error at most $t/(L+1)$ after $L$ terms. By the [projection formula (1)](all-prime-field-projections-of-the-lists-in-a-return.md#a-count-with-coefficients-chosen-after-sampling), these bounds also recover the entropy deficit of $Db$ for fresh return frequencies $b$ when the rows of $D$ are a basis of the right kernel of $P$, transposed.

## Size calculus for the proof

We give the details because using the cardinality of a single intersection of sumsets as its dimension could give a wrong answer. Take limits along any nonprincipal ultrafilter on the subsequence. All limits below are of bounded quantities. Equivalently for the proof by contradiction one can retain a fixed violation and pass to further subsequences for the countably many limits used. Write $`\partial X=\lim S^{-1}\ln|X|`$ and $`\mu(B)=\lim |B|/n`$ for sets of positions in intervals of length $O(n)$.

Use symmetric sets containing zero in fixed powers of the prime field with $`\ln|X|=O(S)`$ and $\partial(qX)=\partial X$ for every fixed positive integer $q$. Products, sums and arbitrary linear images stay in this class. Indeed for a linear map $L$ one has

~~~math
               |qLX|\cdot |X|\le |(q+1)X|\cdot |LX|
~~~

by translating a largest fiber in $X$ by representatives of $qLX$. Apply this also to addition on a product.

Write $X\preceq Y$ if $\partial(X+Y)=\partial Y$. Equivalently $X$ is covered by $\exp(o(S))$ translates of $2Y$. Take a maximal disjoint family of translates of $Y$ with centers in $X$ for the forward implication, and use $3Y$ for the converse. Thus this preorder respects sums and linear images. Identify mutually covered sets. Dimension is increasing and equality of dimensions under inclusion in this order gives equivalence.

Join is sum, and meet is represented by $2X\cap2Y$. Indeed the latter has size at least $`|X||Y|/|X+Y|`$ by taking differences in a largest fiber of addition. For each fixed $q$ one has

~~~math
             |qX\cap qY|\cdot |X+Y|\le |(q+1)X|\,|(q+1)Y|
~~~

by adding $(z,-z)$ to one representative per sum. This proves closure under bounded sums for the proposed meet and gives

~~~math
         \partial(X\wedge Y)+\partial(X+Y)=\partial X+\partial Y.     \tag{2}
~~~

Any common lower bound is covered by $\exp(o(S))$ translates of $4X\cap4Y$, by intersecting the two coverings and subtracting a point in each nonempty intersection. The same estimates show that $4X\cap4Y$ is equivalent to $2X\cap2Y$. This proves the meet assertion.

## Translating unions and intersections

For every set $B$ obtained by finitely many unions and intersections of $A+v$, $`|v|=O(n)`$, there is a class $W(B)$ obtained by the same expression in joins and meets of $x^v U$. Include the empty set with class $`\{0\}`$. We claim

~~~math
       \partial W(B)=\mu(B),\qquad
       W(B+v)=x^v W(B).                                               \tag{3}
~~~

This identifies sets agreeing up to $o(n)$ sites, since their union has the same dimension. Every nonzero scalar of cost $o(S)$ preserves every class in (3). Indeed it preserves $U$ and commutes with translations and the lattice operations.

To prove (3), use one variable per leaf of the expression. Their domain $X$ is a Cartesian product of the shifted copies of $U$. Joins take sums of outputs. Meets equate the two outputs and retain either one. This gives fixed integer matrices $L,N$ for the equations $Lz=0$ and final output $Nz$. A representative of the answer is

~~~math
                  N(2X\cap\ker L).
~~~

In fact for any fixed $q\ge2$, the dimension of $N(qX\cap\ker L)$ equals

~~~math
                 \partial\binom{L}{N}X-\partial(LX).                \tag{4}
~~~

For a lower bound, subtract one output in a largest fiber over $LX$ of the joint image. For the upper bound, to one joint representative per element of $LX$ add all outputs of the constrained set. This fits in the joint image of $(q+1)X$. The same argument shows closure under bounded sums. Thus all fixed $q\ge2$ give the same class. This proves the representative assertion by induction, since taking a meet of two representatives uses twice each input set, between the versions with factors two and four.

Apply the simultaneous column estimate to both terms of (4). At each site they give the difference of ranks after keeping just the leaves whose shifted centers contain the site. Over $\mathbb Q$ this is the dimension of the output subject to the equations, hence is precisely the union and intersection expression on the membership indicators. This proves the first equality of (3). The second follows from the construction.

## A rank computation on overlapping sets

Suppose $`B_l`$ are finitely many sets as in (3) and $`v_l`$ are columns with entries of cost $o(S)$. Then

~~~math
     \partial\left(\sum_l v_l W(B_l)\right)
         =\lim\frac1n\sum_i\mathop{\mathrm{rank}}_{\mathbb F_p}
                              (v_l:i\in B_l).                        \tag{5}
~~~

Indeed for any one $B$, using a subset of the columns of rank $b$ with the common input $W(B)$ gives dimension $b\mu(B)$. Gaussian elimination uses only scalars of cost $o(S)$, including inverses of nonzero pivots. We can fix the pivot choices along the limit since there are finitely many.

For each nonempty index set $J$ put $`B_J=\bigcap_{l\in J} B_l`$ and add the group of columns $`v_l W(B_J)`$ for $l\in J$, proceeding in decreasing order of $`|J|`$. The final sum is the one in (5). Let $B'$ be the union of previously used $`B_K`$. The new group has rank $`b_J`$ on its common input. Its meet with the preceding sum has dimension **exactly** $`b_J\mu(B_J\cap B')`$. For the lower bound, on each $`B_J\cap B_K`$ all the columns of $J$ were already available at $J\cup K$, so use (3) and take their sum over $K$. For the upper bound choose $`b_J`$ output coordinates determining the new group by linear elimination. Projecting preserves the dimension of any subclass of that group. Indeed the projection has a linear left inverse on the column span, and the representative of a meet can be taken inside that span. On those coordinates the meet is contained in the meet of the two product classes on $`B_J`$ and $B'$. Its dimension is at most the claimed amount by (3). By (2) the increment is therefore $`b_J\mu(B_J\setminus B')`$. These are exactly the contributions of the membership patterns, proving (5).

## Localizing the inputs and outputs

Let $Y=P(U^m)$ and $y=\partial Y$. On masks defined by (3) consider the functions

~~~math
       f(E)=\partial P(W(A\cap E)^m),\qquad
       g(E)=\partial(Y\wedge W(E)^r).
~~~

The first is submodular since images preserve joins and the image of a meet lies in the meet of the images. The second is supermodular since meeting with $Y$ preserves meets and the join of the two resulting classes lies in the class obtained from the union. Use (2) in both cases. They are increasing, bounded by $y$, and $f(A)=y$. Also $f(E)\ge y-m\mu(A\setminus E)$ since the loss under a linear image is at most the loss of input dimension. This last assertion follows by translating a largest fiber on the smaller set by representatives from the larger one, using that their sum has the larger dimension. We have $g(E)\le r\mu(E)$.

Here is a finite averaging consequence. For $b$ masks $`E_l`$ with empirical coverage $`w(i)=b^{-1}\sum_l 1_{E_l}(i)`$ and $0\le q\le1$,

~~~math
 \begin{aligned}
   b^{-1}\sum_l f(E_l)
      &\ge qy-m\lim\frac1n\sum_{i\in A}(q-w(i))_+-O(y/b),
   \\ b^{-1}\sum_l g(E_l)
      &\le qy+r\lim\frac1n\sum_i(w(i)-q)_++O(y/b).
 \end{aligned}                                                       \tag{6}
~~~

Sort the masks by replacing pairs with union and intersection in a sorting network. Pointwise this sorts the membership bits, so the result consists of the levels $w\ge j/b$. The sum for $f$ can only decrease and that for $g$ can only increase. Use the first $\lfloor bq\rfloor$ levels for the lower bound and bound the first $\lceil bq\rceil$ levels by $y$ for the upper bound. Summing the missing or excess levels proves (6).

Put $J=F+D$. Choose a mask $B$ contained in $`B_*=\bigcup_{g\in F}(A-h_g)`$, using the operations in (3). Set

~~~math
  E_I=\bigcup_{g\in I}(B+h_g)\quad(I=F,J),\qquad
  e(B)=\sum_{\{j,k\}\subset J,\ j\ne k}
                   |(B+h_j)\cap(B+h_k)|/n .
~~~

For this test the local dimension satisfies

~~~math
 \lim\frac1n\sum_{i\in B}R_F(i)-r\lim e(B)
      \ \le\ f(E_F)\ \le\ \lim\frac1n\sum_{i\in B}R_F(i),
              \qquad f(E_F)\le g(E_J).                               \tag{7}
~~~

Indeed the input class is the sum of shifts $`x^{h_g}`$ of $`W(B\cap(A-h_g))^m`$ by (3). Apply $P$ and initially keep the output blocks $j$ separate, removing $`x^{h_j}`$ from each. This is exactly the action of $M$ on these inputs before shifting. By (5) the dimension is the indicated sum of ranks. Each output block is contained in $W(B)^r$ in the class order. Restoring the shifts and adding the blocks gives the actual image inside $Y$ and $`W(E_J)^r`$. This addition loses at most $`r(|J|\mu(B)-\mu(E_J))\le r\lim e(B)`$ dimensions. Indeed the loss on a subclass is at most that on the encompassing product. For a linear map $L$ the loss on $X$ is the dimension of $2X\cap\ker L$ by (4) with identity output, and this is monotone under $\preceq$ by intersecting covers with the kernel and taking differences.

## Thinning by random translations

Fix a large constant $C$ so $`B_*-A\subset[-Cn,Cn]`$ at every length. Choose $a$ independent uniform integer translations $v$ in $[-Cn,Cn]$ and intersect $`B_*`$ with all the sets $A+v$ to get $B$. Every point in $`B_*`$ is retained with probability

~~~math
          \pi_n=\left(\frac{|A|}{2\lfloor Cn\rfloor+1}\right)^a
                   \longrightarrow \pi>0 .
~~~

Two points there separated by $`h_j-h_k`$ for distinct $j,k\in J$ survive together with probability at most $`\pi_n(1-\gamma)^a`$ for some fixed $\gamma>0$. Indeed the allowed translations for one draw have intersection size $`|A|-|(A+h_j)\triangle(A+h_k)|/2`$, and the classes are distinct. Thus for a constant $`C_F`$ independent of $a$,

~~~math
 \begin{aligned}
   \mathbb E e(B)&\le C_F\pi_n(1-\gamma)^a,
   \\ \mathbb E\frac1n\sum_{i\in B}R_F(i)&=\pi_n Q_F,
   \\ \Pr(i\in E_J)&\le |J|\pi_n,
   \\ \Pr(i\in E_F)&\ge |F|\pi_n-C_F\pi_n(1-\gamma)^a\quad(i\in A).
 \end{aligned}                                                       \tag{8}
~~~

For the last inequality use the two-term inclusion-exclusion bound, since $`i-h_g\in B_*`$ for every $g\in F$ when $i\in A$. When $J$ is a singleton all overlap errors vanish.

Take $a$ large enough that $`|J|\pi<1`$. For fixed $b$, at each length choose $b$ realizations whose empirical averages in (8) have total absolute error $`O_F(b^{-1/2})`$, measuring the two pointwise probabilities by summed absolute error divided by $n$. Such choices exist by averaging independent trials, since the random scalars are bounded and all masks lie on $`O_F(n)`$ sites. Apply (6) to the $`E_F`$ with $`q=|F|\pi`$ and to the $`E_J`$ with $`q=|J|\pi`$. Combining with (7), then letting $b$ grow at fixed $a$, gives

~~~math
  |F|\pi y-O_F(\pi(1-\gamma)^a)
       \le \pi\lim Q_F
       \le |J|\pi y+O_F(\pi(1-\gamma)^a).
~~~

Divide by $\pi$ before increasing $a$. This proves (1) in every limit and hence on the stated subsequence. In particular there is no cost depending on how small the chosen intersection density is.

## A path count for two powers

For integers $u,v$ put $w=v-u$. For $\ell\ge1$ let $`p_\ell`$ be $1/n$ times the number of integer starts $i$ satisfying

~~~math
 \begin{aligned}
   & i,\ i+\ell w\in A,\qquad i+jw\notin A\quad(0\lt j<\ell),
   \\ & i-u+jw\in A\quad(0\le j<\ell).
 \end{aligned}
~~~

This counts paths joining consecutive marks in $A$ along step $w$ with every edge starting in $A+u$. At $w=0$ count just the loops at marked sites with an edge, so $`p_1=|A\cap(A+u)|/n`$ and all other terms vanish.

Fix nonzero rationals $c,c'$ and $C>0$. With probability tending to one, simultaneously over every $`|u|,|v|\le Cn`$ with $\lambda=c x^u+c' x^v\ne0$,

~~~math
 \boxed{\displaystyle
          \frac{\ln|U+\lambda U|}{S}
                   =2t-\sum_{\ell\ge1}p_\ell+o(1).}                  \tag{9}
~~~

At finite $n$ the sum is finite and its tail past $L$ is at most $`|A|/(n(L+1))`$, since the counted paths use disjoint edges. The leading term is independent of the coefficients. The proof also works for nonzero coefficients of cost $o(S)$ if $(-c'x^w/c)^q\ne1$ eventually for every fixed positive integer $q$.

To prove uniformity suppose we have chosen violating shifts on good realizations. Pass to a subsequence as in (1), using $u,v$ as generators. Apply that estimate to the row $(1,\lambda)$ with $`D=\{0,[u],[v]\}`$, where brackets denote classes. If classes coincide combine their terms, retaining the factors from changes of representatives.

At each base site $i$ the columns of $M$ retained for $g$ give one marked coordinate $g$ and one edge with coefficients at $g+[u],g+[v]$. When these coordinates coincide add the two entries. Each vertex has at most one incoming and one outgoing edge. In a path component with $b$ marks the column nullity is $`(b-1)_+`$. Indeed edge columns are independent by removing endpoints. Their span has codimension one on the path and any marked coordinate completes it, by propagating a nonzero annihilating functional along the edges. Thus nullity counts consecutive pairs of marks connected along the path.

If $[w]$ has finite order $q$, complete cycles can also occur, including a loop for $q=1$ and two opposite edges for $q=2$. The edge matrix of a complete cycle is invertible unless

~~~math
                          (-c'x^w/c)^q=1.
~~~

Indeed propagating along the cycle multiplies the signed edge ratios. The factors $`x^{h_j}`$ from the vertex representatives telescope, leaving the displayed power. For $w\ne0$ and fixed rationals the exceptional equality would lift to $\alpha^{qw}=(-c/c')^q$ at the [fitted unit](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands). After clearing denominators, the norm of a nonzero difference is at most $`\exp(O_{q,c,c',C}(nH+d))<p`$ with $H\sim s$ and $d\ln n=o(S)$. A rational algebraic unit is $\pm1$, whereas $\alpha$ is nontorsion. For $w=0$ we have $q=1$ and the exclusion is exactly $\lambda\ne0$. Thus a cycle with $b$ marks contributes nullity $b$, counting the cyclically consecutive pairs, including one tour back to a sole mark.

Sum over $i$ and divide by $`n|F|`$. The initial number of columns contributes $`2|A|/n`$. For fixed $\ell$ the fraction of starts $g\in F$ for which all potential mark indices $g+j[w]$ for $0\le j\le\ell$ and edge indices $g-[u]+j[w]$ for $`0\le j<\ell`$ lie in $F$ tends to one along growing sets with vanishing relative boundary for the generators and their negatives. If $G$ is finite simply take $F=G$. For each such start the count divided by $n$ is $`p_\ell+o(1)`$ by translating the initial site by $`h_g`$. Different representatives change only $o(n)$ memberships for fixed $F$. This comparison includes repeated indices when a cycle closes, and no pair traverses a marked vertex in its interior. For the boundary starts the count divided by $n$ is at most $`|A|/n`$ per start. Pairs of distance greater than $L$ use disjoint runs of at least $L+1$ edges, so their total normalized contribution is at most $`|A|/(n(L+1))`$. First fix $L,F$ and take the limit in $n$, then use arbitrarily small relative boundary in (1), and finally let $L$ grow. This rules out a violation of (9).

## A separation inequality for different centers

The calculus also controls **arbitrary** scalars acting on different masks, even without any representation by powers. Use any fixed number of jointly sampled experiments as in the [simultaneous column formula](linear-independence-over-the-multipliers-retaining-a-full-deficit.md#simultaneous-ranks-for-all-column-shifts). Write $A$ for one center, $`X=U_A`$, and $`B_1,\ldots,B_k`$ for any of the centers, allowing translations of absolute size at most $Cn$. Translate the corresponding signed sets by multiplying by the matching powers, and write $`Y_j`$ for the results. Thus $`W(B_j)`$ is represented by $`Y_j`$. Indeed (3) holds on the whole lattice formed from these different centers, since (4) uses just the simultaneous column formula for the joint experiments.

For any $`\lambda_1+\cdots+\lambda_k=1`$ in $`\mathbb F_p`$ put

~~~math
       e_j=\ln|Y_j+\lambda_j X|-\ln|Y_j|,\qquad
       M=\lceil(C+1)n\rceil .
~~~

With probability tending to one, simultaneously over all these shifts and coefficients,

~~~math
        \boxed{\displaystyle
           s|A|\prod_{j=1}^k\frac{|A\setminus B_j|}{2M+1}
                         \le 2\sum_{j=1}^k e_j+o(S).}                \tag{10}
~~~

For the proof take $`v_j\in[-M,M]`$ and form

~~~math
   B=A\cap\bigcap_j(A+v_j),\qquad
   E=\bigcup_j \big(B_j\cap(B_j+v_j)\big).
~~~

Represent $W(B)$ by $`K=2X\cap\bigcap_j x^{v_j}(2X)`$. This is the common-output version of (4) with equality equations. By disjoint packing $`\lambda_j X`$ is covered by at most $`e^{e_j}`$ translates of $`2Y_j`$. Here it is important that doubling the input need not double this exponent. In fact

~~~math
            |Y_j+2\lambda_j X|\le
                     |Y_j+\lambda_j X|\,\frac{|3X|}{|X|}\frac{|2Y_j|}{|Y_j|}
                          \quad(\lambda_j\ne0).                       \tag{11}
~~~

To see this take a largest fiber of addition on $`Y_j\times\lambda_j X`$. Add its pairs to representatives of $`Y_j+2\lambda_j X`$ to obtain distinct pairs in $`2Y_j\times3\lambda_j X`$. This proves (11). Both ratios on the right are $\exp(o(S))$.

Thus $`\lambda_j K`$ admits coverings by $`\exp(e_j+o(S))`$ translates of $`2Y_j`$ and also by that many translates of $`x^{v_j}(2Y_j)`$. The zero case is immediate. Intersect the two coverings and subtract one point in each nonempty intersection. This covers $`\lambda_j K`$ by at most $`\exp(2e_j+o(S))`$ translates of $`4Y_j\cap x^{v_j}(4Y_j)`$. Since $`\sum_j\lambda_j=1`$, the set $K$ is contained in $`\sum_j\lambda_j K`$. Adding a representative of $W(E)$ to this covering and using (3) gives

~~~math
                   s|B\setminus E|\le2\sum_j e_j+o(S).
~~~

All bounds hold along every limiting choice of shifts and coefficients, hence are uniform. For each $i\in A$ and independent uniform $`v_j`$, require $`i-v_j\in A\setminus B_j`$ for every $j$. This implies $i\in B\setminus E$ and has probability exactly the product in (10). Averaging proves (10).

### When a rational expression acts between two centers

Take a common parameter $t$ and a fixed collection of nonzero scalars $`\gamma_i`$ with

~~~math
                      \ln|\gamma_i U_A+U_{B_i}|=tS+o(S).
~~~

In the [ultralimit field notation](linear-independence-over-the-multipliers-retaining-a-full-deficit.md#the-field-and-the-cancellation-rule), all these sets have the same field $`F_A`$ of coefficients with vanishing normalized cost. Indeed $`\gamma_i U_A`$ and $`U_{B_i}`$ are equivalent in the covering order. Scalar multiplication commutes, so their stabilizers coincide. Their groups of shifts acting by negligible symmetric difference coincide as well.

The elements $`\gamma_i x^{h_i}`$ for shifts $`h_i=O(n)`$ are linearly independent over $`F_A`$ whenever the shifted centers $`B_i+h_i`$ have pairwise positive limiting normalized symmetric differences. Otherwise divide a minimal dependence by one term, taken as the pivot. It writes one as a sum of multipliers mapping the pivot set to the other shifted sets with cost $o(S)$, by equivalence in the covering order. Translate all centers back by the pivot shift. Formula (10) contradicts the positive separation, since all masses agree.

Consequently if the $`B_i`$ are pairwise separated even after arbitrary shifts of size $O(n)$, the $`\gamma_i`$ are linearly independent over the larger field generated over $`F_A`$ by **all** $x^h$ with $h=O(n)$. Clear the finitely many denominators of any putative dependence. Within each coefficient, group the shifts differing by a negligible period and absorb the corresponding power into the scalar over $`F_A`$. Delete zero terms and use the independence just proved.

In particular a nonzero rational expression in these powers with coefficients in $`F_A`$ takes $`U_A`$ to an equivalent $`U_B`$ only if $`|B\triangle(A+h)|=o(n)`$ for some $h=O(n)$ in the limit. Apply the assertion to the two scalars one and the expression. In that case the expression must be $x^h$ times a member of $`F_A^\times`$, since $`x^h U_A`$ is already equivalent to $`U_B`$ by (3). Conversely these two conditions suffice. This statement controls the full sets of positions, beyond equality of their densities on intervals.

## A rational rank using just the positions

Let $P(T)$ be an $r$ by $m$ Laurent polynomial matrix with a bounded number of terms per entry, coefficients from a fixed finite subset of $\mathbb Q$, and exponents of size $O(n)$. These integers may depend on the lists. Suppose there are integers $q\to\infty$ and row and column labels $`a_i,b_j`$ such that

~~~math
       e\equiv a_i+b_j\pmod q
           \quad\text{for every exponent in entry }(i,j).
~~~

In particular all the powers may belong to a single arithmetic progression with growing step, including composite steps. For $`P_j(T)`$ the columns one then has

~~~math
 \boxed{\displaystyle
   \ln|P(x)(U^m)|=
     s\dim_{\mathbb Q}\mathop{\mathrm{span}}
           \{T^l P_j(T):l\in A,\ 1\le j\le m\}+o(S).}                \tag{12}
~~~

The dimension here is the ordinary matrix rank with one row per output coordinate and integer exponent and with the indicated coefficient columns. No limit group or choice of a block $F$ occurs in the answer. The estimate holds simultaneously for the given bounds and any prescribed lower bound on $q$ tending to infinity.

To prove this, take any sequence of putative violations and form the group of the shifts in the entries as for (1), stabilizing the term counts and coefficients. Use (1) twice.

* In the prime cycle use the given $U$ and $P(x)$, absorbing differences of representatives into the matrices $`C_u`$.
* In the rational vector space $\mathbb Q(T)$ take the input space spanned over $\mathbb Q$ by $T^l$ for $l\in A$ and act by $P(T)$. Use ordinary dimension divided by $n$ in place of normalized log size, sum and intersection of spaces for join and meet, and multiplication by $T^h$ for translation.

For the second application all steps in (1) are valid directly. In (3) the spaces are coordinate spans and their lattice identities are exact. Each $T^h$ with negligible shift preserves the input up to normalized dimension zero. For nonzero rational functions $z$, put their cost equal to the normalized extra dimension of the sum of the input and its multiple by $z$. The cost is unchanged by inversion and subadditive under products by the dimension triangle inequality for equal dimensional spaces. For sums use containment in the sum of the two images and submodularity with the input. Thus all coefficient operations in (5) have zero limiting cost for the indicated blocks, including division by nonzero pivots. The projection loss is ordinary kernel dimension, so (6)–(8) apply with ranks over $\mathbb Q(T)$.

For each fixed $F$ the two block matrices have the **same ranks on every choice of columns** eventually. To see this, multiply each block row by $`T^{h_j}`$ and block column by $`T^{-h_g}`$ in the rational calculation, and use $x$ in the prime calculation. Each resulting block entry uses exactly those terms of the original entry belonging to the required displacement class. Thus every nonzero minor in the rational calculation, after clearing bounded denominators, is a Laurent polynomial $f(T)$ of bounded coefficient one-norm and span $`O_F(n)`$. All its exponents are congruent modulo $q$, since a determinant term uses the same rows and columns regardless of the permutation. Here each repeated row or column carries its original label.

By the [prime power bound (2)](a-quadratic-prime-stride-for-all-short-relations.md#excluding-every-relation-at-one-power), a relation of bounded coefficient one-norm at the fitted unit $\alpha$ cannot have every exponent congruent modulo $q\to\infty$. Indeed every maximal prime power dividing such a $q$ would be bounded in terms of that norm alone, bounding $q$ itself. The fitted unit has [exponent gcd one](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#local-equidistribution-at-minimizing-inputs). A single monomial is already nonzero. After shifting the first exponent to zero, the absolute norm of the nonzero evaluation is at most $`\exp(O_F(nH+d))<p`$ by the degree and measure bounds. Therefore $f(x)\ne0$. Identically zero minors stay zero, proving rank agreement.

The two bounds (1) now use exactly the same $`Q_F`$. Choose $F$ with arbitrarily small relative boundary after taking the limit. This proves (12). The argument also shows precisely what is needed without a growing stride. A fixed positive discrepancy forces a nonzero determinant polynomial of bounded coefficient one-norm vanishing at the lift, with exponents taken from sums of boundedly many of the original shifts.

## A test with only counts in the prime cycle

Here is (9) without any unknown center. At an $n$-bit prime $p$ take $x$ of order at least $n$. Put $`Y=|\sum_{i=0}^{n-1}\{0,x^i\}|`$, $S=\ln Y$ and $r=\lfloor S/4\rfloor$. For large $n$ this gives $r\ge1$ since the singletons are distinct. Let $`T_j(z)`$ count ordered lists of $j$ positions in $[0,n)$ with repetitions and with power sum $z\bmod p$. Draw a uniform ordered pair of length-$`r`$ lists with equal sums. Write $z$ for that common sum, $J$ for their concatenation, and calculate

~~~math
       B_z=\{i\in[0,n): nT_{r-1}(z-x^i)>T_r(z)\},
       \qquad U=\sum_{i\in J}\{-x^i,0,x^i\}.
~~~

For each pair $`0\le u,v<n`$ draw directed edges from $j$ to $j+v-u$ at every $`j\in B_z+u`$ on the integer line. Mark the vertices in $`B_z`$. Let $`N_z(u,v)`$ count paths of positive length joining consecutive marks along the edges, each such path counted once including a single edge if both ends are marked. At zero step count just the loops at marks. Then under failure of uniform exponential growth, throughout the retained bands at every minimizing pair,

~~~math
  \boxed{\displaystyle
     \max_{0\le u,v\lt n}
       \left|\frac{\ln|U+(x^u+x^v)U|}{\ln Y}
                         -1+\frac{N_z(u,v)}{n}\right|
                          \longrightarrow0}                          \tag{13}
~~~

in probability and in mean. The maximum is **inside** the expectation. In particular one can pick the graph after seeing the lists.

In fact $t=1/2$. Given the first list the conditional law of the next position in the second is $`q_i=T_{r-1}(z-x^i)/T_r(z)`$. By the [one-draw estimate (5)](endpoint-ratios-and-all-harmonics-of-a-signed-return.md#predicting-a-single-draw), the expected sum of $`|nq_i/2-1_A(i)|`$ is $o(n)$. Thresholding at $1/2$ therefore gives $`|B_z\triangle A|=o(n)`$ in mean. Replacing $A$ by $`B_z`$ in the path count changes at most twice this many paths in absolute count difference, uniformly in $u,v$. Indeed a mark insertion changes the count by at most one, since on a path with $b$ marks the count is $`(b-1)_+`$. One edge joins two components, again changing the count by at most one. Deletions reverse these operations and loops satisfy the same bounds. This proves (13) by (9), using the uniform bound $`\ln|U+(x^u+x^v)U|\le4r\ln3`$.

Consequently it suffices to force a fixed positive lower bound on this finite mean at one minimizing pair in one width $`2^j\le n<2^{j+1}`$ per band for a set of $j$ with divergent reciprocal sum. Indeed the [exceptional indices (1)](linear-masks-throughout-almost-every-dyadic-band.md#statement-at-the-original-bit-length) have convergent reciprocal sum under failure. The lower bound on the mean is open.
