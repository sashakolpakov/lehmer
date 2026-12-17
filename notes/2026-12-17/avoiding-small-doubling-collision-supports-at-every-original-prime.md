# Avoiding small-doubling collision supports at every original prime

Let $`p`$ be prime, $`n=\lceil\log_2 p\rceil`$, and $`x\in\mathbb F_p^\times`$ have multiplicative order at least $`n`$. Write $`Y_n(x)`$ for the number of distinct sums of subsets of $`1,x,\ldots,x^{n-1}`$. A support $`S\subseteq\{0,\ldots,n-1\}`$ is signable if some choice of signs gives $`\sum_{i\in S}\epsilon_i x^i=0`$. We require signable supports to be nonempty. Call one minimal if it contains no proper signable support. Its doubling is $`|S+S|/|S|`$, with the sums of **integer exponents** taken in $`\mathbb Z`$.

**Theorem.** For every fixed $`K\ge1`$ there is $`c_K>0`$ such that, for every such $`p,x`$ and every set $`I`$ of the original $`n`$ positions, one can retain at least $`c_K|I|`$ sites containing no minimal signable support of doubling at most $`K`$. For arbitrary nonnegative site weights one can retain the same fraction of the total weight.

In particular, if all minimal signable supports on a set of $`\delta n`$ sites have doubling at most $`K`$, then $`Y_n(x)\ge 2^{c_K\delta n}`$. More generally, take any maximal disjoint family of minimal signable supports of doubling greater than $`K`$. Its union leaves at most $`\log_2 Y_n(x)/c_K`$ of the original sites uncovered. Thus a sequence with $`\ln Y_n(x)=o(n)`$ must have high-doubling minimal supports covering $`n-o_K(n)`$ positions for every fixed $`K`$. The positive lower bound for unrestricted multipliers still requires control of these remaining supports.

The characteristic-zero selection theorem already gives these conclusions for algebraic numbers of infinite multiplicative order. The earlier result at every prime applies on a prefix of length $`\lfloor\log_2 n\rfloor`$. The argument below treats all $`n`$ sites and uses no density exception. [Earlier selection theorem and prefix transfer](../2026-12-14/avoiding-all-minimal-returns-of-bounded-additive-doubling.md#selecting-positions-and-packing-the-remaining-returns)

## A signed template on the full list of powers

Fix $`R`$ and $`C`$. A template of weight $`w\ge2`$ consists of $`w`$ distinct vectors $`u\in\mathbb Z^r`$, with $`1\le r\le R`$, integer coordinates of absolute value at most $`e^{Cw}`$, and assigned signs $`\epsilon_u`$. A placement gives exponents $`b+u\cdot h`$ for a vector $`h\in\mathbb Z^r`$ and an integer $`b`$. Require all exponents to be distinct and in $`[0,n)`$. Call the placement nondegenerate if its signed sum at $`x`$ vanishes and every nonempty proper subsum with the assigned signs is nonzero. Every signing that vanishes on a minimal signable support is nondegenerate.

**Counting assertion.** Suppose the catalogue has at most $`e^{Cw}`$ templates of each weight. The number of nondegenerate exponent sets of weight $`w`$, up to integer translation, is at most $`B^{w-1}`$, with $`B`$ depending only on $`R,C`$. The bound is simultaneous in $`p`$, $`x`$, and $`w`$.

We prove the assertion for one template, absorbing its catalogue and a factor of $`w`$ for choosing the vector $`u_0`$ having smallest placed exponent at the end. Put $`a_u=u-u_0`$. The normalized exponents are the integers $`a_u\cdot h\in[0,n)`$, with $`a_{u_0}=0`$. In what follows $`e^{O(w)}`$ means a bound with constants depending only on $`R,C`$.

Every realized pattern has a representative with $`\lVert h\rVert_\infty\le n e^{O(w)}`$. Indeed let $`A`$ have rows $`a_u`$. Choose independent rows and columns giving a nonsingular minor of size $`s=\mathop{\mathrm{rank}} A`$, and let $`q`$ be the absolute determinant. The pivot columns span the column space. By Cramer's rule $`q`$ times each nonpivot column is an integer combination of the pivot columns, with coefficients $`e^{O(w)}`$. Adjust the corresponding nonpivot component of $`h`$ to the range $`[0,q)`$ using this kernel relation. Repeat independently for every nonpivot component. Solving the selected row equations for the pivot components now gives the asserted bound by Cramer's rule. Here $`q\le e^{O(w)}`$, $`r`$ is bounded, and the right sides of the original row equations are below $`n`$. The case of zero rank gives no placement of $`w\ge2`$ distinct terms.

Choose one representative per distinct normalized pattern. Partition stride space into integer boxes with side length $`L=\lfloor n e^{-Dw}\rfloor`$, where $`D`$ is a sufficiently large constant depending only on $`R,C`$, chosen below. If $`L<1`$, the whole range of representatives already has $`e^{O(w)}`$ lattice points, allowing constants depending on this chosen $`D`$. Otherwise there are at most $`e^{O(w)}`$ boxes, since $`L\ge n e^{-Dw}/2`$. It remains to bound the number of representatives in any one box.

## Lifting one box with the generator marked

Write

~~~math
  F(Y)=\sum_u\epsilon_u Y^{a_u},\qquad
  F_J(Y)=\sum_{u\in J}\epsilon_u Y^{a_u}
~~~

as Laurent polynomials in $`r`$ variables. Let $`V`$ be the reduced zero locus of $`F`$ in the torus. In the Segre embedding of $`(\mathbb P^1)^r`$, the closure of $`V`$ has degree at most $`r!H`$, where $`H`$ is the maximum coordinate span of the vectors. Indeed, after a monomial shift and multihomogenization to degree $`H`$ in each pair of coordinates, $`F`$ is the restriction of a degree-$`H`$ form in Segre coordinates. Its restriction is nonzero and the Segre variety has degree $`r!`$. In fixed ambient dimension, Rémond's Theorem 1.1 implies that the intersection of $`V(\overline{\mathbb Q})`$ with any subgroup of rank at most $`r+1`$ is covered by at most $`M=\lceil\max(2,r!H)^{A_R}\rceil`$ translates of subtori contained in $`V`$, for some fixed $`A_R`$. In particular $`M=e^{O(w)}`$. [Rémond, *Sur les sous-variétés des tores*, Theorem 1.1](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/3E10E4C23733F2988DBA6EF6A6366091/S0010437X02000738a.pdf/div-class-title-sur-les-sous-varietes-des-tores-div.pdf#page=2)

Suppose a box contains $`M+1`$ representatives $`h_i`$ of distinct patterns. Choose one as $`h_*`$ and put $`v_i=h_i-h_*`$. Thus $`\lVert v_i\rVert_\infty\le L`$. Use $`X`$ as a parameter and write $`Y X^{v_i}=(Y_j X^{v_{ij}})_{j=1}^r`$. Impose $`F(Y X^{v_i})=0`$ for every $`i`$. Multiply each equation by a suitable monomial to obtain ordinary polynomials $`E_i(X,Y)`$. For each $`i`$ and each nonempty proper $`J`$, clear the Laurent powers in $`F_J(Y X^{v_i})`$ separately and call the resulting polynomial $`T_{i,J}`$. In one extra variable $`Z`$ impose

~~~math
 E_*(X,Y,Z)=Z\left(\prod_{j=1}^r Y_j\right)
                       \prod_{i,J}T_{i,J}(X,Y)-1=0.
~~~

At $`X=x`$, these equations have a common solution over $`\mathbb F_p`$. Take $`Y_j=x^{h_{*j}}`$ and use nondegeneracy to choose $`Z`$. Conversely, at any nonzero characteristic-zero value of $`X`$, a common zero gives nonzero $`Y_j`$ and nondegenerate signed zeros at every chosen placement relative to this $`Y`$.

The degrees in the $`r+1`$ geometric variables $`Y,Z`$ are at most $`e^{O(w)}`$. The degrees in $`X`$ are at most $`L e^{O(w)}`$. The logarithms of all integer coefficient one-norms are at most $`e^{O(w)}`$, independently of $`L`$ and $`n`$. Indeed the product has at most $`(M+1)2^w`$ factors, and each cleared subsum has geometric degree $`e^{O(w)}`$, parameter degree $`Le^{O(w)}`$, and coefficient one-norm at most $`w`$. Multiplication adds the logarithms of these norms as an upper bound.

We give the rank test explicitly to keep the dependence on $`L`$ linear. Over an algebraically closed field of characteristic zero, the effective affine Nullstellensatz in $`r+1`$ variables gives a degree bound $`B_0=e^{O(w)}`$ on the coefficient polynomials in a certificate $`1=\sum_i G_i E_i+G_* E_*`$ whenever a specialized system has no common zero. One may use any fixed-variable bound polynomial in the maximum geometric degree, enlarging the bound to cover degrees one and two. The number of equations here is also $`e^{O(w)}`$. [Kollár, *Sharp Effective Nullstellensatz*](https://doi.org/10.1090/S0894-0347-1988-0944576-7)

Form a matrix $`A(X)`$ over $`\mathbb Z[X]`$. Its rows are the coefficient vectors in the geometric variables of all $`E_i,E_*`$ multiplied by all geometric monomials of degree at most $`B_0`$. Give all rows the same columns, using monomials up to $`B_0+\max\deg_{Y,Z} E`$. Let $`e`$ be the coefficient row of the constant polynomial one. Both matrix dimensions are $`e^{O(w)}`$. Each minor, including minors after adjoining $`e`$, has degree at most $`L e^{O(w)}`$ in $`X`$ and, when nonzero, logarithmic coefficient one-norm at most $`e^{O(w)}`$. For a determinant of size $`t`$, bound the coefficient one-norm by $`t!`$ times the product of the largest row-entry norms. All constants in these bounds are independent of the box scale constant $`D`$.

Let $`k=\mathop{\mathrm{rank}} A(x)`$ over $`\mathbb F_p`$. Evaluating at the given common zero shows $`e`$ lies outside the row span, so some $`(k+1)`$-minor $`U`$ of the augmented matrix satisfies $`U(x)\ne0`$. Every $`(k+1)`$-minor of $`A`$ vanishes at $`x`$. If these latter minors all vanish identically as integer polynomials, choose any integer $`\beta>1`$ with $`U(\beta)\ne0`$. This includes the case of no such minors. Otherwise choose a nonzero such minor $`B_1`$. Its integer content has absolute value at most $`\lVert B_1\rVert_1<p`$ for sufficiently large $`D`$, since $`1\le L\le n e^{-Dw}`$ and $`\ln p\ge(n-1)\ln2`$. Factor the primitive part of $`B_1`$ over $`\mathbb Z`$. Some primitive irreducible factor $`Q`$ satisfies $`Q(x)=0`$ modulo $`p`$. It is nonconstant, is neither $`X`$ nor $`-X`$, and does not divide $`U`$.

For any other nonzero $`(k+1)`$-minor $`B_j`$ of $`A`$, the integer resultant $`\mathop{\mathrm{Res}}(Q,B_j)`$ is divisible by $`p`$, since both reductions vanish at $`x`$. If the resultant were nonzero, then

~~~math
 \begin{split}
 \ln |\mathop{\mathrm{Res}}(Q,B_j)|
 &\le (\deg B_j)\ln M(Q)+(\deg Q)\ln\lVert B_j\rVert_1
 \\ &\le L e^{O(w)}<\ln p.
 \end{split}
~~~

Here $`M(Q)`$ is the multiplicative Mahler measure including the leading coefficient. The first inequality follows by evaluating $`B_j`$ at the complex roots of $`Q`$. The second uses $`M(Q)\le M(B_1)\le\lVert B_1\rVert_1`$ by multiplicativity and $`M\ge1`$ on nonzero integer polynomials. Thus we bound the factor without a coefficient estimate depending exponentially on the parameter degree. Choose $`D`$ once sufficiently large for the two strict bounds involving $`p`$. It follows that $`Q`$ divides every such minor, and we take any root $`\beta`$ of $`Q`$.

In either case $`\beta`$ is a nonzero algebraic number and at $`\beta`$ the augmented matrix has larger rank than $`A`$. A Nullstellensatz certificate would give $`e`$ in the row span if no common zero existed. Hence there is a solution over $`\overline{\mathbb Q}`$ with geometric coordinates $`\eta_1,\ldots,\eta_r\ne0`$. Further, for every integer $`m`$,

~~~math
                        \beta^m=1\quad\Longrightarrow\quad x^m=1.
~~~

For the integer choice $`\beta>1`$ this follows immediately. For the marked choice, if $`m\ne0`$ and $`\beta^m=1`$ then its primitive irreducible polynomial divides $`X^{|m|}-1`$ in $`\mathbb Z[X]`$ by Gauss's lemma. Evaluating at $`x`$ proves the implication. This includes lifts of finite multiplicative order.

## Recovering the original exponent sets

All $`M+1`$ points $`z_i=(\eta_j\beta^{v_{ij}})_{j=1}^r`$ belong to $`V`$. They lie in the subgroup generated by the vector $`\eta`$ and the $`r`$ coordinate vectors with a single coordinate equal to $`\beta`$ and all other coordinates equal to one. Its rank is at most $`r+1`$. Two of the points must belong to the same covering translate $`zT`$ of a subtorus. On this translate group the monomials of $`F`$ by their character on $`T`$. Since $`F`$ vanishes on $`zT`$ and distinct torus characters are linearly independent, each character class has zero signed sum there. Nondegeneracy forces every monomial into one class. Consequently $`Y^{a_u-a_{u_0}}=Y^{a_u}`$ is constant on the translate for each $`u`$. For the two representatives $`i,j`$ this gives

~~~math
                          \beta^{a_u\cdot(v_i-v_j)}=1.
~~~

The marked implication yields $`x^{a_u\cdot(h_i-h_j)}=1`$. Both $`a_u\cdot h_i`$ and $`a_u\cdot h_j`$ lie in $`[0,n)`$, and $`\mathop{\mathrm{ord}}_p(x)\ge n`$, so they are equal integers for every $`u`$. The normalized patterns coincide, contradicting their choice. There are at most $`M`$ representatives per box. Multiplying by the number of boxes, choices of minimum, and templates proves the counting assertion, enlarging $`B`$ since $`w\ge2`$.

## From doubling to a positive fraction of positions

By Green and Ruzsa's Theorem 1.1 in $`\mathbb Z`$, any $`w`$-site set of doubling at most $`K`$ is contained in a proper generalized arithmetic progression of rank at most $`R(K)`$ and volume at most $`C(K)w`$. The finite subgroup in the coset progression is trivial. For each possible rank there are at most $`(1+\lceil C(K)w\rceil)^{R(K)}`$ choices of box sides, and at most $`3^{\lfloor C(K)w\rfloor}`$ signed subsets of the box. Their integer coordinate vectors therefore give a catalogue satisfying the counting assertion. At each weight the number of translation classes of minimal signable supports of doubling at most $`K`$ is bounded by $`B^{w-1}`$ for some $`B=B(K)\ge1`$. [Green and Ruzsa, *Freiman's theorem in an arbitrary abelian group*, Theorem 1.1](https://arxiv.org/pdf/math/0505198#page=1)

Give $`I`$ total site weight $`W`$. For one translation class, charge each placement in $`I`$ to its least site. Each site is charged at most once, so the sum of the minimum weights of these placements is at most $`W`$. Select sites independently with probability $`\theta=1/(3B)`$. From each fully selected minimal support in the counted family mark a site of minimum weight for removal. Removing all marked sites leaves no such support. There are no singleton signed zeros. The expected retained weight is at least

~~~math
          W\left(\theta-\sum_{w\ge2}B^{w-1}\theta^w\right)
               =\frac{W}{6B}.
~~~

Some choice thus retains this much, proving the theorem with $`c_K=1/(6B)`$. If all minimal supports on the input have doubling at most $`K`$, the retained set is dissociated, meaning that all its binary subset sums are distinct. Indeed, two equal sums yield a nonempty signable support, which contains a minimal one. This proves the growth assertion. Finally the complement of the union of any maximal disjoint family of high-doubling minimal supports has only low-doubling minimal supports. On this complement selection produces a dissociated set of size at least $`c_K`$ times its cardinality. Its binary sums belong to the original support of size $`Y_n(x)`$, proving the stated bound on the number of uncovered positions.


## A smaller family of collisions suffices

Fix $`K\ge1`$ and $`0<\eta<1`$. Form the hypergraph on the original $`n`$ sites whose edges are the inclusion-minimal signable supports satisfying both $`|S+S|>K|S|`$ and $`|S|\le\eta n`$. Write $`a`$ for its independence number, the largest number of sites containing no such edge. With $`s=\lceil c_K a\rceil`$, the finite bound is

~~~math
 Y_n(x)\ \ge\ \sum_{j=0}^{\min(s,\lfloor\eta n/2\rfloor)}\binom{s}{j}.
~~~

Indeed apply the theorem inside an independent set of size $`a`$. On the retained sites every signed return of size at most $`\eta n`$ would contain a minimal one of that size. Its doubling would either have been excluded by the theorem or by independence. Thus all subsets of the retained sites of size at most $`\lfloor\eta n/2\rfloor`$ have distinct sums, including between different sizes.

Consequently a uniform positive lower bound on $`a/n`$ suffices for exponential growth on any family of eligible inputs. The converse holds with a possibly different positive constant. To see it, select the lexicographically first binary representative for each endpoint. Every set of coordinates shattered by these representatives is dissociated. A collision on those coordinates would let us replace the later local pattern, wherever it occurs, by the earlier one. The shattering bound gives $`Y_n\le\sum_{j=0}^{a}\binom nj`$, since every dissociated set is independent in this hypergraph. Hence $`\ln Y_n\ge c n`$ forces $`a\ge c'n`$. This gives an equivalent question about only short, large-doubling supports, for arbitrarily small fixed $`\eta`$ and arbitrarily large fixed $`K`$. [Binary representatives and the shattering bound](../2026-12-13/how-many-dissociated-subsets-a-passing-weighted-mask-contains.md#counting-one-binary-representative-per-sum)

Suppose $`s_n=\ln Y_n=o(n)`$ on a sequence of eligible inputs with $`n\to\infty`$. For each fixed $`K`$ and $`0<\delta\le1`$, every set $`I`$ of at least $`\delta n`$ sites contains a minimal support with $`|S+S|>K|S|`$ and

~~~math
                        |S|\le (2+o_{K,\delta}(1))\,
                              \frac{s_n}{\ln(n/s_n)}.
~~~

First $`s_n/\ln n\to\infty`$ uniformly. For any fixed positive integer $`b`$, apply the selection theorem with $`K=b+1`$ to all sites. Every support of size at most $`2b`$ has doubling at most $`(2b+1)/2`$. All $`b`$-subsets of the retained positive fraction have different endpoints, giving $`s_n\ge b\ln n-O_b(1)`$. Now retain at least $`c_K\delta n`$ sites in $`I`$ by the theorem. For any fixed $`\epsilon>0`$ choose $`k=\lceil(1+\epsilon)s_n/\ln(n/s_n)\rceil`$. Then $`k\to\infty`$ and $`k=o(n)`$. The bound $`\binom{m}{k}\ge(m/k)^k`$ at $`m=\lceil c_K\delta n\rceil`$ gives $`\binom{m}{k}>Y_n`$ eventually, since $`\ln(m/k)/\ln(n/s_n)\to1`$. Two $`k`$-subsets therefore have equal endpoints. Their symmetric difference contains a minimal signable support of size at most $`2k`$, necessarily of high doubling on the retained sites. Letting $`\epsilon`$ decrease proves the bound uniformly over $`I`$.

For any fixed $`\epsilon,\delta>0`$, take a maximal disjoint collection of these high-doubling supports with size at most $`(2+\epsilon)s_n/\ln(n/s_n)`$. The uncovered set has size below $`\delta n`$ for sufficiently large $`n`$, since another such support would otherwise fit there. Thus vanishing growth requires short high-doubling collisions dispersed across the original word.


## Quantifiers for the prime-density problem

For example fix $`K=10`$ and $`\eta=1/100`$ in the preceding hypergraph. The positive Mahler-measure gap is equivalent to the following assertion about finite cyclic groups. Here $`\log_2`$ is the base-two logarithm throughout the order cutoff.

> There exist $`u>0`$ and a set of primes of natural density one such that for every sufficiently large prime $`p`$ in that set and every $`x\in\mathbb F_p^\times`$ of order at least $`(\log_2 p)\log_2\log_2\log_2 p`$, the hypergraph has an independent set of at least $`u\lceil\log_2p\rceil`$ sites.

Indeed the set of subset sums through degree $`\lfloor\log_2p\rfloor`$ is exactly the support on our $`n`$ positions for odd primes. The supports increase with the degree. In the notation of Breuillard and Varjú, a $`\delta`$-bad prime therefore has an eligible multiplier with $`Y_n\le p^\delta`$. Assuming the gap, Theorem 4(c) with exponent $`1/2`$ gives some $`\delta>0`$ for which the number of such primes through $`X`$ is $`O(X^{1/2})`$. The shattering bound gives the asserted positive independent fraction on the other primes.

Conversely the finite binomial bound gives $`Y_n\ge e^{c n}`$ for a fixed $`c>0`$ on the stated density-one set. Choose $`0<\delta<\min(1,c/\ln2)`$. The $`\delta`$-bad primes then have density zero. For every fixed $`\epsilon>0`$, a sufficiently large $`(\delta,\epsilon)`$-very bad prime in Theorem 4(b) is $`\delta`$-bad: its order cutoff is larger, its permitted widths include $`\lfloor\log_2p\rfloor`$, and the allowed digits include the ordinary binary words. This gives Theorem 4(b) for the same $`\delta`$ at every $`\epsilon`$, proving the converse. Existence of the independent set in the displayed assertion remains open. [Published finite-field equivalence, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)
