# One stride separating small progressions in the original prime cycle

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have order at least $`n`$. Fix integers $`k\ge2`$ and $`r\ge1`$. A box of rank at most $`r`$ and volume at most $`V`$ means a set of residues

~~~math
 P=w_0+\left\{\sum_{i=1}^{b}a_i w_i:0\le a_i\lt L_i,\ a_i\in\mathbb Z\right\},
 \qquad b\le r,\quad L_i\ge2,\quad \prod_{i=1}^bL_i\le V .
~~~

Here all side lengths are integers. The steps and translation are arbitrary and the box may have repeated representations. Singletons satisfy all injectivity assertions below. One may assume $`V\ge2^r`$ by replacing the rank bound with $`\min(r,\lfloor\log_2 V\rfloor)`$ after discarding trivial sides.

**Theorem.** Put $`J=(k-1)(1+\binom r2)`$. For an absolute $`C`$ and any exponent budget $`N\le n`$ satisfying

~~~math
                   N\ge C k^{4/3}r^3[\ln(2V)+r\ln(2kr)],                \tag{1}
~~~

there is one stride $`t`$, equal to one or a power of one of $`2,3,5`$, with $`Jt\le N`$. For **every** such box $`P`$ one can then select $`0\le e_1<\cdots<e_k\le J`$ so that different input tuples always give different weighted sums,

~~~math
             \left|x^{t e_1}P+\cdots+x^{t e_k}P\right|=|P|^k.             \tag{2}
~~~

The stride is selected before seeing the box. The exponents may depend on it. For fixed $`k,r`$, exponent span $`O_{k,r}(\ln(2V))`$ suffices, and the example at the end requires this order of growth. A variant below gives a prime stride or stride one. Both assertions hold at every eligible prime.

## Failure for a box supplies a small polynomial

Put $`D=rJ`$ and $`L=\ln(r!k^r V)`$. At a proposed multiplier $`u\in\mathbb F_p^\times`$, suppose that every choice of $`k`$ exponents through $`J`$ fails to give (2), with $`u^{e_i}`$ as weights. We prove that

~~~math
       Q(u)=0\pmod p,\qquad \deg Q\le D,\qquad \ln\|Q\|_1\le L         \tag{3}
~~~

for an integer polynomial $`Q`$ whose reduction modulo $`p`$ is nonzero. Here $`\|Q\|_1`$ is its coefficient one-norm.

Assign a single integer coordinate label $`z_y`$ to every distinct residue $`y\in P`$. For each candidate exponent set $`E=\{e_1<\cdots<e_k\}`$ choose two different colliding residue tuples. Write $`d_{Ei}`$ for the difference of their coordinate labels in slot $`i`$. With $`w=(w_1,\ldots,w_b)^{\mathsf T}`$ the row

~~~math
                   A_E(T)=\sum_i T^{e_i}d_{Ei}
~~~

satisfies $`A_E(u)w=0`$. For each $`E`$ at least one row $`d_E=d_{Ei}`$ has $`d_E w\ne0`$ at the marked point, since the residue tuples differ. Translations cancel in all these equalities. Stack the polynomial rows $`A_E`$ in a matrix $`A(T)`$.

Suppose its rank $`s`$ over $`\mathbb F_p(T)`$ did not drop at $`u`$. Appending any row $`d_E`$ raises the specialized rank, since it is nonzero on the specialized kernel vector $`w`$. It therefore also raises the generic rank, by a nonzero minor. The generic kernel then has a vector $`v`$ on which every $`d_E`$ is nonzero, since a vector space over the infinite field $`\mathbb F_p(T)`$ is not a finite union of proper linear subspaces.

The $`\mathbb F_p`$-span of the entries of $`v`$ has dimension at most $`r`$. Its nonzero elements take at most $`r`$ orders of vanishing at $`T=0`$, since elements of distinct orders are linearly independent over the constants. Write $`W`$ for this finite set of integers. There are at most $`\binom r2`$ distinct positive differences in $`W-W`$. Starting at zero and proceeding upward, select an integer and block it and all its translates by the positive differences. The $`k`$th selection occurs by $`(k-1)(1+\binom r2)=J`$. For this selected $`E`$ the sets $`e_i+W`$ are disjoint. Thus $`A_E(T)v`$ has a unique lowest term among the nonzero summands, and at least one is nonzero by the choice of $`v`$. This contradicts $`A(T)v=0`$.

The rank must drop. Take any $`s\times s`$ minor nonzero over $`\mathbb F_p(T)`$ and its determinant on the original integer rows as $`Q`$. Every entry has degree at most $`J`$, so $`\deg Q\le sJ\le D`$. Each entry in column $`i`$ has coefficient norm at most $`k(L_i-1)`$. The determinant expansion bounds its norm by $`s!k^s`$ times the product of the selected side lengths, at most $`r!k^rV`$. Its evaluation at $`u`$ vanishes, proving (3).

## The marked algebraic number and its power fields

Consider **all** polynomials in (3) at once, allowing the root to vary. If none vanishes at $`x`$, take $`t=1`$. Otherwise choose one $`Q_1`$ vanishing there. Our budgets ensure $`\ln p>L`$. Its content is prime to $`p`$, so some primitive irreducible factor $`F\in\mathbb Z[T]`$ satisfies $`F(x)=0\pmod p`$. Write $`\alpha`$ for a complex root, $`d=\deg F\le D`$, and $`H=\ln M(\alpha)`$ for its log Mahler measure, including the leading coefficient of its primitive minimal polynomial. Multiplicativity of the measure and Jensen's inequality give $`H\le\ln\|Q_1\|_1\le L`$. The factor $`T`$ is excluded by $`x\ne0`$.

If $`F=\Phi_m`$ up to sign, then $`x^m=1`$ and $`\varphi(m)=d`$. Ordering the distinct prime divisors increasingly gives $`m/\varphi(m)\le1+\omega(m)\le1+\log_2 m`$, since the $`i`$th prime divisor is at least $`i+1`$. This implies $`m\ll D\ln(2D)`$ by monotonicity of $`m/(1+\log_2 m)`$ at large $`m`$. Our hypothesis gives $`n>C_0D\ln(2D)`$ for a sufficiently large absolute $`C_0`$, contrary to the order of $`x`$. Thus $`\alpha`$ is nontorsion and Voutier's estimate gives $`H\gg 1/\ln^3(2D)`$. Nonunits have $`H\ge\ln 2`$. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

For positive integers $`l`$ put $`e_l=[\mathbb Q(\alpha):\mathbb Q(\alpha^l)]`$. For every finite set $`U`$ of pairwise coprime indices,

~~~math
                             \prod_{l\in U}e_l\le d .                   \tag{4}
~~~

Indeed in a normal closure set $`G_m=\{\sigma:\sigma(\alpha^m)=\alpha^m\}`$, whose index over $`G_1`$ is $`[\mathbb Q(\alpha):\mathbb Q(\alpha^m)]`$. For $`(a,b)=1`$ we have $`G_a\cap G_b=G_1`$ by Bézout's identity, and $`G_aG_b\subset G_{ab}`$ since both groups fix $`\alpha^{ab}`$. Counting the product set and iterating proves (4).

## Three prime-power sequences suffice

Use $`b`$ fixed distinct primes, with $`b=3`$ and the primes $`2,3,5`$ for (1). For each such prime $`q`$ let $`t_q`$ be its first power strictly exceeding $`C_b L D^{1/b}`$, where $`C_b`$ will be chosen below. The $`t_q`$ are coprime in pairs. Suppose a polynomial as in (3) exists at every stride $`1,q,q^2,\ldots,t_q`$ for each chosen prime. We prove inductively that each $`\alpha^{q^j}`$ so reached has log Mahler measure at most $`L`$.

The induction starts with $`F`$. Let $`F_j`$ be the primitive minimal polynomial of $`\alpha^{q^j}`$. It has degree at most $`D`$ and vanishes at $`x^{q^j}`$ modulo $`p`$. Indeed the substitution $`\alpha\mapsto x`$ defines a homomorphism $`\mathbb Z[\alpha]\to\mathbb F_p`$ by Gauss's lemma, even for nonmonic $`F`$. If $`Q`$ is a witness at the next stride, then $`F_j(T)`$ and $`Q(T^q)`$ have this common reduction root. A nonzero resultant would have log absolute value at most

~~~math
            (\deg F_j)L+qD\ln M(\alpha^{q^j})\le(q+1)DL .
~~~

This follows by multiplying the estimates at the conjugates and including the leading coefficient of $`F_j`$. As soon as $`(q+1)DL<\ln p`$, the integer resultant divisible by $`p`$ must vanish. Then $`Q(\alpha^{q^{j+1}})=0`$, proving the next measure bound. Only the cost of multiplying the exponent by $`q`$ enters, regardless of the number of preceding steps.

Write $`e_m=[\mathbb Q(\alpha):\mathbb Q(\alpha^m)]`$. Since absolute logarithmic height multiplies by $`m`$ under powering, $`\ln M(\alpha^m)=mH/e_m`$. If all final steps had measure at most $`L`$, we would have $`e_{t_q}\ge t_q H/L>C_bD^{1/b}H`$ for every $`q`$. Put $`T=\prod_qt_q`$, $`K=\mathbb Q(\alpha)`$ and $`E=\mathbb Q(\alpha^T)`$. The stabilizer proof of (4) gives $`e_T\ge\prod_q e_{t_q}`$. In particular

~~~math
                   [E:\mathbb Q]=d/e_T < (C_b H)^{-b}.
~~~

The relative norm $`\beta=N_{K/E}(\alpha)`$ satisfies $`\beta^T=(\alpha^T)^{e_T}`$ and is nontorsion. Its absolute logarithmic height is $`e_T`$ times that of $`\alpha`$, while its degree is at most $`[E:\mathbb Q]`$. Thus $`\ln M(\beta)\le H`$. Voutier's bound implies $`\ln M(\beta)\ge c_b(\deg\beta)^{-1/b}`$ with $`c_b>0`$ for each fixed $`b`$, since $`v^{1/b}/\ln^3(2v)`$ has a positive infimum for $`v\ge1`$. The degree estimate now gives $`H>c_b C_b H`$, a contradiction for $`C_b>1/c_b`$.

At least one stride in this prescribed list has **no** polynomial witness (3), so it works for every box. For $`2,3,5`$, the list ends at exponents $`t_q\ll LD^{1/3}`$. An available width $`N\gg DL+JLD^{1/3}`$ therefore suffices, provided it also excludes a cyclotomic marked factor. Here $`D\ll kr^3`$, $`J\ll kr^2`$, $`L\ll\ln(2V)+r\ln(2kr)`$ and $`L\gg\ln(2D)`$. Together with $`\ln p>(n-1)\ln 2`$, these bounds verify all requirements under (1). If the stride must be a power of two, the case $`b=1`$ gives the same conclusion under $`N\gg DL+JDL`$. For fixed $`k,r`$ both versions have exponent span $`O_{k,r}(\ln(2V))`$.

## An alternative with a single prime as stride

Write $`u=L/H\ge1`$ and choose $`X=C_1 u\ln(2D)`$ for an absolute $`C_1`$. Some prime $`t\in[X,2X]`$ satisfies $`e_t<t/u`$. Otherwise (4) and the lower bound $`\gg X/\ln(2X)`$ on the number of primes in this interval imply

~~~math
          \ln D\ge\sum_{X\le l\le2X,\ l\ {\rm prime}}\ln e_l
               \gg \frac{X\ln(C_1\ln(2D))}{\ln(2X)}>\ln D .
~~~

For the final inequality, $`u/\ln(2C_1 u\ln(2D))`$ is increasing on $`u\ge1`$ for large $`C_1`$. Substituting $`u=1`$ gives the claimed strict bound by increasing $`C_1`$, uniformly for $`D\ge1`$. The prime count follows directly from the prime number theorem, with $`C_1`$ absorbing its fixed initial range. [Prime number theorem](https://dlmf.nist.gov/27.12)

Absolute logarithmic height multiplies by $`t`$ on the $`t`$th power. Since log Mahler measure equals degree times height, this prime has

~~~math
          \ln M(\alpha^t)=\frac{tH}{e_t}>L,\qquad
          tH\ll L\ln(2D),\qquad t\ll L\ln^4(2D).                       \tag{5}
~~~

If any $`Q`$ in (3) vanished at $`x^t`$, then $`\mathrm{Res}(F(T),Q(T^t))`$ would be divisible by $`p`$, since these two polynomials have the common finite root $`x`$ on reduction. A nonzero value has log absolute size at most $`dL+tD H`$ by evaluating at all conjugates of $`\alpha`$ and including the leading coefficient of $`F`$ to the degree of $`Q(T^t)`$. Our budget gives $`dL+tDH<\ln p`$, forcing zero resultant. Then $`Q(\alpha^t)=0`$, and its primitive minimal polynomial has log measure at most $`\ln\|Q\|_1\le L`$. This contradicts (5). The selected $`t`$ excludes all the polynomial witnesses simultaneously, which proves injectivity for every box.

## Checking the width budget

With a sufficiently large absolute constant it suffices to have

~~~math
         N\ge C_2\big[D L\ln(2D)+J L\ln^4(2D)\big],\qquad N\le n.      \tag{6}
~~~

The first term gives the strict resultant bound, since $`\ln p>(n-1)\ln2`$, as well as the conductor exclusion and $`L<\ln p`$. The second ensures $`Jt\le N`$ in both stride alternatives. We have $`D\ll k r^3`$, $`J\ll k r^2`$, $`\ln(2D)\ll\ln(2kr)`$, and $`L\ll\ln(2kr)\ln(2V)`$ because $`V\ge2^r`$. Thus the right side of (6) is at most an absolute constant times

~~~math
         [kr^3\ln^2(2kr)+kr^2\ln^5(2kr)]\ln(2V)
                   \ll k^2r^3\ln^2(2kr)\ln(2V),
~~~

using $`\ln^3(2kr)\ll kr`$. This proves the alternative with a prime or stride one. For fixed $`k`$ it reads $`N\ge C_k r^3\ln^2(2r)\ln(2V)`$.

## Consequences at the original binary width

Let $`A=S_n(x)=\{\sum_{i<n}\epsilon_i x^i:\epsilon_i\in\{0,1\}\}`$, using nonnegative positions. Set $`Y=|A|`$ and $`g=(\ln Y)/n`$. Fix $`\eta>0`$ and $`a>0`$. If $`|A\cap P|\ge Y^\eta`$ for a box of volume $`V\le Y^a`$, then

~~~math
             r\gg_{\eta,a}g^{-1/3}.                       \tag{7}
~~~

The earlier all-prime bound at power-size coverage gave $`r\ln(2r)\gg_{\eta,a}\ln(1/g)`$. A stronger estimate for a fixed positive fraction of all endpoints uses a different coverage hypothesis. [Earlier power-size bound](when-many-ordinary-endpoints-lie-in-one-progression-or-projective-chart.md) · [Fixed-fraction estimate](rank-and-volume-of-progressions-containing-dense-sets-of-binary-sums.md)

Choose a fixed $`k`$ with $`k\eta>2\lceil\log_2(k+1)\rceil`$. If the stride theorem applies, restricting (2) to $`A\cap P`$ yields at least $`Y^{k\eta}`$ distinct sums. Every shifted sum is a word of width at most $`2n`$ with digits between $`0`$ and $`k`$. Splitting each coefficient into $`\lceil\log_2(k+1)\rceil`$ binary digits gives that many binary words, each with at most $`Y^2`$ values after cutting into its first and last $`n`$ positions. This contradicts the choice of $`k`$. Hence (1) must fail at $`N=n`$. If $`r>g^{-1/3}`$ the conclusion (7) already follows. Otherwise $`r\ln(2kr)\ll_k ng`$ uniformly for large $`n`$, by the unconditional bound $`g\gg(\ln\ln n/\ln n)^3`$ at this width. Also $`\ln(2V)\ll_a ng`$. Substituting in the failed budget yields (7). In particular every fixed-rank capture at these volumes gives a positive rate at every eligible prime. [Binary digit bound for shifted endpoints](when-many-ordinary-endpoints-lie-in-one-progression-or-projective-chart.md#two-estimates-for-shifted-endpoints) · [All-prime dissociation bound](../../research/lehmer-mahler-measure/three-fixed-block-constructions-for-every-prime-cycle.md#an-unconditional-product-at-logarithmic-width)

This also applies with the exact published bad-prime quantifiers. Write $`u=\log_2 p`$. For odd $`p`$, a binary polynomial of degree at most $`\lfloor u\rfloor`$ has $`n=\lfloor u\rfloor+1`$ positions. The shorter supports are nested, so their simultaneous upper bound is exactly $`Y\le p^\delta`$. The required order in the definition of a $`\delta`$-bad prime is at least $`u\log_2\!\log_2 u`$, which exceeds $`n`$ for large $`p`$. Theorem 4(c) asks that for every $`\varepsilon>0`$ there exist $`\delta>0`$ such that the number of $`\delta`$-bad primes up to $`X`$ is $`O_\varepsilon(X^\varepsilon)`$. Since $`g\le\delta\ln2`$ at any witness, (7) excludes rank below $`c_{\eta,a}\delta^{-1/3}`$ for a box capturing $`Y^\eta`$ endpoints at volume at most $`Y^a`$. Thus the outstanding prime count concerns witnesses escaping all such boxes. [Breuillard and Varjú, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

For a second application let $`0<\theta\le1`$. Suppose that for each tuple of $`k`$ shifts in $`[0,\theta n]`$ the sum of the corresponding dilates of one set $`B\subset\mathbb F_p`$ lies in a translate of $`A`$. Applying the theorem at $`N=\theta n`$ gives, for every box within that budget,

~~~math
                              |B\cap P|\le Y^{1/k}.                      \tag{8}
~~~

Indeed the distinct outputs from the tuples in $`(B\cap P)^k`$ all lie in that same translate for the selected shifts. The hypothesis is only used for tuples with different shifts. [The common-set reduction](one-symmetric-set-at-every-short-power-shift-of-ordinary-subset-sums.md)

Finally take $`x=2`$ modulo any odd prime $`p`$. Its order is at least $`n`$ since $`2^j-1<p`$ for $`1\le j<n`$. Take the rank-one box $`P=\{0,\ldots,V-1\}`$ with integer $`2\le V\le p`$. Suppose a choice of positions $`0\le s_1<\cdots<s_k`$ gives an injective map with weights $`2^{s_i}`$. If $`2^{s_{i+1}-s_i}\le V-1`$, a digit of this size at position $`s_i`$ and a digit one at $`s_{i+1}`$ give identical outputs from different tuples. Every neighboring gap therefore has size at least $`\lceil\log_2V\rceil`$. The total span must be at least $`(k-1)\lceil\log_2 V\rceil`$, already for this one box.
