# The exact cost of nonnegative entries in a short Hankel matrix

## Three finite rank problems

Let $C\ge100$ be a fixed real number. Take an $n$-bit prime $p$, $`y\in\mathbb F_p^\times`$ of order at least $m$ and write

```math
       b=\ln n,\qquad m=\lfloor (Cb+\sqrt b)/2\rfloor,\qquad W=2m-1 .
```

For an integer word $w$ of length $W$ and $`\sum_j|w_j|\le n`$ form the $m$-by-$`m`$ matrix $`(w_{i+j})_{0\le i,j<m}`$. Require that its row span modulo $p$ contain $(1,y,\ldots,y^{m-1})$. Minimize its modular rank over all the inputs, using three different conditions on the word.

* In the signed problem allow all signs.
* In the nonnegative problem require $`w_j\ge0`$.
* In the third problem require $`\max_j w_j\le 2\min_j w_j`$ with $`\min_j w_j>0`$.

These are the short matrices that arise on grouping the [equally spaced positions](the-exact-hankel-rank-limit-with-a-single-budget-of-marks.md#a-finite-degree-bound-with-an-arbitrarily-slow-cutoff) by their residues. We first keep the short length fixed by $C$. We return to the original minimum, which permits choosing the spacing, below.

Throughout, $P$ ranges over minimal polynomials of nontorsion algebraic units, $d=\deg P$, $H=\ln M(P)>0$. Write $`\rho_i=\ln|\alpha_i|`$ for the log radii of the roots of $P$ and $\rho^+=\max(0,\rho)$. When there are positive real roots put

```math
 \begin{aligned}
     g(t)&=\min_{i:\alpha_i>0}\{\rho_i^+-t\rho_i\},\qquad 0\le t\le1,
     \\ c_i&=\max_{0\le t\le1}\{t\rho_i+g(t)\},\qquad
     H_+(P)=\sum_i c_i .
 \end{aligned}                                                       \tag{1}
```

Without a positive real root put $`H_+(P)=+\infty`$. In particular $`H_+\ge H`$. Define

```math
 D(C)=\min_{CH\lt d}d,\qquad
 D_+(C)=\min_{CH_+(P)\lt d}d
```

with an empty minimum equal to infinity. The extra $\sqrt b$ positions make the inequalities strict even at a transition value of $C$.

**Theorem.** For all sufficiently large $n$ the three minimum ranks in order are exactly

```math
          \boxed{\displaystyle
          D(C),\qquad \min\{D_+(C),D(C)+1\},\qquad D(C)+1 .}          \tag{2}
```

The same values hold with order greater than $p^{1/3}$. Each upper bound uses the same word at a positive fraction of the primes. Formula (2) also holds with $W=Cb+o(b)$ and $W-Cb\to+\infty$ and a rectangular matrix of dimensions $u,v$ differing by at most two with $u+v=W+1$. Use the first $v$ powers in the span condition and order at least $\max(u,v)$.

At a reciprocal polynomial having a positive root, let $a$ be the smallest absolute log radius of a positive real root. Then $g(t)=a\min(t,1-t)$ and

```math
      H_+(P)=H+\tfrac12\sum_i(a-|\rho_i|)_+ .                        \tag{3}
```

For a Salem polynomial this is $dH/2$. Thus to supply the nonnegative word with no extra rank, a Salem polynomial must satisfy $`CH<2`$, even when the signed test only requires $`CH<d`$. This gives an obstruction from the middle of the word, where nonnegativity constrains the neutral conjugates.

## A recurrence on every window

We give the lower bound in a form that will also apply when $W/b$ varies in a compact subinterval of $(0,\infty)$. Suppose the modular rank is a bounded positive integer $k$ and $u,v$ both tend to infinity. The rational rank is also $k$, since the absolute values of all minors of size $k+1$ are at most $`n^{k+1}<p`$ for large $n$ by the budget. Put $N=W-1$. For $0\le s\le N$ let $`I_s`$ be the kernel over $\mathbb Q$ of the matrix with $s+1$ columns and $N-s+1$ rows of the same word. Regard vectors as polynomials of degree at most $s$. Write $`a_s=s+1-\dim I_s`$.

Transposition gives $`a_s=a_{N-s}`$. Also $`I_s+T I_s\subseteq I_{s+1}`$. Once $`I_s\ne0`$ this makes $`a_{s+1}\le a_s`$, since the span increases by at least one by the top degree. If $j$ is the first index with $`I_j\ne0`$, then $j\le k$ for large $W$. Indeed $j\le v-1$ and if $j>k$, the value $`a_{j-1}=j`$ would recur at $N-j+1$ after a drop to $k$ at the middle. Here one may use the smaller of $u-1,v-1$ for the middle index. Thus $`a_s=j`$ for $j-1\le s\le N-j+1$ by symmetry and monotonicity, so $j=k$. In particular $`I_k`$ is a line with primitive integer generator $Q$ of degree at most $k$. At $s=u-1,v-1$ the whole kernel consists of the first $s-k+1$ shifts of $Q$ and their linear combinations. The shifts are a basis of the integral kernel by Gauss's lemma. The polynomial $Q$ itself vanishes at $y$ modulo $p$ by the required geometric vector.

The product of the nonzero singular values of the matrix is at least the product of the covolumes of its two primitive kernel lattices. Indeed complementary primitive lattices have equal covolume, and the maximal minors form an integral multiple of the outer product of the primitive exterior vectors, as in the [rectangular argument](the-exact-hankel-rank-limit-with-a-single-budget-of-marks.md#a-finite-degree-bound-with-an-arbitrarily-slow-cutoff). For each new shift of $Q$, its orthogonal residual against the previous ones is $Q$ times a monic real polynomial. Its norm is at least $M(Q)$ by Jensen and Parseval. The Frobenius norm is at most $n\sqrt u$. Hence

```math
          (W+1-2k)\ln M(Q)\le k\big(b+\tfrac12\ln(u/k)\big).          \tag{4}
```

In particular for bounded $k$ there are finitely many $Q$, since all their coefficients are bounded by $2^k M(Q)$. If $k b/W$ is bounded away from $\ln2$ on the lower side, then $`M(Q)<2`$. The leading and lowest nonzero coefficients are units. Choose an irreducible factor $P$ of $Q$ vanishing at $y$. This is a unit polynomial, and it cannot be cyclotomic eventually, since the list is finite and the order tends to infinity.

## The extra cost of nonnegativity

For a polynomial $`R=\sum_j R_j T^j`$ of formal length $l+1$, filtering a word means forming $`\sum_{j=0}^l R_j w_{i+j}`$ at each index where the full window fits, including any zero end coefficients. Filter by $Q/P$ of formal length $k-d+1$. This leaves a nonzero integer word of length $W-k+d$ satisfying the recurrence $P$ everywhere. Otherwise the filter itself would give a kernel at index $`k-d<k`$. The filtered entries have absolute value $`O_C(n)`$ since $Q$ belongs to a finite list. Here and below the constants may depend on the fixed bound on the ranks and on the compact interval for $W/b$.

For a nonzero integer solution of $P$ of length $J\ge d$ write its entries as

```math
                v_j=\sum_i A_i\alpha_i^j,\qquad 0\le j\lt J .
```

This representation follows by inverting the first Vandermonde matrix and using the recurrence. The $`A_i`$ are all nonzero by Galois transitivity and the solution being nonzero. They are conjugate with bounded common denominator depending on $P$, again by the inverse matrix, so $`\prod_i|A_i|\gg_P1`$. Inverting at the two ends gives $`|A_i|\ll_P n\exp(-J\rho_i^+)`$ for entries bounded by a constant times $n$. Consequently the original word satisfies

```math
                            WH\le db+O_C(1).                         \tag{5}
```

If $k=d$, then $Q=\pm P$ and this argument applies to the word itself. Suppose it is nonnegative. There exists a fixed polynomial $U$ with nonnegative real coefficients and positive constant term annihilating all the roots of $P$ other than the positive real ones. For a negative real root one linear factor works. For a nonreal root $\alpha$, there is a nonnegative combination of finitely many powers equal to zero with positive weight at one. Indeed in the rational-angle case use a full turn of the directions with radii divided out. In the irrational-angle case choose two directions so that their positive cone contains the negative real ray in its interior, using the density of the rotations. Multiply the resulting polynomials over the roots to get $U$.

Filtering by $U$ keeps only the positive real modes, and controls the original nonnegative entries from above up to a fixed factor by its constant term. If there are no such modes, the word vanishes on all but a bounded terminal segment, impossible by the recurrence. Otherwise the endpoint estimates on $`A_i`$ give

```math
                     0\le w_j\ll_P n\exp(-Wg(j/W))
```

up to that terminal segment. For each $t\in[0,1]$, take $d$ consecutive controlled entries at distance $`O_P(1)`$ from $tW$, moving inward at either end. Inverting the Vandermonde matrix there gives

```math
                  |A_i|\ll_P n\exp(-W(t\rho_i+g(t))) .
```

Here $g$ is Lipschitz. Maximize separately for each $i$ and use the product lower bound. Thus

```math
           k=d,\quad w_j\ge0\qquad\Longrightarrow\qquad
                       WH_+(P)\le db+O_C(1).                        \tag{6}
```

In the third problem one can replace $n$ in the entry and amplitude estimates by $`\max_j w_j`$. Since $g(1/2)>0$ for a nontorsion irreducible polynomial, the middle entry would be smaller than half this maximum. Thus $k\ge d+1$ in that problem.

## Producing the words

For a fixed $P$ we give constructions when $db-WH\to+\infty$ or $`db-WH_+\to+\infty`$, respectively, with either surplus much larger than $\ln W$. They use only the fixed-field prime count and elementary lattice geometry.

Consider the lattice of $`\mathbb Z[\alpha_1]`$ in its real embedding space, using real and imaginary parts at one embedding of each complex pair. Given positive target sizes $`R_i`$ equal at conjugate complex places with $`\prod_i R_i\to\infty`$, we can approximate any prescribed tuple in the space with errors $`o(R_i)`$ in the individual coordinates, uniformly in the target. Indeed scale by $`(\prod_i R_i)^{1/d}/R_i`$ in each coordinate. This preserves covolume, and every nonzero lattice vector after scaling has length at least one by the absolute norm. The covering radii are bounded in this fixed dimension by Minkowski's second theorem and rounding in independent bounded directions. Undoing the scaling proves the assertion.

For signed entries take

```math
             R_i=\frac{n}{10dW}\exp(-W\rho_i^+).
```

Choose a lattice element $\gamma$ approximating the tuple $`R_i`$ in the stated sense. Set $`w_j=\mathop{\mathrm{Tr}}(\gamma\alpha_1^j)`$. These integers have absolute values at most $n/(4W)$ for large $n$. To impose the third condition, add $\lfloor n/(2W)\rfloor$ to each entry, first reducing the factor $1/10$ in the choice of $`R_i`$ to $1/100$. This keeps the budget and puts the largest and smallest entries within a factor of two.

For nonnegative entries at the smaller rank, when $`H_+`$ is finite use instead

```math
             R_i=\frac{n}{10dW}\exp(-Wc_i).
```

The product tends to infinity under the corresponding surplus assumption. Target $`R_i`$ on the positive real embeddings and zero on the other embeddings. At index $j$ each scaled mode has magnitude bounded by $n e^{-Wg(j/W)}/(10dW)$ before the approximation errors. At least one positive real mode achieves that bound since $`c_i=\rho_i^+`$ on each positive real root. The latter identity follows from $`g(t)\le\rho_i^+-t\rho_i`$ and $g(t)\ge0$. The errors are little-oh of the same bound, so all the entries are positive with the required total budget.

In both trace constructions the leading $d$-by-$`d`$ block is the matrix of the nondegenerate pairing $`\mathop{\mathrm{Tr}}(\gamma a b')`$ in the power basis. Its determinant is a nonzero integer smaller in absolute value than $p$ for large $n$. As in the [rectangular power basis argument](the-exact-hankel-rank-limit-with-a-single-budget-of-marks.md#one-short-word-and-its-rectangular-matrices), the row span contains the required vector at every reduction $y$ of $`\alpha_1`$. For the constant addition, subtract adjacent rows to obtain the trace construction with $\gamma$ replaced by $`(\alpha_1-1)\gamma`$. This also gives the required span, and adding a constant costs at most one rank. By the [fixed-field count](the-least-number-of-residues-with-a-budget-on-each-summand.md#constructing-the-list-with-nonnegative-coefficients), a positive fraction of primes admit such a reduction with order greater than $p^{1/3}$.

## Exact ranks at fixed length

We check the bound on $k b/W$ required after (4). Use the [explicit unit](the-least-number-of-residues-with-a-budget-on-each-summand.md#extracting-a-polynomial) of degree $`d_0\le10`$ with $`H_0<\ln(6/5)`$. Let $`q=\lfloor C H_0/d_0\rfloor+1`$ and take a $`q`$th root of this unit. Its degree $e$ is at most $`qd_0`$ and its log measure is $`eH_0/(q d_0)`$, by averaging over embeddings. Thus $`D(C)\le e\le C H_0+10`$. The signed construction and the constant addition give rank at most $D(C)+1$ for all three problems. In particular $`k b/W<0.31`$ for large $n$.

Now (5) and $W-Cb\to+\infty$ imply $`CH<d`$ for the factor selected in each minimizing block, since there are only finitely many candidates. Thus $k\ge d\ge D(C)$. Equality requires $k=d$ and is excluded in the third problem. In the nonnegative problem equality requires $`CH_+<d`$ by (6). Conversely the trace construction realizes this alternative whenever $`D_+(C)=D(C)`$. This proves (2).

## The exact limit with a choice of spacing

Return to the original $n$-by-$`n`$ matrix and the $n$-bit prime, with order at least $n$. Allow marks only at multiples of some $1\le L\le n$ with at most $C\ln n$ available positions in $[0,2n-2]$. Write $`r_+(n,C)`$ for the minimum modular rank with at most $n$ nonnegative marks, $`r_s(n,C)`$ for the signed version with total absolute value at most $n$, and $`r_f(n,C)`$ for the third condition **on the available positions**. Put

```math
 \begin{aligned}
 A(P,C)&=\max(d/C,H),
 \\ J(P,C)&=(1+1/d)A(P,C),
 \\ K(P,C)&=\max(d/C,H_+(P)).
 \end{aligned}
```

For every fixed $C\ge100$ all three limits exist and satisfy

```math
 \boxed{\begin{aligned}
  \Phi_s(C)&=\lim_{n\to\infty}\frac{r_s(n,C)\ln n}{2n}
              =\min_P A(P,C),
  \\ \Phi_+(C)&=\lim_{n\to\infty}\frac{r_+(n,C)\ln n}{2n}
              =\min_P\min\{J(P,C),K(P,C)\},
  \\ \Phi_f(C)&=\lim_{n\to\infty}\frac{r_f(n,C)\ln n}{2n}
              =\min_P J(P,C).
 \end{aligned}}                                                       \tag{7}
```

In particular $`\Phi_f(C)\ge\Phi_s(C)+1/C`$. This bound is uniform in $C$. Each minimum can be restricted to $d\le C/3$ and $H\le1/3$, a finite list since the coefficients are bounded by $2^d e^{1/3}$. Indeed the explicit unit above has $`d_0\ge2`$ and $`J(P_0,C)\le(3/2)\ln(6/5)<0.28`$. The three functions decrease weakly to the same $`h=\inf_P H`$. For the last claim take a nearly minimizing unit and its $`q`$th roots with $q\to\infty$. Their log measures are at most that of the unit and their degrees tend to infinity by bounded-degree finiteness and the infinitely many distinct absolute logarithmic heights $H/(q d)$.

For the upper bounds fix $P$ and any $`0<c<C`$ with $`cH<d`$. Choose $L\sim2n/(cb)$ supported on two fixed primes larger than $10d$, using the [spacing argument (3)](the-exact-hankel-rank-limit-with-a-single-budget-of-marks.md#spacing-the-nonzero-entries). For a positive fraction of the primes $p$ the polynomial has a reduction $y$ of order greater than $p^{1/3}$ with $\gcd(L,p-1)=1$. Take $x^L=y$ in the field. The grid has length $W\sim cb$. Use the signed or constant-added construction above on the grid, setting other positions to zero. For the construction at cost $K$ require $`cH_+<d`$ instead.

Grouping by residue modulo $L$ gives $L$ blocks with entries given by the short trace word at indices $i+j$ or $i+j+1$, according to the carry. The carry only multiplies the trace element by $`\alpha_1`$. Each block therefore supplies the required geometric row at $y$, also after constant addition by the same row differences. Multiplication by $`x^{j_0}`$ supplies the appropriate part of the full geometric row in column class $`j_0`$. Each block costs at most $d$ ranks or $d+1$ with the addition. Let $c$ approach the smaller of $C$ and $d/H$ or $`d/H_+`$ as appropriate. This proves all upper bounds, including the boundaries in (7).

For the lower bounds take a minimizing input with rank $r$. The upper bounds give $`rb/(2n)<0.29`$ eventually. Each block has positive rank because the required row has no zero entries. Write $U=n/L$. Then $r\ge L$, so $U\ge b/0.58$. Choose a block of smallest rank $k\le r/L$, bounded in terms of $C$ since $2U\le Cb+2$. Its dimensions $u,v$ differ by at most one. Its word has length $W=u+v-1=2U+O(1)$ and is a consecutive portion of the grid word. Its row span contains the geometric vector at $y=x^L$ up to a nonzero scalar. Its order is at least $\lceil U\rceil$. Also

```math
             k b/W\le rb/(2n)+o(1)<0.30 .
```

Take a subsequence on which $W/b\to c\in(0,C]$, $k$ is fixed and the factor $P$ obtained after (4) is fixed. By (5), $cH\le d$. Thus the lower limit of $rb/(2n)$ along this subsequence is at least $k/c\ge A(P,C)$. If $k\ge d+1$ we get at least $J(P,C)$. This is forced under the third condition. In the nonnegative problem the only remaining case has $k=d$ and (6) gives $`cH_+\le d`$, hence the cost is at least $K(P,C)$. Applying this to a subsequence realizing each lower limit proves (7).

The lower bounds depend only on the geometric row and the signs. In particular a single matrix qualifying at several primes is subject to the same bounds. In (7) the option to add a constant is essential. For example, the cost $`H_+`$ for a Salem polynomial can greatly exceed $H$ by (3), while $J(P,C)$ remains available for every unit.
