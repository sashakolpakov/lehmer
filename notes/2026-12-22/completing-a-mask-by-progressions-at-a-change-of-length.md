# Completing a mask by progressions at a change of length

Consider any minimizing prime and multiplier $(p,x)$ at a [retained change of winning length](all-the-short-progressions-at-a-change-of-word-length.md#a-restriction-on-the-original-minimizing-multipliers). Use

~~~math
 n=n_j=2^{j^2},\qquad l=\lfloor n_{j-1}/j^{10}\rfloor,\qquad
 g=\frac{\ln W_j}{n},\qquad T=10^{-6}\frac{\ln(1/g)}g .
~~~

Here $`W_j`$ is the minimum ordinary binary count. Take $j$ sufficiently large and $g$ sufficiently small. Let $`F_B(I)`$ be the largest number of assignments of digits from $0$ through $B-1$ on $I$ giving the same sum of the powers of $x$ modulo $p$.

We give two ways to add entire progressions to a mask. One counts the offsets that could spoil the bound on even one subset. The other bounds the loss from keeping all the sampled rows, including unfavorable offsets. The latter reaches random masks of size proportional to $ng$ on a family of changes sufficient for testing convergence.

## Random rows at the scale of the log count

Let $H$ be the log measure of the lift in the [short progression proof](all-the-short-progressions-at-a-change-of-word-length.md#raising-the-projection-threshold-while-keeping-the-sharp-measure-bound), so $0\lt H\le g$. For testing convergence one may keep only changes with $H\ge g/2$, as proved below. Take any power of two $q$ with $n^\epsilon\le q\le n$, where $\epsilon>0$ is fixed, and put $L=n/q$. The rows are

~~~math
         R_a=a+q[0,L),\qquad 0\le a\lt q ,
~~~

using integer intervals. Choose $s$ rows uniformly without replacement and let $I$ be their union. For every $2\le v\le T$ there is an integer $D$ satisfying

~~~math
                 \frac{qH}{4v}\le D\le\frac{qH}{2v}.                 \tag{1}
~~~

There is a random subset $Z\subseteq I$ with

~~~math
 \begin{aligned}
 \mathbb E |Z|
 &\le 2L\left[s-D\left(1-(1-1/D)^s\right)\right]
       \le 2L\mu,\qquad \mu=\binom{s}{2}/D,
 \\ \Pr\{|Z|>2L((\mathrm e-1)\mu+w)\}&\le e^{-w}\qquad(w\ge0).
 \end{aligned}                                                        \tag{2}
~~~

Simultaneously for **every** $J\subseteq I$ and integer $B\ge2$,

~~~math
  \boxed{\displaystyle
       \ln F_B(J)\le |J\cap Z|\ln B+
                         400 B^2 v e^{-2v}|J\setminus Z| .}           \tag{3}
~~~

On $J$ disjoint from $Z$ all sums are distinct if $`B\sqrt{|J|}\le e^v`$. No deletion is required to apply (3) to the entire sample. It bounds the loss in log support from $`|J|\ln B`$ and also the loss in entropy for uniform independent digits, even for minus the log of the largest probability.

For example, when $H\ge g/2$,

~~~math
           \frac{\mathbb E\ln F_2(I)}{sL}
             \ll \frac{vs}{qg}+v e^{-2v}.                            \tag{4}
~~~

As $g\to0$, every $s=o(qg)$ therefore gives $`\ln F_2(I)=o(sL)`$ in probability by choosing $v\to\infty$ slowly. For every fixed $\eta>0$, choosing $v$ large in terms of $\eta$ and then $`c_\eta>0`$ sufficiently small gives $`\ln F_2(I)\le\eta sL`$ with failure probability at most $`\exp(-c'_\eta s)`$ for $`1\le s\le c_\eta qg`$, by (2). The case $q=n$ samples individual positions uniformly. The theorem also applies to long rows, where the decisions on the positions of a row are perfectly correlated.

There is an adaptive version. The $q$ offsets are partitioned into groups of size $D$. At each step one may choose **any** group with an unused offset using all earlier choices, then sample uniformly from the unused offsets there. This includes the uniform rule by choosing a group in proportion to its unused size.

## The two projection estimates

Write $\alpha$ for the lift and $d$ for its degree. The [degree argument (3)](all-the-short-progressions-at-a-change-of-word-length.md#why-all-steps-work) and the [degree lower bound](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime) give

~~~math
     \deg(\alpha^h)>l\quad(h\ge1),\qquad d\le n,\qquad
             H\gg(\ln\ln n/\ln n)^3 .
~~~

Use $`F_B^\alpha`$ for the fiber count at $\alpha$ over characteristic zero. For all $J\subseteq[0,n)$ we have

~~~math
            F_B(J)\le F_B^\alpha(J)
                   \exp(200 |J| B^2 T e^{-2T}).                       \tag{5}
~~~

Indeed project the differences of the words in a residue fiber off the final lattice of the cited proof. Their norms are at most $`B\sqrt{|J|}`$. They generate a lattice of rank at most $`|J|`$ whose positive rank-$`r`$ sublattices have determinant strictly greater than $e^{Tr}$. The [Gaussian count (4)](../2026-12-19/bounded-expansion-or-exponential-growth-at-the-original-bit-length.md#how-many-remainders-can-one-residue-contain) gives the exponential factor in (5). Words with the same projection agree at $\alpha$ because the discarded space consists of multiples of a polynomial vanishing there. There is only one projection if $`B\sqrt{|J|}\le e^T`$.

For positions $A$ let $`\Lambda_A`$ be the integer lattice of relations at $\alpha$ and put

~~~math
       C_b(A)=\min_{M\subseteq\Lambda_A}
             \{\ln\det M+b(|A|-\mathrm{rank}\,M)\}.
~~~

We use the [lattice comparisons](../2026-12-19/sampling-powers-by-successive-lattice-costs.md#lattice-comparisons). This is a monotone submodular function bounded by $`b|A|`$, and padding by zeros takes the largest-rank minimizer on a subset into the largest-rank minimizer on the whole set.

For any $I$ let $r$ be the rank of the largest-rank minimizer at $v$. Testing this same lattice at $2v$ gives

~~~math
              vr\le 2v|I|-C_{2v}(I).                                \tag{6}
~~~

Choose $r$ pivot coordinates $Z$ on which projection of its span is injective. On any subset of $I\setminus Z$ the largest-rank minimizer at $v$ is zero by padding. Thus every positive rank-$`a`$ relation sublattice there has determinant strictly larger than $e^{va}$. The same Gaussian count at $\alpha$ now gives (3) by (5), first off $Z$ and then by fixing the digits on $J\cap Z$. This proves the exact assertion as well.

## How the groups are chosen

For a positive integer $h$ set

~~~math
   K_h=\mathbb Q(\alpha^h),\qquad e_h=[\mathbb Q(\alpha):K_h],\qquad
           H_h=\ln M(\alpha^h)=hH/e_h.
~~~

The last equality follows from the absolute logarithmic height. For dyadic $h$, $`e_{2h}/e_h`$ is one or two, so $`e_h`$ divides $h$ and $`H_h`$ stays fixed or doubles. Also $`e_h\le n/l`$. For a threshold $b>H$, take the first dyadic $h$ with $`H_h\ge b`$. Then

~~~math
                   b\le H_h<2b,\qquad h\le (2b/H)n/l.                \tag{7}
~~~

For $b=2v$ the last bound is $n^{o(1)}$ since $n/l=n^{o(1)}$ and $T$ and $1/H$ are at most polynomial in $\ln n$. Thus $h$ divides $q$ for large $n$. Write $q=hu$. Partition $[0,h)$ into consecutive intervals of size $`e_h`$, grouping all offsets $a$ according to the interval containing $a\bmod h$. Each group contains $`D=e_h u=qH/H_h`$ offsets, proving (1).

For the union $C$ of the rows of any one group,

~~~math
                            C_b(C)=b|C| .                             \tag{8}
~~~

Indeed the powers of $\alpha$ at any $`e_h`$ consecutive residues are independent over $`K_h`$ by the power basis. Thus relations on $C$ split into separate relations on the classes modulo $h$. In each class they are polynomials divisible by the minimal polynomial of $\alpha^h$ after removing the initial power and using step $h$. Every rank-$`r`$ relation sublattice has log determinant at least $`rH_h`$. To see this, order the coordinates first by class, then by exponent, and take an integral echelon basis with increasing last indices. In orthogonalization each residual retains its nonzero integral leading coefficient in the last occupied class and divisibility there over the reals. Jensen and Parseval bound its norm below by $`e^{H_h}`$. This is the [stride-class determinant argument](../2026-12-20/near-injectivity-on-unions-of-stride-classes.md#proof-of-the-fiber-estimate).

## An additive bound for all the remaining offsets

For an arbitrary existing mask $A$ and one of these groups $G$, submodularity and (8) give

~~~math
 \begin{aligned}
   \sum_{a\in G}
     \left(bL-\big(C_b(A\cup R_a)-C_b(A)\big)\right)
   &\le b|C|-C_b(A\cup C)+C_b(A)
   \\ &\le C_b(A)\le b|A| .
 \end{aligned} \tag{9}
~~~

All the summands are nonnegative. The bound also holds for any disjoint family of rows satisfying (8) on their union. In particular a single short progression split into unequal pieces can be used with $bL$ replaced by $b$ times each piece's size.

In the sampling process use $b=2v$, let $`A_i`$ be the union after $i$ choices and set $`Y_i=C_b(A_i)/(bL)`$. If the chosen group already contains $j'$ selected rows, each contributes one to (9) after normalization by $bL$. For the next normalized loss $`X_{i+1}=1-(Y_{i+1}-Y_i)`$ we have

~~~math
 0\le X_{i+1}\le1,\qquad
 \mathbb E(X_{i+1}\mid A_i,G,\text{past})
       \le \min\left(1,\frac{Y_i-j'}{D-j'}\right)\le Y_i/D\le i/D .
~~~

For the middle inequality use $`Y_i\le D`$ in the fraction and the bound one otherwise. Iteration gives $`\mathbb E Y_s\ge D(1-(1-1/D)^s)`$. Also $`s-Y_s=\sum_{i=0}^{s-1}X_{i+1}`$ has expectation at most $\mu$. Since $e^x\le1+(\mathrm e-1)x$ on $[0,1]$, conditioning successively gives $`\mathbb E e^{s-Y_s}\le\exp((\mathrm e-1)\mu)`$. Now $`|Z|\le 2L(s-Y_s)`$ by (6), proving (2).

## Completing a prescribed mask with no deletions

There is a different bound when one wants **every** subset of the completed mask to work, with the error term in (5) alone. Allow any $q=hu$ with $qL\le n$ and use the $u$ offsets $c+ht$, $0\le t\lt u$, for a fixed $0\le c\lt h$. Choose an integer $W\ge1$ with

~~~math
                         u(L+W-1)\le l .
~~~

For any set $A\subseteq[0,n)$ at most

~~~math
               \boxed{\displaystyle \frac{|A+q[0,W)|}{W}}           \tag{10}
~~~

of these offsets admit a rational relation on the old list and the new row at $\alpha$ with some nonzero coefficient on that row. Here the two lists are indexed separately even if they overlap.

Indeed take one witness for each such offset, writing $`y_t`$ for its nonzero row combination. All $`\alpha^{qk}y_t`$ for $0\le k\lt W$ lie in the rational span of the powers on $A+q[0,W)$. They are linearly independent. They use the single progression $c+h[0,u(L+W-1))$, whose powers are independent by the degree bound. In its coefficient representation the different $t$ use disjoint residues modulo $u$, and the $W$ shifts of any one nonzero polynomial are independent. This proves (10). The auxiliary translates may extend past $n$ since they are tested only over the number field.

For instance, when $A$ consists of $i$ previous length-$`L`$ rows of step $q$ and $W=L$, at most $2i$ offsets in each such group fail. One can start with the empty set, choose the next group arbitrarily, and retain any offset outside its exceptions until $2i\ge u$. All powers kept this way are rationally independent, so (5) alone bounds every fiber on every submask. For dyadic $q$ and $2L\le l$ one may use the largest dyadic $u\le\min(q,l/(2L))$. The set $A$ in (10) can also come from different earlier strides. Only the size of its sum with the auxiliary progression enters.

### A digit bound beyond the degree cutoff

For a fixed $B\ge2$ let $U=\max(n,B)$. Suppose $`H_h\ge6\ln U`$ and $q=hu$, $qL\le n$. Group offsets using any $`e_h`$ consecutive residues modulo $h$ inside $[0,h)$, as for (8). We no longer impose the short progression condition. For $1\le W\le L$, at most

~~~math
                      4\,|A+q[0,W)|/W                               \tag{11}
~~~

offsets in this group admit a relation of the preceding kind with integer coefficients of absolute value below $B$.

For each of the $m$ exceptional offsets choose one such relation and define $`y_a`$ by its new row. Form sums of $`\alpha^{qk}y_a`$ with arbitrary independent coefficients from $0$ to $U-1$ for $0\le k\lt W$. These $U^{mW}$ sums are distinct. In a difference of two selections, a nonzero coefficient polynomial for one offset stays nonzero after multiplication by the witness polynomial, and offsets occupy different residues modulo $q$. Split into the $`e_h`$ classes modulo $h$ using independence over $`K_h`$. In each class the resulting integer polynomial has coefficients bounded by $WUB$ and at most $u(L+W-1)\le 2n$ positions, so its norm is less than $U^6$. By Jensen and Parseval no nonzero such polynomial vanishes at $\alpha^h$.

Using the old side of the same relations expresses all these sums on $A+q[0,W)$ with coefficients bounded by $mWUB\le nUB\le U^3$. Thus $`U^{mW}\le(U^4)^{|A+q[0,W)|}`$, proving (11). In particular for $W=L$ there are at most $8i$ exceptions after $i$ rows. Avoiding them successively preserves injectivity at $\alpha$ on the $B$-digit words, hence (5) on all submasks at $x$. Taking (7) with $b=6\ln U$, for $B\le e^{T/2}$ the required dyadic $h$ is again $n^{o(1)}$. For $q\ge n^\epsilon$ dyadic and $L=n/q$ this allows $\gg nH/\ln U$ positions, larger than $l$ for large $j$.

## Retaining changes where the measure tracks the count

One can impose $H\ge g/2$ while testing convergence of the [series of changes](a-tauberian-test-from-changes-of-the-winning-word-length.md#the-cost-of-a-change). In fact any fixed fraction $\lambda\in(0,1)$ works in place of $1/2$. For a criterion independent of the lift use the stronger condition $`\mathcal H_{n_j}\ge\lambda g`$ where $`\mathcal H_N`$ denotes the least positive log measure of a unit through degree $N$.

Suppose the series diverges, so $`g_j=\ln W_j/n_j`$ tends to zero. The [comparison (4) with the degree minimum](../2026-12-21/a-tauberian-test-at-one-odd-frequency-for-the-original-binary-counts.md#comparison-with-a-monotone-sequence), at dyadic exponent $(j+1)^2$, gives

~~~math
            (\ln2)t_{j+1}\le \mathcal H_{n_j}+o(g_j).
~~~

Indeed the comparison cutoff exceeds $`n_j`$ eventually and its error $O(j^{-14})$ is $`o(g_j)`$ by the prime lower bound. Consequently, at a retained switch into $`n_j`$ with $`\mathcal H_{n_j}\lt\lambda g_j`$, we have $`\log_2(t_j/t_{j+1})\ge c_\lambda>0`$ eventually.

The next switch must then be into $`n_{j+1}`$ and have cost bounded below in terms of $\lambda$. To see this, by the integer time $`\lceil 2n_{j+1}/c_\lambda\rceil`$ the trial $`n_{j+1}`$ beats $`n_j`$. This time is later than the switch into $`n_j`$ by retention. Up to that time no length $`n_i`$ with $i\ge j+2$ can win, since $`n_i-m\log_2 n_i>16`$ by the separation of the lengths and $`t_i\ge1/n_i`$. By monotonicity the next switch goes into $`n_{j+1}`$ by this time. It is retained and its coefficient is at least $`c_\lambda/4`$ eventually.

There cannot be an infinite consecutive run of retained switches violating $`\mathcal H_{n_j}\ge\lambda g_j`$, since the resulting fixed drop at every step contradicts $`\log_2(1/t_j)=O(\ln j)`$. If there are infinitely many violations, the first good switch after each maximal run therefore supplies a fixed positive cost. If there are only finitely many, all later retained switches are good. Either way divergence persists on the good indices. Conversely a divergent subseries implies divergence of the full nonnegative series.

This restriction lets (4) reach a constant times $ng$ sampled positions. Obtaining a uniform positive growth rate on all $n$ positions still requires a further argument.
