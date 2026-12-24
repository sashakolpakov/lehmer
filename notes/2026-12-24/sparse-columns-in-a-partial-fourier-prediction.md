# Sparse columns in a partial Fourier prediction

## The estimate

Take the [partial grid hypotheses (1)](partial-grid-prediction-by-fourier-integration.md#a-positive-fraction-of-the-cells). Thus $\beta$ is a nontorsion algebraic unit with $H=\ln M(\beta)\to0$. Write $L=\ln(1/H)$. Fix $\eta,\rho,C>0$, take $q\ge1$, a subset $F$ of at least $\rho q$ cells modulo $q$, $\omega=\exp(2\pi\mathrm i/q)$ and $a=u^q$ with $`h=-\ln|a|\in[\eta H,H/\eta]`$. For a complex additive map $f$ on $\mathbb Z[\beta]$ suppose

~~~math
 \frac Hq\sum_{j\ge0}
     \left\|f(\beta^j)-q^{-1/2}\big((u\omega^b)^j\big)_{b\in F}
                           \right\|^2\le C H^{2\gamma}.              \tag{1}
~~~

**Theorem.** For every fixed $`0<\lambda<1`$ there are finite $\Gamma$ and $\delta>0$ such that if $\gamma\ge\Gamma$, on every finite mask $I$,

~~~math
 \boxed{\begin{aligned}
     0\le\ln F_I(\lambda H)-|I|\ln D_0(\lambda H)
                                 &\ll |I|H^{2+\delta},
     \\ 0\le\ln Z_I(\lambda H/2)&\ll |I|H^{2+\delta}.
 \end{aligned}}                                                      \tag{2}
~~~

Here $`F_I`$ is the cosine exponential integral, $`D_0`$ its one-site value and $`Z_I`$ the signed return series as in [the scalar estimate (9)](predicting-returns-on-nearly-complete-angular-grids.md#higher-accuracy-in-the-scalar-prediction). Constants may depend on $\lambda,\eta,\rho,C$. For example (1) holds for a common progression $u\omega^b$ approximated by conjugates to scaled log accuracy $O(H^{1+\gamma})$ on those cells. There is no restriction on the other cells or on the size of $q$.

We will compare the entropy of the same table in three ways. The first gives a fraction of $L$ per occupied column, using the Gaussian Fourier bound. The second needs a full $L$ to pay for specifying an isolated column. It uses a nearly orthogonal collection of small groups of columns. The third predicts single occurrences in chronological order.

## The Fourier columns

We may discard some cells, restricting $f$ accordingly. Write
$`v_r=q^{-1/2}(\omega^{br})_{b\in F}`$ for $`0\le r<q`$ and $`\sigma=|F|/q`$, using the retained cells. We arrange that $\sigma\ge\rho/2$ and that for any two distinct columns one of the following holds.

* Their Gram matrix has least eigenvalue at least $`c_\rho>0`$.
* They are proportional and the order of $r-s$ modulo $q$ is bounded by a constant depending only on $\rho$.

Indeed if that order is $m$, the phases $\omega^{b(r-s)}$ on all cells are the $m$-th roots of unity with equal multiplicity. On any retained set of density $\rho/2$ or more their average has modulus bounded away from one for $`m>m_0(\rho)`$, by counting those in a short arc around the argument of the average. For smaller orders partition the original cells by the residues of their labels in $[0,q)$ modulo $`\mathop{\mathrm{lcm}}(1,\ldots,m_0)`$. Discard classes of cardinality less than $\rho q$ divided by twice this least common multiple. For each remaining small order either the phases coincide or two separated phases have positive proportions bounded below. This gives the assertion. In particular in the proportional case $`|r-s|/q`$ has distance from the integers bounded below. We have

~~~math
       \sum_r v_r v_r^*=I,\qquad
       w_{rs}=|v_r^*v_s|^2,\qquad \sum_s w_{rs}=\sigma .               \tag{3}
~~~

## Packets and the terms to be covered

Use the [normalized table law (2)](sharp-subcritical-pressure-with-one-root-of-positive-share.md#words-after-cancelling-opposite-signs) on $[0,n)$ at $t=\lambda H$. The table consists of signed integers $`e_i`$ with $`\sum e_i\beta^i=0`$. Its weight is the product of $`d_{e_i}(t)`$, the Fourier coefficients of $`\exp(t\cos x)/D_0(t)`$, and $`G(t)=F_{[0,n)}(t)/D_0(t)^n`$ is the sum of the weights. We have $G(t)\ge1$, $`d_0=1`$ and $`d_{\pm s}(t)\le(t/2)^s/s!`$. Set $`k=\sum|e_i|`$. Occurrences at a site have consistent signs.

Fix a large integer $K$ and use

~~~math
 d=K^2,\quad M=d(d+1),\quad A=K^4,\quad D=3d+30,\quad
 B=\lceil A L/h\rceil,\quad B_1=B-\lceil D L/h\rceil .
~~~

Take $\Gamma\ge A$. Partition the integer line into packets of $qB$ consecutive sites with uniform random offset modulo $qB$, retaining packets meeting $[0,n)$ and extending the table by zeros. All expectations include the offsets. At packet start $i$, put

~~~math
    Y_i=-\sum_{j\lt i}e_j f(\beta^{j-i}),\qquad
    X_r=u^r\sum_{0\le l\lt B}e_{i+r+ql}a^l,\qquad
    E_i=Y_i-\sum_r v_r X_r .
~~~

Call the $B$ positions indexed by $l$ in this formula column $r$ of the packet. The [prediction bound (5)](partial-grid-prediction-by-fourier-integration.md#predicting-a-packet-from-the-past) gives

~~~math
           \mathbb E\sum_i\|E_i\|^2\ll H^{2A}(\mathbb E k+nH^2),        \tag{4}
~~~

summing over starts. Indeed for normalized coefficients the mean number of occurrences in the original exponential expansion is $\mathbb E k+O(nH^2)$, by [the opposite pair calculation](predicting-returns-on-nearly-complete-angular-grids.md#reading-consecutive-segments-of-variable-length). The geometric tail is $O(e^{-2Bh})$ in squared mean. In particular, for $\tau=H^{A-1}$ we may subtract $`\|E_i\|^2/(2\tau^2)`$ in the local entropy estimates at an aggregate expected cost $O(H^2\mathbb E k+nH^4)$.

Classify occupied columns in the following order.

* Dense columns have more than $KL$ occurrences.
* Late columns among the others have no occurrence at $`l<B_1`$.
* Medium columns among the others have at least $M$ occurrences at $`l<B_1`$.
* Short columns are the remaining occupied columns.

Write $`N_D,N_T,N_M,N_S`$ for the counts, $N$ for their sum. In a short column with first occupied index $`l_0`$, call it strong if there are at least two occurrences up to and including $`l_0+\lceil2L/h\rceil`$, counting repetition. All other short columns are weak. In a weak column

~~~math
                 \tfrac12 |a|^{l_0}\le |X_r|\le2|a|^{l_0}             \tag{5}
~~~

since the extra terms cost at most $KLH^2$ relative to the first. By uniformity of the offsets within each residue,

~~~math
       N_D\le k/(KL),\qquad \mathbb E N_T\le (1-B_1/B)\mathbb E N .
                                                                         \tag{6}
~~~

Indeed a first occupied site with preceding gap $j$ in the residue is first for $\min(B,j)$ offsets, of which $`\min(B_1,j)`$ have it in the initial part, with the first gap infinite.

## Recording which columns are occupied

Fix arbitrarily small constants $\epsilon>0$ and $`0<\delta<1/4`$. The choices in this section are independent of $K$. We describe a division of the short columns into groups, some of which will need a full location cost. The following notation for counts will apply within one packet or summed over packets.

Join two short columns if $`w_{rs}\ge H^{4b}`$, with $b>0$ small. Each has at most $H^{-4b}$ possible neighbors among all columns by (3). Group the short columns by connected component. We will single out certain groups, called retained groups, of size at most a fixed $T$. Their members satisfy

~~~math
          \sum_{s\ \mathrm{in\ other\ retained\ groups}} w_{rs}
                                                  \le H^{2b}.         \tag{7}
~~~

Write $U$ for the number of retained groups consisting of just one weak column, and $V$ for the number of all other retained groups. There is a description of the occupied columns, including their types, groups and these designations, of expected entropy cost at most

~~~math
 \begin{aligned}
     &(1+\delta)L\,\mathbb E(N_D+N_T+N_M+U+V)
                   +\epsilon L\,\mathbb E N
     \\ &\hspace{12mm}{}+O_\epsilon(\mathbb E N+nH^{2+\delta}+q).
 \end{aligned}                                                        \tag{8}
~~~

We first prove this bound and then refine the contribution from $U$.

Here are details. At any packet we may give a set of indices at cost $(1+\delta)L$ per index plus $O(qH^{1+\delta})$ using cross entropy with independent probabilities $H^{1+\delta}$. A fixed number of such lists is allowed. Summed over packets the latter term is $O(nH^{2+\delta}+q)$ since there are at most $n/(qB)+2$ packets. Given one member of each group the rest can be given by depth-first traversal of a spanning tree, at cost $4bL+O(1)$ per edge, using neighbor numbers in the full graph from (3). Tree shapes, types, marks and additional finite choices cost $O(N)$ using binary traversal codes. These bounds are entropy bounds in nats, using a probability model for the lists and ordinary prefix codes for the tree data.

Give the dense, late and medium indices directly. For groups of size greater than $T$ give one starting index directly, at most $N/T$ such indices. On the short columns choose independent marks of small fixed probability $p$. Call a vertex heavy if
$`\sum_{s:\,w_{rs}<H^{4b}} w_{rs}\ge H^{2b}`$, summing over short columns in its packet. Give one index for each group of size at most $T$ with a mark. This costs at most $p\mathbb E N$ indices in expectation. Reveal their groups including all marks. The large groups were already given including their marks. Form the list of all indices $r$ where the sum of $`w_{rs}`$ over marked $s$ with $`w_{rs}<H^{4b}`$ is at least $pH^{2b}/2$. Its length is at most $2N/(pH^{2b})$ in each packet by (3).

A heavy vertex fails to appear on the list with probability at most $4H^{2b}/p$ by Chebyshev, since the variance of that sum is at most $pH^{4b}$ times its unmarked total before sampling. For each remaining small group containing a heavy vertex, give a heavy starting vertex using the list whenever possible. All selected entries of the list cost at most $2bL$ per selected entry and $`O_p(N)`$ in addition, using independent probabilities $H^{2b}$ on the list. If necessary give a heavy vertex directly, at an expected cost of at most $4H^{2b}\mathbb E N/p$ direct indices. Retain the remaining groups. They obey (7), and one direct index per retained group finishes the description. Thus (8), with half the indicated $\epsilon$ allowance, follows on choosing $T$ large, $p,b$ small and then $H$ small. The marks used for any of these descriptions may be randomized given the table, since adjoining them can only increase entropy.

### A second choice of threshold inside the singleton groups

Keep the designation of all $U$ singleton groups for use in (11) below, but replace the last step of specifying their indices. Set $`b_0=1/100`$, independently of $\epsilon$. Divide those $U$ columns into two parts of sizes $`U_0,U_1`$ with the following properties.

* Within the first part every member satisfies $`\sum_{s\ne r}w_{rs}\le H^{2b_0}`$, with the sum over this part.
* In (8) the term $(1+\delta)L\mathbb E U$ can be replaced by
  $`(1+\delta)L\mathbb E U_0+(3/4)L\mathbb E U_1`$. In a description omitting the first part entirely, the term for $`U_0`$ disappears.

Indeed join the $U$ columns in a new graph at threshold $`w_{rs}\ge H^{4b_0}`$. Put all components of size at least two into the second part. Their direct starting indices cost at most $(1+\delta)L/2$ per member on average, and their traversal costs at most $`4b_0L+O(1)`$ per member. Together this is below $3L/4$ eventually.

On the isolated vertices of this new graph use the same mark and list procedure with exponent $`b_0`$, using a new sufficiently small fixed marking probability. Put the marked vertices and those whose sum of $`w_{rs}`$ over other isolated vertices exceeds $`H^{2b_0}`$ into the second part. Marks and missed heavy vertices together require at most an arbitrarily small constant times $\mathbb E U$ direct indices in expectation. This uses the other half of the $\epsilon$ allowance in (8). Listed heavy vertices cost $`2b_0L`$ each and $`O_\epsilon(N)`$ in total overhead. The remaining vertices form the first part. Only their final direct list is omitted in the reduced description. All lists and trees for the other groups can be decoded without knowing where these vertices are. This refinement keeps the near orthogonality (7) for **all** the original singleton groups, including both new parts. It gives a stronger exponent $`b_0`$ within the first part without spending an edge cost of $`4b_0L`$ on the other original groups.

## Two counting estimates with the locations given

Expand entropy chronologically by entire packets, so $`Y_i`$ is known at each step. The entropy of the full table plus its expected log weight is $\ln G(t)\ge0$. After paying for a description, conditional entropy plus expected log local weight is bounded by the log sum of the local weights over the permitted tables. We may include the Gaussian penalty from (4) in these weights at the indicated cost. These inequalities follow by comparison with normalized weights. They remain valid on a larger set of configurations and for descriptions using auxiliary randomness. All entropies here are finite by factorial decay.

Throughout the counts replace $t$ in the factorial upper bound by $t'=t/A^2$, at cost $2\ln A$ per occurrence. The unrestricted weight summed over a column is at most $`\exp(Bt')=\exp(O_\eta(L/A))`$. Empty columns have weight one. Write

~~~math
 \mathcal E=C_\eta\big((\ln A)\mathbb E k+(L/A)\mathbb E N\big)
       +2\epsilon L\mathbb E N+O_{\epsilon,K,\eta,\rho,C}(nH^{2+\delta}+q).
                                                                         \tag{9}
~~~

Take $H$ sufficiently small at fixed parameters. The second $\epsilon L\mathbb E N$ here absorbs all fixed constants per occupied column and the smaller errors of this form below. In particular the coefficient of $\ln A$ can be fixed independently of $K$.

### First estimate

With $`c_0>0`$ depending only on $\rho$, we obtain

~~~math
 \ln G(t)\le\mathcal E
 + (1+\delta)L\mathbb E(N_D+N_T+N_M+U_0+V)+\tfrac34L\mathbb E U_1
               -c_0 L\mathbb E(N_S+dN_M).                            \tag{10}
~~~

Use (8) and the [Gaussian Fourier bound (4)](partial-grid-prediction-by-fourier-integration.md#a-gaussian-bound-for-partial-fourier-measurements) with the local measures at $`X_r`$ and width $\tau$. The required small-disk weights for the local convolutions can be bounded with radius $H^{A-2}$, since the tail beyond it costs a factor at most $\exp(-\sigma/(2H^2))$.

In a short column select a term from the initial $`B_1`$ positions. Given its sign and all other terms, at most one index is possible in this disk, by the log spacing $h$ and the modulus lower bound $\gg H^{A-D}$. This saves a factor $O(H)$ over the unrestricted exponential bound. In a medium column select $M$ such terms. Reverse their exponents about $`B_1-1`$ and divide the disk by $`u^r a^{B_1-1}`$. Its new radius is $O(H^{D-2})\le h^{2d+1}$. Thus [the Vinogradov estimate (2)](large-drops-between-blocks-and-the-vinogradov-mean-value-theorem.md#concentration-in-a-very-small-disk) at $1/a$ gives a factor $`O_d((HB_1)^M h^{d/10})\le H^{d/11}`$ eventually. Selection always gives an upper bound by factorial supermultiplicativity, summing the selected terms in order and the remaining terms with their factorials. Applying the Fourier bound raises each saving to $\min(\sigma,1/2)$. This proves (10).

### A scalar estimate for a pair of selected terms

Consider a sum of two terms $x=c a^l$, $y=c'a^j$ with fixed $`|c|,|c'|\asymp1`$ and $`0\le l,j<B`$. Assume

~~~math
        |x|,|y|\gg H^{A-D+3},\qquad
        |x+y|\gg H\max(|x|,|y|).
~~~

In any disk of radius $H^{A-2}$ for their sum, there are at most $O(B H^{1/10})$ possible pairs. Constants may depend on the fixed parameters.

Here are the details adapting the [two-variable lattice estimate](predicting-returns-on-nearly-complete-angular-grids.md#a-small-target-for-a-short-list). Assume $`|x|\le|y|`$ by splitting into two cases. Write $z$ for the specified center, so $`|z|\gg H|y|`$. For each $l$ at most one $j$ works by modulus spacing. Choose a shortest nonzero vector $`\Delta=p\log a+2\pi\mathrm i n_0`$ of the indicated log lattice with $p>0$. We have $`h\le|\Delta|\ll\sqrt h`$ and $p\ll h^{-1/2}$ by pigeonholing the first $\lfloor h^{-1/2}\rfloor+1$ multiples of the argument. Split $l$ into progressions of stride $p$ and length at most $J=\lfloor H^{-1/10}\rfloor$. There are $O(B/J)$ progressions.

Suppose three solutions occur in one progression, with offsets $`0<s_1<s_2<J`$ from the first solution in units of the stride. Use $x,y$ from the first solution and define
$F(w)=\log((z-xe^w)/c')$ on a fixed small disk. There $`|z-xe^w|\asymp |y|`$. In particular

~~~math
      F''(w)=-xz e^w/(z-xe^w)^2,\qquad
            |F'''(w)|\ll |F''(0)| .
~~~

Thus $`s_2(F(s_1\Delta)-F(0))-s_1(F(s_2\Delta)-F(0))`$ has modulus comparable to $`s_1s_2(s_2-s_1)|\Delta|^2 |F''(0)|`$ by the integral formula for divided differences, since $`J|\Delta|=o(1)`$. This is at most $`O(J^3|\Delta|^2)=o(|\Delta|)`$ and at least a constant times $`H^3 |x|/|y|`$. But the expression is within $`O(JH^{A-2}/|y|)`$ of the log lattice, since the three log arguments have corresponding values of $`|y|`$ within constant factors. The error is smaller than the lower bound by $D>10$. This contradicts minimality of $`|\Delta|`$, proving the pair count.

### Second estimate

For an absolute $`c_1>0`$, say $1/20$, we claim

~~~math
 \ln G(t)\le\mathcal E
 +(1+\delta)L\mathbb E(N_D+N_T+N_M+U_0+V)+\tfrac34L\mathbb E U_1
                          -L\mathbb E(U+(1+c_1)V).                   \tag{11}
~~~

Again give all the locations. In each retained singleton of type $U$ select its first term. In each type $V$ group with a strong column select two terms from the short initial interval in the definition of strong, including a first term. In every remaining type $V$ group select the first term from each of two distinct columns. The column choices and signs cost at most a fixed constant per group. Each selected term has modulus $\gg H^{A-D+3}$. Fix all other terms, which can be summed afterwards at the unrestricted cost on the occupied columns.

For a group with one selected column, take as its scalar signal the total selected value in that column. When there are two selected terms in it, the sum has modulus $\gg H$ times their larger modulus by spacing and sign consistency. For two distinct selected columns whose vectors are proportional, take the scalar sum using the proportionality factor. Its modulus obeys the same bound since the difference of exponents in units of $q$ stays a fixed distance from every integer, by (3) and the column choice at the start of the proof. For two nonproportional columns take the sum or difference, choosing one of modulus at least the larger input modulus. We may sum over both choices at a factor two per group. In each case the signal is a bounded linear functional of the group's vector sum in its own span. For the last case this follows from the uniform two-column eigenvalue bound. Thus every pair signal obeys the preceding scalar estimate.

We justify counting these scalar signals together even though the column spans need not be orthogonal. Let $m$ be the number of occupied columns in this packet. In each retained group take an orthonormal basis for the span of its **selected** columns. Each basis can be formed using bounded coefficients by the pruning at the start, using just one vector in the proportional case. Concatenate these bases as the columns of a matrix $W$. If $z$ lists the separate coordinates of the selected vector sums, the total contribution is $Wz$ and $`\|z\|\ll\sqrt m`$. By (7),

~~~math
                  \|W^*W-I\|_{\rm Frob}^2\ll_\rho m H^{2b}.
~~~

Indeed the diagonal blocks are identities and each squared off-diagonal entry is at most a constant times the sum of $`w_{rs}`$ between the corresponding selected columns. Thus the subspace $E$ of right singular vectors with squared singular value below $1/2$ has dimension at most $`O_\rho(mH^{2b})`$, including any kernel. For the target $y$ left after subtracting the unselected terms, there exists $`z_0\in E^\perp`$ with

~~~math
        \|Wz-y\|^2\ge\tfrac12\|P_{E^\perp}z-z_0\|^2 .
~~~

This follows by projecting onto $W(E^\perp)$ and inverting there. Cover the ball of radius $`C_\rho\sqrt m`$ in $E$ by a net of radius $\tau\sqrt m$. By disjoint half-radius balls its size is at most $`(1+2C_\rho/\tau)^{2\dim E}=\exp(o(m))`$, uniformly in $m\ge1$. For at least one net point $w$ we have
$`\|z-z_0-w\|^2\le2\|Wz-y\|^2+\tau^2m`$.
Apply the bounded scalar functionals separately on the groups. Consequently the Gaussian penalty is at most $\exp(O(m))$ times the sum over net points of products of scalar Gaussian penalties of widths $`O_\rho(\tau)`$ with centers given by $`z_0+w`$ under those functionals.

In each scalar factor we may use disks of radius $H^{A-2}$ as before. A selected singleton then costs $O(H)$ by modulus spacing. A selected pair costs $`O(H^2 B H^{1/10})\le H^{1+c_1}`$ eventually by the pair estimate, with room for constants. Beyond the disks the Gaussian tail dominates even the unrestricted counts of selected terms. The remaining terms cost $`\exp(O_\eta(m L/A))`$ at the reduced activity. This proves (11), including the case of no selected columns by the unrestricted bound.

## Predicting singletons inside a packet

The third bound is

~~~math
 \ln G(t)\le\mathcal E
 +(1+\delta)L\mathbb E(N_D+N_T+N_M+V)
       +\tfrac34 L\mathbb E U_1-\tfrac{b_0}{4} L\mathbb E U_0 .                            \tag{12}
~~~

Start with the refined description following (8) that omits the $`U_0`$ singleton groups. Give all the data in the other occupied columns, with their log weights, at the unrestricted cost. What remains unknown is a set $S$ of weak columns of cardinality $`U_0`$ in this packet, satisfying
$`\sum_{s\in S\setminus\{r\}} w_{rs}\le H^{2b_0}`$ for $r\in S$. Subtract all disclosed contributions from $`Y_i`$ to get

~~~math
                         Y'=\sum_{r\in S} v_r X_r+E_i .
~~~

The vector $Y'$ is known. Independently mark each member of $S$ with probability $`p_0=b_0/100`$, using fresh coins. Specify the marked locations at the direct index cost of (8), then their column data at the unrestricted weight cost. This costs $`(1+\delta)L p_0\mathbb E U_0`$ for their direct indices, besides the errors of (9).

Use consecutive windows of $\lceil1/h\rceil$ indices $l$ within the packet, starting at $j=0,\lceil1/h\rceil,\ldots$ up to $`j<B_1`$. At each window give all previously undisclosed columns of $S$ whose first occurrence is in this window, including their full contents. At its start we know all columns of $S$ whose first occurrence is before $j$, and know which marked columns remain. Let $`S_j`$ consist of all members whose first occurrence is at or after $j$, and $`M_j`$ the marked members among these. We can compute

~~~math
       R_j=a^{-j}\left(
        Y'-\sum_{r\in S\setminus S_j}v_r X_r
                    -p_0^{-1}\sum_{r\in M_j}v_r X_r\right) .
~~~

Use as candidate list the indices $r$ with $`|v_r^*R_j|\ge c_\rho`$, taking the threshold small enough that for any weak column first appearing in this window $`\sigma |a^{-j} X_r|\ge4c_\rho`$ by (5). All these lists are available to both encoder and decoder before giving the new indices.

Summed over the windows of a packet the total list size is at most

~~~math
                O_\rho(U_0+H^{-2(A-D)}\|E_i\|^2).
~~~

Indeed by (3) it suffices to sum $`\|R_j\|^2`$. The synthesis matrix with columns $`v_r`$ has norm one. For each column the sum of $`|a^{-j}X_r|^2`$ before its first appearance, including that window, is bounded by a geometric series by (5). The factors $`|a|^{-2j}`$ sum to $O(H^{-2(A-D)})$. By (3) the total number of indices on which $`|v_r^*a^{-j}E_i|>H^{b_0/2}`$, summed over the windows, is $`O(H^{-2(A-D)-b_0}\|E_i\|^2)`$.

Fix the table and the first description before the new coins. For a column $r$ in its first window, conditional on it being unmarked, the mean over those coins of $`v_r^*(R_j-a^{-j}E_i)`$ equals $`\sigma a^{-j}X_r`$. Its variance is at most

~~~math
         p_0^{-1}\sum_{s\in S_j\setminus\{r\}}
                      w_{rs}|a^{-j}X_s|^2\le 4p_0^{-1}H^{2b_0}.
~~~

This computation averages over the new coins before any disclosures, so it does not require independence after earlier windows were encoded. Call an unmarked member successful if at its first window
$`|v_r^*R_j-\sigma a^{-j}X_r|\le2H^{b_0/2}`$. It is then on the candidate list. By Chebyshev, the scaled error estimate and (4), the total expected number of failures is

~~~math
        O_{\rho,\eta,C}\big(H^{b_0}\mathbb E U_0+
                            H^{2D-b_0}(\mathbb E k+nH^2)\big).         \tag{13}
~~~

Give one bit per candidate indicating success at this window, and give failures by direct lists with probabilities $H^{1+\delta}$ per index. The empty cost of these lists, over $O(AL)$ windows per packet, is $`O_{K,\eta}(nH^{2+\delta}+q)`$ by $`B\asymp_\eta AL/H`$. The nonempty cost from (13) fits in (9).

For a success the position of the first term has also been predicted to high accuracy. If its sign is $s$ and its index is $`l_0`$, then
$`|v_r^*R_j-\sigma s u^r a^{l_0-j}|\le3H^{b_0/2}`$ by the weak-column condition, since the other terms cost at most $KLH^2$ after scaling. For each sign this permits $`O_\rho(1+H^{b_0/2}/h)`$ choices of $`l_0`$ by log spacing and the constant modulus lower bound in this window. At the reduced activity the distinguished first term thus costs $`O_{\rho,\eta}(H^{b_0/2})`$. The rest of this column and the columns on failures use their unrestricted weight costs. We save at least $`b_0L/3`$ per successful column for small $H$. Since the expected success count is $`(1-p_0)\mathbb E U_0`$ minus the failures in (13), the saving after the direct cost of marked indices is at least $`(b_0/4)L\mathbb E U_0`$ up to the errors of (9).

For clarity, the chronological description just used is an application of the entropy chain rule conditional on the previously disclosed data. The local factorial weight of a column is charged once, when the column contents are given. The candidate tests use actual earlier contents, with no prior knowledge of future unmarked locations. Every member is eventually disclosed because each has a first occurrence at $`l<B_1`$. This proves (12).

## Combining the comparisons

Take a convex combination of (10), (11), (12) with positive coefficients $\theta,1-\theta-\nu,\nu$ respectively. Take $`\nu=c_1/10`$ and $`\theta=\nu b_0/100`$. The gain for $V$ from the second comparison alone has coefficient $`(1-\theta-\nu)(1+c_1)>1`$. For $`U_1`$ the gain $1-\theta-\nu$ exceeds $3/4$. For $`U_0`$ the cost minus the gain has coefficient
$`(1+\delta)(1-\nu)-(1-\theta-\nu)-\nu b_0/4`$, strictly negative if $`0<\delta<\nu b_0/10`$. Choose $\delta$ this small and small enough for the strict saving on $V$. The first comparison now saves at least $`\theta c_0 L`$ per short column and $`\theta c_0 d L`$ per medium column in addition to the contributions just compared. Choose $\epsilon>0$ small in terms of $`\theta c_0`$, then $K$ sufficiently large. Since $A=K^4$ and $`1-B_1/B=O(K^{-2})`$ for small $H$, (6) absorbs the late costs, while the dense costs are $O(\mathbb E k/K)$. Using $\ln G(t)\ge0$ we obtain

~~~math
         L\,\mathbb E(N_S+d N_M)\ll_{\rho,\eta}
             (\ln K)\mathbb E k+O_{K,\rho,\eta,C}(nH^{2+\delta}+q).   \tag{14}
~~~

In particular the coefficient of $(\ln K)\mathbb E k$ is independent of $K$.

Specify all dense and medium columns. Write $`N_*`$ for their number and $`k_0`$ for the occurrences outside them. The expected number of occurrences anywhere in the final $`B-B_1`$ positions of a column is exactly $`(1-B_1/B)\mathbb E k`$ by the random offsets. Elsewhere uncovered occurrences are at most $`M N_S`$. Thus for each fixed $\xi>0$, taking $K$ sufficiently large, then $H$ small at these fixed parameters, gives

~~~math
         L\mathbb E N_*+\mathbb E k_0
             \le \xi\mathbb E k+O_{K,\rho,\eta,C}(nH^{2+\delta}+q).    \tag{15}
~~~

The requirement $\Gamma\ge A$ is imposed only after this choice of $K$.

## Two couplings

Fix $`\lambda<\lambda_1<\lambda_2<1`$ and a sufficiently small positive $`\lambda_0<\lambda`$. At $`\lambda_0H`$ the [quadratic estimate with cubic error](quadratic-exponential-moments-by-reinserting-pairs.md#the-leading-coefficient-on-a-fixed-fraction-of-the-interval) gives $`\ln G(\lambda_0H)\ll nH^3`$. The [partial grid power saving (3)](partial-grid-prediction-by-fourier-integration.md#a-positive-fraction-of-the-cells) at $`\lambda_2`$ bounds the right pressure derivative at $`\lambda_1H`$ by $`O(H^{\delta_0})`$ for some $`\delta_0>0`$, by convexity. Give each column independently coupling $`\lambda_1 H`$ with probability $H^4$, and otherwise $`\lambda_0 H`$, conditional on the offset. Write $G(T)$ for the normalized exponential integral. Since $`BH^{1+\delta_0}=o(1)`$, the [two-coupling comparison (5)–(7)](sharp-subcritical-pressure-with-one-root-of-positive-share.md#two-positive-couplings-on-the-same-set-of-positions) gives

~~~math
 \begin{aligned}
 O(nH^3)\ \ge\ \ln\mathbb E_T G(T)
       &\ge\ln G(t)+(\ln(\lambda_1/\lambda)-O(H^2))\mathbb E k
       \\ &\quad-\ln(\lambda_1/\lambda_0)\mathbb E k_0-4L\mathbb E N_* .
 \end{aligned}
~~~

Indeed the upper bound uses only the column lengths and the lower one uses the event that all specified columns receive the higher coupling. Take $\xi$ small in (15) in terms of the couplings. We get $\ln G(t)\ll nH^{2+\delta}+q$. First let $n\to\infty$ at each fixed unit. The [insertion bound and signed coefficient comparison](sharp-subcritical-pressure-with-one-root-of-positive-share.md#two-positive-couplings-on-the-same-set-of-positions) give (2), increasing $\Gamma$ if necessary to take a slightly larger fixed parameter for the signed estimate.

This proves a remainder smaller than the quadratic term at fixed positive grid density. The proof uses a common progression with high accuracy. It leaves arbitrary distributions of root arguments and contraction rates open.
