# The volume of consecutive blocks with different alphabets

Consecutive blocks of a word can have different allowed digits. For example two overlapping intervals of binary digits have alphabet sizes two, three and two, in that order. For a fixed unit with a conjugate on the unit circle we give a product formula for the leading count, including the whole dependence on the relative lengths. The middle blocks require some care because the earlier digits can select the contracting input to a later block.

## The product limit

Use the hypotheses and notation of the [single alphabet volume theorem](a-volume-limit-for-binary-sums-with-neutral-conjugates.md#the-counting-theorem). Thus $\theta$ is a nontorsion algebraic unit, $F=\mathbb Q(\theta)$, $L=\mathbb Z[\theta]$, $H=\ln M(\theta)$ and the number $b$ of neutral conjugates is positive. Assume the binary central box property there, for example $H\le1/100$. Use the three real embedding blocks $`V_-,V_0,V_+`$, one plane per complex place. Multiplication by $\theta$ acts by $T,R,S^{-1}$ respectively, with $T,S$ strictly contractive and $R$ orthogonal. Put

~~~math
                    U_m z=(z_-,z_0/m,S^{m-1}z_+).
~~~

Fix a finite number $s$ of nonempty alphabets $`\mathcal D_i`$ of the form $`\sum_j\{0,\beta_{ij}\}`$ for nonempty fixed lists of nonzero weights in $F$. Write

~~~math
  L_i=\sum_j\beta_{ij}L,\qquad
  A_m(\mathcal D_i)=\sum_{j=0}^{m-1}\theta^j\mathcal D_i,\qquad
  G_i=E_{i,-}\times K_i\times E_{i,+}.
~~~

Here $`E_{i,-},E_{i,+}`$ are the contracting and reversed expanding attractors, and $`K_i`$ is the visible neutral body from the single alphabet theorem. The lattices $`L_i`$ are invariant in both directions under $\theta$ and $`RK_i=K_i`$.

Take lengths $`m_i`$ tending to infinity, with $`n=\sum_i m_i`$, $`h_i=\sum_{j<i}m_j`$ and $`m_i/n\to\lambda_i`$. Some $`\lambda_i`$ may be zero. Define

~~~math
   A=\sum_i\theta^{h_i} A_{m_i}(\mathcal D_i),\qquad
   \Lambda=\sum_i L_i,\qquad
   G=E_{1,-}\times\left(\sum_i\lambda_i K_i\right)\times E_{s,+}.
~~~

**Theorem.** The number of distinct readings satisfies

~~~math
  \boxed{\displaystyle
      |A|\sim\frac{e^{(n-1)H}n^b}{\mathop{\mathrm{covol}}(\Lambda)}
                  |E_{1,-}|\left|\sum_i\lambda_i K_i\right||E_{s,+}| .}       \tag{1}
~~~

The sum inside the volume is Minkowski addition. The union of the cells at $`U_n A`$ in any fundamental tiling for $`U_n\Lambda`$ with diameters tending to zero converges to $G$ in volume of symmetric difference. The formula also holds with $`m_i/n`$ in place of $`\lambda_i`$ on the right without assuming the fractions converge, by compactness and continuity of volume for convex bodies. Each $`K_i`$ has interior and at least one fraction has a positive limit.

One example of a vanishing fraction is a binary block of length $\lfloor\sqrt n\rfloor$ before a much longer ternary block. It determines the whole contracting factor despite making no contribution to the limiting neutral sum.

## Shortening an arbitrary prefix

Fix one alphabet $`\mathcal D=\mathcal D_i`$ and write $`K=K_i`$. In this section a length-$`m`$ word from this alphabet has reading $v$. For each $\epsilon>0$ call the word bad if $`\mathop{\mathrm{dist}}(v_0/m,K)\ge\epsilon`$. Let $h\ge0$ with $h=O(m)$, and let $a$ range over readings of length $h$ with letters from the union of all the alphabets in any order. For any fixed bounded ball $D$ in $`V_-`$,

~~~math
 \boxed{\displaystyle
 \left|\bigcup_{a,\,v\ \mathrm{bad}}
          \big(a_-+T^h v_-+T^{h+m}D\big)\right|\longrightarrow0 .}    \tag{2}
~~~

Only $v$ is required to be bad. For $h=0$ this is the [compact-set exclusion (4)](a-volume-limit-for-binary-sums-with-neutral-conjugates.md#reaching-a-displacement-at-ordinary-lengths), using the [enlargement estimate (7)](a-volume-limit-for-binary-sums-with-neutral-conjugates.md#the-upper-count-and-the-exceptional-endpoints) to allow $D$ as tail. For bounded $h$ there are only boundedly many prefixes. We prove the result along any sequence with $h\to\infty$.

Take $k=\min(h,\lfloor\eta m\rfloor)$ with $\eta>0$ sufficiently small depending on $\epsilon$ and the fixed alphabets. The readings $a$ satisfy uniform bounds

~~~math
               \|a_-\|\ll1,\qquad \|a_0\|\ll h,\qquad
                         \|S^{h-1}a_+\|\ll1 .
~~~

Partition the prefixes so that within each part the vectors $`U_k\theta^{k-h}a`$ differ by at most a small fixed $\delta>0$, and the elements $\theta^{k-h}a$ have a common residue in $`\Lambda/L_i`$. This uses at most $`O_{\eta,\delta}(e^{(h-k)H})`$ parts. Indeed on expanding coordinates the normalized values are unchanged, on neutral coordinates $h/k$ stays bounded, and on contracting coordinates applying $T^{k-h}$ to a bounded box costs $`O_\delta(|\det T|^{k-h})`$ small boxes by the blockwise similarities. The residue group is fixed and finite.

Within one part a common translation $u$ makes **all**

~~~math
                          a'=\theta^{k-h}a+u
~~~

readings at length $k$ in the prescribed alphabet $\mathcal D$. In fact translate one representative to a point of $`L_i`$ with $`U_k`$ coordinates arbitrarily close to the center of the [central box (3)](a-volume-limit-for-binary-sums-with-neutral-conjugates.md#the-central-box-for-a-sum-of-binary-rows). The normalized lattice has shrinking cells by multiplication of a basis by $\theta^{\lfloor k/2\rfloor}$ before normalization. The common residue and the choice of $\delta$ then put every translated point in that lattice and box.

If (2) fails, on a subsequence one part contributes volume at least a fixed positive multiple of $e^{-(h-k)H}$. Apply $T^{k-h}$ followed by translation by $`u_-`$ to that union. Its volume is now bounded below independently of $m$, while it has the form

~~~math
              \bigcup_{a',\,v\ \mathrm{bad}}
                         \big(a'_-+T^k v_-+T^{k+m}D\big).
~~~

These are cylinders from a single alphabet at length $k+m$. The normalized neutral vector of each prefix of that length differs from $`R^k v_0/m`$ by $O(\eta)$ since each digit has bounded neutral norm. It stays at distance at least $\epsilon/2$ from $K$ by rotation invariance. The case of no preceding prefix already proved gives a contradiction.

## Upper count for several blocks

Use normalized cells of $\Lambda$ obtained by first multiplying a bounded cell by $\theta^J$ and then applying $`U_n`$, with $J=n-\lfloor\sqrt n\rfloor$. Both end errors and the normalized neutral error tend to zero. All normalized readings stay bounded. The contracting and expanding coordinates are uniformly close to $`E_{1,-}`$ and $`E_{s,+}`$ by the lengths of the first and last blocks.

Consider any block with $`\lambda_i>0`$ and a center admitting a representation bad in that block at a fixed tolerance. Truncate the block to $`m=\lfloor(1-\delta)m_i\rfloor`$ digits. With $\delta$ small in terms of the tolerance, this shortened reading is bad at half the tolerance, since the change of its average is $O(\delta)$. Every point of the cell has contracting coordinate in the union in (2) at $`h=h_i`$. The remaining digits give a bounded tail in those coordinates and $`J\ge h_i+m`$ eventually, so the cell error fits inside the same enlarged tail ball. The contracting volume tends to zero by (2), and all other coordinates stay bounded. Thus these centers account for volume $o(1)$.

The remaining normalized neutral coordinates are within the prescribed tolerance plus $o(1)$ of $`\sum_i\lambda_i K_i`$, since each contribution has its rotation $`R^{h_i}`$, and blocks with $`\lambda_i=0`$ contribute $o(1)$. Sending the tolerance to zero proves the upper inclusion in measure for these cells. It holds for any shrinking cells since the count of exceptional centers times the common cell volume is unchanged.

## A small fundamental cell at the join

It suffices for the reverse inclusion to concatenate two groups already known to satisfy the product limit. Denote their lengths by $m,l$ with $n=m+l$, and their lattices by $`\Lambda_1,\Lambda_2`$. The two normalized inputs $`(x_i,w_i,y_i)\in V_-\oplus V_0\oplus V_+`$ have normalized output

~~~math
 \mathcal L_n((x_1,w_1,y_1),(x_2,w_2,y_2))
    =\left(x_1+T^m x_2,\ \frac{m w_1+l R^m w_2}{n},
                              \ S^l y_1+y_2\right).
~~~

On the product lattice $`U_m\Lambda_1\times U_l\Lambda_2`$ this is onto $`U_n(\Lambda_1+\Lambda_2)`$ by invariance. In the original coordinates the kernel lattice consists of $(\theta^m u,-u)$ with $`u\in J=\Lambda_1\cap\Lambda_2`$. In normalized coordinates the two components are

~~~math
        (T^m u_-,R^m u_0/m,S^{-1}u_+),\qquad
        (-u_-,-u_0/l,-S^{l-1}u_+).
~~~

This kernel lattice has a fundamental cell of diameter $o(1)$ in its span as $\min(m,l)\to\infty$. To see this, the projection of $J$ to $`V_-\oplus V_+`$ is dense. Otherwise a nonzero real linear functional there takes integer values on the projection, by the structure of closed additive subgroups of a Euclidean space. Extend it by zero on $`V_0`$. Its values on $F$ are rational since $J$ is a full lattice in $F$. The trace pairing represents it by some $a\in F$, so vanishing of its real extension on even one neutral plane gives $\tau(a)=0$ there. This contradicts nonvanishing. This is where $b>0$ matters.

For each $\epsilon>0$ every point in a fixed compact fundamental parallelepiped of $J$ can therefore be reduced by one of finitely many elements of $J$ to have hyperbolic coordinates smaller than $\epsilon$, with neutral coordinate bounded in terms of $\epsilon$. The same holds throughout the space after a first lattice translation. In the displayed kernel coordinates this gives covering radius $`O(\epsilon)+O_\epsilon(1/\min(m,l))`$. Use a nearest-point cell and send $\epsilon$ to zero.

The map $`\mathcal L_n`$ has a right inverse $`B_n`$ of bounded norm. For output $(x,w,y)$ take $(x,w,0)$ and $(0,R^{-m}w,y)$. Choose a shrinking output fundamental cell $`C_n`$ at zero and the shrinking kernel cell $`C_n^0`$. Then

~~~math
                         B_n C_n+C_n^0                               \tag{3}
~~~

is a shrinking fundamental cell of the product lattice. Indeed first reduce the output by its lattice, using any product-lattice lift of that lattice point. Subtract the right inverse of the output remainder. The remaining vector is in the kernel and reduces uniquely up to null sets by the kernel lattice. This also proves uniqueness for (3). In particular **rounding to the product cell and then summing gives the same lattice point as rounding the sum**.

## Lower count by concatenation

Work on a subsequence where the length ratios within both groups converge and $R^m$ has a limit. Such a further subsequence always exists. Write $`G'_1,G'_2`$ for the limiting products of the two groups and $`P=G'_1\times G'_2`$. By induction, taking ordinary product cells, the union of cells at attained pairs tends to $P$ in volume of symmetric difference. This remains true using (3). Indeed the total volume is unchanged and, for each fixed $\epsilon>0$, the centers farther than $\epsilon$ from the compact $P$ have total cell volume $o(1)$. Let $\epsilon$ tend to zero.

Let $`G_n`$ be the union of the output cells at the attained sums. The rounding identity for (3) gives

~~~math
       \int_P \mathbf 1_{\{\mathcal L_n v\notin G_n\}}\,dv\to0.       \tag{4}
~~~

The pushforwards of Lebesgue measure restricted to $P$ under $`\mathcal L_n`$ converge in total variation to the pushforward under the limiting map $\mathcal L$. Indeed $\mathcal L$ is onto even if one length fraction vanishes. With a fixed right inverse $B$ of $\mathcal L$, write $`\mathcal L_n=\mathcal L(I+B(\mathcal L_n-\mathcal L))`$. Invertible linear maps tending to the identity act continuously in $L^1$ on densities, by approximation by continuous compactly supported functions. Pushforward by the fixed map can only decrease the variation distance.

The limiting pushforward has density positive almost everywhere on $G$. Its two ends are uniform on the first contracting and last expanding sets up to constant factors. Its middle is the scaled sum of two independent uniform points in convex bodies, one rotated by the limit of $R^m$, which preserves that body. With both fractions positive, every interior point of the Minkowski sum is the sum of interior points and thus has positive convolution density. The boundary has volume zero. When one fraction vanishes the other uniform measure remains. The resulting neutral body is precisely $`\sum_i\lambda_i K_i`$.

Thus (4) forces $`|G\setminus G_n|\to0`$, by first restricting to where the limiting density is bounded below by any fixed positive threshold, then decreasing that threshold. Together with the upper count this proves the assertion on the chosen subsequence. The one-block case is the single alphabet theorem, so induction and subsequence extraction give (1) in full. The cell volume used in (1) is $`e^{-(n-1)H}n^{-b}\mathop{\mathrm{covol}}(\Lambda)`$.

## Prime reductions

Suppose the fixed weights are integral polynomials in $\theta$. Let $\theta$ reduce to $x$ modulo a prime $p$ at a degree-one place. Every nonzero difference of readings is an algebraic integer of log absolute norm at most $nH+d\ln(C n)$ with $d=[F:\mathbb Q]$ and $C$ depending on the alphabets. This follows by geometric bounds on each of the $n$ positions at every embedding. Hence if

~~~math
                       nH+d\ln(C n)<\ln p,
~~~

all equalities and counts hold in the prime cycle with the same digit polynomials evaluated at $x$. In particular the count applies at the full bit length for a fixed unit of log measure at most $1/100$ whenever such a reduction is used. The length limit is for fixed data. No starting length uniform in the field is proved.
