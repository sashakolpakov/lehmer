# Interwoven binary rows at one multiplier

## How overlapping rows contribute to one ordinary sum

Let $p$ be an $n$-bit prime, $n=2^j$, with $x$ of order at least $n$ modulo $p$. Put

~~~math
 A_n(x)=\sum_{i=0}^{n-1}\{0,x^i\},\qquad S=\ln|A_n(x)|,\qquad s=S/n .
~~~

Take [retained near-minimizers](independent-binary-readings-at-many-powers-of-one-multiplier.md#a-cartesian-product-inside-the-joint-image). Thus if $`s_j`$ minimizes $s$ at this length, take indices satisfying $`i^3s_i\ge j^3s_j`$ for $`j<i\le2j`$, with $`s_j\to0`$ and $`s\le(1+O(1/j))s_j`$. Write $\alpha$ for the lifted unit reducing to $x$, $d$ for its degree, $H$ for its log Mahler measure and $X=S-nH$. Put

~~~math
 K=\mathbb Q(\alpha),\qquad K_t=\mathbb Q(\alpha^t),\qquad
 e_t=[K:K_t],\qquad H_t=tH/e_t .
~~~

Use $r\ge1$ arithmetic progressions of sites

~~~math
     u_i+t_i a\quad (0\le a\lt m_i),\qquad
     I_i=[u_i,u_i+(m_i-1)t_i+1),\qquad 1\le i\le r,
~~~

where the strides and lengths are positive integers. The sites lie in $[0,n)$ and are pairwise disjoint across rows. Their containing intervals $`I_i`$ may overlap arbitrarily.

Partition the rows into groups. Each group $G$ has a single binary word, copied in order to all its rows, with the option of complementing any whole row. Different groups choose their words independently. Within each group require a common length, distinct strides and

~~~math
                         \sum_{i\in G} H_{t_i}\le c                    \tag{1}
~~~

for a sufficiently small absolute $c>0$. Different groups may reuse the same strides. Fix the complement choices throughout the proof. If all choices are allowed, each logarithm is between its maximum for fixed choices and that maximum plus $r\ln 2$, which is absorbed by the errors. Set every unused bit to zero. Let $B$ be the log number of attainable **tuples of row values**, and $Z$ the log number of distinct ordinary sums when these values are added modulo $p$. Let $D$ be the log of the largest number of attainable tuples giving one sum.

**Theorem.** If all $`e_{t_i}=1`$, then

~~~math
 \boxed{\begin{aligned}
       B&=H\sum_i |I_i|+O(rX),
       \\ Z&=H\left|\bigcup_i I_i\right|+O(rX),
       \\ D&=H\left(\sum_i |I_i|-\left|\bigcup_i I_i\right|\right)+O(rX).
 \end{aligned}}                                                       \tag{2}
~~~

In particular when $rX=o(S)$ each extra copy of an already covered interval costs its length times $H$ in the passage from the tuple to the sum, up to a total error $o(S)$. This explains the loss when combining the [codes on separate intervals](repeating-a-single-binary-word-on-disjoint-progressions.md#a-code-inside-the-ordinary-subset-sums) on disjoint sites with overlapping intervals.

There is a rank formula allowing degree losses. Put

~~~math
       q=\mathop{\mathrm{lcm}}_i t_i,\qquad F=\mathbb Q(\alpha^q),
       \qquad e=[K:F].
~~~

Cut the union of the intervals at every endpoint. For each resulting nonempty cell $C$ let

~~~math
       \rho_C=\frac1e\dim_F\left(\sum_{i:\ C\subseteq I_i}
                                        \alpha^{u_i}K_{t_i}\right),
       \qquad R=\sum_C |C|\rho_C .
~~~

Then without any bound on $q$,

~~~math
 \boxed{\begin{aligned}
       B&=H\sum_i |I_i|/e_{t_i}+O(rX),
       \\ Z&=HR+O(rd\ln n),
       \\ D&=B-HR+O(rd\ln n).
 \end{aligned}}                                                       \tag{3}
~~~

Thus the dimension used at a position is always at most one after normalization. In (2) one can take any $r=o(S/X)$ for error $o(S)$, and in (3) any $r=o(S/(d\ln n))$. Both thresholds tend to infinity. Within a single group, (1) itself bounds the number of rows by $c/H$ since $`H_t\ge H`$. With degree preservation the distinct strides even give $`|G|(|G|+1)H/2\le c`$. No sum of the budgets across independent groups is needed.

## Counting the row tuple before addition

We use the [powered factor bounds (3)–(5)](independent-binary-readings-at-many-powers-of-one-multiplier.md#the-cost-of-the-powered-factors). In particular $H\sim s$, $`0<X\ll S/\ln n`$, $d=o(X)$ and $d\ln n=o(S)$. Equalities between binary readings through length $n$ at $x$ and $\alpha$ coincide by the norm test. We use the same identification on individual rows and on their sums, since the sites are disjoint. Also $X\ll d\ln n$. Indeed the algebraic readings at conjugate $\gamma$ have modulus at most $`n\max(1,|\gamma|)^n`$. Distinct algebraic integers differ by at least one at some embedding by the nonzero integral norm. Packing balls of radius $1/2$ in the maximum embedding norm gives $S\le nH+d\ln(1+2n)$, counting each complex pair twice.

For every stride in (1) the log number of readings on a word of length $v\le n$ at $x^t$ is at most

~~~math
                               vH_t+O(X).                             \tag{4}
~~~

In fact the powered excess at $n$ is $`O(X b_t)`$ with $`b_t=(1+\ln t/\ln(1/s))/e_t=O(1)`$ since $`t\le ce_t/H`$. Use monotonicity and the [zonotope bound (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) for $`v\ge d/e_t`$ and the trivial bound below that length.

For a group of $k$ rows and length $m$, let $`B_G(v)`$ be the log number of distinct tuples on the given strides at word length $v$, omitting translations and complements which preserve the count. Put $`h=\sum_{i\in G} H_{t_i}`$. By the [fixed-list theorem (1)–(2)](independent-binary-readings-at-many-powers-of-one-multiplier.md#a-cartesian-product-inside-the-joint-image),

~~~math
                           B_G(n)\ge nh-O(k^{3/2}X).
~~~

Indeed its sum of weights is $O(k)$ and the degree error $O(kX)$ multiplies $h\le c$. Write $n=am+v$ with $`0\le v<m`$. Cutting into full words and a remainder gives

~~~math
          B_G(n)\le a B_G(m)+B_G(v)\le aB_G(m)+v h+O(kX)
~~~

by (4), since each later word contributes a coordinatewise dilation of the same tuple set. The largest stride is at least $k$, so $`(m-1)k<n`$ and $a\ge k/4$ as $k\le n$. Thus $`B_G(m)\ge mh-O(kX)`$, and (4) gives the reverse upper bound. Summing over groups proves both formulas for $B$, since $`0\le m_i H_{t_i}-|I_i|H/e_{t_i}\le H_{t_i}=O(1)`$.

## The sharper estimate at full degree

The log support on an ordinary interval of length $v$ is at most $vH+O(X)$ by (4) at stride one. Applying this to the connected components gives the upper bound for $Z$ in (2).

Fix a total sum. Reveal first all row readings except one per distinct maximal interval under containment. Pay at most $`H|I_i|+O(X)`$ per revealed row. The remaining intervals have strictly increasing left and right endpoints when sorted from left to right. For a current interval $[a,b)$ with next left endpoint $a'$, first prescribe its contribution on $[a',b)$ if $`a'<b`$. This costs at most $`(b-a')_+H+O(X)`$ by the ordinary interval bound. After subtracting this contribution, the current prefix and all later sites lie in two disjoint intervals. Their sum is fixed. The [two-block fiber estimate (1)](ordinary-binary-words-on-many-separated-blocks.md#the-cost-of-each-gap) leaves at most $\exp(O(X))$ choices for the prefix reading. The last row is determined.

The sum of the charged lengths is exactly the sum of the original interval lengths minus their union length. This bounds $D$ from above. Now $B\le Z+D$ gives both remaining lower bounds in (2).

## An integral comparison for the general rank

The following packing observation will be useful. Over each embedding $\tau$ of $F$ all $e$ extensions to $K$ give $\alpha$ the same modulus $`R_\tau`$, since $\alpha^q\in F$. Hence

~~~math
                 \sum_\tau \ln^+ R_\tau=H/e .
~~~

In an $F$-subspace of $K$ of dimension $h$, the log number of algebraic integers with modulus at most $`M\max(1,R_\tau)^\ell`$ in each extension of $\tau$ is at most

~~~math
                 \frac he\big(\ell H+d\ln(1+2M)\big)
                         \qquad (M\ge1,\ \ell\ge0).                 \tag{5}
~~~

Indeed the real space obtained by extending scalars from $\mathbb Q$ to $\mathbb R$ is a product of spaces of dimension $h$ over each real or complex place of $F$, using any $F$-basis. On each factor take the maximum of the extension moduli. Pack balls as before in the product maximum norm, counting the complex places twice. This proves (5).

There is a complementary count inside $F$. For every $\ell\ge0$ one has

~~~math
 \ln|\{z\in O_F:|\tau z|\le\max(1,R_\tau)^\ell\ \text{for all }\tau\}|
                    \ge (\ell H-O(d\ln n))/e ,                      \tag{6}
~~~

where $`O_F`$ is the ring of integers. The traces from $K$ to $F$ of $1,\alpha,\ldots,\alpha^{d-1}$ span $F$ over $\mathbb Q$ by surjectivity of trace. Pick a basis from them. Its entries in each embedding are at most $`e\max(1,R_\tau)^d`$ in modulus. In real and imaginary coordinates Hadamard bounds the log covolume of their integer span by $O((d/e)\ln n)+dH/e$. The box of half the radii in (6) has log volume at least $\ell H/e-O(d/e)$. Average its lattice count over translates, then subtract one chosen point from the others to obtain (6).

For a cell $C=[a,b)$, write $\ell=b-a$. Its contribution divided by $\alpha^a$ belongs to the $F$-space defining $`\rho_C`$ multiplied by $\alpha^{-a}$, is integral since $\alpha$ is a unit, and satisfies (5) with $M=n$. This gives $Z\le HR+O(rd\ln n)$ after summing over the cells.

### Independent choices on a basis in each cell

We construct an auxiliary set $\mathcal Y$ of tuples of algebraic integers, one coordinate per row. Initially all coordinates are zero. In each cell $[a,b)$, for each active row $i$ let $`0\le c_i<t_i`$ be the residue of $`u_i-a`$ modulo $`t_i`$. The list

~~~math
         \alpha^{a+c_i+t_i j},\qquad 0\le j<[K_{t_i}:F]=e/e_{t_i}
~~~

is an $F$-basis of $`\alpha^{u_i}K_{t_i}`$, since $`\alpha^{t_i}`$ generates $`K_{t_i}`$ over $F$. Choose a basis of the sum from all these lists. For each selected element add to its row coordinate the element times an independent choice from (6) at $\ell=b-a$. This is a comparison in $K$ only. The auxiliary powers need not be sites of the rows.

Within each cell the sum of the contributions determines its coefficients by linear independence. The log number of tuples of cell sums is therefore at least $HR-O(rd\ln n)$ by (6). Put

~~~math
                       A=\max_i t_i e/e_{t_i}.
~~~

We have $AH\le ce\le cd$ by (1). In any embedding above $\tau$, a cell sum has modulus at most

~~~math
                e R_\tau^a\max(1,R_\tau)^{b-a+A}.
~~~

Given the total, expose the cell sums from left to right. The difference of two possible current sums divided by $\alpha^b$ is integral. For $`R_\tau>1`$ its modulus is at most $`2eR_\tau^A`$. For $`R_\tau\le1`$ use the difference of the later sums instead, bounding the modulus by $4re$ since each later start is at least $b$. Formula (5) with $h=e$ bounds the log number of choices by $AH+O(d\ln n)=O(d\ln n)$ at each step. Thus for the addition map $f:K^r\to K$,

~~~math
                         \ln|f(\mathcal Y)|\ge HR-O(rd\ln n).        \tag{7}
~~~

### Transferring the count to the binary rows

Let $\mathcal X$ be the attainable row tuples at $\alpha$. We have $`\ln|\mathcal X|=B`$ and $`\ln|f(\mathcal X)|=Z`$ by the norm test. A coordinate of $\mathcal X+\mathcal Y$, divided by $`\alpha^{u_i}`$, is integral and lies in $`K_{t_i}`$. At each extension above $\tau$ its modulus is at most

~~~math
              (n+2re)\max(1,R_\tau)^{|I_i|+A}.
~~~

Indeed the cells used for row $i$ are inside $`I_i`$. Apply (5) with $`h=e/e_{t_i}`$ and multiply the coordinate bounds. Using the estimate for $B$ and $X\ll d\ln n$ gives

~~~math
          \ln|\mathcal X+\mathcal Y|
               \le \sum_i |I_i|H/e_{t_i}+O(rd\ln n)
               \le B+O(rd\ln n).
~~~

Translate a largest fiber in $\mathcal X$ by one representative of each value of $f(\mathcal Y)$. These translates are disjoint since their sums differ. Consequently $`D+\ln|f(\mathcal Y)|\le\ln|\mathcal X+\mathcal Y|`$. Using (7) and $B\le Z+D$ finishes (3).

Both formulas apply to the full family of tuples before restricting the words to any particular codes. Restriction can only reduce the ordinary support. In the indicated small-error regimes its log size is bounded above by $nH+o(S)$ even for many independent groups. The rank calculation therefore identifies the collisions that would have to be overcome in a proposed amplification. It does not imply a uniform positive lower bound for $s$.
