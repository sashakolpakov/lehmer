# Decoding with one unlabeled letter and unequal gaps

Suppose the receiver knows a sum of shifted letters in a prime field. One can omit the label on **any one letter**, chosen after the labeling rule has been fixed. The length of each remaining label is determined by the gap toward the omitted position. Their total cost agrees with the log of the largest fiber up to a vanishing fraction of the two-block loss per letter.

The labels can all be residues of one additive map into a cyclic group of order a power of two. At equal spacing this has a simple consequence for collisions. At least two positions in each collision have to be distinguished, even if the labels are independently multiplied by small integers and read with errors.

## The observation and the labels

Use the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform exponential growth. Let $p$ have bit length $n=2^j$ and let $y$ be the selected multiplier. Write

~~~math
 \begin{gathered}
 B=\left\{\sum_{i=0}^{n-1} b_i y^i:b_i\in\{0,1\}\right\},
 \quad S=\ln|B|,\quad Q=2S-\ln|B+y^n\cdot B|,\quad
 \rho=S/n,\quad T=\ln(1/\rho),\quad \Delta=Q\rho^{1/15}.
 \end{gathered}
~~~

Let $H$ be the log measure of the lifting unit. Allow all lists

~~~math
 1\le k\le\lceil 2/\rho\rceil,\qquad
 0=t_1\le\cdots\le t_k,\qquad t_kH\le\ln p-S.                          \tag{1}
~~~

In particular these include all lists in the [single-alphabet test (1)–(3)](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#the-transition-in-the-spacing) at spacings $g\ge n-Q/\rho$. Indeed with $R=\lfloor\ln(p)/\rho\rfloor$,

~~~math
 \ln p-RH\ge\ln p\,\frac{S-nH}{S}\asymp Q/\rho,
                 \qquad (S-gH)_+\ll Q.
~~~

For each list observe

~~~math
        Y(x)=\sum_{i=1}^k y^{t_i}x_i,\qquad x\in B^k .
~~~

Put $g_j=t_{j+1}-t_j$ and $`c_j=(S-g_jH)_+`$ for $1\le j<k$. Choose a position $b$ to receive no label. Assign each gap to its endpoint farther from $b$ in the path of positions. Thus the cost $w_i$ at a labeled vertex is

~~~math
               w_i=c_i\quad(i\lt b),\qquad
               w_i=c_{i-1}\quad(i>b).
~~~

**Theorem 1.** There is an absolute constant $C$ and one map $f:B\to\mathbb Z/2^L\mathbb Z$, with $f(0)=0$ and $L=\lceil (S+C\Delta)/\ln 2\rceil$, such that the data

~~~math
             Y(x),\qquad
             f(x_i)\bmod 2^{\ell_i}\quad(i\ne b),\qquad
             \ell_i=\left\lceil\frac{w_i+C\Delta}{\ln 2}\right\rceil     \tag{2}
~~~

determine $x$ for every list (1) and every $b$. The same map preserves all equalities of sums of at most $n$ members of $B$, allowing repetitions. Reduction to fewer bits gives nested partitions by keeping the low bits.

Let $N$ be the largest fiber size of $Y$, and let $C_{\min}$ be the minimum sum of the logarithms of the alphabet sizes among arbitrary separate encoders of the letters that permit decoding given $Y$. They may depend on the list. One can also require any prescribed position to be unlabeled. Uniformly,

~~~math
 \boxed{\displaystyle
 \sum_{j\lt k} c_j-O\left(k\Delta+\frac{kQ}{\ln(n/d)}\right)
    \le kS-\ln|Y(B^k)|\le\ln N
    \le C_{\min}\le\sum_{j\lt k}c_j+O(k\Delta),}                        \tag{3}
~~~

where $d$ is the degree of the lifting unit. The errors are $o(kQ)$. For an expression in the prime field alone, one may replace every $c_j$ in (3) by

~~~math
                        \left(S-\frac{g_j}{n}(S-Q)\right)_+
~~~

at total cost $O(kQ/T)$. Indeed $S-nH=Q+O(Q/T)$ and both expressions vanish at $g_j\ge 2n$ eventually.

## Choosing independent cuts of low cost

Let $\beta$ be the lifting unit, $K=\mathbb Q(\beta)$ and $O=\mathbb Z[\beta]$. For a $K$-subspace $V\subset K^k$ put

~~~math
            u_j(z)=\sum_{i\le j}\beta^{t_i} z_i,\qquad z\in V.
~~~

Use $u_k$ in a basis of the dual of $V$ if it is nonzero. Examine the internal cuts in increasing order of $c_j$, keeping $u_j$ whenever it increases the rank. Let $J$ be the cuts kept. This gives a basis because the successive differences of the rows give all coordinate forms up to nonzero scalars.

Suppose $V$ is contained in the extension to $K$ of a rational subspace $P\subseteq\mathbb Q^k$. Among the coordinate forms on $P$ other than coordinate $b$, greedily choose an independent set $I$ in **decreasing** order of $w_i$, taking one whenever it increases rank. Then

~~~math
                         \sum_{j\in J}c_j\le\sum_{i\in I}w_i .          \tag{4}
~~~

Indeed fix $s>0$ and factor the dual of $V$ by the span of $u_k$ and all the $u_j$ with $c_j<s$. The dimension left is the number of selected cuts costing at least $s$. Keep the path edges with $c_j\ge s$. On each connected component the sum of the weighted coordinate forms $\beta^{t_i}z_i$ is zero in this quotient, by subtracting the two boundary rows with $u_0=0$. All but one vertex in that component have been assigned an edge of cost at least $s$. Those vertices therefore span its coordinate forms in the quotient, including for an isolated vertex where the sole form vanishes. The dimension left is at most the rank of all such labeled coordinate forms on $P$, which is the number of $i\in I$ with $w_i\ge s$. Integrate over $s$ to prove (4).

This argument also allows any assignment with the same costs as a multiset on the labeled vertices for which every component at every threshold has at most one vertex without a label reaching the threshold.

## Counting possible collisions at a fixed rational pattern

Use the [bounds and metrics (5)–(6)](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction). In particular

~~~math
 \begin{gathered}
     \rho\gg(\ln j/j)^3,\quad H\sim\rho,\quad
     S/(j(\ln j)^2)\ll Q\ll S/j,\quad
     Q\ll d\ln n,\quad d\ll Q\rho^{1/3}/T,
     \\ d\ln n=o(S),\qquad n/d\le j^{O(1)},\qquad
     d\ln(ek)=o(\Delta),\qquad \ln(n/d)\gg T .
 \end{gathered}                                                       \tag{5}
~~~

Identify each member of $B$ with its lift in $O$. All equalities of sums of at most $n$ letters lift, since a nonzero difference at the unit has log absolute norm at most $nH+d\ln(2n^2)=o(n)$, too small for divisibility by $p$. Write $\mathfrak p$ for the kernel of reduction $O\to\mathbb F_p$ at $y$.

A nonzero difference tuple $z$ giving a collision belongs to the congruence lattice

~~~math
                  \Gamma=\{z\in O^k:u_k(z)\in\mathfrak p\}.
~~~

Use its [rational pattern](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#counting-rational-patterns), meaning the rational subspace $P\subseteq\mathbb Q^k$ cut out by all the rational linear relations between its entries. Then $r=\dim P$ is their rational rank. The independent coordinate forms on $P$ are exactly the independent entries of $z$ over $\mathbb Q$. The cited count gives at most $\exp(j^{O(1)})$ patterns, lists and choices of $b$ in all. This also covers all permutations of the edge costs among the labeled vertices. For the set $I$ in (4) write $r'=|I|$. We have

~~~math
                         r'\ge r-1,\qquad r'\ge1 .
~~~

The second inequality holds because a difference supported at just the omitted position cannot give a nontrivial collision in the prime field.

For a fixed pattern, list and assignment, the log number of possible difference tuples is at most

~~~math
                       \sum_{i\in I} w_i+O(r\Delta).                  \tag{6}
~~~

To see this take the Lewis metrics $M,N'$ on $O$ at widths $n,n+d$. Each difference has $M$-norm at most $\sqrt d$. The negative log covolume of $O$ in $N'$ is at most $S+O(\Delta)$ and multiplication by $\beta^j$ contracts from $M$ to $N'$ for $0\le j<d$. Restrict $\Gamma$ to the $K$-extension of $P$. At parameter $s=\frac12\ln(k/r)$ maximize $s$ times integer rank minus log covolume in $M$ on its sublattices. By the [invariant span construction](an-exterior-power-bound-at-independent-cuts-of-a-subset-sum.md#passing-to-every-sublattice-in-just-one-degree) this maximum is at most the objective in $N'$ on a sublattice with a $K$-span $V$ of dimension $m\le r$ in that extension.

For $m>0$ apply the [determinant bound (1)](an-exterior-power-bound-at-independent-cuts-of-a-subset-sum.md#the-determinant) using the cuts chosen in (4). The total row when present costs $\ln p-t_k H\ge S$. Thus the objective is at most

~~~math
        \sum_{j\in J} c_j+
           O\left(m\Delta+mds+md\ln(k/m)\right)
                \le\sum_{i\in I}w_i+O(r\Delta).
~~~

Here we used (5). Dimension zero needs no estimate. Scaling all lengths by $e^{-s}$ puts the difference tuples in the ball of radius $\sqrt{rd}$ in dimension $rd$, and turns the objective into negative log covolume. The [ball bound (2)](linear-equations-on-several-binary-words.md#counting-in-balls) adds only $O(rd)$, proving (6).

## One additive map to a finite cyclic group

Choose $f$ on the power basis of $O$ by independent uniform residues modulo $2^L$ and extend additively. Its restriction to $B$ has the required preservation of sums. We need the following uniform comparison with independent uniform residues. For any $r'$ rationally independent differences $z_i$, the joint law of their labels gives every event probability at most

~~~math
              \exp\left(r'\left(\ln(2n\sqrt{r'})+nH/d\right)\right)  \tag{7}
~~~

times the probability for independent uniform residues.

Indeed, let $G$ be the positive gcd of all order-$`r'`$ minors of their integral coordinate matrix in the power basis. By Smith normal form the image of the label map on these differences has index at most $G$ in the product of $r'$ cyclic groups. The law is uniform on the image. To bound $G$, apply the embeddings to the differences and select $r'$ rows giving a nonzero determinant $D$. Such rows exist by the invertible embedding matrix. Cauchy–Binet gives $D/G$ integral in the normal closure since the embedding matrix has algebraic integer entries. Thus $\ln G$ is at most the Galois average of $\ln|D|$. At a row with embedding $\sigma$ use the bound $2n\sqrt{r'}\max(1,|\sigma\beta|^n)$ for its length. Hadamard and transitivity on embeddings prove (7). Its log cost is $o(r'\Delta)$ by (5).

For a fixed nonzero tuple to escape detection all the entries in $I$ must have label zero modulo their respective $2^{\ell_i}$. By (7) this costs probability at most

~~~math
                    \exp\left(-\sum_{i\in I}w_i
                                -Cr'\Delta+o(r'\Delta)\right).
~~~

Use (6), $r\le2r'$ and choose $C$ sufficiently large. The remaining sum over all patterns and lists is bounded by $\exp(j^{O(1)}-\Delta)=o(1)$. This proves (2).

### Reading the labels with errors

Here is a stronger version with the same costs. For a residue $u$ modulo $N$ write $|u|_N$ for its distance from zero in the cycle. We may require that **every** collision of distinct tuples has some $i\ne b$ for which

~~~math
     \left|m\big(f(x_i)-f(x'_i)\big)\right|_{2^{\ell_i}}>e^\Delta
                     \qquad(1\le m\le e^\Delta,\quad m\in\mathbb Z).  \tag{8}
~~~

In fact among residues modulo $N$ the number taken by multiplication by $m$ to distance at most $D$ from zero is at most $2D+\gcd(m,N)$. Count the multiples of the gcd in that interval and multiply by the kernel size. Thus allowing any $m\le D=e^\Delta$ costs at most $3D^2$ possibilities per coordinate in $I$ instead of one. This costs $O(r'\Delta)$ in the union bound, absorbed by increasing $C$. For example any multipliers in that range can be used in the labeled positions with independent additive errors of absolute size less than $e^\Delta/2$, provided the receiver knows the multipliers.

## Matching the total cost by counting clusters

The last inequality in (3) follows from (2). Indeed the log alphabet sizes sum to at most $\sum_{j<k}c_j+O(k\Delta)$. The two middle inequalities follow by averaging and by counting the different label tuples required on a largest fiber.

For the converse split the ordered vertices at every edge with $c_j=0$. Consider one resulting interval of $\ell$ vertices and let $u$ be the distance between its extreme starts. We claim that its contribution to the sum has log support at most

~~~math
         S+uH+O\left(\Delta+d\ln(\ell+1)
                     +\frac{(1+\ln \ell)Q}{\ln(n/d)}\right).             \tag{9}
~~~

Indeed each internal gap is at most $S/H\le2n$ eventually. Translate the earliest start to zero. The sums are reductions of integral words of width $m=n+u\le 2\ell n$ with digits in $[0,\ell]$. Let $V(m)$ be the log volume of the real unit cube image modulo the minimal polynomial in its integral power basis. Adding disjoint half-open power basis cells to the distinct lifted sums puts them inside the image of $[0,\ell+1]^m$, since the first $d$ columns give the identity. This costs $d\ln(\ell+1)$ beyond $V(m)$, even for overlapping blocks.

Write $E(b)$ for the log volume of the first $b$ coefficient shifts of the minimal polynomial less $bH$. By [complementary minors (5)](lifting-masks-at-the-actual-log-support.md#estimates-from-the-minimum) and the [two-sided projection bound (23)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width),

~~~math
 \begin{gathered}
 V(m)=(m-d)H+E(m-d)+U_m+
       O\left(d(1+H+\ln(1+E(m-d)/d))\right),
 \\ U_m=\tfrac12\sum_{z}\ln^+\frac{\min(m,1/|\ln|z||)}d ,
 \end{gathered}
~~~

where $z$ runs over the conjugates and $1/0=\infty$. We have $E(n)\ll Q$ and $V(n)=S+O(\Delta)$ by [the ordinary volume estimate (4)](each-additional-derivative-costs-more-than-the-previous-one.md#an-error-smaller-than-one-second-difference). The [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
         E(m-d)-E(n-d)\ll d+\frac{(1+\ln \ell)Q}{\ln(n/d)} .
~~~

In particular $E(m-d)\ll Q$ since $\ln \ell=O(T)$ and $\ln(n/d)\gg T$. The projection error is $O(\Delta)$ by monotonicity of $d\ln(1+Q/d)$ in $d$ and the upper bound on $d$ in (5). Also $U_m-U_n\le (d/2)\ln(m/n)$. Subtract the formula for $V(n)$ to prove (9).

The main term of (9) equals $\ell S$ minus the sum of the internal $c_j$. The log size of the full sumset is at most the sum of the cluster log sizes. Since $1+\ln \ell\le \ell$ and all separating edges have zero cost, summation proves the first bound in (3).

## A finite test using one unlabeled position

All the following conditions use only the prime field and integers. Put $`S_*`$ equal to the minimum of $S$ at bit length $n=2^j$ over primes and multipliers of order at least $n$. For such primes and multipliers use the [finite near-minimum conditions](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#a-sufficient-collision-statement)

~~~math
           0\le S-S_*\le Q/10,\qquad
          \frac{S}{j(\ln j)^3}\le Q\le\frac{S\ln j}{j},
                    \qquad S\le\eta n .
~~~

Fix $\epsilon>0$ and put

~~~math
       N_0=2^{\lceil(1+\epsilon)Q/\ln 2\rceil},
       \quad D_0=\lfloor e^{\epsilon Q/3}\rfloor,\quad
       R=\lfloor\ln(p)/\rho\rfloor .
~~~

It would suffice to find $\eta,\epsilon>0$ such that for every sufficiently large $j$ and every eligible input above, each map $f:B\to\mathbb Z/N_0\mathbb Z$ fixing zero and preserving equal sums of $n$ letters admits the following configuration.

* There are starts $0=t_1<\cdots<t_k$ with gaps at least $n$ and $t_k+n\le R$, and two distinct tuples $x,x'\in B^k$ with $Y(x)=Y(x')$.
* At all but possibly one position $i$ there is an integer $1\le m_i\le D_0$ with
  $`|m_i(f(x_i)-f(x'_i))|_{N_0}\le D_0`$.

Indeed under failure of uniform growth the selected inputs eventually qualify. On these lists every $w_i\le S-nH=Q+O(Q/T)$. Repeat the proof of (8) directly with modulus $N_0$ and tolerance $D_0$. For each independent entry the probability bound in the uniform model is

~~~math
             3D_0^2/N_0\le 3\exp(-(1+\epsilon/3)Q).
~~~

The costs in (6) and (7) total at most $r'(Q+o(Q))$. Thus one map avoids every such configuration, simultaneously for every possible exceptional position. Equivalently each collision has at least two positions that stay separated under **all** the allowed multipliers. Proving the finite obstruction to such a map remains open.
