# Factoring a nonzero product of common returns

At the prefix where a largest fiber has half the log size of the word, **each individual nonzero product** of a fixed number of elements of the fiber has only $\exp(o(\ln|W|))$ ordered representations. The estimate also holds for the entire common signed set, for differences, and for bounded sums of such differences. The product may be chosen after inspecting these sets.

The two representations on opposite sides of a cut put the differences in a ball of log volume $\ln|W|+o(\ln|W|)$. We use this precision even when counting factors of a single prescribed product. At infinity we record the cost of constraints on conjugates one at a time. At finite primes we use minors of the power basis to control how much of a list of valuation constraints survives in the order. A random subset of these constraints handles products with large norms.

## A statement in the prime field

Assume failure of uniform exponential growth and take the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion). Use the [adjacent blocks in (9)](one-and-three-for-the-shifts-of-two-common-return-sets.md#a-shorter-test-with-two-adjacent-ordinary-blocks). Thus $p$ has bit length $n=2^j$, $B_s$ is the set of binary sums on the first $s$ powers of $y$ starting at one, and

~~~math
\begin{gathered}
 \rho=\frac{\ln|B_n|}n,\qquad
 v=\max\{1\le m\le n/2:\ln|B_{2m}|\ge3m\rho\},
 \quad B=B_v,\quad \tau=y^v,
 \\ U=(B-B)\cap\tau\cdot(B-B).
\end{gathered}
~~~

Let $W$ be the first coordinates of any largest fiber of $(a,b)\mapsto a+\tau b$ on $B^2$. Put $A=\ln|W|$. Recall $W-W\subseteq U$, $\ln|U|\sim A$ and $\ln|B|\sim 2A$.

**Theorem.** Fix positive integers $k,h$. For each $i=1,\ldots,k$ take $X_i\subseteq h(B-B)$ with

~~~math
                        X_i-X_i\subseteq 2hU .
~~~

Here an integer before a set denotes repeated addition. Uniformly in these choices,

~~~math
 \boxed{\displaystyle
 \max_{z\in\mathbb F_p^\times}
    \#\{(x_i)\in\prod_i X_i:x_1\cdots x_k=z\}
                              \le \exp(o(A)).}                        \tag{1}
~~~

One may use $W$, $U$, $W-W$ or $hU$ in any position. In particular all subsets $D\subseteq W$ with $|D|\ge |W|^\epsilon$ for fixed $\epsilon>0$ have

~~~math
      \ln|\{x_1\cdots x_k:x_i\in D\}|=k\ln|D|+o(A).
~~~

For $D=W$ or $U$ the same holds with $k=2$ for sums and differences of two squares,

~~~math
             \ln|\{x^2\pm y^2:x,y\in D\}|=2A+o(A).                   \tag{2}
~~~

Indeed at a nonzero difference the factors $x-y,x+y$ determine the pair, and their sets satisfy the assumptions of (1) with $h=2$ since $0\in B$ and $U$ is symmetric. The difference zero has at most $2|D|$ representations. Thus the total number of equalities $x^2-y^2=x'^2-y'^2$ is at most $\exp(2A+o(A))$. This is also the number for sums of two squares by exchanging terms, giving (2) by Cauchy–Schwarz.

## A ball for both blocks

Write $P$ for the selected lifting polynomial, $\beta$ for the unit, $O=\mathbb Z[\beta]$, $d=\deg P$ and $H=\ln M(P)$. We use the [prefix and shift estimates (4)–(9)](one-and-three-for-the-shifts-of-two-common-return-sets.md#the-two-lattices-for-the-four-sets). In particular

~~~math
                vH\sim A,\qquad d=o(A),\qquad
                   d\ln n+vH=o(n),\qquad \ln(v/d)=o(A/d).
~~~

All sets may be lifted to $O$. The assertion concerning differences also lifts, as do equalities of products of any fixed number of factors. Indeed in each comparison a difference is represented by a polynomial of width $O_{h,k}(v)$ and coefficient one-norm at most $O_{h,k}(v^k)$, so the log absolute norm of a nonzero value is $O_{h,k}(d\ln v+vH)=o(n)$. Vanishing in the field would force this norm to be divisible by $p$. The argument works unchanged for any fixed bound on the digits.

For $0\le t\le d$ integral use the [Lewis metric](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) at width $v+t$ and set

~~~math
        g_t(x)^2=\|x\|_{v+t}^2+\|\beta^{-v}x\|_{v+t}^2,
                      \qquad x\in O\otimes\mathbb R .
~~~

Each $X_i$ has diameter $O_h(\sqrt d)$ in $g_0$, by the two signed representations of each element of $U$. We will use

~~~math
                     -\ln\det_{g_t}O=A+o(A) .                        \tag{3}
~~~

For the upper bound the single metric at width $v+t$ gives negative log covolume $2A+o(A)$ by the prefix estimates. Passing to $g_t$ costs at least $vH$ by the expanding eigenvalues of $\beta^{-v}$, as in [the graph bound (6)](one-and-three-for-the-shifts-of-two-common-return-sets.md#counting-two-representations-at-a-distance). For the reverse, $U$ itself gives $\exp(A+o(A))$ points of $g_0$-norm $O(\sqrt d)$. By the [lattice ball estimate (2)](linear-equations-on-several-binary-words.md#counting-in-balls), the maximum negative log covolume of a sublattice of $O$ is at least $A-o(A)$. Both the identity and multiplication by $\beta$ contract from $g_t$ to $g_{t+1}$. By the [two contractions argument](lifting-masks-at-the-actual-log-support.md#growth-of-the-ranks) the greatest rank maximizer reaches an invariant rational span within $d$ steps. Irreducibility and saturation force the full lattice there. The change of log covolume on this graph over all $d$ steps is at most twice the single metric change, which is $o(A)$. Indeed the ambient map contracts on the orthogonal quotient too. This proves (3).

### Simultaneous constraints at the finite and infinite places

Use all embeddings $\sigma: \mathbb Q(\beta)\to\mathbb C$, with conjugate pairs counted twice. For nonnegative weights $q_\sigma$ equal on conjugate pairs define

~~~math
 g(q)^2(x)=g_0(x)^2+\sum_\sigma q_\sigma|\sigma x|^2,\qquad
 R(q)=\ln\frac{\det_{g(q)}O}{\det_{g_0}O}.
~~~

For a nonzero ideal $J$ of $O$ and one of the sets $X_i$, we obtain a bound uniform in both $q$ and $J$,

~~~math
 \ln\max\left(1,\#\{x\in X_i\cap J:
                   q_\sigma|\sigma x|^2\le1\ \text{for all }\sigma\}\right)
           \le (A-\ln[O:J]-R(q))_++o(A).                            \tag{4}
~~~

Subtract one point to obtain points of $J$ of $g(q)$-norm $O_h(\sqrt d)$. To use the same ball argument at step $t$, insert $g_t$ in place of $g_0$ and multiply $q_\sigma$ by $\max(1,|\sigma\beta|)^{-2t}$. Both contractions persist. The negative log covolume of $O$ in the new metric can increase by at most the change for $g_t$ plus $dH=o(A)$ over the $d$ steps. This follows by embedding the graph in the orthogonal sum of the original space and the weighted real embedding coordinates, omitting zero weights. The ambient map contracts, with these two changes as its total log volume loss. The restriction to $J$ has the same change as on $O$. Thus a maximizer reaches zero or the full ideal, which proves (4) by (3).

Put $`C=\ln|\mathop{\mathrm{disc}}P|`$. For $x\ne0$ write $s_x=\ln|N_{\mathbb Q(\beta)/\mathbb Q}(x)|$. At the specific weights $q_\sigma=|\sigma x|^{-2}$ the embedding determinant in the power basis gives

~~~math
                         R(q)\ge A+C/2-s_x+o(A).                     \tag{5}
~~~

Indeed the added metric alone gives covolume $\exp(C/2-s_x)$ by the Vandermonde determinant, with each complex coordinate weighted twice in the squared norm.

We can replace these $x$-dependent weights by **one of $\exp(o(A))$ choices**, decreasing $R(q)$ by at most $O(d)$ up to the threshold $A$. To see this, process the real places and conjugate pairs in a fixed order. At a place let $b$ be its increment in $R$ if included at its original weight with the preceding rounded choices. Round $b$ down to an integer, stopping the accumulated sum at $\lceil A\rceil$. Use the unique weight realizing that increment, zero for a zero increment, and set all later weights to zero after stopping. The increment is continuous, strictly increasing and unbounded with the weight by the determinant formula for a positive semidefinite addition of rank one or two. It is at least the increment with all previous weights unrounded, since decreasing the preceding positive matrix increases its inverse in positive semidefinite order. Thus the resulting $q'\le q$ satisfies

~~~math
                  R(q')\ge\min(A,R(q))-d.
~~~

The list of integers determines all chosen weights, and there are at most $\binom{\lceil A\rceil+d}{d}=\exp(o(A))$ lists since $d=o(A)$. Combining (4)–(5) gives, for instance, at most $\exp(o(A))$ nonzero $x\in X_i$ with $s_x\le C/2$. The argument also allows an ideal chosen independently for each list.

## A valuation bound without a maximal-order assumption

Fix a nonzero product $z$ in $O$ occurring in (1), put $S=s_z$ and write

~~~math
                 w_{\ell,\sigma}(x)=v_\ell(\sigma x)\ln\ell
~~~

for each rational prime $\ell$ and each embedding into an algebraic closure of $\mathbb Q_\ell$. Normalize $v_\ell(\ell)=1$. For a nonzero integral $x$ these are nonnegative with sum $s_x$. For nonnegative thresholds $b_{\ell,\sigma}$ of finite support let $J$ be the ideal defined by $w_{\ell,\sigma}(x)\ge b_{\ell,\sigma}$ for all entries, including zero in the ideal. For each prime put $`D_\ell=\{\sigma:b_{\ell,\sigma}>0\}`$. Then

~~~math
 \ln[O:J]\ge
   \sum_{\ell,\sigma} b_{\ell,\sigma}
    -\sum_\ell\sum_{\{\sigma,\tau\}\subseteq D_\ell}
                v_\ell(\sigma\beta-\tau\beta)\ln\ell .               \tag{6}
~~~

The second sum uses unordered distinct pairs. At all embeddings together this sum is $C/2$.

For the proof take an integral basis of $J$, and let $B$ be its coordinate matrix in the power basis of $O$. For a fixed prime evaluate its columns at the selected $m=|D_\ell|$ embeddings. Every maximal minor has valuation at least $\sum_{\sigma\in D_\ell} b_{\ell,\sigma}/\ln\ell$. The matrix of evaluations on the powers is recovered by right multiplication by $B^{-1}$. Its order-$`m`$ minors lose at most $v_\ell(\det B)$ in valuation, by complementary minors of the inverse and integrality of $B$. Take the first $m$ powers, whose evaluation determinant is Vandermonde. This proves (6) upon summation. In particular the pair cost can be restricted to just the selected embeddings even if some of the conditions define the same local ideal.

### Discarding small entries

Restrict attention to labels $(\ell,\sigma)$ with $w_{\ell,\sigma}(z)>0$. Write $L=\ln(A/d)$, which tends to infinity, and $b_0=\sqrt L$. The labels with weight less than $b_0$ have total weight

~~~math
                               o(A)+o(C).                             \tag{7}
~~~

Indeed the primes through $e^{L/2}$ contribute at most $d e^{L/2}\sqrt L=o(A)$. For larger primes, a label of such weight must be at a repeated residual root of $P$. At a simple residual root the lift lies in an unramified extension by Hensel's lemma, so a positive valuation is at least one. The number of labels at repeated roots for this prime is at most $`2v_\ell(\mathop{\mathrm{disc}}P)`$. In fact the Sylvester matrix of $P,P'$ has corank $\deg\gcd(P,P')$ modulo $\ell$, at least $\sum(e-1)$ over repeated residual roots of multiplicities $e$ in the algebraic closure. This bounds the determinant valuation from below and $e\le2(e-1)$ for these roots. Thus the total from large primes is at most $4C/\sqrt L$. This proves (7). Call the labels left over large. There are at most $S/b_0$.

## Counting factors

We argue by induction on the fixed number of factors. A single factor is determined. At a later step take the remaining nonzero target $z$ and let $k$ denote the number of factors still needed. Uniformly at all steps

~~~math
                S\le O_{h,k}(d\ln v+vH),\qquad
                       \ln(2+S)=o(A) .
~~~

The first inequality follows from the bounds on the native words, and the second from the size estimates above. All the factors in any decomposition have nonnegative log norms summing to $S$.

If $S\le C/2$, (4)–(5) and rounding already give at most $\exp(o(A))$ possibilities for any one factor. We treat the other cases with $C\le2S$. Fix $K_k=(24 k^2)^2$.

### Products of moderate norm

Suppose $S\le K_k A$. For a possible factor $x$ round $w_{\ell,\sigma}(x)$ down to a multiple of $\sqrt{b_0}$ on the large labels of $z$, and use zero elsewhere. By (7) and the number of large labels, the sum of these thresholds is at least $s_x-o(A)$. There are $\exp(o(A))$ possible lists. Indeed the number of labels is $O_k(A/b_0)$, and the sum in units of $\sqrt{b_0}$ is $O_k(A/\sqrt{b_0})$. Counting weak compositions suffices.

For the ideal of each list, (6) gives $\ln[O:J]\ge s_x-C/2-o(A)$. The corresponding rounded archimedean list from (5) has

~~~math
           R(q')\ge \min(A,A+C/2-s_x)-o(A).
~~~

The sum of the two costs is at least $A-o(A)$, using also $\ln[O:J]\ge0$. Equation (4) therefore leaves only $\exp(o(A))$ possible values of $x$ over all pairs of lists.

### Products of large norm

Suppose $S>K_k A$ and $C\le2S$. At least one factor $x$ has $s_x\ge S/k$. For each position we show that only $\exp(o(A))$ values can be such a factor. Call a large label eligible for $x$ when its weight in $x$ is at least $1/(2k)$ times its weight in $z$. The eligible labels have total weight in $z$ at least $S/(3k)$, by (7) and the bound $S/(2k)$ on the contribution of the ineligible large labels to $s_x$.

Choose a subset of the large labels independently with probability

~~~math
                      \delta=24 k^2 A/S<1/2
~~~

per label. Impose on every selected label the threshold $w_{\ell,\sigma}(z)/(2k)$, using zero on the others. The resulting ideal depends only on the sample and the target. For a given possible $x$, the probability of selecting no ineligible label is at least

~~~math
                 (1-\delta)^{S/b_0}\ge\exp(-O_k(A/b_0)).
~~~

Conditionally, the eligible labels are still sampled independently and $x$ belongs to the resulting ideal. The expected right side of (6) is at least

~~~math
              \delta S/(6k^2)-\delta^2 C/2\ge 3A .
~~~

The linear term comes from the eligible weight and the quadratic term from pairs selected together. Since the right side of (6) is always at most $S$, its conditional probability of being at least $A$ is at least $2A/S$. Thus each possible large factor belongs to a sampled ideal of log index at least $A$ with probability at least $\exp(-o(A))$. For every such ideal, (4) with zero archimedean weights gives at most $\exp(o(A))$ members of the prescribed set. Taking expectations proves the required bound on all possible large factors at that position.

In every case there are only $\exp(o(A))$ choices for one factor, allowing $k$ choices of its position. Cancel that nonzero factor in the field and apply induction. This proves (1).

The nonzero restriction is necessary for a set containing zero. The theorem excludes a fixed power of multiplicity even for one exceptional nonzero product at these balanced widths. Finding a construction that forces such multiplicity from the two simultaneous block representations would contradict the selected near-minima. The shift and product constraints alone have not given that construction.
