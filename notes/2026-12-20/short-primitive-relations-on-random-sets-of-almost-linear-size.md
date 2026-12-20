# Short primitive relations on random sets of almost linear size

## Statement at the original prime

Take a sequence of $n$-bit primes $p$ and multipliers $x$ of order at least $n$, with $n\to\infty$. Suppose some nonempty sets $I\subseteq[0,n)$ satisfy

~~~math
 \frac{1}{|I|}\ln\left|\left\{\sum_{i\in I}b_i x^i:b_i\in\{0,1\}\right\}\right|
 \longrightarrow 0 .
~~~

A signed relation has coefficients in $`\{0,1,-1\}`$ and vanishes at $x$. Its size is its support size. A nonempty relation is primitive if no nonempty proper subset of its support gives a relation with the inherited signs.

Fix $0<\epsilon<1$, $a>0$ and $L>0$. Take any prescribed $J\subseteq[0,n)$ of size $m\ge n^a$. Sample a uniform $k$-subset of $J$ with $1\le k\le m^{1-\epsilon}$. For any fixed integer $K>2(L+3)/\epsilon$ we have

~~~math
 \boxed{\displaystyle
 \Pr(\text{some primitive relation of size at least } K
           \text{ is sampled})=O(m^{-L}).}                         \tag{1}
~~~

Thus, outside this event, **every** collision is a disjoint union of relations of size less than $K$. Also the expected minimum number of deletions needed to make all binary sums distinct is $o(k)$, uniformly in $J,k$. If there is no relation of size less than $K$ in $J$, the original sample already has distinct sums with probability $1-O(m^{-L})$. At every sufficiently large input on the sequence one can choose a single residue class modulo a prime of order $(\ln n)^2$ to remove the short relations from the sampling pool at a polylogarithmic cost. The last section also constructs hypothetical inputs with vanishing binary rate on which this holds for every fixed $\epsilon,a,L$ and all $J$.

The proof allows $\epsilon$ to tend to zero with the input. In terms of the projection threshold $t\to\infty$ specified below, one may use

~~~math
 \epsilon=C_{a,L}\left(e^{-2t}+\frac{\ln\ln m}{\ln m}\right),
 \qquad K=\lceil 2(L+3)/\epsilon\rceil+1                              \tag{1a}
~~~

with a sufficiently large constant. In particular when $e^{2t}\ge\ln m$ the loss in sample size is just a power of $\ln m$.

The [quartic estimate](a-quartic-bound-for-signed-returns-by-two-contour-shifts.md#exact-separation-on-random-subsets-at-the-original-prime) gives exact separation without deletions at size $m^{3/4-\epsilon}$. To handle longer primitive relations, we combine nearby groups of terms, measuring proximity by a scalar product adapted simultaneously to all the groups that can be formed. We then sum over families of groups that cannot be combined further.

## A scalar product for short signed sums

We first work with a nontorsion algebraic unit $\beta$ with $0<H=\ln M(\beta)\le1/10$. All estimates below are independent of its degree and of the width $n$ unless explicitly stated otherwise. Let $U(v)$ be the real vector of the embeddings of $v\in\mathbb Q(\beta)$ over the conjugates of $\beta$ strictly inside the unit disk, taking real and imaginary parts for one member of each complex pair. Write $U(\beta v)=A U(v)$. The spectral radius of $A$ is less than one and $|\det A|=e^{-H}$. Each $U(v)$ with $v\ne0$ is cyclic for $A$, since in complex coordinates all entries are nonzero and the eigenvalues are distinct.

A shape $f$ of size $s<K$ consists of $s$ signed sites from $[0,n)$, starting at $0$ with sign $+1$, with $f(\beta)\ne0$ for the corresponding polynomial. A placement at $i$ with either overall sign represents $\pm\beta^i f(\beta)$. We will select a set of shapes called good, and a symmetric, translation invariant rule for when two placements form a strong pair. The rule ignores overall signs.

Use a real symmetric matrix $M$ of trace one with $M\succ0$ and $M-AMA^\top\succ0$, and use the scalar product with matrix $M^{-1}$. Then $A$ strictly contracts, with least singular value at least $e^{-H}$ since the product of the singular values is $e^{-H}$. For each $f$, set

~~~math
 w_{f,h}=A^h U(f(\beta)),\qquad h\in\mathbb Z .
~~~

The logarithm of its norm decreases strictly from $+\infty$ to $-\infty$ in steps of size at most $H$. Interpolate linearly to find its unique zero $`h_*(f)`$ and put $`p_f(h)=(1-|h-h_*(f)|)_+`$. These weights sum to one, are continuous in $M$ and are locally supported on finitely many indices. Every positive weight has $`e^{-H}\le\|w_{f,h}\|\le e^H`$.

The time of a placement $(f,i)$ using index $h$ is $i-h$. For two placements with indices $h,l$ put

~~~math
 R((f,i,h),(g,j,l))=
 \left|\left\langle w_{f,h}, A^{(j-l)-(i-h)}w_{g,l}\right\rangle\right|
 \quad\text{if } i-h\le j-l .
~~~

Otherwise exchange the placements. Put $\eta=1/(100K)$. Let $\psi$ be zero on $[0,\eta/2]$, one on $[\eta,\infty)$ and linear in between.

Give the singleton weight $\theta_f=1$. For any other shape take all unordered bipartitions of its sites into nonempty parts whose values are both nonzero at $\beta$. Each part has an inherited placement $(g,i)$ or $(b,j)$ after normalizing its overall sign. Set

~~~math
 \theta_f=\min\left(1,\sum_{\text{bipartitions}}
 \theta_g\theta_b\sum_{h,l}p_g(h)p_b(l)
      \psi\big(R((g,i,h),(b,j,l))\big)\right),\qquad
 N_s=\sum_{|f|=s}\theta_f .
~~~

These are continuous by induction. We choose $M$ so that

~~~math
 F(M)=\sum_{s\lt K}\sum_{|f|=s}\frac{\theta_f}{1+N_s}
      \sum_h p_f(h)\sum_{j\ge0} A^j w_{f,h}w_{f,h}^{\top}(A^j)^\top
       \preceq \frac{C K}{H} M                                      \tag{2}
~~~

for an absolute $C$, summing over positive sizes.

Indeed, $G=\sum_{j\ge0}A^j(A^j)^\top$ exists and $G-AGA^\top=\mathrm{Id}$. Since $`\mathop{\mathrm{tr}}M=1`$, the Euclidean norms of the contributing vectors $w_{f,h}$ are at most $e^H$. Thus $`\mathop{\mathrm{tr}} F(M)\le C_0`$ for some finite $C_0$ depending on $A,K$, and $F$ is continuous by locally uniform convergence. For $\tau>0$ the normalized map

~~~math
           M\longmapsto\frac{F(M)+\tau G}{\mathop{\mathrm{tr}}(F(M)+\tau G)}
~~~

maps the compact convex set of positive semidefinite trace-one matrices with

~~~math
             M-AMA^\top\succeq
                 \frac{\tau}{C_0+\tau\mathop{\mathrm{tr}} G}\,\mathrm{Id}
~~~

into itself. This set contains $`G/\mathop{\mathrm{tr}}G`$, and every member is positive definite. By Brouwer there is a fixed point $cM=F(M)+\tau G$ with $`c=\mathop{\mathrm{tr}}(F(M)+\tau G)`$.

Let $\tau$ decrease to zero along a subsequence on which the fixed points converge. If the limit is singular, its image is a proper $A$-invariant subspace by $AMA^\top\preceq M$. It contains no $w_{f,h}$ by cyclicity. For each fixed $f,h$ the scalar product norm therefore goes to infinity, as seen by pairing with a vector in the kernel of the limiting matrix. Hence $`h_*(f)\to+\infty`$, and the contributing $w_{f,h}$ go to zero in Euclidean norm. At this stage $n$ is fixed, so the finite set of shapes gives $c\to0$.

If the limit is invertible, subtract the $A$-conjugate of the fixed point identity and take trace against $M^{-1}$. This gives

~~~math
 c(1-e^{-2H})\le c\mathop{\mathrm{tr}}(\mathrm{Id}-M^{-1}AMA^\top)
 \le K e^{2H}+\tau\mathop{\mathrm{tr}} M^{-1}.
~~~

The first inequality uses $\sum(1-\sigma_i^2)\ge1-\prod\sigma_i^2$ for the singular values in the chosen metric. In either case some fixed point has $c\le CK/H$, proving (2).

## Counting the pairs

Fix the matrix in (2). For any vector $w$ of norm at most $e^H$ and each $b<K$, testing (2) on $M^{-1}w$ gives

~~~math
 \sum_{|g|=b}\theta_g\sum_l p_g(l)
         \sum_{j\ge0}|\langle w,A^j w_{g,l}\rangle|^2
         \le \frac{C K}{H}(1+N_b).                                 \tag{3}
~~~

It follows that for $2\le s<K$,

~~~math
 N_s\le\frac{C K}{H\eta^2}\sum_{a+b=s}N_a(1+N_b).
~~~

Indeed orient each partition by increasing time for each choice of indices. Given the two shapes, indices and nonnegative time difference, the relative placement is fixed, and the parent is determined up to at most two relative signs. Bound $\psi(R)$ by $4R^2/\eta^2$ and apply (3) with the earlier vector, then sum its weights. In particular $1+N_s\le (C K^3/H)^s$. Indeed for $s\ge2$ we can majorize $1+N_s$ by the convolution of $1+N$ with itself times $C K^3/H$. Iterating from $1+N_1=2$ gives at most $2^s(C K^3/H)^{s-1}$ times the Catalan number of index $s-1$, which is at most $4^{s-1}$.

Now use a single index $h_f$ with $p_f(h_f)\ge1/2$ for every shape. Write $w_f=w_{f,h_f}$ and use these indices for all times and values of $R$. Call a shape good when $\theta_f\ge 4^{1-|f|}$ and a pair strong when $R\ge\eta$. The singleton is good. Two disjoint good placements forming a strong pair, of combined size below $K$ and nonzero combined value at $\beta$, give a good parent for either choice of signs yielding nonzero value. Indeed the inherited partition contributes at least one fourth the product of the two weights.

Let $V$ consist of all good placements supported on $J$ with overall sign positive. Declare two distinct vertices in conflict when their supports intersect or they form a strong pair. For $B=C K^5/H$ with an absolute $C$, and each $1\le b<K$, we have the following bounds.

* There are at most $m B^b$ vertices of size $b$, and each vertex has at most $B^b$ neighbors of size $b$.
* For each $v\in V$, the sum of $R(v,w)^2$ over all vertices $w$ of size $b$ at times at least that of $v$ is at most $B^b$.

In these bounds the exponent $b$ is independent of the size of $v$. The number of good shapes of size $b$ is at most $4^{b-1}N_b$. Each has at most $m$ placements and at most $K$ covering any given site, which controls overlaps. The squared sum follows from (3) by the lower bounds for the chosen weights. This also bounds the number of later strong neighbors after division by $\eta^2$.

For the sharper dependence on $H$, write

~~~math
 E_b=(C_0 K/H)(C_0 K^3/H)^{b-1}.
~~~

By the Catalan bound with exponent $b-1$ and (3), the later squared sum, including simultaneous placements and the vertex itself when applicable, is at most $E_b$. We must bound **all earlier strong neighbors of size $b$ together**. Fix the later vertex of shape $f$. Write the $q$ earlier neighbors as pairs $(g,j)$ of their shape and their nonnegative time difference to the fixed vertex. Put $`T=A^*`$ in our metric and use the vectors

~~~math
   V(g,j)=\left(T^j w_g,\ D T^{j-1} w_g,\ D T^{j-2}w_g,\ldots,Dw_g,0,\ldots\right),
 \qquad D=(\mathrm{Id}-T^*T)^{1/2},
~~~

with only the first component present when $j=0$. For $j\ge l$ the scalar product with $V(h,l)$ telescopes to $\langle w_g,A^{j-l}w_h\rangle$. This is exactly the signed scalar product used to test the pair of placements. Thus the Gram matrix of these $q$ vectors has squared Frobenius norm at most $2q E_b$, by summing its upper triangle in time order. Pair each vector with $(w_f,0,\ldots)$. The readings have modulus at least $\eta$. Hence

~~~math
                  q\eta^2\le e^{2H}\sqrt{2q E_b}.
~~~

This proves $q\le C K^4 E_b\le B^b$, as required. Counting one shape at a time would lose a further power of $1/H$ per extra site.

## A positive polynomial for families without conflicts

For any subset $W$ of $V$ and activities $q_v$ write

~~~math
 D_W(q)=\sum_{\substack{S\subseteq W\\ S\text{ has no conflicts}}}
                 \prod_{v\in S}q_v,\qquad
 G_W(y)=D_W\big((2u^{s_v}\cos y_v)_{v\in W}\big),
~~~

where $s_v$ is the size of the placement and $0<u<1$. Assume $(1+B)\sqrt u$ is sufficiently small. Then $G_W$ is positive on real angles, and for real vectors $y,d$ and $T>0$ with $\max_v T|d_v|\le\tfrac12\ln(1/u)$,

~~~math
 |G_W(y+iTd)|\le G_W(y)\,
               \exp\left(C T^2\sum_{v\in W}u^{s_v/2} d_v^2\right).     \tag{4}
~~~

Here are the details. For complex $|q_v|\le 2e u^{s_v/2}$ all $D_W$ are nonzero and

~~~math
 \left|\frac{D_W}{D_{W\setminus\{v\}}}-1\right|
 = |q_v|\left|\frac{D_{W\setminus N[v]}}{D_{W\setminus\{v\}}}\right|
 \le 2|q_v| ,
~~~

where $N[v]$ contains $v$ and its neighbors. Induct on $|W|$ by deleting neighbors one by one, using $\prod_{b=1}^{K-1}(1-4e u^{b/2})^{-B^b}\le2$ since $\sum_{b\ge1} B^b u^{b/2}=O(B\sqrt u)$. Real positivity follows by continuity from zero activities. Within complex coordinate distance one of the segment from $y$ to $y+iTd$ the activities and their individual derivatives have modulus at most $2e u^{s_v/2}$. Thus

~~~math
 \left|\partial_{y_v}\ln G_W\right|
 =\left|(\partial_{y_v}q_v)\frac{D_{W\setminus N[v]}}{D_W}\right|
 \le C u^{s_v/2} .
~~~

At each point of the segment the absolute sum in row $v$ of the Hessian of $\ln G_W$ is at most $C u^{s_v/2}$. In fact apply the one-variable Cauchy derivative bound to this logarithmic derivative along a complex direction of sup norm one, choosing the phases to align all entries of its row. Symmetry and $2|d_v d_w|\le d_v^2+d_w^2$ bound the absolute quadratic form in $d$ by $C\sum u^{s_v/2}d_v^2$. The first derivative of the real log modulus along the segment vanishes at the real starting point. Integrating twice proves (4).

For $v=(f,i)$ put $\xi_v=\beta^i f(\beta)$ and $e^{iy_v}=\chi(\xi_v)$ for a Haar character $\chi$ of the discrete additive group $\mathbb Z[\beta]$. Set $Z_W(u)=\mathbb E G_W(y)$. This counts signed families without conflicts returning to zero at $\beta$, with weight $u$ per site. In particular it increases under inclusion of $W$.

Order vertices by increasing time, breaking ties arbitrarily. If $v$ is first in $W$, let $W'=W\setminus N[v]$ and define an additive real functional by

~~~math
 D(\xi)=\frac{\langle w_f,A^{-(i-h_f)}U(\xi)\rangle}{\|w_f\|^2}.
~~~

One has $D(\xi_v)=1$, whereas $d_w=D(\xi_w)$ for $w\in W'$ satisfies $|d_w|\le e^{2H}\eta$ and $\sum u^{s_w/2}d_w^2\le e^{4H}\sum_{b\ge1}B^b u^{b/2}\le C B\sqrt u$. Take $T=K\ln(1/u)$. For each sign,

~~~math
 \mathbb E\, e^{\pm i y_v}G_{W'}(y)
     = e^{-T}\mathbb E\, e^{\pm i y_v}G_{W'}(y\pm iTd).
~~~

This identity follows just by expanding the finite sum. Every surviving term has total signed label zero and hence total $D$-value zero. Applying (4), then deleting $v$ in the polynomial, gives

~~~math
 Z_W(u)\le Z_{W\setminus\{v\}}(u)
  +2u^{s_v}u^K\exp(C\sqrt u\,T^2 B)\,Z_{W'}(u).
~~~

Consequently when $`\sqrt u\,T^2 B=o(1)`$ and $(1+B)\sqrt u=o(1)$, using $\sum_{v\in V}u^{s_v}\le 2mBu$ we obtain

~~~math
                  \ln Z_V(u)\le 8mB u^{K+1}.                        \tag{5}
~~~

## Returning to the finite cycle

Use the [common lift](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) from $I$, as in the [transfer for the quartic estimate](a-quartic-bound-for-signed-returns-by-two-contour-shifts.md#exact-separation-on-random-subsets-at-the-original-prime). This gives a unit $\beta$ reducing to $x$ with $H\to0$, and a projection $\Pi$ on the modular relation lattice with the following properties.

* Equal projections determine equal readings at $\beta$.
* The projections of modular relations supported on $J$ form a lattice of rank at most $m$ which becomes weakly stable upon rescaling by $e^{-t}$ for some $t\to\infty$.

The [degree estimate](../2026-12-18/power-bounds-for-the-rank-at-the-first-change-of-slope.md#how-many-parameters-a-small-slope-allows) gives $H^{-1}\ll(\ln n)^3$, so for both fixed parameters and (1a), $K=O_L(\ln m)$ and $B\le (\ln m)^{C'}$ for some absolute $C'$ and sufficiently large $m$. Set $z=m^{-\epsilon}$ and $u=\sqrt z$. We have $T=K\ln(1/u)=O_{K,L}(\ln m)$ for fixed parameters and $T=O_L(\ln m)$ in (1a). In both cases for sufficiently large inputs, taking the constant in (1a) large enough,

~~~math
   B^2 z=o(1),\qquad \sqrt u\,T^2 B=o(1),\qquad
   K\lt e^{2t},\qquad \epsilon e^{2t}/(4\pi e)>L+2.
~~~

Thus (5) applies.

Let $Z_x(z)$ count signed families of vertices of $V$ without conflicts returning to zero at $x$, weighted by $z$ per site, including the empty family. Each family gives a signed word $c$ with $`\|c\|^2=\sum s_v`$ since its supports are disjoint. Bound its weight by

~~~math
        u^{\|c\|^2}\exp\left(-\tfrac12\ln(1/z)\|\Pi c\|^2\right).
~~~

For a fixed projection the total of the first factors is at most $Z_V(u)$. All such families have the same reading at $\beta$, and the corresponding Fourier coefficient of $G_V$ is bounded by its constant coefficient by real positivity. Counting a word multiple times through distinct families causes no problem since the polynomial also counts these multiplicities. Summing the second factor by the [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) gives

~~~math
            \ln Z_x(z)\le 8mB u^{K+1}
                      -m\ln(1-z^{e^{2t}/(4\pi e)}).
~~~

In particular $Z_x(z)-1=O(m^{-L})$. Any prescribed $s$ sites are all sampled with probability at most $(k/m)^s\le z^s$, so the probability of sampling a nonempty such family is $O(m^{-L})$.

Now start with a sampled primitive relation of size at least $K$, treating its signed sites as singleton placements. Repeatedly merge any strong pair. If their joint size is below $K$, this proper part of the relation has nonzero value at $x$ by primitivity, hence also at $\beta$. The merged placement is good. If a pair of combined size at least $K$ is encountered, the sample contains a disjoint strong pair from $V$ covering at least $K$ sites. This has probability at most $m\sum_{s\ge K} s(Bz)^s=O(m^{-L})$ by the degree bound, since at most $mB^{b+c}$ ordered conflicting pairs have sizes $b,c$ and $Bz\le\sqrt z$. Otherwise the merging terminates with a nonempty family without conflicts returning at $x$, already counted above. This proves (1).

For a primitive relation of size less than $K$, the projection vanishes for all sufficiently large inputs. Indeed its length is at most $\sqrt K$, and the shortest nonzero projected vector has length at least $e^t$. Thus this relation vanishes at $\beta$. It always merges to a final strong pair. At any stage take the earliest remaining placement and its functional $D$ above. In the absence of a strong pair, every other signed term contributes less than $e^{2H}\eta$ in modulus, so fewer than $K$ others cannot cancel the first contribution of modulus one. As before every proper merge is good. The last two placements therefore form a disjoint strong pair in $V$ with union equal to the support.

Delete one site from every sampled disjoint strong pair of combined size less than $K$, and on the exceptional event in (1) delete the whole sample. The expected number deleted is at most

~~~math
       m\sum_{s\ge2} s(B k/m)^s+O(km^{-L})=o(k).
~~~

Every relation contains a primitive one, so the surviving positions have distinct binary sums. The same argument shows that each site lies in at most $(C K/H)^{C K}$ possible supports of short primitive relations, since one vertex of the final pair covers that site.

## Exact separation on one residue class at every input

Fix $a,\epsilon,L$ as above. At every sufficiently large input on the sequence there is a prime $q$ in $[(\ln n)^2,2(\ln n)^2]$ with the following property. For **any** prescribed $J$ of size $m\ge n^a$ choose its largest residue class $J'$ modulo $q$ and sample $k\le m^{1-\epsilon}$ sites uniformly there. The probability that the sample has all binary sums distinct is at least $1-O(m^{-L})$. The same works for any class with at least $m/(2q)$ sites.

Indeed choose $q$ so $\beta^q$ preserves the degree $d$ of $\beta$. To see existence, let $r=[\mathbb Q(\beta):\mathbb Q(\beta^q)]\le q$. Primes with $r=q$ divide $d$. When $1<r<q$ the relative norm of $\beta$ has the form $\beta^r\zeta$ for a $q$-th root of unity $\zeta$ in $\mathbb Q(\beta)$. This root must be nontrivial since otherwise Bézout gives $\beta\in\mathbb Q(\beta^q)$. The cyclotomic fields for all such odd primes have compositum of degree equal to the product of the $q-1$, at most $d$. Thus only $O(\ln n)$ primes drop degree, and the prime number theorem supplies the choice.

Put $m'=|J'|\ge m/(2q)$. Eventually $m'\ge n^{a/2}$ and $m^{1-\epsilon}\le (m')^{1-\epsilon/2}$. Apply (1) to $J'$ with $a/2,\epsilon/2,2L$ and the corresponding fixed $K$. Any modular relation below this size lifts to $\beta$ by the shortest projected vector bound above. Factoring out the first power gives a signed relation of size below $K$ at $\beta^q$. By the [division-line bound (4)](../2026-12-11/a-bounded-arity-collision-controls-the-degree-at-every-common-stride.md#an-exponent-bound-on-the-entire-rational-division-line),

~~~math
                  qH=\ln M(\beta^q)\le J_{K,1}H ,
~~~

which is impossible for large $n$. Thus the probability of a collision is $O((m')^{-2L})=O(m^{-L})$. The same choice of $q$ works for every fixed $\epsilon$ eventually, so one may diagonalize to obtain size $m^{1-o(1)}$.

## Exact separation along selected inputs

Suppose uniform exponential growth fails. As in the [strict record construction](../2026-12-19/disjoint-translates-of-the-whole-binary-set-at-a-fixed-integer-weight.md#proof-of-the-fixed-stride-criterion), take nontorsion units $\alpha$ with $H_0=\ln M(\alpha)\to0$ at strict degree records. All their positive powers preserve degree. Choose integers $v\to\infty$ with $vH_0\to0$, and put $\gamma=\alpha^v$. Then $\ln M(\gamma)=vH_0$. For each fixed $K$, eventually $\gamma$ satisfies no nonzero signed relation of size below $K$ at any width. Otherwise the [division-line bound (4)](../2026-12-11/a-bounded-arity-collision-controls-the-degree-at-every-common-stride.md#an-exponent-bound-on-the-entire-rational-division-line) gives $vH_0\le J_{K,1}H_0$.

For each $\gamma$ choose an arbitrarily large prime $p$ with a reduction $x$ of $\gamma$ by the [degree-one prime argument](../2026-12-19/one-near-minimum-with-all-root-degrees-and-a-moving-cutoff.md#the-prime-count-with-changing-field-and-modulus), with bit length $n$ large enough that $d\ln(3n)=o(n)$ along the sequence, where $d$ is its degree. Every nonzero signed reading at $\gamma$ of width at most $n+1$ has log absolute norm at most $d\ln(3n)+n vH_0<\ln p$, so cannot vanish at $x$. This includes $\gamma^r-1$ for $1\le r\le n$. The [embedding box estimate](../2026-12-19/the-height-for-splitting-a-binary-return-by-residue-classes.md#the-common-lift-and-the-cost-of-a-list-of-classes) gives log binary support at most $n vH_0+O(d\ln(3n))=o(n)$.

Thus the hypotheses of (1) hold with $I=[0,n)$, and on this one sequence the exception for relations below $K$ disappears for every fixed $K$. In particular one can let $\epsilon$ decrease sufficiently slowly to zero by diagonalization and obtain exact separation with probability tending to one at sample size $\lfloor n^{1-\epsilon}\rfloor$. This still allows the fraction sampled to tend to zero. The argument supplies no absolute positive sampling density.
