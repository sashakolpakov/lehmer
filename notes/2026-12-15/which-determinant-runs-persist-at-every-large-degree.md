# Which determinant runs persist at every large degree

Let $A=59/50$ and $B=237/200$. For each monic irreducible nontorsion unit polynomial $P$, count the positive integers $j$ for which $A<M(P)^j<B$. Let $S$ be the supremum of these counts, allowing infinity. There is a sequence $s_D$ defined by finite rational determinant comparisons alone such that

~~~math
                       0\le s_D\le S,\qquad \lim_{D\to\infty}s_D=S .
~~~

If $S$ is finite the sequence is eventually exactly $S$. If the uniform gap fails, $s_D$ tends to infinity through **every** integer degree. An upper bound $C$ on any unbounded subsequence gives the global inequality $M\ge (237/236)^{1/(C+1)}$. The existence of such a bounded subsequence remains open. For the two infinite input families in the previous calculation, the new comparisons yield zero at every degree, including after cyclotomic padding. [Original run statistic and restricted census](consecutive-rational-determinants-in-one-fixed-interval.md)

## An upper bound even when powers merge

For a monic integer polynomial $H$ of degree $D$, write $R_k(H)=\Delta_k(H)/\Delta_{k-1}(H)$ for the ratio of the coefficient Gram determinants of its shifts. Let the distinct complex roots have multiplicities $e_i$, with $e=\max_i e_i$. Put $N=k+D$. Then

~~~math
        0\le \tfrac12\log R_k(H)-\log M(H)
          \le \frac{D-1}{k}\log M(H)+\frac{\sum_i e_i^2}{2k}\log N
          \le \frac{D-1}{k}\log M(H)+\frac{De}{2k}\log N .
~~~

For the determinant bound take the $N$ coefficient rows of $T^\ell\bmod H$, $0\le\ell<N$, in the basis $1,T,\ldots,T^{D-1}$, forming a matrix $V$. The monic division identity for complementary minors gives $\det(V^{\mathsf T}V)=\Delta_k(H)$, including repeated roots. Multiply $V$ on the right by the $D$ by $D$ matrix of evaluations at the roots and their divided derivatives of orders $0,\ldots,e_i-1$. The resulting column at $(\alpha_i,t)$ has entries $\binom{\ell}{t}\alpha_i^{\ell-t}$, with zero for $\ell<t$. Its norm is at most $N^{t+1/2}\max(1,|\alpha_i|)^{N-1}$. The squared absolute determinant of the evaluation matrix is at least one. In fact, if $H=\prod_u H_u^{m_u}$ is its factorization into distinct monic irreducibles, the confluent Vandermonde identity gives exactly

~~~math
       \prod_u |\mathop{\mathrm{disc}}(H_u)|^{m_u^2}
       \prod_{u\lt v}|\mathop{\mathrm{Res}}(H_u,H_v)|^{2m_um_v}.
~~~

These are nonzero integers. Hadamard's inequality and $2\sum_{t=0}^{e_i-1}(t+1/2)=e_i^2$ give $\Delta_k(H)\le M(H)^{2(N-1)}N^{\sum_i e_i^2}$. The successive Gram ratios decrease, and each is at least $M(H)^2$ by Jensen and the variational formula. Thus $R_k(H)\le\Delta_k(H)^{1/k}$ proves the estimate. [Complementary minors and the variational bound](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices) · [Divided derivatives in the confluent determinant](../2026-12-14/a-confluent-determinant-bound-for-the-logarithmic-degree-weight.md#the-determinant-with-multiplicities-on-prime-powers-of-the-slope)

There is a consequence for the original **unmodified** run test. At all sufficiently large degrees and for every input capable of hitting, its hits form one interval of indices and its run length differs by at most one from the number of $j$ with $A<M(P)^j<B$. Indeed let $D=\deg P$, $h=\log M(P)$, $a=\log A$, $b=\log B$, and $k=D^2$. In the power characteristic polynomial $P_j$ the multiplicity is at most $j$, because $P$ is squarefree and the $`j`$th-power map has at most $j$ preimages per nonzero value. At all indices with $jh<b$ the displayed estimate bounds $\tfrac12\log R_k(P_j)-jh$ between zero and

~~~math
     E_D=\frac{(D-1)b}{D^2}
           +\frac{b\,\log^3(3D)\log(D^2+D)}{4D}.
~~~

Here $j<b/h<(b/2)\log^3(3D)$ by Voutier. This also gives $E_D/h\to0$ uniformly. Hence for large $D$ the readings strictly increase over those indices, and no later index hits by the lower Gram bound. Only an index with $a-E_D\le jh\le a$ can be added to the native count, and only one with $b-E_D\le jh<b$ can be lost. Each strip has width less than $h$. This proves the claim, including when the native count is zero or an endpoint is approached as the degree varies. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

## The rational test at degree D

For each $D\ge2$ enumerate the monic squarefree unit polynomials $H$ of degree $D$ with $|H_i|\le B\binom Di$ and exactly one irreducible noncyclotomic factor. This list can be formed by integer factorization and cyclotomicity tests. Let $H_j$ be the characteristic polynomial of the $`j`$th power of the companion matrix. Put $k=D^2$, $N=k+D$ and let $t_D$ be the least integer with $2^{t_D}\ge3D$. Use indices $1\le j\le\lceil t_D^3/10\rceil$ and write $r_j=R_k(H_j)$. Retain an index if both of the following hold:

~~~math
                  r_j\lt B^2,\qquad
                  r_j^k>A^{2k}\, B^{2(D-1)}\, N^{Dj}.
~~~

Take $s_D$ to be the largest run of consecutive retained indices of one input for which the readings are pairwise distinct, or zero if there is none. Clearing powers of the rational denominators gives integer comparisons. If $P$ is the noncyclotomic factor of $H$, then $M(H_j)=M(P)^j$, with all multiplicities retained. The first comparison implies $M(H_j)<B$. The upper Gram bound with $e\le j$ now gives $r_j^k\le M(H_j)^{2k}B^{2(D-1)}N^{Dj}$. Thus each retained index has $A<M(P)^j<B$. This proves $s_D\le S$ in every degree. A native index always falls inside the finite search whenever $\deg P\le D$, since $j<(\log B)\log^3(3D)/2<t_D^3/10$.

Conversely fix any $P$ of degree $d$ contributing at least one index. It has $M(P)<B$. For every $D>d$ the polynomial

~~~math
                         H=(T^{D-d}-1)P
~~~

is an enumerated squarefree input of the same measure. Its coefficient bound follows from its measure; its binomial factor has only distinct roots of unity and shares no root with $P$. For each fixed $j$ in the native band, the upper Gram error above tends to zero at $k=D^2$, uniformly in this choice of padding. The factor $B^{2(D-1)/k}N^{Dj/k}$ tends to one. The two strict interior margins therefore give both comparisons at every sufficiently large $D$. All the corresponding $r_j$ converge to the distinct values $M(P)^{2j}$. Hence eventually all are pairwise distinct and the entire native interval registers as one run. This proves $\liminf s_D\ge S$, taking each polynomial separately, and proves eventual equality when $S<\infty$ because a finite supremum of nonnegative integers is attained.

For any unit choose a conjugate root with irreducible polynomial $P$ and put $h=\log M(P)$. There are at least $\log(B/A)/h-1$ positive integers in $\log A<jh<\log B$. Thus $S\le C$ gives the stated gap. Conversely a positive global log gap $`h_*`$ bounds all the counts by $`\log B/h_*`$. For the restricted families the only base measure below $B$ is Lehmer's number $\tau$, and $\tau<A<B<\tau^2$. Every native count there is zero. The two comparisons reject every index exactly, also on the seven degrees where the unmodified test had a finite-width hit.

## Consequence for the generating function

A certified run of length $\ell\ge2$ gives $(\ell-1)\log M(P)<\log(B/A)$ by comparing its endpoints. Voutier's bound implies that every such degree satisfies

~~~math
                    D>\tfrac13\exp\!\left[
                      \left(\frac{2(\ell-1)}{\log(237/236)}\right)^{1/3}
                    \right].
~~~

Thus whenever large run lengths occur, the first nonzero degree for each length must grow faster than every power of that length.

A run of length ten already requires more than $10{,}233{,}881{,}290{,}511{,}792{,}007$ classes of conjugates of $P$ modulo root-of-unity quotients. In fact the products of the conjugates within the classes form the conjugates of a unit with degree equal to the number of classes and with the same measure. Up to the displayed degree the powered-discriminant estimate gives $\log M(P)>1/2000$. It follows that $\ell-1<2000\log(237/236)<2000/236<9$, so every input in that range has run length at most nine, including after arbitrary cyclotomic padding. [Class products](an-all-prime-binary-subset-bound-through-four-septillion-positions.md#the-width-forced-by-the-powered-discriminants) · [Degree bound](an-all-prime-binary-subset-bound-through-four-septillion-positions.md#what-the-next-window-requires-of-the-conjugates)

For **each fixed positive integer $\ell$**, the generating function of the degrees supporting a run of at least $\ell$ is rational unconditionally. If one such degree occurs, its coefficients are one from a computable later degree onward. If no such degree occurs the entire sequence is zero. Thus for each $\ell$ separately,

~~~math
             (1-z)\sum_{D\ge2}\mathbf1_{\{s_D\ge\ell\}}z^D
                   \quad\text{is an integer polynomial}.
~~~

One actual hit supplies its own effective propagation bound. Suppose a degree-$`D`$ witness with noncyclotomic factor $P$ has a run indexed by $I$, with last index $J$. The observed rational values enclose each limiting rate by positive algebraic endpoints:

~~~math
    A< l_j=\left(\frac{r_j^k}{B^{2(D-1)}N^{Dj}}\right)^{1/(2k)}
      \le M(P)^j\le u_j=\sqrt{r_j}\lt B.
~~~

Choose a rational $\epsilon>0$ strictly smaller than every $\log(l_j/A)$ and $\log(B/u_j)$, and smaller than $1/\log^3(3D)$. On the padded input of degree $D'>\deg P$, the upper Gram error and the logarithmic amount subtracted by the second comparison at $j\le J$ are each bounded by $(\log B+J\log(2D'))/D'$. Choose $D_0>\deg P$ with $D_0\ge2$ making this last expression smaller than $\epsilon$. It decreases for $D'\ge2$, so every $D'\ge D_0$ registers that run. Voutier ensures the limiting adjacent half-logarithms differ by more than $2\epsilon$. All the required strict comparisons have effective rational enclosures. This determines the infinite tail after a witness appears; it does not give an algorithm guaranteed to produce a witness for every threshold.

Put $F(z)=\sum_{D\ge2}s_D z^D$. The normalized Abel mean $(1-r)F(r)$ tends to $S$ as $r\uparrow1$, in the extended nonnegative reals, directly from the coefficient limit. The same is true of the ordinary Cesàro mean. A positive gap makes $(1-z)F(z)$ a polynomial. If the gap fails, the coefficients tend to infinity and satisfy $s_D=O(\log^3 D)$ by the finite index bound. This supplies an exact limiting statistic and leaves its unrestricted boundedness open.
