# A long progression inside the residue pattern

## Beyond a logarithmic threshold

Let $\alpha$ be a nontorsion algebraic unit and suppose $\alpha^q$ has the same degree as $\alpha$, with $q\ge2$. Put $H=\ln M(\alpha)$, $\beta=\alpha^q$ and $s=\ln M(\beta)=qH$. For a nonempty set $A$ of $m$ residues modulo $q$, let $t(A)$ be the infimum of

~~~math
                   \frac{\ln\det L}{\mathop{\mathrm{rank}}L}
~~~

over nonzero sublattices of the integer relations on the powers $\alpha^i$, using any finite set of integer positions $i$ in these residue classes. Use Euclidean covolumes in the spans. For large $W$ write

~~~math
                f(W)=\left(\frac{\ln\ln W}{\ln W}\right)^3.
~~~

Let $P$ be any arithmetic progression of $W$ distinct residues modulo $q$. The step need not be invertible. Put $M=|A+P|$ in the cyclic group.

**Theorem.** Uniformly as $W\to\infty$,

~~~math
 \boxed{\displaystyle
         t(A)\ge\frac{1-o(1)}{M}
                     \min\{s/2,\ (9/4)Wf(W)\}.}                      \tag{1}
~~~

If $s=o(Wf(W))$, there is a sharper bound

~~~math
                \boxed{\displaystyle t(A)\ge(1-o(1))s/M .}           \tag{2}
~~~

For $A=P$ one can replace $M$ by $W$ in both bounds. In particular **any $m$ consecutive residues** retain the full binary exponent per period, to relative $o(1)$, when $s=o(mf(m))$ and the width is sufficiently long for the full word to attain this rate. No assumption about $q/m$ is needed.

The general result only needs one direction in which $A$ grows slowly on adding a long progression. In particular for every fixed $K$ there are constants $a_K,c_K>0$ such that for all sufficiently large $m$,

~~~math
  |A+A|\le Km\quad\Longrightarrow\quad
       \boxed{\displaystyle
         t(A)\ge\frac{c_K}{m}\min\{s,m^{a_K} f(m)\}.}                \tag{3}
~~~

Thus in this class a polynomial scale replaces the logarithmic scale in the [valuation argument](entropy-growth-of-the-valuation-vectors-of-a-sparse-pattern.md#when-the-sumset-of-the-chosen-residues-is-small), at the cost of a constant depending on $K$. The proof uses a dense part of the **active** rows of a lattice. A dense part of $A$ chosen in advance might be missed entirely.

## A rectangular family from one progression

We first prove the stronger stated versions of (1) and (2) for $A=P$. Translate the progression so that $`P=\{0,r,\ldots,(W-1)r\}`$ modulo $q$, with $r>0$. The additive order $q/\gcd(q,r)$ is at least $W$. Translation of all positions multiplies a reading by a nonzero scalar, preserving the relation lattice.

Suppose a lattice has slope below $v>0$, where $v=o(1)$ as $W\to\infty$. On its finite set of positions take a greatest-rank minimizer of the cost

~~~math
       \ln\det L+v(\#\text{positions}-\mathop{\mathrm{rank}} L),
                 \qquad \det 0=1.
~~~

Call it $L_0$. It is nonzero. By the [quotient and coordinate bounds](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs), every rank-$`j`$ orthogonal quotient has log covolume at most $jv$, and the squared distance of every used coordinate vector from the span is at most $2v$.

Use coordinates $X^aT^j$ for positions $ar+qj$ with $0\le a<W$. They are unique on this progression. By translation we can take $0\le j<N$ and assume the used rows form $B\subseteq[0,W)$ with $0\in B$. The original relations vanish at $(T,X)=(\beta,\alpha^r)$.

For $i\ge0$ let $`D_i=B+\{0,\ldots,i\}`$ on the **integer line**, $d_i=|D_i|$, and let $V_i$ be the span over $\mathbb Q(T)$ of $X^h L_0$ for $0\le h\le i$. Regard it as a subspace on the $d_i$ rows, of codimension $k_i$. At time width $J\ge N$ let $L_{i,J}$ be the lattice sum of

~~~math
            X^h T^j L_0,\qquad 0\le h\le i,\quad 0\le j\le J-N .
~~~

These coordinates remain separate even if two of the enlarged list of positions agree after evaluation. Each translated copy is still isometric and each of its vectors still vanishes at the required point. We let $J\to\infty$ first with every other parameter fixed. Then

~~~math
 \begin{aligned}
      \mathop{\mathrm{rank}} L_{i,J}&=(d_i-k_i)J-O(1),
       &\ln\det L_{i,J}&\le v\mathop{\mathrm{rank}} L_{i,J},
       & k_i&\le 2v d_i .
 \end{aligned} \tag{4}
~~~

For the rank use all fitting time shifts through $J-N$ of a basis selected from the indicated row shifts. The upper bound follows by projecting onto $d_i-k_i$ independent rows. When adding a translated copy, the new orthogonal volume is at most that of a quotient of the copy by its intersection with the previous span, and passing to a larger lattice within the previous span can only decrease volume. This proves the determinant bound. All but $O(1)$ coordinates in the rectangle have squared distance at most $2v$ from the span, since they occur in translated copies. Sum these squared distances and divide by $J$ to obtain the last inequality.

## A polynomial on one run of rows

Call a step $i$ regular when $k_{i+1}=k_i$ and the number of runs of consecutive rows is unchanged from $D_i$ to $D_{i+1}$. Suppose $i\le 2W$ is regular, there are $R$ runs, $2vR<1$, and one run has length $l>k_i$. Assume also

~~~math
                           v d_i\lt s,\qquad k_i\lt W .                    \tag{5}
~~~

We show that there is a primitive irreducible integer polynomial $G(T,X)$ with

~~~math
 \begin{aligned}
       G(\beta,\alpha^r)&=0,\qquad 1\le \deg_X G\le k_i,\qquad
      0<\mathfrak m(G)\le \frac{v d_i}{l-k_i}.
 \end{aligned}                                                       \tag{6}
~~~

Here $\mathfrak m$ denotes logarithmic Mahler measure in all variables. When there is a single run we can sharpen the upper bound to $v$.

First consider the two embeddings of $D_i$ in $D_{i+1}$, unchanged and shifted one row. They induce isomorphisms on the quotients by $V_i,V_{i+1}$. To see surjectivity, project $V_{i+1}$ to the $R$ omitted end rows. If its rank there were below $R$, the rational projection of $L_{i+1,J}$ to those rows would have rank at most $(R-1)J$. Thus the squared distances of their coordinate vectors from the full lattice span would sum to at least $J$, by the orthogonal complement supported there. But by the coordinate estimate this sum is at most $2vRJ+O(1)$. This proves surjectivity, and the quotient dimensions are equal. The comparison of the two isomorphisms gives a single invertible operator on the quotient over $\mathbb Q(T)$ taking every row vector to its successor within each run.

On the chosen run, renumbered from zero by removing its initial power of $X$, the relations in $V_i$ supported there are therefore precisely the fitting multiples over $\mathbb Q(T)$ of one polynomial $G_0(T,X)$ of $X$-degree $k'\le k_i$. Indeed take the least-degree monic relation on the first row vector under this operator, allowing the constant one if the vector is zero. Polynomial division gives the assertion. Clear denominators and remove the coefficient gcd to make $G_0$ primitive over $\mathbb Z[T]$.

Restrict $L_{i,J}$ to vectors supported on this run. The resulting lattice has rank $(l-k')J-O(1)$. For the lower bound the outside projection has row dimension $(d_i-k_i)-(l-k')$ over $\mathbb Q(T)$, so its rational rank is at most this number times $J$. The matching upper bound follows by projecting the restricted space onto independent rows. Its log covolume is at most $vd_i J$ by (4), since the outside projection has integral image and contracts the orthogonal quotient by the kernel.

Now use the [two-variable volume and specialization argument (5)](a-two-variable-polynomial-from-a-large-fourier-coefficient.md#the-polynomial-through-the-required-point). By Gauss's lemma the restricted lists are integral multiples of $G_0$. Their cofactors occupy $l-k'$ rows of width $J$. Multiplication by $G_0$ lowers the log covolume on that lattice by at most $O(1)$, because on the full cofactor box the product of the singular values is at least one by integrality, all singular values are bounded above by the coefficient one-norm of $G_0$, and the restricted space has bounded codimension. If $G_0(\beta,\alpha^r)\ne0$, all cofactors vanish there. Their sublattice on just the first row has rank $J-O(1)$ and log covolume at least $sJ-O(1)$ by scalar Jensen at $\beta$. Projection to the omitted coordinates again has integral image. This contradicts (5).

Ordering an integer cofactor basis by increasing lexicographic leading monomials, orthogonalization of the products retains a nonzero integer leading coefficient in each residual cofactor. Successive Jensen inequalities and Parseval give length at least $\exp\mathfrak m(G_0)$ for each residual. Thus $\mathfrak m(G_0)\le vd_i/(l-k_i)$ by the rank estimate. With one run all of $L_{i,J}$ is used, giving $\mathfrak m(G_0)\le v$ directly from (4).

Take an irreducible factor $G$ vanishing at the required point. Its $X$-degree is positive by primitivity over $\mathbb Z[T]$. Its measure is positive too. By the [multivariable Kronecker theorem, Lemma 3.1](https://www.math.csi.cuny.edu/~abhijit/papers/cjp_AGT.pdf#page=8), a factor of zero log measure could vanish here only if some nonconstant monomial $T^aX^b$ took a root of unity value. In that factorization the $X$-widths add, so $|b|\le k_i<W$. But $qa+rb=0$ forces $b$ to be divisible by $q/\gcd(q,r)\ge W$ and then $a=b=0$. This proves (6).

The [degree bound in one variable (7)](a-two-variable-polynomial-from-a-large-fourier-coefficient.md#a-degree-bound-in-just-one-variable) now gives, whenever the upper bound used in (6) tends to zero,

~~~math
              \mathfrak m(G)\ge(9/4-o(1)) f(W).                      \tag{7}
~~~

In fact the $X$-degree must tend to infinity, is at most $W$, and $f$ eventually decreases. The nonzero constant coefficient in $X$ required there follows from irreducibility and vanishing at a point with both coordinates nonzero.

## Locating a regular step

The increments of $\dim V_i$ are nonincreasing. Multiplication by $X$ maps $V_i/V_{i-1}$ onto $V_{i+1}/V_i$ since the spaces are generated by consecutive shifts. The increments of $d_i$ are the numbers of runs of $D_i$, also nonincreasing.

For (1) on a progression, suppose along a sequence of violations that for some fixed $0<\epsilon<1$ we can take

~~~math
                 v=(1-\epsilon)\min\{s/(2W),(9/4)f(W)\}.
~~~

From $i=W$ onwards there is one run. On $W\le i\le 2W$ we have $k_i\le6vW=o(W)$ by (4), and $k_i$ is nonincreasing, since one shift of a nonzero polynomial space increases its dimension by at least one. Thus there is a regular step at $i=W+o(W)$. Here $d_i\le(2+o(1))W$, giving (5), and $l=d_i\ge W$. The one-run version of (6) contradicts (7).

For (2) on a progression, suppose instead that $s=o(Wf(W))$ and we can take $v=(1-\epsilon)s/W$ for fixed $0<\epsilon<1$. Choose fixed $0<\delta<\epsilon/4$. For $\lceil\delta W\rceil\le i\le\lfloor2\delta W\rfloor$ every run has length at least $\delta W$, so there are $O_\delta(1)$ runs and their number changes $O_\delta(1)$ times. Throughout this interval $k_i=o(W)$. On each part with constant run count the increments of $k_i$ are nondecreasing integers. Their negative and positive portions each have length at most the maximum $k_i$ in the interval, up to boundary steps. Hence all but $o(W)$ steps are regular.

At such a step $d_i\le(1+2\delta)W$, giving (5). Take any run. Then (6) gives $\mathfrak m(G)\ll_\delta v=o(f(W))$, contradicting (7). This proves (1) and (2) with denominator $W$ on the progression itself.

## Restriction to one translate

Return to arbitrary $A$ and put $M=|A+P|$. Suppose a lattice on these classes has slope below $v$, where $v$ is $1-\epsilon$ times the proposed bound in (1) or (2), with fixed $0<\epsilon<1$. Minimize at $v$ on the finite set witnessing the violation. After translation and padding, take the span of its time shifts on its used rows $B\subseteq A$ over $\mathbb Q(T)$, and write $b=|B|$. The time-shift argument (4) with no row shifts gives a lattice on $b$ rows of time width $J$, with rank $(b-k)J-O(1)$, log determinant at most $vbJ$, and $k\le 2vb$. Indeed the only requirements for this argument are that shifting time multiplies every reading by $\beta$ and that each used row contains at least one active position.

Since $-P$ is a translate of $P$, we have $|B-P|\le M$. Averaging $|B\cap(y+P)|$ over $y\in B-P$ gives a translate meeting $B$ in at least $h\ge bW/M$ rows, where $h$ denotes its intersection size. Restriction to those rows leaves rank at least $(h-k)J-O(1)$ and log determinant at most $vbJ$. Moreover $k/h\le2vM/W=o(1)$ in either case. Let $J$ tend to infinity. The resulting slope bound is

~~~math
                    t(P)\le\frac{vb}{h-k}
                           \le (1+o(1))v M/W .
~~~

This contradicts the progression bound with the fixed margin. In particular, if $A$ is contained in any progression of $W$ distinct residues, we may also use the lower bound for $t(P)$ directly by padding on that progression.

## Bounded doubling and binary counts

Use the [Green–Ruzsa theorem, Theorem 1.1](https://arxiv.org/pdf/math/0505198#page=2). For fixed $K$, a set with $|A+A|\le Km$ is contained in a proper coset progression of bounded dimension depending only on $K$ and size at most $C_K m$. The containing subgroup is cyclic. Regard it as an extra coordinate running over the whole subgroup if it is nontrivial. A longest coordinate gives a progression $P$ with $m^{a_K}\le W\le C_K m$ for some $0<a_K\le1$, since all coordinate lengths multiply to at least $m$. Adding that coordinate progression increases the size of the containing set by at most a factor two. Thus $M\le 2C_Km$ and $f(W)\gg_K f(m)$, proving (3).

For a finite set $I$ in the allowed residue classes, write $B(I)$ for the negative log peak of the sum of independent fair bits on the powers in $I$. The [scalar Fourier bound (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) yields at least $(1-o(1))|I|$ times the right side of (1), (2) or (3) for $B(I)$. Indeed each indicated slope bound tends to zero. At that threshold the zero lattice minimizes, so use its reciprocal rounded down as the auxiliary integer and bound the absolute characteristic factor by $\exp(-(1-\cos y)/4)$ at angle $y$. The same lower bound holds for collision entropy, Shannon entropy and log support, and transfers to any prime reduction preserving the binary equalities on $I$.

For instance, on $N$ full periods of the progression $A=P$, with $s=o(W f(W))$, all four quantities are at least $(1-o(1))Ns$ by (2). The whole word of length $qN$ has log support at most $Ns+d\ln(6qN)$ for $d=\deg\alpha$ by [embedding boxes](an-exact-abel-extremum-and-its-sharp-cutoff-for-paired-prime-strides.md#a-simultaneous-lift-at-every-prime). If $d\ln(6qN)=o(Ns)$ this gives asymptotic equality. The same conclusion holds at a reduction modulo a prime $p$ with $Ns+d\ln(qN)<\ln p$ by the norm bound on a nonzero binary difference. This includes bit length $qN$ under these small-error hypotheses. The estimates permit a vanishing rate per position and do not establish a uniform exponential rate for the full word.
