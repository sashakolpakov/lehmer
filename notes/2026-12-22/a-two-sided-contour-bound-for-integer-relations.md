# A two-sided contour bound for integer relations

Let $\beta$ be a nontorsion algebraic unit with $`0<H=\ln M(\beta)\le1/10`$. Let $J$ be **any** finite set of $n$ distinct integers. For $c\in\mathbb Z^J$ write $`|c|=\sum_i|c_i|`$ and say that $c$ returns if $`\sum_i c_i\beta^i=0`$. A subrelation takes some of the signed occurrences, with multiplicities bounded by the corresponding counts of $c$, and returns. For an integer $K\ge2$ put

~~~math
  W_K(u)=\sum_{\substack{c\ {\rm returns}
                \\ \text{no nonempty subrelation of cost below }K}}
                           u^{|c|}.
~~~

The zero vector contributes one. The prohibition includes $c$ itself when $`0<|c|<K`$.

**Theorem.** There are absolute positive constants $`C,c_0,C_1`$ such that, with $B=CK^2/H$ and $`0<Bu\le c_0`$,

~~~math
     \boxed{\displaystyle
                    \ln W_K(u)\le C_1 n u(Bu)^{K-1} .}                     \tag{1}
~~~

For $`2\le s<K`$, at most $`n(C_2K^2/H)^s`$ signed vectors of cost $s$ return primitively, meaning that there is no nonempty proper subrelation. All constants are independent of the degree, including the number of conjugates on the unit circle.

We adapt the [contour argument for sampled sets](../2026-12-20/short-primitive-relations-on-random-sets-of-almost-linear-size.md#a-scalar-product-for-short-signed-sums). We estimate scalar products in both time directions from the same matrix equation, allow integer multiplicities, and sum over extracted groups of terms.

## A common scalar product

Translate $J$ so its least element is zero and assume $n>0$. Use the real embedding vector $U$ over the strictly contracting conjugates, with real and imaginary parts for one of each complex pair. Multiplication by $\beta$ gives a matrix $A$ of spectral radius less than one and absolute determinant $e^{-H}$. Every nonzero field element gives a cyclic vector by Vandermonde on the distinct conjugates and nonzero components.

A shape $f$ is an integer polynomial of degree at most $\max J$, cost $`s=\|f\|_1<K`$, nonzero value at $\beta$ and positive constant term. A placement at $i$ has label $\beta^i f(\beta)$ with overall signs allowed separately. Start with a trace-one matrix $M$ with $M-AMA^\top\succ0$ and $M\succ0$. Use the scalar product with matrix $M^{-1}$ and write $`A^*`$ for the adjoint. The map $A$ strictly contracts, with smallest singular value at least $e^{-H}$. Put $`w_{f,h}=A^h U(f(\beta))`$ for integer $h$. Linearly interpolate their log norms to find the unique time $`h_*(f)`$ of log norm zero. Set

~~~math
     p_f(h)=(1-|h-h_*(f)|)_+,\qquad \eta=1/(100K).
~~~

These weights sum to one and the contributing vectors have norms between $e^{-H}$ and $e^H$. For placements with times $i-h\le j-l$ set

~~~math
      R=\left|\left\langle w_{f,h},
                    A^{(j-l)-(i-h)}w_{g,l}\right\rangle\right|
~~~

and otherwise exchange them. Let $\psi$ be zero through $\eta/2$, one from $\eta$ onwards and linear between.

Set $`\theta_f=1`$ for every shape on a single site, including each multiplicity $1,\ldots,K-1$. For any other shape take the bipartitions of its **distinct occupied sites**, keeping the full coefficients, with both parts nonzero at $\beta$. Normalize their first signs and translate to get two shapes $g,b$ with inherited placements. Define

~~~math
 \theta_f=\min\left(1,
      \sum_{\rm bipartitions}\theta_g\theta_b
                  \sum_{h,l}p_g(h)p_b(l)\psi(R)\right),\qquad
 N_s=\sum_{\|f\|_1=s}\theta_f,\qquad
 a_f=\frac{\theta_f}{s^2(1+N_s)}.
~~~

These weights vary continuously with $M$ and $`\sum_f a_f<2`$.

For a choice of $M$ we have, writing $w\otimes w$ for the operator $x\mapsto w\langle w,x\rangle$ in this metric,

~~~math
       L=\sum_f a_f\sum_h p_f(h) w_{f,h}\otimes w_{f,h}
        \ \preceq\ c(I-AA^*),\qquad c\ll1/H.                        \tag{2}
~~~

To see this, in the original Euclidean coordinates put

~~~math
       F(M)=\sum_f a_f\sum_h p_f(h)\sum_{j\ge0}
                  A^j w_{f,h} w_{f,h}^\top (A^j)^\top,\qquad
       G=\sum_{j\ge0} A^j(A^j)^\top .
~~~

The Euclidean norms at positive weights are at most $e^H$ since $M$ has trace one. Thus $`\mathop{\mathrm{tr}} F(M)\le C_A`$ for a finite constant and $F$ is continuous by local uniform convergence. For $\tau>0$ the normalized map $`M\mapsto(F(M)+\tau G)/\mathop{\mathrm{tr}}(F(M)+\tau G)`$ preserves the compact convex set of positive semidefinite trace-one matrices with $`M-AMA^\top\succeq\tau I/(C_A+\tau\mathop{\mathrm{tr}}G)`$. The set contains $`G/\mathop{\mathrm{tr}}G`$, and its members are positive definite. Brouwer gives a fixed point $cM=F(M)+\tau G$. Subtract its $A$-conjugate and multiply on the right by $M^{-1}$ to get $`c(I-AA^*)=L+\tau M^{-1}`$.

Along a convergent subsequence as $\tau\downarrow0$, if the limit is nonsingular, taking traces gives

~~~math
       c(1-e^{-2H})\le c\mathop{\mathrm{tr}}(I-AA^*)
                     \le 2e^{2H}+\tau\mathop{\mathrm{tr}}M^{-1}.
~~~

The first inequality follows from the product of the squared singular values. If the limit is singular its image is a proper invariant subspace, containing no $`w_{f,h}`$ by cyclicity. The metric norm of each fixed such vector tends to infinity by pairing with a vector in the limiting kernel. Thus $`h_*(f)\to+\infty`$ and the contributing vectors tend to zero in Euclidean norm. There are only finitely many shapes at this stage. Consequently $`c=\mathop{\mathrm{tr}}(F(M)+\tau G)\to0`$. In either case some fixed point satisfies (2).

## Summing in both directions

The same operator in (2) satisfies

~~~math
        \sum_{j\ge0} A^j L(A^*)^j\preceq cI,\qquad
        \sum_{j\ge0} (A^*)^j L A^j\preceq 2cI.                      \tag{3}
~~~

The first sum telescopes. For the second use $`I-AA^*\preceq(AA^*)^{-1}-I`$ for $j\ge1$. Conjugating this last difference by $A^j$ gives $`(A^*)^{j-1}A^{j-1}-(A^*)^j A^j`$. The term at zero costs at most $cI$ separately.

Consequently for **either** time order, fixing one placement and one contributing index, the sum of $R^2$ over all relative locations and all shapes $g$ of cost $b$, with weights $`\theta_g p_g(l)`$, is at most

~~~math
                        (C/H)b^2(1+N_b).
~~~

Indeed each time difference specifies one relative location for fixed shapes and indices. Apply (3) to the fixed vector of norm at most $e^H$, restoring the denominator in $`a_g`$.

In counting parents we can therefore sum over the **smaller** child in both orders. A choice of shapes, relative location and relative sign fixes at most one normalized parent with the indicated partition. Since $\psi(R)\le4R^2/\eta^2$, we get

~~~math
             N_s\le 1+\frac{C K^2}{H}
                    \sum_{\substack{a+b=s\\a\ge b\ge1}}
                                    b^2 N_a(1+N_b).
~~~

The initial one allows a single coefficient of magnitude $s$. In particular

~~~math
                1+N_s\le 2(C'K^2/H)^{s-1}.                          \tag{4}
~~~

To verify the constant in this exponent, majorize $`1+N_s`$ by the full ordered convolution on $1+N$, with the factor $\min(a,b)^2$ and a larger absolute constant for $s>1$. Expand over binary trees with $s$ leaves. On each tree the product of the smaller child sizes squared is at most $e^{Cs}$. Charge $2\ln b/b$ to each leaf of the smaller child, choosing one side at ties. The successive sizes charged to any leaf at least double up the tree, so its total charge is bounded by an absolute constant. There are at most $4^{s-1}$ tree shapes, and each leaf has weight two. This proves (4).

## Conflicts and the shift

Choose an index $`h_f`$ with $`p_f(h_f)\ge1/2`$ for each shape. Use these indices from now on. Take as vertices $V$ all placements supported on $J$ whose shape satisfies $`\theta_f\ge 4^{1-s}`$, retaining the positive first sign. Call these good placements, and call a pair strong if $R\ge\eta$. Disjoint good placements forming a strong pair give a good parent when their combined cost is below $K$ and their signed sum has nonzero label. The defining bipartition contributes at least one fourth the product of their weights. The bound holds for either relative sign that yields a nonzero label.

Vertices conflict if their supports meet or the pair is strong. With $B=CK^2/H$ for a sufficiently large absolute $C$, the estimates above give the following bounds.

* There are at most $nB^{b-1}$ placements of cost $b$ and at most $B^b$ conflicts of cost $b$ with any fixed vertex.
* For a fixed vertex, the sum of $R^2$ over all placements of cost $b$ is at most $(C'/H)B^{b-1}$.

Indeed there are at most $`4^{b-1}N_b`$ good shapes of cost $b$, with at most $n$ locations each, and at most $Kb$ locations meeting a fixed vertex. In the square sum use (3) and (4), paying a factor $2\cdot4^{b-1}$ to remove weights and absorbing $b^2$ in an absolute constant to the power $b-1$. Divide this sum by $\eta^2$ to count strong neighbors. The factor $B^{b-1}$ in the second estimate will matter.

For $W\subseteq V$ define

~~~math
       G_W(y)=\sum_{\substack{S\subseteq W\\S\ {\rm conflict\ free}}}
                    \prod_{v\in S}2u^{s_v}\cos y_v .
~~~

Use angles specified by $`e^{iy_v}=\chi(\xi_v)`$ for the labels $`\xi_v`$ and a Haar character of the additive group $\mathbb Z[\beta]$. Write $`Z_W=\mathbb E G_W`$. By Fourier expansion $`Z_W`$ counts all conflict-free signed families returning to zero, with weight $u$ per occurrence, and increases with $W$.

Put $\rho=Bu$, $a=u/\sqrt{\rho}$ and $T=K\ln(1/\rho)$. For $\rho$ sufficiently small, $`G_W`$ is positive on real angles and

~~~math
      |G_W(y+iTd)|\le G_W(y)
             \exp\left(C T^2\sum_{v\in W} a^{s_v}d_v^2\right)
          \quad\text{if}\quad \max_v T|d_v|\le\tfrac12\ln(1/\rho).
                                                                         \tag{5}
~~~

Here is the verification with this choice of radius. Within complex coordinate distance one of the segment of the shift, each activity $`q_v=2u^{s_v}\cos y_v`$ and its first derivative have modulus at most $`2e a^{s_v}`$. Treat $`G_W`$ as a polynomial in these activities. With $N[v]$ the closed conflict neighborhood, the deletion identity gives

~~~math
 \left|\frac{G_W}{G_{W\setminus\{v\}}}-1\right|
          =|q_v|\left|\frac{G_{W\setminus N[v]}}
                                {G_{W\setminus\{v\}}}\right|
          \le 2|q_v| .
~~~

Induct on $`|W|`$, deleting neighbors one by one and using $`\prod_{b\ge1}(1-4e a^b)^{-B^b}\le2`$ since $Ba=\sqrt\rho$. This proves nonvanishing and real positivity by continuity from zero. Logarithmic first derivatives in the angles are bounded by $`C a^{s_v}`$ by the same deletion formula. Cauchy's estimate along complex directions of sup norm one bounds the absolute row sum of the log Hessian by $`C a^{s_v}`$, choosing the phases separately for each row. Symmetry gives the corresponding quadratic bound by $`2|d_vd_w|\le d_v^2+d_w^2`$. The first derivative of the log modulus vanishes at the real starting point. Integrating twice proves (5).

For the earliest vertex $v=(f,i)$ in $W$ set $W'=W\setminus N[v]$, $`w=w_{f,h_f}`$ and use the additive functional

~~~math
             D(\xi)=
              \frac{\langle w,A^{-(i-h_f)}U(\xi)\rangle}{\|w\|^2}.
~~~

It gives $`D(\xi_v)=1`$. On $W'$ the values $`d_b=D(\xi_b)`$ have modulus at most $e^{2H}\eta$, so (5) applies. The second placement estimate gives

~~~math
      T^2\sum_{b\in W'}a^{s_b}d_b^2
             \ll T^2 a/H
             \ll \sqrt{\rho}\ln^2(1/\rho).
~~~

For either sign, Fourier expansion and additivity give

~~~math
       \mathbb E\, e^{\pm i y_v}G_{W'}(y)
          = e^{-T}\mathbb E\, e^{\pm i y_v}G_{W'}(y\pm iTd) .
~~~

Each returning family has total $D$-value zero, which proves the identity. Hence deleting $v$ gives $`Z_W\le Z_{W\setminus\{v\}}+C u^{s_v}\rho^K Z_{W'}`$. By monotonicity and $`\sum_v u^{s_v}\ll n u`$,

~~~math
                         \ln Z_V\ll n u\rho^K.                     \tag{6}
~~~

## Extracting large groups

For a vector counted by $`W_K`$, first set aside each site of absolute coefficient at least $K$ as a group of its own. Treat each remaining occupied site with its full coefficient as a good placement. Repeatedly combine disjoint strong pairs. If the combined cost is below $K$, the label is nonzero by the prohibition on subrelations, so the result is good. Otherwise set the signed pair aside as a group. All remaining placements eventually form a conflict-free family.

Fixing the extracted groups specifies one target for the sum of the remaining family. The weighted sum of families at that target is at most $`Z_V`$ because it is a Fourier coefficient of the nonnegative real function $`G_V`$. The original vector can be recovered by adding the groups and family. We may fix a deterministic merging order and overcount by allowing arbitrary subsets of distinct possible groups, ignoring disjointness. The sum of weights of individual possible groups is at most

~~~math
       2n\sum_{s\ge K}u^s+
          (4n/B)\sum_{\substack{a,b\lt K\\a+b\ge K}}
                              (B u)^{a+b}
                      \ll n u K\rho^{K-1} ,
~~~

where $a,b$ are positive and the pair count uses the first placement estimate. Multiplying $`Z_V`$ by the product of one plus each group weight and using (6) gives $`\ln W_K\ll n uK\rho^{K-1}`$. Absorb $K\le2^{K-1}$ by doubling the absolute constant in $B$ and imposing the stated smallness for that larger $B$. This proves (1).

For a primitive relation of cost $`s<K`$ the same procedure has no extractions. It must end in a final strong pair. Indeed, if no pair were strong, the earliest placement contributes a signed unit under $D$, while all other placements together contribute at most $`K e^{2H}\eta<1`$ in modulus. A single occupied site cannot return. Every proper merge has nonzero label by primitivity. The count of possible final pairs with both signs is at most $4ns B^s$, which proves the primitive bound after adjusting the constant.

The [resampling consequence](the-exact-sparse-exponent-is-the-larger-side.md#the-upper-bound) uses (1) even when the return left after extracting short subrelations has unequal positive and negative masses.
