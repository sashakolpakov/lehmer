# The minimum for consecutive dilates of one set

Fix an integer $t\ge1$. At a prime $p$ prescribe $m=\lfloor\sqrt p\rfloor$, or any integer $m=m(p)$ such that $m\to\infty$ and $m/p\to0$. Define

~~~math
 J_t(p)=\min_{\substack{x\in\mathbb F_p^\times,\ {\rm ord}_p(x)\ge\lceil\log_2p\rceil\\A\subseteq\mathbb F_p,\ |A|=m}}
             \frac{|A+xA+\cdots+x^t A|}{m},
 \qquad J_t=\liminf_{p\to\infty}J_t(p),\qquad J_0=1 .
~~~

The minimum uses one common set for every power. Write $S_t(r)=1+r+\cdots+r^t$. For a primitive irreducible integer polynomial $F$ of degree $d$, with positive leading coefficient $f_d$, nonzero constant coefficient $f_0$ and conjugate roots $\alpha_i$, write

~~~math
 g_t(F)= f_d^t\prod_{i=1}^d S_t(|\alpha_i|),\qquad
 H(F)=\ln M(F)=\ln f_d+\sum_i\ln^+|\alpha_i| .
~~~

Then $J_t=\min_F g_t(F)$ over nontorsion roots. The minimum is the same after restricting primes to any density-one set. It can be computed exactly by restricting to

~~~math
 d\le \frac{\ln(2^{t+1}-1)}{\ln(t+1)},\qquad
 \|F\|_1\le 2^d(2^{t+1}-1)^{1/t}.
~~~

If $`H_*`$ is the infimum of $H$ on nonzero nontorsion algebraic numbers, the successive differences $\ln J_t-\ln J_{t-1}$ decrease strictly to $`H_*`$. Thus a uniform lower bound $J_t/J_{t-1}\ge1+\epsilon$ is equivalent to the uniform exponential bound for binary subset sums. It would also suffice to prove it on any unbounded sequence of widths. [Transfer between the binary bound and positive measure infimum](the-two-dilate-minimum-and-the-unrestricted-binary-growth-problem.md#why-taking-larger-primes-as-strides-recovers-the-infimum)

## Sharpness at every prescribed size

Fix $F$ and a reduction of one root to $x$ modulo $p$. For this slope alone the optimal mixed ratio tends to $g_t(F)$ at every prescribed size as above. Here and below $t$ is fixed before taking the prime limit.

For the lower bound translate $A$ to contain zero. If the ratio stays bounded by $K$, then $|A+xA|\le K|A|$. The union of $x^jA$ for $0\le j\le d+t$ has size and doubling bounded by constants depending only on $d,t,K$ times $m$, by the iterated sum estimate in the single-slope transfer. The rectification step in that transfer puts the whole union, after a common scalar dilation, in integer representatives of absolute value below $\eta p$ for any fixed $\eta>0$ and all sufficiently small densities. Label the representative of the dilated $x^ja$ by $u_j(a)$. Choose $`\eta\max(\|F\|_1,2t+2)<1`$. For $0\le h\le t$ the relation $\sum_i f_i u_{i+h}(a)=0$ lifts from the field to the integers. Similarly every equality of mixed sums lifts to equality of the sums of representatives in every shifted coordinate $0\le h<d$. Equality of their zeroth coordinates implies the original field equality. [Single-slope rectification and iteration](the-sharp-dilate-constant-at-a-prescribed-prime-field-set-size.md#transferring-the-entire-mixed-sum)

The shift on the $d$ coordinates is the companion transformation of $F/f_d$. After a rational change of basis it is multiplication by a root $\alpha$ on $\mathbb Q(\alpha)$. The lifted $m$-point set $B$ therefore satisfies

~~~math
 |A+xA+\cdots+x^tA|=|B+\alpha B+\cdots+\alpha^tB|.
~~~

Conlon and Lim bound this last expression below by $(g_t(F)-o_{F,t}(1))m$. In their formula the denominator ideal for $\alpha,\ldots,\alpha^t$ is the $t$-th power of the denominator ideal for $\alpha$, by comparing the negative valuations prime by prime. The latter has norm $f_d$ by the nonarchimedean product formula for Mahler measure. The archimedean factors are exactly $S_t(|\alpha_i|)$. [Conlon and Lim, Theorem 1.2](https://arxiv.org/pdf/2508.18586#page=2)

For the reverse inequality let $L=\langle1,\alpha,\ldots,\alpha^{d-1}\rangle_{\mathbb Z}$ in the real space of embeddings. The sum $L_t=\sum_{j=0}^t\alpha^j L$ contains $L$ with index $f_d^t$. Indeed, adjoining the next power enlarges the lattice by a cyclic quotient of order $f_d$. The relation from $F$ shows that the order divides $f_d$, and each integral relation of the required degree is an integral polynomial multiple of $F$ by Gauss's lemma, so its leading coefficient is divisible by $f_d$. In a product $\Omega$ of unit intervals $[-1,1]$ and unit disks, the sum of the images $\alpha^j\Omega$ is the product body with respective radii $S_t(|\alpha_i|)$. Take any $m$ points in $L\cap R\Omega$ with $`R=(m\mathop{\mathrm{covol}}(L)/\mathop{\mathrm{vol}}(\Omega))^{1/d}+O_F(1)`$, increasing the fixed additive constant to ensure enough points. Counting $L_t$ in the outer sum body gives at most $g_t(F)m+O_{F,t}(m^{1-1/d})$ sums by the boundary estimate. Reduction preserves the selected points, since after a fixed denominator clearing every nonzero difference has nonzero integral norm $O_F(m)<p$. Evaluation on $\mathbb Z[1/f_d,\alpha]$ at $x$ is defined for every root modulo $p$ away from finitely many primes. [Lattice counts and reduction](the-sharp-dilate-constant-at-a-prescribed-prime-field-set-size.md#constructing-a-witness-and-attaining-the-endpoint)

At every odd prime $x=2$ is eligible, and an ordinary interval gives ratio at most $2^{t+1}-1$. The single-slope inverse theorem therefore puts every minimizing slope in a fixed finite list. Fixed torsion roots are eventually ineligible. Conversely each fixed nontorsion polynomial has completely splitting primes of positive density, and the primes where any root has ineligible order have density zero by the resultant estimate. Applying the fixed-root limit to this finite list proves the formula for $J_t$, including density-one restrictions. For the explicit bounds use $S_t(r)\ge(t+1)r^{t/2}$ by arithmetic-geometric mean. Hence $g_t(F)\ge(t+1)^d(f_d|f_0|)^{t/2}\ge(t+1)^d$. Also $`\|F\|_1\le 2^d M(F)`$ and $M(F)^t\le g_t(F)$. The polynomial $T-2$ realizes the trial bound in the algebraic catalogue. [Inverse theorem](the-sharp-dilate-constant-at-a-prescribed-prime-field-set-size.md) · [Splitting primes and the order cutoff](the-two-dilate-minimum-and-the-unrestricted-binary-growth-problem.md#finite-calculation-at-a-fixed-stride)

## Successive differences and a product inequality

For every $r>0$ and $t\ge1$ the identity $S_t(r)^2-S_{t-1}(r)S_{t+1}(r)=r^t$ gives strict log concavity. Apply this to a minimizer $F_t$ of $g_t$ to get $J_t^2>J_{t-1}J_{t+1}$. Also

~~~math
 M(F)^t\le g_t(F)\le (t+1)^d M(F)^t .
~~~

Taking a fixed competitor and then the infimum yields $`\lim t^{-1}\ln J_t=H_*`$. The decreasing successive differences have the same limit by averaging. For $t\ge2$ their location is bounded more precisely by

~~~math
 H_*\le H(F_t)<\ln(J_t/J_{t-1})
       \le H(F_{t-1})+\deg(F_{t-1})\ln(1+1/t).
~~~

Indeed $S_t(r)/S_{t-1}(r)$ is strictly larger than $\max(1,r)$ and at most $(1+1/t)\max(1,r)$. For the upper estimate factor out $r$ and replace it by $1/r$ if $r>1$, then bound the new last term by the average of its $t$ predecessors. Thus every sequence of minimizers has measures converging to $`e^{H_*}`$.

For integers $u,v\ge2$, $S_{uv-1}(r)=S_{u-1}(r)S_{v-1}(r^u)$. For a root $\alpha$ put $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^u)]$ and write $g_s(\alpha)$ for the value at its minimal polynomial. The height power law gives $M(\alpha^u)^e=M(\alpha)^u$ and the conjugate multiset of $\alpha^u$ is repeated $e$ times in the full field. Dividing by the archimedean factors gives the same power law for the leading coefficients. Thus

~~~math
 g_{uv-1}(\alpha)=g_{u-1}(\alpha)g_{v-1}(\alpha^u)^e,
 \qquad J_{uv-1}\ge J_{u-1}J_{v-1}.
~~~

Iteration gives lower bounds at products of summand counts. The desired gap needs growth exponential in the count itself.
