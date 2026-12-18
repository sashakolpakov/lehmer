# The Gaussian bound for fair binary carries between consecutive blocks

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, put $H=\ln M(\alpha)$, and let $s$ be the number of its conjugates on the unit circle. Count both members of each complex pair. Define

```math
D_\alpha=\prod_{|z|\ne1}\bigl||z|^2-1\bigr|^{-1/2},
```

where $z$ ranges over all conjugates. For a reciprocal minimal polynomial this is $\prod_{|z|>1}(|z|-|z|^{-1})^{-1}$. In particular a Salem number $\alpha>1$ has $D_\alpha=1/(\alpha-\alpha^{-1})$.

Write $c_u$ for the collision probability of two independent ordinary fair binary words on the first $u$ powers. Take blocks of lengths $u,v\ge1$ at positions $0,\ldots,u-1$ and $u+g,\ldots,u+g+v-1$, with $g\ge0$ unused positions between them. Write $c(u,g,v)$ for the collision probability on their union. Put

```math
V_0=D_\alpha e^{-gH}\left(\frac{uv}{u+v}\right)^{s/2},
\qquad C_d=1+\int_0^\infty t e^{-t^2/2}(1+2t)^d\,dt .
```

Then

```math
1\le\frac{c(u,g,v)}{c_u c_v}\le C_d\max(1,V_0).
\tag{1}
```

In particular a fixed source with no unit-circle conjugates has a bounded ratio at every pair of ordinary consecutive widths. With neutral conjugates, the cost grows at most as the $s/2$ power of the shorter width, independently of the longer prefix. A more precise independence estimate holds for every $T>0$:

```math
 V_0^{-2/d}\ge2(d\ln5+T)
 \quad\Longrightarrow\quad
 \frac{c(u,g,v)}{c_uc_v}\le(1-e^{-T})^{-1}.
\tag{2}
```

For a fixed source and $v\to\infty$ it is enough to have $gH-(s/2)\ln v\to+\infty$ for this ratio to tend to one uniformly over the prefix. This improves the gap needed to exclude all deterministic carries, where the neutral power is $s$. The Shannon entropy estimate uses the same half power for typical fair words. Estimate (1) concerns the probability of an exact collision, including its multiplicity. [Shannon carry estimate and radial bounds](../2026-12-17/the-neutral-dimension-in-the-fair-entropy-cost-of-a-carry.md)

## A translated endpoint bound

For any finite list of real vectors $a_i$ take independent fair bits, let $p(y)$ be their sum distribution, put $c=\sum_y p(y)^2$, and define $A(b)=\sum_y p(y)p(y-b)/c$. For any real linear functional $L$,

```math
 A(b)\le \exp\left(-\frac{L(b)^2}{2\sum_i L(a_i)^2}\right).
\tag{3}
```

If the denominator vanishes, the bound is zero for $L(b)\ne0$ and one otherwise. To verify the factor $1/2$, condition two independent binary words $U,V$ on coincident endpoints. The common endpoint $Y$ has probabilities $p(y)^2/c$. Given the entire difference tape $k_i=U_i-V_i$, the sites with $k_i=0$ have independent common fair digits. The other digits are fixed. Their conditional mean at each site, including the coincident ones, is $(1+k_i)/2$. Since $\sum_i k_i a_i=0$, the conditional mean of $L(Y)$ is always $h=(1/2)\sum_i L(a_i)$. The bound $\cosh t\le e^{t^2/2}$ gives

```math
\mathbb E e^{t(L(Y)-h)}\le\exp\left(\frac{t^2}{8}\sum_i L(a_i)^2\right).
```

Cauchy–Schwarz after multiplying the two square-root densities by $e^{t(L(y)-h)/2}$ and $e^{-t(L(y-b)-h)/2}$ therefore bounds $e^{tL(b)/2}A(b)$ by the right side. Minimizing at $t=2L(b)/(\sum_i L(a_i)^2)$ proves (3). [Translated common-endpoint argument for replicated words](a-width-independent-collision-ratio-for-a-fixed-number-of-binary-words.md)

If the vectors span $\mathbb R^d$, the best exponent in (3) is $-b^{\mathsf T}G^{-1}b/2$ for $G=\sum_i a_i a_i^{\mathsf T}$. Now use the usual power basis of $\mathbb Z[\alpha]$, write $A$ for multiplication by $\alpha$, $a_i$ for the coordinate vector of $\alpha^i$, and $G_u=\sum_{i<u}a_i a_i^{\mathsf T}$. When $u,v\ge d$, both prefix matrices are invertible. Writing $B=A^{u+g}$, the full matrix version of the collision bound is

```math
 \frac{c(u,g,v)}{c_u c_v}\le
 \sum_{y\in\mathbb Z^d}e^{-y^{\mathsf T}K^{-1}y/2},
 \qquad K^{-1}=G_v^{-1}+B^{\mathsf T}G_u^{-1}B,\qquad
 \det K=\frac{\det G_u\det G_v}{\det(G_u+B G_v B^{\mathsf T})}.
\tag{4}
```

Indeed condition on the difference of the two second-block endpoints being $y$. The first-block difference must be $-B y$. Each difference probability is its centered collision probability times its normalized autocorrelation. Applying (3) twice and summing gives (4), and the zero carry gives the lower bound of one. The determinant identity follows from $\det(I+CD)=\det(I+DC)$. For a consecutive cut the denominator determinant is $\det G_{u+v}$.

## The arithmetic packing bound

For each conjugate $z$ write $r_z=|z|$, $S_j(r)=\sum_{i<j}r^{2i}$ and

```math
v_z=\left(\frac1{S_v(r_z)}+\frac{r_z^{2(u+g)}}{S_u(r_z)}\right)^{-1},
\qquad V=\prod_z\sqrt{v_z}.
```

These quantities apply even at widths below $d$. For a carry $y\in\mathbb Z[\alpha]$, at each embedding $\sigma$ take as real linear functional the real part in the direction of $\sigma y$. Its square-sum on the second-block powers is at most $S_v(r_z)$. Apply (3) on the first block in the direction of $\sigma(\alpha^{u+g}y)$, with square-sum at most $S_u(r_z)$. This bounds the product of the two normalized autocorrelations by $e^{-|\sigma y|^2/(2v_z)}$ for every embedding, hence by $`e^{-\lVert y\rVert_*^2/2}`$ with $`\lVert y\rVert_*=\max_\sigma |\sigma y|/\sqrt{v_z}`$. No independence between conjugate embeddings is used.

At $r_z=1$ one has $v_z=uv/(u+v)$. At $r_z>1$ the first-block term gives $\sqrt{v_z}\le r_z^{-g}/\sqrt{r_z^2-1}$. At $r_z<1$ the second-block term gives $\sqrt{v_z}\le1/\sqrt{1-r_z^2}$. Thus $V\le V_0$. Reciprocal pairs $r,r^{-1}$ contribute $1/(r-r^{-1})$ to $D_\alpha$. At a nonreal conjugate the scaling acts on a real plane, so multiplying both conjugate factors in $V$ agrees with its real area scaling.

Distinct order elements have distance at least $a=V^{-1/d}$ in this norm, because the product of the absolute values of the embeddings of their difference is a positive integer. Disjoint max-norm balls of radius $a/2$ therefore bound the number of order elements in the ball of radius $t$ by $(1+2t/a)^d$. The volume comparison is in the real dimension $d$ of the archimedean space. Integrating the counting function against $`te^{-t^2/2}\,dt`$ bounds the total Gaussian mass by $C_d\max(1,V)$. This proves (1). In the shells $`ka\le\lVert y\rVert_*<(k+1)a`$, $k\ge1$, the nonzero mass is at most

```math
\sum_{k\ge1}(2k+3)^d e^{-k^2 a^2/2}
\le\sum_{k\ge1}(5^d e^{-a^2/2})^k,
```

using $2k+3\le5^k$. Since $a^2\ge V_0^{-2/d}$, this gives (2).

## Collision entropy at one finite width and at its reductions

Put $h_2(\alpha)=\lim_{N\to\infty}-N^{-1}\ln c_N$. The zero carry gives $c_{u+v}\ge c_uc_v$, so Fekete's lemma identifies the limit with $\inf_N(-\ln c_N)/N$. For every $m\ge1$ and $g\ge0$,

```math
 -\ln c_m\le(m+g)h_2(\alpha)+\ln C_d+
       [\ln D_\alpha+(s/2)\ln m-gH]_+ .
\tag{5}
```

In fact use $k$ length-$`m`$ ordinary blocks separated by $g$ empty sites. In (3) the bound $\sum_i L(a_i)^2\le S_u(r_z)$ for the embedding functional still holds when some sites in the prefix are empty, where $u$ is the full length of that prefix. Thus adjoining each block costs at most a factor $C_d\max(1,D_\alpha m^{s/2}e^{-gH})$ in excess of its standalone collision probability. Filling the gaps convolves with an independent endpoint law, which can only decrease the squared two-norm of the endpoint distribution. The resulting full collision probability is at most $c_m^k$ times that excess factor to power $k-1$. Divide its negative logarithm by $k$ and let $k\to\infty$ to obtain (5). In (5) one may instead use the logarithm of $(1-e^{-T})^{-1}$ for the entire excess cost when $D_\alpha m^{s/2}e^{-gH}\le[2(d\ln5+T)]^{-d/2}$.

In particular, choosing $g=\lceil s\ln m/(2H)\rceil$ gives

```math
0\le-\ln c_m-mh_2(\alpha)
\le\frac{s h_2(\alpha)}{2H}\ln m
      +h_2(\alpha)+\ln C_d+[\ln D_\alpha]_+ .
\tag{6}
```

For varying degrees one must retain the constants. The integral defining $C_d$ gives $\ln C_d=O(d\ln(2d))$ by the Gaussian moment integral (split at $t=1$ and use $(1+2t)^d\le(3t)^d$ for $t\ge1$). For reciprocal units with $q=(d-s)/2$ expanding conjugates and minimal-polynomial discriminant $\Delta$, one has

```math
 D_\alpha\le d^{(d+2q)/2}M(\alpha)^{d-1}/\sqrt{|\Delta|}.
```

Indeed pair every exterior root $z$ with $w=1/\bar z$ and replace the row of $z$ in the Vandermonde matrix by $(\mathrm{row}(z)-\mathrm{row}(w))/(z-w)$. Division by $z-w$ removes exactly the reciprocal radial differences in $D_\alpha$. The new row has norm at most $d^{3/2}|z|^{d-1}$ from the divided differences of the powers. Each unmodified row has norm at most $\sqrt d\max(1,|w'|)^{d-1}$ at its root $w'$. Hadamard's inequality bounds the determinant of the modified matrix, of magnitude $\sqrt{|\Delta|}D_\alpha$, as asserted. Thus for reciprocal units of bounded measure the unguarded error per site in (5) tends to zero whenever $d\ln(2m)=o(m)$ and $d\le m$. For the stronger multiplicative comparison (2) in growing degree, the explicit sufficient condition is

```math
gH\ge \ln D_\alpha+\frac{s}{2}\ln\left(\frac{uv}{u+v}\right)
     +\frac d2\ln(2(d\ln5+T)).
```

Take $T\to\infty$ to make the excess ratio tend to one.

Finally let $x\in\mathbb F_p^\times$ be a root of the minimal polynomial of $\alpha$ modulo $p$. Whenever $N^dM(\alpha)^{N-1}<p$, every fair binary partition of a subset of the first $N$ positions agrees before and after reduction. Indeed each signed difference $F$ has $|N_{\mathbb Q(\alpha)/\mathbb Q}(F(\alpha))|\le N^dM(\alpha)^{N-1}$, and the norm is divisible by $p$ if $F(x)=0$. Hence (1), (2) and (4) apply to the actual cyclic collisions when $u+g+v\le N$. Also $Y_N(x)\ge1/c_N\ge e^{Nh_2(\alpha)}$. Formula (5) supplies a lower bound for this exponent from the ordinary finite-width collision $c_m$ of that source, which can itself be read at the same $x$ if $m\le N$. A uniform lower bound for this exponent over all reciprocal sources still requires a further estimate.
