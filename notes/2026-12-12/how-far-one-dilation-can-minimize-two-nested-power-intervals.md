# How far one dilation can minimize two nested power intervals

Let $u$ be a fixed nontorsion algebraic unit of degree $d$, with $H=\log M(u)<2\log2$. Write $\ell_i=\log|u_i|$ for its conjugates, $a_i=\max(0,\ell_i)$ and $b_i=\max(0,-\ell_i)$. Thus $\sum a_i=\sum b_i=H$. At a degree-one reduction $u\mapsto y\pmod p$ put $m=\lfloor(\log_2 p)/2\rfloor$. For a nonzero dilation $t$ let $l_n(t)$ be the length of the shortest circular interval containing $t,ty,\ldots,ty^{n-1}$, and set $L_n=\min_t l_n(t)$. The outer and inner intervals may each choose their own translation.

Choose positive integers $\Delta\to\infty$ with $\Delta=o(m)$. For $0\le\theta\le1$, $\lambda\ge0$, put $s=-\lfloor\theta\Delta\rfloor$, $T=\lambda\Delta$, and define

```math
      J(s,T)=\min_{t\ne0}\max\{l_m(t),e^{-T}l_{m+\Delta}(t y^s)\}.
```

Both entries record the same dilation of one power orbit, with the shorter exponent interval nested in the longer. At all sufficiently large degree-one reductions of this source,

```math
   \lim_{p\to\infty}\frac{\log(J(s,T)/L_m)}{\Delta}
       =\frac1d\sum_{i=1}^d\big((1-\theta)a_i+\theta b_i-\lambda\big)_+ .
```

Here $x_+=\max(0,x)$. In particular at $\theta=0$ the negative of the right derivative in $\lambda$ is the fraction of conjugates with $|u_i|>e^\lambda$. At $\theta=1$ it is the fraction with $|u_i|<e^{-\lambda}$. Thus the finite function of two weighted interval lengths determines the full multiset of expanding and contracting log moduli with relative multiplicities, including the remaining mass at modulus one. The ordinary two-width estimate determines only their summed positive part. [Single-window estimates](the-rank-and-volume-needed-to-cover-ordinary-powers-in-a-prime-cycle.md#the-shortest-arithmetic-progression-at-two-widths)

## A lattice upper bound for the simultaneous minimum

Write $X=\log p$. Give the coordinate at the $`i`$th embedding the radius

```math
 W_i=\max\{ e^{(m-1)a_i},\ e^{-T+s\ell_i+(m+\Delta-1)a_i}\}.
```

Let $V=\prod W_i$. A complex place uses one radius for each of its two real coordinates. The lattice of the order $\mathbb Z[u]$ normalized by these radii has covolume $`2^{-r_2}\sqrt{|\mathop{\mathrm{disc}}P|}/V`$ for the monic minimal polynomial $P$. Powers with negative indices belong to the order since $u$ is a unit. The dual of the index-$`p`$ residue kernel has a nonzero vector of sup norm at most $\sqrt2(V/p)^{1/d}$ by Minkowski's theorem. Its pairings with the short powers have magnitude at most $\sqrt2 d(V/p)^{1/d}$. Those with the long shifted powers have magnitude at most $e^T$ times this bound. The character is nontrivial for large $p$, since the bound on the first $d$ powers tends to zero and they form a rational basis. Indeed

```math
    \log V=(m-1)H+F,\qquad
    F=\sum_i(\Delta a_i+s\ell_i-T)_+,\qquad
    0\le F\le\Delta H .
```

The last inequality uses $-\Delta\le s\le0$, so $\Delta a_i+s\ell_i\ge0$ and their sum is $\Delta H$. A nontrivial character gives a common dilation in both windows. Allowing one additional residue for rounding each interval gives

```math
    \log J(s,T)\le (1-1/d)X+((m-1)H+F)/d+O(\log(2d)).
```

In the indicated range $J(s,T)e^T=o_u(p)$. This ensures that the integer recurrences used next apply to both windows. The bound and the recurrence proof below also apply at larger $\Delta,T$ whenever the displayed dual bound makes $J(s,T)e^T=o_u(p)$ and the short-basis pairings tend to zero.

## A determinant lower bound for the same dilation

Choose a minimizing $t$. Lift a shortest arc in each window to ordinary integers and take its consecutive differences. At global position $j$ the difference reduces to $t(y-1)y^j$. The short differences have magnitude less than $J$ and the long differences have magnitude less than $e^T J$. Since these are $o_u(p)$, the two differences agree as integers on the whole overlap. Each full window of the recurrence $P$ is zero as an integer, since its absolute value is less than $p$ and it vanishes modulo $p$. The finite long sequence therefore extends to a rational recurrence with characteristic polynomial $P$, and the short sequence agrees with it. Denote the global differences by $g_j$. For large $p$, $y\ne1$ since $u-1$ has nonzero norm.

Put $B_h=(g_{h+i+j})_{0\le i,j<d}$, $B=B_0$, $k=m-2d$ and $k'=m+\Delta-2d$. The four matrices $B,B_k,B_s,B_{s+k'}$ use only the respective observed windows, including at their endpoints. One has $B_h=BC^h$, with $C$ the matrix of multiplication by $u$ in its power basis. The associated functional $u^j\mapsto g_j$ is nonzero since $g_0\not\equiv0\pmod p$. Its pairing $(v,w)\mapsto\ell(vw)$ on the field is nondegenerate, so $\det B\ne0$. The reduction of $B$ has rank at most one and therefore $|\det B|\ge p^{d-1}$.

For independent unit complex scalars $z_1,z_2,z_3$, every entry of

```math
    B+z_1B_k+e^{-T}z_2B_s+e^{-T}z_3B_{s+k'}
```

has magnitude at most $4J$. Its determinant factors as $\det B$ times the corresponding product of linear polynomials $1+z_1u_i^k+e^{-T}z_2u_i^s+e^{-T}z_3u_i^{s+k'}$. The geometric mean of each factor's magnitude on the three-torus is at least the largest absolute value of its four coefficients. For a chosen nonconstant coefficient this follows by applying Jensen's formula in that variable first. For the constant coefficient apply it successively in all variables. As a result, Hadamard's inequality gives

```math
       (4\sqrt d J)^d\ge p^{d-1}e^{kH+F}.
```

Indeed the first two coefficients contribute maximum log $ka_i$ and the last two maximum log $-T+s\ell_i+k'a_i$, giving precisely the excess $F$. Using the two-matrix version $B+zB_k$ and the single-window dual bound gives $\log L_m=(1-1/d)X+mH/d+O(\log(2d)+H)$ whenever the integer recurrence holds. Consequently

```math
                   \log(J/L_m)=F/d+O(\log(2d)+H)
```

with an absolute implied constant, uniformly in the position of the shorter window. The floor in $s$ affects $F$ by at most $2H$. Dividing by $\Delta$ proves the limit.

## The cost of keeping or sliding a minimizer

Let $K(s)$ be the least factor by which the two windows, each relative to its own shortest possible length, can be simultaneously approximated by that prescribed shift of one dilation. In the formula for $J$, choose $T=\log(L_{m+\Delta}/L_m)$ and divide by $L_m$. The individual interval bounds give $T=\Delta H/d+O(\log(2d)+H)$. Therefore

```math
  \log K(-\lfloor\theta\Delta\rfloor)
    =\frac{\Delta}{d}\sum_i
       \big((1-\theta)a_i+\theta b_i-H/d\big)_+
          +O(\log(2d)+H).
```

The same conclusion holds at the full doubled width $\Delta=m$ if $H<(2/3)\log2$. Indeed the single-window estimates still give this value of $T$, and the simultaneous dual bound times $e^T$ is $o_u(p)$ since $3mH<X-c_u m$. Thus the common recurrence holds at all positions in the long block.

For a reciprocal polynomial the multisets of $\ell_i$ and $-\ell_i$ agree. The sum in the last display is convex and symmetric about $\theta=1/2$, so its minimum is $\sum_i( |\ell_i|/2-H/d)_+$. This is positive unless every conjugate has exactly the same absolute log modulus. For a Salem number of degree $d\ge4$ it equals $(1-2/d)H$. Even after choosing the best position of the old window inside the new one, the common dilation must lose a factor

```math
             \exp\!\left(\frac{\Delta}{d}(1-2/d)H
                           +O(\log(2d)+H)\right).
```

For instance a fixed approximation factor $K$ can persist over at most $O(d(\log(2d)+H+\log K)/H)$ additional sites at such a source in the stated range. Exact or uniformly approximate minimizers of the two individual windows must eventually differ across all overlapping shifts. This switching obstruction applies even when the source has small measure.

## The exceptional reciprocal shape

Suppose that every absolute log modulus of a reciprocal unit is equal and nonzero. All its conjugates lie on two circles of radii $R>1$ and $R^{-1}$. Let $U$ be the product of all outer conjugates and put $M=|U|=M(u)$. These are algebraic units and $U$ is real. For each outer conjugate $z$, the product $z\bar z$ equals $R^2$, including for real conjugates. Under a Galois automorphism $g$, each $g(z)g(\bar z)$ is the same number $g(R^2)$. Its modulus is one of $R^2,1,R^{-2}$. In the first case all outer conjugates are mapped to outer conjugates and $g(U)=U$. In the third they are all mapped to inner conjugates, and $g(U)=1/U$, since a nontorsion irreducible reciprocal unit polynomial has even degree and constant coefficient one. In the middle case $|g(U)|=1$, since $U^2$ is the product of all the $z\bar z$ over outer conjugates. Therefore all conjugates of $M$ are $M,1/M$, or have modulus one. Its integral unit norm forces $1/M$ to occur. Thus $M$ is either a Salem number or a reciprocal quadratic unit, and its own log Mahler measure is exactly $H$. The exact exceptional radial shape can in this way be reduced to a source with just one pair of conjugates off the unit circle. A degree-independent lower bound for $H$ is still missing.

## Which ideals and units implement changes of minimizer

Fix positive $c_1<c_2$ with $c_2H<2\log2$ and take any widths $c_1m\le n\le c_2m$ at the same prime. For each width choose any minimizing dilation $t_n$. At all sufficiently large degree-one primes the associated integer consecutive differences give a trace functional $`g_j=\mathop{\mathrm{Tr}}(v_n u^j)`$. Set $q_n=P'(u)v_n$. The first $d$ differences show $q_n\in\mathbb Z[u]$. Specifically, for a conjugate $u_i$ one has $P'(u_i)(v_n)_i=\sum_{j<d}c_j(u_i)g_j$ where $\sum c_j(u_i)Z^j=P(Z)/(Z-u_i)$. The last $d$ differences give the same bound after multiplication by $u_i^{n-d-1}$. These identities and the single-window upper bound give

```math
  \log|\sigma_i q_n|
     \le (1-1/d)X+n(H/d-a_i)+O_u(1).
```

Let $\mathfrak p$ be the marked prime of the full ring of integers. Discard the finitely many primes dividing $`\mathop{\mathrm{disc}}P`$, so reduction of the power order and the full ring agree modulo $p$. For $k$ in the kernel of the marking on the power order the functional represented by $v_n k/p$ is integral on that order. Applying the first-window interpolation identity to its functional values gives $q_n k\in p\mathbb Z[u]$. At every other prime above $p$ one can choose such a $k$ that is a unit there, by the Chinese remainder theorem. Thus $q_n$ lies in $\mathfrak a_p=p\mathfrak p^{-1}$, of norm $p^{d-1}$. Its reduction at $\mathfrak p$ is $t_n(y-1)P'(y)\ne0$, by evaluating the interpolation formula there. [Trace interpolation and the reduction kernel](the-rank-and-volume-needed-to-cover-ordinary-powers-in-a-prime-cycle.md#the-shortest-arithmetic-progression-at-two-widths)

The coordinate upper bounds sum to $(d-1)X+O_u(1)$, and the ideal bound gives $\log|N(q_n)|\ge(d-1)X$. Therefore each coordinate satisfies the two-sided estimate

```math
       \log|\sigma_i q_n|
             =(1-1/d)X+n(H/d-a_i)+O_u(1).
```

In particular $(q_n)\mathfrak a_p^{-1}$ ranges over integral ideals of bounded norm, in a finite list independent of $p,n$ and of the minimizer. If two widths use the same ideal then $\varepsilon=q_{n'}/q_n$ is a unit of the full ring, reduces to $t_{n'}/t_n$ at the mark, and satisfies

```math
        \log|\sigma_i\varepsilon|=(n'-n)(H/d-a_i)+O_u(1)
                 \qquad(1\le i\le d).
```

Take one more equally spaced width than the number of ideals in this finite list. For every sufficiently large prime two of them use the same ideal and have $n'-n\gg_u\log p$. If the vector $(H/d-a_i)_i$ is outside the real span of $(\ell_i)_i$, then the resulting unit is multiplicatively independent of $u$ for large $p$. Any multiplicative dependence would put its log vector exactly in that span. This gives an arithmetic unit implementing the change of the modular minimizing dilation. A reduction can identify distinct algebraic units modulo the chosen prime.

For a Salem unit $u$ of degree $d\ge4$, let $K^+=\mathbb Q(u+u^{-1})$ be the totally real trace field, and define $v=N_{\mathbb Q(u)/K^+}(\varepsilon)^{-1}$. At its distinguished real embedding the log magnitude of $v$ is $(n'-n)(1-2/d)H+O_u(1)$. At each other embedding it is $-(n'-n)2H/d+O_u(1)$. Thus $v$ or $-v$ is a Pisot unit for all sufficiently large selected primes. It generates $K^+$ since the distinguished conjugate has magnitude greater than one at just one embedding of $K^+$. The unit supplied by the two extremal intervals therefore records both their residue dilation ratio and a distinguished direction in the real trace field.

## A uniform profile at individual slow prime marks

The full-width estimate admits a version for varying degree, without first fixing a source. Write $X=\log p$, $A=\log(p/L_m)$ and $G=\log(L_{2m}/L_m)$. Consider any sequence of primes and marks with $A\ge(\log X)^5$, $`\mathop{\mathrm{ord}}_p(y)>50(X/A)^2`$ and $G/A\to0$. For fixed $\xi\ge0$, $0\le\theta\le1$, use $\Delta=m$, $s=-\lfloor\theta m\rfloor$ and $T=\xi G$ in the definition of $J$. At the marked unit $u$ of this prime one has

```math
     \frac{\log(J(s,T)/L_m)}{G}
       =\frac1H\sum_i
         \left((1-\theta)a_i+\theta b_i-\frac{\xi H}{d}\right)_+
           +o(1).
```

The error is uniform in the offset $\theta$ and for $\xi$ in each fixed bounded interval. In particular $\xi=1$ gives the relative cost of keeping a minimizing dilation under sliding. At reciprocal sources, optimizing over all offsets gives $\sum_i(|\ell_i|/2-H/d)_+/H+o(1)$. This lies at least at the fraction of unit-circle conjugates, since their deficits from the mean are exactly $H/d$ and sum of deficits equals sum of excesses.

Indeed $A_{2m}=A-G\ge A/2$ eventually. With $D=\lceil4X/A\rceil$ the two-width Hankel theorem gives a shared marked factor $P$, $d\le D$, $H\to0$, $dA=X-mH+O(D\log(2D))$ and $dG=mH+O(D\log(2D))$. Here $D\log(2D)=o(mH)$ by Dobrowolski and the short-interval cutoff. In particular $P$ is a unit polynomial eventually. [Exact hypotheses and two-width estimates](how-a-short-circular-interval-forces-an-integral-unit-recurrence.md#testing-only-the-shorter-interval)

With this source the dual upper bound for $J$ applies directly. The normalized volume is at most $\exp(2mH)$, with $mH=o(X)$ and $d\log(2d)=o(X)$. Since $F\le mH$, the bound gives $\log(p/J)\ge A-O(mH/d+D\log(2D)/d)=(1-o(1))A$. Also $T=O(G)=o(A)$, so $e^T J\le p\exp(-(1-o(1))A)$. Thus all integer differences in the two minimizing windows have magnitude less than $p/4$ and agree on their overlap. The smallness here does not presume that the native recurrence $P$ is already exact on those lifted differences.

Apply the rectangular Hankel rank argument to the long window of this joint minimizer. Its differences have magnitude less than $e^T J$, whose deficit from $p$ in logs exceeds $A/2$. A column kernel on $D+1$ columns gives a block after trimming at most $D$ entries at each end, extended by a minimal two-sided rational recurrence of primitive polynomial $Q$ and degree $r\le D$. The unweighted two-window determinant estimate on that block gives $\log M(Q)=O(1)$. A marked irreducible factor of $Q$ has to equal $P$ by the resultant and discriminant argument, since the degrees are at most $D$ and the log measures are bounded. Other factors and repeated factors of $Q$ are allowed.

Start the four $r$-by-$`r`$ Hankel windows at positions $h,h+k,h+s,h+s+k'$, with $h=D$, $k=m-4D$, and $k'=2m-4D$. Each lies inside the observed central block even after trimming, and the first two lie inside the short window. Use the basis of $\mathbb Q[Z]/(Q)$ and the pairing from the central extension. Its minimality gives nondegeneracy, also after shifting to $h$ since the constant coefficient of $Q$ is nonzero. The determinant of the first Hankel matrix has magnitude at least $p^{r-1}$ by reduction modulo $p$. The determinant with three phases factors as above even for a reducible recurrence, using the eigenvalues of its companion with algebraic multiplicity. Its Jensen lower bound retains all roots of $P$; each remaining factor has geometric mean at least one from its constant coefficient. Therefore

```math
     d\log(p/J)\le r\log(p/J)
        \le X-kH-\sum_i(ma_i+s\ell_i-T)_++r\log(4\sqrt r).
```

Combining with the dual upper bound and the one-width formula gives $d\log(J/L_m)=\sum_i(ma_i+s\ell_i-T)_++O(D\log(2D))$. Substituting $dG=mH+o(mH)$ and $T=\xi G$ gives the asserted profile. The formula estimates the convex function itself; computing slopes from a finite mesh introduces an additional difference-quotient error.
