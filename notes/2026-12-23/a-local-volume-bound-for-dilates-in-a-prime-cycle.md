# A local volume bound for dilates in a prime cycle

The product of the archimedean dilation factors is the sharp constant in the algebraic sumset theorem for a fixed integral dilate. See [Conlon and Lim, Theorems 1.2 and 3.1](https://arxiv.org/pdf/2508.18586). Here the degree, the linear map and the prime can all change. The estimate below uses a large box of short translations in a finite cycle. It applies to the [two consecutive powers test](two-consecutive-powers-in-a-prime-cycle.md).

## A local hypothesis

Let $t$ be a sufficiently large integer, $m=t^{12}$ and $`2^{m-1}\le k=|C|\le2^m`$ with $`C\subset\mathbb F_p`$. Let $`\phi:\mathbb Z^d\to\mathbb F_p`$ be additive, $1\le d\le t^2$. Write $`Q_L=\phi([-L,L]^d\cap\mathbb Z^d)`$. Assume

~~~math
 \begin{aligned}
   &\ker\phi\cap[-e^{m^4},e^{m^4}]^d=\{0\},
   \\ & |C+Q_M|\le k e^{t^2},\qquad M=e^{t^8}.
 \end{aligned}                                                         \tag{1}
~~~

For a nonzero scalar $b$ in the prime field suppose an integral matrix $T$ satisfies $\phi(Tu)=b\phi(u)$ for all $u$, and $`\|T\|_{\infty\to\infty}\le e^{t^3}`$. Suppose $T$ is diagonalizable over $\mathbb C$, with eigenvalues $`\beta_1,\ldots,\beta_d`$ counted with multiplicity. Then

~~~math
           \boxed{\displaystyle
             |C+bC|\ge (1-O(1/t))\, k\prod_{\nu=1}^d(1+|\beta_\nu|).} \tag{2}
~~~

The constant is absolute. The proof uses only the original set $C$ and its box in (1). In particular all admissible dilates have this bound on the same set.

## Separating pieces while keeping almost all points

Join two elements of $C$ at radius $R$ if their difference belongs to $`Q_R`$, and take connected components. Use the $m^2+1$ radii $`R_i=k^{1+10i}`$, $0\le i\le m^2$. For a uniform point of $C$, the entropy of the component containing it decreases from at most $\ln k$ to a nonnegative number. Some step from $R$ to $k^{10}R$ has decrease $O(1/m)$. In each larger component keep just its most numerous child at radius $R$. This retains

~~~math
                 k'=\sum_i |C_i|\ge(1-O(1/m))k
~~~

points in the chosen children $`C_i`$. Indeed the decrease is the weighted mean of the conditional entropies inside the parents. Each such entropy is at least minus the log of the largest conditional probability, hence at least the discarded fraction.

Each $`C_i`$ has diameter at most $kR$ in the sense that all differences lie in $`Q_{kR}`$. Distinct children retained here are separated by more than $k^{10}R$. In the output $C+bC$ take the components at radius $k^2R$. They have diameter at most $k^4R$ since the output has at most $k^2$ points. For each $i,j$ the set $`C_i+bC_j`$ belongs to one output component $`D_{\ell(i,j)}`$, by the matrix norm bound and $`1+\|T\|\le k`$. For each fixed $j$, **the indices $\ell(i,j)$ are distinct as $i$ varies**. Otherwise subtract the same point of $`bC_j`$ from two points of one output component. This would put points of two different retained children within $`Q_{k^4R}`$.

By choosing an origin in each component we can write
$`C_i=c_i+\phi(A_i)`$, $`D_\ell=u_\ell+\phi(B_\ell)`$ with cardinalities preserved and integer coordinates of sup norm at most $kR$ and $k^4 R$, respectively. The origin corresponds to zero. Because $`c_i+b c_j`$ belongs to that output component there is a translation vector $`v_{ij}\in B_{\ell(i,j)}`$ with

~~~math
                    v_{ij}+A_i+T A_j\subseteq B_{\ell(i,j)}.          \tag{3}
~~~

Indeed the congruence lifts exactly by the kernel bound in (1), since $\ln(k^{10}R)=O(m^3)$. Likewise the sets $`A_i+([-M,M]^d\cap\mathbb Z^d)`$ map after translation injectively and disjointly into $`C+Q_M`$. No choice of global coordinates on $C$ is necessary.

## Densities at two scales

Let $`U_v`$ be uniform probability density on the open real cube $(-v,v)^d$ and define the local density of $`A_i`$ by

~~~math
             f_{i,v}(z)=\sum_{a\in A_i} U_v(z-a).
~~~

Regard $`f_{i,v}/k'`$ as a joint probability density $`P_v`$ on the disjoint copies of $\mathbb R^d$ indexed by $i$, with counting measure on the indices. Let $`\mathcal H(P)=-\sum_i\int P(i,z)\ln P(i,z)\,dz`$. For $1\le v\le M/2$,

~~~math
        \ln k'-d\ln 2\le\mathcal H(P_v)\le \ln k+t^2.                 \tag{4}
~~~

The lower bound follows from $`f_{i,v}\le(1+1/(2v))^d`$. For the upper bound, rounding to the nearest integer vector covers the supports by unit cubes of total volume at most $`|C+Q_M|`$ by disjointness and (1).

There exist $w,v$ with $v/w=\exp(t^4)$ and a common vector $h\in(-v,v)^d$ such that

~~~math
              \sum_i\int |f_{i,v}(z)-f_{i,w}(z-h)|\,dz
                               \ll k'/t .                            \tag{5}
~~~

To prove this, take consecutive scales in $1,e^{t^4},\ldots,e^{(t^4-1)t^4}$. By telescoping (4) some pair has $`\mathcal H(P_v)\le \mathcal H(P_w)+O(t^{-2})`$. Put $`P=P_w*U_v`$ with convolution in the real coordinate. Equivalently $`P=P_v*U_w`$. Thus $`\|P-P_v\|_1\le d w/v`$ by comparing translates of a uniform cube, and

~~~math
              |\mathcal H(P)-\mathcal H(P_v)|=o(t^{-2}).
~~~

Here both densities are at most one for large $t$, and their joint support has volume at most $k e^{t^2}$ since $`v+w+1<M`$. For $a,b\in[0,1]$ and $`\Delta=|a-b|`$, the difference of $a\ln a$ and $b\ln b$ is bounded in modulus by $\Delta\ln(e/\Delta)$. Integrating and using concavity gives the stated continuity estimate.

The average over $h$ of $`D_{\rm KL}(P_w(\cdot-h)\Vert P)`$ for $h$ distributed as $`U_v`$ is $`\mathcal H(P)-\mathcal H(P_w)\ll t^{-2}`$ by expansion of the logarithm. Pinsker's inequality and the triangle inequality now give (5) for some $h$.

## A volume inequality across the pieces

For bounded open input sets $`E_i\subset\mathbb R^d`$ and output sets $`G_\ell`$ suppose $`E_i+T E_j`$ lies in a translate of $`G_{\ell(i,j)}`$, with the distinctness property proved above. Then

~~~math
        \sum_\ell\mathop{\mathrm{vol}}G_\ell\ \ge
           \ \prod_{\nu=1}^d(1+|\beta_\nu|)\sum_i\mathop{\mathrm{vol}}E_i . \tag{6}
~~~

Make the same real linear change of variables on every set so that $T$ acts by real scalars on lines and complex multiplications on planes. Work one line or plane at a time. In each fiber parallel to that space replace each nonempty section of every set by an open ball of the same volume centered at zero in the fiber coordinate. These sets are still open by lower semicontinuity of section volume. This operation preserves the inclusions with the translation in that coordinate erased and the block of $T$ replaced by multiplication by the modulus of its eigenvalue. Indeed for each pair of nonempty input fibers, the output fiber at the prescribed sum of the other coordinates contains a translate of their corresponding sum. Brunn–Minkowski gives radius at least the sum of the first radius and the modulus times the second. This proves the claim simultaneously for all pairs.

After the last coordinate, write $D$ for the positive diagonal matrix of moduli. If a point $z$ belongs to $r>0$ of the new inputs, choose any one of these as $j$. Then $(I+D)z$ belongs to at least $r$ different outputs by letting $i$ range over those inputs. Integrate in $z$ and use $\det(I+D)$ to prove (6). This argument allows the sets on different pieces to have different shapes.

## Applying the inequality to the local densities

Take the scales and shift from (5). Write $`v'=v+\|T\|_{\infty\to\infty}w`$ and $`g_{\ell,v'}=\sum_{a\in B_\ell} U_{v'}(\cdot-a)`$. For $s>0$ let

~~~math
 \begin{aligned}
 E_i(s)&=\{z:f_{i,v}(z)>s,\ f_{i,w}(z-h)>s\},
 \\ G_\ell(s)&=\{z:g_{\ell,v'}(z)>(v/v')^d s\}.
 \end{aligned}
~~~

These sets are open. If $`z\in E_i(s)`$ and $`z'\in E_j(s)`$, choose a single $`a'\in A_j`$ within distance $w$ of $z'-h$ in sup norm. There are more than $(2v)^d s$ choices of $`a\in A_i`$ within $v$ of $z$. By (3) these give distinct points of $`B_{\ell(i,j)}`$ within $v'$ of $`v_{ij}+z+T(z'-h)`$. This is the hypothesis of (6) up to translations.

Integrating (6) in $s$ now gives

~~~math
      (v'/v)^d |C+bC|
        \ge \prod_{\nu=1}^d(1+|\beta_\nu|)
              \sum_i\int\min(f_{i,v}(z),f_{i,w}(z-h))\,dz .
~~~

The sum is at least $(1-O(1/t))k'$ by (5). Since $(v'/v)^d\le\exp(d e^{t^3-t^4})$, this proves (2).
