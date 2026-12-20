# The long-width excess of unused marks at a fixed unit

Fix a nontorsion algebraic unit $\beta$ with $0\lt H=\ln M(\beta)\lt\ln2$. Use the first $n$ powers starting at $1$ in the additive group of $\mathbb Z[\beta]$. Offer a uniform $j$-subset of the positions and retain each offered position independently with probability $1/2$. Write $P_{n,j}$ for the law of the retained sum and

~~~math
   T_{n,j}=\sum_y P_{n,j}(y)^3,
   \qquad B_{n,j}=\frac{T_{n,j-1}}{8T_{n,j}} .
~~~

In three independent experiments conditioned on equality of their sums, $B_{n,j}$ is the probability that a uniform offered position on each side, chosen independently, is unused on all three sides. Indeed conditioning each mark to be unused leaves the experiment with $j-1$ offers.

## The limiting probability

For every $0\lt\delta\lt1$ and every sequence $j/n\to\delta$ the limits exist and satisfy

~~~math
  h(\delta)=\lim_{n\to\infty}-\frac{\ln T_{n,j}}{2n},
  \qquad
  \boxed{\displaystyle B(\delta)=\lim_{n\to\infty}B_{n,j}
                  =\frac18\exp(2h'(\delta)).}                         \tag{1}
~~~

The function $h$ is continuously differentiable and $0\le h\le H$. An exponentially accurate count on the scale $n$ would generally give little information about adjacent ratios. Here the unused offered positions give both one-sided derivative inequalities and force the derivatives to coincide.

For some absolute $\delta_0>0$ and all $0\lt\delta\le\delta_0$, put $a=1-h(\delta)/H$. With absolute constants and the left side interpreted as zero at $a=0$,

~~~math
  \boxed{\displaystyle
  \frac{a}{\ln(e/a)}\ll B(\delta)-\frac18
     \ll \min\left\{1,\sqrt{\frac{Ha}{\delta}}\right\}.}               \tag{2}
~~~

In particular the excess is strictly positive exactly when $h(\delta)\lt H$. This applies also to units with conjugates on the unit circle. The same strict inequality can be tested with independent Bernoulli digits of mean $\delta/2$ in place of the fixed number of offers. At every hyperbolic unit the excess is strictly positive in this range.

In the same range, for $\delta/H$ sufficiently large the excess is at most $C\exp(-c\delta/H)$ with absolute constants. Thus strict positivity at individual hyperbolic units alone does not give the target $B>8/27$ uniformly. For units with neutral conjugates we leave open whether the excess can vanish at a small fixed density when $H$ is very small.

These limits also apply to reductions of this fixed unit at primes $p$ with $n=\lceil\log_2p\rceil$ along any sequence tending to infinity where a root exists modulo $p$. A nonzero difference of two sums has nonzero integer norm of absolute value at most $n^{\deg\beta}e^{nH}\lt p$ eventually. A new equality at a root would force $p$ to divide that norm.

## Concavity and the two choices of unused positions

Let $D_{n,j}=(2^j\binom nj)^3 T_{n,j}$ be the number of agreeing triples of experiments, keeping both the offered and the retained subsets. Write $b(x)=-x\ln x-(1-x)\ln(1-x)$ with the continuous endpoint values. Concatenation gives

~~~math
    D_{n+m,j+k}\ge D_{n,j}D_{m,k}.
~~~

In fact the sums on the second block are all multiplied by $\beta^n$. The count lies between $1$ and $3^{3n}$. Let $F$ be the upper concave envelope of the points $(j/n,n^{-1}\ln D_{n,j})$ over all widths and sizes, formed by taking the supremum over finite convex combinations at each density. Then

~~~math
 F(\delta)=\lim_{j/n\to\delta}\frac{\ln D_{n,j}}n,\qquad
 h(\delta)=\frac32(b(\delta)+\delta\ln2)-\frac12 F(\delta),            \tag{3}
~~~

where widths tend to infinity. For the upper bound use continuity of the bounded concave envelope in the interior. For the lower bound fix any such combination with mean density $\delta$, weights $w_i$ and widths $n_i$. Concatenate $\lfloor(1-\epsilon)n w_i/n_i\rfloor$ copies of each block. For fixed $\epsilon>0$ the remaining slots accommodate the remaining offers since their density tends to $\delta$. Fill these slots using no retained bits, then let $\epsilon$ decrease to zero. This proves the first limit and Stirling's estimate gives the second.

The support has size at most $\exp(nH+O_\beta(\ln(n+1)))$. In the real and complex embeddings the sums lie in a box of radii at most $n\max(1,|\sigma(\beta)|)^n$. Enlarge the box by a fixed fundamental domain of the embedded lattice and compare volumes, counting each complex radius twice. The bound $h\le H$ follows by Hölder. Also the empty retained set alone gives $h\le(3/2)\delta\ln2$.

Under the uniform law on agreeing triples let $K$ be the unused count on the first side. For fixed $0\lt u\lt1$ write $p_+=\Pr(K\ge uj)$ and $p_-=\Pr(K\le uj)$. Each event holds on all three sides simultaneously with probability at least the cube of its one-side probability, by conditional independence given the common sum and Jensen's inequality. For sufficiently small fixed $\epsilon>0$ let $\ell=\lfloor\epsilon n\rfloor$. Delete $\ell$ unused positions on each side for the high event, or add $\ell$ new unused offers on each side for the low event. Counting preimages gives

~~~math
 \begin{aligned}
 \frac{D_{n,j-\ell}}{D_{n,j}}
    &\ge p_+^3
       \left(\frac{\binom{\lfloor uj\rfloor}{\ell}}
                  {\binom{n-j+\ell}{\ell}}\right)^3,
 \\[2mm]
 \frac{D_{n,j+\ell}}{D_{n,j}}
    &\ge p_-^3
       \left(\frac{\binom{n-j}{\ell}}
                  {\binom{\lfloor uj\rfloor+\ell}{\ell}}\right)^3 .
 \end{aligned}                                                        \tag{4}
~~~

In the second line every resulting side has at most $\lfloor uj\rfloor+\ell$ unused offers to remove.

Suppose $\limsup n^{-1}\ln p_+=0$. Use the first line along a subsequence attaining this upper limit. Take logarithms, divide by $n\epsilon$, pass to the limit and then send $\epsilon$ to zero. The expansion $x b(\epsilon/x)=\epsilon\ln(ex/\epsilon)+O_x(\epsilon^2)$ gives

~~~math
   -F'_-(\delta)\ge 3\ln\frac{u\delta}{1-\delta}.
~~~

Likewise $\limsup n^{-1}\ln p_-=0$ implies

~~~math
    F'_+(\delta)\ge 3\ln\frac{1-\delta}{u\delta}.
~~~

Consequently the high event is exponentially unlikely for $u>u_-$, and the low event is exponentially unlikely for $u\lt u_+$, where

~~~math
              u_\pm=\frac{1-\delta}{\delta}\exp(-F'_\pm(\delta)/3).
~~~

Both numbers are positive and finite, and $u_+\le1$ by the second inequality applied with $u=1$, for which the addition count still holds. Concavity gives $u_-\le u_+$. A strict inequality would let us choose an intermediate $u$ for which two events covering the sample space are both exponentially unlikely. Thus $F$ is differentiable everywhere in the interior, hence continuously differentiable by concavity. Each of the three unused fractions converges in probability to

~~~math
                    u_-=u_+=\frac12 e^{2h'(\delta)/3}.
~~~

Taking the expectation of their product proves (1).

## Equivalent test with independent digits

Let $Q_{n,z}$ be the sum law for independent Bernoulli digits of mean $z/2$ on the same positions, for $0\lt z\lt1$. With $D(x\Vert z)$ denoting binary relative entropy,

~~~math
  g(z)=\lim_{n\to\infty}-\frac1{2n}\ln\sum_y Q_{n,z}(y)^3
       =\inf_{0\lt x\lt1}\left\{h(x)+\frac32D(x\Vert z)\right\}.        \tag{5}
~~~

Indeed $Q_{n,z}$ is the mixture of $P_{n,j}$ with binomial weights $w_j=\binom nj z^j(1-z)^{n-j}$. Its $\ell^3$ norm lies between the maximum of $w_j T_{n,j}^{1/3}$ and $n+1$ times that maximum, by positivity and the triangle inequality. Interior limiting densities give (5) by (3). For any maximizing subsequence tending to an endpoint use $n^{-1}\ln D_{n,j}\le F(j/n)$ and bound the endpoint value of $F$ by its interior limit there, as follows from concavity. Indeed the negative log of each cubed term divided by $2n$ equals

~~~math
  -\frac1{2n}\ln D_{n,j}
  +\frac32\left(\frac jn\ln\frac{2}{z}
                       -\left(1-\frac jn\right)\ln(1-z)\right).
~~~

For $z=\delta$ this gives $g(\delta)\le h(\delta)\le H$. If $h(\delta)=H$ then $h'(\delta)=0$. The function minimized in (5) is convex in $x$ by (3), since the entropy terms cancel. Its derivative vanishes at $x=\delta$, so $g(\delta)=H$. We conclude that

~~~math
          h(\delta)=H \quad\Longleftrightarrow\quad g(\delta)=H.
~~~

More generally the supporting line inequality for $F$ gives at any interior $x,\delta$

~~~math
    h(x)\ge h(\delta)+h'(\delta)(x-\delta)-\frac32D(x\Vert\delta).
                                                                        \tag{6}
~~~

## Entropy gained from random additional bits

Write $P=P_{n,j}$ and $\pi(y)=P(y)^3/T_{n,j}$. For the labels $v_i=\beta^i$, $0\le i\lt n$, put

~~~math
     \mathcal E=\sum_i\|\tau_{v_i}\sqrt\pi-\sqrt\pi\|_2^2.
~~~

The [one-position drift inequality](a-lower-bound-for-the-marked-triple-from-the-individual-positions.md#a-drift-inequality-by-toggling-one-position) gives for sufficiently small $j/n$

~~~math
         B_{n,j}-\frac18\ge c_1\frac{\mathcal E}n-C_1/j .
~~~

The same proof works on the free abelian group here since all laws in that argument have finite support. Equivalently, reduce its coordinates modulo a large integer preserving the supports and all their single translates.

For $t>0$ take independent Poisson counts $L_i$ of mean $t$ at the sites. Given $L=(L_i)_i$, add $L_i$ independent fair bits at each site and let $R_L$ denote the law of the total added sum. For Shannon entropy $\mathsf H$ the [one-bit entropy comparison](a-lower-bound-for-the-marked-triple-from-the-individual-positions.md#entropy-gained-by-adding-independent-masks) gives

~~~math
     \mathbb E_L\mathsf H(R_L)
     \le \mathbb E_L\mathsf H(\pi*R_L)
     \le \mathsf H(\pi)+C t\mathcal E
     \le -\frac12\ln T_{n,j}+C t\mathcal E.                            \tag{7}
~~~

In fact each added bit costs at most a constant times its site's squared Hellinger distance since earlier independent noise contracts this distance. The last inequality follows from $D_{\rm KL}(\pi\Vert P)\ge0$ and the definition of $\pi$.

Use power-basis coordinates in $\mathbb Z^d$ and Haar probability $dy$ on $\mathbb T^d$, and put $\theta_i=v_i^{\mathsf T}y$. For $s=c/(e^{2H}-1)$ put

~~~math
 J(s)=\int_{-1/2}^{1/2}e^{-su^2}\,du,\qquad
 \Phi_c(H)=\ln\frac{J(s)}{J(s+c)}.
~~~

By Parseval, the Poisson generating function and the [truncated Gaussian comparison](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list),

~~~math
  \mathbb E_L\sum_x R_L(x)^2
    =\int\exp\left(-t\sum_i\sin^2(\pi\theta_i)\right)dy
    \le\int\exp\left(-4t\sum_i\|\theta_i\|^2\right)dy
    \le e^{-n\Phi_{4t}(H)} .
~~~

Here $`\|\theta\|`$ denotes distance from the nearest integer, and [each successive charge of the powers](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber) is at least $H$. Jensen's inequality gives $\mathbb E_L\mathsf H(R_L)\ge n\Phi_{4t}(H)$ by first bounding Shannon entropy below by collision entropy. Substitution in (7) and passage to the limit give

~~~math
          B(\delta)-\frac18\ge c_2\frac{\Phi_{4t}(H)-h(\delta)}{t}
                \qquad(t>0).                                        \tag{8}
~~~

When $a>0$ take $t=K H\ln(e/a)$. The [truncation error](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs) satisfies $0\le H-\Phi_c(H)\ll c e^{-s/4}/\sqrt s$ for $s\ge1$. Since $e^{2H}-1\asymp H$ on our range, an absolute large $K$ ensures this error is at most $aH/2$ for $c=4t$. This proves the lower estimate in (2). For $a=0$ use (1) at the maximum.

## An upper estimate at every small density

For $0\lt\delta\le\delta_0$ we now know $h'(\delta)\ge0$. Decrease $\delta_0$ if necessary to keep it below $1/4$. In (6) set $x=\delta+\epsilon$, $0\lt\epsilon\le\delta$. Since $D(x\Vert\delta)\le\epsilon^2/(\delta(1-\delta))$,

~~~math
     h'(\delta)\le Ha/\epsilon + C\epsilon/\delta.
~~~

If $0\lt Ha\le\delta$, use $\epsilon=\sqrt{\delta Ha}$. Since $B\le1$, equation (1) gives $B-1/8\ll h'(\delta)$. For $Ha>\delta$ use the trivial bound. This proves the upper estimate in (2).

Finally, Maclaurin's inequality on the elementary symmetric means gives

~~~math
     |\widehat P_{n,j}(y)|
       \le\left(\frac1n\sum_i|\cos(\pi\theta_i)|\right)^j
       \le\exp\left(-\frac{2j}n\sum_i\|\theta_i\|^2\right).
~~~

Integrate, apply the same Gaussian comparison and use $`T_{n,j}\le\|P_{n,j}\|_\infty^2`$. We obtain $h(\delta)\ge\Phi_{2\delta}(H)$, which together with the truncation error and (2) proves the asserted exponentially small upper bound for $\delta/H$ large.

## Strictness at all hyperbolic units

Let $X$ be a Bernoulli digit of parameter $\delta/2$, and let $h_X$ be the Shannon entropy rate of sums with these independent digits. Then $h(\delta)\le h_X$. Indeed the order-three Rényi entropy $-(\ln T_{n,j})/2$ is at most $\mathsf H(P_{n,j})$. Split the positions into consecutive blocks of fixed length $k$ and a remainder. The sum is determined by the list of block sums, so its entropy is at most the sum of the block entropies plus $k\ln2$ for the remainder. On each full block the offer indicators converge jointly to independent Bernoulli variables of mean $\delta$, by sampling without replacement. Hence the unshifted retained block sum converges on a fixed finite set to the $k$-digit sum with law $Q_{k,\delta}$. The block shift multiplies the sum by a nonzero power of $\beta$ and preserves entropy. Divide by $n$, send $n$ to infinity and then $k$ to infinity.

Assume no conjugate has modulus one. Choose any [nontrivial homoclinic character](a-shannon-entropy-bound-for-bilateral-characters.md#the-bilateral-recurrence) $\psi$ and put

~~~math
       z_i=\psi(\beta^i),\qquad
       m=\prod_{i\in\mathbb Z}|1-\delta/2+(\delta/2)z_i|.
~~~

This product is positive since $\sum_i |1-z_i|\lt\infty$ and each factor is at least $1-\delta$. By the [bilateral entropy inequality](a-shannon-entropy-bound-for-bilateral-characters.md#the-bounds),

~~~math
      H-h(\delta)\ge H-h_X\ge tm-\mathcal P(t),
      \quad
      \mathcal P(t)=\lim_{N\to\infty}\frac1N
          \ln\int\exp\left(t\sum_{i=0}^{N-1}\Re\chi(\beta^i)\right)d\chi
~~~

for $t\ge0$, using Haar probability on the character group. Choose a positive integer $q$ with $|\sigma(\beta)|^q>2$ for some embedding $\sigma$. Within any one residue class modulo $q$, the powers admit no nonzero relation with coefficients in $`\{-1,0,1\}`$ by domination of the last term in this embedding. For $0\le qt\le1/2$ use $e^{qt x}\le(1+qt x)e^{Cq^2t^2}$ on $[-1,1]$. The product of the linear factors in each class integrates to one by absence of relations. Hölder across the $q$ classes gives $\mathcal P(t)\le Cqt^2$. Taking $t$ a small absolute multiple of $m/q$ proves

~~~math
                  H-h(\delta)\gg m^2/q>0 .
~~~

There is also a version without the spacing loss as $H\to0$ at fixed $0\lt\delta\lt1$. Put $p=\delta/2$. Then $m\le\exp(-p(1-p)\sum_i(1-\Re z_i))$. By [the energy estimate (2)](a-shannon-entropy-bound-for-bilateral-characters.md#the-bounds), $H\sum_i(1-\Re z_i)\to\infty$ uniformly in these characters. Consequently $2m\le H^2$ eventually. The [small pressure expansion (8)](a-shannon-entropy-bound-for-bilateral-characters.md#the-small-positive-pressure-and-the-fair-bit) at $t=2m$ yields

~~~math
                 H-h(\delta)\ge (1-o(1))m^2.
~~~

For $0\lt\delta\le\delta_0$ either lower estimate gives strict positivity in (2). If there is a neutral conjugate the bilateral character used here does not exist. Equations (1) through (8) remain valid, and in particular strictness still follows whenever $\delta\lt 2H/(3\ln2)$ by the empty retained set.

## Finite blocks and a quantitative Abel limit

For $0\lt z\lt1$ put

~~~math
  T_n^*(z)=\sum_y Q_{n,z}(y)^3,\qquad
  g_n(z)=-\frac1{2n}\ln T_n^*(z),\qquad A_n(z)=e^{2nH}T_n^*(z).
~~~

Write $k$ for the number of neutral conjugates, including both members of a complex pair, and put

~~~math
 C_\beta=3^{\deg\beta}
    \prod_{\sigma:\ |\sigma(\beta)|\ne1}
       \max\left(1,\frac1{\big||\sigma(\beta)|-1\big|}\right).
~~~

Then for every block length and every $z$,

~~~math
     \boxed{\displaystyle
     0\le g_n(z)-g(z)\le\frac{\ln C_\beta+k\ln n}{n}.}                 \tag{9}
~~~

To prove this, fix $z$ and let $L_n(u,v)$ be the law of the two differences of the second and third sums from the first among three independent $n$-digit sums. Hölder gives $`L_n(u,v)\le L_n(0,0)=T_n^*(z)`$. By independent concatenation,

~~~math
 T_{n+m}^*(z)=\sum_{u,v\in\mathbb Z[\beta]}
         L_n(-\beta^nu,-\beta^nv)L_m(u,v).
~~~

The term $u=v=0$ proves supermultiplicativity. In any nonzero term the embeddings of $u$ and $v$ have absolute values at most

~~~math
 R_\sigma=
 \begin{cases}
    \max(1,1/\big||\sigma(\beta)|-1\big|),&|\sigma(\beta)|\ne1,
    \\ \min(n,m),&|\sigma(\beta)|=1 .
 \end{cases}
~~~

For contracting embeddings use the last block, for expanding embeddings divide the first block by $\sigma(\beta)^n$, and for neutral ones use both bounds. Let $R=\prod_\sigma R_\sigma$. Distinct admissible $u$ are separated in the norm $\max_\sigma|\sigma(u)|/R_\sigma$ by at least $R^{-1/d}$, $d=\deg\beta$, since a nonzero difference has integer norm of absolute value at least one. Packing in the real $d$-dimensional embedding space thus gives at most $(1+2R^{1/d})^d\le 3^dR$ choices, and likewise for $v$. Hence

~~~math
  T_{n+m}^*(z)\le C_\beta^2\min(n,m)^{2k}T_n^*(z)T_m^*(z).
~~~

Concatenate copies of the same length $n$ one at a time and pass to the limit in (5) to prove (9).

This also gives a finite approximation to $h(\delta)$. In fact

~~~math
       h(\delta)=\sup_{0\lt z\lt1}
              \left\{g(z)-\frac32D(\delta\Vert z)\right\}.
~~~

One direction is immediate from (5). For the other choose $z$ so that $\ln(z/(1-z))=\ln(\delta/(1-\delta))+(2/3)h'(\delta)$. The convex function minimized in (5) then has derivative zero at $\delta$. Substituting $g_n$ in the supremum therefore approximates $h$ from above with error at most the right side of (9).

For $0\lt\delta\le\delta_0$ the exact test for strictness becomes

~~~math
           B(\delta)>\frac18
      \quad\Longleftrightarrow\quad
           A_n(\delta)>1 \text{ for some } n\ge1 .                     \tag{10}
~~~

Indeed $g(\delta)=\inf_n g_n(\delta)$ by supermultiplicativity, so this follows from (2) and (5). If $`D_*=H-g(\delta)`$, then for $0\lt r\lt1$,

~~~math
 0\le 2D_*-(1-r)^2\sum_{n\ge1} r^{n-1}\ln A_n(\delta)
      \le 2(1-r)\left(\ln C_\beta+k\ln\frac1{1-r}\right).              \tag{11}
~~~

This follows by summing (9), using the concavity of the logarithm for the mean of $\ln n$ under the geometric weights $(1-r)r^{n-1}$. On saturation all $A_n(\delta)$ lie in $[C_\beta^{-2}n^{-2k},1]$.

Finally any lower bound $`0\lt D_0\le D_*`$, for instance $\ln A_n(\delta)/(2n)$ from a successful block, gives

~~~math
    B(\delta)-\frac18\gg
           \frac{D_0}{\delta+H\ln(eH/D_0)} .                           \tag{12}
~~~

To see this, minimize (6) after adding $(3/2)D(x\Vert\delta)$. Since $h'(\delta)\ge0$, we get $`D_*\le H-h(\delta)+\delta h'(\delta)`$. If the first term is at least $D_0/2$, apply (2). Otherwise use (1) and $h'(\delta)\ge D_0/(2\delta)$. The finite length required for (10) can still depend on the unknown deficit. These estimates give no uniform cutoff across units.
