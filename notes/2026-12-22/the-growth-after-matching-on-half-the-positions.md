# The growth after matching on half the positions

Let $p$ be an $n$-bit prime, $x$ an element of order $r\ge n$ modulo $p$, and $\delta$ the [expected unmatched fraction](matching-at-half-the-positions-and-the-entropy-of-210-roots.md) at step one for a uniform set of $\lfloor n/2\rfloor$ positions among $1,\ldots,n-1$. Assume $\delta\to0$. There is **no minimizing assumption**. All logs are natural.

For $t=1$ read a word at $x$. For $t=2$ read the same word at both $x$ and $x^{-1}$. Let $`S_t(m,b)`$ be the log number of distinct readings from $m$ positions starting at zero, each with digits $0,\ldots,b$. Write $`S=S_1(n,1)`$ and put

~~~math
     h=\max\{h_n,2\ln p/r\},\qquad a=\pi\delta^2/8,
~~~

where $`h_n`$ is the least positive log Mahler measure of a unit of degree at most $n$.

## A finite count at two widths

For each fixed $A>0$, uniformly for $n\le m\le n\delta^{-A}$,

~~~math
 \boxed{\displaystyle
 \min\{t\ln p,S+(m-n)h\}-o(n)
   \ \le\ S_t(m,1)\ \le
 \ \min\{t\ln p,S+(m-n)(1+o(1))a\}+o(n).}                         \tag{1}
~~~

In particular, if $a/h\to1$, the entire profile is

~~~math
   S_t(m,b)=\min\{t\ln p,S+(m-n)h\}+o(n)
                 \qquad(m\ge n,\ \ln b=O(1/h)).                    \tag{2}
~~~

This retains the initial log count even if it is a positive fraction of $n$. The same formulas apply to Shannon entropy with independent uniform digits. The error is additive in logarithms. Reaching $t\ln p$ to this accuracy need not mean covering the group.

## The formula with all slopes

There is a single monic integral polynomial $G$ with constant coefficient $\pm1$ and

~~~math
          d=\deg G=O(n\delta^2),\qquad H_G=\ln M(G)\le(1+o(1))a .
~~~

Use the monic integral divisors $R$ of $G$ satisfying $R(x)=0\bmod p$. Put $`d_R=\deg R`$, $`H_R=\ln M(R)`$ and let $`F_R(m)`$ denote the log covolume of the lattice of fitting multiples of $R$ on $m$ sites. Equivalently it is half the log determinant of the Gram matrix of the first $`m-d_R`$ shifts of $R$ in coefficient norm. Define

~~~math
     B(m,b)=\min_R\{F_R(2n)+(m-2n)H_R+d_R\ln b\}.
~~~

Then for every fixed $A>0$, **simultaneously at all digit bounds** $b\ge1$ and all $n\le m\le n\delta^{-A}$,

~~~math
       \boxed{\displaystyle S_t(m,b)=\min\{t\ln p,B(m,b)\}+o(n).}     \tag{3}
~~~

This also holds for Shannon entropy with independent uniform digits. When $`m\lfloor\log_2(b+1)\rfloor\ge n\delta^{-1/2}`$ it holds even for the negative log of the largest probability. In particular $`S_1(m,b)=\min\{\ln p,S_2(m,b)\}+o(n)`$. Before the first reading saturates, adding the inverse reading gives only $o(n)$ additional log size. The intercepts satisfy $`F_R(2n)\ge S-o(n)`$ for every candidate, with equality up to $o(n)$ for $G$. Every slope lies in $[(1-o(1))h,(1+o(1))a]$.

The same proof allows any range $n\le m\le M$ with $\delta^2\ln(M/n)=o(1)$ in (1) and (3). This condition makes both the logarithmic excess and the binomial error below $o(n)$.

## A single polynomial with the correct initial cost

For $t=1,2$ let $`\Lambda_t(m)`$ be the lattice of integer relations on the $m$ columns of the reading. For $u>0$ put

~~~math
 C^t_u(m)=\min_{M\subseteq\Lambda_t(m)}
          \{\ln\det M+u(m-\mathop{\mathrm{rank}}M)\}.
~~~

Use Euclidean covolumes and the greatest rank at a tie. We use the [nesting and active-coordinate estimates](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#one-deletion-and-its-cost). Minimizers nest as the threshold increases and under isometric placement of a shorter interval into a longer one. Costs are nondecreasing and concave in width by submodularity and translation. The latter holds also for the pair of readings since a shift acts by an invertible diagonal map.

Let $L=\ln(1/\delta)$, $w=\lfloor n/\sqrt\delta\rfloor$, $v=\delta^{1/16}$ and $U=\sqrt L$. Use the construction in the [endpoint determinant theorem](the-endpoint-leverage-and-angular-clusters-at-half-density.md#the-lift-and-the-interval-of-comparison) with this smaller $U$. We detail the changes. At $w$ the codimension $`b_v`$ at threshold $v$ for one reading is $O(n/L)$ by that proof. Moreover

~~~math
                 C^1_v(w)\le S+o(n),\qquad
                 S\le\tfrac12\ln p+o(n).                             \tag{4}
~~~

Indeed the [repetition bound (4)](entropy-and-support-on-longer-words-from-one-endpoint.md#repetition-and-the-dimension-of-the-projection) at a fixed large threshold bounds the first cost by $E+O(wJ\ln(2+E/(wJ)))$ where $E\le S$ is the expected entropy on the sampled half and $J\le\delta\ln2$ is the mean information about the new bit. The error is $o(n)$. The same note gives $S=E+o(n)$ and $E\le\lfloor n/2\rfloor\ln2$.

Padding the minimizer at $v$ shows $`C^1_U(l)\le S+o(n)`$ on $`w\le l\le w+b_v`$. Thus all these minimizers are saturated in the ambient integer lattice, since a nontrivial saturation index would be at least $p$. At a pair of consecutive equal codimensions, take the lower width $`W\in[w,w+b_v)`$ and its polynomial $G$. The minimizer is the entire lattice of fitting multiples of $G$. The proof in the linked note gives monicity up to sign and unit constant term. Its entropy loss estimate is $O(w\exp(-c e^{2U}))$, still sufficient in (5) there since $e^{2\sqrt L}/L\to\infty$. All subsequent linear observation and determinant arguments are unchanged. In particular

~~~math
  F_G(W)+Ud\le S+o(n),\qquad
  H_G\le F_G(2n)-F_G(2n-1)\le(1+o(1))a,\qquad d\ll n\delta^2.       \tag{5}
~~~

Every irreducible factor is reciprocal up to sign by the [small-measure criterion](a-lower-bound-for-every-small-endpoint-deficit.md#a-contracting-observation). No cyclotomic factor can vanish at $x$. Indeed its order would be a multiple of $r$, and $r>w$ in the small deficit argument. The nonzero minimizing lattice at $v,w$ consists of multiples of $G$ by nesting. It would annihilate distinct roots of unity at log determinant per rank at most $v$, contradicting the [cycle bound (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle).

Thus every candidate $R$ has a nontorsion irreducible factor $P$ through $x$. Both $x$ and $x^{-1}$ are roots of $P$ modulo $p$. Taking the resultant with $T^r-1$ gives

~~~math
     2\ln p\le rH_P+d_P\ln2,\qquad
          (1-o(1))h\le H_P\le H_R\le H_G .
~~~

The [projected cube bound (8)](the-support-cost-in-the-half-mask-bound.md#a-polynomial-at-a-fixed-threshold) gives $`S\le F_R(2n)+O(d\ln(2n/d))=F_R(2n)+o(n)`$. Monotonicity and (5) give the other direction for $G$. Finally the [logarithmic excess estimate (1)](a-logarithmic-bound-for-the-excess-at-every-divisor.md) gives uniformly in the divisors at $2n\le l\le 2n\delta^{-A-1}$,

~~~math
           F_R(l)=F_R(2n)+(l-2n)H_R+o(n).                             \tag{6}
~~~

Indeed the error is $`O_A(n\delta^2(1+L))`$. We may enlarge $A$ by a fixed amount anywhere below.

## Increasing the threshold

At $W$, the minimizer for one reading at $U$ is admissible for the pair since $G$ vanishes at both roots. It therefore minimizes with greatest rank for both. For $m\ge W$ and $u\ge U$, nesting puts all fitting multiples of $G$ inside the new minimizer. Its codimension is at most $d$ and cannot increase with the width, since a nonzero space and its shift together gain at least one dimension.

For each $m\ge W$ some $l\in[m,m+d]$ has equal codimension at $l$ and $l+1$. At that $l$,

~~~math
    C^t_u(l)=\min\left(t\ln p,\min_R\{F_R(l)+u d_R\}\right).          \tag{7}
~~~

To see this, full rank has minimum cost $t\ln p$ by surjectivity, using $1,T$ for the pair since $x\ne x^{-1}$. In smaller rank the [consecutive-width argument](../2026-12-21/a-totient-obstruction-at-minimizing-multipliers.md#growth-of-the-two-readings-at-the-boundary) makes the span that of all fitting multiples of a monic divisor $R$ of $G$, integral by Gauss's lemma. Indeed the span meets both ends, contains the shifts of $G$ and gains exactly one dimension on adjoining its shift. The saturated lattice in that span consists of the integral fitting multiples by monic division. If $R(x)\ne0$, then $R(x^{-1})\ne0$ by reciprocity. Its fitting multiples map onto all $t$ readings using $R,TR$, so restriction to the kernel costs index $p^t$ and cannot beat full rank. Otherwise the entire saturated lattice is admissible. All candidates on the right are trials, proving (7).

By concavity in width, $`0\le C^t_u(l)-C^t_u(m)\le (l-m)t\ln p/m=o(n)`$. Thus by (6) and (7), uniformly for $m$ in (3) with $m\ge W$ and every $u\ge U$,

~~~math
 C^t_u(m)=\min\left(t\ln p,
            \min_R\{F_R(2n)+(m-2n)H_R+u d_R\}\right)+o(n).            \tag{8}
~~~

This extends down to $m=n$. In fact $`C^t_U(n)\ge C^1_U(n)\ge S-o(n)`$ by the [entropy upper bound (6)](entropy-and-support-on-longer-words-from-one-endpoint.md#repetition-and-the-dimension-of-the-projection) applied to the minimizing lattice, since the full entropy is at least $E$ and $U$ exceeds the absolute covariance constant. At $W$ the cost is at most $S+o(n)$ by (5). The right derivative in $u$ is the minimizing codimension, nonincreasing with width from $n$ onwards for $u\ge U$. Indeed the minimizer at $n$ is nonzero by the full-rank trial. Hence

~~~math
        0\le C^t_u(W)-C^t_u(n)\le C^t_U(W)-C^t_U(n)=o(n).
~~~

The right side of (8) changes by at most $`WH_G=o(n)`$ between these widths.

## Digits as binary positions

The upper bound in (3) follows by applying the projected cube bound to every $R$, using (6) for $m\ge2n$ and $`F_R(m)\le F_R(2n)`$ otherwise. The binomial error is $O(d\ln(em/d))=o(n)$, and replacing $\ln(b+1)$ by $\ln b$ costs $O(d)$.

For the lower bound take $`K=\lfloor\log_2(b+1)\rfloor`$ and expand the list into $K$ binary copies of each site, scaled by $1,2,\ldots,2^{K-1}$ in successive powers of two. Write $`\widetilde C_y`$ for the cost at threshold $y$ on this expanded list, and $`D=(\sum_{i=0}^{K-1}4^i)^{1/2}`$. For $y\ge1$ we have the exact identity

~~~math
                   \widetilde C_y=C^t_{y+\ln D}(m).                  \tag{9}
~~~

Indeed the local relations $`2e_i-e_{i+1}`$ within each site have norm $`\sqrt5<e^y`$. They lie in the minimizing span by adjoining one vector, and belong to the minimizer by primitivity inside the kernel. They generate the kernel of the map combining the bits into a single integer at each site. This local lattice has determinant $D$ as the integer kernel of the primitive vector of powers of two. Projection off these local kernels gives the combined integer vectors divided by $D$ in orthonormal coordinates. Thus a rank-$`j`$ trial on the combined list lifts to determinant $D^{m-j}$ times its old determinant, with codimension $m-j$. Every minimizer upstairs arises this way, proving (9).

### The interior of the rectangle

Suppose $mK\ge n\delta^{-1/2}$. We claim

~~~math
                 \widetilde C_U\le\widetilde C_v+o(n).              \tag{10}
~~~

This step needs no control on the four corners of the rectangle. Put $\epsilon=\delta^{1/8}$ and first take a subrectangle with side lengths $\lceil\epsilon m\rceil,\lceil\epsilon K\rceil$. Its zero lattice costs at least $v\epsilon^2 mK\gg n\delta^{-3/16}$, whereas its full kernel costs at most $t\ln p$. Hence a minimizing lattice at $v$ uses at least one site. Every translation of this small rectangle into the original one carries that site to an active site of the full minimizer $M$ at $v$. Indeed translations act by an invertible group map and nesting applies.

These translates of a single site form a rectangle $I$ of side lengths at least $(1-\epsilon)m,(1-\epsilon)K$. Let $J$ denote all active sites of $M$. By the [active-coordinate estimate (6)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#one-deletion-and-its-cost),

~~~math
       |J|-\mathop{\mathrm{rank}}M
          \le\frac{2\ln\det M}{\ln(1/(1-e^{-2v}))}=O(n/L).
~~~

The intersection of $M$ with vectors supported on $I$ has codimension in $I$ at most this much, and determinant at most $\det M$. For the latter statement project $M$ onto the coordinates in $J\setminus I$. The image is integral of determinant at least one. Projection to those coordinates can only contract volumes on the orthogonal complement of the kernel in the span of $M$. Thus the intersection is a trial of cost at most $`\widetilde C_v+O(Un/L)`$ on $I$ at threshold $U$.

For fixed threshold the cost is concave in each side length separately and vanishes when either side has length zero. Indeed apply submodularity to two translates by one site in that direction. Consequently the cost on $I$ is at least $`(1-\epsilon)^2\widetilde C_U`$. This proves (10) since $`\widetilde C_U\le t\ln p`$.

### Independent uniform digits

Let $\psi$ be the characteristic function of one uniform digit from $0,\ldots,b$, using the phase $e^{2\pi i\theta}$. With $`B_0=b+1`$ and $`y=B_0\|\theta\|_{\mathbb R/\mathbb Z}`$ we have for an absolute $c>0$

~~~math
  |\psi(\theta)|\le\exp\left(-c\sum_{i=0}^{K-1}
                                      (1-\cos(2\pi 2^i\theta))\right).
~~~

For $y\le1$ the sum on the right is $O(y^2)$ by the geometric series. Also $`1-|\psi|^2\gg y^2`$ by averaging $1-\cos$ on pairs of digits at distance between $`B_0/4`$ and $`B_0/2`$, which comprise a positive fraction. For $y\ge1$ the sum is $O(1+\ln y)$ by splitting at $`2^i\|\theta\|=1`$ and $`|\psi|\le1/(2y)`$ by the geometric sum formula.

Thus the [arbitrary-list scalar bound (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) and Fourier inversion bound the negative log of the largest probability below by $`(1-o(1))\widetilde C_v`$. Use auxiliary integer $\lfloor v^{-2}\rfloor$ there, so the required coefficient of $1-\cos$ tends to zero and is eventually below $c$. The proof applies unchanged to the pair of readings. Its Fourier step uses only that integration of a character gives the indicator of an integer relation, and all subsequent lattice estimates apply to any relation lattice. By (9) and (10) we get the lower bound

~~~math
               \widetilde C_U-o(n)=C^t_{U+\ln D}(m)-o(n).
~~~

Apply (8). Replacing $U+\ln D$ by $\ln b$ in the minimum costs at most $d(U+O(1))=o(n)$. This proves all assertions for the large rectangle.

If $`mK<n\delta^{-1/2}`$, the candidate $G$ gives $B(m,b)\le S+o(n)$ by (5), since both $m\delta^2$ and $nK\delta^2$ are $o(n)$. Partition the digits into consecutive pairs and at most one singleton. Condition on the pair or singleton label at every site. This leaves independent fair bits at sites with a pair, plus a known translation. Each site has a pair with probability at least $2/3$, independently. Except with probability $\exp(-\Omega(n))$, the sites $1,\ldots,n-1$ therefore contain at least $\lfloor n/2\rfloor$ such positions. Select a uniform subset of that size among them and condition also on the other bits. The selected mask is uniform by symmetry conditional on success. Its mean entropy in the first reading is $E=S-o(n)$. This lower bound up to $o(n)$ thus holds for the original Shannon entropy, completing (3).

## The sharp case

At $b=1$ all the intercepts are at least $S-o(n)$, and $G$ attains this up to $o(n)$. The bounds on $`H_R`$ prove (1), since moving the origin from $2n$ to $n$ costs at most $`nH_G=o(n)`$. The relative error in the lower slope can be absorbed into $o(n)$ after taking the minimum with $t\ln p$.

If $a/h\to1$, then $`H_G\sim h`$. By the [radial term in (1)](the-endpoint-leverage-and-angular-clusters-at-half-density.md#the-finite-determinant), $d=o(nh)$. Indeed at a width $l\sim n$ the sum of $`\ln(1+e^{-2l|\ln|\alpha||})`$ over the roots is $o(nh)$. If $d\gg nh$ on a subsequence, the mean of $`l|\ln|\alpha||`$ would be bounded there since their sum is $`2lH_G`$, contradicting convexity. Thus the digit term of every candidate is $o(n)$ for $\ln b=O(1/h)$. Up to width $\lceil 2n/h\rceil$, (3) gives (2) since all slopes are $(1+o(1))h$. At this last width both readings have reached their respective caps up to $o(n)$. Log support and entropy are nondecreasing with the width, proving (2) at all later widths.

The result predicts the growth forced by a small unmatched fraction. A uniform positive lower bound for that fraction remains open.

## One Abel average and its Tauberian converse

There is a direct test using only the binary counts and $\delta$. Fix $t=1$ or $2$. Write

~~~math
  D_0=t\ln p-S,\quad N=\lceil D_0/a\rceil,\quad q=1-1/N,\qquad
  u_j=\frac{t\ln p-S_t(n+j,1)}{D_0},\quad
  \mathcal A=(1-q)\sum_{j\ge0}q^j u_j .
~~~

Since $`D_0\asymp n`$ by (4) and $\delta\to0$, these quantities are well-defined eventually. The series has finite support. In blocks of the order $r$, the positions repeat, and $p-1$ blocks suffice to set the coefficients of two independent columns arbitrarily.

We have $\mathcal A\ge e^{-1}-o(1)$. Moreover the following three conditions on a sequence with $\delta\to0$ are equivalent.

1. $\mathcal A\to e^{-1}$.
2. $`S_t(n+N,1)=t\ln p-o(n)`$.
3. $`\sup_{j\ge0}|u_j-(1-j/N)_+|\to0`$.

In fact let $`e_N=u_N`$. We have

~~~math
       \frac{e_N^2}{2e}-o(1)\ \le
                  \ \mathcal A-q^N\ \le\ e_N+o(1).                    \tag{11}
~~~

For $0\le j\le N$, (1) gives $`u_j\ge1-j/N-o(1)`$ and monotonicity gives $`u_j\ge e_N`$. By (3), $`u_j`$ agrees up to $o(1)$ on this interval with a convex function of $j$, since the minimum of affine functions is concave. The chord therefore gives $`u_j\le 1-j/N+(j/N)e_N+o(1)`$, using $`u_0\le1`$. For $j\ge N$ use $`0\le u_j\le e_N`$. The Abel average of $`(1-j/N)_+`$ is exactly $q^N$ by a finite geometric sum. For the lower estimate on the difference, the triangle $`(e_N-1+j/N)_+`$ on $0\le j\le N$ has sum at least $`Ne_N^2/2`$, and all those weights are at least $q^N/N$. This proves (11) and the equivalences. In particular the converse controls the whole infinite tail using information at just one Abel radius.

### What is still needed

For either fixed $t$, uniform exponential growth is equivalent to the existence of a fixed $\epsilon>0$ such that at all sufficiently large eligible inputs with $`0<\delta<\epsilon`$,

~~~math
                  \mathcal A\ge e^{-1}+\epsilon .                    \tag{12}
~~~

Equivalently one can ask for $`u_N\ge\epsilon`$ on this range, possibly changing $\epsilon$. The positive bound on $\delta$ from the [half-density equivalence](matching-at-half-the-positions-and-the-entropy-of-210-roots.md) would make these conditions vacuous. The content in the other direction is the existence of inputs attaining the boundary if uniform growth fails.

Indeed, under failure let $`H_j=h_{2^j}\downarrow0`$ and $`l_j=\lceil7\log_2 j\rceil`$. There are arbitrarily large $j$ along which $`H_{j-l_j}/H_j\to1`$. Otherwise iterating backwards from $j$ until reaching $j/2$ gives a fixed factor decrease in the forward direction at least a constant times $j/\ln j$ times. This contradicts the [degree estimate (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md#the-degree-and-discriminant), which gives $`H_j\gg j^{-3}`$. At $n=2^j$ take an input minimizing $S$. The [prime comparison (7)](../2026-12-21/a-totient-obstruction-at-minimizing-multipliers.md#charging-the-exceptional-bands) gives $`S/n\le H_{j-l_j}+O(j^{-6})`$, and the [all-prime bound (2)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) gives $`S/n\ge H_j`$ eventually. Thus $`S/n\sim h_n`$. The [fixed-size asymptotic (6)](one-endpoint-on-a-uniform-set-of-fixed-size.md#the-sharp-profile-near-the-minimum) gives $`a\sim h_n`$. Since $`h_n\le h\le(1+o(1))a`$, (2) now gives $`e_N\to0`$. By (11) this proves the necessity of attaining the Abel boundary under failure. The strict separation in (12) is open.
