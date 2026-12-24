# Simultaneous signed sums at every prime from all cuts of a word

## An unweighted lower bound

Let $p>2^{n-1}$ be prime, $x$ a multiplier of order at least $n$ modulo $p$, and put

~~~math
 A_t=\sum_{i=0}^{t-1}\{0,x^i\},\quad S_t=\ln|A_t|,\quad
 A=A_n,\quad S=S_n,\quad s=S/n,\quad L=\ln(1/s).
~~~

Define $K$ to be the largest integer $k\ge0$ for which there are $`c,w\in\mathbb F_p`$ with $w\ne0$ and

~~~math
       c+w\left\{\sum_{i=0}^n e_i x^i:
               e_i\in\mathbb Z,\ \sum_{i=0}^n|e_i|\le k\right\}
                       \subseteq A .
~~~

Set $K=\infty$ when $`A=\mathbb F_p`$. The test uses both signs, repetitions and the extra power $x^n$. The set on the right always uses ordinary binary choices on precisely the first $n$ powers.

**Theorem.** Uniformly as $s\to0$,

~~~math
                \boxed{\ln K\ge (1/2-o(1))L .}                       \tag{1}
~~~

Consequently for every fixed $\epsilon>0$ there is $`c_\epsilon>0`$ such that for all these inputs

~~~math
       \boxed{\displaystyle
                  |A|\ge\exp\left(\frac{c_\epsilon n}
                                          {(1+K)^{2+\epsilon}}\right).} \tag{2}
~~~

In particular a bounded test value gives exponential growth. The [retained-minimum bound (11)](long-progressions-in-many-directions-in-the-original-binary-sums.md#a-lower-bound-for-the-binary-count-from-one-containment) has much stronger dependence on $K$ in its range. Here no minimization over primes or multipliers is needed.

A stronger estimate holds when the rate satisfies $s\le(\ln n)^{-\delta}$ for any fixed $\delta>0$. In this range

~~~math
        \ln K\gg_\delta s^{-1/3}L,\qquad
        \frac{\ln|A|}{n}\gg_\delta
                \left(\frac{\ln\ln K}{\ln K}\right)^3                 \tag{3}
~~~

as $s\to0$. Section [The number of distinct heights](#the-number-of-distinct-heights) gives a version between the two ranges.

We prove more than the existence of one direction. Fix $`0<\eta<1/2`$. Put $`B=2S_{\lceil n/2\rceil}-S`$ and $`g=\lfloor c_\eta' B/s\rfloor`$ for a sufficiently small constant $`c_\eta'>0`$. For every positive integer $k\le s^{-1/2+\eta}$ there are nonempty sets $C\subseteq A$ and $`0\in F=-F\subseteq\mathbb F_p`$ with

~~~math
 \begin{aligned}
       \ln|C|&\ge S-O(B/L),\qquad \ln |F|\gg_\eta B,
       \\ c+\sum_{w\in F}\sum_{i=0}^{n+g} e_{w,i}x^i w&\in A
       \quad\left(c\in C,\ e_{w,i}\in\mathbb Z,
                     \ \sum_{w,i}|e_{w,i}|\le k\right).
 \end{aligned} \tag{4}
~~~

The extra $g$ steps come from leaving gaps in the original word. Here $B\to\infty$. All assertions involving $s\to0$ have no required speed of convergence. A uniform positive lower bound on $s$ is still open.

## Many blocks and their common lift

Let $r$ be a fixed even integer at least two, to be chosen in terms of $\eta$. Put

~~~math
 u=\left\lfloor\frac{n-(r-1)g}{r}\right\rfloor,\quad N=ru+(r-1)g,\quad
 t=S_u/u,\quad B_r=rS_u-S_{ru} .
~~~

We also allow $g=0$. Since $B\le S$, choose $`c_\eta'\le1/(4r)`$ so that $u\asymp n/r$. Subadditivity and monotonicity give $`t\asymp_r s`$.

Use the [common lift (5)–(7)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) at width $u$. Write $`G_0`$ for its ordinary minimizing gcd, $`f_0`$ for its degree, $`H_0=\ln M(G_0)`$ for log Mahler measure and $`Y=S_u-uH_0`$. Take a nontorsion factor $`P\mid G_0`$ with $P(x)=0$ as there, and a root $\alpha$ of $P$ at which the minimizing lattice agrees. For a monic integral polynomial $U$ with unit constant coefficient write $`E_U(j)`$ for log covolume of its first $j$ coefficient shifts minus $j\ln M(U)$. We use

~~~math
 \begin{gathered}
       f_0 L+E_{G_0}(u)\ll Y,\qquad
       S_u(\alpha)=S_u+o(Y),\qquad H_0\lt t,
       \\ B_r\ge (r-1)(1-o(1))Y,\qquad
       E_{G_0}(u-f_0)\le(1+o(1))Y .                                  \tag{5}
 \end{gathered}
~~~

Here $`S_v(\alpha)`$ denotes the algebraic binary log count. The common lift estimate gives the first line. In particular $Y\to\infty$. For the bound on $`B_r`$ apply [the full overlap estimate (21)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) at $\alpha$ from width $u$ to $ru$, and use $`S_{ru}\le S_{ru}(\alpha)`$. For the last inequality use [the projected volume formula (4)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) at $\alpha$. The log projected volume modulo the remaining relations is bounded below by minus a constant times the original minimizing codimension, which is $O(Y/L)$. Indeed the small central body in the [proof of (16)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#doubling-the-width) already has this image volume. Subtract $`(u-f_0)H_0`$ in (4), using $`f_0 H_0=o(Y)`$.

## The dimension used to specify directions

Set $M=\lceil Y/(t L)\rceil$ and $\lambda=\sqrt t$. For widths $M\le v\le2M$ let $`\mathcal T_P(v)`$ be the lattice of fitting integral multiples of $P$. Choose the greatest-rank minimum of

~~~math
         \ln\det R+(v-\mathop{\mathrm{rank}}R)\lambda,
                              \quad R\subseteq\mathcal T_P(v).
~~~

Here $\det$ on lattices means covolume in their spans. Since $`f_0=o(M)`$ and $2M\le u$ eventually, the fitting multiples of $`G_0`$ are admissible. Their cost is at most

~~~math
          vH_0+E_{G_0}(u-f_0)+f_0\lambda\le(1+o(1))Y.                \tag{6}
~~~

In particular the codimensions are $O(Y/\sqrt t)=o(M)$. The [consecutive width argument](../2026-12-23/a-logarithmic-factor-between-power-loss-and-doubling.md#a-recurrence-at-a-fraction-of-the-available-length) gives some $m,m+1$ in this interval where the codimension stays constant. At $m$ the optimizer is $`\mathcal T_G(m)`$ for a primitive multiple $G$ of $P$ of degree $D$ with nonzero ends. Its log measure is $O(Y/m)=O(tL)=o(1)$, so both ends are units. By the same argument

~~~math
 \begin{aligned}
      \ln\det U&\ge-\lambda\mathop{\mathrm{rank}} U
                               &&(U\subseteq\mathcal T_G(m)^\vee),
      \\ \ln\frac{\det\mathcal T_G(v+1)}{\det\mathcal T_G(v)}
                     &\le\lambda &&(v\ge m).
 \end{aligned}                                                       \tag{7}
~~~

The dual is in the span.

The dimension estimate with the constant needed here is

~~~math
              D\le(2+o(1))Y/L.                                       \tag{8}
~~~

Indeed $`\det\mathcal T_G(m)`$ equals the row volume of the first $m$ powers modulo $G$ by complementary minors. They contain $\lfloor m/D\rfloor$ disjoint unimodular bases. By the Minkowski determinant inequality on their Gram matrices and (6),

~~~math
                   (D/2)\ln\lfloor m/D\rfloor\le(1+o(1))Y.
~~~

Initially $m/D\gg 1/(\sqrt t L)$, so $D\ll Y/L$. Substitution gives $m/D\gg 1/t$ and proves (8).

## Charging the unused positions

Write $`Y_v=S_v-vH_v`$ for the same ordinary gcd excess at width $v$, with $`H_v`$ the log measure of that gcd, so $`Y_u=Y`$. We use this notation only at widths comparable to $n$. With $b=\lceil n/2\rceil$ the first part of (5) at $b$ gives $`Y_b\le (1+o(1))(2S_b-S_{2b})\le (1+o(1))B`$. In particular $B\to\infty$. For every width $v\le b$ in use, the ordinary gcd at $b$ divides the one at $v$, by [nesting under padding](the-affine-and-digit-counts-at-every-slow-multiplier.md#the-volume-estimates-used-below). Thus $`H_v\ge H_b`$. The log count at $v$ is at most $`vH_b+O(Y_b)`$ by [the upper bound (7)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) at the gcd of width $b$. Consequently $`Y_v\ll B`$, in particular $Y\ll B$.

We need the [later width upper bound (24)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) in the following form. For each fixed $r$, at $v\le b$ comparable to $n$ and $v\le z\le 2rv$,

~~~math
                      S_z\le zH_v+Y_v+o_r(Y_v).                       \tag{9}
~~~

Indeed the comparison passes at $v$ to an algebraic root with the same minimizing lattice and error $`o(Y_v)`$ as in (5). At $z$ reduction only decreases the count, so no later lifting assumption is needed.

Put $`B'=rS_u-S_N`$. By (9) with $v=ru/2$, $z=b$ and $`H_v\le S_v/v=O(s)`$ we get $`S_b\le(r/2)S_u+O_r((g+1)s)+o_r(B)`$. Using $`S_N\le S`$ gives the first of the following inequalities. The second uses (9) with $v=u$, $z=N$.

~~~math
 \begin{aligned}
 B'&\ge B-O_r((g+1)s)-o_r(B),
 \\ B'&\ge (r-1)Y-O_r(gs)-o_r(B).
 \end{aligned}                                                       \tag{10}
~~~

In the case $g=0$ we simply have $`B'=B_r`$.

## A common set of centers

In the power basis modulo $G$ write $`V_v`$ for the matrix of the first $v$ columns and $`Z_v=V_v[-1/2,1/2]^v`$. Let $\pi$ be evaluation at $x$ on the integral lattice, which exists since $P\mid G$. Fix $\rho=1/1000$. There is an integral $y$ such that

~~~math
       (y+4\rho Z_n)\cap\mathbb Z^D\ \subseteq\ V_n\{0,1\}^n .
~~~

This is the [integer center inclusion following (7)](../2026-12-23/an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#an-integer-center-and-the-passage-to-bits), under (7) above with $m/n\to0$ and $\lambda\to0$. In detail one can place $y$ within $`V_n[-0.015,0.015]^n`$ of the half sum. Round an integral lift of any point in the displayed region by a relation to within $1.47$ of a real lift whose entries are within $0.015+2\rho$ of $1/2$. Every resulting entry is a bit since $`1.47+0.015+2\rho<1.5`$.

Take as $C$ the images of the integral points of $`y+2\rho Z_n`$. To count these points after projection, pack interior-disjoint copies of $`\rho Z_n`$ centered at binary readings modulo $G$. A maximal packing has at most $(1+1/\rho)^D$ members by volume. The doubled bodies cover the readings, so after projection $A$ is covered by as many translates of $C$. Thus $`\ln |C|\ge S-O(D)`$. Moreover one may add to any of these centers the image of **any** integral point of $`2\rho Z_n`$ while staying inside $A$.

## All the cuts in one class

Group tuples $`(b_0,\ldots,b_{r-1})\in A_u^r`$ by the label

~~~math
                       \sum_{j=0}^{r-1} x^{j(u+g)}b_j .
~~~

These are readings on $N$ positions, with each of the $r-1$ intervening gaps left blank. Hence there is a class of at least $\exp(B')$ tuples. For each component use one fixed binary lift in the integral power basis modulo $G$. Group further by proximity of all $r$ lifted components. Concretely, pack translates of $`(\rho/k)Z_u^r`$ with disjoint interiors centered at the lifted tuples of this class. There are at most $(1+k/\rho)^{rD}$ members in a maximal packing since the centers lie in a translate of $`Z_u^r`$. This is a full-dimensional product as $u\ge D$. Every lifted tuple lies within $`(2\rho/k)Z_u^r`$ of one packing center. Subtracting one such center from its assigned tuples gives a family of at least

~~~math
                 \exp\big(B'-rD\ln(1+k/\rho)\big)                   \tag{11}
~~~

distinct differences in the prime group on $r$ coordinates. Every coordinate has an integral lift in $`(2\rho/k)Z_u`$, and the label of each difference is zero.

For each such difference $`(v_0,\ldots,v_{r-1})`$ put $`t_i=i(u+g)`$ and form all the partial sums at the cuts,

~~~math
        w_i=x^{-t_i}\sum_{j\lt i}x^{t_j}v_j
            =-x^{-t_i}\sum_{j\ge i}x^{t_j}v_j
                              \qquad(1\le i\lt r).
~~~

These $r-1$ values recover the entire difference. Indeed $`w_0=w_r=0`$ and $`v_i=x^{u+g}w_{i+1}-w_i`$. Thus at some single cut the log number of distinct values is at least

~~~math
                     \frac{B'-rD\ln(1+k/\rho)}{r-1}.                 \tag{12}
~~~

Each $`x^l w_i`$ for $0\le l\le n+g$ has an integral lift in $`(2\rho/k)Z_n`$. For $`l\le t_i`$ use the right sum. Its blocks fit from position $l$ through position $`l+N-t_i-1`$. For $`l\ge t_i`$ use the left sum. It starts at $`l-t_i`$ and ends at $l-g-1$, at most $n-1$. Each shifted block has an integral lift by multiplication in the power basis of $G$. In the real preimages the coefficient bounds remain $\rho/k$ since the blocks are disjoint. No equality of the two representations in that power basis is needed.

Take the values at the cut attaining (12), their negatives and zero for $F$. Every signed sum in (4) has an integral lift in $`2\rho Z_n`$. This proves the simultaneous assertion at all the centers above.

## The exponent from many cuts

Take an even $r$ so large that $r\eta\ge2$. For $k\le s^{-1/2+\eta}$ inequality (8) gives

~~~math
           rD\ln(1+k/\rho)\le r(1-2\eta+o(1))Y .
~~~

By (10) we can choose $`c_\eta'`$ sufficiently small so that $B'\ge B/2$ and $(r-1)Y\le B'+\eta B/8$ eventually. Since $r(1-2\eta)/(r-1)\le1-\eta$, the numerator in (12) is $`\gg_\eta B`$. This proves (4). In particular $F$ contains a nonzero direction for all sufficiently small $s$. Letting $\eta$ decrease proves (1). For (2) take $1/2-\eta>1/(2+\epsilon)$, and use $1+K\ge s^{-1/(2+\epsilon)}$ when $s$ is sufficiently small. The complementary range is handled by reducing $`c_\epsilon`$.

## The number of distinct heights

Use $r=2$, $g=0$ and repeat the construction with $M=\lceil cY/t\rceil$ for a sufficiently small fixed $c>0$. This still permits the covering and cell estimates since $m/n\le 2c+o(1)$ and $c$ can be taken arbitrarily small before fixing the constants. The cost in (6) is now $O(Y)$, so $D\ll Y/L$, $`H_G\ll s`$ and $`E_G(m-D)\ll Y`$.

Let $R$ count distinct positive absolute logarithmic heights among roots of $G$. Write $\ell=\ln\ln n$. The [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) implies $R\ll s(\ln n/\ell)^3$, since each distinct height requires a separate irreducible nontorsion factor and their log measures sum to $`H_G`$. Thus $\ln R=O(\ell)$. The [height matching estimate (2)](../2026-12-23/matching-the-heights-in-disjoint-groups-of-primes.md#the-total-degree) applies at budget $Y$, rate $s$ and width $m-D\asymp Y/s$. Its comparison with the cyclotomic part removed holds by optimality at price $`\lambda\ge H_G`$, since the remaining multiple still contains $P$.

Consequently for any integer $q$ larger than an absolute constant satisfying

~~~math
           q^3 s\left(1+\frac{\ell}{\ln q}\right)\le c_0              \tag{13}
~~~

with $`c_0`$ small enough, we have $D\ll Y/(q L)$. In (12) we have $B'\ge (1-o(1))Y$ by (5). Taking $`k=\lfloor\exp(c_1 q L)\rfloor`$ for a sufficiently small absolute $`c_1`$ gives $\ln K\gg q L$. This is a finite-parameter improvement whenever (13) permits large $q$.

If $s\le(\ln n)^{-\delta}$ then $\ell\le L/\delta$, so we can take $`q=\lfloor c_\delta s^{-1/3}\rfloor`$ with a sufficiently small constant depending on $\delta$. This proves (3) by inversion, using that $\ln y/y$ is decreasing for $y>e$. It remains to exclude such growth of $K$ along a sequence of minimizing inputs with $s\to0$.
