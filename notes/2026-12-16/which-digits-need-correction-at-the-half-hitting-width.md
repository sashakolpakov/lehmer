# Which digits need correction at the half-hitting width

Let $P$ be the minimal polynomial of a fixed nontorsion algebraic unit $\alpha$. Write $H=\ln M(P)$, $d=\deg P$ and $u$ for the number of unit-circle conjugates, counting each complex pair twice. Assume the expanding conjugates satisfy the interior condition below. It holds, in particular, for every Salem number $1<\alpha<2^{1/3}$ and hence for the degree-ten benchmark $\tau$.

At any odd prime $p$ and any root $x$ of $P$ modulo $p$, consider the integral words of width $w$ with excess cost
~~~math
    \sum_{j=0}^{w-1}(2v_j-1)^2-w\le B.
~~~
Each bit contributes zero excess, and the only such digits are $0,1$. Put $Q=\ln p$. For every $c>0$ and $0<\gamma\le1$, use the budget $B=cw^\gamma$. Then the first width hitting $1/2$ and the first width covering $\mathbb F_p$ both equal
~~~math
       \frac{Q-[u+\gamma(d-u)/2]\ln Q}{H}+O_{P,c,\gamma}(1).          \tag{1}
~~~
**Both formulas still hold if only two prescribed blocks, of at most $d$ digits each, are allowed any nonbinary digits.** At the bounded-budget endpoint the same result holds with $\gamma=0$ for a sufficiently large constant $B=B_P$. There the first $d$ positions alone suffice, with a fixed finite digit alphabet. All error bounds hold at every reducing prime and every choice of root.

For the benchmark a sharper statement gives the *minimum number* of exceptional positions. With linear excess $cw$ the logarithmic coefficient is **eight** for ordinary bits, **eight and a half** with one exceptional digit, and **nine** with two. The one-digit obstruction holds even if its position is chosen after seeing the target and the prime. The two sufficient positions can be prescribed before either is known. The purely binary coefficient uses the earlier exact coverage theorem for small Salem numbers. [Ordinary coverage theorem](../../research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md) · [Earlier linear-budget estimate](the-first-half-hit-and-full-coverage-at-every-reduction-of-a-fixed-unit.md)

## The binary approximation used here

Use real Minkowski coordinates, with a real plane for each pair of nonreal embeddings. On the expanding coordinates let $D$ denote multiplication by $\alpha$, in its diagonal real and complex blocks, and let $e$ denote the projection of the field element one. The interior condition is that for some fixed integer $q\ge3$, the compact set
~~~math
                   \left\{\sum_{i\ge1}\epsilon_iD^{-qi}e:
                                     \epsilon_i\in\{-1,1\}\right\}
~~~
have nonempty interior in the expanding space. For a Salem number the space is a line, and $\alpha^3\le2$ guarantees an interval by the two overlapping affine images with ratio $\alpha^{-3}$. More generally, if $r$ counts expanding conjugates, $qrH\le\ln2$ and their $q$th powers are distinct, the determinant criterion of Hare and Sidorov supplies the interior. [Hare and Sidorov, Theorem 1.1](https://arxiv.org/abs/1506.08714)

We use the following conclusion of the binary approximation construction. In the expanding and neutral coordinates there is a center $c_w$ and a product box about it, of radii $\delta |z|^w$ in each expanding embedding $z$ and $\delta w$ in each neutral embedding, with fixed $\delta>0$. Every point of this box is within bounded **unscaled** distance of a binary word of width $w$. The contracting coordinates of every such word are bounded by geometric summation. When there are no neutral coordinates, truncating the expansion in the interior ball of the attractor gives the bounded-error assertion directly on the expanding space. To see the box in the cited result, its signed words approximate $T^m S_h\times(m/(4q))Z$ with bounded errors. Here $T=D^q$, $S_h$ contains a ball of fixed radius, $Z$ has interior, and $w-qm=O_P(1)$ for the largest permitted block count. Changing signs to bits translates the product box and halves its widths and errors. These fixed factors can all be absorbed in $\delta$. [Binary steering construction and bounded-error assertion](../2026-12-12/binary-volume-with-several-expanding-and-neutral-conjugates.md#counting-the-ordinary-endpoints)

## What the half target requires

For each $v_j$ choose a nearest $\epsilon_j\in\{0,1\}$ and write $a_j=v_j-\epsilon_j$. The excess at that position is $4(|a_j|^2+|a_j|)$, so $\sum |a_j|^2\le B/4$. For any word reaching $1/2$, the algebraic integer $2\sum_jv_j\alpha^j-1$ has nonzero norm divisible by $p$. Bound the binary part by geometric sums and the correction by Cauchy–Schwarz. At $|z|\ne1$ its modulus is at most $C_P(1+\sqrt B)\max(1,|z|)^w$. At $|z|=1$ it is at most $1+2w+\sqrt{Bw}$. Thus for $B=O(w)$ every half hit satisfies
~~~math
              p\ \ll_{P,B/w}\ e^{wH}w^u(1+\sqrt B)^{d-u}.             \tag{2}
~~~
This already gives the necessary direction in (1).

## Covering all residues with corrections at prescribed positions

There are constants $c_0,C_0>0$ and an integer $l\ge0$ depending only on $P$ and the fixed approximation construction. For $w$ sufficiently large and $1\le K\le\sqrt w$, every residue is reached at excess cost at most $C_0K^2$ as soon as
~~~math
                    p\le c_0 e^{wH}w^u K^{d-u}.                        \tag{3}
~~~
The allowed exceptional positions are $0,\ldots,d-1$ and $w-l-d,\ldots,w-l-1$. One can also take $K=1$, a smaller $c_0$, and only the first block.

Let $O=\mathbb Z[\alpha]$ and $I$ be the kernel of $O\to\mathbb F_p$, $\alpha\mapsto x$. Scale Minkowski coordinates by dividing by $K |z|^w$ on the expanding places, by $w$ on the neutral places, and by $K$ on the contracting places. Denote the product of the divisors, with both members of each complex pair counted, by $V=e^{wH}w^u K^{d-u}$. The scaled ideal has covolume $c_P p/V$ and shortest nonzero length at least $(p/V)^{1/d}$. Indeed the norm of each nonzero ideal element is a nonzero multiple of $p$. The product of the coordinate moduli is bounded above by the $d$th power of the Euclidean length in these coordinates. Minkowski's second theorem supplies $d$ independent vectors of length $O_P((p/V)^{1/d})$. Rounding in their fundamental parallelepiped bounds the covering radius by that same order. This proof applies to the order $O$ also at primes dividing its discriminant. [Minkowski's second theorem](https://cseweb.ucsd.edu/~daniele/papers/bookChap1.pdf#page=13)

By choosing $c_0$ small, (3) gives a representative $v\in O$ of the desired residue within any prescribed small constant of the scaled box center. Extend the center $c_w$ by zero in contracting coordinates and use its scaled image here. In the original coordinates the deviations are $O_P(K|z|^w)$ for expanding $z$, at most $\delta w/4$ for neutral $z$, and $O_P(K)$ for contracting $z$.

Use real coefficients on the first $d$ powers to match exactly the contracting deviations, prescribing zero on all other embeddings. Their absolute values are $O_P(K)$ by the inverse of the fixed power-basis Vandermonde matrix. Use real coefficients on the $d$ powers starting at $h=w-l-d$ to match the expanding deviations and prescribe zero at the other embeddings. In the Vandermonde solve divide the expanding deviations by $z^h$, so these coefficients are $O_{P,l}(K)$. Both solves give real coefficients because the data respect conjugation.

Round all these coefficients to nearest integers. On the neutral and contracting coordinates the additional error is $O_P(1)$, independently of $w,K$. On expanding coordinates the rounding errors are at most $O_P(1)+C_P |z|^{w-l}$, with $C_P$ independent of $l$. Choose $l$ once so that $C_P |z|^{-l}<\delta/4$ at every expanding conjugate. After subtracting the rounded boundary terms, the remaining expanding and neutral target lies in the binary approximation box for all large $w$. Choose an ordinary binary word there. Its error is bounded at every expanding and neutral place. The contracting error stays bounded since all binary words are bounded there. The remaining error is an element of $O$ bounded in all embeddings. It belongs to a fixed finite set and is corrected exactly by bounded integer coefficients on the first $d$ powers. The total excess on the two blocks is $O_P(K^2)$, as claimed.

For $K=1$, make $c_0$ small enough to put the initial representative directly inside the expanding and neutral binary box, with contracting coordinates bounded. The binary word and the last, bounded correction on the first $d$ powers then suffice.

For $B=cw^\gamma$ with $0<\gamma\le1$, use $K=\min(\sqrt w,\sqrt{B/C_0})$. At large $w$ this is a constant multiple of $w^{\gamma/2}$. Combining (2) and (3) places both first widths within a bounded additive distance of (1), by taking logarithms and using $w\asymp Q$. For constant $B$ use the last paragraph with $K=1$. The necessity proof applies to all widths. Sufficiency at the first integer above a sufficiently large constant shift gives the asserted bound even though the second block moves with $w$.

## The exact cost of zero, one or two exceptional digits at a Salem root

For this section assume only that $\alpha=\beta$ is Salem and $1<\beta<\sqrt2$. Thus $H=\ln\beta$ and $u=d-2$. In width $w$ allow total excess at most $cw^\gamma$ for fixed $c>0$ and $0<\gamma\le1$. If at most $j$ positions may differ from ordinary bits, with $j=0,1,2$, then the first half and full-coverage widths both equal
~~~math
          \frac{Q-(u+j\gamma/2)\ln Q}{H}+O_{\beta,c,\gamma}(1).        \tag{4}
~~~
For $j=2$ this attains (1) even among words with unrestricted exceptional positions. For $j=1$ one can prescribe a position a sufficiently large fixed distance in from either end. For $j=2$ one can prescribe one such position at each end. Extra digits bounded by a fixed constant give the same logarithmic coefficient as ordinary words.

For the lower bound with $j=0$ apply (2) at $B=0$. For one exceptional site $i$, write its deviation from the nearest bit as $a_i$, with $|a_i|\le K=\sqrt{cw^\gamma}/2$. In the norm of the half-word, the product of the expanding and contracting estimates is at most
~~~math
 C_\beta\,\beta^{w-1}
      (1+K\beta^{i-(w-1)})(1+K\beta^{-i})\ll_{\beta,c}\beta^w(1+K).
~~~
This holds uniformly in the position because the product of the two small powers is $\beta^{-(w-1)}$. The neutral factors are $O(w)$ each. Combine this with divisibility of the nonzero norm by $p$. For $j=2$ use (2), which already allows the cost to be spent at any number of positions.

For the upper bound use the native occupancy assertion of the ordinary Salem theorem. In the centered window $[-m,m]$, $w=2m+1$, ordinary binary words represent **every** point of $O$ in a translated Cartesian product with real radii $b\beta^m$ in both real embeddings and neutral radius $b m$, for some fixed $b>0$ and all large $m$. Multiplication by $\beta^m$ permutes every finite ideal quotient, so all-target covering in this centered window proves all-target covering in the usual one. The lower bounds above use the original target $1/2$ in the original window. Passage to adjacent even widths also costs $O(1)$ by appending an ordinary zero for unrestricted positions. For the specified positions one may use an odd subwindow with one unused end site, shifting the prescription by at most one. [Native occupancy, equation (5) and the middle-window completion](../../research/lehmer-mahler-measure/a-single-binary-window-covers-every-small-salem-reduction-at-the-volume-threshold.md#completing-an-arbitrary-residue-class)

Here are the details for two prescribed sites. They also give the effect of moving them inward. Write the sites as $m-l_+$ and $-m+l_-$, with $l_\pm\ge l_0$ and $l_\pm=O(\ln w)$. In the real plane normalized by $\beta^m$ in each coordinate, their columns are
~~~math
  (\beta^{-l_+},\,\beta^{-2m+l_+}),\qquad
  (\beta^{-2m+l_-},\,\beta^{-l_-}).
~~~
Let $K'=\kappa w^{\gamma/2}$, with $\kappa>0$ small enough that two integral changes of at most $K'$ to binary digits fit the excess budget, for all large $w$. The native occupied box enlarges to a translated box of normalized real radii
~~~math
       b'(1+K'\beta^{-l_+}),\qquad b'(1+K'\beta^{-l_-})
~~~
and neutral radius $b'm$, with a sufficiently small fixed $b'>0$. Indeed given an order point inside, at either real coordinate spend no correction if its displacement from the original center is at most $b/4$. Otherwise round the displacement divided by the corresponding diagonal entry to a nearest integer. Take $b'<\min(b/16,1/4)$. If a correction is required, then $K'\beta^{-l}>b/(4b')-1>3$. Consequently the unrounded coefficient has modulus at most $b'K'+b'\beta^l< (4b'/3)K'$, which leaves room for integer rounding. The remaining diagonal error is at most $\beta^{-l_0}/2<b/4$ for suitable $l_0$. Both cross terms are $O(K'\beta^{-2m+O(\ln w)})=o(1)$ and the total neutral cost is $O(K')=o(m)$. The residual is still an order point and lies inside the original occupied box. Its binary representation plus the one or two prescribed changes now gives the desired word. With one site omit the other column and retain a small fixed radius there. With zero sites use the original occupied box directly.

The ideal norm and scaled covering-radius argument used for (3) applies to these translated boxes. Thus every ideal quotient of index $p$ is covered as soon as
~~~math
           p\le c_\beta \beta^{w}w^u
                   (1+K'\beta^{-l_+})(1+K'\beta^{-l_-})              \tag{5}
~~~
at all large odd widths, omitting factors belonging to unused sites. This proves (4) on taking $l_+=l_-=l_0$ as appropriate. The matching lower bound in the original window follows by keeping the two exact real-coordinate geometric factors in (2)'s proof: the far-end contribution in each normalized real coordinate is exponentially small. The possible single-end shift from converting centered to ordinary indices changes a factor by at most $\beta$.

In particular, for $l_\pm=l_0+\lfloor t_\pm\ln w\rfloor$ with fixed $t_\pm\ge0$, the exact logarithmic coefficient for these two sites in (4) becomes
~~~math
          u+(\gamma/2-t_+ H)_+ +(\gamma/2-t_-H)_+ ,
          \qquad (z)_+=\max(z,0).                                      \tag{6}
~~~
Specify the offsets from the two ends also at even widths; restricting to the first odd subwindow changes offsets by bounded integers, covered by the same enlarged-box proof after choosing $l_0$ large enough. Thus a digit allowed to grow like $w^{\gamma/2}$ stops improving the logarithmic correction once it moves $\gamma\ln w/(2H)+O(1)$ positions inward. These asymptotics use no search through words or primes.

## A gap constraint in the ordinary prime cycle

At $w=(Q-u\ln Q)/H+O_P(1)$ with a sufficiently large fixed additive shift, there is a finite set $F_P\subset\mathbb Z[T]$ of polynomials of degree below $d$, independent of $p,x,w$, such that
~~~math
                     S_w(x)+\{f(x):f\in F_P\}=\mathbb F_p.             \tag{7}
~~~
To see this, use the $K=1$ construction and split off its bounded prefix correction from the ordinary word. Thus $|S_w(x)|\ge p/|F_P|$, and no translate of $-\{f(x):f\in F_P\}$ can lie entirely in its complement. This conclusion controls the placement of the missing residues, in addition to their number. For the Salem family below $\sqrt2$ the ordinary coverage theorem above gives the stronger choice $F_P=\{0\}$ at this width. The constants and the interior hypothesis in this construction still depend on the algebraic source.
