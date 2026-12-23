# When a block determines both endpoint states

Work at the [finite path minimum](the-entropy-of-the-states-and-mixing-on-an-optimal-path.md#an-abel-test-using-just-the-finite-paths) with fixed integer $c\ge2$, $m=2^j$ and $N=cm$. Write $`v_j=V_j/m`$ and let $`b=b_j`$ be the average state entropy of any optimizer. The following conclusion is conditional on approaching the known lower bound, along any sequence of indices.

~~~math
              v_j\sim\frac9{4(\ln2)^3}\frac{(\ln j)^3}{j^3}.           \tag{1}
~~~

We do not know whether such a sequence exists. We obtain an exact injectivity threshold to leading order, for a family of sets constructed solely from the binary difference words at the optimizing prime.

## Endpoint pairs and arbitrary delays

For the chosen endpoint $`t=X_N`$, use **all** words on $`\{-1,0,1\}`$ giving that endpoint, including any with zero probability under the optimizing law. In the prime cycle take

~~~math
 C_i=\{x^{-i}X_i:X_N=t\},\qquad
               D=\bigcup_{i=0}^N(C_i-C_i).
~~~

Then $`b=o(mv_j)`$, $b\to\infty$, and $`\ln|D|=b+o(b)`$. All but $o(N)$ cuts have both state entropy and log support size $b+o(b)$. For any integer $l$ with $0\le l\le N$ and any cuts $i,k$,

~~~math
 \boxed{\displaystyle
     \ln\max_z\#\{(u,v)\in C_i\times C_k:u-x^lv=z\}
                       \le (b-lv_j)_++o(b).}                         \tag{2}
~~~

Whenever both chosen cuts have log sizes $b+o(b)$ the inequality is an equality up to $o(b)$ and

~~~math
             \ln |C_i-x^l C_k|=b+\min(lv_j,b)+o(b).                  \tag{3}
~~~

For each fixed $\epsilon>0$ the map in (2) is **injective at every pair of cuts** for $`lv_j\ge(1+\epsilon)b`$. In particular, for $k=i+l$ the digits in that interval determine **both** states on every word with the prescribed total. For $`0\le lv_j\le(1-\epsilon)b`$ and cuts of the stated large sizes, some value has exponentially many representations by pairs in the Cartesian product. The lower count makes no claim that every such pair occurs on a single path.

The same threshold holds for the single set $D$ in place of both sets. More generally for $r\ge1$, $\ln(2r)=o(\ln m)$, and ordered integer delays $`0\le h_1\le\cdots\le h_r\le N`$,

~~~math
 \boxed{\displaystyle
      \ln\left|\sum_{s=1}^r x^{h_s} D\right|
        = b+\sum_{s=2}^r\min\{(h_s-h_{s-1})v_j,b\}+o(rb).}            \tag{4}
~~~

If every successive gap times $`v_j`$ exceeds $(1+\epsilon)b$, all representations by ordered tuples of elements of $D$ are distinct. When all delays coincide the stronger upper bound $`\ln|rD|\le b+o(b)`$ holds, even for these growing $r$.

## The scale of the entropy

Lift the multiplier to a nontorsion unit $\alpha$ as in [the comparison of prime windows](the-entropy-of-the-states-and-mixing-on-an-optimal-path.md#comparing-different-prime-windows). Write $d$ for its degree, $H$ for its log Mahler measure and $e$ for the optimizer's relative entropy per digit. Thus $`b+me=mv_j`$. We may work with the same path law at $\alpha$ since all the necessary partitions agree. The argument of (2) in that note, independently repeating blocks, gives for **all** lengths $L$

~~~math
                         R_L(\alpha)\le b+Le.                          \tag{5}
~~~

In particular $`R_m/m\le v_j\to0`$. The [atom comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $`S_m/m\to0`$, and [the fitted estimate (5)](the-state-cost-of-surviving-every-binary-mask.md#sharpness-at-a-low-rate) gives $`R_m/m\ge(1-o(1))H`$. There is a binary collision, so $`d<m`$. The [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) now forces

~~~math
                       \ln d\sim\ln m,\qquad H\sim v_j .
~~~

Indeed $H\to0$ implies $d\to\infty$, and decreasing $\ln d$ by any fixed fraction of $\ln m$ would increase the leading bound by a fixed factor. Letting $L$ tend to infinity in (5) gives $e\ge(1-o(1))H$ by the [weighted atom estimate](weighted-binary-atoms-after-revealing-the-mask.md#a-bound-uniform-in-the-weights) without erasures at the minimal polynomial. Thus $`e\sim v_j`$ and $`b=o(mv_j)`$.

Use (5) at the length in the [fourth-root argument for the state cost](the-discriminant-and-close-root-pairs-in-the-cost-of-a-finite-carry-graph.md#the-state-charge-of-an-optimizer), with $e$ in place of the graph rate. That lower bound uses only (5). It gives

~~~math
       b/d\ \ge\ \frac{12^{-1/3}}2 e^{-1/3}
              \left(\ln(1/e)+\tfrac32\ln\ln(1/e)-O(1)\right)
                   =(\tfrac12-o(1))\ln m                            \tag{6}
~~~

in the sense of a lower bound. We will prove the reverse bound even for the union of differences of full supports. In particular the argument bounds all possible states at a cut, with no need to omit rare paths.

## A common ellipsoid from the discriminant

Use all $d$ embeddings, counting both members of each complex pair. Write $`\beta_a`$ for the conjugates of $\alpha$, and let $`\sigma_a`$ denote evaluation at $`\beta_a`$. Use the same $`C_i,D`$ in characteristic zero, with the powers of $\alpha$ replacing those of $x$. A member $y$ of $D$ from cut $i$ has both a past and a future representation

~~~math
        y=\sum_{s\lt i} c_s\alpha^{s-i}
                      =-\sum_{i\le s\lt N} c_s\alpha^{s-i},
              \qquad c_s\in\mathbb Z,\quad |c_s|\le2 .
~~~

Set $`z_a=\beta_a`$ if $`|\beta_a|\le1`$ and $`z_a=1/\beta_a`$ otherwise. In the first part use the second representation, and in the other part use the first. Thus within either part all the $`\sigma_a y`$ are evaluations of one polynomial of degree at most $N$ with coefficients bounded by two at the respective $`z_a`$.

We claim that there are positive numbers $`L_a`$, the same for all $y\in D$ and equal on conjugate pairs, with

~~~math
     \sum_a \frac{|\sigma_a y|^2}{L_a^2}\le d,\qquad
               B:=\sum_a\ln L_a\le(\tfrac12+o(1))d\ln m.            \tag{7}
~~~

To see this, omit temporarily all indices with $`|\ln|\beta_a||>1/(100d)`$. There are at most $200dH=o(d)$ of them by the unit product formula. For each of the two remaining parts, divide the circle into $1000d$ equal arcs and count the $`z_a`$ by their arguments, with counts $`n_s`$. Then

~~~math
                         \sum_s n_s^2\ll d\ln(2d).                    \tag{8}
~~~

Here are details of the discriminant estimate needed for this bound. Use the list $`g_a`$ obtained by folding all roots of the minimal polynomial into the disk by radial reflection, so the angles are unchanged. On the exterior part this is the complex conjugate of our list. As in [the contour estimate (5)–(6)](a-contour-bound-for-carries-at-larger-widths.md#a-circle-on-which-the-polynomial-stays-away-from-zero), now with no radial rescaling,

~~~math
       \sum_{a\ne b'}\ln\frac1{|1-g_a\overline{g_{b'}}|}
                      \le 2(d-1)H .
~~~

This follows from $`|\mathop{\mathrm{disc}} P|\ge1`$ for the minimal polynomial $P$ and the disk distance inequality at that link. With $\lambda=1-1/(2d)$ the sum over **all** pairs after inserting $\lambda^2$ in the product inside the logarithm is nonnegative by the power series. Its diagonal is $O(d\ln(2d))$. Each change
$`\ln(|1-\lambda^2 g_a\overline{g_{b'}}|/|1-g_a\overline{g_{b'}}|)`$
is at least $\ln\lambda$ off the diagonal. Thus the sum of the positive changes is $O(d\ln(2d))$. Two distinct retained points in the same arc have denominator at most $2/(100d)+2\pi/(1000d)$ and numerator at least $1-\lambda^2$. This proves (8), also after reversing the angles of an entire part.

For one retained part take the matrix $A$ with rows $`(1,z_a,\ldots,z_a^N)`$, and put $`M_a=\sum_{b'} |(AA^*)_{ab'}|`$. Every entry of the Gram matrix is bounded by $N+1$. For arcs at circular index distance $k\ge2$ it is $O(d/k)$ by the geometric sum and the angular distance. Also $`\sum_s n_s n_{s+k}\le\sum_s n_s^2`$. Hence

~~~math
                 \sum_a M_a\ll N d(\ln(2d))^2
~~~

using $N\ge d$. By $`2|uv|\le |u|^2+|v|^2`$ we have $`AA^*\preceq\mathop{\mathrm{diag}}(M_a)`$, and therefore $`\sum_a |(Af)_a|^2/M_a\le\|f\|_2^2`$. Apply this to the coefficient vector $f$ in each part. Take $`L_a^2=32(N+1)M_a/d`$ for retained indices and $`L_a=4(N+1)`$ elsewhere. Each retained part contributes at most $d/8$ in (7), and the omitted coordinates contribute at most $d/4$ by their trivial bounds.

For the product, over both retained parts the sum of the $`L_a^2`$ is $O(N^2(\ln(2d))^2)$. The arithmetic-geometric mean inequality and the $o(d)$ exceptional indices give

~~~math
       B\le d\ln N-\tfrac12 d\ln d
                      +O(d\ln\ln(3d))+o(d\ln N).
~~~

This proves (7). In particular the cost of the coefficient length is only half of $d\ln m$ to leading order, despite the possibility of clusters of conjugates.

## Counting inside stretched and intersected ellipsoids

For positive radii $`L_a'`$ with $`B'=\sum_a\ln L_a'`$, consider integral points of the order $\mathbb Z[\alpha]$ inside any translate of

~~~math
              \sum_a |\sigma_a y|^2/(L_a')^2\le d .
~~~

There are at most $(1+2e^{B'/d})^d$ points. Indeed any nonzero difference is an algebraic integer of absolute norm at least one. After scaling by the radii the Euclidean separation is at least $`\sqrt d\,e^{-B'/d}`$ by the geometric mean inequality. Apply ball packing in the real $d$-dimensional embedding space. If $`B'<-d\ln 2`$ there is at most one point.

Apply this to (7). Every $`C_i`$ is contained in a translate of $D$. Its entropy is at most $`\ln |D|`$, hence

~~~math
            b\le\ln|D|\le \max(0,B)+O(d).
~~~

By (6)–(7) this implies $B=b+o(b)$ and $b\sim\tfrac12 d\ln m$. Since the entropy upper bound holds at every cut and the average is $b$, all but $o(N)$ cuts have entropy and log support size $b+o(b)$.

For (2), subtract one chosen representation from all others. The differences of first coordinates belong to $D\cap\alpha^l D$ and determine the differences of second coordinates. For $D$ in place of both sets, use twice the ellipsoid radii. The intersection is contained in an ellipsoid with radii

~~~math
                       2\sqrt2\, L_a\min(1,|\beta_a|^l).
~~~

The sum of their logs is $B-lH+O(d)$. Packing proves (2), including injectivity once $lH\ge(1+\epsilon)b$ for any fixed $\epsilon>0$ and sufficiently large indices. In the other direction the difference set $`C_i-\alpha^l C_k`$ is contained in a translate of the ellipsoid with radii $`2 L_a\max(1,|\beta_a|^l)`$. The log count is at most $B+lH+O(d)$, and the trivial pair count also applies. Together with (2) and averaging over the image these give (3) and the claimed lower bound on the maximum multiplicity. In all these arguments replacing $H$ by $`v_j`$ inside a truncated expression costs $o(b)$ uniformly in $l$, since $`H/v_j\to1`$. The injectivity assertion follows with a slightly smaller fixed margin.

To see the assertion about actual digits use $`u=x^{-i}X_i`$ and $`v=x^{-i-l}X_{i+l}`$. Then $u-x^l v$ is minus the reading on just that interval, starting with exponent zero.

## Adding an arbitrary list of delays

For the upper bound in (4) split the ordered list wherever a gap times $H$ exceeds $b$. In each part subtract the smallest delay, which only scales the sumset. If the resulting span is $l$, its sumset fits in the ellipsoid with radii $`rL_a\max(1,|\beta_a|^l)`$. Thus the log count for the part is at most $b+lH+o(b)$ since $d\ln(2r)=o(b)$. Multiply the bounds for the parts. In particular a single part of span zero gives the stated stronger estimate for repeated summands.

For the lower bound insert one summand at a time. At the $`s`$th step let $`h=h_{s-1}`$ and $`h'=h_s`$. For any fixed total, differences of possible new summands lie in the difference of the previous sumset and also in $\alpha^{h'}(D-D)$. The former fits in the ellipsoid with radii $`2rL_a\max(1,|\beta_a|^h)`$, the latter in the ellipsoid with radii $`2L_a|\beta_a|^{h'}`$. Taking the smaller radius in each coordinate costs an extra factor $\sqrt2$ as before. The resulting log product is at most

~~~math
                  B+hH-h'H+O(d\ln(2r)).
~~~

Consequently at most $`\exp((b-(h'-h)H)_++o(b))`$ pairs of an earlier **value** and a new summand give the same result. If the gap times $H$ exceeds $(1+\epsilon)b$ there is at most one such pair. Iteration proves (4) and the assertion about ordered tuples.

## Back to the chosen prime

The preceding estimates hold at the prime without any probability of an exceptional reduction. Indeed the multiplier was lifted from this very prime. Each element of $D$ is a Laurent polynomial in $\alpha$ on exponents from $-N$ through $N$, with coefficients bounded by two. After clearing negative powers, any equality tested above between sums of at most $2r$ such terms with delays through $N$ involves a polynomial of degree at most $3N$ and coefficient one-norm $O(rN)$. Comparisons of translated $`C_i`$ use the same bound. A nonzero value has absolute norm with log at most

~~~math
                         d\ln(100rN)+3NH<\ln P_{\rm field}
~~~

for the [prime window](the-entropy-of-the-states-and-mixing-on-an-optimal-path.md#an-abel-test-using-just-the-finite-paths). Since $\alpha$ is a unit this preserves the full partitions in both directions, proving the claims in the prime cycle.

The result is a necessary description at (1). Proving that the optimizers cannot realize it, or handling slower decay of the optimized rate, remains open.
