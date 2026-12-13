# Projective height and the number of common scalars in a binary difference set

Let $\beta$ be a fixed nontorsion algebraic unit in $K=\mathbb Q(\beta)$ of degree $d$. Write $s=\ln M(\beta)$ and let $d_0$ count its conjugates on the unit circle, counting both members of each nonreal pair. At width $m\ge1$ put
```math
 B_m=\left\{\sum_{j=0}^{m-1}e_j\beta^j:e_j\in\{0,1\}\right\},\quad
 D_m=B_m-B_m,\quad V_m=e^{ms}(1+m)^{d_0}.
```
Fix $q\ge2$. For any nonzero tuple $c\in K^q$ let $L_m(c)$ count the scalars $w\in K$ such that $c_iw\in D_m$ for every $i$, including $w=0$. Scaling the tuple by a common nonzero factor preserves this count. If $|B_m|\gg_\beta V_m$ at every width, then uniformly over **all** projective directions,
```math
         L_m(c)\asymp_{\beta,q}1+\frac{V_m}{\mathcal H_K([c])}.           \tag{1}
```
Here $\mathcal H_K$ is the $`d`$th power of the absolute multiplicative projective Weil height. In particular there are constants $c_0,C_0>0$ depending only on the source and $q$ such that every direction of height at most $c_0V_m$ has a nonzero representative in $D_m^q$, and every direction with such a representative has height at most $C_0V_m$.

The hypothesis holds for every Salem number below the plastic number and for every Pisot number below two. If $\beta=\alpha^k$ with $\mathbb Q(\alpha)=K$, (1) shows that every nonzero tuple of signed words on the first $km-C$ powers of $\alpha$ has a simultaneous signed representative on the $m$ evenly spaced positions, for a fixed $C=C_{\alpha,k,q}$. The estimate for unrestricted sources in the prime-field comparison uses a fixed fraction of $km$ instead. [Short-word slope comparison](which-short-word-slopes-must-occur-on-the-even-positions.md)

## Counting scalars with varying denominators

Scale the tuple so that its coordinates are algebraic integers. Let $J=\sum_i c_i O_K$ be their nonzero integral ideal, and put $h_\sigma=\max_i|\sigma c_i|>0$ for each embedding. Then
```math
                   \mathcal H_K([c])=\frac{\prod_\sigma h_\sigma}{N(J)}.
```
A further common scaling multiplies numerator and denominator by the same absolute field norm. Products over embeddings use both complex conjugates. Minkowski boxes below use an interval per real place and a disk per complex pair, so their real volumes are a field-dependent constant times these same products of radii.

Choose radii $b_\sigma$ equal to $\max(1,|\sigma\beta|^m)$ off the unit circle and $1+m$ on it. Their product is $V_m$. Geometric summation bounds each coordinate of every element of $B_m$ or $D_m$ by $C_\beta b_\sigma$. Let $T_\sigma=b_\sigma/h_\sigma$ and $U=N(J)\prod_\sigma T_\sigma=V_m/\mathcal H_K([c])$. Each admissible scalar belongs to the fractional ideal $J^{-1}$, and has coordinate moduli at most $C_\beta T_\sigma$. For distinct scalars their difference $z$ satisfies $|N_{K/\mathbb Q}z|N(J)\ge1$, since $zJ$ is a nonzero integral ideal. After dividing each coordinate by $T_\sigma$, two points are at sup distance at least $U^{-1/d}$. Packing in a fixed bounded real $d$-dimensional box therefore gives $L_m(c)\ll_\beta 1+U$. Applying the same norm bound to one nonzero scalar gives $U\ge C_\beta^{-d}$, which proves the upper inclusion for directions.

For the lower bound let $F$ be a positive integer with $FO_K\subseteq\mathbb Z[\beta]$. Take $\Lambda$ to be the points of $FJ^{-1}$ with coordinate moduli at most $T_\sigma$. This lattice has covolume equal to the covolume of $O_K$ times $F^d/N(J)$. Some translate of the half-sized box contains at least its volume divided by this covolume, by averaging over a fundamental domain. Subtract one point in that translate from all its points to obtain $|\Lambda|\gg_\beta U$ in the centered box. This estimate is uniform in both the shape of the box and the ideal.

Now $c_i\Lambda\subseteq\mathbb Z[\beta]$, with coordinate moduli at most $b_\sigma$. Each $B_m+c_i\Lambda$ has $O_\beta(V_m)$ elements, by enlarging its box by a fixed fundamental cell of $\mathbb Z[\beta]$ and using $b_\sigma\ge1$. Map
```math
      (v,b_1,\ldots,b_q)\ \longmapsto\ (b_1+c_1v,\ldots,b_q+c_qv)
             \qquad (v\in\Lambda,\ b_i\in B_m).
```
Some fiber has size at least a constant times $U(|B_m|/V_m)^q$. Its $v$ are all distinct. Subtracting any one of them gives that many distinct common scalars. Together with zero and the packing bound this proves, even without the hypothesis on $|B_m|$,
```math
    1+U\left(\frac{|B_m|}{V_m}\right)^q
       \ll_{\beta,q}L_m(c)\ll_\beta 1+U .                                \tag{2}
```
Under the hypothesis the lower estimate exceeds one once $U$ is greater than a sufficiently large fixed constant. This gives the other height-ball inclusion.

## Sources and the last original positions

For a Salem number $1<\beta<\vartheta$, where $\vartheta^3=\vartheta+1$, the binary support satisfies $|B_m|\asymp_\beta\beta^m m^{d-2}$. Here $M(\beta)=\beta$ and $d_0=d-2$, exactly the hypothesis of (1). This includes the degree-ten Salem number $1.1762808\ldots$ as the base $\beta$. The estimate uses a binary-word covering in the expanding real coordinate and every unit-circle coordinate. [Small Salem support theorem and covering proof](../../research/lehmer-mahler-measure/how-many-binary-subset-sums-does-a-small-salem-number-have.md) · [Degree-ten polynomial](a-five-fourths-sumset-test-on-a-squaring-cycle.md#two-consecutive-tests-can-fail)

For a Pisot number $1<\beta<2$ all other conjugates contract. The interval $[0,1/(\beta-1)]$ is covered by its images under $y\mapsto(y+e)/\beta$ for $e=0,1$. At depth $m$ the cover uses $|B_m|$ intervals of relative length $\beta^{-m}$, giving $|B_m|\ge\beta^m=V_m$. An example on the actual even positions is $\alpha=\vartheta$, $k=2$ and $\beta=\vartheta^2<2$. The cubic has one real root and two conjugate roots of modulus $\vartheta^{-1/2}$, and $\vartheta(\beta-1)=1$ proves the required field equality.

For the power schedule take $\beta=\alpha^k$ with $k\ge1$, $K=\mathbb Q(\alpha)$, $N=km$, and put $H=\ln M(\alpha)$, so $s=kH$. If every $c_i$ is a signed word on the first $2\le t\le N$ powers of $\alpha$, geometric summation at every noncompact place and the triangle inequality on the circle give
```math
       \mathcal H_K([c])\ll_\alpha (1+t)^{d_0}e^{tH}.
```
Indeed $N(J)\ge1$ in the original integral tuple. Under the hypothesis of (1) this gives $L_m(c)\gg_{\alpha,k,q} e^{(N-t)H}$, using $(1+m)/(1+t)\ge1/(k+1)$. Thus a fixed number of deleted end positions suffices to force a nonzero common scalar, and any end margin tending to infinity gives an unbounded number of them.

The particular tuple $(1,\alpha^{t-1},1,\ldots,1)$ has $J=O_K$ and exact height $e^{(t-1)H}$. Therefore
```math
    L_m(1,\alpha^{t-1},1,\ldots,1)
       \asymp_{\alpha,k,q}(1+m)^{d_0}e^{(N-t)H}.                        \tag{3}
```
At $t=N$ the endpoint count has polynomial order $m^{d_0}$. The upper bound in (3) holds at every source by (2). If $d_0=0$, the endpoint set itself eventually stabilizes, even without the hypothesis of (1). Indeed it is $D_m(\beta)\cap\alpha^{1-k}D_m(\beta^{-1})$, where $D_m(z)$ denotes the signed power sums at $z$. These sets increase with $m$ inside a fixed bounded Minkowski box at the endpoint.

## Simultaneous equality after scalar reduction

On the prime schedule $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$, take $N=k\lfloor a/k\rfloor$ and a scalar reduction $x$ of the fixed $\alpha$ at a place over $p$. At every sufficiently large such prime, the modular and native sets of common scalars have the same cardinality, for every tuple of words with $t\le N$ and at least one nonzero modular coordinate. To see this choose an index $j$ whose coordinate reduces to a nonzero element. Every native common scalar $w=(c_j w)/c_j$ is integral at the place, and its reduction lies in $\mathbb F_p$. Distinct native scalars cannot coincide on reduction, since the nonzero algebraic integer $c_j(w-w')\in D_m-D_m$ has norm at most $(2m)^d M(\alpha)^N<p$.

Conversely, represent each coordinate of a modular signed tuple $\bar c_i\bar w$ by some $u_i\in D_m$. Each $c_j u_i-c_i u_j$ reduces to zero. As a word on $\alpha$ it has degree less than $2N$ and coefficient one-norm at most $2mt$. A nonzero value would have absolute norm at most $(2mt)^d M(\alpha)^{2N}<p$. Hence all these equalities hold natively, and $u_j/c_j$ is a native common scalar reducing to $\bar w$. Both bounds are uniform over the changing tuples and their digit representatives. The constants in (1) and (2) depend on the fixed source. The general existence of a degree-independent positive exponential rate remains open. [Prime schedule and original signed words](which-short-word-slopes-must-occur-on-the-even-positions.md#exact-quantifiers-at-stride-two)
