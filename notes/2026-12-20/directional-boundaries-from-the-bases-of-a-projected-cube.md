# Directional boundaries from the bases of a projected cube

Let $x_1,\ldots,x_n$ generate the additive group of an $n$-bit prime $p$. Write $A$ for their binary sums. Zeros and repetitions are allowed. For nonempty $Y$ write

~~~math
   b_i(Y)=\frac{|(Y+x_i)\setminus Y|}{|Y|},\qquad
   D=\frac{\ln p}L,\quad L=\ln m,\quad m\to\infty,\quad L=o(n).
~~~

Assume the maximal Abel average

~~~math
      \mathcal A_m=\sum_{j\ge1}(j/m)e^{-j/m}
                  \ln\frac{|(j+1)A|}{|jA|}=(1+o(1))D .
~~~

The list can consist of the powers in the original problem. The statements also apply after restricting to any mask for which the displayed hypothesis holds, padding with zeros if needed.

## The distribution of directions

Let $\Lambda$ be the integer kernel of the list. Take a greatest-rank minimizer $M\subseteq\Lambda$ of $`\ln\det M+t(n-\mathop{\mathrm{rank}}M)`$ at $t=L-10\ln L$. The determinant is Euclidean covolume in the span, with $\det 0=1$. Put $`E=\mathop{\mathrm{span}}M`$, let $P$ be orthogonal projection onto $E^\perp$, and put $d=\dim E^\perp$, $v_i=P e_i$.

Choose a set $T$ of $d$ positions with probability proportional to the **absolute** determinant of the corresponding columns $v_i$ in orthonormal coordinates. Put

~~~math
        \mu_i=\frac{\Pr(i\in T)}{d},\qquad
        \nu_i(Y)=\frac{b_i(Y)}{\sum_j b_j(Y)} .
~~~

**Theorem.** We have $d\sim D$. For every nonempty $Y\subseteq mA$ with $\sum_i b_i(Y)\sim D/m$, in particular $Y=mA$,

~~~math
    \boxed{\displaystyle
       d_{\rm TV}(\mu,\nu(Y))=o(1),\qquad
       \sum_i |m b_i(Y)-\Pr(i\in T)|=o(D).}                           \tag{1}
~~~

This controls the absolute error simultaneously over all sets of directions. A relative bound for each rare direction would be stronger.

Let $K_w=\sum_i[-w_i v_i/2,w_i v_i/2]$ for nonnegative weights, $K=K_{\mathbf1}$ and $`J(w)=(\mathop{\mathrm{vol}}K_w/\mathop{\mathrm{vol}}K)^{1/d}`$. Volumes here are in the projected space. Then

~~~math
   J(w)^d=\mathbb E\prod_{i\in T}w_i,\qquad
   \boxed{\displaystyle
       \exp\Big(\sum_i\mu_i\ln w_i\Big)\le J(w)\le\sum_i\mu_i w_i .}   \tag{2}
~~~

For zero weights use limits. The identity follows by adding segments successively. Adding a segment of length $s$ increases volume by $s$ times the projected volume perpendicular to it, by integration along lines. Induction in the projections gives the sum of absolute determinants with the indicated factors. The lower bound is Jensen's inequality. Brunn–Minkowski makes $J$ concave since $K_{w+z}=K_w+K_z$. Its tangent at $\mathbf1$ gives the upper bound by the determinant formula.

## A finite bound with integer weights

For nonnegative integers $s_i$ put $B_s=\sum_i[0,s_i]_{\mathbb Z} x_i$. For every nonempty finite domain $X$ and every nonempty $Y\subseteq X$,

~~~math
      \min_{\varnothing\ne Z\subseteq X}\ln\frac{|Z+B_s|}{|Z|}
                        \le \sum_i s_i b_i(Y).                      \tag{3}
~~~

Indeed repeat step $x_i$ exactly $s_i$ times. The binary sums of this new list form $B_s$. The [edge comparison (1)](a-sharp-edge-boundary-threshold-for-the-cayley-graph-of-the-powers.md#a-finite-comparison-with-a-shift-of-one) bounds the minimum on the left by the minimum weighted edge rate on $X$, proving (3).

Put $\Gamma=P\Lambda$ and $N(a)=|\Gamma\cap aK|$. The equality $M=\Lambda\cap E$ follows from minimality, and $\Gamma$ is a lattice since the span is rational. The following bound only requires $d>0$. For $0<u\le m/2$, define

~~~math
      \lambda=\frac{m}{m+1+2u},\qquad
      \eta=\frac1d\ln\frac{N(6m)}{N(2u)} .
~~~

For $0\le s_i\le m$ and $\varnothing\ne Z\subseteq mA$,

~~~math
        \ln\frac{|Z+B_s|}{|Z|}
              \ge d\ln\left(1+\frac{\lambda J(s)}{m}\right)-d\eta.     \tag{4}
~~~

To see this, lift each point of $Z$ to an integer vector in $[0,m]^n$ and add one lift in $\Lambda$ of each element of $\Gamma\cap 2uK$. In $\mathbb Z^n/M$ this gives $N(2u)|Z|$ distinct points. Adjoin their closed unit cells in $\mathbb R^n/M$, using $[0,1]^n$. The volume is the number of points and their projection lies in a translate of $(m+1+2u)K$.

Enlarge by $\prod_i[0,s_i]$. Over each projected point consider the volume of the fiber in $E/M$. Every positive superlevel set of the original fiber volumes, translated by any vector in the projection of the added box, lies in the new superlevel set at the same level. Indeed the corresponding translation preserves each fiber volume. The weak superlevel sets are compact by upper semicontinuity for compact cell unions. The added projection is a translate of $K_s$. By Brunn–Minkowski, each positive-volume superlevel set increases in volume by a factor at least $(1+J(s)/(m+1+2u))^d$. Integrate over the levels.

The enlarged cell union counts distinct lifts after the integer box addition. Within one residue the projections of any two lifts differ by an element of $\Gamma\cap 2(2m+2u)K$. Equal projections within that residue give equal lifts modulo $M$. Thus there are at most $N(6m)$ lifts per residue, proving (4).

For $Y\subseteq mA$ nonempty put $B=(m/d)\sum_i b_i(Y)$. Take any $0\le w_i\le2$ and integer $1\le k\le m/2$. Using $s_i=\lceil k w_i\rceil$ gives $J(s)\ge k J(w)$ and $s_i\le m$. From (3)–(4) and $\ln(1+z)\ge z-z^2/2$,

~~~math
      \boxed{\displaystyle
         \lambda J(w)\le \frac m d\sum_i w_i b_i(Y)+\mathcal E,\qquad
         \mathcal E=\frac{B}{k}+\frac{m\eta}{k}+\frac{2k}{m}.}         \tag{5}
~~~

In particular, for $w_i=1+\epsilon 1_{i\in S}$ with $0<\epsilon\le1$, any mask $S$ satisfies $\lambda(1+\epsilon)^{\mu(S)}\le B(1+\epsilon\nu(S))+\mathcal E$ when $B>0$.

## Divergence and total variation

For $B>0$ abbreviate $\nu=\nu(Y)$ and put $\sigma=(\mu+\nu)/2$. Write $D_{\rm KL}$ for relative entropy in nats and omit terms with zero denominator. Take $w_i=\mu_i/\sigma_i$, setting $w_i=0$ if $\sigma_i=0$. Then

~~~math
     \sum_i\mu_i\ln w_i=D_{\rm KL}(\mu\Vert\sigma),\qquad
     \sum_i\nu_i w_i=1-\frac12\sum_i\frac{(\mu_i-\nu_i)^2}{\mu_i+\nu_i}.
~~~

Consequently (2) and (5) give

~~~math
     \boxed{\displaystyle
        \lambda\big(e^{D_{\rm KL}(\mu\Vert\sigma)}-1\big)
              +\frac B2\sum_i\frac{(\mu_i-\nu_i)^2}{\mu_i+\nu_i}
                      \le B-\lambda+\mathcal E .}                    \tag{6}
~~~

The second term bounds $B d_{\rm TV}(\mu,\nu)^2$ by Cauchy–Schwarz. The sum with coefficient $1/2$ also bounds $D_{\rm KL}(\nu\Vert\sigma)$ by $\ln z\le z-1$.

To apply this at the maximal Abel average, use [the Abel upper estimate and multiplicity bounds (3)–(6)](from-one-abel-average-of-whole-sets-to-every-subset-at-the-same-scale.md#from-a-weighted-deficit-to-a-volume-ratio) with both scales equal to $m$. That note uses $n/L$ in place of our $D$ in its error terms. It gives $\mathcal A_m\le d+O(n/L^4)$, while $td\le\ln p$ by the full lattice trial. Hence $d\sim D$. With

~~~math
       Q=-\ln\left(\frac1L+\frac{(d-\mathcal A_m)_+}{n/L}\right),
       \qquad u=\lceil m/Q^3\rceil ,
       \qquad Q\to\infty,
~~~

we have $\eta=O(1/Q)$ by that comparison. Take $k=\lceil m/\sqrt Q\rceil$. Then for $B$ bounded, $\mathcal E=O(Q^{-1/2})$ and $1-\lambda=O(Q^{-3})$. Thus if $B\to1$, (6) implies (1). For $Y=mA$ the [directional upper bound](directional-boundaries-and-the-lengths-of-gaps-in-ordinary-sumsets.md#finite-comparison-at-one-cap) gives $B\le1+o(1)$, while (5) with all weights one gives $B\ge1-o(1)$.

## Counts on arbitrary masks

The same determinant average gives the change of actual cardinality after altering the caps. Write

~~~math
       Y(w)=\sum_i[0,\lfloor m w_i\rfloor]_{\mathbb Z} x_i,
       \qquad U_w(a)=\mathop{\mathrm{vol}}_{E^\perp/\Gamma}
                                 (a K_w\bmod\Gamma).
~~~

Use $Q,u$ as above and allow every $w$ with $1/Q\le w_i\le 2$. We claim

~~~math
     \ln |Y(w)|=\ln\det M+\ln U_w(m)+o(d) .                          \tag{7}
~~~

Here and below errors are uniform over the weights. The box of side lengths $\lfloor m w_i\rfloor+1$ modulo $\Lambda$ has volume $|Y(w)|$ by the integer unit cells. Taking it centered changes no volumes. Its projection is contained in $(m+Q)K_w$ and its fibers have volume at most $\det M$. The usual contraction on closest representatives in the gauge of $K_w$ gives $U_w(b)/U_w(a)\le(b/a)^d$ for $0<a\le b$, as in [the cube comparison (5)](the-largest-doubling-of-repeated-ordinary-subset-sums.md#one-lattice-for-the-full-doubling). This proves the upper bound in (7).

For the lower bound use the [coordinate tails on the minimizing lattice](the-largest-doubling-of-repeated-ordinary-subset-sums.md#a-small-exceptional-set-of-coordinates-in-each-fiber). There is a random vector $X$ in $E$, uniform modulo $M$, with $\Pr(|X_i|>z)\le2\exp(-c z^2 e^{-2t})$. Set $a=m/(4 Q L^2)$ and truncate by the integer shifts
$`Z_i=\mathop{\mathrm{sgn}}(X_i)\lfloor(|X_i|-a)_+\rfloor`$.
Then $`\|X-Z\|_\infty\le a+1`$ and $`\mathbb E\|Z\|_1\le n m^{-8}`$ for all sufficiently large $m$, by integrating the tails with $e^t=m/L^{10}$ and $Q\le\ln L$. With probability at least $1-m^{-4}$ we have $`\|Z\|_1\le n m^{-4}`$. For $l=\lfloor n m^{-4}\rfloor$ the number of such integral shifts is at most $2^l\binom{n+l}{l}=\exp(o(d))$.

Above any point of the projected box counted by $U_w(m(1-L^{-2}))$, start at a lift in the corresponding smaller box. Add $X$. On the stated event this lies in one of the retained translates of the original box, since each half-width has increased by at least $m/(2 Q L^2)\ge a+1$. Thus those translates together cover at least a proportion $1-m^{-4}$ of the fiber. Integrate over base points and divide by the number of translates. Replacing $m(1-L^{-2})$ by $m$ costs $O(d/L^2)$ in logarithm by contraction. This proves (7) without a restriction on $\ln n$ relative to $L$.

The multiplicities obey

~~~math
   \frac{m^d\mathop{\mathrm{vol}}K_w}{N(6m)}
       \le U_w(m)\le
   \frac{(m+2Qu)^d\mathop{\mathrm{vol}}K_w}{N(2u)} .                      \tag{8}
~~~

The first bound counts preimages, whose differences belong to $\Gamma\cap 4mK$. For the second, take one measurable representative in $mK_w$ of each projected point. Its translates by $\Gamma\cap2uK$ are disjoint inside $(m+2Qu)K_w$ since $K\subseteq Q K_w$. As $\eta=O(1/Q)$ and $Qu/m=o(1)$, comparing (7)–(8) at $w$ and at $\mathbf1$ proves

~~~math
    \boxed{\displaystyle
       \ln\frac{|Y(w)|}{|mA|}=d\ln J(w)+o(D)
                           \qquad(1/Q\le w_i\le2).}                  \tag{9}
~~~

For instance, if only the positions of an arbitrary mask $S$ receive a common factor $z\in[1/Q,2]$, the main term is $\ln\mathbb E z^{|T\cap S|}$. Thus this factor may decrease to zero slowly, uniformly over the choice of the mask. Formula (9) concerns positive widths and gives no equality on setting a width to zero.
