# A bound on the cubic deficit by pairing rotations

An integral square root detects near coincidences among expanding conjugates even when the proposed polygon has odd size. In that case we multiply the series by one cyclotomic rotation of itself. At every embedding of the coefficient field, both powers in the series still see pairs of nearby branch points.

## The bound

Let $\alpha$ be a reciprocal nontorsion algebraic unit of degree $d$ with no quotient of distinct conjugates a root of unity. Set

~~~math
   h_i=\ln^+|\alpha_i|,\qquad H=\sum_i h_i,\qquad r=\max_i h_i,\qquad
   s=\#\{i:|\alpha_i|=1\},\qquad T=\ln(1/H),\qquad D=s+d/T .
~~~

We take $H$ sufficiently small. For the Blaschke product with positive constant term and zeros the reciprocals of the expanding conjugates, put

~~~math
 B(z)=e^{-H}\left(1+\sum_{j\ge1}c_j z^j\right),\qquad
 A=e^{2H}-1,\qquad \delta=1-\frac{(2+A)\sum_{j\ge1}c_j^4}{A^3}.
~~~

Here $0\le\delta\le1$. The [stability theorem](stability-at-the-negative-end-of-the-cubic-defect.md#statement) gives a regular polygon when $\delta$ is small. We first strengthen the error bound there to depend on $\delta$ alone.

**Theorem.** For $0<\delta$ sufficiently small, write $\epsilon=\delta^{1/256}$ and $\Lambda=\ln(1/\delta)$. There is a polygon of size $m$ with vertices the solutions of $z^m=\sigma e^H$, where $`\sigma\in\{1,-1\}`$. All but $O(\epsilon m)$ vertices can be matched to distinct expanding conjugates with Euclidean errors $O(\epsilon H/m)$. If $m>1$, then

~~~math
 \boxed{\displaystyle
    1\ll D\left(
            \frac{H^2}{m\Lambda}
             +\min\{\epsilon H r,\epsilon^2 H^2\}
             \right).}                                                \tag{1}
~~~

In particular, when $m>1$,

~~~math
 \boxed{\displaystyle
      \ln(1/\delta)\ll D H r,\qquad
      m\ln(1/\delta)\ll_C D H^2\quad\text{if }r\le C H/m .}           \tag{2}
~~~

These follow because $r\ge H/(2m)$ by matching and $\epsilon\Lambda$ is bounded. For the second estimate the [discriminant argument](a-discriminant-bound-for-nearly-coincident-powers.md#the-bound) gave $m\ln(1/(H+\delta))\ll dH$ without the restriction on $r$. The new saving in the balanced case includes a factor $H$ even when nearly all conjugates are on the unit circle.

**Corollary.** Along any such sequence with $H\to0$ and $D H r$ bounded, $\delta$ is bounded away from zero. In particular this holds at bounded $d H r$ with no condition on the number of conjugates on the unit circle.

Indeed the [degree lower bound](../2026-12-18/an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs) implies $dH^2/T\to\infty$. If $m=1$ then $r\ge H/2$, contradicting bounded $D H r$. At $\delta=0$ the [exact equality case](stability-at-the-negative-end-of-the-cubic-defect.md#the-converse) forces one expanding root by the hypothesis on quotients, giving the same contradiction. Now apply (2). Thus the [normalized signed cubic defect](the-signed-cubic-defect-and-the-whole-translation-profile.md#the-test-on-the-counts) of the ordinary return law on the order, at cost at most $H+H^4$, stays separated from $-1$ since it equals $-1+\delta+o(1)$.

## Matching with an error depending only on the deficit

Use the notation of the [coefficient proof](stability-at-the-negative-end-of-the-cubic-defect.md#an-almost-extremal-set-of-differences), with $m$ here denoting its polygon size. We claim that the mean matching cost $\mathcal C$ there satisfies

~~~math
                           \mathcal C\ll\delta^{1/128}.               \tag{3}
~~~

If $\delta\ge A^8$, this follows at once from $\mathcal C\ll(\delta+H)^{1/16}$ and $H\le A/2$. Suppose $\delta<A^8$, and set $z=\delta^{1/8}<A$. We give the discrete argument because the rounding error of a single index can exceed this $z$.

Write $s_i=-c_i/A$, $p_i=A s_i^2$, $r_i=\sum_{j>i}p_j$, and $d_i=r_i-s_i^2$ for $i\ge1$, with $r_0=1$. By the identities (2) at the link,

~~~math
  d_i\ge0,\quad \sum_i p_i d_i=\delta/2,\quad
       |s_j-s_i s_{j-i}|\le\sqrt{d_i}\quad(1\le i\lt j).
~~~

Call a site bad if $d_i>z^4$. Bad sites have total mass at most $z^4/2$. Consider the finite set $E$ of good sites with $r_i\ge z$. It is nonempty since $r_{i-1}\le(1+A)r_i$, so the mass starting with the first site with $r_i<z$ is at most $(1+A)z$. For $i<j$ in $E$ we have $r_{j-i}\ge r_j\ge z$ and

~~~math
                  |s_{j-i}|\ge\sqrt{z-z^4}-z^2 .
~~~

Thus $p_{j-i}\ge Az/2>z^4/2$, making this difference good. Closure under positive differences implies $`E=\{m,2m,\ldots,Nm\}`$ for $m=\min E$, by successive subtraction. The same coefficient inequality with $i=m$ shows that the signs of $s_{km}$ are $\sigma^k$, with $\sigma$ the sign of $s_m$.

Let $\gamma=e^{-H}$. At a good site of $E$,

~~~math
                 r_i=\gamma^2(r_{i-1}+A d_i).
~~~

Between these sites, including the gap before the first one, all sites are bad. Iteration gives $r_{km}=\gamma^{2k}+O(z^4)$ for $1\le k\le N$. The total mass skipped is at most $z^4/2$, and the accumulated positive errors cost at most $A z^4\gamma^2/(1-\gamma^2)=z^4$. Hence $s_{km}=\sigma^k\gamma^k(1+O(z^3))$ since $r_{km}\ge z$. The actual mass outside $E$ is $O(z)$ by the crossing and bad mass bounds. The model tail $\gamma^{2N}$ is also $O(z)$ by the estimate at $Nm$. The model coefficients after division by $\gamma$ at positive indices are $-A\sigma^k\gamma^k$ at $km$ and zero elsewhere. In the norm of Taylor coefficients this proves

~~~math
        \left\|B-\frac{\gamma-\sigma X^m}{1-\sigma\gamma X^m}\right\|_2^2
                           \ll A z .                                 \tag{4}
~~~

We sharpen the [passage to roots](stability-at-the-negative-end-of-the-cubic-defect.md#from-coefficients-to-individual-roots) to avoid an additive $H^2$. On the model vertices $w^m=\sigma\gamma$ assign zeros $u$ of $B$ to their nearest vertex in angle. Let $M_w$ be the sum of $-\ln|u|$ assigned there divided by $H/m$. Its average is one. Let $F_w$ be the sum of $1-\rho(w,u)^2$ from zeros assigned elsewhere, with $\rho(w,u)=|w-u|/|1-\bar w u|$. For cyclic index distance $j(w,v)$ the angular estimate at that link gives

~~~math
     F_w\ll H^2\sum_{v\ne w}\frac{M_v}{j(w,v)^2}
          \ll H^2\left(1+\sum_{v\ne w}\frac{(M_v-1)_+}{j(w,v)^2}\right).
~~~

Put $`U=m^{-1}\sum_w(1-M_w)_+=m^{-1}\sum_w(M_w-1)_+`$. For small $H$ the fraction with $F_w>1/2$ is $O(H^2 U)$ by summing the second term. Elsewhere the local estimate at the link gives $`(1-M_w)_+\ll |B(w)|`$. Indeed outside factors have product bounded below, and when $M_w\le1$ at most one local factor can be less than $1/10$. All other local factors together have product bounded below. Thus if $|B(w)|$ is small there is a zero at distance $\rho(w,u)\ll|B(w)|$ with relative log radius error $O(|B(w)|)$.

Consequently $U\ll H^2 U+m^{-1}\sum_w|B(w)|$. Absorb the first term. The fraction with $M_w>5/4$ is at most $4U$. The same local estimate up to $M_w=5/4$ matches a zero at cost $O(|B(w)|)$ whenever $F_w\le1/2$ and $|B(w)|$ is small. These matches are distinct by assignment. Leaving all other vertices unmatched gives

~~~math
                 \mathcal C\ll\frac1m\sum_w|B(w)|\ll\sqrt z
~~~

by (4) and the evaluation inequality (6) at the link. This proves (3) in the remaining range.

Discard the unmatched vertices and the pairs with $\rho(w,u)>\epsilon$. Their fraction is $O(\epsilon)$ by (3). For the remaining pairs $|w-u|\le\epsilon(1-|w|^2)/(1-\epsilon)\ll\epsilon H/m$. Pass to reciprocals to get the asserted matching of expanding roots. Put $a=H/m$. Each matched root has $h_i=a(1+O(\epsilon))$. In particular the other expanding roots have total log mass $O(\epsilon H)$.

## Integral series with paired marks

Use [Dimitrov's integral expansion](https://arxiv.org/pdf/1912.12545#page=15)

~~~math
             \Phi(Z)=\sqrt{\prod_{i=1}^d
                      (1-\alpha_i^2/Z)(1-\alpha_i^4/Z)}
                          \in\mathbb Z[[1/Z]] .
~~~

Assume $m>1$. For even $m$ use $\Phi(Z)$ itself. For odd $m$ take a root of unity $\zeta$ of order $m$ and use

~~~math
                \Phi(Z)\Phi(Z/\zeta)
                    \in\mathbb Z[\zeta][[1/Z]] .                      \tag{5}
~~~

In either case the radicand has distinct zeros. Squared and fourth-power marks have different positive absolute logarithmic heights, unchanged by roots of unity. Within a power an equality between marks from distinct roots would give a torsion quotient. The two copies of the same mark in (5) differ by a nontrivial rotation. The series is therefore nonrational.

In every embedding of the coefficient field consider the marks $\alpha_i^j$ for $j=2,4$ and, in (5), also $\xi\alpha_i^j$ for the image $\xi$ of $\zeta$. The following pairing applies separately at each power $j$.

* If $m$ is even, pair the expanding roots matched to opposite vertices when both are present. Their powers of exponent $j$ approximate the same point.
* If $m$ is odd, taking powers of exponent $j$ permutes the $m$ vertex directions up to a common rotation. The image set is invariant under multiplication by $\xi$ since $\gcd(j,m)=1$. Match across the two copies whenever both approximations to a common model point are present.

In either case there are $O(m)$ pairs. Their endpoints differ by $O(\epsilon a)$, with log radii $ja(1+O(\epsilon))$. Among the matched roots only $O(\epsilon m)$ marks per power and copy can be left over. Thus the unpaired expanding marks, including those from roots outside the matching, have sum of positive log radii $O(\epsilon H)$ and sum of squares

~~~math
                    \ll \min\{\epsilon H r,\epsilon^2 H^2\}.           \tag{6}
~~~

All bounds are uniform in the embedding and in $m$.

## Bounding the cost of the cuts

For each embedding add the disk of radius $e^{-t}$ centered at zero, with $t=\kappa/D$ and $\kappa>0$ a sufficiently small absolute constant. We have $t\le\kappa T/d=o(1)$ as $H\to0$. Join marks either to the origin or in disjoint pairs of endpoints by straight segments. A loop in the complement has equal winding numbers around the ends of each segment. Since the total number of marks is even, counting the poles at the origin gives even winding for the radicand. Thus the series continues single valued on the unbounded component. Fill bounded complementary components without changing capacity.

By [Bertrandias's theorem as stated in Dimitrov, Theorem 4](https://arxiv.org/pdf/1912.12545#page=14) with no finite exceptional places, the product of the capacities over embeddings is at least one. It follows that in at least one embedding the log capacity after scaling by $e^t$ is at least $t$. The following upper bound works for every embedding.

Apply the [two estimates for a single cut](pairing-reciprocal-branch-points-and-the-last-positive-overlap.md#two-estimates-for-a-single-cut) in scaled coordinates. The common disk now has radius one. The increase of log capacity is subadditive over the cuts. A segment to the origin ending at log radius $v$ costs at most $(v_+)^2/4$. For a segment outside the disk with endpoint $b$, maximum log radius $V$ and

~~~math
             \ln\left|\frac{\bar b Z-1}{Z-b}\right|\ge L>0
                          \qquad\text{throughout the segment},
~~~

the cost is at most $(\ln|b|) V/L$.

First join the unit-circle marks to the origin at total cost $O(st^2)$. By reciprocity each expanding root has a contracting partner on the same ray. This also holds after powering and rotation. We use a threshold $b_0=t H T$.

* If $a\le2b_0$, call every expanding root with $h_i\le4b_0$ light. These include all roots matched to vertices.
* If $a>2b_0$, call those with $h_i\le b_0$ light. None of the roots matched to vertices are light.

Join the marks from each light root to the corresponding contracting marks on their rays, ignoring the previous pairing for these roots. The scaled log radii are $t\pm jh_i$ with $jh_i\le16tHT<t$. The radial segment estimate at the link bounds the cost by

~~~math
            \frac{t(t+jh_i)}{\ln(t/(jh_i))}\ll t^2/T .
~~~

There are $O(d)$ such cuts. The remaining roots with $h_i>0$ number at most $H/b_0=1/(tT)$. Join their contracting marks to the origin for total cost $O(t/T)$. For the expanding marks left unpaired among these roots the cost of segments to the origin is

~~~math
                  \ll t/T+\min\{\epsilon H r,\epsilon^2 H^2\}
~~~

by (6) and $(t+jh_i)^2\ll t^2+h_i^2$. In the first case all remaining expanding marks are unpaired, and in the second case the original pairs are intact.

Finally for an intact pair in the second case use the straight segment between the scaled marks. Each endpoint $b$ has $\ln|b|\asymp t+a$, and $V\ll t+a$. Throughout the segment $|Z-b|\ll\epsilon a$, so

~~~math
       \left|\frac{\bar b Z-1}{Z-b}\right|
              \ge\frac{|b|^2-1}{|Z-b|}-|b|\gg 1/\epsilon .
~~~

The segment is outside the disk because the ratio exceeds one. Its cost is $O((t+a)^2/\Lambda)$ since $\ln(1/\epsilon)=\Lambda/256$. There are $O(1/(tT))$ pairs and also $O(m)$ pairs. Thus their total cost is $O(t/T+H^2/(m\Lambda))$.

Adding gives

~~~math
      t\ll Dt^2+t/T+\frac{H^2}{m\Lambda}
                         +\min\{\epsilon H r,\epsilon^2 H^2\}.
~~~

Choose $\kappa$ sufficiently small, then $H$ sufficiently small, and absorb the first two terms. This proves (1).

## At a mixed collision

For the [fixed stride test](a-single-collision-or-bounded-expansion-at-one-fixed-stride.md#one-mixed-collision) take the lift $\alpha$ with $\alpha^q=\beta$ and assume $\alpha$ is reciprocal with no torsion quotients. Write $K$ for the expansion ratio there. At a mixed collision $H<(\ln2)/(68q)$ and $d\ll\ln K$ by [block deletion](a-single-collision-or-bounded-expansion-at-one-fixed-stride.md#a-lower-bound-that-grows-with-the-stride). Thus for $m>1$ and sufficiently small positive $H$ and $\delta$,

~~~math
                  \ln K\gg\frac q r\ln(1/\delta).
~~~

In the balanced case $r\le C H/m$ this gives $\ln K\gg_C m q^2\ln(1/\delta)$. In particular for $q\to\infty$ and $r\ln K=O(q)$ the cubic deficit stays bounded away from zero by the corollary. The argument leaves open large $D H r$, including the case of one expanding conjugate, and does not exclude bounded expansion at a fixed stride.
