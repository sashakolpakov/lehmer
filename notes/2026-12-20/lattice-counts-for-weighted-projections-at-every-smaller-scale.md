# Lattice counts for weighted projections at every smaller scale

Write $K=\sum_i[-a_i/2,a_i/2]$ for a full-dimensional zonotope in $\mathbb R^d$, $K_w$ for the zonotope with columns $w_i a_i$ and $`J(w)=(\mathop{\mathrm{vol}}K_w/\mathop{\mathrm{vol}}K)^{1/d}`$. Let $\Gamma$ be a full lattice, $N(H)=|\Gamma\cap H|$, $B_2$ the unit Euclidean ball and

~~~math
                         H=K+\sqrt d\,B_2 .
~~~

Suppose that along a sequence, for every fixed $c,C>0$,

~~~math
                \ln\frac{N(CmH)}{N(cmK)}\le o(d).                    \tag{1}
~~~

For the projection at a maximal Abel average, this is the [thickened multiplicity estimate (8)](long-gaps-from-lifts-in-lewis-coordinates.md#multiplicity-in-a-thickened-projection), by enlarging the numerator and decreasing the denominator if necessary.

## Shrinking both radii

For each fixed $c,C,C_0>0$,

~~~math
             \sup_{0\lt s\le C_0m}
                \ln\frac{N(CsH)}{N(csK)}\le o(d).                    \tag{2}
~~~

Indeed set $l=\lceil m/s\rceil$, so $m\le ls\le(1+C_0)m$. Choose a maximal family of points in $\Gamma\cap CsH$ at pairwise $K$-distance greater than $cs$. Write $q$ for its size. Translates of $csK$ by these points cover the original set, so $N(CsH)\le q N(csK)$. Multiply the chosen points by $l$. Their pairwise distances are now greater than $cm$, so the translates by them of $\Gamma\cap(cm/2)K$ are disjoint. They lie inside $((1+C_0)C+c/2)mH$, hence $\ln q=o(d)$ by (1). This proves (2) even if $s/m$ is arbitrarily small.

Consequently for $0<s\le t\le C_0m$,

~~~math
         \ln\frac{N(CtH)}{N(csK)}
                     \le o(d)\big(1+\ln(t/s)\big).                   \tag{3}
~~~

Compare first to $N(ctK)$ by (2), then telescope down from $t$ to $s$ by factors of at most two. Each step costs $o(d)$ uniformly by (2).

## Replacing a ball by weighted segments

For a nonnegative vector $w$ and a number $U>0$, suppose that at a fixed $P>1$ we have

~~~math
             J(w+P U\mathbf1)\le (1+\xi)(P+1)U,\qquad \xi\ge0 .       \tag{4}
~~~

Then $K_w$ is covered by translates of $2P U K$ whose number is at most

~~~math
                        \exp\big(d(\xi+1/P)\big).                    \tag{5}
~~~

Indeed take a maximal family in $K_w$ at pairwise $K$-distance greater than $2PU$. The interiors of its translates of $PUK$ are disjoint in $K_{w+PU\mathbf1}$. Divide the two volumes and use (4). This also works at $U=0$ for $w=0$.

Suppose that $w,z$ satisfy (4) with respective sizes $U,V$, and $0<s\le t\le C_0m$ with $U+V\le C_1t$. For fixed positive $c,C,C_0,C_1,P$ we obtain

~~~math
 \boxed{\displaystyle
     \frac1d\ln\frac{N\big(C(K_w+K_z+tH)\big)}{N(csK)}
          \le 2(\xi+1/P)+o(1)\big(1+\ln(t/s)\big).}                   \tag{6}
~~~

In fact (5) twice covers the region in the numerator by at most $\exp(2d(\xi+1/P))$ translates of $C(1+2P C_1)tH$. In each translate containing any lattice points, subtract one such point. The differences are in the centered region with doubled radius, to which (3) applies. All errors in (6) are uniform in the weights and scales. The appearance of $1+\ln(t/s)$ allows its use for [relative errors in log growth](sharp-expansion-on-random-blocks-down-to-ordinary-subset-sums.md).

For arbitrary weights a deterministic choice of size is $U=\sum_i \mu_i w_i$, where $d\mu_i$ is the probability of position $i$ in an absolute-determinant basis. Then (4) holds with $\xi=0$ at every $P$ by the [tangent inequality (2)](directional-boundaries-from-the-bases-of-a-projected-cube.md#the-distribution-of-directions). For random masks one can instead take their sampling probability as the size and use [concentration (1)](resampling-one-basis-to-control-volumes-on-random-masks.md#a-concentration-estimate-for-blocks).
