# The dimension cost in the marked triple without a logarithmic loss

Take the [three-subset experiment](a-pointwise-ratio-for-random-subsets-of-available-positions.md#a-test-with-integer-counts) at an $n$-bit prime, with the first $n$ powers of a multiplier of order at least $n$. Let $j$ be the number of available positions in each experiment and $\delta=j/n$. Write $B_j$ for the probability, conditional on agreement of the three sums, that a uniform mark on each of the three available sets is unused in all three cases.

Use the [minimizing lattice at threshold nine](a-lower-bound-for-the-marked-triple-from-the-individual-positions.md#a-strict-improvement-on-the-unconditioned-probability). In detail, let $\Lambda$ be the lattice of integer vectors whose sum against the powers vanishes modulo the prime. Let $L\subseteq\Lambda$ minimize $9(n-\mathop{\rm rank}L)+\ln\det L$, choosing a greatest-rank minimizer. Use Euclidean covolume in its span. Put $d=n-\mathop{\rm rank}L$.

**Theorem.** For all sufficiently large $n$ and every $1\le j\le\delta_0 n$, with absolute $\delta_0,c>0$,

~~~math
       \boxed{\displaystyle
              B_j\ \ge\ \min\left(\frac13,\frac18+c\frac dj\right).} \tag{1}
~~~

Moreover, $B_j\le1/3$ requires $\ln d\gg\delta^{-1/3}\ln(1/\delta)$ and $d\ll j$. The remaining issue for uniform growth is to get above $8/27$ at a fixed positive density even when $d/j$ tends to zero.

Two arguments remove the logarithm in the [previous dimension bound (2)](a-lower-bound-for-the-marked-triple-from-the-individual-positions.md#a-strict-improvement-on-the-unconditioned-probability). An insertion coupling estimates the relative entropy of the common sum without paying for the choice among rare positions. A volume argument then bounds the entropy after projection and smoothing. We can use a revealed random set of fresh positions of density only a constant times $\delta$.

## Inserting one site in the entropy chain rule

This part works for arbitrary labels $g_i$ in a finite abelian group. Let $P$ be the law of the sum $Y$ in one experiment. Thus $V$ is a uniform $j$-set, $U$ a uniform subset of $V$, and $Y=\sum_{i\in U}g_i$. Use

~~~math
             Z=\sum_y P(y)^3,\quad \pi=P^3/Z,\qquad
             \mathcal E=\sum_i\|\sqrt\pi-\tau_{g_i}\sqrt\pi\|_2^2 ,
~~~

where $\tau_g f(y)=f(y-g)$ and the norm uses counting measure. The law $\pi$ is that of the common sum. We prove for $0<\delta\le1/2$ that

~~~math
                    \boxed{D(\pi\Vert P)\ll\delta\mathcal E.}          \tag{2}
~~~

For a nonnegative variable $F$ use $\mathop{\rm Ent}(F)=\mathbb E[F\ln F]-\mathbb E F\ln\mathbb E F$ and write $\Psi(a,b)=a\ln(a/b)-a+b$ for $b>0$, with the continuous convention at $a=0$. The minimum of $\mathbb E\Psi(F,b)$ over constant $b$ is $\mathop{\rm Ent}(F)$ when the mean is positive. The function $\Psi$ is jointly convex by the log sum inequality. We use

~~~math
              v\,\Psi(u^2,v^2)\le C(u^{3/2}-v^{3/2})^2
                                  \qquad (u\ge0,\ v>0),              \tag{3}
~~~

which follows on dividing by $v^3$ since the ratio is bounded at zero, one and infinity.

Use $F=P(Y)^2$, so $\mathop{\rm Ent}(F)=Z D(\pi\Vert P)$ in the original experiment. First estimate the following deletion cost. Given $V$ choose a uniform site $i$ of $V$ independently of the bits, and let $Y_0$ be the sum with the bit at $i$ set to zero. Then

~~~math
 \mathbb E\Psi(P(Y)^2,P(Y_0)^2)
     \le\frac{\delta}{j(1-\delta)}
            \sum_{i,y} P(y)\Psi(P(y+g_i)^2,P(y)^2)
     \ll \frac{Z\mathcal E}{n}.                                     \tag{4}
~~~

In the sum use only $P(y)>0$. Indeed, only a retained marked site contributes. Toggling this bit gives an equally likely configuration of sum $y=Y_0$ with $i\in V\setminus U$. Given $U$ the probability of this last event is at most $j/(n-j)$. Now use (3).

Reveal the elements of $V$ in uniform random order, then the bits in that order. For each reveal the contribution to $\mathop{\rm Ent}(F)$ is the expected conditional entropy functional of the new conditional mean of $F$ given the previous observations. This is the chain rule obtained by telescoping the expectations of $u\ln u$ at successive conditional means.

For a bit, use as comparison constant the new conditional mean with this bit forced to zero, leaving later bits random. Joint convexity bounds the contribution by (4), using the same later bits on both sides. The position in that slot is uniform on $V$.

For an available position after an ordered prefix of length $a$, choose the next position $i$ uniformly among the remaining sites. Independently choose a uniform $(j-a-1)$-subset $R$ of all the remaining sites, **including $i$ among the candidates**. Add one site $h$ to $R$ as follows.

* If $i\notin R$ take $h=i$.
* If $i\in R$ take $h$ uniformly from the remaining sites outside $R$.

In either case the enlarged set is uniform of size $j-a$ subject to containing $i$, by permutation symmetry fixing $i$. Thus with the prefix restored we have the correct conditional set $V$. Generate fresh fair bits throughout. As comparison constant take the mean of $P(Y_0)^2$ on the prefix and $R$ alone, where $Y_0$ omits $h$. This mean is independent of $i$ given the prefix. Joint convexity again bounds the entropy contribution by the expected cost of omitting $h$. After averaging the prefix, the pair $(V,h)$ is invariant under all permutations of the sites, so $h$ is uniform on $V$ and independent of its bits. This gives precisely (4). Summing over $2j$ reveals proves (2).

## Volume of the smoothed common sum

Let $\Pi$ project orthogonally off the real span of $L$. Use the vectors $v_i=\Pi e_i$ and lattice $\Gamma=\Pi\Lambda$ in the image, identified with $\mathbb R^d$. The group maps to $\mathbb R^d/\Gamma$ with $g_i$ mapping to $v_i$ modulo $\Gamma$. The lattice $e^{-9}\Gamma$ is weakly stable, as in the [real projection bound](a-lower-bound-for-the-marked-triple-from-the-individual-positions.md#a-lower-bound-from-a-real-projection). Assume

~~~math
            \sum_i v_i v_i^*=\mathrm{Id},\qquad
            \max_i\|v_i\|^2\le C_0\delta,\qquad d\ge1 .               \tag{5}
~~~

The first equality is automatic. The second is the [endpoint estimate](a-lower-bound-for-the-marked-triple-from-the-individual-positions.md#an-endpoint-estimate-using-only-the-size-of-a-dissociated-set) in the relevant range. Constants below may depend on $C_0$.

Let $X$ be the centered projected sum $`\sum_i(\mathbf1_{\{i\in U\}}-\delta/2)v_i`$ under the original law. Give the experiment the new likelihood $P(Y)^2/Z$ and denote the corresponding vector with the same centering by $X'$. Add an independent Gaussian $G$ with covariance $`\delta\,\mathrm{Id}`$. We claim for differential entropy that

~~~math
   \mathsf h((X'+G)\bmod\Gamma)\le\mathsf h(X'+G)
      \le (d/2)\ln\delta+C_1d+C_2 D(\pi\Vert P).                     \tag{6}
~~~

The first inequality follows by discarding the lattice translate. To prove the second we bound the size of an appropriate symmetric convex body.

For $b_i=\langle u,v_i\rangle$, averaging the product of $(1+e^{b_i})/2$ over uniform $j$-sets is at most the $`j`$th power of their arithmetic mean. This follows by successively replacing the largest and smallest entries by their average, which does not decrease the elementary symmetric sum. Hence

~~~math
 \begin{aligned}
   \ln\mathbb E\exp\langle u,X+G\rangle
       &\le \frac{\delta}2\left(\|u\|^2+
                          \sum_i(e^{b_i}-1-b_i)\right)
       \\ &\le \frac{\delta}2\|u\|^2+
                         \delta\sum_i(\cosh b_i-1)=J(u).
 \end{aligned}
~~~

For a Gaussian $u$ of covariance $\delta^{-1}\mathrm{Id}$ we have $\mathbb E J(u)=O(d)$ by (5), since $`\exp(\|v_i\|^2/(2\delta))-1\ll\|v_i\|^2/\delta`$. Choose $C$ so $`K=\{u:J(u)\le Cd\}`$ has Gaussian mass at least one half. By the maximum Gaussian density $|K|\ge(c/\sqrt\delta)^d$. The [symmetric Blaschke–Santaló inequality](https://arxiv.org/pdf/1312.0244#page=1) for the polar body gives

~~~math
               |K^\circ|\le |B_2^d|^2/|K|
                         \le (C'\sqrt\delta/d)^d .
~~~

Write $N(x)=\sup_{u\in K}\langle u,x\rangle$. A net of $K$ by translates of $K/2$ centered in $K$ needs at most $5^d$ points by packing. Thus $N(x)/2$ is at most the maximum pairing with these points. This yields

~~~math
  \mathbb E\exp(N(X+G)/2)\le5^d e^{Cd},\qquad
  \mathbb E N(X'+G)\le O(d)+2D(\pi\Vert P).
~~~

For the second inequality use Jensen after changing measure by the likelihood above, whose relative entropy is exactly $D(\pi\Vert P)$. Compare the density of $X'+G$ to the probability proportional to $e^{-N(x)}$. Nonnegative relative entropy and

~~~math
           \int e^{-N(x)}\,dx=d!\,|K^\circ|\le(C'\sqrt\delta)^d
~~~

prove (6). This argument uses a volume bound in place of any covariance hypothesis for the tilted digits.

## Many fresh bits on a revealed mask

Independently of everything else offer every site with probability $t$, $\delta\le t\le1/2$, and write $A$ for the offered set. Take $W$ to be the sum of projected labels on a fresh fair subset of $A$. We will use

~~~math
          \mathsf h((W+G)\bmod\Gamma\mid A)
                         \ge (d/2)\ln t-C_3d.                        \tag{7}
~~~

First consider the unwrapped density $f_A$ of $W+G$ given $A$. Parseval with angular frequencies gives

~~~math
 \mathbb E\int f_A^2
 = (2\pi)^{-d}\int e^{-\delta\|u\|^2}
          \prod_i\left(1-\frac t2(1-\cos\langle u,v_i\rangle)\right)\,du .
~~~

For $`l_i=\|v_i\|>0`$, the directions $v_i/l_i$ with weights $l_i^2$ resolve the identity. Omit zero vectors. Bound the product by exponentials and apply the [geometric Brascamp–Lieb inequality](https://math.berkeley.edu/~mchrist/Papers/bcct10.pdf#page=3) to the one-dimensional functions

~~~math
             \exp\left(-\delta a^2-
                  \frac{t}{2l_i^2}(1-\cos(l_i a))\right)
~~~

with those weights. Each integral is $O(1/\sqrt t)$. Indeed partition the line into intervals $|l_i a-2\pi h|\le\pi$ for integers $h$. On each interval the second factor is at most $\exp(-c t(a-2\pi h/l_i)^2)$, and the first is at most $\exp(-c\delta h^2/l_i^2)$. The latter bounds sum to a constant by (5). Since the weights sum to $d$, we obtain $\mathbb E\int f_A^2\le (C/\sqrt t)^d$. Shannon entropy dominates the negative log of the squared density integral, and Jensen gives the unwrapped bound.

Conditionally on $A$, subtract the deterministic mean of $W$ before reducing modulo $\Gamma$. The centered sum plus $G$ has moment generating function at most $\exp((\delta+1/4)u^2/2)$ in each unit direction at real argument $u$, by the fair bits and (5). Thus the [nearest lattice point bound](a-lower-bound-for-the-marked-triple-from-the-individual-positions.md#a-lower-bound-from-a-real-projection) applies conditionally to every mask. In detail the probability of nearest point $\gamma$ is at most $`\exp(-\|\gamma\|^2/10)`$ since $\delta\le1/2$. Its entropy is at most twice the log of the sum of the square roots of these bounds over $\Gamma$, which is $O(d)$ by weak stability at scale $e^9$. Subtracting this loss proves (7).

## The dimension bound

Conditional on $A$, adding $W$ to $(X'+G)\bmod\Gamma$ increases entropy by at most the sum of the individual fair bit gains. Each gain is bounded by a constant times the squared Hellinger distance between the noise and its translate by $v_i$ on the torus, by the [one-bit comparison](a-lower-bound-for-the-marked-triple-from-the-individual-positions.md#entropy-gained-by-adding-independent-masks). Projecting and smoothing can only decrease this distance from its value for $\pi$ and its translate by $g_i$. Indeed the centered vector modulo $\Gamma$ is a function of the common sum, with a fixed centering independent of the chosen representative. Averaging the inclusion indicators thus bounds the gain by $C t\mathcal E$.

The resulting entropy given $A$ is at least the left side of (7) by independent addition. Combining (6), (7) and (2) yields

~~~math
               \frac d2\ln(t/\delta)
                     \le C_4 d+C_5(t+\delta)\mathcal E .
~~~

Take $t=K\delta$ for a fixed $K$ with $\ln K>2C_4+2$, restricting $\delta$ so $t\le1/2$. Then

~~~math
                         \mathcal E\gg d/\delta.                      \tag{8}
~~~

For the powers in (1), suppose $B_j\le1/3$. The endpoint estimate cited above gives (5) and the [degree bound in that same projection](a-lower-bound-for-the-marked-triple-from-the-individual-positions.md#the-degree-of-the-factor-in-this-projection) gives $\ln d\gg\delta^{-1/3}\ln(1/\delta)$ for sufficiently small $\delta$ and large $n$. Apply the [finite drift estimate (3)](a-lower-bound-for-the-marked-triple-from-the-individual-positions.md#a-drift-inequality-by-toggling-one-position) to (8),

~~~math
           B_j-\frac18\ge c_6\mathcal E/n-C_7/j
                           \ge(c_8 d-C_7)/j .
~~~

The degree bound absorbs the last constant on decreasing $\delta_0$. This proves (1), including $d\ll j$ when $B_j\le1/3$. No lower bound on $d/j$ independent of the width is used or obtained.
