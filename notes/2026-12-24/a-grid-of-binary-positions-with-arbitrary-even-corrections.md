# A grid of binary positions with arbitrary even corrections

## A positive exponent from one compressed set

Let $p$ be an odd prime of bit length $n$ and $x$ a multiplier of order at least $n$. For any nonempty $I\subseteq[0,n)$ put

~~~math
           Y_I=\sum_{i\in I}\{0,x^i\}\subseteq\mathbb F_p,
          \qquad s_*=\min_I\frac{\ln|Y_I|}{|I|}.
~~~

Define $D$ using the first collision in the following ordinary finite calculation. It is the least $l\ge1$ for which the map

~~~math
         (a_0,\ldots,a_{l-1})\longmapsto\sum_{i\lt l}a_i x^i\bmod p,
                   \qquad 0\le a_i\le n
~~~

is noninjective. We have $D\le n$ by counting.

Fix an integer $k\ge2$ and a constant $K\ge1$. There is a constant $`\gamma_k>0`$ such that we can use any grid

~~~math
 \begin{gathered}
    G=\bigcup_{j=0}^{k-1}\{v+jq,\ldots,v+jq+b-1\}\subseteq[0,n),
    \\ 1\le b\le q\le KD,\qquad b\ln^4(2b)\le\gamma_k D .
 \end{gathered}                                                       \tag{1}
~~~

Take any $W\subseteq[0,n)$ with $`|W|\le K|G|`$. For **each** binary assignment $a$ on $G$ choose arbitrarily a binary assignment $c(a)$ on $W$, using the full assignment $a$ in the choice. Allow $W$ to meet $G$. Consider the corrected sums

~~~math
                   R(a)=\sum_{i\in G}a_i x^i
                            +2\sum_{i\in W}c(a)_i x^i .               \tag{2}
~~~

**Theorem.** For every fixed $\epsilon>0$, if even one choice as above places at least $`\exp(\epsilon |G|)`$ assignments in one fiber of $R$, there is a constant $`c_{k,K,\epsilon}>0`$ such that

~~~math
                   \boxed{|Y_I|\ge\exp(c_{k,K,\epsilon}|I|)}
                    \qquad\text{for every nonempty }I\subseteq[0,n).
                                                                         \tag{3}
~~~

Consequently (3) holds if the whole image has size at most $`2^{|G|}\exp(-\epsilon|G|)`$. This includes the uncorrected binary grid and also the case where $`Y_G`$ and a translate of $`-2Y_W`$ have at least $`\exp(\epsilon |G|)`$ common elements. In the latter case choose a representative on $G$ for each element and use a corresponding representative on $W$ for its correction.

There is a version with a **single equation** and no multiplicity condition. Use the integer lattice

~~~math
   \Lambda=\left\{z\in\mathbb Z^n:\sum_i z_i x^i=0\bmod p\right\}.
~~~

Among sublattices $B\subseteq\Lambda$ minimize $`\det B/2^{\mathop{\mathrm{rank}} B}`$, using Euclidean covolume in the span and value one in rank zero. Take a greatest-rank minimizer $`B_0`$. This is a finite test since only covolumes at most $2^n$ need be considered and the integral exterior coordinates are bounded by the covolume. At a fixed rational span the intersection with $\Lambda$ minimizes the covolume.

If for **any** integer $Q\ge2$ the reduction of $`B_0`$ contains a nonzero vector supported on a grid (1), then (3) holds with a constant depending only on $k,K$. No coefficient size bound on the equation is required. Neither test assumes that any of the input sets has a small binary rate.

## The scale from the larger alphabet

Argue on any sequence with $`s_*\to0`$. It suffices to exclude the hypotheses along such a sequence, since otherwise the infimum of $`s_*`$ over the tested inputs would be zero. Take a mask attaining $`s_*`$. The [common lift for a sparse selection (1)–(2)](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#statement) and [its construction](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) give a nontorsion algebraic unit $\beta$ of degree $d\le n/20$ reducing to $x$, with $H=\ln M(\beta)\to0$. Indeed (2) there on the minimizing mask gives $`H\le s_*+o(1)`$. There is a parameter $`t\gg\ln(1/s_*)/s_*`$ such that the greatest-rank minimizer $M$ of

~~~math
                \ln\det B+t(n-\mathop{\mathrm{rank}} B)
~~~

in $\Lambda$ consists entirely of equations valid at $\beta$. By nesting of the [minimizing lattices](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), $`B_0\subseteq M`$ once $t>\ln 2$.

The point of using digits through $n$ to set the spacing is that

~~~math
                              D\le4d .                               \tag{4}
~~~

Indeed take $l=4d$. At each embedding $\sigma$, all the readings at $\beta$ lie in a disk or interval of radius at most $`l\,n\max(1,|\sigma\beta|)^l`$. Separate distinct readings by boxes of side $1/4$ in all real and complex coordinates. Two readings in the same box would have difference of norm strictly below one. Counting the boxes gives at most $(C l n)^d\exp(lH)$ readings. Since $l\le n$, this is less than $(n+1)^l$ for large $n$. Equality at the unit descends to equality at the prime. This proves (4) without needing to lift the first collision itself.

Choose $`\gamma_k`$ at most $`1/(4C_k)`$ with $`C_k`$ from the [integral basis theorem](a-uniform-height-gap-for-regular-grids-at-every-prime.md#a-direct-summand-from-a-fixed-number-of-intervals). We have

~~~math
           d\ge C_k b\ln^4(2b),\qquad
                       qH/d\le4KH\longrightarrow0 .
~~~

It follows that the powers of $\beta$ on $G$ extend to an integral basis of $\mathbb Z[\beta]$, since translation multiplies by a unit. In particular their images are linearly independent modulo every $Q\ge2$ in this order. This proves the assertion about $`B_0`$.

## How many corrected readings can coincide at the prime

Distinct assignments on $G$ have distinct corrected readings at $\beta$ by reducing modulo two. To transfer this fact to $p$, take one fiber at $p$ and subtract one of its coefficient vectors from all of them. The differences belong to $\Lambda$, have support on $J=G\cup W$ and have norm at most $`3\sqrt{|J|}`$. Their projections orthogonal to the real span of $M$ are distinct, because vectors in that span read zero at $\beta$.

In the projected kernel, every rank $r$ sublattice has determinant at least $e^{tr}$ by minimality of $M$. Indeed $M$ is saturated in $\Lambda$ by minimality at fixed rank, and adjoining lifts of a projected basis multiplies its determinant by the projected covolume. Intersect with the projection of the $J$ coordinate space. Applying the [Gaussian count for this projection](../2026-12-19/the-exact-stride-cutoff-for-one-affine-intersection-at-full-width.md#counting-the-exceptions-to-exact-lifting) after scaling by $e^{-t}$ gives

~~~math
          \ln|\text{fiber}|
       \le |J|\big(36\pi\mathrm e\,t e^{-2t}-\ln(1-e^{-2t})\big)
       =o(|G|).
~~~

Here the Gaussian parameter is $`4\pi\mathrm e\,t`$, and the squared radius after scaling is at most $`9|J|e^{-2t}`$. This excludes the required multiplicity. More generally the correction can be any fixed multiple $Q\ge2$ times any digits in a fixed bounded integer alphabet, with constants also depending on those choices. Use independence modulo $Q$ and change the fixed radius factor accordingly.

The argument gives a positive exponent on the stated classes of inputs. The grid size and spacing constraints matter. In particular the proof does not imply that a multiplier with small $`s_*`$ must have a compressed grid or an equation of the designated kind.
