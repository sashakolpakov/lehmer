# Covering the relations on a periodic set of sites

## Two one-sided predictions

Fix an algebraic unit $\alpha$ of degree $d$ and a nonempty periodic set $D\subseteq\mathbb Z$. An interval $I$ consists of consecutive **retained** sites in $D$. Write $`v_i\in\mathbb Z^d`$ for the power-basis column of $\alpha^i$, and put

~~~math
 V_I=(v_i)_{i\in I},\quad
 \Lambda_I=\ker(V_I)\cap\mathbb Z^I,\quad
 E_I=\ker(V_I:\mathbb R^I\to\mathbb R^d).
~~~

Assume that for every interval $I$ with at least $j$ sites, the columns generate $\mathbb Z^d$ over $\mathbb Z$, and the next site $a$ on **either** side satisfies

~~~math
        v_a^\top(V_I V_I^\top)^{-1}v_a \le \eta\le10^{-5}.           \tag{1}
~~~

This squared leverage is the minimum of $`\|x\|_2^2`$ subject to $`V_Ix=v_a`$. It suffices to check the two conditions at size $j$, using the nearest $j$ sites for a longer interval.

**Theorem.** For each $\lambda$ with $`c=\tfrac12\ln(1+\eta)<\lambda\le10^{-5}`$, on every sufficiently long interval $I$ we have

~~~math
 \boxed{\begin{aligned}
       \det U &\ge \exp(-\lambda h)
           &&\text{for every rank-}h\text{ sublattice }U\subseteq\Lambda_I^\vee,
       \\ E_I&=\Lambda_I+(E_I\cap[-1.47,1.47]^I).
 \end{aligned}}                                                       \tag{2}
~~~

The dual is taken in $`E_I`$, and determinants are Euclidean covolumes. The starting length may depend on all the fixed data, including the period.

## Bounded codimension on all intervals

In a step from $I$ to $`I'=I\cup\{a\}`$ with $`|I|\ge j`$, the new relation lattice projects onto $\mathbb Z$ at $a$ by integral generation. Its kernel there is $`\Lambda_I`$. The orthogonal quotient has rank one and its generator has length

~~~math
             \ell=\sqrt{1+v_a^\top(V_I V_I^\top)^{-1}v_a}
                        \le \exp(c).                                 \tag{3}
~~~

Indeed orthogonalizing an integral relation with entry one at $a$ leaves the real relation of least norm with that entry. In particular the corresponding unit direction has coordinate $1/\ell$ at $a$.

The lattices on intervals of $j$ sites have only finitely many possibilities after identifying the coordinates in order. Translation by a period multiplies all columns by a common unimodular matrix. Let $B$ be the maximum of their log determinants, and fix an integral basis for each, with basis vector norms bounded by $R\ge1$.

For every $`|I|\ge j`$ and every rank-$`h`$ dual sublattice,

~~~math
                       \det U\ge \exp(-B-ch).                         \tag{4}
~~~

At size $j$ a primitive dual sublattice is dual to an orthogonal quotient of the primal lattice. Its determinant is the determinant of the primal kernel divided by $`\det\Lambda_I`$, hence at least $\exp(-B)$ by integrality. Saturation can only decrease determinant. At each extension, orthogonal projection onto the preceding real kernel sends a dual sublattice into the preceding dual, with kernel of rank zero or one. A nonzero kernel lies in the line dual to (3) and has determinant at least $\exp(-c)$. The determinant of the original sublattice is at least the product of the kernel and image determinants, by taking a basis adapted to the kernel and projecting the remaining orthogonalized vectors. This proves (4).

Choose $`M\subseteq\Lambda_I`$ minimizing

~~~math
                \ln\det M+\lambda(\mathop{\mathrm{rank}}\Lambda_I-
                                               \mathop{\mathrm{rank}}M)
~~~

with maximal rank among minimizers. Existence follows from discreteness of exterior powers, and $M$ is saturated. Write $h$ for its codimension **in the relation lattice**, and $\Pi$ for projection onto $`E_I\cap(\mathop{\mathrm{span}}M)^\perp`$. Comparing with $`\Lambda_I`$ and applying (4) to the dual of $`\Pi\Lambda_I`$ gives

~~~math
       \lambda h\le\ln\det\Lambda_I-\ln\det M
                        =\ln\det(\Pi\Lambda_I)\le B+ch.                 \tag{5}
~~~

Thus $h\le B/(\lambda-c)$. Moreover every $`g\in\Lambda_I`$ outside $M$ has $`\|\Pi g\|_2>\exp(\lambda)`$ by adjoining $g$ and using the rank tie break.

## A block containing every relation

Take $`\lfloor |I|/j\rfloor`$ disjoint intervals of $j$ sites in $I$. The sum of $`\|\Pi e_i\|_2^2`$ over all sites is $h$, with $`e_i`$ the coordinate vectors. On some block $J$ this sum is at most $`h/\lfloor |I|/j\rfloor`$. Each fixed basis vector on that block therefore satisfies

~~~math
              \|\Pi g\|_2^2\le R^2 h/\lfloor |I|/j\rfloor
                              <\exp(2\lambda)
~~~

for large enough $`|I|`$ by (5). Hence $`\Lambda_J\subseteq M`$.

Enlarge $J$ one neighbor at a time to $I$. Whenever the preceding relation lattice is inside $M$, the integral generator in (3) projects off $\mathop{\mathrm{span}} M$ with length at most $\exp(c)$. Thus it too lies in $M$. We conclude $`M=\Lambda_I`$. Comparison with the primitive kernels of all orthogonal quotients now gives the first assertion of (2) with no fixed multiplicative loss.

The argument needs only finitely many possible lattices on blocks of $j$ sites. Thus it works also for any two-sided set of sites with bounded gaps under the same hypotheses, since translation by any integer preserves the relations.

## The oblique cube and binary readings

Apply the [oblique cube comparison for nested lattices](../2026-12-23/an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#selecting-directions-using-rank-increases). To check the trace condition, fix $`j_1\ge j`$ large enough for the first assertion of (2) on **all** intervals of $`j_1`$ sites. Given any rank-$`h`$ orthogonal projection, a disjoint block average as above gives a starting interval of size $`j_1`$ on whose real relation space the projection has trace at most $`h/\lfloor |I|/j_1\rfloor=o(h)`$, uniformly in the projection. Grow this interval to $I$. By (3) each step is primitive, increases rank by one, and has quotient length at most $\exp(\lambda)$ with perpendicular unit direction of coordinate at least $\exp(-\lambda)$. These are the hypotheses of that comparison, which proves the covering in (2).

In particular, writing $`\mu=V_I\mathbf1/2`$, we have

~~~math
             \mathbb Z^d\cap\big(\mu+V_I[-0.029,0.029]^I\big)
                          \subseteq V_I\{0,1\}^I .                    \tag{6}
~~~

For each point take an integral preimage by generation and a real preimage within $0.029$ of $\mathbf1/2$ in sup norm. Their difference is in $`E_I`$. Subtracting an integral relation from the first preimage puts it within $`1.47+0.029<1.5`$ of $\mathbf1/2$, so every entry is a bit.

One can also take an integral center. For $`|I|\ge2j+1`$ each site has at least $j$ predecessors or at least $j$ successors. By (1) and monotonicity, each diagonal entry of projection onto $`E_I^\perp`$ is at most $\eta$, using $\ell^2\le1+\eta$ in the one-site extension from all the other columns. The [small fundamental cell argument (7)](../2026-12-23/an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#an-integer-center-and-the-passage-to-bits) then gives $`\mathbb R^d=\mathbb Z^d+V_I[-0.015,0.015]^I`$, since $`\pi\sqrt\eta<0.015`$. Choose $y\in\mathbb Z^d$ with $`\mu-y\in V_I[-0.015,0.015]^I`$. Equation (6) yields

~~~math
               \mathbb Z^d\cap\big(y+V_I[-0.01,0.01]^I\big)
                          \subseteq V_I\{0,1\}^I ,
~~~

including $y$ itself.
