# When the infinite real past forces reciprocal matching

## A Galois criterion

Let $`P=\sum_{k=0}^d p_k T^k`$ be monic, irreducible and reciprocal over $\mathbb Z$, with no roots on the unit circle and $`0<H=\ln M(P)\le1`$. Write $d=2s$, let $\Omega$ be the set of roots and $G$ the Galois group of the splitting field over $\mathbb Q$. Put

~~~math
 \epsilon_z=\begin{cases}1&|z|<1,\\-1&|z|>1,\end{cases}
 \qquad
 V_-=\{v\in\mathbb Q^\Omega:v_{1/z}=-v_z\},\qquad
 U=\mathop{\mathrm{span}}_{\mathbb Q}\{\gamma\epsilon:\gamma\in G\}.
~~~

Consider real solutions on $\mathbb Z$ of

~~~math
 \sum_{k=0}^d p_k y_{i-k}=0,\qquad
 y_0\in\mathbb Z\setminus\{0\},\qquad
 D_\infty(y)=\sum_{i<0} y_i^2+\sum_{i\ge0}\|y_i\|^2<\infty,
~~~

where $`\|\cdot\|`$ denotes distance to the integers. Say that a solution matches under reflection if $`y_i+y_{-i}\in\mathbb Z`$ for every $i$.

**Theorem.** All these solutions match under reflection if and only if $`U=V_-`$. When this holds they all satisfy

~~~math
                            D_\infty(y)\gg H^{-3}.                   \tag{1}
~~~

For example one Galois element swapping a single reciprocal pair and fixing the other roots suffices. Subtract its translate of $\epsilon$ and use transitivity to get the differences on all pairs.

The criterion concerns an infinite solution. At the [finite width defining the scaled cost](a-real-past-and-a-future-modulo-one.md#a-test-with-rational-numbers-only) the same lower bound on the **unscaled** cost holds if matching is imposed. The Galois argument does not impose matching on a finite interval.

## From the rounded future to a trace

Fix a root $\alpha$ and put $K=\mathbb Q(\alpha)$. For $\nu\in K$ let $`\nu_z`$ denote its image under the embedding sending $\alpha$ to $z$. Use the lattice

~~~math
         \mathcal D=\{\nu\in K:
              \mathop{\mathrm{Tr}}_{K/\mathbb Q}(\nu\mathbb Z[\alpha])
                                                  \subseteq\mathbb Z\}.
~~~

Every solution of the recurrence with finite $`D_\infty`$, even before imposing a condition at zero, has the form

~~~math
                 y_i=\sum_{|z|<1}\nu_z z^{-i},\qquad \nu\in\mathcal D .
                                                                         \tag{2}
~~~

Indeed the distinct modes $z^{-i}$ form a basis over $\mathbb C$. If a solution tends to zero towards the infinite past, its coefficients on $`|z|>1`$ vanish. One sees this by applying a fixed inverse Vandermonde matrix to $d$ consecutive values starting at $i$ to recover the individual mode values there, and letting $i\to-\infty$.

For $i\ge0$ round $`y_i`$ to an integer $`t_i`$. Since $`t_i-y_i\to0`$, the integer $`(P*t)_i`$ tends to zero and vanishes eventually. Extend the resulting tail by the recurrence in both directions. Both end coefficients of $P$ are one, so the extension is integer valued. It has the form $`t_i=\mathop{\mathrm{Tr}}(\nu\alpha^{-i})`$ with $\nu\in\mathcal D$, by nondegeneracy of the trace pairing and the integral basis of $d$ consecutive powers for $\mathbb Z[\alpha]$. Applying the same Vandermonde argument towards $+\infty$ to $t-y$ shows that the inside coefficients agree, proving (2). Conversely (2) gives a real solution by complex conjugation. It decays exponentially towards the past and differs from this integral trace by an exponentially decaying error towards the future.

The solution in (2) matches if and only if $`\nu_z=\nu_{1/z}`$ for every root. Sufficiency follows by adding the two halves of the trace. For necessity, $`y_i+y_{-i}`$ satisfies the recurrence by reciprocity. If it is integer valued it is the trace of some $\omega\in\mathcal D$ against $\alpha^{-i}$. Its inside coefficients are $`\nu_z`$, so the two field elements $\omega,\nu$ agree at an embedding and are equal. Comparing outside coefficients gives the assertion.

## The span and its orthogonal complement

When $`y_0`$ is rational, applying every automorphism to (2) at zero shows that the sum of the $`\nu_z`$ over each translate of the inside set equals $`y_0`$. Averaging gives $`2y_0=\mathop{\mathrm{Tr}}\nu`$ by transitivity. Hence $`(\nu_z)_z`$ is orthogonal to $U$ for the bilinear coordinate pairing. If $`U=V_-`$ this gives $`\nu_z=\nu_{1/z}`$ as required. Complex conjugation fixes the initial sign vector, but its Galois translates need not be fixed by complex conjugation. Orthogonality uses all the translates and holds over the splitting field.

Conversely suppose $`W=V_-\cap U^\perp`$ is nonzero. Its orthogonal projector $B$ is rational and commutes with $G$, since $G$ acts by permutations and commutes with inversion. For some $`0\le j<d`$ the vector $`B(z^j)_z`$ is nonzero, by Vandermonde independence. Its entries $`b_z`$ satisfy $`\gamma(b_z)=b_{\gamma z}`$ for every $\gamma\in G$. Thus $`b_\alpha`$ lies in $K$ by the stabilizer fixed field, and the vector consists of its conjugates. After multiplying by a common positive integer we obtain a nonzero $\eta\in\mathbb Z[\alpha]$ whose conjugate vector belongs to $W$ after scalar extension. In particular its entries are compatible with complex conjugation. Its total trace is zero by antisymmetry, and the sum over the inside roots is zero by orthogonality to $\epsilon$.

Take $\nu=1+\eta\in\mathcal D$ in (2). Then $`y_0=s`$ and the solution does not match. This proves the converse. It makes no assertion that a nonmatching solution has small cost.

## The integer numerator under reflection

For any matching solution put $`q_i=0`$ for $`i<0`$, $`q_0=y_0`$, and $`q_i=y_i+y_{-i}`$ for $i>0$. The sequence $b=q-y$ is odd, and

~~~math
          F=P*b=P*q\in\mathbb Z[T],\qquad
          \deg F\le d,\quad T^d F(1/T)=-F(T),\quad F_0=y_0.
                                                                         \tag{3}
~~~

Indeed the convolution vanishes below zero and beyond $d$, using the recurrence on the positive part. Reflection gives the sign in (3). Thus $P\nmid F$ because $P$ is reciprocal and $F$ is nonzero and anti-reciprocal. We have

~~~math
       \tfrac12\sum_i b_i^2\le D_\infty(y)
                    =\sum_{i>0}(b_i^2+\|b_i\|^2)\le\sum_i b_i^2 .
~~~

Conversely for any integer $F$ as in (3) with $`F_0\ne0`$, take the Laurent coefficients $b$ of $F/P$ on an annulus about the circle and the Taylor coefficients $q$ at zero, extended by zero on negative indices. Then $b$ is odd, $y=q-b$ is homogeneous and matches under reflection with $`y_0=F_0`$. By Parseval and the [resultant estimate (3)](a-derivative-obstruction-from-the-integral-of-the-reciprocal.md#an-inverse-gram-bound),

~~~math
        2D_\infty(y)\ \ge
        \ \int_0^1 |(F/P)(e^{2\pi\mathrm i t})|^2\,dt
                           \gg H^{-3}e^{-2H},
~~~

which proves (1).

The same numerator construction on $[-n+1,n-1]$ only needs matching on that interval and the recurrence on complete windows. On $[-n+1+d,n-1]$ the convolution still agrees with the polynomial (3), and the squared norm of $b$ is at most twice the mixed cost. For $n=d^2$ and $H\to0$ apply the [finite inverse Gram bound (2)](a-finite-inverse-gram-bound-for-dense-blocks.md#what-one-isolated-block-costs) to this block of degree $d$, with test width $`\lceil C_0d/H^3\rceil=o(d^2)`$ as verified there. The surrounding zero rows fit on both sides. This proves the asserted finite bound, even allowing neutral roots for this last argument.
