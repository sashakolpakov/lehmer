# A common signed tail for matrices and algebraic units of varying degree

Let $k\ge1$ and let $t_k>0$ satisfy $e^{-t_k}+e^{-kt_k}=1$. Let $P\in\mathbb Z[T]$ be monic with constant coefficient $\pm1$. If $\log M(P)<t_k$, there exists a finite polynomial $W$ with coefficients in $`\{-1,0,1\}`$ supported on sites at least $k$ and satisfying
```math
                              W(T)\equiv 1\pmod P.
```
In particular $W(A)=I$ for every integral automorphism annihilated by $P$. This allows complex expanding eigenvalues and arbitrary Jordan blocks. All roots and their required derivatives hold simultaneously for one signed word.

Here is a finite-width version, including when $P$ depends on the width. Write $P=\prod_i P_i^{e_i}$ over distinct monic irreducibles, let $d_i=\deg P_i$, $d=\sum_i d_i e_i$, and put $H_i=\log M(P_i)$. Assume $e_i\le m$. It suffices that
```math
    m t_k > d\log 8+\sum_i\sum_{j=1}^{e_i}
                  \left[d_i\log\binom mj+(m-j)H_i\right].
```
Under this condition $W$ has degree less than $m+k$. For a squarefree varying polynomial the error term beyond $m\log M(P)$ is at most $d\log(8m)$. Thus the degrees may tend to infinity if $d\log(8m)=o(m(t_k-\log M(P)))$ and the difference on the right is positive.

For a monic irreducible factor $P_i$, fix a root $\alpha_i$. A width-$`m`$ binary polynomial $V$ is determined modulo $P$ by its divided derivatives $V^{(j-1)}(\alpha_i)/(j-1)!$ for $1\le j\le e_i$. These are algebraic integers in $\mathbb Q(\alpha_i)$. At an embedding $\sigma$ their magnitudes are bounded by
```math
      R_\sigma=\binom mj\max(1,|\sigma\alpha_i|)^{m-j}
```
because $\sum_{u=j-1}^{m-1}\binom{u}{j-1}=\binom mj$. The product of these radii over all embeddings, with complex conjugates counted separately, is $Q=\binom mj^{d_i} e^{(m-j)H_i}\ge1$. After rescaling each real or complex coordinate by its radius, distinct values have maximum coordinate distance at least $Q^{-1/d_i}$. Otherwise the algebraic norm of their difference would have absolute value less than one. In the resulting unit coordinate boxes subdivide each real dimension into intervals of length at most $Q^{-1/d_i}/3$. Each product cell, using real and imaginary parts at a complex place, contains at most one value. There are at most $8^{d_i}Q$ cells. Multiplying these upper bounds controls the number of residue classes of all binary words modulo $P$.

There are at least $e^{mt_k}$ binary words on the first $m$ sites with ones at least $k$ apart. The strict inequality therefore forces two such words to coincide modulo $P$. The separated-word cancellation gives the required tail. Normalizing the first differing site preserves divisibility by $P$, since $T$ is invertible in $\mathbb Z[T]/P$. The subsequent finite geometric multiplier preserves it as well, including all derivative congruences. For fixed $P$, the total binomial cost is $O_P(\log(2m))$, which proves the initial assertion. [Cancellation for separated binary words](how-widely-separated-ones-force-a-small-nonzero-signed-tail.md)

For example one may require a signed representation of one at a Salem number $\beta$ to satisfy $W(T)-1\equiv0\bmod (T^q-1)^a$ as well. This simultaneously fixes congruence-class digit totals and their derivative moments. For any fixed $a,q$ it costs no Mahler measure and leaves the threshold $\log\beta<t_k$ unchanged. The displayed finite bound also quantifies growing $a,q$. More generally if the distinct required unit factors have total log measure below $t_k$, the same word represents one at all their roots. Repeating identical semisimple blocks adds no degree or measure to a minimal polynomial.

At an arbitrary $y\in\mathbb F_p^\times$, put $n=\lfloor\log_2p\rfloor$ and $m=n-k$. Let $L$ be the number of residues of width-$`m`$ binary words modulo a specified $P$. There is the following finite alternative. Either a signed tail of degree below $n$ represents $1$ at $y$ and $1$ modulo $P$ simultaneously, or a signed tail $F$ has $F\equiv0\bmod P$ and $0<|F(y)|_p\le p L e^{-mt_k}$ whenever $e^{mt_k}>L$. In fact, two separated words equal both at $y$ and modulo $P$ give the first possibility. Otherwise there are at least $e^{mt_k}/L$ distinct finite-field values in the largest $P$-class. Shift their words by $k$ and take a pair with nearest cyclic spacing. Their difference gives the second possibility. This distinction preserves the actual native value in the exact-return branch and the ordinary integer-circle metric in the spacing branch.
