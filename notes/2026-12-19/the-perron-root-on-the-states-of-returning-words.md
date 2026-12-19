# The Perron root on the states of returning words

We use a directed graph in the original prime cycle. Its edges are the three maps $u\mapsto yu+c$ for $c=-1,0,1$ with weights $1/4,1/2,1/4$. We keep a trajectory only while it stays in a specified vertex set. A comparison at every prime leads to a test on sets of log size at most $n/j$ at bit length $n=2^j$.

## A finite comparison at every prime

Take an odd prime $p$, a nonzero multiplier $y$ and a positive word length $n$. Put

~~~math
 B_l=\left\{\sum_{i\lt l}b_i y^i:b_i\in\{0,1\}\right\},\qquad
 S=\ln|B_n|,\qquad D_l=(B_l-B_l)\cap y^{-l}\cdot(B_l-B_l).
~~~

Powers start at zero. For a nonempty set $E\subseteq\mathbb F_p$ use the matrix

~~~math
        K_E(u,v)=\sum_{c=-1}^1 p_c\,{\bf1}_{v=yu+c}
           \quad(u,v\in E),\qquad (p_{-1},p_0,p_1)=(1/4,1/2,1/4).
~~~

There is no renormalization after deleting vertices. Write $\lambda_E$ for the spectral radius and $h_E=-\ln\lambda_E$, with $h_E=+\infty$ if $\lambda_E=0$.

**Theorem 1.** For every $E$,

~~~math
       \boxed{\displaystyle
          S/96\le\ln|E|+n h_E,\qquad
                      \ln|D_n|+n h_{D_n}\le 3S.}                     \tag{1}
~~~

On the full graph an $n$-step entry is the probability of a prescribed difference of two independent fair binary readings. Its maximum is at most the largest atom of a single reading by conditioning on the other. The [support versus largest atom theorem (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) bounds this by $\exp(-S/96)$. The maximum row sum of $K_E^n$ is therefore at most $|E|\exp(-S/96)$, proving the first inequality.

The set $D_l$ consists exactly of states reachable from zero in $l$ steps and able to reach zero in $l$ steps. The first property gives $B_l-B_l$ and the second gives its scalar multiple by $y^{-l}$. Both lengths may be padded with waits at zero. Every path returning to zero in $l$ steps thus stays in $D_l$. Consequently

~~~math
             \lambda_{D_l}^{\,l}\ge K_{D_l}^l(0,0)
                   =\sum_x\Pr(X_l=x)^2\ge1/|B_l|,                    \tag{2}
~~~

where $X_l$ is a fair reading. The spectral inequality follows by concatenating returns and taking roots, and the last inequality is Cauchy–Schwarz. Now $|D_n|\le |B_n|^2$ proves (1).

For later use take the strongly connected component of zero in the graph on $D_l$, denoted by $C_l$. Its matrix is irreducible, has a loop at zero, and retains every path used in (2). Thus (2) holds for $C_l$ also.

## A much smaller graph at the selected prime

Suppose uniform exponential growth fails. Use the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) at the original $n$-bit prime, $n=2^j$. Put

~~~math
       \rho=S/n,\qquad Q=2S-\ln|B_{2n}|,\qquad
       M=\lfloor n/(8\rho)\rfloor .
~~~

Here $M/n\to\infty$. Let $\beta$ be the unit lifting $y$, with minimal polynomial $P$, degree $d$ and log measure $H$. We use the [estimates (5)](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction), in particular

~~~math
 \begin{gathered}
   H/\rho=1+O(1/j),\quad H\to0,\quad \rho\gg(\ln j/j)^3,\qquad
   Q\ll S/j,
   \\ T=\ln(1/\rho),\quad d\ll Q\rho^{1/3}/T,\quad d\ln n=o(n).
 \end{gathered}                                                       \tag{3}
~~~

**Theorem 2.** For $C=C_M$ we have

~~~math
 \boxed{\displaystyle
         \ln |C|\ll Q,\qquad h_C\le H+O(H^2/j).}                      \tag{4}
~~~

The whole graph on $D_M$ embeds in $\mathbb Z[\beta]$ with each edge given by $x\mapsto\beta x+c$. This concerns all edges, even on walks of unrestricted length.


### The size and the lifting of the graph

A polynomial of width at most $2M+2$ and coefficients bounded by four, if nonzero at $\beta$, has log absolute norm at most

~~~math
                     d\ln(8M+8)+(2M+2)H
                            \le (1/4+o(1))n<\ln p .
~~~

Thus equality modulo $p$ lifts for individual signed representations and for the identity between the two representations in $D_M$. The same test on $x'-\beta x-c$ shows that the lifts respect every transition. The norm argument uses the width of each endpoint representation only once.

Write $V(m)$ for the log volume of the cube image at width $m$ in the integral power basis and $E(l)$ for the log volume of $l$ coefficient shifts of $P$ minus $lH$. We have

~~~math
               V(m)\le mH+O(Q)\qquad(M\le m\le M+d).
~~~

Indeed $\ln(m/n)=O(T)$ and $\ln(n/d)\gg T$. The [angular width bound (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $E(m-d)\ll Q$ from $E(n)\ll Q$. As in [the volume calculation (10)](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#the-converse-from-a-single-placement), the projection term is $O(Q+d\ln(m/n)+d\ln(1+Q/d))=O(Q)$. Adding unit cells costs at most $d\ln2$ more, so $\ln|B_M|\le MH+O(Q)$. Equation (2) gives $h_C\le H+O(Q/M)$, as required.

For the size, count the lifted $D_M$ by the native equation $x-\beta^M z=0$ on signed letters of width $M$. Here $z$ is the lifted member of $D_M$, and $x=\beta^M z$ is its other signed representation. Either determines the pair. For the [two metrics](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) at widths $M,M+d$, the negative log covolume in the second metric is at most $V(M+d)\le MH+O(Q)$. Signed letters have norm at most $\sqrt d$ in the first. Apply the [independent cuts bound (9)](an-exterior-power-bound-at-independent-cuts-of-a-subset-sum.md#a-bound-for-the-largest-fiber) with two terms, negating the second letter. There is just one charge $MH$, giving $\ln|C|\le\ln|D_M|\ll Q$. This proves (4).

## A test with no subset sums in the statement

Uniform exponential growth is equivalent to the following assertion.

> There is a constant $\epsilon>0$ such that for every sufficiently large $j$, every prime $p$ of bit length $n=2^j$, and every $y$ of order at least $n$, we have $\lambda_E\le1-\epsilon$ whenever $E$ contains zero, is strongly connected under the three moves, and $\ln|E|\le n/j$.

Indeed if $S\ge c n$ then (1) gives $h_E\ge c/96-1/j$. If growth fails, the sets in (4) qualify because $Q\ll \rho n/j$ and $\rho\to0$. They have $\lambda_C\to1$. In the reverse implication one may even use any fixed positive multiple of $n/j$ in the size condition. This is a question about long survival in a small set. The matrix on the full field always has eigenvalue one.

The [transition law](the-transition-law-on-a-finite-graph-of-carries.md) gives much more information than the size of this eigenvalue, leading to a [smaller class of graphs to test](a-gaussian-test-for-a-small-part-of-one-prime-cycle.md).
