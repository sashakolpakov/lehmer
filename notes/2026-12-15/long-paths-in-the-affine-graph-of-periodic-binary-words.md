# Long paths in the affine graph of periodic binary words

Let $S_n$ be the set of sums of subsets of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$, where $p$ is an odd prime and $x\ne0$. Put $Y_n=|S_n|$ and assume $x^n\ne1$ and $Y_n<p$. These hypotheses hold at the ordinary width $n=\lfloor\log_2\lceil\log_2p\rceil\rfloor$ for every sufficiently large prime and every multiplier of order at least $\lceil\log_2 p\rceil$.

Choose a divisor $k$ of $n$, put $m=n/k$, and choose **any** two distinct block values $u,v\in S_k$. Form two copies of

~~~math
                              Z=(1-x^n)^{-1}S_n.
~~~

Join a left vertex $z$ to the right vertices $x^k z+u$ and $x^k z+v$ whenever those vertices belong to $Z$. The components are paths, including isolated vertices as one-vertex paths. For an integer $L\ge2$ assign a path with $\ell>L$ vertices weight $\ell+1$, and let $B_L$ be the sum of those weights. Define

~~~math
  \Psi(c)=\sum_{j\ge1}\exp\!\left(-\frac{\pi^2j^2}{2c^2}\right)
  \quad(c>0),\qquad \Psi(0)=0.
~~~

Then at this finite input,

~~~math
        Y_n\cos^m\!\left(\frac{\pi}{L+1}\right)
             \ \ge\ 1-\Psi\!\left(\frac{B_L}{\sqrt m}\right).          \tag{1}
~~~

Let $c_{\rm crit}$ be the unique positive solution of $\Psi(c_{\rm crit})=1$, numerically $3.75994241\ldots$. For each $0\le c<c_{\rm crit}$, any pair of distinct block values with $B_L\le c\sqrt m$ proves

~~~math
   Y_n\ge (1-\Psi(c))\exp\!\left(\frac{n}{k}\ln\sec\frac{\pi}{L+1}\right).
~~~

At bounded $k,L$ this gives a positive exponent independent of the prime and degree. A path among the exceptions can have an unbounded number of vertices. Conversely, along any sequence with $m\to\infty$ and $\ln Y_n=o(m)$, the lower limit of $B_L/\sqrt m$ is at least $c_{\rm crit}$ for every fixed $L$ and every choice of the two block values, which may vary along the sequence. The assertion for $k=1$ already concerns just one graph and its two specified edges per vertex. A bound placing some pair below this threshold at every eligible input remains open.

## The fixed points give an exact trace

Let $A$ be the left-to-right adjacency matrix, identifying the two copies of $Z$ by their labels. Every sequence of $m$ choices from the maps $z\mapsto x^kz+u$ and $z\mapsto x^kz+v$ has exactly one fixed point for its composition in the full field. The composition has the form $z\mapsto x^n z+w$, where concatenating binary representatives of the blocks gives $w\in S_n$. Its fixed point $w/(1-x^n)$ is in $Z$. Every intermediate vertex of the closed walk is the fixed point of the cyclically rotated block sequence and hence also belongs to $Z$. Since the two maps have distinct values at every vertex, closed labeled walks with a distinguished start are counted exactly by

~~~math
                               \mathop{\mathrm{tr}} A^m=2^m.               \tag{2}
~~~

In the full bipartite graph a two-edge walk which alternates the two labels translates the right vertex by $v-u$. This step generates the additive prime field, so the full graph is one cycle on $2p$ vertices. Since $Z$ is proper, its induced graph consists of paths. On a component the successive right vertices form a progression of step $v-u$ up to sign, and the successive left vertices have step $(v-u)/x^k$. Thus in the original $S_n$ the test reads aligned progressions with the prescribed steps $(1-x^n)(v-u)$ and $(1-x^n)(v-u)/x^k$.

The adjacency of the bipartite graph has off-diagonal blocks $A,A^{\mathsf T}$. Its positive eigenvalues are precisely the positive singular values of $A$. On a path with $\ell$ vertices the sine vectors give eigenvalues $2\cos(\pi j/(\ell+1))$, $1\le j\le\ell$. Schatten Hölder applied to the $m$ copies of $A/2$ in (2) gives the finite inequality

~~~math
  1\le \sum_C\ \sum_{1\le j<(\ell_C+1)/2}
             \cos^m\!\left(\frac{\pi j}{\ell_C+1}\right).             \tag{3}
~~~

The path formula follows directly by imposing zero values at the two omitted endpoints of the sine vectors. [Brouwer and Haemers, *Spectra of Graphs*, section 1.4.4](https://aeb.win.tue.nl/2WF02/spectra.pdf)

## Counting the exceptional singular values

There are at most $Y_n$ positive singular values in total. Paths with at most $L$ vertices therefore contribute at most $Y_n\cos^m(\pi/(L+1))$ to (3). On the remaining paths, collect the fractions $j/(\ell_C+1)$ from (3). At every $0\le t<1/2$ their cumulative count is

~~~math
    \sum_{\ell_C>L}\lfloor t(\ell_C+1)\rfloor\le\lfloor tB_L\rfloor.
~~~

Their $i$-th smallest fraction is consequently at least $i/B_L$ when the list is nonempty. On $[0,\pi/2)$ one has $\cos s\le e^{-s^2/2}$ by integrating $\tan s\ge s$. This bounds the total contribution of the exceptional paths by $\Psi(B_L/\sqrt m)$ and proves (1).

The square-root scale and the coefficient $c_{\rm crit}$ are sharp for this last estimate based only on total exceptional weight. For a single path with $(\ell+1)/\sqrt m\to c>0$, its sum in (3) tends to $\Psi(c)$ by the Taylor expansion of $\ln\cos$ and Gaussian domination. Realization as a component of an affine graph imposes additional restrictions.

For two exact examples, at $p=1009$, $x=2$, $n=7$, $k=1$, the graph has 128 components of two vertices. Formula (1) with $L=2$ gives $Y_7=128$. At the same prime take $x=113$, $n=8$, $k=2$, $u=1$, $v=113$. The 256 binary words give 252 subset sums. The component counts on one, two, three and four vertices are respectively 148, 112, 36 and 6. The restricted matrix has fourth trace 16. Both examples can be checked by listing $S_n$, forming its scaled copy $Z$, and following the two specified edges from each left vertex.
