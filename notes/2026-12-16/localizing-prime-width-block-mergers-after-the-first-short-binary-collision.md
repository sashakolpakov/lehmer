# Localizing prime-width block mergers after the first short binary collision

Let $p$ be prime, $n=\lceil\log_2p\rceil$ and $\operatorname{ord}_p(x)\ge n$. Write $Y_j$ for the number of ordinary subset sums of $1,x,\ldots,x^{j-1}$, $f_j=\log Y_j$, and $b_\ell=\log(3f_\ell/f_{3\ell})$. Suppose two different binary words first agree at width $t\le\sqrt n$. Define

~~~math
 L_t=t\frac{\log^4(3t)}{(\log\log(3t))^3},
 \qquad
 T(L,N)=\sum_{\substack{\ell>L,\ 3\ell\le N\\ \ell\ {\rm prime}}}
                       b_\ell\,\frac{\log\ell}{\ell}.
~~~

If $Y_b\le e^{b/5}$ at **any** width $t\le b\le\sqrt n$, then $T(L_t,n)=O(1)$ with an absolute constant. Moreover $T(L,n)\to0$ uniformly whenever $L/L_t\to\infty$. For $3\ell<t$ every word through $3\ell$ is distinct, so $b_\ell=0$. Thus any divergence of the full-weight prime merger sum on this family must occur in the single interval $t/3\le\ell\le L_t$, whose endpoints differ by a polylogarithmic factor. The cutoff depends on the first observed collision, even when the support condition is measured much later.

A collision alone yields $T(L_t,N_0)=O(1)$ through a horizon $N_0\gg n/(1+\log t)$. The contribution from $N_0<3\ell\le n$ is $O(1+\log(1+\log t))$. A fixed positive Shannon entropy deficit per bit at width $b$ makes this last bound $O_\eta(1)$, where $\eta$ denotes the deficit. The stronger threshold $b/5$ above gives an estimate tending to zero for the tail through the full width. [Prime merger sum and full-width growth](prime-width-block-mergers-in-the-original-cyclic-subset-sums.md)

## A bound at every cut that lifts

Trim a signed difference of width $t$ and take a monic irreducible marked factor $P$ with root $\alpha$. It is a unit polynomial, with degree $d<t$ and $H=\log M(P)\le\tfrac12\log t$ by Jensen and Parseval. For all sufficiently large $p$ this factor is nontorsion. Indeed a cyclotomic conductor $r$ must be at least $\operatorname{ord}_p(x)$, whereas $\varphi(r)\ge r^{2/3}/2>\sqrt n$ for $r\ge n$. For the totient estimate, each prime power $q^k$ contributes $q^{k/3}(1-1/q)$ to $\varphi(r)/r^{2/3}$. Only 2 and 3 can contribute less than one, and their combined contribution exceeds $1/2$.

Take $Q=\log p$ and

~~~math
 N_0=\min\{n,\lfloor (Q-2t\log(2n))/H\rfloor\}.
~~~

Every binary equality through $N_0$ lifts, since a signed word $U$ of width $j$ has $|N(U(\alpha))|\le j^d e^{(j-1)H}$ and a nonzero norm below $p$ cannot vanish at the mark. Native equalities reduce automatically. Here $N_0\gg n/(1+H)$ since $t\le\sqrt n$. All logarithms of supports through this horizon are therefore equal to the native ones. Write $\gamma=\inf_j j^{-1}\log Y_j(\alpha)$ for the native support rate. The largest-atom estimate gives $\gamma\gg\min(1,H)$ with an absolute constant. [Native largest-atom estimate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For $L\ge2$ and $\rho$ ranging over the roots of $P$, set

~~~math
 C_P(L)=\sum_\rho
     \log\!\left(8\left(1+\min\{2L,\,|1-|\rho||^{-1}\}\right)\right),
~~~

using an infinite reciprocal at unit modulus. Then the full-weight tail satisfies

~~~math
                     T(L,N_0)\ll \frac{C_P(L)}{\gamma L}
                           \ll\frac{d\log(2L)}{\gamma L}.                \tag{1}
~~~

To prove this, fix a native endpoint obtained by joining blocks of lengths $i,j\le2\ell$. Relative to one decomposition, the difference of the suffix values is an algebraic integer $c$ and is also $\alpha^{-i}$ times the opposite prefix difference. For $|\rho|<1$ use the suffix to bound $|\sigma_\rho(c)|\le\min(2\ell,(1-|\rho|)^{-1})$. For $|\rho|>1$ use the prefix to get $\min(2\ell,(|\rho|-1)^{-1})$. The bound $2\ell$ works at unit modulus. In the real and imaginary coordinates of the Minkowski embedding, boxes of side $1/2$ contain at most one possible $c$, since a difference in one box has absolute norm less than one. The number of boxes meeting the cited bounds is at most $e^{C_P(\ell)}$. Each $c$ determines the decomposition. Cutting first after $\ell$ sites and then splitting the last $2\ell$ sites gives

~~~math
               3f_\ell-f_{3\ell}\le 2C_P(\ell),\qquad
               b_\ell\le\frac{2C_P(\ell)}{3\ell\gamma}
               \quad (3\ell\le N_0).
~~~

Here $\log(1+s)\le s$ is applied with $s=(3f_\ell-f_{3\ell})/f_{3\ell}$. On $(2^kL,2^{k+1}L]$ one has $C_P(\ell)\le C_P(L)+(k+1)d\log2$, and $\sum_{\ell\le y,\,\ell\ {\rm prime}}\log\ell\ll y$. Summing the resulting geometric bound proves (1). In particular each neutral root costs $\log(1+2L)+O(1)$, and each off-circle root contributes at most a constant depending on its radial distance. [Native cut bounds via the embedding lattice](../2026-12-14/how-much-ordinary-subset-sum-growth-survives-block-concatenation.md#counting-decompositions-of-one-endpoint)

Since $d<t$, Voutier's estimate yields $\gamma\gg(\log\log(3t)/\log(3t))^3$, including bounded degrees by finiteness. Equation (1) gives the bounded tail at $L_t$ and uniform decay beyond it. For the possible remaining widths use $b_\ell\le\log3$ and partial summation to bound their contribution by $O(1+\log(n/N_0))=O(1+\log(1+H))$. [Voutier's effective degree-height bound](https://arxiv.org/abs/1211.3110)

For the entropy refinement, all word fibers at $b\le\sqrt n$ lift even using the initial bound $H\le\tfrac12\log t$. Their norm cost is $O(\sqrt n\log n)$. The native fair entropy per bit is at least $\log2-\log(1+\exp[-(e^{2H}-1)/2])$, so a deficit $\eta>0$ bounds $H$ in terms of $\eta$. If $Y_b\le e^{b/5}$, the stronger small-measure theta estimate gives $H<1/4$ and consequently $N_0=n$ at every sufficiently large prime. These arguments apply to the factor of the shortest return irrespective of which width witnesses the deficit. [Entropy and small-support transfers](two-ordinary-binary-differences-at-one-calibrated-integer-radix.md#at-every-prime-with-small-initial-binary-support)

## The sharp tail at a fixed small Salem source

Let $\beta\le6/5$ be a fixed Salem number with $H=\log\beta$ and $u=\deg(\beta)-2$. Along any scalar reductions at primes tending to infinity and any $L\to\infty$ with $L=o(n)$,

~~~math
                   T(L,n)\sim\frac{2u}{3H}\frac{\log L}{L}.             \tag{2}
~~~

Indeed the all-prime Salem volume estimate gives $f_j=jH+u\log j+O_\beta(1)$ simultaneously through $j\le n$. Its saturation cutoff is inactive because $nH+u\log n<\log p$ eventually for this fixed source. Hence the logarithm of the average three-block multiplicity is $3f_\ell-f_{3\ell}=2u\log\ell+O_\beta(1)$, and

~~~math
 b_\ell=\frac{2u\log\ell}{3H\ell}+O_\beta(\ell^{-1}).
~~~

Partial summation of the prime number theorem gives $\sum_{\ell>L,\,\ell\ {\rm prime}}(\log\ell)^2/\ell^2\sim(\log L)/L$ and $\sum_{\ell>L,\,\ell\ {\rm prime}}(\log\ell)/\ell^2=O(1/L)$. Omitting $\ell>n/3$ changes the first equivalent by $o((\log L)/L)$ under $L=o(n)$. This proves (2) and identifies the neutral-root factor in the tail for this class. [Degree-uniform ordinary Salem support, equation (1)](a-degree-uniform-neutral-root-factor-in-ordinary-salem-subset-sums.md) · [Prime number theorem](https://dlmf.nist.gov/25.16)
