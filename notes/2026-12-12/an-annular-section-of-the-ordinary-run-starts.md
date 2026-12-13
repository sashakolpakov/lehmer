# An annular section of the ordinary run starts

Let $A_j$ consist of the distinct binary sums of the first $j$ powers of a fixed infinite-order algebraic unit $\beta$, including zero; write $Y_j=|A_j|$. Let $b$ be any expanding conjugate and $R=|b|>1$. At any width $n$ and $2\le k\le n$, the number of eigenvalues in $[\cos(\pi/(k+1)),1]$ of the symmetric walk on $`A_n\setminus\{0\}`$ killed on exiting under the steps $\beta^{\pm1}$ satisfies
```math
     N_n(k)\ge \frac{Y_{n-k+1}}{2L_b},
 \qquad L_b=1+\left\lfloor\frac{\log(2|b-1|/(R-1))}{\log R}\right\rfloor .
```
The constant depends on just one absolute value and one phase. The estimate covers complex expanding places, arbitrary neutral places and arbitrary ordinary support entropy.

Set $w=n-k+1$. Complementing all bits preserves $A_w$ and acts on its distinct elements by $t\mapsto S-t$, where $S=1+\beta+\cdots+\beta^{w-1}$. In each complement pair at least one element has absolute value at least $|S(b)|/2$ at the chosen embedding. The same holds for a fixed point. Hence at least $Y_w/2$ distinct nonzero starts satisfy
```math
       \frac{R^w-1}{2|b-1|}\le |t(b)|\le\frac{R^w-1}{R-1}.
```
On an entire nonzero multiplicative orbit the moduli are related by integer powers of $R$. Thus at most $L_b$ of this set lie on any one orbit. Each start survives $k-1$ successive steps in the width-$`n`$ set, using its shifted word. Distinct orbits give distinct path components supporting an eigenvalue in the stated interval. This proves the bound. The whole induced one-step graph transfers at natural width to every sufficiently large degree-one prime reduction of the fixed unit when $\log M(\beta)<\log2$, so the same inequality holds there.

Let $u$ be the real dimension of the neutral places. In combination with the carry upper bound, this gives $c_b Y_{n-k+1}\le N_n(k)\le C_\beta(1+k)^uY_{n-k+1}$ at every fixed unit. In particular if $u=0$, the count is comparable to the actual shorter binary support at every $k$, across all signatures. The factor $c_b$ above is at least an absolute constant times $(R-1)/(1+|\log(R-1)|)$ for $1<R\le2$, by $|b-1|\le R+1$. [Upper bound by counting carries](how-two-block-carries-bound-the-upper-edge-of-the-ordinary-graph.md)
