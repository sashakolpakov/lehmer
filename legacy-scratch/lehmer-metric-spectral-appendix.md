**Counting eigenvalues in one shrinking interval.** For any prime $p$, nonzero multiplier $y$, width $n\ge1$ and $1\le t\le n$, put $q=\mathop{\mathrm{ord}}_p(y)$ and assume $q\ge2(t+1)$. Write $S_m(y)$ for the binary sums of the first $m$ powers, $A=S_n(y)$, and $E=A\setminus\{0\}$. On the nonzero field elements let $U_y f(x)=f(yx)$ and let $P_E$ project onto functions supported in $E$. Count, with multiplicity, the eigenvalues $K_t$ of the symmetric walk $P_E(U_y+U_y^{-1})P_E/2$ acting on $\ell^2(E)$ that lie in

```math
I_t=\left[\cos\frac{\pi}{t+1},\ \cos\frac{\pi}{2(t+1)}\right).
```

At every such prime and multiplier,

```math
\frac{|S_{n-t+1}(y)|-1}{4(t+1)}\le K_t\le |A|-1.
```

The occupied portions of multiplication orbits are paths and full cycles. Put $h=t+1$. A path on $l$ points contributes $\lfloor(l+1)/h\rfloor-\lfloor(l+1)/(2h)\rfloor$ eigenvalues in $I_t$, at least $(l-t+1)_+/(2h)$. A full cycle contributes $2(\lfloor q/(2h)\rfloor-\lfloor q/(4h)\rfloor)\ge q/(4h)$. The respective numbers of consecutive $t$-point windows are $(l-t+1)_+$ and $q$. For every nonzero $b\in S_{n-t+1}(y)$, shifting its binary representation through the available sites produces the window $b,yb,\ldots,y^{t-1}b$ in $E$. Different $b$ give different windows. Summing proves the lower bound. The upper bound is the matrix dimension.

For $n\ge2$ and $t=\lfloor n/2\rfloor$, dividing the original sites into two blocks yields $|A|\le |S_{n-t+1}(y)|^2$, hence $K_t\ge(\sqrt{|A|}-1)/(4(t+1))$. Exponential growth of the count in this single interval is therefore equivalent to exponential growth of the ordinary support in the same prime and order ranges. The independent-position estimate in #1314 gives $K_t\ge 2^{cn(\ln\ln n/\ln n)^3}$ for some absolute $c>0$ on a density-one set of primes for order greater than $p^{1/3}$. This operator uses the **actual binary support**. The punctured affine walk in #1314 gives the separate collision formula. The path and cycle counts and the inequalities were checked in 101,586 cases over primes through 211, nonzero multipliers, widths from 1 through $\lfloor\log_2p\rfloor$, and all admissible $t$. Of these cases 722 included full cycles.
