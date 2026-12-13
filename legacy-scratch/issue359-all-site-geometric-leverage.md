### A bound for every site of the power word

Let $a_i=M^i a_0$, where the companion matrix $M$ is integral unimodular, and let $G_t=\sum_{i<t}a_i a_i^\top$ for $t\ge d$. Set $1+s_j=\det G_{j+1}/\det G_j$. These ratios satisfy $s_j=a_0^\top(M G_j M^\top)^{-1}a_0$ and decrease with $j$. The tilted-atom bound from the packet proof yields
\[
 E_D(j+1)-E_D(j)\ge -\ln[(1+e^{-s_j/2})/2]\ge c\min(s_j,1).
\]
Since $E_D(m)\le2E$, $d\le m/8$ and $h=E/m$ is sufficiently small, summing from $d$ to $j$ gives $s_j\le C h$ whenever $m/3\le j<m$.

For each $i$ choose the longer of the prefix ending at $i$ and the suffix starting at $i$. Its length $t$ is at least $(m+1)/2$, so $t-1\ge m/3$ for large $m$. In this window deletion of either endpoint leaves a translated consecutive $(t-1)$-site window. Unimodularity makes its Gram determinant exactly $\det G_{t-1}$, and the full window Gram determinant is $\det G_t$. The one-column determinant lemma gives endpoint leverage $1-\det G_{t-1}/\det G_t=s_{t-1}/(1+s_{t-1})$. Adding the remaining sites can only decrease that site's leverage, by the positive definite order on Gram matrices. Thus every original column $v_i=G_m^{-1/2}a_i$ has $\|v_i\|^2\le C h$. By Hadamard $|\det V_I|\le(Ch)^{d/2}$ on every $d$-element set $I$. The squared minors sum to one, so $T=\sum_I|\det V_I|\ge(Ch)^{-d/2}$.

