# Exponential subset growth across classes of small dilates

A small dilate of a binary row lifts to a ratio in one number field. Group these ratios by multiplication by roots of unity. If the total height cost of the **classes** is small, the entropy of the binary sum of the dilates is at least one tenth of the number of bits. The bound imposes no field-independent cap on the number of bits per class. The main estimate bounds the loss of linear rank over the full abelian extension of the rationals.

## A bound in the prime cycle

Use the hypotheses and the field of the [uniform dilate theorem](a-uniform-lower-bound-for-every-dilate-of-ordinary-binary-sums.md#in-one-prime-cycle), taking its small absolute constant sufficiently small. In particular $p$ is a sufficiently large $n$-bit prime, $x$ has order at least $n$, and

~~~math
 A=\sum_{i=0}^{n-1}\{0,x^i\},\quad S=\ln|A|\le10^{-5}n,\quad
 g(y)=\ln\frac{|A+yA|}{|A|},\quad g(1)\ln(8n)\le c S.
~~~

Let $F$ be the field there, $d=[F:\mathbb Q]$, and $u=d\ln(8n)/S$. Choose $`u\le\delta\le\delta_0`$ with $`\delta_0>0`$ a sufficiently small absolute constant. Let $Y$ be any nonempty set of **distinct** nonzero residues with

~~~math
                         g(y)\le(\ln 2+\delta)d.
~~~

Every $y\in Y$ has a collision since $`g(y)<S`$. Take its lifted ratio $`\beta_y\in F^\times`$ and group two residues together when their lifts have quotient a root of unity. Put $`m=|Y|`$ and let $k$ count the groups. For independent fair bits and entropy in nats, there is an absolute $`c_1>0`$ such that

~~~math
 \boxed{\displaystyle
 k\sqrt\delta\,\ln^5(2/\delta)\le c_1
 \quad\Longrightarrow\quad
 \mathsf H\!\left(\sum_{y\in Y}\varepsilon_y y\right)\ge m/10 .}        \tag{1}
~~~

In particular the number of subset sums is at least $\exp(m/10)$. With $k^2$ in place of $k$ in the hypothesis, **all** equalities of subset sums split into the separate cyclotomic equalities in the groups and the bound is $m/5$. In this second case, if all groups are singletons the $2^m$ sums are distinct. The two sufficient ranges for $k$ respectively include $\delta^{-1/2+\epsilon}$ and $\delta^{-1/4+\epsilon}$ for every fixed $\epsilon>0$ and all sufficiently small $\delta$ depending on $\epsilon$.

These are estimates for the dilates themselves. They do not show that the powers in an unrestricted binary row satisfy the class bound in (1). Uniform exponential growth for the original row remains open.

## Linear rank over abelian fields

Write $\mathrm h$ for absolute logarithmic Weil height, put $\Psi(0)=0$ and $\Psi(t)=t\ln^5(2/t)$ for $`0<t\le 1/100`$. Let $`b_1,\ldots,b_k`$ be nonzero algebraic numbers with no quotient of distinct members a root of unity. Suppose $`\mathrm h(b_i)\le t_i\le 1/1000`$. Then

~~~math
 \boxed{\displaystyle
 k-\dim_{\mathbb Q^{\rm ab}}\mathop{\mathrm{span}}_{\mathbb Q^{\rm ab}}
                   \{b_1,\ldots,b_k\}
                     \le C k\sum_{i=1}^k \Psi(t_i).}                 \tag{2}
~~~

Here $C$ is absolute. We first prove a relative version of the phase estimate in the [short-collision argument](../2026-12-11/which-short-subset-sum-collisions-among-slow-multipliers-come-from-roots-of-unity.md#a-small-height-relation-in-characteristic-zero). Conditioning the embeddings on the abelian field will allow coefficients of unrestricted size in that field.

### Conditional phase averages

Let $E/\mathbb Q$ be a finite abelian extension and $\gamma$ a nontorsion algebraic number of height at most $t\le1/100$. Average uniformly over embeddings $\tau$ of $E$, and over embeddings $\sigma$ extending $\tau$ to any common number field containing $\gamma$. Write $r=[E(\gamma):E]$. We have

~~~math
 \mathbb E_\tau\left|
       \mathbb E_{\sigma\mid\tau}\frac{\sigma\gamma}{|\sigma\gamma|}
             \right|^2
       \ll t+\frac{\ln(2r)}r \ll \Psi(t).                             \tag{3}
~~~

For the second inequality, the [relative height bound of Rovera, Theorem 1.2](https://arxiv.org/pdf/2612.08848#page=2) gives $\mathrm h(\gamma)\gg1/(r\ln^4(2r))$ since the degree over $\mathbb Q^{\rm ab}$ is at most $r$. For $`r<1/t`$ this suffices directly. For $r\ge1/t$ use monotonicity of $\ln(2r)/r$ there.

For the first inequality assume $r\ge2$, the other case being immediate. For each $\tau$ let $`z_1,\ldots,z_r`$ be the conjugates over it, equally weighted by the conditional average. Set $`R_i=\max(1,|z_i|)`$, $`w_i=z_i/R_i^2`$ and $\rho=1-1/r$. Then

~~~math
 \frac{|z_i-z_j|}{R_i R_j}
 \le |1-w_i\overline{w_j}|
 \le \rho^{-1/2}|1-\rho w_i\overline{w_j}|.
~~~

The first inequality is equality when one point is inside the disk and the other outside. Otherwise the difference of the squared right and left sides of that inequality is $`(1-|w_i|^2)(1-|w_j|^2)`$. The second follows from $`|1-\rho v|^2-\rho|1-v|^2=(1-\rho)(1-\rho|v|^2)\ge0`$ for $`|v|\le1`$.

Let $\mathcal D\in E^\times$ be the discriminant of the monic minimal polynomial of $\gamma$ over $E$. The log of its absolute value at $\tau$ is the sum of $`\ln|z_i-z_j|`$ over ordered distinct pairs. Summing the last bounds and inserting the diagonal at cost at most $r\ln r$ gives

~~~math
 \ln|\tau\mathcal D|
   \le 2(r-1)\sum_i\ln R_i+O(r\ln(2r))
              -\rho\left|\sum_i w_i\right|^2.
~~~

Indeed the sum of the logarithms of $`|1-\rho w_i\overline{w_j}|`$ over all pairs is $`-\sum_{a\ge1}(\rho^a/a)|\sum_i w_i^a|^2`$. At every finite place $v$ of $E$ the ultrametric inequality gives

~~~math
              \ln|\mathcal D|_v\le 2(r-1)\sum_i\ln^+ |z_{i,v}|_v,
~~~

where the $`z_{i,v}`$ are the $r$ roots in an algebraic closure of the completion. Sum with the standard local degree weights divided by $[E:\mathbb Q]$, counting each conjugate pair of complex embeddings with total multiplicity two. The discriminant terms cancel by the product formula, and the weighted sum of the root log positive parts is $`r\,\mathrm h(\gamma)`$ by the definition of height. This bounds $`\mathbb E_\tau|r^{-1}\sum_i w_i|^2`$ by $O(t+\ln(2r)/r)$. Replacing each $`w_i`$ by its phase incurs mean squared error at most $2t$ by Jensen, since $`(1-e^{-|v|})^2\le |v|`$ and the mean absolute log modulus is at most $`2\,\mathrm h(\gamma)`$. This proves (3).

### The rank loss

Choose a finite abelian $E$ over which the rank already equals that over $\mathbb Q^{\rm ab}$. One can take the field generated by the coefficients expressing the list in a basis chosen from it. Work in a finite extension containing all the $`b_i`$. At fixed $\tau$ make two matrices with one row per extension $\sigma$ and $k$ columns, dividing all entries by the square root of the number of rows. Before this division the entries are

~~~math
      U_{\sigma i}=\frac{\sigma b_i}{|\sigma b_i|},
         \qquad V_{\sigma i}=\frac{\sigma b_i}{\max_j|\sigma b_j|}.
~~~

Use the normalized matrices in what follows. For $`G=U^*U`$ the diagonal is one. Apply (3) to $`b_i/b_j`$ with $`t=t_i+t_j`$. The function $\Psi$ is increasing in this range and $\Psi(a+b)\le\Psi(a)+\Psi(b)$ there. Thus for the squared Frobenius norm,

~~~math
                \mathbb E_\tau\|G-I\|_F^2\ll k\sum_i\Psi(t_i).        \tag{4}
~~~

Row scaling preserves all the linear relations at each embedding of the coefficient field. It also gives, without discarding any rows,

~~~math
 \begin{aligned}
 \mathbb E_\tau\|U-V\|_F^2
  &\le\sum_{i,j}\mathbb E_\sigma
                          \big|\ln|\sigma(b_i/b_j)|\big|
  \\ &\le 2\sum_{i,j}\mathrm h(b_i/b_j)\le4k\sum_i t_i.
 \end{aligned} \tag{5}
~~~

Indeed apply $(1-e^{-v})^2\le v$ to the difference between the largest log modulus on a row and that of entry $i$, then bound the maximum by the sum of the absolute differences.

Write $q$ for the left side of (2). At each $\tau$ the $q$ independent relations over $E$ give $q$ independent complex kernel vectors of $V$ by applying $\tau$ to their coefficients. Let $P$ be the orthogonal projection onto their span. Then

~~~math
 q \le \mathop{\mathrm{tr}}(PG)+\sqrt q\,\|G-I\|_F
    = \|(U-V)P\|_F^2+\sqrt q\,\|G-I\|_F .
~~~

Use $`\sqrt q\,\|G-I\|_F\le(q+\|G-I\|_F^2)/2`$, average, and apply (4)–(5). This proves (2) with the same estimate on every sublist.

## Lifting the long sums and retaining the heavy groups

In the situation of (1), the [Gaussian dilate estimate](averaging-gaussian-scales-for-the-growth-of-every-dilate.md#in-the-prime-cycle) gives $`P_y/d\le\ln2+O(\delta)`$ for every $y\in Y$. Indeed $`g(y)\ge(1-Cu)\min(S,P_y)`$, and the first alternative in the minimum is too large. For $`\beta_y O_F=\mathfrak a\mathfrak b^{-1}`$ in lowest terms, write $`v_\sigma=\ln|\sigma\beta_y|`$. By the norm formula,

~~~math
      P_y-d\ln2=\tfrac12\ln(N\mathfrak a\,N\mathfrak b)
                      +\sum_\sigma\ln\cosh(v_\sigma/2).
~~~

Each term on the right is nonnegative. Applying convexity to the absolute log moduli gives $`d^{-1}\sum_\sigma|v_\sigma|\ll\sqrt\delta`$, and hence $`\mathrm h(\beta_y)\le C_0\sqrt\delta`$ with $`C_0`$ absolute. Decrease $`\delta_0`$ so $`C_0\sqrt{\delta_0}\le 1/1000`$.

Choose a representative $`b_i`$ of the lifts in each group, and write $`\beta_y=b_i\zeta_y`$ with $`\zeta_y\in F`$ a root of unity. Within each group the roots are distinct by reduction. Every signed zero sum of distinct members of $Y$ lifts to a zero sum in $F$. Indeed if the lifted sum were nonzero, multiplying its principal ideal by the product of the denominator ideals of the $k$ representatives would give a nonzero integral ideal divisible by the common reduction prime, of log norm at most

~~~math
                  d\ln m+d\sum_i\mathrm h(b_i)<\ln p.                \tag{6}
~~~

The bound uses $`|\sigma\zeta_y|=1`$ and pays each denominator only once. For the strict inequality note that $k\le\delta^{-1/2}\le\sqrt n$ by (1) and $u\le\delta$. The field has at most $2d^2$ roots of unity, since the order $l$ of that group satisfies $\sqrt{l/2}\le\varphi(l)\le d$. Thus $m\le2kd^2$, $d\ln m\ll d\ln(8n)=uS$, and $`\sum_i\mathrm h(b_i)\ll k\sqrt\delta\ll1`$. This proves (6) for sufficiently small constants. Conversely any lifted zero sum reduces to zero.

By (2) every sublist of $j$ representatives has rank at least $`j-C'j^2\sqrt\delta\,\ln^5(2/\delta)`$ over $\mathbb Q^{\rm ab}$. Under (1) this is at least $j/2$. Order the groups by decreasing size and greedily retain each representative independent of those already kept. In every prefix at least half the groups survive, since the retained list spans that prefix. Summation by parts with the decreasing group sizes therefore retains at least $m/2$ residues in the selected groups.

For those groups the lifted sum determines the separate cyclotomic sums by independence over $\mathbb Q^{\rm ab}$. By (6) the same is true after reduction. Their entropies add by independence, and each is at least one fifth of its number of bits by the [entropy bound for distinct roots of unity](../2026-12-11/an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md#an-explicit-exponent-for-fair-binary-digits). Conditioning on the unselected bits gives (1). Under the stronger hypothesis with $k^2$, the total rank loss is strictly below one, so all the groups are retained.
