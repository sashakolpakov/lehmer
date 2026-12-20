# Forbidding opposite signs at short shifts of an equal sum

At each prime consider two uniform independent $m$-sets $A,B$ of the positions $[0,n)$, where $n=\lceil\log_2 p\rceil$. Their sums use the first $n$ powers of $x$ of order at least $n$ modulo $p$. Let $\mathcal E$ denote equality of the sums, and put $q=m/n$.

Take a simple graph $G$ on two copies of the positions. Let $\mathcal A_G$ denote the event that the chosen left vertices $A$ and right vertices $B$ together contain no edge. We allow edges within either side and between the two sides, including an edge between two copies of the same site. Call $G$ symmetric if swapping sides preserves the graph. The example to keep in mind is to forbid $j-i$ in a short symmetric collection of shifts. Including zero forces the two sets to be disjoint.

## A comparison at the same prime

Take $M=n\sigma$ as in [attainment at one size](the-price-of-disjointness-from-two-neighbouring-subset-collisions.md#attainment-at-one-size), with $2m/M\to u\ge1$ finite, $M\to\infty$ and $\sigma\to0$. Assume

~~~math
                     C_m=\Pr(\mathcal E)=e^{-M+o(M)} .
~~~

In particular this holds when $\min(S,B_0)\sim M$, where $S$ is the log number of ordinary binary sums and $B_0$ is the negative log probability of equal sums and sizes for two independent fair words.

**Theorem.** Write $\Delta$ for the maximum degree of $G$. For symmetric graphs the following hold uniformly.

* If $u>1$, for some constant $\delta_u>0$ and every $\Delta\le\delta_u/q$,

~~~math
          \boxed{\displaystyle
               \ln\Pr(\mathcal A_G\mid\mathcal E)
                              =\ln\Pr(\mathcal A_G)+o(m).}            \tag{1}
~~~

* If $u\ge1$ and $1\le\Delta=o(1/q)$, there is a finer estimate,

~~~math
          \boxed{\displaystyle
                \ln\Pr(\mathcal A_G\mid\mathcal E)
                            =-q^2|G|+o(n q^2\Delta),}                 \tag{2}
~~~

where $|G|$ counts edges. The same formula holds unconditionally. For arbitrary graphs the upper bounds in (1) and (2) remain valid.

## The gap in a single pair

Take an integer $h\ge0$ and forbid every $|i-j|\le h$. The event is now that every positive site and every negative site are more than $h$ apart. For $h=o(n/m)$, (2) gives

~~~math
        \ln\Pr\left(\min_{i\in A,\,j\in B}|i-j|>h
                                 \,\middle|\,\mathcal E\right)
                   =-(1+o(1))(2h+1)m^2/n.                            \tag{3}
~~~

The same conclusion holds with the distance replaced by exclusion of any symmetric set of $2h+1$ shifts of magnitude $o(n)$, for instance a progression of multiples of a stride $v$ with $hv=o(n)$.

For $u>1$ one can even take $h=\lfloor\eta n/m\rfloor$ for any sufficiently small fixed $\eta>0$. Write $\mathcal B(z)=-z\ln z-(1-z)\ln(1-z)$ with the usual continuous endpoint values. Then

~~~math
 \boxed{\displaystyle
       \lim\frac1{2m}\ln\Pr\left(
              \min_{i\in A,\,j\in B}|i-j|>h
                          \,\middle|\,\mathcal E\right)
         =\max_{0\le z\le1}\{\mathcal B(z)-\ln2+\ln(1-2\eta z)\}.}     \tag{4}
~~~

Indeed by (1) it suffices to count unrestricted pairs. Order the $2m$ sites and write their signs. With $j$ changes of sign the number of words of signs is

~~~math
               2\binom{m-1}{\lfloor j/2\rfloor}
                        \binom{m-1}{\lceil j/2\rceil-1}
                 \qquad(1\le j\le 2m-1)
~~~

by composing the two counts $m$ into positive run lengths. There are $\binom{n-hj}{2m}$ placements by removing $h$ forced vacant sites at each change. Divide by $\binom nm^2$, use Stirling with $z=j/(2m)$, and maximize over $j$. This gives (4), whose right side is strictly negative.

## A complex estimate for two fixed sizes

Give the vertices complex weights $z_i$ and the edges real weights $t_e\in[0,1]$. Write $F_{a,b}(z,t)$ for the sum over selections of $a$ left vertices and $b$ right vertices, multiplying the selected vertex weights and the weights of all edges with both endpoints selected. There is no normalization. Let $L,R$ be the sides. Fix $\alpha>0$. Suppose

~~~math
          |z_i|\le2,\qquad
          |Z_U|\ge\alpha n,\qquad Z_U=\sum_{i\in U}z_i
                             \quad(U=L,R).
~~~

Put $d=q(\Delta+1)$. If $d$ is sufficiently small in terms of $\alpha$, then $F=F_{m,m}(z,t)\ne0$ and

~~~math
 \begin{aligned}
      \partial_{z_i}\ln F &= \frac m{Z_U}(1+O_\alpha(d))
                                                    &&(i\in U),
      \\ \partial_{t_{ij}}\ln F
          &= \frac{m^2 z_i z_j}{Z_{U(i)} Z_{U(j)}}(1+O_\alpha(d+1/m))
                                                    &&(ij\in G).
 \end{aligned}                                                       \tag{5}
~~~

Here $U(i)$ denotes the side of $i$. Logarithmic derivatives are quotients of derivatives by the sum.

Here is the induction for (5). Admit states with $a,b\le m$ and at most $2m-a-b$ deleted vertices. When a vertex is deleted any subset of its remaining neighbours may have their weights multiplied by the corresponding edge factors. Thus throughout the induction the two weight sums change by $O(m(\Delta+1))$ and still have modulus at least $\alpha n/2$. For each state use its current sums in the following argument.

Induct on $a+b$, starting at zero, proving nonvanishing and

~~~math
      \left|z_i\partial_{z_i}\ln F_{a,b}\right|\le C_\alpha q
~~~

with $C_\alpha$ a sufficiently large fixed constant. For $a>0$,

~~~math
      a F_{a,b}=\sum_{i\in L} z_i F^{[i]}_{a-1,b},
~~~

where $[i]$ deletes $i$ and applies all its neighbour factors. At the smaller size, deletion alone changes the sum by a factor $1+O(C_\alpha q)$ by multilinearity and induction. Each subsequent neighbour modification costs another factor $1+O(C_\alpha q)$ by the same argument in an admissible state. Consequently

~~~math
      F_{a,b}=\frac{Z_L}a F_{a-1,b}(1+O_\alpha(C_\alpha d)).
~~~

For $b>0$ the corresponding estimate holds on the right. Since the derivative at $i$ is exactly the modified smaller sum, taking $C_\alpha$ large and then $d$ small closes the induction. The first line of (5) follows. For the second, selecting both endpoints of an edge gives $z_i z_j$ times the sum with each endpoint removed from its corresponding size, after deleting both vertices and applying their factors to the remaining neighbours. Compare this with the unmodified smaller sum by the same argument, then use both size ratios. For endpoints on the same side the two factors in the numerator give $m(m-1)$ in place of $m^2$, accounting for the extra $1/m$.

We need cancellation in the error of the first line of (5). For weights of modulus one with both means equal to a real $v\ge\alpha$, the segment from all ones to $z$ has a complex neighbourhood in the sup norm of radius depending only on $\alpha$ where (5) holds with threshold $\alpha/2$. On this segment set

~~~math
       b_i(z)=\partial_{z_i}\ln F-m/Z_U\qquad(i\in U).
~~~

Then $|b_i|\ll_\alpha qd$ and

~~~math
                       \sum_j|\partial_{z_j}b_i|\ll_\alpha qd .
~~~

For the latter, choose complex phases making the directional derivative the sum of absolute values, then apply Cauchy's estimate in that direction. The derivative matrix is symmetric as a complex matrix, so the column sums have the same bound. At all ones the $b_i$ are real. Integrating along the segment, and using $1-\Re z_i=|z_i-1|^2/2$, gives

~~~math
      \ln\frac{|F_{m,m}(z,t)|}{F_{m,m}(\mathbf1,t)}
          =2m\ln v+O_\alpha(md(1-v)).                                \tag{6}
~~~

Indeed the real linear error is bounded by $O_\alpha(qd)\sum_i|z_i-1|^2$ and the same bound holds for the quadratic remainder by the row and column bounds. The leading terms integrate to $2m\ln v$.

## Frequencies with small mean

Hereafter take $t_e=0$ for forbidden edges. For a uniform field character $\chi$, give the left sites weights $\chi(x^i)$ and the right sites their conjugates, rotating the sides oppositely to make each mean equal to $v\ge0$. This leaves the product unchanged for equal sizes. Write

~~~math
      U_G(\chi)=F_{m,m}(z,t)/\binom nm^2,\qquad
      P_G=U_G(1)=\Pr(\mathcal A_G),
~~~

using $1$ for the trivial character. Thus $U_\varnothing(\chi)\ge0$ and

~~~math
       \mathbb E_\chi U_G(\chi)=\Pr(\mathcal E\cap\mathcal A_G),
            \qquad \mathbb E_\chi U_\varnothing(\chi)=C_m .
~~~

For symmetric $G$ all $U_G$ are real by interchanging sides. They are positive at $v\ge\alpha$ when $d$ is sufficiently small, by nonvanishing in (5) throughout the interpolation of the edge weights from one to zero.

Given any fixed $A>0$, by choosing $\alpha$ sufficiently small and then $d$ sufficiently small we have on $v<\alpha$,

~~~math
     |U_\varnothing(\chi)|\le e^{-Am},\qquad
     |U_G(\chi)-U_\varnothing(\chi)|\le q^2|G|e^{-Am}.                \tag{7}
~~~

To see this, insert complex variables $u_L,u_R$ into the weights on the two sides and sum over **all** selections to form a polynomial $\Xi$. On the circles $|u_L|=|u_R|=r=q/\alpha$,

~~~math
         \ln|\Xi|\le 2n\alpha r+O(n(\Delta+1)r^2).
~~~

Here are details. For arbitrary vertex weights of modulus at most $r$, inserting a vertex of weight $w$ into a smaller graph multiplies its sum by $1+w(1+O(\Delta r))$ provided $(\Delta+1)r$ is sufficiently small. Induct on the vertex count with the bound that the insertion multiplier differs from one by at most $2r$. In the smaller graph, rescaling any one weight by an edge factor changes its sum by a factor $1+O(r)$ by comparing two insertions at that vertex. The term selecting the new vertex applies at most $\Delta$ such rescalings, giving the claimed estimate and closing the induction. Taking logs of moduli and summing proves the displayed inequality.

Differentiation of $\Xi$ in one edge weight deletes both endpoints and modifies at most $2\Delta$ neighbour weights, with an outside factor of modulus $r^2$. Hence the same upper bound on log modulus holds for the derivative after division by $r^2$, with an extra $O((\Delta+1)r)$. Extract the coefficient of $u_L^m u_R^m$ by Cauchy's bound and divide by $\binom nm^2\ge q^{-2m}$. The resulting factor $\alpha^{2m}\exp(2m+O(md/\alpha^2)+O(1))$ is at most $e^{-(A+1)m}$ for the stated parameter choices. Integrate the derivatives over all edge changes to get (7), absorbing the fixed factor $\alpha^{-2}$.

## Integrating the comparison

We use the angular moment upper bound in the [proof of (10)](the-price-of-disjointness-from-two-neighbouring-subset-collisions.md#attainment-at-one-size). Its additional rotation costs only a central binomial factor of log size $O(\ln m)$, so for any $2j/M\to y>0$,

~~~math
       \ln\mathbb E_\chi v^{2j}\le -M I(y)+o(M),\qquad
          I(y)=\min(1,y)-y\ln\min(1,y).
~~~

Take $A$ in (7) large compared with $M/m$. Under the probability with density $U_\varnothing/C_m$ the event $v\le1-\rho$ has probability $e^{-\Omega_\rho(m)}$ for each fixed $\rho>0$. Indeed use (7) below $\alpha$. Above it, (6) with the empty graph gives the upper bound $v^{2m}e^{o(m)}$. Reduce the exponent from $2m$ by $hM$ up to rounding, gaining a factor $(1-\rho)^{hM+O(1)}$ on this event. This suffices for small positive $h$ since $I(u)=1$ and $I'(u)=0$. In particular a set with $v=1-o(1)$ has original character mass at least $e^{-M-o(M)}$, by taking $\rho\to0$ slowly and using $U_\varnothing\le1$.

For (1) choose $\delta_u$ sufficiently small that the upper bound in (6) divided by $P_G$ in the normalization of $U_G$ is at most $v^{2m(1-C_\alpha d)}$ with $u(1-C_\alpha d)>1$ bounded away from one. More explicitly use $1-v\le-\ln v$ in (6). Its integral is then at most $e^{-M+o(M)}$ by the moment bound. The contribution from (7) is negligible even after division by $P_G$, since (5) integrated at the trivial character gives

~~~math
                   \ln P_G=-q^2 |G|(1+O_\alpha(d+1/m)) .                 \tag{8}
~~~

For symmetric graphs, (6) and positivity on $v\ge\alpha$ give the reverse bound by integrating over the indicated set with $v=1-o(1)$. Divide by $C_m$ to obtain (1).

For (2) write $L=nq^2\Delta=o(m)$. At $v\ge\alpha$ integrate the edge derivatives in (5) to obtain

~~~math
       \frac{U_G}{U_\varnothing}
           =\exp\left(-q^2v^{-2}\sum_{ij\in G} z_i z_j
                                  +O_\alpha(L(d+1/m))\right),
~~~

using the respective vertex weights at both endpoints. On $v\ge1-\rho$ the exponent differs from $-q^2|G|$ by $O_\alpha(L(d+1/m+\sqrt\rho))$, since $\sum_i|1-z_i|\ll n\sqrt\rho$ across the two sides. On $\alpha\le v<1-\rho$ the ratio differs from $e^{-q^2|G|}$ by $O_\alpha(L)e^{O_\alpha(L)}$. Its integral against $U_\varnothing/C_m$ on this exceptional set is therefore within $o(Le^{-2L})$ of the integral of $e^{-q^2|G|}$ there. Below $\alpha$ the same error estimate follows by (7), comparing $U_G$ directly with $e^{-q^2|G|}U_\varnothing$ before integration.

Thus on the good set the ratio lies between $\exp(-q^2|G|\pm O_\alpha(L(d+1/m+\sqrt\rho)))$ for symmetric graphs, and satisfies the upper bound in modulus in general. The exceptional estimates preserve those bounds up to $o(L)$ in the log, even when $L$ tends to zero. Send $\rho$ down to zero. This proves (2), whose unconditional version follows from (8).

## A finite test with a forbidden interval

At each prime take $b$ to be the least number of bits needed to distinguish the ordinary binary sums and $m=\lceil b/2\rceil$. Put $h=\lfloor\sqrt{n/m}\rfloor$. Write $N$ for the number of ordered pairs of $m$-sets with equal sum and $N_h$ for those with every opposite pair more than $h$ positions apart.

Uniform exponential growth is equivalent to the following assertion. For some fixed $\delta>0$, for every sufficiently large eligible input with $m<\delta n$,

~~~math
                 N_h\le N \exp(-3hm^2/n).
~~~

Indeed under failure take the [long prime reductions](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#the-value-at-one-half), on which $m\to\infty$, $m/n\to0$, $2m/M\to1/\ln2$ and $C_m=e^{-M+o(M)}$. Formula (3) gives the larger ratio $\exp(-(2+o(1))hm^2/n)$. Conversely uniform growth excludes the indicated sparse range for small enough $\delta$. The same criterion works with forbidden distances $0,v,\ldots,hv$ for any prescribed positive integer stride $v$ with $hv=o(n)$ along sparse inputs. Proving the additional loss in the displayed inequality remains open.

## Spacing all selected positions

We now forbid close neighbours of the **same** sign as well and count each successful set only once. Write $k=2m$ with $k/M\to u>1$ under the hypotheses of (1). Take any vertex-transitive simple graph $\Gamma$ on the $n$ positions. Let $\mathcal I_k$ consist of its independent $k$-sets. A set $V$ is successful if it admits a balanced zero signing, and $T(V)$ counts these signings.

**Theorem.** For some $\varepsilon_u>0$, if $\Gamma$ has maximum degree at most $\varepsilon_u n/k$ then

~~~math
       \boxed{\displaystyle
          \frac1M\ln\frac{\#\{V\in\mathcal I_k:T(V)>0\}}{|\mathcal I_k|}
                       \longrightarrow -(1-u\ln2)_+ .}              \tag{9}
~~~

This includes the exact transition $u=1/\ln2$. In particular take the cycle of exponents with every distance from $1$ to $h=\lfloor\eta n/k\rfloor$ forbidden, for sufficiently small fixed $\eta>0$. The graph is invariant under cyclic shifts of the positions. The conclusion counts sets with gaps greater than $h$ **including** the gap across the ends. The arithmetic labels still use the original powers. The same result holds with forbidden differences $\pm v,\ldots,\pm hv$ on the cycle for any prescribed stride $v$, discarding loops.

It holds also for ordinary gaps on the line. Indeed the count of all such $k$-sets is $\binom{n-h(k-1)}k$ by subtracting $h$ from each successive gap, and at least $\binom{n-hk}k$ satisfy the cyclic restriction. The logs differ by $O_\eta(1)$. For the upper bound we will use the first moment, which requires no transitivity.

### First moment and the loss on weighted sets

Make a graph $G$ on the two copies by including all diagonal edges and all four lifts of each edge of $\Gamma$. Its degree is at most $1+2\deg_{\max}(\Gamma)$. Conditional on $\mathcal A_G$, the union of $A,B$ is uniform on $\mathcal I_k$ and their ordered split is uniform there. Therefore (1) gives

~~~math
              \ln\mathbb E_{\mathcal I_k}T=k\ln2-M+o(M).             \tag{10}
~~~

To use the entropy bound on a fractional moment we need a weighted count. For $k/2\le b\le k$ put

~~~math
            L_b(w)=\sum_{V\in\mathcal I_b}\prod_{i\in V}w_i .
~~~

For fixed $0<t<1/10$ and disjoint sets of sites $J_0,J_1$ assign weight $0$ on $J_0$, $2^{-t}$ on $J_1$ and $1$ elsewhere. Fix $0<\zeta<1$ with $(1-\zeta)u>1$. For sufficiently small $\varepsilon_u$,

~~~math
       \ln\frac{L_b(w)}{L_b(\mathbf1)}
          \le-\frac bn\left((1-\zeta)|J_0|
                     +(t\ln2-O(t^2))|J_1|\right).                   \tag{11}
~~~

The error constant is independent of $t$. The same estimate holds with $+O(\alpha b)$ added if each weight is increased by at most $\alpha$ while staying at most one, for sufficiently small $\alpha>0$.

For the first step decrease all weights on $J_0\cup J_1$ to $2^{-t}$, or to $2^{-t}+\alpha$ if using the error version, taking $\alpha<1-2^{-t}$. Each partial derivative of $\ln L_b$ at all ones is $b/n$ by transitivity and homogeneity. Throughout this step the derivative stays within $O(tb/n)$ of that value. Indeed the one-side size-ratio induction in (5), with $m$ there replaced by $b$, gives nonvanishing and $\partial_i\ln L_b=O(b/n)$ throughout the complex polydisk of radius $1/2$ about all ones. Apply the Cauchy estimate along the segment direction of sup norm one. This step costs at least $(b/n)(t\ln2-O(t^2)-O(\alpha))$ per site.

For the second step decrease the weights of $J_0$ further to zero, or to $\alpha$. At all weights in $[0,1]$ with total $W\ge n/2$ the derivative at each site is at least $(1-O(\varepsilon_u+ k/n))b/n$. In fact, writing $\Delta_0$ for the degree bound,

~~~math
    (W-(b-1)(1+\Delta_0))L_{b-1}(w)\le bL_b(w)\le W L_{b-1}(w)
~~~

by adding a vertex. Under the weighted $(b-1)$-set law a given site is occupied with probability at most $O(b/n)$, by the same lower bound at $b-1$ and the numerator bound $L_{b-2}$. The derivative is $L_{b-1}/L_b$ times the probability of avoiding the closed neighbourhood of that site. Use a union bound. Integrating and combining the two steps gives (11) when the final total is at least $n/2$. For $J_0$ use this uniform lower bound on the first derivatives throughout both steps.

If the final total is smaller, then $b!L_b(w)\le W^b$, while greedy extension gives $b!L_b(\mathbf1)\ge n^b e^{-O((\varepsilon_u+k/n)b)}$. Since $\ln x\le -(1-x)-(\ln2-1/2)$ for $0<x\le1/2$, the stronger loss $(b/n)\sum_i(1-w_i)$ holds if $\varepsilon_u$ is sufficiently small. This implies (11) with the stated errors.

### The restricted fractional moment

For sufficiently small fixed $t>0$ we claim

~~~math
     \limsup\frac1M\ln\mathbb E_{\mathcal I_k} T^{1+t}
       \le (1+t)(u\ln2-1)
                   +\max(0,t(1-u\ln2))+O_u(t^2).                    \tag{12}
~~~

Use the [one-layer argument for the fractional moment](the-energy-polynomial-between-a-sparse-entropy-and-an-ordinary-collision.md#the-fractional-moment-on-one-layer) with the following changes. Tilt the independent $k$-sets by $T^{1+t}$, order uniformly, and take two independent uniform successful signings given the set. Write $W_1,W_2$ for the ordered positions with respectively one and both signs. The entropy identity is

~~~math
       (1-t)\mathsf H(W_1)+t\mathsf H(W_2)
             =\ln\left(k!\sum_{V\in\mathcal I_k}T(V)^{1+t}\right).
~~~

Its right side is at least $k\ln n-O_u(M)$ by (10), $T^{1+t}\ge T$ and the greedy bound. Thus the exchangeable block argument applies with unchanged entropy deficit hypothesis. Reveal a short prefix $P$ of the full ordered word, followed by a short block and a remaining suffix of length $b$. The total length $k-b$ of prefix and block may be taken arbitrarily small relative to $M$. As in the cited argument, the conditional law of the next full letter given $P$ specifies two possible directions at each site according as the signs agree or disagree. Call a direction active if its mass there including both orientations is at least $\alpha/n$. Let $J_i$ consist of the sites with exactly $i$ active directions for $i=0,1,2$.

The block and suffix in each projection share the block sum given $P$. The cited probe argument bounds the weighted sum of these conditional mutual informations below by

~~~math
          \sigma\mathbb E\big[|J_1|+(1+t)|J_2|\big]-\xi M
~~~

for arbitrarily small $\xi>0$. It uses only exchangeability, one-letter masses, prescribed totals and the entropy deficit. In particular all allowed suffixes may be subject to the graph restrictions. For fixed $t$ choose $\alpha$ small first, then the error tolerances and block parameters as there, extracting further subsequences as necessary.

Upper bound the prefix and block entropies together by $(k-b)\ln(4n)$. For the suffix retain its joint position entropy instead of applying subadditivity to the positions. In the weighted entropy the two projections have the same position word. At each slot expose whether the full letter uses an inactive direction. Its probability given $P$ is at most $2\alpha$ by exchangeability. On the active letters at site $i$ the weighted sign entropy is at most $\ln(2R_i)$, with $R_i=1$ on $J_1$ and $R_i=2^t$ on $J_2$. Put $R_i=0$ on $J_0$. On the exceptional letters use $\ln4$. Therefore given the suffix positions, the two sign entropies weighted as above cost at most the expected sum of $\ln(2(R_i+\alpha))$ over their slots plus $O(b\alpha\ln(1/\alpha))$, averaged over all information. This follows from the binary entropy of the exception indicators and the cost $O(\ln(1/\alpha))$ per exceptional slot.

By the entropy bound against weights, the combined position and sign cost on the suffix given $P$ is at most

~~~math
           b\ln(2^{1+t})+\mathbb E\ln\left(b! L_b(w)\right)
                    +O(b\alpha\ln(1/\alpha)),
       \qquad w_i=\min(1,(R_i+\alpha)/2^t).
~~~

Clipping at one here costs only $O(b\alpha)$. In the count we relax all exclusions between the suffix and earlier positions. The factor $n^{k-b} b!L_b(\mathbf1)$ is at most $k!L_k(\mathbf1)e^{O(k-b)}$ by greedy extension. Subtract the common information and apply (11). After removing $\ln(k!L_k(\mathbf1))$ we get an upper bound of

~~~math
 \begin{aligned}
      &(1+t)(k\ln2-M)
      \\ &+\frac{\mathbb E|J_0|}{n}\big((1+t)M-(1-\zeta)b\big)
       +\frac{\mathbb E|J_1|}{n}\big(tM-b(t\ln2-O(t^2))\big)
      \\ &+O(k-b+b\alpha\ln(1/\alpha)+\xi M).
 \end{aligned}
~~~

Use $b/k$ arbitrarily close to one and send the errors to zero at fixed sufficiently small $t$. The $J_0$ term is nonpositive by $(1-\zeta)u>1$, and the other term gives (12). Only sufficiently small positive $t$ depending on $u$ are needed.

Finally Hölder gives

~~~math
   \Pr_{\mathcal I_k}(T>0)\ge
           \left(\frac{(\mathbb E_{\mathcal I_k}T)^{1+t}}
                            {\mathbb E_{\mathcal I_k}T^{1+t}}\right)^{1/t}.
~~~

Apply (10) and (12), then let $t\downarrow0$. The upper bound follows from (10) and $T\ge1$ on successful sets. This proves (9).

For example, under failure take $k=2\lceil b_0/2\rceil$ where $b_0$ is the least number of bits sufficient to distinguish the ordinary sums. On the long reductions $k/M\to1/\ln2$. For every sufficiently small fixed $\eta>0$, even after requiring all gaps to exceed $\lfloor\eta n/k\rfloor$, a fraction $e^{-o(k)}$ of the remaining $k$-sets are successful. The proof requires a small constant in the exclusion degree. It gives no estimate up to the maximal possible spacing.
