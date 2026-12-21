# A pressure lower bound for the cost of a shifted difference

## One scale for the gain

Use the [mean distance set and its graph](the-abel-average-as-the-largest-eigenvalue-of-an-induced-cayley-graph.md#the-finite-graph) at an $n$-bit prime $p$ and a multiplier $x$ of order at least $n$. Write $s=1/4$, $y_i(u)=ux^i/p$ in turns, and $`\phi(y)=1-4\|y\|`$ with distance to the nearest integer. Thus

~~~math
 \begin{aligned}
 \mathcal C &= \left\{u:\sum_{i\lt n}\phi(y_i(u))\ge sn\right\},
 & C&=|\mathcal C|,\qquad B=\ln(p/C),
 \\ K_{uv}&={\bf1}_{\mathcal C}(u-v)\quad (u,v\in\mathcal C),
 & \lambda&=\lambda_{\max}(K),
 \\ F(h)&=\ln\frac{C}{\#\{u\in\mathcal C:(1-x^h)u\in\mathcal C\}},
 & t&=\lceil n^{2/3}\rceil .
 \end{aligned}
~~~

Let $\mathcal E(D)$ count ordered quadruples in $D$ satisfying $u_1+u_2=u_3+u_4$. For the [prefix counts](a-short-prefix-and-the-mean-distance-in-a-prime-cycle.md#reading-the-degree-from-a-second-precision) put

~~~math
 V_j=\#\{u:2^{jt}\|y_i(u)\|\le1\ (0\le i<\lceil sn\rceil)\},
 \qquad A=\ln(p/V_1).
~~~

Work along any sequence with $n\to\infty$ and $A/n\to0$. Take the lifted unit $\theta$ from the prefix result with degree $d$ and log Mahler measure $H$. Write $P_\phi$ for the pressure of $\phi$ on the character torus of $\mathbb Z[\theta]$, and $I=\sup_{z\ge0}(sz-P_\phi(z))$. Then, with absolute comparison constants,

~~~math
 \boxed{\displaystyle
  \ln\frac{C^3}{\mathcal E(\mathcal C)}
   \asymp \ln\frac C\lambda
   \asymp F(t)
   \asymp n(sH-I)
   \asymp nP_\phi(H).
 }                                                                    \tag{1}
~~~

The [Abel and ordinary averages](the-cost-of-each-shifted-difference-and-its-abel-average.md#the-abelian-and-tauberian-comparison) can replace $F(t)$. More generally, uniformly for $n^{1/3}(\ln(2n))^8\le h\le n$,

~~~math
             \boxed{\displaystyle F(h)\asymp nP_\phi(H)+hH .}        \tag{2}
~~~

In particular the comparisons detect the full pressure even if it is much larger than $H^2$. A bound of order $B$ from below for the first three costs in (1) would still require a fixed proportional gain. The comparisons leave that question open.

Use the [scale estimates with just one prefix](the-abel-average-as-the-largest-eigenvalue-of-an-induced-cayley-graph.md#the-array-and-the-error-scale), including

~~~math
   L=d\ln(2n)=o(nH^2),\qquad H\gg(\ln(2n))^{-3},
   \qquad B=nI+O(L),\qquad z\sim H,\quad P_\phi(z)=o(H),
~~~

where $z$ maximizes the expression for $I$. Set $J=n(sH-I)$. We have $J\gg nH^2$ by [the one-site bound (4)](a-short-prefix-and-the-mean-distance-in-a-prime-cycle.md#the-observable-for-the-second-count), and $J\le nP_\phi(H)$ by testing at $H$. For $z\le H$ the Lipschitz bound gives $P_\phi(H)\le P_\phi(z)+H-z\le J/(sn)$. For $z\ge H$ use monotonicity and $P_\phi(z)\ge z-H$ to get $P_\phi(H)\le J/((1-s)n)$.

## Extracting a set and estimating its phases

Write $R=\ln(C^3/\mathcal E(\mathcal C))$ and $D_0=1+R+L$. We will prove $J\ll D_0$. By [Balog–Szemerédi–Gowers](https://arxiv.org/abs/2308.10245) and [Plünnecke–Ruzsa](https://arxiv.org/abs/1101.3507) there is a nonempty $D\subseteq\mathcal C$ with

~~~math
      \ln(p/|D|)\le nI+O(D_0),\qquad
      \ln(|D+D|/|D|)\ll D_0.
~~~

Take $Y$ uniform on $D$ and write $\mathsf I(Y;Z)$ for its mutual information with any finite observation $Z$, in nats. Use $e(y)=e^{2\pi\mathrm i y}$ and the expansion

~~~math
       \phi(y)=\sum_{\ell\ {\rm odd},\ \ell\ge1}c_\ell\Re e(\ell y),
          \qquad c_\ell=\frac8{\pi^2\ell^2},\quad \sum_\ell c_\ell=1 .
~~~

All harmonics below are positive odd integers. Site indices run from zero through $n-1$. For $k$ nonzero modulo $p$ put

~~~math
       b_{i,\ell}(k,Z)=
         \mathbb E\left|\mathbb E(e(k\ell y_i(Y))\mid Z)\right| .
~~~

Then

~~~math
     z\sum_{i,\ell} c_\ell b_{i,\ell}(k,Z)
             \le snz+O(D_0)+\mathsf I(Y;Z).                          \tag{3}
~~~

Indeed at each observation rotate the harmonics **individually** to align their conditional means. The log integral at $z$ under the uniform prime law is at most the unrotated one by Fourier positivity. This follows by truncation, expansion in characters and taking absolute values, followed by absolute convergence. Dilation by $k$ preserves the uniform law. The unrotated log integral is at most $nP_\phi(z)+O(1)$ by [grid rounding](a-single-prime-error-for-band-persistence-and-the-return-index.md#coupling-with-a-bounded-total-error) and superadditivity on the torus. Apply the entropy inequality to each conditional law and average. The cost in relative entropy is $\ln(p/|D|)+\mathsf I(Y;Z)$, proving (3).

Write $a_{i,\ell}=\mathbb E e(\ell y_i(Y))$. Observe a sufficiently large fixed number of sums $Y+Y_j$ with independent uniform noises on $D$, independent also of $Y$. The information cost is at most the number of sums times $\ln(|D+D|/|D|)$. By the [posterior mean estimate (2)](a-finite-energy-inequality-for-weighted-character-sums.md#from-energy-to-a-set-of-characters),

~~~math
    b_{i,\ell}(1,Z)\ge
       |a_{i,\ell}|+c\min(|a_{i,\ell}|,1-|a_{i,\ell}|)
~~~

for an absolute $c>0$. Subtract the bound $\sum_{i,\ell}c_\ell\Re a_{i,\ell}\ge sn$ from (3) after dividing by $z$. With $\delta(a)=\min(|a|,1-|a|)+|a|-\Re a$, this gives

~~~math
                \sum_{i,\ell}c_\ell\delta(a_{i,\ell})\ll D_0/H.       \tag{4}
~~~

Set $`S=\{i:|a_{i,1}|\ge1/2\}`$ and $`v_i=\mathbb E\|y_i(Y)\|`$. By [halving the odd harmonics](a-common-set-of-positions-for-additive-quadruples-in-the-mean-distance-count.md#halving-the-odd-harmonics),

~~~math
                 \sum_{i\in S}v_i+\sum_{i\notin S}|a_{i,1}|
                                 \ll D_0/H .                         \tag{5}
~~~

In that argument (9) is pointwise on $S$, with no size requirement on $S$. The second sum follows directly from (4).

## Recovering the number of positions

It is essential to recover at least $sn-O(D_0/H)$ positions without a separate error from the cosine pressure. For positive odd $k$ not divisible by $p$, observe $Z=kY+Y'$ with $Y'$ an independent copy of $Y$. Then

~~~math
           \mathsf I(Y;Z)\ll D_0\ln(2k),\qquad
           b_{i,\ell}(k,Z)\ge\max(|a_{i,k\ell}|,|a_{i,\ell}|).
~~~

For the first bound observe the entire binary construction of $k$, starting at $j=1$ and passing from $j$ to $2j+\epsilon$ with $\epsilon=0$ or $1$. Use independent copies of the noise for every $jY+Y_j$. The first observation lies in $D+D$. Subtracting twice the preceding observation from each later one in reverse order gives a value in $D-2D$ or $D+D-2D$, with $2D$ here the sumset. These sets have size at most $|D|\exp(O(D_0))$ by Plünnecke–Ruzsa. The transformation is invertible, while the conditional entropy of the original list given $Y$ is $\ln |D|$ per entry. The second bound follows by ignoring the observation or using $e(\ell y_i(Z))$ as a predictor.

Apply (3) and subtract $\sum_{i,\ell} c_\ell |a_{i,\ell}|\ge sn$. All the differences are nonnegative, so retaining $\ell=1$ gives

~~~math
              \sum_i (|a_{i,k}|-|a_{i,1}|)_+
                         \ll D_0\ln(2k)/H .
~~~

Multiply by $c_k$ and sum over $k$. The log moment of the weights is finite. Multiples of $p$ have total weight $p^{-2}$ and contribute at most $n/p^2$. Therefore by (5),

~~~math
       sn\le\sum_{i,k} c_k |a_{i,k}|
                    \le\sum_i|a_{i,1}|+O(D_0/H)
                    \le |S|+O(D_0/H).                               \tag{6}
~~~

## Variable tilts by sorting

Let $P_{\cos}(u)$ be the pressure with observable $\cos(2\pi y)$. If $X$ is Haar on the character torus and $t_i\ge0$ are arbitrary, then

~~~math
      \ln\mathbb E_X\exp\left(\sum_{i\lt n}t_i\Re e(X(\theta^i))\right)
                               \le\sum_{i\lt n}P_{\cos}(t_i).            \tag{7}
~~~

To see this, write $L_n(\mathbf t)$ for the left side, with $\mathbf t=(t_i)_{i<n}$. The [nonnegative covariance inequality](a-joint-mean-distance-test-at-a-shifted-difference.md#the-loss-from-averaging-translates) gives nonnegative mixed second derivatives. Integrating them gives $L_n(u)+L_n(v)\le L_n(u\wedge v)+L_n(u\vee v)$ for nonnegative vectors, with coordinatewise minimum and maximum.

Repeat the row $\mathbf t$ a total of $q$ times. Its log integral is at least $qL_n(\mathbf t)$ by retaining products of the constant coefficients of the blocks. Use $n$ such rows, shifted cyclically through one period. For each shift the log integral changes by at most $2n\max_i t_i$ by stationarity and deleting the unmatched ends. Sort the $n$ rows at each coordinate by a common sequence of pairwise comparisons, replacing each compared pair of rows by its minimum and maximum. The sum of log integrals cannot decrease. In the sorted array every row is constant and its log integral is at most $qn$ times its pressure by superadditivity at constant tilt. Divide by $qn$ and let $q$ tend to infinity to prove (7).

For $u\ge H$ and $H$ sufficiently small,

~~~math
              u-P_{\cos}(u)\ge H-C_1 H e^{-\gamma u/H}.                  \tag{8}
~~~

Here $\gamma>0$ is absolute. Indeed $`1-\cos(2\pi y)\ge8\|y\|^2`$. For the power basis columns all log volume increments are at least $H$, counting a rank increase as infinite. The [one-column Gaussian bound (1) and its truncation error (3)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs) give a cost per site at least $\Phi_{8u}(H)$. The loss from $H$ is at most a constant times $\min(8u,1)e^{-v/4}/\sqrt v$ for $v=8u/(e^{2H}-1)\asymp u/H$, which implies (8).

## Passing from mean distances to squared errors

Observe five sums $Z_j=Y+Y_j$ with independent copies as above, and write $Z$ for the list. For each $i\in S$ there is a prediction $\widehat y_i$ depending only on $Z$ with

~~~math
                   \mathbb E\|y_i(Y)-\widehat y_i\|^2\ll v_i^2.      \tag{9}
~~~

Indeed use the five observed phases and choose one minimizing the radius of a ball about it containing three observations, counting multiplicity and breaking ties by index. If the third smallest noise distance is $r$, three readings are within $r$ of the true phase. The minimizing radius is at most $2r$ and the two triples intersect. Thus the error is at most $3r$. For $u>0$ we have $\Pr(r>u)\le 10(v_i/u)^3$ by independence and Markov. Integrating the smaller of this bound and one gives (9), including the immediate case $v_i=0$.

Take $t_i=0$ off $S$ and on $S$ use

~~~math
           w_i=\max(v_i,1/n),\qquad t_i=C_2 H\ln(e/w_i)
~~~

with a sufficiently large absolute $C_2$. By (8), $t_i-P_{\cos}(t_i)\ge H-O(Hw_i)$ on $S$. Apply the conditional entropy inequality against the uniform prime law, now at the sum of $t_i\cos(2\pi(y_i(Y)-\widehat y_i))$. The rotated log integral is at most the unrotated one and this is at most the right side of (7) plus $O(1)$ by grid rounding. Indeed the uniform phase error is $O(d n^{-5})$ and $\max t_i=O(H\ln(2n))$. Since $`1-\cos(2\pi y)\le2\pi^2\|y\|^2`$, (9) gives

~~~math
 \begin{aligned}
 nI+O(D_0)
    &\ge\ln(p/|D|)+\mathsf I(Y;Z)
    \\ &\ge\sum_{i\in S}\big(t_i-P_{\cos}(t_i)-O(t_i v_i^2)\big)-O(1)
    \\ &\ge H|S|-O\left(1+H\sum_{i\in S}w_i\right)
     \ge snH-O(D_0).
 \end{aligned}                                                       \tag{10}
~~~

Here $w^2\ln(e/w)\ll w$ on $(0,1]$, and the last step uses (5)–(6). Choosing the tilt separately at every position avoids a logarithmic loss when the errors vary. This proves $J\ll D_0$. Since $1+L=o(nH^2)$ and $J\gg nH^2$, we obtain $R\gg J$.

## Returning to the graph and the shifts

Let $T$ be the sum of all entries of $K$. Then $`\lambda^2\le\mathop{\mathrm{tr}}(K^2)=T`$ and $T^2\le C\mathcal E(\mathcal C)$ by Cauchy–Schwarz on the difference counts. Consequently

~~~math
             J\ll R\le4\ln(C/\lambda).
~~~

By the [eigenvalue comparison (2)](the-abel-average-as-the-largest-eigenvalue-of-an-induced-cayley-graph.md#the-finite-graph) the graph cost equals $F(t)+o(nH^2)$. The [shift estimate and Abel comparison](the-cost-of-each-shifted-difference-and-its-abel-average.md#the-abelian-and-tauberian-comparison) bound $F(t)$ by $J+o(nH^2)$ from above. This proves (1).

Finally take $n^{1/3}(\ln(2n))^8\le h\le n$. In the [long shift bounds (8)](the-cost-of-each-shifted-difference-and-its-abel-average.md#the-extra-cost-of-long-shifts), $sh/2\le T_h\le 2sh$ and $(n/h+1)L+H\sqrt n=o(nH^2)$ uniformly. Hence

~~~math
     F(h)\le J+2shH+o(nH^2),\qquad
     F(h)\ge (s/2-o(1))hH-o(nH^2).
~~~

The [rectangle comparison (9)](the-cost-of-each-shifted-difference-and-its-abel-average.md#cutting-two-rectangles-into-the-same-pieces) gives $|F(h)-F(t)|\le C_3 hH+o(nH^2)$ since $tH=o(nH^2)$ and $L/H^2\ll n^{1/3}(\ln(2n))^7$. For $hH\le c_4 J$ with $c_4>0$ sufficiently small, this and (1) give $F(h)\gg J$. Otherwise the lower bound in the last display gives $F(h)\gg hH\gg J$. This proves (2).
