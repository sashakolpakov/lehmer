# The cost of two residue classes at composite strides

## A pair detects a fraction of the order index

Let $\alpha$ be an algebraic unit such that $\beta=\alpha^Q$ has the same degree, for any integer $Q\ge 2$. Write

~~~math
          L=\mathbb Z[\beta],\qquad O=\mathbb Z[\alpha],\qquad
          I=\ln[O:L],\qquad J_j=\ln[L+\alpha^j L:L].
~~~

The indices refer to additive lattices. Multiplication by $\beta$ preserves $L$, so $`J_j`$ is periodic modulo $Q$. Then

~~~math
           \boxed{\displaystyle
              \frac1Q\sum_{j=0}^{Q-1}J_j\ge \frac{27}{512}\,I.}       \tag{1}
~~~

At primes not dividing $Q$ the coefficient can be replaced by $1/4$. This extends the [prime stride bound (1)](the-average-cost-of-two-rows-in-a-powered-order.md#how-much-index-is-visible-in-a-pair), which has a better absolute constant for prime strides. There is no restriction on the prime divisors or multiplicities in $Q$.

The finite consequence below bounds the mean last exponent at which an ordinary pair of binary sumsets grows by at most a factor $`|B|^{1/2}`$. We use the [full index term (3)](the-volume-of-several-rows-and-their-order-indices.md#a-contribution-from-every-invariant-factor). No bound on the exponent of the additive group $O/L$ is needed.

### A possible root of unity in the power relation

More generally take a unit $\beta$ generating a number field $F$ of degree $d$ and a unit $\gamma\in F$. Suppose for coprime integers $t\ge1,c$ that

~~~math
                 \tau=\gamma^t\beta^{-c}
~~~

is a root of unity of order $w$. Use $L=\mathbb Z[\beta]$, $O=L[\gamma]$, $I=\ln[O:L]$, $`J_j=\ln[L+\gamma^j L:L]`$. Put

~~~math
      Q=tw,\qquad
      \Delta=\frac{d}{2\varphi(w)}\ln|\mathop{\mathrm{disc}}\Phi_w|
                          \le \tfrac d2\ln w,\qquad
      A(I,\Delta)=
      \begin{cases}
        (1-\Delta/I)_+^4,&I>0,
        \\ 0,&I=0 .
      \end{cases}
~~~

Here $`\Phi_w`$ is cyclotomic. The discriminant bound follows by Hadamard on its Vandermonde matrix. We have $\Delta=0$ for $\tau=\pm1$. Again $`J_j`$ is periodic modulo $Q$ since $\gamma^Q=\beta^{cw}$. We will show

~~~math
       \boxed{\displaystyle
       \frac1Q\sum_{j=0}^{Q-1}J_j
              \ge\frac{27}{512}I A(I,\Delta).}                      \tag{2}
~~~

This implies (1) with $\gamma=\alpha$, $t=Q$, $c=1$. More generally if $\beta=\theta^k$, $\gamma=\theta^a$ with $\theta\in F$ a unit, the index in (2) is that of $\mathbb Z[\theta^k]$ in $\mathbb Z[\theta^{\gcd(k,a)}]$ and we can take $\tau=1$.

## An inequality for ideals

Fix a rational prime $\ell$. Complete $O,L$ at $\ell$, keeping their names, and work with lengths given by logs of cardinalities to base $\ell$. Write $`i,j_s`$ for the local lengths corresponding to $`I,J_s`$. For each ideal $D$ of finite index in $O$ put

~~~math
             a=\mathop{\mathrm{length}}(O/D),\qquad
             b=\mathop{\mathrm{length}}((L+D)/D).
~~~

It suffices to prove, for $`0<\theta\le 27/128`$,

~~~math
 \begin{aligned}
            b&\ge\theta a-\kappa i-\theta\delta_\ell,
            \\ \kappa&=2^{1/3}\theta^{4/3},\qquad
            \delta_\ell=\frac d{2\varphi(w)}
                             v_\ell(\mathop{\mathrm{disc}}\Phi_w).
 \end{aligned}                                                        \tag{3}
~~~

Indeed take a common ideal $\ell^N O\subset L$ and write bars for images in $O/\ell^N O$. Maximize over additive subgroups $W$ the expression

~~~math
       \frac1Q\sum_{s=0}^{Q-1}
          \mathop{\mathrm{length}}(W\cap\gamma^s\bar L)
                            -\theta\mathop{\mathrm{length}}(W).
~~~

It is supermodular under sums and intersections by the [subgroup argument](the-average-cost-of-two-rows-in-a-powered-order.md#from-the-average-to-one-ideal). Thus the sum of all maximizers is again a maximizer. It is invariant under $\gamma$ by periodicity and under $\beta$ since $\beta L=L$. It therefore lifts to an ideal $D$ of $O$. If $`l=\mathop{\mathrm{length}}(\bar L)`$ the value there is $l-\theta(l+i)+\theta a-b$, since every intersection has length $l-b$. Comparing with $W=\bar L$ gives

~~~math
              \frac1Q\sum_s j_s\ge(\theta-\kappa)i-\theta\delta_\ell .
~~~

Sum with weights $\ln\ell$. When $I>\Delta$ take $\theta=(27/128)(1-\Delta/I)^3$ to obtain (2). If $I\le\Delta$, use nonnegativity.

### Separating the values of the root of unity

Take integers $u,v$ such that $uc+vt=1$ and put $\lambda=\gamma^u\beta^v$. Then

~~~math
              \beta=\tau^{-u}\lambda^t,\qquad
              \gamma=\tau^v\lambda^c,\qquad
              O=\mathbb Z_\ell[\lambda,\tau].
~~~

Inverses of units belong to the orders they generate. Extend scalars to the integer ring of a finite splitting field over $`\mathbb Q_\ell`$. Use its additive valuation $\nu$ with $\nu(\ell)=1$ and divide lengths by the ramification index, which preserves all preceding lengths by diagonalization. Index the $d$ embeddings by $j$ and group them first by the value of $`\tau_j`$. Write $`O_U,D_U,L_U`$ for projections onto a set $U$ of embeddings.

Within any group $U$ of equal $`\tau_j`$, the order $`O_U`$ is generated by $\lambda$, and the $`\lambda_j`$ there are distinct since the $`\beta_j`$ are distinct. Put

~~~math
           u_{jk}=\nu(\lambda_j-\lambda_k),\qquad
           w_{jk}=\nu(\beta_j-\beta_k)
~~~

using $`u_{jk}`$ only within one such group. Let $`e_0`$ be the length of $`(\bigoplus_U O_U)/O`$. Both $`e_0`$ and the analogous length for $D$ are at most $`\delta_\ell`$. To see this, order the groups, and lift a basis of each projection into the original lattice. Multiply its lifts by the product of $`\tau-\tau_{U'}`$ over all earlier groups $U'$, using stability of each lattice under $\tau$. The resulting vectors vanish in the earlier projections. Their determinant relative to the direct sum has valuation

~~~math
       \frac d{\varphi(w)}
              \sum_{\{U,U'\}}\nu(\tau_U-\tau_{U'})=\delta_\ell,
~~~

since each primitive $w$-th root occurs $d/\varphi(w)$ times. In particular, setting $`a_U=\mathop{\mathrm{length}}(O_U/D_U)`$ gives

~~~math
             a\le\sum_U a_U+\delta_\ell-e_0 .
~~~

Vandermonde on $\beta$ globally and on $\lambda$ in the separate groups gives

~~~math
          i+e_0=\sum_{j\lt k}w_{jk}
                      -\sum_U\sum_{j\lt k\text{ in }U}u_{jk}.           \tag{4}
~~~

### Clusters within each group

Write $`e=v_\ell(t)`$. If $e=0$, split each $U$ into clusters according to the residue of $`\lambda_j`$. Then $`w_{jk}=u_{jk}`$ inside each cluster and $`u_{jk}=0`$ between clusters in the same group. If $e>0$, cluster by the equivalence $`u_{jk}>1/(\ell-1)`$, taking $`u_{jj}=\infty`$. Inside each cluster $`w_{jk}=u_{jk}+e`$. Between clusters of the same group $`w_{jk}\ge\ell u_{jk}`$. These follow by first raising to the part of $t$ prime to $\ell$ and then applying the $\ell$-th power map $e$ times. At positive valuation $x$ of a difference of two units, the latter gives valuation at least $\min(1+x,\ell x)$, with equality when $x>1/(\ell-1)$.

Denote clusters by $C$ and put $`a_C=\mathop{\mathrm{length}}(O_C/D_C)`$, $`b_C=\mathop{\mathrm{length}}((L_C+D_C)/D_C)`$. The [projection inequalities (4)](the-average-cost-of-two-rows-in-a-powered-order.md#projecting-to-clusters-of-conjugates) give

~~~math
 \begin{aligned}
         \sum_C a_C&\ge a-\delta_\ell+e_0,
         \\ b&\ge\sum_{C\in\mathcal T} b_C-
             \sum_{\{C,C'\}\subset\mathcal T}
                        \sum_{j\in C,\ k\in C'}w_{jk}
                      \qquad\text{for every collection }\mathcal T .
 \end{aligned}                                                        \tag{5}
~~~

For the first inequality apply the projection argument inside each $U$ using the generator $\lambda$. Splitting the ideal costs at most the cross terms of its Vandermonde, exactly the loss for $`O_U`$. For the second inequality use the generator $\beta$ across all selected clusters. The projection of $L$ has index in their product given by the cross terms displayed, also bounding the loss after quotienting by the projected ideals.

By (4), writing $`i_{\rm in}=e\sum_C\binom{|C|}{2}`$, the sum of the cross terms in (5) over **all** pairs of clusters is at most $`2(i+e_0-i_{\rm in})`$. Indeed within one group and across clusters, $`w_{jk}\le 2(w_{jk}-u_{jk})`$. Across different groups all of $`w_{jk}`$ occurs in (4).

We claim that for every $`0\le v_0\le1`$,

~~~math
                b_C\ge v_0 a_C-v_0^2 e\binom{|C|}{2}.                \tag{6}
~~~

When $e=0$ we have $`L_C=O_C`$ by Vandermonde. Otherwise use the [weighted coefficient argument (5)](the-average-cost-of-two-rows-in-a-powered-order.md#residue-characteristic-equal-to-the-stride), with the following details for general $t$. For a cluster of size $r$ take one value $`c_0`$ of $`\lambda_j`$ in it and use $`X=\lambda-c_0`$. Choose irrational $\omega>1/(\ell-1)$ smaller than every finite valuation of $`\lambda_j-c_0`$ there. Assign weight $\nu(a)+j\omega$ to $aX^j$. Reduction by the monic relation on the cluster strictly increases the weights of reduced terms of degree at least $r$. In the unique remainders, let $`c_j'`$ be the minimum valuation at position $j$ among elements of $`D_C`$ with least weight term there. The minima exist since the ideal contains a scalar multiple of the order. They decrease weakly with $j$ by multiplication by $X$, and sum to $`a_C`$. Indeed the minimizing vectors give a determinant whose diagonal term has uniquely lowest valuation. They span by successive cancellation of the least weight term, converging in the complete lattice.

The element $`(c_0+X)^t-c_0^t`$ belongs to $`L_C`$ by the formula for $\beta$. Its linear term has valuation $e$, and every higher term has strictly higher weight, since

~~~math
        \nu\binom{t}{j}\ge e-v_\ell(j),\qquad
        v_\ell(j)\le(j-1)/(\ell-1).
~~~

Thus the $j$-th power for $`0\le j<r`$ has least weight term at $j$ of coefficient valuation $ej$. Using coefficient representatives modulo valuation $`(c_j'-ej)_+`$ in linear combinations of these powers gives distinct images modulo $`D_C`$. Indeed the least weight term of a nonzero difference has coefficient valuation below $`c_j'`$ at its position $j$. Hence

~~~math
          b_C\ge\sum_j(c_j'-ej)_+\ge\frac h r a_C-e\binom h2
                               \qquad(0\le h\le r).
~~~

Average with $h$ binomial of parameters $`r,v_0`$ to prove (6).

In (5) select each cluster independently with probability $`p_0=(\theta^2/2)^{1/3}`$ and use $`v_0=\theta/p_0`$ in (6). Since $`p_0v_0^2=2p_0^2=\kappa`$, we obtain

~~~math
      b\ge \theta(a-\delta_\ell+e_0)-\kappa(i+e_0).
~~~

This implies (3) since $\theta\ge\kappa$. In (1) at $\ell\nmid Q$, one has $`\delta_\ell=e_0=i_{\rm in}=0`$, $`L_C=O_C`$, and the total cross cost is just $i$. Selecting with probability $1/2$ gives $b\ge a/2-i/4$. The same maximization at $\theta=1/2$ gives the stated local strengthening.

## Ordinary sums at a single prime

Use the [ordinary Abel setting](the-abel-bound-for-two-rows-without-a-prefix-condition.md#lifting-the-ordinary-set). Thus $p$ is an $m$-bit prime, $`\mathop{\mathrm{ord}}_p(y)\ge m`$, and

~~~math
     B=\sum_{i=0}^{m-1}\{0,y^i\},\qquad S=\ln|B|\le\rho m,\qquad
     f(a)=\ln(|B+aB|/|B|),\qquad
     \eta=\frac{\ln\ln(m/S)}{\ln(m/S)}
~~~

for sufficiently small absolute $\rho>0$ and sufficiently large $m$. Let $\beta$ be the common lift of $y$ in that result and $F=\mathbb Q(\beta)$ of degree $d$. Let $\gamma$ be any unit in $F$ reducing at the same prime of $F$ to $`z\in\mathbb F_p^\times`$. Use $L=\mathbb Z[\beta]$ and $`J_j=\ln[L+\gamma^jL:L]`$, and put

~~~math
         H_\gamma=d h(\gamma),\qquad
         D_j=\frac12\sum_{\sigma:F\hookrightarrow\mathbb C}
                              \ln(1+|\sigma\gamma|^{2j})
              \ge\max\{jH_\gamma,\tfrac d2\ln2\}\qquad(j\ge0).
~~~

The two lower bounds follow from the unit height formula and $1+x^2\ge 2x$ respectively. At **every** such prime,

~~~math
      \boxed{\displaystyle
         f(z^j)\ge \min\{S,J_j+D_j\}-O(\eta S)
                                     \quad(0\le jH_\gamma\le2S).}    \tag{7}
~~~

Indeed for $f(z^j)>(1-C\eta)S$ this is immediate. Otherwise use the lift $\ell(z^j)$ of the [ordinary estimates (2)–(3)](the-abel-bound-for-two-rows-without-a-prefix-condition.md#lifting-the-ordinary-set). It equals $\gamma^j$ since otherwise the nonzero difference reduces to zero and

~~~math
        \ln p\le d h(\gamma^j-\ell(z^j))
                  \le 2S+2K+d\ln2<\ln p ,
~~~

where $K=(1+O(\eta))S$ and $d\le 2K/v$ at $v=\ln\sqrt2+\tfrac12\ln(m/S)$. Now [the order index in (3)](the-volume-of-several-rows-and-their-order-indices.md#a-contribution-from-every-invariant-factor) and the [common-field estimate (7)](one-field-for-all-the-multipliers-that-lower-the-cost-of-two-rows.md#the-height-of-a-multiplier) give

~~~math
           J_j+D_j\le\delta(z^j)+12K^2/(vm)
                          \le f(z^j)+O(\eta S).
~~~

Here $\delta$ is the increase of lattice cost on adding the second row. This proves (7). For example, when $\beta=\gamma^Q$ we have $`Q H_\gamma=\ln M(\beta)\le K/m`$, so (7) applies throughout a period. By (1) and $`0\le J_j\le I`$,

~~~math
          \frac1Q\sum_{j=0}^{Q-1} f(z^j)
              \ge \frac{27}{512}\min\{S,I\}-O(\eta S).
~~~

This conclusion assumes the exact power relation at the selected lift. A power relation on residues alone does not supply that hypothesis.

## Last exponents in the two-count test

Take a violation of the [two-count inequality (1)](two-ordinary-sumsets-at-exponents-one-and-a-multiple-of-the-bit-length.md#a-two-count-question-in-a-prime-cycle), with $z$ of order greater than $m$, $1\le b\le m$ integral and

~~~math
                    f(z),\ f(z^{bm})\le S/2 .
~~~

Work outside the same set of at most $\exp((100\rho+o(1))m)$ exceptional primes as there. Let $\gamma=\ell(z)$. By [transfer of the long power](two-ordinary-sumsets-at-exponents-one-and-a-multiple-of-the-bit-length.md#transferring-the-long-power), for **each** $1\le j\le m^2$ with $f(z^j)\le S/2$ we have $\ell(z^j)=\gamma^j$. In particular $\gamma$ is nontorsion and

~~~math
          bm\,d h(\gamma)\le (1+O(\eta)) S/2.
~~~

Thus $\gamma$ is a unit since a nonunit would cost at least $\ln2$ in degree times height. Both $\ln M(\beta)$ and $d h(\gamma)$ are at most $10^{-6}$ for small enough $\rho$. By the [two-height argument](two-ratios-and-all-the-long-geometric-progressions-in-a-binary-difference-set.md#all-the-slopes-lie-on-one-line-in-the-unit-group) we have $\beta=\xi\theta^k,\ \gamma=\zeta\theta^a$ with $\xi,\zeta$ roots of unity in $F$, $\theta$ a unit in $F$, $k\ge1$ and $a\ne0$. Therefore (2) applies with

~~~math
       t=k/\gcd(k,a),\qquad c=a/\gcd(k,a),\qquad
       \tau=\zeta^t\xi^{-c},\qquad Q=t\mathop{\mathrm{ord}}(\tau).
~~~

For each $`0\le i<Q`$ let $`N_i`$ be the largest $1\le j\le m^2$ congruent to $i$ modulo $Q$ with $f(z^j)\le S/2$, or zero if none exists. Then

~~~math
      \boxed{\displaystyle
         \frac{H_\gamma}{Q}\sum_{i=0}^{Q-1}N_i
          \le\frac S2-\frac{27}{512} A(I,\Delta)\min\{I,S/2\}
                                 +O(\eta S).}                         \tag{8}
~~~

In fact, for each qualifying $j$ the proof of (7) using the transferred identity gives

~~~math
               j H_\gamma+J_j\le D_j+J_j
                               \le f(z^j)+O(\eta S).
~~~

This includes the original exponent $bm$. By periodicity,

~~~math
           H_\gamma N_i\le S/2-\min\{J_i,S/2\}+O(\eta S)
~~~

also when $`N_i=0`$. If $I>0$, then $`\min\{J_i,S/2\}\ge (J_i/I)\min\{I,S/2\}`$. Averaging and applying (2) proves (8), with the case $I=0$ immediate.

Thus when $\tau=\pm1$ and the mean on the left of (8) is at least $(1/2-\epsilon)S$, one must have $I\ll(\epsilon+\eta)S$ for sufficiently small $\epsilon,\eta$. In general (8) allows a loss from the cyclotomic discriminant. The estimate concerns the average of the last qualifying exponents. It leaves open an absolute choice of $b$ for the original two counts.

## An inequality using just the two tested counts

The same input satisfies

~~~math
    \boxed{\displaystyle
        bm H_\gamma+\frac{27}{512}A(I,\Delta)\min\{I,S/3\}
               \le f(z^{bm})+\frac Q4 f(z)+O(\eta S).}               \tag{9}
~~~

In particular, if $Q f(z)\le S/2$ then one can replace $`\min\{I,S/3\}`$ in (9) by $I$. This version retains the full index and incurs the error only once.

Indeed $Q=o(m)$ uniformly. The [degree bound](the-second-term-in-the-fourth-root-bound.md) applied to $\theta$ gives $`k\le\ln M(\beta)/h_m\ll(\ln m)^3`$, and the [root of unity bound](the-abel-bound-for-two-rows-without-a-prefix-condition.md#lifting-the-ordinary-set) gives $w\ll(\ln m)^6$. Put $r=bm$ and average over a symmetric system of representatives $j$ modulo $Q$, using $`|j|\le Q/2`$ and splitting the weight of the tied residue equally when $Q$ is even. Then $\mathbb E j=0$ and $`\mathbb E|j|\le Q/4`$.

We have $`0\le(r+j)H_\gamma\le 2S/3`$ for small enough $\rho$ and large enough $m$. By (7) and the [triangle inequality for the increases](the-abel-bound-for-two-rows-without-a-prefix-condition.md#repeating-a-small-increase),

~~~math
       (r+j)H_\gamma+\min\{J_{r+j},S/3\}
            \le f(z^{r+j})+O(\eta S)
            \le f(z^r)+|j|f(z)+O(\eta S).
~~~

Averaging as in (8) proves (9). Under the extra hypothesis the upper bound on $f(z^{r+j})$ is at most $3S/4$. Thus each of the corresponding lifts is available and the proof of (7) gives the same inequality with $`J_{r+j}`$ untruncated. No further prime exclusions are required.
