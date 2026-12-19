# A square root bound for the loss of all matches

A random difference of two binary readings on $m$ powers loses at most $C\sqrt m$ times the fraction of matches lost by translation by one. The same bound holds for the worst individual power in that block. Both comparisons allow the worst choice to depend on the cut. In fact the [maximal bound (6)](#all-lengths-at-once) also permits choosing the length separately at each cut.

The [interior entropy estimate](a-sharp-order-lower-bound-for-matches-of-ordinary-binary-subsets.md#what-has-to-be-estimated) controls cuts in the middle half of a returning word. To include the cuts near the ends we retain the endpoint projection norms at **all** lengths. Their sum is bounded by the total one-site loss. This gives a summable bound on the entropy costs at dyadic distances from the ends.

## Statement

Take an odd prime $p$, $N=1+\lceil\log_2p\rceil$ and $y$ of order at least $N-1$ in the field. Write $v_i=y^{N-i}$ for $1\le i\le N$. Start with independent signed digits $\xi_i$ of probabilities $1/4,1/2,1/4$ at $-1,0,1$, respectively. Let $\mathbb Q$ condition on $\sum_i v_i\xi_i=0$ and put

~~~math
    X_i=\sum_{j\le i}v_j\xi_j,\qquad X_0=0,\qquad
    \mu_i=\mathcal L_{\mathbb Q}(X_i/v_i\mid \xi_i=0),\qquad
    w_i=\frac{\mathbb Q(\xi_i=0)}{\sum_{j=1}^N\mathbb Q(\xi_j=0)} .
~~~

Let $`\mathcal T(\mu,a)=1-\sum_x\min\{\mu(x),\mu(x+a)\}`$ be total variation from translation by $a$. These are the [ordinary matching fractions](a-power-saving-test-using-only-matches-between-binary-subsets.md#the-finite-question) in the notation

~~~math
 \begin{gathered}
  D(m)=\sum_i w_i\max_{0\le j\lt m}\mathcal T(\mu_i,y^j),\qquad D=D(1),
  \qquad 1-J(m)=\sum_i w_i\mathbb E_{a\sim\rho_m}\mathcal T(\mu_i,a),
  \\ \rho_m=\mathcal L\left(\sum_{j=0}^{m-1} y^j\zeta_j\right),
 \end{gathered}
~~~

where the $\zeta_j$ are fresh independent signed digits with the original probabilities.

**Theorem.** Uniformly for every integer $m\ge1$,

~~~math
      \boxed{\displaystyle
             1-J(m)+D(m)\ll \sqrt m\,D.}                              \tag{1}
~~~

In fact, letting $\mathcal C_m$ be all joint laws of two readings each of law $\rho_m$,

~~~math
  \boxed{\displaystyle
     \sum_i w_i\sup_{\lambda\in\mathcal C_m}
         \mathbb E_{(a,b)\sim\lambda}\mathcal T(\mu_i,b-a)
                                \ll \sqrt m\,D.}                      \tag{2}
~~~

In particular at each cut one can choose any subset of the $m$ positions on which to draw the random difference. To see this, at each position use three independent fair bits $U,V,W$ with independent triples across positions. Use $U-V$ in the first list and $W-V$ in the second, replacing $W$ by $U$ off the chosen positions. Both lists have the required marginal law. The displacement is the desired random difference, including for the full list. On a singleton $j$ the expected loss is exactly $\mathcal T(\mu_i,y^j)/2$, giving (1) from (2).

## The total of the endpoint norms

Let $R$ be the original return probability and $h_i^+,h_i^-$ the mean relative entropies of digit $i$ under $\mathbb Q$ given its past and future respectively, relative to the independent digit law. Write

~~~math
              a_i=h_i^++h_i^-,\qquad U_0=ND .
~~~

By the [chain rules and endpoint estimates (3), (10)](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#the-endpoint-norm-and-the-determinant-increase),

~~~math
      \frac1{2N}\le w_i\le \frac2N,\qquad
      \sum_i a_i=-2\ln R\ll U_0,\qquad ND^2\gg1 .
~~~

We may work with $D$ sufficiently small and $N$ large since the left side of (2) is at most one. Also $U_0\ge1/2$ by the first cut.

Use the [minimizing lattices of the prefixes](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#projecting-the-prefixes) at a sufficiently large fixed threshold $\tau$. Thus $M_i$ is the greatest-rank minimizer over sublattices of the integer kernel of the first $i$ weights, of the cost

~~~math
              B(i)=\ln\det M_i+\tau k_i,\qquad
                 k_i=i-\mathop{\mathrm{rank}}M_i .
~~~

Use Euclidean covolumes. Write $P_i$ for orthogonal projection off the span of $M_i$ and $`\alpha_i=\|P_i e_i\|`$. Take $\alpha_i'$ from the reversed list and $f_i=\max(\alpha_i,\alpha_i')$. Both orders give the same $k_i$ by reversing and scaling a list of consecutive powers. By the two padding inclusions $f_i$ is nonincreasing and

~~~math
                  k_i\le i f_{\lceil i/2\rceil}^2 .
~~~

We claim

~~~math
                      \boxed{\sum_{i=1}^N f_i\ll U_0 .}               \tag{3}
~~~

Indeed use the [projection transfer and information bounds (7)–(8)](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#transferring-a-match-to-the-projected-reading). For $I_i=\mathsf I_{\mathbb Q}(\xi_i;P_i(\xi_1,\ldots,\xi_i)\mid X_i)$ they give

~~~math
 \alpha_i\le C\left(\mathcal T(\mu_i,1)+h_i^++\sqrt{I_i}\right),
 \qquad \sum_{i>l} I_i\le\eta k_l
                      \quad(l\ge C_0 U_0).
~~~

Here $C$ is independent of $\tau$ and $\eta$ can be made arbitrarily small by fixing $\tau$ large enough. The same bounds hold in reverse order, since the loss at a reversed cut is the loss at the original cut reflected in the list. Indeed the two prefix sums there are negatives of one another on an omitted return.

Sum over $l\lt i\le\min(2l,N)$ for powers of two $l\ge\max(4,C_0 U_0)$. The remaining initial indices cost $O(U_0)$ since $f_i\le1$. In either order the translation losses and entropy terms sum to $O(U_0)$. On a given block the information term costs at most

~~~math
        \sqrt{l\eta k_l}\le\sqrt\eta\,l f_{l/2}
                          \le4\sqrt\eta\sum_{l/4\lt j\le l/2}f_j .
~~~

The intervals on the right are disjoint across $l$. Thus the total information term can be absorbed into the left side by the choice of $\tau$, proving (3).

## Entropy at a variable distance from both ends

For $1\le l\le N/2$ set

~~~math
                    S(l)=\sum_{l\lt i\le N-l} a_i .
~~~

For some sufficiently large absolute constant $C_2$, we prove

~~~math
       S(l)\ll \frac{U_0^3}{l^2}
              +\sum_{j=1}^N\min(1,(j/l)^2)f_j^2
                              \qquad(l\ge C_2 U_0).                   \tag{4}
~~~

Here $l$ is an integer. The small distances will use $S(l)\ll U_0$.

Put $i_0=\lceil C_1 U_0\rceil$ for a sufficiently large fixed $C_1$. Beyond $i_0$ the codimensions are nonincreasing, the last coordinate on $M_i$ maps onto the integers and $\alpha_i^2\le1/2$, by [the projection estimates (10)–(11)](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#the-endpoint-norm-and-the-determinant-increase). We use two bounds from the same argument, retaining the individual terms in the second bound,

~~~math
       -\ln R\le B(N)+O(k_N),\qquad
       B(N)-B(r)\ll k_r+\sum_{j>r}f_j^2\qquad(r\ge i_0).
~~~

The first is the [projected entropy estimate](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#entropy-of-the-transitions-at-interior-cuts). In the second, at equal successive codimensions the log determinant increment is $-\tfrac12\ln(1-\alpha_j^2)\ll f_j^2$. Each of the at most $k_r$ other steps costs at most $\tau$ by padding.

We detail the atom bound on an interval of $l$ sites. Take $A$ a sufficiently large fixed constant depending on $\tau$, $r=\lfloor l/(100 A)\rfloor$ and choose $C_2$ so $r>i_0$ and $r\ge8$. Use the [unequal exponents and scaled Gaussian comparison (4)–(6)](a-sharp-order-lower-bound-for-matches-of-ordinary-binary-subsets.md#unequal-exponents-on-overlapping-blocks) with

~~~math
             \sigma_j^2=A(1+\ln(r/j)),\qquad 1\le j\le r .
~~~

That comparison applies with this choice of $r$ because the exponents $2\sigma_j^2$ have total at most $4Ar\le l-r+1$, the number of translates inside the interval. All interval positions give the same bound by the frequency permutation. By (6) there, the log largest atom of the independent signed reading is at most

~~~math
                  -\ln\det M_r+O(k_r)+\mathcal E_r ,
~~~

where $\mathcal E_r$ is the positive part of the log ratio of the dual Gaussian sum to the product of one-dimensional dual Gaussian sums. The [two prefix estimates](a-sharp-order-lower-bound-for-matches-of-ordinary-binary-subsets.md#estimating-the-dual-gaussian-one-prefix-at-a-time) bound this error by nonnegative charges at steps $j\le r$. More precisely, with $k_0=0$ and $d_j=1+k_{j-1}-k_j$, the charge is at most $C(j/r)^2 d_j$ at every step and at most $C(j/r)^2 f_j^2$ when $j>i_0$ and $k_j=k_{j-1}$. These are the same two estimates with $A$ chosen so the exponential factors there are bounded by $(j/r)^2$.

Through $i_0$ the ranks $d_j$ sum to at most $i_0$. At a later drop in codimension $d_j\le2(k_{j-1}-k_j)$. Summing by parts and using the bound on $k_j$ gives

~~~math
 \begin{aligned}
     \mathcal E_r
       &\ll \frac{i_0^3}{r^2}
           +\sum_{j\le r}(j/r)^2 f_j^2
           +\frac1{r^2}\sum_{i_0\lt j\le r}j^2(k_{j-1}-k_j)
       \\ &\ll \frac{i_0^3}{r^2}
           +\sum_{j\le r}(j/r)^2 f_j^2 .
 \end{aligned}
~~~

Indeed the last numerator is at most $(i_0+1)^2 k_{i_0}+\sum_{i_0\lt j\lt r}(2j+1)k_j$. For its sum use $k_j\le j f_{\lceil j/2\rceil}^2$ and group by $\lceil j/2\rceil$. Also $k_r\ll\sum_{j\le r}(j/r)^2 f_j^2$ by using just the terms with $r/4\le j\le r/2$ and monotonicity.

Now $r\asymp l$ with absolute constants and $k_N\le k_r$. Combining the determinant and Gaussian bounds gives the upper bound $-B(N)$ plus the right side of (4), up to constants on the error, for the log largest atom on either end interval of $l$ sites. In the forward chain rule the last $l$ sites conditioned on the preceding digits must realize a prescribed reading. This costs at least the negative log of that largest atom. Subtract from $-\ln R$ and repeat with the first $l$ sites in the reverse chain rule. This proves (4).

## Summing the distances

The estimate we need is

~~~math
        \boxed{\displaystyle
          \sum_{\substack{l\le N/2\\l\ {\rm dyadic}}}
                    \sqrt{l S(l)}\ll U_0 .}                           \tag{5}
~~~

Here and below dyadic means a power of two with nonnegative integer exponent. At $l\lt C_2 U_0$ sum $O(\sqrt{lU_0})$ as a geometric series. At larger $l$ the first term of (4) costs $O(U_0^{3/2}/\sqrt l)$, again summable with the same total.

For the other term group $j$ in the blocks $q\le j<2q$ with $q$ dyadic, truncated at $N$. The contribution of each block to the square root is at most

~~~math
                 C q f_q\min\{\sqrt{l/q},\sqrt{q/l}\}.
~~~

Use subadditivity of the square root. The minimum sums to an absolute constant over dyadic $l$ for each $q$. Also $\sum_q q f_q\le3\sum_j f_j$ by using the preceding block for $q>1$. This proves (5) by (3).

## All lengths at once

Define

~~~math
       A_i(m)=\sup_{\lambda\in\mathcal C_m}
                \mathbb E_{(a,b)\sim\lambda}\mathcal T(\mu_i,b-a).
~~~

We will prove the stronger maximal form

~~~math
       \boxed{\displaystyle
          \sum_i w_i \sup_{m\ge1}\frac{A_i(m)}{\sqrt m}
                                    \ll D .}                          \tag{6}
~~~

Thus even the length of the list may be chosen separately at each cut.

First let $m\le i$ and $E_i(m)=\sum_{j=i-m+1}^i a_j$. We have

~~~math
                         A_i(m)\ll\sqrt{E_i(m)} .                     \tag{7}
~~~

Use the [comparison of forward and backward histories](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#translating-by-an-entire-independent-binary-difference). In the original unscaled coordinates let $\pi_j$ be the state law of $X_j$ under $\mathbb Q$. A history consists of the starting state at $i-m$, the signed list and the final state at $i$. Either endpoint and the list determine the other endpoint by adding or subtracting the weighted reading. Compare the following reference laws. One starts at $\pi_{i-m}$ and adds an independent list. The other starts at $\pi_i$ and subtracts an independent list. The true path law has relative entropy at most $E_i(m)$ to either reference law by the two chain rules and conditional independence across each state. The reference laws are consequently within $C\sqrt{E_i(m)}$ in total variation by Pinsker's inequality.

Realize any coupling in $\mathcal C_m$ by a coupling of two signed lists with the original independent digits in each marginal. Indeed given the two readings, sample each list from its conditional law. The actual weighted readings are $v_i a,v_i b$ because the sites in order are weighted $v_i y^{m-1},\ldots,v_i$. Draw $x$ of law $\pi_i$ independently of the coupled lists and move backwards with the first list, then forwards with the second, giving $x'=x+v_i(b-a)$.

Replace the backwards experiment with the forward reference law for the first list, keeping the conditional distribution of the second list given the first. This costs $O(\sqrt{E_i(m)})$ in total variation and makes the common starting point independent of both lists. We may now replace the forward experiment on the second list with the backward reference law, keeping the conditional distribution of the first list given the second. This costs the same bound and makes the endpoint have law $\pi_i$ independently of both lists. Comparing the joint laws of the endpoint and lists gives

~~~math
           \mathbb E_\lambda\mathcal T(\pi_i,v_i(b-a))
                            \ll \sqrt{E_i(m)} .
~~~

Forcing the incoming zero changes $\pi_i$ in total variation by $O(\sqrt{h_i^-})$. In fact the density multiplier is the reverse conditional zero probability divided by its mean, which is at least half. Apply Pinsker to the reverse digit law and average. Dividing the conditioned endpoint by $v_i$ gives $\mu_i$, proving (7).

Finally group the cuts into sets $I_l$ with

~~~math
               l\le\min(i,N+1-i)<2l,\qquad l\ {\rm dyadic}.
~~~

Each contains at most $2l$ indices. For $m>l/2$ use $A_i(m)/\sqrt m\le\sqrt{2/l}$. This part of the unweighted sum in (6) costs $O(\sum_l\sqrt l)=O(\sqrt N)=O(U_0)$ by $ND^2\gg1$.

For $l\ge2$ and $m\le l/2$ the whole interval $[i-m+1,i]$ lies in $(l/2,N-l/2]$. Write $`M_i^*=\max_{1\le m\le l/2}E_i(m)/m`$. For every $t>0$,

~~~math
        \#\{i\in I_l:M_i^*>t\}\le \min(2l,S(l/2)/t).
~~~

Indeed take the rightmost such index and choose a witnessing interval ending there. Remove the indices it covers and continue with the rightmost remaining one. The chosen intervals are disjoint and each has entropy sum greater than $t$ times its length. By integrating the bound at $t=u^2$ for $u>0$,

~~~math
       \sum_{i\in I_l}\sup_{1\le m\le l/2}
                    \frac{A_i(m)}{\sqrt m}
       \ll \sum_{i\in I_l}\sqrt{M_i^*}
       \ll\sqrt{l S(l/2)}
~~~

using (7). The sum over $l$ is $O(U_0)$ by (5). Multiplication by the maximum weight $2/N$ proves (6), hence (2) and (1).

The upper bound in (1) reaches a fixed constant at lengths of order $D^{-2}$. At longer lengths the exponential lower bound on $J(m)$ from the interior argument gives additional information. The estimates do not give an absolute positive lower bound on $D$.
