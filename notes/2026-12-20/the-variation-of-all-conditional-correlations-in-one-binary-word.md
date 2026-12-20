# The variation of all conditional correlations in one binary word

A single subset sum gives a conditional distribution on its representations. We measure how learning the first sign changes the predictions of **all** the other signs inside this distribution. The total square variation has an exact identity at every multiplier. For long reductions a cubic term describes the entire row, even when the word is too long to sum any fixed power of the error in a single entry.

## A finite identity

For independent fair signs $X_i$ let $Y_m=\sum_{i<m}(1+X_i)x^i/2$, with $x$ any nonzero element of an odd prime field. Alternatively use powers of a nonzero algebraic number. Write

~~~math
 \begin{aligned}
    U_i&=\mathbb E[X_i\mid Y_m],\qquad
    R_i(m)=\mathbb E U_i^2,\qquad
    S(m)=\sum_{i\lt m}R_i(m),
  \\ a_j&=\mathbb E U_0 X_j,\qquad R=a_0=R_0(m),\qquad
    C_j=\mathop{\rm Cov}(X_0,X_j\mid Y_m)\quad(1\le j\lt m).
 \end{aligned}
~~~

For $R<1$ define the nonnegative rational quantity

~~~math
    V_m=\mathbb E\sum_{j=1}^{m-1}
        \frac{\left(C_j+a_j(1-U_0^2)/(1-R)\right)^2}{1-U_0^2} .
~~~

A zero denominator contributes zero. Every quantity can be obtained from counts of subsets with prescribed sign values at at most two positions. In a fiber with both first signs possible, the change of the mean of $X_j$ from the negative to the positive first sign is $2 C_j/(1-U_0^2)$. Thus $V_m$ measures the weighted variation of these changes around their best constant values, with a factor $1/4$.

**Exact identity.** At every $m\ge2$ with $R<1$,

~~~math
           \boxed{\displaystyle V_m=S(m-1)-S(m)
                     +\frac{R-\sum_{j=0}^{m-1}a_j^2}{1-R}.}           \tag{1}
~~~

Indeed the conditional mean of $X_j$ given $Y_m,X_0$ is $U_j+C_j(X_0-U_0)/(1-U_0^2)$, with zero correction for a deterministic first sign. Subtracting the known first contribution and dividing by $x$ leaves a fresh sum of length $m-1$. By orthogonality,

~~~math
     \mathbb E\frac{C_j^2}{1-U_0^2}=R_{j-1}(m-1)-R_j(m)\ge0 .          \tag{2}
~~~

Summing gives $S(m-1)-S(m)+R$. Also $\mathbb E C_j=-a_j$ by independence of the signs. Completing the square subtracts $\sum_{j>0}a_j^2/(1-R)$. This proves (1).

## A sharp averaged value

Take long reductions as in the [Abel estimate](one-abel-average-of-the-information-at-each-binary-position.md#a-statistic-of-ordinary-subsets), with $H\to0$, $\rho=1-e^{-2H}$ and $d\ln(6n)/n=O_B(\rho^B)$ for every fixed $B$. The proof also applies at the native unit. Take $m$ uniformly from $\lfloor n/2\rfloor+1$ through $n$. Extend $a$ by zeros outside its word. The following error is in **mean absolute value** over lengths,

~~~math
 \boxed{\displaystyle
       \mathbb E_m\left|
        V_m-\frac23 R^3+\sum_{j\ge0}a_j^4\right|=O(\rho^4) .}         \tag{3}
~~~

In particular on these inputs a uniform upper bound $o(R^3)$ on this variation is impossible. The main term lies between $(1/6-o(1))R^3$ and $(2/3+o(1))R^3$. The leading term and its normalization use only the binary word.

### Removing the change of total information

Each $R_i(m)$ decreases weakly as the length grows, since an extra summand is independent noise for a sign already present. Set $k=\lfloor m/2\rfloor$. Split the difference of the totals as

~~~math
 S(m-1)-S(m)=
       \sum_{0\le i\lt k}\big(R_i(m-1)-R_i(m)\big)
      +\sum_{k\lt i\lt m}\big(R_{i-1}(m-1)-R_i(m)\big)-R_k(m).             \tag{4}
~~~

Both sums are nonnegative by monotonicity and (2). The [single position estimate (2)](one-abel-average-of-the-information-at-each-binary-position.md#from-the-individual-positions-to-a-single-integral) gives $R_k(m)=O_B(\rho^B)$ for every fixed $B$ since $p_k\le d/(k+1)$. Moreover $S(m)\ll d+O_B(m\rho^B)$ by summing that estimate on the first half and using reversal with $\beta^{-1}$ on the rest. Each projection has trace at most $d$. The same holds for $m=\lfloor n/2\rfloor$. Now telescope (4) over $m$, controlling the negative part by $R_k(m)$. We obtain

~~~math
           \mathbb E_m|S(m-1)-S(m)|=O_B(\rho^B)
                                  \quad\text{for every fixed }B.      \tag{5}
~~~

The signed mean alone would allow cancellation between lengths. The uniform estimate at the middle position rules this out.

### The cubic coefficient

Use the same infinite sign list for every native reading and adjoin its independent tail. Let $b_i=\langle u_i,u_0\rangle$ for the contracting projection, $W=\sum b_iX_i$ and $C_4=\sum b_i^4$. We show uniformly in the indicated lengths that

~~~math
        R=\rho+\tfrac23\rho^3-C_4+O(\rho^4),\qquad
                       \|a-b\|_{\ell^2}=O(\rho^2).                    \tag{6}
~~~

For the first estimate use the [cubic calculation (3) and (6a)](../2026-12-18/the-quadratic-coefficient-from-all-cubic-predictors.md#linear-predictions-in-an-infinite-sequence). Its limiting predictor $U_\infty$ may be used at these finite lengths to any fixed power of accuracy. Indeed for any target $A$ the [first-digit polynomial estimate (1)](predicting-the-first-binary-digit-to-every-fixed-order.md#the-estimate) uses one and the same polynomial of the infinite state for all lengths at this unit. Apply it at $m$ and at arbitrarily large lengths, then pass to the $L^2$ limit, which exists by the decreasing observations consisting of the sum and the remaining individual signs. This gives $`\|U_0-U_\infty\|_2=O_A(\rho^A)`$ after increasing the polynomial order. The cubic formula proves the first estimate of (6).

For the second estimate use the specific cubic tensor $D$ of that calculation,

~~~math
     D=u_0^{\otimes3}-\sum_j b_j u_j^{\otimes3},\qquad
     \mathbb E[X_i F_D]=-2D_{iii},\qquad
                 \|U_0-W+F_D/3\|_2\ll\rho^2 .
~~~

Here $D_{iii}$ is the contraction against $u_i^{\otimes3}$, equivalently the coordinate in the ambient sequence space. We have $`\|D\|\ll\rho^{3/2}`$. Indeed the map taking a coefficient vector to the sum of the corresponding tensor cubes has norm at most $\rho$. Its Gram matrix has entries $\langle u_i,u_j\rangle^3$ of absolute row sum at most $\rho p_i\le\rho^2$, using the frame identity. Since $\sum b_i^2=\rho$ this proves the bound on $D$. By the adjoint estimate $`(\sum_i D_{iii}^2)^{1/2}\le\rho\|D\|`$. Taking the orthogonal projection onto the independent signs proves the second assertion of (6).

Finally $\langle a,b\rangle=\mathbb E U_0 W=\rho$ since $W$ is measurable from the reading and independent tail. Hence $`\sum a_j^2=\rho+\|a-b\|^2=\rho+O(\rho^4)`$. Also

~~~math
     \left|\sum a_j^4-C_4\right|
        \le 2\max_j(|a_j|+|b_j|)^2
                 \|a-b\|_2(\|a\|_2+\|b\|_2)\ll\rho^{9/2}
~~~

by (6) and $|b_i|\le\rho$. Inserting in (1) with (5) proves (3), since $R^3=\rho^3+O(\rho^5)$. The stated interval follows from $C_4\le\rho^3/(2-\rho)$ in the cubic calculation.

## Recovering all tails from nonnegative differences

Set $T_j(m)=\mathbb E[C_j^2/(1-U_0^2)]$ for $1\le j<m$ and zero for $j\ge m$. For **every** fixed $B>0$,

~~~math
 \boxed{\displaystyle
     \mathbb E_m\max_{0\le l\le\lfloor m/2\rfloor}
       \left|R_l(m)-\sum_{j>l}T_j(m)\right|=O_B(\rho^B).}              \tag{7}
~~~

In fact the expression inside the absolute value equals

~~~math
       R_k(m)-\sum_{i=l}^{k-1}(R_i(m-1)-R_i(m))
                      -\sum_{k\lt i\lt m}T_i(m)
~~~

by (2). Each sum is nonnegative and bounded by the full corresponding sum in (4). Their combined expectation is $O_B(\rho^B)$ by (5) and the middle bound. This proves (7).

There is also a comparison on arbitrary sets of indices. For each $j>0$ the difference $T_j(m)-a_j^2/(1-R)$ is nonnegative by Cauchy–Schwarz, and the sum of all those differences is $V_m$. Therefore (3) and (6) give

~~~math
       \mathbb E_m\sum_{j\ge1}
       \left|T_j(m)-\frac{b_j^2}{1-\rho}\right|
                                      \ll\rho^{5/2}.                 \tag{8}
~~~

Indeed the cost of changing the squared coefficients is $`O(\sqrt\rho\,\|a-b\|_2)`$ and changing the denominator costs $O(\rho |R-\rho|)$. The comparison measure in (8) has total mass $\rho$ by the frame identity. The entire distribution of changes is thus controlled to relative error $O(\rho^{3/2})$ in summed absolute differences, even though the number of indices can exceed any power of $1/\rho$. Equations (3) and (7) constrain possible failures of growth. They do not yet exclude them.
