# Adjacent real moments and the rare large conditional probabilities

Here we pass from the exponential rates of real moments to a bound for **every neighboring ratio**, and a matching estimate outside a vanishing fraction of the lengths. In particular for $1<r<2$ we find a regime where the conditional distribution of a slot approaches uniform on a set in total variation while its normalized second moment diverges at every length in that regime.

## Individual ratios and their averages

Use the long unit intervals of the [real moment theorem](from-real-moments-to-the-positions-in-a-list.md#all-real-orders-above-one), with $M=mH\to\infty$ and $d\ln(6m)=o(M)$. Use positions in $[0,m)$ with replacement. Let $Q_j$ be the law of the sum of the labels of $j$ independent uniform slots, and for fixed real $r>1$ put

~~~math
 Z_j=\sum_y Q_j(y)^r,\qquad
 \pi_j(y)=Q_j(y)^r/Z_j,\qquad
 s(v)=\min(1,rv/(r-1)).
~~~

At every $j/M\to\lambda>0$,

~~~math
            \boxed{\displaystyle
                      \limsup\frac{Z_j}{Z_{j-1}}\le s(\lambda)^r.}    \tag{1}
~~~

For every $0<a<b<\infty$,

~~~math
          \boxed{\displaystyle
             \frac1M\sum_{aM\le j\le bM}
                    \left|\ln\frac{Z_j}{Z_{j-1}}
                              -r\ln s(j/M)\right|\longrightarrow0.}   \tag{2}
~~~

At $r=2$ ordinary log convexity gives convergence of every ratio. At general $r$ the absolute values in (2) require extra input beyond telescoping the rates.

## Deleting one slot

Draw $Y$ with probabilities $\pi_j$ and then a uniformly random representing list $W$ of length $j$. Write $I=W_1$ and $W^-$ for the remaining list. Given $Y=y$ write

~~~math
     q_i(y)=m\Pr(I=i\mid Y=y)
             =\frac{Q_{j-1}(y-g_i)}{Q_j(y)},\qquad \phi=q_I(Y).
~~~

There is an exact change of measure for arbitrary tests $G$ of the list,

~~~math
 \mathbb E_j[\phi^{r-1}G(I,W^-)]
        =\frac{Z_{j-1}}{Z_j}
                     \mathbb E_{j-1}\frac1m\sum_i G(i,W^-).           \tag{3}
~~~

Indeed each list under the left law has weight $m^{-j}Q_j(Y)^{r-1}/Z_j$, so multiplication cancels the dependence on $Y$ and leaves the weight of the shorter list times a constant. The right side samples the shorter tilted law. This identity extends the [tuple insertion formula for returns](the-conditional-law-of-a-fixed-number-of-slots-at-a-return.md#inserting-a-matching-tuple).

Put $s=s(\lambda)$. The [inverse theorem (5)](from-real-moments-to-the-positions-in-a-list.md#an-inverse-theorem-for-one-sum) and the [prefix prediction (6)](from-real-moments-to-the-positions-in-a-list.md#prediction-from-a-prefix) both apply by the real moment theorem. In particular

~~~math
               \phi\to1/s\quad\text{in probability}.
~~~

Indeed the conditional law of $I$ approaches uniform on $\lfloor sm\rfloor$ sites in mean total variation. On those sites the mean absolute difference of the normalized densities tends to zero under uniform sampling, hence the convergence in probability also holds under conditional sampling. Outside the set there is vanishing probability.

There is also a predictor $T(W^-)$ of $\lfloor sm\rfloor$ sites with $\Pr_j(I\in T(W^-))\to1$. Use the first $\lfloor j/3\rfloor$ letters of $W^-$ and exchangeability. Take this event as test in (3). Truncate the left integrand at a fixed level above $s^{1-r}$ and use convergence in probability. This gives

~~~math
          s^{1-r}\le\liminf
             \left(\frac{\lfloor sm\rfloor}{m}\frac{Z_{j-1}}{Z_j}\right),
~~~

proving (1).

The positive part of $\ln(Z_j/Z_{j-1})-r\ln s(j/M)$ is $o(1)$ uniformly on the interval in (2), by compactness. The signed average tends to zero by telescoping, since

~~~math
           M^{-1}\ln Z_{\lfloor vM\rfloor}\to
              rv\ln s(v)-(r-1)s(v),\qquad
           \frac{d}{dv}\big(rv\ln s(v)-(r-1)s(v)\big)=r\ln s(v).
~~~

This proves (2). The same argument applies if the endpoint indices differ by bounded rounding errors.

## A transition at the tilting order

For $s<1$ define the averaged conditional moment

~~~math
    C_p=\mathbb E_{\pi_j}\frac1m\sum_i q_i(Y)^p
                           =\mathbb E_j\phi^{p-1},\qquad p>1.
~~~

At $p=r$, (3) gives $C_r=Z_{j-1}/Z_j$. For every fixed $K>1/s$,

~~~math
     \liminf\mathbb E_j[\phi^{r-1}\mathbf1_{\{\phi>K\}}]
                      \ge s^{-r}-s^{1-r}>0 .                         \tag{4}
~~~

Indeed the truncated moment up to $K$ tends to $s^{1-r}$ by bounded convergence in probability. Hence $C_p\to\infty$ for every $p>r$, by comparison with $K^{p-r}$ times (4) and then sending $K$ to infinity. This conclusion holds at every sequence of lengths in the interior $s<1$.

Call a sequence of lengths regular if $Z_j/Z_{j-1}\to s^r$. By (2) one may discard $o(M)$ lengths on each compact interval of positive $j/M$ to ensure this for every remaining convergent sequence, by choosing the tolerance to decrease sufficiently slowly. On regular sequences the bound in (4) is an equality in the limit, and boundedness of $C_r$ gives uniform integrability at smaller orders. Thus on these sequences

~~~math
       \boxed{\displaystyle
        C_p\longrightarrow
           \begin{cases}
             s^{1-p}&1\lt p\lt r,
             \\ s^{-r}&p=r,
             \\ +\infty&p>r .
           \end{cases}}                                              \tag{5}
~~~

For $r=2$ the ratio is nondecreasing by Cauchy–Schwarz applied to the Fourier moments of the single step, so all lengths are regular by (2) and continuity. This recovers the one-slot case of the result for two lists.

## The size of the exceptional values at a dominant conjugate

Assume positive labels $g_i=\beta^i$ or their reductions and a conjugate of modulus $e^{\pm h}$ with $h/H\to1$. This includes the Salem case. Write $L=\ln(1/H)$ and $\ln_+ v=\max(0,\ln v)$ for $v>0$. Still assume $0<s<1$. Let $\mathbb U$ denote the experiment on the right of (3), a shorter tilted list with sum $Z$ and an independent uniform insertion $I$. Evaluate $\phi=q_I(Z+g_I)$ on this experiment. We have

~~~math
      \boxed{\displaystyle
       \liminf\mathbb E_{\mathbb U}
                \min(1,r\ln_+\phi/L)\ge1-s .}                       \tag{6}
~~~

In particular, for every fixed $p>r$,

~~~math
       \liminf\frac{\ln C_p}{L}\ge\frac{(1-s)(p-r)}r .                \tag{7}
~~~

Along regular lengths the lower bound improves to $(p-r)/r$. More precisely, along those lengths for every fixed $0<\epsilon<1$,

~~~math
         \Pr_{\mathbb U}\{\phi\ge H^{-(1-\epsilon)/r}\}
                        \longrightarrow 1-s .                         \tag{8}
~~~

For $r=2$ this applies to every sequence of lengths in the interior. It locates the missing second moment at normalized conditional probabilities at least $H^{-1/2+o(1)}$.

### Entropy gained from a single window

Take $b=\lfloor1/h\rfloor$ and $D=\lceil(\ln(1/h)+10)/h\rceil$. Choose one uniform position in each of several disjoint windows of length $b$ at spacing $D$, independently of each other and of $Z$. By the [separation construction](../2026-12-19/sparse-digits-at-the-logarithmic-scale-for-a-dominant-conjugate.md#a-finite-construction) their sum determines all the choices. Reverse the positions if necessary. The assertion transfers to reductions because the choices use only binary coefficients.

For a single window $B$, let $I_B$ be uniform there and $P_B$ the law of $Y_B=Z+g_{I_B}$. The entropy increment on adding this independent power is

~~~math
      \mathsf H(Y_B)-\mathsf H(Z)
         =\mathbb E\ln\frac{\pi_{j-1}(Z)}{P_B(Y_B)} .
~~~

The logarithm is at most $\ln b$, and also equals

~~~math
      r\ln q_{I_B}(Y_B)+\ln(Z_j/Z_{j-1})
                                 +\ln\frac{\pi_j(Y_B)}{P_B(Y_B)} .
~~~

The middle term is nonpositive by convolution and convexity. The positive part of the last log has mean at most one by $\ln_+ v\le v$. So the gain is at most

~~~math
           \mathbb E\min(\ln b,r\ln_+ q_{I_B}(Y_B))+1 .
~~~

Use every full window with starts in a fixed residue class modulo $D$. Their number $k$ is $(1+o(1))M/L$ uniformly in the class, since $M/\ln m\to\infty$ and $L\le\ln m$ eventually. By independence and injectivity the added sum has entropy $k\ln b=M+o(M)$. The initial entropy is $\mathsf H(Z)=sM+o(M)$ by (2) of the real moment theorem. The total entropy increase is thus at least $(1-s)M-o(M)$ and at most the sum of the individual gains by data processing. Sum over the residue classes. Every site lies in at most $b$ windows, with weight $1/b$ in each. As $\ln b=L+o(1)$ this proves (6).

### Interpreting the insertion law

By (3), $C_p=C_r\mathbb E_{\mathbb U}\phi^{p-r}$. Since $C_r\ge1$, restricting the expectation to $\phi\ge1$ and using Jensen on $\exp((p-r)\ln_+\phi)$ gives

~~~math
          C_p\ge\exp((p-r)\mathbb E_{\mathbb U}\ln_+\phi)-1.
~~~

This and (6) imply (7). On a regular sequence, (3) and bounded truncation give $\Pr_{\mathbb U}(\phi\le K)\to s$ at every fixed $K>1/s$. These values contribute $o(1)$ to (6), so the remaining mass $1-s+o(1)$ must have $r\ln_+\phi/L\ge1-\epsilon$ with conditional probability tending to one. This proves (8), and substituting in the identity for $C_p$ gives the improved exponent by letting $\epsilon$ decrease to zero.

The step from (2) to regularity at every prescribed length for general real $r$ remains open here. The limiting rates and the exceptional values are necessary consequences in the small-measure regime. They do not yet exclude that regime.
