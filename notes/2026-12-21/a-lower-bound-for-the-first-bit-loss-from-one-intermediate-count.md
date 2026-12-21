# A lower bound for the first-bit loss from one intermediate count

## The finite estimate

Use the [first-bit statistic](the-cumulative-loss-of-information-about-the-first-bit.md) for independent fair bits $B_i$. For a multiplier $y$ let

~~~math
    Y_m(y)=\sum_{i=0}^{m-1} B_i y^i,\qquad
    U_m(y)=\mathbb E[2B_0-1\mid Y_m(y)],\qquad
    Q_m(y)=\mathbb E U_m(y)^2 .
~~~

Write $H_m(y)$ for the Shannon entropy in nats and $K_m(y)$ for minus the natural log of the coincidence probability of two independent readings.

Let $\beta$ be a nontorsion algebraic unit, $d$ its degree, $P$ its monic minimal polynomial and $H=\ln M(P)$. Use either $y=\beta$ or a root $y=x$ of $P$ in a prime field. In the second case the reading at $x$ is a function of the reading at $\beta$. Define

~~~math
   a_\sigma=\big|\ln|\sigma\beta|\big|,\qquad
   V_m=\frac{\displaystyle\prod_\sigma
              \left(\sum_{i=0}^{m-1}|\sigma\beta|^{2i}\right)^{1/2}}
              {\sqrt{|\mathop{\mathrm{disc}} P|}},
~~~

using all $d$ embeddings, including both members of a complex pair. This quantity uses only the polynomial and the width.

**Theorem.** Fix $C\ge0$ and $0<\eta\le1$. Take an integer $b\ge2$ so large that
$\eta(\tfrac12\ln b-1)\ge3(C+4)$. Let $j\ge d$, $L=bj$, $k=2L$. Assume

~~~math
    \#\{\sigma:a_\sigma\le 1/L\}\ge\eta d,
        \qquad K_L(y)\ge\ln V_L-Cd.                                  \tag{1}
~~~

Then

~~~math
         \boxed{ Q_j(y)-Q_k(y)\ge (d/L)^2 . }                        \tag{2}
~~~

For each fixed integer $A\ge2$, uniformly as $H\to0$,

~~~math
         \boxed{ Q_j(y)-Q_k(y)\gg_A \frac{(d/L)^2}{d/L+H^A} . }                   \tag{3}
~~~

The bound with $A=1$ holds at all $H>0$ with an absolute implied constant. In particular, for every fixed $a>0$ we get $Q_j-Q_k\gg_b d/j$ throughout $j\le dH^{-a}$ once $H$ is sufficiently small depending on $a,b$. The only count needed in (1) is that of ordinary binary collisions at $L$. In both conclusions one can replace $K_L$ by $H_L$ in the hypothesis.

Condition (1) includes every unit with at least $\eta d$ conjugates on the circle for which the stated collision bound holds. Also $\sum_\sigma a_\sigma=2H$, so the first condition is automatic for $d\ge4LH$ and $\eta=1/2$. We do not assume a lower bound on the polynomial discriminant. The second condition can fail, for instance when $\ln V_L-Cd$ exceeds the available entropy. It is an additional hypothesis.

For a prime reduction there are two options. One can check (1) at $x$ itself without any injectivity assumption. Alternatively, check (1) at $\beta$ and require only that the labeled binary partition survives reduction through width $j$. Then $Q_j(x)=Q_j(\beta)$ and $Q_k(x)\le Q_k(\beta)$ by conditional Jensen. A sufficient condition for that partition to survive is $j^d e^{jH}<p$, by taking the norm of any nonzero word difference.

## The entropy increments at the two ends

For $m\ge d$,

~~~math
                H_m(y)\le H_m(\beta)\le \ln V_m+2d.                \tag{4}
~~~

Indeed, take real embedding coordinates and use real and imaginary parts at one member of each complex pair. Let $W_m$ have as columns the embedded powers through $m-1$. Add independent uniform noise on the centered fundamental parallelepiped of $W_d\mathbb Z^d$ to the embedded sum. Its differential entropy becomes $H_m(\beta)+\ln|\det W_d|$ since the translates have disjoint interiors. The covariance is
$W_mW_m^{\mathsf T}/4+W_d W_d^{\mathsf T}/12\preceq W_mW_m^{\mathsf T}/3$.
Bound differential entropy by the sum of the scalar Gaussian bounds, using $\sum_{i<m}|\sigma\beta|^{2i}/3$ as an upper bound for each corresponding variance. Since $`|\det W_d|=2^{-r_2}\sqrt{|\mathop{\mathrm{disc}}P|}`$ for $r_2$ complex pairs, the constant per coordinate is at most $\tfrac12\ln(2\pi e/3)+\tfrac12\ln2<2$.

For integers $r\ge1$ the geometric sums give exactly

~~~math
       \ln\frac{V_{rm}}{V_m}
       =(r-1)mH+\frac12\sum_\sigma
                       \ln\sum_{h=0}^{r-1}e^{-2hm a_\sigma}.          \tag{5}
~~~

At $m=j$, $r=b$, each embedding in (1) contributes at least $\tfrac12\ln b-1$ to the additional term. At $m=L$, $r=2$, each contributes at most $\tfrac12\ln2$.

Write $I_m(y)=H_m(y)-H_{m-1}(y)$, the mutual information about the first bit. This decreases with $m$ by independent addition. Let $F=C+4$. By (1), (4), (5) and $H_L(\beta)\ge H_L(y)\ge K_L(y)$,

~~~math
 \begin{aligned}
   I_j(y)&\ge\frac{H_L(y)-H_j(y)}{L-j}
             \ge H+2F d/L,
   \\ I_k(y)&\le I_k(\beta)
            \le\frac{H_k(\beta)-H_L(\beta)}{L}
             \le H+F d/L .
 \end{aligned}                                                       \tag{6}
~~~

The first inequality in the second line uses data processing. It is important that the upper estimate is available at the unit even when the observed count is modular.

## A conditional estimate without a logarithm

For any of these readings and $j\le k$ put $u=(1+U_j)/2$, $v=(1+U_k)/2$. Then $v=\mathbb E[u\mid Y_k]$. The information difference is the mean binary relative entropy between parameters $u$ and $v$, as in [the conditional variance identity (4)](the-cumulative-loss-of-information-about-the-first-bit.md#from-rational-counts-to-a-conditional-variance). In fact

~~~math
             I_j-I_k\le\sqrt{Q_j-Q_k}.                              \tag{7}
~~~

To prove this, let $s^2=\mathbb E[(u-v)^2\mid Y_k]$. Given $Y_k$, Jensen for the logarithm under the probability with density $u/v$ gives

~~~math
     \mathbb E[u\ln(u/v)\mid Y_k]
          \le v\ln(1+s^2/v^2)\le s .
~~~

Use $\ln(1+x^2)\le x$ for $x\ge0$. Apply the same argument to the complements. At $v=0,1$ the divergence vanishes. Now $2\mathbb E s\le2\sqrt{\mathbb E s^2}=\sqrt{Q_j-Q_k}$. Equations (6) and (7) imply (2).

Writing $\Delta=Q_j-Q_k$, we also have

~~~math
   I_j-I_k\le\tfrac43(Q_j-Q_k)
                    +\sqrt{\Delta\Pr(|U_k|>1/2)}.                          \tag{8}
~~~

On $|U_k|\le1/2$, use $D_{\rm KL}(u\Vert v)\le(u-v)^2/[v(1-v)]$ and $v(1-v)\ge3/16$. On the remaining event use the conditional bound $2s$ from (7) and Cauchy–Schwarz.

In particular writing $p_0=\Pr(|U_k(y)|>1/2)$, (6) and (8) give

~~~math
         \Delta\gg \frac{(F d/L)^2}{F d/L+p_0}
~~~

by using the larger term on the right of (8). The binary divergence against a fair bit is at least half the squared posterior sign mean by convexity. Hence $p_0\le4Q_k(y)\le8I_k(y)\le8(H+Fd/L)$, which already proves (3) for $A=1$ since $F\ge1$.

## Removing the rare extreme predictions

Use the [polynomial entropy test (8)](../2026-12-20/predicting-the-first-binary-digit-to-every-fixed-order.md#interpolating-an-entropy-test) for the contracting embeddings of $\beta$. We record exactly how the error depends on the actual information. For each fixed integer $A\ge2$ there is a random variable $g$ with

~~~math
    \mathbb E|g|^{2A}\ll_A H^A,\qquad
    \mathbb E(U_k(\beta)-g)^2
             \le 4(I_k(\beta)-H)+O_A(H^A).                          \tag{9}
~~~

Indeed, as in [the return to the ordinary sum](../2026-12-20/predicting-the-first-binary-digit-to-every-fixed-order.md#returning-to-the-ordinary-sum), adjoin all the independent signs beyond the word. This does not change $I_k(\beta)$ or the posterior and determines the infinite contracting projection. Under the product of the enlarged observation law and a fresh fair sign $t$, the joint density ratio is $f=1+tU_k(\beta)$. The clipped test $q_1$ there satisfies $|q_1|\le1/2$, $\mathbb E|q_1|^{2A}\ll_A H^A$ under this product law, and

~~~math
       \mathbb E[f\ln(1+q_1)-q_1]=H+O_A(H^A).
~~~

The moment bound follows from the polynomial bounds through the unsmoothed endpoint in that proof. The inequality
$f\ln(f/(1+q_1))-f+1+q_1\ge(f-1-q_1)^2/4$
follows from the second derivative of $s\ln s$ on $[0,2]$. Projecting onto the odd part in $t$ gives (9) for $g=(q_1(1)-q_1(-1))/2$. This keeps the information term before applying any finite-width upper bound.

By conditional Jensen under reduction, (9) and (6),

~~~math
 \begin{aligned}
   \Pr(|U_k(y)|>1/2)
     &\le16\mathbb E(|U_k(\beta)|-1/4)_+^2
     \\ &\le32\mathbb E|U_k(\beta)-g|^2
             +32\mathbb E(|g|-1/4)_+^2
     \\ &\le128F d/L+O_A(H^A).
 \end{aligned}
~~~

Substitution in the estimate following (8) proves (3), again using $F\ge1$. For $j\le dH^{-a}$ choose $A>a$. Then $H^A=o(d/L)$, so $p_0\le129F d/L$ eventually and the implied constant in the linear bound can depend on $b$ alone.

## Consequence for the cumulative test

For example, fix $D\ge1$ integral and $T=2b/D$. For all sufficiently large bit lengths let $j=\lfloor n/D\rfloor$ and choose a minimizing pair for the [two-width test](the-cumulative-loss-of-information-about-the-first-bit.md#the-exact-threshold-in-the-longer-width). Since $\lfloor Tn\rfloor\ge2bj$, additional positions can only increase the tested loss. On any set of bit lengths where one such minimizer admits the hypotheses above, its contribution through $N$ is at least a constant times

~~~math
                 \sum_{n\le N}\frac{d_n^2}{n^2},
~~~

where the sum is restricted to that set and $d_n$ is the degree of the chosen unit. For each fixed integer $A\ge1$ the summands may be increased to $(d_n/n)^2/(d_n/n+H^A)$ up to a constant depending on $A,b,D$ on sequences with $H\to0$. In particular, if also $j\le d_n H^{-a}$ for some fixed $a$, this gives $d_n/n$ after discarding finitely many lengths. Thus in the latter range, degrees tending to infinity on a set of positive upper logarithmic density would suffice for the superlogarithmic test. This assertion requires (1) for the selected inputs. Establishing it for those minimizers remains open.
