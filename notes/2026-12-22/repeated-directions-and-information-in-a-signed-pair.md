# Repeated directions and information in a signed pair

In the [signed pair experiment](the-first-drop-after-replacing-single-powers-by-signed-pairs.md#one-experiment-in-the-prime-cycle), even a repeated ordinary direction forces a gain. More generally, any uncertainty about a fresh bit **in a local part of the noise** forces a gain, provided many such parts can be sampled independently. For powers reducing from a unit we can use the uncertainty in the entire ordinary experiment, whatever the number of additional signed pairs.

## The experiment and a lower bound

Let $`y_0,\ldots,y_{n-1}`$ be a list in a finite abelian group. Use independent Poisson counts of ordinary and signed-pair samples of means $a\gt0$ and $b\ge0$. Each ordinary weight uses a uniform index. Each signed pair has weight $`y_i\pm y_j`$ for independent uniform indices and a fair sign. All draws are independent, with repetitions allowed. Reveal the lists including all directions and signs. Each sampled weight carries one independent fair bit. Let $Z$ be the resulting sum.

Write $g(a,b)$ for its mean entropy given the lists, in bits. Its partial derivatives $`j_1,j_2`$ are the mean information about a fresh ordinary bit and a fresh signed-pair bit respectively, after including that weight in the sum and revealing its label. At $b=0$ take the right derivative. These formulas follow by differentiating the independent Poisson probabilities, since the entropy is bounded by the number of samples.

Put $\lambda=a/n$. Uniformly in $b$ and the list, for $0\lt\lambda\le1$,

~~~math
 \boxed{\displaystyle
       j_2-j_1\ge\left(1-\frac{1-e^{-\lambda}}{\lambda}\right)j_1
                             -O(a^{-1/2}).}                          \tag{1}
~~~

In particular, along the [moving half-bit transition](following-the-half-bit-transition-while-replacing-ordinary-weights.md#the-half-bit-equation-as-a-maximum), $`j_1=1/2`$ and the derivative of the optimized entropy there satisfies

~~~math
      E'(b)=j_2-j_1\ge \lambda/4-O(\lambda^2+a^{-1/2}).
~~~

The coefficient in (1) comes from the exact binomial law within one direction.

## Revealing the local sum

Take fresh independent uniform indices $i,j$ and fair bits $A,B$. Set $X=(-1)^A$, $T=(-1)^B$. Denote the enlarged observation, including all labels and the two test indices, by $Y$. Its sum is $`Z+Ay_i+By_j`$. Put

~~~math
 f(z)=1-h_2((1-z)/2),\qquad
 U=\mathbb E[X\mid Y],\quad V=\mathbb E[T\mid Y],\quad
 W=\mathbb E[XT\mid Y],\quad V_*=\mathbb E[T\mid Y,X],
~~~

where $`h_2`$ is the binary entropy. Thus $`\mathbb E f(V_*)=j_1`$. The [parity identity](the-first-drop-after-replacing-single-powers-by-signed-pairs.md#a-derivative-with-a-nonnegative-correction) gives

~~~math
 \begin{aligned}
 j_2-j_1 &= \mathbb E[f(V)-f(W)],
 \\ D&:=\mathsf I(X;T\mid Y)=j_1-\mathbb E f(V)\ll a^{-1/2}.
 \end{aligned}                                                       \tag{2}
~~~

Indeed revealing the parity leaves one fair bit in the signed direction, up to a known translation. The joint information of $A,B$ is both $`j_2+\mathbb E f(W)`$ and $`j_1+\mathbb E f(V)`$. The loss is exactly $`D=-\partial_a j_1`$, by Poisson differentiation of the ordinary test information. It is at most the total variation distance from an ordinary Poisson count to its translate by one, since conditioned on the count all ordinary draws are still independent and uniform. This distance is the maximal atom by unimodality, giving the bound.

We use

~~~math
           f(uv)\le u^2 f(v)\qquad (|u|,|v|\le1).                   \tag{3}
~~~

This follows by integrating the series for $`\mathop{\mathrm{arctanh}}(v)/\ln2=f'(v)`$, which gives only even powers of degree at least two with nonnegative coefficients. Use continuity at the endpoints.

Fix $i$ and split the background into independent local and remaining lists, with sums $`Z_L,Z_R`$. The split may depend on $i$, independently of the second index $j$ and of all bits. Below we use independent Poisson lists for the two parts, whose union is the original experiment. Include any extra labels specifying the split in $Y$. These are sampled independently of the hidden bits given the original labels, so (2) still holds.

In addition to the labels reveal the two sums $`Z_L+Ay_i`$ and $`Z_R+By_j`$ separately. The posterior means of the two signs now come from independent experiments at fixed $i$. Hence the parity information in $Y$ is bounded by

~~~math
       \mathbb E f(W)\le \frac1n\sum_i
              \mathbb E[U_L^2\mid i]\,J_{R,i},                     \tag{4}
~~~

where $`U_L`$ is the posterior mean of $X$ in the local observation and $`J_{R,i}`$ is the information about $B$ in the remaining observation, averaged also over $j$. This follows by data processing and (3).

Take all ordinary occurrences at $i$ as the local list. If their count is $m$, reveal the exact integer sum $S$ of their bits and $A$, a possible further refinement. The mean of $X$ conditional on $S$ is $1-2S/(m+1)$ by exchangeability, with second moment $1/(m+1)$ since $S$ is binomial. Consequently

~~~math
           \mathbb E[U_L^2\mid i]\le
                  \mathbb E\frac1{m+1}=\frac{1-e^{-\lambda}}\lambda .
~~~

This holds even if distinct integer counts give the same group reading. The background in $`J_{R,i}`$ is that of the original experiment conditioned on no ordinary occurrences at $i$. If $`L_0`$ is the fraction of empty ordinary positions and $J$ the fresh ordinary information averaged over the test index at fixed background lists, then

~~~math
 \frac1n\sum_i J_{R,i}=e^\lambda\mathbb E[L_0 J]
        \le j_1+ e^\lambda\sqrt{e^{-\lambda}(1-e^{-\lambda})/n}.
~~~

Indeed the occupation indicators are independent and $0\le J\le1$. The last error is $O(\sqrt a/n)=O(a^{-1/2})$ for $\lambda\le1$. Insert this estimate in (4) and then (2) to obtain (1).

## Independent local pools

Split the background into finitely many independent pools by assigning each possible weight label its own Poisson process, with further independent Poisson splitting allowed. Fix a deterministic selection of pools for each test position $i$. Each pool may occur in the selections for at most $\delta n$ indices, $0\lt\delta\le1$. Selections may overlap. For example, choose an interval of $l$ consecutive sites around each test, using circular indexing. In each selection include all ordinary draws there and all signed pairs **touching** the interval. This works with $\delta=\min(1,2l/n)$ when the intervals are translates of one another.

Call the selected sum $`Z_{L,i}`$. When the test is $i$, let $`U_L`$ be the posterior mean of $X$ given $`Z_{L,i}+Ay_i`$ and the selected labels. Write

~~~math
              r=\mathbb E[1-U_L^2],
~~~

including the uniform choice of $i$. This is the mean squared error for estimating the sign in the local experiment. For every $0\lt\epsilon\lt1$,

~~~math
 \boxed{\displaystyle
    j_2-j_1\ge(1-\epsilon)r j_1
                         -C_\epsilon(a^{-1/2}+\delta).}             \tag{5}
~~~

The term $a^{-1/2}$ in (5) may be replaced by $`D=-\partial_a j_1`$. The other error depends on the share of tests using any one pool. There is no restriction on how many samples each pool contains. In particular, using a selection with far more than $\sqrt a$ ordinary occurrences is allowed.

### A posterior inequality

First, for any $0\lt\eta\lt1$,

~~~math
  j_2-j_1\ge (1-\eta)\mathbb E[(1-U_L^2)f(V_*)]-C_\eta D.            \tag{6}
~~~

To prove this let $`d_Y`$ be the mutual information between $X,T$ under the posterior at $Y$, so $`\mathbb E d_Y=D`$. Pinsker applied to $T$ after specifying $X$ gives

~~~math
 \mathbb E[(V_*-V)^2\mid Y]\le 2\ln(2)d_Y,\qquad
 (W-UV)^2\le (1-U^2)\,2\ln(2)d_Y.
~~~

The second inequality uses $`W-UV=\mathbb E[(X-U)(V_*-V)\mid Y]`$. The divergence of the joint posterior from the product of its marginals dominates that on their parity images by data processing. Consequently

~~~math
        f(W)\le f(UV)+f'(UV)(W-UV)+d_Y.
~~~

Here the tangent error is the binary divergence between the laws of means $W$ and $UV$ in sign coordinates. At $`|UV|=1`$ we have $W=UV$, so the linear term is taken to be zero. To use a bounded derivative, first apply this calculation after multiplying $T$ by an independent sign of fixed mean $c\in(0,1)$. This replaces $`V,V_*,W`$ by $`cV,cV_*,cW`$, with the old $`d_Y`$ still an upper bound. Also $\mathsf I(X;XT\mid Y)$ can only decrease under the multiplication. As $`\mathsf I(X;XT\mid Y)=j_2-j_1+D`$, applying (2) to the conditional entropy difference for this new sign yields

~~~math
                 j_2-j_1\ge \mathbb E[f(cV)-f(cW)]-D.
~~~

Indeed the new difference is the mutual information of $X$ with the new parity given $Y$, less that of $X$ with the new sign given $Y$.

For any small $\rho\gt0$ fix $c$ sufficiently near one that $f(cz)\ge(1-\rho)f(z)$ throughout $[-1,1]$. The ratio is continuous after setting its value at zero to $c^2$, giving this uniform choice. We have $`|f'(cUV)|\le C_c |V|`$ and $`f(cV)\gg_c V^2`$. By (3), the tangent bound above, and Young's inequality applied to $`C_c |V|\sqrt{(1-U^2)d_Y}`$,

~~~math
         f(cV)-f(cW)\ge(1-\rho)(1-U^2) f(cV)-C_\rho d_Y.
~~~

Revealing the split into the selected and remaining sums as in (4) shows $`U=\mathbb E[U_L\mid Y]`$. In the expectation on the right we may therefore replace $1-U^2$ by $`1-U_L^2`$ for a lower bound, since $f(cV)$ is nonnegative and measurable given $Y$. Finally,

~~~math
             f(cV)\ge(1-\rho) f(cV_*)-C_\rho(V_*-V)^2
~~~

by Taylor's theorem about $`cV_*`$, the bounded second derivative on $[-c,c]$ and $`|f'(cV_*)|\le C_c |V_*|`$. Thus we can replace $f(cV)$ by $`(1-\rho)^2 f(V_*)`$ in the last expectation at an additional cost $`O_\rho(D)`$. Taking $(1-\rho)^3\ge1-\eta$ proves (6).

### Averaging the local uncertainties

Fix the full background labels and realized bits, denoted together by $\mathcal B$. For each $i$ put

~~~math
  R_i=\mathbb E[1-U_L^2\mid\mathcal B,i],\qquad
  R=\frac1n\sum_i R_i,\qquad J_*=\mathbb E[f(V_*)\mid\mathcal B].
~~~

The first expectation averages just $A$. The quantity $`V_*`$ uses the observation after removing $`Ay_i`$ and hence depends only on $\mathcal B,j,B$. In particular

~~~math
     \mathbb E[(1-U_L^2) f(V_*)]=\mathbb E[R J_*],\qquad
       \mathbb E R=r,\qquad \mathbb E J_*=j_1 .
~~~

Each $`R_i`$ is a function of only its selected pools, including their realized bits. We have

~~~math
             \mathop{\mathrm{Var}}R\le
                  \frac\delta n\sum_i\mathop{\mathrm{Var}}R_i
                    \le\delta r.                                    \tag{7}
~~~

Indeed reveal the independent pools in any fixed order. The martingale increment for $`R_i`$ vanishes at each pool it does not use. In the sum at any step Cauchy–Schwarz thus costs at most $\delta n$. Sum the expected squares over steps by orthogonality and divide by $n^2$. Since $`0\le J_*\le1`$, we conclude that

~~~math
          \mathbb E[R J_*]\ge r j_1-\sqrt{\delta r j_1}
                      \ge(1-\eta)r j_1-\delta/(4\eta).              \tag{8}
~~~

Together with (6) and (2), choosing $\eta$ small enough gives (5).

## Ordinary powers at a unit

Use $`y_i=\beta^i`$ for a nontorsion algebraic unit of degree $d$ and log Mahler measure $H\le1/1000$, or $`y_i=x^i`$ for its reduction at an $n$-bit prime provided

~~~math
                         d\ln(20n)+nH\lt(n-1)\ln2.
~~~

The preceding information identities apply to native readings as well, since each fixed list gives only finitely many outcomes. Fix $0\lt\epsilon\lt1$. Assume $0\lt a/n\le1/2$, and let $`r_{\rm ord}(a)`$ be the mean conditional variance of a fresh ordinary sign under **all ordinary noise** of mean $a$ with no signed pairs. Uniformly for $b\ge0$ we have

~~~math
 \boxed{\displaystyle
    j_2(a,b)-j_1(a,b)
        \ge (1-\epsilon)r_{\rm ord}(a)\,j_1(a,b)
                -C_\epsilon\left[a^{-1/2}
                 +\left(\frac{d\ln(2d+2a)}{\sqrt a}\right)^{2/3}\right].}
                                                                    \tag{9}
~~~

In particular the error tends to zero at fixed $\epsilon$ if $a/(d\ln(2d))^2\to\infty$. One may bound $`r_{\rm ord}(a)`$ below by $`(1-j_1(a,0))^2`$. Indeed $`h_2((1-z)/2)\le\sqrt{1-z^2}`$ for $`|z|\le1`$, and Cauchy–Schwarz gives the claim. To see the scalar inequality, the difference of the right side and the left side vanishes at zero and one. On $(0,1)$ the sign of its derivative is the sign of $`\mathop{\mathrm{arctanh}}(z)\sqrt{1-z^2}/z-\ln2`$, which changes just once from positive to negative since $t/\sinh t$ decreases for $`t=\mathop{\mathrm{arctanh}}(z)\gt0`$.

To prove (9), split the word by repeated midpoint cuts into $s$ intervals with $s$ a power of two, $1\le s\le a$. For a test in an interval select exactly the ordinary draws there. This gives $\delta\le 2/s$ in (5). Write $r$ for the resulting mean variance. The loss of information in passing from this local observation to the full ordinary observation is at most

~~~math
              C d\ln(2d+2a)\sqrt{s/a}.
~~~

Indeed use the [cut derivative (5)](localization-of-the-posterior-for-ordinary-powers.md#smoothing-the-loss-at-one-position) at rate $a/n$ and sum the length-weighted bounds over levels. At depth $`j\lt\log_2 s`$ each interval has mean comparable to $a/2^j$, giving a geometric sum. By conditional expectation, $`r_{\rm ord}(a)-r`$ is the mean squared change of posterior sign means, since the larger observation adds independent noise given the labels. Pinsker thus bounds this difference by $2\ln2$ times the same information loss.

Put $L=d\ln(2d+2a)/\sqrt a$. If $L\ge1$ the estimate follows directly from (2) and $`0\le r_{\rm ord},j_1\le1`$. Otherwise take $s$ the largest power of two at most $L^{-2/3}$, which is at most $a$. Both $L\sqrt s$ and $1/s$ are $O(L^{2/3})$, proving (9) by (5). The use of the prime-to-unit comparison here is confined to ordinary draws. There is no need to transfer the signed-pair experiment to a larger ring.

For instance at a half-bit point $`j_1(a,b)=1/2`$ a vanishing gain with $a/(d\ln(2d))^2\to\infty$ forces $`j_1(a,0)\to1`$. The same phenomenon in (5) forces the mean variance to vanish even for selections containing signed pairs whenever $a\to\infty$ and $\delta\to0$. Thus in a sharp mixed transition the ordinary samples by themselves must permit asymptotically reliable prediction of a fresh bit at that same ordinary mean. The bounds leave open such a transition when the ordinary mean is sufficiently far below its own crossing. They do not give a fixed margin for exponential growth.
