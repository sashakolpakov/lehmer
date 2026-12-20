# Shannon entropy in the comparison of opposite binary words

We can extend the [coefficient law on spaced samples](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#using-more-than-half-of-the-sample) by averaging the log probability of the output actually observed. We prove the needed Shannon entropy bound for the same sample. The key is that two biased words coupled through their common sum each keep their product law separately.

Use the notation and hypotheses of that law. In particular $K$ is a uniform $k$-set with gaps greater than $h$ on a line or circle of $n$ sites, $hk/n\le1-\delta$ for fixed $\delta>0$, and $M/k\to\rho>0$. We work at the lifting unit with $M=nH$, $H=\ln M(\beta)\to0$ and $d\ln(6n)=o(M)$. Let $f_K$ map a binary word on $K$ to its sum of powers and number of ones. The output size bound is

~~~math
                           \ln|\mathop{\mathrm{im}} f_K|\le M+o(k).
~~~

Write $\mathcal H(v)=-v\ln v-(1-v)\ln(1-v)$.

## A larger fraction of the sample

For $1/2<r<1$ define

~~~math
          v_r=\frac{1-\sqrt{2r-1}}2,\qquad z=\frac{r}{2(1-r)} .
~~~

If $\rho\le\mathcal H(v_r)$, the [limits (2) and (3)](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#the-two-generating-functions) hold at $z,r$. In particular the count of separately successful subsets with size near $rk$ has log per site

~~~math
                  \mathcal H(r)-(\rho-r\ln2)_+                        \tag{1}
~~~

as the relative window shrinks. For any fixed tolerance and sufficiently small fixed positive window the exceptional probability is exponentially small in $k$.

Take the prime formulation with $b$ bits needed to label the binary sums. If growth fails, on the same sequence of primes one can take $k$ nearest to $b/r$, so $\rho=r\ln2$. The full exponential rate $\mathcal H(r)$ holds all the way to the unique root

~~~math
             \boxed{\displaystyle
                    \mathcal H(v_{r_*})=r_*\ln2,\qquad
                          r_*=0.69564665\ldots .}                    \tag{2}
~~~

Indeed the left side decreases continuously from $\ln2$ to zero on $[1/2,1]$, while the right side increases. For $1/2<r<1$, $\mathcal H(v_r)>-\ln r$ by strict Jensen applied to the two probabilities $v_r,1-v_r$, whose sum of squares is $r$. Thus this improves the range from the positive-correlation collision estimate. Choosing the exclusion fraction $hk/n$ as close to one as desired allows a minimum gap arbitrarily close to $`r_* n/b`$ from below. These are limits through fixed fractions, with unused positions allowed in $K$.

## A finite entropy inequality for negative correlation

Let $f$ be any function on the fair binary cube with $S$ values in its image. Write $A_f(c)$ for the probability of equal values on two fair words with independent coordinate pairs and correlation $c$ between the two signs in each coordinate. Given a fair word $X$, flip each bit independently with probability $v\in(0,1/2)$ to form $X'$. Put

~~~math
          L=\mathsf H(f(X')\mid X),\qquad
          0\lt w<1,\qquad c=-w(1-2v)^2 .
~~~

Then

~~~math
        \boxed{\displaystyle
          \ln A_f(c)\ge-\ln S-\frac{2w}{1-w}(\ln S-L).}            \tag{3}
~~~

To prove it write $g_y(X)=\Pr(f(X')=y\mid X)$, $p_y=\mathbb E g_y$ and $\mu$ for uniform cube measure. Let $\mu_y$ have density $g_y/p_y$ relative to $\mu$, and set $D_y=D(\mu_y\Vert\mu)$. For $a=1-w$ Jensen gives

~~~math
       \ln\|g_y\|_a=\frac1a\ln\left(p_y\mathbb E_{\mu_y}g_y^{a-1}\right)
                     \ge\ln p_y-\frac{w}{1-w}D_y .
~~~

Apply the [two-function reverse inequality (3)](typical-ternary-returns-and-joint-equations-on-overlapping-masks.md#a-finite-comparison-for-any-partition) to $g_y$ on a pair with correlation $-w$. Noise on each word multiplies the correlation by $(1-2v)^2$ in total. Consequently

~~~math
 \begin{aligned}
     A_f(c)&\ge\sum_y\|g_y\|_a^2
          \ge S^{-1}\left(\sum_y p_y e^{-wD_y/(1-w)}\right)^2
       \\ &\ge S^{-1}
                  \exp\left(-\frac{2w}{1-w}\sum_y p_yD_y\right).
 \end{aligned}
~~~

Finally $\sum_y p_yD_y=\mathsf H(f(X'))-L\le\ln S-L$. This proves (3).

## The conditional entropy on a spaced set

For each $K$, use $f_K$ in the preceding experiment at a fixed $v\in(0,1/2)$, and denote its conditional entropy by $L_K$. For each $\epsilon>0$,

~~~math
        \boxed{\displaystyle
             \Pr\big\{L_K<\min(k\mathcal H(v),M)-\epsilon k\big\}
                                     \le e^{-c_\epsilon k}.}          \tag{4}
~~~

The opposite upper bounds follow from the entropy of the flips and the size of the image, with $o(k)$ error. We prove the lower bound.

Otherwise on a subsequence the exceptional sets form a family $\mathcal B$ of relative size $e^{-o(k)}$ among the allowed $k$-sets. Take $K$ uniform on $\mathcal B$. Given $K$ take independent fair signs $\sigma_i$ recording $1-2X_i$. Given $K,\sigma$ we can read the flips $B_i$ using

~~~math
                    \sum_{i\in K}\sigma_i B_i(\beta^i,1)
~~~

instead of $f_K(X')$, since they differ by a known translation. Draw the reading with its actual probability for independent bits of bias $v$. Conditional on this reading, draw two independent copies $B,C$ from that same conditional law of the bits. Each copy by itself has the original independent law given $K,\sigma$.

Order the positions uniformly and let $W$ be the word of positions and symbols $(\sigma_i,B_i,C_i)$. Write $L_j^{\rm pos}$ for the number of allowed $j$-sets, and $\overline L$ for the mean of $L_K$ over $\mathcal B$. The exact entropy identity up to the log relative size of $\mathcal B$ is

~~~math
     \mathsf H(W)=\ln(k!L_k^{\rm pos})+
                    k\ln2+2k\mathcal H(v)-\overline L-o(k).          \tag{5}
~~~

Indeed given $K,\sigma$ the pair entropy is twice the original entropy minus the entropy of the common reading.

Use the [block estimate (7)](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#tilting-and-the-block) with scalar values $\sigma_i(B_i-C_i)\beta^i$. Its hypotheses hold by (5), since the entropy is at least $k\ln n-O(k)$, the alphabet is fixed, the order exchangeable, and the total value is zero. Use a prefix $P$ of full letters, then a block, then a suffix of length $j$, with $k-j$ an arbitrarily small fraction of $k$. Given $P$, call site $i$ active if at least one next letter there with $B_i\ne C_i$ has probability at least $\alpha/n$. Write $U=U(P)$ for the set of active sites. The mutual information of the block and suffix given $P$ is at least

~~~math
                             H\,\mathbb E|U|-\xi k                  \tag{6}
~~~

for fixed arbitrarily small $\alpha,\xi>0$ with the block parameters chosen afterwards. The scalar rank is exactly the indicator of activity.

### Why bias survives the prefix

For the suffix upper bound the $B$ bits cost at most $j\mathcal H(v)$, by subadditivity and their unconditional marginals. At inactive sites the $C$ bits agree with $B$ except with total expected number of exceptions at most $8\alpha j$. Encoding this error pattern costs $O(k\alpha\ln(1/\alpha))$ by concavity. At active sites we need to charge $\mathcal H(v)$ per site even though the choice of $U$ depends on the prefix.

Write $I_l$ for the position in slot $l$, $a_0$ for the prefix length, and $\mathcal I$ for the full ordered position word. For suffix slots define $q_l=\Pr(C_{I_l}=1\mid P,I_l)$. Then

~~~math
        \sum_{l\ {\rm in\ suffix}}\mathbb E
           D(\mathop{\mathrm{Bern}}(q_l)\Vert\mathop{\mathrm{Bern}}(v))
                            \le 3a_0\ln 2 .                          \tag{7}
~~~

Indeed $C$ has product law given $\mathcal I$, and the prefix symbols have conditional entropy at most $3a_0\ln2$ given $\mathcal I$. Independence gives the upper bound on the sum of marginal mutual informations with $P$ conditioned on $\mathcal I$, by the chain rule. Conditioning on $(P,I_l)$ in place of $(P,\mathcal I)$ only decreases the averaged divergences by convexity. This proves (7).

By Pinsker and Cauchy–Schwarz, the sum of $\mathbb E|q_l-v|$ is $O(\sqrt{k a_0})$. Since the event $I_l\in U$ is known from $(P,I_l)$, the active bits cost at most

~~~math
                \mathcal H(v)\,\mathbb E\sum_{l\ {\rm in\ suffix}}
                              \mathbf1_{I_l\in U}
                         +O_v(\sqrt{k a_0})
~~~

in conditional entropy. Use the tangent line to $\mathcal H$ at $v$ and drop other conditioning for this upper bound. The sign symbols cost at most $j\ln2$.

### Averaging the number of active positions

For $0<\theta\le1$ the [weighted spacing estimate (4)](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#concentration-of-the-positions) with $f_i=\mathbf1_{i\in U(P)}$ gives

~~~math
 \begin{aligned}
     \mathsf H(\mathcal I_{\rm suffix}\mid P)
           +\theta\,\mathbb E\sum_{l\ {\rm in\ suffix}}\mathbf1_{I_l\in U}
      \le \ln(j!L_j^{\rm pos})+\theta\frac jn\mathbb E|U|
                            +O_\delta(\theta^2 k+\ln k).
 \end{aligned}
~~~

The position entropy here is at least $\ln(j!L_j^{\rm pos})-O_\delta(k-j+1)-o(k)$. Indeed the full position entropy is $\ln(k!L_k^{\rm pos})-o(k)$, and giving all preceding positions and prefix symbols costs at most $(k-j)\ln(8n)$. Use the same ratio of the two position counts as in the [suffix estimate](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#charging-the-suffix). Thus the expected number of active suffix positions is at most

~~~math
               \frac kn\mathbb E|U|+
                 O_\delta(\theta k+(k-j+1+\ln k)/\theta)+o(k)/\theta .
~~~

Here it is essential to use the entropy of the positions alone to control the loss before dividing by $\theta$.

Now upper bound $\mathsf H(W)$ by charging the prefix and block at most $(k-j)\ln(8n)$, the suffix positions at most $\ln(j!L_j^{\rm pos})$, and the suffix symbols as above. Subtract (6). Compare with (5) and put $u=\mathbb E|U|/n$. We obtain

~~~math
           \overline L\ge (1-u)k\mathcal H(v)+uM
                                  -\text{error}.
~~~

The error divided by $k$ can be made arbitrarily small. First take $\theta$ small, then $\alpha,\xi$ small and $k-j$ sufficiently small relative to $\theta k$, then take large inputs on the extracted subsequence. The right side before the error is at least $\min(k\mathcal H(v),M)$. This contradicts the definition of $\mathcal B$ and proves (4).

## Applying the inequality

If $\rho<\mathcal H(v_r)$ choose $v<v_r$ close enough that $\mathcal H(v)>\rho$. Then $w=(2r-1)/(1-2v)^2<1$. By (4), except with exponentially small probability, $`\ln|\mathop{\mathrm{im}} f_K|-L_K`$ is at most any prescribed positive multiple of $k$ for sufficiently large inputs. Apply (3) and the exact identity

~~~math
                        A_{f_K}(1-2r)=(1+2z)^{-k}F_K(z)
~~~

to obtain the lower estimate $\ln F_K(z)\ge k\ln(1+2z)-M-\epsilon k$ for any fixed $\epsilon>0$. At equality $\rho=\mathcal H(v_r)$ approximate $r$ from below and use monotonicity in $z$. In this range $\ln(1+2z)>\ln2>\rho$. The [fractional moment upper bound (5)](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#a-fractional-moment-on-the-same-sample) applies at every fixed positive argument. The two-sided tilt and Hölder argument there now prove (1).

This proves a coefficient estimate in a window. It leaves open whether the same rate can persist up to $r=1$ or be contradicted at some fixed $r$ already covered by (2).
