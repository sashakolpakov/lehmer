# The window for compression and separation at the square

## Two sample sizes at the same input

Fix a prime $p$, a nonzero $x\bmod p$ and a width $n$. Draw $k$ positions independently and uniformly from $[0,n)$, with replacement. Each draw supplies a separate bit, even at a repeated position. For a list $D=(i_1,\ldots,i_s)$ put

~~~math
    W_y(D)=\left\{\sum_{j=1}^s b_j y^{i_j}\bmod p:
                                    b_j\in\{0,1\}\right\}.
~~~

At a fixed $0<\beta<1$ compare

~~~math
 \begin{aligned}
      a_k&=\Pr\{|W_x(D)|\le 2^{\beta k}\}
                                    &&\text{on }k\text{ draws},
      \\ b_K&=\Pr\{|W_{x^2}(D)|=2^K\}
                                    &&\text{on }K\text{ draws}.
 \end{aligned}
~~~

These are marginal probabilities. No assumption is made about how the experiments are coupled. The prime, multiplier and width must be the same. They may vary as $k,K$ increase.

**Theorem.** Let $h=\ln2$. Define

~~~math
 R_\beta=
 \begin{cases}
      2\beta,& 0<\beta\le1/(2h),
      \\ 2v/h,& 1/(2h)<\beta<1,\quad
                  -\ln v-1+v=(1-\beta)h,\quad 1/2\lt v<1 .
 \end{cases}                                                         \tag{1}
~~~

For any $\epsilon>0$, if $K\ge(R_\beta+\epsilon)k$, then for all sufficiently large $k$,

~~~math
                  \boxed{\min(a_k,b_K)\le e^{-c_{\beta,\epsilon} k}}
                                                                         \tag{2}
~~~

with a positive constant independent of the input. For $\beta=9/10$,

~~~math
                    R_{9/10}=1.94006024996\ldots .
~~~

In particular on any one input, two sizes at which the [joint success probability](the-zeros-of-a-polynomial-counting-exact-subset-sums-at-the-square.md#a-single-series-from-independent-draws) is subexponentially large can differ by a factor of at most $1.940061$ eventually. This excludes two sizes a factor of two apart. It leaves open an exponential bound at a single size and allows the maximizing input to change with size.

The proof gives a finite inequality even for approximate separation. We show below why, for that version, no ratio smaller than $2\beta$ can work if uniform exponential growth fails.

## A normalized collision probability

Write $\mu_{y,D}$ for the sum law using fair independent bits on $D$, and define

~~~math
 C_y(D)=2^{|D|}\sum_z\mu_{y,D}(z)^2,\qquad L_y(D)=\ln C_y(D).
~~~

Then $0\le L_y(D)\le |D|h$, with zero exactly for distinct sums. By Cauchy–Schwarz $C_y(D)\ge 2^{|D|}/|W_y(D)|$. Inserting a single position increases $L_y$ by a number in $[0,h]$. Indeed replacing $\mu$ by $(\mu+\tau_v\mu)/2$ multiplies its squared norm by a factor between $1/2$ and one, by nonnegativity and convexity. In particular changing one position changes $L_y$ by at most $h$.

Put

~~~math
          B_K(\ell)=\Pr\{L_{x^2}(D)\le\ell\}
                         \quad\text{on }K\text{ draws},\quad\ell\ge0.
~~~

Thus $B_K(0)=b_K$. For $m=\lceil n/2\rceil$, $0<u\le K/(2k)$ and $B_K(\ell)>0$, we prove

~~~math
 \boxed{\begin{aligned}
 \ln a_k+(1-\beta)kh
      \ \le\ & k\ln(2m/n)+ k\Phi(u)+\ell
       \\ &+h\left(\sqrt{\tfrac K2\ln(1/B_K(\ell))}
                          +\tfrac12\sqrt K+\sqrt{2k}\,(u+1)\right),
       \\ \Phi(u)&=\max_{0\le z\le1}\{\ln(1+z)-uhz\}.
 \end{aligned}}                                                       \tag{3}
~~~

Use $\ln0=-\infty$. The first step compares an ordinary mean at $x$ to an ordinary mean at $x^2$. The next step controls that mean from information about a typical logarithm.

## Folding the full interval into two parity classes

Write $\mathbb E_{s,w}$ for expectation on $s$ independent uniform draws from $[0,w)$. Let

~~~math
     g(\xi)=1+\frac1m\sum_{i=0}^{m-1}\cos(2\pi \xi x^{2i}/p)
                        \qquad (\xi\bmod p).
~~~

With uniform $\xi$, Fourier orthogonality gives

~~~math
 \begin{aligned}
    a_k e^{(1-\beta)kh}
      &\le \mathbb E_{k,n} C_x
          \le (2m/n)^k\mathbb E_{k,2m} C_x
      \\ &=(2m/n)^k\mathbb E_\xi
             \left(\frac{g(\xi)+g(x\xi)}2\right)^k
       \le (2m/n)^k\mathbb E_{k,m}C_{x^2}.
 \end{aligned}                                                        \tag{4}
~~~

Indeed the normalized one-bit collision factor at frequency $\xi$ for position $i$ is $1+\cos(2\pi \xi x^i/p)$. Average over positions before taking the $k$-th power. Both half-interval averages are nonnegative and multiplication by $x$ permutes the frequencies, giving the last step by convexity. The possible extra position in the full interval costs only the reciprocal probability that all draws avoid it.

In the other direction, taking the sublist of $K$ squared draws with positions below $m$ gives the first $J$ entries of an independent uniform stream on $[0,m)$, with $J$ independently binomial of parameters $K,m/n$. By monotonicity under insertion,

~~~math
     \mathbb E L_{x^2}(\text{first }J)
        \le\mathbb E_{K,n}L_{x^2}
        \le \ell+h\sqrt{\tfrac K2\ln(1/B_K(\ell))}.                   \tag{5}
~~~

The last inequality is the bounded differences estimate. Indeed the successive differences of the conditional-mean martingale have conditional range of length at most $h$. Hoeffding's lemma and exponential Markov give lower tail $\exp(-2t^2/(Kh^2))$ at distance $t$ from the mean.

## Paying for the draws missed by a uniform stream

On $k$ draws from $[0,m)$ let $P$ be the independent uniform law and $Q$ the law with density $C_{x^2}/\mathbb E_P C_{x^2}$ relative to $P$. At step $j$ of $Q$ let $\pi_j$ be the next-position probabilities given its past, and put

~~~math
       d_j=\sum_{i=0}^{m-1}(\pi_j(i)-u/m)_+ .
~~~

Couple the draws of $Q$ to the stream in (5). Given the past, abbreviate $\pi=\pi_j$, $d=d_j$, $r_i=\min(\pi(i),u/m)$. At each trial of this step proceed as follows.

* With probability $d/(u+d)$, take an unmatched draw from the law $(\pi(i)-r_i)/d$ and finish the step. Omit this alternative if $d=0$.
* Otherwise read the next unused stream position $i$. With probability $m r_i/u$ take it as the draw and finish. On rejection repeat the trial.

The per-trial probability of finishing with $i$ is $\pi(i)/(u+d)$. Thus the constructed draws have law $Q$ and the probability of an unmatched draw is $d$. The expected number of stream entries used at this step is $u$, by summing the probability of requesting an entry at each trial. Its conditional second moment is at most $2(u+1)^2$, by the geometric trial count of mean $u+d$. These statements hold given the entire history before the step, since unused entries are still independent uniform.

Write $T$ for the total number of stream entries used, keeping $J$ independent of this construction. Orthogonality of the centered step counts gives $\mathbb E(T-uk)^2\le2k(u+1)^2$. The list drawn under $Q$ lies in the first $T$ entries together with the unmatched draws, as a sublist up to ordering. Each unmatched entry costs at most $h$, as does each stream position past $J$. Since $\mathbb E J\ge K/2\ge uk$,

~~~math
 \begin{aligned}
   \mathbb E_Q L_{x^2}
       &\le\mathbb E L_{x^2}(\text{first }J)
                +h\left(\mathbb E_Q\sum_j d_j+\mathbb E(T-J)_+\right),
   \\ \mathbb E(T-J)_+&\le\sqrt{2k}\,(u+1)+\tfrac12\sqrt K.
 \end{aligned}                                                        \tag{6}
~~~

Now subtract the entropy cost of the change of law. With $U$ the uniform law on the $m$ sites and $D$ relative entropy in nats, the chain rule gives

~~~math
       \ln\mathbb E_P C_{x^2}
        =\mathbb E_Q L_{x^2}-D(Q\Vert P)
        =\mathbb E_Q\left[L_{x^2}-\sum_j D(\pi_j\Vert U)\right].
~~~

For $`E=\{i:\pi_j(i)>u/m\}`$ let $z=U(E)$. By comparison with the law proportional to $`\exp(h\mathbf1_E)\,U`$,

~~~math
       h d_j-D(\pi_j\Vert U)
           \le\ln(1+z)-uhz\le\Phi(u).
~~~

Combining this with (4)–(6) proves (3).

## The ratio and the remaining interval

Direct maximization gives

~~~math
 \Phi(u)=
 \begin{cases}
     (1-u)h & uh\le1/2,
     \\ -\ln(uh)-1+uh & 1/2\le uh\le1,
     \\ 0 & uh\ge1.
 \end{cases}
~~~

Consequently $R_\beta/2$ in (1) is the unique positive $u$ with $\Phi(u)=(1-\beta)h$. For (2) one can decrease $K$ to $\lceil (R_\beta+\epsilon)k\rceil$, since exact separation is inherited by sublists. Take $u=K/(2k)$. If $b_K>0$, then $n\ge K$ since repeated positions prevent separation. Thus $k\ln(2m/n)=O_{\beta,\epsilon}(1)$. There is a fixed strict gap in the coefficient of $k$ between the two sides of (3) before adding the probability terms, which proves (2) by choosing $c_{\beta,\epsilon}$ small enough.

More generally (2) holds with $B_K(\eta k)$ replacing $b_K$ for sufficiently small fixed $\eta>0$ depending on $\beta,\epsilon$. Indeed $L_{x^2}$ is nondecreasing under insertion. Also $L_{x^2}\ge(K-n)h$ by the support bound, so positivity of $B_K(\eta k)$ still requires $n\gg_{\beta,\epsilon} k$. This proves the same assertion from (3).

Suppose uniform exponential growth fails. In the setting of the [independent-draw experiment](the-zeros-of-a-polynomial-counting-exact-subset-sums-at-the-square.md#a-single-series-from-independent-draws), one can then attain **every** ratio $0<R\le2\beta$ in the approximate version. More precisely, for each sufficiently large $k$ there is a choice of $k\le n\le k^2$, $n$-bit prime and multiplier of order above $p^{1/3}$ such that

~~~math
                 a_k=1,\qquad
               \mathbb E_{K,n} L_{x^2}=o(k),\qquad K=\lfloor Rk\rfloor.
                                                                         \tag{7}
~~~

Indeed choose nontorsion units retaining degree under squaring, of positive log measures $H\to0$, by the [degree-minimal construction](when-one-power-becomes-hard-to-detect-in-random-order.md#prescribing-the-scale-and-excluding-all-short-relations). With $\delta\downarrow0$ slowly set

~~~math
                     n=\lfloor(\beta-\delta)kh/H\rfloor .
~~~

For each fixed sufficiently small $H$ and $\delta>0$ with $\delta<\beta/2$, choose $k$ large enough for $k\le n\le k^2$, for a [large-order reduction](the-time-to-recover-the-additive-energy-of-ordinary-subset-sums.md#reduction-preserving-the-entire-pair-sumset) at this bit length, and for $d\ln(5k)\le\delta kh$ at degree $d$ of the unit. Let the choices of units and $\delta$ advance sufficiently slowly for these conditions to hold for all large $k$. The embedding count gives log support at most $nH+d\ln(5k)\le\beta kh$ on **every** list of $k$ draws, since each conjugate sum has modulus at most $k$ times the maximum modulus of a power in the interval. At the square, binary partitions on the interval transfer by the norm bound $2nH+d\ln n<\ln p$ for large $k$.

For a uniform $K$-subset the [largest-fiber theorem (2)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass) bounds the log largest fiber at the square by $`(Kh-2nH)_++o(k)=o(k)`$ in probability, since the log measure doubles. This bounds $L_{x^2}$ as well, by summing squares of fiber sizes. The expectation is $o(k)$ by boundedness after division by $k$. For independent draws, replacing repeats by unused positions costs at most $h$ per replacement in $L_{x^2}$, and the expected number of replacements is at most $\binom K2/n=o(k)$. Choosing the replacements uniformly among unused positions gives a uniform set by symmetry. This proves (7).

Thus for $\beta\le1/(2\ln2)$ the approximate-separation threshold in (1) is sharp under failure of uniform growth. For $\beta=9/10$ this argument gives the lower endpoint $1.8$ and the upper endpoint $1.94006024996\ldots$ for that threshold. Exact separation imposes a stronger requirement. Neither comparison yet rules out the same-size exact event at the exponential scale.

## The mean collision bound is sharp

Still assuming failure of uniform growth, fix **any** $R>0$ and put $K=\lfloor Rk\rfloor$. There are inputs in the same range of widths on which

~~~math
               \mathbb E_{K,n} L_{x^2}=o(k),\qquad
               \frac1k\ln\mathbb E_{k,n} C_x\longrightarrow\Phi(R/2).
                                                                         \tag{8}
~~~

Use the construction of (7) with $n=\lfloor Rkh/(2H)\rfloor$ and the choices advancing slowly enough that $d\ln(5n)=o(k)$. The argument for the square is unchanged. For the upper bound on the ordinary collision mean, start (4) directly at $\mathbb E_{k,n} C_x$, use the first inequality of (5) and apply (6) with $u=K/(2k)$. This gives the claimed upper limit.

For the lower bound consider the prefix of length $\lfloor zn\rfloor$ with $0\le z\le1$ fixed. Of the $k$ draws let $J$ fall in the prefix. Their log support is at most $znH+d\ln(5k)$ by the embedding count, even if they repeat. By monotonicity and Cauchy–Schwarz,

~~~math
       \mathbb E_{k,n} C_x
        \ge e^{-znH-d\ln(5k)} \mathbb E 2^J
        = e^{-znH-d\ln(5k)}
                          \left(1+\frac{\lfloor zn\rfloor}{n}\right)^k .
~~~

Taking log rates and maximizing over $z$ proves (8). This explains the second branch of (1). When the maximizing $z$ is strictly between zero and one, the mean can already reach the bound through samples concentrated unusually heavily in a shorter interval. Improving the probability comparison in that regime requires information beyond this mean.
