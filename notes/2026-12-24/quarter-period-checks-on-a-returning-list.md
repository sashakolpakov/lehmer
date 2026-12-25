# Quarter-period checks on a returning list

## The cost of a nonzero polynomial remainder

Let $\alpha$ run through nontorsion algebraic units with monic minimal polynomial $`P=\sum_{k=0}^d p_k T^k`$ and $H=\ln M(P)\to0$. Take any integer widths $n$ such that $d\ln(6n)=o(nH)$. Write $S=nH$, so $S\to\infty$.

Let $F\in\mathbb Z[T]$ have degree at most $\lfloor n/4\rfloor$, extending its coefficients by zero. For a real vector $b$ indexed by $`-n\le i<n`$, impose convolution only on the complete windows,

~~~math
            \sum_{k=0}^d p_k b_{i-k}=F_i
                    \qquad(-n+d\le i\lt n).                            \tag{1}
~~~

**Theorem.** Uniformly in these data,

~~~math
               P\nmid F\quad\Longrightarrow\quad
               H\sum_{i=-n}^{n-1} b_i^2\longrightarrow\infty .      \tag{2}
~~~

There is no height restriction on $F$. In particular for units with no conjugate on the unit circle, with no degree restriction on the numerator,

~~~math
       \boxed{\displaystyle
        H\inf_{F\in\mathbb Z[T],\ P\nmid F}
          \int_0^1\left|\frac{F(e^{2\pi\mathrm i t})}
                             {P(e^{2\pi\mathrm i t})}\right|^2dt
             \longrightarrow\infty .}                              \tag{3}
~~~

Indeed take $n$ as large as necessary after choosing $F$, and restrict the Laurent coefficients of $F/P$ on an annulus about the circle. They are real, satisfy (1), and Parseval gives the bound. The finite version (2) also applies with conjugates on the circle. It supplies a necessary condition for a sequence of small measures. It does not construct a low-cost numerator.

## A fourth moment at the unit

Take $m$ the nearest even integer to $6S$, resolving ties arbitrarily. For ordered lists $`I=(i_1,\ldots,i_m)`$ in $[0,n)$ with repetitions let

~~~math
 A_I=\left\{\sigma\in\{\pm1\}^m:
          \sum_j\sigma_j=0,\quad\sum_j\sigma_j\alpha^{-i_j}=0\right\},
 \qquad N_I=|A_I|,\qquad M=\sum_I N_I .
~~~

Negative powers arrange the direction of (1). Reversing the indices gives the usual positive powers after multiplication by a common unit. Let $X$ be the compact group of additive characters on $\mathbb Z[\alpha]$, with Haar probability. Write $`\chi_i=\chi(\alpha^{-i})`$,

~~~math
           A(\chi)=\frac1n\sum_{i=0}^{n-1}\chi_i,\qquad
           F_{\ell}^*=\int_X |A(\chi)|^{\ell}\,d\chi .
~~~

For even $\ell$ with $\ell/S\to4$ or $6$ we have $`F_{\ell}^*=\exp(-S+o(S))`$. Indeed this integral is the probability of equality between two independent sums of $\ell/2$ uniform powers. After reversing the powers, the number of possible values of either sum is at most $(10\ell)^d e^S$ by boxing in the embeddings. The radii are at most $`\ell\max(1,|\sigma\alpha|^n)`$ in each embedding, and distinct integers have distance at least one in some embedding by the norm. Cauchy–Schwarz gives the lower bound.

For the upper bound use independent Poisson counts of each sign at each site, each of mean $\ell/(2n)$. The [rare input estimate (6)](entropy-for-site-dependent-digits-at-every-position.md#rare-inputs-on-a-long-interval) at $c=1$ gives negative log largest atom at least $S-o(S)$ for the difference. The local cost is $\min(H,\ell/n)=H$, since either sign spans the site. Poisson counts follow by approximating with independent Bernoulli trials, using uniformity in their number and convergence in total variation for each finite problem. Conditioning on both totals being $\ell/2$ costs $O(\ln \ell)$ in the log. In particular

~~~math
          M=\binom m{m/2}n^m F_m^*,\qquad
          \ln M=m\ln(2n)-S+o(S).                                  \tag{4}
~~~

Use the [fourth moment proof](the-fourth-moment-of-arbitrary-weights-on-the-returning-signings.md#the-rank-cost-on-each-list) at $a=1/6$. With $`E(A_I)`$ counting ordered quadruples with product $\mathbf1$, it gives

~~~math
         \frac1M\sum_{I:N_I>0}\frac{E(A_I)}{N_I^2}
                           \le\exp(-S+o(S)).                         \tag{5}
~~~

For clarity, the proof applies here to **every** such sequence of units. Its positive contraction is a finite identity and inequality for arbitrary sign sets. Equation (4) supplies its list mass estimate. The short block argument for its equation (7) uses exchangeability, entropy at least $`m\ln n-O_L(S)`$ at fixed depth $L$, and the rare input estimate just cited with vector digits at fixed order. The entropy lower bound follows from (4) and the same finite size bounds there. The weighted totals already vanish at the unit. The rank cost per site is $H=S/n$, so the averaging bound (9) there is unchanged. At $`1/6<193/1000`$ its maximum is at mean rank parameter four, giving (5) as $L\to\infty$ after the sequence limit.

## Independent parity checks

Draw a uniform returning pair $(I,\sigma)$, so $I$ has law $`\mu(I)=N_I/M`$. At fixed $I$ let $\tau$ be a second independent uniform signing from $`A_I`$, and for $`v\in\mathbb F_2^m`$ put

~~~math
            B_I(v)=\mathbb E\left[\prod_{j:v_j=1}\sigma_j\mid I\right],
            \qquad W_I=\sum_v B_I(v)^4=2^m E(A_I)/N_I^4 .
~~~

The equality follows by orthogonality. Then $`\mathbb E_\mu N_I W_I`$ is at most $2^m e^{-S+o(S)}$ by (5), while $`\mathbb E_\mu\ln N_I=\ln M-\mathsf H(I)\ge m\ln2-S+o(S)`$ by (4). Jensen gives $`\mathbb E_\mu\ln W_I=o(S)`$.

For any linearly independent binary checks $v$ in a family $`\mathcal V_I`$, chosen after seeing the list,

~~~math
         \sum_{v\in\mathcal V_I} |B_I(v)|^4\le2\ln W_I .             \tag{6}
~~~

Indeed the distribution of $\sigma\tau$ at this list has divergence from the uniform cube at most $`\ln W_I`$ by Jensen applied to its density, whose second moment is $`W_I`$. The chosen checks are independent fair signs under the uniform cube. Each has mean $`B_I(v)^2`$ under the product of the two signings. Projection, subadditivity of entropy and the binary Pinsker inequality give (6).

## Translating a quarter-period check

Suppose $`q_i`$ are integers on $[-n,n)$, even at negative indices. Suppose $`H\sum b_i^2\le C`$ for a fixed $C>0$ and $`e((q_i-b_i)/4)=\theta(\alpha^{-i})`$ there for some $\theta\in X$, where $e(u)=e^{2\pi\mathrm i u}$. We claim uniformly that

~~~math
       H\#\{0\le i<\lfloor n/2\rfloor:q_i\text{ odd}\}
                               \le \pi^2 C/8+o(1).                   \tag{7}
~~~

For each shift $`0\le j<\lfloor n/2\rfloor`$ the mean

~~~math
    U_j=\mathbb E_{I,\sigma}\,e\left(\frac14
                            \sum_{l=1}^m \sigma_l q_{i_l-j}\right)
       =\frac1{F_m^*}\int_X
             \left|\frac1n\sum_{i\lt n}\chi_i e(q_{i-j}/4)\right|^m d\chi
~~~

is real and nonnegative by balance and orthogonality, with sums over sites starting at zero. At fixed $I$ the conditional mean has modulus $`|B_I(v_j)|`$ for $`v_j=(q_{i_l-j}\bmod 2)_l`$, since odd entries contribute a fixed phase times the sign and even entries contribute a fixed phase.

Use the probability law $`dG=|A|^m d\chi/F_m^*`$. Under $G$, $`|A|\to1`$ in probability, since the mass of $`|A|\le1-\epsilon`$ is bounded by $`(1-\epsilon)^{m-\ell}F_\ell^*/F_m^*`$ for $\ell$ nearest even to $4S$. The integral defining $`U_j`$ is unchanged on negating $q$. Translate these two integrals by opposite characters using $`\theta(\alpha^j\,\cdot)`$ to replace $\pm q$ by $\pm b$. By convexity the average integrand is at least the $`m`$th power of the modulus of the sum with $`e(q_{i-j}/4)`$ replaced by $`\cos(\pi b_{i-j}/2)`$. This changes $A$ by at most $\pi^2 C/(8nH)$. Consequently, uniformly in $j$,

~~~math
          U_j\ge \mathbb E_G
          \left(1-\frac{\pi^2 C}{8S|A|}\right)_+^m
                              \ge e^{-6\pi^2 C/8}-o(1).             \tag{8}
~~~

## First hits of shifted supports

If (7) fails, pass to a subsequence and choose $K$ with $HK\to c>\pi^2 C/8$ finite, such that there are at least $K$ odd entries in the indicated range. Take $T$ to be their first $K$ indices. Write $`T_j=j+T`$ and take $j$ uniform on the shifts above independently of the list. We have

~~~math
                    \Pr_{I,j}(I\cap T_j=\varnothing)
                                      \le e^{-6c}+o(1).              \tag{9}
~~~

Here intersection uses the sites occurring in the list. For fixed $j$ the probability is $`\int |A-Y_j|^m d\chi/F_m^*`$ with $`Y_j=n^{-1}\sum_{i\in T_j}\chi_i`$. The part with $`|A|\le1/2`$ is negligible since $`(1/2+K/n)^m/F_m^*\to0`$. Elsewhere the ratio $`|1-Y_j/A|^m`$ is bounded by $`\exp(2mK/n)=O_c(1)`$. For fixed $\chi$ in this range, with $`z=A/|A|`$, each site is used by at most $K$ shifts, so

~~~math
      \mathbb E_j\sum_{i\in T_j}(1-\Re(\bar z\chi_i))
                             \le 3K(1-|A|).
~~~

Thus under $G$ and the random shift, $`n\Re(\bar zY_j)/K\to1`$ in probability by Markov's inequality. Since $`|Y_j|\le K/n`$ and $m(K/n)^2\to0$, the ratio tends to $e^{-6c}$ in probability on this range, proving (9) by boundedness.

Order the slots by position, breaking ties arbitrarily. Whenever $I$ meets $`T_j`$, the first slot in $`T_j`$ is the first nonzero coordinate of $`v_j`$, by evenness before zero and the choice of the first $K$ odd entries. A slot can be this pivot for at most $K$ shifts. Group the hit shifts by pivot and retain a check of greatest absolute bias in each group. Distinct pivots give independent checks. Hence by (6)

~~~math
   \mathbb E_{I,j}\left[\mathbf1_{I\cap T_j\ne\varnothing}
                              |B_I(v_j)|^4\right]
        \le\frac{2K}{\lfloor n/2\rfloor}\mathbb E_\mu\ln W_I=o(1).
~~~

By Hölder the same is true with first powers. Thus the mean of $`U_j`$ is at most the miss probability plus $o(1)$, contradicting (8)–(9). This proves (7). If fewer odd entries are available, the argument uses only their actual number, and (7) states exactly the upper bound needed below.

## Iteration through all powers of two

For (1) let $q$ be the integral Taylor coefficients of $F/P$ at zero, extended by zero before zero. These are integral since $`p_0=\pm1`$. The real sequence $`(q_i-b_i)/4`$ solves the homogeneous recurrence on all complete windows. Its values modulo one define a character on $\alpha^{-i}$ throughout $[-n,n)$, since any $d$ consecutive powers form an integral basis of $\mathbb Z[\alpha]$ and the recurrence propagates both ways using the two unit end coefficients. Thus (7) applies.

Suppose $`H\sum b_i^2\le C`$ for some fixed $C>0$. For all sufficiently large inputs, uniformly over $F,b$, (7) bounds the number of odd entries in the first half by $2C/H$. If $P$ does not divide $F$ over $`\mathbb F_2`$, there cannot be $d$ consecutive even entries of $q$ beyond $\deg F$. Indeed the homogeneous recurrence there would force the series to terminate modulo two. There are at least $\lfloor(n/4-2)/d\rfloor$ odd entries in the first half in that case, impossible since $d=o(nH)$.

Hence $F/P$ modulo two is a polynomial supported in $[0,\lfloor n/4\rfloor-d]$ or zero. At its nonzero coefficients take $`r_i\in\{\pm1\}`$ with the sign of $`b_i`$, choosing either sign at zero. Set all other $`r_i=0`$ and use the resulting polynomial $R$. Now

~~~math
       F'=(F-PR)/2\in\mathbb Z[T],\qquad b'=(b-r)/2,
       \qquad H\sum_i (b'_i)^2\le\tfrac14(C+2C)< C .
~~~

This uses $`(b_i-r_i)^2\le b_i^2+1`$ on the selected sites. The degree bound and (1) persist. Since the threshold for the fixed $C$ was uniform, this argument iterates at the **same** input arbitrarily often. Thus the integral remainder of $F$ on division by the monic $P$ is divisible coefficientwise by every power of two. It vanishes, proving (2).
