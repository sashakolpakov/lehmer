# The second difference of calibrated ordinary cuts

For [ordinary returns near the minimum](a-second-difference-bound-at-the-minimum-match-count.md#statement) we raise the second difference coefficient from $100/9$ to $12$ when the return cost per digit is within $o(1/m)$ of the log measure of a lift. We also obtain a positive penalty for uneven losses among the powers. No assumption on the angles, the number of expanding roots or the size of $mH$ is needed.

The extra information comes from translating an entire history while keeping its digits unchanged. The affinity at twice the displacement can then be computed from the probability ratio at the displacement itself.

## Statement

Use the [integer counts](a-power-saving-test-using-only-matches-between-binary-subsets.md#the-finite-question) at an odd prime $p$ of bit length $n$ with multiplier $y$. Take $m\to\infty$ with $m\le n$ and write $\ell=n+1$. Suppose a reciprocal algebraic unit $\beta$ of degree $d$ and positive log measure $H$ reduces to $y$, with

~~~math
       \ell H+d\ln(10\ell)<\ln p,\qquad
       m(h-H)_+\to0,\qquad
       h=-\ell^{-1}\ln(N_\ell(0)/4^\ell).                            \tag{1}
~~~

For example, the second condition holds if $md\ln(10\ell)=o(\ell)$ by the [embedding box count](a-power-saving-test-using-only-matches-between-binary-subsets.md#choosing-the-primes-after-the-block-length). The return probability is at least the reciprocal of the binary support size, which is at most $e^{\ell H}(10\ell)^d$ by that count.

Use the joint law $\nu(s,x)=F_s(x)/Z$ on phases and field elements. Put

~~~math
 \begin{gathered}
       e(v)=1-\sum_{s,x}\sqrt{\nu(s,x)\nu(s,x+v)},\qquad
       e_i=e(y^i),\qquad B_i=8e_i-2e(2y^i),
       \\ S=\sum_{i\lt m}e_i,\qquad B=\sum_{i\lt m}B_i,\qquad
       \sigma^2=S/m .
 \end{gathered}
~~~

**Theorem.** Whenever $1\le S=o(\sqrt m)$,

~~~math
       \boxed{\displaystyle
       B\ge (12-o(1))\sum_{i\lt m}e_i^2
        =(12-o(1))\left(\frac{S^2}{m}
                   +\sum_{i\lt m}(e_i-\sigma^2)^2\right).}              \tag{2}
~~~

In particular, with $L=\ln m$, $l=\ln(m/2)$, $G(z)=2\Phi(-\sqrt z)$ for the standard normal distribution function $\Phi$, and $b(m)=2\sqrt{l/(\pi m)}+G(l)$,

~~~math
       \boxed{\displaystyle
       J(m)+2\sqrt{S/(\pi m)}+B
          \ge b(m)+(12-o(1))L^2/m .}                                \tag{3}
~~~

Indeed along any sequence with left side at most $b(m)+O(L^2/m)$ the [minimum calculation](a-second-difference-bound-at-the-minimum-match-count.md#the-minimum) gives $S\sim L$ and the lower bound $b(m)+(1-o(1))B$. Thus $B=O(S^2/m)$ and (2) applies. Both (2) and (3) have sharp leading coefficients conditional on failure of uniform growth. The [examples attaining 12](a-second-difference-bound-at-the-minimum-match-count.md#computing-the-coefficient-for-ordinary-returns-under-failure-of-growth) use an irreducible root extension of a reciprocal unit, still reciprocal and of the same log measure. Taking the admitting primes sufficiently large after the choice of that extension ensures (1).

## Bounds from the actual return law

Use the [stationary concatenation of signed returns](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#a-stationary-process-from-finite-words). Write $\mu(s,x)$ for the joint law of the uniform phase and the partial state just after the incoming digit, lifted to the order $\mathbb Z[\beta]$. Conditioning the incoming digit to be zero gives $\nu$ with the actual weights $Z_s/Z$. In particular $\nu\le2\mu$ by the [zero probability bound](a-square-root-bound-for-matches-at-ordinary-binary-cuts.md#the-entropy-of-a-return-and-its-linear-forms). We use the same notation on the order and in the field. By (1), at fixed phase the states and their comparisons at displacement $k\beta^i$ lift exactly for $0\le i<m$ and $|k|\le\ell$. Indeed these comparisons involve polynomials of degree at most $\ell$ with sum of absolute coefficients at most $3\ell$, and a nonzero evaluation cannot have norm divisible by $p$.

Use the [real embedding coordinates](the-exact-match-profile-through-logarithmically-many-decay-times.md#statement-for-the-finite-counts) $X(x)=(Z(x),W(x))$, writing

~~~math
      d_i=X(\beta^i)=(A^{-i}c,-A^ib),\qquad a_i=\|d_i\|,
      \qquad \gamma=e^{-H}.
~~~

Recall $`AA^*=I-bb^*`$, $c=A^{-1}b$, $`\|b\|^2=1-\gamma^2`$ and $`\|c\|^2=\gamma^{-2}-1`$. Under $\mu$, every unit projection of $X$ has bounded fourth moment uniformly by the [return moment bound in these coordinates](the-exact-match-profile-through-logarithmically-many-decay-times.md#estimates-for-the-stable-recursions). This holds also under $\nu$ by its bounded density.

In particular $e_i\gg\min(1,a_i^2)$. To see this set $f=\sqrt\nu$, $`U(x)=d_i^*X(x)/a_i`$ and denote translation of the argument by $\beta^i$ with a prime. On the order,

~~~math
       a_i(1-e_i)=\sum_{s,x}(f-f')(fU+f'U')\ll\sqrt{e_i},
~~~

by expansion, $U'-U=a_i$ and Cauchy–Schwarz. Since $`a_i^2\ge\|c\|^2\ge 2H`$ and $\sigma\to0$, we have $H\ll\sigma^2$. Thus

~~~math
         \varepsilon=H^2+(h-H)_+,\qquad
         m\varepsilon=o(1),\qquad
         \sqrt\varepsilon=o(\sigma).                               \tag{4}
~~~

Here we used $1\le S=o(\sqrt m)$. In particular all shifts $|k|=O(1/\sigma)$ are covered by the norm test.

## Translation by an integer

Let $Y=Z$ in forward time and $Y=W$ in reverse, with the same signed label in both directions. The active coordinate obeys $Y'=A^{-1}Y+ca$ for label $a$. If $u$ is the conditional signed bias and $r$ the nonzero probability in that orientation, the [entropy remainder (2)](ordinary-binary-continuations-at-a-random-cut-in-the-original-word.md#a-stationary-process-from-finite-words) gives

~~~math
       \mathbb E_\mu\big((u+b^*Y)^2+(r-1/2)^2+u^4\big)
                       \ll\varepsilon .                             \tag{5}
~~~

Indeed the mean divergence to the independent digit law equals $h$ and the terms preceding the nonnegative remainders there sum to $H+O(H^2)$. In particular $w=d\nu/d\mu$ satisfies $\mathbb E_\mu(w-1)^2\ll\varepsilon$ since it is the reverse zero probability divided by its mean.

Write $g=\sqrt\mu$ and let $T$ translate the argument by one. In counting measure on the entire order and clock we have

~~~math
             \|Tg-g+g d_0^*X\|_2\ll\sqrt\varepsilon .               \tag{6}
~~~

Here are details of the [unit step argument](the-individual-and-averaged-drops-on-the-same-ordinary-cuts.md#resolving-the-unit-displacement) at this precision. At a zero edge into $x$ denote the forward quantities at departure by $u,r$ and the reverse quantities at arrival by $v,r'$. The square root ratio $Tf/f$ equals the square root of $(r+u)(r'-v)/((1-r)(1-r'))$ at positive mass. Where $|u|,|v|,|r-1/2|,|r'-1/2|\le1/10$ it equals $1+u-v$ with error $O(u^2+v^2+|r-1/2|+|r'-1/2|)$. The remaining sites have $\nu$ mass $O(\varepsilon)$ by (5) and the two bounded endpoint densities. Their translated mass is also $O(\varepsilon)$ since a good neighbor has both adjacent masses comparable to its own by the two signs of the ratio formula. Also $`u-v=-\gamma^2 c^*Z(x)+b^*W(x)+O_{L^2(\nu)}(\sqrt\varepsilon)`$ by (5) and $`A^*b=\gamma^2 c`$. These estimates give (6) for $f$ since $`\|d_0\|=O(\sqrt H)`$. Replacing $f$ by $g$ costs $O(\sqrt\varepsilon)$ also in the linear term since $w\le2$ and

~~~math
   \mathbb E_\mu (\sqrt w-1)^2(d_0^*X)^2\ll \sqrt\varepsilon H
                            \le \varepsilon
~~~

by the fourth moment bound.

For integers $|k|=O(1/\sigma)$ it follows in $\mu$ probability that

~~~math
       \ln\frac{\mu(s,x+k)}{\mu(s,x)}
             =-2k d_0^*X(x)-k^2 a_0^2+o_{\Pr}(1).                   \tag{7}
~~~

This includes positivity of the numerator with probability tending to one. For $k\ge0$ restrict to $`|d_0^*X(x)|\le R\sigma`$ with $R$ fixed large. Iterate (6) for the amplitudes at $x+j$, using factors $`1-d_0^*X(x)-j a_0^2`$ for $0\le j<k$. Every partial product is bounded above and below by positive constants depending only on $R$ and the bound on $k\sigma$. The accumulated residual in counting second norm on this set is $O_R(k\sqrt\varepsilon)=o(1)$ by translation invariance, including any intermediate holes. After division by $g$ it is $o(1)$ in $\mu$ probability. The logarithm of the full product is $`-k d_0^*X(x)-k^2a_0^2/2+o(1)`$ by Taylor expansion. Square the amplitudes and let $R$ increase, using the projection moment bound. Negative shifts follow by reflection of the signed returns.

## Keeping the digits unchanged

For any sequence $0\le i<m$ and integers $k$ with $|k|=O(1/\sigma)$ and $|k|a_i=O(1)$ we claim

~~~math
       \ln\frac{\mu(s,x+k\beta^i)}{\mu(s,x)}
              =-2k d_i^*X(x)-k^2 a_i^2+o_{\Pr}(1)                   \tag{8}
~~~

under $\mu$. The right side is tight. We prove this by moving the starting point of a history of $i$ steps by $k$ while retaining all its labels.

Let $Q$ be the true law of such a path from $(s-i,z)$ to $(s,x)$. Let $P_f,P_b$ use the true initial marginal in each orientation and then the [auxiliary transitions (7)](the-exact-match-profile-through-logarithmically-many-decay-times.md#the-state-law-and-the-two-path-comparisons) defined everywhere on the order. These probabilities for digit $a$ are proportional to

~~~math
       p_a\exp(-2a\gamma^{-2}\bar w-a^2\|c\|^2),\qquad
       w=b^*Y,\quad \bar w=\max(-1/4,\min(w,1/4)),
~~~

where $p_a$ are $1/4,1/2,1/4$ on $-1,0,1$. The one-step mean divergence from the true probabilities is $O(\varepsilon)$ by (5) as in the linked comparison. Thus both laws are within $O(\sqrt{m\varepsilon})=o(1)$ in total variation of $Q$. In particular $P_f/Q,P_b/Q$ tend to one in $Q$ probability.

On a true path, with probability tending to one,

~~~math
    \ln\frac{P_f}{P_b}
       =\ln\frac{\mu(s-i,z)}{\mu(s,x)}
            +\|X(z)\|^2-\|X(x)\|^2+o_{\Pr}(1).                       \tag{9}
~~~

Indeed in both orientations $\mathbb E_Q\sum w^4\ll mH^2=o(1)$ by stationarity and the fourth moment bound. Hence there is no clipping with high probability. The log transition probability relative to $p_a$ equals $`H+\|Y\|^2-\|Y'\|^2+O(H^2+Hw^2+w^4)`$ by the cited expansion. The errors sum to $o_{\Pr}(1)$ and the two $iH$ terms cancel.

Let $\tau$ be the path bijection on the order replacing $z$ by $z+k$ at the same phase with the same labels. It replaces $x$ by $x+k\beta^i$. We show that every $Q$-rare set is also rare for the image of $Q$ under $\tau$. It suffices to show this for $P_f$ by total variation. In the log ratio $\ln(P_f(\tau\omega)/P_f(\omega))$ at a path $\omega$ drawn from $P_f$, the starting term is tight by (7). At forward step $j$ the active scalar changes before clipping by $`\delta_j=k b^*A^{-j}c`$. We have

~~~math
       \sum_{j\lt i}\delta_j^2
          = k^2\gamma^2(\|A^{-i}c\|^2-\|c\|^2)=O(1)
~~~

by $`(A^{-1})^*A^{-1}=I+\gamma^{-2}bb^*`$. Each step of the log ratio has conditional mean of magnitude $O(\delta_j^2)$ and conditional variance $O(\delta_j^2)$. The mean is minus a divergence bounded by the chi-squared divergence, and the probabilities are bounded below and Lipschitz in the unclipped scalar. The centered sum has bounded second moment by martingale orthogonality. Thus the log ratio is tight, allowing zero numerator on a set of vanishing probability. For any event $E$ and $R>0$,

~~~math
       P_f(\tau^{-1}E)
       \le e^R P_f(E)
            +P_f\{P_f(\tau\omega)\lt e^{-R}P_f(\omega)\}.
~~~

This proves the assertion by taking $R$ large. Consequently (9) holds also at the shifted path and both log ratios on the left are $o_{\Pr}(1)$. Subtract the identities and use (7) at the start. The change in the squared norm of the starting point cancels exactly, giving (8) at the end.

## The affinity at twice a shift

For the same $i,k$ let $R_k=\mu(s,x+k\beta^i)/\mu(s,x)$ under $\mu$. These variables are uniformly integrable and $\mathbb E_\mu R_k\to1$. Indeed the change of variable to the translated point gives

~~~math
      \mathbb E_\mu R_k=\Pr_\mu(R_{-k}>0),\qquad
      \mathbb E_\mu R_k\mathbf1_{R_k>M}
                         \le\Pr_\mu(R_{-k}<1/M).
~~~

Use (8) for $-k$. Now (8) for $k$ and $2k$ gives

~~~math
        \sqrt{R_{2k}}-e^{-k^2 a_i^2}R_k\longrightarrow0
                          \quad\text{in probability}.
~~~

Both terms are uniformly integrable, the first by its second moment. Taking expectations gives the affinity for $\mu$. Replacing its square root by that of $\nu$ costs $O(\sqrt\varepsilon)$ by (5), and the norm test gives

~~~math
             1-e(2k y^i)=e^{-k^2 a_i^2}+o(1).                       \tag{10}
~~~

## The Fourier moments

We first show that $\max_{i<m} a_i=o(1)$. The contracting component is bounded by $`\|b\|=O(\sqrt H)`$. The expanding norm $`\|A^{-i}c\|`$ is nondecreasing with successive ratio at most $e^H$ since the singular values of $A$ lie in $[\gamma,1]$. If its last value is bounded below, so are the last $\min(m,\lceil 1/H\rceil)$ values, up to a factor $e$. This would force $S\gg\min(m,1/H)$ by the projection bound for $e_i$. This is impossible since $S=o(m)$ and $SH\ll S^2/m=o(1)$. Applying (8) with $k=1$ now gives $\max_{i<m}e_i=o(1)$. Indeed along any sequence of indices the log ratio tends to zero in probability by the projection moment bound. The square root of the probability ratio has bounded second moment, so the affinity for $\mu$ tends to one. The same follows for $\nu$ as in (10).

Set $\rho_i=\max(\sigma,\sqrt{e_i})$. Hence $\max_i\rho_i=o(1)$ and $a_i=O(\rho_i)$ by the projection bound. Consider any sequence of indices with $B_i\le12e_i^2$. Pass to a subsequence with $a_i^2/(2\rho_i^2)\to v$. Draw a frequency $r$ in the prime field with probability $\sum_s|\widehat f_s(r)|^2$, using the unitary Fourier transform in the field coordinate. Let $\theta\in[-\pi,\pi]$ be the principal argument of $\exp(2\pi\mathrm i r y^i/p)$. Then

~~~math
       \mathbb E|e^{\mathrm i\theta}-1|^2=2e_i,\qquad
       \mathbb E|e^{\mathrm i\theta}-1|^4=B_i.
~~~

In particular $\theta/\rho_i$ has bounded fourth moment. At fixed real $t$, take $k$ nearest to $t/(2\rho_i)$. This satisfies both restrictions of (8). The characteristic function of $\theta/\rho_i$ at $t$ differs by $O(\mathbb E|\theta|)=o(1)$ from $1-e(2k y^i)$ by Fourier inversion. By (10) it tends to $e^{-vt^2/2}$. Thus $\theta/\rho_i$ tends in law to $N(0,v)$, including the possibility $v=0$. The same limit holds for $2\sin(\theta/2)/\rho_i$. Uniform integrability of its squares and lower semicontinuity for fourth moments give

~~~math
          2e_i/\rho_i^2\to v,\qquad
          \liminf B_i/\rho_i^4\ge 3v^2 .
~~~

By subsequences this gives $B_i\ge12 e_i^2-o(\rho_i^4)$ uniformly. The other indices satisfy that inequality trivially. Summing and using $\sum_i \rho_i^4\le m\sigma^4+\sum_i e_i^2\le2\sum_i e_i^2$ proves (2).

In particular, if $B\sim12S^2/m$ then for uniform $i<m$ both $e_i/\sigma^2$ and $a_i^2/(4\sigma^2)$ tend to one in probability. The first follows directly from (2). For the second the same Fourier second moment argument applies on $B_i\le C\sigma^4$ for each fixed $C$, since it only needs $B_i=O(\rho_i^4)$. The complement has proportion $O(1/C)$. Excluding simultaneous equality for the genuine return counts remains open.
