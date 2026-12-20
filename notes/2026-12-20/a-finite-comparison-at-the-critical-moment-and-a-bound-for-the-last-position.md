# A finite comparison at the critical moment and a bound for the last position

## The estimate on ordered lists

For the [factorial crossing](a-single-endpoint-count-at-the-factorial-crossing.md#a-finite-question-on-ordered-tuples), let $A(m,h)$ count pairs of ordered $h$-tuples from $[0,m)$ that give equal sums of powers of $x$ at a prime $p$. Let $n$ be the bit length, let $`\mathop{\mathrm{ord}}_p(x)\ge n`$, and put

~~~math
     q=\min\{h\ge1:(2h)^{2h}A(n,h)\ge(2h)!\,n^{2h}\},\qquad
     l=2q-2,\qquad s=l/n .
~~~

For $q\ge2$ define the generating function

~~~math
   Z_m(t)=\sum_{h\ge0}\frac{(t/2)^{2h}}{(h!)^2} A(m,h)
      =\mathbb E_{\xi,\phi}\exp\left(t\sum_{i\lt m}
                                   \cos(2\pi\xi x^i/p+\phi)\right),
~~~

where $A(m,0)=1$, $\xi$ is uniform modulo $p$ and $\phi$ is independent and uniform in radians. The identity follows by expansion, since averaging in $\phi$ balances the signs.

For an absolute constant $C$ we have

~~~math
 \boxed{\displaystyle
    \frac{1}{4e^4}\left(\frac qn\right)^2
       \le 1-\frac{A(n-1,q)}{A(n,q)}
       \le C\frac qn\sqrt{\frac{\ln Z_{2n}(s)+\ln(2q)}q}.}             \tag{1}
~~~

Here we take $n$ sufficiently large so $q\le n$. The lower bound is the cancelling pair estimate at the link above. The upper bound applies to **every** input and uses one positive real value of the generating function. It recovers the suppression of visits to the last site when this log value is $o(q)$.

## Critical order comparison

In the notation of the [finite comparison](an-order-comparison-for-exact-cayley-return-times.md#a-finite-inequality), let $l,k$ be positive even integers with $l<k\le2l$. Put $D=k-l$, $N=k+l$, $Z=\mathbb E e^{l|X|}$. For every character cosine $C$,

~~~math
   \boxed{\displaystyle
       m_lm_k\big(b_l(C)-b_k(C)\big)
                \le C_0\,Z^2 e^{-2l-c D^2/l},}                       \tag{2}
~~~

with absolute constants. This includes the critical value $S=l$ in the earlier notation. The comparison extends by linearity to any convex combination of character cosines.

We prove (2) by a different bound on the [middle odd sum in (4)](an-order-comparison-for-exact-cayley-return-times.md#positive-terms-at-both-ends-of-a-polynomial). Put $\tau=D/N$, $\rho=\rho_0\tau^2$ for a sufficiently small absolute $\rho_0\le1/8$, and take the same $\alpha,\beta$ there, so $\alpha+\beta\le1$. Put $y=1-\alpha$. It suffices to prove

~~~math
                      |R|\ll \exp(-2ly-c l\tau^2).                   \tag{3}
~~~

Indeed the terms kept at both ends have nonnegative integrals, and $\mathbb E e^{2l\alpha}=Z^2$. Also $l\tau^2\ge D^2/(9l)$.

For $\alpha\le1/2$ the complete odd polynomial is at most $\alpha^{2l}$ in absolute value. The end terms cost at most $2e^{N\mathcal H(\rho)}\alpha^N$ by the binomial bound. This proves (3) there for small enough $\rho_0$, using $-\ln\alpha\ge y+y^2/2$ for $\alpha>0$.

For $\alpha\ge1/2$ use the nonnegative coefficient majorant $(1+z^2)^l(1+z)^D$ for $(1+z)^k(1-z)^l$. At any $v>0$ it gives

~~~math
      \sum_{j=0}^N |c_j|\alpha^{N-j}\beta^j v^j
           \le \alpha^N\exp\left(4lv^2 y^2+2Dv y\right).              \tag{4}
~~~

Symmetry permits putting the smaller variable second. In the range $y\ge a\tau$ for a fixed small $a>0$, bound the two ends by twice the right hand side of (4) times $v^{-\rho N}$, using a fixed $v\in(0,1)$. Choose $v$ small in terms of $a$ so that $4lv^2 y^2+2Dv y\le ly^2/4$, using $D\le3l y/a$. Next choose $\rho_0$ small enough that $\rho N\ln(1/v)\le ly^2/4$. Since $\alpha^N\le e^{-2ly-ly^2}$, this bounds the ends as required. The whole odd polynomial satisfies the same bound by $\alpha^{2l}$, so subtracting gives (3).

Specifically fix $a=1/10$ before choosing $v,\rho_0$ above. For $0\le y\le a\tau$, $2\beta/\alpha\le\tau$, so the [coefficient maximum at the positive real point](a-single-endpoint-count-at-the-factorial-crossing.md#comparing-a-critical-moment-with-a-later-moment) is available. We need this maximum only on a short range of coefficients.

Indeed (4) at $v=2$ bounds the tail with $j>10N\tau^2$ by

~~~math
       \alpha^N \exp(16ly^2+4Dy-10(\ln2)N\tau^2)
                                  \le \exp(-2ly-N\tau^2).
~~~

For $a'\tau\le y\le a\tau$, where $0<a'<a$ is fixed below, the remaining at most $1+10N\tau^2$ terms are **each** bounded by $\alpha^{2l}$. This follows from the maximum on the unit circle of $(\alpha+\beta z)^k(\alpha-\beta z)^l$, attained at one by $2\beta/\alpha\le\tau$. This proves (3), absorbing $1+10N\tau^2$ into the saving $e^{-l(a')^2\tau^2}$ with an absolute prefactor. Finally for $y<a'\tau$ use (4) at $v=2$ again, now retaining just the terms $j>\rho N$. The cost is at most

~~~math
          \alpha^N \exp(16ly^2+4Dy-(\ln2)\rho_0 N\tau^2).
~~~

Taking $a'>0$ sufficiently small in terms of $\rho_0$ proves (3) here too. All constants have been chosen in order.

## Recovering a coefficient from one exponential weight

Return to $G=C_p\times(\mathbb R/2\pi\mathbb Z)$, write $C_i=\cos(2\pi\xi x^i/p+\phi)$ and $X=n^{-1}\sum_{i<n} C_i$. Put

~~~math
             P=\ln Z_{2n}(s)+\ln(2l),\qquad
             a=K\sqrt{P/l}
~~~

for a large absolute constant $K$. In proving (1) we may assume $a<1/8$. Otherwise the union bound over the $2q$ slots gives (1) after increasing its constant. Indeed given return, each slot hits a prescribed position with probability at most $M_{q-1}/(n M_q)\le e^2/n$ by fixing that slot and summing over its opposite slot, as in the [slot identity](the-endpoint-law-at-the-first-cayley-return-crossing.md#a-specified-slot-and-the-gaps-at-both-ends).

For $m_l=\mathbb E X^l$ the crossing gives

~~~math
     m_l=2^{-l}\binom l{l/2} M_{q-1}
          \ge 2^{-l}\binom l{l/2}\frac{(2q)!}{(2q)^{2q}}
          \gg e^{-l}.                                                 \tag{5}
~~~

Also $\mathbb E e^{l|X|}\le2Z_n(s)\le2Z_{2n}(s)$ by symmetry and nonnegative Fourier expansion. Under probability proportional to $X^l$ we have $\mathbb E_l(1-|X|)\le C_2\sqrt{P/l}$. Indeed the probability of $1-|X|\ge b$ is at most $O(e^{P-lb^2/2})$ by (5) and $\ln|X|\le-(1-|X|)-(1-|X|)^2/2$. Jensen therefore gives, for $l\le k\le2l$ even,

~~~math
                  m_k\gg e^{-l-C_3(k-l)\sqrt{P/l}} .                 \tag{6}
~~~

It follows from (2) and (5)–(6) that $b_l(C)\le b_k(C)+l^{-2}$ for every $k$ with $al/2\le k-l\le2al$ once $K$ is large enough. The negative term of order $(k-l)^2/l$ in the exponent absorbs the terms of order $P+(k-l)\sqrt{P/l}$ uniformly.

Set $t=(1+a)s$, and write $\mathbb E_t$ for the weight proportional to $e^{ntX}$. For $1\le b\le2$,

~~~math
 \begin{aligned}
       \ln Z_n(bs)&\le P+(b-1)l,
       \\ \ln Z_n(bs)&\ge (b-1)l-C_2(b-1)\sqrt{lP}-O(1).
 \end{aligned}                                                         \tag{7}
~~~

The upper bound follows from $X\le1$. For the lower bound use symmetry, $e^{l|X|}\ge e^l X^l$, (5) and Jensen under the $X^l$ weight.

The integer distribution with masses proportional to $(nt)^k m_k/k!$ on even $k\ge0$ has log moment generating function

~~~math
                    \ln Z_n(te^v)-\ln Z_n(t).
~~~

At $v=\pm a/8$, (7) bounds this by $nt(e^v-1)+P+C_2a\sqrt{lP}+O(1)$. Exponential Markov bounds show the mass outside $al/2\le k-l\le2al$ is $O(l^{-2})$. Indeed outside this interval $|k-nt|\ge al/2$, while $nt(e^v-1-v)\le 2lv^2$ and $P+C_2a\sqrt{lP}+O(1)$ is at most $a^2l/64$ for sufficiently large $K$. Therefore for any convex combination $C$ of character cosines invariant under $\phi\mapsto\phi+\pi$,

~~~math
                        b_l(C)\le\mathbb E_t C+O(l^{-2}).             \tag{8}
~~~

The invariance makes all odd terms vanish in the numerator as well as the denominator.

## Applying the inequality to a slot at the end

Write $i=n-1$. We apply (8) with $C=C_i X$, a convex combination by the cosine product formula. Summing over the other position shows that the conditional probability of a specified positive slot equaling $i$ is

~~~math
    \frac1n\frac{M_{q-1}}{M_q}
           \frac1n\sum_{j\lt n}\frac{M_{q-1}(x^j-x^i)}{M_{q-1}}
        \ \le\ \frac{2e^2}{n}\, b_l(C_i X).
~~~

Indeed half the terms of the cosine product are the differences giving these ratios. The other half, with sums of angles, have nonnegative mean against $X^l$ by Fourier expansion.

By (7) and convexity between $s$ and $t$, $\mathbb E_t(1-X)=O(a)$. Also $\mathbb E_t C_i=O(a)$. To verify the latter, the [two-copy covariance argument](the-two-endpoints-of-a-positive-cayley-return.md#endpoint-and-interior-under-the-exponential-weights) gives increasing increments in the number of sites, so

~~~math
 \begin{aligned}
    -\ln\mathbb E_t e^{-t C_i}
        &=\ln Z_n(t)-\ln Z_{n-1}(t)
        \\ &\le\frac1n\ln Z_{2n}(t)
         \le\frac{P+2al}{n}.
 \end{aligned}
~~~

The left hand side is $t\mathbb E_t C_i+O(t^2)$ by boundedness. Here $t=O(a)$ since $Z_{2n}(s)\ge(1+s^2/4)^{2n}$ by keeping cancellations separately at each site, and $s\le2$. Thus $\mathbb E_t C_i\le O(a)$ and it is nonnegative by Fourier expansion.

Consequently $b_l(C_i X)\le\mathbb E_t C_i+\mathbb E_t(1-X)+O(l^{-2})=O(a)$. Sum over all slots to obtain (1).

The factor $q/n$ on the right of (1) is the scale of the expected number of visits without conditioning. The square root shows quantitatively how strongly return suppresses those visits if $\ln Z_{2n}(s)$ is small. No positive lower bound proportional to $q/n$ has been obtained in this regime.
