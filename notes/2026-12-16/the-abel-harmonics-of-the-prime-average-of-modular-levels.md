# The Abel harmonics of the prime average of modular levels

Fix a nontorsion algebraic unit with minimal polynomial $P$ and $0<H=\ln M(P)<(\ln2)/3$. For each odd prime and each root $x$ of $P$ modulo $p$, let $J_3(p,x)$ be the first power-of-three width with an odd number of ordinary subset sums. It is the least modular level of the corresponding three-power section. For $\Re s>0$ define
~~~math
 D_P(s)=\sum_{p>2}\ \sum_{P(x)=0\bmod p}
                \frac{(\ln p)^{1-s}}{pJ_3(p,x)},\qquad
 t_m=\frac{2\pi m}{\ln3},\qquad c_3=\frac{2}{3\ln3}.
~~~
The series converges absolutely there since $(\ln p)/J_3$ is bounded for fixed $P$ and degree-one prime ideals satisfy Mertens' theorem.

At a fixed Salem number in this measure range $D_P$ continues meromorphically to $\Re s>-1$. The poles there are precisely the simple poles at $s=i t_m$, with residues
~~~math
                         r_m=\frac{c_3 H^{1-i t_m}}{1-i t_m}.            \tag{1}
~~~
For any fixed unit in the indicated range, the first **two** nonconstant harmonics still have nonzero Abel response. More generally there is a number $0\le\delta<0.0865$, which can be taken $O(e^{-c/H})$ at small $H$ for an absolute $c>0$, such that
~~~math
      \limsup_{\sigma\downarrow0}
       |\sigma D_P(\sigma+i t_m)-r_m|\le c_3 H\delta
                         \qquad (m\in\mathbb Z).                       \tag{2}
~~~
The bound is independent of $m$. In particular $D_P$ cannot extend holomorphically through either $i t_1$ or $i t_2$. A pole or a limiting residue in arbitrary signature is not needed for (2). [Reciprocal-level prime average and Salem rounding identity](the-prime-average-of-the-reciprocal-three-power-level.md)

There is an absolute range of positive $\xi$ for which the sum of the absolute Abel responses through frequency number $\lfloor e^{\xi/H}\rfloor$ stays bounded away from zero even at small $H$. More precisely,
~~~math
 \limsup_{\sigma\downarrow0}
 \left|\sum_{1\le m\le e^{\xi/H}}|\sigma D_P(\sigma+i t_m)|
              -\frac{\xi}{3\pi}\right|\ll H
              \qquad (H\ \text{sufficiently small},\ 0<\xi<c\ \text{fixed}).       \tag{3}
~~~
The outer bound is uniform in $P$ for fixed $\xi$. The Abel limit is taken first at each fixed polynomial. Individual low harmonics in (2) have size proportional to $H$. The cutoff in (3) grows exponentially in $1/H$, and already at each fixed Salem source the sum of the absolute values of *all* residues diverges. Thus the positive total in (3) is compatible with an arbitrarily small measure gap.

## The comparison series

Put $Q=\ln p$ and $C_3(v)=3^{\lceil\log_3 v\rceil}$. Replace $Q/J_3$ in $D_P$ by $f(Q)=Q/C_3(Q/H)$, keeping the weight $Q^{-s}/p$ and the same roots. Up to a holomorphic function on $\Re s>-1$ the comparison series equals
~~~math
 \int_H^\infty f(t)t^{-s}\frac{dt}{t}
    =\frac{H^{1-s}(3^{1-s}-1)}{3(1-s)(1-3^{-s})}.                     \tag{4}
~~~
Indeed the cumulative reciprocal root mass through $p\le e^t$ is $\ln t+C_P+O_P(1/t)$ for $t\to\infty$, by Mertens for prime ideals after accounting for the convergent higher-residue-degree terms. The tail of those terms is $O_P(e^{-c_Pt})$, for instance by summing $d\sum_{l>e^{t/d}}l^{-2}$ over positive integers $l$. On $H3^k<t<H3^{k+1}$ the derivative of $f(t)t^{-s}$ is $O_{P,s}(t^{-1-\Re s})$ and its endpoint jumps are $O_{P,s}(t^{-\Re s})$. Stieltjes integration by parts against the remainder $O_P(1/t)$ converges locally uniformly on $\Re s>-1$, including the sum of its geometric endpoint errors. The integral is a geometric series in $3^{-s}$, giving (4) first on $\Re s>0$. Its singularity at $s=1$ is removable and its residues on the boundary are (1). [Number-field Mertens estimate (M2)](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/explicit-mertens-theorems-for-number-fields/969F21CD6A8BA66944D9CF1A99A8AC80)

For a fixed Salem number, the two series can differ only in windows $|\ln p-jH|\le O_P(\ln(2j))$ around $j=3^k$, apart from finitely many primes. Their reciprocal masses are $O_P(\ln(2j)/j)$. Both observables are bounded and weighting these masses by $j^a$ still gives a convergent series for any $a<1$. The difference is therefore holomorphic on $\Re s>-1$. This proves the exact pole assertion. [All-prime Salem comparison and exceptional windows](the-prime-average-of-the-reciprocal-three-power-level.md#detecting-a-smaller-measure-by-comparing-two-levels-at-the-same-prime)

## A bound on the discrepancy in all signatures

Use the two independent strips in the proof of the prime average, taking $s$ there with $s/[\mathbb Q(\alpha):\mathbb Q(\alpha^s)]=2$. Apply the Gaussian collision estimate with one copy at the unit $\alpha^s$, of log measure $2H$. This gives the same sieve proof with
~~~math
   L=H-\frac12\ln\frac{\Theta(e^{-4H}/2)}{\Theta(1/2)},\qquad
   \Theta(v)=\sum_{k\in\mathbb Z}e^{-2\pi^2v k^2}.
~~~
At small $H$ the high-moment strips give $L/H\ge1-Ce^{-c/H}$ instead, and one can keep the better rate. [Strip averaging proof](large-prime-factors-of-signed-words-at-their-first-three-power-return.md#a-wider-band-for-the-ordinary-fair-word) · [Gaussian collision estimate (6)](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#full-coverage-from-two-independent-parts-of-the-same-word)

Here $\delta=1-L/H$ can be taken smaller than $0.0865$ throughout the full measure range. In fact with $h=(\ln2)/3$, each summand $\exp(-\pi^2 k^2 e^{-4H})$ for $k\ne0$ is convex on $0\le H\le h$ since its second derivative has the sign of $\pi^2 k^2 e^{-4H}-1$. Using the secant on that interval, $\ln(1+u)\le u$, and $k^2\ge1+3(k-1)$ for positive integers $k$, gives
~~~math
 \frac1{2H}\ln\frac{\Theta(e^{-4H}/2)}{\Theta(1/2)}
       \le\frac{\Theta(e^{-4h}/2)-1}{2h}
       \le\frac{e^{-A}}{h(1-e^{-3A})}<0.0865,
                       \qquad A=\pi^2 2^{-4/3}>3.915 .
~~~
For instance $h>0.231$, $e^{-3.915}<0.01996$ and $e^{-3A}<0.000009$ suffice. Formula (1) of the prime-average theorem now gives lower harmonic mean at least $c_3 L$.

Write $h_p(x)=Q/J_3(p,x)$. Its excess over $f(Q)$ is supported on a set of finite prime reciprocal sum. Indeed $J_3=j<C_3(Q/H)$ implies $jH<Q\le jH+d\ln j$ by the nonzero norm. These windows have summable mass as above. The excess is bounded. The upper harmonic mean of $|h_p(x)-f(Q)|$ is therefore at most $c_3(H-L)$, using the mean $c_3H$ of $f$ and the lower bound just proved for the mean of $h_p$. Partial summation with the weight $Q^{-\sigma}$ gives the same upper bound for the limsup of $\sigma\sum_{p,x}|h_p(x)-f(Q)|Q^{-\sigma}/p$ as $\sigma\downarrow0$. Explicitly the cumulative sum through $\ln Q\le y$ is at most $(c_3(H-L)+o(1))y$, and $\sigma^2\int_0^\infty y e^{-\sigma y}dy=1$. Multiplication by $Q^{-i t_m}$ preserves absolute value. Comparing to (4) proves (2). Both $(1+t_1^2)^{-1/2}$ and $(1+t_2^2)^{-1/2}$ exceed $0.087$, so the disks in (2) omit zero for $m=1,2$.

Finally, with $M=\lfloor e^{\xi/H}\rfloor$, the sum of the absolute errors permitted by (2) is at most $O(HM e^{-c/H})$ in the upper limit, since $M$ is finite for each fixed $H$. From (1),
~~~math
    \sum_{m=1}^M |r_m|
       =\frac{c_3 H}{t_1}\ln M+O(H)
       =\frac{H}{3\pi}\ln M+O(H).
~~~
This proves (3). In particular the prime-cycle levels have a nonvanishing regularized signal on a growing band without assuming a positive gap. A positive source-independent bound on the zero-frequency Abel response alone would already imply the gap by the upper estimate in (1) of the prime-average theorem.

## The Salem degree at the next boundary

For a fixed Salem source, the continuation from (4) also has the following radial limit at the left boundary of its strip:
~~~math
       \lim_{\sigma\downarrow0}\sigma^2 D_P(-1+\sigma+i t_m)
                  = c_3(d-2) H^{1-i t_m} \qquad(m\in\mathbb Z).         \tag{5}
~~~
At $m=0$ the ratio of (5) to the residue at zero recovers $d-2$. The continuation used here is the one on $\Re s>-1$. If it extends meromorphically through a point in (5), its pole there must have order two.

To prove (5) put $u=d-2$, $j=3^k$ and $t_j=jH$. Up to two endpoint windows of bounded width in $Q=\ln p$, the level difference near $t_j$ occurs on $t_j<Q<t_j+u\ln j$. There the actual level is $j$ and the comparison level is $3j$. Below and above this transition they agree until the next such window. This follows from the two inclusions using $V_j=e^{jH}j^u$ at the end of the prime-average theorem. In the main interval the difference between the two observables is $2Q/(3j)$. At $s=-1+\sigma+i t_m$, $0<\sigma<1/2$, each bounded endpoint window contributes $O_{P,m}(t_j^{-\sigma})$ after weighting, since its reciprocal prime mass is $O_P(1/t_j)$.

Against the root measure in the main interval, replace the harmonic sum by integration against $dt/t$ at additional cost $O_{P,m}(t_j^{-\sigma})$. This follows by partial summation with the same Mertens remainder $O_P(1/t)$, including its two endpoints. The integral equals
~~~math
 \frac{2}{3j}\int_{t_j}^{t_j+u\ln j} t^{-s}\,dt
   =\frac{2u}{3}H^{-s} j^{-1-s}\ln j
      +O_{P,m}\big(j^{-2-\Re s}(\ln(2j))^2\big).
~~~
The Taylor errors summed over $k$ stay bounded as $\sigma\downarrow0$. The endpoint and prime-mass errors sum to $O_{P,m}(1/\sigma)$. The comparison prime series itself is also $O_{P,m}(1/\sigma)$ there, by the integral and derivative estimates proving (4), whose geometric endpoint error now sums to $O(1/\sigma)$. On these frequencies $j^{-i t_m}=1$ and
~~~math
      \sum_{k\ge0} 3^{-k\sigma} k\ln3
                         \sim\frac1{\sigma^2\ln3}.
~~~
Multiplication by $\sigma^2$ gives (5). [Second-order cutoff at every Salem root](the-prime-average-of-the-reciprocal-three-power-level.md#the-largest-prime-at-one-exact-level-for-a-salem-source)

The modulus of (5) is bounded below by $4c_3/\ln^3(12)$, uniformly in the Salem source and in $m$. Indeed Voutier's bound gives $H>2/\ln^3(3d)$, and $(d-2)/\ln^3(3d)$ increases for $d\ge4$. More sharply, if Salem sources with $H\to0$ exist then $d>\exp((2/H)^{1/3})/3$. Their boundary coefficients (5) would grow at least as fast as $c_3H(\exp((2/H)^{1/3})/3-2)$ while the residue at zero shrinks to zero. Thus a polynomial upper bound in the reciprocal zero residue for the coefficient at the single boundary point $-1$, uniform for small Salem sources, would suffice to prove a Salem gap. The lower estimates alone allow both behaviors. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)
