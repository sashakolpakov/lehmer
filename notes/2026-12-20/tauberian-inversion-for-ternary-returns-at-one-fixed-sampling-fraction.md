# Tauberian inversion for ternary returns at one fixed sampling fraction

On a list of $m$ elements $g_i$ of an abelian group choose exactly $k$ sites uniformly. Give them independent uniform coefficients in $`\{-1,0,1\}`$ and set the rest to zero. Let $D_k$ be the probability of sum zero. For $q=k/m$ denote the independent-sampling analogue by

~~~math
       P(q)=\sum_{j=0}^m\binom mj q^j(1-q)^{m-j}D_j,
          \qquad L=-\ln P(q).
~~~

Here $D_k$ is the [mean number of signed returns](the-longest-collision-on-a-set-of-half-the-critical-weight.md#tauberian-inversion-across-the-corner) divided by $3^k$. We recover the individual coefficient on the scale of its log probability even if that scale is very small compared with $k$.

## A uniform comparison

Fix $\delta>0$ and take $0<q\le3/4-\delta$. If $L=o(k)$ and $k\to\infty$, then

~~~math
          \boxed{\displaystyle
         -\ln D_k=L+O_\delta\big((1+L)^2/k\big).}                      \tag{1}
~~~

There is no dimension or group parameter in this estimate. In particular when $L=o(\sqrt k)$ the two probabilities are asymptotic. For $L$ comparable with $k$, the elementary upper bound $D_k\ll\sqrt k P(q)$ already gives exponential decay.

The main issue is cancellation. At each frequency the one-site factors of the prescribed-size experiment can be negative. Near a large Fourier contribution we tilt their product to have mean exactly $k$. Even though some of the tilted weights can be negative, their total variance is still of order $k$ and the local integral is positive.

## A single experiment in the prime cycle

Let $m=\lceil\log_2 p\rceil$, $g_i=x^i$ for $0\le i<m$ modulo a prime $p$, and take every multiplier of order at least $m$. Set $k=\lfloor m/2\rfloor$. The remaining assertion can be written

~~~math
   \boxed{\displaystyle
           \text{For some absolute }c>0,\qquad D_k\le e^{-c m}
           \quad\text{at all sufficiently large inputs.}}           \tag{2}
~~~

This is equivalent to uniform exponential growth of the original ordinary binary sums. The fraction is specified in advance.

In fact for $q<3/4$ choose $b\in(0,1/2)$ with $b(1-b)=q/3$. Independent sampling gives the difference of two independent binary sums with bit probability $b$. Write $S$ for the log number of ordinary binary sums. By Cauchy–Schwarz, $L\le S$. Thus if $S=o(m)$ along a sequence then (1) implies $-\ln D_k=o(m)$.

Conversely uniform growth gives a dissociated set of size $\gg m$ by the [binary Sauer bound](../2026-12-19/one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#from-the-independent-set-to-the-full-support). Here dissociation means all binary sums on those sites are distinct. The collision probability on that set is $(1-2q/3)$ raised to its size. Adding the remaining independent digits cannot increase the collision probability by convexity of the squared two-norm. Hence $P(q)$ is exponentially small and so is $D_k$, by retaining its term in the binomial average. The same proof works at any fixed sampling fraction strictly between zero and $3/4$.

The estimates below establish the comparison (1). They leave the uniform bound (2) open.

## A positive bound at every eligible prime

Write $r=\mathop{\mathrm{ord}}_p(x)$. In the experiment of (2) one has

~~~math
    \boxed{\displaystyle
     -\frac{\ln D_k}{m}\gg
      \max\left\{\frac{\ln p}{r},
                   \left(\frac{\ln\ln m}{\ln m}\right)^3\right\}.}
~~~

Here is a stronger inverse statement. Let $\gamma$ be the least log measure of a nontorsion algebraic unit reducing to $x$ of degree at most $m/20$, capped at $1/100$ as in the [all-prime dissociation theorem (2)](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#statements-in-the-prime-cycle). Whenever $-\ln D_k=o(m)$ we have

~~~math
                    m\gamma\le -(1+o(1))\ln D_k.
~~~

Indeed the cited theorem bounds $\gamma$ below by a constant times the displayed maximum and supplies a dissociated set of size $\gg m\gamma$. The binary collision argument thus gives $-\ln D_k\gg m\gamma$ since $\ln m=o(m\gamma)$. In the inverse statement $\gamma\to0$. Use $\sigma=\gamma$ in the [weighted binary estimate](the-longest-collision-on-a-set-of-half-the-critical-weight.md#the-weighted-estimate-and-its-converse-for-a-fixed-size), which only requires $\sigma\to0$, $m\sigma\to\infty$ and $\sigma\le\gamma$ for that calculation. The factors in $G$ below decrease with the selection probability through $3/4$, so with $q'=3\gamma/(2(1+\gamma))\le q$,

~~~math
        P(q)\le P(q')=(1+\gamma)^{-m}Z_{I,1}(\gamma/2)
                       \le\exp(-m\gamma+o(m\gamma)),
~~~

where $I$ is the full set of positions. Retaining the term at $k$ proves the assertion. Thus a slow decay at exactly half the positions already forces an algebraic unit at that same prime, with leading constant one in the inverse bound.

## A local integral for real weights

Let real numbers $b_i$ satisfy $|b_i|\le C$, $\sum |b_i|\le Ck$, $\sum b_i=k$ and $V=\sum b_i(1-b_i)\ge c k$ with fixed $c,C>0$. Then

~~~math
       [z^k]\prod_i(1-b_i+b_i z)
               =\frac{1+O_{c,C}(1/k)}{\sqrt{2\pi V}} .              \tag{3}
~~~

Indeed at $z=e^{\mathrm i s}$ the squared modulus of a factor is $1-4b_i(1-b_i)\sin^2(s/2)$. The modulus of the product is at most $\exp(-2V\sin^2(s/2))$ by $1-y\le e^{-y}$ for either sign. Outside $|s|\le k^{-2/5}$ the contribution on $[-\pi,\pi]$ is exponentially small in $k^{1/5}$. Inside, after multiplication by $e^{-\mathrm i k s}$, the log of the integrand is

~~~math
                -Vs^2/2+\mathrm i T s^3+O_C(k s^4),
                         \qquad T\in\mathbb R,\quad |T|\ll_C k .
~~~

This follows by Taylor expansion at zero since each derivative through degree four of the logarithm is $O_C(|b_i|)$ in a fixed neighborhood. After exponentiation the term $\mathrm i T s^3$ integrates to zero by symmetry, and the remaining relative error is bounded in Gaussian mean by $O_C(k s^4+k^2 s^6)$ averaged there, giving $O_{c,C}(1/k)$. This proves (3).

## Tilting at the current frequency

Use Haar probability on the characters of the discrete subgroup generated by the list. At one character $\chi$ put

~~~math
         f_i=(1+2\Re\chi(g_i))/3,\qquad
         d_i=1-f_i\in[0,4/3],\qquad X=q\sum_i d_i .
~~~

Write $F_k$ for the average of $\prod_{i\in A} f_i$ over uniform $k$-sets and $G=\prod_i(1-q d_i)$. Orthogonality gives $D_k=\int F_k$ and $P(q)=\int G$. We have

~~~math
                0\lt G\le e^{-X},\qquad |F_k|\le e^{-X/2}.               \tag{4}
~~~

For the second bound take absolute values and use the elementary symmetric mean inequality, since $|f_i|\le1-d_i/2$. The mean inequality follows by averaging two entries at a time at fixed sum, which can only increase the elementary symmetric polynomial on nonnegative entries.

Suppose $X\le\epsilon k$ with $\epsilon$ sufficiently small depending only on $\delta$. We claim that $F_k>0$ for large $k$, and

~~~math
      -C_\delta(1+X)^2/k\ \le\ \ln(F_k/G)
                            \ \le C_\delta(1+X)/k .                     \tag{5}
~~~

Consider

~~~math
      U(s)=\sum_i\ln(1-q+q f_i e^s)-ks,\qquad
      b_i(s)=\frac{q f_i e^s}{1-q+q f_i e^s}.
~~~

For $|s|\le s_\delta$ with $s_\delta>0$ small the denominators are uniformly positive, since $1-4q/3\ge4\delta/3$. Thus $|b_i(s)|\ll_\delta q$. We have $U(0)=\ln G$ and

~~~math
     -U'(0)=\sum_i\frac{q(1-q)d_i}{1-q d_i}\ll_\delta X,\qquad
      U''(s)=\sum_i b_i(s)(1-b_i(s))
             =k(1-q)+O_\delta(X+k|s|).
~~~

For the last equality compare $b_i(0)$ with $q$ and use $b_i'(s)=b_i(s)(1-b_i(s))$. Decrease $s_\delta,\epsilon$ in that order. There is $s_0\in[0,C_\delta X/k]$ with $U'(s_0)=0$, $U''(s_0)\gg k$ and $-C_\delta X^2/k\le U(s_0)-U(0)\le0$.

The coefficient of $z^k$ in $\prod_i(1-q+q f_i z)$ equals $\Pr(\mathrm{Bin}(m,q)=k) F_k$. It also equals $e^{U(s_0)}$ times the coefficient in (3) with $b_i=b_i(s_0)$. Apply (3) also to the binomial mass, where the variance is $k(1-q)$. Dividing gives

~~~math
          F_k=e^{U(s_0)}
              \left(\frac{k(1-q)}{U''(s_0)}\right)^{1/2}
                    (1+O_\delta(1/k)),
~~~

which proves (5).

## Integrating the comparison

Under the probability with density $G/P(q)$, (4) gives

~~~math
             \Pr(X\ge y)\le\min(1,e^{L-y}),\qquad
                     \mathbb E(1+X)^2\ll(1+L)^2 .
~~~

The event $X>\epsilon k$ has exponentially small probability since $L=o(k)$. Its absolute contribution to $D_k/P(q)$ is at most $e^{L-\epsilon k/2}$ by (4). On the complement integrate (5). The upper estimate uses $e^{C_\delta(1+X)/k}\le1+O_\delta((1+X)/k)$ there. For the lower estimate apply Jensen conditionally to $e^{-C_\delta(1+X)^2/k}$. This gives a lower bound of $\exp(-O_\delta((1+L)^2/k))$ times the probability of the complement. Subtracting the exponentially small possible negative contribution preserves this bound since $(1+L)^2/k=o(k)$. Taking logs proves (1).

## The deficit beyond the transition

Take the [two long-width settings](the-longest-collision-on-a-set-of-half-the-critical-weight.md#when-every-sampled-position-changes) with $M$ the full log binary count at the selected prime or $M=mH$ at the unit. If $M=o(k)$ and $k\le(3/4-\delta)m$, then

~~~math
               D_k=e^{-M+o(M)},\qquad
               \ln\mathbb E Z_{A_k,1}(1)=k\ln3-M+o(M).              \tag{6}
~~~

Indeed work at the unit using exact lifting. The binary support bound $S\le M+O(d\ln(3m))=M+o(M)$ follows by the [embedding box estimate](../2026-12-19/the-height-for-splitting-a-binary-return-by-residue-classes.md#the-common-lift-and-the-cost-of-a-list-of-classes). Thus $L\le M+o(M)$. For the opposite inequality, $G$ decreases in $q$. At $q'=3H/2\le q$ its integral is

~~~math
        (1-H)^m Z_{I,1}\left(\frac{H}{2(1-H)}\right)
                                  =e^{-M+o(M)}
~~~

by the [pressure theorem](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement). Apply (1). This determines the entire first-order deficit even for a uniform half of all positions. An error $o(k)$ in the log count would lose the term $M$ in this range.
