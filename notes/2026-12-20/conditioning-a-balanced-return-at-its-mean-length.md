# Conditioning a balanced return at its mean length

A bound on the variance of the length in an exponential generating function controls both the exact central coefficient and the variance of every bounded sum of site labels at that one length. The estimate holds before taking limits, including when the prime and the sampling probabilities vary.

## The statement

Use the [repeated visits and balanced signings](three-coefficients-control-every-imbalance-of-a-return.md#return-coefficients) at any odd prime. Visits are independent with probabilities $p_i$ on positions labelled by $g_i$ in the prime field. Each visit has a fair sign. Success means both the total sign in the integers and the signed sum of the labels in the field vanish. We may require success for $j=1$ or $2$ independent signings of the same visits. Write $M_l$ for the probability of success on $l$ visits. In particular $M_0=1$, and odd coefficients vanish.

For an even integer $k\ge2$ let

~~~math
     Z(s)=\sum_{l\ge0}\frac{M_l s^l}{l!},\qquad
     \Pr_s(L=l)=\frac{M_l s^l}{l! Z(s)},\qquad \mathbb E_s L=k.
~~~

This last condition determines $s>0$ uniquely by strict increase of the mean with $\ln s$ and unbounded support. Given $L=l$ draw the visits conditioned on success. Set

~~~math
         B=\mathrm{Var}_s L-k,\qquad
         d_k=e^{-k}k^k/k!,\qquad
         \rho_i=\frac1k\,\mathbb E_s\#\{a\le L:I_a=i\}.
~~~

Thus $\rho$ samples a visit after giving a list weight proportional to its length. At the exact length $k$ write $\rho^{(k)}$ for the first visit law and use $\mathrm{Var}_k$ for variance conditional on $L=k$.

**Theorem.** We have $B\ge0$ and

~~~math
    \boxed{\displaystyle
      0\le 1-\frac{\Pr_s(L=k)}{2d_k}\le 2B/k .}                       \tag{1}
~~~

For $B\le k^2/8$,

~~~math
 \begin{aligned}
      \Pr_s(L=k)&\ge d_k e^{-2B/k},
      \\ \|\rho^{(k)}-\rho\|_{\rm TV}
                 &\le \sqrt{2}\,e\,\frac{\sqrt B}{k}\,e^{B/k},
      \\ \mathrm{Var}_k\left(\sum_{a=1}^k h_{I_a}\right)
                 &\le k+8 e^2 B e^{2B/k}
                         \qquad (|h_i|\le1).
 \end{aligned}                                                       \tag{2}
~~~

Here $e$ is the base of natural logarithms. In particular if the length variance is at most a fixed multiple of $k$, the central probability has order $1/\sqrt k$, the one-visit error is $O(1/\sqrt k)$ and the variance at fixed length is $O(k)$. If the excess variance is $o(k)$ then (1) recovers the asymptotic central probability $2/\sqrt{2\pi k}$. The factor two accounts for parity.

## Extracting the coefficient

Use the uniform product group of $j$ independent pairs $(\xi_v,\phi_v)$ of a prime-field frequency and an angle in radians. Put

~~~math
    c_i=\prod_{v=1}^j\cos(2\pi\xi_v g_i/p+\phi_v),\qquad
    F=\sum_i p_i c_i,\qquad
    G=\sum_i p_i h_i c_i .
~~~

Fourier inversion gives $M_l=\mathbb E F^l$ and $Z(s)=\mathbb E e^{sF}$. Write $\nu$ for the probability measure with density $e^{sF}/Z(s)$ relative to uniform and put $X=sF$. Differentiating in $\ln s$ gives

~~~math
                       \mathbb E_\nu X=k,\qquad
                       \mathrm{Var}_\nu X=B.
~~~

Changing one angle by $\pi$ reverses all the $c_i$ simultaneously. Thus for

~~~math
      f_k(x)=
       \begin{cases}
          (x/k)^k e^{k-x},&x>0,
          \\ 0,&x\le0 ,
       \end{cases}
~~~

we have the exact identity $\Pr_s(L=k)=2d_k\mathbb E_\nu f_k(X)$ by restricting the even power to $X>0$ and doubling. This proves the upper bound since $f_k\le1$. On $|x-k|\le k/2$ we have

~~~math
             f_k(x)\ge \exp(-(x-k)^2/k)
~~~

by $\ln(1+u)\ge u-u^2$ for $|u|\le1/2$. Elsewhere $2(x-k)^2/k\ge1$ for $k\ge2$. This proves (1). For the first line of (2) restrict to $|X-k|\le\sqrt{2B}$, a set of probability at least one half, using the whole law when $B=0$.

## Controlling every bounded label

Under $\nu$ all the covariances of the $c_i$ are nonnegative by the [cosine covariance argument](the-length-variance-at-a-prescribed-mean-on-the-prime-cycle.md#the-infinite-series-and-positivity). Indeed for $j=2$ each $c_i$ is an average of two character cosines, and the proof applies to the individual characters with the corresponding nonnegative weights. Differentiating the visit weights gives

~~~math
           \rho_i=\frac{s p_i}{k}\mathbb E_\nu c_i .
~~~

Put $\alpha=\sum_i\rho_i h_i\in[-1,1]$. Then $Y=s(G-\alpha F)$ has zero $\nu$-mean. Entrywise nonnegative covariance and $|h_i-\alpha|\le2$ give $\mathbb E_\nu Y^2\le4B$.

Let $\pi$ have density $X^k/\mathbb E X^k$ relative to uniform. Define $G/F$ arbitrarily when $F=0$, a $\pi$-null set. The central lower bound and $|x|^{k-2}\le ((k-2)/e)^{k-2}e^{|x|}$ give

~~~math
 \begin{aligned}
    \mathbb E_\pi(G/F-\alpha)^2
       &=\frac{\mathbb E Y^2 X^{k-2}}{\mathbb E X^k}
   \\  &\le
       \frac{2((k-2)/e)^{k-2} Z(s)\mathbb E_\nu Y^2}
                 {(k/e)^k Z(s)e^{-2B/k}}
       \le \frac{8e^2 B}{k^2}e^{2B/k}.
 \end{aligned}                                                       \tag{3}
~~~

The numerator uses simultaneous sign symmetry for $X,Y$, and $0^0=1$ at $k=2$.

Expanding the powers with one or two visits specified gives

~~~math
      \mathbb E_k h_{I_1}=\mathbb E_\pi(G/F),\qquad
      \mathbb E_k h_{I_1}h_{I_2}=\mathbb E_\pi[(G/F)^2].
~~~

By (3) and Cauchy–Schwarz the difference of the first expectation from $\alpha$ is at most the square root of the bound in (3). Taking half the supremum over the labels gives the total variation estimate. The covariance of two distinct slots is exactly $\mathrm{Var}_\pi(G/F)$, bounded by (3). The variance at a single slot is at most one. Summing proves (2).

For uniform visit probabilities on $n$ powers and $j=1$, the argument here is $s=nt$ in the [prescribed mean theorem](the-length-variance-at-a-prescribed-mean-on-the-prime-cycle.md#the-finite-test) before truncation. That theorem shows why establishing a uniform bound for $B/k$ at a prescribed fraction of the crossing would settle the growth problem. The estimates here are implications from such a bound.
