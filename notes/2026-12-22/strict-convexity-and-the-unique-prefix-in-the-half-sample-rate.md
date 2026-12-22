# Strict convexity and the unique prefix proportions in the half-sample rate

Use the [loss rate and moment limit (1)–(2)](the-exact-loss-in-the-mean-count-on-half-of-a-random-sample.md#the-law) with $h=(\ln2)/2$. Write $`\Psi(q)=\max_{z\le r}\{q B(r,z)-D(r\Vert z)\}`$ for the moment limit, where $r,z\in[0,1]$. It vanishes up to the positive root $`q_*`$ of $(2/3)^q=1-qh$ and is positive above it.

For every $`0<u<h`$ the minimum in $I(u)$ has **one** pair $`0<z<r<1`$. The two points in the variational formula for this pair are exactly $h$ apart. Define

~~~math
      C(r)=\min_{0\le v\le h}
         \{(1-r)\ln\cosh v+r\ln\cosh(h-v)\}.
~~~

Then

~~~math
 \boxed{\displaystyle
   I(u)=\min_r D\left(r\,\middle\Vert\,r-\frac{u+C(r)}h\right)
       =\max_{q\ge0}\{qu-\Psi(q)\}.}                                 \tag{1}
~~~

Use only $0\le r\le1$ for which the second argument is nonnegative. Both $I$ on $(0,h)$ and $\Psi$ on $`(q_*,\infty)`$ are differentiable and strictly convex. Their derivatives are inverse functions. Uniqueness refers to the optimizing proportions in the prefix formula.

## Why the entire width is used

Fix $`q>q_*`$. Write $g(t)=t-\ln\cosh t$, $G(t)=e^{q g(t)}$. With points $-v,w$ for $v,w\ge0$, $v+w\le h$, the objective inside $B$ is

~~~math
        (1-r)g(-v)+r g(w)+(1-z)v-zw.
~~~

At a moment maximizer the points are distinct and $`0<z<1`$ since the value is positive. Maximizing over $r$ gives

~~~math
       A=(1-z)G(-v)+zG(w),\qquad r=zG(w)/A,
       \qquad \ln A+q((1-z)v-zw)
~~~

as normalizer, optimal mass and optimized value. In particular $`z<r<1`$. Both $v,w$ are positive. If one vanished, translating the points together toward the opposite side of zero would strictly improve the objective since $g'(t)-1=-\tanh t$.

Suppose $`v+w<h`$. At the optimum set $R(t)=G(t)/A-qt$ with $A$ fixed. Stationarity in $z,v,w$ gives $R(-v)=R(w)$ and $R'(-v)=R'(w)=0$. Rolle's theorem gives a third zero of $R'$ strictly between the points. This is impossible since

~~~math
       G''(t)=qG(t)(1-\tanh t)((q-1)-(q+1)\tanh t)
~~~

has at most one zero. Thus $v+w=h$, and optimizing the split gives the cost $C(r)$.

## A single maximum

Put $p=qh$ and $`F_p(r)=\min_{0\le z\le r}\{D(r\Vert z)+pz\}`$. We have proved

~~~math
          \Psi(q)=\max_{0\le r\le1} M_q(r),\qquad
          M_q(r)=q(hr-C(r))-F_p(r).
~~~

For $`0<r<1`$ the minimum defining $`F_p`$ occurs at the unique solution $`0<z<r`$ of $r=z+pz(1-z)$ by differentiation and strict convexity in $z$. Set $a=1+p-pz$, $b=1-pz$, $c=1+p-2pz$. All three are positive since $r=za$, $1-r=(1-z)b$ and $c=b+p(1-z)$. The smaller quadratic root gives $z=2r/(1+p+\sqrt{(1+p)^2-4pr})$. With primes denoting derivatives in $r$,

~~~math
     z'=1/c,\qquad F_p'=\ln(a/b),\qquad F_p''=p^2/(abc).
~~~

For the unique minimizing $v$ in $C$, put $s=\tanh(h-v)$, $t=\tanh v$, $\tau=st$. The equation $(1-r)t=rs$ gives $v'=(s+t)/(1-\tau)$. For $J=h-C'$ we obtain

~~~math
      J'=\frac{(s+t)^2}{1-\tau},\qquad
      (\ln J')'=\frac{(3-\tau)(s^2-t^2)}{(1-\tau)^2}\le\frac{27}{64},
~~~

using $s+t=(1+\tau)/3$ and $0\le s,t\le1/3$. These identities also give $t=2r/(3+\sqrt{9-4r(1-r)})$, so (1) uses only a single real minimization. In contrast

~~~math
  (\ln F_p'')'=\frac pc\left(\frac1a+\frac1b+\frac2c\right)
      \ge\frac{p(p+4)}{(1+p)^2}\ge\frac{25}{49}.
~~~

Indeed $a,c\le1+p$, $b\le1$ and $p>1/6$ since $`\sqrt{2/3}+h/2<1`$ gives $`q_*>1/2`$. Thus $`M_q''/J'=q-F_p''/J'`$ decreases strictly. The derivative $`M_q'`$ can only increase and then decrease, allowing either phase to be empty. Hence there is at most one interior local maximum. Every global maximum is interior by the preceding section and positivity. This proves uniqueness.

## Recovering the rate from the moments

Uniqueness and compactness give $\Psi'(q)=B(r,z)$ at the optimizing pair by squeezing difference quotients between the slopes at neighboring optimizers. Lower semicontinuity of $D$ ensures every limit of optimizers is optimal. For fixed interior $r$, $`M_q(r)`$ is strictly convex in $q$ since the derivative of $`F_p(r)`$ with respect to $p$ is $z$, whose derivative is $`-z(1-z)/c<0`$. At any strictly intermediate $q$ use its maximizing $r$ to compare with the values at the ends of a chord. This proves strict convexity of $\Psi$ above $`q_*`$.

At $`q_*`$ no optimizer has $B>0$. Indeed the [tangent inequality (6)](the-exact-loss-in-the-mean-count-on-half-of-a-random-sample.md#the-threshold) gives $`G(t)\le1+q_* t`$, strictly for $t>0$ by strict concavity there. A positive $B$ at a zero moment objective would require $`0<z<r\le1`$. Maximizing in $r$ as before gives $`r<1`$ and then $w>0$ by translation. Now $`A<1+q_*(-(1-z)v+zw)`$ makes the optimized objective strictly negative. Thus $\Psi'(q)\to0$ as $`q\downarrow q_*`$ by compactness. Also $\Psi(q)/q\to h$ by $B\le h$ and the pairs $r=1$, $z\downarrow0$ taken after the limit. By convexity the derivative tends to $h$.

For each $`0<u<h`$ there is consequently a unique $`q>q_*`$ with $\Psi'(q)=u$. Its unique maximizing pair has $B=u$, achieving $D=qu-\Psi(q)$, a lower bound on the cost of every pair with $B\ge u$. Equality forces the same maximizing pair. At this pair $u=h(r-z)-C(r)$ by the width result. Conversely this last equality for any candidate implies $B\ge u$, proving (1). Supporting slopes between neighboring values of $u$ now give $I'(u)=q$, strictly increasing.

For example as $u\uparrow h$, with $\delta=(h-u)/h$, one has $I(u)=\ln(1/\delta)+o(1)$. Indeed $B\le h(r-z)$ forces $z\le\delta$ and $r\ge1-\delta$, so the cost is at least $(1-\delta)\ln(1/\delta)+\delta\ln\delta+(1-\delta)\ln(1-\delta)$ for $`\delta<1/2`$. The pair $r=1,z=\delta$ gives the upper bound.
