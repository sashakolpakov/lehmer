# The intersection of two random subsets with the same sum

Take the first $n$ powers of $x\ne0$ modulo a prime $p$, indexed by $0,\ldots,n-1$. Include each position independently with probability $t$ in each of two independent subsets $A,B$. Write $E$ for the event that the two subset sums agree modulo $p$. The unconditioned expected size of the intersection is $nt^2$.

## A test for uniform growth

For $n=\lceil\log_2p\rceil$ and $`\mathrm{ord}_p(x)\ge n`$, uniform exponential growth of the ordinary binary support is equivalent to the following statement.

There exists a fixed $0<t<1/8$ such that for every sufficiently large prime and every eligible multiplier,

~~~math
                 \boxed{\displaystyle
        \mathbb E(|A\cap B|\mid E)\ \ge\ (1+t)nt^2 .}                  \tag{1}
~~~

In fact **any fixed positive proportional increase** at one fixed $0<t<1/2$ would imply uniform growth. The opposite direction gives (1) at every sufficiently small fixed $t$. There is also an equivalent test using just the probability of an empty intersection.

## A finite comparison

Let $Y$ count distinct binary sums, $M=\ln Y$, $h=M/n$, and let $b$ be the maximum number of positions with all subset sums distinct. For $0<t<1/2$ set

~~~math
     q=2t(1-t),\qquad
     R(q)=\frac1q\left(\frac{\mathbb E(|A\cap B|\mid E)}{nt^2}-1\right).
~~~

For all $n\ge2$ and $x\ne0$ we have

~~~math
 \boxed{\displaystyle
       \max(0,1-10qn/b)\le R(q)\le
          \min\left(\frac1{1-q},\frac{h}{q(1-2q)}\right).}            \tag{2}
~~~

By the [independent set bound](one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#from-the-independent-set-to-the-full-support), $b\ge M/(4\ln(\mathrm e n/M))$. Thus if $h$ is bounded below, the left side exceeds $3/4$ for sufficiently small fixed $t$. Since $3q/4>t$ for $t<1/8$, this proves (1). Conversely (1) gives $h\ge t(1-2q)$.

### Proof of the comparison

At uniform frequency $\xi\in\mathbb F_p$ put

~~~math
       c_j=\cos(2\pi\xi x^j/p),\quad d_j=1-c_j,\quad
       X=\frac1n\sum_{j\lt n}c_j,\qquad
       C(q)=\mathbb E_\xi\prod_{j\lt n}(1-q d_j).
~~~

Thus $C(q)=\Pr(E)$ by Fourier inversion. All factors are positive. Denote the probability obtained by weighting uniform frequency by this product and normalizing by $\nu_q$. Requiring a site to belong to both subsets replaces its factor by $t^2$. Hence

~~~math
      R(q)=\mathbb E_{\nu_q}\frac1n\sum_{j\lt n}\frac{d_j}{1-q d_j}
                      =-\frac1n\frac{d}{dq}\ln C(q).                 \tag{3}
~~~

In particular $R(q)\ge0$. For each $j$ write $C_{-j}$ for the collision probability after omitting that site. Requiring the two bits to agree gives $C(q)\ge(1-q)C_{-j}$. Thus the expected overlap is at most $nt^2/(1-q)$, giving the first upper bound.

With $m=\mathbb E_{\nu_q}X$ and $D$ the relative entropy of $\nu_q$ against uniform frequency,

~~~math
          0\le D\le-qn(1-m)-\ln C(q).
~~~

Since $C(q)\ge1/Y$ by Cauchy–Schwarz, $1-m\le h/q$. This gives the other upper bound using (3).

The all-equal bit event gives $C(q)\ge(1-q)^n$, so $D\le n(qm+q^2)$ for $0<q<1/2$. On the other hand the [translate estimate](one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#using-all-translates-of-one-independent-set) gives $\ln\mathbb E_\xi e^{uX}\le 2u^2/b$. Comparing $\nu_q$ with the exponential tilt by $uX$ gives $D\ge um-2u^2/b$ for every $u$. Optimize to get $bm^2/8\le n(qm+q^2)$. Since $b\le n$ this forces $m\le10qn/b$. Now $R(q)\ge1-m$ proves (2).

## Avoiding the intersection

Set $q'=q/(1-t^2)$. Given disjointness, the digit differences at the sites are independent with nonzero probability $q'$ and fair signs when nonzero. For $0<t<1/8$ we have $q'<1/2$. Thus (3) gives

~~~math
   -\frac1n\ln\frac{\Pr(A\cap B=\varnothing\mid E)}
                         {(1-t^2)^n}
                 =\int_q^{q'} R(v)\,dv .                              \tag{4}
~~~

A uniform positive lower bound on the left for any such fixed $t$ implies uniform growth by the upper bound in (2). Under uniform growth, (2) gives at least $(q'-q)/2$ on the left for every sufficiently small fixed $t$.

## The critical Abel average is a mean of intersections

On the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform growth we have $h\to0$. For the signed return polynomial $Z_n$ and the [single Abel average](one-abel-average-for-the-critical-return-and-a-central-frequency.md#the-prime-calculation) $\mathcal A$, write $q_0=h/(1+h)$. The difference digits give the exact identity

~~~math
             C(q)=(1-q)^n Z_n\left(\frac{q}{2(1-q)}\right).
~~~

In particular

~~~math
 \boxed{\displaystyle
    \mathcal A=\frac{\ln Z_n(h/2)}{nh}+o(1)
          =\frac1h\int_0^{q_0}
                      \left(\frac1{1-q}-R(q)\right)dq+o(1).}          \tag{5}
~~~

The integrand is nonnegative. Thus the critical Abel average tends to zero exactly when the mean of $R$ on this shrinking interval tends to one. Equivalently, for every fixed $\epsilon>0$ the fraction of this interval where $R(q)\le1-\epsilon$ tends to zero. This uses the uniform bound $R(q)\le1+h$ there.

For one bias test at the critical scale, it suffices that there exist $`q_*\le q_0`$ with $`q_*/h\to1`$ and $`R(q_*)\to1`$. In fact these conditions are also necessary for some such choice. To see sufficiency, set $z=q/(2(1-q))$ and let $\mu(z)$ be the mean number of occupied sites under weights $z^k$ on signed returns with $k$ occupied sites. Then

~~~math
              \frac1{1-q}-R(q)=\frac{\mu(z)}{nq(1-q)} .
~~~

The numerator is nondecreasing since its derivative in $\ln z$ is the variance. At $`q_*`$ it is $o(nh)$, so on $`[\epsilon h,q_*]`$ the integrand in (5) tends uniformly to zero for each fixed $\epsilon>0$. The other intervals cost at most $\epsilon+o(1)$ after normalization. Conversely a vanishing mean deficit in (5) lets us choose a point of vanishing deficit in a terminal fraction tending sufficiently slowly to zero.

The bias in (1) stays fixed. The bias in (5) tends to zero with $h$, and its conclusion concerns the critical pressure alone. Proving a uniform increase at one fixed bias remains open.
