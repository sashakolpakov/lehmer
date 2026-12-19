# A positive series from first signed widths

We give a sequence of **nonnegative rational numbers** $p_n$ determined by first occurrences of signed ratios in finite prime cycles. We prove that its sum is at most one. The question is whether it is strictly less than one. We give a lower bound for the ordinary subset count at every prime in terms of the mass left after a finite cutoff.

There are two estimates behind this. First, a sum of normalized widths recovers the logarithmic loss in the degree bound up to a constant and a vanishing error. This holds through arbitrarily large changes of the selected degree. Second, a coefficient sign theorem makes the exponentiated series absolutely convergent even if growth fails.

## A finite count at each index

For each integer $k\ge2$ take $w=k^4$. Use the primes $p$ of bit length $w^2$ and the nonzero residues $x$ of order at least $w^2$ modulo $p$. Let

~~~math
 A_b(x)=\Big\{\sum_{i=0}^{b-1}\epsilon_i x^i:
                  \epsilon_i\in\{0,1\}\Big\},\qquad D_b(x)=A_b(x)-A_b(x).
~~~

Use the least degree $1\le d<w$ of an integer polynomial vanishing at $x$ modulo $p$ with coefficient one-norm at most $2^{d+1}$, defaulting to $w$. Minimize

~~~math
                   |A_w(x)|\,2^{k^3d}
~~~

over the pairs, allowing arbitrary ties. If no pair is available or the minimum is at least $2^{w/1024}$ put $r_k=0$. Otherwise let $r_k$ be the first $1\le b\le w$ with

~~~math
                 D_b(x)\cap 2^k D_b(x)\ne\{0\},
~~~

using $w$ if there is no such prefix. This is the first failure of injectivity of $(v,u)\mapsto v+2^k u$ on $A_b(x)^2$. Only integer comparisons are needed, including for the cutoff by taking powers.

Set $b_1=0$ and form

~~~math
 b_k=\frac{r_k}{k(k^2+r_k)}\quad(k\ge2),\qquad
 w_n=\frac1n\max_{1\le k\le n} k^2 b_k,\qquad
 p_n=\frac1{9n}\left(w_n-\sum_{i=1}^{n-1}p_i w_{n-i}\right).
~~~

Here $w_n$ is a rational weight, and $w$ without a subscript is the word length. Write $P_N=1-\sum_{n=1}^N p_n$ with $P_0=1$.

**Theorem 1.** For every choice of ties,

~~~math
          p_n\ge0,\qquad P_N>0,\qquad
          \sum_{n\ge1}p_n\le1 .
~~~

At every sufficiently large prime of bit length $m$, for every multiplier $x$ of order at least $m$, we have

~~~math
                       \boxed{\ln |A_m(x)|\gg m\,P_m^{\,9}.}       \tag{1}
~~~

Uniform exponential growth, meaning $\ln |A_m(x)|\ge\delta m$ for an absolute $\delta>0$ in this prime problem, is equivalent to

~~~math
                          \boxed{\sum_{n\ge1} p_n<1.}                  \tag{2}
~~~

The strict inequality remains open. The significance of the recurrence is that all partial sums approach the critical value from below if growth fails. No conditional summation is needed at the critical point.

## A uniform error bound for the widths

Let $c=\ln 2$ and $\tau=c/1024$. For $s\ge1$ set

~~~math
 E_s=\min\left\{\tau,\ \inf_\alpha
      \left(H(\alpha)+\frac{c\,d(\alpha)}s\right)\right\},
 \qquad E_\infty=\inf_{s\ge1}E_s ,
~~~

using all nontorsion algebraic units, with $H$ log Mahler measure and $d$ degree. Regard the cap as an extra choice with $d=0$ and $H=\tau$. At finite $s$ the minimum is attained by finiteness at bounded measure and degree. The [degree bound following (7)](../2026-12-18/an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs) implies $E_s\gg(\ln(2s))^{-3}$, since it suffices to use $d\le s$. We have $E_\infty>0$ exactly in the uniform growth case by the [binary comparison at every prime](the-full-small-measure-constant-for-binary-sums-at-every-prime.md) and [lifting of ordinary minima](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths).

Write $v_k=\ln(E_k/E_{k+1})$. We will prove

~~~math
 \boxed{\displaystyle
       \sum_{k\ge K}\left(|b_k-v_k|+
                    \left|\frac{w_k}k-v_k\right|\right)
                       \ll\frac{\ln(2K)}K.}                           \tag{3}
~~~

In particular there is a real constant $C_0$ depending on the choices such that

~~~math
              \sum_{k\le N}\frac{w_k}k
                 =\ln(1/E_{N+1})+C_0+O(\ln(2N)/N).                   \tag{4}
~~~

The same estimate with a possibly different constant holds for $\sum_{k\le N}b_k$.

### The selection error

Let $F_k$ be the minimum capped at $\tau$ after taking logs of the finite scores and dividing by $w$. For all sufficiently large $k$,

~~~math
              E_k\le F_k\le E_k(1+O(\ln k/k^3)).                     \tag{5}
~~~

For a choice below the cap there is a nontorsion unit $\alpha$ of the selected degree $d$ with $H=H(\alpha)$ such that all the subset sums and all tested ratio equalities through $w$ lift exactly. For this unit, writing $L_b=\ln |A_b(\alpha)|$,

~~~math
       bH\le L_b\le bH+d\ln(2b),\qquad
       F_k=L_w/w+cd/k .
~~~

Here are the transfer details. The [reducing prime argument](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence) gives a reducing root of the required order in the specified interval for any unit attaining $E_k$ below the cap, since $d\le k$ and $H\le\tau$. Its minimal polynomial has coefficient one-norm at most $2^d e^H$. Apply the [power basis upper bound (2)](a-binary-count-at-the-first-doubling-of-the-relation-length.md#why-the-length-in-the-test-is-exact) to this unit and use $cd/k\le E_k$. This proves the upper bound of (5), also immediate when $E_k=\tau$.

Conversely, below the cap there is a binary collision. As in the [proof of the exact selection rule](a-binary-count-at-the-first-doubling-of-the-relation-length.md#why-the-length-in-the-test-is-exact), a monic irreducible factor of its trimmed difference vanishing at $x$ gives a nontorsion unit of degree $D<w$ and measure at most $\sqrt w$. A nonzero value at this unit of any difference used in the binary or ratio tests has log absolute norm at most

~~~math
                D\ln((1+2^k)w)+\tfrac12 w\ln w=o(w^2).
~~~

It cannot vanish on reduction. By the [collision lower bound (6) and its proof](the-first-signed-ratio-equal-to-the-width.md#lifting-and-a-norm-bound-for-a-short-reading), the small binary count implies first $H<0.4$ and then $H\le\tau/0.54<\tfrac12\ln(49/48)$. Thus the [binary self-affine inclusion](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) gives $L_b\ge bH$ at every width.

The minimal polynomial now shows $d\le D$. Conversely the relation of degree $d$ used in the selection has log absolute norm, if nonzero at the lift, at most $(d+1)Dc+dH=o(w^2)$ since $d\le k$. This contradicts divisibility by the prime, so $D\le d$. The selected degree is exact and (5) follows. With the cap selected, use the extra choice $d=0$ and $H=\tau$ throughout.

### Recovering the slope from one equality

For the selected lift below the cap,

~~~math
                 r_k H=ckd+O(d\ln k).                                 \tag{6}
~~~

Indeed until there is a nonzero ratio, the pair map is injective. In the power basis its image has representatives with digits from zero to $1+2^k$. Thus

~~~math
               2bH\le 2L_b\le bH+d\ln(1+2^k)+d\ln(4b).
~~~

For $b\ge d$, add disjoint unit cells in the power basis as in the volume bound above. The unscaled zonotope has volume at most $\binom bd^{1/2} b^{d/2} e^{bH}$, and the cells give a scale factor at most $2+2^k$. For $b<d$ the bound follows from the digit count. Since $d\le k$ and $H\gg(\ln(2k))^{-3}$, injectivity fails by $w=k^4$ eventually. Use the inequality through $r_k-1$ to obtain the upper bound of (6), also immediate for $r_k=1$.

At the first equality there is a nonzero signed reading $U(\alpha)$ divisible by $2^k$ in $\mathbb Z[\alpha]$. Its log absolute norm is at least $ckd$ and at most $d\ln r_k+r_k H$ by evaluation at the conjugates. This gives the other bound of (6).

Put $q_k=cd/(kH+cd)$, including $q_k=0$ at the cap. Equation (6) gives

~~~math
               b_k=q_k/k+O(\ln k/k^2).
~~~

In fact $r_k/(k^2+r_k)$ changes by $O(\ln k/k)$ when $r_k$ is replaced by $ckd/H$, by the relative error in (6). Now set $U=H+cd/k$. We have $E_k\le U\le F_k$ and the same choice at the two adjacent indices gives

~~~math
       E_{k+1}\le U(1-q_k/(k+1)),\qquad
       E_{k-1}\le U(1+q_k/(k-1)).
~~~

Taking logs using (5) proves

~~~math
       v_{k-1}-O(\ln k/k^2)\le b_k\le v_k+O(\ln k/k^2).                \tag{7}
~~~

No comparison of the two adjacent minimizers is used.

### The running maximum costs a summable error

The function $y\mapsto\ln E_{1/y}$ is concave for $0<y\le1$, since before taking the logarithm it is the infimum of positive affine functions. Thus the secant slopes $k(k+1)v_k$ are nondecreasing. As $s E_s$ is nondecreasing, $0\le v_k\le\ln(1+1/k)$. In particular $k^2v_k$ is also nondecreasing. The upper bound in (7), allowing a larger constant for the finitely many small indices, gives

~~~math
              k^2 b_k\le k^2 v_k+C\ln(2k).
~~~

Maximizing the left side through $k$ preserves this inequality. Hence (7) holds for $w_k/k$ as well, since $w_k/k\ge b_k$. For either choice $t_k=b_k,w_k/k$,

~~~math
            |t_k-v_k|\le v_k-v_{k-1}+O(\ln(2k)/k^2).
~~~

Indeed $v_k-v_{k-1}$ is bounded below by the negative sum of the errors in (7). The claim follows by increasing the error constant when $t_k\ge v_k$ and directly otherwise. Sum and use $v_k\to0$ to get (3). Telescoping gives (4).

## The absolutely convergent series

Set

~~~math
    B(z)=\sum_{n\ge1}\frac{w_n}n z^n,\qquad
    G(z)=\exp(-B(z)/9)=1-\sum_{n\ge1}p_nz^n .
~~~

The recurrence in the finite test is logarithmic differentiation. The running maximum gives $0\le w_n\le1$ and $n w_n$ nondecreasing. Hence the [coefficient sign theorem](signs-and-partial-sums-of-a-decreasing-rate-exponential.md#the-sign) applies. It gives

~~~math
     p_n\ge\frac{w_n}{90n} P_{n-1},\qquad
     \frac89 \exp\left(-\frac19\sum_{k\le N}w_k/k\right)
            \le P_N\le
              \exp\left(-\frac19\sum_{k\le N}w_k/k\right).
~~~

In particular the series for $G$ is absolutely convergent on the closed disk. By (4) and monotone convergence for $B$ as $z\uparrow1$,

~~~math
           P_N^9\asymp E_{N+1},\qquad
           G(1)^9=\left(1-\sum_{n\ge1}p_n\right)^9=e^{-C_0} E_\infty .
                                                                         \tag{8}
~~~

This proves (2). For the pointwise assertion put $\sigma=\ln|A_m(x)|/m$. If $150\sigma\le10^{-14}$, the [simultaneous degree and measure bound (6)](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#a-simultaneous-degree-and-measure-bound) gives a nontorsion unit of degree $d$ with

~~~math
     m\sigma\ge mH+d\left(\tfrac12\ln(1/\sigma)
                           -\ln(400\cdot4080\sqrt{150})-H\right).
~~~

The bracket exceeds $c$ in this range since $H<10^{-14}$. Hence $\sigma\ge E_m\ge E_{m+1}$. Otherwise $\sigma$ already has an absolute positive lower bound. This proves (1) by (8).

## A Tauberian estimate up to the circle

For $|z|\le1$ with $z\ne1$ put $K=\max(1,\lfloor 1/|1-z|\rfloor)$. The ordinary sum defining $B(z)$ converges there and

~~~math
       B(z)=\ln(1/E_{K+1})+O(1),\qquad
       |G(z)|\asymp P_K\asymp E_{K+1}^{1/9}.                           \tag{9}
~~~

The first estimate bounds the imaginary part as well. There is no restriction on the direction of approach. In particular a bounded upper estimate on $`\mathop{\mathrm{Re}}B(z)`$ along **one** sequence tending to one through the punctured closed disk would suffice for uniform growth. These conclusions about $B$ also hold with $b_k$ in place of $w_k/k$ by (3).

To see this, put $a_k=w_k/k$. We have $a_k\le1/k$ and $a_{k+1}\ge(k/(k+1))^2 a_k$. Thus the sum of the negative variations from $K$ onwards is $O(1/K)$ by comparison with $\sum_{k\ge K}2/k^2$. Since $a_k\to0$ the same holds for total variation. Summation by parts against the geometric progression bounds the tail after $K$ by $O(1/(K|1-z|))=O(1)$ and proves convergence locally uniformly away from one. Through $K$ the error from replacing $z^k$ by one is at most $K|1-z|$. Now apply (4) and (8), using continuity on the circle away from one.

Thus only the point $z=1$ can be a zero of $G$ on the closed disk. The [logarithmic example](signs-and-partial-sums-of-a-decreasing-rate-exponential.md#two-consequences) shows why the coefficient signs and a lower bound of inverse logarithmic size on the rates alone do not exclude that zero. Strict inequality in (2) still requires information specific to the counts.
