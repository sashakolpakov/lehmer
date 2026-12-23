# The extra growth for two coefficients from a short word

## A lower bound at the smaller of two scales

At an $n^3$-bit prime take $x$ of order at least $n^3$ minimizing the binary count at length $n$ over all such inputs. Keep this input fixed, writing

~~~math
 \begin{aligned}
      A_v&=\sum_{i=0}^{v-1}\{0,x^i\},\qquad S_v=\ln|A_v|,
       \qquad A=A_n,\quad S=S_n,\quad s=S/n,\quad\ell=\ln(1/s),
      \\ b&=\ln|(A-A)\cap x^{-n}(A-A)|,\qquad
      J_h=\max_{y,z\in A_h}\ln\frac{|A+yA+zA|}{|A+x^hA|}.
 \end{aligned}
~~~

Use $r(v)$ for the minimum log count per site with fresh inputs of $v^3$ bits. Let $n$ be sufficiently large and $s$ sufficiently small. There are absolute $`c,\beta_0,C>0`$ such that if

~~~math
                            r(8n)>(1-c)s ,
~~~

then simultaneously for every integer $`n s^{\beta_0}\le h\le n`$, putting

~~~math
       M_h=\min(hs,b),\qquad
       \delta_h=\frac bS+\frac{\ln(n/h)+\ln\ell}{\ell},
~~~

we have

~~~math
               \boxed{J_h\ge(1-C\delta_h)M_h\ge\tfrac12 M_h.}           \tag{1}
~~~

Moreover for every $`0\le u\le M_h`$ there is $`Y\subseteq A_h`$ with

~~~math
 \boxed{\begin{aligned}
       \ln |Y| &\ge u-O(s^{2\beta_0} b),
       \\ \ln\frac{|A+yA+zA|}{|A+x^hA|}
         &\ge (1-C\delta_h)M_h-u
                       \qquad(y,z\in Y,\ y\ne z).
 \end{aligned}}                                                       \tag{2}
~~~

In particular take the [endpoints required under failure of uniform growth](the-shift-of-an-overlap-at-every-short-scale.md#endpoints-with-arbitrarily-small-relative-losses-over-three-doublings) with mesh exponent $`0<\beta<\beta_0`$. At the reference delay $h/n\asymp s^\beta$ we have $b/S\to0$. Thus

~~~math
         J_h\ge (1-O(\beta)-o(1))\min(hs,b),\qquad
               \frac{J_h}{hb/n}\longrightarrow\infty .                \tag{3}
~~~

Indeed $`M_h/(hb/n)=\min(S/b,n/h)`$. The [coloring bound (9)](coloring-directions-by-the-size-of-three-binary-sums.md#consequence-at-a-possible-failure-of-growth) gave the lower bound $(1-o(1))hb/n$. The improvement comes from measuring the actual minimum winner's shorter prefix. Bounding $`J_h`$ above by any fixed multiple of $hb/n$ at all such endpoints would suffice for uniform growth.

## The original recurrence and a shorter prefix

Work over the [winning algebraic unit](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial) with minimal polynomial $P$. Its binary counts through $2n$ are the same by the [norm test](a-supporting-line-at-every-ordinary-minimum.md#a-single-polynomial-and-its-quotient-volume). At each width $v$ let $`G_v,F_v`$ be the monic gcds of the greatest-rank ordinary and [weighted optimizers](a-submodular-formula-for-all-alphabets.md#one-chain-of-polynomial-divisors) at price $\ln\sqrt2$ in the integer kernel at this unit. Let $`k_v`$ be the ordinary codimension. Write $`F=F_n`$ and $`H=H_F`$, using $`H_R=\ln M(R)`$ for log Mahler measure. Write $`Z_R(v)`$ for the volume of the cube in remainder coordinates at $R$, and $`E_R(t)`$ for the log covolume of the first $t$ coefficient shifts minus $`t H_R`$.

The [slope and rank comparisons (6)–(7)](a-sharp-cutoff-for-zero-paths-and-greedy-codes.md#separating-the-two-counts), [radial estimates (5)–(6)](the-volume-of-the-projected-cube-from-the-radial-lengths.md#passing-through-the-quotient-at-a-minimum) and [short increment (7)](localizing-the-gap-cost-for-short-delays.md#the-two-line-counts) give, for some absolute $\eta>0$,

~~~math
 \begin{aligned}
   &2S-S_{2n}=b+O(s^\eta b),\qquad S-nH=b+O(b/\ell),\qquad b\le3cS,
   \\ &\deg F\le k_n\ll s^\eta b,\qquad E_F(n)\ll b,
   \\ &S_{n+h}-S=hH+O\left(\frac{hb}{n\ell}+s^\eta b\right)
                                               \quad(0\le h\le n).
 \end{aligned}                                                        \tag{4}
~~~

For the excess at $n$ use the estimate at $n-\deg F$ and concavity. We allow decreasing $\eta$ throughout.

For now let $n\sqrt{s}\le h\le n$. As $P\mid F$, the [recurrence volume bound](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) and monotonicity of $`E_F`$ give $`S_h\le hH+O(b)`$. In particular $`S_h/h\ll\sqrt s`$, so the [native estimates (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) apply at $h$ with $`\ln(h/S_h)\gg\ell`$. By nesting $`P\mid F\mid F_h\mid G_h`$. Therefore

~~~math
       0\lt X_h=S_h-hH_{G_h}\ll b,\qquad
             k_h\ell+E_{G_h}(h)\ll b.                                \tag{5}
~~~

We will also need $`E_{F_h}(h)\ll b`$ in the case $`H_{G_h}=H`$. Indeed by the [weighted comparison (6), (8)](a-submodular-formula-for-all-alphabets.md#all-shifts-of-the-gcd-at-the-original-width)

~~~math
            \ln Z_{F_h}(h)=S_h+O(k_h+(S_h/h)^{1/48}X_h)
                          =S_h+O(b/\ell).
~~~

This log volume dominates the log covolume of the $`h-\deg F_h`$ shifts by the complementary minor identity. Use $`H_{F_h}=H`$ in this case, then concavity from zero.

For either $`R=G_h`$ or $`R=F_h`$ in the stated case put $`d=\deg R\le k_h`$, $t=h-d$. We have $d/h\ll\sqrt s/\ell$, $\ln(t/d)\gg\ell$ and $\ln(n/h)\le\ell/2$. The [angular comparison (4), (6)–(8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) yields

~~~math
        E_R(n)\ll b,\qquad
        E_R(n)-E_R(t)\ll \frac{1+\ln(n/h)}{\ell}\,b.                  \tag{6}
~~~

Indeed the first bound follows from the bounded ratio $\ln(n/d)/\ln(t/d)$. For the second use successive doublings from $t$ with a last partial step. Each step beginning at $a$ costs at most $`d/2+O((E_R(a)+d)/\ln(a/d))\ll b/\ell`$, and there are $O(1+\ln(n/h))$ steps.

## What the prefix must pay

We show that

~~~math
                S_h-hH\ge (1-O(\delta_h))M_h.                         \tag{7}
~~~

First suppose $`H_{G_h}>H`$. Put $`Q=G_h/F`$. The [signed quotient estimate (12)](the-volume-of-the-projected-cube-from-the-radial-lengths.md#disappearance-forces-a-fixed-drop-in-two-doublings) at width $n$ gives

~~~math
          E_Q(n)\ll E_{G_h}(n)+E_F(n)+\deg G_h\ll b
~~~

by (4)–(6). This bound allows common factors of $Q$ and $F$. Since $`H_Q>0`$, the unit polynomial $Q$ has a nontorsion root. That root is a trial at length $n$, so minimality and the recurrence volume bound give

~~~math
                     S\le nH_Q+O(E_Q(n)+\deg Q)\le nH_Q+O(b).
~~~

Thus by (5), $`S_h-hH\ge hH_Q\ge (1-O(b/S))hs`$.

Otherwise $`H_{G_h}=H`$ and $`H_{F_h}=H`$. Keep $`R=F_h`$ fixed with $d,t$ as above. The [radial formula (1)](the-volume-of-the-projected-cube-from-the-radial-lengths.md#the-radial-term-with-both-inequalities) gives for $v=h,n$

~~~math
   \ln Z_R(v)=(v-d)H+E_R(v-d)+\tfrac12 R_*(v)
                         +O\left(d\ln(2+b/d)\right),\qquad
   R_*(v)=\sum_{R(z)=0}\ln^+\left(\frac{\min(v,1/|\ln|z||)}d\right),
~~~

counting multiplicities, with $1/0=\infty$. Here $`R_*(n)-R_*(h)\le d\ln(n/h)`$, while $d\ln(2+b/d)\ll b(\ln\ell)/\ell$ by (5). We use this error only at the two endpoints. Thus (6) yields

~~~math
           \ln Z_R(n)-\ln Z_R(h)
                    \le (n-h)H+O\left(b\frac{\ln(n/h)+\ln\ell}{\ell}\right).
~~~

The initial unit cells of distinct integer remainders fit in twice the remainder zonotope up to translation, so $`S\le\ln Z_R(n)+d\ln2`$ since $P\mid R$. Use the weighted comparison at $h$ and (4) to conclude

~~~math
             S_h-hH\ge b-O\left(b\frac{\ln(n/h)+\ln\ell}{\ell}\right).
~~~

Together the two alternatives give (7), using also $`S_h-hH\ge0`$.

## Choosing many pairs at once

We now restrict to $`h\ge n s^{\beta_0}`$ with $`\beta_0`$ sufficiently small. By the [coloring estimate (4)](coloring-directions-by-the-size-of-three-binary-sums.md#a-graph-in-one-prime-cycle) and (4),

~~~math
          J_h\ge S_h-hH-O\left(hb/(n\ell)+s^\eta b\right).
~~~

Since $`hb/n\le M_h`$ and $`s^{\beta_0} b\le M_h`$, the error is $`O(M_h/\ell)`$ for $`\beta_0<\eta/2`$. This proves the first inequality of (1). All estimates so far have absolute constants uniform on decreasing $c$ and $`\beta_0`$. Since $`\delta_h\le3c+\beta_0+(\ln\ell)/\ell`$, we can take the constants small enough to get the second inequality as well.

For (2) use the [proper coloring (1)–(2)](coloring-directions-by-the-size-of-three-binary-sums.md#a-graph-in-one-prime-cycle) with threshold

~~~math
                       T=S_h-u-C_0 s^\eta b
~~~

for a sufficiently large absolute $`C_0`$, having taken $\eta$ at most the power saving in that result. This is below the required cutoff since $`S_h\le S`$ and $`2S-S_{2n}\asymp b`$. It is nonnegative since (4), (7) give $hH\ge(1-O(c))hs$ and $`S_h\ge hH+M_h/2`$, after the same choices of constants. The largest color class on $`A_h`$ has log size at least $u-O(s^\eta b)$, and every distinct pair in it gives log support greater than $S+T$. Subtract $`\ln|A+x^hA|\le S_{n+h}+O(s^\eta b)`$ by the [ordinary alphabet estimate (6)](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md#growth-of-each-factor-under-addition). This gives (2) with the same choices after increasing $C$ and decreasing $`c,\beta_0`$ as needed.

## One coefficient chosen uniformly among distinct readings

In fact a single coefficient suffices, with an exponentially small exceptional fraction. Under the hypotheses of (1), uniformly in the same range of $h$, let $y$ be uniform on the **distinct elements** of $`A_h`$. After increasing $C$ and decreasing $`c,\beta_0`$ if necessary,

~~~math
   \boxed{\displaystyle
     \Pr\left(\ln\frac{|A+yA|}{|A+x^hA|}
                   <(1-C\delta_h)M_h\right)
              \le \exp(-c_1\delta_h M_h)}                             \tag{8}
~~~

for some absolute $`c_1>0`$, still with $`1-C\delta_h\ge1/2`$. The exponent tends to infinity uniformly since $`1\le k_n\ll s^\eta b`$, $`M_h\ge s^{\beta_0} b`$ and $`\beta_0<\eta/2`$.

### Counting algebraic integers by their sums

Let $U$ be a nonempty finite set of algebraic integers in a field $K$ of degree $D$, with

~~~math
     H_K(y)=\sum_{\sigma:K\hookrightarrow\mathbb C}
                  \ln\max(1,|\sigma y|)\le L\qquad (y\in U).
~~~

This is the absolute logarithmic height multiplied by $D$. We claim

~~~math
                    2\ln |U|\le\ln|U+U|+L+O(D).                       \tag{9}
~~~

Separate the elements into classes by the signs of the real and imaginary parts at all embeddings, assigning zeros consistently. Take a largest class $U'$ so $`|U|\le 4^D|U'|`$. For $y,y'\in U'$ with $y+y'=z$ we have

~~~math
    \max(|\sigma y|,|\sigma y'|)\le|\sigma z|
                         \le2\max(|\sigma y|,|\sigma y'|)
~~~

at every embedding. For $`t_\sigma(y)=\lceil\ln\max(1,|\sigma y|)\rceil`$ put $t=t(y)$, $t'=t(y')$. Thus $z$ determines the coordinatewise maximum of $t,t'$ up to at most $2^D$ choices.

With $z,t,t'$ fixed, at any embedding the first summand lies both in a ball of radius $`e^{t_\sigma}`$ and in a translate of the ball of radius $`e^{t'_\sigma}`$. Consequently the log number of pairs is at most

~~~math
       \sum_\sigma\min(t_\sigma,t'_\sigma)+O(D)
                       \le L-\tfrac12\|t-t'\|_1+O(D).
~~~

Indeed the first summands are separated in maximum norm by at least one, by the nonzero integral norm of a difference. Pack balls of radius $1/2$ using one real dimension per real place and two per complex place. Each complex embedding and its conjugate have the same radius, as required by the sum over all embeddings.

Once the maximum is fixed, $t-t'$ determines the two vectors. Summing the last bound in cardinalities costs a factor at most

~~~math
                     \left(\sum_{j\in\mathbb Z}e^{-|j|/2}\right)^D .
~~~

Therefore $z$ has at most $\exp(L+O(D))$ representations from the class. Sum over $z$ to get (9). In particular (9) avoids an error growing like $D\ln(2+L/D)$ when $L/D$ is very large.

### Applying the count to the prefix

Set $`R_h=S_h-hH`$, so $`X_h\le R_h`$ by nesting. Write $`\mathcal A_h`$ for the binary set at the winning unit $\alpha$ with minimal polynomial $P$. By the [common metric estimate (1)](one-metric-for-all-alphabets-and-all-images.md#a-minimum-of-affine-functions) at length $h$,

~~~math
     \ln|\mathcal A_h+\mathcal A_h|
       \le S_h+O(k_h+(S_h/h)^{1/48}X_h)
       \le S_h+O(R_h/\ell).
~~~

Indeed the same trial as for the binary alphabet costs at most $`k_h\ln 2`$ more. Here $`k_h\ell\ll X_h`$ by the native estimates used in (5).

Let $`g(y)=\ln|A+yA|-S`$ and $`0\le T<S-C_2s^\eta b`$ with $`C_2`$ sufficiently large. Each $`y\in A_h`$ lifts uniquely to $`\tilde y\in\mathcal A_h`$. When $g(y)\le T$ we have

~~~math
                       H_{\mathbb Q(\alpha)}(\tilde y)
                                \le T+O(s^\eta b).
~~~

For $y\ne0$ use the [direction estimate (7)](dividing-a-list-of-dilates-at-several-powers-of-the-multiplier.md#a-direction-estimate-at-every-intervening-width), decreasing $\eta$ in advance if needed. Its ratio of signed words agrees with $\tilde y$. Indeed the difference after clearing the nonzero denominator vanishes modulo $p$, has degree below $2n$ and coefficient one-norm $O(n^2)$, so the same norm test applies. At zero the bound is automatic. All these lifts are algebraic integers.

Apply (9) to the lifts of this event if nonempty, using $`\deg P\le k_n\ll s^\eta b`$. We obtain

~~~math
      \Pr(g(y)\le T)
           \le\exp\left(-\frac{S_h-T}{2}
                              +O(R_h/\ell+s^\eta b)\right).           \tag{10}
~~~

Now $`\ln|A+x^h A|-S\le hH+O(M_h/\ell)`$ as at the end of the proof of (2). Take

~~~math
          T=hH+(1-C\delta_h)M_h+C_3 M_h/\ell
~~~

with $`C_3`$ covering this error. By (7) we can choose $C$ large enough to have $`S_h-T\gg\delta_h R_h`$. In detail, if $`R_h\ge2M_h`$ then the difference is at least $`R_h/3`$ for large $\ell$. Otherwise use $`R_h\ge(1-C_4\delta_h)M_h`$ with $`C>C_4+2`$ and $`\delta_h\ge(\ln\ell)/\ell`$. Hence $T$ meets the cutoff since $`S_h\le S`$, $`R_h\ge M_h/2`$ and $`s^\eta b=o(M_h/\ell)`$. The error in (10) is $`o(\delta_h R_h)`$, which proves (8).
