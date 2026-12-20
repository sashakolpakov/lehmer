# One unit translation of a biased binary sum around the middle

## A test at every prime

Fix an odd prime $p$, a nonzero $x$ modulo $p$ and $n\ge1$. Write $Y$ for the number of distinct ordinary subset sums of $1,x,\ldots,x^{n-1}$. Put $s=(\ln Y)/n$. Use independent bits $B_j$ of common bias $0<t\le1/2$ and set

~~~math
      Z=\sum_{0<|j|\lt n} B_j x^j,\qquad
       \Delta(t)=\|\mathcal L(Z)-\mathcal L(Z+1)\|_{\rm TV}.
~~~

Total variation is half the sum of absolute differences of masses. Negative exponents use the inverse of $x$. At $t=1/b$ for an integer $b\ge2$, give each subset $A$ of the $2n-2$ positions weight $(b-1)^{2n-2-|A|}$. Group weights by the sum in $\mathbb F_p$, giving counts $N(v)$. Then $1-\Delta(t)=b^{-(2n-2)}\sum_v\min(N(v),N(v-1))$.

Let $d$ be the largest number of the original $n$ positions on which all binary sums are distinct. Put $h(t)=-t\ln t-(1-t)\ln(1-t)$. Use $h(0)=h(1)=0$ at the endpoints. We prove

~~~math
 \boxed{\begin{aligned}
     2t(1-t)\Delta(t)^2&\le s\le(3-2/n)h(t)+(\ln2)\Delta(t),
     \\ d(1-\Delta(t))\ln2&\le (3n-2)h(t),\qquad
               \ln Y\le d\ln(en/d).
 \end{aligned}}                                                       \tag{1}
~~~

Thus at the eligible inputs ($n$-bit primes and order at least $n$) the following assertions are equivalent.

* There is a uniform positive exponential lower bound on $Y$.
* For one integer $b\ge2$, the overlap $\sum_v\min(N(v),N(v-1))$ is at most half the total weight at every sufficiently large eligible input.
* As $b\to\infty$, the fraction of weight in that overlap tends uniformly to zero.

The implications from the second and to the third follow immediately from (1), since $s$ bounded below forces $d/n$ bounded below. Finitely many exceptions can be included by decreasing the growth constant. A [fixed-length version](the-first-drop-when-one-random-power-is-replaced-by-one.md) tests two integer counts at adjacent lengths.

## One bit of information

Take independent bits of bias $t$ on $[0,n)$ and let $R$ be their ordinary sum of powers. For the bit at $i$, the two conditional laws of $R$ have distance at least $\Delta(t)$. Indeed after scaling by $x^{-i}$, adding the missing independent terms to reach the full punctured interval can only decrease the distance. If two conditional laws have distance $a$ then their distances to the mixture are $ta$ and $(1-t)a$. Pinsker's inequality gives mutual information at least $2t(1-t)a^2$ in nats. By independence the sum of the individual mutual informations is at most the entropy of $R$, which is at most $\ln Y$. This proves the lower bound.

## Adding digits to one common random sum

Take independent bits of bias $t$ on $[-n+1,2n-2]$ and let $P$ be the law of their sum of powers. For every $i\in[0,n)$, this interval contains the punctured interval shifted by $i$. Thus $`\|P-\tau_{x^i}P\|_{\rm TV}\le\Delta(t)`$, where $\tau_a$ translates a measure by $a$. Its entropy is at most $(3n-2)h(t)$.

Add independent fair bits on a set of $d$ positions having distinct binary sums. Each addition increases entropy by at most $\Delta(t)\ln2$. Indeed the two conditional laws have common mass at least $1-\Delta(t)$ even after the earlier additions. Sample from the common part with that probability, independently of the bit. On the remainder the information about the bit is at most $\ln2$. At the end the entropy is at least $d\ln2$ by conditioning on the initial noise. This proves the bound on $d$.

To bound $Y$ by $d$, keep the lexicographically first word giving each sum. The resulting family cannot realize every bit pattern on a set of more than $d$ positions. Otherwise two different patterns with the same partial sum occur there, and in a word using the later pattern we could substitute the earlier one. The number of words is thus at most $\sum_{j=0}^d\binom nj$. For completeness split the family at the last coordinate. Its size is the sum of the sizes of the union and intersection of the two projected families. The first realizes all patterns on at most $d$ positions, the second on at most $d-1$, proving the bound by induction with the empty family at parameter $-1$. Weight the binomial sum by $(d/n)^{j-d}\ge1$ to get the displayed estimate in (1).

## A linear bound even for dependent digits

For the first upper bound in (1), choose a representative word uniformly from the $Y$ words just constructed. Its bits can be highly dependent. The following estimate allows adding them one by one to a random variable $Z_0$ of law $P$ independent of the whole word.

In any finite abelian group let $U$ be the sum of $Z_0$ and the contributions of some earlier bits. Let $V$ be the next bit, with $\Pr(V=1)=r$, and $a$ its label. If $`\|P-\tau_a P\|_{\rm TV}\le\eta`$, then

~~~math
          |\mathsf H(U+Va)-\mathsf H(U)|\le\eta h(r).                 \tag{2}
~~~

Write $f(v)=\Pr(U=v,V=0)$ and $g(v)=\Pr(U=v,V=1)$. Conditioning on the earlier bits gives

~~~math
      \delta_f=\tfrac12\|f-\tau_a f\|_1\le(1-r)\eta,\qquad
      \delta_g=\tfrac12\|g-\tau_a g\|_1\le r\eta.
~~~

Since the conditional entropy given $V$ is unchanged, it suffices to bound the change of $\mathsf H(V\mid U)$ when replacing $g$ by $\tau_a g$. The contribution at $v$ is

~~~math
      (f+g)\ln(f+g)-f\ln f-g\ln g
                =\int_0^{f(v)}\int_0^{g(v)}\frac{dt\,ds}{s+t}.
~~~

Consequently the change is bounded by integrating the absolute change of intersection size of $`F_s=\{v:f(v)>s\}`$ and $`G_t=\{v:g(v)>t\}`$ when the second set is translated by $a$. That change is at most the smaller of $P_f(s)=|F_s\setminus(F_s+a)|$ and $P_g(t)=|G_t\setminus(G_t+a)|$, by moving either set. The integral of $P_f$ is $\delta_f$, and likewise for $g$. In the double integral set $s=zu,t=z(1-u)$ and integrate first in $z$. The Jacobian cancels the denominator. The resulting bound is

~~~math
   \int_0^1\min\left(\frac{\delta_f}u,\frac{\delta_g}{1-u}\right)du
     \le\eta\int_0^1\min\left(\frac{1-r}u,\frac r{1-u}\right)du
     =\eta h(r).
~~~

This proves (2). Each of the $n$ additions costs at most $\Delta(t)\ln2$. The final entropy is at least $\ln Y$ by conditioning on $Z_0$, proving (1).
