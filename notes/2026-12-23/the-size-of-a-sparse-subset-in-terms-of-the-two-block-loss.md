# The size of a sparse subset in terms of the two-block loss

## A bound linear in the log count at small losses

Take any minimizing nontorsion algebraic unit $\alpha$ at length $n$. The same results hold at any winning multiplier modulo a prime of $n^3$ bits with order at least $n^3$, by the [partition transfer through twice the length](a-supporting-line-at-every-ordinary-minimum.md#a-single-polynomial-and-its-quotient-volume). Use natural logarithms and put

~~~math
 \begin{aligned}
       A_I&=\sum_{j\in I}\{0,\alpha^j\},\qquad
       A=A_{[0,n)},\qquad S=\ln|A|,\qquad s=S/n,\qquad \ell=\ln(1/s),
       \\ Z_I&=2\ln|A_I|-\ln|A_I+\alpha^n A_I|,\qquad Z=Z_{[0,n)}.
 \end{aligned}
~~~

Use integer sites in intervals. For the prime version use the multiplier for $\alpha$ and read the sums modulo the prime.

**Theorem.** For any fixed $`0<\epsilon\le 1/8`$ there is a $\delta>0$ such that at sufficiently small $s$ some $I\subseteq[0,n)$ satisfies

~~~math
 \boxed{\begin{aligned}
       |I|&\ll S+s^{-\epsilon}\sqrt{nX/\ell},
       \\ 0\le S-\ln|A_I|&\ll_\epsilon s^\delta X,\qquad
          |Z_I-Z|\ll_\epsilon s^\delta Z .
 \end{aligned}}                                                       \tag{1}
~~~

Here $X$ is the native excess below, with $`0<X\ll Z`$. The constant in the size bound is absolute. One may maximize the binary count subject to this size bound, including with $Z$ in place of $X$ and a sufficiently large absolute constant. The mask can be selected from the finite counts in that version.

In particular if $Z/S\le s^{1+2\epsilon}\ell$, one can take $`|I|=O(S)`$. This is optimal in order since $`\ln|A_I|\le |I|\ln2`$. On dyadic lengths, outside a set of indices of natural density zero, one can take $`O_\epsilon(n s^{2/3-\epsilon})`$ sites. We give a weighted estimate and specify the exceptional set below.

## Modifying the weighted selection

Use the notation and proof of the [sparse binary theorem (1)–(8)](keeping-the-ordinary-count-on-a-sparse-binary-subset.md#a-weighted-choice-closer-to-the-square-root). In the algebraic reading take $M$ to be the greatest-rank sublattice of the integer kernel minimizing log covolume plus $u=\ln\sqrt2$ times codimension. Write $k$ for that codimension, $H$ for the log Mahler measure of the primitive polynomial gcd of its rows, and

~~~math
        X=S-nH,\qquad Y=\ln\det M+uk-nH.
~~~

The estimates used there give $1\ll Y\ll X\le S$, $X\ll Z$ and $k\ell\ll s^\rho X$ for some absolute $\rho>0$.

Choose

~~~math
 \begin{aligned}
     &B=s^{-\epsilon/3},\qquad \lambda=64s+B\sqrt{Y/n},\qquad p=256\lambda,
     \\ &l=\lceil 64Y/\lambda\rceil,\qquad
        m=\lceil B^2Y/\lambda\rceil,\qquad
       \kappa=B^{-1/2},\qquad \sigma=B^2,\qquad\sigma_0=\sqrt B .
 \end{aligned}                                                        \tag{2}
~~~

We verify all the scale changes in that proof. We have

~~~math
       64s\le\lambda\ll B\sqrt s,\qquad
       \lambda B^6=o(1),\qquad m\ll B\sqrt{nY}=o(n).
~~~

The cost at price $\lambda$ at any width $l\le i\le 2l$ is at most $Y+iH$. In particular it is $O(Y)$ since $H\le s$ and $l s\ll Y$. As every integer lattice has covolume at least one, the codimension there is at most

~~~math
           (Y+iH)/\lambda\le l/64+i/64\le3l/64.
~~~

The codimensions are nonincreasing by shift inclusions, so there is a consecutive equality at $w,w+1$ in this interval. As in the [width argument](keeping-the-ordinary-count-on-a-sparse-binary-subset.md#changing-the-width-of-the-recurrence) this gives the monic unit recurrence of degree $d$ and shift volumes $`F_i`$, in logarithms, with

~~~math
         d\ell\ll Y,\qquad F_{w+1}-F_w\le\lambda,\qquad
            F_n-F_m\le n\lambda.
~~~

Indeed the log measure of the recurrence is $O(Y/w)=O(\lambda)$ by Jensen, $`F_{2w}\le2F_w+d\lambda=O(Y)`$, and $\ln(1/\lambda)\gg\ell$ in the projected column bound. The quotient and endpoint bounds at $w$ still use the minimizing price $\lambda$. In the [biased suffix calculation](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#entropy-before-the-final-quotient), $m/w\asymp B^2$ and $q=\lfloor B\rfloor$ yield

~~~math
        \frac{2qw}{m}+\kappa^2+\lambda\ll1/B,\qquad
         w e^{-cq}+m e^{-c/\lambda}\ll_\epsilon Y/B .
~~~

Thus the suffix entropy error is $`O_\epsilon(Y/B)`$ as before.

For the orthogonal projection off the fitting shifts at width $n$ use the columns $`f_j`$ and the [weighted backwards selection](keeping-the-ordinary-count-on-a-sparse-binary-subset.md#a-different-weight-at-each-site). Its weights $`p_j=p+B^3\|f_j\|`$ are at most $1/2$ for sufficiently small $s$, since $`\|f_j\|^2\le2\lambda`$. The inversion test uses $`3\lambda/p=3/256<67/3200`$. Including the suffix and at most $4pn$ prescribed sites, the determinant calculation gives

~~~math
 \begin{aligned}
     |I|&\ll m+np+B^3\sqrt{nd}+d\ln(1/p)+F_n-F_m
        \\ &\ll S+B\sqrt{nY}+B^3\sqrt{nY/\ell}
          \ll S+B^3\sqrt{nX/\ell}.
 \end{aligned}                                                        \tag{3}
~~~

Here $\sqrt\ell\le B^2$ eventually. This use of $\lambda$ keeps the linear contribution $ns$ free of any growing factor.

For the [Gaussian inverse and the prescribed sites](keeping-the-ordinary-count-on-a-sparse-binary-subset.md#the-inverse-used-in-the-strips), the squared row norm bound $B^{-6}$ and total bound $d/p$ give a first strip cost $`O((d/p)B^6 e^{-cB})=O_\epsilon(d/B^2)`$ since $p\ge s$. The second strip exponent is at least a constant times $1/(\lambda B^2)\ge B^2$. The sampled centers with inclusion probability $p$ still have mean square correction $O(dp\kappa^2)$ and $\ln(1/(p\kappa))=O(\ell)$. Thus the integrated entropy bound loses at most $`O_\epsilon(k\ell+Y/B)`$. Combining with the [bound for the loss (7)](keeping-the-ordinary-count-on-a-sparse-binary-subset.md#consequences-for-the-loss) gives (1) with $\delta=\min(\rho,1/48,\epsilon/3)$, reducing $\rho$ if necessary.

## A weighted bound for the number of extra sites

At $`n_j=2^j`$ use the minimum $`S_j=n_j s_j`$ and write

~~~math
          t_j=\ln(s_j/s_{j+1}).
~~~

Take any winner at each length and any masks obtained in (1). The rates are nonincreasing by concatenation and $`s_j/2\le s_{j+1}`$ since the longer word contains the shorter one. In particular $`0\le t_j\le\ln2`$. Since $`Z\le2n_j(s_j-s_{j+1})`$ at that winner, for a sufficiently large absolute $C$ the fraction beyond the linear allowance satisfies

~~~math
       b_j:=\frac{(|I_j|-C S_j)_+}{n_j}
           \ll s_j^{1/2-\epsilon}
                   \sqrt{\frac{t_j}{\ln(1/s_j)}} .                     \tag{4}
~~~

For $`0\le\eta<1-2\epsilon`$ and every $J$ with $`s_J`$ sufficiently small,

~~~math
       \boxed{\displaystyle
            \sum_{j\ge J}s_j^{-\eta} b_j^2
             \ll_{\epsilon,\eta}
                 \frac{s_J^{1-2\epsilon-\eta}}{\ln(1/s_J)} .}          \tag{5}
~~~

Indeed $`s_j t_j\le2(s_j-s_{j+1})`$. Square (4), use $`\ln(1/s_j)\ge\ln(1/s_J)`$ and integrate $u^{-2\epsilon-\eta}$ over the disjoint intervals $`[s_{j+1},s_j]`$. More generally (4) bounds the same sum on **any** collection of indices by a constant times the sum there of $`s_j^{1-2\epsilon-\eta}t_j/\ln(1/s_j)`$.

## The exceptional lengths

For any $a>0$ discard the indices where $`t_j>s_j^a`$. Through index $m$ their number is at most

~~~math
       \sum_{j\le m}s_j^{-a}t_j\ll_a s_{m+1}^{-a} .                  \tag{6}
~~~

This follows by the same integral comparison, now with $u^{-1-a}$. On the remaining indices (4) gives

~~~math
      |I_j|\ll S_j+
          n_j s_j^{(1+a)/2-\epsilon}/\sqrt{\ln(1/s_j)} .
~~~

At small $`s_j`$ the winner has degree at most $`n_j`$ and log measure at most $`s_j`$, so the [degree lower bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives $`s_j\gg(\ln j/j)^3`$. At bounded degrees the measure has a positive lower bound by finiteness at bounded measure. Thus for $a=1/3$ there are at most $O(m/\ln m)$ exceptional indices through $m$. For every fixed $`a<1/3`$ the exceptional set even has finite sum of reciprocals, by summing (6) over dyadic intervals of indices. Taking $\epsilon$ a little smaller and $a$ a little below $1/3$ yields the bound $`O_\epsilon(n_j s_j^{2/3-\epsilon})`$ outside such a set.

This last density conclusion concerns the indices. It does not bound the proportion of the total log drop $`\sum t_j`$ carried by the exceptional indices. The weighted estimate (5) controls the squared excess size of the masks at all indices.
