# A single weighted family of binary words at an arbitrary starting set

Use the [retained powers and the entire range of sample sizes](the-cost-of-adding-random-powers-to-an-arbitrary-set.md#at-the-retained-powers) under failure of uniform growth. In particular $O$ is a uniform $l$-set of the $n$ positions, $R=\ln(nh/l)\to\infty$, $R=o(l)$ and $hR^3\to0$. Write $s(u)$ for the sum of a binary word on any specified positions. Fix a nonnegative function $f$ on the prime cycle with counting norms

~~~math
                \|f\|_2=1,\qquad \ln\|f\|_1^2\le Cl .
~~~

For a nonempty starting set $B$ one may take $`f=1_B/\sqrt{|B|}`$. Put

~~~math
     g(d)=\sum_x f(x)f(x+d),\qquad
     W_I(u,v)=g(s(u)-s(v)),\qquad
     \lambda(I)=\|W_I\|_{2\to2}.
~~~

The matrix is indexed by **words**, including all repetitions of a sum. For fixed $C>0$ and $`0<\eta<1`$ we have, uniformly in $f$,

~~~math
 \boxed{\displaystyle
   \frac1l\ln\Pr\{\lambda(O)\ge 2^{\eta l}\}
        \le -\eta R+\mathcal H(\eta)+\eta\ln C+o(1).}                 \tag{1}
~~~

Here $\mathcal H$ is binary entropy in nats. The bound is sharp to the displayed precision. Indeed $\lambda(I)$ is the maximum of

~~~math
          \left\|\sum_{u}a_u f(\,\cdot-s(u))\right\|_2^2
              \qquad(a_u\ge0,\ \sum_u a_u^2=1)
~~~

since $`W_I`$ is a nonnegative Gram matrix. For the normalized indicator and constant coefficients this is at least $`2^{|I|}|B|/|B+A(I)|`$ by Cauchy–Schwarz. Thus the segment construction in the [support estimate](the-cost-of-adding-random-powers-to-an-arbitrary-set.md#the-threshold-and-attainment) attains (1).

## A moment with one common reference word

For an integer $k$ with $k\ln2=R+O(1)$ let

~~~math
   T(I)=2^{-(k+1)|I|}\sum_{u,v_1,\ldots,v_k}
              \prod_{j=1}^k W_I(u,v_j),\qquad
   G(z)=\sum_{I} z^{|I|}T(I).
~~~

We claim, for each fixed $a>0$ and $z=ah$,

~~~math
                 \ln G(z)\le nz2^{-k}+aCl+o(l).                     \tag{2}
~~~

Use uniform character measure $\mu$ and $`\nu=|\widehat f|^2\mu`$ with the counting Fourier transform. This is a probability of density at most $e^{Cl}$ and its character average at $d$ is $g(d)$. For $k$ characters let

~~~math
           \Phi_{i,j}=\prod_{r=1}^j(1+\chi_r(y_i))/2 .
~~~

Averaging over the reference bit takes the real part of the product for the other bits. Hence $`G(z)=\mathbb E_{\nu^k}\prod_i(1+z\Re\Phi_{i,k})`$. Tilt $\nu^k$ by this positive product divided by $G(z)$. Write $\mathbb E$ for this tilted law, $K'$ for its entropy relative to $\nu^k$, and $K$ for its entropy relative to $\mu^k$. Then

~~~math
       K\le K'+kCl,\qquad
       \ln G(z)\le z\,\mathbb E\sum_i\Re\Phi_{i,k}-K'.
~~~

We give details of the error estimate since $R$ can be comparable with $\ln(1/h)$. As in the [cutoff before the last character](the-largest-binary-fiber-at-a-prescribed-loss-of-bits.md#a-cutoff-before-the-last-character), fix a small $\delta>0$ and $m=\lfloor(1-\delta)k\rfloor$. With $`E=\{i:|\Phi_{i,m}|>e^{-c_\delta m}\}`$ for a suitable $`c_\delta>0`$,

~~~math
 \begin{aligned}
 \mathbb E|E|&\le ne^{-3m}
       +\frac{1+2\delta}{1-2\delta}\frac{K}{mh},
 \\ \sum_i\Re\Phi_{i,k}
      &\le n2^{-k}+(1+2^{m-k})|E|
              +\sum_{j=1}^k\Re\sum_i u_{i,j}\chi_j(y_i).
 \end{aligned}
~~~

Here $`u_{i,j}=2^{j-k-1}\Phi_{i,j-1}`$, set to zero on $E$ for $j>m$. They are known before step $j$ and have magnitude at most $`e^{-c'_\delta k}`$. The bounds follow by [the large product estimate (6)](a-relative-error-for-growing-collision-moments-on-one-set.md#sites-with-large-product) and expanding the recursion for $\Phi$. The pressure hypotheses on the prime cycle are checked in the [starting set calculation](the-cost-of-adding-random-powers-to-an-arbitrary-set.md#at-the-retained-powers).

We retain the squares of these coefficients. By [the joint law estimate (5)](a-relative-error-for-growing-collision-moments-on-one-set.md) divided by its generating variable and taken at zero,

~~~math
 \mathbb E\sum_i |\Phi_{i,j}|^2\ll n2^{-j}+K/h,\qquad
 \mathbb E\sum_{i,j}|u_{i,j}|^2\ll n2^{-k}+K/h.                        \tag{3}
~~~

The first bound uses the marginal entropy at most $K$, with the trivial bound for bounded $j$. The second follows by summing with weights $4^{j-k-1}$ at index $j-1$.

Put $t=kh/\delta$. For fixed earlier characters at step $j$, split the coefficients by dyadic magnitude down to $2^{-2k}$, including a final class below this level. With $M=O(k)$ classes use Hölder with exponent $M$ on each exponential. On a class $J$ of upper endpoint $b$ the log integral at parameter $Mt$ is at most

~~~math
      O_\delta\left(|J|\left[h\exp(-e^{c''_\delta k})+(Mtb)^2\right]\right).
~~~

Indeed put $v=Mtb$. Each exponential factor is bounded by its linearization times $\exp(O(v^2))$. In the integral of the product of linear factors, take absolute values of the coefficients of the surviving signed returns and raise their magnitudes to $v/2$. These returns lift to the unit of log measure $H\sim h$. Bound the resulting linear product integral by the exponential integral at $v$ there. The [arbitrary gaps estimate](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#arbitrary-gaps-between-the-selected-positions) gives the bound since $`v/H\le e^{-c'''_\delta k}`$ for all nonempty classes, with positive constants depending on $\delta$.

Divide by $Mt$ and sum over the classes. The entropy inequality conditionally at step $j$ costs in addition its conditional entropy divided by $t$. By the chain rule and (3), the mean of the entire increment sum is at most

~~~math
     \frac Kt+O_\delta\left(
       n\exp(-e^{c''_\delta k})+
       kt(n2^{-k}+K/h+kn2^{-4k})\right)
      =\frac{\delta K}{kh}+o(n2^{-k})+o(K/(kh)).
~~~

Here $k^3 h\to0$. It follows that the coefficient of $K$ after multiplication by $z$ is at most $(1+O(\delta)+o(1))a/k$. Use $K\le K'+kCl$, absorb the $K'$ term, and then let $\delta\downarrow0$. This proves (2) since $nz2^{-k}=O(l)$.

## Removing common completions for a nonuniform family

Let $`N_d(I)`$ be the sum over $d$-subsets of $I$ of the weights $`\prod_j W(u,v_j)`$ on ordered tuples restricted to that subset, with both bits occurring at every one of its sites. Unused positions give two choices of a common bit and have no effect on the weights. Put $w=z2^{-k}/(1+z2^{-k})$. Then

~~~math
       \sum_d(w/2)^d N_d([0,n))
            =G(z)/(1+z2^{-k})^n\le \exp(aCl+o(l)).                   \tag{4}
~~~

The bound follows from (2) and $nz2^{-k}=O(l)=o(n)$.

Suppose $\lambda(O)\ge 2^{\eta l}$. Then some nonempty family $\mathcal F$ of words on $O$ has every internal row sum at least

~~~math
                   r=\frac{2^{\eta l}}{2(1+l\ln2)} .
~~~

Indeed let $D$ be the maximum of the average internal row sum over nonempty subfamilies. For decreasing nonnegative unit coefficients $`a_i`$ in an ordering of the $N=2^l$ words, the triangle inequality applied to the Gram vectors gives

~~~math
   \left\|\sum_i a_i f(\cdot-s(u_i))\right\|_2
    \le \sqrt D\sum_{i=1}^N (a_i-a_{i+1})\sqrt i
    \le \sqrt{D(1+\ln N)} ,
~~~

where $`a_{N+1}=0`$. The last step uses Cauchy–Schwarz on the increments of $\sqrt i$. In a maximizing family successively discard any word of current row sum less than $D/2$. Each removal decreases total weight by less than $D$, so some words remain.

Fix $u$ in $\mathcal F$ and draw the $k$ other words independently in $\mathcal F$ with probabilities proportional to $`W_O(u,v)`$. For $J\subseteq O$ let $`m_J(u)`$ count members of $\mathcal F$ agreeing with $u$ off $J$. Since $0\le W\le1$, the probability that every draw agrees there is at most $`(m_J(u)/r)^k`$. Put $\gamma=k^{-1/2}$. Except with probability at most $2^l e^{-\gamma lk}=o(1)$, the actual set $J$ of varying sites satisfies

~~~math
          m_J(u)\ge r e^{-\gamma l},\qquad
          |J|\ge d_0=\lceil\log_2(r e^{-\gamma l})\rceil .
~~~

The second inequality follows from $`m_J(u)\le 2^{|J|}`$. For a fixed $J$ the classes of words agreeing off $J$ partition $\mathcal F$. Thus a restricted tuple satisfying this condition has at most $`|\mathcal F|e^{\gamma l}/r`$ possible common completions. The qualifying full tuples have total weight at least $`|\mathcal F|r^k/2`$ by summing over $u$. Cancelling the size of the family gives

~~~math
             \sum_{d\ge d_0}N_d(O)\ge \tfrac12 e^{-\gamma l}r^{k+1}.
                                                                         \tag{5}
~~~

This cancellation allows a family of any size and any pattern of intersections between its translated copies of $f$.

## Averaging and the finite test

Set $a=\eta/C$ and take $k=\lfloor(R+\ln(a/2)-2)/\ln2\rfloor$. Then

~~~math
           A=\ln\frac{nw}{2l}=R+\ln(a/2)-k\ln2+o(1)
~~~

is positive and bounded. For $`d_0\le d\le l`$, the probability a specified $d$-set is included in $O$ is at most

~~~math
       (l/n)^d\exp(-lF(\eta)+o(l)),\qquad
         F(\eta)=\eta+(1-\eta)\ln(1-\eta).
~~~

Indeed $`d_0/l\to\eta`$, and the falling factorial $`(l)_d/l^d`$ decreases with $d$, so Stirling at $`d_0`$ suffices. Averaging (5) and applying (4) gives

~~~math
 \begin{aligned}
 \frac1l\ln\Pr\{\lambda(O)\ge2^{\eta l}\}
      &\le -(k+1)\eta\ln2-A\eta-F(\eta)+aC+o(1)
      \\ &=-\eta R+\mathcal H(\eta)+\eta\ln C+o(1).
 \end{aligned}
~~~

Here $k\ln l=o(l)$ throughout the stated range since its lower endpoint dominates $\ln(4n)\ln^2(1/s)$ up to a constant, where $s$ is the original minimizing rate and $R=O(\ln(1/s))$. Thus replacing $\ln r$ by $\eta l\ln2$ costs $o(l)$ in the log. This proves (1).

Accordingly the [sufficient test (6)](the-cost-of-adding-random-powers-to-an-arbitrary-set.md#a-sufficient-inequality-with-one-starting-set) can use

~~~math
 \boxed{\displaystyle
      \ln\|f\|_1^2\le l,\qquad
      \Pr_O\{\lambda(O)\ge2^{l/2}\}
        \ \ge\ \left((2+\epsilon)\sqrt{\frac l{nh}}\right)^l .}
~~~

The initial $f$ is fixed before sampling. The maximizing coefficients can be chosen separately on every sample. In particular a sufficient witness on a sample is **any** family of at least $2^{l/2}$ words with average internal row sum at least $2^{l/2}$.

## A formulation with only cardinalities

For $`f=1_B/\sqrt{|B|}`$ put $`r_O(y)=\#\{u:s(u)=y\}`$. The event in the new test may be replaced by

~~~math
   \boxed{\displaystyle
      Q_B(O)=\max_{\varnothing\ne D\subseteq\mathbb F_p}
          \frac{|B|\sum_{y\in D} r_O(y)}{|B+D|}\ge 2^{l/2}.}
~~~

Indeed put equal coefficients on all words with sums in $D$ and zero elsewhere. Cauchy–Schwarz on $B+D$ gives $`\lambda(O)\ge Q_B(O)`$. The set $D$ may be chosen after seeing the sample. Taking $D=A(O)$ recovers the original sufficient event, and a singleton detects the largest individual fiber. A single translate of a set with $`|B+D|/|B|`$ small can suffice even when most words have sums elsewhere.

There is an exact interpretation by assigning loads. Give each word $`|B|`$ units to distribute among the sites in $s(u)+B$, with splitting allowed. Then $`Q_B(O)`$ is the minimum possible maximum load at one site. In fact a capacity $t$ at every site is feasible precisely when every collection of words has demand at most $t$ times the size of its combined neighborhood, by the max-flow min-cut theorem. At fixed set of readings $D$ the greatest demand comes from taking every word with a reading there. This gives precisely the inequalities defining $`Q_B(O)\le t`$.

In either test the threshold $2^{l/2}$ can be reduced by a factor $\exp(o(l/R))$ since this costs $o(l)$ in (5) after raising to the power $k+1$. For example, if $`\ln|B+B|-\ln|B|=o(l/R)`$ it suffices to count samples for which some translate of $B$ receives $2^{l/2}$ words. Establishing the fixed positive probability gain remains open.
