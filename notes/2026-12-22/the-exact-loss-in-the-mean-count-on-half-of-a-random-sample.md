# The exact loss in the mean count on half of a random sample

The [doubling test](a-doubling-test-on-a-prescribed-number-of-random-powers.md#why-passing-would-be-exponentially-rare) uses an average over half of a sample. We compute the large deviation rate for the outer sample with the inner average **inside the logarithm**. A single initial interval attains this rate.

## The law

Let $\beta$ run through nontorsion algebraic units of degree $d$ with $H=\ln M(\beta)\to0$. Take the powers on $[0,W)$ with $d\ln(6W)=o(WH)$ and $WH\to\infty$. The conclusions also hold at any reduction preserving all equalities of binary sums. Put $L=\ln2$, $h=L/2$ and take $k=2m$ with $k h\sim WH$.

Draw a uniform $k$-set $T$ and put

~~~math
       Y_A=\#\left\{\sum_{i\in J}\beta^i:J\subseteq A\right\},
       \qquad
       Z(T)=\binom km^{-1}\sum_{A\subseteq T,\ |A|=m}Y_A,
       \qquad
       X(T)=\frac1k\ln\frac{2^m}{Z(T)}.
~~~

Write $D(r\Vert z)=r\ln(r/z)+(1-r)\ln((1-r)/(1-z))$, with the usual limiting conventions. For $0\le z\le r\le1$ set

~~~math
 \begin{aligned}
   B(r,z)&=\max_{\substack{v,w\ge0\\ v+w\le h}}
       \{(r-z)(v+w)-(1-r)\ln\cosh v-r\ln\cosh w\},
    \\ I(u)&=\min\{D(r\Vert z):0\le z\le r\le1,\ B(r,z)\ge u\}.
 \end{aligned}
~~~

Then for every $`0<u<h`$,

~~~math
         \boxed{\displaystyle
             \lim -\frac1k\ln\Pr\{X(T)\ge u\}=I(u).}                 \tag{1}
~~~

Here $z$ is the fraction of the original positions in a prefix, and $r$ is the fraction of the sample in it. The minimum is positive and finite. The [adjacent ratio estimate](alternating-differences-at-almost-every-sample-size.md#the-ratio-on-adjacent-sizes) implies that passing the doubling or sign test on these inputs requires $X(T)\ge c$ for some absolute $c>0$ eventually. Thus (1) bounds the passing probability by $\exp(-k I(c)+o(k))$ after reducing $c$ if necessary. We do not claim a reverse implication from loss to passing.

For $q>0$ the corresponding moment has the following transition,

~~~math
 \boxed{\displaystyle
     \lim\frac1k\ln\mathbb E\left(\frac{2^m}{Z(T)}\right)^q
       =\max_{0\le z\le r\le1}\{qB(r,z)-D(r\Vert z)\}
       \begin{cases}
           =0&0\lt q\le q_*,
           \\ \gt 0&q>q_*,
       \end{cases}}                                                  \tag{2}
~~~

where $`q_*`$ is the unique positive solution of $(2/3)^q=1-q(\ln2)/2$. In particular $`\lim_{u\downarrow0} I(u)/u=q_*`$. This linear rate at the origin is stronger than the quadratic estimate obtained by exposing positions one at a time.

## A list that works simultaneously on the inner samples

Here an exceptional probability is superexponentially small on scale $k$ if its $`k`$th root tends to zero. There is a deterministic family $\mathcal F\subset[0,1]^W$ of size $\exp(o(k))$ such that, except with superexponentially small probability on a uniform $m$-set $A$,

~~~math
      \ln Y_A\ge mL+
          L\min_{F\in\mathcal F}
                \left(m\bar F-\sum_{i\in A}F_i\right)-o(k),
       \qquad \bar F=W^{-1}\sum_i F_i.                              \tag{3}
~~~

The list must be chosen before $T$. Fix $C,\epsilon>0$. Take any collection of $m$-sets of uniform probability at least $e^{-Ck}$. Its conditional uniform law has relative entropy $`O_C(k)`$ against independent retention of odds $H$. Indeed the log probability of the $`m`$th layer under those odds is $\ln\binom Wm+m\ln H-W\ln(1+H)=O(k)$ in absolute value, by $WH\sim mL$.

By the [deletion coupling (4)](../2026-12-20/fractional-moments-of-balanced-signings-on-a-random-set.md#a-deletion-estimate-for-laws-on-sets), deleting an expected $`O_C(k/\ln b)`$ sites gives a law with insertion odds at most $bH$ for any large fixed $b$. Apply the [short description inequality (3)](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#what-needs-to-be-proved) at fair bits to the remaining mask. The negative log collision probability there is at most $`\ln Y_A`$ by Cauchy–Schwarz and monotonicity of counts. Reinstating a site costs at most $L$ on the right of (3), and replacing $`H\sum F_i`$ by $mL\bar F$ costs $o(k)$. Choose $b$ sufficiently large and then the tolerance sufficiently small. This proves the lower bound in (3) **in mean on the collection**, with error $\epsilon k/2$.

As in the [deterministic list extraction](../2026-12-20/locating-both-lists-of-an-equal-sum-from-a-short-sample.md#separating-the-noise-from-the-positions-of-the-lists), take the best entry for each mask and fix the independent seed. One can discard lists with size above $(1+k)$ times their expectation at a cost $o(k)$ since all displayed costs are bounded by $2mL$. Thus the list is deterministic and can be taken of size at most $e^{\epsilon k}$ for all sufficiently large inputs, uniformly over the collections. Otherwise one could select a violating sequence and apply the cited subsequence estimate with a smaller tolerance there.

The error before subtracting the tolerance, namely the proposed right side minus $`\ln Y_A`$, is at least $-mL$. Hence a proportion bounded below in terms of $\epsilon$ satisfies (3) with error $\epsilon k$, by the mean bound. Remove those sets and apply the same argument to the rest while their original probability is at least $e^{-Ck}$. After $`O_{C,\epsilon}(k)`$ steps the union of the lists works on all but that probability. Let $C$ grow and $\epsilon$ decrease sufficiently slowly to obtain (3).

In particular, outside an event of superexponentially small probability over $T$, (3) holds for **every** half $A$ of $T$, by a union bound over at most $2^k$ choices.

## Taking the average inside the logarithm

Put $g(t)=t-\ln\cosh t=\ln(1+\tanh t)$. For any vector $t$ write $\bar t$ for its population average and $`\langle t\rangle_T`$ for its sample average. We show that outside the same exceptional event,

~~~math
      X(T)\le o(1)+
         \max_{t\in\mathcal L}\{\langle g(t)\rangle_T-\bar t\},       \tag{4}
~~~

where $\mathcal L$ is deterministic of size $\exp(o(k))$, and each vector on it takes values in an interval $[-a,h-a]$ for some $0\le a\le h$.

Let $S(p)=-p\ln p-(1-p)\ln(1-p)$. Choose $`p_i\in[0,1]`$ for $i\in T$ with $`\sum p_i=m`$. Independently retain sites with these probabilities and adjust the resulting set to size $m$ by adding or removing the required number of sites in index order. This costs $O(\sqrt{k})$ expected changes by the variance bound. The entropy of the adjusted set is at least $`\sum_i S(p_i)-o(k)`$ since the change mask has entropy at most $kS(O(k^{-1/2}))$ by subadditivity and concavity. For the original draw the expected maximum over $\mathcal F$ of the absolute difference between the selected sum of $`F_i`$ and $`\sum p_i F_i`$ is $o(k)$ by Hoeffding and the list size. Adjusting the size preserves this error bound.

The log of a sum is at least the mean log summand plus the entropy under any distribution on its indices. Apply this to $Z(T)$ using the adjusted set and (3). We get

~~~math
 X(T)\le L-\max_{\sum p_i=m}\min_{F\in\mathop{\mathrm{conv}}\mathcal F}
     \left\{\frac1k\sum_{i\in T}(S(p_i)-L p_i F_i)
                            +h\bar F\right\}+o(1).
~~~

Taking the convex hull preserves the linear minimum. The expression is continuous, concave in the probabilities and affine in $F$, so the compact convex minimax theorem interchanges the two optimizations. For fixed $F$ the maximum over the probabilities of the first term in braces equals

~~~math
           \min_{0\le\lambda\le L}
                  \left\{\frac1k\sum_{i\in T}
                    \ln(1+e^{\lambda-L F_i})-\lambda/2\right\}.
~~~

Indeed choose $\lambda$ so the maximizing probabilities $`1/(1+e^{L F_i-\lambda})`$ sum to $m$. Setting $`t_i=h F_i-\lambda/2`$ now gives the expression on the right of (4).

A list still suffices after convexification. For each $F$ in the convex hull, take the average of $b$ independent list entries of mean $F$. Its expected mean absolute error both on $T$ and on the whole population is at most $1/\sqrt b$. Pick one such average with the sum of these errors at most $2/\sqrt b$. Choose $b\to\infty$ so slowly that $`b\ln|\mathcal F|=o(k)`$. Take all such averages and a mesh of spacing at most $1/k$ for $\lambda$ with $O(k)$ points. The function $g$ is Lipschitz, proving (4).

## A prefix gives the reverse estimate

Fix $`0<z<1`$ and let $R$ be the first $\lfloor zW\rfloor$ positions. The [embedding bound](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) gives $`\ln Y_R\le mL z+o(k)`$. For any half $A$ of $T$,

~~~math
           \ln Y_A\le mL+\min(0,mL z-L|A\cap R|)+o(k).
~~~

Take $`r=|T\cap R|/k`$ and any $v,w\ge0$ with $v+w\le h$. Use $`F_i=((v+w)/h)\mathbf1_R(i)`$, so interpolation between the two upper bounds gives $`\ln Y_A\le mL+L(m\bar F-\sum_{i\in A}F_i)+o(k)`$. For $\lambda=2v$ use

~~~math
         \sum_{A\subseteq T,\ |A|=m}e^{-L\sum_{i\in A}F_i}
            \le e^{-\lambda m}\prod_{i\in T}(1+e^{\lambda-LF_i}).
~~~

Since $\ln\binom km=kL+o(k)$ this gives

~~~math
      X(T)\ge (1-r)g(-v)+r g(w)+(1-z)v-zw-o(1).
~~~

Maximizing yields $X(T)\ge B(r,z)-o(1)$ when $r\ge z$. A prescribed nearest integer to $rk$ in the prefix has probability $\exp(-kD(r\Vert z)+o(k))$ by the hypergeometric formula and $k=o(W)$.

For $`0<u<h`$, $I(u)$ is positive by compactness and vanishing of $B$ on the diagonal. It is finite since $B(1,z)\ge(1-z)h$. The minimum is unchanged as an infimum with $B>u$, since any finite-cost minimizer has $`0<z<1`$ and decreasing $z$ slightly strictly increases any positive objective. This proves the probability lower bound in (1) and right continuity of $I$. Compactness and lower semicontinuity of $D$ give left continuity. As $u\uparrow h$ the cost tends to infinity since $B\le h(r-z)$.

## Why two proportions suffice for the upper bound

For $0\le a\le h$ set $`J_a=[-a,h-a]`$ and for $q\ge0$ define

~~~math
 \Phi_a(q)=\max_{\nu}
       \left\{\ln\int e^{qg(t)}\,d\nu(t)-q\int t\,d\nu(t)\right\},
~~~

over probability measures on $`J_a`$. For each fixed vector in (4) with values there, the normalized log exponential moment at parameter $kq$ is at most $`\Phi_a(q)+o(1)`$. Indeed the vector has a population distribution $\nu$, and sampling with replacement gives its displayed objective exactly. Conditioning the independent sample to have distinct positions costs at most $o(k)$ in log probability since $k=o(W)$.

Write $G(t)=e^{qg(t)}$. For $q>0$ the maximizing probability measure is unique and supported on at most two points. To see this, take a maximizer by compactness and put $`A=\int G\,d\nu`$. Perturbation toward any point mass shows that the measure is supported on the maximizers of $G(t)/A-qt$. Since

~~~math
       G''(t)=qG(t)(1-\tanh t)
                    \big((q-1)-(q+1)\tanh t\big),
~~~

the function is strictly convex then strictly concave, allowing either part to be empty. There are at most two maximizers, with the smaller necessarily the left endpoint in the two-point case. All maximizing measures have the same $A$ by strict concavity of the logarithm in $A$. The value of $A$ fixes the proportions on the possible maximizers since $G$ is strictly increasing. This proves uniqueness.

It follows that $`\Phi_a`$ is differentiable for $q>0$, with

~~~math
       \Phi_a'(q)=\int g\,d\xi-\int t\,d\nu,\qquad
                           d\xi=G\,d\nu/A.                            \tag{5}
~~~

Indeed the optimizers at neighboring parameters converge weakly to the unique optimizer by compactness, and the difference quotient is squeezed by freezing first one optimizer and then the other. At zero $`\Phi_a(q)=O(q^2)`$ by $g(t)\le t$, uniform Taylor expansion and the point mass at zero. As $q\to\infty$, $`\Phi_a(q)/q\to g(h-a)+a`$. For the lower bound place arbitrarily small fixed positive mass at $h-a$ and the rest at $-a$. The upper bound is immediate.

For $`0<u<g(h-a)+a`$ the maximum of $`qu-\Phi_a(q)`$ over $q\ge0$ is therefore attained at some finite positive $q$. By (5) its value is $D(\xi\Vert\nu)$ and $`u=\int g\,d\xi-\int t\,d\nu`$. A one-point measure cannot yield positive $u$. Write $z,r$ for the masses of $\nu,\xi$ at the larger of the two points, so $r>z$. The distance between the points is at most $h$. If both points are negative, shifting both right until the larger reaches zero increases the expression for $u$ since $g'(t)\ge1$ there. Otherwise the two points already straddle zero. In either case $B(r,z)\ge u$. Thus

~~~math
                     \sup_{q\ge0}(qu-\Phi_a(q))\ge I(u).
~~~

For $u$ above or at $g(h-a)+a$ but below $h$, the same inequality holds. Above that endpoint the supremum is infinite. At equality one can also see divergence directly. Write $b=h-a$ and split the integral of $G/G(b)$ at the midpoint of $`J_a`$. If $z'$ is the mass in the upper half, then

~~~math
  \Phi_a(q)-q(g(b)+a)
      \le \max_{0\le z'\le1}
            \big\{\ln(z'+e^{-q(g(b)-g(b-h/2))})-q h z'/2\big\}
                   \longrightarrow-\infty.
~~~

For each $a$ choose a finite $q$ achieving the required lower bound within any fixed tolerance. The same choice works within twice the tolerance in a neighborhood of $a$, by continuity of $`\Phi_a(q)`$ in $a$ using translation of measures. A finite cover now gives a uniform exponential Markov bound. Apply it to the list in (4) and use its subexponential size. This gives the upper bound in (1).

## The threshold

Since $0\le X\le h$, (1) gives the moment limit $`\sup_{0\le u<h}(qu-I(u))`$ with $I(0)=0$, by partitioning into intervals of arbitrarily small fixed length. This equals the maximum in (2) directly from the definition of $I$, since $B=h$ requires infinite cost.

For $`0<q\le q_*`$ we have

~~~math
                   (1+\tanh t)^q\le 1+qt
                             \qquad (-h\le t\le h).                 \tag{6}
~~~

In fact $(2/3)^q-1+qh$ is strictly convex in $q$, has negative derivative at zero and is positive at one, so $`0<q_*<1`$. At $t=-h$ inequality (6) is the defining inequality for this range. On the concave part of $G$ the tangent at zero gives (6). The convex part, if present, is on the left and the endpoint inequalities suffice there. Thus $`\Phi_a(q)=0`$ for every $a$, by $\ln(1+x)\le x$ and the point mass at zero. Applying (4) to this moment gives the zero part of (2).

Conversely, take the two points $-h,0$ with masses $\delta,1-\delta$ for $\nu$. Then

~~~math
        \ln\int G\,d\nu-q\int t\,d\nu
         =\delta\big((2/3)^q-1+qh\big)+O_q(\delta^2).
~~~

With $\xi$ as in (5), this expression equals $`q(\int g\,d\xi-\int t\,d\nu)-D(\xi\Vert\nu)`$, hence is bounded above by the maximum in (2). This proves positivity above $`q_*`$. At $`q=q_*`$ put $`c=(2/3)^{q_*}`$. The same choice gives

~~~math
          \int g\,d\xi-\int t\,d\nu
                     =\delta(h+c\ln(2/3))+O(\delta^2).
~~~

The linear coefficient is positive by strict convexity at the positive crossing. Thus for every sufficiently small $u>0$ one can choose $\delta=O(u)$ making this expression exactly $u$, by continuity. This gives $`I(u)\le q_*u+O(u^2)`$, while the zero moment rate gives $`I(u)\ge q_*u`$. This proves the asserted slope.
