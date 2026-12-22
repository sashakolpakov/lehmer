# The entropy across a cut when one translation is hard to detect

Take $`y_i=T^iy_0`$ for an automorphism of an abelian group and $`y_0\ne0`$. This includes $`y_i=x^i`$ modulo a prime. Use bits for entropy and natural logarithms for exponential rates. Retain sites independently with probability $`0\lt q\lt1`$, and put independent fair bits on the retained sites. Let $`G_s`$ be the entropy of the sum on $[0,s)$ given the mask. Write

~~~math
 J(u,v)=G_u+G_v-G_{u+v}.
~~~

This is the conditional entropy of the sum on the first $u$ positions given both masks and the total on $u+v$ positions. In particular it counts uncertainty in the **intermediate sum**, irrespective of the multiplicities of the individual words.

As in the [single-position experiment](geometric-thinning-at-a-single-translation.md#one-index-on-the-original-word), put $`e_s`$ equal to the conditional entropy of a forced bit at zero with noise at sites $[1,s)$, given the mask and total. Fix $`1\le j\lt n`$, put $a=n-j$, $`e=e_n`$, and let $`d_j`$ be the expected total variation between the fair sum on a rate-$`q`$ mask of $[1,n)$ and its translate by $`y_j`$, computed before averaging over masks.

## A constraint on the intermediate sum

For $0\le e\le1/8$,

~~~math
 \boxed{\displaystyle
 d_j\ge\frac{9(1-q)}{64}
       \exp\left(-\frac{32e}{1-q}J(j,n)\right).}          \tag{1}
~~~

The same bound holds with $J(j,a)$ and $`e_{n+j}`$ in place of $J(j,n)$ and $e$ if $`e_{n+j}\le1/8`$. Thus one may use either the original endpoint entropy or the original cut. In the regime $`q+e+d_j\to0`$, write $`L=\ln(1/d_j)`$. We obtain

~~~math
 \boxed{\displaystyle
            e J(j,n)\ge(1/2-o(1))L .}                                \tag{2}
~~~

Also $`e_{n+j} J(j,a)\ge(1/2-o(1))L`$ if $`e_{n+j}\to0`$.

The [count on one side](the-exact-count-on-one-side-of-a-forced-bit.md#what-this-excludes) forces $`jq e^2\gtrsim L`$. Equation (2) imposes a further restriction even when $j$ is arbitrarily large. It requires at least $2^{(1/2-o(1))L/e}$ different readings at the cut over some fixed total and mask. The old comparison obtained by deleting every site in a block of length comparable to $L/q$ alone would charge only order $L$ bits. We use many more sites but decrease each retention probability only slightly.

## A bound for every block and every change of rate

For $1\le t\le j$ use width $N=n+t$ and let $R$ be the entropy of the sampled bits on $[j,j+t)$ given the mask and sum. Write $`C_{t,N}`$ for the [count of decisive deletions](how-often-can-a-block-decide-the-first-bit.md#telescoping-along-consecutive-lists) at this width, same $j$, block length $t$. Thus the mask for its endpoint tests lives on $[1,N)$. The exact telescoping formula gives

~~~math
 q\mathbb E C_{t,N}
    =R-\big(qt-G_{a+t}+G_a\big).
~~~

We have $`G_s-G_{s-1}=q(1-e_s)`$ by conditioning on the first site. The numbers $`e_s`$ increase weakly by adding independent noise, so $`G_s`$ is concave and $J$ is nondecreasing in each variable. In particular $`0\le qt-G_{a+t}+G_a\le qte`$ since $a+t\le n$. On revealing the block, the sum on the two remaining intervals has entropy at most $`G_j+G_a`$. Consequently

~~~math
 \begin{aligned}
 R&\le qt-G_N+G_j+G_a
  \\ &\le \min\{qte+J(j,a+t),\ qt e_{n+j}+J(j,a)\},
 \\ q\mathbb E C_{t,N}&\le J(j,a+t)\le J(j,n).
 \end{aligned}                                                        \tag{3}
~~~

For $0\le\lambda\le1$ put $v=(1-\lambda)q$. With $`K\sim\mathop{\mathrm{Bin}}(t-1,q)`$ define the likelihood ratio

~~~math
 W=\left(\frac vq\right)^K
        \left(\frac{1-v}{1-q}\right)^{t-1-K}.
~~~

Use $0^0=1$. For any $`A\gt0`$,

~~~math
 \frac R{qt}\ge\lambda\left(1-
       \Pr_{\mathop{\mathrm{Bin}}(t-1,v)}(W\gt A)
                           -\frac{A d_j}{1-q}\right),                 \tag{4}
~~~

where in the probability the binomial parameter for $K$ is changed to $v$. Another bound is

~~~math
 \frac R{qt}\ge\lambda\left(1-
      \sqrt{\frac{d_j}{1-q}
       \exp\left(\frac{(t-1)q\lambda^2}{1-q}\right)}\right).           \tag{5}
~~~

Indeed vary the block rate from $v$ to $q$ with all other rates unchanged. At any rate the derivative of the block conditional entropy is the sum of the conditional entropies of the individual bits forced in that block. This follows by writing the block entropy as expected number of sampled block bits minus entropy of the full sum plus entropy of the complementary sum. The derivatives increase with rate. Thus $R/(qt)$ dominates $\lambda$ times the mean forced entropy at rate $v$.

For each forced site $j+s$, $`0\le s\lt t`$, the conditional entropy in bits is at least one minus the variation for this shift by the binary entropy chord. At the original rate $q$ the mean variation here is at most $`d_j/(1-q)`$. Indeed condition on omission of $j$ in the original experiment and shift all its noise sites by $s$, which fits inside $[0,N)$ missing $j+s$. Fill out the remaining sites with independent noise. This is the same comparison as in [the prefix tilt](tilting-the-prefix-to-keep-a-bit-detectable.md#varying-the-probability-only-on-the-first-block). Changing the rate of the other $t-1$ block sites now multiplies the mask law by $W$. Splitting at $A$ proves (4), and Cauchy–Schwarz gives (5) since the variation lies in $[0,1]$ and $`\mathbb E_q W^2=(1+q\lambda^2/(1-q))^{t-1}`$.

## Optimizing the length

Use $`(E,J_*)=(e,J(j,n))`$ or $`(e_{n+j},J(j,a))`$, so $`R/(qt)\le E+J_* /(qt)`$ by (3). If $`J_*\ge qEj`$, the [geometric estimate (1)](geometric-thinning-at-a-single-translation.md#one-index-on-the-original-word) gives (1) directly since $e\le E$. Otherwise take $`t=\lceil J_* /(q E)\rceil`$ if $`J_*\gt 0`$ and $t=1$ if $`J_*=0`$. Thus $1\le t\le j$ and $R/(qt)\le2E$. Using $\lambda=4E$ in (5) proves a stronger bound

~~~math
       d_j\ge\frac{1-q}{4}
                   \exp\left(-\frac{16E J_*}{1-q}\right).
~~~

For the limiting estimate let $`q+E+d_j\to0`$. Eventually $`E\gt 0`$ by the geometric estimate, and $`d_j\gt 0`$ by considering the empty mask. Put

~~~math
              t=\left\lfloor\frac{L}{2q E^2}\right\rfloor .
~~~

Then $t\to\infty$ and $t\le j$ by the [one-sided count bound (8)](the-exact-count-on-one-side-of-a-forced-bit.md#a-joint-limit-in-the-tail), which gives $jq e^2\ge(2-o(1))L$. For fixed $`0\lt \epsilon\lt 1/2`$ take $\lambda=2(1-\epsilon)E$. Under the changed rate,

~~~math
 \begin{aligned}
 \mathbb E_v\ln W
    &=(t-1)\left(v\ln(v/q)+(1-v)\ln((1-v)/(1-q))\right)
    \\ &=(1+o(1))(t-1)q\lambda^2/2
      =((1-\epsilon)^2+o(1))L,
 \\ \mathop{\mathrm{Var}}_v(\ln W)
    &=(t-1)v(1-v)\left(\ln\frac{v(1-q)}{q(1-v)}\right)^2
      =O(L).
 \end{aligned}
~~~

The entropy expansion follows by Taylor's formula since $v/q\to1$ and $q\to0$. Use $\ln A=(1-\epsilon)L$ in (4). Chebyshev's inequality makes the tail negligible, and $`Ad_j/(1-q)=o(1)`$. Letting $\epsilon$ tend to zero now gives $R/(qt)\ge(2-o(1))E$. Subtract $E$ and use (3) to obtain both versions of (2).

In particular at this $t$ the actual mean count satisfies

~~~math
                  q\,\mathbb E C_{t,N}
                    \ge (1/2-o(1))L/E.                              \tag{6}
~~~

Although the fractional lower bound is only $(1-o(1))E$, the length is of order $L/(qE^2)$. The bound concerns a deterministic length at the indicated enlarged width. No maximum inside an expectation is used.

## Multiplicity in a random fiber

The large number of intermediate sums is not confined to rare masks or rare totals. On a mask of $u+v$ sites sample the actual fair bits, let $X$ be the reading on the first $u$ sites and $Y$ the total. Put

~~~math
 \mathcal I(u,v)=-\log_2\Pr(X\mid Y,\text{mask}),
~~~

evaluating the probability mass at the observed value. Thus $\mathbb E\mathcal I(u,v)=J(u,v)$. In either version of (2), write $(E,v)=(e,n)$ or $`(e_{n+j},a)`$ respectively, and assume $`q+E+d_j\to0`$. For **every** fixed $`0\lt\delta\lt1`$,

~~~math
 \boxed{\displaystyle
 \liminf\Pr\left(\mathcal I(j,v)\ge\frac{\delta L}{10E}\right)
                       \ge1-\delta .}                               \tag{7}
~~~

In particular with lower limiting probability at least $1-2\delta$ over just the mask and total there are at least $2^{\delta L/(10E)-1}$ distinct intermediate readings. Indeed on such fibers at least half the conditional mass can be taken on atoms of mass at most $2^{-\delta L/(10E)}$.

Use $t=\lfloor\delta^2 L/(16qE^2)\rfloor$ and $\lambda=4E/\delta$, so $1\le t\le j$ and $`0\lt\lambda\le1`$ eventually. Use $n+j$ sites in the first case and $n+t$ in the second. Call the observed total $Z$. In the block $[j,j+t)$ independently label each retained site red with probability $\lambda$, independently of the bits. Write $\mathcal M$ for all flags and labels, and $B$ for the red bits. Their number $D$ is binomial of mean $K=\lambda qt\sim\delta L/(4E)$.

We claim $`\mathsf H_2(B\mid Z,\mathcal M)\ge(1-o(1))K`$, using the subscript here for bits. Read the red sites in increasing order by the chain rule. In each chain-rule term, reveal the other red bits too. This only lowers the conditional entropy. After subtracting those values, the other block sites supply noise at rate $(1-\lambda)q$ with their flags known. Labeling an omitted site further as red or absent makes no difference to this noise. The comparison in (4) applies to the forced site since the experimental width is at least $n+t$. Here the changed mean of $\ln W$ is $(1/2+o(1))L$ and its variance is $O(L)$. Taking $\ln A=3L/4$ gives mean variation $o(1)$ uniformly, proving the claim.

Consequently $`-\log_2\Pr(B\mid Z,\mathcal M)\ge(1-o(1))K`$ in probability. Indeed $D/K\to1$ in probability, and the variable $`D+\log_2\Pr(B\mid Z,\mathcal M)`$ has mean $o(K)$. Its negative tail at depth $z\ge0$ has probability at most $2^{-z}$ by counting the $2^D$ possible words given the flags and labels, so its positive part has mean $o(K)$ too.

Take $Y$ to be the total through $j+v$ sites, equal to $Z$ in the first case. The extra noise after $j+v$ is independent given $\mathcal M$. Hence $\Pr(X\mid Z,Y,\mathcal M)=\Pr(X\mid Y,\mathcal M)$, and revealing the labels and extra flags does not affect the latter mass. The joint event specifying $X,Y,B$ given $Z,\mathcal M$ is contained in the one specifying $B$. Factoring its probability gives

~~~math
 \mathcal I(j,v)
  \ge -\log_2\Pr(B\mid Z,\mathcal M)
       +\log_2\Pr(Y\mid Z,\mathcal M)
       +\log_2\Pr(B\mid X,Y,Z,\mathcal M).
~~~

The two subtracted information costs are nonnegative and have total mean at most $2qtE$. For the first cost in the second case, knowing the sampled bits in the last $t$ sites suffices to recover $Y$. Read them from right to left, at cost at most $`q e_{n+j}`$ each, since either endpoint has the same entropy by removing it from the interval. The first cost is zero in the first case. For the last cost drop $Y$ from the conditioning, subtract $X$, and read all $t$ sites at the start of the remaining interval from left to right. This interval has length at most $n$, so each costs at most $qe$. Markov's inequality at $K/2$ bounds the probability that these costs together exceed $K/2$ by $4E/\lambda=\delta$. The remaining information is at least $(1/2-o(1))K$ except for this probability and $o(1)$, proving (7).

## The cost at an algebraic unit

At a nontorsion unit $\beta$ of degree $d$ with $\nu$ conjugates on the circle, there is a bound **uniform in the rate and the lengths**

~~~math
             J(u,v)\le \frac{\nu}{2}\log_2(1+q\min(u,v))
                              +O_\beta(1).                            \tag{8}
~~~

It applies also to reductions preserving all binary equalities on $u+v$ positions. In particular this holds at an $n$-bit prime if $`(u+v)\ln M(\beta)+d\ln(2n)\lt\ln p`$ and $u+v\le2n$, by bounding the norm of any nonzero binary difference. For a hyperbolic unit the upper bound has no length term. For a general unit (2) and (8) give a lower bound on $`d_j`$ whose exponent in the length depends on $\nu e$, replacing dependence on $j q e^2$ when the word is very long. The constant in (8) may grow with the unit.

Here is a version without any unit-dependent implicit constant. For $u,v\ge d$, let $`v_i`$ be the integer power-basis column of $\beta^i$, and put

~~~math
 W_-=\sum_{-u\le i\lt0}v_iv_i^{\mathsf T},\qquad
 W_+=\sum_{0\le i\lt v}v_iv_i^{\mathsf T},\qquad
 K=(W_-^{-1}+W_+^{-1})^{-1}.
~~~

Then

~~~math
 \boxed{\displaystyle
 J(u,v)\le \frac d2\log_2(\pi\exp(1)/6)
                         +\frac12\log_2\det(I+3qK).}                 \tag{9}
~~~

To prove this, translate the cut to zero. Let $`X_-,X_+`$ be the power-basis sums on its two sides, and condition on the masks and $`X_-+X_+`$. Write $C$ for the **mean** conditional covariance of $`X_-`$. For any $`z=z_-+z_+`$ the conditional variance of $`z^{\mathsf T}X_-`$ equals that of $`z_-^{\mathsf T}X_--z_+^{\mathsf T}X_+`$. Dropping the conditioning on the total can only increase the mean variance. By independence given the masks the result is

~~~math
             \frac q4\big(z_-^{\mathsf T}W_-z_-
                                   +z_+^{\mathsf T}W_+z_+\big).
~~~

Take $`z_\pm=W_\pm^{-1}Kz`$ to get $C\preceq qK/4$. Add independent uniform noise in the centered unit cube. Its differential entropy is zero and the integer translates have disjoint interiors, so the conditional differential entropy equals $J(u,v)$. The Gaussian entropy bound and concavity of log determinant give (9). This adapts the [intermediate covariance estimate for two colliding words](../2026-12-21/the-entropy-of-the-intermediate-sum-in-a-binary-collision.md#a-bound-at-any-cut) to the conditional Shannon entropy at the cut.

For (8) use the same noise, then change coordinates to the real embeddings and real and imaginary parts of one from each complex pair, with a fixed log determinant cost. On expanding embeddings, the mean conditional variance is bounded using $`X_-`$ alone by the convergent sum of squares of the negative powers times $q/4$. On contracting embeddings use $`X_+`$ instead. On each neutral real coordinate use the shorter side to get $q\min(u,v)/4$. The added noise costs bounded variance in each fixed coordinate. The one-dimensional Gaussian bounds now give (8), including short intervals.

These entropy bounds restrict the length and the intermediate sums required by the [simultaneous deletion test](how-often-can-a-block-decide-the-first-bit.md#a-count-with-maximum-at-most-one). They still allow growing dimensions and do not give the fixed saving in that test.
