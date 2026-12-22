# Dilating the balanced return bound at every even stride

Take an odd prime $p$, a nonzero $x\bmod p$ and a width $n$. Let $`N_j`$ count ordered pairs of disjoint $j$-sets of exponents in $[0,n)$ giving equal sums of powers. Use the [central coefficient](one-central-coefficient-for-the-real-parts-of-the-roots.md#a-single-integer)

~~~math
 \begin{aligned}
 Q(z)&=\sum_j N_j z^{n-2j},
 \\ D(X)&=(1-X)^{2n}Q\left(2\frac{1+X}{1-X}\right),\qquad
 E=(-1)^n[X^{2n}]D(X)^2 .
 \end{aligned}
~~~

We compare its size to positive collision counts on the shorter lists with multiplier $x^q$. The comparison handles any prescribed pattern of holes in a signed return as well.

## The folded counts

Fix an even stride $q=2r\le n$. Let $`m_a`$ be the number of exponents congruent to $a\bmod q$ in $[0,n)$, for $`0\le a<q`$. On each list $`1,x^q,\ldots,x^{(m_a-1)q}`$ take $r$ independent copies of the list. Sample a subset by independent fair bits on the copies. Define $`C_a`$ to be the probability that two independent samples have **both the same size and the same sum**. This is a finite weighted count,

~~~math
 C_a=4^{-rm_a}
       \sum_{\substack{c\in[-r,r]^{m_a}\cap\mathbb Z^{m_a}
         \\ \sum c_j=0,\ \sum c_j x^{qj}=0\bmod p}}
                   \prod_{j=0}^{m_a-1}\binom{2r}{r+c_j}.
~~~

Write $`G_q=(\prod_a C_a)^{1/q}`$ and $`b_r=4^{-r}\binom{2r}{r}`$. Define $`V(t)=\pi^{-1}\int_0^\pi\sin^{2t}v\,dv`$ for $t\ge0$, so $V(t)\ll(1+t)^{-1/2}$ by the Gaussian bound for cosine on $[-\pi/2,\pi/2]$.

**Theorem.** For every such stride,

~~~math
      \boxed{\displaystyle
        \frac{E}{64^n}\le
          \begin{cases}
              C n^{-1/4}G_2^2 & q=2,
              \\ V(n(1-1/r))G_q^2 & q\ge4 .
          \end{cases}}                                              \tag{1}
~~~

With $q=2$ and $n$ even this gives $`E/64^n\le C n^{-1/4}\big(Q_{x^2,n/2}(2)/4^{n/2}\big)^2`$, where the subscripts specify the multiplier and width. Thus the bound saves **twice** the log collision cost on the even powers in the exponent for $E$.

For $I\subseteq[0,n)$ let $P(I)$ be the probability that independent signs on $I$ give zero total sign and zero signed sum. With $`h=n-|I|`$,

~~~math
     \boxed{\displaystyle
               P(I)\le b_r^{-h/q}G_q,\qquad
          \frac{N_j}{2^{2j}\binom n{2j}}
                        \le b_r^{-(n-2j)/q}G_q .}                    \tag{2}
~~~

The cost in the logarithm per missing position is $O(\ln q/q)$ at stride $q$. The first bound is independent of where the holes occur.

## A positive coefficient comparison

Average over uniform $k\bmod p$ and an independent uniform angle $y$ and put $`\theta_i=y+2\pi k x^i/p`$. Then

~~~math
      Q(z)=\mathbb E\prod_{i\lt n}(z+2\cos\theta_i),\qquad
      P(I)=\mathbb E\prod_{i\in I}\cos\theta_i.
~~~

By Fourier expansion $`C_a=\mathbb E\prod_{i\equiv a\bmod q}\cos^{2r}\theta_i`$, with products over the original width. Indeed the modes $`2c_j`$ impose the two equalities defining $`C_a`$ since $2x^a$ is a unit. Hölder over the $q$ residue classes bounds $P(I)$ by the geometric mean of the corresponding moments with the holes omitted. Restoring a missing factor multiplies the moment by at least $`b_r`$, since this is its constant Fourier coefficient and all coefficients are nonnegative. This proves (2) by averaging over sets of size $2j$.

For $0\le t\le1$ let $`f_t(\theta)=\cos^2\theta+t\sin^2\theta`$ and $`A_r(t)`$ be the constant Fourier coefficient of $`f_t^r`$. For every integral $j$ the mode $2j$ satisfies

~~~math
      0\le [e^{2ij\theta}] f_t(\theta)^r
           \le\frac{A_r(t)}{b_r}
                       [e^{2ij\theta}]\cos^{2r}\theta.                \tag{3}
~~~

In fact $`f_t^r`$ is a convex combination of $\cos^{2l}\theta$ for $0\le l\le r$, by expanding $(t+(1-t)\cos^2\theta)^r$. For each $j$ the ratio of the mode to the constant term in $\cos^{2l}\theta$ is

~~~math
              \binom{2l}{l+j}/\binom{2l}{l}
                  =\prod_{k=1}^{|j|}\frac{l-k+1}{l+k}
~~~

when $`|j|\le l`$, and is zero otherwise. It increases weakly in $l$, proving (3). Also

~~~math
       \phi_r(t)=\frac{A_r(t)}{b_r}
                =\sum_{l=0}^r\frac{b_l b_{r-l}}{b_r}t^l
                \le\sum_{l=0}^r t^l,\qquad b_0=1 .                  \tag{4}
~~~

The coefficient formula follows by averaging the terms $\binom rl\sin^{2l}\theta\cos^{2(r-l)}\theta$, using the beta integral or integration by parts. The inequality follows by taking the middle coefficient in $(1+z)^{2l}(1+z)^{2(r-l)}$.

For $u$ real put $v=4/(u^2+4)$ and $t=1-v$. Taking absolute values in the product formula for $Q(iu)$ and applying Hölder as before gives

~~~math
 \frac{|Q(iu)|}{(u^2+4)^{n/2}}
      \le\prod_{a=0}^{q-1}
           \left(\mathbb E\prod_{i\equiv a\bmod q}
                                f_t(\theta_i)^r\right)^{1/q}
      \le G_q\phi_r(t)^{n/q}.                                      \tag{5}
~~~

The last step follows by (3) and Fourier positivity. On the unit circle $X=(iu-2)/(iu+2)$ we have $`v=|1-X|^2/4`$. The [central coefficient identity (3)](one-central-coefficient-for-the-real-parts-of-the-roots.md#a-pointwise-bound-on-the-imaginary-axis) now gives

~~~math
        |D(X)|^2/64^n\le G_q^2\big(v^r\phi_r(1-v)\big)^{n/r}.
~~~

For $r\ge2$ use (4) to bound the last power by $v^{n(1-1/r)}$. For $r=1$ it equals $(1-(1-v)^2)^n$. Its circle average is $O(n^{-1/4})$ by bounding $1-v$ below by a constant times the squared angular distance to $-1$. Parseval proves (1).

## The change of rate as the stride increases

For the next statement use a nontorsion algebraic unit $\alpha$ of degree $d$ with $H=\ln M(\alpha)>0$ and with no torsion quotient between distinct conjugates. Count at $\alpha$ in place of $x$, or at a reduction to an odd prime with

~~~math
                       e^{nH}(2n)^d\lt p .                              \tag{6}
~~~

In the latter case the counts are identical. Every difference in the definition of $`C_a`$ is the value of a polynomial of degree less than $n$ and coefficient sum in absolute value at most $`rm_a\le n`$. Its absolute norm, if nonzero, is at most the left side of (6). The same reasoning covers signed returns and differences of two signings on any fixed mask.

Suppose $H\to0$ and $d\ln(6n)=o(nH)$. Such inputs would exist under failure of uniform exponential growth. Take [strict records](the-prime-power-images-of-a-degree-record.md#strict-records-and-ordinary-binary-sums) and their [arbitrarily long reductions](what-one-sum-determines-at-the-matching-length.md#the-choice-of-inputs) at $n$-bit primes with order above $p^{1/3}$. The condition on quotients gives $\ln M(\alpha^q)=qH$ for every $q$, since all the powered conjugates stay distinct.

**Theorem.** Write $`L_q=-\ln b_{q/2}=\tfrac12\ln(\pi q/2)+O(1/q)`$. Uniformly for every even $2\le q\le n$ and every class $a$,

~~~math
          \boxed{\displaystyle
              -\ln C_a=(1+o(1))\min\{nH,m_a L_q\}.}                 \tag{7}
~~~

In particular fix $\lambda>0$ and take $q$ nearest even to $\lambda\ln(1/H)/H$. Then

~~~math
      \frac{-\ln C_a}{nH}\longrightarrow
                  \min\left\{1,\frac1{2\lambda}\right\}.            \tag{8}
~~~

Below the transition the shorter lists keep the full cost $nH$. Above the transition the cost comes from equality of the number of selected copies **at each position**. In this range we will bound even the excess over this diagonal contribution.

For example, choosing $q=4$ in (1) gives $E\ll64^n n^{-1/2}\exp(-(2-o(1))nH)$ on these inputs. See also the [two bounds using the original multiplier](two-collision-bounds-for-the-central-coefficient.md#the-bounds). By (7) one cannot increase the leading cost $2nH$ on the right of (1) by optimizing the stride. The best value of $`-\ln G_q`$ over all even strides is $(1+o(1))nH$.

## Two finite estimates for the folded counts

Write $`m=m_a`$, $s=qH$, $c=\pi^2 q/2$ and set

~~~math
   J(t)=\int_{-1/2}^{1/2}e^{-t u^2}\,du,\qquad
   \Phi_c(s)=\ln\frac{J(c/(e^{2s}-1))}{J(c/(e^{2s}-1)+c)}.
~~~

Then

~~~math
 \boxed{\displaystyle
   m\Phi_c(s)\le -\ln C_a
      \le\min\big\{m L_q,\ (m-1)s+d\ln(6(rm+1))+\ln(rm+1)\big\}.}  \tag{9}
~~~

The first upper bound follows from the all-zero difference vector. For the second, a sum at $\gamma=\alpha^q$ has magnitude at most $`rm\max(1,|z|)^{m-1}`$ at each conjugate $z$ of $\gamma$. Divide each real coordinate and each real and imaginary coordinate at one representative of a complex pair into intervals of length $1/3$. Distinct algebraic integers cannot lie in the same box since the absolute norm of their difference would be less than one. There are at most $(6(rm+1))^d e^{(m-1)s}$ boxes, and at most $rm+1$ possible sizes. Cauchy–Schwarz gives the reciprocal of this total as a lower bound for $`C_a`$.

For the lower bound on $`-\ln C_a`$ drop the size equality and use Fourier inversion at $\gamma$. In power-basis coordinates $`v_i`$ of $\gamma^i$ the integrand is $`\prod_{i<m}\cos^q(\pi v_i^{\mathsf T}y)`$ on the unit torus. It is bounded by

~~~math
                 \exp\left(-c\sum_{i\lt m}\|v_i^{\mathsf T}y\|^2\right)
~~~

with distance to the nearest integer. Each successive half log Gram determinant increase is at least $s$, taking it as infinite at a rank increase. Indeed the finite increases are logs of orthogonal lengths of monic multiples of the minimal polynomial, hence at least $s$ by Jensen and Parseval. Apply the [truncated Gaussian bound (1)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#a-bound-for-every-ordering-of-an-integer-list) and monotonicity of $`\Phi_c`$.

For a second estimate put $`\Theta(t)=\sum_{k\in\mathbb Z}e^{-t k^2}`$. Then

~~~math
        \boxed{\displaystyle
             1\le\frac{C_a}{b_{q/2}^m}
                 \le\Theta\left(\frac{2e^{2qH}}{q+1}\right)^{(m-d-1)_+}.}   \tag{10}
~~~

In particular if $`qH-L_q\to+\infty`$ the log excess per position is $O(\exp(-2e^{2qH}/(q+1)))$. If $2e^{2qH}/(q+1)-\ln m\to+\infty$ the entire ratio in (10) tends to one.

To prove (10) divide each binomial coefficient in the formula for $`C_a`$ by the middle coefficient. For $0\le j\le r$,

~~~math
      \ln\frac{\binom{2r}{r+j}}{\binom{2r}r}
       =-2\sum_{k=1}^j\mathop{\mathrm{arctanh}}\frac{2k-1}{q+1}
       \le-\frac{2j^2}{q+1}.
~~~

The two equations require the difference polynomial to vanish at both $1$ and $\gamma$. Since $\gamma\ne1$, these vectors are exactly the integer combinations of the $`(m-d-1)_+`$ fitting shifts of the product of $X-1$ and the minimal polynomial of $\gamma$, by monic division. Orthogonalize these shifts in order. Each orthogonal length is at least $e^s$ by the same monic multiple argument. Sum the Gaussian majorant over the first integer coefficient, holding all later ones fixed. In this orthogonal direction the sum is a translated one-dimensional Gaussian sum with parameter at least $2e^{2s}/(q+1)$. It is largest at an integer translate, since the periodized Gaussian has nonnegative Fourier coefficients by the Gaussian integral. Repeat for each successive direction. This proves (10). The conclusions use $\Theta(t)-1=O(e^{-t})$ for $t\ge1$.

## Uniformity in the stride

By (9), $`(m-1)q<n`$ and the hypothesis on $d\ln(6n)$, the upper bound in (7) holds uniformly. For the other direction first consider sequences with $qH$ bounded. Here $t=c/(e^{2s}-1)\gg1/H$, with the constant depending only on this bound. The [Gaussian truncation error (3)](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs) gives

~~~math
                  0\le s-\Phi_c(s)\ll t^{-1/2}e^{-t/4}=o(H).
~~~

Since $mq=n+O(q)$ and $nH\to\infty$, (9) yields $`-\ln C_a\ge(1-o(1))nH`$.

For $s\to\infty$, $q$ also tends to infinity. The elementary bounds $J(t)\asymp(1+t)^{-1/2}$ give

~~~math
     \Phi_c(s)=\tfrac12\ln\left(1+\frac{c}{1+c/(e^{2s}-1)}\right)+O(1)
               =\min\{s,L_q\}+O(1).
~~~

Both entries of this minimum diverge. If $m\to\infty$, then $mq\sim n$. If $m$ stays bounded, $`m L_q=O(\ln n)=o(nH)`$ and $s\ge nH/(m+1)$. Thus (9) gives the required lower bound in either case. These subsequence arguments prove uniformity. For (8), $q=o(n)$ by $\ln(1/H)\le\ln n=o(nH)$ eventually, and $`L_q\sim\tfrac12\ln(1/H)`$. Substitution proves the limit.

## Thin sets of positions with the full cost

Let $M(I)$ be the largest probability of any prescribed value of the sum of independent signs on $I$, with powers as weights. For any integer stride $q\ge1$, even or odd, write $`I_a=\{i\in I:i\equiv a\bmod q\}`$. Under the assumptions for (6),

~~~math
     \boxed{\displaystyle -\ln M(I)\ge
             \sup_{q,a}|I_a|\,\Phi_{\pi^2/2}(qH).}                  \tag{11}
~~~

In particular $P(I)\le M(I)$. To prove (11) fix the signs outside $`I_a`$, remove the common multiplier and replace signs by bits by an affine change. Apply the same Gaussian inequality to just the selected powers of $\gamma=\alpha^q$. Omitting earlier columns can only increase the charge of a retained column $v$. Indeed the minimum of $`\sum_{w\ {\rm earlier}}(w^{\mathsf T}u)^2`$ subject to $v^{\mathsf T}u=1$ can only decrease, and it is $1/(e^{2r'}-1)$ for charge $r'$, including zero for the minimum at a rank increase. This proves (11).

Consequently if one class of stride $q$ with $qH\to0$ is full up to $o(n/q)$ exceptions then $-\ln M(I)=(1+o(1))nH$, even if $`|I|/n\to0`$. The opposite bound follows by the box count for binary sums on the original width. This also holds if one prescribes the imbalance as an additional coordinate and takes the largest joint atom, since there are at most $n+1$ imbalances.

The class can even vary across consecutive intervals. Partition $[0,n)$ into $B$ intervals $J$, and choose $`q_J,a_J`$ separately on each. Then

~~~math
  -\ln M(I)\ge
       \sum_J |I\cap J\cap(a_J+q_J\mathbb Z)|\,\Phi_{\pi^2/2}(q_J H)
                   -(B-1)d\ln(13n).                                \tag{12}
~~~

Indeed work at the unit, fixing any attainable total. At a cut $k$, fix a reference signing with this total, subtract its prefix sum from each possible prefix sum and divide by $\alpha^k$. These are algebraic integers since $\alpha$ is a unit. At conjugates of modulus greater than one the prefix expression bounds their magnitudes by $2n$. At the other conjugates use the negative suffix difference, giving the same bound. The box argument therefore allows at most $(13n)^d$ prefix sums at each cut. Each choice of all these sums fixes the individual interval totals. Apply independence and (11), then sum over the choices to obtain (12).

Thus the same full cost holds if $Bd\ln(13n)=o(nH)$, $`\max_J q_J H\to0`$ and the sum of the missing counts in the chosen classes weighted by $`q_J`$ is $o(n)$. The rounding error is at most $`\sum_J q_J=o(n)`$. These estimates still allow $H$ to tend to zero. They leave open a positive lower bound independent of $H$ for the per-position growth on the original list.
