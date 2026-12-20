# The critical fractional moment bound inside every set of powers

The random subset bound has a one-sided version at every eligible prime and in every prescribed set of positions. The size of that set can be arbitrarily small relative to the width. Two elementary uses of disjoint collisions remove the restrictions on the size and shape of the set. One uses translated copies of a fixed set, the other independent copies of a random subset.

## The estimate in a prime cycle

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$ and $x\in\mathbb F_p^\times$ of order at least $n$. Use the [local cutoff](sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#statements-in-the-prime-cycle)

~~~math
       \gamma=\min\left(\{1/100\}\cup
       \{\ln M(\alpha):\ \alpha\text{ a nontorsion algebraic unit},
       \ \deg\alpha\le n/20,\ P_\alpha(x)=0\bmod p\}\right),
~~~

where $P_\alpha$ denotes the minimal polynomial. Take any $0<\sigma\le\gamma$ tending to zero. Fix a bit bias $t\in(0,1)$ and a real order $r>0$. Write

~~~math
       a=t^2+(1-t)^2,\quad L=\ln(1/a),\quad A=a^r,\quad D=1-A.
~~~

Let $I\subseteq[0,n)\cap\mathbb Z$ have $m\ge1$ positions. For $J\subseteq I$ let $C(J)$ be the probability that two independent binary words of bias $t$ have equal sums on those powers of $x$. Write $\mathbb E_q$ for independent retention of sites in $I$ at probability $q$ and $\mathbb E_k$ for a uniform $k$-subset.

**Theorem.** Uniformly over $I$ and $0<q\le r\sigma/D$,

~~~math
      \boxed{\displaystyle
        0\le\ln\mathbb E_q C(J)^r-m\ln(1-qD)=o(mq).}                 \tag{1}
~~~

For $m\sigma\to\infty$ and $k/(m\sigma)\to\lambda>0$ this gives

~~~math
     \boxed{\displaystyle
       \liminf\frac{-\ln\mathbb E_k C(J)^r}{m\sigma}
            \ge\min_{0\le v\le1}\{rv-\lambda\ln(A+Dv)\}.}            \tag{2}
~~~

For arbitrary $m\sigma$, with probability tending to one, simultaneously for the initial sets $J_k$ of a uniform random ordering of $I$,

~~~math
           -\ln C(J_k)\ge\min(kL,m\sigma)-o(m\sigma).                \tag{3}
~~~

The same lower bound holds for Shannon entropy and log support. At the selected inputs for the whole interval the two-sided laws on the scale of the actual log count were proved [directly at the lifting unit](the-full-random-subset-and-fractional-moment-laws.md#statement).

## A normalized moment

For any such list of powers, including at an algebraic unit, use

~~~math
       B(J)=\left(\frac{C(J)}{a^{|J|}}\right)^r,\qquad
       E_I(u)=\ln\mathbb E_u B(J),\qquad
       u=\frac{qA}{1-qD}.
~~~

Changing Bernoulli probabilities gives the identity

~~~math
                \ln\mathbb E_q C(J)^r=m\ln(1-qD)+E_I(u).
~~~

Insertion multiplies $B$ by a factor between one and $1/A$, by the collision formula with nonnegative character factors. For disjoint sets the collision events separately imply a collision on their union, hence $B(J\cup K)\ge B(J)B(K)$. Consequently $E_I(u)$ is nonnegative, increasing and superadditive over disjoint sets of available sites. Adding one available site increases it by at most $\ln(1+u(A^{-1}-1))\le c_r u$ with $c_r=A^{-1}-1$.

## From one long interval to arbitrary positions

First take any sequence of nontorsion units $\alpha$ with $H=\ln M(\alpha)\to0$. Write

~~~math
          q_*=\frac{rH}{D},\qquad v=\frac{q_* A}{1-q_*D}.
~~~

We claim $E_I(v)=o(mH)$ uniformly for **all** nonempty finite sets $I$ of nonnegative integers, with no width or size restriction. Take any such sequence of sets. We can choose $N$ so large that $d\ln N=o(NH)$ for the degree $d$ of the unit, $N/m\to\infty$, and the diameter of $I$ is $o(N)$. By [the generating function law (2)](the-full-random-subset-and-fractional-moment-laws.md#statement) at $`q_*`$,

~~~math
                       E_{[0,N)}(v)=o(NH).                           \tag{4}
~~~

Translate $I$ so its minimum is zero, preserving collisions. Fix $0<\delta<1$. Place $l=\lfloor\delta N/m\rfloor$ independent uniform translates fitting in the interval. The expected intersection of any pair has size at most $`m^2/(N-\mathop{\mathrm{diam}}I)`$ by summing over pairs of sites. Delete from each copy the sites already used earlier. Some choice deletes in all at most $O(\delta^2 N)$ sites. By disjoint superadditivity and the one-site bound,

~~~math
               E_{[0,N)}(v)\ge l E_I(v)-O_r(v\delta^2N).
~~~

Divide by $lmH$, use (4) and send $\delta$ to zero. This proves the claim.


## Every smaller sampling probability

For $0<u\le v$ take $l=\lfloor v/u\rfloor$ independent Bernoulli-$`u`$ masks $J_1,\ldots,J_l$ in $I$. Their union has retention probability at most $v$. Deleting repeated sites from the later masks gives pointwise

~~~math
     B\left(\bigcup_j J_j\right)\ge
        \left(\prod_j B(J_j)\right)
               \exp\left(-rL\sum_{i\lt j}|J_i\cap J_j|\right).
~~~

Average and tilt each independent mask by $B$. Under that tilt the probability of inclusion of any one site is at most $u/(A(1-u))$ by the insertion bound. Jensen's inequality under the product of the tilted laws gives

~~~math
       E_I(v)\ge l E_I(u)-O_r(ml^2u^2),\qquad
       \frac{E_I(u)}{mu}\le 2\frac{E_I(v)}{mv}+O_r(v),
~~~

using $lu\ge v/2$ and $v\to0$. This proves (1) at every such unit for every $q\le rH/D$, including when $q/H\to0$.

## Back to the prime

Let $\rho$ be the minimum over nonempty subsets of the $n$ sites of the log number of binary sums divided by the number of sites used. Pass to a subsequence with $\rho$ convergent.

If $\rho\to0$, the [simultaneous lifting theorem](a-common-lift-from-a-single-sparse-binary-count.md#statement) gives a nontorsion unit $\alpha$ of degree at most $n/20$ reducing to $x$, with $H\ge\gamma$. Moreover $H\to0$ by its estimate (2) on the minimizing set. For every $J$ the [fiber argument in that proof](a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) gives at most $\exp(\epsilon |J|)$ different unit readings in each prime fiber, with $\epsilon\to0$ independent of $J$. By Cauchy–Schwarz applied to their probabilities,

~~~math
               C_{\alpha}(J)\le C_x(J)
                           \le e^{\epsilon |J|} C_{\alpha}(J).
~~~

The upper bound on $\mathbb E_q C_{\alpha}(J)^r$ just proved transfers at cost $O_r(\epsilon mq)$ in logarithms. Indeed under Bernoulli sampling tilted by $C_{\alpha}(J)^r$ the conditional probability of any next inclusion given the past is at most $q$. This follows first given all other sites by monotonicity, then by averaging. The tilted expectation of $\exp(r\epsilon |J|)$ is therefore at most $(1-q+qe^{r\epsilon})^m$.

If $\rho$ stays bounded below by a positive constant, use the [quadratic estimate for signed returns](sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#when-all-masks-already-have-large-support). In that argument the hypothesis of a fixed positive log support per site gives a fixed positive dissociated fraction by the binary Sauer inequality. The geometric removal and Hölder calculation then give $\ln Z_I(z)=O_\rho(m z^2)$ for small $z$, where $Z_I$ sums $`z^{|\mathop{\mathrm{supp}}v|}`$ over signed words on $I$ reading zero. Put $B_1(J)=C(J)/a^{|J|}$. Direct expansion gives

~~~math
               \mathbb E_u B_1(J)=Z_I\left(\frac{u(1-a)}{2a}\right).
~~~

For $0<r\le1$ use Jensen to bound $E_I(u)\le r\ln\mathbb E_u B_1$. For $r>1$ use the [one-coordinate chord inequality](higher-collision-moments-on-one-random-mask.md#a-finite-inequality-on-the-boolean-cube) on $B_1$ with insertion ratios in $[1,1/a]$. The same convexity proof on this interval gives

~~~math
       E_I(u)\le r\ln\mathbb E_{u'} B_1,\qquad
       u'=\frac{(1-u+u a^{-r})^{1/r}-1}{1/a-1}=O_r(u).
~~~

Thus $E_I(u)=O_{\rho,r}(mu^2)=o(mq)$ in this case too. This proves (1) in full.

## Coefficients and the typical lower bound

For $0<\lambda\le r/D$ take $q=s\sigma$ with $s=\min(\lambda/A,r/D)$. Retain size $k$ alone in (1) and use Stirling's formula for its binomial probability. This gives the lower bound

~~~math
            sD-s+\lambda+\lambda\ln(s/\lambda)
                    =\min_{0\le v\le1}\{rv-\lambda\ln(A+Dv)\}.
~~~

For $\lambda>r/D$ apply the result at size $\lfloor r m\sigma/D\rfloor$ and use monotonicity. The right side stays equal to $r$ throughout this range. This proves (2).

At $\lambda=1/L$ the right side divided by $r$ tends to one as $r\downarrow0$. For each fixed tolerance take a sufficiently small fixed $r$ and apply Markov's inequality at $k=\lfloor m\sigma/L\rfloor$. The probability of a shortfall by a fixed positive fraction of $m\sigma$ is exponentially small on that scale. The one-site cost between zero and $L$ gives (3) simultaneously for all sizes.

To include bounded $m\sigma$ in (3), first observe that if $m\sigma\le L$ a single site reaches the bound deterministically. If $L<m\sigma\le C$ for a fixed $C$, then $m\to\infty$. In the first $j=\lceil C/L\rceil$ positions of a random ordering the chance of any nonzero signed relation is at most $3^j/(m-j+1)$. For each proposed relation expose all but one slot with nonzero coefficient. At most one remaining position can work, since the powers are distinct. In the absence of such a relation $C(J_k)=a^k$ through $j$, and monotonicity finishes. The subsequence principle covers arbitrary $m\sigma$.

The scale in (3) can still be sublinear. In particular (1) is uniform up to a multiple of the local cutoff tending to zero. A fixed positive sampling probability in the same estimate would be much stronger.
