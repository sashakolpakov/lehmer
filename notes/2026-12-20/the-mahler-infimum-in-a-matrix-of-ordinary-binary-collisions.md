# The Mahler infimum in a matrix of ordinary binary collisions

A consecutive moment ratio recovers the exact infimum from one ordinary binary sum and an independent copy. It uses the same word length, primes and matrices on both sides. There is no choice of a good multiplier, smoothing of the word length or cutoff on the return probability.

## A rational finite experiment

Take all $n$-bit primes $p$ and all $x$ of multiplicative order at least $n$ modulo $p$. Draw two independent uniform binary words $B,B'$ of length $n$. Let $D=B-B'$, indexed from zero, and identify $D$ with its coefficient polynomial. Write $e$ for the last coordinate vector. Compute

~~~math
 \begin{aligned}
  K_{p,x}&=\mathbb E\left[ D D^{\mathsf T}\mathbf1_{D(x)=0\bmod p}\right],
      \qquad L=2^{\lfloor 47n/200\rfloor},
  \\ z_{p,x}&=1-e^{\mathsf T}(I+L K_{p,x})^{-1}e,
      \qquad S_n(j)=\sum_{p,x}z_{p,x}^{\,j}.
 \end{aligned}                                                        \tag{1}
~~~

The matrix is unnormalized. In particular a rare collision has small weight. All numbers are rational and $0\le z_{p,x}<1$.

Let $h$ be the infimum of log Mahler measures of nontorsion algebraic units. Then

~~~math
       \boxed{\displaystyle
       \lim_{n\to\infty}\frac{S_n(n+1)}{S_n(n)}=e^{-2h}.}             \tag{2}
~~~

Consequently it suffices to prove a fixed fractional drop in this ratio for arbitrarily large $n$. This is also necessary. A proof of that drop would give [uniform exponential growth of ordinary binary subset sums](opposite-roots-of-one-random-polynomial-and-a-consecutive-ratio.md#why-the-strict-inequality-is-the-growth-question) at every sufficiently large prime. The strict drop remains open.

There is a simple interpretation. The variational formula is

~~~math
  1-z_{p,x}=\max_{v\ne0}
       \frac{v_{n-1}^2}{\|v\|_2^2+
                  L\,\mathbb E[(v\cdot D)^2\mathbf1_{D(x)=0}]} .       \tag{3}
~~~

It follows by Cauchy–Schwarz in the indicated positive definite form. A linear function of the bits whose value is determined by their sum modulo $p$ pays no collision penalty. The numerator measures how much of its variance comes from the last bit. The penalty lets us retain this test in the presence of rare extra congruences.

## A bound outside an exponentially small exceptional set

Write $h_n$ for the minimum through degree $n$. For all sufficiently large $n$, outside at most $n^{O(1)}2^{n/2}$ **pairs** we have

~~~math
                    z_{p,x}\le e^{-2h_n}+n^{O(1)}2^{-3n/100}.         \tag{4}
~~~

At each prime only $e^{o(n)}$ of the remaining multipliers have $z_{p,x}>1/n$. We use the [degree-ten example](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-coefficient-below-the-lehmer-branch-certifies-a-smaller-measure) in the form

~~~math
            h_n<\ln(1.1763)<\gamma=(47/200)\ln2<0.163
                         \qquad(n\ge10).
~~~

The choice of $\gamma$ puts it above the example and below the collision exponent for distinct consecutive roots of unity.

Let $F,G$ be independent copies of $D$. Define $b_{p,x}$ to be the probability of the following event. Both vanish at $x$ modulo $p$, $F\ne0$, and some monic irreducible factor $P$ of $F$ over the rationals has $P(x)=0\bmod p$ but does not divide $G$. Then

~~~math
                         \sum_{p,x} b_{p,x}\le n^{O(1)} .
~~~

Indeed for fixed words and factor the prime divides the nonzero integer resultant of $P,G$. The log absolute resultant is $O(n^2)$, by the Sylvester determinant and the coefficient sum bound $2^n\sqrt n$ on $P$ from Jensen, Parseval and expansion over the roots. There are at most $n$ factors and each has at most $n$ roots per prime. This is the [resultant count for two words](a-gaussian-law-for-the-next-power-in-a-prime-cycle.md#which-multipliers-contribute) applied to one factor at a time.

Discard pairs with $b_{p,x}>2^{-n/2}$. Put $w=\Pr(D(x)=0)$. If $w\le1/(Ln^2)$, then $`L\|K_{p,x}\|\le Ln w\le1/n`$, giving $z_{p,x}\le1/n$. Otherwise the probability of a nonzero returning $F$ is $w-2^{-n}\ge w/2$. Each such word has a monic irreducible factor with unit ends reducing to zero at $x$. Average over these words, choosing one such factor for each, to find one $P$ with

~~~math
      \Pr(D(x)=0,\ P\nmid D)
                    \le 2b_{p,x}/w\le 2Ln^2\,2^{-n/2}.                \tag{5}
~~~

In particular $\Pr(P\mid D)\ge w/2$ for large $n$. If $P$ were cyclotomic of order $r$, then $x^r=1$ and $r\ge n$. The [ordinary collision bound on a complex cycle](an-ordinary-collision-bound-on-every-complex-cycle.md) excludes this case since $\gamma<0.163$.

Write $H=\ln M(P)$ and let $U$ be the real span of the coefficient vectors of multiples of $P$ of degree below $n$. The projection of $e$ onto $U$ has length at most $e^{-H}$. Indeed its length is the supremum of the absolute last coefficient over unit vectors in $U$. Each monic multiple of degree $n-1$ has coefficient norm at least $e^H$ by Jensen and Parseval. Take $v$ in (3) to be the normalized projection onto $U^\perp$. Then $v_{n-1}^2\ge 1-e^{-2H}$, and the penalty is at most $`2L^2 n^3\,2^{-n/2}`$ by (5). This proves (4).

The [truncated Gaussian bound for collisions](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber) gives $\Pr(P\mid D)\le\exp(-n\Phi_{\pi^2}(H))$. Since $\Phi_{\pi^2}(\infty)>\ln\sqrt\pi>\gamma$, the possible $H$ stay bounded. The [subexponential count at bounded measure](../2026-12-11/a-subexponential-count-of-bounded-mahler-polynomials-and-slow-prime-field-multipliers.md) gives $e^{o(n)}$ possibilities for $P$, each with at most $n$ roots modulo $p$. This proves the assertion about the remaining multipliers.

## The common divisor of all binary differences

Fix any nontorsion unit $\beta$ with $H_\beta=\ln M(\beta)<\gamma$. Let $A$ be the monic gcd over the rationals of all nonzero ternary polynomials vanishing at $\beta$, of arbitrary finite lengths. This family is nonempty. The [embedding bound](opposite-roots-of-one-random-polynomial-and-a-consecutive-ratio.md#why-the-strict-inequality-is-the-growth-question) gives

~~~math
          \Pr(D(\beta)=0)\ge e^{-nH_\beta}(6n)^{-\deg\beta}>2^{-n}
~~~

for large $n$. The gcd is attained on a finite subfamily, is integral with unit ends by stripping initial powers of the variable, and contains the minimal polynomial of $\beta$. Put $H_A=\ln M(A)$.

For every length, $D(\beta)=0$ holds exactly when $A\mid D$. In the free abelian group $\mathbb Z[T]/(A)$ the Gaussian collision bound gives

~~~math
                        \Phi_{\pi^2}(H_A)\le H_\beta .                 \tag{6}
~~~

Indeed the first $\deg A$ columns of powers are independent. At each later column every real relation with last coefficient one is a monic multiple of $A$ of norm at least $e^{H_A}$. Thus all the Gram increments used in the bound are at least $H_A$, including with multiplicities in $A$. Apply the bound at length $n$, use the embedding lower bound and pass to the limit.

As $H_\beta$ approaches $h$, we claim $H_A$ also approaches $h$. This follows from (6) and strict increase of $\Phi_{\pi^2}$ when $h=0$. When $h>0$, any extra nontorsion factor, including a repeated one, gives $H_A\ge2h$. But

~~~math
                       \Phi_{\pi^2}(2h)>h .
~~~

To check this set $`J(v)=\int_{-1/2}^{1/2}e^{-vt^2}\,dt`$. For $v\ge\pi^2$,

~~~math
     -\frac{J'(v)}{J(v)}=\frac1{2v}
                  \left(1-\frac{e^{-v/4}}{J(v)}\right)>\frac1{4v}.
~~~

Indeed $J(v)\ge4/(3\sqrt v)$ by integrating $1-vt^2$ on $|t|\le1/\sqrt v$, and $\sqrt v e^{-v/4}$ decreases here. Integrate from $s=\pi^2/(e^{4h}-1)>\pi^2$ to $s+\pi^2$, using $\Phi_{\pi^2}(2h)=\ln(J(s)/J(s+\pi^2))$. This proves the strict inequality. Thus near a positive infimum we have $H_A=H_\beta$ exactly.

## Forcing the final coefficient at a fixed unit

At every reduction $x$ of this fixed $\beta$ we claim, uniformly as $n\to\infty$,

~~~math
                        z_{p,x}\ge e^{-2H_A}-o_\beta(1).              \tag{7}
~~~

Additional modular collisions can only increase $z$. Take a maximizing $v$ in (3) normalized to denominator one. Reverse its coordinates, extend by zero, and take a coordinatewise convergent subsequence, with limit $u$ of squared norm at most one.

For a fixed nonzero ternary word $R$ vanishing at $\beta$, prescribe its coefficients as a block in $D$ ending at any fixed distance $j\ge0$ from the last site. Set the last $j$ coefficients zero. On the remaining prefix require only a return at $\beta$. This event has probability at least $\exp(-nH_\beta-O_{\beta,R,j}(\ln n))$ by the embedding bound. Its contribution to $v^{\mathsf T}K_{p,x}v$ is at least that probability times the square of the pairing with the prescribed block, by symmetry of the prefix. As $L=\exp(\gamma n+O(1))$ with $\gamma>H_\beta$, this pairing tends to zero.

Consequently $u$ annihilates every forward shift of the reversal of every such word. Taking a finite subfamily with gcd $A$ and unit ends, the reversed gcd is the reversal $`A^*`$ up to sign. Bézout shows $u$ annihilates every polynomial multiple of $`A^*`$. Normalize $`A^*(0)=1`$.

For completeness there are real polynomial multiples of $`A^*`$ with constant term one and coefficient norm arbitrarily close to $e^{H_A}$. On the unit circle write

~~~math
          |A^*(z)|=e^{H_A}|Q(z)|,\qquad
             Q(z)=\prod_i(1-\delta_i z),\qquad |\delta_i|\le1 .
~~~

This follows by reflecting the factors with parameter outside the disk and pairing conjugates. For $0<r<1$ approximate $1/Q(rz)$ uniformly by Taylor polynomials. As $r\uparrow1$, the squared norm of $`A^*(z)/Q(rz)`$ tends to $e^{2H_A}$ by Parseval and dominated convergence, since $|1-w|^2\le r^{-1}|1-rw|^2$ for $|w|\le1$. The ratio $|Q(z)/Q(rz)|$ tends to one except at finitely many points.

For any such multiple $C$ with constant term one, $u\perp C$ gives $`|u_0|^2\le1-1/\|C\|_2^2`$ by projection. Taking the limit proves (7), since the squared first coordinate before passage to the limit was $1-z_{p,x}$. The argument applies to every converging subsequence of reversed optimizers.

## The consecutive moment ratio

Write $t=e^{-2h}>2^{-47/100}$. Given any sufficiently small $\epsilon>0$, choose $\beta$ fixed with $e^{-2H_A}>t-\epsilon/2$. By the [fixed-field prime ideal argument](opposite-roots-of-one-random-polynomial-and-a-consecutive-ratio.md#why-the-strict-inequality-is-the-growth-question), a positive proportion of the primes at every sufficiently large bit length admit an eligible reduction. Thus by (7),

~~~math
                    S_n(n)\gg_\epsilon \frac{2^n}{n}(t-\epsilon)^n .
~~~

The exceptional pairs in (4) contribute at most $n^{O(1)}2^{n/2}$, exponentially negligible when $t-\epsilon>2^{-1/2}$. The terms with $z_{p,x}\le 1/n$ contribute at most $2^{2n}n^{-n}$. Among the remaining pairs, the contribution from $z_{p,x}\le t-2\epsilon$ is at most $2^n e^{o(n)}(t-2\epsilon)^n$, also negligible. All other nonexceptional values lie between $t-2\epsilon$ and $t+o(1)$ by (4). The ratio in (2) is the mean of $z_{p,x}$ with weights $z_{p,x}^n$, proving the limit.

In particular (4) gives the finite upper bound

~~~math
            \frac{S_n(n+1)}{S_n(n)}
                      \le e^{-2h_n}+O(e^{-c n})                       \tag{8}
~~~

for an absolute $c>0$ and all sufficiently large $n$, by fixing one sufficiently small $\epsilon$. The outstanding uniform estimate can be written without any limit. For some $\delta>0$ and arbitrarily large $n$, one needs

~~~math
    \sum_{p,x} z_{p,x}^{\,n}\,e^{\mathsf T}(I+LK_{p,x})^{-1}e
                          \ge\delta\sum_{p,x}z_{p,x}^{\,n}.
~~~

Only pairs of ordinary binary words with equal sums enter the matrices. The lower bound on this particular weighted average is open.

## What a small binary support forces at each prime

There is a converse to the mechanism behind (4) that works at **every** input without any algebraic lift. Put $w=\Pr(D(x)=0)$ as above, and $a=-(\ln w)/n$. At all sufficiently large inputs with $a$ sufficiently small,

~~~math
               \boxed{\displaystyle 1-z_{p,x}\le 2a+O(a^2).}          \tag{9}
~~~

In particular a hypothetical sequence with subexponential ordinary binary support would force these individual matrix entries to tend to zero, even if one uses exceptional primes. A uniform positive lower bound on these last diagonal entries wherever $a$ is small would imply exponential growth of the support, since $w$ is at least the reciprocal of its size.

Here is a proof. Use $v$ from (3), normalized to denominator one, and put $T=v_{n-1}^2=1-z_{p,x}$. Every shorter binary word has collision probability at least $w$, since adding independent bits convolves its law with a probability. Let $S$ have the difference law on $m$ positions, conditioned to return. For every $0\le i\le n-m$,

~~~math
       \mathbb E\left|\sum_{j\lt m}S_jv_{i+j}\right|^2\le (Lw^3)^{-1}.    \tag{10}
~~~

Indeed require the prefix, block and suffix to return separately. The cost of this event is at most a factor $w^{-3}$ in the second moment, and the three conditional means vanish by symmetry. Likewise for any prescribed returning ternary word $R$ of length $r+1$, at every fitting position

~~~math
            \left|\sum_{j=0}^r R_j v_{i+j}\right|
                       \le 2^{r+1}/(\sqrt L\,w),                     \tag{11}
~~~

since the probability of that block is at least $4^{-(r+1)}$.

The [binary support comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives log support at most $96an$, since the largest atom is at least $w$. Use the first $\lfloor96an/\ln 2\rfloor+1$ positions of stride $32$, starting at zero. They fit when $a$ is sufficiently small and have more binary words than possible sums. Subtraction gives a monic returning ternary word $R$ supported on multiples of $32$, of degree $1\le r=O(an)$.

Set $m=n-r$ in (10). Extend $v$ forward by the recurrence $R$, imposing zero in (11) on every window ending beyond the original word. Define

~~~math
                   u_i=\sum_{j\lt m} S_j v_{i+j}\qquad(i\ge0).
~~~

The first $r+1$ values have $L^2$ norm at most $(Lw^3)^{-1/2}$. Applying the recurrence to $u$ and commuting the two sums shows that the absolute error at every step is at most $`m 2^{r+1}/(\sqrt L\,w)`$, by (11). On each residue class modulo $32$ a new value is bounded in $L^2$ norm by the sum of the previous norms in its class plus this error, since the coefficients are ternary. The running sum thus at most doubles at each step apart from the additive error. It follows that

~~~math
      \max_{0\le i\lt n}\|u_i\|_{L^2}
          \le n^{O(1)}\, 2^{n/32+r}(Lw^3)^{-1/2}\le e^{-c_1 n}         \tag{12}
~~~

for an absolute $c_1>0$. Here $1/32<47/400$ and $r/n=O(a)$.

Form $A=(v_{n-1-i+j})_{0\le i,j<m}$, with columns $a_j$, and let $\epsilon=e^{-c_1 n/2}$. By (12), $`\mathbb E\|AS\|^2\le m e^{-2c_1 n}`$. Integrate with respect to a real Gaussian $Y$ of density proportional to $`\exp(-\pi^2\epsilon^2\|y\|^2)`$ in dimension $m$. Fourier inversion of this Gaussian and restriction of the unconditioned binary differences to returns give

~~~math
 \begin{aligned}
   \mathbb E_Y\prod_{j\lt m}\cos^2(\pi a_j^{\mathsf T}Y)
      &\ge w\,\mathbb E_S \exp(-\|AS\|^2/\epsilon^2)
        \ge w(1-m e^{-c_1 n}).
 \end{aligned}                                                        \tag{13}
~~~

We include the upper comparison since the columns here are real and may be very large. Majorize each factor by $`\exp(-\pi^2\|a_j^{\mathsf T}Y\|_{\mathbb R/\mathbb Z}^2)`$ and insert in increasing order. At column $j$, translation along $d=e_j/v_{n-1}$ changes its phase by one turn per unit translation and satisfies

~~~math
   \epsilon^2\|d\|^2+\sum_{i\lt j}(a_i^{\mathsf T}d)^2
                          \le g=\frac{1+\epsilon^2-T}{T}.
~~~

Indeed the diagonal entry is $v_{n-1}$ and all previous entries in that row are among the original earlier coordinates.

For clarity, push the existing density to the new phase modulo one. At a centered phase $s$ integrate over points $y=y_0+(\ell+s)d$ where $a_j^{\mathsf T}y_0=0$, summing over integers $\ell$, with a constant Jacobian. Multiplication of the phase density by $e^{\pi^2 g s^2}$ makes it even and convex. Reflection gives evenness. Before integration, fixing the nearest integers in the older factors gives an exponential of a convex quadratic in $s$ because of the displayed inequality. Taking the supremum over those integers preserves convexity, as does the sum and integral.

By the [one-dimensional Gaussian comparison](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#the-one-dimensional-comparison), each insertion therefore costs at least $\Phi_{\pi^2}(\tfrac12\ln(1+1/g))$ in negative log mass. Combining with (13),

~~~math
       \Phi_{\pi^2}\left(\tfrac12\ln\frac{1+\epsilon^2}{1+\epsilon^2-T}\right)
                   \le \frac{na}{m}+O(e^{-c_1 n})=a+O(a^2).
~~~

Here $a\ge(\ln2)/n$ from the first bit. Since $\Phi_{\pi^2}(u)=u+O(u^2)$ near zero by the [truncation estimate](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs), this proves (9).

## A Tauberian test at one

Normalize by the number $\pi_n$ of $n$-bit primes, writing $b_n=S_n(n)/\pi_n$ for $n\ge 2$ and $F(u)=\sum_{n\ge2}b_n u^n$. The following gives a test at a **fixed** argument, even if that argument is singular. All the sums below converge.

~~~math
 \begin{aligned}
       A_k&=\frac{F^{(k)}(1^-)}{k!}=\sum_{n\ge k}\binom nk b_n ,
  \\ \boxed{\displaystyle\lim_{k\to\infty}\frac{A_k}{A_{k+1}}
                                           = e^{2h}-1.}
 \end{aligned}                                                       \tag{14}
~~~

For all sufficiently large $k$, in both sums of the ratio one can stop at the **same** integer $N_k=k\lceil\log_2 k\rceil^3$ without changing the limit. Under the weights $\binom nk b_n$ on $k\le n\le N_k$, the mean excess length $\mathbb E(n-k)$ divided by $k+1$ is exactly the reciprocal of this finite ratio. Thus a linear bound on that mean along any unbounded sequence suffices. The cutoff itself still allows a factor growing as the cube of a logarithm.

First we prove

~~~math
             \lim_{n\to\infty}b_n^{1/n}=e^{-2h},\qquad
                   b_n\ll e^{-n h_n}.                                 \tag{15}
~~~

The first limit follows from the upper and lower estimates in the proof of (2). The second needs a degree bound to pay for all possible multipliers even when $h_n$ is small.

For the factor $P$ in (5) of degree $d<n$, the squared length of the projection of $e$ onto $U$ equals $e^{-2\lambda}$, where $e^\lambda$ is the least coefficient norm of a monic real multiple of $P$ of degree $n-1$. As in the [doubling of the Gram matrix](one-ordinary-bit-at-every-prime-with-a-frequent-collision.md#a-linear-observation-and-the-entropy-bound),

~~~math
                    \lambda\ge\max(H,d\ln2/(2(n-1))).
~~~

Indeed the matrix of the first $n-1$ power columns times its transpose increases its determinant by a factor at least $2^d$ when the number of columns doubles, and each successive determinant ratio is at most $e^{2\lambda}$. Thus (4) holds with $e^{-2\lambda}$ in place of $e^{-2h_n}$ at these pairs. Using $2\lambda\ge h_n+d\ln2/(2n)$ gives

~~~math
                     z_{p,x}^n\le (1+o(1))e^{-nh_n}2^{-d/2}.
~~~

The error in (4) can be absorbed since $e^{-h_n}2^{-d/(2n)}$ is bounded away from zero. There are at most $d\exp(o(d))$ possible multipliers of this degree per prime by the bounded measure count. Summation in $d$ costs only an absolute constant. The $z_{p,x}\le1/n$ terms and the exceptional pairs after division by $\pi_n$ are negligible even relative to $e^{-n h_n}$. This proves (15).

By the [degree bound](the-optimal-rate-from-one-new-power-on-an-arbitrarily-short-prefix.md#keeping-the-weight-fixed), for all large $n$,

~~~math
                   b_n\ll\exp\left(-c n
                          \frac{(\ln\ln n)^3}{(\ln n)^3}\right).
~~~

This proves absolute convergence of every differentiated series at one. It also proves the truncation claim. For $n>N_k$ the bound $(k+1)(1+\ln(n/k))$ on the log binomial coefficients is absorbed by half the displayed exponent in magnitude. Indeed at $N_k$ the bound is $O(k\ln\ln k)$ while the decay exponent has magnitude $\gg k(\ln\ln k)^3$. The ratio $n/((1+\ln(n/k))(\ln n)^3)$ is increasing throughout this range for large $k$, by logarithmic differentiation. The resulting tail is $e^{-\omega(k)}$, meaning smaller than $e^{-Ck}$ for every fixed $C$. Indeed one may take half of the remaining decay at $N_k$ and sum the other half over all $n$. Both sums have a term at least $e^{-O(k)}$ by (15).

It remains to identify the length scale. Give $n\ge k$ probability proportional to $\binom nk b_n$. Then

~~~math
                    \frac{A_{k+1}}{A_k}
                       =\frac{\mathbb E(n-k)}{k+1}.                    \tag{16}
~~~

If $t=e^{-2h}<1$, compare $b_n$ above and below with $(t\pm\delta)^n$ for all $n\ge k$ once $k$ is large. The comparison sums are $v^k/(1-v)^{k+1}$ at $v=t\pm\delta$. Under the normalized weights $\binom nk v^n$ the excess $n-k$ is a sum of $k+1$ independent geometric variables with probabilities $(1-v)v^j$ for $j\ge0$. Its mean divided by $k+1$ is $v/(1-v)$. At any fixed tolerance about $t/(1-t)$ the upper comparison law has exponentially small tails outside that tolerance for all sufficiently small $\delta$, with a common exponential rate by the geometric moment generating function. The same holds with the weight $(n-k)/(k+1)$ inserted, by Cauchy–Schwarz and the bounded second moment. The ratio of the two comparison sums is $\exp(O_t(\delta k))$, absorbed by taking $\delta$ small. Hence (16) tends to $t/(1-t)$.

When $t=1$, (15) bounds the total weight on $n\le Ck$ by $`O(Ck\,2^{Ck})`$ for each fixed $C>1$. The single term at $n=Dk$ for any fixed integer $D>2^C$ is at least $D^k e^{-o(k)}$ by the binomial product formula and (15). Thus $n/k$ tends to infinity in probability, and (16) diverges. Together the two cases prove (14). The generating function is smooth from the left at one in both cases. Its radius is $e^{2h}$, so smoothness alone cannot finish the proof.
