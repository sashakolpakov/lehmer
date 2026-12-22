# A signed linear test for matching from zero relations

The [matching target for separated powers](a-square-bound-for-matching-two-separated-powers.md#a-smaller-target-for-the-positive-bound) asks for a positive fraction on a particular scale. Here we give a sufficient condition using arbitrary real linear combinations of **zero relations**. The relations need no prescribed nonzero displacement. Their two sides can even have different lengths.

The test only uses relations of length at most six times the sample size in the matching target. We prove that longer relations improve the squared error by at most an exponentially small amount in that sample size. At an algebraic unit we also give a formula using one angular variable and an arbitrary finite collection of substitutions.

## One site and zero relations

Take weights $x^j$ for $`j\in I`$, a finite interval of integers, where $x$ is nonzero in a field. For nonnegative integral vectors $A$ on $I$ put

~~~math
      |A|=\sum_j A_j,\quad A!=\prod_j A_j!,\quad
      y(A)=\sum_j A_jx^j,\quad
      M_A(z)=\prod_j(1+z_j)^{A_j}.
~~~

Fix $`t>0`$. Use the squared norm

~~~math
              \|P\|_t^2=\sum_D D!\,t^{1-|D|}\,|[z^D]P|^2 .
~~~

For one chosen $`i\in I`$ let

~~~math
    E_i(t;k)=\min\left\|
      z_i-\sum_{A,B} c_{A,B}(M_A-M_B)\right\|_t^2,
        \qquad y(A)=y(B),\quad |A|,|B|\le k .                        \tag{1}
~~~

Use real coefficients of either sign. Write $`E_i(t)=\inf_k E_i(t;k)`$. A superscript $`\mathrm{bal}`$ restricts to $`|A|=|B|`$. The zero combination gives error one.

**Finite test.** At an $n$-bit prime take $I=[0,n)$ and $x$ of order at least $n$. Put $`s=n^{-1}\log_2|\Sigma|`$ for the set $`\Sigma`$ of ordinary binary sums, $`L_s=\ln(e/s)`$ and $`m=\lceil ns^2\rceil`$. Uniform exponential growth is equivalent to the following inequality with an absolute $C$ for all sufficiently large inputs,

~~~math
     \boxed{\displaystyle
         \min_{0\le i\lt n} E_i(s^2/4;6m)\le C\,s/L_s .}                \tag{2}
~~~

It is enough to test orders above $`p^{1/3}`$. One can impose the balanced restriction, or use $`E_i(t)`$ with no degree restriction. The proof gives the same equivalence for **any prescribed** sequence of test rates $`0<t\le 1/4`$ with $`t=o(s/L_s)`$ whenever $s\to0$, even if $t$ is much larger than $s^2$.

The matching construction for a balanced certificate is immediate from the bound below. Suppose its interval has width $w$ and translates to two disjoint subintervals of $[0,n)$, carrying $i$ to $a$ and $b$. Let $`B_m(a,b)`$ be the maximum fraction of length-$`m`$ words matched when adding $x^a$ on the left and $x^b$ on the right. Repetitions are allowed, with each word used at most once on its side. Then for either a finite certificate or the infimum,

~~~math
      \boxed{\displaystyle
         B_m(a,b)\ge \frac{8t}{9(t+E_i^{\mathrm{bal}}(t))}
                      -\Pr\{\mathrm{Pois}(nt)>m\}.}                  \tag{3}
~~~

In particular a balanced certificate on a block of width at most $n/3$ with error $`O(s/L_s)`$ at $t=s^2/4$ gives the required order $`s L_s`$ at $`m=\lceil ns^2\rceil`$. Place the copies at the ends. The Poisson error is exponentially small in $ns^2$, using $s\gg1/\ln^3 n$ from the [all-prime bound](../2026-12-21/distinct-sums-after-deletions-up-to-the-logarithm-of-the-difference-alphabet.md#a-bound-at-every-prime). The more permissive test (2) follows by working with two independent readings and allowing the random counts to remain hidden.

## The exact error

Give every position in $I$ an independent Poisson count $`N_j`$ of mean $t$. Let $Y=y(N)$. Then

~~~math
      \boxed{\displaystyle
          E_i(t)=\frac{\mathop{\mathrm{Var}}(\mathbb E[N_i\mid Y])}{t},
          \qquad
          E_i^{\mathrm{bal}}(t)=
          \frac{\mathop{\mathrm{Var}}(\mathbb E[N_i\mid Y,|N|])}{t}.} \tag{4}
~~~

To see this, send $`M_A`$ to the density of $N+A$ relative to $N$, given at $N$ by

~~~math
                    F_A(N)=\prod_j (N_j)_{A_j}\, t^{-|A|},
~~~

with falling factorials. The map sends the polynomial $`z_i`$ to $`N_i/t-1`$. By counting shared slots in products of falling factorials,

~~~math
        \mathbb E F_A F_B
          =\sum_{D\le A,B} D!\,t^{-|D|}
                         \binom{A}{D}\binom{B}{D}
          =t^{-1}\langle M_A,M_B\rangle_t .                        \tag{5}
~~~

The products of binomial coefficients are coordinatewise. Thus after multiplication by $`\sqrt t`$ the map is an isometry. Every difference in (1) maps to a variable of conditional mean zero given the prescribed reading, including the count for balanced differences.

Conversely, suppose a square-integrable function $g$ of the count vector is orthogonal to all these differences. Then $`\mathbb E g(N+A)`$ is the same for $A,B$ of equal reading. For any such pair $A+U,B+U$ also have equal reading for all nonnegative integral $U$. Invert the Poisson average at $A$ by

~~~math
       g(A)=e^{|I|t}\sum_U
                   \frac{(-t)^{|U|}}{U!}\,\mathbb E g(N+A+U).
~~~

Indeed after expansion the coefficient at $g(A+V)$ vanishes unless $V=0$, by the binomial theorem. Absolute convergence follows from Cauchy–Schwarz since the law of $A$ plus independent counts of mean $2t$ has square-integrable density under the original product law. This density is a constant times $`2^{|N|}F_A(N)`$. Thus $g(A)=g(B)$, proving that the orthogonal complement consists exactly of functions of the reading. Projecting the normalized coordinate gives (4).

## Converting the error to a positive matching

Write $P$ for the law of the reading, which may or may not include the total count. Insert a single occurrence of index $i$. The new reading has density

~~~math
          R=\mathbb E[N_i/t\mid\text{reading}],\qquad
          \mathbb E R=1,\qquad \mathbb E R^2=1+E/t,
~~~

relative to $P$, where $E$ is the corresponding error in (4). Take two independent copies of $P$. Insert in the first copy for one list and in the second copy for the other list. Their overlap, meaning the sum of the pointwise minima of the two mass functions, equals $`\mathbb E\min(R,R')`$ for an independent copy $R'$.

For any such density let $`D=\mathbb E R^2`$ and $`f(v)=\Pr(R>v)`$ for $`v\ge0`$. Then $`\int f=1`$, $`\int vf=D/2`$ and

~~~math
          \mathbb E\min(R,R')=\int f^2\ge \frac{8}{9D}.               \tag{6}
~~~

In fact test against $`(1-v/h)_+`$ in Cauchy–Schwarz. Its squared integral is $h/3$ and its pairing with $f$ is at least $1-D/(2h)$. Take $h=3D/2$.

With the total counts included, rescale the two block readings to the prescribed subintervals, add them and the independent remaining counts, and retain only the full sum and full count. Overlap can only increase under this operation. The full count is one plus a Poisson variable $J$ of mean $nt$ on both sides. Conditional on $J$, the noise consists of $J$ independent uniform powers on $[0,n)$. Hence the overlap after this operation is $`\mathbb E B_J(a,b)`$. Indeed for uniform words the smaller fiber at each output can be matched completely to the larger one. Since $`B_j(a,b)`$ increases weakly in $j$ by common convolution, (6) gives (3).

## The proof of the finite test

We first give an estimate at a nontorsion algebraic unit $\alpha$ of log Mahler measure $H\to0$. Let $`P_t`$ denote the law of the reading with independent Poisson counts of mean $t$ on $[0,n)$, **omitting** the count. Assume $`nH\to\infty`$. Put $L=\ln(1/H)$ and $T=H/L$. For every nonzero $v$ let $`J_t(v)`$ be the overlap between the laws of $(Y+v,Y')$ and $(Y,Y'+v)$ with $Y,Y'$ independent of law $`P_t`$. We claim uniformly in $v$,

~~~math
        t=o(T)\quad\Longrightarrow\quad J_t(v)=o(t/T).               \tag{7}
~~~

The crucial point is that $Y$ and $Y'$ live in distinct coordinates. No lower bound on the distance of two sites is necessary.

Indeed for $`u>0`$ fixed and $t\sim uT$ we have $`J_t(v)\le u^2+o(1)`$. The [Poisson likelihood bound (4)](a-square-bound-for-matching-two-separated-powers.md#a-likelihood-bound-on-one-block) gives, for each fixed $`0<c<1`$,

~~~math
      \Pr\{P_t(Y\pm v)\ge cP_t(Y)\}\le
            \mathsf H(P_t)/(nH)+o(1)\le u+o(1).
~~~

The last estimate compares each count with a geometric law of the same mean, at cost at most $t\ln(e(1+t)/t)$ nats. In the overlap only the support of $`P_t\otimes P_t`$ contributes, even if a shifted law has points outside the original support. Thus $`J_t(v)=\mathbb E\min(R,R')`$ with $`R=P_t(Y-v)/P_t(Y)`$ and $R'$ an independent copy. We have $`\mathbb E R\le1`$ and $`\mathbb E[R\,\mathbf1_{\{R\le1/c\}}]\le u+o(1)`$ by the opposite shift estimate and a change of variable. As in the [two-site product bound (8)](a-square-bound-for-matching-two-separated-powers.md#the-product-of-two-probabilities),

~~~math
       J_t(v)\le c+\Pr(R'>c)\,\mathbb E[R\,\mathbf1_{\{R\le1/c\}}]
                         +\Pr(R>1/c)\mathbb E R'
                   \le 2c+(u+o(1))^2 .
~~~

Let $`c\downarrow0`$. Now if $t=o(T)$ and $`J_t(v)\ge a t/T`$ for fixed $`a>0`$, take $`r=\lfloor uT/t\rfloor`$. The two-list overlap is that of $`P_t\otimes P_t`$ at translation $(v,-v)$. Applying [amplification (3)](amplifying-matching-and-guessing-a-hidden-position.md#amplifying-a-small-overlap) to it yields

~~~math
          J_{rt}(v)\ge r(a t/T)(1-2a t/T)^{r-1}
                       \longrightarrow a u e^{-2au}
~~~

for the expression on the right, since convolution adds Poisson means. This contradicts the square upper bound at sufficiently small fixed $u$, proving (7). In particular this argument works at arbitrarily small $t$ without an additive error surviving at that scale.

Combining (6) and (7) at $v=\alpha^i$ shows that for **any** such sequence of units and lengths,

~~~math
          t=o(T)\quad\Longrightarrow\quad
               \min_i E_i(t)/T\longrightarrow\infty .                \tag{8}
~~~

To transfer to a prime, suppose uniform growth fails. Choose [long reductions](matching-two-lists-of-ordinary-walks-after-changing-one-power.md#the-overlap-estimate) of units of degree $d$ with $H\to0$, $`nH^2\to\infty`$ and $d\ln(6n)=o(nH)$. They can be taken with order above $`p^{1/3}`$ and satisfy $s\sim H/\ln2$. On these reductions (7) holds for the inserted shifts $v=x^i$ at the prime. To see this, repeat the amplification argument entirely in the prime, transferring just the bound at $t\sim uT$. There the total count in each coordinate exceeds $n$ with probability $o(1)$. On the two truncated lists all equalities agree with those at the unit, since a nonzero difference of the inserted readings has absolute norm at most $`e^{nH}(2n+2)^d\lt p`$. Restoring the omitted mass costs $o(1)$ in overlap. This proves the desired square bound at the prime and hence (7) for insertions there. The same argument giving (8) now applies to the prime.

Consequently failure of growth rules out (2) even with no degree bound or balancing condition. Conversely uniform growth implies $s\gg1$, so the zero combination proves (2) with a suitable absolute constant. This completes the equivalence. The direction needed to establish growth is to construct small-error combinations, and it remains open.

## Why degree linear in the sample size suffices

Uniformly in the field and the weights on $n$ sites, in both versions of (1), for $`n^{-2}/4\le t\le1`$ and $`W\ge\max(nt,4\ln n)`$ with $8W$ integral, we have

~~~math
          0\le E_i(t;24W)-E_i(t)\ll e^{-W}.                         \tag{9}
~~~

In particular this applies with $W=m/4$ at $t=s^2/4$ for all sufficiently large inputs, since the all-prime bound above gives $m\gg n/\ln^6 n$.

Let $Q$ denote the reading with or without count as appropriate and $`R=N_i/t-1`$. Write $`p_A=\Pr(N=A)`$ and $K=8W$. Among the vectors with $`|A|\le K`$, define $g(A)$ as $R(A)$ minus its mean conditional on $Q$ and $`|N|\le K`$. Off that set put $g(A)=0$. We have

~~~math
             t\,\mathbb E(R-g)^2\le E_i(t)+
                         t\,\mathbb E[R^2\mathbf1_{\{|N|> K\}}]
                              =E_i(t)+O(e^{-2W}).
~~~

Indeed the conditional mean restricted to the small counts beats the unrestricted conditional mean on that set. For the tail use $`|R|\le 1+|N|/t`$, $`|N|\sim\mathrm{Pois}(nt)`$ and $`\mathbf1_{\{|N|>K\}}\le e^{|N|-K}`$. This gives at most a constant times $`(1+W)^2t^{-1}e^{(e-1)W-K}`$, using $nt\le W$. Here $`t^{-1}\le4n^2\le4e^{W/2}`$.

The polynomial $`P(z)=\sum_{|A|\le K}p_A g(A) M_A(z)`$ belongs to the span of the differences in (1), since the coefficients sum to zero in each reading class. The isometry (5) before multiplication by $`\sqrt t`$ sends the series

~~~math
                   e^{-t\sum_j z_j}P(z)
~~~

to $g(N)$. Indeed at each $N$ the value of the unscaled map on a polynomial $F$ is $`[u^N]e^{t\sum_j u_j} F(u-\mathbf1)`$ times $`N!/t^{|N|}`$, as seen on $`M_A`$. Substituting the series gives $g(N)$ exactly. The truncations below converge in norm, and evaluation at each $N$ converges by the displayed coefficient formula or by locally uniform convergence of entire functions.

Replace the exponential by its Taylor polynomial through degree $16W$. Multiplying any difference by $`M_B`$ preserves the relation by adding $B$ to both sides. The multiplier is a linear combination of such polynomials of degrees at most $16W$, proving admissibility at $24W$ even in the balanced version. For the norm error use $`|g|\le 2(1+K/t)`$ and the coefficientwise majorant

~~~math
   \sum_A p_A M_A(z)=e^{t\sum_j z_j}.
~~~

Thus the discarded series times $P$ is bounded coefficientwise in absolute value by $2(1+K/t)$ times the terms of degrees above $16W$ in $`e^{2t\sum_j z_j}`$. The squared norm of its degree-$`h`$ exponential term is $t(4nt)^h/h!$ by the multinomial theorem. For $`h>16W`$ this is at most $t(e/4)^h$, using $nt\le W$ and $`h!\ge(h/e)^h`$. After summing and including the squared prefactor, the bound is $`O((1+W)^2 e^{W/2}(e/4)^{16W})=O(e^{-4W})`$. Apply the triangle inequality and $`E_i(t)\le1`$ to obtain (9).

## A spectral formula with free translates

Fix the unit $\alpha$ and $`t>0`$. Let $`E_\alpha(t)`$ be the infimum of (1) with $i=0$ over all finite integer intervals containing zero and all degrees. The same infimum results if we require every relation to be balanced. To see this, for each unbalanced equality $y(A)=y(B)$ use the balanced differences

~~~math
             M_A M_{B+h}-M_B M_{A+h},
~~~

where $A+h$ denotes translation of the positions by $h$. Average over arbitrarily many shifts with supports disjoint from the original and one another. The image under (5) converges in mean square to $`F_A-F_B`$, since the averages of the independent translated densities converge in mean square to one. This works for each member of any finite combination.

Take any nonempty finite list of pairs $`(A_r,B_r)`$ with equal readings. Equivalently the Laurent polynomials with coefficients $`A_r-B_r`$ are multiples of the minimal polynomial of $\alpha$. Define

~~~math
 \begin{aligned}
    p_r(z)&=\sum_j (A_{r,j}-B_{r,j}) z^j,
    \\ q_{Dr}(z)&=\sqrt{D!\,t^{1-|D|}}
            \sum_{h\in\mathbb Z}\left(
               \binom{A_r}{D+h}-\binom{B_r}{D+h}\right)z^h .
 \end{aligned}
~~~

Here $D$ runs through the count vectors of weight at least two whose first occupied index is zero. Only finitely many rows occur for a fixed list. On the unit circle set

~~~math
          J(z)=\sup_{c\ne0}
          \frac{|\sum_r p_r(z)c_r|^2}
               {\sum_D|\sum_r q_{Dr}(z)c_r|^2},
~~~

using complex coefficients, with zero over zero counted as zero and a positive number over zero as infinity. Then

~~~math
       \boxed{\displaystyle
           E_\alpha(t)=\inf_{\text{finite lists}}
               \int_0^{2\pi}\frac{1}{1+J(e^{i\theta})}
                                  \frac{d\theta}{2\pi}.}            \tag{10}
~~~

Indeed arbitrary finite combinations of translates of this list have Laurent polynomial coefficients $`c_r(z)`$ in the translation variable. Sort the coefficients in the squared norm (1) by translation classes of their monomials. The linear terms form one class and every other class with nonzero coefficient has a unique representative $D$ above. Parseval gives the integral of

~~~math
                  \left|1-\sum_r p_r c_r\right|^2
                       +\sum_D\left|\sum_r q_{Dr} c_r\right|^2 .
~~~

The pointwise minimum equals $1/(1+J)$ by optimizing the common scalar in any direction. To approximate the integral of this minimum, first add $`\epsilon\sum_r|c_r|^2`$ for $`\epsilon>0`$. The unique minimizer is continuous by matrix inversion and satisfies $`c_r(\bar z)=\overline{c_r(z)}`$. Uniformly approximate it by Laurent polynomials, symmetrizing for real coefficients. Finally let $`\epsilon`$ decrease to zero by bounded convergence using the zero trial. This proves (10).

By (8), for any units with $H\to0$ and $t=o(H/\ln(1/H))$,

~~~math
                    E_\alpha(t)\,\frac{\ln(1/H)}H\to\infty .        \tag{11}
~~~

Indeed choose finite intervals approximating the infimum to within $H^2$ and enlarge them so $`nH\to\infty`$. Translation of the whole interval has no effect. Thus one may also aim for a **uniform upper bound** on the expression in (11) at $t=H^2$ for $`0<H\le1/100`$. It would suffice to find finite lists whose angular integral in (10) is $O(H/\ln(1/H))$. The denominator of $J$ includes all intersections of higher order with their signs. Merely spanning the linear terms of the relations does not give this estimate.
