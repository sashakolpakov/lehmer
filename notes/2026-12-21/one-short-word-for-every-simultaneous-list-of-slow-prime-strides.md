# One short word for every simultaneous list of slow prime strides

## An exact statement in prime cyclic groups

Let $n$ be sufficiently large, $v=\lfloor\ln n\rfloor$, $T=\ln v$, $u=(\ln2)/68$. Fix any nonempty set $R$ of positive integers at most $v$ whose prime factors all exceed $T^4$. They may have common factors. Put

~~~math
       M=\mathop{\mathrm{lcm}}_{r\in R}r,\qquad
       k_r=M/r,\qquad t_r=v/k_r .
~~~

For a multiplier $y$ in a prime field, use its ordinary binary sums

~~~math
      S_j(y)=\left\{\sum_{i=0}^{j-1}\epsilon_i y^i:
                                          \epsilon_i\in\{0,1\}\right\}.
~~~

Let $g_y$ be the piecewise linear interpolation of $g_y(j)=\ln|S_j(y)|$, including $g_y(0)=0$. Put $b_t(y)=\min(1,g_y(t)/(ut))$ for real $t>0$. A reading is slow if $b_t(y)<1$.

**Theorem.** Form the following two sets of vectors, in each case keeping **only** vectors with all entries strictly below one.

~~~math
 \begin{aligned}
 \mathcal A_R&=\{(b_v(x^r))_{r\in R}:
               p\text{ an }n\text{-bit prime},
                   \ x\in\mathbb F_p^\times,\ \mathop{\mathrm{ord}}_p(x)\ge n\},
 \\ \mathcal B_R&=\{(b_{t_r}(y))_{r\in R}:
               p\text{ an }n\text{-bit prime},
                   \ y\in\mathbb F_p^\times,\ \mathop{\mathrm{ord}}_p(y)\ge v\}.
 \end{aligned}
~~~

Then

~~~math
                         \boxed{\mathcal A_R=\mathcal B_R.}            \tag{1}
~~~

In the forward direction we may keep $p$ and take $y=x^M$. In the reverse direction the realizing prime can change. One can require the new $x$ to have order greater than $p^{1/3}$.

The identity holds for the entire equivalence relations on binary words defined by equality of sums. For each $r$, separate the $v$ positions into classes modulo $k_r$, reading each class in increasing order. Two words have equal sums at $x^r$ if and only if their restrictions to **every** class have equal sums at $y$. The same $y$ works for all the strides. Conversely every family of equivalence relations formed this way on the right, subject to the same count cutoff, occurs on the left.

In particular, the following two minima are exactly equal, even when both equal one.

~~~math
 \min_{p,x}\max_{r\in R} b_v(x^r)
         = \min_{p,y}\max_{r\in R} b_{t_r}(y),                        \tag{2}
~~~

with the prime and order conditions in (1). This reduces simultaneous slow growth at many powers to the growth of ordinary prefixes at a single multiplier.

## The forward direction at the given prime

Suppose all readings are slow. For each $r$ the order of $x^r$ is at least $n/v>v$. Start with $r_0=\min R$. The [finite inverse theorem](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) gives a nontorsion unit $\beta$ of degree at most $v/40$ and log measure below $u$ reducing to $x^{r_0}$. Factor its minimal polynomial evaluated at $X^{r_0}$ and take a root $\alpha$ of an irreducible factor vanishing at $x$ modulo $p$. Then $\alpha$ reduces to $x$ in the power order, with

~~~math
              d=\deg\alpha\le vr_0/40,\qquad
              H=\ln M(\alpha)\le \ln M(\beta)\lt u.
~~~

Here $M(\alpha)$ denotes Mahler measure, and $M$ without an argument is the least common multiple. Log measure cannot decrease under powering since the field degree falls by at most the exponent.

All native word equalities at $\alpha^r$ transfer exactly. A nonzero difference of length at most $v$ has log absolute norm at most $d\ln v+rvH=o(n)<\ln p$. If it vanished after reduction, multiplication by it on $\mathbb Z[\alpha]$ would have determinant divisible by $p$. The [native lower bound](an-exact-abel-extremum-and-its-sharp-cutoff-for-paired-prime-strides.md#a-simultaneous-lift-at-every-prime) now forces $\ln M(\alpha^r)<u$ at each stride.

Every prime step in forming $\alpha^r$ divides the degree by that prime. Indeed, if $\ell>T^4$ and $[\mathbb Q(\gamma):\mathbb Q(\gamma^\ell)]<\ell$, the [relative norm argument](a-tauberian-inverse-for-the-sharp-and-abel-comparison-at-large-prime-strides.md#upper-bound) gives $\ln M(\gamma^\ell)=\ell\ln M(w)$ for a nontorsion unit $w$ of degree at most $d$. The [degree bound](a-radial-saving-in-the-powered-discriminant-bound.md#consequences-for-the-radii-and-ordinary-sums) gives $\ln M(w)\gg(\ln T/T)^3$ since $d\le v^2$. The result already exceeds $u$, and further powers cannot decrease it.

Hence the conjugate set of $\alpha$ is invariant under all $`r`$th roots of unity for every $r\in R$, by filling each fiber of $`r`$th powering. The rotations they generate are precisely the $`M`$th roots of unity. Therefore with $\theta=\alpha^M$,

~~~math
              [\mathbb Q(\alpha):\mathbb Q(\theta)]=M,\qquad
                          M\le d\le vr_0/40 .                        \tag{3}
~~~

In particular $y=x^M$ has order at least $n/M>v$. For $\theta$ the same norm calculation works with $M$ in place of $r$, since $M\le v^2$.

The powers $1,\alpha^r,\ldots,(\alpha^r)^{k_r-1}$ are linearly independent over $\mathbb Q(\theta)$ by the tower law. Since $(\alpha^r)^{k_r}=\theta$, grouping the word into classes modulo $k_r$ proves exactly the asserted equivalence relation. Write $v=k_r j+h$, $0\le h<k_r$. The $h$ longer classes have length $j+1$, the others length $j$. All digits may be chosen independently, giving

~~~math
  \ln|S_v(x^r)|=(k_r-h)g_y(j)+h g_y(j+1)=k_r g_y(t_r).              \tag{4}
~~~

Dividing by $uv$ proves the forward inclusion.

## Large order reductions

For any nontorsion unit $\xi$ of degree $D\le v^2$ with $\ln M(\xi)<u$, there are $2^{n-o(n)}$ distinct $n$-bit primes having a reduction of $\xi$ of order greater than $p^{1/3}$, uniformly in $\xi$.

Here is the detail needed for the larger degrees. Put $K=\mathbb Q(\xi)$, $`\Delta=|\mathop{\mathrm{disc}}K|`$ and $Z=2^n$. By Hadamard on the power basis,

~~~math
          \ln(\Delta D^D)\le 2D\ln D+2Du=o(\ln Z).
~~~

Apply [Thorner and Zaman, Theorem 1.1 and (1.4)](https://arxiv.org/pdf/1803.02823#page=2) to $K/K$. The two multiplicative error terms tend to zero at $Z$ and $Z/2$, since $\ln Z/\ln(\Delta D^D)$ and $(\ln Z)/D$ both tend to infinity. In the presence of an exceptional zero $\beta$, retain the difference

~~~math
             f(z)=\mathop{\mathrm{Li}}(z)-\mathop{\mathrm{Li}}(z^\beta).
~~~

Stark's bound quoted there gives $1-\beta\ge\exp(-O(D\ln(2D)))=Z^{-o(1)}$. For $Z/2\le z\le Z$ the derivative is

~~~math
        f'(z)=\frac{1-z^{\beta-1}}{\ln z}
                  \asymp\frac{\min(1,(1-\beta)\ln Z)}{\ln Z}.
~~~

Also $f(Z)\ll (Z/\ln Z)\min(1,(1-\beta)\ln Z)$, by integrating from $Z^\beta$ to $Z$ for $\beta\ge1/2$. Here one may take $\beta\ge1/2$ for the exceptional zero in the cited formula. Thus the subtraction of the two prime ideal counts leaves $\gg (Z/\ln Z)\min(1,(1-\beta)\ln Z)=Z^{1-o(1)}$ ideals. Without an exceptional zero the ordinary logarithmic integral suffices. In particular the argument does not require $(1-\beta)\ln Z$ to tend to infinity.

At most $O(D\sqrt Z)$ of these ideals have residue degree greater than one. Those giving order at most $Z^{1/3}$ divide a product of the nonzero differences $\xi^i-1$ for $1\le i\le Z^{1/3}$. Its log absolute norm is $O(DZ^{1/3}+Z^{2/3})$ by the bound $D\ln 2+i\ln M(\xi)$ per factor. Removing these ideals and dividing by $D$ gives the assertion.

## Reverse construction

Take a vector on the right of (1), with multiplier $y$ at an $n$-bit prime. Put $r_0=\min R$ and $t_0=vr_0/M$. Since $g_y(t)=t\ln2$ on $[0,1]$, we have $t_0>1$. At one of the positive integers $`j\in\{\lfloor t_0\rfloor,\lceil t_0\rceil\}`$ we have $g_y(j)<uj$ by linear interpolation. The finite inverse theorem at that length gives a nontorsion unit $\theta$ reducing to $y$, with

~~~math
     D_0=\deg\theta\le j/40\le t_0/20,\qquad
        D_0M\le vr_0/20,\qquad \ln M(\theta)\lt u .
~~~

Reduction is injective on all its word sums through length $v$, since $D_0\ln v+vu<\ln p$.

Choose $\xi$ with $\xi^M=\theta$. We have $\deg\xi\le D_0M\le v^2$. The same prime-step argument used in the forward direction now applies to every step from $\xi$ to $\theta$, since the final log measure is below $u$. Thus the degree over $\mathbb Q(\theta)$ is exactly $M$. In particular **no irreducibility assumption on the input is needed**. The log measure of $\xi$ equals that of $\theta$.

Choose a large order reduction $x$ of $\xi$ at a new $n$-bit prime as above. The norm estimate transfers all equalities at every $\xi^r$ through width $v$. The same grouping into classes proves the equivalence relation with the original $y$, because its word equalities were already those of $\theta$. Formula (4) proves the reverse inclusion. This completes (1) and (2).

## A restriction on the coefficients of a generating polynomial

For any list of strides as above and any one eligible $p,x$, form

~~~math
      P_{p,x}(z)=\sum_{r\in R} (1-b_v(x^r))z^r .
~~~

Let $S$ be its set of positive coefficients, indexed by stride. If it is nonempty, put $`M_S=\mathop{\mathrm{lcm}}_{r\in S}r`$. Applying (3) just to $S$ gives $M_S\le v\min S/40$. Moreover, for all $r,r'\in S$,

~~~math
          |b_v(x^r)-b_v(x^{r'})|
                     \le 68\frac{|r-r'|}{\min(r,r')}.                 \tag{5}
~~~

Indeed apply (4) on $S$. For $0<t<t'$, the ratio $g_y(t')/t'$ is a weighted average of $g_y(t)/t$ and a secant slope on $[t,t']$. Both terms belong to $[0,\ln2]$ since each new bit at most doubles the count. The weight of the second term is $(t'-t)/t'$.

In particular one can take $\lfloor T/\ln T\rfloor$ distinct primes in an interval of length $8T$ inside $[T^4,2T^4]$. This follows by the prime number theorem and averaging over a partition into intervals of length at most $8T$. For that list all positive coefficients are equal up to $O(T^{-3})$, and at most $T/(4\ln T)+1$ are positive by the product bound. Thus for some $0\le c\le1$,

~~~math
             \sup_{|z|\le1}
                  \left|P_{p,x}(z)-c\sum_{r\in S}z^r\right|
                           \ll \frac{1}{T^2\ln T}.
~~~

This controls the entire closed disk. It leaves the common coefficient $c$ to be bounded away from one. Neither a positive coefficient nor the existence of a unit below the chosen measure cutoff is assumed in (1).

## Longer words

The same proof of (1) and (2) allows any $v\to\infty$ with $T=\ln v$, $\max R\le v$ and

~~~math
             v(\max R)\ln v=o(n).
~~~

In fact $d\le v\max R$ suffices in the first norm estimate, and $n/\max R>v$ for the original order condition. After (3) use the norm **in the smaller field** of $\theta$. Its degree is $d/M\le v/40$ and its log measure is $H$. Consequently $(d/M)\ln v+vH<\ln p$ transfers every word equality, and testing $\theta^i-1$ for $0<i<v$ gives $\mathop{\mathrm{ord}}_p(y)\ge v$. In the reverse direction $D\le v\max R$ gives $D\ln(2D)=o(n)$, which suffices in the prime estimate. For example all the strides up to $2T^4$ meeting the prime factor condition are allowed at $v=\lfloor n/(\ln n)^6\rfloor$.
