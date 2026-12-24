# The sharp prime count for large classes of binary partitions

## Counting by class size in the prime field

Write $X=2^n$, $J=\ln n$, $L=\ln J$. Fix $`0<\lambda\le1`$, $C\ge1$ and any positive integer function $h=h(n)\le J^{1/10}$ tending to infinity. Put

~~~math
      G=n^{\lambda\theta},\qquad
      B_\lambda=\left\lceil X/n^{1+2\lambda}\right\rceil,\qquad
      \mathcal H(v)=-v\ln v-(1-v)\ln(1-v).
~~~

We allow $\theta$ to vary with $n$. For each $n$-bit prime $p$ count the distinct $`x\in\mathbb F_p^\times`$ passing the following finite test.

* There is a positive integer $t\le n$ with $`G\le g=\gcd(t,p-1)<5G`$. At $b=x^t$, of order greater than $n$, two different binary words of width $h+1$ agree.
* All $g$ solutions of $y^t=b$ give the same partition of binary words through width $\lceil Cn\rceil$. That is, each pair of words agrees at either none or all of these solutions. Read the bits in increasing powers starting at the constant term.

Denote this count by $`N_p`$. A second count $`N_p^*`$ imposes $g\mid r$ for **one common integer** $r\le n^\lambda$ and maximizes over $r$ at that prime. In both counts the witnesses $t,b$ may vary from one multiplier to another. Define $V$ to be the $`B_\lambda`$-th largest $`N_p`$ in the bit interval, including ties and padding with zeros as needed, and define $`V^*`$ similarly.

**Theorem.** If uniform exponential growth of ordinary binary subset sums fails, then

~~~math
 \boxed{\begin{aligned}
    \ln(1+V/n)&=(\lambda+o(1))\mathcal H(\theta)\,J/L,
                       && 1/L\le\theta\le 1/2,
    \\ \ln(1+V^*/n)&=(\lambda+o(1))\mathcal H(\theta)\,J/L,
                       && 1/L\le\theta\le 1-1/L .
 \end{aligned}}                                                       \tag{1}
~~~

The estimates are uniform on the indicated intervals. The upper bounds hold **unconditionally**, even on dropping the second condition altogether. For $`N_p^*`$ the upper bound holds at every prime. The upper bound for $`N_p`$ holds outside $`o(B_\lambda)`$ primes, with one exceptional set for all $\theta$ in the first range.

If growth holds then for sufficiently large fixed $C$ both counts in the original test vanish at every prime eventually. Thus, for example, only the following strict saving is needed. Take $\lambda=1$ and $\theta=1/2$. Find a fixed $C\ge1$ and $\epsilon>0$ such that at infinitely many bit lengths **fewer than** $\lceil 2^n/n^3\rceil$ primes have

~~~math
              N_p\ge n\exp\big((\ln2-\epsilon)J/L\big).              \tag{2}
~~~

It suffices to do this with $`N_p^*`$ or with the restriction $`n/(2J^2)<t\le n/J^2`$. Even $h$ can grow arbitrarily slowly. The upper estimate here reaches $\ln2$ and leaves the strict saving open.

The same leading constants in (1) hold if one counts different represented partitions instead of multipliers, replacing $V/n$ and $`V^*/n`$ in the logarithms by $`GV_{\rm classes}/n`$ and $`GV_{\rm classes}^*/n`$. This follows below from the number of disjoint classes at a single prime.

## Why the extremes suffice

Under failure the [simultaneous construction (1)–(2)](many-large-binary-classes-at-one-prime.md#a-lower-bound-at-every-sufficiently-large-bit-length) supplies more than $`B_\lambda`$ primes for all large $n$. In its fixed-$`C`$ version the first row relation has a fixed degree and so fits $h$ eventually. All the witnesses obey the two conditions, including the optional restriction on $t$, at a common $r\le n^\lambda$. The construction gives the lower sides of (1) even with the same primes for all displayed $\theta$. It supplies at least the stated number of multipliers divided by $5G$ different classes. Conversely each represented class in either original count contributes at least $G$ counted multipliers since the entire solution set for a witness is in that class. The constant 5 has no effect in (1).

Under uniform growth there is $\delta>0$ such that the log support of the first $n$ binary positions at $z$ is at least $\delta n$ for every multiplier of order at least $n$. Take $C>2\ln2/\delta$. Apply this at $z=x^g$, whose order is at least that of $b$. Put $m=\lfloor Cn/g\rfloor$. In our ranges $g\to\infty$ and $g=o(n)$ uniformly. Splitting $n$ positions into blocks of length at most $m$ shows that the row log count at $z$ of length $m$ is at least $\delta n/\lceil n/m\rceil$. Multiplying by $g$ gives more than $\ln p$ eventually. The solutions of $y^t=b$ are exactly $`x\mu_g`$, also the solutions of $y^g=z$. Thus [row injection (7)](a-binary-collision-test-on-larger-composite-cosets.md#the-upper-bound-at-the-same-order) contradicts the second condition.

## From the first condition to divisors

There are at most $`h\,3^{h+1}`$ candidates for $b$ by taking all signed differences and counting their roots. Put

~~~math
                   I_b=(p-1)/\mathop{\mathrm{ord}}_p(b).
~~~

By cyclicity, $y^t=b$ is soluble precisely when $`g\mid I_b`$, with $g$ solutions then. There are at most $n/g$ choices of $t$ for this $g$. Thus for each $b$ the first condition gives at most

~~~math
                    n\,\#\{g\mid I_b:G\le g<5G\}                     \tag{3}
~~~

multipliers. In the common-$`r`$ variant we can instead count divisors of $r$. The logarithm of the number of candidates for $b$ is $o(J\ln L/L^2)$, negligible even at the ends of the ranges.

Use the cutoffs

~~~math
                Y=J/L^{10},\qquad Z=\exp(L^4).
~~~

In a divisor $g\le n$, primes at most $Y$ give at most $(1+J/\ln2)^Y$ choices, of log size $O(J/L^9)$. In an integer $r\le n^\lambda$ the number of prime factors larger than $Y$, with multiplicities, is at most

~~~math
                  m_*=\left\lfloor\lambda J/\ln Y\right\rfloor.
~~~

For $`G\le g<5G`$ either $g$ or $r/g$ uses at most

~~~math
         j_*=\left\lfloor
             \frac{\lambda\min(\theta,1-\theta)J+\ln5}{\ln Y}
                       \right\rfloor
~~~

of those factors. One can always count $g$ when $\theta\le1/2$ and $r/g$ otherwise. Treating repeated copies as distinguishable only increases the bound. For integers $m,j\ge0$, $m>0$,

~~~math
             \sum_{i=0}^{\min(j,m)}\binom mi
               \le \exp\{m\mathcal H(\min(j/m,1/2))\},               \tag{4}
~~~

by evaluating $(1+z)^m$ at $z=j/(m-j)$ for $`0<j<m/2`$, with the boundary cases immediate. Use the continuous extension at zero. The exponent at $`m_*,j_*`$ is at most $(\lambda+o(1))\mathcal H(\theta)J/L$ uniformly. Indeed $`m_*\sim\lambda J/L`$, the smaller fraction is within a factor $1+o(1)$ of $\min(\theta,1-\theta)$, and $\mathcal H(v)/v$ is nonincreasing. This proves the upper bound for $`N_p^*`$.

## Counting a specified divisor of the index

For the unrestricted count we need an upper bound on the number of primes realizing a long list of prime factors of $`I_b`$. Let $z$ be an integer with $\ln z\le J L^4$, and $u\mid z$ with $u\le n/J^3$. Fix a nontorsion unit $\alpha$ arising as a root of an irreducible factor of a nonzero signed word of degree at most $h$, with any zero roots removed. Put $K=\mathbb Q(\alpha)$, $d=[K:\mathbb Q]\le h$. Its log measure $H$ is at most $\tfrac12\ln(h+1)$ by Jensen and Parseval, and $`\ln|\Delta_K|=O(h\ln(2h))`$ by the power basis discriminant. The number of $n$-bit primes for which some reduction $b$ of $\alpha$ in the prime field satisfies $`z\mid I_b`$ is

~~~math
                     \ll\frac{X J^{O(1)}}{n\,u\,\varphi(z)}.         \tag{5}
~~~

The logarithmic power is absolute. It is important that $u$ can be nearly $n$ even though $z$ can be much larger.

First set $`K_z=K(\mu_z)`$ and $`F=K_z(\alpha^{1/u})`$. We show that $`s=[F:K_z]\gg u/J^{O(1)}`$. The group of $`F/K_z`$ acts on a root by multiplication by the subgroup of order $s$ in $`\mu_u`$. Thus $s\mid u$ and there is $`\beta\in K_z`$ with $\beta^m=\alpha$, $m=u/s$.

For $\sigma$ in the abelian group $`\mathop{\mathrm{Gal}}(K_z/K)`$ write $`\sigma\beta=\beta\zeta_m^{c_\sigma}`$ and $`\sigma\zeta_m=\zeta_m^{v_\sigma}`$. Commutation gives

~~~math
       (v_\sigma-1)c_\tau=(v_\tau-1)c_\sigma\bmod m .
~~~

Put $`g_0=\gcd(m,(v_\sigma-1)_\sigma)`$. Then $`\mu_{g_0}\subset K`$, so $`g_0\le2d^2`$ by the elementary totient bound. By Bézout there is an integer $`b_0`$ with $`g_0 c_\tau=(v_\tau-1)b_0\bmod m`$ for all $\tau$. Hence the nontorsion unit $`\gamma=\beta^{g_0}\zeta_m^{-b_0}`$ lies in $K$. The absolute logarithmic height gives

~~~math
             \ln M(\gamma)\le d\,\frac{g_0}{m}\frac Hd
                           =g_0 H/m .
~~~

The [degree lower bound](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives $\ln M(\gamma)\gg(\ln(3d))^{-3}$, with bounded degrees covered by finiteness. This proves the claim on $s$, including the trivial case $m=1$.

Take $`E=K(\mu_u)`$. The extension $F/E$ is abelian, the compositum of the cyclotomic extension $`K_z/E`$ and $E(\alpha^{1/u})/E$. The former has character conductors dividing the finite ray modulus $`z\mathcal O_E`$ with infinite places allowed. The latter has conductor norms at most $u^{2[E:\mathbb Q]}$ by the [prime-power argument in (5)](a-binary-collision-test-on-larger-composite-cosets.md#prime-supply-with-a-small-squarefree-part), which works also for two. Every character of the compositum is a product of characters from these extensions since characters of a subgroup of a finite abelian group extend to the group. The cyclotomic discriminant estimate over $K$ and $[E:\mathbb Q]\le du$ therefore give

~~~math
       \ln\mathcal Q(F/E)\ll u h\big(\ln(2h)+\ln(2z)\big)=o(n).
~~~

Use [Thorner and Zaman, Theorem 1.4](https://arxiv.org/pdf/1803.02823#page=3) for the identity class over $E$, with the entire abelian group. Since $[E:\mathbb Q]=o(n)$ and the possible real zero term is subtracted, the number of splitting prime ideals up to $X$ is $O(X/(n[F:E]))$.

Here $`z\mid I_b`$ forces $p\equiv1\bmod z$ and makes $b$ a $u$-th power. The reduction of $\alpha$ gives a degree-one prime in $K$, since $p$ exceeds the absolute discriminant of its power basis. All its $[E:K]$ extensions to $E$ have degree one and split completely in $F$ by the cyclotomic and radical conditions. Indeed $p\nmid z$, and the polynomial for the radical splits with distinct roots at each of these primes. Dividing by $[E:K]$ now proves (5) since

~~~math
                [F:K]\ge s\,\varphi(z)/d .
~~~

## The number of medium prime factors

For all but $`o(B_\lambda)`$ primes, **every** candidate $b$ has fewer than

~~~math
             m_0=\left\lceil(\lambda+100\ln L/L)J/L\right\rceil
~~~

prime factors of $`I_b`$ in $(Y,Z]$, counted with multiplicity. We prove this assertion.

If it fails, form $`z\mid I_b`$ using just $`m_0`$ of those factors. Then $\ln z\le J L^4$ for large $n$. If $z\le n/J^3$ take $u=z$. Otherwise use the last partial product at most $n/J^3$ in increasing prime order, so that $u>n/(J^3 Z)$. In either case

~~~math
    \ln u\ge \min\{m_0\ln Y,\,J-3L-L^4\}
                           \ge\lambda J-O(L^4) .                    \tag{6}
~~~

The second inequality uses $\lambda\le1$ and $\ln Y=L-10\ln L$.

Put $T=J/L^{12}$. The reciprocal totients have the bound

~~~math
 \begin{aligned}
       \sum_z\frac1{\varphi(z)}
       &\le T^{-m_0}
          \prod_{Y\lt q\le Z,\ q\ {\rm prime}}
                   \left(1+\sum_{e\ge1}\frac{T^e}{q^{e-1}(q-1)}\right)
       \\ &\le \exp(-m_0\ln T+O(T\ln Z))
       \\ &\le \exp(-\lambda J-50J\ln L/L).
 \end{aligned} \tag{7}
~~~

Indeed $`T/q<L^{-2}`$, so each inner sum is $O(T/q)$ and even the harmonic sum over all integers suffices. The sum here includes every possible $z$ with the specified number and range of factors.

The candidate roots over the integers number at most $`h\,3^{h+1}`$. None contributing to the count can be cyclotomic. If a root of unity of order $j$ reduces to $b$, then $`j\le2h^2<n`$ by the totient bound. Applying (5) and summing by (6)–(7) proves the assertion, since $`J^{O(1)}h\,3^{h+1}\exp(O(L^4))=\exp(o(J\ln L/L))`$.

## Completing the upper bound with no common order

Except for $`o(B_\lambda)`$ more primes we have at most $6J/L$ distinct primes up to $n$ dividing $p-1$. In fact, putting $m=\lceil6J/L\rceil$, the number of integers $`1<p<X`$ with at least $m$ such prime divisors of $p-1$ is at most

~~~math
           \frac X{m!}\left(\sum_{q\le n,\ q\ {\rm prime}}\frac1q\right)^m
                   \le X\exp(-(6-o(1))J).
~~~

Use $`\sum_{q\le n}1/q\le \mathrm e\ln\zeta(1+1/J)\le\mathrm e\ln(1+J)`$ from the Euler product.

On the remaining primes, the factors of $g$ larger than $Z$ have total multiplicity at most $J/L^4$. The number of choices for this part has logarithm $O(J\ln L/L^4)$ by counting multisets on at most $6J/L$ primes. The primes up to $Y$ were already handled. For the factors in $(Y,Z]$ take

~~~math
           m=m_0,\qquad
           j=\left\lfloor(\lambda\theta J+\ln5)/\ln Y\right\rfloor
~~~

in (4), using the bound on $g$. For $1/L\le\theta\le1/2$ the resulting exponent is at most $(\lambda+o(1))\mathcal H(\theta)J/L$ uniformly by the same concavity argument. The other costs are $o(J\ln L/L^2)$. Applying (3) and summing over the possible $b$ proves the remaining upper estimate in (1).

The upper argument used only the first condition. A saving that exploits **agreement of the partitions** at the second condition, at just one fixed scale as in (2), would prove uniform growth.
