# Quotients of the collision exponents at one prime

## What the second moment gives

Put $X=2^n$ and let $`\pi_n`$ count the primes in $(X/2,X]$. Take a maximizing algebraic unit $\alpha$ from the [palindromic count test](../2026-12-21/a-tauberian-test-from-one-count-of-palindromic-sums.md#the-jump-sequence-and-its-abel-average). We work along any sequence with $H=\ln M(\alpha)\to0$. Under failure of uniform exponential growth such a choice exists at every sufficiently large $n$. We use

~~~math
 \begin{aligned}
 d&=[\mathbb Q(\alpha):\mathbb Q]\le\lfloor\log_2\log_2 n\rfloor,
 & K&=\text{splitting field of }\alpha,\qquad D=[K:\mathbb Q],
 \\ E&=\mathbb Q(\alpha+\alpha^{-1}),
 & V&=nH,\qquad T_0=\exp(\sqrt{\ln\ln n}),
 \\ \delta&=\max\{\sqrt H,1/\ln(2d)\}.
 \end{aligned}
~~~

Here $d\to\infty$ by finiteness at bounded degree and height. The [degree bound](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) gives $H\gg\ln^{-3}(2d)$, so $V=n^{1-o(1)}$ and $\delta\to0$.

For $a$ in any fixed nonempty finite set $\mathcal A$ of positive integers choose widths $`(\ln n)^2\le w_a=o(V)`$. We select one prime $`q_a`$ in each requested interval

~~~math
                   aV-w_a\le\ln q_a\le aV-w_a/2 .                     \tag{1}
~~~

In particular $`w_a=\delta V`$ is permitted. The first two indices are used for the second moment below. The selection and the joint distribution lemma apply also at any fixed larger indices.

**Theorem.** At least

~~~math
                   c_{\mathcal A}\,\frac{\pi_n}{D}
                        \prod_{a\in\mathcal A}\frac{w_a}{V}           \tag{2}
~~~

distinct primes $p$ of $n$ bits admit the following simultaneous choices, with $`c_{\mathcal A}>0`$. Each splits completely in $K$. Use a common place above $p$ for all conjugates and choose $`q_a`$ as in (1), all dividing $p-1$. We retain the [joint orders theorem (2)–(3)](../2026-12-21/joint-orders-at-a-maximizing-palindromic-count.md#the-simultaneous-statement-on-a-conjugate-orbit), including the multiplicative independence bound. Thus outside a sublist of bounded multiplicative rank, the reductions $x$ of these conjugates are maximizing multipliers, of orders $r$ with indices $I=(p-1)/r$ dividing one common integer at most $`T_0`$. The number of independent conjugates we may retain tends to infinity.

For every such $x$, take either sign in

~~~math
 A_n(x)=\sum_{j=1}^n\{0,x^j\pm x^{-j}\},\qquad
 \mathcal C(x)=\{b\in\mathbb Z/r\mathbb Z:
           (s,t)\mapsto s+x^b t\ \text{is not injective on }A_n(x)^2\}.
~~~

Both signs work simultaneously. Each $`q_a`$ divides $r$ since $`q_a>T_0`$. Put

~~~math
           f_a(j)=\frac{q_a}{|\mathcal C(x)|}
                       \#\{b\in\mathcal C(x):b\equiv j\bmod q_a\}.
~~~

Then for each of the indices $1,2$ requested,

~~~math
 \boxed{\begin{aligned}
 \max_{j\bmod q_1}|f_1(j)-1|&\le e^{-w_1/3},
 \\ \frac1{q_2}\sum_{j\bmod q_2}|f_2(j)-1|^2&\le e^{-w_2/4}.
 \end{aligned}}                                                     \tag{3}
~~~

Thus every class in the first quotient occurs, and the proportion of missing classes in the second is at most $`e^{-w_2/4}`$. Since $`\ln|\mathcal C(x)|=2V+O(d\ln n)`$, the second quotient reaches the full exponential size. The same primes can be required to satisfy the [exclusion of short shifts (1)](one-palindromic-collision-without-a-prefix-test.md#the-finite-inequality) with exceptional-set parameter $`|\mathcal A|+2`$. Covering a quotient gives no control here on the distance from a representative of a prescribed class to zero in the full exponent cycle.

## The law for several multiplicative labels

Fix primes as in (1) and put

~~~math
                Q=\prod_{a\in\mathcal A} q_a,\qquad L=K(\mu_Q).
~~~

Here $`\mu_b`$ denotes the group of $`b`$th roots of unity. Sample uniformly among prime ideals of $L$ of rational prime norm in $(X/2,X]$. Since $L$ is Galois and no such prime ramifies, this first samples a uniform rational prime splitting completely in $L$ and then a uniform place. For $q$ any selected prime use an independently uniform nonzero homomorphism $`\chi:\mathbb F_p^\times\to\mathbb F_q`$ to the additive group. This is a discrete logarithm modulo $q$ with an independently randomized choice of scale.

For $`q=q_a`$ the following estimates hold uniformly for $1\le t\le 1/(1000aH)$, hence in particular for $t\le C/\delta$ with any fixed $C$ at sufficiently large $n$. Take elements used below in $K^\times$ to be quotients of algebraic integers whose absolute values at every embedding are at most $\exp(n^2)$, with numerator and denominator nonzero modulo every place sampled. For $`1\le I\le T_0`$ let $\mathcal B$ be the event that $I\mid p-1$ and that each of a list of at most $t$ such elements $`v_i`$ is an $`I`$th power on reduction. An empty list is allowed. Write

~~~math
                  M=L(\mu_I,v_i^{1/I}:\text{all }i).
~~~

For elements $`u_1,\ldots,u_t`$ with linearly independent classes in $K^\times/(K^\times)^q$, the following hold. For any collection of homogeneous linear equations of rank $b$ over $`\mathbb F_q`$ in the labels $`\chi(u_j)`$,

~~~math
 \begin{aligned}
 \Pr(\mathcal B)&=\frac{1+O(X^{-1/50})}{[M:L]},
 \\ \Pr(\mathcal B,\ \text{all equations hold})
      &=q^{-b}\frac{1+O(X^{-1/50})}{[M:L]} .
 \end{aligned}                                                       \tag{4}
~~~

In particular, for any prescribed label vector $`z\in\mathbb F_q^t`$,

~~~math
 \boxed{\displaystyle
 \Pr\big(\mathcal B,(\chi(u_j))_{j=1}^t=z\big)
       =q^{-t}\Pr(\mathcal B)(1+O(X^{-1/50})).}                       \tag{5}
~~~

The random scale is used in the passage from (4) to (5).

Here are the degree and splitting details. The [discriminant estimate for the joint orders](../2026-12-21/joint-orders-at-a-maximizing-palindromic-count.md#counting-the-split-primes) gives

~~~math
 D\le d!=n^{o(1)},\qquad
             \ln|\mathop{\mathrm{disc}} K|\le dD(d\ln d+2(d-1)H).
~~~

Each $`q_a`$ is therefore unramified in $K$. By total ramification at these separate primes, $[L:K]=\varphi(Q)$. Indeed adjoining the roots of unity for the other primes introduces no ramification at $`q_a`$, so the totally ramified cyclotomic field of degree $`q_a-1`$ has trivial intersection with the preceding field.

Every nonpower class for $q$ in $K$ remains a nonpower in $L$. Over $`K(\mu_q)`$ it remains a nonpower by the norm since the degree $q-1$ is prime to $q$. Adjoining a $`q`$th root there has degree $q$, since the extension is Galois, nontrivial and its group embeds in $`\mu_q`$. If the root belonged to $L$, its field over $K$ would have degree exactly $q$ and be Galois since $L/K$ is abelian. It would then contain $`\mu_q`$, impossible for odd $q$ since $q-1$ does not divide $q$. Also $`[M:L]\le I^{t+1}<q`$, so the norm argument keeps all the independent classes over $M$.

Select a basis of the equations, form the $b$ products of the $`u_j`$ with exponents in $`\{0,\ldots,q-1\}`$ given by these basis rows, and adjoin their $`q`$th roots to $M$, obtaining $M'$. The degree is $q^b$. In fact the Galois group acts by a subgroup of $`\mu_q^b`$ on the radicals. A proper subgroup would be annihilated by a nonzero character, making the corresponding product of radicals lie in $M$ and contradicting independence. Both $M/L$ and $M'/L$ are Galois, being splitting fields over $L$. Complete splitting in $M$ above a sampled place is equivalent to $\mathcal B$, and in $M'$ it is equivalent to $\mathcal B$ together with the equations. This follows by reducing the defining polynomials and lifting their simple roots, since the elements are local units and $p\nmid Iq$.

All fields here have degrees and log absolute discriminants at most $X^{1/500}$. For the degrees use

~~~math
       [M':\mathbb Q]\le DQ I^{t+1}q^t,\qquad
       t\ln q\le n/1000,\qquad DQ I^{t+1}=X^{o(1)}.
~~~

Indeed $t\ll\ln^3(2d)$ and $\ln Q=o(n)$. For the discriminants use the tower formula. For a radical $(A/B)^{1/h}$ with $A,B$ integral adjoin the integral root of $T^h-AB^{h-1}$ instead. The relative discriminant divides the discriminant of this polynomial, since the monic minimal polynomial divides it over the preceding field. At each embedding $`\ln^+|A|,\ln^+|B|`$ are at most $(1+tq)n^2$ even for the products defining the equations. Thus the logarithm of the absolute norm of the polynomial discriminant is at most the preceding field degree times $h\ln h+h^2(1+tq)n^2$. The cyclotomic steps use $T^h-1$. After division by the degree of the final field, the tower formula therefore bounds the log discriminant by $X^{o(1)}$, since $h$, $q$, $t$ and the number of steps are all $X^{o(1)}$. Multiplying back by the degree gives the stated bound since $`1/(1000\ln 2)<1/500`$.

Apply the [uniform prime ideal count (1)](../2026-12-20/prime-ideal-counts-at-exponential-degrees.md) in $L,M,M'$. Each completely split degree-one place of $L$ gives exactly the relative degree many prime ideals of rational prime norm upstairs, and no other place contributes. This proves (4). For $z\ne0$ subtract the probability of the all-zero vector from the probability of its line through $z$, using ranks $t$ and $t-1$. Divide by $q-1$ by the random scale. For $z=0$ use rank $t$ directly, proving (5).

If the $`u_j`$ have class rank $`r_0<t`$, select a basis from the list and apply the argument to those $`r_0`$ elements, still allowing all the $`v_i`$ in the small power test. Each dependence in the quotient holds on reduction, since a $`q`$th root of a local unit is a local unit at the sampled place. Thus the labels have the distribution (5) on the subspace satisfying the dependences, with $`q^{-r_0}`$ in place of $q^{-t}$. This includes rank zero, with all labels zero.

## The second moment of the exponents

Fix a conjugate of $\alpha$ and a sign. Use $E$ and $\alpha$ for the corresponding conjugate field and unit. Let $`B_n`$ denote the native set obtained by replacing $x$ with $\alpha$ in $`A_n(x)`$. Define the set of distinct algebraic ratios

~~~math
        U=\{a/b:a,b\in(B_n-B_n)\setminus\{0\}\}\subset E^\times.
~~~

At every sampled place reduction bijects $U$ with the slopes admitting a collision. Indeed the two differences in a ratio lie on the same line under inversion, and each nonzero difference has absolute norm in $\mathbb Q(\alpha)$ at most $\exp(2V+O(d\ln n))$. A nonzero cross difference $ab'-a'b$ has absolute norm at most $\exp(4V+O(d\ln n))$. These bounds follow from the [coordinate bounds (4)](the-first-palindromic-collision-at-every-slope.md#the-size-of-the-two-sets-over-the-number-field), and both are less than $p$. This proves injectivity and nonvanishing, and the slope equation gives surjectivity. By the [subgroup estimate (3)](the-first-palindromic-collision-at-every-slope.md#counting-the-slopes-that-have-collided), with $`N=|U|`$,

~~~math
        \ln N=2V+O(d\ln n),\qquad
        \ln |(U\bmod p)\cap G|=2V+O(d\ln n)
                                                                    \tag{6}
~~~

for any subgroup $G$ of index at most $`T_0`$, where the intersection uses the reduction of $U$ at the chosen place.

For every $u,v\in U$ with $u/v$ nontorsion, this quotient is a nonpower for $q$ in $K$. Indeed its absolute logarithmic height is $O(n^2)$ by the integral numerator and denominator above. A $`q`$th root in $K$ would have absolute logarithmic height $O(n^2/q)$. A nonunit of degree at most $D$ has height at least $(\ln2)/D$ by its finite valuations and the product formula. A nontorsion unit has height $\gg 1/(D\ln^3(2D))$ by the same degree bound used above. Both exclude the root. For fixed $u$ there are at most $O(d^2)$ exceptional $v$, since the group of roots of unity in $E$ has order $b$ with $\varphi(b)\le d$ and $\varphi(b)\ge\sqrt{b/2}$.

For $`q=q_a`$, $`a\in\mathcal A\cap\{1,2\}`$, and an integer $`1\le I\le T_0`$, restrict to $I\mid p-1$. Partition the reductions of $U$ by the cosets $c$ of the subgroup of $`I`$th powers. Write $`N_{cj}`$ for the number in coset $c$ of label $\chi=j$, and $`N_c=\sum_j N_{cj}`$. Set the following variable to zero when $I\nmid p-1$. Otherwise use

~~~math
 \begin{aligned}
 Z_I&=\sum_{c,j}(N_{cj}-N_c/q)^2
 \\ &=\sum_{u,v\in U}
     {\bf1}_{u/v\ \mathrm{an}\ I\mathrm{th\ power\ modulo}\ p}
                    \left({\bf1}_{\chi(u/v)=0}-\frac1q\right).
 \end{aligned}
~~~

The value is independent of the choice of scale of $\chi$. For nontorsion quotients use (4) with $t=1$, taking $u/v$ both as the small power test and as the label input. The two main terms cancel. The remaining pairs contribute at most $O(d^2N)$, so

~~~math
             \mathbb E Z_I\ll d^2N+X^{-1/50}N^2 .
~~~

In particular, with probability $1-o(1)$ we have $`Z_I\le e^{w_a/8}N`$ simultaneously for all $`I\le T_0`$, both signs, all conjugates and all the indicated $a$. Indeed $N=X^{o(1)}$, and the number of tests is at most $`4dT_0`$.

For a reduction $x$ of index $`I\le T_0`$, the subgroup $\langle x\rangle$ is the identity coset $c$. Hence $`N_c=|\mathcal C(x)|`$. Since $q\nmid I$, the label of $x^b$ is $b\chi(x)$ with $\chi(x)\ne0$, just a permutation of the exponent labels. For $a=1$,

~~~math
     \max_j|f_1(j)-1|
        \le \frac{q_1\sqrt{Z_I}}{N_c}
        \le \exp(-7w_1/16+O(d\ln n))\le e^{-w_1/3}.
~~~

For $a=2$,

~~~math
     \frac1{q_2}\sum_j|f_2(j)-1|^2
       \le\frac{q_2 Z_I}{N_c^2}
       \le\exp(-3w_2/8+O(d\ln n))\le e^{-w_2/4}.
~~~

These use (6) and $`d\ln n=o(w_a)`$.

## Choosing the quotients and the prime

The selection below also permits any additional property whose failure probability is $o(1)$ uniformly for each fixed choice of the primes (1), under the sampling of places of $L$ above. This includes a property proved with auxiliary random choices if only existence of such choices is required. We count rational primes admitting a good place.

First keep the tuple $`(q_a)`$ fixed. We need the small and intermediate index bounds in the joint orders argument conditional on splitting in $L$. Put $`Y=C_1d^4`$ as in that proof, and use $\kappa=1/1000$. For all sufficiently large $n$, each $`q_a`$ is between $Y$ and $X^\kappa$. For $\ell$ prime, $\ell\nmid Q$, each auxiliary field

~~~math
       K(\mu_{\ell^j})\quad(\ell^j\le X^\kappa),\qquad
       K(\mu_\ell,\alpha_i^{1/\ell})\quad(\ell\le X^\kappa)
~~~

is unramified at all the $`q_a`$ by the polynomial discriminants, since the conjugates $`\alpha_i`$ are units. Thus adjoining $`\mu_Q`$ to any of them multiplies its degree by $\varphi(Q)$ as above. In particular the relative degrees over $L$ are the original degrees over $K$. The degrees and log discriminants of the enlarged fields are at most $X^{2\kappa+o(1)}$ by the same tower calculation, within the uniform prime ideal count.

For $`Y<\ell\le X^\kappa`$, $\ell\nmid Q$, the [intermediate divisor bound](../2026-12-21/joint-orders-at-a-maximizing-palindromic-count.md#intermediate-prime-divisors) gives relative degree at least $\ell(\ell-1)/d$ for the radical field. If a specified reduction has index divisible by $\ell$, its sampled place splits completely in that field over $L$. The conditional probability of any such event among all conjugates and all these $\ell$ is at most

~~~math
                    2d^2\sum_{\ell>Y}\frac1{\ell(\ell-1)}=o(1).
~~~

For $`\ell=q_a`$ the radical degree over $L$ is $\ell$ by the nonpower argument of (4) applied to $`\alpha_i`$, or directly by the height lower bound. These primes add only $`O(d\sum_a1/q_a)=o(1)`$.

For $\ell\le Y$, the unchanged relative degrees give precisely the same upper bounds for the probabilities of $\ell^j\mid p-1$ through $\ell^j\le X^\kappa$ as in [the common index argument (4)](../2026-12-21/joint-orders-at-a-maximizing-palindromic-count.md#small-prime-powers-in-the-common-index-bound). That argument truncates at the first power at least $X^{\kappa/2}$, which is reached with total probability $o(1)$, and bounds the expected logarithm of the truncated product by $O(\tau(e)\ln^2(2d))$, where $e\le d$ is the exponent of the abelianization of the Galois group of $K$ and $\tau$ counts positive divisors. Thus with probability at least $4/5$ the full part of $p-1$ supported on these small primes has logarithm $`O(\tau(e)\ln^2(2d))=d^{o(1)}\le\ln T_0`$. Intersecting with the intermediate divisor bounds, (3) and any permitted extra property still leaves at least half the sampled places.

The large prime divisors of the indices and the shift exclusion will be handled *after* varying the tuple. For each $a$ put

~~~math
         \sigma_a=\sum_{q\ {\rm prime\ in\ (1)\ for}\ a}\frac1{q-1}
                      \asymp_{\mathcal A}\frac{w_a}{V}.
~~~

For this estimate split the log interval into subintervals of length one and use the ordinary prime number theorem. Put $`\sigma=\prod_{a\in\mathcal A}\sigma_a`$. Each good rational prime for a tuple contributes at most $[L:\mathbb Q]$ places. Hence, summed over all tuples, the good rational prime counts total at least $`(1/2-o(1))\pi_n\sigma/D`$.

The sum of the intersection sizes for distinct tuples is $`o(\pi_n\sigma/D)`$. In fact split primes common to two tuples must split in the compositum, whose relative degree over $K$ is the product of $q-1$ over the **distinct** requested primes. The discriminant and degree bounds still apply. If the two tuples differ precisely at indices $a\in J$, where $J$ is nonempty, summing the uniform upper bound gives at most

~~~math
                  \frac{2\pi_n}{D}\sigma\prod_{a\in J}\sigma_a .
~~~

Here the windows are disjoint and every $`\sigma_a=o(1)`$. Summing over $J$ and using the first two terms of inclusion-exclusion proves the lower bound (2) before the final deletions.

The [norm sieve for short relations](../2026-12-21/joint-orders-at-a-maximizing-palindromic-count.md#short-relations-and-large-prime-divisors-of-the-indices) discards at most $X\exp(-2\sqrt n+o(\sqrt n))$ rational primes by its displayed sum. This retains the independence bound there for all sublists. Consequently the conjugates whose reduction indices have a prime divisor exceeding $X^\kappa$ have total rank at most $10^6$, as proved in that same section. All remaining indices divide the common small prime product above. The partition, maximum and divergence of the number of independent conjugates are exactly those of the joint orders theorem. Finally discard the $`O_{\mathcal A}(X/n^{|\mathcal A|+2})`$ exceptions to the short shift bound. Both deletions are negligible in (2), since $`\sigma\gg_{\mathcal A} n^{-|\mathcal A|}`$ and $D=n^{o(1)}$. This proves the theorem.
