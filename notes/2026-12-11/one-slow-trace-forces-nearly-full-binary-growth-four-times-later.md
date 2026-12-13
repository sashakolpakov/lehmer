# One slow trace forces nearly full binary growth four times later

Put $n=\lfloor\log_2 p\rfloor$. Let $K(y)$ be the reciprocal probability that two independent fair binary words on $1,y,\ldots,y^{n-1}$ have the same sum in $\mathbb F_p$. Take $g$ in $\mathbb F_p^\times$ or in the norm-one subgroup of $\mathbb F_{p^2}^\times$ and write $t_j=g^j+g^{-j}\in\mathbb F_p$. Fix $A>0$ and set $`D(p)=\sqrt p/(\sqrt{\ln p}\,\ln\ln p)`$.

There are a constant $C_A$ and a set of primes of relative natural density one on which the following holds simultaneously for every $g$ and every pair of integers $1\le a<b\le n^A$ with $b\ge4a$. If $`t_a\notin\{0,1,-1\}`$ and $K(t_a)\le D(p)$, then

```math
                    K(t_b)\ \ge\ p\exp\!\left(-C_A\frac{\ln p}{\ln\ln p}\right).
```

In particular, for each such $g$ the largest and smallest indices $j\le n^A$ with $`t_j\notin\{0,1,-1\}`$ and $K(t_j)\le D(p)$ have ratio less than four whenever the index set is nonempty. This includes the threshold $p^{1/2-\epsilon}$ for every fixed $\epsilon>0$ and all sufficiently large good primes. The conclusion applies to a later index of arbitrary order. [Product bound at separated trace indices](when-two-separated-trace-indices-cannot-both-have-slow-binary-growth.md)

## A common complex root would put the earlier trace in a narrow strip

We use the following part of the small-degree census. If $y$ is an algebraic unit with $M(y)\le7/4$ and every conjugate satisfies $`|\mathop{\mathrm{Im}}y_i|\le9/20`$, then $y$ is one of $\pm1,\pm\varphi,\pm\varphi^{-1}$, where $\varphi=(1+\sqrt5)/2$. The strip bounds the degree by six using the integer norm of $(1-y^2)(1-y^2+y^4)$. The exact enumeration in degrees one through six leaves only the two linear and two golden polynomials. At $M(y)<38/25<\varphi$ only $1$ and $-1$ remain. [Strip bound and census](the-sharp-fibonacci-count-from-one-collision-at-a-chebyshev-trace.md#the-characteristic-zero-obstruction) · [Strip certificate](verify_chebyshev_annulus_degree.py) · [Integer enumeration](verify_low_degree_chebyshev_signed_hosts.py)

Let $u\ne0$ be algebraic, put $y=u^a+u^{-a}$ and $z=u^b+u^{-b}$, and suppose a nonzero signed polynomial vanishes at $z$. Every conjugate of $z$ has modulus less than two. For a nonzero root this follows by comparing the leading term with the geometric tail. A root at zero satisfies the same bound. At each embedding of $\mathbb Q(u)$, choose $w$ equal to the image of $u$ or its inverse so $|w|\ge1$. The reverse triangle inequality gives $|w|^b-|w|^{-b}<2$. Every embedding of $\mathbb Q(y)$ extends to $\mathbb Q(u)$, so every conjugate of $y$ satisfies

```math
       |\mathop{\mathrm{Im}}y_i|\le2\sinh(a\ln|w|)
       < 2\sinh\!\left(\frac{a}{b}\mathop{\mathrm{arsinh}}1\right)
       \le 2\sinh\!\left(\frac{\mathop{\mathrm{arsinh}}1}{4}\right)<9/20 .
```

The strict middle inequality also holds when $|w|=1$, since $a/b>0$. The last comparison follows by putting $\sinh v=9/40$ in $\sinh(4v)=4\sinh v\cosh v(1+2\sinh^2 v)$. Thus a unit $y$ of measure below $38/25$ in this situation is $\pm1$. This argument even permits $`b/a\ge\mathop{\mathrm{arsinh}}(1)/\mathop{\mathrm{arsinh}}(9/40)=3.949805\ldots`$.

## One prime set for all earlier marks and later indices

Work on $2^n<p<2^{n+1}$. The averaged inverse, with the zero difference word of probability $2^{-n}$ conditioned out, gives the following outside $O(2^n/(n\ln n))$ primes. Every nonzero $y\in\mathbb F_p$ with $K(y)\le D(p)$ is the reduction of a root of a monic irreducible unit polynomial $Q$, of degree $d<n$ and measure below $38/25$. Indeed, at this threshold the inverse retains a fixed fraction of the collision probability at one factor, and the scalar Gaussian inequality gives the measure cutoff. All eligible polynomials belong to a single deterministic list of size $N_n\le\exp(Cn/\ln n)$, including cyclotomic polynomials. Delete $T-1,T+1$ from this list when $y\ne\pm1$. [Averaged inverse](../../solved-conjectures/research/lehmer-mahler-measure/an-averaged-resultant-bound-for-full-length-prime-field-collisions.md) · [Explicit cutoff](the-last-shifted-power-that-can-return-to-a-small-ordinary-binary-set.md#bounding-the-mahler-measure-at-small-original-support) · [Catalogue bound](counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

For each remaining $Q$ and each permitted $a,b$, let $V$ be the difference of two independent fair words of length $n$. For $V\ne0$ of degree $\ell$, form

```math
 F(T)=T^{ad}Q(T^a+T^{-a}),\qquad G(T)=T^{b\ell}V(T^b+T^{-b}).
```

The constant coefficient of $F$ is one. A common root would therefore give a nonzero $u$ as above and force $Q=T\pm1$, already removed. This includes $V$ divisible by $T$, so a zero later trace is covered. If $V$ is constant and nonzero, $G=\pm1$. In every case the resultant is a nonzero integer. The degrees are at most $2an,2bn$, and the coefficient one-norms satisfy $`\|F\|_1\le 2^d\|Q\|_1\le4^d M(Q)`$ and $`\|G\|_1\le2^n`$. Evaluating $G$ at the roots of the monic $F$ gives $`\ln|\mathop{\mathrm{Res}}(F,G)|\ll(a+b)n^2`$.

For each prime in the dyad let $E_p$ be the event that $V\ne0$ and $p$ divides at least one of these resultants over the entire list and all permitted pairs. Each resultant has $O((a+b)n)$ distinct dyadic prime divisors. Summing first for a fixed $V$ and then averaging gives

```math
                  \sum_{2^n\lt p<2^{n+1}}\Pr(E_p)\ll N_n n^{3A+1}.
```

By Markov's inequality, outside $O(2^n/n^3)$ further primes we have $\Pr(E_p)\le 2^{-n}N_n n^{3A+4}$. At any eligible earlier mark choose its $Q$. For a nonzero $V$, the equation $V(t_b)=0$ makes the reductions of $F,G$ vanish at $g$, even if $g$ belongs to the quadratic extension. It therefore implies $E_p$. Adding the probability $2^{-n}$ of the identical word bounds $1/K(t_b)$ by $2^{-n}(1+N_n n^{3A+4})$, proving the claim. The union event covers every mark before applying Markov. Summing the full dyadic exceptions, including the last partially counted interval, gives relative natural density one.

For $p>3$, the excluded earlier traces correspond exactly to $`\mathop{\mathrm{ord}}(g^a)=3,4,6`$. Each can recur at arbitrarily separated indices, since $t_b=t_a$ whenever $b/a$ is an integer congruent to one modulo that order. At $y=0$ the support has two elements, and at $y=\pm1$ it has at most $n+1$. Thus these small orders can violate the conclusion. In particular the theorem applies whenever $`\mathop{\mathrm{ord}}(g^a)>10`$.
