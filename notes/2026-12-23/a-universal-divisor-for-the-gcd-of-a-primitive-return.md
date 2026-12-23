# A universal divisor for the gcd of a primitive return

## Bounded prime powers and a bound on the full gcd

Let $\delta$ be a nontorsion algebraic unit whose minimal polynomial has gcd one among its positive exponents. We allow torsion quotients between distinct conjugates. For a nonzero integral polynomial $F$ with $F(\delta)=0$ put $g=g(F)$ equal to the positive gcd of the differences of its occupied exponents. For an integer $r\ge2$ set

~~~math
       Q=Q(r)=2^{14}r^3\ln r,\qquad
       D_r=\prod_{\substack{q\lt Q\\q\ \mathrm{prime}}}
                    q^{\lfloor\ln(4rQ)/\ln q\rfloor}.
~~~

**Theorem.** For every $F$ of cost $`\|F\|_1\le r`$ as above,

~~~math
        \boxed{\displaystyle
             g\mid D_r,\qquad
             \ln g\ll \frac{r\ln(2r)}{\ln\ln(2r)} .}                   \tag{1}
~~~

All constants are absolute. The universal integer has $`\ln D_r\ll r^3\ln r`$. The second bound in (1) is for each individual gcd. There is no restriction on the degree of the relation.

The [single-prime exclusion](large-prime-strides-at-the-original-multiplier.md#removing-the-hypothesis-on-conjugate-quotients) already gives $`q<Q`$ for every prime $q\mid g$. We will prove

~~~math
             q^l\mid g,\quad q\ \mathrm{prime}
                          \quad\Longrightarrow\quad q^l<4rQ,          \tag{2}
~~~

and $`q^l<Q`$ when $q>2r$. The improvement for the full gcd comes from descending through several different primes at once.

## Extracting a root without losing degree

Take an integer $A\ge2$ such that for any distinct prime divisors $p,q$ of $A$ we have $p\nmid q-1$. This holds for a prime power and for any product of powers of odd primes in one interval $[X,2X)$ with $X>2$. Write

~~~math
        K=\mathbb Q(\delta^A),\qquad
        t=[\mathbb Q(\delta):K],\qquad B=\gcd(t,A).
~~~

We claim $B\le2$. To see this, let $\zeta$ be a primitive $A$-th root of unity. The splitting field of $T^A-\delta^A$ over $K$ has a Galois group acting on the roots $\delta\zeta^i$ by affine permutations $i\mapsto ai+b$ modulo $A$. The orbit of $0$ has size $t$. A full set of $p$ indices $jA/p$, $`0\le j<p`$, cannot lie in that orbit for any $p\mid A$. Otherwise $\delta$ has degree $p$ over $\mathbb Q(\delta^p)$, since those $p$ conjugates are roots of its relative minimal polynomial. By the degree identity the minimal polynomial of $\delta$ would be the minimal polynomial of $\delta^p$ evaluated at $T^p$, contrary to the gcd hypothesis.

Fix $p\mid A$ and put $p^l\parallel A$. Take a Sylow $p$-subgroup of the Galois group. On every other prime power $q^v\parallel A$ its action is trivial, since the affine group there has order $q^{2v-1}(q-1)$ coprime to $p$. On the $p^l$ component each element has $a\equiv1\pmod p$, by its order. For $p=2$, restrict further to the subgroup with $a\equiv1\pmod4$ if $l\ge2$, of index at most two.

Every element of this subgroup, or of the full Sylow subgroup for odd $p$, fixes $0$. Indeed suppose $b\not\equiv0\pmod {p^l}$ and write $`v=v_p(b)<l`$ in the $p$-component. If $l=1$, iteration gives all residues at once. Otherwise the $p^j$-th iterate sends zero to

~~~math
               b\prod_{i=0}^{j-1}
               (1+a^{p^i}+\cdots+a^{(p-1)p^i}).
~~~

Each factor is divisible by $p$ exactly once. For odd $p$ expand at $a^{p^i}=1$ modulo $p^2$, where the linear term is a multiple of $p^2$ since $p\mid p(p-1)/2$. For $p=2$ use $a\equiv1\pmod4$. Thus at $j=l-1-v$ the image of zero has valuation $l-1$. Further iterations of this same affine map visit all multiples of $p^{l-1}$ modulo $p^l$, as its linear part is one modulo $p$. The other components stay zero. This gives precisely the forbidden full set of indices.

The stabilizer of $0$ therefore contains a subgroup of index at most two in the Sylow subgroup, and the entire Sylow subgroup for odd $p$. The orbit-stabilizer formula gives $B\le2$.

Put $`\xi=N_{\mathbb Q(\delta)/K}(\delta)`$ and choose integers $u,v$ with $ut+vA=B$. The unit $\gamma=\xi^u(\delta^A)^v$ belongs to $K$ and satisfies $\gamma^A=(\delta^A)^B$. Hence

~~~math
               \gamma^{A/B}=\pm\delta^A,\qquad
               \mathbb Q(\gamma^m)=K\quad(m\mid A/B).                \tag{3}
~~~

The sign is positive for $B=1$. The field equality follows because $\gamma^m\in K$ and its $(A/B)/m$-th power generates $K$.

## How far to descend

Suppose $A\mid g$. Removing the initial monomial gives a relation at $\delta^A$. By (3), change the sign of the variable if needed and take a minimal vanishing subsum at $\gamma^M$, where $M=A/B$. Remove its initial monomial and call the resulting polynomial $G$. It has cost at most $r$. Write $d=[K:\mathbb Q]$ and $h=h(\gamma)$ for the absolute logarithmic height. The [gap bound](../2026-12-22/a-single-power-removes-all-short-signed-relations.md#gaps-in-a-minimal-relation) gives

~~~math
                    h\deg G\le \frac{r\ln r}{M}.
~~~

For $m\mid M$ let $`U_m`$ be the monic minimal polynomial of $\gamma^m$. These polynomials all have degree $d$. We use two consequences.

* For $m\mid M$ and $p$ prime with $mp\mid M$, the [trace congruence (3)](../2026-12-22/a-single-power-removes-all-short-signed-relations.md#descent-through-prime-powers) gives $`U_{mp}\equiv U_m\bmod p^{1+v_p(m)}`$. Its proof applies since the conjugates at the two exponents are the powers of the full list of conjugates of $\gamma$, without repetitions. For any $m\mid M$ the norm estimate is

~~~math
            |N_{K/\mathbb Q}(G(\gamma^m))|
                  \le \left(r\exp\!\left(\frac{m}{M}r\ln r\right)\right)^d .
                                                                         \tag{4}
~~~

* If $m\mid M$ and $M/m\ge Q$, then $G(\gamma^m)\ne0$. Indeed for $\theta=\gamma^m$ we have $\deg\theta=d\le\deg G$ and

~~~math
          \ln M(\theta)\le h(\theta)\deg G\le
                      R=\frac{m}{M}r\ln r\le 2^{-14}/r^2 .
~~~

Here $\ln M(\theta)$ denotes log Mahler measure. The [angular estimate allowing degree drops](large-prime-strides-at-the-original-multiplier.md#removing-the-hypothesis-on-conjugate-quotients) applies directly to this interval. If $G(\theta)=0$, division by a largest term and replacement of the powers by their phases would give an expression with expected modulus both at least $1-23r\sqrt R$ and at most $4rR$, an impossibility. This last part uses no primality of $M/m$.

Now take $A=q^l$ in (3). Then $M$ is a power of $q$ and $M\ge A/2$. Let $j$ be the least nonnegative integer with $q^{j+1}>2r$, so $q^j\le 2r$. If $A\ge4rQ$, we have $M/q^j\ge Q$. In particular $q^j\mid M$. The successive congruences give

~~~math
                         U_M\equiv U_{q^j}\pmod {q^{j+1}} .
~~~

As $`U_M`$ divides $G$ integrally, $G(\gamma^{q^j})\in q^{j+1}\mathbb Z[\gamma]$. By (4) its norm is less than $(2r)^d$, so it vanishes, contradicting the second consequence. This proves (2). When $q>2r$ we have $B=1$ and $j=0$, and the same contradiction holds for $A\ge Q$. This gives the stated divisibility by $`D_r`$.

## Several primes in the same interval

Put $L=\ln(2r)$ and $X=4rL/\ln L$. For $p\ge X$ we have

~~~math
                   r\exp(r\ln r/p)\le rL^{1/4}\lt p .
~~~

Fix $Y\ge X$ and let $A$ be the product of the full powers in $g$ of the primes in $[Y,2Y)$. We claim $`A<Q`$. Otherwise (3) applies with $B=1$ and $M=A$, since distinct odd primes in the same interval cannot divide one another minus one.

Starting with $G(\gamma^A)=0$, descend from $mp$ to $m$ by removing one prime factor at a time in any order. At each step, $`U_{mp}`$ divides $G$ and is congruent to $`U_m`$ modulo $p$. Thus $G(\gamma^m)\in p\mathbb Z[\gamma]$. As $m/M\le1/p$, (4) gives norm strictly smaller than $p^d$. This proves vanishing at every step, down to $G(\gamma)=0$. Since $M\ge Q$ this contradicts the angular estimate.

There are $O(\ln(2r))$ intervals $[2^j X,2^{j+1}X)$ with $j\ge0$ meeting $[X,Q)$. Their total contribution to $\ln g$ is $O(\ln^2(2r))$. The primes below $X$ contribute at most $\pi(X)\ln(4rQ)$ by (2). The elementary estimate $\pi(x)\ll x/\ln x$ for $x\ge2$ follows by counting primes below $\sqrt x$ separately and using the [binomial bound on the sum of log primes](../2026-12-22/a-single-power-removes-all-short-signed-relations.md#descent-through-prime-powers). Hence $\pi(X)\ll r/\ln\ln(2r)$, proving (1). The same estimate gives $`\ln D_r\le\pi(Q)\ln(4rQ)\ll Q`$.

## One common multiplier at the original prime

At an odd prime $p$ put $`N=\lceil\log_2 p\rceil`$, assume $`\mathop{\mathrm{ord}}_p(x)\ge N`$, and write $s$ for the natural logarithm per site of the number of distinct binary sums on $[0,N)$ at $x$. Assume $s$ is sufficiently small. Take the integer $e$ from the [common lift and reduction to a polynomial of exponent gcd one](large-prime-strides-at-the-original-multiplier.md#the-same-prime-and-the-same-length). Then $1\le e\ll Ns/\ln(1/s)$. For some absolute $c>0$, for every $2\le r\le\exp(c\ln(1/s)/s)$, and every primitive relation $F$ at $x$ of cost at most $r$ and degree at most $cN/s$ after removing its initial monomial,

~~~math
            \boxed{\displaystyle
                \frac{g(F)}{e}\mid D_r,\qquad
                \ln\frac{g(F)}e\ll\frac{r\ln(2r)}{\ln\ln(2r)} .}
~~~

Indeed the common lift forces all exponents into one class modulo $e$. After removing the initial monomial and dividing exponents by $e$ the relation holds at a unit $\delta$ as in (1), with exponent gcd $g(F)/e$. In particular at any fixed cost the ratio of the support gcds of any two such primitive returns belongs to a finite set of rational numbers independent of the prime and multiplier.

For the multiplier $y=x^e$ there is also a direct consequence for sampling powers at a fixed stride. For every integer $a\ge1$ such that $`a\nmid D_r`$, the multiplier $y^a$ has **no** integer relation of cost at most $r$ and degree at most $cN/(as)$. In fact such a relation would give a relation at $y$ by substituting $T^a$. The same norm comparison transfers it to $\delta$, where its exponent gcd is divisible by $a$, violating (1). The conclusion also holds whenever $a$ contains a prime power at least $4rQ$, by (2).

In particular take the smallest power of two $a\ge4rQ$. It satisfies $`a<8rQ`$. If $8rQ\le c/s$, the exclusion holds on all $N$ positions, with order at least $N$ and log binary count per site at most $a(s+\exp(-c\ln(1/s)/s))$ by the [same-prime count comparison](large-prime-strides-at-the-original-multiplier.md#the-same-prime-and-the-same-length). This gives a choice by repeated squaring without selecting a large prime factor.
