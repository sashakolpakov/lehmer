# How several deficient powered words bound the original binary support

Write $n=\lfloor\log_2p\rfloor$, let $K(x)$ count the ordinary binary sums on $1,x,\ldots,x^{n-1}$, and put $h(x)=n^{-1}\ln K(x)$. Fix $C\ge1$ and $0<\eta<1$. On a set of primes of relative density one, the following holds at every mark $y$ of multiplicative order greater than $2n^2$. Choose any nonempty list $q_i\le n^C$ with $K(y^{q_i})\le p^{1-\eta}$, and let $L$ be their least common multiple. Assign nonnegative weights $w_i$ such that, for every maximal prime power $\ell^a\Vert L$, the total weight of the strides divisible by $\ell^a$ is at least one. Let $\tau=\sum_i w_i$, $h_0=h(y)$ and $h_i=h(y^{q_i})$. With
```math
            v(t)=\left(\frac{\ln\ln(e^e+t)}{\ln(e^e+t)}\right)^3,
```
one has
```math
 \begin{aligned}
    h_0 &\gg_{\eta} \min\{ v(2+n/L), (1+\tau)^{-3}\},
    \\ \ln^+(c_\eta/h_0)
       &\ll_\eta h_0^{1/3}\ln(2+n/L)+\sum_i w_i h_i^{1/3}.
 \end{aligned}                                                            \qquad(1)
```
Here $c_\eta>0$ is fixed and $C$ may affect the starting prime. Taking every weight equal to one always works. The bounds allow strides and weights selected after seeing the prime and the supports. For example, if $n\le L\le n^C$ has $s\ge2$ distinct prime divisors and all $L/\ell$, for primes $\ell\mid L$, give deficient supports as above, each can have weight $1/(s-1)$. This forces $K(y)\ge e^{c(\eta)n}$ uniformly even when $s$ grows.

## Lifting the observed rates

If $h_0$ exceeds a sufficiently small constant depending on $\eta$, both estimates hold by adjusting constants. Otherwise among the first $b+1$ sites there is a signed return, where $b\le nh_0/\ln2$. Indeed a longer fully injective prefix would give more than $K(y)$ binary sums. Choose a shortest return, normalize it to a monic unit polynomial $F$, and choose any irreducible factor $P$ reducing to zero at $y$. It has degree $d\le b$ and a nontorsion unit root $\alpha$: a cyclotomic factor of degree at most $b$ would force order at most $2b^2$. Put $H=\ln M(\alpha)$ and $H_i=\ln M(\alpha^{q_i})$.

For all these powers, including exponent one, the excess of the fair binary collision probability after reduction over the native one is at most $O(n^6 3^{b+1}q_i^2/p)$ on a density-one prime set. To recall the sieve, for each $F$ of width $w$ and each independent fair binary word difference $G$ of width $n$, charge the primes dividing nonzero resultants of its factors $P$ with $G(X^q)$. The logarithms summed over such $P$ cost $O((w+qn)\ln(2n))$ by the root product, Jensen and Parseval. Weight by $3^{-w}q^{-2}$, sum over the signed hosts and $q<p$, and take the expectation in $G$. A dyadic Markov bound gives the quoted simultaneous estimate, which also holds at all shorter widths. [Full prime budget, equation (3)](../2026-12-09/what-several-deficient-prime-strides-force-at-the-original-binary-endpoint.md#transferring-collision-probabilities-for-all-factors-of-a-short-return)

At $y^{q_i}$ the finite collision is at least $1/K(y^{q_i})$. For $h_0$ sufficiently small relative to $\eta$, the transfer error is uniformly $o(p^{-1+\eta})$ since $q_i\le n^C$. At exponent one it is also $o(e^{-nh_0})$. Therefore every native collision is at least half its corresponding lower bound. At log measure $H'$ the native collision probability is at most $e^{-nI(H')}$, where $I$ increases to $\ln2$ and $I(t)/t\to1$ as $t\downarrow0$. This follows from the finite Gaussian bound on the largest fair binary atom. Thus $H_i\le B_\eta$ and $H_i\ll_\eta h_i$, with no dependence on the number of tests. Indeed $I(H_i)\le h_i+(\ln2)/n$, all $h_i\ge (\ln2)/n$, and the power supports are bounded away in rate from $\ln 2$. At the original point $H\ll h_0$. [Finite native atom estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

The same proof allows all $q_i\le p^\xi$ for any fixed $0<\xi<\eta/2$, with constants now also depending on $\eta-2\xi$. Shrink the upper cutoff on $h_0$ so that $3^{b+1}q_i^2\le p^{\eta-\varepsilon}$ for some fixed $\varepsilon>0$. The summed sieve already covers every $q<p$ and hence requires no extra union over these strides. At exponent one the error is still $o(e^{-nh_0})$. Larger $h_0$ is again covered by adjusting the lower bound.

## Compressing all powers at once

Let $d_a=[\mathbb Q(\alpha):\mathbb Q(\alpha^a)]$ and $\psi(a)=\ln(a/d_a)$. Then $H_i=(q_i/d_{q_i})H$. If $g=\gcd(a,b)$ and $l=\mathrm{lcm}(a,b)$, then $d_a d_b\le d_g d_l$. In the set of conjugates of $\alpha$, an $`a`$th-power fiber has $d_a$ elements. Its nonempty intersections with $`b`$th-power fibers are exactly $`g`$th-power fibers, so the union of those $`b`$th-power fibers has $d_a d_b/d_g$ elements in one $`l`$th-power fiber. It follows that $\psi$ is submodular on divisors. It is nondecreasing in the divisibility order because $d_{a\ell}/d_a\le\ell$ for every prime $\ell$.

Factor $L$ into prime factors with multiplicities and build $L$ by successive multiplication. Label each increment of $\psi$ by the prime and its level. Building a subword $q_i$ from the same steps gives at least the sum of the increments at those levels: submodularity makes each chosen step larger on the restricted chain since its current prime valuation is the same on both chains. All increments are nonnegative. Each level is covered by weight at least one, so
```math
          \ln(L/d_L)\le\sum_i w_i\ln(q_i/d_{q_i})
                         =\sum_i w_i\ln(H_i/H).                           \qquad(2)
```
This uses all overlaps, including prime powers. In particular if $D=[\mathbb Q(\alpha^L):\mathbb Q]$ then
```math
           D= d/d_L\le (n/L)\prod_i (H_i/H)^{w_i}.
```

The relative norm $N$ of $\alpha$ down to $\mathbb Q(\alpha^L)$ satisfies $N^L=(\alpha^L)^{d_L}$. It is nontorsion, has absolute logarithmic Weil height $d_L h_{\mathrm{abs}}(\alpha)$, and has degree at most $D$. Consequently $\ln M(N)\le H$. Dobrowolski's bound, uniform also for bounded degrees, gives $H\gg v(D)$. [Effective Dobrowolski bound](https://arxiv.org/abs/1211.3110)

Put $x=\ln(e^e+D)$ and $B=\ln(2+n/L)$. For $H$ small the degree bound gives
```math
       x\le O(1)+B+\tau\ln(B_\eta/H)
                 \le O_\eta(1)+ B+O_\eta(\tau)\ln(2+x).
```
The second inequality follows from $H\gg(\ln x/x)^3$. It implies $x\ll_\eta B+(1+\tau)\ln(2+\tau)$: if $x$ is at least twice the initial constant and $B$ combined, use monotonicity of $x/\ln(2+x)$ to invert the remaining inequality. Substitution into the lower bound for $H$ yields the first line of (1). For the second line, the same height bound implies $H^{1/3}x\gg\ln(1/H)$ for small $H$, since $H^{1/3}x\gg\ln x$ and $\ln(1/H)\le3\ln x+O(1)$. Instead retain each logarithm in (2) and use
```math
        H^{1/3}\ln(H_i/H)\le (3/e)H_i^{1/3}.
```
This is the maximum of $t^{1/3}\ln(1/t)$ for $0<t\le1$. Use $H\ll h_0$ and $H_i\ll_\eta h_i$, and absorb the fixed constants in $c_\eta$. This proves (1).

## A fixed number of consecutive powers

Fix $s\ge1$ and $q_i=T+i$ for $1\le i\le s$, where $T+s\le n^C$. The lcm is at least $T^s/(s-1)!$. If some powered support exceeds $p^{1/2}$, the maximum rate of the $s+1$ marks is already bounded below by a constant. Otherwise use (1) at $\eta=1/2$. Uniformly for the original multiplier and these strides,
```math
     \max_{q\in\{1,T+1,\ldots,T+s\}}\frac{\ln K(y^q)}n
                      \gg_s v(2+n/T^s).                                 \qquad(3)
```
In particular every fixed $c>0$ and every $T\ge c n^{1/s}$ give exponential growth for at least one of those $s+1$ ordinary binary supports. When all the powered supports are deficient by a fixed exponent, (1) gives exponential growth at $y$ itself in this range.

Conversely, fix any $f(n)\to\infty$ with $f(n)=n^{o(1)}$. There is a deterministic choice $T_n\sim n^{1/s}/f(n)$, common to the primes in each dyad, for which the following is equivalent to Lehmer's conjecture: **there exists $a>0$ such that at density-one primes the maximum of the $s+1$ supports at $y,y^{T_n+1},\ldots,y^{T_n+s}$ exceeds $p^a$ for every $y$ of order greater than $p^{1/3}$.** Indeed take $T_n$ by rounding up to the multiple of $W=\mathrm{lcm}(1,\ldots,\lfloor (\ln n)/(4s)\rfloor)$ in the [split-prime construction](the-sharp-number-and-spacing-of-integer-strides-with-small-binary-support.md#constructions-attaining-the-count-and-the-run-exponent). Now $W=o(n^{1/s}/f(n))$ and $\mathrm{lcm}(T_n+1,\ldots,T_n+s)=o(n)$. If Lehmer fails, take a fixed nontorsion unit with measure below $2^a$ and apply that construction at positive-density split primes. The $s+1$ supports are all below $p^a$ there. The converse implication from Lehmer uses the finite-field theorem at the original mark. The factor $v(2+n/T^s)$ in (3) still tends to zero at these smaller strides. [Finite-field formulation, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)
