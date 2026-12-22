# The prime cost of a dyadic ratio between two passing multipliers

Use the [paired test (1)](detecting-the-gap-by-two-passing-multipliers-at-one-prime.md) at $D=j!$, $v=D^{A\lceil\sqrt D\rceil}$, $m=v^2$, with fixed sufficiently large integers $A,b$ and $\rho=(\ln 2)/b$. Take a uniform $m$-bit prime $p$. A pair consists of two passing multipliers $x,y$ with

```math
                y^{2D}=x^{2Dk},\qquad 4\le k=2^a\le D .
```

Write $\alpha$ for the degree-$`D`$ unit lifting $x$, and $`e=\min_{i\ge1}\deg(\alpha^i)`$. The estimates below concern the probability that **any** such pair occurs at the prime. They hold simultaneously over the multipliers and exponents, with no factor for the number of passing polynomials.

**Theorem.** Fix $`0<c<1`$. For integers $`a_0\ge2`$ we have

```math
    \Pr\big(\exists\text{ pair with }e\le\exp(j^c),\ a\ge a_0\big)
                      \ \le\ 2^{-a_0+O_c(\sqrt{a_0})}.                  \tag{1}
```

For fixed $`a_0`$ the upper limit is also at most $`\Pr(Z_c\ge a_0)`$, where $`Z_c`$ sums a Poisson number of independent marks. The Poisson mean is $-\ln(1-c)$ and each mark takes the value $i\ge1$ with probability $2^{-i}$. For $e\le B$ fixed the probability of any pair is at most $`\exp(-\Omega_B(j))`$.

There is a degree estimate for growing lower bounds $`a_0=a_0(j)\to\infty`$. Fix $`0<\epsilon<1/2`$ and set

```math
        \ln Y=\max\{\ln 2,\ \exp(-(1/2-\epsilon)a_0)\ln j\}.
```

With probability tending to one **every** pair with $`a\ge a_0`$ satisfies

```math
                        \ln e\gg j\,\frac{\ln Y}{Y}.                   \tag{2}
```

In particular with probability tending to one, every pair satisfies one of the two bounds

```math
     \boxed{\displaystyle k\le(\ln j)^{2\ln2+o(1)}
                     \quad\text{or}\quad
              v_2(e)\ge j-O(\ln j).}                                \tag{3}
```

The [lower bound for the mean pair count](detecting-the-gap-by-two-passing-multipliers-at-one-prime.md#averaging-the-simultaneous-orbit) can come entirely from lifts with bounded $e$. The distinction between counting pairs and counting primes matters here. These probability bounds alone do not bound the mean.

## Removing the rotations already present

Write the minimal polynomial of $\alpha$ as $R(X^n)$ with $n$ maximal. Put $d=D/n$, $\lambda=\alpha^n$, so $\deg\lambda=d$. The [abelian-subfield argument for the finite list](removing-the-totient-from-the-prime-fractions-of-binary-partitions.md#reduction-to-finitely-many-polynomials) gives

```math
        e\mid d,\qquad
        d/e\ll H(\alpha)\left(\frac{\ln(2d)}{\ln\ln(5d)}\right)^3
                  \ll j^3/k .                                       \tag{4}
```

Indeed the least degree is preserved by taking powers, $H=\ln M$ is unchanged by deleting the substitution, and the [common norm estimate](detecting-the-gap-by-two-passing-multipliers-at-one-prime.md#the-upper-cutoff-is-uniform-in-the-exponent) gives $`kH(\alpha)<\rho`$. In particular $`a\le 3\log_2 j+O(1)`$.

Let $g=\gcd(n,k)$, $r=n/g$ and $`t=\mathop{\mathrm{ord}}_p(y/x^k)\mid\gcd(2D,p-1)`$. Put

```math
      t_{\star}=\prod_{\substack{q^l\parallel t\\ l>v_q(r)}}q^l .
```

Here and throughout products and sums indexed by $q$ range over primes. We claim that

```math
                         \boxed{g\mid\varphi(t_{\star})}.                   \tag{5}
```

Indeed the common norm estimate lifts $y$ to $\gamma=\zeta\alpha^k$ of degree $D$, with $\zeta^{2D}=1$. The order of $\zeta$ is exactly $t$ since $p\nmid2D$ and these roots of unity reduce distinctly. Replacing $\alpha$ by any $\xi\alpha$ with $\xi^n=1$ gives a conjugate. The $`k`$th powers of these rotations form $`\mu_r`$, so choose $\xi$ to remove the entire factor of $\zeta$ of order $`t/t_{\star}`$. Now

```math
           \gamma\in\mathbb Q((\xi\alpha)^g,\mu_{t_{\star}}).
```

The first generator has degree $D/g$, since the polynomial $R(X^{n/g})$ is irreducible by substitution. The remaining extension has degree dividing $`\varphi(t_{\star})`$ by restriction of cyclotomic automorphisms. This proves (5).

If $`t_{\star}`$ is a power of two and $g>1$, then in fact

```math
                          2^{1+v_2(n)}\mid p-1 .                      \tag{6}
```

After the rotation above, $\gamma^r$ belongs to $\mathbb Q(\lambda,\zeta^r)$, whence $`D\le r d\,\varphi(\mathop{\mathrm{ord}}(\zeta^r))`$. Thus $`\varphi(\mathop{\mathrm{ord}}(\zeta^r))\ge g`$. The order is a power of two, so $`v_2(t)\ge1+v_2(g)+v_2(r)`$.

Every odd $`q^l\parallel t_{\star}`$ has $q\mid d$ and $`l>v_q(n)`$, since $k$ is dyadic and $t\mid2D$. For bounded $e$, (4) bounds $d$ in terms of $e$ alone. Hence $g>1$ for large $j$, and either (6) holds or one of a bounded set of odd primes divides $p-1$ to an exponent $`\gg_B j`$. This proves the fixed-$`B`$ assertion by the equidistribution below.

## How much a random prime supplies

The reduced class of $p$ modulo $2D$ differs in total variation from the uniform law by $`O_N(D^{-N})`$ for every fixed $N$. Apply the [prime transfer estimate](detecting-the-gap-by-two-passing-multipliers-at-one-prime.md#averaging-the-simultaneous-orbit) to the cyclotomic field of order $2D$. Its degree is at most $2D$, its root discriminant at most $2D$ and its log discriminant at most $2D\ln(2D)$ by the derivative bound. Under the uniform model the events $q\mid p-1$ for odd $q\le j$ are independent with probabilities $1/(q-1)$. Prime powers $q^l\mid2D$ have divisibility probability $1/\varphi(q^l)$.

For $`2\le Y<j`$ put

```math
     Z(Y)=\sum_{\substack{Y\lt q\le j\\ q\mid p-1}}v_2(q-1),\qquad
            U=\ln(\ln j/\ln Y).
```

In the uniform model, as $U\to\infty$,

```math
           \mathbb E Z(Y)=(2+o(1))U,\qquad
           \mathop{\mathrm{Var}} Z(Y)\ll1+U .                           \tag{7}
```

To verify this, write $`A_i`$ for the sum of $1/(q-1)$ over $`Y<q\le j`$ with $q\equiv1\bmod 2^i$, $i\ge1$. For fixed $i$ the prime number theorem in that progression and partial summation give $`A_i=2^{1-i}U+O_i(1)`$, with error $`o_i(1)`$ if $Y\to\infty$ by the fixed-field prime estimate. Uniformly,

```math
                     A_i\ll (1+U+i)2^{-i}.                            \tag{8}
```

Indeed for $q\le 2^{2i}$ sum over all $q=1+2^i u$ with $u\le2^i$. Above $2^{2i}$, [Brun–Titchmarsh, Lemma 11.1](https://math.dartmouth.edu/~carlp/aks240817.pdf#page=36) bounds the counting function at $z$ by $O(2^{-i}z/\ln z)$, which gives the remaining terms by partial summation. The first range is absent if $2^{2i}\le Y$. Now sum $`A_i`$ for the mean and use independence to bound the variance by $`\sum_i(2i-1)A_i`$. Dominated convergence gives (7).

For $Y=j^{1-c}$ the mean count at mark $i$ is $`A_i-A_{i+1}\to-2^{-i}\ln(1-c)`$. Each individual probability is $o(1)$ and the sums of their squares tend to zero. Thus for any fixed finite set of marks the counts converge jointly to independent Poisson variables, by multiplying their probability generating functions. The tail of the marks is uniformly negligible by (8), giving $`Z(Y)\Rightarrow Z_c`$.

For a uniform exponential bound put $`z=2^{1-1/\sqrt{a_0}}`$. When $`a_0\le3\log_2 j+O(1)`$, independence gives

```math
     \ln\mathbb E z^{Z(Y)}
       \le (z-1)\sum_{i\ge1}z^{i-1}A_i\ll_c\sqrt{a_0}.
```

Indeed the $i$ term in (8) is needed only for $`i>(\log_2Y)/2`$, where its geometric tail is $`O_c(1)`$ since $`\sqrt{a_0}=O(\sqrt{\ln j})`$. Markov's inequality gives the bound in (1) for $`\Pr(Z(Y)\ge a_0)`$.

## Consequences for the degrees

Use either $Y=j^{1-c}$ or the choice in (2). In both cases $j\ln Y/Y\gg\ln j$ with the ratio tending to infinity. We claim that outside an event of probability $\exp(-\Omega(j\ln Y/Y))$, every pair with

```math
                         \ln d\le \frac {j\ln Y}{10Y}                 \tag{9}
```

has $g=k$ and $a\le Z(Y)$. In fact for every $q\le Y$,

```math
       v_q(n)\ge\lfloor j/q\rfloor-\frac{j\ln Y}{10Y\ln q}
                       \ge \frac j{2q}
```

for large $j$, since $(q/\ln q)(\ln Y/Y)\le2$. Thus $`v_2(n)>a`$ by (4). For $q=2$ we subtract $a$ to get $`v_q(r)`$, and at all $q\le Y$ we still have $`v_q(r)\ge j/(3q)`$. A factor $`q^l\parallel t_{\star}`$ here would force $p\equiv1\bmod q^{\lfloor j/(3q)\rfloor+1}$. Summing the divisibility probabilities over $q\le Y$ gives the claimed exceptional bound since $\ln q/q\ge(\ln Y)/(2Y)$. With all such primes removed, (5) gives $a\le Z(Y)$.

For (1), $e\le\exp(j^c)$ implies (9) by (4). The exceptional probability is negligible even compared with $`2^{-a_0}`$ over the possible range of $`a_0`$. This proves both bounds in (1). For (2), $`U\le(1/2-\epsilon)a_0`$ tends to infinity. Estimate (7) gives $`Z(Y)<a_0`$ with probability tending to one. Thus (9) must fail for all these pairs. Applying (4) once more proves (2).

Finally $`v_2(\varphi(t_{\star}))`$ is always at most $`Z(2)+v_2(\gcd(2D,p-1))`$. The second term is $o(\ln\ln j)$ in probability by the prime-power probabilities. Hence (5) and (7) give

```math
      \min(a,v_2(n))\le(2+o(1))\ln\ln j
```

with probability tending to one, uniformly for every passing pair. By $`v_2(j!)=j-O(\ln j)`$ and (4), this proves (3).

## A degree lower bound for every pair

Even at $k=4$ there is a growing lower bound. For an absolute constant $`c_0>0`$ and all sufficiently large $j$,

~~~math
   \boxed{\displaystyle
   \Pr\big(\exists\text{ pair with }\ln e\le c_0 j^{1/4}\ln j\big)
                  \le \exp\big(-\Omega(j^{1/4}\ln j)\big).}            \tag{10}
~~~

Thus the probability in (1) has this stronger bound throughout $`0<c\le1/4`$, uniformly in $`a_0\ge2`$.

To see this, apply the [rotation-index estimates (5)–(6)](the-index-of-the-subgroup-generated-by-the-rotations-of-passing-pairs.md#one-divisibility-constraint-for-all-ratios) to a single pair. In the present notation they give integers $J\ge1$ and $1\le f\le e$ with

~~~math
 \begin{aligned}
       t&\mid \frac D e M(J)=n\frac d e M(J),
           &M(J)&=\prod_{\ell\ {\rm prime},\ \ell-1\mid J}
                                       \ell^{1+v_\ell(J)},
       \\ J&\ll kH(\alpha)L(f)^3,
           &L(s)&=\frac{\ln(2s)}{\ln\ln(5s)} .
 \end{aligned}
~~~

Here we retain the denominator in the first estimate for $J$ in (5) of that note. Since $L$ is positive and eventually increasing, $L(f)\ll L(d)$ for $f\le e\le d$. Using $`kH(\alpha)<\rho`$ and (4) gives $J+d/e\ll\rho L(d)^3$.

For any odd $`q\mid t_{\star}`$ we have $`v_q(t)>v_q(r)=v_q(n)`$. Hence $q\mid d/e$ or $q\mid M(J)$. In the latter case $q-1\mid J$. In particular,

~~~math
             q\le 1+C\rho L(d)^3
                 \qquad(q\mid t_{\star},\ q\text{ odd})              \tag{11}
~~~

for an absolute $C$.

Take $Y=j^{3/4}$ and $X=j^{1/4}\ln j$. Suppose $`\ln e\le c_0 X`$. By (4), $`\ln d\le c_0 X+O(\ln j)\le 2c_0 X`$ for all large $j$. Choose $`2c_0<3/40`$, so (9) holds. Also, for fixed $`c_0`$ and large $j$,

~~~math
            L(d)\le L(\exp(2c_0 X))
                       =(8c_0+o(1))j^{1/4}.
~~~

The inequality uses eventual monotonicity and the divergence of $L$. Taking $`c_0`$ sufficiently small that $`C(8c_0)^3<1`$ and using $\rho\le1$, (11) puts every prime divisor of $`t_{\star}`$ below $Y$, including the possible prime two.

Outside the exceptional event in the proof of (9), no prime up to $Y$ divides $`t_{\star}`$ for **any** pair satisfying (9), and $g=k$. This would give $`t_{\star}=1`$ and $k\mid\varphi(1)=1$ by (5), impossible. The exceptional probability is $\exp(-\Omega(j\ln Y/Y))=\exp(-\Omega(X))$, proving (10).
